#include "core/CoreTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/core/SimulationEngine.hpp"
#include "demiurge/core/Vec3.hpp"
#include <cstdint>
#include <filesystem>
#include <limits>
#include <system_error>

namespace demiurge::test {

namespace {

void syntheticLayer0TickHook(UniverseState& state, Real /*dt*/) {
    const std::uint64_t r = state.rng.nextU64();
    if ((r & 0x3FULL) == 0U) {
        ++state.nextEntityId;
    }
    if ((r & 0x7U) == 0U) {
        (void)state.rng.nextUnitVec3();
    }
}

void testEngine100kDeterminismAndHibernateRebootProof() {
    constexpr Seed kBigBangSeed = 0x2026DEADBEEF0005ULL;
    constexpr Tick kHalfRun = 50000ULL;
    constexpr Tick kFullRun = 100000ULL;

    SimulationEngine engineA({}, syntheticLayer0TickHook);
    UniverseState stateA = UniverseState::create(kBigBangSeed, 1.0 / 64.0, 0U);
    Tick executedA = 0U;
    REQUIRE(engineA.stepTicks(stateA, kFullRun, &executedA) == EngineStatus::Ok);
    REQUIRE(executedA == kFullRun);
    REQUIRE(stateA.clock.currentTick() == kFullRun);

    SimulationEngine engineB({}, syntheticLayer0TickHook);
    UniverseState stateB = UniverseState::create(kBigBangSeed, 1.0 / 64.0, 0U);
    REQUIRE(engineB.stepTicks(stateB, kFullRun) == EngineStatus::Ok);
    REQUIRE(stateA.bitEquals(stateB));
    REQUIRE(SimulationEngine::computeStateHash(stateA) == SimulationEngine::computeStateHash(stateB));

    const std::filesystem::path snapDir = resolveTestSnapshotDir();
    std::error_code ec;
    std::filesystem::create_directories(snapDir, ec);
    const std::filesystem::path hibernateFile = snapDir / "test_subtask_05_hibernate.dmrg";

    {
        SimulationEngine engineC1({}, syntheticLayer0TickHook);
        UniverseState stateC1 = UniverseState::create(kBigBangSeed, 1.0 / 64.0, 0U);
        REQUIRE(engineC1.stepTicks(stateC1, kHalfRun) == EngineStatus::Ok);
        REQUIRE(stateC1.clock.currentTick() == kHalfRun);
        REQUIRE(SimulationEngine::hibernateToFile(stateC1, hibernateFile) == SerializeStatus::Ok);
    }

    UniverseState stateC2{};
    REQUIRE(SimulationEngine::wakeFromFile(hibernateFile, stateC2) == SerializeStatus::Ok);
    REQUIRE(stateC2.clock.currentTick() == kHalfRun);

    SimulationEngine engineC2({}, syntheticLayer0TickHook);
    REQUIRE(engineC2.stepTicks(stateC2, kHalfRun) == EngineStatus::Ok);
    REQUIRE(stateC2.clock.currentTick() == kFullRun);

    REQUIRE(stateA.bitEquals(stateC2));
    REQUIRE(SimulationEngine::computeStateHash(stateA) == SimulationEngine::computeStateHash(stateC2));

    std::filesystem::remove(hibernateFile, ec);
}

void testEngineKeyframeTimeTravelAndRetention() {
    EngineConfig cfg{};
    cfg.keyframeInterval = 500U;
    cfg.maxKeyframesPerBranch = 5U;
    cfg.preserveEarliestKeyframe = true;

    SimulationEngine engine(cfg, syntheticLayer0TickHook);
    UniverseState state = UniverseState::create(0x7777111122223333ULL, 1.0 / 64.0, 0U);

    const UniverseState truthAt0 = state;
    UniverseState truthAt3742{};
    UniverseState truthAt6123{};
    UniverseState truthAt10000{};

    for (Tick t = 0U; t < 10000ULL; ++t) {
        REQUIRE(engine.stepOnce(state) == EngineStatus::Ok);
        if (state.clock.currentTick() == 3742ULL) truthAt3742 = state;
        if (state.clock.currentTick() == 6123ULL) truthAt6123 = state;
        if (state.clock.currentTick() == 10000ULL) truthAt10000 = state;
    }

    REQUIRE(engine.keyframeCountForBranch(0U) == 5U);
    REQUIRE(engine.keyframes().front().tick == 0U);

    REQUIRE(engine.rewindToTick(state, 6123ULL) == EngineStatus::Ok);
    REQUIRE(state.clock.currentTick() == 6123ULL);
    REQUIRE(state.bitEquals(truthAt6123));

    REQUIRE(engine.rewindToTick(state, 3742ULL) == EngineStatus::Ok);
    REQUIRE(state.clock.currentTick() == 3742ULL);
    REQUIRE(state.bitEquals(truthAt3742));

    REQUIRE(engine.rewindToTick(state, 0ULL) == EngineStatus::Ok);
    REQUIRE(state.clock.currentTick() == 0ULL);
    REQUIRE(state.bitEquals(truthAt0));

    REQUIRE(engine.fastForwardToTick(state, 10000ULL) == EngineStatus::Ok);
    REQUIRE(state.clock.currentTick() == 10000ULL);
    REQUIRE(state.bitEquals(truthAt10000));

    REQUIRE(engine.rewindToTick(state, 3742ULL, true) == EngineStatus::Ok);
    for (const KeyframeRecord& kf : engine.keyframes()) {
        REQUIRE(kf.tick <= 3742ULL);
    }
}

void testEngineMultiverseForkAndBranchIsolation() {
    EngineConfig cfg{};
    cfg.keyframeInterval = 1000U;
    cfg.maxKeyframesPerBranch = 32U;

    SimulationEngine engine(cfg, syntheticLayer0TickHook);

    SimulationEngine controlEngine({}, syntheticLayer0TickHook);
    UniverseState controlPrime = UniverseState::create(0xD42C0FFEE0001ULL, 1.0 / 64.0, 0U);
    REQUIRE(controlEngine.stepTicks(controlPrime, 10000ULL) == EngineStatus::Ok);

    UniverseState prime = UniverseState::create(0xD42C0FFEE0001ULL, 1.0 / 64.0, 0U);
    REQUIRE(engine.stepTicks(prime, 5000ULL) == EngineStatus::Ok);

    const UniverseState primeAtFork = prime;
    UniverseState realityA{};
    UniverseState realityB{};
    REQUIRE(SimulationEngine::forkReality(prime, 1U, 0xAAAAULL, realityA) == EngineStatus::Ok);
    REQUIRE(SimulationEngine::forkReality(prime, 2U, 0xAAABULL, realityB) == EngineStatus::Ok);

    UniverseState badBranch = realityA;
    REQUIRE(SimulationEngine::forkReality(prime, 0U, 0x1234ULL, badBranch) == EngineStatus::TimelineCollision);
    REQUIRE(badBranch.bitEquals(realityA));

    REQUIRE(prime.bitEquals(primeAtFork));
    REQUIRE(realityA.branchId == 1U && realityB.branchId == 2U);
    REQUIRE(realityA.clock.currentTick() == 5000ULL);
    REQUIRE(realityB.clock.currentTick() == 5000ULL);

    REQUIRE(engine.stepTicks(prime, 5000ULL) == EngineStatus::Ok);
    REQUIRE(engine.stepTicks(realityA, 1250ULL) == EngineStatus::Ok);
    const UniverseState realityAAt6250 = realityA;
    REQUIRE(engine.stepTicks(realityA, 3750ULL) == EngineStatus::Ok);
    REQUIRE(engine.stepTicks(realityB, 5000ULL) == EngineStatus::Ok);

    REQUIRE(prime.bitEquals(controlPrime));

    const std::uint64_t hashPrime = SimulationEngine::computeStateHash(prime);
    const std::uint64_t hashA     = SimulationEngine::computeStateHash(realityA);
    const std::uint64_t hashB     = SimulationEngine::computeStateHash(realityB);
    REQUIRE(hashPrime != hashA && hashPrime != hashB && hashA != hashB);

    REQUIRE(engine.rewindToTick(realityA, 6250ULL) == EngineStatus::Ok);
    REQUIRE(realityA.bitEquals(realityAAt6250));

    const UniverseState beforeInvalidRewind = realityA;
    REQUIRE(engine.rewindToTick(realityA, 4999ULL) == EngineStatus::NoKeyframeAvailable);
    REQUIRE(realityA.bitEquals(beforeInvalidRewind));
}

void testEngineRealTimeLuciferAndInertiaIntegration() {
    constexpr Real kFixedDt = 1.0 / 64.0;
    const Vec3 initialPos{10.0, -20.0, 5.0};
    const Vec3 constantVel{3.5, -1.25, 8.0};

    Vec3 particlePos = initialPos;
    SimulationEngine engine({}, [&](UniverseState& /*s*/, Real dt) {
        particlePos += constantVel * dt;
    });

    UniverseState state = UniverseState::create(999ULL, kFixedDt, 0U);

    state.clock.pause();
    std::uint32_t ticksRun = 99U;
    REQUIRE(engine.updateRealTime(state, 1.0, &ticksRun) == EngineStatus::Ok);
    REQUIRE(ticksRun == 0U);
    REQUIRE(particlePos.isApproxEqual(initialPos, 0.0));

    state.clock.resume();
    REQUIRE(state.clock.setTimeScale(2.0));
    Tick totalTicks = 0U;
    for (int i = 0; i < 320; ++i) {
        std::uint32_t ran = 0U;
        REQUIRE(engine.updateRealTime(state, kFixedDt, &ran) == EngineStatus::Ok);
        REQUIRE(ran == 2U);
        totalTicks += ran;
    }
    REQUIRE(totalTicks == 640ULL);
    REQUIRE(state.clock.currentTick() == 640ULL);
    REQUIRE(state.clock.elapsedTime() == 10.0);

    const Vec3 expectedPos = initialPos + (constantVel * 10.0);
    REQUIRE(particlePos.isApproxEqual(expectedPos, 1e-11));

    std::uint32_t spikeTicks = 0U;
    REQUIRE(engine.updateRealTime(state, 3600.0, &spikeTicks) == EngineStatus::Ok);
    REQUIRE(spikeTicks == 32U);
}

void testEngineAdversarialErrorsAndRollback() {
    SimulationEngine engine({}, syntheticLayer0TickHook);
    UniverseState invalidState = UniverseState::create(123ULL);
    invalidState.nextEntityId = 0U;
    REQUIRE(engine.stepOnce(invalidState) == EngineStatus::InvalidState);
    REQUIRE(engine.stepTicks(invalidState, 10U) == EngineStatus::InvalidState);
    REQUIRE(engine.updateRealTime(invalidState, 0.016) == EngineStatus::InvalidState);
    REQUIRE(engine.recordKeyframe(invalidState) == EngineStatus::InvalidState);
    REQUIRE(engine.rewindToTick(invalidState, 0U) == EngineStatus::InvalidState);
    REQUIRE(engine.fastForwardToTick(invalidState, 10U) == EngineStatus::InvalidState);

    UniverseState dummyOut{};
    REQUIRE(SimulationEngine::forkReality(invalidState, 1U, 1U, dummyOut) == EngineStatus::InvalidState);

    bool hookCalledOnOverflow = false;
    SimulationEngine overflowEngine({}, [&](UniverseState& /*s*/, Real /*dt*/) {
        hookCalledOnOverflow = true;
    });
    UniverseState atMaxTick = UniverseState::create(42ULL);
    atMaxTick.clock = Clock::atTick(std::numeric_limits<Tick>::max());
    REQUIRE(overflowEngine.stepOnce(atMaxTick) == EngineStatus::TickOverflow);
    REQUIRE(!hookCalledOnOverflow);
    REQUIRE(atMaxTick.clock.currentTick() == std::numeric_limits<Tick>::max());

    SimulationEngine corruptingEngine({}, [](UniverseState& s, Real /*dt*/) {
        s.nextEntityId = 0U;
    });
    UniverseState victim = UniverseState::create(55ULL);
    Tick executedBeforeFail = 99U;
    REQUIRE(corruptingEngine.stepTicks(victim, 10U, &executedBeforeFail) == EngineStatus::InvalidState);
    REQUIRE(executedBeforeFail == 0U);

    UniverseState normal = UniverseState::create(88ULL);
    REQUIRE(engine.stepTicks(normal, 50U) == EngineStatus::Ok);
    const UniverseState saved = normal;
    REQUIRE(engine.rewindToTick(normal, 51U) == EngineStatus::InvalidTargetTick);
    REQUIRE(engine.fastForwardToTick(normal, 49U) == EngineStatus::InvalidTargetTick);
    REQUIRE(engine.rewindToTick(normal, 10U) == EngineStatus::NoKeyframeAvailable);
    REQUIRE(normal.bitEquals(saved));
}

} // namespace

void runSimulationEngineTests() {
    testEngine100kDeterminismAndHibernateRebootProof();
    testEngineKeyframeTimeTravelAndRetention();
    testEngineMultiverseForkAndBranchIsolation();
    testEngineRealTimeLuciferAndInertiaIntegration();
    testEngineAdversarialErrorsAndRollback();
}

} // namespace demiurge::test