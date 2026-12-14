#include "physics/PhysicsTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/physics/PhysicsConstants.hpp"
#include "demiurge/physics/PhysicsDiagnostics.hpp"
#include "demiurge/physics/PhysicsSerializer.hpp"
#include "demiurge/physics/PhysicsSystem.hpp"
#include "demiurge/physics/PhysicsWorld.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <system_error>

namespace demiurge::test {

namespace {

// Gate 1 (Blueprint Mandatory): 1,000,000-Tick Closed 2-Body Elliptical Kepler Orbit
// + Multi-Body Gravity+Coulomb+LJ Energy Conservation (relative drift strictly <= 0.01% = 1e-4).
void testGate1MillionTickEnergyConservation() {
    // --- Part A: 1,000,000-tick eccentric 2-body elliptical Kepler orbit ---
    PhysicsConstants keplerConst{};
    keplerConst.gravitationalConstant = 1.0;
    keplerConst.gravitySoftening = 1e-6;
    keplerConst.speedOfLight = 1000.0;
    keplerConst.setGravityEnabled(true);
    keplerConst.setElectromagnetismEnabled(false);
    keplerConst.setLennardJonesEnabled(false);
    keplerConst.setSpeedLimitEnabled(true);

    // Eccentric binary orbit in center-of-mass frame (e = 0.5, semi-major axis a = 2.0, periapsis r_p = 1.0).
    // v_rel at periapsis = sqrt(G * (m1 + m2) * (1 + e) / r_p) = sqrt(4 * 1.5 / 1.0) = sqrt(6.0).
    constexpr Real dt = 0.005;
    constexpr Tick kMillionTicks = 1000000ULL;
    const Real m1 = 3.0;
    const Real m2 = 1.0;
    const Real M = m1 + m2;
    const Real rPeri = 1.0;
    const Real vRel = std::sqrt((keplerConst.gravitationalConstant * M * 1.5) / rPeri);

    PhysicsWorld keplerWorld = PhysicsWorld::create(0x1000000ULL, keplerConst, dt, 0U);
    REQUIRE(keplerWorld.spawnParticle({
        .position = {-rPeri * (m2 / M), 0.0, 0.0},
        .velocity = {0.0, -vRel * (m2 / M), 0.0},
        .mass = m1
    }) == 1U);
    REQUIRE(keplerWorld.spawnParticle({
        .position = {+rPeri * (m1 / M), 0.0, 0.0},
        .velocity = {0.0, +vRel * (m1 / M), 0.0},
        .mass = m2
    }) == 2U);

    PhysicsSystem keplerSys;
    REQUIRE(keplerSys.primeAccelerations(keplerWorld) == PhysicsStatus::Ok);

    const Real E0 = keplerSys.computeTotalEnergy(keplerWorld);
    const PhysicsMetrics m0 = PhysicsDiagnostics::computeMetrics(keplerWorld.particles);
    REQUIRE(E0 < 0.0); // Bound elliptical orbit

    Real maxRelEnergyDrift = 0.0;
    Real minSep = 1e9;
    Real maxSep = 0.0;

    for (Tick t = 0U; t < kMillionTicks; ++t) {
        if (keplerSys.stepOnce(keplerWorld) != PhysicsStatus::Ok) {
            REQUIRE(false);
            break;
        }
        // Sample conservation and orbital eccentricity every 10,000 ticks
        if ((t % 10000ULL) == 9999ULL) {
            const Real E = keplerSys.computeTotalEnergy(keplerWorld);
            const Real drift = PhysicsDiagnostics::relativeEnergyDrift(E, E0);
            if (drift > maxRelEnergyDrift) {
                maxRelEnergyDrift = drift;
            }
            const Real sep = (keplerWorld.particles.positions[1] - keplerWorld.particles.positions[0]).length();
            minSep = std::min(minSep, sep);
            maxSep = std::max(maxSep, sep);
        }
    }

    REQUIRE(keplerWorld.core.clock.currentTick() == kMillionTicks);
    const Real EFinal = keplerSys.computeTotalEnergy(keplerWorld);
    const Real finalRelDrift = PhysicsDiagnostics::relativeEnergyDrift(EFinal, E0);
    const PhysicsMetrics mFinal = PhysicsDiagnostics::computeMetrics(keplerWorld.particles);

    // Mandatory Blueprint Gate: +-0.01% (1e-4) energy stability across 1,000,000 ticks
    REQUIRE(maxRelEnergyDrift <= 1e-4);
    REQUIRE(finalRelDrift <= 1e-4);

    // Confirm genuine eccentric elliptical motion (r varies between ~1.0 and ~3.0)
    REQUIRE(minSep < 1.2 && maxSep > 2.8);

    // Linear & angular momentum conservation across 1,000,000 ticks
    REQUIRE(mFinal.linearMomentum.isApproxEqual(m0.linearMomentum, 1e-10));
    REQUIRE(mFinal.angularMomentum.isApproxEqual(m0.angularMomentum, 1e-10));
    REQUIRE(PhysicsDiagnostics::auditFiniteAndSpeedLimit(keplerWorld.particles, keplerConst).passed);

    // --- Part B: Closed multi-body Gravity + Coulomb + Shifted-Force LJ cluster (25,000 ticks) ---
    PhysicsConstants clusterConst{};
    clusterConst.gravitationalConstant = 0.25;
    clusterConst.coulombConstant = 0.15;
    clusterConst.gravitySoftening = 0.1;
    clusterConst.coulombSoftening = 0.1;
    clusterConst.ljEpsilon = 0.5;
    clusterConst.ljSigma = 1.0;
    clusterConst.ljCutoffRadius = 2.5;
    clusterConst.ljMinClampRadius = 0.5;
    clusterConst.spatialCellSize = 2.5;
    clusterConst.speedOfLight = 100.0;
    clusterConst.setGravityEnabled(true);
    clusterConst.setElectromagnetismEnabled(true);
    clusterConst.setLennardJonesEnabled(true);
    clusterConst.setSpeedLimitEnabled(true);

    PhysicsWorld cluster = PhysicsWorld::create(0xC1057E20ULL, clusterConst, 0.002, 0U);
    const Vec3 initPos[6] = {
        {-1.3,  0.0,  0.0}, {+1.3,  0.0,  0.0},
        { 0.0, -1.3,  0.0}, { 0.0, +1.3,  0.0},
        { 0.0,  0.0, -1.3}, { 0.0,  0.0, +1.3}
    };
    const Vec3 initVel[6] = {
        { 0.0, +0.3,  0.1}, { 0.0, -0.3, -0.1},
        {-0.2,  0.0, +0.2}, {+0.2,  0.0, -0.2},
        {+0.1, -0.2,  0.0}, {-0.1, +0.2,  0.0}
    };
    const Real initCharge[6] = {+1.0, -1.0, +0.5, -0.5, +0.75, -0.75};

    for (int i = 0; i < 6; ++i) {
        REQUIRE(cluster.spawnParticle({
            .position = initPos[i],
            .velocity = initVel[i],
            .mass = 1.0 + (0.25 * static_cast<Real>(i % 3)),
            .charge = initCharge[i]
        }) != kInvalidEntityID);
    }

    PhysicsSystem clusterSys;
    REQUIRE(clusterSys.primeAccelerations(cluster) == PhysicsStatus::Ok);
    const Real clusterE0 = clusterSys.computeTotalEnergy(cluster);
    const PhysicsMetrics clusterM0 = PhysicsDiagnostics::computeMetrics(cluster.particles);

    REQUIRE(clusterSys.stepTicks(cluster, 25000ULL) == PhysicsStatus::Ok);

    const Real clusterEFinal = clusterSys.computeTotalEnergy(cluster);
    const PhysicsMetrics clusterMFinal = PhysicsDiagnostics::computeMetrics(cluster.particles);
    REQUIRE(PhysicsDiagnostics::relativeEnergyDrift(clusterEFinal, clusterE0) <= 1e-4);
    REQUIRE(clusterMFinal.linearMomentum.isApproxEqual(clusterM0.linearMomentum, 1e-10));
    REQUIRE(clusterMFinal.angularMomentum.isApproxEqual(clusterM0.angularMomentum, 1e-10));
}

// Gate 2 (Blueprint Mandatory): High-Density Colliding Torture Test
// Exact r = 0 overlaps, strong opposing/like charges, near-light-speed inward implosion -> zero NaN/Inf, |v| <= c.
void testGate2HighDensityNoExplosionTorture() {
    PhysicsConstants tortureConst{};
    tortureConst.gravitationalConstant = 25.0;
    tortureConst.coulombConstant = 50.0;
    tortureConst.speedOfLight = 40.0;
    tortureConst.gravitySoftening = 1e-3;
    tortureConst.coulombSoftening = 1e-3;
    tortureConst.ljEpsilon = 20.0;
    tortureConst.ljSigma = 1.0;
    tortureConst.ljCutoffRadius = 2.5;
    tortureConst.ljMinClampRadius = 0.5;
    tortureConst.spatialCellSize = 2.5;

    PhysicsWorld world = PhysicsWorld::create(0x702702E0ULL, tortureConst, 1.0 / 60.0, 0U);
    constexpr std::size_t kCount = 120U;
    world.particles.reserve(kCount);

    // 1. 20 particles stacked at exact (0, 0, 0) with strong opposing & like charges
    for (std::size_t i = 0U; i < 20U; ++i) {
        REQUIRE(world.spawnParticle({
            .position = {0.0, 0.0, 0.0},
            .velocity = world.core.rng.nextUnitVec3() * 39.0,
            .mass = 0.5 + static_cast<Real>(i % 5U),
            .charge = (i % 2U == 0U) ? +10.0 : -10.0
        }) != kInvalidEntityID);
    }

    // 2. 100 particles in an ultra-dense 0.6-radius sphere firing inward at near-light-speed
    for (std::size_t i = 0U; i < 100U; ++i) {
        const Vec3 dir = world.core.rng.nextUnitVec3();
        const Real radius = world.core.rng.nextReal(1e-6, 0.6);
        REQUIRE(world.spawnParticle({
            .position = dir * radius,
            .velocity = (-dir) * 38.0,
            .mass = world.core.rng.nextReal(0.2, 5.0),
            .charge = world.core.rng.nextReal(-8.0, 8.0)
        }) != kInvalidEntityID);
    }

    PhysicsSystem sys;
    sys.reserveSpatialWorkspace(kCount);

    for (Tick t = 0U; t < 200U; ++t) {
        REQUIRE(sys.stepOnce(world) == PhysicsStatus::Ok);
        const AuditResult audit =
            PhysicsDiagnostics::auditFiniteAndSpeedLimit(world.particles, world.constants);
        REQUIRE(audit.passed);
        REQUIRE(audit.reason == AuditFailureReason::None);
    }

    const PhysicsMetrics finalMetrics = PhysicsDiagnostics::computeMetrics(world.particles);
    REQUIRE(std::isfinite(finalMetrics.kineticEnergy));
    REQUIRE(std::isfinite(finalMetrics.kineticTemperature));
    REQUIRE(finalMetrics.maxSpeed <= tortureConst.speedOfLight);
    REQUIRE(world.isValid(true));
}

// Gate 3 & 4: Chaotic N-Body Bit-for-Bit Determinism, SSD Hibernate/Wake,
// Time-Travel Rewind, and Multiverse Fork Isolation.
void testGate3And4DeterminismHibernateTimeTravelAndMultiverse() {
    auto createChaoticUniverse = [](Seed seed, EntityID branchId) -> PhysicsWorld {
        PhysicsConstants c{};
        c.gravitationalConstant = 1.0;
        c.coulombConstant = 0.5;
        c.speedOfLight = 50.0;
        c.gravitySoftening = 0.05;
        c.coulombSoftening = 0.05;
        c.ljEpsilon = 1.0;
        c.ljSigma = 1.0;
        c.ljCutoffRadius = 2.5;
        c.ljMinClampRadius = 0.5;
        c.spatialCellSize = 2.5;

        PhysicsWorld w = PhysicsWorld::create(seed, c, 1.0 / 64.0, branchId);
        for (std::size_t i = 0U; i < 40U; ++i) {
            const Vec3 pos{
                w.core.rng.nextReal(-3.5, 3.5),
                w.core.rng.nextReal(-3.5, 3.5),
                w.core.rng.nextReal(-3.5, 3.5)
            };
            const Vec3 vel = w.core.rng.nextUnitVec3() * w.core.rng.nextReal(0.2, 2.5);
            REQUIRE(w.spawnParticle({
                .position = pos,
                .velocity = vel,
                .mass = w.core.rng.nextReal(0.5, 4.0),
                .charge = w.core.rng.nextReal(-2.0, 2.0),
                .spin = (i % 2U == 0U) ? 0.5 : -0.5,
                .speciesId = static_cast<std::uint32_t>(i % 4U)
            }) != kInvalidEntityID);
        }
        return w;
    };

    constexpr Seed kSeed = 0xD3A1026E00010006ULL;
    constexpr Tick kMidTick = 200ULL;
    constexpr Tick kEndTick = 400ULL;

    // 1. Uninterrupted control run (400 ticks) with bounded keyframes
    EngineConfig kfCfg{};
    kfCfg.keyframeInterval = 100U;
    kfCfg.maxKeyframesPerBranch = 4U;
    kfCfg.preserveEarliestKeyframe = true;

    PhysicsSystem primeSys(kfCfg);
    PhysicsWorld prime = createChaoticUniverse(kSeed, 0U);
    PhysicsWorld primeTruthAt137{};
    PhysicsWorld primeTruthAt200{};

    for (Tick t = 0U; t < kEndTick; ++t) {
        REQUIRE(primeSys.stepOnce(prime) == PhysicsStatus::Ok);
        if (prime.core.clock.currentTick() == 137ULL) primeTruthAt137 = prime;
        if (prime.core.clock.currentTick() == kMidTick) primeTruthAt200 = prime;
    }
    const PhysicsWorld primeTruthAt400 = prime;
    const std::uint64_t primeHash400 = PhysicsSystem::computeWorldHash(primeTruthAt400);

    // 2. Independent run must match bit-for-bit
    {
        PhysicsSystem cloneSys;
        PhysicsWorld clone = createChaoticUniverse(kSeed, 0U);
        REQUIRE(cloneSys.stepTicks(clone, kEndTick) == PhysicsStatus::Ok);
        REQUIRE(clone.bitEquals(primeTruthAt400));
        REQUIRE(PhysicsSystem::computeWorldHash(clone) == primeHash400);
    }

    // 3. SSD Hibernate at Tick 200 -> Destroy RAM -> Wake -> Finish to Tick 400
    const std::filesystem::path snapDir = resolveTestSnapshotDir();
    std::error_code ec;
    std::filesystem::create_directories(snapDir, ec);
    const std::filesystem::path snapPath = snapDir / "test_phase1_exit_gate.dmrg2";
    std::filesystem::remove(snapPath, ec);

    {
        PhysicsSystem halfSys;
        PhysicsWorld halfWorld = createChaoticUniverse(kSeed, 0U);
        REQUIRE(halfSys.stepTicks(halfWorld, kMidTick) == PhysicsStatus::Ok);
        REQUIRE(PhysicsSystem::hibernateToFile(halfWorld, snapPath) == WorldSerializeStatus::Ok);
    }

    {
        PhysicsWorld woken{};
        REQUIRE(PhysicsSystem::wakeFromFile(snapPath, woken) == WorldSerializeStatus::Ok);
        REQUIRE(woken.core.clock.currentTick() == kMidTick);

        PhysicsSystem resumeSys;
        REQUIRE(resumeSys.stepTicks(woken, kEndTick - kMidTick) == PhysicsStatus::Ok);
        REQUIRE(woken.bitEquals(primeTruthAt400));
        REQUIRE(PhysicsSystem::computeWorldHash(woken) == primeHash400);
    }
    std::filesystem::remove(snapPath, ec);

    // 4. Time-Travel Rewind of chaotic N-body world back to tick 137 matches historical state bit-for-bit
    REQUIRE(primeSys.rewindToTick(prime, 137ULL) == PhysicsStatus::Ok);
    REQUIRE(prime.bitEquals(primeTruthAt137));

    // 5. Multiverse Fork Isolation at Tick 200:
    // Fork Reality A and Reality B, inject a tiny Creator butterfly perturbation into Reality B,
    // and prove Prime still reaches the exact un-forked Tick 400 hash bit-for-bit.
    PhysicsSystem mvSys;
    PhysicsWorld primeForkRun = createChaoticUniverse(kSeed, 0U);
    REQUIRE(mvSys.stepTicks(primeForkRun, kMidTick) == PhysicsStatus::Ok);
    REQUIRE(primeForkRun.bitEquals(primeTruthAt200));

    PhysicsWorld realityA{};
    PhysicsWorld realityB{};
    REQUIRE(primeForkRun.forkReality(1U, 0xA001ULL, realityA) == EngineStatus::Ok);
    REQUIRE(primeForkRun.forkReality(2U, 0xB002ULL, realityB) == EngineStatus::Ok);

    // Butterfly perturbation in Reality B: tiny velocity nudge (1e-4) on particle 0
    realityB.particles.velocities[0].x += 1e-4;

    REQUIRE(mvSys.stepTicks(primeForkRun, kEndTick - kMidTick) == PhysicsStatus::Ok);
    REQUIRE(mvSys.stepTicks(realityA, kEndTick - kMidTick) == PhysicsStatus::Ok);
    REQUIRE(mvSys.stepTicks(realityB, kEndTick - kMidTick) == PhysicsStatus::Ok);

    REQUIRE(primeForkRun.bitEquals(primeTruthAt400));
    REQUIRE(realityA.particles.bitEquals(primeTruthAt400.particles));
    REQUIRE(!realityB.particles.bitEquals(primeTruthAt400.particles));
    REQUIRE(PhysicsSystem::computeWorldHash(realityA) != PhysicsSystem::computeWorldHash(realityB));
}

// Gate 5: Config-Driven Fine-Tuning Proof (zero C++ recompilation required)
void testGate5ConfigDrivenFineTuningProof() {
    const std::filesystem::path repoCfg = "config/universe_constants.json";
    if (std::filesystem::exists(repoCfg)) {
        PhysicsConstants repoConstants{};
        REQUIRE(PhysicsConstants::loadFromFile(repoCfg, repoConstants) == ConfigLoadStatus::Ok);
        REQUIRE(repoConstants.isValid());
    }

    const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
    const std::filesystem::path cfgWeak = tmpDir / "_demiurge_gate_weak_g.json";
    const std::filesystem::path cfgStrong = tmpDir / "_demiurge_gate_strong_g.json";

    {
        std::ofstream out(cfgWeak, std::ios::trunc);
        REQUIRE(out.is_open());
        out << R"({ "gravitationalConstant": 0.5, "ljEpsilon": 0.25, "enableElectromagnetism": false })";
    }
    {
        std::ofstream out(cfgStrong, std::ios::trunc);
        REQUIRE(out.is_open());
        out << R"({ "gravitationalConstant": 4.0, "ljEpsilon": 2.0, "enableElectromagnetism": false })";
    }

    PhysicsConstants cWeak{};
    PhysicsConstants cStrong{};
    REQUIRE(PhysicsConstants::loadFromFile(cfgWeak, cWeak) == ConfigLoadStatus::Ok);
    REQUIRE(PhysicsConstants::loadFromFile(cfgStrong, cStrong) == ConfigLoadStatus::Ok);

    auto runPairFromConfig = [](const PhysicsConstants& cfg) -> Real {
        PhysicsWorld w = PhysicsWorld::create(0xC0AF1600ULL, cfg, 1.0 / 64.0, 0U);
        REQUIRE(w.spawnParticle({.position = {-2.0, 0.0, 0.0}, .mass = 2.0}) == 1U);
        REQUIRE(w.spawnParticle({.position = {+2.0, 0.0, 0.0}, .mass = 2.0}) == 2U);
        PhysicsSystem sys;
        REQUIRE(sys.stepTicks(w, 64U) == PhysicsStatus::Ok);
        return (w.particles.positions[1] - w.particles.positions[0]).length();
    };

    const Real distWeak1 = runPairFromConfig(cWeak);
    const Real distWeak2 = runPairFromConfig(cWeak);
    const Real distStrong = runPairFromConfig(cStrong);

    REQUIRE(distWeak1 == distWeak2);
    REQUIRE(distStrong < distWeak1);

    std::error_code ec;
    std::filesystem::remove(cfgWeak, ec);
    std::filesystem::remove(cfgStrong, ec);
}

} // namespace

void runPhase1ExitGateTests() {
    testGate1MillionTickEnergyConservation();
    testGate2HighDensityNoExplosionTorture();
    testGate3And4DeterminismHibernateTimeTravelAndMultiverse();
    testGate5ConfigDrivenFineTuningProof();
}

} // namespace demiurge::test