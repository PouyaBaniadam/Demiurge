#include "core/CoreTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/core/Clock.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <type_traits>

namespace demiurge::test {

// --- Compile-Time Contracts: Subtask 0.2 (Clock) ---
static_assert(sizeof(Clock) == 48, "Clock must remain exactly 48 bytes with zero implicit padding.");
static_assert(alignof(Clock) == alignof(Real), "Clock alignment mismatch.");
static_assert(std::is_trivially_copyable_v<Clock>, "Clock must be trivially copyable for binary snapshots.");
static_assert(std::is_standard_layout_v<Clock>, "Clock must have standard memory layout.");
static_assert(Clock{}.currentTick() == 0U, "Default Clock must start at tick 0.");
static_assert(Clock{}.timeScale() == 1.0, "Default Clock timeScale must be 1.0.");
static_assert(!Clock{}.isPaused() && !Clock{}.isFrozen(), "Default Clock must not be paused or frozen.");

namespace {

void testClockBinarySnapshotAndZeroCanonicalization() {
    Clock original(1.0 / 64.0, 0.5, 500U);
    REQUIRE(original.advanceTicks(424242ULL) == 424242ULL);
    REQUIRE(original.setTimeScale(2.5));
    REQUIRE(original.accumulateRealTime(0.01) == 1U);
    original.pause();

    std::byte buffer[sizeof(Clock)]{};
    std::memcpy(buffer, &original, sizeof(Clock));
    alignas(Clock) std::byte dirtyStorage[sizeof(Clock)];
    std::memset(dirtyStorage, 0xAA, sizeof(dirtyStorage));
    std::memcpy(dirtyStorage, buffer, sizeof(Clock));
    Clock restored{};
    std::memcpy(&restored, dirtyStorage, sizeof(Clock));

    REQUIRE(std::memcmp(&original, &restored, sizeof(Clock)) == 0);
    REQUIRE(restored.currentTick() == 424242ULL);
    REQUIRE(restored.isPaused());
    REQUIRE(restored.timeScale() == 2.5);
    REQUIRE(isRelativelyClose(restored.accumulator(), 0.009375, 1e-14));

    Clock cPosZero{};
    Clock cNegZero{};
    REQUIRE(cPosZero.setTimeScale(+0.0));
    REQUIRE(cNegZero.setTimeScale(-0.0));
    REQUIRE(std::memcmp(&cPosZero, &cNegZero, sizeof(Clock)) == 0);
}

void testClockSanitizationAndRejection() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    const Clock badZero(0.0, 0.0, 0U);
    REQUIRE(badZero.fixedDt() == kDefaultFixedDt);
    REQUIRE(badZero.maxFrameDt() == kDefaultMaxFrameDt);
    REQUIRE(badZero.maxTicksPerUpdate() == kDefaultMaxTicksPerUpdate);

    const Clock badNeg(-0.01, -5.0, 0U);
    REQUIRE(badNeg.fixedDt() == kDefaultFixedDt);
    REQUIRE(badNeg.maxFrameDt() == kDefaultMaxFrameDt);

    const Clock badSubMin(1e-20, nan, 10U);
    REQUIRE(badSubMin.fixedDt() == kDefaultFixedDt);
    REQUIRE(badSubMin.maxFrameDt() == kDefaultMaxFrameDt);
    REQUIRE(badSubMin.maxTicksPerUpdate() == 10U);

    const Clock badOverMax(1e200, inf, 50U);
    REQUIRE(badOverMax.fixedDt() == kDefaultFixedDt);
    REQUIRE(badOverMax.maxFrameDt() == kDefaultMaxFrameDt);

    const Clock badNan(nan, -inf, 1U);
    REQUIRE(badNan.fixedDt() == kDefaultFixedDt);
    REQUIRE(badNan.maxFrameDt() == kDefaultMaxFrameDt);

    Clock clock(0.05, 0.5, 200U);
    REQUIRE(clock.setTimeScale(3.0));
    REQUIRE(!clock.setTimeScale(-0.0001));
    REQUIRE(!clock.setTimeScale(-100.0));
    REQUIRE(!clock.setTimeScale(nan));
    REQUIRE(!clock.setTimeScale(inf));
    REQUIRE(!clock.setTimeScale(-inf));
    REQUIRE(clock.timeScale() == 3.0);

    REQUIRE(!clock.setMaxFrameDt(0.0));
    REQUIRE(!clock.setMaxFrameDt(-1.0));
    REQUIRE(!clock.setMaxFrameDt(nan));
    REQUIRE(!clock.setMaxFrameDt(inf));
    REQUIRE(clock.maxFrameDt() == 0.5);

    REQUIRE(!clock.setMaxTicksPerUpdate(0U));
    REQUIRE(clock.maxTicksPerUpdate() == 200U);
}

void testClockZeroDriftAndOverflowGuards() {
    Clock clock(0.1);
    REQUIRE(clock.advanceTicks(10000000ULL) == 10000000ULL);
    REQUIRE(clock.currentTick() == 10000000ULL);
    REQUIRE(clock.elapsedTime() == static_cast<Real>(10000000ULL) * static_cast<Real>(0.1));
    REQUIRE(std::abs(clock.elapsedTime() - 1000000.0) <= 1e-9);

    const Tick maxTick = std::numeric_limits<Tick>::max();
    Clock nearMax = Clock::atTick(maxTick - 2ULL);
    REQUIRE(nearMax.stepTick());
    REQUIRE(nearMax.currentTick() == maxTick - 1ULL);
    REQUIRE(nearMax.stepTick());
    REQUIRE(nearMax.currentTick() == maxTick);
    REQUIRE(!nearMax.stepTick());
    REQUIRE(nearMax.currentTick() == maxTick);

    Clock nearMaxBatch = Clock::atTick(maxTick - 5ULL);
    REQUIRE(nearMaxBatch.advanceTicks(100ULL) == 5ULL);
    REQUIRE(nearMaxBatch.currentTick() == maxTick);
    REQUIRE(nearMaxBatch.advanceTicks(1ULL) == 0ULL);
}

void testClockLuciferControlsAndLocalDilation() {
    Clock clock(1.0 / 64.0);
    REQUIRE(clock.setTimeScale(0.0));
    REQUIRE(clock.isFrozen());
    REQUIRE(!clock.isPaused());
    REQUIRE(clock.accumulateRealTime(10.0) == 0U);
    REQUIRE(clock.accumulator() == 0.0);
    REQUIRE(clock.currentTick() == 0U);

    REQUIRE(clock.setTimeScale(4.0));
    REQUIRE(!clock.isFrozen());
    clock.pause();
    REQUIRE(clock.isPaused());
    REQUIRE(clock.isFrozen());
    REQUIRE(clock.accumulateRealTime(1.0) == 0U);
    REQUIRE(clock.accumulator() == 0.0);

    clock.resume();
    REQUIRE(!clock.isPaused());
    REQUIRE(!clock.isFrozen());
    REQUIRE(clock.timeScale() == 4.0);
    REQUIRE(clock.accumulateRealTime(1.0 / 64.0) == 4U);

    clock.togglePause();
    REQUIRE(clock.isPaused());
    clock.togglePause();
    REQUIRE(!clock.isPaused());

    Clock slowClock(1.0 / 16.0);
    REQUIRE(slowClock.setTimeScale(0.25));
    REQUIRE(slowClock.accumulateRealTime(1.0 / 16.0) == 0U);
    REQUIRE(isRelativelyClose(slowClock.interpolationAlpha(), 0.25, 1e-14));
    REQUIRE(slowClock.accumulateRealTime(1.0 / 16.0) == 0U);
    REQUIRE(isRelativelyClose(slowClock.interpolationAlpha(), 0.50, 1e-14));
    REQUIRE(slowClock.accumulateRealTime(1.0 / 16.0) == 0U);
    REQUIRE(isRelativelyClose(slowClock.interpolationAlpha(), 0.75, 1e-14));
    REQUIRE(slowClock.accumulateRealTime(1.0 / 16.0) == 1U);
    REQUIRE(slowClock.interpolationAlpha() == 0.0);

    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();
    REQUIRE(clock.computeLocalDt(0.0) == 0.0);
    REQUIRE(clock.computeLocalDt(-0.0) == 0.0);
    REQUIRE(isRelativelyClose(clock.computeLocalDt(0.5), clock.fixedDt() * 0.5, 1e-14));
    REQUIRE(isRelativelyClose(clock.computeLocalDt(2.0), clock.fixedDt() * 2.0, 1e-14));
    REQUIRE(clock.computeLocalDt(-1.0) == 0.0);
    REQUIRE(clock.computeLocalDt(nan) == 0.0);
    REQUIRE(clock.computeLocalDt(inf) == 0.0);
    REQUIRE(clock.computeLocalDt(-inf) == 0.0);

    const Clock cosmicClock(1e50);
    REQUIRE(cosmicClock.computeLocalDt(1e300) == 0.0);
}

void testClockSpiralOfDeathAndExtremeOverflow() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();
    Clock clock(1.0 / 64.0, 0.25, 1000U);
    REQUIRE(clock.accumulateRealTime(3600.0) == 16U);
    REQUIRE(clock.accumulator() == 0.0);

    REQUIRE(clock.accumulateRealTime(1.0 / 128.0) == 0U);
    const Real savedAccum = clock.accumulator();
    REQUIRE(clock.accumulateRealTime(0.0) == 0U);
    REQUIRE(clock.accumulateRealTime(-0.5) == 0U);
    REQUIRE(clock.accumulateRealTime(nan) == 0U);
    REQUIRE(clock.accumulateRealTime(inf) == 0U);
    REQUIRE(clock.accumulateRealTime(-inf) == 0U);
    REQUIRE(clock.accumulator() == savedAccum);

    REQUIRE(clock.setMaxFrameDt(10.0));
    REQUIRE(clock.setMaxTicksPerUpdate(250U));
    REQUIRE(clock.setTimeScale(1e308));
    REQUIRE(clock.accumulateRealTime(10.0) == 250U);
    REQUIRE(std::isfinite(clock.accumulator()));
    REQUIRE(clock.accumulator() == 0.0);
    REQUIRE(clock.interpolationAlpha() == 0.0);

    REQUIRE(clock.setTimeScale(1.0));
    REQUIRE(clock.accumulateRealTime(1.0 / 128.0) == 0U);
    REQUIRE(isRelativelyClose(clock.interpolationAlpha(), 0.5, 1e-14));
}

void testClockDeterminismAcrossFrameRatesAndScales() {
    constexpr Real dt = 1.0 / 64.0;
    constexpr Tick expectedTicks = 6400ULL;

    Clock headless(dt);
    REQUIRE(headless.advanceTicks(expectedTicks) == expectedTicks);

    Clock realTime128(dt);
    for (int i = 0; i < 12800; ++i) {
        const std::uint32_t pending = realTime128.accumulateRealTime(1.0 / 128.0);
        for (std::uint32_t s = 0U; s < pending; ++s) REQUIRE(realTime128.stepTick());
    }

    Clock fastForward(dt);
    REQUIRE(fastForward.setTimeScale(4.0));
    for (int i = 0; i < 6400; ++i) {
        const std::uint32_t pending = fastForward.accumulateRealTime(1.0 / 256.0);
        for (std::uint32_t s = 0U; s < pending; ++s) REQUIRE(fastForward.stepTick());
    }

    Clock slowMo(dt);
    REQUIRE(slowMo.setTimeScale(0.25));
    for (int i = 0; i < 51200; ++i) {
        const std::uint32_t pending = slowMo.accumulateRealTime(1.0 / 128.0);
        for (std::uint32_t s = 0U; s < pending; ++s) REQUIRE(slowMo.stepTick());
    }

    REQUIRE(headless.currentTick() == expectedTicks);
    REQUIRE(realTime128.currentTick() == expectedTicks);
    REQUIRE(fastForward.currentTick() == expectedTicks);
    REQUIRE(slowMo.currentTick() == expectedTicks);
    REQUIRE(headless.elapsedTime() == 100.0);
    REQUIRE(realTime128.elapsedTime() == headless.elapsedTime());
    REQUIRE(fastForward.elapsedTime() == headless.elapsedTime());
    REQUIRE(slowMo.elapsedTime() == headless.elapsedTime());
    REQUIRE(realTime128.accumulator() == 0.0);
    REQUIRE(fastForward.accumulator() == 0.0);
    REQUIRE(slowMo.accumulator() == 0.0);
}

void testClockDeterministicFuzz() {
    std::mt19937_64 rng(0xC10C4B00B1E51234ULL);
    std::uniform_real_distribution<Real> frameDist(0.0001, 0.4);
    std::uniform_real_distribution<Real> scaleDist(0.0, 25.0);
    std::uniform_int_distribution<int> eventDist(0, 19);

    Clock clock(1.0 / 60.0, 0.25, 120U);
    Tick previousTick = 0U;
    for (int i = 0; i < 20000; ++i) {
        const int event = eventDist(rng);
        if (event == 0) clock.togglePause();
        else if (event == 1) REQUIRE(clock.setTimeScale(scaleDist(rng)));
        else if (event == 2) REQUIRE(clock.setTimeScale(0.0));

        const Real rawFrame = (event == 3) ? 1000.0 : frameDist(rng);
        const std::uint32_t pending = clock.accumulateRealTime(rawFrame);
        REQUIRE(pending <= clock.maxTicksPerUpdate());
        if (clock.isFrozen()) REQUIRE(pending == 0U);
        REQUIRE(std::isfinite(clock.accumulator()));
        REQUIRE(clock.accumulator() >= 0.0);
        REQUIRE(clock.accumulator() < clock.fixedDt());

        const Real alpha = clock.interpolationAlpha();
        REQUIRE(std::isfinite(alpha));
        REQUIRE(alpha >= 0.0 && alpha <= 1.0);

        const Tick advanced = clock.advanceTicks(pending);
        REQUIRE(advanced == pending);
        REQUIRE(clock.currentTick() >= previousTick);
        previousTick = clock.currentTick();
    }
}

} // namespace

void runClockTests() {
    testClockBinarySnapshotAndZeroCanonicalization();
    testClockSanitizationAndRejection();
    testClockZeroDriftAndOverflowGuards();
    testClockLuciferControlsAndLocalDilation();
    testClockSpiralOfDeathAndExtremeOverflow();
    testClockDeterminismAcrossFrameRatesAndScales();
    testClockDeterministicFuzz();
}

} // namespace demiurge::test