#include "core/CoreTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/core/DeterministicRNG.hpp"
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>

namespace demiurge::test {

// --- Compile-Time Contracts: Subtask 0.3 (DeterministicRNG) ---
static_assert(sizeof(DeterministicRNG) == 32, "DeterministicRNG must remain exactly 32 bytes.");
static_assert(alignof(DeterministicRNG) == alignof(std::uint64_t), "DeterministicRNG alignment mismatch.");
static_assert(std::is_trivially_copyable_v<DeterministicRNG>, "DeterministicRNG must be trivially copyable.");
static_assert(std::is_standard_layout_v<DeterministicRNG>, "DeterministicRNG must have standard memory layout.");
constexpr DeterministicRNG::StateArray kZeroSeedRngState = DeterministicRNG{0U}.state();
static_assert(kZeroSeedRngState != DeterministicRNG::StateArray{0U, 0U, 0U, 0U},
              "Seed 0 must never produce the all-zero absorbing state.");

namespace {

void testRngScramblerFormulaAndStateProtection() {
    DeterministicRNG rng(42ULL);
    const DeterministicRNG::StateArray before = rng.state();
    const std::uint64_t expectedOut = std::rotl(before[0] + before[3], 23) + before[0];
    REQUIRE(rng.nextU64() == expectedOut);

    const DeterministicRNG::StateArray savedState = rng.state();
    REQUIRE(!rng.restoreState({0U, 0U, 0U, 0U}));
    REQUIRE(rng.state() == savedState);

    const DeterministicRNG::StateArray customState = {1U, 2U, 3U, 4U};
    REQUIRE(rng.restoreState(customState));
    REQUIRE(rng.state() == customState);
}

void testRngBinarySnapshotAndMidStreamResume() {
    DeterministicRNG original(0x13579BDF2468ACE0ULL);
    for (int i = 0; i < 1234; ++i) (void)original.nextU64();

    std::byte buffer[sizeof(DeterministicRNG)]{};
    std::memcpy(buffer, &original, sizeof(DeterministicRNG));
    alignas(DeterministicRNG) std::byte dirtyStorage[sizeof(DeterministicRNG)];
    std::memset(dirtyStorage, 0xAA, sizeof(dirtyStorage));
    std::memcpy(dirtyStorage, buffer, sizeof(DeterministicRNG));

    DeterministicRNG restored;
    std::memcpy(&restored, dirtyStorage, sizeof(DeterministicRNG));
    REQUIRE(std::memcmp(&original, &restored, sizeof(DeterministicRNG)) == 0);

    for (int i = 0; i < 10000; ++i) {
        REQUIRE(original.nextU64() == restored.nextU64());
        REQUIRE(original.nextUnitReal() == restored.nextUnitReal());
    }
}

void testRngDeterminismAndSeedAvalanche() {
    DeterministicRNG a(0ULL), b(0ULL), c(1ULL);
    std::size_t totalDifferingBits = 0U;
    constexpr std::size_t kSamples = 4096U;
    for (std::size_t i = 0U; i < kSamples; ++i) {
        const std::uint64_t valA = a.nextU64();
        const std::uint64_t valB = b.nextU64();
        const std::uint64_t valC = c.nextU64();
        REQUIRE(valA == valB);
        REQUIRE(valA != valC);
        totalDifferingBits += static_cast<std::size_t>(std::popcount(valA ^ valC));
    }
    const Real avgFlippedBits = static_cast<Real>(totalDifferingBits) / static_cast<Real>(kSamples);
    REQUIRE(avgFlippedBits > 31.0 && avgFlippedBits < 33.0);
}

void testRngMultiverseForkAndJumpIsolation() {
    DeterministicRNG parent(0x9988776655443322ULL);
    for (int i = 0; i < 500; ++i) (void)parent.nextU64();

    const DeterministicRNG parentBeforeFork = parent;
    DeterministicRNG realityA = parent.fork(100ULL);
    DeterministicRNG realityB = parent.fork(101ULL);
    DeterministicRNG realityAClone = parent.fork(100ULL);

    REQUIRE(std::memcmp(&parent, &parentBeforeFork, sizeof(DeterministicRNG)) == 0);
    REQUIRE(std::memcmp(&realityA, &realityAClone, sizeof(DeterministicRNG)) == 0);

    DeterministicRNG jumped = parent;
    jumped.jump();
    DeterministicRNG longJumped = parent;
    longJumped.longJump();
    REQUIRE(std::memcmp(&parent, &jumped, sizeof(DeterministicRNG)) != 0);
    REQUIRE(std::memcmp(&jumped, &longJumped, sizeof(DeterministicRNG)) != 0);

    for (int i = 0; i < 5000; ++i) {
        const std::uint64_t p = parent.nextU64();
        const std::uint64_t rA = realityA.nextU64();
        const std::uint64_t rB = realityB.nextU64();
        const std::uint64_t j1 = jumped.nextU64();
        const std::uint64_t j2 = longJumped.nextU64();
        REQUIRE(rA == realityAClone.nextU64());
        REQUIRE(p != rA && p != rB && rA != rB);
        REQUIRE(p != j1 && p != j2 && j1 != j2);
    }
}

void testRngIntegerBoundsAndUniformity() {
    DeterministicRNG rng(0xA1B2C3D4E5F60718ULL);
    REQUIRE(rng.nextU64Bounded(0U) == 0U);
    REQUIRE(rng.nextU64Bounded(1U) == 0U);
    REQUIRE(rng.nextInt(7, 7) == 7);
    REQUIRE(rng.nextInt(10, 5) == 10);

    constexpr std::int64_t kMin64 = std::numeric_limits<std::int64_t>::min();
    constexpr std::int64_t kMax64 = std::numeric_limits<std::int64_t>::max();
    bool sawNegative = false, sawPositive = false;
    for (int i = 0; i < 2000; ++i) {
        const std::int64_t full = rng.nextInt(kMin64, kMax64);
        if (full < 0) sawNegative = true;
        if (full > 0) sawPositive = true;
        const std::int64_t nearMin = rng.nextInt(kMin64, kMin64 + 2);
        REQUIRE(nearMin >= kMin64 && nearMin <= kMin64 + 2);
        const std::int64_t nearMax = rng.nextInt(kMax64 - 2, kMax64);
        REQUIRE(nearMax >= kMax64 - 2 && nearMax <= kMax64);
    }
    REQUIRE(sawNegative && sawPositive);

    constexpr std::size_t kSamples = 100000U;
    std::array<std::size_t, 10> boundedBins{}, signedBins{};
    for (std::size_t i = 0U; i < kSamples; ++i) {
        const std::uint64_t b = rng.nextU64Bounded(10U);
        REQUIRE(b < 10U);
        ++boundedBins[static_cast<std::size_t>(b)];
        const std::int64_t s = rng.nextInt(-5, 4);
        REQUIRE(s >= -5 && s <= 4);
        ++signedBins[static_cast<std::size_t>(s + 5)];
    }
    REQUIRE(computeChiSquared(boundedBins, kSamples) < 35.0);
    REQUIRE(computeChiSquared(signedBins, kSamples) < 35.0);
}

void testRngRealAndBoolDistributions() {
    DeterministicRNG rng(0x55AA33CC11EE7722ULL);
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    constexpr std::size_t kSamples = 100000U;
    std::array<std::size_t, 10> unitBins{};
    Real sum = 0.0, sumSq = 0.0;
    for (std::size_t i = 0U; i < kSamples; ++i) {
        const Real u = rng.nextUnitReal();
        REQUIRE(std::isfinite(u) && u >= 0.0 && u < 1.0);
        sum += u;
        sumSq += u * u;
        const std::size_t bin = static_cast<std::size_t>(u * 10.0);
        REQUIRE(bin < 10U);
        ++unitBins[bin];
    }
    const Real mean = sum / static_cast<Real>(kSamples);
    const Real variance = (sumSq / static_cast<Real>(kSamples)) - (mean * mean);
    REQUIRE(std::abs(mean - 0.5) < 0.006);
    REQUIRE(std::abs(variance - (1.0 / 12.0)) < 0.003);
    REQUIRE(computeChiSquared(unitBins, kSamples) < 35.0);

    REQUIRE(rng.nextReal(7.5, 7.5) == 7.5);
    REQUIRE(std::isnan(rng.nextReal(10.0, 5.0)));
    REQUIRE(std::isnan(rng.nextReal(nan, 1.0)));
    REQUIRE(std::isnan(rng.nextReal(0.0, inf)));
    REQUIRE(std::isnan(rng.nextReal(-inf, 0.0)));

    for (int i = 0; i < 5000; ++i) {
        const Real normal = rng.nextReal(-50.0, 25.0);
        REQUIRE(std::isfinite(normal) && normal >= -50.0 && normal < 25.0);
        const Real huge = rng.nextReal(-1e308, 1e308);
        REQUIRE(std::isfinite(huge) && huge >= -1e308 && huge < 1e308);
    }

    for (int i = 0; i < 500; ++i) {
        REQUIRE(!rng.nextBool(0.0));
        REQUIRE(!rng.nextBool(-0.5));
        REQUIRE(!rng.nextBool(nan));
        REQUIRE(!rng.nextBool(inf));
        REQUIRE(!rng.nextBool(-inf));
        REQUIRE(rng.nextBool(1.0));
        REQUIRE(rng.nextBool(2.5));
    }

    std::size_t trueCount = 0U;
    constexpr std::size_t kBoolTrials = 50000U;
    for (std::size_t i = 0U; i < kBoolTrials; ++i) {
        if (rng.nextBool(0.3)) ++trueCount;
    }
    const Real trueRatio = static_cast<Real>(trueCount) / static_cast<Real>(kBoolTrials);
    REQUIRE(std::abs(trueRatio - 0.3) < 0.015);
}

void testRngIsotropicUnitSphere() {
    DeterministicRNG rng(0xFEEDFACECAFEBEEFULL);
    constexpr std::size_t kSamples = 50000U;
    std::array<std::size_t, 8> octantCounts{};
    Vec3 sumVec{0.0, 0.0, 0.0};

    for (std::size_t i = 0U; i < kSamples; ++i) {
        const Vec3 dir = rng.nextUnitVec3();
        REQUIRE(dir.isFinite());
        REQUIRE(std::abs(dir.length() - 1.0) <= 1e-13);
        sumVec += dir;
        const std::size_t octant =
            (dir.x >= 0.0 ? std::size_t{1} : std::size_t{0}) |
            (dir.y >= 0.0 ? std::size_t{2} : std::size_t{0}) |
            (dir.z >= 0.0 ? std::size_t{4} : std::size_t{0});
        ++octantCounts[octant];
    }

    const Vec3 meanVec = sumVec / static_cast<Real>(kSamples);
    REQUIRE(std::abs(meanVec.x) < 0.02);
    REQUIRE(std::abs(meanVec.y) < 0.02);
    REQUIRE(std::abs(meanVec.z) < 0.02);
    REQUIRE(computeChiSquared(octantCounts, kSamples) < 30.0);
}

} // namespace

void runDeterministicRngTests() {
    testRngScramblerFormulaAndStateProtection();
    testRngBinarySnapshotAndMidStreamResume();
    testRngDeterminismAndSeedAvalanche();
    testRngMultiverseForkAndJumpIsolation();
    testRngIntegerBoundsAndUniformity();
    testRngRealAndBoolDistributions();
    testRngIsotropicUnitSphere();
}

} // namespace demiurge::test