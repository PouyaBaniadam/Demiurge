#include "physics/PhysicsTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/physics/SpatialHashGrid.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <utility>
#include <vector>

namespace demiurge::test {

namespace {

void testExactBruteForcePairAndForceEquivalence() {
    // 800 randomized 3D particles across negative/positive coords, cell boundaries, and dense clusters.
    std::mt19937_64 rng(0x5A11A14A54001400ULL);
    std::uniform_real_distribution<Real> boxDist(-15.0, 15.0);
    std::uniform_real_distribution<Real> clusterDist(-0.8, 0.8);

    ParticlePool poolBrute{};
    constexpr std::size_t kCount = 800U;
    poolBrute.reserve(kCount);

    for (std::size_t i = 0U; i < kCount; ++i) {
        Vec3 pos{};
        if (i < 600U) {
            pos = {boxDist(rng), boxDist(rng), boxDist(rng)};
        } else if (i < 750U) {
            // Dense cluster straddling the negative/positive origin boundary
            pos = {clusterDist(rng), clusterDist(rng), clusterDist(rng)};
        } else if (i < 790U) {
            // Exact cell boundary positions (multiples of cellSize = 2.5)
            const Real bx = static_cast<Real>((static_cast<int>(i % 5U) - 2)) * 2.5;
            const Real by = static_cast<Real>((static_cast<int>((i / 5U) % 5U) - 2)) * 2.5;
            pos = {bx, by, (i % 2U == 0U) ? -1e-12 : +1e-12};
        } else {
            // Exact coincident overlaps
            pos = {-2.5, 5.0, 0.0};
        }

        REQUIRE(poolBrute.addParticle(static_cast<EntityID>(i + 1U), {
            .position = pos,
            .mass = 1.0
        }));
    }

    ParticlePool poolGrid = poolBrute;

    PhysicsConstants constants{};
    constants.setGravityEnabled(false);
    constants.setElectromagnetismEnabled(false);
    constants.setLennardJonesEnabled(true);
    constants.ljEpsilon = 1.5;
    constants.ljSigma = 1.0;
    constants.ljCutoffRadius = 2.5;
    constants.ljMinClampRadius = 0.5;
    constants.spatialCellSize = 2.5;

    // 1. Collect exact brute-force pairs (i < j, distSq < cutoffSq)
    const Real cutoffSq = constants.ljCutoffRadius * constants.ljCutoffRadius;
    std::vector<std::pair<std::size_t, std::size_t>> brutePairs;
    for (std::size_t i = 0U; i < kCount; ++i) {
        for (std::size_t j = i + 1U; j < kCount; ++j) {
            if ((poolBrute.positions[j] - poolBrute.positions[i]).lengthSquared() < cutoffSq) {
                brutePairs.emplace_back(i, j);
            }
        }
    }
    REQUIRE(!brutePairs.empty());

    // 2. Collect SpatialHashGrid pairs and prove 1-to-1 exact match (zero missed, zero duplicated)
    SpatialHashGrid grid;
    REQUIRE(grid.rebuild(poolGrid.positions, constants.spatialCellSize) == SpatialGridStatus::Ok);
    REQUIRE(grid.isBuilt() && grid.particleCount() == kCount);

    std::vector<std::pair<std::size_t, std::size_t>> gridPairs;
    gridPairs.reserve(brutePairs.size());
    REQUIRE(grid.forEachNeighborPair(poolGrid.positions, constants.ljCutoffRadius,
                                     [&](std::size_t i, std::size_t j) {
                                         REQUIRE(i < j);
                                         gridPairs.emplace_back(i, j);
                                     }) == SpatialGridStatus::Ok);

    REQUIRE(gridPairs.size() == brutePairs.size());

    std::vector<std::pair<std::size_t, std::size_t>> sortedGridPairs = gridPairs;
    std::sort(sortedGridPairs.begin(), sortedGridPairs.end());
    REQUIRE(sortedGridPairs == brutePairs);

    // 3. Also test multi-cell stencil (cutoffRadius = 2.5 > cellSize = 1.25 => stencilRadius = 2)
    REQUIRE(grid.rebuild(poolGrid.positions, 1.25) == SpatialGridStatus::Ok);
    std::vector<std::pair<std::size_t, std::size_t>> fineGridPairs;
    fineGridPairs.reserve(brutePairs.size());
    REQUIRE(grid.forEachNeighborPair(poolGrid.positions, constants.ljCutoffRadius,
                                     [&](std::size_t i, std::size_t j) {
                                         fineGridPairs.emplace_back(i, j);
                                     }) == SpatialGridStatus::Ok);
    std::sort(fineGridPairs.begin(), fineGridPairs.end());
    REQUIRE(fineGridPairs == brutePairs);

    // 4. Verify short-range LJ force arrays match brute force within 1e-12 relative error
    REQUIRE(ForceLaws::accumulateAllPairsBruteForce(poolBrute, constants, true) == ForceStatus::Ok);
    REQUIRE(grid.accumulateLennardJonesForces(poolGrid, constants) == ForceStatus::Ok);

    for (std::size_t i = 0U; i < kCount; ++i) {
        REQUIRE(poolGrid.forces[i].isFinite());
        REQUIRE(isRelativelyClose(poolGrid.forces[i].x, poolBrute.forces[i].x, 1e-12));
        REQUIRE(isRelativelyClose(poolGrid.forces[i].y, poolBrute.forces[i].y, 1e-12));
        REQUIRE(isRelativelyClose(poolGrid.forces[i].z, poolBrute.forces[i].z, 1e-12));
    }
}

void testDeterminismAndZeroSteadyStateAllocations() {
    std::mt19937_64 rng(0xDE7E20123456789AULL);
    std::uniform_real_distribution<Real> dist(-8.0, 8.0);

    ParticlePool poolA{};
    constexpr std::size_t kCount = 400U;
    for (std::size_t i = 0U; i < kCount; ++i) {
        REQUIRE(poolA.addParticle(static_cast<EntityID>(i + 1U), {
            .position = {dist(rng), dist(rng), dist(rng)},
            .mass = 1.0
        }));
    }
    ParticlePool poolB = poolA;

    PhysicsConstants constants{};
    constants.setGravityEnabled(false);
    constants.setElectromagnetismEnabled(false);
    constants.setLennardJonesEnabled(true);

    SpatialHashGrid gridA;
    SpatialHashGrid gridB;
    REQUIRE(gridA.rebuild(poolA.positions, constants.spatialCellSize) == SpatialGridStatus::Ok);
    REQUIRE(gridB.rebuild(poolB.positions, constants.spatialCellSize) == SpatialGridStatus::Ok);

    // Pair emission order MUST be 100% identical across independent grids
    std::vector<std::pair<std::size_t, std::size_t>> seqA;
    std::vector<std::pair<std::size_t, std::size_t>> seqB;
    REQUIRE(gridA.forEachNeighborPair(poolA.positions, constants.ljCutoffRadius,
                                      [&](std::size_t i, std::size_t j) { seqA.emplace_back(i, j); }) ==
            SpatialGridStatus::Ok);
    REQUIRE(gridB.forEachNeighborPair(poolB.positions, constants.ljCutoffRadius,
                                      [&](std::size_t i, std::size_t j) { seqB.emplace_back(i, j); }) ==
            SpatialGridStatus::Ok);
    REQUIRE(seqA == seqB);

    // Bit-for-bit identical force arrays
    REQUIRE(gridA.accumulateLennardJonesForces(poolA, constants) == ForceStatus::Ok);
    REQUIRE(gridB.accumulateLennardJonesForces(poolB, constants) == ForceStatus::Ok);
    REQUIRE(std::memcmp(poolA.forces.data(), poolB.forces.data(), kCount * sizeof(Vec3)) == 0);

    // Steady-state zero-reallocation proof across 25 consecutive rebuilds
    const std::size_t stableCap = gridA.sortedBufferCapacity();
    const std::size_t* stablePtr = gridA.sortedBufferDataPtr();
    const std::size_t stableBuckets = gridA.bucketCount();
    for (int tick = 0; tick < 25; ++tick) {
        REQUIRE(gridA.rebuild(poolA.positions, constants.spatialCellSize) == SpatialGridStatus::Ok);
        REQUIRE(gridA.sortedBufferCapacity() == stableCap);
        REQUIRE(gridA.sortedBufferDataPtr() == stablePtr);
        REQUIRE(gridA.bucketCount() == stableBuckets);
    }
}

void testEdgeCasesExtremeCoordsAndErrorRejection() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    // 1. Unbuilt grid rejects queries cleanly
    SpatialHashGrid grid;
    std::vector<Vec3> emptyPos;
    REQUIRE(!grid.isBuilt());
    REQUIRE(grid.forEachNeighborPair(emptyPos, 2.5, [](std::size_t, std::size_t) {}) ==
            SpatialGridStatus::GridNotBuilt);

    // 2. Empty pool & 1-particle pool yield 0 pairs cleanly
    REQUIRE(grid.rebuild(emptyPos, 2.5) == SpatialGridStatus::Ok);
    std::size_t visitCount = 0U;
    REQUIRE(grid.forEachNeighborPair(emptyPos, 2.5, [&](std::size_t, std::size_t) { ++visitCount; }) ==
            SpatialGridStatus::Ok);
    REQUIRE(visitCount == 0U);

    std::vector<Vec3> singlePos = {{1.0, -2.0, 3.0}};
    REQUIRE(grid.rebuild(singlePos, 2.5) == SpatialGridStatus::Ok);
    REQUIRE(grid.forEachNeighborPair(singlePos, 2.5, [&](std::size_t, std::size_t) { ++visitCount; }) ==
            SpatialGridStatus::Ok);
    REQUIRE(visitCount == 0U);

    // 3. All 50 particles stacked at identical (0, 0, 0) => exact N*(N-1)/2 = 1225 pairs
    std::vector<Vec3> stacked(50U, Vec3{0.0, 0.0, 0.0});
    REQUIRE(grid.rebuild(stacked, 2.5) == SpatialGridStatus::Ok);
    REQUIRE(grid.forEachNeighborPair(stacked, 2.5, [&](std::size_t, std::size_t) { ++visitCount; }) ==
            SpatialGridStatus::Ok);
    REQUIRE(visitCount == (50U * 49U) / 2U);

    // 4. Extreme cosmic coordinates (1e25 and -1e25) produce zero UB under UBSan
    std::vector<Vec3> cosmic = {
        {1e25, 0.0, 0.0},
        {1e25, 0.5, 0.0},
        {-1e25, -1e25, -1e25},
        {-1e25, -1e25, -1e25 + 0.0}
    };
    REQUIRE(grid.rebuild(cosmic, 2.5) == SpatialGridStatus::Ok);
    std::size_t cosmicPairs = 0U;
    REQUIRE(grid.forEachNeighborPair(cosmic, 2.5, [&](std::size_t, std::size_t) { ++cosmicPairs; }) ==
            SpatialGridStatus::Ok);
    REQUIRE(cosmicPairs == 2U); // (0,1) and (2,3)

    // 5. Negative coordinate floor symmetry: -0.1 / 2.5 -> cell -1, +0.1 / 2.5 -> cell 0
    const CellCoord negCell = SpatialHashGrid::worldToCell({-0.1, -2.5, -2.51}, 2.5);
    REQUIRE(negCell.x == -1 && negCell.y == -1 && negCell.z == -2);

    // 6. Invalid parameters rejected cleanly
    REQUIRE(grid.rebuild(singlePos, 0.0) == SpatialGridStatus::InvalidCellSize);
    REQUIRE(grid.rebuild(singlePos, -1.0) == SpatialGridStatus::InvalidCellSize);
    REQUIRE(grid.rebuild(singlePos, nan) == SpatialGridStatus::InvalidCellSize);
    REQUIRE(grid.rebuild(singlePos, inf) == SpatialGridStatus::InvalidCellSize);

    std::vector<Vec3> nanPos = {{0.0, nan, 0.0}};
    REQUIRE(grid.rebuild(nanPos, 2.5) == SpatialGridStatus::NonFinitePosition);

    REQUIRE(grid.rebuild(stacked, 2.5) == SpatialGridStatus::Ok);
    REQUIRE(grid.forEachNeighborPair(singlePos, 2.5, [](std::size_t, std::size_t) {}) ==
            SpatialGridStatus::PositionSizeMismatch);
    REQUIRE(grid.forEachNeighborPair(stacked, -1.0, [](std::size_t, std::size_t) {}) ==
            SpatialGridStatus::InvalidCutoff);
    REQUIRE(grid.forEachNeighborPair(stacked, nan, [](std::size_t, std::size_t) {}) ==
            SpatialGridStatus::InvalidCutoff);
    REQUIRE(grid.forEachNeighborPair(stacked, 1000.0, [](std::size_t, std::size_t) {}) ==
            SpatialGridStatus::CutoffExceedsStencilLimit);

    // Zero cutoff returns Ok and visits 0 pairs
    std::size_t zeroCutoffPairs = 0U;
    REQUIRE(grid.forEachNeighborPair(stacked, 0.0, [&](std::size_t, std::size_t) { ++zeroCutoffPairs; }) ==
            SpatialGridStatus::Ok);
    REQUIRE(zeroCutoffPairs == 0U);
}

void test5kParticleScalingAndThirdLawSymmetry() {
    constexpr std::size_t kCount = 5000U;
    std::mt19937_64 rng(0x5CA1E50000005000ULL);
    std::uniform_real_distribution<Real> boxDist(-30.0, 30.0);

    ParticlePool pool{};
    pool.reserve(kCount);
    for (std::size_t i = 0U; i < kCount; ++i) {
        REQUIRE(pool.addParticle(static_cast<EntityID>(i + 1U), {
            .position = {boxDist(rng), boxDist(rng), boxDist(rng)},
            .mass = 1.0
        }));
    }

    PhysicsConstants constants{};
    constants.setGravityEnabled(false);
    constants.setElectromagnetismEnabled(false);
    constants.setLennardJonesEnabled(true);
    constants.ljCutoffRadius = 2.5;
    constants.spatialCellSize = 2.5;

    SpatialHashGrid grid;
    grid.reserve(kCount);
    REQUIRE(grid.accumulateLennardJonesForces(pool, constants) == ForceStatus::Ok);

    // Newton's 3rd law across all 5,000 particles: total net internal force must be ~0
    Vec3 netForce{0.0, 0.0, 0.0};
    Real maxForce = 0.0;
    for (std::size_t i = 0U; i < kCount; ++i) {
        REQUIRE(pool.forces[i].isFinite());
        netForce += pool.forces[i];
        maxForce = std::max(maxForce, pool.forces[i].length());
    }
    const Real tol = 1e-10 * (maxForce * static_cast<Real>(kCount) + 1.0);
    REQUIRE(netForce.length() <= tol);
}

} // namespace

void runSpatialHashGridTests() {
    testExactBruteForcePairAndForceEquivalence();
    testDeterminismAndZeroSteadyStateAllocations();
    testEdgeCasesExtremeCoordsAndErrorRejection();
    test5kParticleScalingAndThirdLawSymmetry();
}

} // namespace demiurge::test