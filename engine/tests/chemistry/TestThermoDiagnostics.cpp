#include "chemistry/ChemistryTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/chemistry/ThermodynamicsDiagnostics.hpp"
#include "demiurge/core/DeterministicRNG.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace demiurge::test {

namespace {

void testEnergyBreakdownAndFirstLawAudit() {
    PhysicsConstants physConst{};
    physConst.setGravityEnabled(false);
    physConst.setElectromagnetismEnabled(false);
    physConst.setLennardJonesEnabled(true);
    physConst.ljEpsilon = 1.0;
    physConst.ljSigma = 1.0;
    physConst.ljCutoffRadius = 2.5;
    physConst.ljMinClampRadius = 0.5;

    ChemistryConstants chemConst{};
    chemConst.boltzmannConstant = 2.0;

    // 2 bonded particles: one inside box, one penetrating +X wall by 0.5
    ParticlePool pool{};
    REQUIRE(pool.addParticle(1U, {.position = {1.5, 0.0, 0.0}, .velocity = {2.0, 0.0, 0.0}, .mass = 2.0}));
    REQUIRE(pool.addParticle(2U, {.position = {2.5, 0.0, 0.0}, .velocity = {-2.0, 0.0, 0.0}, .mass = 2.0}));

    BondGraph graph{};
    REQUIRE(graph.addBond(1U, 2U, 8.0, 1.1, 2.0, 0.5, 2.2, 0U) != kInvalidBondID);

    ThermalBoundary box{};
    box.minBounds = {-2.0, -2.0, -2.0};
    box.maxBounds = {+2.0, +2.0, +2.0};
    box.wallStiffness = 40.0;
    box.setEnabled(true);

    ThermalField thermal{};
    REQUIRE(thermal.initialize(3U, 3U, 3U, 2.0, Vec3{-2.0, -2.0, -2.0}, 1.5, 4.0)); // 27 * 1.5 * 4.0 = 162.0

    const UniverseEnergyBreakdown eb = ThermodynamicsDiagnostics::computeEnergyBreakdown(
        pool, physConst, graph, chemConst, box, thermal);

    REQUIRE(eb.isFinite());
    // Kinetic: 2 * (0.5 * 2.0 * 4.0) = 8.0
    REQUIRE(isRelativelyClose(eb.kinetic, 8.0, 1e-13));
    // Boundary: 0.5 * 40.0 * (0.5)^2 = 5.0
    REQUIRE(isRelativelyClose(eb.boundaryPotential, 5.0, 1e-13));
    // Thermal: 27 * 1.5 * 4.0 = 162.0
    REQUIRE(isRelativelyClose(eb.thermalFieldEnergy, 162.0, 1e-13));
    REQUIRE(eb.bondPotential < 0.0);
    REQUIRE(isRelativelyClose(eb.mechanicalEnergy(),
                              eb.kinetic + eb.nonBondedPotential + eb.bondPotential + eb.boundaryPotential,
                              1e-13));
    REQUIRE(isRelativelyClose(eb.totalEnergy(), eb.mechanicalEnergy() + eb.thermalFieldEnergy, 1e-13));

    // Kinetic temperature with k_B = 2.0: (2 * 8.0) / (3 * 2 * 2.0) = 4/3
    const Real tKin = ThermodynamicsDiagnostics::computeKineticTemperature(pool, chemConst.boltzmannConstant);
    REQUIRE(isRelativelyClose(tKin, 4.0 / 3.0, 1e-13));

    // First-Law audit: exact open-system balance
    const FirstLawAudit exactOpen = ThermodynamicsDiagnostics::auditFirstLaw(
        100.0, 118.5, /*in=*/30.0, /*out=*/8.0, /*boundary=*/-2.5, /*bath=*/1.0, /*unboundedExo=*/2.0);
    REQUIRE(exactOpen.valid);
    REQUIRE(isRelativelyClose(exactOpen.actualDeltaEnergy, 18.5, 1e-14));
    REQUIRE(isRelativelyClose(exactOpen.expectedDeltaEnergy, 18.5, 1e-14));
    REQUIRE(exactOpen.absoluteResidual <= 1e-13);
    REQUIRE(exactOpen.relativeResidual <= 1e-14);

    // Non-finite inputs fail audit cleanly
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    REQUIRE(!ThermodynamicsDiagnostics::auditFirstLaw(nan, 100.0, 0.0, 0.0).valid);
}

void testSpatialPhaseMetricsLatticeVsGasAndClusters() {
    // 1. Exact 3x3x3 simple cubic crystal lattice (27 atoms, spacing = 1.0, coordRadius = 1.1)
    //    Analytical coordination counts:
    //      8 corners (deg 3) + 12 edges (deg 4) + 6 faces (deg 5) + 1 center (deg 6)
    //      Total degree sum = 24 + 48 + 30 + 6 = 108 -> 54 unique neighbor pairs, z_bar = 108 / 27 = 4.0!
    ParticlePool crystal{};
    EntityID id = 1U;
    for (int iz = 0; iz < 3; ++iz) {
        for (int iy = 0; iy < 3; ++iy) {
            for (int ix = 0; ix < 3; ++ix) {
                REQUIRE(crystal.addParticle(id++, {
                    .position = {static_cast<Real>(ix), static_cast<Real>(iy), static_cast<Real>(iz)},
                    .mass = 1.0
                }));
            }
        }
    }

    const SpatialPhaseMetrics crystalMetrics =
        ThermodynamicsDiagnostics::computeSpatialPhaseMetrics(crystal, 1.1);
    REQUIRE(crystalMetrics.particleCount == 27U);
    REQUIRE(crystalMetrics.neighborPairCount == 54U);
    REQUIRE(isRelativelyClose(crystalMetrics.meanCoordinationNumber, 4.0, 1e-13));
    REQUIRE(crystalMetrics.maxCoordinationNumber == 6U);
    REQUIRE(crystalMetrics.clusterCount == 1U);
    REQUIRE(crystalMetrics.largestClusterSize == 27U);
    REQUIRE(isRelativelyClose(crystalMetrics.largestClusterFraction, 1.0, 1e-14));
    REQUIRE(isRelativelyClose(crystalMetrics.meanNearestNeighborDistance, 1.0, 1e-13));
    // Exact R_g for 3x3x3 unit grid centered at (1,1,1): mean(dx^2+dy^2+dz^2) = 3 * (2/3) = 2 -> sqrt(2)
    REQUIRE(isRelativelyClose(crystalMetrics.radiusOfGyration, std::sqrt(2.0), 1e-13));
    REQUIRE(isRelativelyClose(crystalMetrics.largestClusterGyrationRadius, std::sqrt(2.0), 1e-13));

    // 2. Dilute gas: 27 particles separated by >= 5.0 -> z_bar == 0, 27 clusters, large R_g
    ParticlePool gas{};
    id = 1U;
    for (int iz = 0; iz < 3; ++iz) {
        for (int iy = 0; iy < 3; ++iy) {
            for (int ix = 0; ix < 3; ++ix) {
                REQUIRE(gas.addParticle(id++, {
                    .position = {static_cast<Real>(ix) * 5.0, static_cast<Real>(iy) * 5.0, static_cast<Real>(iz) * 5.0},
                    .mass = 1.0
                }));
            }
        }
    }
    const SpatialPhaseMetrics gasMetrics =
        ThermodynamicsDiagnostics::computeSpatialPhaseMetrics(gas, 1.45);
    REQUIRE(gasMetrics.neighborPairCount == 0U);
    REQUIRE(gasMetrics.meanCoordinationNumber == 0.0);
    REQUIRE(gasMetrics.clusterCount == 27U);
    REQUIRE(gasMetrics.largestClusterSize == 1U);
    REQUIRE(gasMetrics.radiusOfGyration > crystalMetrics.radiusOfGyration * 4.5);

    // 3. Two distinct droplets (sizes 8 and 4) far apart
    ParticlePool droplets{};
    id = 1U;
    // Droplet A: 2x2x2 cube at origin (size 8)
    for (int iz = 0; iz < 2; ++iz)
        for (int iy = 0; iy < 2; ++iy)
            for (int ix = 0; ix < 2; ++ix)
                REQUIRE(droplets.addParticle(id++, {.position = {static_cast<Real>(ix), static_cast<Real>(iy), static_cast<Real>(iz)}}));
    // Droplet B: 2x2 square at x = 20 (size 4)
    for (int iy = 0; iy < 2; ++iy)
        for (int ix = 0; ix < 2; ++ix)
            REQUIRE(droplets.addParticle(id++, {.position = {20.0 + static_cast<Real>(ix), static_cast<Real>(iy), 0.0}}));

    const SpatialPhaseMetrics dropMetrics =
        ThermodynamicsDiagnostics::computeSpatialPhaseMetrics(droplets, 1.1);
    REQUIRE(dropMetrics.clusterCount == 2U);
    REQUIRE(dropMetrics.largestClusterSize == 8U);
    REQUIRE(isRelativelyClose(dropMetrics.largestClusterFraction, 8.0 / 12.0, 1e-13));
    REQUIRE(dropMetrics.largestClusterGyrationRadius < dropMetrics.radiusOfGyration);
}

void testMobilityRigidMotionInvarianceAndSwapSafety() {
    // Reference 2x2x2 solid cube (8 atoms, spacing 1.0)
    ParticlePool refCube{};
    EntityID id = 1U;
    for (int iz = 0; iz < 2; ++iz) {
        for (int iy = 0; iy < 2; ++iy) {
            for (int ix = 0; ix < 2; ++ix) {
                REQUIRE(refCube.addParticle(id++, {
                    .position = {static_cast<Real>(ix), static_cast<Real>(iy), static_cast<Real>(iz)},
                    .mass = 2.0
                }));
            }
        }
    }

    // Case A: Rigid translation by (10, -5, 3) -> raw MSD = 134, COM-corrected MSD == 0, pair drift == 0!
    ParticlePool translated = refCube;
    const Vec3 shift{10.0, -5.0, 3.0};
    for (Vec3& p : translated.positions) {
        p += shift;
    }
    const MobilityMetrics transMob =
        ThermodynamicsDiagnostics::computeMobilityMetrics(refCube, translated, 1.1);
    REQUIRE(transMob.matchedParticles == 8U);
    REQUIRE(isRelativelyClose(transMob.rawMeanSquaredDisplacement, shift.lengthSquared(), 1e-12));
    REQUIRE(transMob.comCorrectedMsd <= 1e-14);
    REQUIRE(transMob.referenceNeighborPairs == 12U); // 12 edges of a cube
    REQUIRE(transMob.retainedNeighborPairs == 12U);
    REQUIRE(isRelativelyClose(transMob.neighborRetentionFraction, 1.0, 1e-14));
    REQUIRE(transMob.rmsPairDistanceDrift <= 1e-14);

    // Case B: Rigid 90-degree rotation around Z + translation + permuted pool order!
    //         Even though COM-corrected MSD > 0 due to rotation, rigid-motion-invariant
    //         neighborRetention == 1.0 AND rmsPairDistanceDrift == 0.0!
    ParticlePool rotated{};
    for (std::size_t k = refCube.size(); k > 0U; --k) {
        const std::size_t idx = k - 1U;
        const Vec3 p = refCube.positions[idx];
        const Vec3 rotP{-p.y + 4.0, p.x - 2.0, p.z + 1.0};
        REQUIRE(rotated.addParticle(refCube.entityIds[idx], {.position = rotP, .mass = 2.0}));
    }
    const MobilityMetrics rotMob =
        ThermodynamicsDiagnostics::computeMobilityMetrics(refCube, rotated, 1.1);
    REQUIRE(rotMob.matchedParticles == 8U);
    REQUIRE(rotMob.comCorrectedMsd > 0.5); // Rotation displaces coordinates around COM
    REQUIRE(rotMob.retainedNeighborPairs == 12U);
    REQUIRE(isRelativelyClose(rotMob.neighborRetentionFraction, 1.0, 1e-14));
    REQUIRE(rotMob.rmsPairDistanceDrift <= 1e-14); // Strictly rotation-invariant solid signature!

    // Case C: Scrambled / melted liquid-like rearrangement -> low retention, high pair drift
    ParticlePool melted = refCube;
    DeterministicRNG rng(0x3E17ED00ULL);
    for (Vec3& p : melted.positions) {
        p += Vec3{rng.nextReal(-2.5, 2.5), rng.nextReal(-2.5, 2.5), rng.nextReal(-2.5, 2.5)};
    }
    const MobilityMetrics meltMob =
        ThermodynamicsDiagnostics::computeMobilityMetrics(refCube, melted, 1.1);
    REQUIRE(meltMob.rmsPairDistanceDrift > 0.5);
    REQUIRE(meltMob.neighborRetentionFraction < 0.8);
}

void testSpatialShannonEntropyDispersion() {
    const Vec3 lo{-4.0, -4.0, -4.0};
    const Vec3 hi{+4.0, +4.0, +4.0};
    constexpr std::size_t kBins = 4U; // 64 cells

    // 1. All 64 particles packed into one corner cell -> H == 0.0
    ParticlePool concentrated{};
    for (std::size_t i = 0U; i < 64U; ++i) {
        REQUIRE(concentrated.addParticle(static_cast<EntityID>(i + 1U), {
            .position = {-3.5, -3.5, -3.5},
            .mass = 1.0
        }));
    }
    const SpatialEntropyMetrics hMin =
        ThermodynamicsDiagnostics::computeSpatialShannonEntropy(concentrated, lo, hi, kBins);
    REQUIRE(hMin.particlesInBounds == 64U);
    REQUIRE(hMin.occupiedCells == 1U);
    REQUIRE(hMin.shannonEntropy == 0.0);
    REQUIRE(hMin.normalizedEntropy == 0.0);

    // 2. Exactly 1 particle at center of every single cell -> H == ln(64), normalized == 1.0!
    ParticlePool uniform{};
    EntityID id = 1U;
    for (std::size_t iz = 0U; iz < kBins; ++iz) {
        for (std::size_t iy = 0U; iy < kBins; ++iy) {
            for (std::size_t ix = 0U; ix < kBins; ++ix) {
                const Vec3 pos{
                    lo.x + (static_cast<Real>(ix) + 0.5) * 2.0,
                    lo.y + (static_cast<Real>(iy) + 0.5) * 2.0,
                    lo.z + (static_cast<Real>(iz) + 0.5) * 2.0
                };
                REQUIRE(uniform.addParticle(id++, {.position = pos, .mass = 1.0}));
            }
        }
    }
    const SpatialEntropyMetrics hMax =
        ThermodynamicsDiagnostics::computeSpatialShannonEntropy(uniform, lo, hi, kBins);
    REQUIRE(hMax.particlesInBounds == 64U);
    REQUIRE(hMax.occupiedCells == 64U);
    REQUIRE(isRelativelyClose(hMax.shannonEntropy, std::log(64.0), 1e-13));
    REQUIRE(isRelativelyClose(hMax.normalizedEntropy, 1.0, 1e-13));
    REQUIRE(hMax.shannonEntropy > hMin.shannonEntropy);

    // Invalid parameters return empty zeroed metrics safely
    REQUIRE(ThermodynamicsDiagnostics::computeSpatialShannonEntropy(uniform, hi, lo, kBins).totalCells == 0U);
    REQUIRE(ThermodynamicsDiagnostics::computeSpatialShannonEntropy(uniform, lo, hi, 1U).totalCells == 0U);
    REQUIRE(ThermodynamicsDiagnostics::computeSpatialShannonEntropy(uniform, lo, hi, 64U).totalCells == 0U);
}

} // namespace

void runThermoDiagnosticsTests() {
    testEnergyBreakdownAndFirstLawAudit();
    testSpatialPhaseMetricsLatticeVsGasAndClusters();
    testMobilityRigidMotionInvarianceAndSwapSafety();
    testSpatialShannonEntropyDispersion();
}

} // namespace demiurge::test