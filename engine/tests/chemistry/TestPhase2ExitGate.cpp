#include "chemistry/ChemistryTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/chemistry/BondSystem.hpp"
#include "demiurge/chemistry/ChemistryConstants.hpp"
#include "demiurge/chemistry/ChemistrySerializer.hpp"
#include "demiurge/chemistry/ChemistrySystem.hpp"
#include "demiurge/chemistry/ChemistryWorld.hpp"
#include "demiurge/chemistry/ThermodynamicsDiagnostics.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <system_error>
#include <vector>

namespace demiurge::test {

namespace {

// Gate 1 (Blueprint Mandatory): Emergent Phase Transition Proof (Gas -> Liquid Droplet -> Solid Crystal)
// Purely driven by Layer 1 Lennard-Jones + Layer 2 ThermalField cooling (zero hardcoded phase flags).
void testGate1EmergentPhaseTransitionGasLiquidSolid() {
    PhysicsConstants physConst{};
    physConst.setGravityEnabled(false);
    physConst.setElectromagnetismEnabled(false);
    physConst.setLennardJonesEnabled(true);
    physConst.setSpeedLimitEnabled(true);
    physConst.ljEpsilon = 1.5;
    physConst.ljSigma = 1.0;
    physConst.ljCutoffRadius = 2.5;
    physConst.ljMinClampRadius = 0.5;
    physConst.spatialCellSize = 2.5;
    physConst.speedOfLight = 50.0;

    ChemistryConstants chemConst{};
    chemConst.setChemistryEnabled(false); // Pure inert van der Waals fluid/crystal
    chemConst.setThermodynamicsEnabled(true);
    chemConst.setTwoWayThermalCouplingEnabled(true);
    chemConst.boltzmannConstant = 1.0;
    chemConst.thermalDiffusivity = 0.4;
    chemConst.thermalHeatCapacity = 15.0;
    chemConst.thermalCouplingRate = 3.0;
    chemConst.wallStiffness = 100.0;
    chemConst.coordinationRadius = 1.45;

    ChemistryWorld world = ChemistryWorld::create(
        0x26FA5E01ULL, physConst, chemConst, SpeciesTable::createPrebioticDefaults(), 0.005, 0U);

    world.boundary.minBounds = {-2.6, -2.6, -2.6};
    world.boundary.maxBounds = {+2.6, +2.6, +2.6};
    world.boundary.wallStiffness = 100.0;
    world.boundary.setEnabled(true);

    REQUIRE(world.thermalField.initialize(
        4U, 4U, 4U, 3.0, Vec3{-4.5, -4.5, -4.5},
        4.5, 15.0, ThermalBoundaryMode::NeumannInsulated, 4.5));

    // Global thermal reservoir that smoothly cools the ThermalField across the three phase regimes.
    REQUIRE(world.addEnergySource(
        EnergySource::makeThermalReservoir(1U, {0.0, 0.0, 0.0}, {5.0, 5.0, 5.0}, 4.5, 30.0)) == 1U);

    // Spawn 32 Inert atoms on a loose grid with thermal velocity jitter inside the box.
    constexpr std::size_t kAtomCount = 32U;
    for (std::size_t i = 0U; i < kAtomCount; ++i) {
        const std::size_t ix = i % 4U;
        const std::size_t iy = (i / 4U) % 4U;
        const std::size_t iz = i / 16U;
        const Vec3 basePos{
            -1.8 + (static_cast<Real>(ix) * 1.2),
            -1.8 + (static_cast<Real>(iy) * 1.2),
            -0.9 + (static_cast<Real>(iz) * 1.8)
        };
        const Vec3 jitter{
            world.physics.core.rng.nextReal(-0.15, 0.15),
            world.physics.core.rng.nextReal(-0.15, 0.15),
            world.physics.core.rng.nextReal(-0.15, 0.15)
        };
        REQUIRE(world.spawnAtom({
            .position = basePos + jitter,
            .velocity = world.physics.core.rng.nextUnitVec3() * 3.0,
            .mass = 1.0,
            .speciesId = StandardSpecies::kInert
        }) != kInvalidEntityID);
    }

    ChemistrySystem sys{};
    sys.reserveWorkspaces(kAtomCount, world.thermalField.temperatureGrid.totalNodes());

    // --- Stage A: Hot Gas Regime (T_hot = 4.5 -> T* = k_B*T / eps = 3.0 >> T_c*) ---
    REQUIRE(sys.stepTicks(world, 400U) == ChemistryStatus::Ok);
    const ParticlePool gasRefPool = world.physics.particles;
    REQUIRE(sys.stepTicks(world, 200U) == ChemistryStatus::Ok);

    const Real gasTemp = ThermodynamicsDiagnostics::computeKineticTemperature(world.physics.particles, 1.0);
    const Real gasPot = ForceLaws::computePotentialEnergy(world.physics.particles, physConst).lennardJones;
    const SpatialPhaseMetrics gasSpatial =
        ThermodynamicsDiagnostics::computeSpatialPhaseMetrics(world.physics.particles, 1.45);
    const MobilityMetrics gasMob =
        ThermodynamicsDiagnostics::computeMobilityMetrics(gasRefPool, world.physics.particles, 1.45);

    // --- Stage B: Cool into Condensed Liquid Droplet Regime (T_mid = 0.65 -> T* = 0.433) ---
    world.energySources[0].targetTemperature = 0.65;
    REQUIRE(sys.stepTicks(world, 1200U) == ChemistryStatus::Ok);
    const ParticlePool liquidRefPool = world.physics.particles;
    REQUIRE(sys.stepTicks(world, 300U) == ChemistryStatus::Ok);

    const Real liquidTemp = ThermodynamicsDiagnostics::computeKineticTemperature(world.physics.particles, 1.0);
    const Real liquidPot = ForceLaws::computePotentialEnergy(world.physics.particles, physConst).lennardJones;
    const SpatialPhaseMetrics liquidSpatial =
        ThermodynamicsDiagnostics::computeSpatialPhaseMetrics(world.physics.particles, 1.45);
    const MobilityMetrics liquidMob =
        ThermodynamicsDiagnostics::computeMobilityMetrics(liquidRefPool, world.physics.particles, 1.45);

    // --- Stage C: Deep-Cool into Solid Crystal Regime (T_cold = 0.025 -> T* = 0.017 << T_melt*) ---
    world.energySources[0].targetTemperature = 0.025;
    REQUIRE(sys.stepTicks(world, 1000U) == ChemistryStatus::Ok);
    const ParticlePool solidRefPool = world.physics.particles;
    REQUIRE(sys.stepTicks(world, 300U) == ChemistryStatus::Ok);

    const Real solidTemp = ThermodynamicsDiagnostics::computeKineticTemperature(world.physics.particles, 1.0);
    const Real solidPot = ForceLaws::computePotentialEnergy(world.physics.particles, physConst).lennardJones;
    const SpatialPhaseMetrics solidSpatial =
        ThermodynamicsDiagnostics::computeSpatialPhaseMetrics(world.physics.particles, 1.45);
    const MobilityMetrics solidMob =
        ThermodynamicsDiagnostics::computeMobilityMetrics(solidRefPool, world.physics.particles, 1.45);

    // Quantitative Emergent Phase Verification:
    // 1. Monotonic cooling across the three regimes
    REQUIRE(gasTemp > 2.5);
    REQUIRE(liquidTemp > 0.25 && liquidTemp < 1.3);
    REQUIRE(solidTemp < 0.15);
    REQUIRE(gasTemp > liquidTemp && liquidTemp > solidTemp);

    // 2. Condensation from dispersed Gas -> condensed Liquid Droplet -> tightly packed Solid Crystal
    REQUIRE(solidPot < liquidPot);
    REQUIRE(liquidPot < gasPot - 20.0);
    REQUIRE(liquidSpatial.meanCoordinationNumber > gasSpatial.meanCoordinationNumber + 1.5);
    REQUIRE(solidSpatial.meanCoordinationNumber > gasSpatial.meanCoordinationNumber + 3.0);
    REQUIRE(solidSpatial.largestClusterFraction >= 0.85);
    REQUIRE(solidSpatial.radiusOfGyration < gasSpatial.radiusOfGyration);

    // 3. Liquid flows internally while Solid Crystal locks into a rigid lattice (rotation-invariant Lindemann test)
    REQUIRE(gasMob.comCorrectedMsd > solidMob.comCorrectedMsd * 10.0);
    REQUIRE(liquidMob.rmsPairDistanceDrift > solidMob.rmsPairDistanceDrift * 2.0);
    REQUIRE(liquidMob.rmsPairDistanceDrift > 0.12);
    REQUIRE(solidMob.rmsPairDistanceDrift < 0.12);
    REQUIRE(solidMob.neighborRetentionFraction >= 0.90);
    REQUIRE(world.isValid(true));
}

// Gate 2 (Blueprint Mandatory): Emergent Molecular Formation, Mild Thermal Stability,
// Closed Symplectic Conservation, and High-Temperature Thermal Dissociation.
void testGate2MolecularFormationStabilityAndDissociation() {
    PhysicsConstants physConst{};
    physConst.setGravityEnabled(false);
    physConst.setElectromagnetismEnabled(false);
    physConst.setLennardJonesEnabled(true);
    physConst.setSpeedLimitEnabled(true);
    physConst.ljEpsilon = 0.8;
    physConst.ljSigma = 1.0;
    physConst.ljCutoffRadius = 2.5;
    physConst.ljMinClampRadius = 0.5;
    physConst.spatialCellSize = 2.5;
    physConst.speedOfLight = 100.0;

    // --- Part A: Spontaneous valence-compliant assembly from a reactive C/O/H soup ---
    {
        ChemistryConstants chemConst{};
        chemConst.thermalDiffusivity = 0.3;
        chemConst.thermalHeatCapacity = 12.0;
        chemConst.thermalCouplingRate = 1.5;
        chemConst.wallStiffness = 80.0;

        ChemistryWorld soup = ChemistryWorld::create(
            0x26500B01ULL, physConst, chemConst, SpeciesTable::createPrebioticDefaults(), 0.004, 0U);
        soup.boundary.minBounds = {-2.2, -2.2, -2.2};
        soup.boundary.maxBounds = {+2.2, +2.2, +2.2};
        soup.boundary.wallStiffness = 80.0;
        soup.boundary.setEnabled(true);

        REQUIRE(soup.thermalField.initialize(
            4U, 4U, 4U, 2.0, Vec3{-3.0, -3.0, -3.0}, 0.45, 12.0,
            ThermalBoundaryMode::NeumannInsulated, 0.45));
        REQUIRE(soup.addEnergySource(
            EnergySource::makeThermalReservoir(1U, {0.0, 0.0, 0.0}, {4.0, 4.0, 4.0}, 0.45, 5.0)) == 1U);

        const std::uint32_t palette[16] = {
            StandardSpecies::kCarbon, StandardSpecies::kCarbon,
            StandardSpecies::kOxygen, StandardSpecies::kOxygen,
            StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
            StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
            StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
            StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
            StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
            StandardSpecies::kHydrogen, StandardSpecies::kHydrogen
        };

        for (std::size_t i = 0U; i < 16U; ++i) {
            const SpeciesDefinition* def = soup.species.getSpecies(palette[i]);
            REQUIRE(soup.spawnAtom({
                .position = {
                    soup.physics.core.rng.nextReal(-1.6, 1.6),
                    soup.physics.core.rng.nextReal(-1.6, 1.6),
                    soup.physics.core.rng.nextReal(-1.6, 1.6)
                },
                .velocity = soup.physics.core.rng.nextUnitVec3() * 0.9,
                .mass = (def != nullptr) ? def->referenceMass : 1.0,
                .speciesId = palette[i]
            }) != kInvalidEntityID);
        }

        ChemistrySystem sys{};
        REQUIRE(sys.stepTicks(soup, 800U) == ChemistryStatus::Ok);

        const MoleculeInventory inv = BondSystem::analyzeMolecules(soup.physics.particles, soup.bonds);
        REQUIRE(soup.bonds.size() >= 5U);
        REQUIRE(inv.moleculeCount >= 2U);
        REQUIRE(inv.maxMoleculeSize >= 3U);
        REQUIRE(soup.telemetry.cumulativeExothermicHeatDeposited > 0.0);

        // Strict valence compliance for EVERY atom
        for (std::size_t i = 0U; i < soup.physics.particles.size(); ++i) {
            const EntityID id = soup.physics.particles.entityIds[i];
            const std::uint32_t maxV = soup.species.maxValenceOf(soup.physics.particles.speciesIds[i]);
            REQUIRE(soup.bonds.countBondsForEntity(id) <= maxV);
        }
    }

    // --- Part B & C: CH4 + H2O stability under mild thermal agitation, symplectic closure, and hot dissociation ---
    ChemistryConstants molConst{};
    molConst.thermalDiffusivity = 0.2;
    molConst.thermalHeatCapacity = 10.0;
    molConst.thermalCouplingRate = 2.0;
    molConst.wallStiffness = 80.0;
    molConst.setTwoWayThermalCouplingEnabled(false); // Controlled bath sweep

    ChemistryWorld molWorld = ChemistryWorld::create(
        0x26C44002ULL, physConst, molConst, SpeciesTable::createPrebioticDefaults(), 0.002, 0U);
    molWorld.boundary.minBounds = {-4.0, -4.0, -4.0};
    molWorld.boundary.maxBounds = {+4.0, +4.0, +4.0};
    molWorld.boundary.wallStiffness = 80.0;
    molWorld.boundary.setEnabled(true);
    REQUIRE(molWorld.thermalField.initialize(
        4U, 4U, 4U, 3.0, Vec3{-4.5, -4.5, -4.5}, 0.25, 10.0));

    // Construct CH4 centered at (-1.6, 0, 0) on regular tetrahedral vertices at r_0 = 1.10
    const Vec3 ch4Center{-1.6, 0.0, 0.0};
    const EntityID cId = molWorld.spawnAtom({.position = ch4Center, .mass = 3.0, .speciesId = StandardSpecies::kCarbon});
    const Real tetScale = 1.10 / std::sqrt(3.0);
    const Vec3 tetOffsets[4] = {
        {+tetScale, +tetScale, +tetScale},
        {+tetScale, -tetScale, -tetScale},
        {-tetScale, +tetScale, -tetScale},
        {-tetScale, -tetScale, +tetScale}
    };
    const BondRule* chRule = molWorld.species.getBondRule(StandardSpecies::kCarbon, StandardSpecies::kHydrogen);
    const BondRule* hoRule = molWorld.species.getBondRule(StandardSpecies::kHydrogen, StandardSpecies::kOxygen);
    REQUIRE(chRule != nullptr && hoRule != nullptr);

    for (int k = 0; k < 4; ++k) {
        const EntityID hId = molWorld.spawnAtom({
            .position = ch4Center + tetOffsets[k],
            .mass = 1.0,
            .speciesId = StandardSpecies::kHydrogen
        });
        REQUIRE(molWorld.bonds.addBondFromRule(cId, hId, *chRule, 0U) != kInvalidBondID);
    }

    // Construct H2O centered at (+1.6, 0, 0) at r_0 = 1.08, angle = 104.5 deg
    const Vec3 h2oCenter{+1.6, 0.0, 0.0};
    const EntityID oId = molWorld.spawnAtom({.position = h2oCenter, .mass = 4.0, .speciesId = StandardSpecies::kOxygen});
    const Real halfAngle = (104.5 * 0.5) * (3.14159265358979323846 / 180.0);
    const EntityID hW1 = molWorld.spawnAtom({
        .position = h2oCenter + Vec3{1.08 * std::cos(halfAngle), +1.08 * std::sin(halfAngle), 0.0},
        .mass = 1.0,
        .speciesId = StandardSpecies::kHydrogen
    });
    const EntityID hW2 = molWorld.spawnAtom({
        .position = h2oCenter + Vec3{1.08 * std::cos(halfAngle), -1.08 * std::sin(halfAngle), 0.0},
        .mass = 1.0,
        .speciesId = StandardSpecies::kHydrogen
    });
    REQUIRE(molWorld.bonds.addBondFromRule(oId, hW1, *hoRule, 0U) != kInvalidBondID);
    REQUIRE(molWorld.bonds.addBondFromRule(oId, hW2, *hoRule, 0U) != kInvalidBondID);
    REQUIRE(molWorld.bonds.size() == 6U);

    ChemistrySystem molSys{};

    // Step 1: Mild thermal agitation (k_B * T = 0.25 << D_e ~ 8.0) for 1,500 ticks -> both molecules survive intact!
    REQUIRE(molSys.stepTicks(molWorld, 1500U) == ChemistryStatus::Ok);
    const MoleculeInventory mildInv = BondSystem::analyzeMolecules(molWorld.physics.particles, molWorld.bonds);
    REQUIRE(molWorld.bonds.size() == 6U);
    REQUIRE(molWorld.telemetry.bondsBrokenTotal == 0U);
    REQUIRE(mildInv.moleculeCount == 2U);
    REQUIRE(mildInv.maxMoleculeSize == 5U); // CH4 intact

    // Step 2: Closed symplectic mechanical energy conservation (5,000 ticks, thermodynamics off)
    molWorld.chemConstants.setThermodynamicsEnabled(false);
    REQUIRE(molSys.primeAccelerations(molWorld) == ChemistryStatus::Ok);
    const Real mechE0 = molSys.computeEnergyBreakdown(molWorld).mechanicalEnergy();
    REQUIRE(molSys.stepTicks(molWorld, 5000U) == ChemistryStatus::Ok);
    const Real mechEFinal = molSys.computeEnergyBreakdown(molWorld).mechanicalEnergy();
    REQUIRE(PhysicsDiagnostics::relativeEnergyDrift(mechEFinal, mechE0) <= 1e-4);
    REQUIRE(molWorld.bonds.size() == 6U);

    // Step 3: Intense thermal heating (T = 22.0 > 2.5 * D_e) -> spontaneous thermal dissociation!
    molWorld.chemConstants.setThermodynamicsEnabled(true);
    molWorld.chemConstants.thermalCouplingRate = 10.0;
    molWorld.thermalField.temperatureGrid.fill(22.0);
    REQUIRE(molSys.stepTicks(molWorld, 1500U) == ChemistryStatus::Ok);
    REQUIRE(molWorld.telemetry.bondsBrokenTotal >= 4U);
    REQUIRE(molWorld.bonds.size() < 6U);
}

// Gate 3: Non-Equilibrium Thermal Gradient ("Sun" + Cold Space) & First/Second Law Audits.
void testGate3NonEquilibriumGradientAndThermodynamicLaws() {
    // --- Part A: Driven Reactor with Point "Sun" + Dirichlet Cold Space + First-Law Audit ---
    PhysicsConstants physConst{};
    physConst.setGravityEnabled(false);
    physConst.setElectromagnetismEnabled(false);
    physConst.setLennardJonesEnabled(true);
    physConst.setSpeedLimitEnabled(true);
    physConst.ljEpsilon = 0.25;
    physConst.ljSigma = 1.0;
    physConst.ljCutoffRadius = 2.5;
    physConst.ljMinClampRadius = 0.5;
    physConst.speedOfLight = 50.0;

    ChemistryConstants chemConst{};
    chemConst.thermalDiffusivity = 1.5;
    chemConst.thermalHeatCapacity = 8.0;
    chemConst.thermalCouplingRate = 1.2;
    chemConst.ambientTemperature = 0.3;
    chemConst.wallStiffness = 100.0;
    chemConst.setTwoWayThermalCouplingEnabled(true);
    chemConst.setChemistryEnabled(false); // Isolate pure thermo-mechanical First-Law balance

    ChemistryWorld world = ChemistryWorld::create(
        0x2662AD03ULL, physConst, chemConst, SpeciesTable::createPrebioticDefaults(), 0.005, 0U);
    world.boundary.minBounds = {-3.2, -2.2, -2.2};
    world.boundary.maxBounds = {+3.2, +2.2, +2.2};
    world.boundary.wallStiffness = 100.0;
    world.boundary.setEnabled(true);

    REQUIRE(world.thermalField.initialize(
        9U, 7U, 7U, 1.0, Vec3{-4.0, -3.0, -3.0},
        0.4, 8.0, ThermalBoundaryMode::DirichletFixedAmbient, 0.3));
    REQUIRE(world.addEnergySource(
        EnergySource::makePointEmitter(1U, {-2.0, 0.0, 0.0}, 1.6, 80.0)) == 1U);

    // Spawn 16 well-separated atoms on a regular 4x2x2 lattice (min separation = 1.6 > sigma)
    for (std::size_t iz = 0U; iz < 2U; ++iz) {
        for (std::size_t iy = 0U; iy < 2U; ++iy) {
            for (std::size_t ix = 0U; ix < 4U; ++ix) {
                const Vec3 pos{
                    -2.4 + (static_cast<Real>(ix) * 1.6),
                    -0.8 + (static_cast<Real>(iy) * 1.6),
                    -0.8 + (static_cast<Real>(iz) * 1.6)
                };
                REQUIRE(world.spawnAtom({
                    .position = pos,
                    .velocity = world.physics.core.rng.nextUnitVec3() * 0.8,
                    .mass = 1.5,
                    .speciesId = StandardSpecies::kInert
                }) != kInvalidEntityID);
            }
        }
    }

    ChemistrySystem sys{};
    REQUIRE(sys.primeAccelerations(world) == ChemistryStatus::Ok);
    const Real e0 = sys.computeTotalEnergy(world);

    REQUIRE(sys.stepTicks(world, 600U) == ChemistryStatus::Ok);

    const Real eFinal = sys.computeTotalEnergy(world);
    const FirstLawAudit firstLaw = ThermodynamicsDiagnostics::auditFirstLaw(
        e0, eFinal,
        world.telemetry.cumulativeEnergyInjected,
        world.telemetry.cumulativeEnergyExtracted,
        world.telemetry.cumulativeBoundaryHeatFlux,
        world.telemetry.cumulativeUncoupledBathEnergy,
        world.telemetry.cumulativeUnboundedReactionHeat);

    REQUIRE(firstLaw.valid);
    REQUIRE(firstLaw.relativeResidual <= 5e-3);
    REQUIRE(world.telemetry.cumulativeEnergyInjected > 0.0);
    REQUIRE(world.telemetry.cumulativeBoundaryHeatFlux < 0.0); // Heat escapes into cold space

    // Sustained spatial thermal gradient away from the Sun
    const Real tNearSun = world.thermalField.sampleTemperature({-2.0, 0.0, 0.0});
    const Real tMid     = world.thermalField.sampleTemperature({ 0.0, 0.0, 0.0});
    const Real tFar     = world.thermalField.sampleTemperature({+2.5, 0.0, 0.0});
    REQUIRE(tNearSun > tMid && tMid > tFar);

    // --- Part B: Second-Law Entropy Growth (Spatial Dispersion + Insulated Thermal Relaxation) ---
    PhysicsConstants gasPhysConst = physConst;
    gasPhysConst.ljEpsilon = 0.1; // Nearly ideal gas for rapid free expansion

    ChemistryConstants isoConst = chemConst;
    isoConst.thermalCouplingRate = 0.0; // Pure spatial expansion + pure insulated thermal diffusion
    isoConst.thermalDiffusivity = 0.6;
    ChemistryWorld iso = ChemistryWorld::create(
        0x26E47204ULL, gasPhysConst, isoConst, SpeciesTable::createPrebioticDefaults(), 0.01, 0U);
    iso.boundary.minBounds = {-6.0, -6.0, -6.0};
    iso.boundary.maxBounds = {+6.0, +6.0, +6.0};
    iso.boundary.wallStiffness = 100.0;
    iso.boundary.setEnabled(true);
    REQUIRE(iso.thermalField.initialize(
        7U, 7U, 7U, 1.0, Vec3{-3.0, -3.0, -3.0}, 0.5, 5.0, ThermalBoundaryMode::NeumannInsulated, 0.5));
    REQUIRE(iso.thermalField.temperatureGrid.setNode(3U, 3U, 3U, 40.0));

    // Place 27 non-overlapping atoms (spacing 1.15 > sigma) strictly inside one 4x4x4 corner cell [-6.5, -3.25]^3
    for (std::size_t iz = 0U; iz < 3U; ++iz) {
        for (std::size_t iy = 0U; iy < 3U; ++iy) {
            for (std::size_t ix = 0U; ix < 3U; ++ix) {
                const Vec3 pos{
                    -6.0 + (static_cast<Real>(ix) * 1.15),
                    -6.0 + (static_cast<Real>(iy) * 1.15),
                    -6.0 + (static_cast<Real>(iz) * 1.15)
                };
                REQUIRE(iso.spawnAtom({
                    .position = pos,
                    .velocity = iso.physics.core.rng.nextUnitVec3() * 3.0,
                    .mass = 1.0,
                    .speciesId = StandardSpecies::kInert
                }) != kInvalidEntityID);
            }
        }
    }

    const Vec3 entMin{-6.5, -6.5, -6.5};
    const Vec3 entMax{+6.5, +6.5, +6.5};
    const SpatialEntropyMetrics hSpatial0 =
        ThermodynamicsDiagnostics::computeSpatialShannonEntropy(iso.physics.particles, entMin, entMax, 4U);
    const Real sThermal0 = iso.thermalField.computeThermalEntropy(1e-6);
    REQUIRE(hSpatial0.particlesInBounds == 27U);
    REQUIRE(hSpatial0.shannonEntropy == 0.0);

    REQUIRE(sys.stepTicks(iso, 400U) == ChemistryStatus::Ok);

    const SpatialEntropyMetrics hSpatialFinal =
        ThermodynamicsDiagnostics::computeSpatialShannonEntropy(iso.physics.particles, entMin, entMax, 4U);
    const Real sThermalFinal = iso.thermalField.computeThermalEntropy(1e-6);

    REQUIRE(hSpatialFinal.particlesInBounds == 27U);
    REQUIRE(hSpatialFinal.shannonEntropy > hSpatial0.shannonEntropy + 1.5);
    REQUIRE(sThermalFinal > sThermal0);
}

// Gate 4: High-Energy Reactive Collision Anti-Explosion Torture.
void testGate4HighEnergyReactiveTorture() {
    PhysicsConstants physConst{};
    physConst.gravitationalConstant = 2.0;
    physConst.coulombConstant = 5.0;
    physConst.speedOfLight = 35.0;
    physConst.gravitySoftening = 1e-2;
    physConst.coulombSoftening = 1e-2;
    physConst.ljEpsilon = 5.0;
    physConst.ljSigma = 1.0;
    physConst.ljCutoffRadius = 2.5;
    physConst.ljMinClampRadius = 0.5;
    physConst.spatialCellSize = 2.5;

    ChemistryConstants chemConst{};
    chemConst.thermalDiffusivity = 1.5; // Exercises CFL auto-substepping under torture
    chemConst.thermalHeatCapacity = 5.0;
    chemConst.thermalCouplingRate = 3.0;
    chemConst.wallStiffness = 150.0;

    ChemistryWorld world = ChemistryWorld::create(
        0x26702704ULL, physConst, chemConst, SpeciesTable::createPrebioticDefaults(), 0.005, 0U);
    world.boundary.minBounds = {-3.0, -3.0, -3.0};
    world.boundary.maxBounds = {+3.0, +3.0, +3.0};
    world.boundary.wallStiffness = 150.0;
    world.boundary.setEnabled(true);
    REQUIRE(world.thermalField.initialize(
        5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0}, 2.0, 5.0, ThermalBoundaryMode::NeumannInsulated, 1.0));
    REQUIRE(world.addEnergySource(EnergySource::makePointEmitter(1U, {-1.0, 0.0, 0.0}, 2.0, 200.0)) == 1U);
    REQUIRE(world.addEnergySource(EnergySource::makePointEmitter(2U, {+1.0, 0.0, 0.0}, 2.0, -5000.0)) == 2U);

    // 10 stacked coincident atoms at (0,0,0) + 50 near-light-speed inward-colliding multi-species atoms
    for (std::size_t i = 0U; i < 60U; ++i) {
        const std::uint32_t sp = static_cast<std::uint32_t>(i % 5U);
        const Vec3 dir = world.physics.core.rng.nextUnitVec3();
        const Vec3 pos = (i < 10U) ? Vec3{0.0, 0.0, 0.0} : (dir * world.physics.core.rng.nextReal(0.05, 1.8));
        const Vec3 vel = (i < 10U) ? (dir * 32.0) : ((-dir) * 32.0);
        REQUIRE(world.spawnAtom({
            .position = pos,
            .velocity = vel,
            .mass = 0.5 + static_cast<Real>((i % 4U) + 1U),
            .charge = (i % 2U == 0U) ? +2.0 : -2.0,
            .speciesId = sp
        }) != kInvalidEntityID);
    }

    ChemistrySystem sys{};
    sys.reserveWorkspaces(60U, world.thermalField.temperatureGrid.totalNodes());

    for (Tick t = 0U; t < 200U; ++t) {
        REQUIRE(sys.stepOnce(world) == ChemistryStatus::Ok);
        const AuditResult audit =
            PhysicsDiagnostics::auditFiniteAndSpeedLimit(world.physics.particles, world.physics.constants);
        REQUIRE(audit.passed);
        REQUIRE(world.thermalField.isValid());
    }

    for (std::size_t i = 0U; i < world.physics.particles.size(); ++i) {
        const EntityID id = world.physics.particles.entityIds[i];
        const std::uint32_t maxV = world.species.maxValenceOf(world.physics.particles.speciesIds[i]);
        REQUIRE(world.bonds.countBondsForEntity(id) <= maxV);
    }
    REQUIRE(world.isValid(true));
}

// Gate 5: Reactive Determinism, DMGCHEM v3 SSD Hibernation, Keyframe Time Travel & Multiverse Forking.
void testGate5DeterminismHibernateTimeTravelAndMultiverse() {
    auto createReactiveWorld = [](Seed seed, EntityID branchId) -> ChemistryWorld {
        PhysicsConstants physConst{};
        physConst.setGravityEnabled(false);
        physConst.setElectromagnetismEnabled(false);
        physConst.setLennardJonesEnabled(true);
        physConst.setSpeedLimitEnabled(true);
        physConst.ljEpsilon = 0.8;
        physConst.ljSigma = 1.0;
        physConst.ljCutoffRadius = 2.5;
        physConst.ljMinClampRadius = 0.5;

        ChemistryConstants chemConst{};
        chemConst.thermalDiffusivity = 0.35;
        chemConst.thermalHeatCapacity = 8.0;
        chemConst.thermalCouplingRate = 1.0;
        chemConst.wallStiffness = 80.0;

        ChemistryWorld w = ChemistryWorld::create(
            seed, physConst, chemConst, SpeciesTable::createPrebioticDefaults(), 0.005, branchId);
        w.boundary.minBounds = {-2.5, -2.5, -2.5};
        w.boundary.maxBounds = {+2.5, +2.5, +2.5};
        w.boundary.wallStiffness = 80.0;
        w.boundary.setEnabled(true);
        REQUIRE(w.thermalField.initialize(4U, 4U, 4U, 2.0, Vec3{-3.0, -3.0, -3.0}, 0.6, 8.0));
        REQUIRE(w.addEnergySource(EnergySource::makePointEmitter(1U, {0.0, 0.0, 0.0}, 2.0, 3.0)) == 1U);

        for (std::size_t i = 0U; i < 20U; ++i) {
            const std::uint32_t sp = (i % 4U == 0U)
                ? StandardSpecies::kCarbon
                : ((i % 4U == 1U) ? StandardSpecies::kOxygen : StandardSpecies::kHydrogen);
            const SpeciesDefinition* def = w.species.getSpecies(sp);
            REQUIRE(w.spawnAtom({
                .position = {
                    w.physics.core.rng.nextReal(-1.5, 1.5),
                    w.physics.core.rng.nextReal(-1.5, 1.5),
                    w.physics.core.rng.nextReal(-1.5, 1.5)
                },
                .velocity = w.physics.core.rng.nextUnitVec3() * 1.0,
                .mass = (def != nullptr) ? def->referenceMass : 1.0,
                .speciesId = sp
            }) != kInvalidEntityID);
        }
        return w;
    };

    constexpr Seed kSeed = 0x26D37E25ULL;
    constexpr Tick kMidTick = 150U;
    constexpr Tick kEndTick = 300U;

    EngineConfig kfCfg{};
    kfCfg.keyframeInterval = 75U;
    kfCfg.maxKeyframesPerBranch = 4U;
    kfCfg.preserveEarliestKeyframe = true;

    ChemistrySystem primeSys(kfCfg);
    ChemistryWorld prime = createReactiveWorld(kSeed, 0U);
    Tick firstBondTick = 0U;
    ChemistryWorld truthAtFirstBond{};
    ChemistryWorld truthAtMid{};

    for (Tick t = 0U; t < kEndTick; ++t) {
        const std::size_t bondsBefore = prime.bonds.size();
        REQUIRE(primeSys.stepOnce(prime) == ChemistryStatus::Ok);
        if (firstBondTick == 0U && bondsBefore == 0U && prime.bonds.size() > 0U) {
            firstBondTick = prime.physics.core.clock.currentTick();
            truthAtFirstBond = prime;
        }
        if (prime.physics.core.clock.currentTick() == kMidTick) {
            truthAtMid = prime;
        }
    }
    const ChemistryWorld truthAtEnd = prime;
    const std::uint64_t endHash = ChemistrySystem::computeWorldHash(truthAtEnd);
    REQUIRE(firstBondTick > 0U);

    // 1. Independent deterministic run matches bit-for-bit
    {
        ChemistrySystem cloneSys{};
        ChemistryWorld clone = createReactiveWorld(kSeed, 0U);
        REQUIRE(cloneSys.stepTicks(clone, kEndTick) == ChemistryStatus::Ok);
        REQUIRE(clone.bitEquals(truthAtEnd));
        REQUIRE(ChemistrySystem::computeWorldHash(clone) == endHash);
    }

    // 2. SSD Hibernation mid-reaction -> wipe RAM -> wake -> finish bit-for-bit
    const std::filesystem::path snapDir = resolveTestSnapshotDir();
    std::error_code ec;
    std::filesystem::create_directories(snapDir, ec);
    const std::filesystem::path snapPath = snapDir / "test_phase2_exit_gate.dmrg3";
    std::filesystem::remove(snapPath, ec);

    {
        ChemistrySystem halfSys{};
        ChemistryWorld half = createReactiveWorld(kSeed, 0U);
        REQUIRE(halfSys.stepTicks(half, kMidTick) == ChemistryStatus::Ok);
        REQUIRE(ChemistrySystem::hibernateToFile(half, snapPath) == ChemSerializeStatus::Ok);
    }
    {
        ChemistryWorld woken{};
        REQUIRE(ChemistrySystem::wakeFromFile(snapPath, woken) == ChemSerializeStatus::Ok);
        ChemistrySystem resumeSys{};
        REQUIRE(resumeSys.stepTicks(woken, kEndTick - kMidTick) == ChemistryStatus::Ok);
        REQUIRE(woken.bitEquals(truthAtEnd));
        REQUIRE(ChemistrySystem::computeWorldHash(woken) == endHash);
    }
    std::filesystem::remove(snapPath, ec);

    // 3. Time-Travel Rewind to exact tick BEFORE first bond formation, then step once -> exact same bond forms!
    REQUIRE(primeSys.rewindToTick(prime, firstBondTick - 1U) == ChemistryStatus::Ok);
    REQUIRE(prime.bonds.empty());
    REQUIRE(primeSys.stepOnce(prime) == ChemistryStatus::Ok);
    REQUIRE(prime.bitEquals(truthAtFirstBond));

    // 4. Multiverse Thermal Butterfly Fork at Tick 150
    ChemistrySystem mvSys{};
    ChemistryWorld primeFork = createReactiveWorld(kSeed, 0U);
    REQUIRE(mvSys.stepTicks(primeFork, kMidTick) == ChemistryStatus::Ok);
    REQUIRE(primeFork.bitEquals(truthAtMid));

    ChemistryWorld realityA{};
    ChemistryWorld realityB{};
    REQUIRE(primeFork.forkReality(1U, 0x26A1ULL, realityA) == EngineStatus::Ok);
    REQUIRE(primeFork.forkReality(2U, 0x26B2ULL, realityB) == EngineStatus::Ok);

    // Inject a local thermal butterfly spike (+5.0) into one grid node of Reality B
    const Real oldNodeT = realityB.thermalField.temperatureGrid.getNode(1U, 1U, 1U);
    REQUIRE(realityB.thermalField.temperatureGrid.setNode(1U, 1U, 1U, oldNodeT + 5.0));

    REQUIRE(mvSys.stepTicks(primeFork, kEndTick - kMidTick) == ChemistryStatus::Ok);
    REQUIRE(mvSys.stepTicks(realityA, kEndTick - kMidTick) == ChemistryStatus::Ok);
    REQUIRE(mvSys.stepTicks(realityB, kEndTick - kMidTick) == ChemistryStatus::Ok);

    REQUIRE(primeFork.bitEquals(truthAtEnd));
    REQUIRE(ChemistrySystem::computeWorldHash(realityA) != ChemistrySystem::computeWorldHash(realityB));
    REQUIRE(!realityB.thermalField.bitEquals(primeFork.thermalField));
}

// Gate 6: Config-Driven Chemistry Fine-Tuning Proof (Zero C++ Recompilation).
void testGate6ConfigDrivenChemistryFineTuning() {
    const std::filesystem::path repoCfg = "config/chemistry_constants.json";
    if (std::filesystem::exists(repoCfg)) {
        ChemistryConstants repoChem{};
        REQUIRE(ChemistryConstants::loadFromFile(repoCfg, repoChem) == ConfigLoadStatus::Ok);
        REQUIRE(repoChem.isValid());
    }

    const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
    const std::filesystem::path cfgSlowNoChem = tmpDir / "_demiurge_gate2_slow_nochem.json";
    const std::filesystem::path cfgFastChem   = tmpDir / "_demiurge_gate2_fast_chem.json";

    {
        std::ofstream out(cfgSlowNoChem, std::ios::trunc);
        REQUIRE(out.is_open());
        out << R"({ "thermalDiffusivity": 0.05, "enableChemistry": false })";
    }
    {
        std::ofstream out(cfgFastChem, std::ios::trunc);
        REQUIRE(out.is_open());
        out << R"({ "thermalDiffusivity": 0.85, "enableChemistry": true })";
    }

    ChemistryConstants cSlow{};
    ChemistryConstants cFast{};
    REQUIRE(ChemistryConstants::loadFromFile(cfgSlowNoChem, cSlow) == ConfigLoadStatus::Ok);
    REQUIRE(ChemistryConstants::loadFromFile(cfgFastChem, cFast) == ConfigLoadStatus::Ok);

    auto runFromConfig = [](const ChemistryConstants& cfg, std::size_t& outBonds) -> Real {
        PhysicsConstants pc{};
        pc.setGravityEnabled(false);
        pc.setElectromagnetismEnabled(false);
        pc.setLennardJonesEnabled(true);

        ChemistryWorld w = ChemistryWorld::create(
            0x26C0AF16ULL, pc, cfg, SpeciesTable::createPrebioticDefaults(), 0.01, 0U);
        REQUIRE(w.thermalField.initialize(5U, 5U, 5U, 1.0, Vec3{-2.0, -2.0, -2.0}, 0.5, 5.0));
        REQUIRE(w.thermalField.temperatureGrid.setNode(2U, 2U, 2U, 20.0));
        REQUIRE(w.spawnAtom({.position = {-0.6, 0.0, 0.0}, .velocity = {0.5, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}) != kInvalidEntityID);
        REQUIRE(w.spawnAtom({.position = {+0.6, 0.0, 0.0}, .velocity = {-0.5, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}) != kInvalidEntityID);

        ChemistrySystem sys{};
        REQUIRE(sys.stepTicks(w, 40U) == ChemistryStatus::Ok);
        outBonds = w.bonds.size();
        return w.thermalField.temperatureGrid.getNode(2U, 2U, 2U);
    };

    std::size_t bondsSlow1 = 99U, bondsSlow2 = 99U, bondsFast = 0U;
    const Real peakSlow1 = runFromConfig(cSlow, bondsSlow1);
    const Real peakSlow2 = runFromConfig(cSlow, bondsSlow2);
    const Real peakFast  = runFromConfig(cFast, bondsFast);

    REQUIRE(peakSlow1 == peakSlow2);
    REQUIRE(bondsSlow1 == 0U && bondsSlow2 == 0U);
    REQUIRE(bondsFast == 1U);
    REQUIRE(peakFast < peakSlow1); // Higher thermalDiffusivity spreads central heat spike faster

    std::error_code ec;
    std::filesystem::remove(cfgSlowNoChem, ec);
    std::filesystem::remove(cfgFastChem, ec);
}

} // namespace

void runPhase2ExitGateTests() {
    testGate1EmergentPhaseTransitionGasLiquidSolid();
    testGate2MolecularFormationStabilityAndDissociation();
    testGate3NonEquilibriumGradientAndThermodynamicLaws();
    testGate4HighEnergyReactiveTorture();
    testGate5DeterminismHibernateTimeTravelAndMultiverse();
    testGate6ConfigDrivenChemistryFineTuning();
}

} // namespace demiurge::test