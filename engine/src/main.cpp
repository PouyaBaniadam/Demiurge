#include "demiurge/chemistry/BondSystem.hpp"
#include "demiurge/chemistry/ChemistryConstants.hpp"
#include "demiurge/chemistry/ChemistrySystem.hpp"
#include "demiurge/chemistry/ChemistryWorld.hpp"
#include "demiurge/chemistry/ThermodynamicsDiagnostics.hpp"
#include "demiurge/physics/PhysicsConstants.hpp"
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>

int main() {
    using namespace demiurge;

    PhysicsConstants physConst{};
    const std::filesystem::path physCfgPath = "config/universe_constants.json";
    const bool loadedPhysCfg =
        std::filesystem::exists(physCfgPath) &&
        (PhysicsConstants::loadFromFile(physCfgPath, physConst) == ConfigLoadStatus::Ok);

    ChemistryConstants chemConst{};
    const std::filesystem::path chemCfgPath = "config/chemistry_constants.json";
    const bool loadedChemCfg =
        std::filesystem::exists(chemCfgPath) &&
        (ChemistryConstants::loadFromFile(chemCfgPath, chemConst) == ConfigLoadStatus::Ok);

    // Disable long-range gravity/EM in this miniature prebiotic reactor demo so covalent & thermal effects shine.
    physConst.setGravityEnabled(false);
    physConst.setElectromagnetismEnabled(false);
    physConst.setLennardJonesEnabled(true);
    physConst.setSpeedLimitEnabled(true);

    constexpr Real kFixedDt = 0.005;
    constexpr Tick kDemoTicks = 1000U; // 5.0 simulation seconds

    ChemistryWorld world = ChemistryWorld::create(
        kDefaultRngSeed, physConst, chemConst, SpeciesTable::createPrebioticDefaults(), kFixedDt, 0U);

    // Configure C1-smooth soft confining reactor box and 3D continuum thermal field.
    world.boundary.minBounds = {-3.5, -3.5, -3.5};
    world.boundary.maxBounds = {+3.5, +3.5, +3.5};
    world.boundary.wallStiffness = chemConst.wallStiffness;
    world.boundary.setEnabled(true);

    if (!world.thermalField.initialize(5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0},
                                       0.8, chemConst.thermalHeatCapacity,
                                       ThermalBoundaryMode::NeumannInsulated,
                                       chemConst.ambientTemperature)) {
        std::cerr << "[Demiurge] Failed to initialize Layer 2 ThermalField.\n";
        return EXIT_FAILURE;
    }

    // Add a gentle central "Sun / Hydrothermal Vent" heat emitter.
    if (world.addEnergySource(EnergySource::makePointEmitter(1U, {0.0, 0.0, 0.0}, 2.5, 4.0)) ==
        kInvalidEntityID) {
        std::cerr << "[Demiurge] Failed to add EnergySource.\n";
        return EXIT_FAILURE;
    }

    // Spawn a deterministic prebiotic mixture (C, O, N, H, Inert) inside the reactor.
    const std::uint32_t speciesPalette[16] = {
        StandardSpecies::kCarbon,   StandardSpecies::kCarbon,
        StandardSpecies::kOxygen,   StandardSpecies::kOxygen,
        StandardSpecies::kNitrogen, StandardSpecies::kInert,
        StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
        StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
        StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
        StandardSpecies::kHydrogen, StandardSpecies::kHydrogen,
        StandardSpecies::kHydrogen, StandardSpecies::kHydrogen
    };

    for (std::size_t i = 0U; i < 16U; ++i) {
        const std::uint32_t sp = speciesPalette[i];
        const SpeciesDefinition* def = world.species.getSpecies(sp);
        const Vec3 pos{
            world.physics.core.rng.nextReal(-2.2, 2.2),
            world.physics.core.rng.nextReal(-2.2, 2.2),
            world.physics.core.rng.nextReal(-2.2, 2.2)
        };
        const Vec3 vel = world.physics.core.rng.nextUnitVec3() * 1.1;
        if (world.spawnAtom({
                .position = pos,
                .velocity = vel,
                .mass = (def != nullptr) ? def->referenceMass : 1.0,
                .speciesId = sp
            }) == kInvalidEntityID) {
            std::cerr << "[Demiurge] Failed to spawn prebiotic atom " << i << ".\n";
            return EXIT_FAILURE;
        }
    }

    ChemistrySystem system;
    system.reserveWorkspaces(world.physics.particles.size(), world.thermalField.temperatureGrid.totalNodes());
    if (system.primeAccelerations(world) != ChemistryStatus::Ok) {
        std::cerr << "[Demiurge] Fatal error during initial force priming.\n";
        return EXIT_FAILURE;
    }

    const Real initialTotalE = system.computeTotalEnergy(world);

    if (system.stepTicks(world, kDemoTicks) != ChemistryStatus::Ok) {
        std::cerr << "[Demiurge] Fatal error during headless Layers 0–2 simulation.\n";
        return EXIT_FAILURE;
    }

    const UniverseEnergyBreakdown finalBreakdown = system.computeEnergyBreakdown(world);
    const FirstLawAudit firstLaw = ThermodynamicsDiagnostics::auditFirstLaw(
        initialTotalE,
        finalBreakdown.totalEnergy(),
        world.telemetry.cumulativeEnergyInjected,
        world.telemetry.cumulativeEnergyExtracted,
        world.telemetry.cumulativeBoundaryHeatFlux,
        world.telemetry.cumulativeUncoupledBathEnergy,
        world.telemetry.cumulativeUnboundedReactionHeat);

    const MoleculeInventory molecules = BondSystem::analyzeMolecules(world.physics.particles, world.bonds);
    const Real tKin = ThermodynamicsDiagnostics::computeKineticTemperature(
        world.physics.particles, world.chemConstants.boltzmannConstant);
    const std::uint64_t worldHash = ChemistrySystem::computeWorldHash(world);

    std::cout << "[Demiurge Engine | Layers 0–2 Ready]\n"
              << "  Physics Cfg : " << (loadedPhysCfg ? "config/universe_constants.json" : "built-in defaults") << "\n"
              << "  Chem Cfg    : " << (loadedChemCfg ? "config/chemistry_constants.json" : "built-in defaults") << "\n"
              << "  Seed        : 0x" << std::hex << std::uppercase << world.physics.core.initialSeed << std::dec << "\n"
              << "  Current Tick: " << world.physics.core.clock.currentTick()
              << " (" << std::fixed << std::setprecision(2) << world.physics.core.clock.elapsedTime() << "s)\n"
              << "  Atoms/Bonds : " << molecules.totalAtoms << " atoms, " << molecules.totalBonds
              << " active bonds (" << molecules.moleculeCount << " molecules, max size "
              << molecules.maxMoleculeSize << ")\n"
              << "  Reactions   : +" << world.telemetry.bondsFormedTotal << " formed / -"
              << world.telemetry.bondsBrokenTotal << " broken\n"
              << "  Temp (K/Fld): " << std::setprecision(4) << tKin << " / "
              << world.thermalField.meanTemperature() << "\n"
              << "  Energy (E0) : " << std::setprecision(6) << initialTotalE << "\n"
              << "  Energy (Ef) : " << finalBreakdown.totalEnergy()
              << " (1st-law rel residual: " << std::scientific << std::setprecision(3)
              << firstLaw.relativeResidual << ")\n"
              << "  World Hash  : 0x" << std::hex << std::uppercase
              << std::setw(16) << std::setfill('0') << worldHash << std::dec << "\n";

    return EXIT_SUCCESS;
}