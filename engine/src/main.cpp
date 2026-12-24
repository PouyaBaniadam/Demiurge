#include "demiurge/biology/BiologyConstants.hpp"
#include "demiurge/biology/BiologySystem.hpp"
#include "demiurge/biology/BiologyWorld.hpp"
#include "demiurge/chemistry/BondSystem.hpp"
#include "demiurge/chemistry/ChemistryConstants.hpp"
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

    BiologyConstants bioConst{};
    const std::filesystem::path bioCfgPath = "config/biology_constants.json";
    const bool loadedBioCfg =
        std::filesystem::exists(bioCfgPath) &&
        (BiologyConstants::loadFromFile(bioCfgPath, bioConst) == ConfigLoadStatus::Ok);

    // Miniature prebiotic reactor + evolving diploid ecosystem demo.
    physConst.setGravityEnabled(false);
    physConst.setElectromagnetismEnabled(false);
    physConst.setLennardJonesEnabled(true);
    physConst.setSpeedLimitEnabled(true);
    physConst.ljEpsilon = 0.5;
    bioConst.maxCells = 64U;

    constexpr Real kFixedDt = 0.005;
    constexpr Tick kDemoTicks = 1200U; // 6.0 simulation seconds

    BiologyWorld world = BiologyWorld::create(
        kDefaultRngSeed, physConst, chemConst, SpeciesTable::createPrebioticDefaults(), bioConst, kFixedDt, 0U);

    world.chemistry.boundary.minBounds = {-3.5, -3.5, -3.5};
    world.chemistry.boundary.maxBounds = {+3.5, +3.5, +3.5};
    world.chemistry.boundary.wallStiffness = chemConst.wallStiffness;
    world.chemistry.boundary.setEnabled(true);

    if (!world.chemistry.thermalField.initialize(
            5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0},
            0.6, chemConst.thermalHeatCapacity,
            ThermalBoundaryMode::NeumannInsulated, chemConst.ambientTemperature)) {
        std::cerr << "[Demiurge] Failed to initialize ThermalField.\n";
        return EXIT_FAILURE;
    }
    if (world.chemistry.addEnergySource(EnergySource::makePointEmitter(1U, {0.0, 0.0, 0.0}, 2.5, 4.0)) ==
        kInvalidEntityID) {
        std::cerr << "[Demiurge] Failed to add EnergySource.\n";
        return EXIT_FAILURE;
    }
    if (!world.nutrientField.initialize(5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0}, 6.0, 25.0)) {
        std::cerr << "[Demiurge] Failed to initialize NutrientField.\n";
        return EXIT_FAILURE;
    }
    world.setAbiogenesisEnabled(true, 0.002);

    // Spawn 16 non-overlapping prebiotic atoms on a regular 4x2x2 lattice (spacing = 1.6 > sigma).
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
        const std::size_t ix = i % 4U;
        const std::size_t iy = (i / 4U) % 2U;
        const std::size_t iz = i / 8U;
        const Vec3 pos{
            -2.4 + (static_cast<Real>(ix) * 1.6),
            -0.8 + (static_cast<Real>(iy) * 1.6),
            -0.8 + (static_cast<Real>(iz) * 1.6)
        };
        const std::uint32_t sp = speciesPalette[i];
        const SpeciesDefinition* def = world.chemistry.species.getSpecies(sp);
        if (world.chemistry.spawnAtom({
                .position = pos,
                .velocity = world.chemistry.physics.core.rng.nextUnitVec3() * 0.85,
                .mass = (def != nullptr) ? def->referenceMass : 1.0,
                .speciesId = sp
            }) == kInvalidEntityID) {
            std::cerr << "[Demiurge] Failed to spawn prebiotic atom " << i << ".\n";
            return EXIT_FAILURE;
        }
    }

    // Seed 6 suboptimal diploid founder organisms to kick off visible ecology & evolution.
    for (std::size_t i = 0U; i < 6U; ++i) {
        const Vec3 pos{
            world.chemistry.physics.core.rng.nextReal(-2.0, 2.0),
            world.chemistry.physics.core.rng.nextReal(-2.0, 2.0),
            world.chemistry.physics.core.rng.nextReal(-2.0, 2.0)
        };
        if (world.spawnFounderCell(pos, 8.0, 2U, true) == 0U) {
            std::cerr << "[Demiurge] Failed to spawn founder cell " << i << ".\n";
            return EXIT_FAILURE;
        }
    }

    BiologySystem system;
    system.reserveWorkspaces(world.chemistry.physics.particles.size(),
                             world.chemistry.thermalField.temperatureGrid.totalNodes(),
                             world.nutrientField.nutrientGrid.totalNodes());
    if (system.primeAccelerations(world) != BiologyStatus::Ok) {
        std::cerr << "[Demiurge] Fatal error during initial force priming.\n";
        return EXIT_FAILURE;
    }

    if (system.stepTicks(world, kDemoTicks) != BiologyStatus::Ok) {
        std::cerr << "[Demiurge] Fatal error during headless Layers 0–3 simulation.\n";
        return EXIT_FAILURE;
    }

    const MoleculeInventory molecules =
        BondSystem::analyzeMolecules(world.chemistry.physics.particles, world.chemistry.bonds);
    const std::uint64_t worldHash = BiologySystem::computeWorldHash(world);

    std::cout << "[Demiurge Engine | Layers 0–3 Ready]\n"
              << "  Configs     : Phys=" << (loadedPhysCfg ? "json" : "def")
              << " Chem=" << (loadedChemCfg ? "json" : "def")
              << " Bio=" << (loadedBioCfg ? "json" : "def") << "\n"
              << "  Seed        : 0x" << std::hex << std::uppercase << world.chemistry.physics.core.initialSeed << std::dec << "\n"
              << "  Current Tick: " << world.chemistry.physics.core.clock.currentTick()
              << " (" << std::fixed << std::setprecision(2) << world.chemistry.physics.core.clock.elapsedTime() << "s)\n"
              << "  Chemistry   : " << molecules.totalAtoms << " atoms, " << molecules.totalBonds
              << " bonds (" << molecules.moleculeCount << " molecules)\n"
              << "  Cells       : " << world.cells.size() << " alive (births +"
              << world.telemetry.birthsAsexualTotal << "A/" << world.telemetry.birthsSexualTotal
              << "S, abiogen " << world.telemetry.abiogenesisEventsTotal << ")\n"
              << "  Mutations   : " << world.telemetry.mutations.totalSubstitutions << " SNVs, "
              << world.telemetry.mutations.dnaDamageEvents << " dmg / "
              << world.telemetry.mutations.dnaRepairsSucceeded << " repaired\n"
              << "  Avg Metab   : " << std::setprecision(4) << world.meanMetabolicEfficiency() << "\n"
              << "  Nutrients   : " << std::setprecision(2) << world.nutrientField.totalNutrientEnergy() << "\n"
              << "  World Hash  : 0x" << std::hex << std::uppercase
              << std::setw(16) << std::setfill('0') << worldHash << std::dec << "\n";

    return EXIT_SUCCESS;
}
