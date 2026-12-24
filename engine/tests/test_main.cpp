#include "TestHarness.hpp"
#include "biology/BiologyTests.hpp"
#include "chemistry/ChemistryTests.hpp"
#include "core/CoreTests.hpp"
#include "physics/PhysicsTests.hpp"
#include <cstdlib>
#include <iostream>

int main() {
    using namespace demiurge::test;

    std::cout << "=== Demiurge Engine | Strict Verification Suite ===\n";

    // --- Layer 0: Core Spacetime & Determinism ---
    runSuite("0.1 Space & Vec3", runVec3Tests);
    runSuite("0.2 Deterministic Clock", runClockTests);
    runSuite("0.3 DeterministicRNG", runDeterministicRngTests);
    runSuite("0.4 UniverseState & Serializer", runStateSerializerTests);
    runSuite("0.5 SimulationEngine", runSimulationEngineTests);

    // --- Layer 1: Physics, Particles & Force Laws ---
    runSuite("1.1 PhysicsConstants & Pool", runParticlePoolTests);
    runSuite("1.2 Integrator & Diagnostics", runIntegratorTests);
    runSuite("1.3a Fundamental Force Laws", runForceLawsTests);
    runSuite("1.3b Hybrid FieldGrid & IField", runFieldGridTests);
    runSuite("1.4 SpatialHashGrid O(N)", runSpatialHashGridTests);
    runSuite("1.5 World, Serializer v2 & Sys", runPhysicsWorldTests);
    runSuite("1.6 Phase 1 Exit Gate", runPhase1ExitGateTests);

    // --- Layer 2: Thermodynamics & Emergent Chemistry ---
    runSuite("2.1 Chemistry Config & Species", runChemistryConfigTests);
    runSuite("2.2 BondGraph, Morse & Kinetics", runBondSystemTests);
    runSuite("2.3 ThermalField & EnergySources", runThermodynamicsTests);
    runSuite("2.4 Thermodynamics Diagnostics", runThermoDiagnosticsTests);
    runSuite("2.5 ChemWorld, DMGCHEM v3 & Sys", runChemistryWorldTests);
    runSuite("2.6 Phase 2 Exit Gate", runPhase2ExitGateTests);

    // --- Layer 3: Abiogenesis, Real Genetics & Evolution ---
    runSuite("3.1 Bio Constants & GeneticCode", runBiologyConfigTests);
    runSuite("3.2 Diploid Genome & Expression", runGeneExpressionTests);
    runSuite("3.3 Mutation, Repair & Meiosis", runMutationEngineTests);
    runSuite("3.4 Nutrient, Cells & Metabolism", runMetabolismTests);
    runSuite("3.5 BioWorld, DMGBIO v4 & Sys", runBiologyWorldTests);
    runSuite("3.6 Phase 3 Exit Gate", runPhase3ExitGateTests);

    std::cout << "---------------------------------------------------\n";
    if (gFailedChecks > 0U) {
        std::cerr << "[Demiurge | Layers 0–3] FAILED: "
                  << gFailedChecks << " / " << gTotalChecks << " checks failed!\n";
        return EXIT_FAILURE;
    }

    std::cout << "[Demiurge | Layers 0–3] ALL STRICT TESTS PASSED ("
              << gTotalChecks << " checks, 0 failures).\n";
    return EXIT_SUCCESS;
}