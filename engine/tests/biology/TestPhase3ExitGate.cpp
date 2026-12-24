#include "biology/BiologyTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/biology/BiologySerializer.hpp"
#include "demiurge/biology/BiologySystem.hpp"
#include "demiurge/biology/BiologyWorld.hpp"
#include "demiurge/chemistry/SpeciesTable.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <system_error>
#include <vector>

namespace demiurge::test {

namespace {

void setCodonAt(Chromosome& chr, std::size_t baseOffset, std::uint8_t codon) {
    const auto b = GeneticCode::decodeCodon(codon);
    chr.bases[baseOffset]      = b[0];
    chr.bases[baseOffset + 1U] = b[1];
    chr.bases[baseOffset + 2U] = b[2];
}

// Gate 1: Real NCBI Standard Genetic Code physicochemical error-minimization vs. random codes.
void testGate1GeneticCodeErrorMinimizationVsRandom() {
    auto meanSingleBaseGrantham = [](const std::array<AminoAcid, GeneticCode::kCodonCount>& table) -> Real {
        Real sum = 0.0;
        std::size_t count = 0U;
        for (std::uint8_t c = 0U; c < GeneticCode::kCodonCount; ++c) {
            const AminoAcid oldAa = table[c];
            if (oldAa == AminoAcid::Stop) {
                continue;
            }
            const auto bases = GeneticCode::decodeCodon(c);
            for (std::size_t pos = 0U; pos < 3U; ++pos) {
                for (std::uint8_t alt = 0U; alt < 4U; ++alt) {
                    if (alt == static_cast<std::uint8_t>(bases[pos])) {
                        continue;
                    }
                    auto mutBases = bases;
                    mutBases[pos] = static_cast<Nucleotide>(alt);
                    const std::uint8_t mutC = GeneticCode::encodeCodon(mutBases[0], mutBases[1], mutBases[2]);
                    const AminoAcid newAa = table[mutC];
                    if (newAa == AminoAcid::Stop) {
                        continue;
                    }
                    sum += GeneticCode::granthamDistance(oldAa, newAa);
                    ++count;
                }
            }
        }
        return (count == 0U) ? 0.0 : (sum / static_cast<Real>(count));
    };

    const Real realMean = meanSingleBaseGrantham(GeneticCode::kStandardCodonTable);
    REQUIRE(realMean > 0.0 && realMean < 75.0);

    // Compare against 200 deterministically shuffled codon tables (stops preserved).
    DeterministicRNG rng(0x36C0DE01ULL);
    std::size_t randomWorseCount = 0U;
    Real randomMeanSum = 0.0;
    constexpr std::size_t kRandomCodes = 200U;

    std::vector<std::uint8_t> senseIndices;
    senseIndices.reserve(61U);
    for (std::uint8_t c = 0U; c < GeneticCode::kCodonCount; ++c) {
        if (GeneticCode::kStandardCodonTable[c] != AminoAcid::Stop) {
            senseIndices.push_back(c);
        }
    }

    for (std::size_t trial = 0U; trial < kRandomCodes; ++trial) {
        std::array<AminoAcid, GeneticCode::kCodonCount> shuffled = GeneticCode::kStandardCodonTable;
        for (std::size_t i = senseIndices.size() - 1U; i > 0U; --i) {
            const std::size_t j = static_cast<std::size_t>(rng.nextU64Bounded(static_cast<std::uint64_t>(i + 1U)));
            std::swap(shuffled[senseIndices[i]], shuffled[senseIndices[j]]);
        }
        const Real rMean = meanSingleBaseGrantham(shuffled);
        randomMeanSum += rMean;
        if (rMean > realMean) {
            ++randomWorseCount;
        }
    }

    const Real avgRandomMean = randomMeanSum / static_cast<Real>(kRandomCodes);
    REQUIRE(realMean < avgRandomMean * 0.70);
    REQUIRE(randomWorseCount >= 198U); // Better than >= 99% of random genetic codes!
}

// Gate 2: Real-world deleterious genetics — Mendelian 3:1 recessive unmasking,
// Eigen error catastrophe on DNA-repair knockout, and Muller's Ratchet rescue.
void testGate2DeleteriousRealityErrorCatastropheAndRatchet() {
    const Genome wtDiploid = Genome::createWildTypeGenome(2U);
    const GeneLocus& metLoc = wtDiploid.strandA.loci[0];
    const GeneLocus& memLoc = wtDiploid.strandA.loci[static_cast<std::size_t>(GeneDomain::MembraneStability)];

    // Part A: Mendelian 3:1 segregation from healthy heterozygous carriers (Aa x Aa)
    Genome carrier = wtDiploid;
    setCodonAt(carrier.strandB, metLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    const PhenotypeProfile carrierP = GeneExpression::express(carrier);
    REQUIRE(carrierP.viable());
    REQUIRE(carrierP.geneticLoad >= 0.9);

    BiologyConstants noMut{};
    noMut.setEvolutionEnabled(false);
    noMut.setSexualRecombEnabled(false);
    DeterministicRNG mRng(0x363E4D31ULL);
    std::size_t deadAa = 0U;
    constexpr std::size_t kCrossN = 1000U;
    for (std::size_t i = 0U; i < kCrossN; ++i) {
        const Genome kid = MutationEngine::reproduceSexual(carrier, carrier, 1.0, 1.0, 1.0, 1.0, noMut, mRng);
        const PhenotypeProfile kp = GeneExpression::express(kid);
        if (!kp.viable()) {
            REQUIRE(kp.lethalReason == LethalReason::StartLossKnockout);
            ++deadAa;
        }
    }
    const Real lethalFrac = static_cast<Real>(deadAa) / static_cast<Real>(kCrossN);
    REQUIRE(lethalFrac > 0.20 && lethalFrac < 0.30);

    // Part B: Proofreading + MMR sequence knockout drives Eigen Error Catastrophe
    const Genome wtHaploid = Genome::createWildTypeGenome(1U);
    Genome mutatorHaploid = wtHaploid;
    const GeneLocus& proofLoc = mutatorHaploid.strandA.loci[static_cast<std::size_t>(GeneDomain::PolymeraseProofreading)];
    const GeneLocus& mmrLoc = mutatorHaploid.strandA.loci[static_cast<std::size_t>(GeneDomain::MismatchRepair)];
    setCodonAt(mutatorHaploid.strandA, proofLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    setCodonAt(mutatorHaploid.strandA, mmrLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));

    const PhenotypeProfile healthyP = GeneExpression::express(wtHaploid);
    const PhenotypeProfile mutatorP = GeneExpression::express(mutatorHaploid);
    REQUIRE(healthyP.proofreadingActivity == 1.0 && healthyP.mismatchRepairActivity == 1.0);
    REQUIRE(mutatorP.proofreadingActivity == 0.0 && mutatorP.mismatchRepairActivity == 0.0);

    BiologyConstants eigenC{};
    eigenC.baseReplicationErrorRate = 0.03;
    eigenC.proofreadingRetentionFactor = 0.005;
    eigenC.mismatchRepairRetentionFactor = 0.05;
    eigenC.indelToSubstitutionRatio = 0.08;
    eigenC.structuralMutationRate = 0.02;

    auto runLineages = [&](const Genome& founder, DeterministicRNG& rng, MutationLedger& outL) -> std::size_t {
        std::size_t surviving = 0U;
        for (std::size_t lin = 0U; lin < 40U; ++lin) {
            Genome g = founder;
            bool alive = true;
            for (int gen = 0; gen < 10; ++gen) {
                const PhenotypeProfile p = GeneExpression::express(g);
                if (!p.viable()) {
                    alive = false;
                    break;
                }
                g = MutationEngine::reproduceAsexual(
                    g, p.proofreadingActivity, p.mismatchRepairActivity, eigenC, rng, &outL);
            }
            if (alive && GeneExpression::express(g).viable()) {
                ++surviving;
            }
        }
        return surviving;
    };

    DeterministicRNG rngH(0x36E16E01ULL), rngM(0x36E16E01ULL);
    MutationLedger lH{}, lM{};
    const std::size_t healthySurvivors = runLineages(wtHaploid, rngH, lH);
    const std::size_t mutatorSurvivors = runLineages(mutatorHaploid, rngM, lM);

    REQUIRE(healthySurvivors >= 36U);     // Healthy repair preserves >= 90% of lineages
    REQUIRE(mutatorSurvivors <= 5U);      // Repair-deficient hypermutators suffer total meltdown!
    REQUIRE(lM.totalSubstitutions > lH.totalSubstitutions * 20U);

    // Part C: Sexual homologous crossing-over breaks Muller's Ratchet
    Genome doubleHet = wtDiploid;
    setCodonAt(doubleHet.strandA, metLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    setCodonAt(doubleHet.strandB, memLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));

    BiologyConstants recombC{};
    recombC.setSexualRecombEnabled(true);
    recombC.sexualRecombinationRate = 1.0;
    DeterministicRNG rRng(0x362A7C4EULL);
    bool rescued = false;
    for (int i = 0; i < 64; ++i) {
        Genome gam{};
        gam.ploidy = 1U;
        gam.strandA = MutationEngine::formGamete(doubleHet, recombC, rRng);
        const PhenotypeProfile gp = GeneExpression::express(gam);
        if (gp.viable() && gp.defectiveAlleleCount == 0U) {
            rescued = true;
            break;
        }
    }
    REQUIRE(rescued);
}

// Gate 3 (Blueprint Mandatory): Multi-Generation Natural Selection & Evolution under Finite Resources.
// Starts from suboptimal haploid founders; zero hardcoded directional bias.
void testGate3MultiGenerationNaturalSelection() {
    PhysicsConstants pc{};
    pc.setGravityEnabled(false);
    pc.setElectromagnetismEnabled(false);
    pc.setLennardJonesEnabled(false);

    ChemistryConstants cc{};
    cc.setChemistryEnabled(false);
    cc.setThermodynamicsEnabled(false);

    BiologyConstants bc{};
    bc.baseReplicationErrorRate = 0.015;
    bc.proofreadingRetentionFactor = 0.20;
    bc.mismatchRepairRetentionFactor = 1.0; // effRate ~ 0.003/bp -> steady mutations + real lethal load
    bc.indelToSubstitutionRatio = 0.02;
    bc.structuralMutationRate = 0.0;
    bc.baseMetabolicCost = 0.08;
    bc.genomeMaintenanceCostPerBase = 0.0005;
    bc.divisionEnergyThreshold = 10.0;
    bc.nutrientDiffusivity = 0.25;
    bc.nutrientInfluxRate = 0.35;           // Finite carrying-capacity bottleneck (~35 cells)
    bc.maxCells = 48U;
    bc.maxCellLifespanTicks = 800U;         // Forces generation turnover
    bc.setThermalDamageEnabled(false);
    bc.setSexualRecombEnabled(false);
    bc.setHorizontalTransferEnabled(false);

    BiologyWorld world = BiologyWorld::create(
        0x36DA2A14ULL, pc, cc, SpeciesTable::createPrebioticDefaults(), bc, 0.05, 0U);
    world.chemistry.boundary.minBounds = {-3.0, -3.0, -3.0};
    world.chemistry.boundary.maxBounds = {+3.0, +3.0, +3.0};
    world.chemistry.boundary.setEnabled(true);
    REQUIRE(world.nutrientField.initialize(3U, 3U, 3U, 3.0, Vec3{-3.0, -3.0, -3.0}, 12.0, 30.0));

    for (std::size_t i = 0U; i < 16U; ++i) {
        const Vec3 pos{
            world.chemistry.physics.core.rng.nextReal(-2.5, 2.5),
            world.chemistry.physics.core.rng.nextReal(-2.5, 2.5),
            world.chemistry.physics.core.rng.nextReal(-2.5, 2.5)
        };
        REQUIRE(world.spawnFounderCell(pos, 9.5, 1U, /*suboptimalTuning=*/true) != 0U);
    }

    const Real initialMeanMetab = world.meanMetabolicEfficiency();
    REQUIRE(initialMeanMetab > 0.10 && initialMeanMetab < 0.25);

    BiologySystem sys{};
    REQUIRE(sys.stepTicks(world, 6000U) == BiologyStatus::Ok);

    const Real finalMeanMetab = world.meanMetabolicEfficiency();
    REQUIRE(!world.cells.empty());
    REQUIRE(finalMeanMetab > initialMeanMetab * 1.30);     // Real Darwinian efficiency climb!
    REQUIRE(world.telemetry.birthsAsexualTotal >= 100U);
    REQUIRE(world.telemetry.deathsLethalMutationTotal > 0U); // Bad mutations really died!
    REQUIRE(world.telemetry.deathsSenescenceTotal > 0U);     // Generations really turned over!
    REQUIRE(world.telemetry.mutations.totalSubstitutions > 50U);
    REQUIRE(world.isValid(true));
}

// Gate 4: Layer 2 Abiogenesis Bridge, Thermal Lysis & Closed Biomass Recycling.
void testGate4AbiogenesisThermalLysisAndBiomassRecycling() {
    PhysicsConstants pc{};
    pc.setGravityEnabled(false);
    pc.setElectromagnetismEnabled(false);
    pc.setLennardJonesEnabled(true);
    pc.ljEpsilon = 0.5;

    ChemistryConstants cc{};
    cc.thermalDiffusivity = 0.2;
    cc.thermalCouplingRate = 0.5;
    cc.thermalHeatCapacity = 10.0;
    cc.wallStiffness = 80.0;

    BiologyConstants bc{};
    bc.abiogenesisMinMolSize = 4U;
    bc.thermalDenaturationTemp = 5.0;
    bc.divisionEnergyThreshold = 50.0;

    BiologyWorld world = BiologyWorld::create(
        0x36AB106EULL, pc, cc, SpeciesTable::createPrebioticDefaults(), bc, 0.01, 0U);
    world.chemistry.boundary.minBounds = {-3.5, -3.5, -3.5};
    world.chemistry.boundary.maxBounds = {+3.5, +3.5, +3.5};
    world.chemistry.boundary.setEnabled(true);
    REQUIRE(world.chemistry.thermalField.initialize(4U, 4U, 4U, 3.0, Vec3{-4.5, -4.5, -4.5}, 0.8, 10.0));
    REQUIRE(world.nutrientField.initialize(4U, 4U, 4U, 3.0, Vec3{-4.5, -4.5, -4.5}, 12.0, 40.0));
    world.setAbiogenesisEnabled(true, 1.0); // Deterministic nucleation once molecule exists

    // Start with ZERO cells, only an emergent 4-atom CH3 molecule in Layer 2
    const BondRule* chRule = world.chemistry.species.getBondRule(StandardSpecies::kCarbon, StandardSpecies::kHydrogen);
    REQUIRE(chRule != nullptr);
    const EntityID cId = world.chemistry.spawnAtom({.position = {0.0, 0.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon});
    const EntityID h1  = world.chemistry.spawnAtom({.position = {1.1, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen});
    const EntityID h2  = world.chemistry.spawnAtom({.position = {-1.1, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen});
    const EntityID h3  = world.chemistry.spawnAtom({.position = {0.0, 1.1, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen});
    REQUIRE(world.chemistry.bonds.addBondFromRule(cId, h1, *chRule, 0U) != kInvalidBondID);
    REQUIRE(world.chemistry.bonds.addBondFromRule(cId, h2, *chRule, 0U) != kInvalidBondID);
    REQUIRE(world.chemistry.bonds.addBondFromRule(cId, h3, *chRule, 0U) != kInvalidBondID);
    REQUIRE(world.cells.empty());

    BiologySystem sys{};
    REQUIRE(sys.stepOnce(world) == BiologyStatus::Ok);
    REQUIRE(world.telemetry.abiogenesisEventsTotal == 1U);
    REQUIRE(world.cells.size() == 1U);
    REQUIRE(world.cells[0].genome.ploidy == 1U);
    REQUIRE(world.telemetry.cumulativeSeedEnergyConsumed > 0.0);

    // Disable abiogenesis and trigger a lethal heat wave -> ThermalLysis + exact biomass recycling!
    world.setAbiogenesisEnabled(false, 0.0);
    world.chemistry.thermalField.temperatureGrid.fill(25.0);
    REQUIRE(sys.stepOnce(world) == BiologyStatus::Ok);
    REQUIRE(world.cells.empty());
    REQUIRE(world.telemetry.deathsThermalLysisTotal == 1U);
    REQUIRE(world.telemetry.cumulativeBiomassRecycled > 0.0);
}

// Gate 5: Determinism, DMGBIO v4 SSD Hibernation, Keyframe Rewind & Multiverse Evolutionary Forking.
void testGate5DeterminismHibernateRewindAndMultiverse() {
    auto createEco = [](Seed seed, EntityID branchId) -> BiologyWorld {
        PhysicsConstants pc{};
        pc.setGravityEnabled(false);
        pc.setElectromagnetismEnabled(false);
        pc.setLennardJonesEnabled(true);
        pc.ljEpsilon = 0.5;

        ChemistryConstants cc{};
        cc.thermalDiffusivity = 0.25;
        cc.thermalCouplingRate = 0.4;
        cc.thermalHeatCapacity = 8.0;

        BiologyConstants bc{};
        bc.baseReplicationErrorRate = 0.025;
        bc.proofreadingRetentionFactor = 0.2;
        bc.mismatchRepairRetentionFactor = 0.5;
        bc.divisionEnergyThreshold = 9.0;
        bc.nutrientInfluxRate = 0.2;
        bc.maxCells = 24U;

        BiologyWorld w = BiologyWorld::create(
            seed, pc, cc, SpeciesTable::createPrebioticDefaults(), bc, 0.01, branchId);
        w.chemistry.boundary.minBounds = {-3.0, -3.0, -3.0};
        w.chemistry.boundary.maxBounds = {+3.0, +3.0, +3.0};
        w.chemistry.boundary.setEnabled(true);
        REQUIRE(w.chemistry.thermalField.initialize(4U, 4U, 4U, 3.0, Vec3{-4.5, -4.5, -4.5}, 0.7, 8.0));
        REQUIRE(w.nutrientField.initialize(4U, 4U, 4U, 3.0, Vec3{-4.5, -4.5, -4.5}, 10.0, 30.0));
        for (std::size_t i = 0U; i < 6U; ++i) {
            const Vec3 pos{
                w.chemistry.physics.core.rng.nextReal(-1.5, 1.5),
                w.chemistry.physics.core.rng.nextReal(-1.5, 1.5),
                w.chemistry.physics.core.rng.nextReal(-1.5, 1.5)
            };
            REQUIRE(w.spawnFounderCell(pos, 8.5, 2U, true) != 0U);
        }
        return w;
    };

    constexpr Seed kSeed = 0x36D37E05ULL;
    constexpr Tick kMidTick = 120U;
    constexpr Tick kEndTick = 240U;

    EngineConfig cfg{};
    cfg.keyframeInterval = 60U;
    cfg.maxKeyframesPerBranch = 4U;
    cfg.preserveEarliestKeyframe = true;

    BiologySystem primeSys(cfg);
    BiologyWorld prime = createEco(kSeed, 0U);
    BiologyWorld truthAt91{};
    BiologyWorld truthAtMid{};

    for (Tick t = 0U; t < kEndTick; ++t) {
        REQUIRE(primeSys.stepOnce(prime) == BiologyStatus::Ok);
        if (prime.chemistry.physics.core.clock.currentTick() == 91U) truthAt91 = prime;
        if (prime.chemistry.physics.core.clock.currentTick() == kMidTick) truthAtMid = prime;
    }
    const BiologyWorld truthAtEnd = prime;
    const std::uint64_t endHash = BiologySystem::computeWorldHash(truthAtEnd);

    // 1. Independent clone matches bit-for-bit
    {
        BiologySystem cloneSys{};
        BiologyWorld clone = createEco(kSeed, 0U);
        REQUIRE(cloneSys.stepTicks(clone, kEndTick) == BiologyStatus::Ok);
        REQUIRE(clone.bitEquals(truthAtEnd));
        REQUIRE(BiologySystem::computeWorldHash(clone) == endHash);
    }

    // 2. SSD Hibernation mid-evolution -> wipe RAM -> wake -> finish bit-for-bit
    const std::filesystem::path snapDir = resolveTestSnapshotDir();
    std::error_code ec;
    std::filesystem::create_directories(snapDir, ec);
    const std::filesystem::path snapPath = snapDir / "test_phase3_exit_gate.dmrg4";
    std::filesystem::remove(snapPath, ec);
    {
        BiologySystem halfSys{};
        BiologyWorld half = createEco(kSeed, 0U);
        REQUIRE(halfSys.stepTicks(half, kMidTick) == BiologyStatus::Ok);
        REQUIRE(BiologySystem::hibernateToFile(half, snapPath) == BioSerializeStatus::Ok);
    }
    {
        BiologyWorld woken{};
        REQUIRE(BiologySystem::wakeFromFile(snapPath, woken) == BioSerializeStatus::Ok);
        BiologySystem resumeSys{};
        REQUIRE(resumeSys.stepTicks(woken, kEndTick - kMidTick) == BiologyStatus::Ok);
        REQUIRE(woken.bitEquals(truthAtEnd));
        REQUIRE(BiologySystem::computeWorldHash(woken) == endHash);
    }
    std::filesystem::remove(snapPath, ec);

    // 3. Keyframe rewind to evicted tick 91 reproduces exact historical state
    REQUIRE(primeSys.rewindToTick(prime, 91U) == BiologyStatus::Ok);
    REQUIRE(prime.bitEquals(truthAt91));

    // 4. Multiverse evolutionary fork: radiation mutation spike diverges Reality B while Prime stays exact
    BiologySystem mvSys{};
    BiologyWorld primeFork = createEco(kSeed, 0U);
    REQUIRE(mvSys.stepTicks(primeFork, kMidTick) == BiologyStatus::Ok);
    REQUIRE(primeFork.bitEquals(truthAtMid));

    BiologyWorld realityA{};
    BiologyWorld realityB{};
    REQUIRE(primeFork.forkReality(1U, 0x36A1ULL, realityA) == EngineStatus::Ok);
    REQUIRE(primeFork.forkReality(2U, 0x36B2ULL, realityB) == EngineStatus::Ok);

    // Inject a localized radiation burst (single-base substitution + higher error rate) in Reality B
    realityB.bioConstants.baseReplicationErrorRate = 0.25;
    if (!realityB.cells.empty()) {
        realityB.cells[0].genome.strandA.bases[0] =
            GeneticCode::transitionOf(realityB.cells[0].genome.strandA.bases[0]);
    }

    REQUIRE(mvSys.stepTicks(primeFork, kEndTick - kMidTick) == BiologyStatus::Ok);
    REQUIRE(mvSys.stepTicks(realityA, kEndTick - kMidTick) == BiologyStatus::Ok);
    REQUIRE(mvSys.stepTicks(realityB, kEndTick - kMidTick) == BiologyStatus::Ok);

    REQUIRE(primeFork.bitEquals(truthAtEnd));
    REQUIRE(BiologySystem::computeWorldHash(realityA) != BiologySystem::computeWorldHash(realityB));
    REQUIRE(!realityB.cells[0].genome.bitEquals(primeFork.cells[0].genome));
}

// Gate 6: Config-Driven Biology Fine-Tuning Proof (Zero C++ Recompilation).
void testGate6ConfigDrivenBiologyFineTuning() {
    const std::filesystem::path repoCfg = "config/biology_constants.json";
    if (std::filesystem::exists(repoCfg)) {
        BiologyConstants repoBio{};
        REQUIRE(BiologyConstants::loadFromFile(repoCfg, repoBio) == ConfigLoadStatus::Ok);
        REQUIRE(repoBio.isValid());
    }

    const std::filesystem::path tmpDir = std::filesystem::temp_directory_path();
    const std::filesystem::path cfgStatic = tmpDir / "_demiurge_gate3_no_evo.json";
    const std::filesystem::path cfgMutate = tmpDir / "_demiurge_gate3_high_mut.json";

    {
        std::ofstream out(cfgStatic, std::ios::trunc);
        REQUIRE(out.is_open());
        out << R"({ "enableEvolution": false, "enableThermalDamage": false, "divisionEnergyThreshold": 8.0, "maxCells": 16 })";
    }
    {
        std::ofstream out(cfgMutate, std::ios::trunc);
        REQUIRE(out.is_open());
        out << R"({ "enableEvolution": true, "enableThermalDamage": false, "baseReplicationErrorRate": 0.04, "proofreadingRetentionFactor": 1.0, "mismatchRepairRetentionFactor": 1.0, "divisionEnergyThreshold": 8.0, "maxCells": 16 })";
    }

    BiologyConstants cStatic{}, cMutate{};
    REQUIRE(BiologyConstants::loadFromFile(cfgStatic, cStatic) == ConfigLoadStatus::Ok);
    REQUIRE(BiologyConstants::loadFromFile(cfgMutate, cMutate) == ConfigLoadStatus::Ok);

    auto runFromBioCfg = [](const BiologyConstants& bc) -> std::uint64_t {
        PhysicsConstants pc{};
        pc.setGravityEnabled(false);
        pc.setElectromagnetismEnabled(false);
        pc.setLennardJonesEnabled(false);
        ChemistryConstants cc{};
        cc.setChemistryEnabled(false);
        cc.setThermodynamicsEnabled(false);

        BiologyWorld w = BiologyWorld::create(
            0x36C0AF16ULL, pc, cc, SpeciesTable::createPrebioticDefaults(), bc, 0.05, 0U);
        REQUIRE(w.nutrientField.initialize(3U, 3U, 3U, 3.0, Vec3{-3.0, -3.0, -3.0}, 10.0, 20.0));
        REQUIRE(w.spawnFounderCell({0.0, 0.0, 0.0}, 9.0, 1U, false) != 0U);

        BiologySystem sys{};
        REQUIRE(sys.stepTicks(w, 200U) == BiologyStatus::Ok);
        return w.telemetry.mutations.totalSubstitutions;
    };

    const std::uint64_t mutStatic1 = runFromBioCfg(cStatic);
    const std::uint64_t mutStatic2 = runFromBioCfg(cStatic);
    const std::uint64_t mutHigh    = runFromBioCfg(cMutate);

    REQUIRE(mutStatic1 == 0U && mutStatic2 == 0U);
    REQUIRE(mutHigh > 20U);

    std::error_code ec;
    std::filesystem::remove(cfgStatic, ec);
    std::filesystem::remove(cfgMutate, ec);
}

} // namespace

void runPhase3ExitGateTests() {
    testGate1GeneticCodeErrorMinimizationVsRandom();
    testGate2DeleteriousRealityErrorCatastropheAndRatchet();
    testGate3MultiGenerationNaturalSelection();
    testGate4AbiogenesisThermalLysisAndBiomassRecycling();
    testGate5DeterminismHibernateRewindAndMultiverse();
    testGate6ConfigDrivenBiologyFineTuning();
}

} // namespace demiurge::test