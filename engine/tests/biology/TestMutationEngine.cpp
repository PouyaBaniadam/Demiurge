#include "biology/BiologyTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/biology/GeneExpression.hpp"
#include "demiurge/biology/MutationEngine.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>

namespace demiurge::test {

// --- Compile-Time ABI Contracts: Subtask 3.3 ---
static_assert(sizeof(MutationLedger) == 160,
              "MutationLedger must remain exactly 160 bytes with zero implicit padding.");
static_assert(alignof(MutationLedger) == alignof(std::uint64_t), "MutationLedger alignment mismatch.");
static_assert(std::is_trivially_copyable_v<MutationLedger>, "MutationLedger must be trivially copyable.");
static_assert(std::is_standard_layout_v<MutationLedger>, "MutationLedger must have standard layout.");

namespace {

void setCodonAt(Chromosome& chr, std::size_t baseOffset, std::uint8_t codon) {
    const auto b = GeneticCode::decodeCodon(codon);
    chr.bases[baseOffset]      = b[0];
    chr.bases[baseOffset + 1U] = b[1];
    chr.bases[baseOffset + 2U] = b[2];
}

void testMutationLedgerAbiAndTiTvOxidativeBias() {
    MutationLedger ledger{};
    ledger.transitions = 42U;
    ledger.oxidativeLesions = 7U;
    ledger.recombinationCrossovers = 3U;

    // Dirty 0xAA memory round-trip proves zero implicit padding
    std::byte raw[sizeof(MutationLedger)]{};
    std::memcpy(raw, &ledger, sizeof(MutationLedger));
    alignas(MutationLedger) std::byte dirty[sizeof(MutationLedger)];
    std::memset(dirty, 0xAA, sizeof(dirty));
    std::memcpy(dirty, raw, sizeof(MutationLedger));
    MutationLedger restored{};
    std::memcpy(&restored, dirty, sizeof(MutationLedger));
    REQUIRE(ledger.bitEquals(restored));

    // Verify Ti/Tv ratio ~ 2.0 when kappa = 4.0 and oxidative G->T bias = 0.80
    BiologyConstants c{};
    c.transitionTransversionKappa = 4.0;
    c.oxidativeGToTBias = 0.80;
    DeterministicRNG rng(0x33717A10ULL);

    std::size_t ti = 0U, tv = 0U;
    std::size_t gToT = 0U, gToC = 0U;
    constexpr std::size_t kSamples = 40000U;

    for (std::size_t i = 0U; i < kSamples; ++i) {
        const auto base = static_cast<Nucleotide>(i % 4U);
        const Nucleotide mut = MutationEngine::pickMutatedBase(base, c, rng);
        REQUIRE(mut != base);
        if (GeneticCode::isTransition(base, mut)) {
            ++ti;
        } else {
            ++tv;
            if (base == Nucleotide::G) {
                if (mut == Nucleotide::T) ++gToT;
                else if (mut == Nucleotide::C) ++gToC;
            }
        }
    }

    const Real tiTvRatio = static_cast<Real>(ti) / static_cast<Real>(tv);
    const Real oxFrac = static_cast<Real>(gToT) / static_cast<Real>(gToT + gToC);
    REQUIRE(tiTvRatio > 1.80 && tiTvRatio < 2.20);
    REQUIRE(oxFrac > 0.72 && oxFrac < 0.88);
}

void testThreeTierFidelityKnockoutAndMutationalCollapse() {
    const Genome founder = Genome::createWildTypeGenome(1U);
    BiologyConstants c{};
    c.baseReplicationErrorRate = 0.02;
    c.proofreadingRetentionFactor = 0.005;   // 200x
    c.mismatchRepairRetentionFactor = 0.05;  // 20x (4000x combined)
    c.indelToSubstitutionRatio = 0.0;
    c.structuralMutationRate = 0.0;

    DeterministicRNG rngHealthy(0x33F1DE11ULL);
    DeterministicRNG rngNoProof(0x33F1DE11ULL);
    DeterministicRNG rngDoubleKo(0x33F1DE11ULL);

    MutationLedger lHealthy{}, lNoProof{}, lDoubleKo{};
    std::size_t lethalDoubleKo = 0U;

    constexpr std::size_t kTrials = 1500U;
    for (std::size_t t = 0U; t < kTrials; ++t) {
        Genome gH = MutationEngine::reproduceAsexual(founder, 1.0, 1.0, c, rngHealthy, &lHealthy);
        Genome gP = MutationEngine::reproduceAsexual(founder, 0.0, 1.0, c, rngNoProof, &lNoProof);
        Genome gD = MutationEngine::reproduceAsexual(founder, 0.0, 0.0, c, rngDoubleKo, &lDoubleKo);
        REQUIRE(gH.isValid() && gP.isValid() && gD.isValid());
        if (!GeneExpression::express(gD).viable()) {
            ++lethalDoubleKo;
        }
    }

    // Proofreading knockout & double knockout cause massive mutation escalation & real lethality
    REQUIRE(lDoubleKo.totalSubstitutions > lNoProof.totalSubstitutions * 8U);
    REQUIRE(lNoProof.totalSubstitutions > lHealthy.totalSubstitutions * 50U);
    REQUIRE(lDoubleKo.silentMutations > 0U);
    REQUIRE(lDoubleKo.nonsenseMutations > 0U);
    REQUIRE(lethalDoubleKo > 100U); // Real mutational meltdown!
    REQUIRE(lDoubleKo.totalSubstitutions == lDoubleKo.transitions + lDoubleKo.transversions);
}

void testIndelsAndStructuralRearrangementsPreserveValidity() {
    const Genome founder = Genome::createWildTypeGenome(1U);
    BiologyConstants c{};
    c.baseReplicationErrorRate = 0.01;
    c.proofreadingRetentionFactor = 1.0;
    c.mismatchRepairRetentionFactor = 1.0;
    c.indelToSubstitutionRatio = 0.5;
    c.structuralMutationRate = 0.8;
    c.maxGenomeLengthBases = 2048U;

    DeterministicRNG rng(0x335720C7ULL);
    MutationLedger ledger{};

    for (std::size_t t = 0U; t < 400U; ++t) {
        Genome child = founder;
        MutationEngine::mutateChromosome(child.strandA, 0.0, 0.0, c, rng, &ledger);
        REQUIRE(child.isValid(c.maxGenomeLengthBases));
    }

    REQUIRE(ledger.frameshiftIndels > 0U);
    REQUIRE(ledger.inFrameIndels > 0U);
    REQUIRE(ledger.geneDuplications > 0U);
    REQUIRE(ledger.geneDeletions > 0U);
    REQUIRE(ledger.segmentInversions > 0U);
}

void testThermalDamageGcStabilityAndRepairCost() {
    BiologyConstants c{};
    c.thermalDamageRate = 0.004;
    c.thermalDenaturationTemp = 5.0;
    c.repairEnergyCost = 0.5;

    // 1. Cold zero-temperature environment causes strictly zero damage
    {
        Genome g = Genome::createWildTypeGenome(1U);
        DeterministicRNG rng(0x33C01D00ULL);
        const ThermalDamageReport rep = MutationEngine::applyThermalDamage(g, 0.0, 1.0, 10.0, c, rng);
        REQUIRE(rep.newUnrepairedLesions == 0U && rep.repairedLesions == 0U && rep.repairEnergySpent == 0.0);
    }

    // 2. Healthy MMR + energy repairs majority of lesions and bills ATP cost
    {
        Genome g = Genome::createWildTypeGenome(1U);
        DeterministicRNG rng(0x332E9A12ULL);
        MutationLedger repLedger{};
        Real spent = 0.0;
        std::uint32_t fixed = 0U, unfixed = 0U;
        for (int tick = 0; tick < 500; ++tick) {
            const ThermalDamageReport r = MutationEngine::applyThermalDamage(g, 6.0, 1.0, 10.0, c, rng, &repLedger);
            spent += r.repairEnergySpent;
            fixed += r.repairedLesions;
            unfixed += r.newUnrepairedLesions;
        }
        REQUIRE(fixed > unfixed * 2U);
        REQUIRE(spent > 0.0);
        REQUIRE(repLedger.dnaRepairsSucceeded == fixed);
        REQUIRE(g.isValid());
    }

    // 3. Starved cell (energy = 0) or MMR-dead cell cannot repair -> accumulates unrepaired lesions
    {
        Genome g = Genome::createWildTypeGenome(1U);
        DeterministicRNG rng(0x332E9A12ULL);
        std::uint32_t fixed = 0U, unfixed = 0U;
        for (int tick = 0; tick < 500; ++tick) {
            const ThermalDamageReport r = MutationEngine::applyThermalDamage(g, 6.0, 1.0, 0.0, c, rng);
            fixed += r.repairedLesions;
            unfixed += r.newUnrepairedLesions;
        }
        REQUIRE(fixed == 0U);
        REQUIRE(unfixed > 100U);
    }

    // 4. GC-rich DNA resists thermal damage better than AT-rich DNA of identical length
    auto countDamage = [&](Nucleotide base) -> std::uint64_t {
        Genome g{};
        g.ploidy = 1U;
        g.strandA.bases.assign(100U, base);
        BiologyConstants dmgC = c;
        dmgC.thermalDamageRate = 0.002;
        DeterministicRNG rng(0x336C57ABULL);
        MutationLedger l{};
        for (int t = 0; t < 2000; ++t) {
            (void)MutationEngine::applyThermalDamage(g, 4.0, 0.0, 0.0, dmgC, rng, &l);
        }
        return l.dnaDamageEvents;
    };
    const std::uint64_t atDamage = countDamage(Nucleotide::A);
    const std::uint64_t gcDamage = countDamage(Nucleotide::G);
    REQUIRE(gcDamage < atDamage);
}

void testMendelianSegregationMullersRatchetCrossoverAndHgt() {
    // 1. Mendelian 3:1 viable:lethal ratio from Aa x Aa (recessive StartLoss on MetabolicEnzyme)
    const Genome wt = Genome::createWildTypeGenome(2U);
    const GeneLocus& metLoc = wt.strandA.loci[0];
    const GeneLocus& memLoc = wt.strandA.loci[static_cast<std::size_t>(GeneDomain::MembraneStability)];

    Genome carrier = wt;
    setCodonAt(carrier.strandB, metLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));

    BiologyConstants noMut{};
    noMut.setEvolutionEnabled(false);
    noMut.setSexualRecombEnabled(false);
    DeterministicRNG mRng(0x333E4D31ULL);

    std::size_t viableKids = 0U;
    std::size_t lethalKids = 0U;
    constexpr std::size_t kOffspring = 2000U;

    for (std::size_t i = 0U; i < kOffspring; ++i) {
        const Genome kid = MutationEngine::reproduceSexual(carrier, carrier, 1.0, 1.0, 1.0, 1.0, noMut, mRng);
        const PhenotypeProfile p = GeneExpression::express(kid);
        if (p.viable()) {
            ++viableKids;
        } else {
            REQUIRE(p.lethalReason == LethalReason::StartLossKnockout);
            ++lethalKids;
        }
    }
    const Real lethalFrac = static_cast<Real>(lethalKids) / static_cast<Real>(kOffspring);
    REQUIRE(viableKids + lethalKids == kOffspring);
    REQUIRE(lethalFrac > 0.21 && lethalFrac < 0.29); // Classic Mendelian 25% recessive!

    // 2. Muller's Ratchet rescue via homologous crossing-over:
    //    strandA has broken Met + healthy Mem; strandB has healthy Met + broken Mem.
    //    Recombination generates fully healthy recombinant gametes!
    Genome doubleHet = wt;
    setCodonAt(doubleHet.strandA, metLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    setCodonAt(doubleHet.strandB, memLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));

    BiologyConstants recombC{};
    recombC.setSexualRecombEnabled(true);
    recombC.sexualRecombinationRate = 1.0;
    DeterministicRNG rRng(0x33C20550ULL);
    MutationLedger rLedger{};

    bool sawRescuedHealthyGamete = false;
    for (int i = 0; i < 64; ++i) {
        Genome gamete{};
        gamete.ploidy = 1U;
        gamete.strandA = MutationEngine::formGamete(doubleHet, recombC, rRng, &rLedger);
        REQUIRE(gamete.isValid());
        const PhenotypeProfile gp = GeneExpression::express(gamete);
        if (gp.viable() && gp.defectiveAlleleCount == 0U) {
            sawRescuedHealthyGamete = true;
        }
    }
    REQUIRE(rLedger.recombinationCrossovers == 64U);
    REQUIRE(sawRescuedHealthyGamete);

    // 3. Horizontal Gene Transfer transfers an intact gene block from donor -> recipient
    Genome donor = Genome::createWildTypeGenome(1U);
    Genome recipient = Genome::createWildTypeGenome(1U);
    // Delete ThermalStressTolerance (last locus) from recipient
    const std::size_t hspIdx = static_cast<std::size_t>(GeneDomain::ThermalStressTolerance);
    recipient.strandA.loci.erase(recipient.strandA.loci.begin() + static_cast<std::ptrdiff_t>(hspIdx));
    REQUIRE(GeneExpression::express(recipient).thermalStressTolerance == 0.0);

    // Isolate donor to contain only ThermalStressTolerance for deterministic transfer proof
    Genome hspDonor{};
    hspDonor.ploidy = 1U;
    hspDonor.strandA = donor.strandA;
    const GeneLocus hspLocus = donor.strandA.loci[hspIdx];
    hspDonor.strandA.loci = {hspLocus};

    BiologyConstants hgtC{};
    hgtC.setHorizontalTransferEnabled(true);
    MutationLedger hgtLedger{};
    REQUIRE(MutationEngine::horizontalGeneTransfer(hspDonor, recipient, hgtC, rRng, &hgtLedger));
    REQUIRE(hgtLedger.horizontalTransfers == 1U);
    REQUIRE(recipient.isValid());
    REQUIRE(GeneExpression::express(recipient).thermalStressTolerance > 1.0);

    // 4. Bit-for-bit determinism proof across identical seeds
    BiologyConstants detC{};
    detC.baseReplicationErrorRate = 0.05;
    detC.proofreadingRetentionFactor = 1.0;
    detC.mismatchRepairRetentionFactor = 1.0;
    detC.indelToSubstitutionRatio = 0.25;
    detC.structuralMutationRate = 0.5;
    DeterministicRNG rng1(0x33DE7E23ULL), rng2(0x33DE7E23ULL);
    MutationLedger l1{}, l2{};
    Genome d1 = Genome::createWildTypeGenome(2U);
    Genome d2 = Genome::createWildTypeGenome(2U);
    for (int i = 0; i < 20; ++i) {
        d1 = MutationEngine::reproduceAsexual(d1, 0.0, 0.0, detC, rng1, &l1);
        d2 = MutationEngine::reproduceAsexual(d2, 0.0, 0.0, detC, rng2, &l2);
    }
    REQUIRE(d1.bitEquals(d2));
    REQUIRE(l1.bitEquals(l2));
}

} // namespace

void runMutationEngineTests() {
    testMutationLedgerAbiAndTiTvOxidativeBias();
    testThreeTierFidelityKnockoutAndMutationalCollapse();
    testIndelsAndStructuralRearrangementsPreserveValidity();
    testThermalDamageGcStabilityAndRepairCost();
    testMendelianSegregationMullersRatchetCrossoverAndHgt();
}

} // namespace demiurge::test