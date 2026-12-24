#include "biology/BiologyTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/biology/GeneExpression.hpp"
#include "demiurge/biology/Genome.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>

namespace demiurge::test {

// --- Compile-Time ABI Contracts: Subtask 3.2 ---
static_assert(sizeof(GeneLocus) == 48,
              "GeneLocus must remain exactly 48 bytes with zero implicit padding.");
static_assert(alignof(GeneLocus) == alignof(std::uint32_t), "GeneLocus alignment mismatch.");
static_assert(std::is_trivially_copyable_v<GeneLocus>, "GeneLocus must be trivially copyable.");
static_assert(std::is_standard_layout_v<GeneLocus>, "GeneLocus must have standard layout.");

static_assert(sizeof(PhenotypeProfile) == 88,
              "PhenotypeProfile must remain exactly 88 bytes with zero implicit padding.");
static_assert(alignof(PhenotypeProfile) == alignof(Real), "PhenotypeProfile alignment mismatch.");
static_assert(std::is_trivially_copyable_v<PhenotypeProfile>, "PhenotypeProfile must be trivially copyable.");
static_assert(std::is_standard_layout_v<PhenotypeProfile>, "PhenotypeProfile must have standard layout.");

namespace {

void setCodonAt(Chromosome& chr, std::size_t baseOffset, std::uint8_t codon) {
    const auto b = GeneticCode::decodeCodon(codon);
    chr.bases[baseOffset]      = b[0];
    chr.bases[baseOffset + 1U] = b[1];
    chr.bases[baseOffset + 2U] = b[2];
}

void testWildTypeSuboptimalAbiAndGcChemistry() {
    // 1. Dirty 0xAA memory round-trip on GeneLocus and PhenotypeProfile
    const Genome wt = Genome::createWildTypeGenome(2U);
    REQUIRE(wt.isValid());
    REQUIRE(wt.ploidy == 2U);
    REQUIRE(wt.strandA.loci.size() == kGeneDomainCount);

    const GeneLocus& loc0 = wt.strandA.loci[0];
    std::byte rawLoc[sizeof(GeneLocus)]{};
    std::memcpy(rawLoc, &loc0, sizeof(GeneLocus));
    alignas(GeneLocus) std::byte dirtyLoc[sizeof(GeneLocus)];
    std::memset(dirtyLoc, 0xAA, sizeof(dirtyLoc));
    std::memcpy(dirtyLoc, rawLoc, sizeof(GeneLocus));
    GeneLocus restoredLoc{};
    std::memcpy(&restoredLoc, dirtyLoc, sizeof(GeneLocus));
    REQUIRE(loc0.bitEquals(restoredLoc));

    const PhenotypeProfile wtPheno = GeneExpression::express(wt);
    REQUIRE(wtPheno.isValid());
    REQUIRE(wtPheno.viable());
    REQUIRE(wtPheno.lethalReason == LethalReason::None);
    REQUIRE(wtPheno.metabolicEfficiency > 1.2);
    REQUIRE(wtPheno.proofreadingActivity == 1.0);
    REQUIRE(wtPheno.mismatchRepairActivity == 1.0);
    REQUIRE(wtPheno.membraneStability > 1.2);
    REQUIRE(wtPheno.geneticLoad == 0.0);
    REQUIRE(wtPheno.proteotoxicityBurden == 0.0);
    REQUIRE(wtPheno.defectiveAlleleCount == 0U);
    REQUIRE(wtPheno.hasFrameshift == 0U && wtPheno.hasNonsense == 0U && wtPheno.hasStartLoss == 0U);

    std::byte rawPheno[sizeof(PhenotypeProfile)]{};
    std::memcpy(rawPheno, &wtPheno, sizeof(PhenotypeProfile));
    alignas(PhenotypeProfile) std::byte dirtyPheno[sizeof(PhenotypeProfile)];
    std::memset(dirtyPheno, 0xAA, sizeof(dirtyPheno));
    std::memcpy(dirtyPheno, rawPheno, sizeof(PhenotypeProfile));
    PhenotypeProfile restoredPheno{};
    std::memcpy(&restoredPheno, dirtyPheno, sizeof(PhenotypeProfile));
    REQUIRE(wtPheno.bitEquals(restoredPheno));

    // 2. Suboptimal founder is viable with strictly lower catalytic/tuning efficiency
    const Genome sub = Genome::createSuboptimalFounderGenome(2U);
    const PhenotypeProfile subPheno = GeneExpression::express(sub);
    REQUIRE(subPheno.isValid() && subPheno.viable());
    REQUIRE(subPheno.metabolicEfficiency < wtPheno.metabolicEfficiency * 0.5);
    REQUIRE(subPheno.chemotaxisSensitivity < wtPheno.chemotaxisSensitivity * 0.5);

    // 3. GC content & antiparallel reverse complement involution (RC(RC(s)) == s)
    const Real gc = wt.averageGcContent();
    REQUIRE(gc > 0.2 && gc < 0.8);
    Chromosome rcChr{};
    rcChr.bases = wt.strandA.reverseComplement();
    REQUIRE(rcChr.reverseComplement() == wt.strandA.bases);
}

void testSilentMissenseNonsenseStartLossStopLossAndPromoter() {
    const Genome wt = Genome::createWildTypeGenome(1U); // Haploid isolates single-allele impact directly
    const GeneLocus& metLoc = wt.strandA.loci[0];
    const PhenotypeProfile basePheno = GeneExpression::express(wt);
    REQUIRE(basePheno.viable());

    // 1. Synonymous (Silent) mutation on active-site codon 0 (Gly -> Gly): bit-identical phenotype!
    {
        Genome silent = wt;
        const std::size_t c0Pos = static_cast<std::size_t>(metLoc.cdsStart) + 3U;
        const std::uint8_t oldCodon = GeneticCode::encodeCodon(
            silent.strandA.bases[c0Pos], silent.strandA.bases[c0Pos + 1U], silent.strandA.bases[c0Pos + 2U]);
        const std::uint8_t glyAlt = GeneticCode::encodeCodon(Nucleotide::G, Nucleotide::G, Nucleotide::A);
        REQUIRE(oldCodon != glyAlt);
        REQUIRE(GeneticCode::translateCodon(oldCodon) == GeneticCode::translateCodon(glyAlt));
        setCodonAt(silent.strandA, c0Pos, glyAlt);

        const PhenotypeProfile silentPheno = GeneExpression::express(silent);
        REQUIRE(silentPheno.bitEquals(basePheno));
    }

    // 2. Conservative vs. Radical missense on active-site codon 1 (Asp)
    //    Asp -> Glu (very similar acidic, D ~ 45) vs. Asp -> Trp (radical aromatic, D ~ 181)
    {
        Genome cons = wt;
        Genome rad = wt;
        const std::size_t c1Pos = static_cast<std::size_t>(metLoc.cdsStart) + 6U;
        setCodonAt(cons.strandA, c1Pos, Genome::canonicalCodonFor(AminoAcid::Glu));
        setCodonAt(rad.strandA, c1Pos, Genome::canonicalCodonFor(AminoAcid::Trp));

        const AlleleExpression consAe = GeneExpression::translateAllele(cons.strandA, metLoc);
        const AlleleExpression radAe  = GeneExpression::translateAllele(rad.strandA, metLoc);
        REQUIRE(consAe.effectiveActivity > radAe.effectiveActivity);
        REQUIRE(radAe.misfoldBurden > consAe.misfoldBurden);
    }

    // 3. Premature Stop (Nonsense) at codon 1 -> catastrophic truncation, haploid lethal!
    {
        Genome nonsense = wt;
        const std::size_t c1Pos = static_cast<std::size_t>(metLoc.cdsStart) + 6U;
        setCodonAt(nonsense.strandA, c1Pos,
                   GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::A, Nucleotide::A));
        const PhenotypeProfile nsPheno = GeneExpression::express(nonsense);
        REQUIRE(!nsPheno.viable());
        REQUIRE(nsPheno.lethalReason == LethalReason::NonsenseKnockout);
        REQUIRE(nsPheno.hasNonsense == 1U);
    }

    // 4. StartLoss (ATG -> ACG) -> translation never initiates, haploid lethal!
    {
        Genome startLoss = wt;
        setCodonAt(startLoss.strandA, metLoc.cdsStart,
                   GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
        const PhenotypeProfile slPheno = GeneExpression::express(startLoss);
        REQUIRE(!slPheno.viable());
        REQUIRE(slPheno.lethalReason == LethalReason::StartLossKnockout);
        REQUIRE(slPheno.hasStartLoss == 1U);
    }

    // 5. Promoter degradation (1 mismatch weakens, 4+ mismatches silences completely!)
    {
        Genome weakProm = wt;
        weakProm.strandA.bases[metLoc.promoterStart] = Nucleotide::G; // GATAAA (1 mismatch)
        const PhenotypeProfile weakPheno = GeneExpression::express(weakProm);
        REQUIRE(weakPheno.viable());
        REQUIRE(weakPheno.metabolicEfficiency < basePheno.metabolicEfficiency);

        Genome deadProm = wt;
        for (std::size_t k = 0U; k < 4U; ++k) {
            deadProm.strandA.bases[metLoc.promoterStart + k] = Nucleotide::G; // GGGGAA (4 mismatches)
        }
        const PhenotypeProfile deadPheno = GeneExpression::express(deadProm);
        REQUIRE(!deadPheno.viable());
        REQUIRE(deadPheno.lethalReason == LethalReason::PromoterSilenced);
        REQUIRE(deadPheno.hasSilencedPromoter == 1U);
    }

    // 6. StopLoss (mutate TAA -> GAA) -> read-through defect with reduced activity & extra misfold burden
    {
        Genome stopLoss = wt;
        const std::size_t stopPos = static_cast<std::size_t>(metLoc.cdsStart) + 3U +
                                    (static_cast<std::size_t>(metLoc.referenceCodingCodons) * 3U);
        setCodonAt(stopLoss.strandA, stopPos,
                   GeneticCode::encodeCodon(Nucleotide::G, Nucleotide::A, Nucleotide::A));
        const AlleleExpression slAe = GeneExpression::translateAllele(stopLoss.strandA, metLoc);
        REQUIRE(slAe.effectiveActivity < GeneExpression::translateAllele(wt.strandA, metLoc).effectiveActivity);
        REQUIRE(slAe.misfoldBurden > 0.0);
    }
}

void testFrameshiftVsInFrameIndelImpact() {
    const Genome wt = Genome::createWildTypeGenome(1U);
    const GeneLocus& metLoc = wt.strandA.loci[0];
    const AlleleExpression wtAe = GeneExpression::translateAllele(wt.strandA, metLoc);

    // 1. 1-bp deletion right after ATG (frameshift!) -> scrambles entire downstream protein!
    Genome fs1 = wt;
    const std::size_t delPos = static_cast<std::size_t>(metLoc.cdsStart) + 3U;
    fs1.strandA.bases.erase(fs1.strandA.bases.begin() + static_cast<std::ptrdiff_t>(delPos));
    for (std::size_t i = 1U; i < fs1.strandA.loci.size(); ++i) {
        --fs1.strandA.loci[i].promoterStart;
        --fs1.strandA.loci[i].cdsStart;
    }
    const AlleleExpression fs1Ae = GeneExpression::translateAllele(fs1.strandA, fs1.strandA.loci[0]);
    REQUIRE(fs1Ae.effectiveActivity < wtAe.effectiveActivity * 0.25);
    REQUIRE(fs1Ae.status == AlleleStatus::FrameshiftDefect || fs1Ae.status == AlleleStatus::PrematureStop);

    // 2. 3-bp (1 full codon) deletion inside tuning region -> preserves active-site reading frame!
    Genome inFrame = wt;
    const std::size_t tuneDelPos = static_cast<std::size_t>(metLoc.cdsStart) + 3U + (8U * 3U);
    inFrame.strandA.bases.erase(inFrame.strandA.bases.begin() + static_cast<std::ptrdiff_t>(tuneDelPos),
                                inFrame.strandA.bases.begin() + static_cast<std::ptrdiff_t>(tuneDelPos + 3U));
    for (std::size_t i = 1U; i < inFrame.strandA.loci.size(); ++i) {
        inFrame.strandA.loci[i].promoterStart -= 3U;
        inFrame.strandA.loci[i].cdsStart -= 3U;
    }
    const AlleleExpression ifAe = GeneExpression::translateAllele(inFrame.strandA, inFrame.strandA.loci[0]);
    REQUIRE(ifAe.hitStopCodon);
    REQUIRE(ifAe.matchedResidues >= 8U); // ALL 8 active-site residues stayed perfectly in-frame!
    REQUIRE(ifAe.effectiveActivity > fs1Ae.effectiveActivity * 3.0);
}

void testDiploidDominanceDominantNegativeEpistasisAndChaperone() {
    const Genome wt = Genome::createWildTypeGenome(2U);
    const PhenotypeProfile wtPheno = GeneExpression::express(wt);
    const GeneLocus& metLoc = wt.strandA.loci[0];
    const GeneLocus& regLoc = wt.strandA.loci[static_cast<std::size_t>(GeneDomain::RegulatoryFactor)];
    const GeneLocus& hspLoc = wt.strandA.loci[static_cast<std::size_t>(GeneDomain::ThermalStressTolerance)];

    // 1. Recessive StartLoss masked in heterozygote A/a:
    //    Carrier remains VIABLE with normal phenotype, but carries hidden geneticLoad > 0!
    Genome carrier = wt;
    setCodonAt(carrier.strandB, metLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    const PhenotypeProfile carrierPheno = GeneExpression::express(carrier);
    REQUIRE(carrierPheno.viable());
    REQUIRE(isRelativelyClose(carrierPheno.metabolicEfficiency, wtPheno.metabolicEfficiency, 1e-12));
    REQUIRE(carrierPheno.geneticLoad >= 0.9);
    REQUIRE(carrierPheno.defectiveAlleleCount == 1U);

    // Homozygous recessive a/a (both strands broken) -> LETHAL!
    Genome homoRec = carrier;
    setCodonAt(homoRec.strandA, metLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    const PhenotypeProfile homoPheno = GeneExpression::express(homoRec);
    REQUIRE(!homoPheno.viable());
    REQUIRE(homoPheno.lethalReason == LethalReason::StartLossKnockout);

    // 2. Dominant-negative premature stop at codon 6 of 12 (50% intact) poisons wild-type strandA!
    Genome domNeg = wt;
    const std::size_t midCodonPos = static_cast<std::size_t>(metLoc.cdsStart) + 3U + (6U * 3U);
    setCodonAt(domNeg.strandB, midCodonPos,
               GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::A, Nucleotide::A));
    const PhenotypeProfile dnPheno = GeneExpression::express(domNeg);
    REQUIRE(dnPheno.hasDominantNegative == 1U);
    REQUIRE(dnPheno.metabolicEfficiency < wtPheno.metabolicEfficiency * 0.5);

    // 3. Homozygous RegulatoryFactor knockout causes pleiotropic epistatic drop across MULTIPLE traits!
    Genome regKo = wt;
    setCodonAt(regKo.strandA, regLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    setCodonAt(regKo.strandB, regLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    const PhenotypeProfile regKoPheno = GeneExpression::express(regKo);
    REQUIRE(regKoPheno.regulatoryFactor < wtPheno.regulatoryFactor * 0.5);
    REQUIRE(regKoPheno.metabolicEfficiency < wtPheno.metabolicEfficiency * 0.5);
    REQUIRE(regKoPheno.chemotaxisSensitivity < wtPheno.chemotaxisSensitivity * 0.5);
    REQUIRE(regKoPheno.thermalStressTolerance < wtPheno.thermalStressTolerance * 0.5);

    // 4. Hsp90-like chaperone buffering: breaking ThermalStressTolerance exposes extra proteotoxicity!
    Genome misfoldWithHsp = wt;
    setCodonAt(misfoldWithHsp.strandB, midCodonPos,
               GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::A, Nucleotide::A));
    Genome misfoldNoHsp = misfoldWithHsp;
    setCodonAt(misfoldNoHsp.strandA, hspLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    setCodonAt(misfoldNoHsp.strandB, hspLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    const PhenotypeProfile pWithHsp = GeneExpression::express(misfoldWithHsp);
    const PhenotypeProfile pNoHsp   = GeneExpression::express(misfoldNoHsp);
    REQUIRE(pNoHsp.proteotoxicityBurden > pWithHsp.proteotoxicityBurden);

    // 5. Missing essential gene (MetabolicEnzyme removed) -> MissingEssentialGene lethal
    Genome noMet = Genome::createWildTypeGenome(1U);
    noMet.strandA.loci.erase(noMet.strandA.loci.begin());
    const PhenotypeProfile noMetPheno = GeneExpression::express(noMet);
    REQUIRE(!noMetPheno.viable());
    REQUIRE(noMetPheno.lethalReason == LethalReason::MissingEssentialGene);

    // 6. Codominant intermediate phenotype (ChemotaxisSensor A/a falls strictly between A/A and a/a)
    const GeneLocus& chemLoc = wt.strandA.loci[static_cast<std::size_t>(GeneDomain::ChemotaxisSensor)];
    Genome chemHet = wt;
    setCodonAt(chemHet.strandB, chemLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    Genome chemNull = chemHet;
    setCodonAt(chemNull.strandA, chemLoc.cdsStart,
               GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G));
    const PhenotypeProfile pChemHet = GeneExpression::express(chemHet);
    const PhenotypeProfile pChemNull = GeneExpression::express(chemNull);
    REQUIRE(pChemNull.chemotaxisSensitivity == 0.0);
    REQUIRE(pChemHet.chemotaxisSensitivity > 0.0);
    REQUIRE(pChemHet.chemotaxisSensitivity < wtPheno.chemotaxisSensitivity);
}

} // namespace

void runGeneExpressionTests() {
    testWildTypeSuboptimalAbiAndGcChemistry();
    testSilentMissenseNonsenseStartLossStopLossAndPromoter();
    testFrameshiftVsInFrameIndelImpact();
    testDiploidDominanceDominantNegativeEpistasisAndChaperone();
}

} // namespace demiurge::test