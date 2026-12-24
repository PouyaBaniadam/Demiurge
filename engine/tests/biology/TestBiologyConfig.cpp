#include "biology/BiologyTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/biology/BiologyConstants.hpp"
#include "demiurge/biology/GeneticCode.hpp"
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>

namespace demiurge::test {

// --- Compile-Time ABI Contracts: Subtask 3.1 ---
static_assert(sizeof(BiologyConstants) == 168,
              "BiologyConstants must remain exactly 168 bytes with zero implicit padding.");
static_assert(alignof(BiologyConstants) == alignof(Real), "BiologyConstants alignment mismatch.");
static_assert(std::is_trivially_copyable_v<BiologyConstants>, "BiologyConstants must be trivially copyable.");
static_assert(std::is_standard_layout_v<BiologyConstants>, "BiologyConstants must have standard layout.");

static_assert(sizeof(AminoAcidProperties) == 32,
              "AminoAcidProperties must remain exactly 32 bytes with zero implicit padding.");
static_assert(alignof(AminoAcidProperties) == alignof(Real), "AminoAcidProperties alignment mismatch.");
static_assert(std::is_trivially_copyable_v<AminoAcidProperties>, "AminoAcidProperties must be trivially copyable.");
static_assert(std::is_standard_layout_v<AminoAcidProperties>, "AminoAcidProperties must have standard layout.");

static_assert(GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::T, Nucleotide::G) == 35U,
              "ATG start codon index mismatch.");
static_assert(GeneticCode::translateCodon(GeneticCode::kStartCodonATG) == AminoAcid::Met,
              "ATG must translate to Methionine.");
static_assert(GeneticCode::isStopCodon(GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::A, Nucleotide::A)),
              "TAA must be a stop codon.");
static_assert(GeneticCode::isStopCodon(GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::A, Nucleotide::G)),
              "TAG must be a stop codon.");
static_assert(GeneticCode::isStopCodon(GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::G, Nucleotide::A)),
              "TGA must be a stop codon.");

namespace {

void testBiologyConstantsLayoutFidelityAndValidation() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    BiologyConstants defaults{};
    REQUIRE(defaults.isValid());
    REQUIRE(defaults.isEvolutionEnabled());
    REQUIRE(defaults.isProofreadingEnabled());
    REQUIRE(defaults.isMismatchRepairEnabled());
    REQUIRE(defaults.isThermalDamageEnabled());
    REQUIRE(defaults.isSexualRecombEnabled());
    REQUIRE(defaults.isHorizontalTransferEnabled());

    // Dirty 0xAA memory round-trip proves zero implicit padding leakage.
    std::byte raw[sizeof(BiologyConstants)]{};
    std::memcpy(raw, &defaults, sizeof(BiologyConstants));
    alignas(BiologyConstants) std::byte dirty[sizeof(BiologyConstants)];
    std::memset(dirty, 0xAA, sizeof(dirty));
    std::memcpy(dirty, raw, sizeof(BiologyConstants));
    BiologyConstants restored{};
    std::memcpy(&restored, dirty, sizeof(BiologyConstants));
    REQUIRE(defaults.bitEquals(restored));

    // Three-tier biological fidelity check (healthy vs. proofreading-dead vs. MMR-dead vs. double knockout)
    const Real healthyErr = defaults.effectiveErrorRate(1.0, 1.0);
    const Real noProofErr = defaults.effectiveErrorRate(0.0, 1.0);
    const Real noMmrErr   = defaults.effectiveErrorRate(1.0, 0.0);
    const Real rawErr     = defaults.effectiveErrorRate(0.0, 0.0);
    REQUIRE(isRelativelyClose(rawErr, defaults.baseReplicationErrorRate, 1e-13));
    REQUIRE(isRelativelyClose(noProofErr / healthyErr, 200.0, 1e-12)); // 1 / 0.005
    REQUIRE(isRelativelyClose(noMmrErr / healthyErr, 20.0, 1e-12));    // 1 / 0.05
    REQUIRE(isRelativelyClose(rawErr / healthyErr, 4000.0, 1e-12));    // 200 * 20

    // Canonicalize -0.0 -> +0.0
    BiologyConstants negZero = defaults;
    negZero.thermalDamageRate = -0.0;
    negZero.nutrientInfluxRate = -0.0;
    negZero.canonicalizeZeros();
    REQUIRE(std::bit_cast<std::uint64_t>(negZero.thermalDamageRate) == 0ULL);
    REQUIRE(std::bit_cast<std::uint64_t>(negZero.nutrientInfluxRate) == 0ULL);

    // Toggle setters round-trip
    BiologyConstants toggled = defaults;
    toggled.setEvolutionEnabled(false);
    toggled.setProofreadingEnabled(false);
    toggled.setMismatchRepairEnabled(false);
    toggled.setThermalDamageEnabled(false);
    toggled.setSexualRecombEnabled(false);
    toggled.setHorizontalTransferEnabled(false);
    REQUIRE(!toggled.isEvolutionEnabled() && !toggled.isProofreadingEnabled());
    REQUIRE(!toggled.isMismatchRepairEnabled() && !toggled.isThermalDamageEnabled());
    REQUIRE(!toggled.isSexualRecombEnabled() && !toggled.isHorizontalTransferEnabled());
    REQUIRE(toggled.isValid());
    REQUIRE(isRelativelyClose(toggled.effectiveErrorRate(1.0, 1.0), toggled.baseReplicationErrorRate, 1e-13));

    auto expectInvalid = [&](auto mutator) {
        BiologyConstants bad = defaults;
        mutator(bad);
        REQUIRE(!bad.isValid());
    };

    expectInvalid([](BiologyConstants& c) { c.baseReplicationErrorRate = -0.01; });
    expectInvalid([](BiologyConstants& c) { c.baseReplicationErrorRate = 1.01; });
    expectInvalid([](BiologyConstants& c) { c.proofreadingRetentionFactor = 1.5; });
    expectInvalid([](BiologyConstants& c) { c.mismatchRepairRetentionFactor = -0.1; });
    expectInvalid([](BiologyConstants& c) { c.transitionTransversionKappa = 0.0; });
    expectInvalid([](BiologyConstants& c) { c.oxidativeGToTBias = 1.2; });
    expectInvalid([](BiologyConstants& c) { c.indelToSubstitutionRatio = -0.5; });
    expectInvalid([](BiologyConstants& c) { c.structuralMutationRate = 1.1; });
    expectInvalid([&](BiologyConstants& c) { c.thermalDamageRate = nan; });
    expectInvalid([](BiologyConstants& c) { c.divisionEnergyThreshold = 0.0; });
    expectInvalid([&](BiologyConstants& c) { c.thermalDenaturationTemp = inf; });
    expectInvalid([](BiologyConstants& c) { c.maxCells = 0U; });
    expectInvalid([](BiologyConstants& c) { c.maxGenomeLengthBases = 3U; });
    expectInvalid([](BiologyConstants& c) { c.maxGenomeLengthBases = kMaxAllowedGenomeLengthBases + 1U; });
    expectInvalid([](BiologyConstants& c) { c.maxCellLifespanTicks = 0U; });
    expectInvalid([](BiologyConstants& c) { c.abiogenesisMinMolSize = 1U; });
    expectInvalid([](BiologyConstants& c) { c.enableEvolution = 2U; });
    expectInvalid([](BiologyConstants& c) { c.reserved[0] = 1U; });
}

void testBiologyConstantsJsonLoaderAndRollback() {
    const std::string fullJson = R"({
        "baseReplicationErrorRate": 0.005,
        "proofreadingRetentionFactor": 0.01,
        "mismatchRepairRetentionFactor": 0.1,
        "transitionTransversionKappa": 3.5,
        "oxidativeGToTBias": 0.6,
        "indelToSubstitutionRatio": 0.2,
        "structuralMutationRate": 0.02,
        "thermalDamageRate": 0.001,
        "repairEnergyCost": 0.1,
        "baseMetabolicCost": 0.12,
        "genomeMaintenanceCostPerBase": 0.001,
        "proteotoxicityCostPerMisfold": 0.4,
        "divisionEnergyThreshold": 15.0,
        "nutrientDiffusivity": 0.25,
        "nutrientInfluxRate": 0.5,
        "sexualRecombinationRate": 0.5,
        "horizontalTransferRate": 0.02,
        "thermalDenaturationTemp": 8.0,
        "maxCells": 1024,
        "maxGenomeLengthBases": 2048,
        "maxCellLifespanTicks": 25000,
        "abiogenesisMinMolSize": 5,
        "enableEvolution": false,
        "enableProofreading": true,
        "enableMismatchRepair": false,
        "enableThermalDamage": true,
        "enableSexualRecomb": false,
        "enableHorizontalTransfer": false
    })";

    BiologyConstants loaded{};
    REQUIRE(BiologyConstants::loadFromJsonString(fullJson, loaded) == ConfigLoadStatus::Ok);
    REQUIRE(loaded.isValid());
    REQUIRE(isRelativelyClose(loaded.baseReplicationErrorRate, 0.005));
    REQUIRE(isRelativelyClose(loaded.transitionTransversionKappa, 3.5));
    REQUIRE(loaded.maxCells == 1024U);
    REQUIRE(loaded.maxGenomeLengthBases == 2048U);
    REQUIRE(loaded.maxCellLifespanTicks == 25000U);
    REQUIRE(loaded.abiogenesisMinMolSize == 5U);
    REQUIRE(!loaded.isEvolutionEnabled());
    REQUIRE(loaded.isProofreadingEnabled());
    REQUIRE(!loaded.isMismatchRepairEnabled());
    REQUIRE(!loaded.isSexualRecombEnabled());

    // Partial override preserves untouched fields
    BiologyConstants partial = loaded;
    REQUIRE(BiologyConstants::loadFromJsonString(
                R"({ "maxCells": 4096, "enableEvolution": true })", partial) == ConfigLoadStatus::Ok);
    REQUIRE(partial.maxCells == 4096U);
    REQUIRE(partial.isEvolutionEnabled());
    REQUIRE(partial.abiogenesisMinMolSize == 5U);

    // Transactional rollback across adversarial errors
    const BiologyConstants sentinel = partial;
    auto expectFail = [&](std::string_view text, ConfigLoadStatus expected) {
        BiologyConstants target = sentinel;
        REQUIRE(BiologyConstants::loadFromJsonString(text, target) == expected);
        REQUIRE(target.bitEquals(sentinel));
    };

    expectFail("", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"maxCells": 100,})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"unknownBioKey": 1.0})", ConfigLoadStatus::UnknownKey);
    expectFail(R"({"maxCells": 10.5})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"enableEvolution": 1})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"maxCells": 10, "maxCells": 20})", ConfigLoadStatus::DuplicateKey);
    expectFail(R"({"baseReplicationErrorRate": 1.5})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"maxGenomeLengthBases": 3})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"maxCells": -1})", ConfigLoadStatus::InvalidValues);

    // Load repository config/biology_constants.json when run from repo root
    const std::filesystem::path repoCfg = "config/biology_constants.json";
    if (std::filesystem::exists(repoCfg)) {
        BiologyConstants fromRepo{};
        REQUIRE(BiologyConstants::loadFromFile(repoCfg, fromRepo) == ConfigLoadStatus::Ok);
        REQUIRE(fromRepo.isValid());
    }

    BiologyConstants missing = sentinel;
    REQUIRE(BiologyConstants::loadFromFile(std::filesystem::temp_directory_path() / "_demiurge_no_bio_cfg.json",
                                             missing) == ConfigLoadStatus::IoError);
    REQUIRE(missing.bitEquals(sentinel));
}

void testExactStandardGeneticCodeAndChemistry() {
    // 1. Exact NCBI transl_table=1 string verification across all 64 codons
    constexpr std::string_view kNcbiTable1 =
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    static_assert(kNcbiTable1.size() == GeneticCode::kCodonCount);

    std::array<std::size_t, GeneticCode::kAminoAcidCount + 1U> codonCounts{};
    for (std::uint8_t c = 0U; c < GeneticCode::kCodonCount; ++c) {
        const AminoAcid aa = GeneticCode::translateCodon(c);
        REQUIRE(GeneticCode::propertiesOf(aa).oneLetter == kNcbiTable1[c]);
        ++codonCounts[static_cast<std::size_t>(aa)];

        // Round-trip encode/decode
        const auto bases = GeneticCode::decodeCodon(c);
        REQUIRE(GeneticCode::encodeCodon(bases[0], bases[1], bases[2]) == c);
    }

    // Verify exact textbook degeneracy counts (61 sense, 3 stop)
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Stop)] == 3U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Met)] == 1U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Trp)] == 1U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Ile)] == 3U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Leu)] == 6U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Ser)] == 6U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Arg)] == 6U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Ala)] == 4U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Gly)] == 4U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Val)] == 4U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Pro)] == 4U);
    REQUIRE(codonCounts[static_cast<std::size_t>(AminoAcid::Thr)] == 4U);

    // 2. Watson-Crick pairing, purine/pyrimidine, transitions, transversions & GC H-bonds
    REQUIRE(GeneticCode::isPurine(Nucleotide::A) && GeneticCode::isPurine(Nucleotide::G));
    REQUIRE(GeneticCode::isPyrimidine(Nucleotide::T) && GeneticCode::isPyrimidine(Nucleotide::C));
    REQUIRE(GeneticCode::complement(Nucleotide::A) == Nucleotide::T);
    REQUIRE(GeneticCode::complement(Nucleotide::T) == Nucleotide::A);
    REQUIRE(GeneticCode::complement(Nucleotide::G) == Nucleotide::C);
    REQUIRE(GeneticCode::complement(Nucleotide::C) == Nucleotide::G);
    REQUIRE(GeneticCode::hydrogenBonds(Nucleotide::G, Nucleotide::C) == 3U);
    REQUIRE(GeneticCode::hydrogenBonds(Nucleotide::A, Nucleotide::T) == 2U);
    REQUIRE(GeneticCode::hydrogenBonds(Nucleotide::G, Nucleotide::T) == 0U);

    for (std::uint8_t raw = 0U; raw < 4U; ++raw) {
        const auto b = static_cast<Nucleotide>(raw);
        const Nucleotide ti = GeneticCode::transitionOf(b);
        const auto tvs = GeneticCode::transversionsOf(b);
        REQUIRE(GeneticCode::isTransition(b, ti) && !GeneticCode::isTransversion(b, ti));
        REQUIRE(GeneticCode::isTransversion(b, tvs[0]) && !GeneticCode::isTransition(b, tvs[0]));
        REQUIRE(GeneticCode::isTransversion(b, tvs[1]) && !GeneticCode::isTransition(b, tvs[1]));
        REQUIRE(tvs[0] != tvs[1]);
    }

    // Char notation round-trip (DNA 'T' & RNA 'U')
    Nucleotide parsed{};
    REQUIRE(GeneticCode::fromChar('U', parsed) && parsed == Nucleotide::T);
    REQUIRE(GeneticCode::fromChar('g', parsed) && parsed == Nucleotide::G);
    REQUIRE(!GeneticCode::fromChar('X', parsed));
    REQUIRE(GeneticCode::toChar(Nucleotide::T, true) == 'U');
    REQUIRE(GeneticCode::toChar(Nucleotide::T, false) == 'T');
}

void testGranthamDistancesMutationClassesAndErrorMinimization() {
    // 1. Exact Grantham (1974) Table 1/2 benchmarks
    REQUIRE(GeneticCode::granthamDistance(AminoAcid::Ala, AminoAcid::Ala) == 0.0);
    REQUIRE(std::isnan(GeneticCode::granthamDistance(AminoAcid::Ala, AminoAcid::Stop)));
    REQUIRE(std::isnan(GeneticCode::granthamDistance(AminoAcid::Stop, AminoAcid::Stop)));

    const Real dSerPhe = GeneticCode::granthamDistance(AminoAcid::Ser, AminoAcid::Phe);
    const Real dSerThr = GeneticCode::granthamDistance(AminoAcid::Ser, AminoAcid::Thr);
    const Real dLeuIle = GeneticCode::granthamDistance(AminoAcid::Leu, AminoAcid::Ile);
    const Real dCysTrp = GeneticCode::granthamDistance(AminoAcid::Cys, AminoAcid::Trp);
    const Real dGluVal = GeneticCode::granthamDistance(AminoAcid::Glu, AminoAcid::Val); // Sickle-cell mutation!

    REQUIRE(std::abs(dSerPhe - 154.81) < 0.2);
    REQUIRE(std::abs(dSerThr - 57.75) < 0.2);
    REQUIRE(dLeuIle < 6.0);    // Most conservative non-identical pair
    REQUIRE(dCysTrp > 213.0);  // Most radical pair in the entire code
    REQUIRE(dGluVal > 120.0);  // Glu -> Val is radical
    REQUIRE(isRelativelyClose(dSerPhe, GeneticCode::granthamDistance(AminoAcid::Phe, AminoAcid::Ser), 1e-14));

    // Charge & aromaticity classifications
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Arg).charge == +1);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::His).charge == +1);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Lys).charge == +1);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Asp).charge == -1);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Glu).charge == -1);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Ala).charge == 0);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Phe).isAromatic == 1U);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Tyr).isAromatic == 1U);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Trp).isAromatic == 1U);
    REQUIRE(GeneticCode::propertiesOf(AminoAcid::Gly).isAromatic == 0U);

    // 2. Textbook point-mutation classification (GAA = Glu)
    const std::uint8_t cGAA = GeneticCode::encodeCodon(Nucleotide::G, Nucleotide::A, Nucleotide::A);
    const std::uint8_t cGAG = GeneticCode::encodeCodon(Nucleotide::G, Nucleotide::A, Nucleotide::G);
    const std::uint8_t cGTA = GeneticCode::encodeCodon(Nucleotide::G, Nucleotide::T, Nucleotide::A);
    const std::uint8_t cTAA = GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::A, Nucleotide::A);
    const std::uint8_t cTTT = GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::T, Nucleotide::T);
    const std::uint8_t cTAT = GeneticCode::encodeCodon(Nucleotide::T, Nucleotide::A, Nucleotide::T);
    const std::uint8_t cATG = GeneticCode::kStartCodonATG;
    const std::uint8_t cACG = GeneticCode::encodeCodon(Nucleotide::A, Nucleotide::C, Nucleotide::G);

    REQUIRE(GeneticCode::classifyPointMutation(cGAA, cGAA) == MutationClass::None);
    REQUIRE(GeneticCode::classifyPointMutation(cGAA, cGAG) == MutationClass::Silent);
    REQUIRE(GeneticCode::classifyPointMutation(cTTT, cTAT) == MutationClass::ConservativeMissense); // Phe->Tyr (~22)
    REQUIRE(GeneticCode::classifyPointMutation(cGAA, cGTA) == MutationClass::RadicalMissense);     // Glu->Val (~121)
    REQUIRE(GeneticCode::classifyPointMutation(cGAA, cTAA) == MutationClass::Nonsense);
    REQUIRE(GeneticCode::classifyPointMutation(cTAA, cGAA) == MutationClass::StopLoss);
    REQUIRE(GeneticCode::classifyPointMutation(cATG, cACG, true) == MutationClass::StartLoss);
    REQUIRE(GeneticCode::classifyPointMutation(64U, 0U) == MutationClass::Invalid);
    REQUIRE(GeneticCode::mutationSeverityScore(cGAA, cGAG) == 0.0);
    REQUIRE(GeneticCode::mutationSeverityScore(cGAA, cTAA) == 1.0);
    REQUIRE(GeneticCode::mutationSeverityScore(cTTT, cTAT) < GeneticCode::mutationSeverityScore(cGAA, cGTA));

    // 3. Natural Wobble Error-Minimization Proof:
    //    3rd-position mutations produce dramatically smaller physicochemical disruption than 1st/2nd positions,
    //    and 3rd-position transitions are overwhelmingly silent (~96.7% of sense codons!).
    std::array<Real, 3> distSum{};
    std::array<std::size_t, 3> distCount{};
    std::size_t wobbleTiTotal = 0U;
    std::size_t wobbleTiSilent = 0U;

    for (std::uint8_t c = 0U; c < GeneticCode::kCodonCount; ++c) {
        const AminoAcid oldAa = GeneticCode::translateCodon(c);
        if (oldAa == AminoAcid::Stop) continue;
        const auto bases = GeneticCode::decodeCodon(c);

        for (std::size_t pos = 0U; pos < 3U; ++pos) {
            for (std::uint8_t alt = 0U; alt < 4U; ++alt) {
                if (alt == static_cast<std::uint8_t>(bases[pos])) continue;
                auto mutBases = bases;
                mutBases[pos] = static_cast<Nucleotide>(alt);
                const std::uint8_t mutCodon = GeneticCode::encodeCodon(mutBases[0], mutBases[1], mutBases[2]);
                const AminoAcid newAa = GeneticCode::translateCodon(mutCodon);
                if (newAa == AminoAcid::Stop) continue;

                distSum[pos] += GeneticCode::granthamDistance(oldAa, newAa);
                ++distCount[pos];

                if (pos == 2U && GeneticCode::isTransition(bases[2], static_cast<Nucleotide>(alt))) {
                    ++wobbleTiTotal;
                    if (newAa == oldAa) {
                        ++wobbleTiSilent;
                    }
                }
            }
        }
    }

    const Real meanPos0 = distSum[0] / static_cast<Real>(distCount[0]);
    const Real meanPos1 = distSum[1] / static_cast<Real>(distCount[1]);
    const Real meanPos2 = distSum[2] / static_cast<Real>(distCount[2]);
    const Real wobbleSilentFrac = static_cast<Real>(wobbleTiSilent) / static_cast<Real>(wobbleTiTotal);

    REQUIRE(meanPos2 < meanPos0 * 0.4);
    REQUIRE(meanPos2 < meanPos1 * 0.4);
    REQUIRE(wobbleSilentFrac > 0.90);
}

} // namespace

void runBiologyConfigTests() {
    testBiologyConstantsLayoutFidelityAndValidation();
    testBiologyConstantsJsonLoaderAndRollback();
    testExactStandardGeneticCodeAndChemistry();
    testGranthamDistancesMutationClassesAndErrorMinimization();
}

} // namespace demiurge::test