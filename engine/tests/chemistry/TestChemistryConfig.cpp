#include "chemistry/ChemistryTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/chemistry/ChemistryConstants.hpp"
#include "demiurge/chemistry/SpeciesTable.hpp"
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

// --- Compile-Time ABI Contracts: Subtask 2.1 ---
static_assert(sizeof(ChemistryConstants) == 96,
              "ChemistryConstants must remain exactly 96 bytes with zero implicit padding.");
static_assert(alignof(ChemistryConstants) == alignof(Real), "ChemistryConstants alignment mismatch.");
static_assert(std::is_trivially_copyable_v<ChemistryConstants>, "ChemistryConstants must be trivially copyable.");
static_assert(std::is_standard_layout_v<ChemistryConstants>, "ChemistryConstants must have standard layout.");

static_assert(sizeof(SpeciesDefinition) == 40,
              "SpeciesDefinition must remain exactly 40 bytes with zero implicit padding.");
static_assert(alignof(SpeciesDefinition) == alignof(Real), "SpeciesDefinition alignment mismatch.");
static_assert(std::is_trivially_copyable_v<SpeciesDefinition>, "SpeciesDefinition must be trivially copyable.");
static_assert(std::is_standard_layout_v<SpeciesDefinition>, "SpeciesDefinition must have standard layout.");

static_assert(sizeof(BondRule) == 64,
              "BondRule must remain exactly 64 bytes (single cache line) with zero implicit padding.");
static_assert(alignof(BondRule) == alignof(Real), "BondRule alignment mismatch.");
static_assert(std::is_trivially_copyable_v<BondRule>, "BondRule must be trivially copyable.");
static_assert(std::is_standard_layout_v<BondRule>, "BondRule must have standard layout.");

static_assert(sizeof(SpeciesTable) == 17032,
              "SpeciesTable must remain exactly 17032 bytes with zero implicit padding.");
static_assert(alignof(SpeciesTable) == alignof(Real), "SpeciesTable alignment mismatch.");
static_assert(std::is_trivially_copyable_v<SpeciesTable>, "SpeciesTable must be trivially copyable.");
static_assert(std::is_standard_layout_v<SpeciesTable>, "SpeciesTable must have standard layout.");

namespace {

void testChemistryConstantsLayoutAndValidation() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    ChemistryConstants defaults{};
    REQUIRE(defaults.isValid());
    REQUIRE(defaults.isChemistryEnabled());
    REQUIRE(defaults.isThermodynamicsEnabled());
    REQUIRE(defaults.isExothermicHeatEnabled());
    REQUIRE(defaults.isTwoWayThermalCouplingEnabled());
    REQUIRE(!defaults.isStaticBondingAllowed());

    // Dirty 0xAA memory round-trip proves zero implicit padding leakage.
    std::byte raw[sizeof(ChemistryConstants)]{};
    std::memcpy(raw, &defaults, sizeof(ChemistryConstants));
    alignas(ChemistryConstants) std::byte dirty[sizeof(ChemistryConstants)];
    std::memset(dirty, 0xAA, sizeof(dirty));
    std::memcpy(dirty, raw, sizeof(ChemistryConstants));
    ChemistryConstants restored{};
    std::memcpy(&restored, dirty, sizeof(ChemistryConstants));
    REQUIRE(defaults.bitEquals(restored));

    // Toggle setters & -0.0 canonicalization
    ChemistryConstants toggled = defaults;
    toggled.setChemistryEnabled(false);
    toggled.setThermodynamicsEnabled(false);
    toggled.setExothermicHeatEnabled(false);
    toggled.setTwoWayThermalCouplingEnabled(false);
    toggled.setStaticBondingAllowed(true);
    REQUIRE(!toggled.isChemistryEnabled() && !toggled.isThermodynamicsEnabled());
    REQUIRE(!toggled.isExothermicHeatEnabled() && !toggled.isTwoWayThermalCouplingEnabled());
    REQUIRE(toggled.isStaticBondingAllowed());
    REQUIRE(toggled.isValid());

    toggled.thermalDiffusivity = -0.0;
    toggled.thermalCouplingRate = -0.0;
    toggled.ambientTemperature = -0.0;
    toggled.canonicalizeZeros();
    REQUIRE(std::bit_cast<std::uint64_t>(toggled.thermalDiffusivity) == 0ULL);
    REQUIRE(std::bit_cast<std::uint64_t>(toggled.thermalCouplingRate) == 0ULL);
    REQUIRE(std::bit_cast<std::uint64_t>(toggled.ambientTemperature) == 0ULL);

    auto expectInvalid = [&](auto mutator) {
        ChemistryConstants bad = defaults;
        mutator(bad);
        REQUIRE(!bad.isValid());
    };

    expectInvalid([](ChemistryConstants& c) { c.boltzmannConstant = 0.0; });
    expectInvalid([](ChemistryConstants& c) { c.boltzmannConstant = -1.0; });
    expectInvalid([&](ChemistryConstants& c) { c.boltzmannConstant = nan; });
    expectInvalid([](ChemistryConstants& c) { c.thermalDiffusivity = -1e-6; });
    expectInvalid([&](ChemistryConstants& c) { c.thermalDiffusivity = inf; });
    expectInvalid([](ChemistryConstants& c) { c.thermalHeatCapacity = 0.0; });
    expectInvalid([](ChemistryConstants& c) { c.thermalCouplingRate = -0.01; });
    expectInvalid([](ChemistryConstants& c) { c.ambientTemperature = -0.01; });
    expectInvalid([](ChemistryConstants& c) { c.maxFormationEnergyRatio = 0.0; });
    expectInvalid([](ChemistryConstants& c) { c.reactionSpatialCellSize = 0.0; });
    expectInvalid([](ChemistryConstants& c) { c.wallStiffness = 0.0; });
    expectInvalid([](ChemistryConstants& c) { c.coordinationRadius = 0.0; });
    expectInvalid([](ChemistryConstants& c) { c.entropyTemperatureFloor = 0.0; });
    expectInvalid([](ChemistryConstants& c) { c.maxDiffusionSubsteps = 0U; });
    expectInvalid([](ChemistryConstants& c) { c.maxDiffusionSubsteps = kMaxAllowedDiffusionSubsteps + 1U; });
    expectInvalid([](ChemistryConstants& c) { c.maxBondsPerTick = 0U; });
    expectInvalid([](ChemistryConstants& c) { c.enableChemistry = 2U; });
    expectInvalid([](ChemistryConstants& c) { c.enableThermodynamics = 3U; });
    expectInvalid([](ChemistryConstants& c) { c.enableExothermicHeat = 2U; });
    expectInvalid([](ChemistryConstants& c) { c.enableTwoWayThermalCoupling = 2U; });
    expectInvalid([](ChemistryConstants& c) { c.allowStaticBonding = 2U; });
    expectInvalid([](ChemistryConstants& c) { c.reserved[1] = 1U; });
}

void testChemistryConstantsJsonLoaderAndRollback() {
    const std::string fullJson = R"({
        "boltzmannConstant": 1.380649e-2,
        "thermalDiffusivity": 0.4,
        "thermalHeatCapacity": 25.5,
        "thermalCouplingRate": 1.25,
        "ambientTemperature": 0.0,
        "maxFormationEnergyRatio": 3.5,
        "reactionSpatialCellSize": 3.0,
        "wallStiffness": 250.0,
        "coordinationRadius": 1.6,
        "entropyTemperatureFloor": 1e-8,
        "maxDiffusionSubsteps": 128,
        "maxBondsPerTick": 8192,
        "enableChemistry": false,
        "enableThermodynamics": true,
        "enableExothermicHeat": false,
        "enableTwoWayThermalCoupling": false,
        "allowStaticBonding": true
    })";

    ChemistryConstants loaded{};
    REQUIRE(ChemistryConstants::loadFromJsonString(fullJson, loaded) == ConfigLoadStatus::Ok);
    REQUIRE(loaded.isValid());
    REQUIRE(isRelativelyClose(loaded.boltzmannConstant, 1.380649e-2));
    REQUIRE(isRelativelyClose(loaded.thermalDiffusivity, 0.4));
    REQUIRE(isRelativelyClose(loaded.thermalHeatCapacity, 25.5));
    REQUIRE(isRelativelyClose(loaded.thermalCouplingRate, 1.25));
    REQUIRE(loaded.ambientTemperature == 0.0);
    REQUIRE(isRelativelyClose(loaded.maxFormationEnergyRatio, 3.5));
    REQUIRE(isRelativelyClose(loaded.reactionSpatialCellSize, 3.0));
    REQUIRE(isRelativelyClose(loaded.wallStiffness, 250.0));
    REQUIRE(isRelativelyClose(loaded.coordinationRadius, 1.6));
    REQUIRE(isRelativelyClose(loaded.entropyTemperatureFloor, 1e-8));
    REQUIRE(loaded.maxDiffusionSubsteps == 128U);
    REQUIRE(loaded.maxBondsPerTick == 8192U);
    REQUIRE(!loaded.isChemistryEnabled());
    REQUIRE(loaded.isThermodynamicsEnabled());
    REQUIRE(!loaded.isExothermicHeatEnabled());
    REQUIRE(!loaded.isTwoWayThermalCouplingEnabled());
    REQUIRE(loaded.isStaticBondingAllowed());

    // Partial override preserves untouched fields
    ChemistryConstants partial = loaded;
    REQUIRE(ChemistryConstants::loadFromJsonString(
                R"({ "thermalDiffusivity": 0.75, "maxBondsPerTick": 1024, "enableChemistry": true })",
                partial) == ConfigLoadStatus::Ok);
    REQUIRE(isRelativelyClose(partial.thermalDiffusivity, 0.75));
    REQUIRE(partial.maxBondsPerTick == 1024U);
    REQUIRE(partial.isChemistryEnabled());
    REQUIRE(partial.maxDiffusionSubsteps == 128U);
    REQUIRE(partial.isStaticBondingAllowed());

    // Empty object is a valid no-op
    ChemistryConstants emptyTest = partial;
    REQUIRE(ChemistryConstants::loadFromJsonString(" \n { \t } \r\n ", emptyTest) == ConfigLoadStatus::Ok);
    REQUIRE(emptyTest.bitEquals(partial));

    // Adversarial failures must NEVER mutate target constants
    const ChemistryConstants sentinel = partial;
    auto expectFail = [&](std::string_view text, ConfigLoadStatus expected) {
        ChemistryConstants target = sentinel;
        REQUIRE(ChemistryConstants::loadFromJsonString(text, target) == expected);
        REQUIRE(target.bitEquals(sentinel));
    };

    expectFail("", ConfigLoadStatus::SyntaxError);
    expectFail("{", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"boltzmannConstant": 1.0,})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"boltzmannConstant": 01.0})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"boltzmannConstant": 1.})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"boltzmannConstant": 1e})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"maxDiffusionSubsteps": 01})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"boltzmannConstant": 1.0} trailing)", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"unknownKey": 1.0})", ConfigLoadStatus::UnknownKey);
    expectFail(R"({"boltzmannConstant": true})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"boltzmannConstant": "1.0"})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"enableChemistry": 1})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"maxDiffusionSubsteps": 16.5})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"maxDiffusionSubsteps": 1e2})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"maxDiffusionSubsteps": "64"})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"maxDiffusionSubsteps": true})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"boltzmannConstant": 1.0, "boltzmannConstant": 2.0})", ConfigLoadStatus::DuplicateKey);
    expectFail(R"({"maxDiffusionSubsteps": -4})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"maxDiffusionSubsteps": 0})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"maxDiffusionSubsteps": 2048})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"maxBondsPerTick": 999999999999})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"boltzmannConstant": 0.0})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"thermalDiffusivity": -0.1})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"wallStiffness": 1e400})", ConfigLoadStatus::InvalidValues);

    // Load repository config/chemistry_constants.json when run from repo root
    const std::filesystem::path repoCfg = "config/chemistry_constants.json";
    if (std::filesystem::exists(repoCfg)) {
        ChemistryConstants fromRepo{};
        REQUIRE(ChemistryConstants::loadFromFile(repoCfg, fromRepo) == ConfigLoadStatus::Ok);
        REQUIRE(fromRepo.isValid());
    }

    // Load from temporary file & test missing file IoError rollback
    const std::filesystem::path tmpCfg = std::filesystem::temp_directory_path() / "_demiurge_test_chem_consts.json";
    {
        std::ofstream out(tmpCfg, std::ios::trunc);
        REQUIRE(out.is_open());
        out << R"({ "thermalDiffusivity": 0.625, "maxDiffusionSubsteps": 32, "allowStaticBonding": true })";
    }
    ChemistryConstants fromFile{};
    REQUIRE(ChemistryConstants::loadFromFile(tmpCfg, fromFile) == ConfigLoadStatus::Ok);
    REQUIRE(isRelativelyClose(fromFile.thermalDiffusivity, 0.625));
    REQUIRE(fromFile.maxDiffusionSubsteps == 32U);
    REQUIRE(fromFile.isStaticBondingAllowed());

    ChemistryConstants missingTarget = sentinel;
    REQUIRE(ChemistryConstants::loadFromFile(std::filesystem::temp_directory_path() / "_demiurge_no_such_chem.json",
                                             missingTarget) == ConfigLoadStatus::IoError);
    REQUIRE(missingTarget.bitEquals(sentinel));

    std::error_code ec;
    std::filesystem::remove(tmpCfg, ec);
}

void testSpeciesTableDefaultsSymmetryAndValidation() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    // 1. Default empty table is valid and zero-padded
    SpeciesTable emptyTable{};
    REQUIRE(emptyTable.isValid());
    REQUIRE(emptyTable.activeSpeciesCount == 0U);
    REQUIRE(emptyTable.maxFormationRadius() == 0.0);
    REQUIRE(emptyTable.maxBreakRadius() == 0.0);
    REQUIRE(!emptyTable.hasSpecies(0U));
    REQUIRE(emptyTable.getSpecies(0U) == nullptr);
    REQUIRE(emptyTable.getBondRule(kMaxSpecies, 0U) == nullptr);

    // 2. Prebiotic defaults pass all structural, symmetry, valence, and dirty-memory ABI checks
    const SpeciesTable prebiotic = SpeciesTable::createPrebioticDefaults();
    REQUIRE(prebiotic.isValid());
    REQUIRE(prebiotic.activeSpeciesCount == 5U);
    REQUIRE(prebiotic.maxValenceOf(StandardSpecies::kInert) == 0U);
    REQUIRE(prebiotic.maxValenceOf(StandardSpecies::kHydrogen) == 1U);
    REQUIRE(prebiotic.maxValenceOf(StandardSpecies::kOxygen) == 2U);
    REQUIRE(prebiotic.maxValenceOf(StandardSpecies::kNitrogen) == 3U);
    REQUIRE(prebiotic.maxValenceOf(StandardSpecies::kCarbon) == 4U);
    REQUIRE(!prebiotic.canPairBond(StandardSpecies::kInert, StandardSpecies::kCarbon));
    REQUIRE(prebiotic.canPairBond(StandardSpecies::kHydrogen, StandardSpecies::kOxygen));
    REQUIRE(prebiotic.canPairBond(StandardSpecies::kOxygen, StandardSpecies::kHydrogen));
    REQUIRE(prebiotic.canPairBond(StandardSpecies::kCarbon, StandardSpecies::kCarbon));
    REQUIRE(prebiotic.maxFormationRadius() > 1.0);
    REQUIRE(prebiotic.maxBreakRadius() > prebiotic.maxFormationRadius());

    // Dirty 0xAA memory round-trip on full 17,032-byte SpeciesTable
    {
        auto rawBuf = std::make_unique<std::byte[]>(sizeof(SpeciesTable));
        auto dirtyBuf = std::make_unique<std::byte[]>(sizeof(SpeciesTable));
        std::memcpy(rawBuf.get(), &prebiotic, sizeof(SpeciesTable));
        std::memset(dirtyBuf.get(), 0xAA, sizeof(SpeciesTable));
        std::memcpy(dirtyBuf.get(), rawBuf.get(), sizeof(SpeciesTable));
        auto restored = std::make_unique<SpeciesTable>();
        std::memcpy(restored.get(), dirtyBuf.get(), sizeof(SpeciesTable));
        REQUIRE(prebiotic.bitEquals(*restored));
    }

    // 3. Symmetry & zero-canonicalization checks on custom species registration
    SpeciesTable table{};
    REQUIRE(table.registerSpecies({
        .referenceMass = 1.5, .covalentRadius = 0.45, .electronegativity = -0.0,
        .speciesId = 2U, .maxValence = 2U
    }));
    REQUIRE(table.registerSpecies({
        .referenceMass = 3.0, .covalentRadius = 0.55, .electronegativity = 2.5,
        .speciesId = 5U, .maxValence = 4U
    }));
    REQUIRE(table.registerSpecies({
        .referenceMass = 2.0, .covalentRadius = 0.50, .electronegativity = 0.0,
        .speciesId = 0U, .maxValence = 0U
    }));
    REQUIRE(table.activeSpeciesCount == 3U);
    REQUIRE(std::bit_cast<std::uint64_t>(table.getSpecies(2U)->electronegativity) == 0ULL);

    BondRule customRule{};
    customRule.bondEnergy = 7.5;
    customRule.equilibriumLength = 1.15;
    customRule.morseAlpha = 2.0;
    customRule.activationEnergy = -0.0;
    customRule.minClampRadius = 0.5;
    customRule.formationRadius = 1.5;
    customRule.breakRadius = 2.2;
    customRule.canBond = 1U;

    REQUIRE(table.setBondRule(2U, 5U, customRule));
    REQUIRE(table.canPairBond(2U, 5U));
    REQUIRE(table.canPairBond(5U, 2U));
    REQUIRE(table.getBondRule(2U, 5U)->bitEquals(*table.getBondRule(5U, 2U)));
    REQUIRE(std::bit_cast<std::uint64_t>(table.getBondRule(2U, 5U)->activationEnergy) == 0ULL);
    REQUIRE(table.isValid());

    // Re-registering species 2 with maxValence == 0 must clear all its bond rules symmetrically
    REQUIRE(table.registerSpecies({
        .referenceMass = 1.5, .covalentRadius = 0.45, .electronegativity = 0.0,
        .speciesId = 2U, .maxValence = 0U
    }));
    REQUIRE(!table.canPairBond(2U, 5U));
    REQUIRE(!table.canPairBond(5U, 2U));
    REQUIRE(table.activeSpeciesCount == 3U);
    REQUIRE(table.isValid());

    // Restore valence on species 2 and test clearBondRule()
    REQUIRE(table.registerSpecies({
        .referenceMass = 1.5, .covalentRadius = 0.45, .electronegativity = 1.0,
        .speciesId = 2U, .maxValence = 2U
    }));
    REQUIRE(table.setBondRule(2U, 5U, customRule));
    REQUIRE(table.clearBondRule(5U, 2U));
    REQUIRE(!table.canPairBond(2U, 5U) && !table.canPairBond(5U, 2U));
    REQUIRE(!table.clearBondRule(kMaxSpecies, 0U));

    // 4. Adversarial registration & rule rejections (transactional)
    const SpeciesTable backup = table;
    REQUIRE(!table.registerSpecies({.referenceMass = 0.0, .speciesId = 6U, .maxValence = 1U}));
    REQUIRE(!table.registerSpecies({.referenceMass = -1.0, .speciesId = 6U, .maxValence = 1U}));
    REQUIRE(!table.registerSpecies({.referenceMass = nan, .speciesId = 6U, .maxValence = 1U}));
    REQUIRE(!table.registerSpecies({.referenceMass = 1.0, .covalentRadius = 0.0, .speciesId = 6U, .maxValence = 1U}));
    REQUIRE(!table.registerSpecies({.referenceMass = 1.0, .electronegativity = -0.1, .speciesId = 6U, .maxValence = 1U}));
    REQUIRE(!table.registerSpecies({.referenceMass = 1.0, .speciesId = kMaxSpecies, .maxValence = 1U}));
    REQUIRE(!table.registerSpecies({.referenceMass = 1.0, .speciesId = 6U, .maxValence = kMaxValencePerAtom + 1U}));
    REQUIRE(table.bitEquals(backup));

    // Bond rules rejected for inactive species, zero-valence species, broken hysteresis, or Morse exp overflow
    REQUIRE(!table.setBondRule(2U, 9U, customRule)); // 9 is inactive
    REQUIRE(!table.setBondRule(0U, 5U, customRule)); // 0 has maxValence == 0
    REQUIRE(!table.setBondRule(kMaxSpecies, 5U, customRule));

    auto expectBadRule = [&](auto mutator) {
        BondRule bad = customRule;
        mutator(bad);
        REQUIRE(!bad.isValid());
        REQUIRE(!table.setBondRule(2U, 5U, bad));
    };

    expectBadRule([](BondRule& r) { r.bondEnergy = 0.0; });
    expectBadRule([](BondRule& r) { r.bondEnergy = -5.0; });
    expectBadRule([](BondRule& r) { r.morseAlpha = 0.0; });
    expectBadRule([](BondRule& r) { r.activationEnergy = -0.1; });
    expectBadRule([](BondRule& r) { r.minClampRadius = 0.0; });
    expectBadRule([](BondRule& r) { r.minClampRadius = r.equilibriumLength; });
    expectBadRule([](BondRule& r) { r.formationRadius = r.equilibriumLength; });
    expectBadRule([](BondRule& r) { r.breakRadius = r.formationRadius; });     // Hysteresis violated
    expectBadRule([](BondRule& r) { r.breakRadius = r.formationRadius - 0.1; });
    expectBadRule([](BondRule& r) { r.morseAlpha = 1000.0; });                 // exp() overflow guard
    expectBadRule([&](BondRule& r) { r.bondEnergy = inf; });
    expectBadRule([&](BondRule& r) { r.breakRadius = nan; });
    expectBadRule([](BondRule& r) { r.canBond = 2U; });
    expectBadRule([](BondRule& r) { r.reserved[3] = 1U; });
    REQUIRE(table.bitEquals(backup));

    // 5. Direct tampering caught by SpeciesTable::isValid()
    {
        SpeciesTable tampered = prebiotic;
        tampered.activeSpeciesCount = 99U;
        REQUIRE(!tampered.isValid());
    }
    {
        SpeciesTable tampered = prebiotic;
        tampered.reserved[0] = 1U;
        REQUIRE(!tampered.isValid());
    }
    {
        // Break matrix symmetry directly
        SpeciesTable tampered = prebiotic;
        tampered.pairRules[SpeciesTable::pairIndex(StandardSpecies::kHydrogen, StandardSpecies::kOxygen)].bondEnergy += 0.5;
        REQUIRE(!tampered.isValid());
    }
    {
        // Force bonding onto inert zero-valence species
        SpeciesTable tampered = prebiotic;
        tampered.pairRules[SpeciesTable::pairIndex(StandardSpecies::kInert, StandardSpecies::kCarbon)] = customRule;
        tampered.pairRules[SpeciesTable::pairIndex(StandardSpecies::kCarbon, StandardSpecies::kInert)] = customRule;
        REQUIRE(!tampered.isValid());
    }
    {
        // Corrupt speciesId slot mismatch
        SpeciesTable tampered = prebiotic;
        tampered.species[2].speciesId = 3U;
        REQUIRE(!tampered.isValid());
    }
}

} // namespace

void runChemistryConfigTests() {
    testChemistryConstantsLayoutAndValidation();
    testChemistryConstantsJsonLoaderAndRollback();
    testSpeciesTableDefaultsSymmetryAndValidation();
}

} // namespace demiurge::test