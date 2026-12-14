#include "physics/PhysicsTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/physics/ParticlePool.hpp"
#include "demiurge/physics/PhysicsConstants.hpp"
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <system_error>
#include <type_traits>

namespace demiurge::test {

// --- Compile-Time Contracts: Subtask 1.1 (PhysicsConstants) ---
static_assert(sizeof(PhysicsConstants) == 88, "PhysicsConstants must remain exactly 88 bytes with zero padding.");
static_assert(alignof(PhysicsConstants) == alignof(Real), "PhysicsConstants alignment mismatch.");
static_assert(std::is_trivially_copyable_v<PhysicsConstants>, "PhysicsConstants must be trivially copyable.");
static_assert(std::is_standard_layout_v<PhysicsConstants>, "PhysicsConstants must have standard memory layout.");

namespace {

void testPhysicsConstantsLayoutAndValidation() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    PhysicsConstants defaults{};
    REQUIRE(defaults.isValid());
    REQUIRE(defaults.isGravityEnabled());
    REQUIRE(defaults.isElectromagnetismEnabled());
    REQUIRE(defaults.isLennardJonesEnabled());
    REQUIRE(defaults.isSpeedLimitEnabled());

    // Dirty 0xAA memory round-trip proves zero implicit padding leakage.
    std::byte raw[sizeof(PhysicsConstants)]{};
    std::memcpy(raw, &defaults, sizeof(PhysicsConstants));
    alignas(PhysicsConstants) std::byte dirty[sizeof(PhysicsConstants)];
    std::memset(dirty, 0xAA, sizeof(dirty));
    std::memcpy(dirty, raw, sizeof(PhysicsConstants));
    PhysicsConstants restored{};
    std::memcpy(&restored, dirty, sizeof(PhysicsConstants));
    REQUIRE(defaults.bitEquals(restored));

    // Toggle setters & -0.0 canonicalization
    PhysicsConstants toggled = defaults;
    toggled.setGravityEnabled(false);
    toggled.setElectromagnetismEnabled(false);
    toggled.setLennardJonesEnabled(false);
    toggled.setSpeedLimitEnabled(false);
    REQUIRE(!toggled.isGravityEnabled() && !toggled.isElectromagnetismEnabled());
    REQUIRE(!toggled.isLennardJonesEnabled() && !toggled.isSpeedLimitEnabled());
    REQUIRE(toggled.isValid());

    toggled.gravitationalConstant = -0.0;
    toggled.coulombConstant = -0.0;
    toggled.ljEpsilon = -0.0;
    toggled.canonicalizeZeros();
    REQUIRE(std::bit_cast<std::uint64_t>(toggled.gravitationalConstant) == 0ULL);
    REQUIRE(std::bit_cast<std::uint64_t>(toggled.coulombConstant) == 0ULL);
    REQUIRE(std::bit_cast<std::uint64_t>(toggled.ljEpsilon) == 0ULL);

    auto expectInvalid = [&](auto mutator) {
        PhysicsConstants bad = defaults;
        mutator(bad);
        REQUIRE(!bad.isValid());
    };

    expectInvalid([](PhysicsConstants& c) { c.gravitationalConstant = -1e-6; });
    expectInvalid([&](PhysicsConstants& c) { c.gravitationalConstant = nan; });
    expectInvalid([](PhysicsConstants& c) { c.coulombConstant = -0.5; });
    expectInvalid([&](PhysicsConstants& c) { c.coulombConstant = inf; });
    expectInvalid([](PhysicsConstants& c) { c.speedOfLight = 0.0; });
    expectInvalid([](PhysicsConstants& c) { c.speedOfLight = -10.0; });
    expectInvalid([&](PhysicsConstants& c) { c.speedOfLight = inf; });
    expectInvalid([](PhysicsConstants& c) { c.gravitySoftening = 0.0; });
    expectInvalid([](PhysicsConstants& c) { c.coulombSoftening = -0.01; });
    expectInvalid([](PhysicsConstants& c) { c.ljEpsilon = -1.0; });
    expectInvalid([](PhysicsConstants& c) { c.ljSigma = 0.0; });
    expectInvalid([](PhysicsConstants& c) { c.ljCutoffRadius = 0.0; });
    expectInvalid([](PhysicsConstants& c) { c.ljMinClampRadius = 0.0; });
    expectInvalid([](PhysicsConstants& c) { c.ljMinClampRadius = c.ljCutoffRadius; });
    expectInvalid([](PhysicsConstants& c) { c.ljMinClampRadius = c.ljCutoffRadius + 0.1; });
    expectInvalid([](PhysicsConstants& c) { c.spatialCellSize = 0.0; });
    expectInvalid([](PhysicsConstants& c) { c.enableGravity = 2U; });
    expectInvalid([](PhysicsConstants& c) { c.reserved[2] = 1U; });
}

void testPhysicsConstantsJsonLoaderAndRollback() {
    const std::string fullJson = R"({
        "gravitationalConstant": 6.6743e-11,
        "coulombConstant": 8.98755e9,
        "speedOfLight": 299792458,
        "gravitySoftening": 1e-4,
        "coulombSoftening": 2.5e-5,
        "ljEpsilon": 0.5,
        "ljSigma": 1.25,
        "ljCutoffRadius": 3.125,
        "ljMinClampRadius": 0.625,
        "spatialCellSize": 3.2,
        "enableGravity": true,
        "enableElectromagnetism": false,
        "enableLennardJones": true,
        "enableSpeedLimit": false
    })";

    PhysicsConstants loaded{};
    REQUIRE(PhysicsConstants::loadFromJsonString(fullJson, loaded) == ConfigLoadStatus::Ok);
    REQUIRE(isRelativelyClose(loaded.gravitationalConstant, 6.6743e-11));
    REQUIRE(isRelativelyClose(loaded.coulombConstant, 8.98755e9));
    REQUIRE(isRelativelyClose(loaded.speedOfLight, 299792458.0));
    REQUIRE(isRelativelyClose(loaded.gravitySoftening, 1e-4));
    REQUIRE(isRelativelyClose(loaded.coulombSoftening, 2.5e-5));
    REQUIRE(isRelativelyClose(loaded.ljCutoffRadius, 3.125));
    REQUIRE(loaded.isGravityEnabled());
    REQUIRE(!loaded.isElectromagnetismEnabled());
    REQUIRE(loaded.isLennardJonesEnabled());
    REQUIRE(!loaded.isSpeedLimitEnabled());

    // Partial override preserves untouched fields
    PhysicsConstants partial = loaded;
    REQUIRE(PhysicsConstants::loadFromJsonString(R"({ "gravitationalConstant": 2.5, "enableSpeedLimit": true })", partial) ==
            ConfigLoadStatus::Ok);
    REQUIRE(partial.gravitationalConstant == 2.5);
    REQUIRE(partial.isSpeedLimitEnabled());
    REQUIRE(isRelativelyClose(partial.coulombConstant, 8.98755e9));
    REQUIRE(!partial.isElectromagnetismEnabled());

    // Empty object is valid no-op
    PhysicsConstants emptyTest = partial;
    REQUIRE(PhysicsConstants::loadFromJsonString("  {  }  ", emptyTest) == ConfigLoadStatus::Ok);
    REQUIRE(emptyTest.bitEquals(partial));

    // Adversarial JSON failures must NEVER mutate target constants
    const PhysicsConstants sentinel = partial;
    auto expectFail = [&](std::string_view text, ConfigLoadStatus expected) {
        PhysicsConstants target = sentinel;
        REQUIRE(PhysicsConstants::loadFromJsonString(text, target) == expected);
        REQUIRE(target.bitEquals(sentinel));
    };

    expectFail("", ConfigLoadStatus::SyntaxError);
    expectFail("{", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"gravitationalConstant": 1.0,})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"gravitationalConstant": 01.0})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"gravitationalConstant": 1.})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"gravitationalConstant": 1e})", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"gravitationalConstant": 1.0} extra)", ConfigLoadStatus::SyntaxError);
    expectFail(R"({"unknownConstant": 1.0})", ConfigLoadStatus::UnknownKey);
    expectFail(R"({"gravitationalConstant": true})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"gravitationalConstant": "1.0"})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"enableGravity": 1})", ConfigLoadStatus::TypeMismatch);
    expectFail(R"({"gravitationalConstant": 1.0, "gravitationalConstant": 2.0})", ConfigLoadStatus::DuplicateKey);
    expectFail(R"({"gravitationalConstant": -5.0})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"speedOfLight": 0.0})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"speedOfLight": 1e400})", ConfigLoadStatus::InvalidValues);
    expectFail(R"({"ljMinClampRadius": 3.0, "ljCutoffRadius": 2.0})", ConfigLoadStatus::InvalidValues);

    // External file load
    const std::filesystem::path repoCfg = "config/universe_constants.json";
    if (std::filesystem::exists(repoCfg)) {
        PhysicsConstants fromRepo{};
        REQUIRE(PhysicsConstants::loadFromFile(repoCfg, fromRepo) == ConfigLoadStatus::Ok);
        REQUIRE(fromRepo.isValid());
    }

    const std::filesystem::path tmpCfg = std::filesystem::temp_directory_path() / "_demiurge_test_consts.json";
    {
        std::ofstream out(tmpCfg, std::ios::trunc);
        REQUIRE(out.is_open());
        out << R"({ "gravitationalConstant": 4.25, "ljSigma": 1.5, "enableGravity": false })";
    }
    PhysicsConstants fromFile{};
    REQUIRE(PhysicsConstants::loadFromFile(tmpCfg, fromFile) == ConfigLoadStatus::Ok);
    REQUIRE(fromFile.gravitationalConstant == 4.25);
    REQUIRE(fromFile.ljSigma == 1.5);
    REQUIRE(!fromFile.isGravityEnabled());

    PhysicsConstants missingTarget = sentinel;
    REQUIRE(PhysicsConstants::loadFromFile(std::filesystem::temp_directory_path() / "_demiurge_no_such_file.json",
                                           missingTarget) == ConfigLoadStatus::IoError);
    REQUIRE(missingTarget.bitEquals(sentinel));

    std::error_code ec;
    std::filesystem::remove(tmpCfg, ec);
}

void testParticlePoolInsertionInvariantsAndRemoval() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    ParticlePool pool{};
    REQUIRE(pool.empty());
    REQUIRE(pool.size() == 0U);
    REQUIRE(pool.hasUniformSizes());
    REQUIRE(pool.isValid(true));

    // Standard massive particle with -0.0 canonicalization
    REQUIRE(pool.addParticle(1U, {
        .position = {-0.0, 2.0, -3.0},
        .velocity = {1.0, -0.0, 0.5},
        .acceleration = {-0.0, -0.0, 0.0},
        .mass = 4.0,
        .charge = -0.0,
        .spin = -0.0,
        .localTimeFactor = 1.0,
        .speciesId = 2U,
        .flags = ParticleFlags::kNone
    }));
    REQUIRE(pool.size() == 1U);
    REQUIRE(pool.invMasses[0] == 0.25);
    REQUIRE(std::bit_cast<std::uint64_t>(pool.positions[0].x) == 0ULL);
    REQUIRE(std::bit_cast<std::uint64_t>(pool.charges[0]) == 0ULL);
    REQUIRE(std::bit_cast<std::uint64_t>(pool.spins[0]) == 0ULL);
    REQUIRE(pool.forces[0].isApproxEqual({0.0, 0.0, 0.0}, 0.0));

    // Static massive anchor -> invMass == 0.0 while retaining gravitational mass
    REQUIRE(pool.addParticle(2U, {
        .position = {10.0, 0.0, 0.0},
        .mass = 1000.0,
        .charge = 5.0,
        .flags = ParticleFlags::kStatic
    }));
    REQUIRE(pool.masses[1] == 1000.0);
    REQUIRE(pool.invMasses[1] == 0.0);

    // Massless particle -> auto-tagged kMassless with invMass == 0.0
    REQUIRE(pool.addParticle(3U, {
        .position = {0.0, 5.0, 0.0},
        .mass = 0.0,
        .localTimeFactor = 0.0,
        .flags = ParticleFlags::kFrozen
    }));
    REQUIRE(pool.masses[2] == 0.0);
    REQUIRE(pool.invMasses[2] == 0.0);
    REQUIRE((pool.flags[2] & ParticleFlags::kMassless) != 0U);
    REQUIRE((pool.flags[2] & ParticleFlags::kFrozen) != 0U);
    REQUIRE(pool.isValid(true));

    // Reject invalid descriptors without mutating pool
    REQUIRE(!pool.addParticle(kInvalidEntityID, {.mass = 1.0}));
    REQUIRE(!pool.addParticle(4U, {.position = {nan, 0.0, 0.0}}));
    REQUIRE(!pool.addParticle(4U, {.velocity = {0.0, inf, 0.0}}));
    REQUIRE(!pool.addParticle(4U, {.acceleration = {0.0, 0.0, -inf}}));
    REQUIRE(!pool.addParticle(4U, {.mass = -0.1}));
    REQUIRE(!pool.addParticle(4U, {.mass = nan}));
    REQUIRE(!pool.addParticle(4U, {.mass = 1e-320}));
    REQUIRE(!pool.addParticle(4U, {.mass = 2.0, .flags = ParticleFlags::kMassless}));
    REQUIRE(!pool.addParticle(4U, {.charge = inf}));
    REQUIRE(!pool.addParticle(4U, {.spin = nan}));
    REQUIRE(!pool.addParticle(4U, {.localTimeFactor = -0.5}));
    REQUIRE(!pool.addParticle(4U, {.localTimeFactor = inf}));
    REQUIRE(pool.size() == 3U);

    // clearForces() & O(1) swapRemoveAt()
    REQUIRE(pool.addParticle(4U, {.position = {9.0, 9.0, 9.0}, .mass = 8.0, .spin = 0.5, .speciesId = 7U}));
    pool.forces[0] = {5.0, -2.0, 1.0};
    pool.forces[3] = {-3.0, 4.0, 9.0};
    pool.clearForces();
    for (std::size_t i = 0U; i < pool.size(); ++i) {
        REQUIRE(pool.forces[i].isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    }

    REQUIRE(!pool.swapRemoveAt(99U));
    REQUIRE(pool.swapRemoveAt(1U));
    REQUIRE(pool.size() == 3U);
    REQUIRE(pool.entityIds[0] == 1U);
    REQUIRE(pool.entityIds[1] == 4U);
    REQUIRE(pool.entityIds[2] == 3U);
    REQUIRE(pool.masses[1] == 8.0);
    REQUIRE(pool.invMasses[1] == 0.125);
    REQUIRE(pool.spins[1] == 0.5);
    REQUIRE(pool.speciesIds[1] == 7U);
    REQUIRE(pool.isValid(true));

    // Tamper detection in isValid()
    {
        ParticlePool bad = pool;
        bad.spins.pop_back();
        REQUIRE(!bad.hasUniformSizes());
        REQUIRE(!bad.isValid(true));
    }
    {
        ParticlePool bad = pool;
        bad.entityIds[2] = bad.entityIds[0];
        REQUIRE(!bad.isValid(true));
    }
    {
        ParticlePool bad = pool;
        bad.invMasses[0] = 999.0;
        REQUIRE(!bad.isValid(true));
    }
    {
        ParticlePool bad = pool;
        bad.flags[1] |= ParticleFlags::kStatic;
        REQUIRE(!bad.isValid(true));
    }
    {
        ParticlePool bad = pool;
        bad.forces[0].z = nan;
        REQUIRE(!bad.isValid(true));
    }
    {
        ParticlePool copy = pool;
        REQUIRE(pool.bitEquals(copy));
        copy.spins[1] += 1e-12;
        REQUIRE(!pool.bitEquals(copy));
    }
}

void testParticlePool50kAllocationStress() {
    constexpr std::size_t kCount = 50000U;
    ParticlePool pool{};
    pool.reserve(kCount);

    for (std::size_t i = 0U; i < kCount; ++i) {
        const Real idx = static_cast<Real>(i);
        REQUIRE(pool.addParticle(static_cast<EntityID>(i + 1U), {
            .position = {idx * 0.1, -idx * 0.2, idx * 0.05},
            .velocity = {0.5, -0.25, 0.125},
            .mass = 1.0 + static_cast<Real>(i % 10U),
            .charge = (i % 2U == 0U) ? 1.0 : -1.0,
            .spin = (i % 2U == 0U) ? 0.5 : -0.5,
            .localTimeFactor = 1.0,
            .speciesId = static_cast<std::uint32_t>(i % 8U),
            .flags = ParticleFlags::kNone
        }));
    }

    REQUIRE(pool.size() == kCount);
    REQUIRE(pool.hasUniformSizes());
    REQUIRE(pool.isValid(true));

    for (std::size_t i = 0U; i < 1000U; ++i) {
        REQUIRE(pool.swapRemoveAt(i * 17U % pool.size()));
    }
    REQUIRE(pool.size() == kCount - 1000U);
    REQUIRE(pool.isValid(true));

    pool.clear();
    REQUIRE(pool.empty());
    REQUIRE(pool.isValid(true));
}

} // namespace

void runParticlePoolTests() {
    testPhysicsConstantsLayoutAndValidation();
    testPhysicsConstantsJsonLoaderAndRollback();
    testParticlePoolInsertionInvariantsAndRemoval();
    testParticlePool50kAllocationStress();
}

} // namespace demiurge::test