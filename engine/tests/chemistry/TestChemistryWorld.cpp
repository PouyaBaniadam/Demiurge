#include "chemistry/ChemistryTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/chemistry/ChemistrySerializer.hpp"
#include "demiurge/chemistry/ChemistrySystem.hpp"
#include "demiurge/chemistry/ChemistryWorld.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <system_error>
#include <type_traits>
#include <vector>

namespace demiurge::test {

// --- Compile-Time ABI Contracts: Subtask 2.5 (DMGCHEM v3 Format) ---
static_assert(sizeof(ChemistryTelemetry) == 72,
              "ChemistryTelemetry must remain exactly 72 bytes with zero implicit padding.");
static_assert(alignof(ChemistryTelemetry) == alignof(Real), "ChemistryTelemetry alignment mismatch.");
static_assert(std::is_trivially_copyable_v<ChemistryTelemetry>, "ChemistryTelemetry must be trivially copyable.");
static_assert(std::is_standard_layout_v<ChemistryTelemetry>, "ChemistryTelemetry must have standard layout.");

static_assert(sizeof(ChemistrySnapshotHeader) == 64,
              "ChemistrySnapshotHeader must remain exactly 64 bytes with zero implicit padding.");
static_assert(alignof(ChemistrySnapshotHeader) == alignof(std::uint64_t), "Header alignment mismatch.");
static_assert(std::is_trivially_copyable_v<ChemistrySnapshotHeader>, "Header must be trivially copyable.");
static_assert(std::is_standard_layout_v<ChemistrySnapshotHeader>, "Header must have standard layout.");

static_assert(sizeof(ThermalFieldWireMeta) == 80,
              "ThermalFieldWireMeta must remain exactly 80 bytes with zero implicit padding.");
static_assert(alignof(ThermalFieldWireMeta) == alignof(std::uint64_t), "WireMeta alignment mismatch.");
static_assert(std::is_trivially_copyable_v<ThermalFieldWireMeta>, "WireMeta must be trivially copyable.");
static_assert(std::is_standard_layout_v<ThermalFieldWireMeta>, "WireMeta must have standard layout.");

static_assert(ChemistrySerializer::kFixedChemPayloadSize == 17360U,
              "DMGCHEM v3 fixed Layer 2 payload size mismatch.");

namespace {

ChemistryWorld buildReactiveTestWorld(Seed seed, std::size_t atomCount, std::size_t gridDim = 5U) {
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

    ChemistryConstants chemConst{};
    chemConst.thermalDiffusivity = 0.3;
    chemConst.thermalCouplingRate = 0.8;
    chemConst.thermalHeatCapacity = 8.0;
    chemConst.wallStiffness = 80.0;

    ChemistryWorld world = ChemistryWorld::create(
        seed, physConst, chemConst, SpeciesTable::createPrebioticDefaults(), 0.005, 0U);

    world.boundary.minBounds = {-3.0, -3.0, -3.0};
    world.boundary.maxBounds = {+3.0, +3.0, +3.0};
    world.boundary.wallStiffness = 80.0;
    world.boundary.setEnabled(true);

    const Real span = 8.0;
    const Real cellSize = span / static_cast<Real>(gridDim - 1U);
    REQUIRE(world.thermalField.initialize(
        gridDim, gridDim, gridDim, cellSize, Vec3{-4.0, -4.0, -4.0},
        0.7, 8.0, ThermalBoundaryMode::NeumannInsulated, 0.5));

    REQUIRE(world.addEnergySource(EnergySource::makePointEmitter(1U, {0.0, 0.0, 0.0}, 2.2, 2.5)) == 1U);

    for (std::size_t i = 0U; i < atomCount; ++i) {
        const std::uint32_t sp = (i % 5U == 0U)
            ? StandardSpecies::kCarbon
            : ((i % 5U == 1U) ? StandardSpecies::kOxygen : StandardSpecies::kHydrogen);
        const SpeciesDefinition* def = world.species.getSpecies(sp);
        const Vec3 pos{
            world.physics.core.rng.nextReal(-1.8, 1.8),
            world.physics.core.rng.nextReal(-1.8, 1.8),
            world.physics.core.rng.nextReal(-1.8, 1.8)
        };
        const Vec3 vel = world.physics.core.rng.nextUnitVec3() * 1.0;
        REQUIRE(world.spawnAtom({
            .position = pos,
            .velocity = vel,
            .mass = (def != nullptr) ? def->referenceMass : 1.0,
            .speciesId = sp
        }) != kInvalidEntityID);
    }

    return world;
}

void testChemistryWorldLifecycleRemoveAndFork() {
    ChemistryWorld world = ChemistryWorld::create(0x25252525ULL);
    REQUIRE(world.isValid(true));

    const EntityID a1 = world.spawnAtom({.position = {0.0, 0.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon});
    const EntityID a2 = world.spawnAtom({.position = {1.1, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen});
    const EntityID a3 = world.spawnAtom({.position = {-1.1, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen});
    REQUIRE(a1 == 1U && a2 == 2U && a3 == 3U);

    const BondRule* chRule = world.species.getBondRule(StandardSpecies::kCarbon, StandardSpecies::kHydrogen);
    REQUIRE(chRule != nullptr);
    REQUIRE(world.bonds.addBondFromRule(a1, a2, *chRule, 0U) == 1U);
    REQUIRE(world.bonds.addBondFromRule(a1, a3, *chRule, 0U) == 2U);
    REQUIRE(world.bonds.size() == 2U);

    // Removing central atom automatically removes all attached bonds (zero orphans)
    REQUIRE(world.removeAtomAt(0U));
    REQUIRE(world.physics.particles.size() == 2U);
    REQUIRE(world.bonds.empty());
    REQUIRE(world.isValid(true));

    // Energy source monotonic allocation + invalid rejection + overflow guard
    const EntityID s1 = world.addEnergySource(EnergySource::makePointEmitter(99U, {0.0, 0.0, 0.0}, 2.0, 5.0));
    REQUIRE(s1 == 1U && world.nextSourceId == 2U);

    EnergySource badSrc = EnergySource::makePointEmitter(1U, {0.0, 0.0, 0.0}, -1.0, 5.0);
    REQUIRE(world.addEnergySource(badSrc) == kInvalidEntityID);
    REQUIRE(world.energySources.size() == 1U && world.nextSourceId == 2U);

    ChemistryWorld maxSrcWorld = world;
    maxSrcWorld.nextSourceId = std::numeric_limits<EntityID>::max();
    REQUIRE(maxSrcWorld.addEnergySource(EnergySource::makePointEmitter(1U, {0.0, 0.0, 0.0}, 1.0, 1.0)) ==
            kInvalidEntityID);

    // Multiverse fork isolation & collision rejection
    const ChemistryWorld parentCopy = world;
    ChemistryWorld branch{};
    REQUIRE(world.forkReality(0U, 0xAAAAULL, branch) == EngineStatus::TimelineCollision);
    REQUIRE(world.forkReality(7U, 0xAAAAULL, branch) == EngineStatus::Ok);
    REQUIRE(world.bitEquals(parentCopy));
    REQUIRE(branch.physics.core.branchId == 7U);
    REQUIRE(ChemistrySerializer::computeWorldHash(branch) != ChemistrySerializer::computeWorldHash(world));
}

void testSerializerV3RoundTripStreamingHashAndAdversarialCorruption() {
    // 1. Empty world (0 atoms, 0 bonds, disabled thermal field, 0 sources)
    {
        const ChemistryWorld emptyWorld = ChemistryWorld::create(42ULL);
        std::vector<std::byte> bytes;
        REQUIRE(ChemistrySerializer::serializeToBytes(emptyWorld, bytes) == ChemSerializeStatus::Ok);

        ChemistrySnapshotHeader hdr{};
        std::memcpy(&hdr, bytes.data(), sizeof(ChemistrySnapshotHeader));
        REQUIRE(hdr.bondCount == 0U && hdr.thermalNodeCount == 0U && hdr.energySourceCount == 0U);
        REQUIRE(hdr.payloadHash == ChemistrySerializer::computeWorldHash(emptyWorld));

        ChemistryWorld restored{};
        REQUIRE(ChemistrySerializer::deserializeFromBytes(bytes.data(), bytes.size(), restored) ==
                ChemSerializeStatus::Ok);
        REQUIRE(emptyWorld.bitEquals(restored));
    }

    // 2. Rich live reactive world round-trip + streaming hash identity + reserialize identity
    ChemistryWorld rich = buildReactiveTestWorld(0x25C4E301ULL, 12U, 4U);
    ChemistrySystem sys{};
    REQUIRE(sys.stepTicks(rich, 60U) == ChemistryStatus::Ok);
    REQUIRE(rich.isValid(true));

    std::vector<std::byte> richBytes;
    REQUIRE(ChemistrySerializer::serializeToBytes(rich, richBytes) == ChemSerializeStatus::Ok);

    ChemistrySnapshotHeader richHdr{};
    std::memcpy(&richHdr, richBytes.data(), sizeof(ChemistrySnapshotHeader));
    REQUIRE(richHdr.payloadHash == ChemistrySerializer::computeWorldHash(rich));

    ChemistryWorld restoredRich{};
    REQUIRE(ChemistrySerializer::deserializeFromBytes(richBytes.data(), richBytes.size(), restoredRich) ==
            ChemSerializeStatus::Ok);
    REQUIRE(rich.bitEquals(restoredRich));

    std::vector<std::byte> reserialized;
    REQUIRE(ChemistrySerializer::serializeToBytes(restoredRich, reserialized) == ChemSerializeStatus::Ok);
    REQUIRE(richBytes == reserialized);

    // 3. Adversarial single-byte corruption across header, physics, Layer 2 metadata, bonds, grid, and sources
    ChemistryWorld compact = buildReactiveTestWorld(0xBADB1725ULL, 2U, 2U);
    const BondRule* hhRule = compact.species.getBondRule(StandardSpecies::kHydrogen, StandardSpecies::kHydrogen);
    REQUIRE(hhRule != nullptr);
    REQUIRE(compact.bonds.addBondFromRule(1U, 2U, *hhRule, 0U) == 1U);
    REQUIRE(sys.stepTicks(compact, 5U) == ChemistryStatus::Ok);

    std::vector<std::byte> validBytes;
    REQUIRE(ChemistrySerializer::serializeToBytes(compact, validBytes) == ChemSerializeStatus::Ok);

    const ChemistryWorld sentinel = ChemistryWorld::create(0x9999ULL);

    // Compute exact section offsets so we hit EVERY byte outside the 17KB SpeciesTable + strided SpeciesTable
    ChemistrySnapshotHeader compactHdr{};
    std::memcpy(&compactHdr, validBytes.data(), sizeof(ChemistrySnapshotHeader));
    const std::size_t speciesStart =
        ChemistrySerializer::kHeaderSize +
        static_cast<std::size_t>(compactHdr.physicsBlobSize) +
        sizeof(ChemistryConstants) +
        sizeof(ThermalBoundary) +
        sizeof(ChemistryTelemetry);
    const std::size_t speciesEnd = speciesStart + sizeof(SpeciesTable);

    for (std::size_t idx = 0U; idx < validBytes.size(); ++idx) {
        if (idx > speciesStart + 64U && idx + 64U < speciesEnd && ((idx - speciesStart) % 128U) != 0U) {
            continue;
        }
        std::vector<std::byte> mutated = validBytes;
        mutated[idx] ^= std::byte{0x01};
        ChemistryWorld target = sentinel;
        const ChemSerializeStatus st =
            ChemistrySerializer::deserializeFromBytes(mutated.data(), mutated.size(), target);
        REQUIRE(st != ChemSerializeStatus::Ok);
        REQUIRE(target.bitEquals(sentinel));
    }

    // 4. Framing, OOM limit bombs, compression flags, and forged-checksum invalid payload
    {
        ChemistryWorld target = sentinel;
        REQUIRE(ChemistrySerializer::deserializeFromBytes(nullptr, validBytes.size(), target) ==
                ChemSerializeStatus::TruncatedData);
        REQUIRE(ChemistrySerializer::deserializeFromBytes(validBytes.data(), 16U, target) ==
                ChemSerializeStatus::TruncatedData);
        REQUIRE(ChemistrySerializer::deserializeFromBytes(validBytes.data(), validBytes.size() - 1U, target) ==
                ChemSerializeStatus::TruncatedData);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badMagic = validBytes;
        badMagic[0] = std::byte{'X'};
        ChemistryWorld target = sentinel;
        REQUIRE(ChemistrySerializer::deserializeFromBytes(badMagic.data(), badMagic.size(), target) ==
                ChemSerializeStatus::InvalidMagic);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badVer = validBytes;
        ChemistrySnapshotHeader h{};
        std::memcpy(&h, badVer.data(), sizeof(h));
        h.formatVersion = 99U;
        std::memcpy(badVer.data(), &h, sizeof(h));
        ChemistryWorld target = sentinel;
        REQUIRE(ChemistrySerializer::deserializeFromBytes(badVer.data(), badVer.size(), target) ==
                ChemSerializeStatus::UnsupportedVersion);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badComp = validBytes;
        ChemistrySnapshotHeader h{};
        std::memcpy(&h, badComp.data(), sizeof(h));
        h.compressionFlags = 2U;
        std::memcpy(badComp.data(), &h, sizeof(h));
        ChemistryWorld target = sentinel;
        REQUIRE(ChemistrySerializer::deserializeFromBytes(badComp.data(), badComp.size(), target) ==
                ChemSerializeStatus::UnsupportedCompression);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        // OOM bombs on particles, bonds, thermal nodes, and energy sources
        ChemistryWorld target = sentinel;
        REQUIRE(ChemistrySerializer::deserializeFromBytes(
                    validBytes.data(), validBytes.size(), target, {.maxParticles = 1U}) ==
                ChemSerializeStatus::ParticleLimitExceeded);
        REQUIRE(ChemistrySerializer::deserializeFromBytes(
                    validBytes.data(), validBytes.size(), target, {.maxBonds = 0U}) ==
                ChemSerializeStatus::BondLimitExceeded);
        REQUIRE(ChemistrySerializer::deserializeFromBytes(
                    validBytes.data(), validBytes.size(), target, {.maxThermalNodes = 4U}) ==
                ChemSerializeStatus::ThermalNodeLimitExceeded);
        REQUIRE(ChemistrySerializer::deserializeFromBytes(
                    validBytes.data(), validBytes.size(), target, {.maxEnergySources = 0U}) ==
                ChemSerializeStatus::EnergySourceLimitExceeded);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        // Forged payload with VALID FNV-1a checksum over corrupted reserved padding in ChemistryConstants
        auto forged = validBytes;
        const std::size_t padOffset =
            ChemistrySerializer::kHeaderSize +
            static_cast<std::size_t>(compactHdr.physicsBlobSize) +
            sizeof(ChemistryConstants) - 1U;
        forged[padOffset] = std::byte{0x01};
        ChemistrySnapshotHeader h{};
        std::memcpy(&h, forged.data(), sizeof(h));
        h.payloadHash = StateSerializer::computeHash(
            forged.data() + ChemistrySerializer::kHeaderSize, static_cast<std::size_t>(h.payloadSize));
        std::memcpy(forged.data(), &h, sizeof(h));

        ChemistryWorld target = sentinel;
        REQUIRE(ChemistrySerializer::deserializeFromBytes(forged.data(), forged.size(), target) ==
                ChemSerializeStatus::InvalidWorld);
        REQUIRE(target.bitEquals(sentinel));
    }
}

void testLiveReactiveTimeTravelHibernateAndLuciferRealTime() {
    const std::filesystem::path snapDir = resolveTestSnapshotDir();
    std::error_code ec;
    std::filesystem::create_directories(snapDir, ec);
    const std::filesystem::path snapPath = snapDir / "test_subtask_25_chem.dmrg3";
    const std::filesystem::path tmpPath  = snapDir / "test_subtask_25_chem.dmrg3.tmp";
    std::filesystem::remove(snapPath, ec);
    std::filesystem::remove(tmpPath, ec);

    constexpr Seed kSeed = 0x2511AE00ULL;
    EngineConfig kfCfg{};
    kfCfg.keyframeInterval = 60U;
    kfCfg.maxKeyframesPerBranch = 4U; // Forces mid-history eviction while preserving Tick 0
    kfCfg.preserveEarliestKeyframe = true;

    ChemistrySystem sysA(kfCfg);
    ChemistryWorld worldA = buildReactiveTestWorld(kSeed, 16U, 5U);
    sysA.reserveWorkspaces(16U, worldA.thermalField.temperatureGrid.totalNodes());

    const ChemistryWorld truthAt0 = worldA;
    ChemistryWorld truthAt95{};
    ChemistryWorld truthAt215{};

    for (Tick t = 0U; t < 300U; ++t) {
        REQUIRE(sysA.stepOnce(worldA) == ChemistryStatus::Ok);
        if (worldA.physics.core.clock.currentTick() == 95U) truthAt95 = worldA;
        if (worldA.physics.core.clock.currentTick() == 215U) truthAt215 = worldA;
    }
    const ChemistryWorld truthAt300 = worldA;
    const std::uint64_t hashAt300 = ChemistrySystem::computeWorldHash(truthAt300);

    // Confirm real reactive & thermal activity occurred during the run
    REQUIRE(truthAt300.telemetry.bondsFormedTotal > 0U);
    REQUIRE(truthAt300.telemetry.cumulativeEnergyInjected > 0.0);

    // 1. Bounded Keyframe Rewind across active & evicted mid-history ticks + Genesis + Fast-Forward
    REQUIRE(sysA.keyframeCountForBranch(0U) == 4U);
    REQUIRE(sysA.keyframes().front().tick == 0U);

    REQUIRE(sysA.rewindToTick(worldA, 215U) == ChemistryStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt215));

    REQUIRE(sysA.rewindToTick(worldA, 95U) == ChemistryStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt95));

    REQUIRE(sysA.rewindToTick(worldA, 0U) == ChemistryStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt0));

    REQUIRE(sysA.fastForwardToTick(worldA, 300U) == ChemistryStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt300));
    REQUIRE(ChemistrySystem::computeWorldHash(worldA) == hashAt300);

    // 2. Mid-run SSD Hibernate at Tick 150 -> destroy RAM -> Wake -> finish to Tick 300
    {
        ChemistrySystem sysHalf{};
        ChemistryWorld worldHalf = buildReactiveTestWorld(kSeed, 16U, 5U);
        REQUIRE(sysHalf.stepTicks(worldHalf, 150U) == ChemistryStatus::Ok);
        REQUIRE(ChemistrySystem::hibernateToFile(worldHalf, snapPath) == ChemSerializeStatus::Ok);
        REQUIRE(std::filesystem::exists(snapPath));
        REQUIRE(!std::filesystem::exists(tmpPath));
    }

    ChemistryWorld woken{};
    REQUIRE(ChemistrySystem::wakeFromFile(snapPath, woken) == ChemSerializeStatus::Ok);
    REQUIRE(woken.physics.core.clock.currentTick() == 150U);

    ChemistrySystem sysResume{};
    REQUIRE(sysResume.stepTicks(woken, 150U) == ChemistryStatus::Ok);
    REQUIRE(woken.physics.core.clock.currentTick() == 300U);
    REQUIRE(woken.bitEquals(truthAt300));
    REQUIRE(ChemistrySystem::computeWorldHash(woken) == hashAt300);

    // 3. Lucifer Real-Time Loop (pause + 2.0x speed) matches headless run bit-for-bit
    ChemistryWorld rtWorld = buildReactiveTestWorld(kSeed, 16U, 5U);
    ChemistrySystem rtSys{};
    rtWorld.physics.core.clock.pause();
    std::uint32_t pausedRan = 99U;
    REQUIRE(rtSys.updateRealTime(rtWorld, 1.0, &pausedRan) == ChemistryStatus::Ok);
    REQUIRE(pausedRan == 0U && rtWorld.physics.core.clock.currentTick() == 0U);

    rtWorld.physics.core.clock.resume();
    REQUIRE(rtWorld.physics.core.clock.setTimeScale(2.0));
    for (int f = 0; f < 150; ++f) {
        std::uint32_t ran = 0U;
        REQUIRE(rtSys.updateRealTime(rtWorld, 0.005, &ran) == ChemistryStatus::Ok);
        REQUIRE(ran == 2U);
    }
    REQUIRE(rtWorld.physics.core.clock.currentTick() == 300U);
    REQUIRE(rtWorld.physics.particles.bitEquals(truthAt300.physics.particles));
    REQUIRE(rtWorld.bonds.bitEquals(truthAt300.bonds));
    REQUIRE(rtWorld.thermalField.bitEquals(truthAt300.thermalField));

    // 4. Disk corruption detected safely with zero target mutation
    {
        std::fstream corruptor(snapPath, std::ios::binary | std::ios::in | std::ios::out);
        REQUIRE(corruptor.is_open());
        corruptor.seekg(200);
        char b = 0;
        corruptor.read(&b, 1);
        b ^= 0x33;
        corruptor.seekp(200);
        corruptor.write(&b, 1);
        corruptor.flush();
    }
    ChemistryWorld untouched = truthAt0;
    REQUIRE(ChemistrySystem::wakeFromFile(snapPath, untouched) == ChemSerializeStatus::ChecksumMismatch);
    REQUIRE(untouched.bitEquals(truthAt0));

    std::filesystem::remove(snapPath, ec);
    std::filesystem::remove(tmpPath, ec);
}

} // namespace

void runChemistryWorldTests() {
    testChemistryWorldLifecycleRemoveAndFork();
    testSerializerV3RoundTripStreamingHashAndAdversarialCorruption();
    testLiveReactiveTimeTravelHibernateAndLuciferRealTime();
}

} // namespace demiurge::test
