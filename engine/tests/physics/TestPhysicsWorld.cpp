#include "physics/PhysicsTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/physics/PhysicsSerializer.hpp"
#include "demiurge/physics/PhysicsSystem.hpp"
#include "demiurge/physics/PhysicsWorld.hpp"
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

// --- Compile-Time Contracts: Subtask 1.5 (DMGWRLD v2 Format) ---
static_assert(sizeof(WorldSnapshotHeader) == 40, "WorldSnapshotHeader must remain exactly 40 bytes.");
static_assert(alignof(WorldSnapshotHeader) == alignof(std::uint64_t), "WorldSnapshotHeader alignment mismatch.");
static_assert(std::is_trivially_copyable_v<WorldSnapshotHeader>, "WorldSnapshotHeader must be trivially copyable.");
static_assert(std::is_standard_layout_v<WorldSnapshotHeader>, "WorldSnapshotHeader must have standard memory layout.");
static_assert(PhysicsSerializer::kFixedPayloadSize == 200U, "DMGWRLD v2 fixed payload must be 200 bytes.");
static_assert(PhysicsSerializer::kBytesPerParticle == 152U, "DMGWRLD v2 per-particle wire size must be 152 bytes.");

namespace {

PhysicsWorld buildTestWorld(Seed seed, std::size_t particleCount) {
    PhysicsConstants c{};
    c.gravitationalConstant = 0.5;
    c.coulombConstant = 0.2;
    c.speedOfLight = 50.0;
    c.gravitySoftening = 0.1;
    c.coulombSoftening = 0.1;
    c.ljEpsilon = 0.5;
    c.ljSigma = 1.0;
    c.ljCutoffRadius = 2.5;
    c.ljMinClampRadius = 0.5;
    c.spatialCellSize = 2.5;

    PhysicsWorld world = PhysicsWorld::create(seed, c, 1.0 / 64.0, 0U);
    world.particles.reserve(particleCount);

    for (std::size_t i = 0U; i < particleCount; ++i) {
        const Vec3 pos{
            world.core.rng.nextReal(-5.0, 5.0),
            world.core.rng.nextReal(-5.0, 5.0),
            world.core.rng.nextReal(-5.0, 5.0)
        };
        const Vec3 vel{
            world.core.rng.nextReal(-1.5, 1.5),
            world.core.rng.nextReal(-1.5, 1.5),
            world.core.rng.nextReal(-1.5, 1.5)
        };
        const Real mass = (i % 19U == 0U) ? 0.0 : world.core.rng.nextReal(0.5, 5.0);
        const Real charge = world.core.rng.nextReal(-1.0, 1.0);
        const Real spin = (i % 2U == 0U) ? 0.5 : -0.5;
        const std::uint32_t pFlags = (i % 29U == 0U && mass > 0.0) ? ParticleFlags::kStatic : ParticleFlags::kNone;

        const EntityID id = world.spawnParticle({
            .position = pos,
            .velocity = vel,
            .mass = mass,
            .charge = charge,
            .spin = spin,
            .localTimeFactor = 1.0,
            .speciesId = static_cast<std::uint32_t>(i % 4U),
            .flags = pFlags
        });
        REQUIRE(id != kInvalidEntityID);
    }

    return world;
}

void testPhysicsWorldSpawnRemoveAndFork() {
    PhysicsWorld world = PhysicsWorld::create(0x15151515ULL, {}, 1.0 / 64.0, 0U);
    REQUIRE(world.isValid(true));
    REQUIRE(!world.isAccelerationsPrimed());
    REQUIRE(world.core.nextEntityId == 1U);

    // Valid spawns allocate monotonic EntityIDs
    const EntityID id1 = world.spawnParticle({.position = {1.0, 0.0, 0.0}, .mass = 2.0});
    const EntityID id2 = world.spawnParticle({.position = {-1.0, 0.0, 0.0}, .mass = 3.0});
    REQUIRE(id1 == 1U && id2 == 2U);
    REQUIRE(world.core.nextEntityId == 3U);
    REQUIRE(world.particles.size() == 2U);

    // Failed spawn must NOT consume nextEntityId
    REQUIRE(world.spawnParticle({.mass = -5.0}) == kInvalidEntityID);
    REQUIRE(world.core.nextEntityId == 3U);
    REQUIRE(world.particles.size() == 2U);

    // EntityID overflow guard
    PhysicsWorld maxIdWorld = world;
    maxIdWorld.core.nextEntityId = std::numeric_limits<EntityID>::max();
    REQUIRE(maxIdWorld.spawnParticle({.mass = 1.0}) == kInvalidEntityID);

    // removeParticleAt invalidates accelerationsPrimed and preserves validity
    PhysicsSystem sys;
    REQUIRE(sys.primeAccelerations(world) == PhysicsStatus::Ok);
    REQUIRE(world.isAccelerationsPrimed());
    REQUIRE(world.removeParticleAt(0U));
    REQUIRE(!world.isAccelerationsPrimed());
    REQUIRE(world.particles.size() == 1U && world.particles.entityIds[0] == 2U);
    REQUIRE(world.isValid(true));

    // EntityID >= nextEntityId invariant caught by isValid()
    PhysicsWorld badId = world;
    badId.particles.entityIds[0] = badId.core.nextEntityId;
    REQUIRE(!badId.isValid(true));

    // Multiverse fork isolation
    const PhysicsWorld parentBackup = world;
    PhysicsWorld branchA{};
    REQUIRE(world.forkReality(0U, 0x1111ULL, branchA) == EngineStatus::TimelineCollision);
    REQUIRE(world.forkReality(1U, 0x1111ULL, branchA) == EngineStatus::Ok);
    REQUIRE(world.bitEquals(parentBackup));
    REQUIRE(branchA.core.branchId == 1U);
    REQUIRE(branchA.particles.bitEquals(world.particles));
    REQUIRE(PhysicsSerializer::computeWorldHash(branchA) != PhysicsSerializer::computeWorldHash(world));
}

void testSerializerV2RoundTripAndStreamingHashMatch() {
    // 1. Empty world (0 particles)
    {
        const PhysicsWorld emptyWorld = PhysicsWorld::create(42ULL);
        std::vector<std::byte> bytes;
        REQUIRE(PhysicsSerializer::serializeToBytes(emptyWorld, bytes) == WorldSerializeStatus::Ok);
        REQUIRE(bytes.size() == PhysicsSerializer::kHeaderSize + PhysicsSerializer::kFixedPayloadSize);

        WorldSnapshotHeader hdr{};
        std::memcpy(&hdr, bytes.data(), sizeof(WorldSnapshotHeader));
        REQUIRE(hdr.payloadHash == PhysicsSerializer::computeWorldHash(emptyWorld));

        PhysicsWorld restored{};
        REQUIRE(PhysicsSerializer::deserializeFromBytes(bytes.data(), bytes.size(), restored) ==
                WorldSerializeStatus::Ok);
        REQUIRE(emptyWorld.bitEquals(restored));
    }

    // 2. Single-particle world
    {
        PhysicsWorld single = buildTestWorld(777ULL, 1U);
        PhysicsSystem sys;
        REQUIRE(sys.stepTicks(single, 10U) == PhysicsStatus::Ok);

        std::vector<std::byte> bytes;
        REQUIRE(PhysicsSerializer::serializeToBytes(single, bytes) == WorldSerializeStatus::Ok);

        PhysicsWorld restored{};
        REQUIRE(PhysicsSerializer::deserializeFromBytes(bytes.data(), bytes.size(), restored) ==
                WorldSerializeStatus::Ok);
        REQUIRE(single.bitEquals(restored));
    }

    // 3. Rich 2,000-particle world with swapRemoveAt gaps
    {
        PhysicsWorld rich = buildTestWorld(0x2000CAFEULL, 2000U);
        REQUIRE(rich.removeParticleAt(0U));
        REQUIRE(rich.removeParticleAt(555U));
        REQUIRE(rich.removeParticleAt(1234U));
        REQUIRE(rich.particles.size() == 1997U);

        std::vector<std::byte> bytes;
        REQUIRE(PhysicsSerializer::serializeToBytes(rich, bytes) == WorldSerializeStatus::Ok);
        REQUIRE(bytes.size() == PhysicsSerializer::kHeaderSize +
                                PhysicsSerializer::kFixedPayloadSize +
                                (1997U * PhysicsSerializer::kBytesPerParticle));

        WorldSnapshotHeader hdr{};
        std::memcpy(&hdr, bytes.data(), sizeof(WorldSnapshotHeader));
        REQUIRE(hdr.particleCount == 1997U);
        REQUIRE(hdr.payloadHash == PhysicsSerializer::computeWorldHash(rich));

        PhysicsWorld restored{};
        REQUIRE(PhysicsSerializer::deserializeFromBytes(bytes.data(), bytes.size(), restored) ==
                WorldSerializeStatus::Ok);
        REQUIRE(rich.bitEquals(restored));

        std::vector<std::byte> reserialized;
        REQUIRE(PhysicsSerializer::serializeToBytes(restored, reserialized) == WorldSerializeStatus::Ok);
        REQUIRE(bytes == reserialized);
    }
}

void testSerializerV2AdversarialBitFlipsAndRollback() {
    PhysicsWorld validWorld = buildTestWorld(0xBADB1750ULL, 4U);
    PhysicsSystem sys;
    REQUIRE(sys.stepTicks(validWorld, 5U) == PhysicsStatus::Ok);

    std::vector<std::byte> validBytes;
    REQUIRE(PhysicsSerializer::serializeToBytes(validWorld, validBytes) == WorldSerializeStatus::Ok);

    const PhysicsWorld sentinel = buildTestWorld(0x9999ULL, 2U);

    // Exhaustive single-byte corruption across EVERY byte of the serialized snapshot (848 bytes)
    for (std::size_t idx = 0U; idx < validBytes.size(); ++idx) {
        std::vector<std::byte> mutated = validBytes;
        mutated[idx] ^= std::byte{0x01};
        PhysicsWorld target = sentinel;
        const WorldSerializeStatus status =
            PhysicsSerializer::deserializeFromBytes(mutated.data(), mutated.size(), target);
        REQUIRE(status != WorldSerializeStatus::Ok);
        REQUIRE(target.bitEquals(sentinel));
    }

    // Explicit framing, OOM bomb, compression, and forged-invalid-payload errors
    {
        PhysicsWorld target = sentinel;
        REQUIRE(PhysicsSerializer::deserializeFromBytes(nullptr, validBytes.size(), target) ==
                WorldSerializeStatus::TruncatedData);
        REQUIRE(PhysicsSerializer::deserializeFromBytes(validBytes.data(), 10U, target) ==
                WorldSerializeStatus::TruncatedData);
        REQUIRE(PhysicsSerializer::deserializeFromBytes(validBytes.data(), validBytes.size() - 1U, target) ==
                WorldSerializeStatus::TruncatedData);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badMagic = validBytes;
        badMagic[0] = std::byte{'X'};
        PhysicsWorld target = sentinel;
        REQUIRE(PhysicsSerializer::deserializeFromBytes(badMagic.data(), badMagic.size(), target) ==
                WorldSerializeStatus::InvalidMagic);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badVer = validBytes;
        WorldSnapshotHeader hdr{};
        std::memcpy(&hdr, badVer.data(), sizeof(WorldSnapshotHeader));
        hdr.formatVersion = 99U;
        std::memcpy(badVer.data(), &hdr, sizeof(WorldSnapshotHeader));
        PhysicsWorld target = sentinel;
        REQUIRE(PhysicsSerializer::deserializeFromBytes(badVer.data(), badVer.size(), target) ==
                WorldSerializeStatus::UnsupportedVersion);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badComp = validBytes;
        WorldSnapshotHeader hdr{};
        std::memcpy(&hdr, badComp.data(), sizeof(WorldSnapshotHeader));
        hdr.compressionFlags = 1U;
        std::memcpy(badComp.data(), &hdr, sizeof(WorldSnapshotHeader));
        PhysicsWorld target = sentinel;
        REQUIRE(PhysicsSerializer::deserializeFromBytes(badComp.data(), badComp.size(), target) ==
                WorldSerializeStatus::UnsupportedCompression);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto oomBomb = validBytes;
        WorldSnapshotHeader hdr{};
        std::memcpy(&hdr, oomBomb.data(), sizeof(WorldSnapshotHeader));
        hdr.particleCount = std::numeric_limits<std::uint64_t>::max();
        std::memcpy(oomBomb.data(), &hdr, sizeof(WorldSnapshotHeader));
        PhysicsWorld target = sentinel;
        REQUIRE(PhysicsSerializer::deserializeFromBytes(oomBomb.data(), oomBomb.size(), target) ==
                WorldSerializeStatus::ParticleLimitExceeded);
        REQUIRE(PhysicsSerializer::deserializeFromBytes(validBytes.data(), validBytes.size(), target, 3ULL) ==
                WorldSerializeStatus::ParticleLimitExceeded);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        // Forged payload with VALID checksum over corrupt non-zero reserved metadata byte
        auto forged = validBytes;
        forged[PhysicsSerializer::kHeaderSize + sizeof(UniverseState) + sizeof(PhysicsConstants) + 3U] =
            std::byte{0x01};
        WorldSnapshotHeader hdr{};
        std::memcpy(&hdr, forged.data(), sizeof(WorldSnapshotHeader));
        hdr.payloadHash = StateSerializer::computeHash(
            forged.data() + PhysicsSerializer::kHeaderSize, static_cast<std::size_t>(hdr.payloadSize));
        std::memcpy(forged.data(), &hdr, sizeof(WorldSnapshotHeader));

        PhysicsWorld target = sentinel;
        REQUIRE(PhysicsSerializer::deserializeFromBytes(forged.data(), forged.size(), target) ==
                WorldSerializeStatus::InvalidWorld);
        REQUIRE(target.bitEquals(sentinel));
    }
}

void testAtomicDiskHibernateAndLiveTimeTravel() {
    const std::filesystem::path snapDir = resolveTestSnapshotDir();
    std::error_code ec;
    std::filesystem::create_directories(snapDir, ec);
    const std::filesystem::path snapPath = snapDir / "test_subtask_15_world.dmrg2";
    const std::filesystem::path tmpPath  = snapDir / "test_subtask_15_world.dmrg2.tmp";

    std::filesystem::remove(snapPath, ec);
    std::filesystem::remove(tmpPath, ec);

    // 1. Live interacting 30-particle system (Gravity + Coulomb + O(N) SpatialHashGrid LJ)
    constexpr Seed kSeed = 0x15F02CE5ULL;
    EngineConfig cfg{};
    cfg.keyframeInterval = 50U;
    cfg.maxKeyframesPerBranch = 4U; // Forces eviction while keeping Tick 0
    cfg.preserveEarliestKeyframe = true;

    PhysicsSystem systemA(cfg);
    PhysicsWorld worldA = buildTestWorld(kSeed, 30U);
    const PhysicsWorld truthAt0 = worldA;
    PhysicsWorld truthAt73{};
    PhysicsWorld truthAt185{};

    for (Tick t = 0U; t < 250U; ++t) {
        REQUIRE(systemA.stepOnce(worldA) == PhysicsStatus::Ok);
        if (worldA.core.clock.currentTick() == 73U) truthAt73 = worldA;
        if (worldA.core.clock.currentTick() == 185U) truthAt185 = worldA;
    }
    const PhysicsWorld truthAt250 = worldA;

    // 2. Keyframe Time-Travel Rewind & Fast-Forward Equivalence
    REQUIRE(systemA.keyframeCountForBranch(0U) == 4U);
    REQUIRE(systemA.keyframes().front().tick == 0U);

    REQUIRE(systemA.rewindToTick(worldA, 185U) == PhysicsStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt185));

    REQUIRE(systemA.rewindToTick(worldA, 73U) == PhysicsStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt73));

    REQUIRE(systemA.rewindToTick(worldA, 0U) == PhysicsStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt0));

    REQUIRE(systemA.fastForwardToTick(worldA, 250U) == PhysicsStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt250));

    // 3. Hibernate mid-run at tick 125 -> wipe RAM -> wake from SSD -> run to tick 250
    {
        PhysicsSystem sysHalf;
        PhysicsWorld worldHalf = buildTestWorld(kSeed, 30U);
        REQUIRE(sysHalf.stepTicks(worldHalf, 125U) == PhysicsStatus::Ok);
        REQUIRE(PhysicsSystem::hibernateToFile(worldHalf, snapPath) == WorldSerializeStatus::Ok);
        REQUIRE(std::filesystem::exists(snapPath));
        REQUIRE(!std::filesystem::exists(tmpPath));
    }

    PhysicsWorld woken{};
    REQUIRE(PhysicsSystem::wakeFromFile(snapPath, woken) == WorldSerializeStatus::Ok);
    REQUIRE(woken.core.clock.currentTick() == 125U);

    PhysicsSystem sysResume;
    REQUIRE(sysResume.stepTicks(woken, 125U) == PhysicsStatus::Ok);
    REQUIRE(woken.core.clock.currentTick() == 250U);
    REQUIRE(woken.bitEquals(truthAt250));
    REQUIRE(PhysicsSystem::computeWorldHash(woken) == PhysicsSystem::computeWorldHash(truthAt250));

    // 4. Real-time Lucifer pause & 2.0x playback matches headless run bit-for-bit
    PhysicsWorld rtWorld = buildTestWorld(kSeed, 30U);
    PhysicsSystem rtSys;
    rtWorld.core.clock.pause();
    std::uint32_t ranPaused = 99U;
    REQUIRE(rtSys.updateRealTime(rtWorld, 1.0, &ranPaused) == PhysicsStatus::Ok);
    REQUIRE(ranPaused == 0U && rtWorld.core.clock.currentTick() == 0U);

    rtWorld.core.clock.resume();
    REQUIRE(rtWorld.core.clock.setTimeScale(2.0));
    for (int f = 0; f < 125; ++f) {
        std::uint32_t ran = 0U;
        REQUIRE(rtSys.updateRealTime(rtWorld, 1.0 / 64.0, &ran) == PhysicsStatus::Ok);
        REQUIRE(ran == 2U);
    }
    REQUIRE(rtWorld.core.clock.currentTick() == 250U);
    REQUIRE(rtWorld.particles.bitEquals(truthAt250.particles));

    // 5. Corrupt disk file rejected safely without mutating target
    {
        std::fstream corruptor(snapPath, std::ios::binary | std::ios::in | std::ios::out);
        REQUIRE(corruptor.is_open());
        corruptor.seekg(120);
        char b = 0;
        corruptor.read(&b, 1);
        b ^= 0x55;
        corruptor.seekp(120);
        corruptor.write(&b, 1);
        corruptor.flush();
    }
    PhysicsWorld untouched = truthAt0;
    REQUIRE(PhysicsSystem::wakeFromFile(snapPath, untouched) == WorldSerializeStatus::ChecksumMismatch);
    REQUIRE(untouched.bitEquals(truthAt0));

    std::filesystem::remove(snapPath, ec);
    std::filesystem::remove(tmpPath, ec);
}

} // namespace

void runPhysicsWorldTests() {
    testPhysicsWorldSpawnRemoveAndFork();
    testSerializerV2RoundTripAndStreamingHashMatch();
    testSerializerV2AdversarialBitFlipsAndRollback();
    testAtomicDiskHibernateAndLiveTimeTravel();
}

} // namespace demiurge::test