#include "biology/BiologyTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/biology/BiologySerializer.hpp"
#include "demiurge/biology/BiologySystem.hpp"
#include "demiurge/biology/BiologyWorld.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <system_error>
#include <type_traits>
#include <vector>

namespace demiurge::test {

// --- Compile-Time ABI Contracts: Subtask 3.5 (DMGBIO v4 Format) ---
static_assert(sizeof(EvolutionTelemetry) == 288,
              "EvolutionTelemetry must remain exactly 288 bytes with zero implicit padding.");
static_assert(alignof(EvolutionTelemetry) == alignof(std::uint64_t), "EvolutionTelemetry alignment mismatch.");
static_assert(std::is_trivially_copyable_v<EvolutionTelemetry>, "EvolutionTelemetry must be trivially copyable.");
static_assert(std::is_standard_layout_v<EvolutionTelemetry>, "EvolutionTelemetry must have standard layout.");

static_assert(sizeof(BiologySnapshotHeader) == 64,
              "BiologySnapshotHeader must remain exactly 64 bytes with zero implicit padding.");
static_assert(alignof(BiologySnapshotHeader) == alignof(std::uint64_t), "Header alignment mismatch.");
static_assert(std::is_trivially_copyable_v<BiologySnapshotHeader>, "Header must be trivially copyable.");
static_assert(std::is_standard_layout_v<BiologySnapshotHeader>, "Header must have standard layout.");

static_assert(sizeof(NutrientFieldWireMeta) == 72,
              "NutrientFieldWireMeta must remain exactly 72 bytes with zero implicit padding.");
static_assert(alignof(NutrientFieldWireMeta) == alignof(std::uint64_t), "NutrientMeta alignment mismatch.");
static_assert(std::is_trivially_copyable_v<NutrientFieldWireMeta>, "NutrientMeta must be trivially copyable.");
static_assert(std::is_standard_layout_v<NutrientFieldWireMeta>, "NutrientMeta must have standard layout.");

static_assert(sizeof(CellGenomeWireHeader) == 24,
              "CellGenomeWireHeader must remain exactly 24 bytes with zero implicit padding.");
static_assert(std::is_trivially_copyable_v<CellGenomeWireHeader>, "CellGenomeWireHeader must be trivially copyable.");
static_assert(std::is_standard_layout_v<CellGenomeWireHeader>, "CellGenomeWireHeader must have standard layout.");

static_assert(BiologySerializer::kFixedBioPayloadSize == 560U,
              "DMGBIO v4 fixed Layer 3 payload size mismatch.");

namespace {

BiologyWorld buildLivingTestWorld(Seed seed, std::size_t founderCount, std::size_t gridDim = 4U) {
    PhysicsConstants pc{};
    pc.setGravityEnabled(false);
    pc.setElectromagnetismEnabled(false);
    pc.setLennardJonesEnabled(true);
    pc.setSpeedLimitEnabled(true);
    pc.ljEpsilon = 0.5;

    ChemistryConstants cc{};
    cc.thermalDiffusivity = 0.25;
    cc.thermalCouplingRate = 0.5;
    cc.thermalHeatCapacity = 8.0;
    cc.wallStiffness = 80.0;

    BiologyConstants bc{};
    bc.baseReplicationErrorRate = 0.02;
    bc.proofreadingRetentionFactor = 0.2;
    bc.mismatchRepairRetentionFactor = 0.5;
    bc.divisionEnergyThreshold = 9.0;
    bc.nutrientDiffusivity = 0.2;
    bc.nutrientInfluxRate = 0.2;
    bc.maxCells = 32U;

    BiologyWorld w = BiologyWorld::create(
        seed, pc, cc, SpeciesTable::createPrebioticDefaults(), bc, 0.01, 0U);
    w.chemistry.boundary.minBounds = {-3.0, -3.0, -3.0};
    w.chemistry.boundary.maxBounds = {+3.0, +3.0, +3.0};
    w.chemistry.boundary.wallStiffness = 80.0;
    w.chemistry.boundary.setEnabled(true);

    const Real cellSize = 8.0 / static_cast<Real>(gridDim - 1U);
    REQUIRE(w.chemistry.thermalField.initialize(
        gridDim, gridDim, gridDim, cellSize, Vec3{-4.0, -4.0, -4.0}, 0.8, 8.0));
    REQUIRE(w.chemistry.addEnergySource(EnergySource::makePointEmitter(1U, {0.0, 0.0, 0.0}, 2.0, 2.0)) == 1U);
    REQUIRE(w.nutrientField.initialize(
        gridDim, gridDim, gridDim, cellSize, Vec3{-4.0, -4.0, -4.0}, 10.0, 40.0));

    // Add 4 well-separated prebiotic atoms
    REQUIRE(w.chemistry.spawnAtom({.position = {-1.2, 0.0, 0.0}, .velocity = {0.4, 0.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon}) != kInvalidEntityID);
    REQUIRE(w.chemistry.spawnAtom({.position = {+1.2, 0.0, 0.0}, .velocity = {-0.4, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}) != kInvalidEntityID);
    REQUIRE(w.chemistry.spawnAtom({.position = {0.0, -1.2, 0.0}, .velocity = {0.0, 0.4, 0.0}, .mass = 4.0, .speciesId = StandardSpecies::kOxygen}) != kInvalidEntityID);
    REQUIRE(w.chemistry.spawnAtom({.position = {0.0, +1.2, 0.0}, .velocity = {0.0, -0.4, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}) != kInvalidEntityID);

    for (std::size_t i = 0U; i < founderCount; ++i) {
        const Vec3 pos{
            w.chemistry.physics.core.rng.nextReal(-1.5, 1.5),
            w.chemistry.physics.core.rng.nextReal(-1.5, 1.5),
            w.chemistry.physics.core.rng.nextReal(-1.5, 1.5)
        };
        const std::uint8_t ploidy = (i % 2U == 0U) ? 2U : 1U;
        REQUIRE(w.spawnFounderCell(pos, 7.5, ploidy, true) != 0U);
    }

    return w;
}

void testBiologyWorldLifecycleAndForking() {
    BiologyWorld w = BiologyWorld::create(0x35353535ULL);
    REQUIRE(w.isValid(true));

    const EntityID c1 = w.spawnFounderCell({0.0, 0.0, 0.0}, 6.0, 2U, true);
    const EntityID c2 = w.spawnFounderCell({1.0, 0.0, 0.0}, 6.0, 1U, false);
    REQUIRE(c1 == 1U && c2 == 2U);
    REQUIRE(w.cells.size() == 2U);
    REQUIRE(w.nextCellId == 3U && w.nextLineageId == 3U);

    // Invalid spawn rejected without consuming IDs
    REQUIRE(w.spawnFounderCell({0.0, 0.0, 0.0}, -1.0) == 0U);
    REQUIRE(w.nextCellId == 3U && w.cells.size() == 2U);

    // Multiverse fork isolation & collision rejection
    const BiologyWorld parentCopy = w;
    BiologyWorld branch{};
    REQUIRE(w.forkReality(0U, 0xAAAAULL, branch) == EngineStatus::TimelineCollision);
    REQUIRE(w.forkReality(5U, 0xAAAAULL, branch) == EngineStatus::Ok);
    REQUIRE(w.bitEquals(parentCopy));
    REQUIRE(branch.chemistry.physics.core.branchId == 5U);
    REQUIRE(BiologySerializer::computeWorldHash(branch) != BiologySerializer::computeWorldHash(w));
}

void testSerializerV4RoundTripStreamingHashAndAdversarialCorruption() {
    // 1. Empty world (0 atoms, 0 cells, disabled fields)
    {
        const BiologyWorld empty = BiologyWorld::create(42ULL);
        std::vector<std::byte> bytes;
        REQUIRE(BiologySerializer::serializeToBytes(empty, bytes) == BioSerializeStatus::Ok);

        BiologySnapshotHeader hdr{};
        std::memcpy(&hdr, bytes.data(), sizeof(hdr));
        REQUIRE(hdr.cellCount == 0U && hdr.nutrientNodeCount == 0U && hdr.cellPayloadSize == 0U);
        REQUIRE(hdr.payloadHash == BiologySerializer::computeWorldHash(empty));

        BiologyWorld restored{};
        REQUIRE(BiologySerializer::deserializeFromBytes(bytes.data(), bytes.size(), restored) ==
                BioSerializeStatus::Ok);
        REQUIRE(empty.bitEquals(restored));
    }

    // 2. Rich evolving world (diploid + haploid cells + active chemistry + fields)
    BiologyWorld rich = buildLivingTestWorld(0x35B10001ULL, 6U, 4U);
    BiologySystem sys{};
    REQUIRE(sys.stepTicks(rich, 120U) == BiologyStatus::Ok);
    REQUIRE(rich.isValid(true));

    std::vector<std::byte> richBytes;
    REQUIRE(BiologySerializer::serializeToBytes(rich, richBytes) == BioSerializeStatus::Ok);

    BiologySnapshotHeader richHdr{};
    std::memcpy(&richHdr, richBytes.data(), sizeof(richHdr));
    REQUIRE(richHdr.payloadHash == BiologySerializer::computeWorldHash(rich));

    BiologyWorld restoredRich{};
    REQUIRE(BiologySerializer::deserializeFromBytes(richBytes.data(), richBytes.size(), restoredRich) ==
            BioSerializeStatus::Ok);
    REQUIRE(rich.bitEquals(restoredRich));

    std::vector<std::byte> reserialized;
    REQUIRE(BiologySerializer::serializeToBytes(restoredRich, reserialized) == BioSerializeStatus::Ok);
    REQUIRE(richBytes == reserialized);

    // 3. Adversarial single-byte flips across header, chemistry, Layer 3 metadata, nutrients, and cell genomes
    BiologyWorld compact = buildLivingTestWorld(0x35BADB17ULL, 2U, 2U);
    std::vector<std::byte> validBytes;
    REQUIRE(BiologySerializer::serializeToBytes(compact, validBytes) == BioSerializeStatus::Ok);

    const BiologyWorld sentinel = BiologyWorld::create(0x9999ULL);
    BiologySnapshotHeader cHdr{};
    std::memcpy(&cHdr, validBytes.data(), sizeof(cHdr));

    // Sample every byte of header, bio fixed section, nutrients, and strided embedded chemistry + cells
    const std::size_t bioMetaStart = BiologySerializer::kHeaderSize + static_cast<std::size_t>(cHdr.chemistryBlobSize);
    const std::size_t bioMetaEnd = bioMetaStart + BiologySerializer::kFixedBioPayloadSize +
                                   static_cast<std::size_t>(cHdr.nutrientNodeCount) * sizeof(Real);

    for (std::size_t idx = 0U; idx < validBytes.size(); ++idx) {
        const bool mustCheck = (idx < BiologySerializer::kHeaderSize) ||
                               (idx >= bioMetaStart && idx < bioMetaEnd) ||
                               ((idx % 256U) == 0U) ||
                               (idx + 32U >= validBytes.size());
        if (!mustCheck) continue;

        std::vector<std::byte> mutated = validBytes;
        mutated[idx] ^= std::byte{0x01};
        BiologyWorld target = sentinel;
        const BioSerializeStatus st =
            BiologySerializer::deserializeFromBytes(mutated.data(), mutated.size(), target);
        REQUIRE(st != BioSerializeStatus::Ok);
        REQUIRE(target.bitEquals(sentinel));
    }

    // 4. Framing, OOM limit bombs, compression flags, and forged-checksum reserved padding
    {
        BiologyWorld target = sentinel;
        REQUIRE(BiologySerializer::deserializeFromBytes(nullptr, validBytes.size(), target) ==
                BioSerializeStatus::TruncatedData);
        REQUIRE(BiologySerializer::deserializeFromBytes(validBytes.data(), 12U, target) ==
                BioSerializeStatus::TruncatedData);
        REQUIRE(BiologySerializer::deserializeFromBytes(validBytes.data(), validBytes.size() - 1U, target) ==
                BioSerializeStatus::TruncatedData);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badMagic = validBytes;
        badMagic[0] = std::byte{'X'};
        BiologyWorld target = sentinel;
        REQUIRE(BiologySerializer::deserializeFromBytes(badMagic.data(), badMagic.size(), target) ==
                BioSerializeStatus::InvalidMagic);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badVer = validBytes;
        BiologySnapshotHeader h{};
        std::memcpy(&h, badVer.data(), sizeof(h));
        h.formatVersion = 99U;
        std::memcpy(badVer.data(), &h, sizeof(h));
        BiologyWorld target = sentinel;
        REQUIRE(BiologySerializer::deserializeFromBytes(badVer.data(), badVer.size(), target) ==
                BioSerializeStatus::UnsupportedVersion);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        auto badComp = validBytes;
        BiologySnapshotHeader h{};
        std::memcpy(&h, badComp.data(), sizeof(h));
        h.compressionFlags = 1U;
        std::memcpy(badComp.data(), &h, sizeof(h));
        BiologyWorld target = sentinel;
        REQUIRE(BiologySerializer::deserializeFromBytes(badComp.data(), badComp.size(), target) ==
                BioSerializeStatus::UnsupportedCompression);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        BiologyWorld target = sentinel;
        REQUIRE(BiologySerializer::deserializeFromBytes(
                    validBytes.data(), validBytes.size(), target, {.maxCells = 1U}) ==
                BioSerializeStatus::CellLimitExceeded);
        REQUIRE(BiologySerializer::deserializeFromBytes(
                    validBytes.data(), validBytes.size(), target, {.maxNutrientNodes = 2U}) ==
                BioSerializeStatus::NutrientNodeLimitExceeded);
        REQUIRE(BiologySerializer::deserializeFromBytes(
                    validBytes.data(), validBytes.size(), target, {.maxCellPayloadBytes = 10U}) ==
                BioSerializeStatus::CellPayloadLimitExceeded);
        REQUIRE(target.bitEquals(sentinel));
    }
    {
        // Forged payload with VALID FNV-1a checksum over non-zero reserved padding in bioFlags
        auto forged = validBytes;
        const std::size_t padOffset =
            BiologySerializer::kHeaderSize +
            static_cast<std::size_t>(cHdr.chemistryBlobSize) +
            BiologySerializer::kFixedBioPayloadSize - 1U;
        forged[padOffset] = std::byte{0x01};
        BiologySnapshotHeader h{};
        std::memcpy(&h, forged.data(), sizeof(h));
        h.payloadHash = StateSerializer::computeHash(
            forged.data() + BiologySerializer::kHeaderSize, static_cast<std::size_t>(h.payloadSize));
        std::memcpy(forged.data(), &h, sizeof(h));

        BiologyWorld target = sentinel;
        REQUIRE(BiologySerializer::deserializeFromBytes(forged.data(), forged.size(), target) ==
                BioSerializeStatus::InvalidWorld);
        REQUIRE(target.bitEquals(sentinel));
    }
}

void testLiveEvolutionTimeTravelHibernateAndLuciferParity() {
    const std::filesystem::path snapDir = resolveTestSnapshotDir();
    std::error_code ec;
    std::filesystem::create_directories(snapDir, ec);
    const std::filesystem::path snapPath = snapDir / "test_subtask_35_bio.dmrg4";
    const std::filesystem::path tmpPath  = snapDir / "test_subtask_35_bio.dmrg4.tmp";
    std::filesystem::remove(snapPath, ec);
    std::filesystem::remove(tmpPath, ec);

    constexpr Seed kSeed = 0x35E70107ULL;
    EngineConfig kfCfg{};
    kfCfg.keyframeInterval = 50U;
    kfCfg.maxKeyframesPerBranch = 4U; // Forces eviction while keeping Tick 0
    kfCfg.preserveEarliestKeyframe = true;

    BiologySystem sysA(kfCfg);
    BiologyWorld worldA = buildLivingTestWorld(kSeed, 6U, 4U);
    sysA.reserveWorkspaces(4U, 64U, 64U);

    const BiologyWorld truthAt0 = worldA;
    BiologyWorld truthAt77{};
    BiologyWorld truthAt183{};

    for (Tick t = 0U; t < 250U; ++t) {
        REQUIRE(sysA.stepOnce(worldA) == BiologyStatus::Ok);
        if (worldA.chemistry.physics.core.clock.currentTick() == 77U) truthAt77 = worldA;
        if (worldA.chemistry.physics.core.clock.currentTick() == 183U) truthAt183 = worldA;
    }
    const BiologyWorld truthAt250 = worldA;
    const std::uint64_t hashAt250 = BiologySystem::computeWorldHash(truthAt250);

    // 1. Bounded Keyframe Rewind across evicted & active ticks + Genesis + Fast-Forward
    REQUIRE(sysA.keyframeCountForBranch(0U) == 4U);
    REQUIRE(sysA.keyframes().front().tick == 0U);
    REQUIRE(sysA.rewindToTick(worldA, 183U) == BiologyStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt183));
    REQUIRE(sysA.rewindToTick(worldA, 77U) == BiologyStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt77));
    REQUIRE(sysA.rewindToTick(worldA, 0U) == BiologyStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt0));
    REQUIRE(sysA.fastForwardToTick(worldA, 250U) == BiologyStatus::Ok);
    REQUIRE(worldA.bitEquals(truthAt250));
    REQUIRE(BiologySystem::computeWorldHash(worldA) == hashAt250);

    // 2. Mid-evolution SSD Hibernate at Tick 125 -> destroy RAM -> Wake -> finish bit-for-bit
    {
        BiologySystem sysHalf{};
        BiologyWorld wHalf = buildLivingTestWorld(kSeed, 6U, 4U);
        REQUIRE(sysHalf.stepTicks(wHalf, 125U) == BiologyStatus::Ok);
        REQUIRE(BiologySystem::hibernateToFile(wHalf, snapPath) == BioSerializeStatus::Ok);
        REQUIRE(std::filesystem::exists(snapPath));
        REQUIRE(!std::filesystem::exists(tmpPath));
    }

    BiologyWorld woken{};
    REQUIRE(BiologySystem::wakeFromFile(snapPath, woken) == BioSerializeStatus::Ok);
    REQUIRE(woken.chemistry.physics.core.clock.currentTick() == 125U);
    BiologySystem sysResume{};
    REQUIRE(sysResume.stepTicks(woken, 125U) == BiologyStatus::Ok);
    REQUIRE(woken.bitEquals(truthAt250));
    REQUIRE(BiologySystem::computeWorldHash(woken) == hashAt250);

    // 3. Lucifer Real-Time Loop (pause + 2.0x speed) matches headless run bit-for-bit
    BiologyWorld rtWorld = buildLivingTestWorld(kSeed, 6U, 4U);
    BiologySystem rtSys{};
    rtWorld.chemistry.physics.core.clock.pause();
    std::uint32_t pausedRan = 99U;
    REQUIRE(rtSys.updateRealTime(rtWorld, 1.0, &pausedRan) == BiologyStatus::Ok);
    REQUIRE(pausedRan == 0U && rtWorld.chemistry.physics.core.clock.currentTick() == 0U);

    rtWorld.chemistry.physics.core.clock.resume();
    REQUIRE(rtWorld.chemistry.physics.core.clock.setTimeScale(2.0));
    for (int f = 0; f < 125; ++f) {
        std::uint32_t ran = 0U;
        REQUIRE(rtSys.updateRealTime(rtWorld, 0.01, &ran) == BiologyStatus::Ok);
        REQUIRE(ran == 2U);
    }
    REQUIRE(rtWorld.chemistry.physics.core.clock.currentTick() == 250U);
    REQUIRE(rtWorld.cells.size() == truthAt250.cells.size());
    REQUIRE(rtWorld.nutrientField.bitEquals(truthAt250.nutrientField));
    REQUIRE(rtWorld.telemetry.bitEquals(truthAt250.telemetry));

    // 4. Corrupted disk snapshot rejected safely without mutating target
    {
        std::fstream corruptor(snapPath, std::ios::binary | std::ios::in | std::ios::out);
        REQUIRE(corruptor.is_open());
        corruptor.seekg(300);
        char b = 0;
        corruptor.read(&b, 1);
        b ^= 0x44;
        corruptor.seekp(300);
        corruptor.write(&b, 1);
        corruptor.flush();
    }
    BiologyWorld untouched = truthAt0;
    REQUIRE(BiologySystem::wakeFromFile(snapPath, untouched) == BioSerializeStatus::ChecksumMismatch);
    REQUIRE(untouched.bitEquals(truthAt0));

    std::filesystem::remove(snapPath, ec);
    std::filesystem::remove(tmpPath, ec);
}

} // namespace

void runBiologyWorldTests() {
    testBiologyWorldLifecycleAndForking();
    testSerializerV4RoundTripStreamingHashAndAdversarialCorruption();
    testLiveEvolutionTimeTravelHibernateAndLuciferParity();
}

} // namespace demiurge::test
