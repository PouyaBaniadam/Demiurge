#include "core/CoreTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/core/StateSerializer.hpp"
#include "demiurge/core/UniverseState.hpp"
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <system_error>
#include <type_traits>
#include <vector>

namespace demiurge::test {

// --- Compile-Time Contracts: Subtask 0.4 (UniverseState & StateSerializer) ---
static_assert(sizeof(UniverseState) == 104, "UniverseState must remain exactly 104 bytes with zero padding.");
static_assert(alignof(UniverseState) == alignof(std::uint64_t), "UniverseState alignment mismatch.");
static_assert(std::is_trivially_copyable_v<UniverseState>, "UniverseState must be trivially copyable.");
static_assert(std::is_standard_layout_v<UniverseState>, "UniverseState must have standard memory layout.");
static_assert(offsetof(UniverseState, initialSeed) == 0, "UniverseState::initialSeed offset mismatch.");
static_assert(offsetof(UniverseState, branchId) == 8, "UniverseState::branchId offset mismatch.");
static_assert(offsetof(UniverseState, clock) == 16, "UniverseState::clock offset mismatch.");
static_assert(offsetof(UniverseState, rng) == 64, "UniverseState::rng offset mismatch.");
static_assert(offsetof(UniverseState, nextEntityId) == 96, "UniverseState::nextEntityId offset mismatch.");

static_assert(sizeof(SnapshotHeader) == 24, "SnapshotHeader must remain exactly 24 bytes with zero padding.");
static_assert(alignof(SnapshotHeader) == alignof(std::uint64_t), "SnapshotHeader alignment mismatch.");
static_assert(std::is_trivially_copyable_v<SnapshotHeader>, "SnapshotHeader must be trivially copyable.");
static_assert(std::is_standard_layout_v<SnapshotHeader>, "SnapshotHeader must have standard memory layout.");
static_assert(StateSerializer::kSerializedSize == 128, "Serialized snapshot size must be 128 bytes.");

namespace {

void testUniverseStateValidityAndHashSensitivity() {
    const UniverseState defaultState{};
    REQUIRE(defaultState.isValid());

    UniverseState s1 = UniverseState::create(0x123456789ABCDEF0ULL, 1.0 / 64.0, 7ULL);
    UniverseState s2 = UniverseState::create(0x123456789ABCDEF0ULL, 1.0 / 64.0, 7ULL);
    REQUIRE(s1.isValid());
    REQUIRE(s1.bitEquals(s2));
    REQUIRE(StateSerializer::computeStateHash(s1) == StateSerializer::computeStateHash(s2));

    const std::uint64_t baseHash = StateSerializer::computeStateHash(s1);
    REQUIRE(s1.clock.stepTick());
    REQUIRE(!s1.bitEquals(s2));
    REQUIRE(StateSerializer::computeStateHash(s1) != baseHash);

    UniverseState badId = s2;
    badId.nextEntityId = 0U;
    REQUIRE(!badId.isValid());
    std::vector<std::byte> buf;
    REQUIRE(StateSerializer::serializeToBytes(badId, buf) == SerializeStatus::InvalidState);

    UniverseState badRng = s2;
    std::memset(static_cast<void*>(&badRng.rng), 0, sizeof(DeterministicRNG));
    REQUIRE(!badRng.isValid());
    REQUIRE(StateSerializer::serializeToBytes(badRng, buf) == SerializeStatus::InvalidState);
}

void testSerializerEverySingleBitFlipTorture() {
    UniverseState original = UniverseState::create(0xCAFEBABE13370001ULL, 1.0 / 64.0, 42ULL);
    REQUIRE(original.clock.advanceTicks(98765ULL) == 98765ULL);
    REQUIRE(original.clock.setTimeScale(3.25));
    (void)original.clock.accumulateRealTime(0.01);
    for (int i = 0; i < 250; ++i) (void)original.rng.nextU64();
    original.nextEntityId = 555ULL;

    std::vector<std::byte> bytes;
    REQUIRE(StateSerializer::serializeToBytes(original, bytes) == SerializeStatus::Ok);
    REQUIRE(bytes.size() == StateSerializer::kSerializedSize);

    UniverseState restored{};
    REQUIRE(StateSerializer::deserializeFromBytes(bytes.data(), bytes.size(), restored) == SerializeStatus::Ok);
    REQUIRE(original.bitEquals(restored));
    REQUIRE(StateSerializer::computeStateHash(original) == StateSerializer::computeStateHash(restored));

    const UniverseState sentinelSnapshot = UniverseState::create(0x9999ULL, 0.05, 99ULL);
    for (std::size_t byteIdx = 0U; byteIdx < bytes.size(); ++byteIdx) {
        for (unsigned int bit = 0U; bit < 8U; ++bit) {
            std::vector<std::byte> corrupted = bytes;
            corrupted[byteIdx] ^= static_cast<std::byte>(1U << bit);

            UniverseState target = sentinelSnapshot;
            const SerializeStatus status =
                StateSerializer::deserializeFromBytes(corrupted.data(), corrupted.size(), target);
            REQUIRE(status != SerializeStatus::Ok);
            REQUIRE(target.bitEquals(sentinelSnapshot));
        }
    }
}

void testSerializerAdversarialFramingAndForgedPayload() {
    UniverseState valid = UniverseState::create(777ULL);
    std::vector<std::byte> bytes;
    REQUIRE(StateSerializer::serializeToBytes(valid, bytes) == SerializeStatus::Ok);

    UniverseState out = UniverseState::create(111ULL);
    const UniverseState untouched = out;

    REQUIRE(StateSerializer::deserializeFromBytes(nullptr, bytes.size(), out) == SerializeStatus::TruncatedData);
    REQUIRE(StateSerializer::deserializeFromBytes(bytes.data(), 0U, out) == SerializeStatus::TruncatedData);
    REQUIRE(StateSerializer::deserializeFromBytes(bytes.data(), bytes.size() - 1U, out) == SerializeStatus::TruncatedData);

    std::vector<std::byte> oversized = bytes;
    oversized.push_back(std::byte{0x00});
    REQUIRE(StateSerializer::deserializeFromBytes(oversized.data(), oversized.size(), out) == SerializeStatus::TruncatedData);

    {
        auto badMagic = bytes;
        badMagic[0] = std::byte{'X'};
        REQUIRE(StateSerializer::deserializeFromBytes(badMagic.data(), badMagic.size(), out) == SerializeStatus::InvalidMagic);
    }
    {
        auto badVer = bytes;
        SnapshotHeader hdr{};
        std::memcpy(&hdr, badVer.data(), sizeof(SnapshotHeader));
        hdr.formatVersion = 999U;
        std::memcpy(badVer.data(), &hdr, sizeof(SnapshotHeader));
        REQUIRE(StateSerializer::deserializeFromBytes(badVer.data(), badVer.size(), out) == SerializeStatus::UnsupportedVersion);
    }
    {
        auto badSize = bytes;
        SnapshotHeader hdr{};
        std::memcpy(&hdr, badSize.data(), sizeof(SnapshotHeader));
        hdr.payloadSize = 999U;
        std::memcpy(badSize.data(), &hdr, sizeof(SnapshotHeader));
        REQUIRE(StateSerializer::deserializeFromBytes(badSize.data(), badSize.size(), out) == SerializeStatus::PayloadSizeMismatch);
    }
    {
        UniverseState forged = valid;
        forged.nextEntityId = 0U;
        SnapshotHeader hdr{};
        hdr.payloadHash = StateSerializer::computeStateHash(forged);
        std::vector<std::byte> forgedBuf(StateSerializer::kSerializedSize);
        std::memcpy(forgedBuf.data(), &hdr, sizeof(SnapshotHeader));
        std::memcpy(forgedBuf.data() + sizeof(SnapshotHeader), &forged, sizeof(UniverseState));
        REQUIRE(StateSerializer::deserializeFromBytes(forgedBuf.data(), forgedBuf.size(), out) == SerializeStatus::InvalidState);
    }

    REQUIRE(out.bitEquals(untouched));
}

void testSerializerDiskPersistenceAndCorruption() {
    const std::filesystem::path snapDir = resolveTestSnapshotDir();
    std::error_code ec;
    std::filesystem::create_directories(snapDir, ec);
    const std::filesystem::path filePath = snapDir / "test_subtask_04.dmrg";

    UniverseState original = UniverseState::create(0xABCD0123456789EFULL, 1.0 / 60.0, 3ULL);
    REQUIRE(original.clock.advanceTicks(123456ULL) == 123456ULL);
    for (int i = 0; i < 100; ++i) (void)original.rng.nextU64();
    original.nextEntityId = 4096ULL;

    REQUIRE(StateSerializer::saveToFile(original, filePath) == SerializeStatus::Ok);
    REQUIRE(std::filesystem::exists(filePath));
    REQUIRE(std::filesystem::file_size(filePath) == StateSerializer::kSerializedSize);

    UniverseState loaded = UniverseState::create(1ULL, 0.1, 999ULL);
    REQUIRE(StateSerializer::loadFromFile(filePath, loaded) == SerializeStatus::Ok);
    REQUIRE(original.bitEquals(loaded));

    {
        std::fstream corruptor(filePath, std::ios::binary | std::ios::in | std::ios::out);
        REQUIRE(corruptor.is_open());
        corruptor.seekg(static_cast<std::streamoff>(sizeof(SnapshotHeader) + 10U));
        char byteVal = 0;
        corruptor.read(&byteVal, 1);
        byteVal ^= static_cast<char>(0x01);
        corruptor.seekp(static_cast<std::streamoff>(sizeof(SnapshotHeader) + 10U));
        corruptor.write(&byteVal, 1);
        corruptor.flush();
    }

    UniverseState targetAfterCorrupt = loaded;
    REQUIRE(StateSerializer::loadFromFile(filePath, targetAfterCorrupt) == SerializeStatus::ChecksumMismatch);
    REQUIRE(targetAfterCorrupt.bitEquals(loaded));
    REQUIRE(StateSerializer::loadFromFile(snapDir / "does_not_exist_999.dmrg", targetAfterCorrupt) == SerializeStatus::IoError);

    std::filesystem::remove(filePath, ec);
}

} // namespace

void runStateSerializerTests() {
    testUniverseStateValidityAndHashSensitivity();
    testSerializerEverySingleBitFlipTorture();
    testSerializerAdversarialFramingAndForgedPayload();
    testSerializerDiskPersistenceAndCorruption();
}

} // namespace demiurge::test