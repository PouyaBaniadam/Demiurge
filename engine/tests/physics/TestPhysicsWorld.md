# TestPhysicsWorld (`TestPhysicsWorld.cpp`)

## Overview
Strict verification suite for **Subtask 1.5 (`PhysicsWorld.hpp`, `PhysicsSerializer.hpp`, `PhysicsSystem.hpp`)** executing `4,382` checks.

## Verified Invariants
- **Binary ABI Contracts (`static_assert`):** Guarantees `sizeof(WorldSnapshotHeader) == 40`, `kFixedPayloadSize == 200`, and `kBytesPerParticle == 152`.
- **World Spawning & Multiverse Forking:** Verifies atomic `EntityID` allocation, `UINT64_MAX` overflow guard, priming invalidation on removal, and non-mutating `forkReality()`.
- **DMGWRLD v2 Round-Trip & Adversarial Tampering:** Tests empty, 1-particle, and 2,000-particle worlds (with `swapRemoveAt` gaps), verifies streaming `computeWorldHash()` matches serialized checksums, flips every byte across an 848-byte snapshot with transactional rollback, and rejects OOM particle bombs and forged reserved metadata.
- **Live Particle Time Travel & SSD Hibernation:** Proves bounded Keyframe rewind (including evicted ticks replayed from Tick 0), fast-forward convergence, mid-run SSD hibernate/wake bit-for-bit identity, and Lucifer real-time (`pause` + `2.0x`) equivalence on an interacting 30-particle universe.
