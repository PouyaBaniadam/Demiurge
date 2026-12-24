# TestBiologyWorld (`TestBiologyWorld.cpp`)

## Overview
Strict verification suite for **Subtask 3.5 (`BiologyWorld.hpp`, `BiologySerializer.hpp`, `BiologySystem.hpp`)**.

## Verified Invariants
- **Binary ABI Contracts (`static_assert`):** Guarantees `sizeof(EvolutionTelemetry) == 288`, `sizeof(BiologySnapshotHeader) == 64`, `sizeof(NutrientFieldWireMeta) == 72`, `sizeof(CellGenomeWireHeader) == 24`, and `kFixedBioPayloadSize == 560`.
- **World Lifecycle & Multiverse Forking:** Verifies `spawnFounderCell()`, invalid-spawn ID rollback, and non-mutating `forkReality()` with `TimelineCollision` rejection.
- **`DMGBIO` v4 Round-Trip & Adversarial Tampering:** Tests empty and live evolving diploid/haploid worlds, streaming `computeWorldHash()` equivalence, single-byte corruption across all sections with rollback verification, OOM limit bombs (`maxCells`, `maxNutrientNodes`, `maxCellPayloadBytes`), and forged-checksum reserved padding.
- **Live Evolution Time Travel, SSD Hibernation & Lucifer Real-Time:** Verifies bounded Keyframe rewind (including evicted ticks replayed from Tick `0`), fast-forward convergence, mid-evolution SSD hibernate/wake bit-for-bit identity, and `pause()` + `2.0x` real-time parity.
