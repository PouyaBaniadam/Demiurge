# TestChemistryWorld (`TestChemistryWorld.cpp`)

## Overview
Strict verification suite for **Subtask 2.5 (`ChemistryWorld.hpp`, `ChemistrySerializer.hpp`, `ChemistrySystem.hpp`)**.

## Verified Invariants
- **Binary ABI Contracts (`static_assert`):** Guarantees `sizeof(ChemistryTelemetry) == 72`, `sizeof(ChemistrySnapshotHeader) == 64`, `sizeof(ThermalFieldWireMeta) == 80`, and `kFixedChemPayloadSize == 17360` with zero implicit padding.
- **World Lifecycle & Multiverse Forking:** Verifies `spawnAtom()`, automatic bond cleanup on `removeAtomAt()`, monotonic `addEnergySource()` with overflow guard, and non-mutating `forkReality()`.
- **`DMGCHEM` v3 Round-Trip & Adversarial Tampering:** Tests empty and live reactive worlds, verifies streaming `computeWorldHash()` matches serialized checksums, corrupts header/physics/metadata/bonds/grid/source bytes with full rollback verification, and rejects OOM bombs (`maxParticles`, `maxBonds`, `maxThermalNodes`, `maxEnergySources`) and forged reserved padding.
- **Live Reactive Time Travel, SSD Hibernation & Lucifer Real-Time:** Proves bounded Keyframe rewind (including evicted ticks replayed from Tick `0`), fast-forward convergence, mid-reaction SSD hibernate/RAM-wipe/wake bit-for-bit identity, and `pause()` + `2.0x` real-time equivalence.
