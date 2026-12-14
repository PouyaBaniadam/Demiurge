# TestSimulationEngine (`TestSimulationEngine.cpp`)

## Overview
Strict integration suite for **Subtask 0.5 (`SimulationEngine.hpp`)** executing `10,718` checks across all Layer 0 components.

## Verified Invariants
- 100,000-tick determinism and 50k -> SSD hibernate -> RAM wipe -> wake -> 50k bit-for-bit convergence.
- Bounded per-branch Keyframe retention with earliest-anchor preservation, arbitrary-tick rewind, Genesis rewind, fast-forward convergence, and future-keyframe pruning.
- Multiverse fork isolation (`Prime` bit-identical to un-forked control, independent branch rewinding, `TimelineCollision` rejection).
- Real-time Lucifer controls (`pause`, `2.0x` scale, 1-hour lag spike clamping) driving `Vec3` inertial motion, plus adversarial error rollback and `UINT64_MAX` overflow checks.
