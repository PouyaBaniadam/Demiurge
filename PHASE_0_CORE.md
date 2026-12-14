# Demiurge — Phase 0 Specification: Layer 0 (The Deterministic Core)

> **Parent Document:** `UNIVERSE_MASTER_BLUEPRINT.md`
>
> **Scope:** Layer 0 — Spacetime Foundation, Fixed-Timestep Clock, Deterministic PRNG, Pure State Serialization, Headless Simulation Loop, and Modular CMake/CTest Infrastructure.
>
> **Status:** **Verified & Locked** (`Subtasks 0.1–0.5` Complete — `900,228` strict checks, `0` failures under ASan/UBSan + `-DNDEBUG`)

---

## 1. Phase Objective

Construct the **100% headless, strictly deterministic, zero-dependency C++20 foundation** of the Demiurge engine. Layer 0 guarantees:

1. 3D Euclidean space representation with atomic-to-cosmic numerical stability (`1e-200` to `1e200`).
2. Fixed discrete causality stepping ($\Delta t$) with decoupled Creator controls (Freeze, Slow-Motion, Fast-Forward, Local Time Dilation).
3. Cross-platform reproducible, serializable pseudo-randomness (`xoshiro256++`) supporting non-mutating Multiverse branching.
4. Atomic, checksum-verified binary snapshots (`DMRGSNAP` v1) enabling shutdown/reboot resume bit-for-bit identically.
5. Bounded Keyframe time-travel rewind and timeline forking inside a modular CMake + CTest build.

---

## 2. Locked Directory Structure (End of Phase 0)

```text
Demiurge/
├── CMakeLists.txt
├── CMakeLists.md
├── UNIVERSE_MASTER_BLUEPRINT.md
├── PHASE_0_CORE.md
├── snapshots/
└── engine/
    ├── include/demiurge/core/
    │   ├── Types.hpp / .md              # [0.1 - LOCKED] Core type aliases & kEpsilon
    │   ├── Vec3.hpp / .md               # [0.1 - LOCKED] 24-byte 3D vector (scale-safe)
    │   ├── Clock.hpp / .md              # [0.2 - LOCKED] 48-byte fixed-timestep clock & timeScale
    │   ├── DeterministicRNG.hpp / .md   # [0.3 - LOCKED] 32-byte xoshiro256++ PRNG & fork/jump
    │   ├── UniverseState.hpp / .md      # [0.4 - LOCKED] 104-byte pure passive state container
    │   ├── StateSerializer.hpp / .md    # [0.4 - LOCKED] 128-byte DMRGSNAP v1 + FNV-1a + atomic I/O
    │   └── SimulationEngine.hpp / .md   # [0.5 - LOCKED] Headless tick driver & Keyframes
    ├── src/
    │   └── main.cpp / .md               # Headless engine executable entry point
    └── tests/
        ├── TestHarness.hpp / .md        # Always-active REQUIRE() macro & suite runner
        ├── test_main.cpp / .md          # Master test runner
        └── core/
            ├── CoreTests.hpp / .md
            ├── TestVec3.cpp / .md
            ├── TestClock.cpp / .md
            ├── TestDeterministicRNG.cpp / .md
            ├── TestStateSerializer.cpp / .md
            └── TestSimulationEngine.cpp / .md
```

---

## 3. Completed Atomic Subtasks & Verified Results

### [x] Subtask 0.1 — Fundamental Types & 3D Space (`Types.hpp`, `Vec3.hpp`) — `130,041 checks, 0 failures`

- **ABI & Math:** `sizeof(Vec3) == 24`, exact offsets (`0, 8, 16`), `std::is_trivially_copyable_v`, `constexpr` operators, scale-safe `length()`/`normalized()` across `1e-200` to `1e200`, strict `NaN`/`Infinity` detection, and 10,000 vector-triple algebraic fuzz checks.

### [x] Subtask 0.2 — Deterministic Clock & Time Control (`Clock.hpp`) — `196,660 checks, 0 failures`

- **ABI & Controls:** `sizeof(Clock) == 48` with zero padding leakage over `0xAA` memory, `-0.0`/`+0.0` canonicalization, zero-drift elapsed time over `10,000,000` ticks, `UINT64_MAX` overflow guard, Lucifer freeze/pause/local dilation, spiral-of-death immunity (`timeScale = 1e308`), cross-FPS convergence, and 20,000 randomized fuzz frames.

### [x] Subtask 0.3 — Deterministic PRNG (`DeterministicRNG.hpp`) — `560,723 checks, 0 failures`

- **Algorithm & Multiverse:** `sizeof(DeterministicRNG) == 32` (`xoshiro256++` + `SplitMix64`), cross-platform distributions (no implementation-defined `std::uniform_*_distribution`), anti-dead-state shield (`seed = 0` & `{0,0,0,0}` rejection), 1-bit avalanche (~50% Hamming distance), non-mutating `fork()` / `jump()` / `longJump()`, full `[INT64_MIN, INT64_MAX]` UBSan safety, and Chi-squared uniformity across integers, `[0, 1)` reals, and all 8 octants of the 3D unit sphere (trig-free Marsaglia sampling).

### [x] Subtask 0.4 — Pure State & Binary Serialization (`UniverseState.hpp`, `StateSerializer.hpp`) — `2,086 checks, 0 failures`

- **Persistence & Integrity:** `sizeof(UniverseState) == 104`, `sizeof(SnapshotHeader) == 24`, `kSerializedSize == 128`, FNV-1a 64-bit checksum, exhaustive **1,024-bit single-bit-flip torture test**, forged-payload semantic rejection, and crash-safe atomic SSD writes (`.tmp` + `rename`) with transactional rollback.

### [x] Subtask 0.5 — Headless Engine & Layer 0 Exit Gate (`SimulationEngine.hpp`) — `10,718 checks, 0 failures`

- **Exit Gate Proofs:**
1. **100,000-Tick Determinism Proof:** Independent runs match bit-for-bit with identical FNV-1a state hashes.
2. **SSD Hibernate/Reboot Equivalence:** 50k ticks $\to$ SSD hibernate $\to$ RAM wipe $\to$ wake $\to$ 50k ticks matches an uninterrupted 100k-tick run bit-for-bit.
3. **Bounded Keyframe Time Travel:** Rewinds across evicted mid-history ticks and Genesis (`Tick 0`) and fast-forwards back bit-for-bit.
4. **Multiverse Fork Isolation:** Parallel branches diverge independently while the Prime timeline remains bit-identical to an un-forked control.

---

## 4. Build & Verification Gate

All Layer 0 suites compile with zero warnings under `-Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror -fsanitize=address,undefined` with `-DNDEBUG` defined and execute via CMake/CTest:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure --verbose
```
