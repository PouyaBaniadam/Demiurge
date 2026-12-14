# Demiurge — Phase 1 Specification: Layer 1 (Particles, Forces, Fields & Spatial Optimization)

> **Parent Document:** `UNIVERSE_MASTER_BLUEPRINT.md`
>
> **Prerequisite:** Layer 0 (`engine/include/demiurge/core/`) — Verified & Locked (`900,228` strict checks).
>
> **Scope:** Layer 1 — Data-Oriented Particle Storage (SoA), Configurable Physical Constants, Velocity Verlet Symplectic Integration, Universal Speed Limit ($c$), Fundamental Forces (Gravity, Electromagnetism, Lennard-Jones), Pluggable Hybrid Field Layer, Deterministic $O(N)$ Spatial Hash Grid, Versioned Binary Persistence (`DMGWRLD` v2), and Full Conservation / Anti-Explosion Verification.
>
> **Status:** **Verified & Locked** (`Subtasks 1.1–1.6` Complete — `544,680` Layer 1 checks; **`1,444,908` total checks, `0` failures** under ASan/UBSan + `-DNDEBUG`)

---

## 1. Phase Objective & Non-Negotiable Contracts

Transform the empty deterministic spacetime of Layer 0 into a **living, energy-conserving, scale-safe 3D physical universe** capable of simulating tens to hundreds of thousands of interacting particles on CPU while remaining ready for Layer 2 (Emergent Chemistry/Thermodynamics), Layer 5 (Barnes-Hut / LOD), and GPU Compute offloading.

### Architectural Contracts Enforced Across All Subtasks
1. **Zero-Rewrite of Layer 0:** `engine/include/demiurge/core/` remained untouched; all `900,228` Layer 0 checks pass unchanged. Layer 1 composes cleanly via `PhysicsWorld`.
2. **Pure State vs. Logic Separation:** `ParticlePool`, `PhysicsConstants`, `FieldGrid`, and `PhysicsWorld` hold passive data + validation only. All force math, integration, and spatial indexing live in stateless/workspace-only systems (`Integrator`, `ForceLaws`, `SpatialHashGrid`, `PhysicsSystem`).
3. **Cross-Platform Bit-Level Determinism:** Fixed timestep $\Delta t$ driven by Layer 0 `Clock`; zero `std::unordered_map` or pointer-order iteration; canonical `-0.0` $\to$ `+0.0` normalization.
4. **Coarse-Graining & Scale Safety:** 64-bit `Real` (`double`) with singularity protection across atomic-to-cosmic scales.
5. **Constants vs. Logic Separation:** Physical constants load from `config/universe_constants.json` without recompiling C++ physics code.
6. **100% Headless & Co-located Shadow Docs:** Zero rendering dependencies; every `.hpp` and `.cpp` file is paired with a companion `.md` file.

---

## 2. Mathematical Specification (Conservative & Singularity-Free)

Every explicit pairwise force law is the exact negative gradient of a globally $C^1$-continuous potential ($\vec{F} = -\nabla U$) and obeys Newton's 3rd Law ($\vec{F}_{ij} = -\vec{F}_{ji}$).

### 2.1. Intrinsic Particle Properties (11D Higher-Dimensional Mapping)
Encoded as 12 contiguous Structure-of-Arrays (SoA) vectors per particle:
- **Kinematics:** `positions`, `velocities`, `accelerations`, `forces` (transient per-tick workspace).
- **Intrinsic Properties:** `masses`, `invMasses` ($1/m$, or `0` if `kStatic`/`kMassless`), `charges`, `spins`, `speciesIds`.
- **Identity & Time Control:** `entityIds`, `localTimeFactors`, `flags` (`kNone`, `kStatic`, `kFrozen`, `kMassless`).

### 2.2. Symplectic Integration (Velocity Verlet + Local Time + Speed Limit $c$)
For each dynamic, unfrozen particle $i$ with effective local step $\Delta t_i = \text{clock.computeLocalDt}(\tau_i)$:
$$\vec{v}_i\left(t + \frac{\Delta t_i}{2}\right) = \vec{v}_i(t) + \frac{1}{2}\vec{a}_i(t)\Delta t_i, \qquad \vec{x}_i(t + \Delta t_i) = \vec{x}_i(t) + \vec{v}_i\left(t + \frac{\Delta t_i}{2}\right)\Delta t_i$$
$$\vec{a}_i(t + \Delta t_i) = \vec{F}_i(t + \Delta t_i) \cdot m_i^{-1}, \qquad \vec{v}_i(t + \Delta t_i) = \vec{v}_i\left(t + \frac{\Delta t_i}{2}\right) + \frac{1}{2}\vec{a}_i(t + \Delta t_i)\Delta t_i$$
Direction-preserving clamping enforces $\vert{}\vec{v}_i\vert{} \le c$ with a 1-ULP `std::nextafter` rounding guard.

### 2.3. Softened Newtonian Gravity & Coulomb Electromagnetism (Plummer Softening)
$$U_g(r) = -G \frac{m_i m_j}{\sqrt{r^2 + \epsilon_g^2}}, \qquad \vec{F}_{i \leftarrow j}^{(g)} = +G \frac{m_i m_j}{(r^2 + \epsilon_g^2)^{3/2}} \vec{r}$$
$$U_e(r) = +k_e \frac{q_i q_j}{\sqrt{r^2 + \epsilon_e^2}}, \qquad \vec{F}_{i \leftarrow j}^{(e)} = -k_e \frac{q_i q_j}{(r^2 + \epsilon_e^2)^{3/2}} \vec{r}$$

### 2.4. $C^1$-Smooth Core-Clamped Shifted-Force Lennard-Jones
- For $r \ge r_{\text{cut}}$: $V = 0$, $\vec{F} = \vec{0}$.
- For $r_{\min} \le r < r_{\text{cut}}$: $V_{\text{SF}}(r) = V_{\text{LJ}}(r) - V_{\text{LJ}}(r_{\text{cut}}) + (r - r_{\text{cut}}) f_{\text{LJ}}(r_{\text{cut}})$ and $f_{\text{SF}}(r) = f_{\text{LJ}}(r) - f_{\text{LJ}}(r_{\text{cut}})$.
- For $0 \le r < r_{\min}$: linear force ramp $f_{\text{core}}(r) = f_{\text{SF}}(r_{\min})\frac{r}{r_{\min}}$ with continuous quadratic potential cap $V_{\text{core}}(r) = V_{\text{SF}}(r_{\min}) + \frac{f_{\text{SF}}(r_{\min})}{2 r_{\min}}(r_{\min}^2 - r^2)$, eliminating $1/r$ singularities at $r = 0$.

---

## 3. Locked Directory Structure (End of Phase 1)

```text
Demiurge/
├── CMakeLists.txt / .md
├── README.md
├── UNIVERSE_MASTER_BLUEPRINT.md
├── PHASE_0_CORE.md                          # Locked (900,228 checks)
├── PHASE_1_PHYSICS.md                       # Locked (544,680 checks; 1,444,908 total)
├── config/
│   └── universe_constants.json / .md        # [1.1 - LOCKED]
├── snapshots/
└── engine/
    ├── include/demiurge/
    │   ├── core/                            # Layer 0 — LOCKED
    │   └── physics/                         # Layer 1 — LOCKED
    │       ├── PhysicsConstants.hpp / .md   # [1.1 - LOCKED]
    │       ├── ParticlePool.hpp / .md       # [1.1 - LOCKED]
    │       ├── Integrator.hpp / .md         # [1.2 - LOCKED]
    │       ├── PhysicsDiagnostics.hpp / .md # [1.2 - LOCKED]
    │       ├── ForceLaws.hpp / .md          # [1.3 - LOCKED]
    │       ├── FieldInterface.hpp / .md     # [1.3 - LOCKED]
    │       ├── FieldGrid.hpp / .md          # [1.3 - LOCKED]
    │       ├── SpatialHashGrid.hpp / .md    # [1.4 - LOCKED]
    │       ├── PhysicsWorld.hpp / .md       # [1.5 - LOCKED]
    │       ├── PhysicsSerializer.hpp / .md  # [1.5 - LOCKED]
    │       └── PhysicsSystem.hpp / .md      # [1.5 - LOCKED]
    ├── src/
    │   └── main.cpp / .md                   # Headless Layers 0–1 demo entry point
    └── tests/
        ├── TestHarness.hpp / .md
        ├── test_main.cpp / .md
        ├── core/                            # Layer 0 tests — LOCKED
        └── physics/                         # Layer 1 tests — LOCKED
            ├── PhysicsTests.hpp / .md
            ├── TestParticlePool.cpp / .md       # [1.1] 51,153 checks
            ├── TestIntegrator.cpp / .md         # [1.2] 453,028 checks
            ├── TestForceLaws.cpp / .md          # [1.3a] 277 checks
            ├── TestFieldGrid.cpp / .md          # [1.3b] 7,292 checks
            ├── TestSpatialHashGrid.cpp / .md    # [1.4] 27,202 checks
            ├── TestPhysicsWorld.cpp / .md       # [1.5] 4,382 checks
            └── TestPhase1ExitGate.cpp / .md     # [1.6] 1,346 checks
```

---

## 4. Completed Atomic Subtasks & Verified Results

### [x] Subtask 1.1 — Physics Constants, External Config & SoA Particle Pool — `51,153 checks, 0 failures`

- Delivered 88-byte zero-padding `PhysicsConstants`, zero-dependency RFC 8259 flat JSON loader (`config/universe_constants.json`), and 12-array SoA `ParticlePool` verified up to 50,000 particles under ASan/UBSan.

### [x] Subtask 1.2 — Velocity Verlet Integrator & Conservation Diagnostics — `453,028 checks, 0 failures`

- Delivered `Integrator` and `PhysicsDiagnostics`. Verified Newton's 1st Law, analytical ballistic exactness, 100,000-tick 3D harmonic oscillator symplectic stability (`< 1e-4` drift), 1-ULP speed-of-light ($c$) clamping up to `3e200`, and simultaneous Lucifer local time dilation (`0.0`, `0.25`, `1.0`, `2.0`, `kFrozen`, `kStatic`).

### [x] Subtask 1.3 — Fundamental Force Laws & Pluggable Hybrid Field Layer — `7,569 checks, 0 failures`

- Delivered `ForceLaws` (`277` checks: central-difference 3D $\vec{F} = -\nabla U$ proofs, $C^1$ continuity at $r_{\text{cut}}$ and $r_{\min}$, zero-singularity `r = 0` / `1e-15` handling, Newton's 3rd Law net-zero force/torque) and `FieldInterface` + `FieldGrid<T>` (`7,292` checks: exact trilinear reconstruction, conservative `splat()`, vacuum-safe bounds, pluggable `VectorGridField`).

### [x] Subtask 1.4 — Deterministic $O(N)$ Spatial Hash Grid — `27,202 checks, 0 failures`

- Delivered flat-array Counting Sort `SpatialHashGrid`. Verified exact 1-to-1 pair and force (`< 1e-12`) equivalence against brute force across 800 particles (including cell boundaries, dense origin clusters, and multi-cell stencils), zero steady-state reallocations over 25 rebuilds, cosmic coordinate clamping (`±1e25`), and 5,000-particle scaling.

### [x] Subtask 1.5 — Physics World Composition, `DMGWRLD` v2 Serializer & System Driver — `4,382 checks, 0 failures`

- Delivered `PhysicsWorld`, `PhysicsSerializer` (`40B` header + `200B` fixed payload + `152B * N` SoA sections with OOM guards and atomic SSD writes), and `PhysicsSystem` (Verlet + SpatialHashGrid + `IField` + Keyframes). Verified exhaustive 848-byte single-bit-flip rejection, live particle Keyframe rewind, and Lucifer real-time equivalence.

### [x] Subtask 1.6 — Phase 1 Mandatory Exit Gate — `1,346 checks, 0 failures`

- **All 6 Exit Gate Criteria Passed:**
1. **1,000,000-Tick Kepler Binary Orbit ($e = 0.5$):** Relative mechanical energy drift stayed strictly $\le 10^{-4}$ (measured `3.40e-5`, i.e., `0.0034%`) with linear/angular momentum conserved within `1e-10`.
2. **25,000-Tick Multi-Body Gravity + Coulomb + LJ Cluster:** Energy drift $\le 10^{-4}$ and momentum conserved within `1e-10`.
3. **High-Density No-Explosion Torture:** 20 stacked `(0,0,0)` charged particles + 100 near-light-speed imploding particles produced zero `NaN`, zero `Inf`, and zero $|\vec{v}| > c$ violations across 200 ticks.
4. **Chaotic N-Body Determinism & SSD Hibernation:** Mid-run hibernate to `DMGWRLD` v2, RAM wipe, wake, and finish matched an uninterrupted run bit-for-bit.
5. **Time Travel & Multiverse Fork Isolation:** Rewind to tick `137` matched bit-for-bit; butterfly perturbation (`+1e-4` velocity nudge) in Reality B diverged cleanly while Prime remained bit-identical to an un-forked control.
6. **Config-Driven Fine-Tuning:** Verified external JSON overrides deterministically change trajectories with zero C++ recompilation.

---

## 5. Build & Verification Gate

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure --verbose
```
