# Demiurge

A **100% headless, strictly deterministic, layered emergent universe simulation engine** written from scratch in ISO C++20.

Built around five non-negotiable architectural pillars:
1. **Bit-for-Bit Determinism:** Fixed-timestep causality (`Clock`), cross-platform `xoshiro256++` PRNG (`DeterministicRNG`), stateless trig-free Gaussian sampling, and deterministic flat-array $O(N)$ spatial hashing (zero `std::unordered_map`).
2. **Pure State vs. Engine Separation:** Passive state containers (`UniverseState`, `PhysicsWorld`, `ChemistryWorld`) separated cleanly from stateless/workspace-only simulation drivers (`SimulationEngine`, `PhysicsSystem`, `ChemistrySystem`).
3. **Hybrid Particle–Field Architecture:** Cache-friendly Structure-of-Arrays (SoA) particles (`ParticlePool`) combined with pluggable 3D continuum fields (`IField`, `FieldGrid<T>`, `ThermalField`, `SoftBoxWallField`).
4. **Zero-UI Headless Core:** Zero rendering or windowing dependencies; decoupled future 3D viewers connect via state snapshots.
5. **Time Control, Persistence & Multiverse Ready:** Atomic crash-safe binary snapshots (`DMRGSNAP` v1 / `DMGWRLD` v2 / `DMGCHEM` v3), bounded Keyframe time-travel rewind, per-entity local time dilation, and non-mutating timeline forking.

---

## Current Milestone Status

| Layer | Specification | Status | Strict Checks |
| :--- | :--- | :--- | ---: |
| **Layer 0** — Core Spacetime, Clock, RNG, Serialization & Engine | [`PHASE_0_CORE.md`](PHASE_0_CORE.md) | **Verified & Locked** | `900,228` |
| **Layer 1** — Particles (SoA), Velocity Verlet, Forces, Fields & $O(N)$ Spatial Grid | [`PHASE_1_PHYSICS.md`](PHASE_1_PHYSICS.md) | **Verified & Locked** | `544,680` |
| **Layer 2** — Thermodynamics & Emergent Chemistry | [`PHASE_2_CHEMISTRY.md`](PHASE_2_CHEMISTRY.md) | **Verified & Locked** | `238,473` |
| **Layer 3** — Abiogenesis, Replication & Evolution (Artificial Life) | *Next* | Planned | — |
| **Layers 4–6** — Cognition, Cosmic LOD & Multiverse | [`UNIVERSE_MASTER_BLUEPRINT.md`](UNIVERSE_MASTER_BLUEPRINT.md) | Planned | — |
| **Total Verified Assertions** (`0 failures` under ASan + UBSan + `-DNDEBUG`) | | | **`1,683,381`** |

### Key Verified Physics & Chemistry Guarantees
- **1,000,000-Tick Energy Conservation:** Eccentric ($e = 0.5$) 2-body Kepler binary orbit, 6-body Gravity + Coulomb + LJ cluster, and closed covalent $CH_4 + H_2O$ systems conserve mechanical energy within `±0.01%` (`<= 1e-4`) and linear/angular momentum within `1e-10`.
- **Emergent States of Matter (Zero Hardcoded Phase Flags):** Cooling an inert Lennard-Jones ensemble via `ThermalField` + `ThermalReservoirBox` autonomously transitions from dispersed gas to flowing liquid droplets to rigid solid crystals (`neighborRetentionFraction >= 0.90`, `rmsPairDistanceDrift < 0.12`).
- **Emergent Chemistry & Thermodynamic Laws:** Valence-limited $C^1$-smooth Shifted-Force Morse bonds form autonomously from prebiotic `C/O/H/N` mixtures with exothermic heat deposition, survive mild thermal agitation, dissociate cleanly under high heat, and obey CFL-safe diffusion, First-Law energy accounting, and Second-Law entropy growth.
- **Singularity & Explosion Immunity:** High-density reactive and gravitational torture tests with exact `r = 0` overlaps and near-light-speed collisions produce zero `NaN`, zero `Infinity`, zero negative temperatures, zero $|\vec{v}| > c$ violations, and zero valence overflows.
- **Reboot, Time-Travel & Multiverse Fidelity:** Mid-reaction SSD hibernation (`DMGCHEM` v3), Keyframe rewind to exact bond-formation ticks, and thermal butterfly timeline forks converge bit-for-bit with uninterrupted controls.
- **Config-Driven Fine-Tuning:** Physical and chemical constants load externally from [`config/universe_constants.json`](config/universe_constants.json) and [`config/chemistry_constants.json`](config/chemistry_constants.json) without recompiling C++.

---

## Repository Layout

```text
Demiurge/
├── CMakeLists.txt                   # ISO C++20 build + strict flags + sanitizers + CTest
├── UNIVERSE_MASTER_BLUEPRINT.md     # Master architecture from Point 0 to Multiverse
├── PHASE_0_CORE.md                  # Layer 0 specification (LOCKED)
├── PHASE_1_PHYSICS.md               # Layer 1 specification (LOCKED)
├── PHASE_2_CHEMISTRY.md             # Layer 2 specification (LOCKED)
├── config/
│   ├── universe_constants.json      # Tunable Layer 1 physical constants
│   └── chemistry_constants.json     # Tunable Layer 2 chemistry & thermodynamics constants
├── engine/
│   ├── include/demiurge/
│   │   ├── core/                    # Layer 0 headers + co-located .md shadow docs
│   │   ├── physics/                 # Layer 1 headers + co-located .md shadow docs
│   │   └── chemistry/               # Layer 2 headers + co-located .md shadow docs
│   ├── src/main.cpp                 # Headless Layers 0–2 engine entry point
│   └── tests/                       # Modular adversarial verification suite (1.68M+ checks)
├── snapshots/                       # Binary world saves & Keyframes (gitignored)
├── shaders/                         # Future GPU compute shaders
├── viewer/                          # Future decoupled 3D observer client
└── ai_lab/                          # Future Python evolution & cognition analytics
```

---

## Build & Run

Requires a C++20 compiler (GCC 12+ / Clang 15+ / MSVC) and CMake 3.20+.

```bash
# Configure and build (strict warnings -Werror + ASan/UBSan enabled by default)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# Run the full 1,683,381-check verification suite via CTest
ctest --test-dir build --output-on-failure --verbose

# Run the headless engine simulation demo
./build/demiurge
```

To build without sanitizers for maximum headless throughput:

```bash
cmake -S . -B build-fast -DCMAKE_BUILD_TYPE=Release -DDEMIURGE_ENABLE_SANITIZERS=OFF
cmake --build build-fast -j
./build-fast/demiurge
```

---

## Documentation Policy

Every `.hpp`, `.cpp`, and `.json` file is paired with a co-located `.md` shadow document in the same directory explaining its memory layout, mathematical formulas, invariants, and test coverage.
