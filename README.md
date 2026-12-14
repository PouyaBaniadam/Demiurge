# Demiurge

A **100% headless, strictly deterministic, layered emergent universe simulation engine** written from scratch in ISO C++20.

Built around five non-negotiable architectural pillars:
1. **Bit-for-Bit Determinism:** Fixed-timestep causality (`Clock`), cross-platform `xoshiro256++` PRNG (`DeterministicRNG`), and deterministic flat-array $O(N)$ spatial hashing (zero `std::unordered_map`).
2. **Pure State vs. Engine Separation:** Passive state containers (`UniverseState`, `PhysicsWorld`) separated cleanly from stateless simulation drivers (`SimulationEngine`, `PhysicsSystem`).
3. **Hybrid Particle–Field Architecture:** Cache-friendly Structure-of-Arrays (SoA) particles (`ParticlePool`) combined with pluggable 3D continuum fields (`IField`, `FieldGrid<T>`).
4. **Zero-UI Headless Core:** Zero rendering or windowing dependencies; decoupled future 3D viewers connect via state snapshots.
5. **Time Control, Persistence & Multiverse Ready:** Atomic crash-safe binary snapshots (`DMRGSNAP` v1 / `DMGWRLD` v2), bounded Keyframe time-travel rewind, per-entity local time dilation, and non-mutating timeline forking.

---

## Current Milestone Status

| Layer | Specification | Status | Strict Checks |
| :--- | :--- | :--- | ---: |
| **Layer 0** — Core Spacetime, Clock, RNG, Serialization & Engine | [`PHASE_0_CORE.md`](PHASE_0_CORE.md) | **Verified & Locked** | `900,228` |
| **Layer 1** — Particles (SoA), Velocity Verlet, Forces, Fields & $O(N)$ Spatial Grid | [`PHASE_1_PHYSICS.md`](PHASE_1_PHYSICS.md) | **Verified & Locked** | `544,680` |
| **Layer 2** — Thermodynamics & Emergent Chemistry | *Next* | Planned | — |
| **Layers 3–6** — Artificial Life, Cognition, Cosmic LOD & Multiverse | [`UNIVERSE_MASTER_BLUEPRINT.md`](UNIVERSE_MASTER_BLUEPRINT.md) | Planned | — |
| **Total Verified Assertions** (`0 failures` under ASan + UBSan + `-DNDEBUG`) | | | **`1,444,908`** |

### Key Verified Physics Guarantees
* **1,000,000-Tick Energy Conservation:** Eccentric ($e = 0.5$) 2-body Kepler binary orbit and 6-body Gravity + Coulomb + Lennard-Jones cluster conserve mechanical energy within `±0.01%` (`<= 1e-4`, measured `~3.4e-5`) and linear/angular momentum within `1e-10`.
* **Singularity & Explosion Immunity:** High-density implosion torture tests with exact `r = 0` overlaps and near-light-speed collisions produce zero `NaN`, zero `Infinity`, and zero speed-of-light ($\vert{}\vec{v}\vert{} \le c$) violations.
* **Reboot & Time-Travel Fidelity:** Mid-run SSD hibernation (`DMGWRLD` v2) and Keyframe rewinds converge bit-for-bit with uninterrupted runs.
* **Config-Driven Constants:** Physical constants ($G$, $k_e$, $c$, softening, Lennard-Jones parameters) load from [`config/universe_constants.json`](config/universe_constants.json) without recompilation.

---

## Repository Layout

```text
Demiurge/
├── CMakeLists.txt                   # ISO C++20 build + strict flags + sanitizers + CTest
├── UNIVERSE_MASTER_BLUEPRINT.md     # Master architecture from Point 0 to Multiverse
├── PHASE_0_CORE.md                  # Layer 0 specification (LOCKED)
├── PHASE_1_PHYSICS.md               # Layer 1 specification (LOCKED)
├── config/
│   └── universe_constants.json      # Tunable physical constants
├── engine/
│   ├── include/demiurge/
│   │   ├── core/                    # Layer 0 headers + co-located .md shadow docs
│   │   └── physics/                 # Layer 1 headers + co-located .md shadow docs
│   ├── src/main.cpp                 # Headless engine entry point
│   └── tests/                       # Modular adversarial verification suite (1.44M+ checks)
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

# Run the full 1,444,908-check verification suite via CTest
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

Every `.hpp` and `.cpp` file is paired with a co-located `.md` shadow document in the same directory explaining its memory layout, mathematical formulas, invariants, and test coverage.

