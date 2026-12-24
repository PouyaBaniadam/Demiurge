# Demiurge

A **100% headless, strictly deterministic, layered emergent universe simulation engine** written from scratch in ISO C++20.

Built around five non-negotiable architectural pillars:
1. **Bit-for-Bit Determinism:** Fixed-timestep causality (`Clock`), cross-platform `xoshiro256++` PRNG (`DeterministicRNG`), stateless trig-free Gaussian sampling, and deterministic flat-array $O(N)$ spatial hashing (zero `std::unordered_map`).
2. **Pure State vs. Engine Separation:** Passive state containers (`UniverseState`, `PhysicsWorld`, `ChemistryWorld`, `BiologyWorld`) separated cleanly from stateless/workspace-only simulation drivers (`SimulationEngine`, `PhysicsSystem`, `ChemistrySystem`, `BiologySystem`).
3. **Hybrid Particle–Field Architecture:** Cache-friendly Structure-of-Arrays (SoA) particles (`ParticlePool`) combined with pluggable 3D continuum fields (`IField`, `FieldGrid<T>`, `ThermalField`, `SoftBoxWallField`, `NutrientField`).
4. **Zero-UI Headless Core:** Zero rendering or windowing dependencies; decoupled future 3D viewers connect via state snapshots.
5. **Time Control, Persistence & Multiverse Ready:** Atomic crash-safe binary snapshots (`DMRGSNAP` v1 / `DMGWRLD` v2 / `DMGCHEM` v3 / `DMGBIO` v4), bounded Keyframe time-travel rewind, per-entity local time dilation, and non-mutating timeline forking.

---

## Current Milestone Status

| Layer | Specification | Status | Strict Checks |
| :--- | :--- | :--- | ---: |
| **Layer 0** — Core Spacetime, Clock, RNG, Serialization & Engine | [`PHASE_0_CORE.md`](PHASE_0_CORE.md) | **Verified & Locked** | `900,228` |
| **Layer 1** — Particles (SoA), Velocity Verlet, Forces, Fields & $O(N)$ Spatial Grid | [`PHASE_1_PHYSICS.md`](PHASE_1_PHYSICS.md) | **Verified & Locked** | `544,680` |
| **Layer 2** — Thermodynamics & Emergent Chemistry | [`PHASE_2_CHEMISTRY.md`](PHASE_2_CHEMISTRY.md) | **Verified & Locked** | `238,473` |
| **Layer 3** — Abiogenesis, Real Genetics & Evolution (Artificial Life) | [`PHASE_3_BIOLOGY.md`](PHASE_3_BIOLOGY.md) | **Verified & Locked** | `45,886` |
| **Layer 4** — Cognition, Memory & Emergent Consciousness | *Next* | Planned | — |
| **Layers 5–6** — Cosmic LOD & Multiverse | [`UNIVERSE_MASTER_BLUEPRINT.md`](UNIVERSE_MASTER_BLUEPRINT.md) | Planned | — |
| **Total Verified Assertions** (`0 failures` under ASan + UBSan + `-DNDEBUG`) | | | **`1,729,267`** |

### Key Verified Guarantees
- **1,000,000-Tick Energy Conservation:** Eccentric ($e = 0.5$) 2-body Kepler binary orbit, 6-body Gravity + Coulomb + LJ cluster, and closed covalent $CH_4 + H_2O$ systems conserve mechanical energy within `±0.01%` (`<= 1e-4`) and linear/angular momentum within `1e-10`.
- **Emergent States of Matter & Chemistry:** Cooling Lennard-Jones ensembles autonomously transition from gas to flowing droplets to rigid solid crystals; valence-limited $C^1$ Morse bonds form exothermically, survive mild agitation, dissociate at high heat, and satisfy CFL diffusion, First-Law accounting, and Second-Law entropy growth.
- **Real Molecular Genetics & Darwinian Evolution:** Exact NCBI Standard Genetic Code (`transl_table=1`) with Grantham (1974) physicochemical distances outperforms `>= 99%` of random codes. Diploid/haploid genomes exhibit synonymous silence, frameshift scrambling, dominant-negative interference, recessive carrier genetic load (Mendelian ~25% lethality), epistasis, Hsp90-like buffering, Ti/Tv & oxidative bias, Eigen error catastrophe on proofreading/MMR knockout, Muller's Ratchet rescue via crossing-over, Layer 2 abiogenesis, closed biomass recycling, and `> 30%` emergent metabolic evolution under finite resources.
- **Singularity & Explosion Immunity:** High-density reactive and gravitational torture tests produce zero `NaN`, zero `Infinity`, zero negative field values, zero $|\vec{v}| > c$ violations, and zero valence overflows.
- **Reboot, Time-Travel & Multiverse Fidelity:** Mid-run SSD hibernation (`DMGBIO` v4), Keyframe rewind across evicted history ticks, and butterfly/radiation timeline forks converge bit-for-bit with uninterrupted controls.
- **Config-Driven Fine-Tuning:** Constants load externally from [`config/universe_constants.json`](config/universe_constants.json), [`config/chemistry_constants.json`](config/chemistry_constants.json), and [`config/biology_constants.json`](config/biology_constants.json) without recompiling C++.

---

## Repository Layout

```text
Demiurge/
├── CMakeLists.txt                   # ISO C++20 build + strict flags + sanitizers + CTest
├── UNIVERSE_MASTER_BLUEPRINT.md     # Master architecture from Point 0 to Multiverse
├── PHASE_0_CORE.md                  # Layer 0 specification (LOCKED)
├── PHASE_1_PHYSICS.md               # Layer 1 specification (LOCKED)
├── PHASE_2_CHEMISTRY.md             # Layer 2 specification (LOCKED)
├── PHASE_3_BIOLOGY.md               # Layer 3 specification (LOCKED)
├── config/
│   ├── universe_constants.json      # Tunable Layer 1 physical constants
│   ├── chemistry_constants.json     # Tunable Layer 2 chemistry & thermodynamics constants
│   └── biology_constants.json       # Tunable Layer 3 genetics, repair & evolution constants
├── engine/
│   ├── include/demiurge/
│   │   ├── core/                    # Layer 0 headers + co-located .md shadow docs
│   │   ├── physics/                 # Layer 1 headers + co-located .md shadow docs
│   │   ├── chemistry/               # Layer 2 headers + co-located .md shadow docs
│   │   └── biology/                 # Layer 3 headers + co-located .md shadow docs
│   ├── src/main.cpp                 # Headless Layers 0–3 engine entry point
│   └── tests/                       # Modular adversarial verification suite (1.72M+ checks)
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

# Run the full 1,729,267-check verification suite via CTest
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
