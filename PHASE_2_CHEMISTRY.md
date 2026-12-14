# Demiurge — Phase 2 Specification: Layer 2 (Thermodynamics & Emergent Chemistry)

> **Parent Document:** `UNIVERSE_MASTER_BLUEPRINT.md`
>
> **Prerequisites:**
> - Layer 0 (`engine/include/demiurge/core/`) — Verified & Locked (`900,228` strict checks).
> - Layer 1 (`engine/include/demiurge/physics/`) — Verified & Locked (`544,680` strict checks).
>
> **Scope:** Layer 2 — External Chemistry/Thermodynamics Configuration, Atomic Species & Valence Table, $C^1$-Smooth Core-Clamped Shifted-Force Morse Covalent Bonds, Deterministic Bond Formation/Dissociation & Molecular Topology Analyzer, $C^1$ Soft Confining Reactor Boundary (`IField`), 3D Continuum Thermal Diffusion Field (`FieldGrid<Real>`) with CFL Stability & Conservative Particle–Field Coupling, Energy Sources & Sinks ("Sun" / Thermal Gradients), Statistical Mechanics & Phase Transition Diagnostics, Composite `ChemistryWorld`, Versioned Binary Persistence (`DMGCHEM` v3), and Full Phase 2 Exit Gate Verification.
>
> **Status:** **Verified & Locked** (`Subtasks 2.1–2.6` Complete — `238,473` Layer 2 checks; **`1,683,381` total checks, `0` failures** under ASan/UBSan + `-DNDEBUG`)

---

## 1. Phase Objective & Non-Negotiable Contracts

Elevate the conservative particle-and-field spacetime of Layer 1 into a **thermodynamically consistent, chemically reactive 3D universe** where states of matter (gas, liquid, solid crystal), entropy growth, covalent molecules, thermal gradients, and non-equilibrium energy flows **emerge purely from local physical laws**—providing the chemical substrate required for Layer 3 (Abiogenesis, Replication & Evolution).

### Architectural Contracts Enforced Across All Subtasks
1. **Zero-Rewrite of Locked Layers 0 & 1:** `engine/include/demiurge/core/`, `engine/include/demiurge/physics/`, and `config/universe_constants.json` remained **completely untouched**. All `1,444,908` Layer 0–1 checks pass unmodified. Layer 2 builds strictly via **Composition** inside `engine/include/demiurge/chemistry/` and `config/chemistry_constants.json`.
2. **Pure State vs. System Separation:** `ChemistryConstants`, `SpeciesTable`, `BondGraph`, `ThermalBoundary`, `ThermalField`, `EnergySource`, `ChemistryTelemetry`, and `ChemistryWorld` hold passive data and invariant validation only. All force math, reaction resolution, diffusion solvers, coupling, and molecular graph analysis live in stateless or workspace-only systems (`BondSystem`, `ThermalSystem`, `EnergySourceSystem`, `ThermodynamicsDiagnostics`, `ChemistrySystem`).
3. **Bit-for-Bit Determinism:** Zero `std::unordered_map` or pointer-order iteration anywhere in deterministic paths. Canonical `-0.0` $\to$ `+0.0` normalization, explicit zero-initialized padding (`reserved[...]`), stateless Marsaglia-Polar Gaussian sampling driven exclusively by `world.physics.core.rng`, and deterministic tie-breaking for simultaneous bond competition.
4. **No Hardcoded Macro States:** Zero `if (isSolid)`, `if (isLiquid)`, or scripted chemical recipes in simulation code. Condensation, crystallization, thermal dissociation, and displacement reactions emerge solely from pairwise potentials, valence constraints, and energy transport.
5. **First & Second Law Accountability:** Closed conservative runs maintain symplectic energy stability ($\le 10^{-4}$). Open thermal runs track exact injected/extracted/boundary/bath/reaction heat budgets so First-Law accounting remains verifiable at every tick, and insulated diffusion strictly respects discrete maximum principles and entropy monotonicity.
6. **Lucifer Local Time & Flag Fidelity:** Entities with `kFrozen`, `kStatic`, `kMassless`, or `localTimeFactor == 0.0` honor Layer 1 time-dilation semantics during thermal coupling and reactive updates.
7. **100% Headless & Co-located Shadow Docs:** Zero UI/rendering dependencies; every `.hpp`, `.cpp`, and `.json` file is paired with a co-located `.md` shadow document.

---

## 2. Mathematical & Physical Specification

### 2.1. Atomic Species & Symmetric Interaction Rules (`SpeciesTable`)
Each particle's Layer 1 `speciesIds[i]` maps into a fixed-capacity, trivially-copyable `SpeciesTable` (`17,032` bytes, `kMaxSpecies = 16`, zero hashing):
- **Per-Species Intrinsic Properties (`SpeciesDefinition`, `40` bytes):** `referenceMass` ($> 0$), `covalentRadius` ($> 0$), `electronegativity` ($\ge 0$), `speciesId`, `maxValence` (`0..8`), `active`, and `7` zero padding bytes.
- **Symmetric Pair Bonding Rules (`BondRule`, `64` bytes — single cache line):** `bondEnergy` ($D_e > 0$), `equilibriumLength` ($r_0$), `morseAlpha` ($\alpha$), `activationEnergy` ($E_a \ge 0$), `minClampRadius` ($r_{\min}$), `formationRadius` ($r_{\text{form}}$), `breakRadius` ($r_{\text{break}}$), `canBond`, and `7` zero padding bytes.
- **Hysteresis & Overflow Invariants:**
  $$0 < r_{\min} < r_0 < r_{\text{form}} < r_{\text{break}}, \qquad \alpha(r_0 - r_{\min}) \le 300, \qquad \alpha(r_{\text{break}} - r_0) \le 300$$

### 2.2. $C^1$-Smooth Core-Clamped Shifted-Force Morse Bond Potential
Evaluated **additively** on top of Layer 1 non-bonded forces ($\vec{F}_{\text{total}} = \vec{F}_{\text{Layer1}} + \vec{F}_{\text{bond}}$) using cancellation-free forms ($e = e^{-\alpha(r - r_0)}$):
$$V_{\text{M}}(r) = D_e e(e - 2), \qquad f_{\text{M}}(r) = -\frac{dV_{\text{M}}}{dr} = 2 D_e \alpha e \cdot \text{expm1}\!\left(-\alpha(r - r_0)\right)$$
- **For $r \ge r_{\text{break}}$:** $V_{\text{SM}} = 0$, $f_{\text{SM}} = 0$, $\vec{F}_{i \leftarrow j} = \vec{0}$ (zero-impulse dissociation).
- **For $r_{\min} \le r < r_{\text{break}}$:**
  $$V_{\text{SM}}(r) = V_{\text{M}}(r) - V_{\text{M}}(r_{\text{break}}) + (r - r_{\text{break}}) f_{\text{M}}(r_{\text{break}}), \qquad f_{\text{SM}}(r) = f_{\text{M}}(r) - f_{\text{M}}(r_{\text{break}})$$
- **For $0 \le r < r_{\min}$:** Linear force ramp $f_{\text{core}}(r) = f_{\text{SM}}(r_{\min})\frac{r}{r_{\min}}$ with continuous quadratic potential cap $V_{\text{core}}(r) = V_{\text{SM}}(r_{\min}) + \frac{f_{\text{SM}}(r_{\min})}{2 r_{\min}}(r_{\min}^2 - r^2)$, eliminating $1/r$ singularities at $r = 0$.

### 2.3. Deterministic Bond Formation, Exothermic Stabilization & Dissociation
- **Dissociation & Orphan Pruning:** Bonds stretched to $r_{ij} \ge r_{\text{break}}$ dissociate with $\Delta U = 0$ and $\Delta \vec{F} = \vec{0}$ (honoring `BondFlags::kLocked` and `ParticleFlags::kFrozen`).
- **Permutation-Invariant Formation:** Candidates discovered via Layer 1 `SpatialHashGrid` satisfy valence limits, $r_{\min} \le r \le r_{\text{form}}$, $V_{\text{SM}}(r) < 0$, and $E_a \le E_{\text{rel}} \le \text{maxFormationEnergyRatio} \cdot D_e$. Candidates are sorted strictly by `(distSq, entityA, entityB)` and committed greedily.
- **Exothermic Stabilization:** Released heat $Q_{\text{exo}} = -V_{\text{SM}}(r) > 0$ is conservatively deposited (`splat`) into `ThermalField` at the bond midpoint (or logged in `telemetry.cumulativeUnboundedReactionHeat` if outside grid bounds).

### 2.4. $C^1$-Smooth Soft Confining Boundary (`SoftBoxWallField : public IField`)
$$U_{\text{wall}}(\vec{x}) = \frac{1}{2} k_w \left(\delta_x^2 + \delta_y^2 + \delta_z^2\right), \qquad \vec{F}_{\text{wall}}(\vec{x}) = -k_w (\delta_x, \delta_y, \delta_z)$$
where $\delta_u$ is signed penetration outside `[minBounds, maxBounds]` (`0` inside). Implements Layer 1's `IField` directly.

### 2.5. 3D Continuum Thermal Field, CFL Diffusion & Conservative Coupling
- **Field Energy & Entropy:** Composes Layer 1 `FieldGrid<Real>` with $T_{ijk} \ge 0$, $E_{\text{thermal}} = C_{\text{node}} \sum T_{ijk}$, and $S_{\text{field}} = \sum \ln(\max(T_{ijk}, T_{\text{floor}}))$.
- **Automatic CFL Sub-Stepping:** Solves $\frac{\partial T}{\partial t} = \alpha \nabla^2 T$ via explicit 7-point 3D finite differences, splitting $\Delta t$ whenever $\frac{\alpha \Delta t}{h^2} > 0.125 < \frac{1}{6}$ (bounded by `maxDiffusionSubsteps`), supporting `NeumannInsulated` (exact $E_{\text{thermal}}$ conservation and monotonic entropy) and `DirichletFixedAmbient` (exact boundary heat flux tracking).
- **Stateless Langevin / Ornstein–Uhlenbeck Coupling:** Uses trig-free Marsaglia polar Gaussian sampling (`sampleStandardNormalVec3`) from `DeterministicRNG`. In `TwoWayConservative` mode, caps heating against `maxExtractableHeatAt()` to conserve `(K + E_thermal)` with zero negative grid temperatures; `OneWayBath` provides isothermal heat-bath coupling.
- **Energy Sources (`EnergySource`, `128` bytes):** `PointThermalEmitter`, depth-attenuated `DirectionalRadiation`, and `ThermalReservoirBox` with exact `EnergyFluxReport` accounting.

---

## 3. Locked Directory Structure (End of Phase 2)

```text
Demiurge/
├── CMakeLists.txt / .md                     # Updated with all Layer 2 verification suites
├── README.md
├── UNIVERSE_MASTER_BLUEPRINT.md
├── PHASE_0_CORE.md                          # Layer 0 — LOCKED (900,228 checks)
├── PHASE_1_PHYSICS.md                       # Layer 1 — LOCKED (544,680 checks)
├── PHASE_2_CHEMISTRY.md                     # Layer 2 — LOCKED (238,473 checks; 1,683,381 total)
├── config/
│   ├── universe_constants.json / .md        # Layer 1 — LOCKED
│   └── chemistry_constants.json / .md       # [2.1 - LOCKED]
├── snapshots/
└── engine/
    ├── include/demiurge/
    │   ├── core/                            # Layer 0 — LOCKED (Zero edits)
    │   ├── physics/                         # Layer 1 — LOCKED (Zero edits)
    │   └── chemistry/                       # Layer 2 — LOCKED (Composition over Layer 1)
    │       ├── ChemistryConstants.hpp / .md # [2.1 - LOCKED] 96B constants & RFC 8259 JSON loader
    │       ├── SpeciesTable.hpp / .md       # [2.1 - LOCKED] 17,032B species & symmetric bond rules
    │       ├── BondGraph.hpp / .md          # [2.2 - LOCKED] 80B ChemicalBond & sorted BondGraph
    │       ├── BondSystem.hpp / .md         # [2.2 - LOCKED] C1 Morse, kinetics & MoleculeAnalyzer
    │       ├── ThermalBoundary.hpp / .md    # [2.3 - LOCKED] 64B ThermalBoundary & SoftBoxWallField
    │       ├── ThermalField.hpp / .md       # [2.3 - LOCKED] 3D CFL diffusion & conservative coupling
    │       ├── EnergySource.hpp / .md       # [2.3 - LOCKED] 128B emitters, radiation & reservoirs
    │       ├── ThermodynamicsDiagnostics.hpp / .md # [2.4 - LOCKED] Energy, phase, mobility & entropy
    │       ├── ChemistryWorld.hpp / .md     # [2.5 - LOCKED] Composite Layer 2 state & 72B telemetry
    │       ├── ChemistrySerializer.hpp / .md# [2.5 - LOCKED] DMGCHEM v3 serializer & streaming hash
    │       └── ChemistrySystem.hpp / .md    # [2.5 - LOCKED] Unified symplectic + reactive + thermal driver
    ├── src/
    │   └── main.cpp / .md                   # Headless Layers 0–2 demo entry point
    └── tests/
        ├── TestHarness.hpp / .md
        ├── test_main.cpp / .md
        ├── core/                            # Layer 0 tests — LOCKED
        ├── physics/                         # Layer 1 tests — LOCKED
        └── chemistry/                       # Layer 2 tests — LOCKED
            ├── ChemistryTests.hpp / .md
            ├── TestChemistryConfig.cpp / .md    # [2.1] 207 checks
            ├── TestBondSystem.cpp / .md         # [2.2] 120,218 checks
            ├── TestThermodynamics.cpp / .md     # [2.3] 112,741 checks
            ├── TestThermoDiagnostics.cpp / .md  # [2.4] 273 checks
            ├── TestChemistryWorld.cpp / .md     # [2.5] 3,696 checks
            └── TestPhase2ExitGate.cpp / .md     # [2.6] 1,338 checks
```

---

## 4. Canonical Layer 2 Tick Pipeline (`ChemistrySystem::stepOnce`)

```text
1. Validate ChemistryWorld (fast check) & guard Tick < UINT64_MAX
2. Auto-capture Genesis/origin Keyframe if keyframeInterval > 0 and branch has 0 keyframes
3. If !world.physics.isAccelerationsPrimed():
       primeAccelerations(world)
4. Velocity Verlet Stage 1:
       Integrator::beginStep(particles, clock, constants)
5. Evaluate All Conservative Forces at x(t + dt):
       a. particles.clearForces()
       b. ForceLaws::accumulateAllPairsBruteForce(particles, constants, includeLennardJones=false)
       c. spatialGrid_.accumulateLennardJonesForces(particles, constants)
       d. If enableChemistry: bondSystem_.accumulateBondForces(particles, bonds, chemConstants)
       e. If boundary.isEnabled(): accumulateFieldForces(particles, SoftBoxWallField)
       f. For each registered IField plugin: accumulateFieldForces(particles, *field)
6. Velocity Verlet Stage 2:
       Integrator::applyForcesToAccelerations(particles)
       Integrator::endStep(particles, clock, constants)
7. Reactive Chemistry Step (if enableChemistry):
       bondSystem_.updateReactions(...) -> exothermic events splatted to ThermalField (or telemetry)
       If bondsFormed > 0: primeAccelerations(world)
8. Thermodynamics & Energy Flux Step (if enableThermodynamics && thermalField.isEnabled()):
       a. energySourceSystem_.applySources(...) -> telemetry injected/extracted
       b. thermalSystem_.stepDiffusion(...)     -> CFL auto-substeps + boundary heat flux
       c. ThermalSystem::coupleParticles(...)   -> stateless Marsaglia-Polar OU + energy guard
       d. Integrator::enforceSpeedLimit(...)
9. Advance Discrete Spacetime Clock:
       world.physics.core.clock.stepTick()
10. Post-Tick Numerical Safety Audit (finiteness, |v| <= c, ThermalField T >= 0, telemetry)
11. Auto-capture periodic verified Keyframe if (currentTick % keyframeInterval == 0)
```

---

## 5. Binary Snapshot Specification (`DMGCHEM` v3)

Preserves `DMRGSNAP` v1 (Layer 0) and `DMGWRLD` v2 (Layer 1) untouched while extending atomic persistence to complete Layer 2 worlds:
- **`ChemistrySnapshotHeader` (`64` bytes, `alignof == 8`, zero padding):** `magic[8]` (`"DMGCHEM\0"`), `formatVersion` (`3`), `compressionFlags` (`0`), `physicsBlobSize`, `bondCount`, `thermalNodeCount`, `energySourceCount`, `payloadSize`, and `payloadHash` (streaming FNV-1a 64-bit).
- **Canonical Payload Sections:**
    1. Embedded Layer 1 `DMGWRLD` v2 blob (reusing `PhysicsSerializer` directly).
    2. Fixed Layer 2 metadata prefix (`17,360` bytes): `ChemistryConstants` (`96B`) + `ThermalBoundary` (`64B`) + `ChemistryTelemetry` (`72B`) + `SpeciesTable` (`17,032B`) + `ThermalFieldWireMeta` (`80B`) + `nextBondId` (`8B`) + `nextSourceId` (`8B`).
    3. Contiguous `ChemicalBond` array (`80B * bondCount`).
    4. Contiguous `ThermalField` node array (`8B * thermalNodeCount`).
    5. Contiguous `EnergySource` array (`128B * energySourceCount`).

---

## 6. Completed Atomic Subtasks & Verified Results

### [x] Subtask 2.1 — Chemistry Constants, External Config & Species/Valence Table — `207 checks, 0 failures`
- Delivered 96-byte zero-padding `ChemistryConstants`, transactional RFC 8259 JSON loader (`config/chemistry_constants.json`), and 17,032-byte trivially-copyable `SpeciesTable` (`40B` `SpeciesDefinition`, `64B` `BondRule`, prebiotic `Inert/H/O/N/C` preset, symmetry, hysteresis, and `exp()` overflow guards).

### [x] Subtask 2.2 — $C^1$-Smooth Morse Potential, `BondGraph`, `BondSystem` & `MoleculeAnalyzer` — `120,218 checks, 0 failures`
- Delivered 80-byte `ChemicalBond`, canonically sorted `BondGraph`, and `BondSystem`. Verified 3D central-difference $\vec{F} = -\nabla V_{\text{SM}}$ across 10 radii, exact zero force/potential at $r_{\text{break}}$, $C^1$ continuity at $r_{\min}$, 20,000-tick symplectic dimer energy conservation ($\le 10^{-4}$), valence enforcement (`CH4` from `1 C + 10 H + 1 Inert`), permutation-invariant conflict resolution, exothermic heat accounting, and `EntityID`-independent `topologyHash` / cycle detection.

### [x] Subtask 2.3 — Soft Confining Boundary, `ThermalField` & `EnergySource` — `112,741 checks, 0 failures`
- Delivered 64-byte `ThermalBoundary` + `SoftBoxWallField` (`IField`), `ThermalField` + `ThermalSystem`, and 128-byte `EnergySource` + `EnergySourceSystem`. Verified 10,000-tick symplectic bounce conservation, exact `NeumannInsulated` $E_{\text{thermal}}$ conservation and per-tick Second-Law entropy monotonicity, automatic CFL sub-stepping at $r = 1.2 \gg 1/6$, `DirichletFixedAmbient` flux accounting, 30,000-sample stateless Gaussian normality, `TwoWayConservative` conservation near $T = 0$, equipartition convergence, and a 300-tick monotonic 3D thermal gradient.

### [x] Subtask 2.4 — Statistical Mechanics & Emergent Phase Diagnostics — `273 checks, 0 failures`
- Delivered read-only `ThermodynamicsDiagnostics`. Verified 6-component energy decomposition, First-Law residual audits, exact $3 \times 3 \times 3$ crystal lattice vs. gas/droplet coordination and gyration metrics, rigid-translation/rotation-invariant `neighborRetentionFraction` & `rmsPairDistanceDrift`, and exact spatial Shannon entropy ($H = 0$ to $\ln 64$).

### [x] Subtask 2.5 — `ChemistryWorld`, `DMGCHEM` v3 Serializer & `ChemistrySystem` — `3,696 checks, 0 failures`
- Delivered composite `ChemistryWorld` (`72B` `ChemistryTelemetry`), `ChemistrySerializer` (`DMGCHEM` v3 with streaming FNV-1a hash, OOM guards, atomic `.tmp` + `rename`, and transactional rollback), `ChemistrySystem`, and headless Layers 0–2 demo in `engine/src/main.cpp`. Verified single-byte corruption rejection, live reactive Keyframe rewind, SSD hibernation equivalence, and Lucifer real-time (`pause` + `2.0x`) parity.

### [x] Subtask 2.6 — Phase 2 Mandatory Exit Gate — `1,338 checks, 0 failures`
- **All 6 Exit Gate Criteria Passed:**
    1. **Emergent Phase Transition (Gas $\to$ Liquid Droplet $\to$ Solid Crystal):** Cooling 32 inert LJ atoms across $T^* = 3.0 \to 0.433 \to 0.017$ quantitatively produced gas dispersion, condensed flowing droplets, and rigid crystal locking (`neighborRetentionFraction >= 0.90`, `rmsPairDistanceDrift < 0.12`) with zero hardcoded phase logic.
    2. **Molecular Assembly, Stability & Thermal Dissociation:** Autonomous valence-compliant `C/O/H` assembly, intact survival of $CH_4 + H_2O$ over `1,500` ticks of mild agitation, `5,000`-tick closed symplectic conservation ($\le 10^{-4}$), and spontaneous dissociation at $k_B T > 2 D_e$.
    3. **Non-Equilibrium Gradient & Thermodynamic Laws:** Sustained "Sun" $\to$ cold-space thermal gradient with verified First-Law accounting (`<= 5e-3`), plus Second-Law spatial Shannon entropy and insulated thermal entropy growth.
    4. **High-Energy Reactive Torture:** 60 colliding multi-species atoms (10 coincident at `(0,0,0)` + 50 near-$c$) under extreme heating/cooling yielded zero `NaN`/`Inf`, zero negative temperatures, zero $|\vec{v}| > c$, and zero valence overflows.
    5. **Reactive Determinism, `DMGCHEM` v3 Hibernation, Time Travel & Multiverse Forking:** Bit-for-bit independent replay, mid-reaction SSD hibernate/wake equivalence, Keyframe rewind to `firstBondTick - 1` reproducing exact bond formation, and thermal butterfly divergence in Reality B with Prime untouched.
    6. **Config-Driven Chemistry Tuning:** Verified external `chemistry_constants.json` overrides deterministically alter thermal diffusion and reactivity with zero C++ recompilation.

---

## 7. Build & Verification Gate

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure --verbose
```