# Demiurge — Phase 3 Specification: Layer 3 (Abiogenesis, Real Molecular Genetics & Evolution)

> **Parent Document:** `UNIVERSE_MASTER_BLUEPRINT.md`
>
> **Prerequisites:**
> - Layer 0 (`engine/include/demiurge/core/`) — Verified & Locked (`900,228` strict checks).
> - Layer 1 (`engine/include/demiurge/physics/`) — Verified & Locked (`544,680` strict checks).
> - Layer 2 (`engine/include/demiurge/chemistry/`) — Verified & Locked (`238,473` strict checks).
>
> **Scope:** Layer 3 — Real-World Molecular Genetics (NCBI Standard Genetic Code `transl_table=1`, Grantham 1974 Physicochemical Distance, Transition/Transversion Bias, Wobble Degeneracy), Diploid Paired Chromosomes & Mendelian Dominance/Recessiveness, ORF Translation & Catastrophic Frameshifts/Nonsense/Start-Loss/Stop-Loss Mutations, Three-Tier DNA Fidelity (Polymerase Selection, Proofreading, Mismatch Repair) & Eigen Error Threshold, Thermal/Oxidative DNA Damage & Senescence, Structural Mutations (Duplication, Deletion, Inversion), Meiotic Crossing-Over & Horizontal Gene Transfer, Finite `NutrientField` Metabolism & Biomass Recycling, Layer 2 Abiogenesis Bridge, Composite `BiologyWorld`, Versioned Binary Persistence (`DMGBIO` v4), and Full Phase 3 Exit Gate Verification.
>
> **Status:** **Verified & Locked** (`Subtasks 3.1–3.6` Complete — `45,886` Layer 3 checks; **`1,729,267` total checks, `0` failures** under ASan/UBSan + `-DNDEBUG`)

---

## 1. Phase Objective & Non-Negotiable Contracts

Bridge Layer 2's emergent thermodynamics and covalent chemistry into **imperfect, realistic, Darwinian artificial life**. Real biology is NOT clean or error-free: most non-synonymous mutations are neutral or deleterious (sometimes lethal), DNA suffers continuous thermal/oxidative lesions, repair enzymes themselves can break (causing hypermutator collapse), and recessive deleterious alleles hide inside diploid heterozygotes until revealed by segregation or inbreeding.

### Architectural Contracts Enforced Across All Subtasks
1. **Zero-Rewrite of Locked Layers 0–2:** `core/`, `physics/`, `chemistry/`, `config/universe_constants.json`, and `config/chemistry_constants.json` remained **completely untouched**. All `1,683,381` prior checks pass unmodified. Layer 3 composes strictly inside `engine/include/demiurge/biology/` and `config/biology_constants.json`.
2. **Pure State vs. System Separation:** Passive data containers (`BiologyConstants`, `Chromosome`, `Genome`, `PhenotypeProfile`, `CellMeta`, `CellEntity`, `NutrientField`, `EvolutionTelemetry`, `BiologyWorld`) are separated strictly from stateless/workspace-only engines (`GeneticCode`, `GeneExpression`, `MutationEngine`, `MetabolismSystem`, `BiologySystem`).
3. **Bit-for-Bit Determinism:** Zero `std::unordered_map`, zero `<random>` distributions, canonical `-0.0` $\to$ `+0.0` normalization, explicit zero padding (`reserved[...]`), all stochasticity drawn solely from Layer 0 `DeterministicRNG`.
4. **No Hardcoded "Always-Good" Evolution:** Mutations follow real molecular rules (synonymous silence, Grantham missense severity, premature stops, frameshifts, dominant/recessive masking, dominant-negative interference, promoter knockouts, proteotoxicity burden). Natural selection alone prunes failures and amplifies adaptive variants under finite energy constraints.
5. **100% Headless & Co-located Shadow Docs:** Zero rendering dependencies; every `.hpp`, `.cpp`, and `.json` file is paired with a co-located `.md` shadow document.

---

## 2. Scientific Genetics Rules Implemented

### 2.1. Standard Genetic Code (`transl_table=1`) & Physicochemical Impact
- **4-Base Alphabet:** `T/U (0)`, `C (1)` *(pyrimidines)*; `A (2)`, `G (3)` *(purines)*.
  - Watson–Crick complement: `b ^ 2` (`A<->T/U` = `2` H-bonds, `C<->G` = `3` H-bonds for GC thermal stability).
  - Transition (`b ^ 1`): within chemical class (`A<->G`, `C<->T/U`).
  - Transversion (`b ^ 2`, `b ^ 3`): across chemical classes (purine $\leftrightarrow$ pyrimidine).
- **64-Codon Triplet Table:** `61` sense codons encoding the `20` standard amino acids, `3` stop codons (`UAA`, `UAG`, `UGA`), canonical start codon (`AUG` / Met, with optional rare initiators `GUG`/`UUG`).
- **Grantham (1974) Distance:** Quantifies amino-acid substitution impact from side-chain composition $c$ (`GRAR740101`), polarity $p$ (`GRAR740102`), and molecular volume $v$ (`GRAR740103`):
  $$D_{ij} = \rho \sqrt{\alpha(c_i - c_j)^2 + \beta(p_i - p_j)^2 + \gamma(v_i - v_j)^2}$$
  with $\alpha = 1.833$, $\beta = 0.1018$, $\gamma = 0.000399$, $\rho = 50.723$.
- **Point Mutation Classification:** `None`, `Silent` (synonymous / wobble), `ConservativeMissense` ($D \le 50$), `ModerateMissense` ($50 < D \le 100$), `RadicalMissense` ($D > 100$), `Nonsense`, `StopLoss`, and `StartLoss`.

### 2.2. Diploid Genomes, ORFs, Epistasis & Imperfections
- **Ploidy:** Supports haploid proto-cells (`ploidy = 1`, RNA-world abiogenesis) and diploid organisms (`ploidy = 2`, paired homologous chromosomes `strandA` / `strandB`).
- **Cis-Regulatory Promoter & ORF Translation:** Matches 6-bp `TATAAA` promoter consensus, checks canonical `ATG` start codon (`StartLoss`), and translates in-frame triplets until `TAA`/`TAG`/`TGA` stop (`StopLoss` if absent). Full CDS spans `(referenceCodingCodons + 2) * 3` bases (Start + body + Stop).
- **Core 7-Gene Architecture:** `MetabolicEnzyme` *(essential)*, `PolymeraseProofreading`, `MismatchRepair`, `MembraneStability` *(essential)*, `ChemotaxisSensor`, `RegulatoryFactor` *(trans-acting epistatic modulator)*, and `ThermalStressTolerance` *(Hsp90-like chaperone buffering)*.
- **Failure Modes:** Frameshift scrambling (taking precedence over downstream stop-loss), premature stop truncation + dominant-negative poisoning (`33%–75%` intact), recessive deleterious masking (`geneticLoad`), promoter weakening/silencing, misfolded proteotoxicity burden, and essential-gene lethality.

### 2.3. Three-Tier Replication Fidelity, Mutation Spectrum & DNA Repair
$$\mu_{\text{eff}} = \mu_{\text{base}} \cdot \left(1 - a_{\text{proof}}(1 - r_{\text{proof}})\right) \cdot \left(1 - a_{\text{MMR}}(1 - r_{\text{MMR}})\right)$$
- **Spectrum:** Point substitutions with transition/transversion bias ($\kappa = 4.0 \implies \text{Ti}/\text{Tv} \approx 2.0$) and oxidative `8-oxoG` (`G -> T` / `C -> A`) skew, 1–3 bp indels (`frameshift` vs. `in-frame`), and structural mutations (paralog gene duplication, disjoint gene deletion, double-stranded reverse-complement segment inversion).
- **Thermal/Oxidative DNA Damage:** Coupled directly to Layer 2 `ThermalField` local temperature and scaled by GC-content H-bond stability ($0.70 + 0.60 \cdot \text{GC}$), with ATP-costing MMR repair or permanent `C -> T` / `G -> T` substitution fixation and senescence collapse at `25` unrepaired lesions.
- **Meiosis, Crossing-Over & HGT:** Gene-block homologous recombination (`formGamete`) mitigates Muller's Ratchet without splitting genes across indel-shifted homologs; `horizontalGeneTransfer` transfers intact gene blocks between neighboring cells.

### 2.4. Finite Metabolism, Biomass Recycling & Abiogenesis Bridge
- Finite `NutrientField` (composing Layer 1 `FieldGrid<Real>`) diffuses with CFL auto-substepping ($r_{\text{sub}} \le 0.125 < 1/6$) and carrying-capacity-capped influx.
- Living cells pay basal upkeep + per-base genome maintenance + proteotoxicity + DNA repair + `10%` thermodynamic reproduction synthesis dissipation. Dead cells recycle `biomass + energyStore` back into `NutrientField`.
- `MetabolismSystem::tryAbiogenesis()` inspects Layer 2 `BondSystem::analyzeMolecules()` inside habitable thermal zones (`[0.05, thermalDenaturationTemp]`) to nucleate suboptimal haploid RNA-world protocells.

---

## 3. Locked Directory Structure (End of Phase 3)

```text
Demiurge/
├── CMakeLists.txt / .md                     # Updated with all Layer 3 verification suites
├── README.md
├── UNIVERSE_MASTER_BLUEPRINT.md
├── PHASE_0_CORE.md                          # Layer 0 — LOCKED (900,228 checks)
├── PHASE_1_PHYSICS.md                       # Layer 1 — LOCKED (544,680 checks)
├── PHASE_2_CHEMISTRY.md                     # Layer 2 — LOCKED (238,473 checks)
├── PHASE_3_BIOLOGY.md                       # Layer 3 — LOCKED (45,886 checks; 1,729,267 total)
├── config/
│   ├── universe_constants.json / .md        # Layer 1 — LOCKED
│   ├── chemistry_constants.json / .md       # Layer 2 — LOCKED
│   └── biology_constants.json / .md         # [3.1 - LOCKED]
├── snapshots/
└── engine/
    ├── include/demiurge/
    │   ├── core/                            # Layer 0 — LOCKED (Zero edits)
    │   ├── physics/                         # Layer 1 — LOCKED (Zero edits)
    │   ├── chemistry/                       # Layer 2 — LOCKED (Zero edits)
    │   └── biology/                         # Layer 3 — LOCKED (Composition over Layers 0–2)
    │       ├── BiologyConstants.hpp / .md   # [3.1 - LOCKED] 168B constants & JSON loader
    │       ├── GeneticCode.hpp / .md        # [3.1 - LOCKED] NCBI 64-codon & 32B Grantham table
    │       ├── Genome.hpp / .md             # [3.2 - LOCKED] 48B GeneLocus, 88B Phenotype & Genome
    │       ├── GeneExpression.hpp / .md     # [3.2 - LOCKED] ORF, frameshift, dominance & epistasis
    │       ├── MutationEngine.hpp / .md     # [3.3 - LOCKED] 160B MutationLedger, repair & meiosis
    │       ├── NutrientField.hpp / .md      # [3.4 - LOCKED] Finite 3D CFL-safe resource grid
    │       ├── CellEntity.hpp / .md         # [3.4 - LOCKED] 128B CellMeta & DeathCause
    │       ├── MetabolismSystem.hpp / .md   # [3.4 - LOCKED] Ecology, recycling & abiogenesis
    │       ├── BiologyWorld.hpp / .md       # [3.5 - LOCKED] Composite world & 288B telemetry
    │       ├── BiologySerializer.hpp / .md  # [3.5 - LOCKED] DMGBIO v4 serializer & streaming hash
    │       └── BiologySystem.hpp / .md      # [3.5 - LOCKED] Unified Layers 0–3 driver
    ├── src/
    │   └── main.cpp / .md                   # Headless Layers 0–3 ecosystem demo
    └── tests/
        ├── TestHarness.hpp / .md
        ├── test_main.cpp / .md
        ├── core/                            # Layer 0 tests — LOCKED
        ├── physics/                         # Layer 1 tests — LOCKED
        ├── chemistry/                       # Layer 2 tests — LOCKED
        └── biology/                         # Layer 3 tests — LOCKED
            ├── BiologyTests.hpp / .md
            ├── TestBiologyConfig.cpp / .md      # [3.1] 278 checks
            ├── TestGeneExpression.cpp / .md     # [3.2] 63 checks
            ├── TestMutationEngine.cpp / .md     # [3.3] 42,466 checks
            ├── TestMetabolism.cpp / .md         # [3.4] 259 checks
            ├── TestBiologyWorld.cpp / .md       # [3.5] 2,236 checks
            └── TestPhase3ExitGate.cpp / .md     # [3.6] 584 checks
```

---

## 4. Binary Snapshot Specification (`DMGBIO` v4)

Preserves `DMRGSNAP` v1 (Layer 0), `DMGWRLD` v2 (Layer 1), and `DMGCHEM` v3 (Layer 2) untouched:
- **`BiologySnapshotHeader` (`64` bytes, `alignof == 8`, zero padding):** `magic[8]` (`"DMGBIO\0\0"`), `formatVersion` (`4`), `compressionFlags` (`0`), `chemistryBlobSize`, `cellCount`, `nutrientNodeCount`, `cellPayloadSize`, `payloadSize`, and `payloadHash` (streaming FNV-1a 64-bit).
- **Canonical Payload Sections:**
  1. Embedded Layer 2 `DMGCHEM` v3 blob (reusing `ChemistrySerializer` verbatim).
  2. Fixed Layer 3 metadata prefix (`560` bytes): `BiologyConstants` (`168B`) + `EvolutionTelemetry` (`288B`) + `NutrientFieldWireMeta` (`72B`) + `nextCellId` (`8B`) + `nextLineageId` (`8B`) + `abiogenesisProbability` (`8B`) + `enableAbiogenesis` + `7` zero bytes (`8B`).
  3. Contiguous `NutrientField` node array (`8B * nutrientNodeCount`).
  4. Variable-length `CellEntity` records (`CellMeta` `128B` + `PhenotypeProfile` `88B` + `CellGenomeWireHeader` `24B` + `strandA` / `strandB` bases and loci).

---

## 5. Completed Atomic Subtasks & Verified Results

### [x] Subtask 3.1 — Biology Constants, External Config & Real Genetic Code — `278 checks, 0 failures`
- Delivered 168-byte zero-padding `BiologyConstants`, 28-key transactional RFC 8259 JSON loader (`config/biology_constants.json`), and `GeneticCode` implementing exact NCBI `transl_table=1` and 32-byte Grantham (1974) physicochemical properties. Verified `4000x` double-knockout fidelity scaling, published Grantham benchmarks, and `> 90%` synonymous 3rd-position wobble transitions.

### [x] Subtask 3.2 — Diploid Genomes, ORF Translation, Dominance & Failure Modes — `63 checks, 0 failures`
- Delivered 48-byte `GeneLocus`, 88-byte `PhenotypeProfile`, `Chromosome`, `Genome`, and `GeneExpression`. Verified bit-identical synonymous silence, conservative vs. radical missense, nonsense truncation, `StartLoss`, `StopLoss`, promoter silencing, frameshift scrambling (prioritized over downstream stop-loss) vs. in-frame codon deletion, recessive carrier `geneticLoad`, dominant-negative poisoning, pleiotropic `RegulatoryFactor` epistasis, Hsp90-like chaperone buffering, and codominant blending.

### [x] Subtask 3.3 — Mutation Spectrum, Three-Tier Repair, Thermal Damage & Recombination — `42,466 checks, 0 failures`
- Delivered 160-byte `MutationLedger` and `MutationEngine` (full `(referenceCodingCodons + 2) * 3` CDS slicing). Verified $\text{Ti}/\text{Tv} \approx 2.0$ at $\kappa = 4.0$, oxidative `G -> T` skew, proofreading/MMR knockout meltdown, indel/duplication/deletion/inversion validity over `400` rounds, GC-content thermal stability, ATP-costing DNA repair, Mendelian `Aa x Aa` ~25% recessive lethality, Muller's Ratchet rescue via crossing-over, HGT, and bit-for-bit determinism.

### [x] Subtask 3.4 — Finite `NutrientField`, `CellEntity`, Metabolism & Abiogenesis Bridge — `259 checks, 0 failures`
- Delivered `NutrientField`, 128-byte `CellMeta` + `CellEntity`, and `MetabolismSystem`. Verified CFL-safe diffusion conservation, chemotaxis polarity, exact `0.0` empty-node harvesting, carrying-capacity influx capping, starvation biomass recycling conservation, acute `ThermalLysis`, `Senescence`, `DnaDamageCollapse`, diploid mating / asexual mitosis respecting `maxCells`, and Layer 2 molecule-to-protocell abiogenesis inside the habitable thermal window.

### [x] Subtask 3.5 — `BiologyWorld`, `DMGBIO` v4 Serializer & `BiologySystem` — `2,236 checks, 0 failures`
- Delivered composite `BiologyWorld` (`288B` `EvolutionTelemetry`), `BiologySerializer` (`DMGBIO` v4 with streaming FNV-1a hash, OOM guards, atomic `.tmp` + `rename`, and transactional rollback), `BiologySystem`, and headless Layers 0–3 demo in `engine/src/main.cpp`. Verified single-byte corruption rollback, live evolution Keyframe rewind, SSD hibernation equivalence, and Lucifer real-time (`pause` + `2.0x`) parity.

### [x] Subtask 3.6 — Phase 3 Mandatory Exit Gate — `584 checks, 0 failures`
- **All 6 Exit Gate Criteria Passed:**
  1. **Genetic Code Error Minimization:** Real NCBI `transl_table=1` produced `< 70%` of the mean single-base Grantham disruption of `200` shuffled genetic codes, outperforming `>= 99%` of random permutations.
  2. **Deleterious Reality, Eigen Error Catastrophe & Muller's Ratchet:** Verified Mendelian ~25% recessive lethal segregation (`Aa x Aa`), `> 20x` mutation surge and lineage meltdown on DNA-repair knockout (`>= 90%` healthy survivors vs. `<= 5/40` mutator survivors), and rescue of double-mutant homologs via crossing-over.
  3. **Multi-Generation Natural Selection (Blueprint Mandatory):** Suboptimal haploid founders in a finite carrying-capacity `NutrientField` with lifespan turnover increased `meanMetabolicEfficiency` by `> 30%` purely through random mutation, lethal mutation culling, senescence, and competition.
  4. **Abiogenesis, Thermal Lysis & Biomass Recycling:** Starting from `0` cells, a 4-atom Layer 2 molecule nucleated a haploid RNA-world protocell inside the habitable window, which lysed under heat shock (`ThermalLysis`) and recycled biomass into `NutrientField`.
  5. **Determinism, `DMGBIO` v4 Hibernation, Time Travel & Multiverse Forking:** Bit-for-bit clone equality, mid-evolution SSD hibernate/wake equivalence, Keyframe rewind to evicted tick `91`, and radiation-burst divergence in Reality B with Prime untouched.
  6. **Config-Driven Biology Tuning:** Verified external `biology_constants.json` overrides deterministically toggle evolution and scale mutagenesis with zero C++ recompilation.

---

## 6. Build & Verification Gate

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure --verbose
```