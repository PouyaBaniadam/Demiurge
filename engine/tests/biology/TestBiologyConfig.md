# TestBiologyConfig (`TestBiologyConfig.cpp`)

## Overview
Strict verification suite for **Subtask 3.1 (`BiologyConstants.hpp`, `config/biology_constants.json`, `GeneticCode.hpp`)**.

## Verified Invariants
- **Binary ABI Contracts (`static_assert`):** Guarantees `sizeof(BiologyConstants) == 168`, `sizeof(AminoAcidProperties) == 32`, trivial copyability, standard layout, and zero implicit padding leakage across `0xAA` memory.
- **Three-Tier Fidelity Scaling:** Verifies `200x` error spike when proofreading fails, `20x` spike when MMR fails, and `4000x` collapse on double knockout.
- **Transactional JSON Loading:** Parses all 28 keys, supports partial overrides, loads `config/biology_constants.json`, and rolls back cleanly on all syntax/type/unknown/duplicate/bounds errors.
- **NCBI Standard Genetic Code (`transl_table=1`):** Exact 64-codon match against `"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"`, degeneracy counts, Watson–Crick pairing, GC H-bonds (`3` vs. `2`), and transition/transversion algebra.
- **Grantham (1974) & Wobble Error Minimization:** Verifies published distance benchmarks (`Ser-Phe ≈ 154.8`, `Ser-Thr ≈ 57.8`, `Leu-Ile < 6`, `Cys-Trp > 213`, sickle-cell `Glu-Val > 120`), mutation severity classes, and proves 3rd-position wobble transitions are `> 90%` synonymous with `< 40%` of the mean physicochemical disruption of positions 1 and 2.