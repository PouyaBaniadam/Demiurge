# TestChemistryConfig (`TestChemistryConfig.cpp`)

## Overview
Strict verification suite for **Subtask 2.1 (`ChemistryConstants.hpp`, `config/chemistry_constants.json`, `SpeciesTable.hpp`)**.

## Verified Invariants
- **Binary ABI Contracts (`static_assert`):** Guarantees `sizeof(ChemistryConstants) == 96`, `sizeof(SpeciesDefinition) == 40`, `sizeof(BondRule) == 64`, `sizeof(SpeciesTable) == 17032`, trivial copyability, standard layout, and zero implicit padding leakage across `0xAA`-filled memory.
- **Transactional JSON Loading:** Verifies full scientific-notation parsing, integer vs. floating-point type discrimination, partial overrides, external `config/chemistry_constants.json` loading, and rollback safety across all syntax/key/type/value errors.
- **Species & Symmetric Bond Matrix:** Verifies `createPrebioticDefaults()`, `-0.0` canonicalization, symmetric rule storage, hysteresis ordering ($0 < r_{\min} < r_0 < r_{\text{form}} < r_{\text{break}}$), Morse `exp()` overflow immunity, zero-valence bond clearing, and direct structural tamper detection.
