# TestMetabolism (`TestMetabolism.cpp`)

## Overview
Strict verification suite for **Subtask 3.4 (`NutrientField.hpp`, `CellEntity.hpp`, `MetabolismSystem.hpp`)**.

## Verified Invariants
- **Binary ABI & Resource Field:** `sizeof(CellMeta) == 128` over `0xAA` memory; CFL-safe `NutrientField` diffusion conservation, gradient chemotaxis polarity, non-negative transactional `harvest()`, and carrying-capacity `applyInflux()`.
- **Closed Matter & Energy Conservation:** Proves starved cell burns maintenance down to zero, dies with `DeathCause::Starvation`, and recycles exact biomass back into `NutrientField` (`initial == final + spent`).
- **Real Mortality Modes:** Verifies acute `ThermalLysis` in hot zones, `Senescence` at `maxCellLifespanTicks`, and `DnaDamageCollapse` on unrepaired lesion overflow.
- **Reproduction & Abiogenesis Bridge:** Verifies diploid sexual mating (`generation == 1`, dual parentage, `10%` dissipation), asexual mitosis respecting `maxCells`, and Layer 2 molecule-to-protocell abiogenesis strictly inside the habitable thermal Goldilocks window.