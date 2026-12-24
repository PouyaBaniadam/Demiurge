# Headless Engine Entry Point (`main.cpp`)

## Overview
Minimal headless demonstration entry point for the `demiurge` executable verifying Layers 0–3 end-to-end. Separated cleanly from the adversarial verification suite (`engine/tests/`).

## Behavior (Layers 0–3)
1. Loads tunable constants from `config/universe_constants.json`, `config/chemistry_constants.json`, and `config/biology_constants.json` when launched from the repository root (falling back cleanly to built-in defaults).
2. Initializes a prime timeline (`branchId = 0`, `dt = 0.005s`) with a `SoftBoxWallField` confining box, `5x5x5` `ThermalField`, central `PointThermalEmitter`, finite `5x5x5` `NutrientField`, 16 non-overlapping prebiotic atoms (`4x2x2` lattice), and 6 suboptimal diploid founder organisms with abiogenesis enabled.
3. Steps headlessly for `1,200` ticks (`6.00s`) and prints molecular census, living population, asexual/sexual births, abiogenesis count, mutation/repair totals, mean metabolic efficiency, remaining nutrients, and the deterministic `DMGBIO` v4 FNV-1a 64-bit world hash.