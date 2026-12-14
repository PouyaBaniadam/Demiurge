# Headless Engine Entry Point (`main.cpp`)

## Overview
Minimal headless demonstration entry point for the `demiurge` executable verifying Layers 0–2 end-to-end. Separated cleanly from the adversarial verification suite (`engine/tests/`).

## Behavior (Layers 0–2)
1. Loads tunable constants from `config/universe_constants.json` and `config/chemistry_constants.json` when launched from the repository root (falling back safely to built-in defaults otherwise).
2. Initializes a prime timeline (`branchId = 0`, `dt = 0.005s`) with a `SoftBoxWallField` confining reactor, a `5x5x5` `ThermalField`, a central `PointThermalEmitter`, and a deterministic 16-atom prebiotic mixture (`C`, `O`, `N`, `H`, `Inert`).
3. Steps headlessly for `1,000` ticks (`5.00s`) and prints active covalent bonds, molecular census, reaction counts, kinetic/field temperatures, First-Law energy audit residual, and the deterministic `DMGCHEM` v3 FNV-1a 64-bit world hash.
