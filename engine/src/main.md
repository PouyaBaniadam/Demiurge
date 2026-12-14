# Headless Engine Entry Point (`main.cpp`)

## Overview
Minimal headless demonstration entry point for the `demiurge` executable verifying Layers 0–1 end-to-end. Separated from the adversarial verification suite (`engine/tests/`).

## Behavior (Layers 0–1)
1. Loads physical constants from `config/universe_constants.json` when launched from the repository root (falling back to built-in defaults otherwise).
2. Initializes a prime timeline (`branchId = 0`, `dt = 0.002s`) and spawns a deterministic, zero-net-momentum 6-body interacting cluster under Gravity, Coulomb, and Shifted-Force Lennard-Jones.
3. Advances the universe headlessly by `5,000` fixed ticks (`10.00s`), audits finiteness and speed-limit compliance, and prints initial/final mechanical energy, relative energy drift (`~2.8e-7`), kinetic temperature proxy, and the deterministic 64-bit FNV-1a world hash.
