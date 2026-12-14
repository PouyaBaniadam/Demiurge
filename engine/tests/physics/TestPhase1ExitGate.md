# TestPhase1ExitGate (`TestPhase1ExitGate.cpp`)

## Overview
Mandatory end-to-end exit gate suite locking **Layer 1 (Subtask 1.6)** before Phase 2 (Thermodynamics & Emergent Chemistry) begins, executing `1,346` high-value integration assertions.

## Verified Exit Gate Criteria
1. **1,000,000-Tick Energy & Momentum Conservation:** Runs a strongly eccentric ($e = 0.5$) 2-body Kepler orbit for `1,000,000` ticks and a 6-body Gravity + Coulomb + Shifted-Force LJ cluster for `25,000` ticks, confirming relative mechanical energy drift stays strictly within `±0.01%` (`<= 1e-4`) and linear/angular momenta stay conserved within `1e-10`.
2. **High-Density No-Explosion Torture:** Simulates 20 particles stacked at exact `(0, 0, 0)` plus 100 near-light-speed inward-imploding charged particles inside a `0.6`-radius sphere over `200` ticks, verifying zero `NaN`, zero `Infinity`, and zero violations of $|\vec{v}| \le c$.
3. **Chaotic N-Body Determinism & SSD Hibernation:** Proves a 40-particle Gravity + Coulomb + `SpatialHashGrid` LJ universe hibernated at tick `200` to `DMGWRLD` v2 on SSD, wiped from RAM, woken, and resumed to tick `400` matches an uninterrupted run bit-for-bit.
4. **Live Time Travel & Multiverse Isolation:** Verifies Keyframe rewind to tick `137`, non-mutating `forkReality()` at tick `200`, and butterfly-effect divergence in Reality B while Prime remains bit-identical to an un-forked control.
5. **Config-Driven Fine-Tuning:** Verifies loading `config/universe_constants.json` and dynamically altering trajectories via external JSON overrides without recompiling C++.
