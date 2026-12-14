# TestPhase2ExitGate (`TestPhase2ExitGate.cpp`)

## Overview
Mandatory end-to-end exit gate suite locking **Layer 2 (Subtask 2.6)** before Layer 3 (Abiogenesis, Replication & Evolution) begins.

## Verified Exit Gate Criteria
1. **Emergent Phase Transition (Gas $\to$ Liquid Droplet $\to$ Solid Crystal):** Smoothly cools 32 inert van der Waals particles inside a soft confining box via `ThermalField` + `ThermalReservoirBox` across $T^* = 3.0 \to 0.433 \to 0.017$, quantitatively confirming dispersion, droplet condensation, flowing liquid pair drift, and rigid crystal lattice locking (`neighborRetentionFraction >= 0.90`, `rmsPairDistanceDrift < 0.12`) with zero hardcoded phase flags.
2. **Molecular Assembly, Thermal Stability & Dissociation:** Proves spontaneous valence-compliant assembly from a 16-atom `C/O/H` mixture, structural survival of $CH_4 + H_2O$ over `1,500` ticks of mild agitation, closed symplectic energy conservation ($\le 10^{-4}$) over `5,000` ticks, and thermal dissociation at $k_B T > 2 D_e$.
3. **Non-Equilibrium Gradient & Thermodynamic Laws:** Sustains a 3D thermal gradient between a central "Sun" and `DirichletFixedAmbient` cold space with verified First-Law accounting, plus Second-Law spatial Shannon entropy and insulated thermal entropy growth.
4. **High-Energy Reactive Anti-Explosion Torture:** Simulates 60 colliding multi-species particles (10 coincident at `(0,0,0)` + 50 near-$c$) under extreme heating/cooling with zero `NaN`/`Inf`, zero negative temperatures, zero superluminal violations, and zero valence overflows.
5. **Reactive Determinism, `DMGCHEM` v3 Hibernation, Time Travel & Multiverse Forking:** Verifies independent bit-for-bit equality, mid-reaction SSD hibernate/wake equivalence, Keyframe rewind to `firstBondTick - 1` reproducing the exact bond formation event, and thermal butterfly divergence in Reality B with Prime untouched.
6. **Config-Driven Chemistry Fine-Tuning:** Proves external `chemistry_constants.json` overrides deterministically change thermal diffusion and bond formation without recompiling C++.
