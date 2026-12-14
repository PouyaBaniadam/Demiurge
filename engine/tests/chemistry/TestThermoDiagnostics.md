# TestThermoDiagnostics (`TestThermoDiagnostics.cpp`)

## Overview
Strict verification suite for **Subtask 2.4 (`ThermodynamicsDiagnostics.hpp`)**.

## Verified Invariants
- **Energy Decomposition & First-Law Audit:** Analytical checks on kinetic, LJ, Morse bond, `SoftBoxWallField`, and `ThermalField` energy components, configurable-$k_B$ kinetic temperature, and open-system First-Law residuals.
- **Spatial Phase Order Parameters:** Exact verification of $3 \times 3 \times 3$ crystal lattice coordination ($\bar{z} = 4.0$, $z_{\max} = 6$, `54` pairs, $R_g = \sqrt{2}$), dilute gas separation ($\bar{z} = 0$, `27` clusters), and dual-droplet cluster partitioning.
- **Rigid-Motion-Invariant Mobility:** Proves `comCorrectedMsd == 0` under rigid translation, `neighborRetentionFraction == 1.0` and `rmsPairDistanceDrift == 0` under rigid 90-degree rotation + translation + permuted pool order, and high drift/low retention under liquid-like rearrangement.
- **Spatial Shannon Entropy:** Exact $H = 0$ for concentrated packing and $H = \ln(64)$ (`normalizedEntropy == 1.0`) for uniform 64-cell dispersion, plus safe rejection of invalid bounds/bins.
