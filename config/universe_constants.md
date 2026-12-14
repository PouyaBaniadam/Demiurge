# Universe Constants Configuration (`universe_constants.json`)

## Overview
External runtime configuration for Layer 1 fundamental physical constants and force toggles. Keeps physical tuning decoupled from C++ simulation logic so emergent chemistry and orbital dynamics can be adjusted without recompiling the engine.

## Parameters
- **`gravitationalConstant` ($G \ge 0$):** Long-range gravitational coupling strength.
- **`coulombConstant` ($k_e \ge 0$):** Electrostatic charge coupling strength.
- **`speedOfLight` ($c > 0$):** Universal maximum particle speed.
- **`gravitySoftening` / `coulombSoftening` ($\epsilon > 0$):** Plummer softening lengths preventing $1/r^2$ singularities as $r \to 0$.
- **`ljEpsilon` ($\varepsilon \ge 0$), `ljSigma` ($\sigma > 0$):** Lennard-Jones potential well depth and equilibrium length scale.
- **`ljCutoffRadius` ($r_{\text{cut}} > r_{\min}$), `ljMinClampRadius` ($r_{\min} > 0$):** Short-range cutoff and anti-explosion core clamp radius.
- **`spatialCellSize` ($h > 0$):** Cell edge length for the $O(N)$ `SpatialHashGrid` (typically $\ge r_{\text{cut}}$).
- **`enableGravity`, `enableElectromagnetism`, `enableLennardJones`, `enableSpeedLimit`:** Independent boolean toggles for isolating physics laws.
