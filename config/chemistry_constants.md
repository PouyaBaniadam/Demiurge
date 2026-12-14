# Chemistry & Thermodynamics Constants (`chemistry_constants.json`)

## Overview
External runtime configuration for Layer 2 thermodynamics, heat diffusion, reactive covalent bonding, and statistical phase diagnostics. Kept strictly separate from `config/universe_constants.json` to preserve Layer 1 Zero-Rewrite isolation.

## Parameters
- **`boltzmannConstant` ($k_B > 0$):** Conversion constant relating kinetic energy to absolute temperature.
- **`thermalDiffusivity` ($\alpha \ge 0$):** Continuum heat diffusion coefficient in $\frac{\partial T}{\partial t} = \alpha \nabla^2 T$.
- **`thermalHeatCapacity` ($C_{\text{node}} > 0$):** Effective heat capacity per `ThermalField` grid node.
- **`thermalCouplingRate` ($\gamma \ge 0$):** Ornstein–Uhlenbeck relaxation rate between particles and `ThermalField`.
- **`ambientTemperature` ($T_{\text{amb}} \ge 0$):** Fixed boundary temperature used by `DirichletFixedAmbient` mode.
- **`maxFormationEnergyRatio` ($> 0$):** Upper cap on $E_{\text{rel}} / D_e$ preventing relativistic fly-by sticking.
- **`reactionSpatialCellSize` ($> 0$):** Spatial hash cell size for reactive candidate discovery.
- **`wallStiffness` ($k_w > 0$):** Harmonic stiffness of the $C^1$ `SoftBoxWallField` confining reactor boundary.
- **`coordinationRadius` ($r_{\text{coord}} > 0$):** First-shell neighbor radius used for coordination number $\bar{z}$ and cluster metrics.
- **`entropyTemperatureFloor` ($T_{\text{floor}} > 0$):** Positive floor preventing $\ln(0)$ in thermal field entropy calculations.
- **`maxDiffusionSubsteps` (`1..1024`):** Maximum automatic CFL sub-steps allowed per tick during explicit 3D heat diffusion.
- **`maxBondsPerTick` ($\ge 1$):** Safety upper bound on new covalent bonds committed in a single tick.
- **`enableChemistry`, `enableThermodynamics`, `enableExothermicHeat`, `enableTwoWayThermalCoupling`, `allowStaticBonding`:** Independent boolean toggles for isolating emergent chemistry and thermodynamic mechanisms.
