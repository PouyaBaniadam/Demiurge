# TestThermodynamics (`TestThermodynamics.cpp`)

## Overview
Strict verification suite for **Subtask 2.3 (`ThermalBoundary.hpp`, `ThermalField.hpp`, `EnergySource.hpp`)**.

## Verified Invariants
- **Binary ABI Contracts:** `sizeof(ThermalBoundary) == 64`, `sizeof(EnergySource) == 128`, zero implicit padding across `0xAA` memory.
- **`SoftBoxWallField` Conservation:** 3D central-difference $\vec{F} = -\nabla U_{\text{wall}}$ across interior, faces, edges, and corners, plus 10,000-tick symplectic Velocity Verlet bounce conservation ($\le 10^{-4}$).
- **3D Heat Diffusion, CFL & Second Law:** Exact $E_{\text{thermal}}$ conservation and per-tick monotonic entropy growth under `NeumannInsulated`, automatic CFL sub-stepping stability at $r = 1.2 \gg 1/6$, `SubstepLimitExceeded` rollback, and exact boundary flux accounting under `DirichletFixedAmbient`.
- **Stateless Gaussian & Conservative Coupling:** 30,000-sample normality/determinism check, exact `(K + E_thermal)` conservation in `TwoWayConservative` mode near $T \to 0$, equipartition convergence ($T_{\text{kin}} \to T_{\text{field}}$), and `kFrozen`/`kStatic`/`kMassless`/`localTimeFactor == 0` immunity.
- **Energy Sources & Thermal Gradient:** Exact `PointThermalEmitter` injection/clamped extraction, depth-attenuated `DirectionalRadiation`, and a 300-tick steady-state monotonic 3D thermal gradient with exact First-Law energy balance.
