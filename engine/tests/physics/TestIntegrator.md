# TestIntegrator (`TestIntegrator.cpp`)

## Overview
Strict verification suite for **Subtask 1.2 (`Integrator.hpp` & `PhysicsDiagnostics.hpp`)** executing `453,028` checks.

## Verified Invariants
- **Newton's 1st Law (Inertia):** 10,000-tick zero-force drift for massive and massless (`kMassless`) particles verifying analytical position, velocity, energy, and momentum conservation.
- **Ballistic Exactness:** 2,560-tick constant-acceleration parabola matching $\vec{x}_0 + \vec{v}_0 T + \frac{1}{2}\vec{a}T^2$ to rounding precision.
- **3D Harmonic Oscillator (Symplectic Proof):** 100,000 ticks confirming bounded energy drift strictly below `1e-4` (0.01%) with zero secular growth and exact angular momentum conservation.
- **Universal Speed Limit ($c$):** Normal and cosmic (`3e200`) velocity clamping with direction preservation, `1e12` impulse capping, and pre/post-step superluminal audit detection.
- **Lucifer Time Controls:** Simultaneous `localTimeFactor = 0.0`, `0.25`, `1.0`, `2.0`, `kFrozen` (preserving acceleration), and `kStatic` immovable anchors.
- **Diagnostics & Adversarial Errors:** Analytical verification of $K$, $T_{\text{kin}}$, $\vec{P}$, $\vec{L}$, center of mass, plus rejection of broken pools, invalid constants, `NaN` forces, and `1e308` overflows.
