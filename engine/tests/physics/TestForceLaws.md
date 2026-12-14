# TestForceLaws (`TestForceLaws.cpp`)

## Overview
Strict verification suite for **Subtask 1.3a (`ForceLaws.hpp`)** executing `277` checks.

## Verified Invariants
- **Numerical Gradient Proof ($\vec{F} = -\nabla U$):** Central-difference 3D gradient checks across 10 radii (core, $r_{\min}$, equilibrium, near-$r_{\text{cut}}$, and beyond $r_{\text{cut}}$) for Gravity, Coulomb (attractive/repulsive), and Shifted-Force Lennard-Jones.
- **$C^1$ Continuity:** Exact zero potential/force at $r_{\text{cut}}$ and smooth potential/force continuity across $r_{\min}$.
- **Singularity & Third-Law Proof:** Finite zero force at $r = 0$, bounded force at $r = 10^{-15}$, exact charge signs, and zero net internal force and torque across a 41-particle system including coincident overlapping particles.
