# TestBondSystem (`TestBondSystem.cpp`)

## Overview
Strict verification suite for **Subtask 2.2 (`BondGraph.hpp` & `BondSystem.hpp`)**.

## Verified Invariants
- **Binary ABI & Canonical Ordering:** `sizeof(ChemicalBond) == 80`, zero implicit padding over `0xAA` memory, strict `(entityA, entityB)` ordering, transactional duplicate/self-bond/overflow rejection, and tamper detection.
- **$C^1$-Smooth Morse Conservative Proof:** 3D central-difference $\vec{F} = -\nabla V_{\text{SM}}$ across 10 radii, exact zero force/potential at $r_{\text{break}}$, $C^1$ continuity across $r_{\min}$, singularity immunity at $r = 0$ / $10^{-15}$, and Newton's 3rd Law net-zero internal force and torque.
- **Symplectic Dimer Stability:** 20,000-tick Velocity Verlet oscillation of an additive LJ + Morse dimer maintaining mechanical energy drift $\le 10^{-4}$ and momentum conservation within `1e-10`.
- **Valence, Kinetics & Permutation Invariance:** 1 C + 10 H + 1 Inert forms strictly $CH_4$ (4 closest Hydrogens), matches bit-for-bit across reversed/permuted `ParticlePool`s, verifies exothermic heat $Q_{\text{exo}} = -V_{\text{SM}}(r)$, activation energy $E_a$, hypervelocity cap, `kFrozen`/`kLocked` semantics, and orphan pruning.
- **Molecular Topology Analyzer:** Verifies connected components, free monomers, center-of-mass kinematics, cycle detection (`C3` ring vs. `C3` chain), and `EntityID`-independent `topologyHash` equivalence across distinct $H_2O$ molecules.
