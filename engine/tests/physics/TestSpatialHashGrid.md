# TestSpatialHashGrid (`TestSpatialHashGrid.cpp`)

## Overview
Strict verification suite for **Subtask 1.4 (`SpatialHashGrid.hpp`)** executing `27,202` checks.

## Verified Invariants
- **Exact Brute-Force Equivalence:** Across 800 randomized 3D particles (negative/positive space, dense origin cluster, exact cell boundaries, and coincident overlaps), proves every pair within `r_cut` is visited **exactly once** (both at `stencilRadius = 1` and `stencilRadius = 2`) and matches brute-force LJ forces within `1e-12` relative error.
- **Determinism & Zero Steady-State Allocations:** Verifies identical pair emission sequences, bit-for-bit identical force arrays (`std::memcmp == 0`), and unchanged buffer pointers/capacities across 25 consecutive rebuilds.
- **Edge Cases & Safety:** Tests unbuilt grid, empty/single pools, 50 fully stacked particles (`1,225` pairs), cosmic coordinates (`±1e25`) under UBSan, negative floor symmetry, and all invalid-parameter rejections.
- **5,000-Particle Scaling Pass:** Verifies $O(N)$ LJ evaluation and Newton's 3rd Law net-zero internal force across 5,000 particles.
