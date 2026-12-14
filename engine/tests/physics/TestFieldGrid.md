# TestFieldGrid (`TestFieldGrid.cpp`)

## Overview
Strict verification suite for **Subtask 1.3b (`FieldInterface.hpp` & `FieldGrid.hpp`)** executing `7,292` checks.

## Verified Invariants
- **Exact Trilinear Reconstruction:** 2,000 random interior + upper-corner queries across negative-to-positive coordinates for both `FieldGrid<Real>` and `FieldGrid<Vec3>`.
- **Conservative `splat()`:** 1,500 randomized scalar/vector depositions conserving exact global sum while rejecting out-of-bounds and `NaN` inputs.
- **Vacuum Safety & Pluggable `IField`:** Out-of-bounds/NaN queries return zero safely; `VectorGridField` injects charge-coupled and mass-coupled forces onto dynamic particles while skipping `kStatic` and `kFrozen` entities.
