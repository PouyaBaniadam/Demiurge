# TestVec3 (`TestVec3.cpp`)

## Overview
Strict verification suite for **Subtask 0.1 (`Types.hpp` & `Vec3.hpp`)** executing `130,041` checks.

## Verified Invariants
- Compile-time 24-byte layout, offsets (`0, 8, 16`), trivial copyability, and `constexpr` operations.
- Raw `memcpy`/`memcmp` binary snapshot round-trip and full arithmetic/compound operator coverage.
- Right-hand cross-product basis, `+0.0`/`-0.0` safety, atomic (`1e-10`) to extreme (`1e-200` / `1e200`) scaling stability, and explicit `NaN`/`Infinity` detection.
- 10,000 deterministic vector-triple fuzz tests checking Cauchy-Schwarz, orthogonality, Lagrange's identity, and Jacobi's identity.
