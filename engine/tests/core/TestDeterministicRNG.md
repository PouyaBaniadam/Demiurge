# TestDeterministicRNG (`TestDeterministicRNG.cpp`)

## Overview
Strict verification suite for **Subtask 0.3 (`DeterministicRNG.hpp`)** executing `560,723` checks.

## Verified Invariants
- 32-byte ABI, xoshiro256++ scrambler formula, anti-dead-state shield (`seed = 0` & `restoreState({0,0,0,0})`).
- Mid-stream binary snapshot restore over dirty `0xAA` memory, 1-bit seed avalanche (~50% Hamming distance), and non-mutating `fork()` / `jump()` / `longJump()` isolation.
- Full `[INT64_MIN, INT64_MAX]` UBSan safety, Chi-squared uniformity across integers, `[0, 1)` reals, and all 8 octants of the 3D unit sphere.
