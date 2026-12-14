# TestStateSerializer (`TestStateSerializer.cpp`)

## Overview
Strict verification suite for **Subtask 0.4 (`UniverseState.hpp` & `StateSerializer.hpp`)** executing `2,086` checks.

## Verified Invariants
- 104-byte `UniverseState`, 24-byte `SnapshotHeader`, and 128-byte total serialized binary layout contracts.
- Semantic validation (`isValid()`), FNV-1a hash sensitivity, 1,024-bit exhaustive single-bit-flip torture test, adversarial framing/forged payload rejection, and atomic disk persistence with rollback safety.
