# TestParticlePool (`TestParticlePool.cpp`)

## Overview
Strict verification suite for **Subtask 1.1 (`PhysicsConstants.hpp`, `config/universe_constants.json`, `ParticlePool.hpp`)** executing `51,153` checks.

## Verified Invariants
- **PhysicsConstants ABI & Validation:** 88-byte zero-padding layout over `0xAA` dirty memory, `-0.0` canonicalization, and rejection of negative/zero/non-finite parameters or inverted cutoffs.
- **JSON Loader & Rollback:** Full scientific-notation parsing, partial overrides, external file loading (`config/universe_constants.json`), and transactional rollback on syntax/unknown-key/duplicate-key/type-mismatch/overflow errors.
- **ParticlePool SoA:** Insertion validation (rejecting `kInvalidEntityID`, `NaN`/`Inf`, negative mass, `1e-320` reciprocal overflow, contradictory `kMassless`), `kStatic` `invMass == 0`, `clearForces()`, $O(1)$ `swapRemoveAt()`, duplicate ID detection, and a 50,000-particle allocation/removal stress test under ASan/UBSan.
