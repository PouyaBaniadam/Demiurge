# TestClock (`TestClock.cpp`)

## Overview
Strict verification suite for **Subtask 0.2 (`Clock.hpp`)** executing `196,660` checks.

## Verified Invariants
- 48-byte zero-padding ABI, dirty `0xAA` memory restore, and `-0.0`/`+0.0` canonicalization.
- Adversarial constructor/setter rejection, zero-drift time over 10M ticks, and `UINT64_MAX` overflow protection.
- Lucifer global freeze, speed-preserving pause/resume, smooth `interpolationAlpha()`, local dilation safety, spiral-of-death capping (`timeScale = 1e308`), cross-FPS convergence, and 20,000 randomized fuzz frames.
