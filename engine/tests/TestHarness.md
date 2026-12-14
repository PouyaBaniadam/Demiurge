# TestHarness (`TestHarness.hpp`)

## Overview
Shared header-only verification framework used by all unit and integration test suites across **Demiurge**.

## Components
- **`REQUIRE(cond)`:** Always-active assertion macro that increments shared inline counters (`gTotalChecks`, `gFailedChecks`) and prints up to `20` failure diagnostics. Never disabled by `-DNDEBUG`.
- **`runSuite(name, fn)`:** Executes a test suite and prints its isolated `[PASS]`/`[FAIL]` status and check count delta.
- **`isRelativelyClose(a, b, relTol)`:** Scale-aware floating-point comparison rejecting `NaN` and `Infinity`.
- **`computeChiSquared(counts, totalSamples)`:** Computes the $\chi^2$ statistic for uniformity verification.
- **`resolveTestSnapshotDir()`:** Returns `snapshots/` when run from the repository root, or the OS temporary directory when invoked from out-of-source build folders (e.g., CLion `cmake-build-*`).
