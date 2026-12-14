# Test Runner Entry Point (`test_main.cpp`)

## Overview
Orchestrates all layer test suites for the `demiurge_tests` executable and exits with `EXIT_SUCCESS` only when `gFailedChecks == 0`. Future layers (Layer 1 physics, Layer 2 chemistry, etc.) register their suite runners here.
