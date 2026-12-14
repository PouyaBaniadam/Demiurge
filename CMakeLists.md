# Root Build Configuration (`CMakeLists.txt`)

## Overview
Configures the C++20 build system for the **Demiurge** monorepo, integrating seamlessly with CLion, CLI CMake builds, and `ctest`.

## Targets
- **`demiurge_core` (`INTERFACE`):** Exposes `engine/include` and enforces ISO C++20 (`CMAKE_CXX_EXTENSIONS OFF`).
- **`demiurge_strict_flags` (`INTERFACE`):** Enforces `-Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror` plus optional AddressSanitizer/UndefinedBehaviorSanitizer (`DEMIURGE_ENABLE_SANITIZERS`, enabled by default on GCC/Clang).
- **`demiurge` (Executable):** Headless simulation engine entry point (`engine/src/main.cpp`).
- **`demiurge_tests` (Executable):** Modular adversarial verification suite (`engine/tests/`). Explicitly defines `NDEBUG` to verify `REQUIRE()` assertions are never stripped in Release builds.

## CLI Build & Test
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure