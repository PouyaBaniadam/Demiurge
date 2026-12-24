cmake_minimum_required(VERSION 3.20)
project(Demiurge VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(DEMIURGE_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer on GCC/Clang" ON)

# --- Header-Only Core Library (Layers 0+) ---
add_library(demiurge_core INTERFACE)
target_include_directories(demiurge_core INTERFACE
        ${CMAKE_CURRENT_SOURCE_DIR}/engine/include
)
target_compile_features(demiurge_core INTERFACE cxx_std_20)

# --- Strict Compiler & Sanitizer Interface ---
add_library(demiurge_strict_flags INTERFACE)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(demiurge_strict_flags INTERFACE
            -Wall
            -Wextra
            -Wpedantic
            -Wconversion
            -Wshadow
            -Werror
    )
    if(DEMIURGE_ENABLE_SANITIZERS)
        target_compile_options(demiurge_strict_flags INTERFACE -fsanitize=address,undefined)
        target_link_options(demiurge_strict_flags INTERFACE -fsanitize=address,undefined)
    endif()
elseif(MSVC)
    target_compile_options(demiurge_strict_flags INTERFACE /W4 /WX)
endif()

# --- 1. Headless Engine Executable ---
add_executable(demiurge
        engine/src/main.cpp
)
target_link_libraries(demiurge PRIVATE
        demiurge_core
        demiurge_strict_flags
)

# --- 2. Strict Verification Test Suite ---
add_executable(demiurge_tests
        engine/tests/test_main.cpp
        engine/tests/core/TestVec3.cpp
        engine/tests/core/TestClock.cpp
        engine/tests/core/TestDeterministicRNG.cpp
        engine/tests/core/TestStateSerializer.cpp
        engine/tests/core/TestSimulationEngine.cpp
        engine/tests/physics/TestParticlePool.cpp
        engine/tests/physics/TestIntegrator.cpp
        engine/tests/physics/TestForceLaws.cpp
        engine/tests/physics/TestFieldGrid.cpp
        engine/tests/physics/TestSpatialHashGrid.cpp
        engine/tests/physics/TestPhysicsWorld.cpp
        engine/tests/physics/TestPhase1ExitGate.cpp
        engine/tests/chemistry/TestChemistryConfig.cpp
        engine/tests/chemistry/TestBondSystem.cpp
        engine/tests/chemistry/TestThermodynamics.cpp
        engine/tests/chemistry/TestThermoDiagnostics.cpp
        engine/tests/chemistry/TestChemistryWorld.cpp
        engine/tests/chemistry/TestPhase2ExitGate.cpp
        engine/tests/biology/TestBiologyConfig.cpp
        engine/tests/biology/TestGeneExpression.cpp
        engine/tests/biology/TestMutationEngine.cpp
        engine/tests/biology/TestMetabolism.cpp
        engine/tests/biology/TestBiologyWorld.cpp
        engine/tests/biology/TestPhase3ExitGate.cpp
)
target_include_directories(demiurge_tests PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/engine/tests
)
target_link_libraries(demiurge_tests PRIVATE
        demiurge_core
        demiurge_strict_flags
)
# Keep -DNDEBUG active on test target to prove REQUIRE() never strips in Release builds.
target_compile_definitions(demiurge_tests PRIVATE NDEBUG)

# --- CTest Integration ---
enable_testing()
add_test(
        NAME DemiurgeStrictTests
        COMMAND demiurge_tests
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)