#pragma once

#include "demiurge/core/Types.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <iomanip>
#include <iostream>

namespace demiurge::test {

// Shared counters across all test translation units (C++17 inline variables).
inline std::size_t gTotalChecks = 0U;
inline std::size_t gFailedChecks = 0U;
inline constexpr std::size_t kMaxPrintedFailures = 20U;

// Always-active assertion macro (never stripped by -DNDEBUG in Release builds).
#define REQUIRE(cond)                                                              \
    do {                                                                           \
        ++::demiurge::test::gTotalChecks;                                          \
        if (!(cond)) {                                                             \
            ++::demiurge::test::gFailedChecks;                                     \
            if (::demiurge::test::gFailedChecks <=                                 \
                ::demiurge::test::kMaxPrintedFailures) {                           \
                std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__              \
                          << " -> " << #cond << "\n";                              \
            }                                                                      \
        }                                                                          \
    } while (false)

[[nodiscard]] inline bool isRelativelyClose(Real a, Real b, Real relTol = 1e-12) noexcept {
    if (!std::isfinite(a) || !std::isfinite(b)) {
        return false;
    }
    const Real scale = std::max({static_cast<Real>(1.0), std::abs(a), std::abs(b)});
    return std::abs(a - b) <= relTol * scale;
}

template <std::size_t N>
[[nodiscard]] inline Real computeChiSquared(const std::array<std::size_t, N>& counts,
                                            std::size_t totalSamples) noexcept {
    const Real expected = static_cast<Real>(totalSamples) / static_cast<Real>(N);
    Real chiSq = 0.0;
    for (const std::size_t count : counts) {
        const Real diff = static_cast<Real>(count) - expected;
        chiSq += (diff * diff) / expected;
    }
    return chiSq;
}

// Resolves a safe scratch directory for disk persistence tests regardless of CWD.
[[nodiscard]] inline std::filesystem::path resolveTestSnapshotDir() {
    if (std::filesystem::exists("snapshots") && std::filesystem::is_directory("snapshots")) {
        return std::filesystem::path("snapshots");
    }
    return std::filesystem::temp_directory_path();
}

template <typename Fn>
inline void runSuite(const char* suiteName, Fn&& suiteFn) {
    const std::size_t checksBefore = gTotalChecks;
    const std::size_t failsBefore = gFailedChecks;

    suiteFn();

    const std::size_t suiteChecks = gTotalChecks - checksBefore;
    const std::size_t suiteFails = gFailedChecks - failsBefore;
    std::cout << (suiteFails == 0U ? "[PASS] " : "[FAIL] ")
              << std::left << std::setw(34) << suiteName
              << "(" << suiteChecks << " checks, " << suiteFails << " failures)\n";
}

} // namespace demiurge::test