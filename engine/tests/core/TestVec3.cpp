#include "core/CoreTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/core/Vec3.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <random>
#include <type_traits>

namespace demiurge::test {

// --- Compile-Time Contracts: Subtask 0.1 (Vec3) ---
static_assert(sizeof(Vec3) == 24, "Vec3 must remain exactly 24 bytes.");
static_assert(alignof(Vec3) == alignof(Real), "Vec3 alignment mismatch.");
static_assert(std::is_trivially_copyable_v<Vec3>, "Vec3 must be trivially copyable for binary snapshots.");
static_assert(std::is_standard_layout_v<Vec3>, "Vec3 must have standard memory layout.");
static_assert(offsetof(Vec3, x) == 0, "Vec3::x offset mismatch.");
static_assert(offsetof(Vec3, y) == 8, "Vec3::y offset mismatch.");
static_assert(offsetof(Vec3, z) == 16, "Vec3::z offset mismatch.");

static_assert((Vec3{1.0, 2.0, 3.0} + Vec3{4.0, -5.0, 6.0}).y == -3.0, "constexpr + failed.");
static_assert((Vec3{4.0, 5.0, 6.0} - Vec3{1.0, 2.0, 3.0}).z == 3.0, "constexpr - failed.");
static_assert((-Vec3{1.0, -2.0, 3.0}).y == 2.0, "constexpr unary - failed.");
static_assert((2.0 * Vec3{1.0, -2.0, 3.0}).y == -4.0, "constexpr scalar*vec failed.");
static_assert((Vec3{6.0, -8.0, 12.0} / 2.0).y == -4.0, "constexpr / failed.");
static_assert(Vec3{1.0, 2.0, 3.0}.dot(Vec3{4.0, 5.0, 6.0}) == 32.0, "constexpr dot failed.");
static_assert(Vec3{1.0, 0.0, 0.0}.cross(Vec3{0.0, 1.0, 0.0}).z == 1.0, "constexpr cross failed.");

namespace {

void testVec3BinarySnapshotRoundTrip() {
    const Vec3 original{-123456.789012345, 0.0, 9.87654321e-42};
    std::byte buffer[sizeof(Vec3)]{};
    std::memcpy(buffer, &original, sizeof(Vec3));
    Vec3 restored{};
    std::memcpy(&restored, buffer, sizeof(Vec3));
    REQUIRE(std::memcmp(&original, &restored, sizeof(Vec3)) == 0);
}

void testVec3ArithmeticAndCompoundOps() {
    Vec3 a{1.5, -2.5, 4.0};
    const Vec3 b{-0.5, 3.5, -2.0};
    REQUIRE((a + b).isApproxEqual({1.0, 1.0, 2.0}));
    REQUIRE((a - b).isApproxEqual({2.0, -6.0, 6.0}));
    REQUIRE((-a).isApproxEqual({-1.5, 2.5, -4.0}));
    REQUIRE((a * -2.0).isApproxEqual({-3.0, 5.0, -8.0}));
    REQUIRE((-2.0 * a).isApproxEqual({-3.0, 5.0, -8.0}));
    REQUIRE((a / 0.5).isApproxEqual({3.0, -5.0, 8.0}));

    Vec3 c = a;
    (c += b) += b;
    REQUIRE(c.isApproxEqual({0.5, 4.5, 0.0}));
    c -= b;
    REQUIRE(c.isApproxEqual({1.0, 1.0, 2.0}));
    c *= -3.0;
    REQUIRE(c.isApproxEqual({-3.0, -3.0, -6.0}));
    c /= -1.5;
    REQUIRE(c.isApproxEqual({2.0, 2.0, 4.0}));
}

void testVec3RightHandBasisAndZeroCases() {
    const Vec3 X{1.0, 0.0, 0.0};
    const Vec3 Y{0.0, 1.0, 0.0};
    const Vec3 Z{0.0, 0.0, 1.0};
    REQUIRE(X.cross(Y).isApproxEqual(Z));
    REQUIRE(Y.cross(Z).isApproxEqual(X));
    REQUIRE(Z.cross(X).isApproxEqual(Y));
    REQUIRE(Y.cross(X).isApproxEqual(-Z));
    REQUIRE(Z.cross(Y).isApproxEqual(-X));
    REQUIRE(X.cross(Z).isApproxEqual(-Y));

    const Vec3 posZero{0.0, 0.0, 0.0};
    const Vec3 negZero{-0.0, -0.0, -0.0};
    REQUIRE(posZero.isFinite());
    REQUIRE(negZero.isFinite());
    REQUIRE(posZero.length() == 0.0);
    REQUIRE(negZero.length() == 0.0);
    REQUIRE(posZero.normalized().isApproxEqual({0.0, 0.0, 0.0}));
    REQUIRE(negZero.normalized().isApproxEqual({0.0, 0.0, 0.0}));
}

void testVec3ExtremeScales() {
    const Vec3 atomic{3e-10, 4e-10, 0.0};
    REQUIRE(std::abs(atomic.length() - 5e-10) <= 1e-14 * 5e-10);
    REQUIRE(atomic.normalized().isApproxEqual({0.6, 0.8, 0.0}, 1e-14));

    const Vec3 ultraTiny{3e-200, -4e-200, 0.0};
    REQUIRE(std::abs(ultraTiny.length() - 5e-200) <= 1e-14 * 5e-200);
    REQUIRE(ultraTiny.normalized().isApproxEqual({0.6, -0.8, 0.0}, 1e-14));

    const Vec3 ultraHuge{-3e200, 4e200, 0.0};
    REQUIRE(std::abs(ultraHuge.length() - 5e200) <= 1e-14 * 5e200);
    REQUIRE(ultraHuge.normalized().isApproxEqual({-0.6, 0.8, 0.0}, 1e-14));
}

void testVec3NonFiniteDetection() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();
    const Vec3 vNanX{nan, 1.0, 2.0};
    const Vec3 vNanY{1.0, nan, 2.0};
    const Vec3 vInf{inf, 1.0, 0.0};
    const Vec3 vNegInf{0.0, -inf, 0.0};
    const Vec3 valid{1.0, 2.0, 3.0};

    REQUIRE(!vNanX.isFinite());
    REQUIRE(!vNanY.isFinite());
    REQUIRE(!vInf.isFinite());
    REQUIRE(!vNegInf.isFinite());
    REQUIRE(std::isnan(vNanX.length()));
    REQUIRE(std::isnan(vInf.length()));
    REQUIRE(!vNanX.normalized().isFinite());
    REQUIRE(!vInf.normalized().isFinite());
    REQUIRE(!vNanX.isApproxEqual(vNanX));
    REQUIRE(!vNanX.isApproxEqual(valid));
    REQUIRE(!vInf.isApproxEqual(vInf));
    REQUIRE(!valid.isApproxEqual(valid, -1e-6));
}

void testVec3DeterministicFuzz() {
    std::mt19937_64 rng(0xDEADBEEF12345678ULL);
    std::uniform_real_distribution<Real> coordDist(-1000.0, 1000.0);
    std::uniform_real_distribution<Real> scalarDist(0.5, 100.0);
    auto randVec = [&]() { return Vec3{coordDist(rng), coordDist(rng), coordDist(rng)}; };

    for (int i = 0; i < 10000; ++i) {
        const Vec3 a = randVec();
        const Vec3 b = randVec();
        const Vec3 c = randVec();
        const Real s = (i % 2 == 0) ? scalarDist(rng) : -scalarDist(rng);

        REQUIRE((a + b).isApproxEqual(b + a, 1e-11));
        REQUIRE((s * (a + b)).isApproxEqual((s * a) + (s * b), 1e-8));
        REQUIRE(((s * a) / s).isApproxEqual(a, 1e-9));

        const Real ab = a.dot(b);
        REQUIRE(isRelativelyClose(ab, b.dot(a)));
        const Real lenA = a.length();
        const Real lenB = b.length();
        REQUIRE(std::abs(ab) <= (lenA * lenB) * (1.0 + 1e-12) + 1e-12);

        const Vec3 axb = a.cross(b);
        REQUIRE(axb.isApproxEqual(-(b.cross(a)), 1e-9));
        REQUIRE(a.cross(a).isApproxEqual({0.0, 0.0, 0.0}, 1e-9));
        const Real orthoTol = 1e-11 * (axb.length() * std::max(lenA, lenB) + 1.0);
        REQUIRE(std::abs(axb.dot(a)) <= orthoTol);
        REQUIRE(std::abs(axb.dot(b)) <= orthoTol);

        const Real lhsLagrange = axb.lengthSquared() + (ab * ab);
        const Real rhsLagrange = a.lengthSquared() * b.lengthSquared();
        REQUIRE(isRelativelyClose(lhsLagrange, rhsLagrange, 1e-11));

        const Vec3 jacobi = a.cross(b.cross(c)) + b.cross(c.cross(a)) + c.cross(a.cross(b));
        const Real jacobiTol = 1e-11 * (lenA * lenB * c.length() + 1.0);
        REQUIRE(jacobi.length() <= jacobiTol);

        if (lenA > 0.0) {
            const Vec3 unit = a.normalized();
            REQUIRE(std::abs(unit.length() - 1.0) <= 1e-12);
            REQUIRE(isRelativelyClose(unit.dot(a), lenA, 1e-12));
        }
    }
}

} // namespace

void runVec3Tests() {
    testVec3BinarySnapshotRoundTrip();
    testVec3ArithmeticAndCompoundOps();
    testVec3RightHandBasisAndZeroCases();
    testVec3ExtremeScales();
    testVec3NonFiniteDetection();
    testVec3DeterministicFuzz();
}

} // namespace demiurge::test