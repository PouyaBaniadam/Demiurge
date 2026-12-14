#include "physics/PhysicsTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/physics/FieldGrid.hpp"
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>

namespace demiurge::test {

namespace {

void testTrilinearExactLinearReconstructionAndNegativeCoords() {
    // Grid spanning negative-to-positive coordinates: [-4, +4] x [-6, +2] x [-2, +6]
    FieldGrid<Real> scalarGrid;
    REQUIRE(scalarGrid.initialize(5U, 5U, 5U, 2.0, Vec3{-4.0, -6.0, -2.0}));
    REQUIRE(scalarGrid.isValid());
    REQUIRE(scalarGrid.totalNodes() == 125U);
    REQUIRE(scalarGrid.maxBounds().isApproxEqual({4.0, 2.0, 6.0}, 1e-14));

    auto linearScalar = [](const Vec3& p) -> Real {
        return (3.5 * p.x) - (2.25 * p.y) + (1.75 * p.z) + 7.0;
    };

    FieldGrid<Vec3> vecGrid(5U, 5U, 5U, 2.0, Vec3{-4.0, -6.0, -2.0});
    REQUIRE(vecGrid.isValid());
    auto linearVec = [](const Vec3& p) -> Vec3 {
        return {
            (1.2 * p.x) - (0.5 * p.y) + 2.0,
            (-0.8 * p.y) + (2.5 * p.z) - 1.0,
            (0.4 * p.x) + (0.3 * p.y) - (1.5 * p.z)
        };
    };

    for (std::size_t iz = 0U; iz < 5U; ++iz) {
        for (std::size_t iy = 0U; iy < 5U; ++iy) {
            for (std::size_t ix = 0U; ix < 5U; ++ix) {
                const Vec3 wp = scalarGrid.nodeWorldPosition(ix, iy, iz);
                REQUIRE(scalarGrid.setNode(ix, iy, iz, linearScalar(wp)));
                REQUIRE(vecGrid.setNode(ix, iy, iz, linearVec(wp)));
            }
        }
    }

    // 2,000 random interior points (trilinear interpolation is exact for linear functions)
    std::mt19937_64 rng(0xF1E1D621D0001234ULL);
    std::uniform_real_distribution<Real> dx(-4.0, 4.0);
    std::uniform_real_distribution<Real> dy(-6.0, 2.0);
    std::uniform_real_distribution<Real> dz(-2.0, 6.0);

    for (int i = 0; i < 2000; ++i) {
        const Vec3 p{dx(rng), dy(rng), dz(rng)};
        REQUIRE(isRelativelyClose(scalarGrid.sample(p), linearScalar(p), 1e-12));
        REQUIRE(vecGrid.sample(p).isApproxEqual(linearVec(p), 1e-12));
    }

    // Exact upper-corner boundary
    const Vec3 maxCorner{4.0, 2.0, 6.0};
    REQUIRE(isRelativelyClose(scalarGrid.sample(maxCorner), linearScalar(maxCorner), 1e-13));
    REQUIRE(vecGrid.sample(maxCorner).isApproxEqual(linearVec(maxCorner), 1e-13));

    // Vacuum-safe out-of-bounds & NaN queries return strictly 0
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    REQUIRE(scalarGrid.sample({-4.0001, 0.0, 0.0}) == 0.0);
    REQUIRE(scalarGrid.sample({4.0001, 0.0, 0.0}) == 0.0);
    REQUIRE(scalarGrid.sample({0.0, 2.0001, 0.0}) == 0.0);
    REQUIRE(scalarGrid.sample({0.0, 0.0, -2.0001}) == 0.0);
    REQUIRE(scalarGrid.sample({nan, 0.0, 0.0}) == 0.0);
    REQUIRE(vecGrid.sample({1000.0, -1000.0, 0.0}).isApproxEqual({0.0, 0.0, 0.0}, 0.0));
}

void testConservativeSplatDepositionAndValidation() {
    FieldGrid<Real> massGrid(8U, 8U, 8U, 1.5, Vec3{-5.0, -5.0, -5.0});
    FieldGrid<Vec3> momentumGrid(8U, 8U, 8U, 1.5, Vec3{-5.0, -5.0, -5.0});
    REQUIRE(massGrid.isValid() && momentumGrid.isValid());

    std::mt19937_64 rng(0x5B1A7000CAFEBABEULL);
    std::uniform_real_distribution<Real> pDist(-5.0, 5.5);
    std::uniform_real_distribution<Real> mDist(0.1, 25.0);
    std::uniform_real_distribution<Real> vDist(-10.0, 10.0);

    Real expectedTotalMass = 0.0;
    Vec3 expectedTotalMomentum{0.0, 0.0, 0.0};

    for (int i = 0; i < 1500; ++i) {
        const Vec3 pos{pDist(rng), pDist(rng), pDist(rng)};
        const Real m = mDist(rng);
        const Vec3 mom{vDist(rng), vDist(rng), vDist(rng)};
        REQUIRE(massGrid.splat(pos, m));
        REQUIRE(momentumGrid.splat(pos, mom));
        expectedTotalMass += m;
        expectedTotalMomentum += mom;
    }

    REQUIRE(isRelativelyClose(massGrid.sumAllNodes(), expectedTotalMass, 1e-12));
    REQUIRE(isRelativelyClose(momentumGrid.sumAllNodes().x, expectedTotalMomentum.x, 1e-11));
    REQUIRE(isRelativelyClose(momentumGrid.sumAllNodes().y, expectedTotalMomentum.y, 1e-11));
    REQUIRE(isRelativelyClose(momentumGrid.sumAllNodes().z, expectedTotalMomentum.z, 1e-11));

    // Out-of-bounds and NaN splats fail cleanly without altering total mass
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    REQUIRE(!massGrid.splat({-5.1, 0.0, 0.0}, 10.0));
    REQUIRE(!massGrid.splat({5.6, 0.0, 0.0}, 10.0));
    REQUIRE(!massGrid.splat({0.0, 0.0, 0.0}, nan));
    REQUIRE(isRelativelyClose(massGrid.sumAllNodes(), expectedTotalMass, 1e-12));

    // Invalid initialization rejections
    FieldGrid<Real> bad;
    REQUIRE(!bad.isValid());
    REQUIRE(!bad.initialize(1U, 4U, 4U, 1.0));
    REQUIRE(!bad.initialize(4U, 4U, 4U, 0.0));
    REQUIRE(!bad.initialize(4U, 4U, 4U, -1.0));
    REQUIRE(!bad.initialize(4U, 4U, 4U, 1.0, Vec3{nan, 0.0, 0.0}));

    massGrid.clear();
    REQUIRE(massGrid.sumAllNodes() == 0.0);
}

void testPluggableIFieldForceInjection() {
    FieldGrid<Vec3> eFieldGrid(4U, 4U, 4U, 2.0, Vec3{0.0, 0.0, 0.0});
    eFieldGrid.fill(Vec3{0.0, 5.0, -2.0});

    VectorGridField electricField(&eFieldGrid, FieldCouplingMode::ChargeCoupled);
    VectorGridField gravityField(&eFieldGrid, FieldCouplingMode::MassCoupled);
    VectorGridField directField(&eFieldGrid, FieldCouplingMode::DirectForce);
    REQUIRE(electricField.isValid() && gravityField.isValid() && directField.isValid());

    ParticlePool pool{};
    REQUIRE(pool.addParticle(1U, {.position = {3.0, 3.0, 3.0}, .mass = 2.0, .charge = -3.0}));
    REQUIRE(pool.addParticle(2U, {.position = {20.0, 3.0, 3.0}, .mass = 2.0, .charge = +5.0}));
    REQUIRE(pool.addParticle(3U, {.position = {2.0, 2.0, 2.0}, .mass = 4.0, .charge = +2.0, .flags = ParticleFlags::kStatic}));
    REQUIRE(pool.addParticle(4U, {.position = {2.0, 2.0, 2.0}, .mass = 4.0, .charge = +2.0, .flags = ParticleFlags::kFrozen}));

    REQUIRE(accumulateFieldForces(pool, electricField) == ForceStatus::Ok);
    REQUIRE(pool.forces[0].isApproxEqual({0.0, -15.0, 6.0}, 1e-13));
    REQUIRE(pool.forces[1].isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(pool.forces[2].isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(pool.forces[3].isApproxEqual({0.0, 0.0, 0.0}, 0.0));

    REQUIRE(accumulateFieldForces(pool, gravityField) == ForceStatus::Ok);
    REQUIRE(pool.forces[0].isApproxEqual({0.0, -5.0, 2.0}, 1e-13));

    VectorGridField nullField(nullptr);
    REQUIRE(!nullField.isValid());
    REQUIRE(accumulateFieldForces(pool, nullField) == ForceStatus::InvalidField);
}

} // namespace

void runFieldGridTests() {
    testTrilinearExactLinearReconstructionAndNegativeCoords();
    testConservativeSplatDepositionAndValidation();
    testPluggableIFieldForceInjection();
}

} // namespace demiurge::test