#include "physics/PhysicsTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/physics/ForceLaws.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>

namespace demiurge::test {

namespace {

void testNumericalGradientConservativeProof() {
    PhysicsConstants c{};
    c.gravitationalConstant = 2.5;
    c.gravitySoftening = 0.05;
    c.coulombConstant = 3.2;
    c.coulombSoftening = 0.08;
    c.ljEpsilon = 1.75;
    c.ljSigma = 1.1;
    c.ljCutoffRadius = 2.75;
    c.ljMinClampRadius = 0.55;

    constexpr Real h = 1e-6;
    const Vec3 dir = Vec3{2.0, -3.0, 6.0}.normalized();

    // Verify F = -grad_i(U) across core, equilibrium, midrange, near-cutoff, and beyond-cutoff radii
    const std::array<Real, 10> radii = {0.02, 0.25, 0.54, 0.56, 0.9, 1.235, 1.8, 2.70, 2.749, 3.5};

    for (const Real r : radii) {
        const Vec3 posJ = dir * r;

        auto centralDiffGrad = [&](auto potentialAtPosI) -> Vec3 {
            const Real dUx = (potentialAtPosI(Vec3{+h, 0.0, 0.0}) - potentialAtPosI(Vec3{-h, 0.0, 0.0})) / (2.0 * h);
            const Real dUy = (potentialAtPosI(Vec3{0.0, +h, 0.0}) - potentialAtPosI(Vec3{0.0, -h, 0.0})) / (2.0 * h);
            const Real dUz = (potentialAtPosI(Vec3{0.0, 0.0, +h}) - potentialAtPosI(Vec3{0.0, 0.0, -h})) / (2.0 * h);
            return {-dUx, -dUy, -dUz};
        };

        // 1. Softened Gravity
        const Vec3 fGrav = ForceLaws::gravityForceOnI(posJ, 2.0, 5.0, c);
        const Vec3 fGravNum = centralDiffGrad([&](const Vec3& posI) {
            return ForceLaws::gravityPotential((posJ - posI).lengthSquared(), 2.0, 5.0, c);
        });
        REQUIRE(isRelativelyClose(fGrav.x, fGravNum.x, 1e-7));
        REQUIRE(isRelativelyClose(fGrav.y, fGravNum.y, 1e-7));
        REQUIRE(isRelativelyClose(fGrav.z, fGravNum.z, 1e-7));

        // 2. Softened Coulomb (repulsive & attractive)
        for (const Real qJ : {+2.5, -2.5}) {
            const Vec3 fElec = ForceLaws::coulombForceOnI(posJ, 1.5, qJ, c);
            const Vec3 fElecNum = centralDiffGrad([&](const Vec3& posI) {
                return ForceLaws::coulombPotential((posJ - posI).lengthSquared(), 1.5, qJ, c);
            });
            REQUIRE(isRelativelyClose(fElec.x, fElecNum.x, 1e-7));
            REQUIRE(isRelativelyClose(fElec.y, fElecNum.y, 1e-7));
            REQUIRE(isRelativelyClose(fElec.z, fElecNum.z, 1e-7));
        }

        // 3. C1-Smooth Core-Clamped Shifted-Force Lennard-Jones
        const Vec3 fLj = ForceLaws::lennardJonesForceOnI(posJ, c);
        const Vec3 fLjNum = centralDiffGrad([&](const Vec3& posI) {
            return ForceLaws::lennardJonesPotential((posJ - posI).lengthSquared(), c);
        });
        REQUIRE(isRelativelyClose(fLj.x, fLjNum.x, 1e-6));
        REQUIRE(isRelativelyClose(fLj.y, fLjNum.y, 1e-6));
        REQUIRE(isRelativelyClose(fLj.z, fLjNum.z, 1e-6));
    }
}

void testLennardJonesContinuityAtCutoffAndCoreBoundary() {
    PhysicsConstants c{};
    c.ljEpsilon = 1.5;
    c.ljSigma = 1.0;
    c.ljCutoffRadius = 2.5;
    c.ljMinClampRadius = 0.5;

    // Exact zero potential and zero force at and beyond cutoff r_cut
    REQUIRE(ForceLaws::lennardJonesPotential(c.ljCutoffRadius * c.ljCutoffRadius, c) == 0.0);
    REQUIRE(ForceLaws::lennardJonesPotential(9.0, c) == 0.0);
    REQUIRE(ForceLaws::lennardJonesScalarForce(c.ljCutoffRadius, c) == 0.0);
    REQUIRE(ForceLaws::lennardJonesScalarForce(3.0, c) == 0.0);
    REQUIRE(ForceLaws::lennardJonesForceOnI({c.ljCutoffRadius, 0.0, 0.0}, c).isApproxEqual({0.0, 0.0, 0.0}, 0.0));

    // Smooth approach to zero just inside r_cut
    const Real rJustInside = c.ljCutoffRadius - 1e-7;
    REQUIRE(std::abs(ForceLaws::lennardJonesPotential(rJustInside * rJustInside, c)) < 1e-10);
    REQUIRE(std::abs(ForceLaws::lennardJonesScalarForce(rJustInside, c)) < 1e-5);

    // C1 continuity across the core-clamp boundary r_min
    const Real rBelow = c.ljMinClampRadius - 1e-8;
    const Real rAbove = c.ljMinClampRadius + 1e-8;
    const Real vBelow = ForceLaws::lennardJonesPotential(rBelow * rBelow, c);
    const Real vAbove = ForceLaws::lennardJonesPotential(rAbove * rAbove, c);
    const Real fBelow = ForceLaws::lennardJonesScalarForce(rBelow, c);
    const Real fAbove = ForceLaws::lennardJonesScalarForce(rAbove, c);
    REQUIRE(isRelativelyClose(vBelow, vAbove, 1e-5));
    REQUIRE(isRelativelyClose(fBelow, fAbove, 1e-5));

    // Repulsive inside equilibrium (~1.122*sigma), attractive in well (~1.5*sigma)
    const Vec3 fRepulsive = ForceLaws::lennardJonesForceOnI({0.8, 0.0, 0.0}, c);
    REQUIRE(fRepulsive.x < 0.0);
    const Vec3 fAttractive = ForceLaws::lennardJonesForceOnI({1.5, 0.0, 0.0}, c);
    REQUIRE(fAttractive.x > 0.0);
}

void testSingularityProtectionAndChargeDirections() {
    PhysicsConstants c{};
    c.gravitationalConstant = 10.0;
    c.coulombConstant = 10.0;
    c.gravitySoftening = 1e-2;
    c.coulombSoftening = 1e-2;
    c.ljEpsilon = 5.0;
    c.ljSigma = 1.0;
    c.ljCutoffRadius = 2.5;
    c.ljMinClampRadius = 0.5;

    // Exact r = 0 overlap must produce strictly zero, finite forces and finite potentials
    const Vec3 zeroDisp{0.0, 0.0, 0.0};
    REQUIRE(ForceLaws::gravityForceOnI(zeroDisp, 5.0, 5.0, c).isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(ForceLaws::coulombForceOnI(zeroDisp, 3.0, 3.0, c).isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(ForceLaws::lennardJonesForceOnI(zeroDisp, c).isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(std::isfinite(ForceLaws::gravityPotential(0.0, 5.0, 5.0, c)));
    REQUIRE(std::isfinite(ForceLaws::coulombPotential(0.0, 3.0, 3.0, c)));
    REQUIRE(std::isfinite(ForceLaws::lennardJonesPotential(0.0, c)));

    // Ultra-close r = 1e-15 overlap produces finite, tightly bounded forces (zero NaN/Inf)
    const Vec3 tinyDisp{1e-15, 0.0, 0.0};
    const Vec3 fG = ForceLaws::gravityForceOnI(tinyDisp, 10.0, 10.0, c);
    const Vec3 fE = ForceLaws::coulombForceOnI(tinyDisp, 5.0, 5.0, c);
    const Vec3 fL = ForceLaws::lennardJonesForceOnI(tinyDisp, c);
    REQUIRE(fG.isFinite() && fE.isFinite() && fL.isFinite());
    const Real maxCoreForce = std::abs(ForceLaws::lennardJonesScalarForce(c.ljMinClampRadius, c));
    REQUIRE(fL.length() <= maxCoreForce);

    // Directional signs: Gravity attracts, like charges repel, opposite charges attract
    const Vec3 dispX{2.0, 0.0, 0.0};
    REQUIRE(ForceLaws::gravityForceOnI(dispX, 2.0, 3.0, c).x > 0.0);
    REQUIRE(ForceLaws::coulombForceOnI(dispX, +2.0, +3.0, c).x < 0.0);
    REQUIRE(ForceLaws::coulombForceOnI(dispX, -2.0, -3.0, c).x < 0.0);
    REQUIRE(ForceLaws::coulombForceOnI(dispX, +2.0, -3.0, c).x > 0.0);
}

void testNewtonsThirdLawAndBruteForceSystem() {
    std::mt19937_64 rng(0xF02CE1A051234567ULL);
    std::uniform_real_distribution<Real> posDist(-3.0, 3.0);
    std::uniform_real_distribution<Real> massDist(0.5, 10.0);
    std::uniform_real_distribution<Real> chargeDist(-4.0, 4.0);

    ParticlePool pool{};
    constexpr std::size_t kCount = 40U;
    for (std::size_t i = 0U; i < kCount; ++i) {
        REQUIRE(pool.addParticle(static_cast<EntityID>(i + 1U), {
            .position = {posDist(rng), posDist(rng), posDist(rng)},
            .mass = massDist(rng),
            .charge = chargeDist(rng)
        }));
    }
    // Include an exact coincident overlapping pair to stress-test brute-force loop
    REQUIRE(pool.addParticle(41U, {
        .position = pool.positions[0],
        .mass = 2.0,
        .charge = -2.0
    }));

    PhysicsConstants c{};
    REQUIRE(ForceLaws::accumulateAllPairsBruteForce(pool, c, true) == ForceStatus::Ok);

    // Newton's 3rd Law: sum of all internal forces AND sum of all internal torques must be 0
    Vec3 netForce{0.0, 0.0, 0.0};
    Vec3 netTorque{0.0, 0.0, 0.0};
    Real maxForceMag = 0.0;
    for (std::size_t i = 0U; i < pool.size(); ++i) {
        REQUIRE(pool.forces[i].isFinite());
        netForce += pool.forces[i];
        netTorque += pool.positions[i].cross(pool.forces[i]);
        maxForceMag = std::max(maxForceMag, pool.forces[i].length());
    }

    const Real tol = 1e-11 * (maxForceMag * static_cast<Real>(pool.size()) + 1.0);
    REQUIRE(netForce.length() <= tol);
    REQUIRE(netTorque.length() <= tol * 5.0);

    const PotentialEnergyBreakdown pe = ForceLaws::computePotentialEnergy(pool, c);
    REQUIRE(std::isfinite(pe.gravity) && std::isfinite(pe.electromagnetism) && std::isfinite(pe.lennardJones));
    REQUIRE(pe.gravity < 0.0);
    REQUIRE(isRelativelyClose(pe.total(), pe.gravity + pe.electromagnetism + pe.lennardJones, 1e-14));

    // Toggling off all forces yields zero net force & zero potential
    PhysicsConstants off = c;
    off.setGravityEnabled(false);
    off.setElectromagnetismEnabled(false);
    off.setLennardJonesEnabled(false);
    pool.clearForces();
    REQUIRE(ForceLaws::accumulateAllPairsBruteForce(pool, off, true) == ForceStatus::Ok);
    for (std::size_t i = 0U; i < pool.size(); ++i) {
        REQUIRE(pool.forces[i].isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    }
    REQUIRE(ForceLaws::computePotentialEnergy(pool, off).total() == 0.0);

    // Invalid inputs rejected cleanly
    PhysicsConstants badC = c;
    badC.speedOfLight = 0.0;
    REQUIRE(ForceLaws::accumulateAllPairsBruteForce(pool, badC, true) == ForceStatus::InvalidConstants);

    ParticlePool broken = pool;
    broken.masses.pop_back();
    REQUIRE(ForceLaws::accumulateAllPairsBruteForce(broken, c, true) == ForceStatus::InvalidPool);

    ParticlePool nanPool = pool;
    nanPool.positions[5].y = std::numeric_limits<Real>::quiet_NaN();
    REQUIRE(ForceLaws::accumulateAllPairsBruteForce(nanPool, c, true) == ForceStatus::NonFiniteState);
}

} // namespace

void runForceLawsTests() {
    testNumericalGradientConservativeProof();
    testLennardJonesContinuityAtCutoffAndCoreBoundary();
    testSingularityProtectionAndChargeDirections();
    testNewtonsThirdLawAndBruteForceSystem();
}

} // namespace demiurge::test