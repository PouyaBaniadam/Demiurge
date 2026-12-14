#include "physics/PhysicsTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/core/Clock.hpp"
#include "demiurge/physics/Integrator.hpp"
#include "demiurge/physics/PhysicsDiagnostics.hpp"
#include <cmath>
#include <cstddef>
#include <limits>

namespace demiurge::test {

namespace {

void testInertiaNewtonFirstLaw() {
    constexpr Real dt = 1.0 / 64.0; // Exact binary fraction
    constexpr Tick kSteps = 10000ULL;

    Clock clock(dt);
    PhysicsConstants constants{};
    constants.speedOfLight = 1000.0;

    ParticlePool pool{};
    const Vec3 x0_a{1.5, -2.25, 4.0};
    const Vec3 v0_a{3.2, -1.75, 0.5};
    const Vec3 x0_b{-10.0, 0.0, 2.5};
    const Vec3 v0_b{0.0, 12.0, -4.0}; // Massless photon-like particle

    REQUIRE(pool.addParticle(1U, {.position = x0_a, .velocity = v0_a, .mass = 2.5}));
    REQUIRE(pool.addParticle(2U, {.position = x0_b, .velocity = v0_b, .mass = 0.0}));

    const PhysicsMetrics initialMetrics = PhysicsDiagnostics::computeMetrics(pool);

    for (Tick t = 0U; t < kSteps; ++t) {
        REQUIRE(Integrator::beginStep(pool, clock, constants) == IntegratorStatus::Ok);
        pool.clearForces();
        REQUIRE(Integrator::applyForcesToAccelerations(pool) == IntegratorStatus::Ok);
        REQUIRE(Integrator::endStep(pool, clock, constants) == IntegratorStatus::Ok);
        REQUIRE(clock.stepTick());
    }

    const Real elapsed = clock.elapsedTime();
    const Vec3 expectedA = x0_a + (v0_a * elapsed);
    const Vec3 expectedB = x0_b + (v0_b * elapsed);

    REQUIRE(isRelativelyClose(pool.positions[0].x, expectedA.x, 1e-11));
    REQUIRE(isRelativelyClose(pool.positions[0].y, expectedA.y, 1e-11));
    REQUIRE(isRelativelyClose(pool.positions[0].z, expectedA.z, 1e-11));
    REQUIRE(pool.velocities[0].isApproxEqual(v0_a, 1e-14));
    REQUIRE(pool.positions[1].isApproxEqual(expectedB, 1e-14));
    REQUIRE(pool.velocities[1].isApproxEqual(v0_b, 1e-14));

    const PhysicsMetrics finalMetrics = PhysicsDiagnostics::computeMetrics(pool);
    REQUIRE(isRelativelyClose(finalMetrics.kineticEnergy, initialMetrics.kineticEnergy, 1e-13));
    REQUIRE(finalMetrics.linearMomentum.isApproxEqual(initialMetrics.linearMomentum, 1e-13));
    REQUIRE(isRelativelyClose(finalMetrics.angularMomentum.x, initialMetrics.angularMomentum.x, 1e-10));
    REQUIRE(isRelativelyClose(finalMetrics.angularMomentum.y, initialMetrics.angularMomentum.y, 1e-10));
    REQUIRE(isRelativelyClose(finalMetrics.angularMomentum.z, initialMetrics.angularMomentum.z, 1e-10));
    REQUIRE(PhysicsDiagnostics::auditFiniteAndSpeedLimit(pool, constants).passed);
}

void testConstantAccelerationBallisticExactness() {
    constexpr Real dt = 1.0 / 128.0;
    constexpr Tick kSteps = 2560ULL; // Exactly 20.0 seconds

    Clock clock(dt);
    PhysicsConstants constants{};
    constants.setSpeedLimitEnabled(false);

    const Vec3 x0{-5.0, 12.0, 3.0};
    const Vec3 v0{4.0, 15.0, -2.5};
    const Vec3 gAcc{0.25, -9.81, 0.5};
    constexpr Real mass = 3.5;

    ParticlePool pool{};
    // Velocity Verlet requires initial acceleration primed at t = 0
    REQUIRE(pool.addParticle(1U, {.position = x0, .velocity = v0, .acceleration = gAcc, .mass = mass}));

    for (Tick t = 0U; t < kSteps; ++t) {
        REQUIRE(Integrator::beginStep(pool, clock, constants) == IntegratorStatus::Ok);
        pool.forces[0] = gAcc * mass;
        REQUIRE(Integrator::applyForcesToAccelerations(pool) == IntegratorStatus::Ok);
        REQUIRE(Integrator::endStep(pool, clock, constants) == IntegratorStatus::Ok);
        REQUIRE(clock.stepTick());
    }

    const Real T = clock.elapsedTime();
    REQUIRE(T == 20.0);

    const Vec3 expectedPos = x0 + (v0 * T) + (gAcc * (0.5 * T * T));
    const Vec3 expectedVel = v0 + (gAcc * T);

    // Velocity Verlet is analytically exact for constant acceleration (only rounding error)
    REQUIRE(pool.positions[0].isApproxEqual(expectedPos, 1e-10));
    REQUIRE(pool.velocities[0].isApproxEqual(expectedVel, 1e-11));
}

void testHarmonicOscillatorSymplecticEnergyConservation() {
    // 3D harmonic oscillator: F = -k * x over 100,000 ticks
    constexpr Real dt = 0.01;
    constexpr Tick kSteps = 100000ULL;
    constexpr Real kSpring = 4.0;
    constexpr Real mass = 1.5;

    Clock clock(dt);
    PhysicsConstants constants{};
    constants.setSpeedLimitEnabled(false);

    const Vec3 x0{2.0, -1.5, 0.75};
    const Vec3 v0{-0.5, 1.25, 2.0};
    const Vec3 a0 = (-kSpring * x0) / mass;

    ParticlePool pool{};
    REQUIRE(pool.addParticle(1U, {.position = x0, .velocity = v0, .acceleration = a0, .mass = mass}));

    auto totalOscillatorEnergy = [&]() -> Real {
        const Real ke = 0.5 * mass * pool.velocities[0].lengthSquared();
        const Real pe = 0.5 * kSpring * pool.positions[0].lengthSquared();
        return ke + pe;
    };

    const Real E0 = totalOscillatorEnergy();
    const Vec3 L0 = pool.positions[0].cross(pool.velocities[0] * mass);
    Real maxRelDrift = 0.0;

    for (Tick t = 0U; t < kSteps; ++t) {
        REQUIRE(Integrator::beginStep(pool, clock, constants) == IntegratorStatus::Ok);
        pool.forces[0] = -kSpring * pool.positions[0];
        REQUIRE(Integrator::applyForcesToAccelerations(pool) == IntegratorStatus::Ok);
        REQUIRE(Integrator::endStep(pool, clock, constants) == IntegratorStatus::Ok);
        REQUIRE(clock.stepTick());

        if ((t & 0xFFU) == 0U) {
            const Real drift = PhysicsDiagnostics::relativeEnergyDrift(totalOscillatorEnergy(), E0);
            if (drift > maxRelDrift) {
                maxRelDrift = drift;
            }
        }
    }

    const Real finalDrift = PhysicsDiagnostics::relativeEnergyDrift(totalOscillatorEnergy(), E0);
    const Vec3 LFinal = pool.positions[0].cross(pool.velocities[0] * mass);

    // Symplectic integrator stays strictly below 0.01% (1e-4) with zero secular growth
    REQUIRE(maxRelDrift < 1e-4);
    REQUIRE(finalDrift < 1e-4);
    // Central force F = -k * r conserves angular momentum exactly
    REQUIRE(LFinal.isApproxEqual(L0, 1e-10));
}

void testUniversalSpeedOfLightCapAndDirectionPreservation() {
    Clock clock(1.0 / 60.0);
    PhysicsConstants constants{};
    constants.speedOfLight = 50.0;
    constants.setSpeedLimitEnabled(true);

    // 1. Direct clampToSpeedLimit tests across normal and cosmic overflow scales
    const Vec3 fastDir = Vec3{3.0, -4.0, 12.0}.normalized();
    const Vec3 clamped = Integrator::clampToSpeedLimit(fastDir * 1000.0, 50.0);
    REQUIRE(clamped.isFinite());
    REQUIRE(clamped.length() <= 50.0);
    REQUIRE(isRelativelyClose(clamped.length(), 50.0, 1e-13));
    REQUIRE(clamped.normalized().isApproxEqual(fastDir, 1e-13));

    const Vec3 cosmicVel{3e200, 4e200, 0.0};
    const Vec3 cosmicClamped = Integrator::clampToSpeedLimit(cosmicVel, 50.0);
    REQUIRE(cosmicClamped.isFinite());
    REQUIRE(cosmicClamped.length() <= 50.0);
    REQUIRE(cosmicClamped.normalized().isApproxEqual({0.6, 0.8, 0.0}, 1e-13));

    // 2. Massive impulse inside Verlet step must NEVER exceed c
    ParticlePool pool{};
    const Vec3 impulseDir = Vec3{1.0, 2.0, -2.0}.normalized();
    REQUIRE(pool.addParticle(1U, {.position = {0.0, 0.0, 0.0}, .velocity = impulseDir * 10.0, .mass = 1.0}));
    REQUIRE(pool.addParticle(2U, {.position = {0.0, 0.0, 0.0}, .velocity = {500.0, 0.0, 0.0}, .mass = 1.0}));

    // Audit catches externally injected superluminal particle before integration
    const AuditResult preAudit = PhysicsDiagnostics::auditFiniteAndSpeedLimit(pool, constants);
    REQUIRE(!preAudit.passed);
    REQUIRE(preAudit.reason == AuditFailureReason::SpeedLimitExceeded);
    REQUIRE(preAudit.firstInvalidIndex == 1U);

    for (int step = 0; step < 20; ++step) {
        REQUIRE(Integrator::beginStep(pool, clock, constants) == IntegratorStatus::Ok);
        pool.forces[0] = impulseDir * 1e9;
        pool.forces[1] = {1e12, 0.0, 0.0};
        REQUIRE(Integrator::applyForcesToAccelerations(pool) == IntegratorStatus::Ok);
        REQUIRE(Integrator::endStep(pool, clock, constants) == IntegratorStatus::Ok);
        REQUIRE(clock.stepTick());

        const AuditResult stepAudit = PhysicsDiagnostics::auditFiniteAndSpeedLimit(pool, constants);
        REQUIRE(stepAudit.passed);
        REQUIRE(pool.velocities[0].length() <= constants.speedOfLight);
        REQUIRE(pool.velocities[1].length() <= constants.speedOfLight);
    }

    REQUIRE(pool.velocities[0].normalized().isApproxEqual(impulseDir, 1e-12));
    REQUIRE(pool.velocities[1].normalized().isApproxEqual({1.0, 0.0, 0.0}, 1e-12));
    REQUIRE(pool.positions[1].x <= constants.speedOfLight * clock.elapsedTime() + 1e-9);
}

void testLuciferLocalTimeDilationSelectiveFreezeAndStatic() {
    constexpr Real dt = 1.0 / 64.0;
    constexpr Tick kSteps = 640ULL; // 10.0 global seconds

    Clock clock(dt);
    PhysicsConstants constants{};
    constants.setSpeedLimitEnabled(false);

    const Vec3 vel{10.0, 0.0, 0.0};
    const Vec3 acc{0.0, 2.0, 0.0};

    ParticlePool pool{};
    // 0: localTimeFactor = 0.0 (time-stopped via dilation)
    REQUIRE(pool.addParticle(1U, {.position = {0.0, 0.0, 0.0}, .velocity = vel, .acceleration = acc, .mass = 1.0, .localTimeFactor = 0.0}));
    // 1: kFrozen flag (Lucifer selective freeze with normal localTimeFactor = 1.0)
    REQUIRE(pool.addParticle(2U, {.position = {1.0, 1.0, 1.0}, .velocity = vel, .acceleration = acc, .mass = 1.0, .localTimeFactor = 1.0, .flags = ParticleFlags::kFrozen}));
    // 2: 0.25x slow-motion
    REQUIRE(pool.addParticle(3U, {.position = {0.0, 0.0, 0.0}, .velocity = vel, .acceleration = acc, .mass = 1.0, .localTimeFactor = 0.25}));
    // 3: 1.0x normal time
    REQUIRE(pool.addParticle(4U, {.position = {0.0, 0.0, 0.0}, .velocity = vel, .acceleration = acc, .mass = 1.0, .localTimeFactor = 1.0}));
    // 4: 2.0x accelerated time
    REQUIRE(pool.addParticle(5U, {.position = {0.0, 0.0, 0.0}, .velocity = vel, .acceleration = acc, .mass = 1.0, .localTimeFactor = 2.0}));
    // 5: kStatic immovable anchor
    REQUIRE(pool.addParticle(6U, {.position = {5.0, -5.0, 0.0}, .velocity = {0.0, 0.0, 0.0}, .mass = 1000.0, .flags = ParticleFlags::kStatic}));

    for (Tick t = 0U; t < kSteps; ++t) {
        REQUIRE(Integrator::beginStep(pool, clock, constants) == IntegratorStatus::Ok);
        for (std::size_t i = 0U; i < pool.size(); ++i) {
            pool.forces[i] = acc * pool.masses[i];
        }
        REQUIRE(Integrator::applyForcesToAccelerations(pool) == IntegratorStatus::Ok);
        REQUIRE(Integrator::endStep(pool, clock, constants) == IntegratorStatus::Ok);
        REQUIRE(clock.stepTick());
    }

    const Real T = clock.elapsedTime();
    REQUIRE(T == 10.0);

    // Particle 0 (localTimeFactor = 0.0): untouched position & velocity
    REQUIRE(pool.positions[0].isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(pool.velocities[0].isApproxEqual(vel, 0.0));

    // Particle 1 (kFrozen): completely untouched position, velocity, AND acceleration
    REQUIRE(pool.positions[1].isApproxEqual({1.0, 1.0, 1.0}, 0.0));
    REQUIRE(pool.velocities[1].isApproxEqual(vel, 0.0));
    REQUIRE(pool.accelerations[1].isApproxEqual(acc, 0.0));

    // Particle 2 (0.25x => T_eff = 2.5s)
    const Real tSlow = 0.25 * T;
    REQUIRE(pool.positions[2].isApproxEqual({vel.x * tSlow, 0.5 * acc.y * tSlow * tSlow, 0.0}, 1e-10));
    REQUIRE(pool.velocities[2].isApproxEqual({vel.x, acc.y * tSlow, 0.0}, 1e-11));

    // Particle 3 (1.0x => T_eff = 10.0s)
    REQUIRE(pool.positions[3].isApproxEqual({vel.x * T, 0.5 * acc.y * T * T, 0.0}, 1e-10));
    REQUIRE(pool.velocities[3].isApproxEqual({vel.x, acc.y * T, 0.0}, 1e-11));

    // Particle 4 (2.0x => T_eff = 20.0s)
    const Real tFast = 2.0 * T;
    REQUIRE(pool.positions[4].isApproxEqual({vel.x * tFast, 0.5 * acc.y * tFast * tFast, 0.0}, 1e-10));
    REQUIRE(pool.velocities[4].isApproxEqual({vel.x, acc.y * tFast, 0.0}, 1e-11));

    // Particle 5 (kStatic): untouched anchor, zero acceleration
    REQUIRE(pool.positions[5].isApproxEqual({5.0, -5.0, 0.0}, 0.0));
    REQUIRE(pool.velocities[5].isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(pool.accelerations[5].isApproxEqual({0.0, 0.0, 0.0}, 0.0));
}

void testDiagnosticsAndAdversarialFailureHandling() {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real inf = std::numeric_limits<Real>::infinity();

    // 1. Exact analytical metrics verification
    ParticlePool pool{};
    REQUIRE(pool.addParticle(1U, {.position = {2.0, 0.0, 0.0}, .velocity = {0.0, 3.0, 0.0}, .mass = 2.0, .charge = +1.5}));
    REQUIRE(pool.addParticle(2U, {.position = {-2.0, 0.0, 0.0}, .velocity = {0.0, -3.0, 0.0}, .mass = 2.0, .charge = -0.5}));
    REQUIRE(pool.addParticle(3U, {.position = {0.0, 0.0, 0.0}, .velocity = {0.0, 0.0, 0.0}, .mass = 6.0, .charge = +2.0, .flags = ParticleFlags::kStatic}));

    const PhysicsMetrics m = PhysicsDiagnostics::computeMetrics(pool);
    REQUIRE(m.totalParticles == 3U);
    REQUIRE(m.dynamicParticles == 2U);
    REQUIRE(m.staticParticles == 1U);
    REQUIRE(m.frozenParticles == 0U);
    REQUIRE(m.masslessParticles == 0U);
    REQUIRE(isRelativelyClose(m.totalMass, 10.0));
    REQUIRE(isRelativelyClose(m.totalCharge, 3.0));
    REQUIRE(m.centerOfMass.isApproxEqual({0.0, 0.0, 0.0}, 1e-14));
    REQUIRE(isRelativelyClose(m.kineticEnergy, 18.0));
    REQUIRE(isRelativelyClose(m.kineticTemperature, 6.0));
    REQUIRE(m.linearMomentum.isApproxEqual({0.0, 0.0, 0.0}, 1e-14));
    REQUIRE(m.angularMomentum.isApproxEqual({0.0, 0.0, 24.0}, 1e-14));
    REQUIRE(isRelativelyClose(m.maxSpeed, 3.0));

    // 2. Adversarial integrator & audit error detection
    Clock clock(1.0 / 60.0);
    PhysicsConstants badConst{};
    badConst.speedOfLight = -1.0;
    REQUIRE(Integrator::beginStep(pool, clock, badConst) == IntegratorStatus::InvalidConstants);
    REQUIRE(Integrator::endStep(pool, clock, badConst) == IntegratorStatus::InvalidConstants);
    REQUIRE(Integrator::enforceSpeedLimit(pool, badConst) == IntegratorStatus::InvalidConstants);

    const AuditResult badConstAudit = PhysicsDiagnostics::auditFiniteAndSpeedLimit(pool, badConst);
    REQUIRE(!badConstAudit.passed && badConstAudit.reason == AuditFailureReason::ConstantsInvalid);

    PhysicsConstants goodConst{};
    {
        ParticlePool brokenPool = pool;
        brokenPool.masses.pop_back();
        REQUIRE(Integrator::beginStep(brokenPool, clock, goodConst) == IntegratorStatus::InvalidPool);
        REQUIRE(Integrator::applyForcesToAccelerations(brokenPool) == IntegratorStatus::InvalidPool);
        REQUIRE(Integrator::endStep(brokenPool, clock, goodConst) == IntegratorStatus::InvalidPool);
        const AuditResult r = PhysicsDiagnostics::auditFiniteAndSpeedLimit(brokenPool, goodConst);
        REQUIRE(!r.passed && r.reason == AuditFailureReason::PoolInvalid);
    }
    {
        ParticlePool nanPool = pool;
        nanPool.forces[1].x = nan;
        REQUIRE(Integrator::applyForcesToAccelerations(nanPool) == IntegratorStatus::NonFiniteState);
        const AuditResult r = PhysicsDiagnostics::auditFiniteAndSpeedLimit(nanPool, goodConst);
        REQUIRE(!r.passed && r.reason == AuditFailureReason::NonFiniteValue && r.firstInvalidIndex == 1U);
    }
    {
        ParticlePool overflowPool = pool;
        overflowPool.accelerations[0] = {1e308, 0.0, 0.0};
        overflowPool.velocities[0] = {1e308, 0.0, 0.0};
        PhysicsConstants hugeConst{};
        hugeConst.setSpeedLimitEnabled(false);
        Clock bigClock(10.0);
        REQUIRE(Integrator::beginStep(overflowPool, bigClock, hugeConst) == IntegratorStatus::NonFiniteState);
    }
    {
        REQUIRE(std::isnan(PhysicsDiagnostics::relativeEnergyDrift(nan, 1.0)));
        REQUIRE(std::isnan(PhysicsDiagnostics::relativeEnergyDrift(1.0, inf)));
        REQUIRE(isRelativelyClose(PhysicsDiagnostics::relativeEnergyDrift(1.0001, 1.0), 1e-4, 1e-9));
    }
}

} // namespace

void runIntegratorTests() {
    testInertiaNewtonFirstLaw();
    testConstantAccelerationBallisticExactness();
    testHarmonicOscillatorSymplecticEnergyConservation();
    testUniversalSpeedOfLightCapAndDirectionPreservation();
    testLuciferLocalTimeDilationSelectiveFreezeAndStatic();
    testDiagnosticsAndAdversarialFailureHandling();
}

} // namespace demiurge::test