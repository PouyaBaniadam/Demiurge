#include "chemistry/ChemistryTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/chemistry/EnergySource.hpp"
#include "demiurge/chemistry/ThermalBoundary.hpp"
#include "demiurge/chemistry/ThermalField.hpp"
#include "demiurge/core/Clock.hpp"
#include "demiurge/core/DeterministicRNG.hpp"
#include "demiurge/physics/FieldInterface.hpp"
#include "demiurge/physics/Integrator.hpp"
#include "demiurge/physics/PhysicsDiagnostics.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>
#include <vector>

namespace demiurge::test {

// --- Compile-Time ABI Contracts: Subtask 2.3 ---
static_assert(sizeof(ThermalBoundary) == 64,
              "ThermalBoundary must remain exactly 64 bytes with zero implicit padding.");
static_assert(alignof(ThermalBoundary) == alignof(Real), "ThermalBoundary alignment mismatch.");
static_assert(std::is_trivially_copyable_v<ThermalBoundary>, "ThermalBoundary must be trivially copyable.");
static_assert(std::is_standard_layout_v<ThermalBoundary>, "ThermalBoundary must have standard layout.");

static_assert(sizeof(EnergySource) == 128,
              "EnergySource must remain exactly 128 bytes with zero implicit padding.");
static_assert(alignof(EnergySource) == alignof(Real), "EnergySource alignment mismatch.");
static_assert(std::is_trivially_copyable_v<EnergySource>, "EnergySource must be trivially copyable.");
static_assert(std::is_standard_layout_v<EnergySource>, "EnergySource must have standard layout.");

namespace {

void testSoftBoxWallFieldConservativeAndSymplecticBounce() {
    ThermalBoundary box{};
    box.minBounds = {-2.0, -3.0, -1.5};
    box.maxBounds = {+2.0, +3.0, +1.5};
    box.wallStiffness = 80.0;
    box.setEnabled(true);
    REQUIRE(box.isValid());
    REQUIRE(isRelativelyClose(box.volume(), 4.0 * 6.0 * 3.0, 1e-14));

    // Dirty 0xAA memory round-trip on ThermalBoundary
    std::byte raw[sizeof(ThermalBoundary)]{};
    std::memcpy(raw, &box, sizeof(ThermalBoundary));
    alignas(ThermalBoundary) std::byte dirty[sizeof(ThermalBoundary)];
    std::memset(dirty, 0xAA, sizeof(dirty));
    std::memcpy(dirty, raw, sizeof(ThermalBoundary));
    ThermalBoundary restored{};
    std::memcpy(&restored, dirty, sizeof(ThermalBoundary));
    REQUIRE(box.bitEquals(restored));

    SoftBoxWallField wallField(&box);
    REQUIRE(wallField.isValid());

    // 1. Exact boundary has analytically zero potential and zero force
    const Vec3 exactBoundaryCorner{2.0, -3.0, 1.5};
    REQUIRE(wallField.samplePotential(FieldSampleQuery{.position = exactBoundaryCorner}) == 0.0);
    REQUIRE(wallField.sampleForce(FieldSampleQuery{.position = exactBoundaryCorner}).isApproxEqual({0.0, 0.0, 0.0}, 0.0));

    // Central-difference F = -grad(U_wall) across interior, face exterior, edge exterior, and corner exterior
    constexpr Real h = 1e-6;
    const std::array<Vec3, 6> probePoints = {{
        { 0.0,  0.0,  0.0},   // Strictly interior
        { 1.8, -2.7,  1.3},   // Interior near corner
        { 2.5,  0.0,  0.0},   // Outside +X face
        {-2.4, -3.3,  0.0},   // Outside -X/-Y edge
        { 2.6,  3.4, -2.1},   // Outside 3D corner
        {-2.2,  3.1,  1.9}    // Another 3D corner
    }};

    for (const Vec3& p : probePoints) {
        const FieldSampleQuery q{.position = p, .mass = 1.0};
        const Vec3 fAnalytic = wallField.sampleForce(q);
        auto uAt = [&](const Vec3& pt) {
            return wallField.samplePotential(FieldSampleQuery{.position = pt, .mass = 1.0});
        };
        const Vec3 fNumeric{
            -(uAt({p.x + h, p.y, p.z}) - uAt({p.x - h, p.y, p.z})) / (2.0 * h),
            -(uAt({p.x, p.y + h, p.z}) - uAt({p.x, p.y - h, p.z})) / (2.0 * h),
            -(uAt({p.x, p.y, p.z + h}) - uAt({p.x, p.y, p.z - h})) / (2.0 * h)
        };
        REQUIRE(fAnalytic.isApproxEqual(fNumeric, 1e-6));
    }

    // 2. 10,000-tick symplectic Velocity Verlet confinement of bouncing particles
    Clock clock(0.002);
    PhysicsConstants physConst{};
    physConst.setSpeedLimitEnabled(false);

    ParticlePool pool{};
    REQUIRE(pool.addParticle(1U, {.position = {0.0, 0.0, 0.0}, .velocity = {4.2, -3.5, 2.7}, .mass = 1.5}));
    REQUIRE(pool.addParticle(2U, {.position = {1.5, -2.0, 1.0}, .velocity = {-3.0, 4.5, -2.1}, .mass = 2.0}));

    auto evalWall = [&]() {
        pool.clearForces();
        REQUIRE(accumulateFieldForces(pool, wallField) == ForceStatus::Ok);
        REQUIRE(Integrator::applyForcesToAccelerations(pool) == IntegratorStatus::Ok);
    };
    auto totalWallEnergy = [&]() -> Real {
        const PhysicsMetrics m = PhysicsDiagnostics::computeMetrics(pool);
        Real u = 0.0;
        for (std::size_t i = 0U; i < pool.size(); ++i) {
            u += wallField.samplePotential(FieldSampleQuery{.position = pool.positions[i], .mass = pool.masses[i]});
        }
        return m.kineticEnergy + u;
    };

    evalWall();
    const Real E0 = totalWallEnergy();
    Real maxDrift = 0.0;
    for (Tick t = 0U; t < 10000ULL; ++t) {
        REQUIRE(Integrator::beginStep(pool, clock, physConst) == IntegratorStatus::Ok);
        evalWall();
        REQUIRE(Integrator::endStep(pool, clock, physConst) == IntegratorStatus::Ok);
        REQUIRE(clock.stepTick());
        if ((t & 0xFFU) == 0U) {
            maxDrift = std::max(maxDrift, PhysicsDiagnostics::relativeEnergyDrift(totalWallEnergy(), E0));
        }
    }

    REQUIRE(maxDrift <= 1e-4);
    REQUIRE(PhysicsDiagnostics::relativeEnergyDrift(totalWallEnergy(), E0) <= 1e-4);
    // Particles remain tightly confined near box bounds
    for (std::size_t i = 0U; i < pool.size(); ++i) {
        REQUIRE(std::abs(pool.positions[i].x) < 3.0);
        REQUIRE(std::abs(pool.positions[i].y) < 4.0);
        REQUIRE(std::abs(pool.positions[i].z) < 2.5);
    }

    // Invalid boundaries rejected
    ThermalBoundary bad = box;
    bad.maxBounds.x = bad.minBounds.x;
    REQUIRE(!bad.isValid());
    bad = box;
    bad.wallStiffness = 0.0;
    REQUIRE(!bad.isValid());
}

void testThermalFieldDiffusionCflConservationAndSecondLaw() {
    // 1. Insulated Neumann 9x9x9 grid with a hot central spike:
    //    First Law: exact E_thermal conservation; Second Law: strictly non-decreasing entropy.
    ThermalField field{};
    REQUIRE(field.initialize(9U, 9U, 9U, 1.0, Vec3{-4.0, -4.0, -4.0},
                             0.5, 10.0, ThermalBoundaryMode::NeumannInsulated, 0.5));
    REQUIRE(field.isValid());
    REQUIRE(field.temperatureGrid.setNode(4U, 4U, 4U, 50.0));
    REQUIRE(field.temperatureGrid.setNode(3U, 4U, 4U, 20.0));

    const Real e0 = field.totalThermalEnergy();
    Real prevEntropy = field.computeThermalEntropy(1e-6);
    const Real initialPeak = field.temperatureGrid.getNode(4U, 4U, 4U);

    ChemistryConstants chemConst{};
    chemConst.thermalDiffusivity = 0.4;
    ThermalSystem sys{};
    sys.reserveScratch(field.temperatureGrid.totalNodes());

    for (int step = 0; step < 200; ++step) {
        Real boundaryFlux = 999.0;
        std::uint32_t substeps = 0U;
        REQUIRE(sys.stepDiffusion(field, 0.1, chemConst, &boundaryFlux, &substeps) == ThermalStatus::Ok);
        REQUIRE(boundaryFlux == 0.0);
        REQUIRE(substeps == 1U);
        REQUIRE(field.isValid());

        const Real sNow = field.computeThermalEntropy(1e-6);
        REQUIRE(sNow >= prevEntropy - 1e-12); // Discrete Second Law (Jensen's inequality)
        prevEntropy = sNow;
    }

    const Real eFinal = field.totalThermalEnergy();
    REQUIRE(isRelativelyClose(eFinal, e0, 1e-12));
    REQUIRE(field.temperatureGrid.getNode(4U, 4U, 4U) < initialPeak * 0.25);
    REQUIRE(field.temperatureGrid.getNode(0U, 0U, 0U) > 0.5); // Heat reached corners

    // 2. Aggressive CFL test: raw r = alpha * dt / h^2 = 1.2 >> 1/6 -> auto-substeps cleanly!
    ChemistryConstants fastDiff = chemConst;
    fastDiff.thermalDiffusivity = 12.0;
    fastDiff.maxDiffusionSubsteps = 32U;

    const Real eBeforeCfl = field.totalThermalEnergy();
    std::uint32_t cflSubsteps = 0U;
    REQUIRE(sys.stepDiffusion(field, 0.1, fastDiff, nullptr, &cflSubsteps) == ThermalStatus::Ok);
    REQUIRE(cflSubsteps == 10U); // ceil(1.2 / 0.125) = 10
    REQUIRE(field.isValid());
    REQUIRE(isRelativelyClose(field.totalThermalEnergy(), eBeforeCfl, 1e-12));

    // Exceeding maxDiffusionSubsteps fails safely without corrupting grid
    fastDiff.maxDiffusionSubsteps = 4U;
    const ThermalField snapshotBeforeFail = field;
    REQUIRE(sys.stepDiffusion(field, 0.1, fastDiff) == ThermalStatus::SubstepLimitExceeded);
    REQUIRE(field.bitEquals(snapshotBeforeFail));

    // 3. DirichletFixedAmbient mode: hot interior cools toward ambient 0.2 with exact flux accounting
    ThermalField dirField{};
    REQUIRE(dirField.initialize(7U, 7U, 7U, 1.0, Vec3{-3.0, -3.0, -3.0},
                                5.0, 8.0, ThermalBoundaryMode::DirichletFixedAmbient, 0.2));
    const Real eDir0 = dirField.totalThermalEnergy();
    Real cumulativeBoundaryFlux = 0.0;
    for (int step = 0; step < 50; ++step) {
        Real stepFlux = 0.0;
        REQUIRE(sys.stepDiffusion(dirField, 0.1, chemConst, &stepFlux) == ThermalStatus::Ok);
        cumulativeBoundaryFlux += stepFlux;
    }
    const Real eDirFinal = dirField.totalThermalEnergy();
    REQUIRE(eDirFinal < eDir0);
    REQUIRE(cumulativeBoundaryFlux < 0.0);
    REQUIRE(isRelativelyClose(eDirFinal - eDir0, cumulativeBoundaryFlux, 1e-11));
    REQUIRE(isRelativelyClose(dirField.temperatureGrid.getNode(0U, 3U, 3U), 0.2, 1e-14));
}

void testStatelessGaussianTwoWayConservationAndEquipartition() {
    // 1. Stateless Marsaglia Polar Gaussian normality & determinism check (30,000 3D samples)
    DeterministicRNG rngA(0x6A0551A0000023ULL);
    DeterministicRNG rngB(0x6A0551A0000023ULL);
    constexpr std::size_t kSamples = 30000U;
    Vec3 sum{0.0, 0.0, 0.0};
    Vec3 sumSq{0.0, 0.0, 0.0};

    for (std::size_t i = 0U; i < kSamples; ++i) {
        const Vec3 gA = ThermalSystem::sampleStandardNormalVec3(rngA);
        const Vec3 gB = ThermalSystem::sampleStandardNormalVec3(rngB);
        REQUIRE(gA.isFinite());
        REQUIRE(gA.x == gB.x && gA.y == gB.y && gA.z == gB.z);
        sum += gA;
        sumSq += Vec3{gA.x * gA.x, gA.y * gA.y, gA.z * gA.z};
    }
    const Vec3 mean = sum / static_cast<Real>(kSamples);
    const Vec3 var{
        (sumSq.x / static_cast<Real>(kSamples)) - (mean.x * mean.x),
        (sumSq.y / static_cast<Real>(kSamples)) - (mean.y * mean.y),
        (sumSq.z / static_cast<Real>(kSamples)) - (mean.z * mean.z)
    };
    REQUIRE(std::abs(mean.x) < 0.025 && std::abs(mean.y) < 0.025 && std::abs(mean.z) < 0.025);
    REQUIRE(std::abs(var.x - 1.0) < 0.04 && std::abs(var.y - 1.0) < 0.04 && std::abs(var.z - 1.0) < 0.04);

    // 2. TwoWayConservative strict (K + E_thermal) conservation even near T = 0 cold floor
    ThermalField coldField{};
    REQUIRE(coldField.initialize(6U, 6U, 6U, 2.0, Vec3{-5.0, -5.0, -5.0},
                                 0.002, 1.0, ThermalBoundaryMode::NeumannInsulated, 0.0));

    ParticlePool pool{};
    DeterministicRNG rng(0x23C00B1EULL);
    for (std::size_t i = 0U; i < 40U; ++i) {
        const Vec3 p{rng.nextReal(-4.0, 4.0), rng.nextReal(-4.0, 4.0), rng.nextReal(-4.0, 4.0)};
        // First 20 are hot, next 20 are cold near T = 0 to torture-test maxExtractableHeatAt()
        const Vec3 v = (i < 20U) ? (rng.nextUnitVec3() * 3.0) : Vec3{0.01, 0.0, 0.0};
        REQUIRE(pool.addParticle(static_cast<EntityID>(i + 1U), {.position = p, .velocity = v, .mass = 2.0}));
    }
    // Add frozen, static, massless, and localTimeFactor = 0 immune particles
    REQUIRE(pool.addParticle(100U, {.position = {0.0, 0.0, 0.0}, .velocity = {5.0, 0.0, 0.0}, .mass = 2.0, .flags = ParticleFlags::kFrozen}));
    REQUIRE(pool.addParticle(101U, {.position = {0.0, 0.0, 0.0}, .velocity = {0.0, 0.0, 0.0}, .mass = 2.0, .flags = ParticleFlags::kStatic}));
    REQUIRE(pool.addParticle(102U, {.position = {0.0, 0.0, 0.0}, .velocity = {7.0, 0.0, 0.0}, .mass = 0.0}));
    REQUIRE(pool.addParticle(103U, {.position = {0.0, 0.0, 0.0}, .velocity = {4.0, 0.0, 0.0}, .mass = 2.0, .localTimeFactor = 0.0}));

    const Clock clock(0.05);
    PhysicsConstants physConst{};
    ChemistryConstants chemConst{};
    chemConst.thermalCouplingRate = 2.0;
    chemConst.setTwoWayThermalCouplingEnabled(true);

    const Real totalE0 = PhysicsDiagnostics::computeMetrics(pool).kineticEnergy + coldField.totalThermalEnergy();
    for (int step = 0; step < 100; ++step) {
        ThermalCouplingReport rep{};
        REQUIRE(ThermalSystem::coupleParticles(pool, coldField, clock, rng, physConst, chemConst, &rep) ==
                ThermalStatus::Ok);
        REQUIRE(rep.coupledParticleCount == 40U);
        REQUIRE(isRelativelyClose(rep.netEnergyToParticles + rep.netEnergyToField, 0.0, 1e-11));
        REQUIRE(coldField.isValid()); // Guarantees zero negative temperatures!
    }
    const Real totalEFinal = PhysicsDiagnostics::computeMetrics(pool).kineticEnergy + coldField.totalThermalEnergy();
    REQUIRE(isRelativelyClose(totalEFinal, totalE0, 1e-10));

    // Immune particles untouched
    REQUIRE(pool.velocities[40].isApproxEqual({5.0, 0.0, 0.0}, 0.0));
    REQUIRE(pool.velocities[41].isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(pool.velocities[42].isApproxEqual({7.0, 0.0, 0.0}, 0.0));
    REQUIRE(pool.velocities[43].isApproxEqual({4.0, 0.0, 0.0}, 0.0));

    // 3. Equipartition convergence (OneWayBath): cold gas heats to T=2.0, hot gas cools to T=0.5
    auto runEquipartitionCheck = [&](Real initialSpeed, Real bathTemp) -> Real {
        ThermalField bath{};
        REQUIRE(bath.initialize(4U, 4U, 4U, 4.0, Vec3{-6.0, -6.0, -6.0}, bathTemp, 10.0));
        ParticlePool gas{};
        DeterministicRNG eqRng(0xE001BA27ULL);
        for (std::size_t i = 0U; i < 200U; ++i) {
            REQUIRE(gas.addParticle(static_cast<EntityID>(i + 1U), {
                .position = {eqRng.nextReal(-4.0, 4.0), eqRng.nextReal(-4.0, 4.0), eqRng.nextReal(-4.0, 4.0)},
                .velocity = eqRng.nextUnitVec3() * initialSpeed,
                .mass = 1.5
            }));
        }
        ChemistryConstants bathConst{};
        bathConst.thermalCouplingRate = 3.0;
        bathConst.setTwoWayThermalCouplingEnabled(false);
        for (int s = 0; s < 80; ++s) {
            REQUIRE(ThermalSystem::coupleParticles(gas, bath, clock, eqRng, physConst, bathConst) ==
                    ThermalStatus::Ok);
        }
        return PhysicsDiagnostics::computeMetrics(gas).kineticTemperature;
    };

    const Real heatedT = runEquipartitionCheck(0.05, 2.0);
    const Real cooledT = runEquipartitionCheck(5.0, 0.5);
    REQUIRE(heatedT > 1.65 && heatedT < 2.35);
    REQUIRE(cooledT > 0.35 && cooledT < 0.65);
}

void testEnergySourcesAndSteadyThermalGradient() {
    // 1. Dirty 0xAA ABI check on EnergySource
    const EnergySource sun = EnergySource::makePointEmitter(1U, {0.0, 0.0, 0.0}, 2.5, 20.0);
    REQUIRE(sun.isValid());
    std::byte raw[sizeof(EnergySource)]{};
    std::memcpy(raw, &sun, sizeof(EnergySource));
    alignas(EnergySource) std::byte dirty[sizeof(EnergySource)];
    std::memset(dirty, 0xAA, sizeof(dirty));
    std::memcpy(dirty, raw, sizeof(EnergySource));
    EnergySource restored{};
    std::memcpy(&restored, dirty, sizeof(EnergySource));
    REQUIRE(sun.bitEquals(restored));

    // 2. Point emitter exact power injection & cooling sink floor protection
    ThermalField field{};
    REQUIRE(field.initialize(7U, 7U, 7U, 1.0, Vec3{-3.0, -3.0, -3.0}, 0.1, 5.0));
    ChemistryConstants chemConst{};
    EnergySourceSystem srcSys{};

    const Real e0 = field.totalThermalEnergy();
    EnergyFluxReport flux{};
    REQUIRE(srcSys.applySources({sun}, field, 0.25, chemConst, &flux) == ThermalStatus::Ok);
    REQUIRE(isRelativelyClose(flux.energyInjected, 5.0, 1e-12)); // 20.0 * 0.25
    REQUIRE(flux.energyExtracted == 0.0);
    REQUIRE(isRelativelyClose(field.totalThermalEnergy() - e0, 5.0, 1e-12));

    // Aggressive cooling sink must clamp cleanly at T = 0 and report exact extracted heat
    const EnergySource deepFreeze = EnergySource::makePointEmitter(2U, {0.0, 0.0, 0.0}, 2.5, -10000.0);
    const Real eBeforeFreeze = field.totalThermalEnergy();
    REQUIRE(srcSys.applySources({deepFreeze}, field, 1.0, chemConst, &flux) == ThermalStatus::Ok);
    REQUIRE(field.isValid()); // Zero negative temperatures
    REQUIRE(flux.energyInjected == 0.0 && flux.energyExtracted > 0.0);
    REQUIRE(isRelativelyClose(eBeforeFreeze - field.totalThermalEnergy(), flux.energyExtracted, 1e-11));

    // 3. DirectionalRadiation heats top surface (+Y) more strongly than bottom (-Y)
    ThermalField radField{};
    REQUIRE(radField.initialize(5U, 7U, 5U, 1.0, Vec3{-2.0, -3.0, -2.0}, 0.0, 2.0));
    const EnergySource sunlight = EnergySource::makeDirectionalRadiation(
        3U, {0.0, 0.0, 0.0}, {2.0, 3.0, 2.0}, {0.0, -1.0, 0.0}, 100.0, 0.8);
    REQUIRE(srcSys.applySources({sunlight}, radField, 1.0, chemConst, &flux) == ThermalStatus::Ok);
    REQUIRE(isRelativelyClose(flux.energyInjected, 100.0, 1e-11));
    REQUIRE(isRelativelyClose(radField.totalThermalEnergy(), 100.0, 1e-11));
    const Real topTemp = radField.temperatureGrid.getNode(2U, 6U, 2U);
    const Real midTemp = radField.temperatureGrid.getNode(2U, 3U, 2U);
    const Real botTemp = radField.temperatureGrid.getNode(2U, 0U, 2U);
    REQUIRE(topTemp > midTemp && midTemp > botTemp && botTemp > 0.0);

    // 4. Steady-state 3D thermal gradient: Hot reservoir at x = -5, Cold reservoir at x = +5
    ThermalField bar{};
    REQUIRE(bar.initialize(11U, 5U, 5U, 1.0, Vec3{-5.0, -2.0, -2.0},
                           1.0, 4.0, ThermalBoundaryMode::NeumannInsulated, 1.0));
    const EnergySource hotWall = EnergySource::makeThermalReservoir(
        10U, {-5.0, 0.0, 0.0}, {0.25, 2.5, 2.5}, 10.0, 20.0);
    const EnergySource coldWall = EnergySource::makeThermalReservoir(
        11U, {+5.0, 0.0, 0.0}, {0.25, 2.5, 2.5}, 0.5, 20.0);
    const std::vector<EnergySource> gradientSources = {hotWall, coldWall};

    ThermalSystem thermalSys{};
    ChemistryConstants gradConst{};
    gradConst.thermalDiffusivity = 0.8;

    const Real eBar0 = bar.totalThermalEnergy();
    Real totalInjected = 0.0;
    Real totalExtracted = 0.0;

    for (int step = 0; step < 300; ++step) {
        EnergyFluxReport stepFlux{};
        REQUIRE(srcSys.applySources(gradientSources, bar, 0.1, gradConst, &stepFlux) == ThermalStatus::Ok);
        totalInjected += stepFlux.energyInjected;
        totalExtracted += stepFlux.energyExtracted;
        REQUIRE(thermalSys.stepDiffusion(bar, 0.1, gradConst) == ThermalStatus::Ok);
    }

    // Exact First-Law energy balance across 300 ticks of non-equilibrium heat transport!
    const Real eBarFinal = bar.totalThermalEnergy();
    REQUIRE(isRelativelyClose(eBarFinal - eBar0, totalInjected - totalExtracted, 1e-10));
    REQUIRE(totalInjected > 0.0 && totalExtracted > 0.0);

    // Strict monotonic temperature gradient from hot left (ix = 0) to cold right (ix = 10)
    for (std::size_t ix = 0U; ix + 1U < 11U; ++ix) {
        const Real tLeft = bar.temperatureGrid.getNode(ix, 2U, 2U);
        const Real tRight = bar.temperatureGrid.getNode(ix + 1U, 2U, 2U);
        REQUIRE(tLeft > tRight);
    }
    REQUIRE(bar.temperatureGrid.getNode(0U, 2U, 2U) > 9.0);
    REQUIRE(bar.temperatureGrid.getNode(10U, 2U, 2U) < 1.0);
}

} // namespace

void runThermodynamicsTests() {
    testSoftBoxWallFieldConservativeAndSymplecticBounce();
    testThermalFieldDiffusionCflConservationAndSecondLaw();
    testStatelessGaussianTwoWayConservationAndEquipartition();
    testEnergySourcesAndSteadyThermalGradient();
}

} // namespace demiurge::test