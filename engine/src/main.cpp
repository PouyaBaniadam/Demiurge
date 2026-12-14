#include "demiurge/physics/PhysicsConstants.hpp"
#include "demiurge/physics/PhysicsDiagnostics.hpp"
#include "demiurge/physics/PhysicsSystem.hpp"
#include "demiurge/physics/PhysicsWorld.hpp"
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>

int main() {
    using namespace demiurge;

    // Load tunable Layer 1 constants from external config when launched from repo root.
    PhysicsConstants constants{};
    const std::filesystem::path configPath = "config/universe_constants.json";
    const bool loadedExternalConfig =
        std::filesystem::exists(configPath) &&
        (PhysicsConstants::loadFromFile(configPath, constants) == ConfigLoadStatus::Ok);

    constexpr Real kFixedDt = 0.002;
    constexpr Tick kBootTicks = 5000U; // 10.0 simulation seconds at 500 Hz

    PhysicsWorld world = PhysicsWorld::create(kDefaultRngSeed, constants, kFixedDt, 0U);

    // Spawn a deterministic, zero-net-momentum 6-body interacting cluster outside the LJ core.
    const Vec3 positions[6] = {
        {-1.8,  0.0,  0.0}, {+1.8,  0.0,  0.0},
        { 0.0, -1.8,  0.0}, { 0.0, +1.8,  0.0},
        { 0.0,  0.0, -1.8}, { 0.0,  0.0, +1.8}
    };
    const Vec3 velocities[6] = {
        { 0.0, +0.45, +0.10}, { 0.0, -0.45, -0.10},
        {-0.35,  0.0, +0.25}, {+0.35,  0.0, -0.25},
        {+0.15, -0.30,  0.0}, {-0.15, +0.30,  0.0}
    };
    const Real charges[6] = {+0.5, -0.5, +0.25, -0.25, +0.4, -0.4};

    for (std::size_t i = 0U; i < 6U; ++i) {
        const EntityID id = world.spawnParticle({
            .position = positions[i],
            .velocity = velocities[i],
            .mass = 1.0 + (0.25 * static_cast<Real>(i % 3U)),
            .charge = charges[i],
            .spin = (i % 2U == 0U) ? 0.5 : -0.5,
            .speciesId = static_cast<std::uint32_t>(i % 3U)
        });
        if (id == kInvalidEntityID) {
            std::cerr << "[Demiurge] Failed to spawn initial particle " << i << ".\n";
            return EXIT_FAILURE;
        }
    }

    PhysicsSystem system;
    if (system.primeAccelerations(world) != PhysicsStatus::Ok) {
        std::cerr << "[Demiurge] Fatal error during initial force priming.\n";
        return EXIT_FAILURE;
    }

    const Real initialEnergy = system.computeTotalEnergy(world);

    if (system.stepTicks(world, kBootTicks) != PhysicsStatus::Ok) {
        std::cerr << "[Demiurge] Fatal error during headless physics simulation.\n";
        return EXIT_FAILURE;
    }

    const AuditResult audit =
        PhysicsDiagnostics::auditFiniteAndSpeedLimit(world.particles, world.constants);
    if (!audit.passed) {
        std::cerr << "[Demiurge] Post-run numerical safety audit failed.\n";
        return EXIT_FAILURE;
    }

    const Real finalEnergy = system.computeTotalEnergy(world);
    const Real relDrift = PhysicsDiagnostics::relativeEnergyDrift(finalEnergy, initialEnergy);
    const PhysicsMetrics metrics = PhysicsDiagnostics::computeMetrics(world.particles);
    const std::uint64_t worldHash = PhysicsSystem::computeWorldHash(world);

    std::cout << "[Demiurge Engine | Layers 0–1 Ready]\n"
              << "  Config      : " << (loadedExternalConfig ? "config/universe_constants.json" : "built-in defaults") << "\n"
              << "  Seed        : 0x" << std::hex << std::uppercase << world.core.initialSeed << std::dec << "\n"
              << "  Branch ID   : " << world.core.branchId << "\n"
              << "  Particles   : " << world.particles.size() << "\n"
              << "  Current Tick: " << world.core.clock.currentTick()
              << " (" << std::fixed << std::setprecision(2) << world.core.clock.elapsedTime() << "s)\n"
              << "  Energy (E0) : " << std::setprecision(6) << initialEnergy << "\n"
              << "  Energy (Ef) : " << finalEnergy << " (rel drift: "
              << std::scientific << std::setprecision(3) << relDrift << ")\n"
              << "  Temp (Tkin) : " << std::fixed << std::setprecision(6) << metrics.kineticTemperature << "\n"
              << "  World Hash  : 0x" << std::hex << std::uppercase
              << std::setw(16) << std::setfill('0') << worldHash << std::dec << "\n";

    return EXIT_SUCCESS;
}

