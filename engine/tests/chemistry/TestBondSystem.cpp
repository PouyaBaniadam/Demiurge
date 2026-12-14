#include "chemistry/ChemistryTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/chemistry/BondGraph.hpp"
#include "demiurge/chemistry/BondSystem.hpp"
#include "demiurge/core/Clock.hpp"
#include "demiurge/physics/ForceLaws.hpp"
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

// --- Compile-Time ABI Contracts: Subtask 2.2 ---
static_assert(sizeof(ChemicalBond) == 80,
              "ChemicalBond must remain exactly 80 bytes with zero implicit padding.");
static_assert(alignof(ChemicalBond) == alignof(Real), "ChemicalBond alignment mismatch.");
static_assert(std::is_trivially_copyable_v<ChemicalBond>, "ChemicalBond must be trivially copyable.");
static_assert(std::is_standard_layout_v<ChemicalBond>, "ChemicalBond must have standard layout.");

namespace {

void testBondGraphLayoutOrderingAndValidation() {
    const SpeciesTable species = SpeciesTable::createPrebioticDefaults();
    const BondRule* ccRule = species.getBondRule(StandardSpecies::kCarbon, StandardSpecies::kCarbon);
    REQUIRE(ccRule != nullptr && ccRule->isBondingEnabled());

    BondGraph graph{};
    REQUIRE(graph.empty() && graph.size() == 0U && graph.isValid(true));

    // Insert endpoints out of order (10, 3) -> must canonicalize to (3, 10)
    const BondID b1 = graph.addBondFromRule(10U, 3U, *ccRule, 5U);
    const BondID b2 = graph.addBondFromRule(2U, 8U, *ccRule, 6U);
    const BondID b3 = graph.addBondFromRule(3U, 5U, *ccRule, 7U);
    REQUIRE(b1 == 1U && b2 == 2U && b3 == 3U);
    REQUIRE(graph.nextBondId == 4U);
    REQUIRE(graph.size() == 3U);
    REQUIRE(graph.isValid(true));

    // Verify strict canonical sort order: (2,8), (3,5), (3,10)
    REQUIRE(graph.bonds[0].entityA == 2U && graph.bonds[0].entityB == 8U);
    REQUIRE(graph.bonds[1].entityA == 3U && graph.bonds[1].entityB == 5U);
    REQUIRE(graph.bonds[2].entityA == 3U && graph.bonds[2].entityB == 10U);
    REQUIRE(graph.hasBond(10U, 3U) && graph.hasBond(3U, 10U));
    REQUIRE(graph.countBondsForEntity(3U) == 2U);

    // Dirty 0xAA memory round-trip on ChemicalBond proves zero implicit padding
    std::byte raw[sizeof(ChemicalBond)]{};
    std::memcpy(raw, &graph.bonds[0], sizeof(ChemicalBond));
    alignas(ChemicalBond) std::byte dirty[sizeof(ChemicalBond)];
    std::memset(dirty, 0xAA, sizeof(dirty));
    std::memcpy(dirty, raw, sizeof(ChemicalBond));
    ChemicalBond restored{};
    std::memcpy(&restored, dirty, sizeof(ChemicalBond));
    REQUIRE(graph.bonds[0].bitEquals(restored));

    // Transactional rejections must NEVER consume nextBondId or mutate bonds
    const BondGraph backup = graph;
    REQUIRE(graph.addBondFromRule(3U, 10U, *ccRule, 8U) == kInvalidBondID);  // Duplicate
    REQUIRE(graph.addBondFromRule(10U, 3U, *ccRule, 8U) == kInvalidBondID);  // Reversed duplicate
    REQUIRE(graph.addBondFromRule(4U, 4U, *ccRule, 8U) == kInvalidBondID);   // Self-bond
    REQUIRE(graph.addBondFromRule(0U, 4U, *ccRule, 8U) == kInvalidBondID);   // Invalid entity ID
    REQUIRE(graph.addBond(1U, 9U, -1.0, 1.1, 2.0, 0.5, 2.0, 8U) == kInvalidBondID);
    REQUIRE(graph.addBond(1U, 9U, 5.0, 1.1, 2.0, 1.2, 2.0, 8U) == kInvalidBondID); // r_min > r_0
    REQUIRE(graph.addBond(1U, 9U, 5.0, 1.1, 2.0, 0.5, 2.0, 8U, 4U) == kInvalidBondID); // order > 3
    REQUIRE(graph.bitEquals(backup));

    // BondID overflow protection
    BondGraph maxIdGraph = graph;
    maxIdGraph.nextBondId = std::numeric_limits<BondID>::max();
    REQUIRE(maxIdGraph.addBondFromRule(20U, 21U, *ccRule, 9U) == kInvalidBondID);

    // Removals preserve canonical sort order
    REQUIRE(graph.removeBond(8U, 2U));
    REQUIRE(!graph.removeBond(8U, 2U));
    REQUIRE(graph.size() == 2U);
    REQUIRE(graph.removeBondsInvolving(3U) == 2U);
    REQUIRE(graph.empty() && graph.isValid(true));

    // Tampering caught by isValid()
    {
        BondGraph bad = backup;
        std::swap(bad.bonds[0], bad.bonds[1]);
        REQUIRE(!bad.isValid(true));
    }
    {
        BondGraph bad = backup;
        bad.bonds[1].bondId = bad.bonds[0].bondId;
        REQUIRE(!bad.isValid(true));
    }
    {
        BondGraph bad = backup;
        bad.bonds[0].bondId = bad.nextBondId;
        REQUIRE(!bad.isValid(true));
    }
}

void testMorseConservativeGradientContinuityAndThirdLaw() {
    ChemicalBond bond{};
    bond.bondId = 1U;
    bond.entityA = 1U;
    bond.entityB = 2U;
    bond.bondEnergy = 8.5;
    bond.equilibriumLength = 1.15;
    bond.morseAlpha = 2.1;
    bond.minClampRadius = 0.5;
    bond.breakRadius = 2.2;
    REQUIRE(bond.isValid());

    constexpr Real h = 1e-6;
    const Vec3 dir = Vec3{-2.0, 3.0, 6.0}.normalized();

    // 1. 3D Central-difference F = -grad_i(V_SM) across core, r_min, r_0, stretched, near-break, beyond-break
    const std::array<Real, 10> radii = {0.05, 0.30, 0.49, 0.51, 0.85, 1.15, 1.55, 2.10, 2.199, 2.60};
    for (const Real r : radii) {
        const Vec3 posJ = dir * r;
        const Vec3 fAnalytic = BondSystem::morseForceOnI(posJ, bond);

        auto potentialAtPosI = [&](const Vec3& posI) {
            return BondSystem::morsePotential((posJ - posI).lengthSquared(), bond);
        };
        const Real dUx = (potentialAtPosI({+h, 0.0, 0.0}) - potentialAtPosI({-h, 0.0, 0.0})) / (2.0 * h);
        const Real dUy = (potentialAtPosI({0.0, +h, 0.0}) - potentialAtPosI({0.0, -h, 0.0})) / (2.0 * h);
        const Real dUz = (potentialAtPosI({0.0, 0.0, +h}) - potentialAtPosI({0.0, 0.0, -h})) / (2.0 * h);
        const Vec3 fNumeric{-dUx, -dUy, -dUz};

        REQUIRE(fAnalytic.isFinite());
        REQUIRE(isRelativelyClose(fAnalytic.x, fNumeric.x, 1e-6));
        REQUIRE(isRelativelyClose(fAnalytic.y, fNumeric.y, 1e-6));
        REQUIRE(isRelativelyClose(fAnalytic.z, fNumeric.z, 1e-6));
    }

    // 2. Exact zero potential & force at and beyond breakRadius (zero-impulse dissociation!)
    REQUIRE(BondSystem::morsePotential(bond.breakRadius * bond.breakRadius, bond) == 0.0);
    REQUIRE(BondSystem::morsePotential(9.0, bond) == 0.0);
    REQUIRE(BondSystem::morseScalarForce(bond.breakRadius, bond) == 0.0);
    REQUIRE(BondSystem::morseForceOnI({bond.breakRadius, 0.0, 0.0}, bond).isApproxEqual({0.0, 0.0, 0.0}, 0.0));

    const Real rJustInsideBreak = bond.breakRadius - 1e-7;
    REQUIRE(std::abs(BondSystem::morsePotential(rJustInsideBreak * rJustInsideBreak, bond)) < 1e-10);
    REQUIRE(std::abs(BondSystem::morseScalarForce(rJustInsideBreak, bond)) < 1e-5);

    // 3. C1 continuity across core-clamp boundary r_min
    const Real rBelow = bond.minClampRadius - 1e-8;
    const Real rAbove = bond.minClampRadius + 1e-8;
    REQUIRE(isRelativelyClose(BondSystem::morsePotential(rBelow * rBelow, bond),
                              BondSystem::morsePotential(rAbove * rAbove, bond), 1e-5));
    REQUIRE(isRelativelyClose(BondSystem::morseScalarForce(rBelow, bond),
                              BondSystem::morseScalarForce(rAbove, bond), 1e-5));

    // 4. Singularity immunity at r = 0 and r = 1e-15
    REQUIRE(BondSystem::morseForceOnI({0.0, 0.0, 0.0}, bond).isApproxEqual({0.0, 0.0, 0.0}, 0.0));
    REQUIRE(std::isfinite(BondSystem::morsePotential(0.0, bond)));
    const Vec3 fTiny = BondSystem::morseForceOnI({1e-15, 0.0, 0.0}, bond);
    REQUIRE(fTiny.isFinite());
    REQUIRE(fTiny.length() <= std::abs(BondSystem::morseScalarForce(bond.minClampRadius, bond)));

    // 5. Directional signs: repulsive inside r_0, attractive between r_0 and r_break
    REQUIRE(BondSystem::morseForceOnI({0.85, 0.0, 0.0}, bond).x < 0.0);
    REQUIRE(BondSystem::morseForceOnI({1.60, 0.0, 0.0}, bond).x > 0.0);

    // 6. Newton's 3rd Law across a multi-bond chain (zero net internal force & torque)
    ParticlePool pool{};
    REQUIRE(pool.addParticle(10U, {.position = {0.0, 0.0, 0.0}, .mass = 2.0}));
    REQUIRE(pool.addParticle(20U, {.position = {1.3, 0.2, -0.1}, .mass = 3.0}));
    REQUIRE(pool.addParticle(30U, {.position = {2.1, -0.5, 0.4}, .mass = 1.5}));
    REQUIRE(pool.addParticle(40U, {.position = {0.4, -1.1, 0.2}, .mass = 2.5}));

    BondGraph graph{};
    REQUIRE(graph.addBond(10U, 20U, 8.0, 1.15, 2.0, 0.5, 2.2, 0U) != kInvalidBondID);
    REQUIRE(graph.addBond(20U, 30U, 7.0, 1.10, 2.1, 0.5, 2.1, 0U) != kInvalidBondID);
    REQUIRE(graph.addBond(10U, 40U, 6.5, 1.20, 1.9, 0.5, 2.3, 0U) != kInvalidBondID);

    BondSystem sys{};
    ChemistryConstants chemConst{};
    REQUIRE(sys.accumulateBondForces(pool, graph, chemConst) == BondStatus::Ok);

    Vec3 netForce{0.0, 0.0, 0.0};
    Vec3 netTorque{0.0, 0.0, 0.0};
    for (std::size_t i = 0U; i < pool.size(); ++i) {
        netForce += pool.forces[i];
        netTorque += pool.positions[i].cross(pool.forces[i]);
    }
    REQUIRE(netForce.length() <= 1e-12);
    REQUIRE(netTorque.length() <= 1e-12);
}

void testMorseDimerSymplecticEnergyConservation() {
    // 20,000-tick closed Velocity Verlet oscillation of a bonded dimer (Additive LJ + Shifted-Force Morse).
    PhysicsConstants physConst{};
    physConst.setGravityEnabled(false);
    physConst.setElectromagnetismEnabled(false);
    physConst.setLennardJonesEnabled(true);
    physConst.setSpeedLimitEnabled(true);
    physConst.ljEpsilon = 1.0;
    physConst.ljSigma = 1.0;
    physConst.ljCutoffRadius = 2.5;
    physConst.ljMinClampRadius = 0.5;

    ChemistryConstants chemConst{};
    Clock clock(0.002);

    // Initial separation r = 1.12 (near Morse r_0 = 1.10 and LJ potential minimum 2^(1/6) * sigma ~ 1.122)
    ParticlePool pool{};
    REQUIRE(pool.addParticle(1U, {.position = {-0.56, 0.0, 0.0}, .velocity = {0.05, 0.20, 0.0}, .mass = 2.0, .speciesId = 1U}));
    REQUIRE(pool.addParticle(2U, {.position = {+0.56, 0.0, 0.0}, .velocity = {-0.05, -0.20, 0.0}, .mass = 2.0, .speciesId = 1U}));

    BondGraph graph{};
    REQUIRE(graph.addBond(1U, 2U, 8.0, 1.10, 2.0, 0.5, 2.2, 0U) != kInvalidBondID);

    BondSystem bondSys{};
    auto evalForces = [&]() {
        pool.clearForces();
        REQUIRE(ForceLaws::accumulateAllPairsBruteForce(pool, physConst, true) == ForceStatus::Ok);
        REQUIRE(bondSys.accumulateBondForces(pool, graph, chemConst) == BondStatus::Ok);
        REQUIRE(Integrator::applyForcesToAccelerations(pool) == IntegratorStatus::Ok);
    };
    auto totalEnergy = [&]() -> Real {
        const PhysicsMetrics m = PhysicsDiagnostics::computeMetrics(pool);
        const Real uLj = ForceLaws::computePotentialEnergy(pool, physConst).total();
        const Real uBond = bondSys.computeBondPotentialEnergy(pool, graph, chemConst);
        return m.kineticEnergy + uLj + uBond;
    };

    evalForces();
    const Real E0 = totalEnergy();
    const PhysicsMetrics m0 = PhysicsDiagnostics::computeMetrics(pool);
    Real maxRelDrift = 0.0;

    for (Tick t = 0U; t < 20000ULL; ++t) {
        REQUIRE(Integrator::beginStep(pool, clock, physConst) == IntegratorStatus::Ok);
        evalForces();
        REQUIRE(Integrator::endStep(pool, clock, physConst) == IntegratorStatus::Ok);
        REQUIRE(clock.stepTick());

        if ((t & 0x3FFU) == 0U) {
            const Real drift = PhysicsDiagnostics::relativeEnergyDrift(totalEnergy(), E0);
            maxRelDrift = std::max(maxRelDrift, drift);
        }
    }

    const Real finalDrift = PhysicsDiagnostics::relativeEnergyDrift(totalEnergy(), E0);
    const PhysicsMetrics mFinal = PhysicsDiagnostics::computeMetrics(pool);
    REQUIRE(maxRelDrift <= 1e-4);
    REQUIRE(finalDrift <= 1e-4);
    REQUIRE(mFinal.linearMomentum.isApproxEqual(m0.linearMomentum, 1e-10));
    REQUIRE(mFinal.angularMomentum.isApproxEqual(m0.angularMomentum, 1e-10));
    REQUIRE((pool.positions[1] - pool.positions[0]).length() < 1.6); // Stably bound throughout
}

void testValenceLimitConflictResolutionAndPermutationInvariance() {
    // 1 central Carbon (maxValence = 4) surrounded by 10 Hydrogens (maxValence = 1) at distinct radii.
    // Must form EXACTLY 4 bonds (CH4) with the 4 closest Hydrogens regardless of ParticlePool ordering.
    ChemistryConstants chemConst{};

    // Build custom table with Ea = 0 and H-H disabled so we isolate C-H valence competition cleanly.
    SpeciesTable testSpecies{};
    REQUIRE(testSpecies.registerSpecies({
        .referenceMass = 1.0, .covalentRadius = 0.48, .electronegativity = 2.2,
        .speciesId = StandardSpecies::kHydrogen, .maxValence = 1U
    }));
    REQUIRE(testSpecies.registerSpecies({
        .referenceMass = 3.0, .covalentRadius = 0.58, .electronegativity = 2.55,
        .speciesId = StandardSpecies::kCarbon, .maxValence = 4U
    }));
    REQUIRE(testSpecies.registerSpecies({
        .referenceMass = 2.0, .covalentRadius = 0.50, .electronegativity = 0.0,
        .speciesId = StandardSpecies::kInert, .maxValence = 0U
    }));

    BondRule chRule{};
    chRule.bondEnergy = 8.0;
    chRule.equilibriumLength = 1.10;
    chRule.morseAlpha = 2.0;
    chRule.activationEnergy = 0.0;
    chRule.minClampRadius = 0.5;
    chRule.formationRadius = 1.60;
    chRule.breakRadius = 2.20;
    chRule.canBond = 1U;
    REQUIRE(testSpecies.setBondRule(StandardSpecies::kCarbon, StandardSpecies::kHydrogen, chRule));

    struct SeedAtom {
        EntityID id;
        Vec3 pos;
        std::uint32_t speciesId;
    };
    const std::array<SeedAtom, 12> atoms = {{
        {100U, { 0.00,  0.00,  0.00}, StandardSpecies::kCarbon},    // Center Carbon
        {101U, { 1.05,  0.00,  0.00}, StandardSpecies::kHydrogen},  // Closest #1 (r = 1.05)
        {102U, {-1.08,  0.00,  0.00}, StandardSpecies::kHydrogen},  // Closest #2 (r = 1.08)
        {103U, { 0.00,  1.12,  0.00}, StandardSpecies::kHydrogen},  // Closest #3 (r = 1.12)
        {104U, { 0.00, -1.15,  0.00}, StandardSpecies::kHydrogen},  // Closest #4 (r = 1.15)
        {105U, { 0.00,  0.00,  1.25}, StandardSpecies::kHydrogen},  // #5 (must be excluded by valence 4)
        {106U, { 0.00,  0.00, -1.30}, StandardSpecies::kHydrogen},  // #6
        {107U, { 0.80,  0.80,  0.60}, StandardSpecies::kHydrogen},  // #7 (r ~ 1.28)
        {108U, {-0.85,  0.80,  0.60}, StandardSpecies::kHydrogen},  // #8
        {109U, { 0.85, -0.85, -0.60}, StandardSpecies::kHydrogen},  // #9
        {110U, {-0.90, -0.85, -0.60}, StandardSpecies::kHydrogen},  // #10
        {111U, { 0.95,  0.00,  0.00}, StandardSpecies::kInert}      // Closer than H, but Inert (valence 0)
    }};

    // Pool A: ascending insertion order
    ParticlePool poolA{};
    for (const SeedAtom& a : atoms) {
        REQUIRE(poolA.addParticle(a.id, {.position = a.pos, .mass = 2.0, .speciesId = a.speciesId}));
    }

    // Pool B: completely reversed + permuted insertion order (exercises unsorted EntityID fallback path!)
    ParticlePool poolB{};
    for (std::size_t idx = atoms.size(); idx > 0U; --idx) {
        const SeedAtom& a = atoms[idx - 1U];
        REQUIRE(poolB.addParticle(a.id, {.position = a.pos, .mass = 2.0, .speciesId = a.speciesId}));
    }

    BondGraph graphA{};
    BondGraph graphB{};
    BondSystem sysA{};
    BondSystem sysB{};
    ReactionStepReport repA{};
    ReactionStepReport repB{};
    std::vector<ExothermicEvent> exoA{};
    std::vector<ExothermicEvent> exoB{};

    REQUIRE(sysA.updateReactions(poolA, testSpecies, graphA, chemConst, 10U, &repA, &exoA) == BondStatus::Ok);
    REQUIRE(sysB.updateReactions(poolB, testSpecies, graphB, chemConst, 10U, &repB, &exoB) == BondStatus::Ok);

    // Strictly 4 bonds formed, exact CH4 with closest 4 Hydrogens, 0 bonds to Inert atom
    REQUIRE(repA.bondsFormed == 4U);
    REQUIRE(repA.bondsBroken == 0U);
    REQUIRE(repA.topologyChanged);
    REQUIRE(graphA.size() == 4U);
    REQUIRE(graphA.hasBond(100U, 101U));
    REQUIRE(graphA.hasBond(100U, 102U));
    REQUIRE(graphA.hasBond(100U, 103U));
    REQUIRE(graphA.hasBond(100U, 104U));
    REQUIRE(!graphA.hasBond(100U, 105U));
    REQUIRE(!graphA.hasBond(100U, 111U));
    REQUIRE(exoA.size() == 4U);
    REQUIRE(repA.totalExothermicHeat > 0.0);

    // Exact exothermic heat matches -sum(V_SM(r))
    const Real actualBondPe = sysA.computeBondPotentialEnergy(poolA, graphA, chemConst);
    REQUIRE(isRelativelyClose(repA.totalExothermicHeat, -actualBondPe, 1e-13));

    // Bit-for-bit permutation invariance between Pool A and Pool B!
    REQUIRE(graphA.bitEquals(graphB));
    REQUIRE(repA.bondsFormed == repB.bondsFormed);
    REQUIRE(isRelativelyClose(repA.totalExothermicHeat, repB.totalExothermicHeat, 1e-14));
}

void testActivationEnergyDissociationFlagsAndOrphans() {
    SpeciesTable species{};
    REQUIRE(species.registerSpecies({
        .referenceMass = 2.0, .covalentRadius = 0.5, .electronegativity = 2.0,
        .speciesId = 1U, .maxValence = 2U
    }));

    BondRule rule{};
    rule.bondEnergy = 6.0;
    rule.equilibriumLength = 1.1;
    rule.morseAlpha = 2.0;
    rule.activationEnergy = 0.5; // Requires E_rel >= 0.5
    rule.minClampRadius = 0.5;
    rule.formationRadius = 1.5;
    rule.breakRadius = 2.1;
    rule.canBond = 1U;
    REQUIRE(species.setBondRule(1U, 1U, rule));

    ChemistryConstants chemConst{};
    chemConst.maxFormationEnergyRatio = 2.0; // E_cap = 12.0
    BondSystem sys{};
    BondGraph graph{};
    ReactionStepReport rep{};

    // 1. Cold pair (E_rel = 0 < E_a = 0.5) must NOT bond
    ParticlePool pool{};
    REQUIRE(pool.addParticle(1U, {.position = {0.0, 0.0, 0.0}, .velocity = {0.0, 0.0, 0.0}, .mass = 2.0, .speciesId = 1U}));
    REQUIRE(pool.addParticle(2U, {.position = {1.2, 0.0, 0.0}, .velocity = {0.0, 0.0, 0.0}, .mass = 2.0, .speciesId = 1U}));
    REQUIRE(sys.updateReactions(pool, species, graph, chemConst, 1U, &rep) == BondStatus::Ok);
    REQUIRE(rep.bondsFormed == 0U && graph.empty());

    // 2. Relativistic/hypervelocity pair (mu = 1.0, v_rel = 10 -> E_rel = 50 > E_cap = 12) must NOT bond
    pool.velocities[1] = {10.0, 0.0, 0.0};
    REQUIRE(sys.updateReactions(pool, species, graph, chemConst, 2U, &rep) == BondStatus::Ok);
    REQUIRE(rep.bondsFormed == 0U && graph.empty());

    // 3. Frozen particle cannot bond even at ideal energy (mu = 1.0, v_rel = 1.5 -> E_rel = 1.125 in [0.5, 12.0])
    pool.velocities[1] = {1.5, 0.0, 0.0};
    pool.flags[0] |= ParticleFlags::kFrozen;
    REQUIRE(sys.updateReactions(pool, species, graph, chemConst, 3U, &rep) == BondStatus::Ok);
    REQUIRE(rep.bondsFormed == 0U && graph.empty());

    // 4. Unfreeze -> forms cleanly!
    pool.flags[0] &= ~ParticleFlags::kFrozen;
    REQUIRE(sys.updateReactions(pool, species, graph, chemConst, 4U, &rep) == BondStatus::Ok);
    REQUIRE(rep.bondsFormed == 1U && graph.size() == 1U);

    // 5. Stretch past breakRadius while frozen -> does NOT break
    pool.positions[1] = {2.5, 0.0, 0.0};
    pool.flags[1] |= ParticleFlags::kFrozen;
    REQUIRE(sys.updateReactions(pool, species, graph, chemConst, 5U, &rep) == BondStatus::Ok);
    REQUIRE(rep.bondsBroken == 0U && graph.size() == 1U);

    // 6. Unfreeze -> dissociates cleanly with zero-potential continuity
    pool.flags[1] &= ~ParticleFlags::kFrozen;
    REQUIRE(sys.computeBondPotentialEnergy(pool, graph, chemConst) == 0.0);
    REQUIRE(sys.updateReactions(pool, species, graph, chemConst, 6U, &rep) == BondStatus::Ok);
    REQUIRE(rep.bondsBroken == 1U && graph.empty());

    // 7. Locked bond resists automatic dissociation, but orphan pruning removes it if particle is deleted
    REQUIRE(graph.addBondFromRule(1U, 2U, rule, 7U, 1U, BondFlags::kCovalent | BondFlags::kLocked) != kInvalidBondID);
    REQUIRE(sys.updateReactions(pool, species, graph, chemConst, 8U, &rep) == BondStatus::Ok);
    REQUIRE(rep.bondsBroken == 0U && graph.size() == 1U);

    REQUIRE(pool.swapRemoveAt(1U)); // Delete particle 2
    REQUIRE(sys.updateReactions(pool, species, graph, chemConst, 9U, &rep) == BondStatus::Ok);
    REQUIRE(rep.orphansRemoved == 1U && graph.empty());
}

void testMoleculeAnalyzerComponentsCyclesAndTopologyHash() {
    const SpeciesTable species = SpeciesTable::createPrebioticDefaults();
    const BondRule* hoRule = species.getBondRule(StandardSpecies::kHydrogen, StandardSpecies::kOxygen);
    const BondRule* ccRule = species.getBondRule(StandardSpecies::kCarbon, StandardSpecies::kCarbon);
    REQUIRE(hoRule != nullptr && ccRule != nullptr);

    ParticlePool pool{};
    BondGraph graph{};

    // Molecule 1: H2O #1 (IDs 10, 11, 12)
    REQUIRE(pool.addParticle(10U, {.position = {0.0, 0.0, 0.0}, .velocity = {1.0, 0.0, 0.0}, .mass = 4.0, .speciesId = StandardSpecies::kOxygen}));
    REQUIRE(pool.addParticle(11U, {.position = {1.0, 0.0, 0.0}, .velocity = {1.0, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}));
    REQUIRE(pool.addParticle(12U, {.position = {-0.5, 0.9, 0.0}, .velocity = {1.0, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}));
    REQUIRE(graph.addBondFromRule(10U, 11U, *hoRule, 0U) != kInvalidBondID);
    REQUIRE(graph.addBondFromRule(10U, 12U, *hoRule, 0U) != kInvalidBondID);

    // Molecule 2: H2O #2 with completely different EntityIDs (50, 51, 52) -> must yield IDENTICAL topologyHash!
    REQUIRE(pool.addParticle(50U, {.position = {10.0, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}));
    REQUIRE(pool.addParticle(51U, {.position = {11.0, 0.0, 0.0}, .mass = 4.0, .speciesId = StandardSpecies::kOxygen}));
    REQUIRE(pool.addParticle(52U, {.position = {12.0, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}));
    REQUIRE(graph.addBondFromRule(51U, 50U, *hoRule, 0U) != kInvalidBondID);
    REQUIRE(graph.addBondFromRule(51U, 52U, *hoRule, 0U) != kInvalidBondID);

    // Molecule 3: 3-Carbon ring (cyclopropane-like, IDs 20, 21, 22) -> hasCycle == true
    REQUIRE(pool.addParticle(20U, {.position = {0.0, 10.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon}));
    REQUIRE(pool.addParticle(21U, {.position = {1.1, 10.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon}));
    REQUIRE(pool.addParticle(22U, {.position = {0.55, 10.95, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon}));
    REQUIRE(graph.addBondFromRule(20U, 21U, *ccRule, 0U) != kInvalidBondID);
    REQUIRE(graph.addBondFromRule(21U, 22U, *ccRule, 0U) != kInvalidBondID);
    REQUIRE(graph.addBondFromRule(22U, 20U, *ccRule, 0U) != kInvalidBondID);

    // Molecule 4: 3-Carbon linear chain (IDs 30, 31, 32) -> hasCycle == false, different topologyHash from ring!
    REQUIRE(pool.addParticle(30U, {.position = {0.0, 20.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon}));
    REQUIRE(pool.addParticle(31U, {.position = {1.1, 20.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon}));
    REQUIRE(pool.addParticle(32U, {.position = {2.2, 20.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon}));
    REQUIRE(graph.addBondFromRule(30U, 31U, *ccRule, 0U) != kInvalidBondID);
    REQUIRE(graph.addBondFromRule(31U, 32U, *ccRule, 0U) != kInvalidBondID);

    // Two free monomers (IDs 90, 91)
    REQUIRE(pool.addParticle(90U, {.position = {-20.0, 0.0, 0.0}, .mass = 2.0, .speciesId = StandardSpecies::kInert}));
    REQUIRE(pool.addParticle(91U, {.position = {-25.0, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}));

    const MoleculeInventory inv = BondSystem::analyzeMolecules(pool, graph);
    REQUIRE(inv.totalAtoms == 14U);
    REQUIRE(inv.freeMonomerCount == 2U);
    REQUIRE(inv.moleculeCount == 4U);
    REQUIRE(inv.totalBonds == 9U);
    REQUIRE(inv.maxMoleculeSize == 3U);
    REQUIRE(inv.cyclicMoleculeCount == 1U);
    REQUIRE(isRelativelyClose(inv.meanMoleculeSize, 3.0, 1e-13));

    // Sorted by canonicalRootId: 10 (H2O #1), 20 (C3 ring), 30 (C3 chain), 50 (H2O #2)
    REQUIRE(inv.molecules.size() == 4U);
    REQUIRE(inv.molecules[0].canonicalRootId == 10U);
    REQUIRE(inv.molecules[1].canonicalRootId == 20U);
    REQUIRE(inv.molecules[2].canonicalRootId == 30U);
    REQUIRE(inv.molecules[3].canonicalRootId == 50U);

    // COM & velocity check for H2O #1
    REQUIRE(isRelativelyClose(inv.molecules[0].totalMass, 6.0));
    REQUIRE(inv.molecules[0].centerOfMassVelocity.isApproxEqual({1.0, 0.0, 0.0}, 1e-14));
    REQUIRE(!inv.molecules[0].hasCycle);

    // Identical H2O molecules produce identical topologyHash
    REQUIRE(inv.molecules[0].topologyHash == inv.molecules[3].topologyHash);

    // C3 ring vs C3 linear chain produce distinct hashes and accurate cycle flags
    REQUIRE(inv.molecules[1].hasCycle && inv.molecules[1].bondCount == 3U);
    REQUIRE(!inv.molecules[2].hasCycle && inv.molecules[2].bondCount == 2U);
    REQUIRE(inv.molecules[1].topologyHash != inv.molecules[2].topologyHash);
    REQUIRE(inv.molecules[0].topologyHash != inv.molecules[2].topologyHash);
}

} // namespace

void runBondSystemTests() {
    testBondGraphLayoutOrderingAndValidation();
    testMorseConservativeGradientContinuityAndThirdLaw();
    testMorseDimerSymplecticEnergyConservation();
    testValenceLimitConflictResolutionAndPermutationInvariance();
    testActivationEnergyDissociationFlagsAndOrphans();
    testMoleculeAnalyzerComponentsCyclesAndTopologyHash();
}

} // namespace demiurge::test