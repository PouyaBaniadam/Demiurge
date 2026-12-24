#include "biology/BiologyTests.hpp"
#include "TestHarness.hpp"
#include "demiurge/biology/CellEntity.hpp"
#include "demiurge/biology/MetabolismSystem.hpp"
#include "demiurge/biology/NutrientField.hpp"
#include "demiurge/chemistry/SpeciesTable.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>

namespace demiurge::test {

// --- Compile-Time ABI Contracts: Subtask 3.4 ---
static_assert(sizeof(CellMeta) == 128,
              "CellMeta must remain exactly 128 bytes with zero implicit padding.");
static_assert(alignof(CellMeta) == alignof(std::uint64_t), "CellMeta alignment mismatch.");
static_assert(std::is_trivially_copyable_v<CellMeta>, "CellMeta must be trivially copyable.");
static_assert(std::is_standard_layout_v<CellMeta>, "CellMeta must have standard layout.");

namespace {

CellEntity makeFounderCell(EntityID id,
                           EntityID lineageId,
                           const Vec3& pos,
                           Real energy,
                           std::uint8_t ploidy = 2U) {
    CellEntity c{};
    c.meta.cellId = id;
    c.meta.lineageId = lineageId;
    c.meta.position = pos;
    c.meta.energyStore = energy;
    c.meta.biomass = MetabolismSystem::kDefaultCellBiomass;
    c.meta.alive = 1U;
    c.meta.deathCause = DeathCause::Alive;
    c.genome = Genome::createWildTypeGenome(ploidy);
    c.phenotype = GeneExpression::express(c.genome);
    return c;
}

void testCellMetaAbiAndNutrientFieldConservation() {
    // 1. Dirty 0xAA memory round-trip on CellMeta
    CellEntity sample = makeFounderCell(7U, 3U, {1.0, -2.0, 0.5}, 8.5, 2U);
    std::byte raw[sizeof(CellMeta)]{};
    std::memcpy(raw, &sample.meta, sizeof(CellMeta));
    alignas(CellMeta) std::byte dirty[sizeof(CellMeta)];
    std::memset(dirty, 0xAA, sizeof(dirty));
    std::memcpy(dirty, raw, sizeof(CellMeta));
    CellMeta restored{};
    std::memcpy(&restored, dirty, sizeof(CellMeta));
    REQUIRE(sample.meta.bitEquals(restored));
    REQUIRE(sample.isValid());

    // 2. NutrientField CFL-safe diffusion conserves total nutrient mass exactly
    NutrientField nf{};
    REQUIRE(nf.initialize(7U, 7U, 7U, 1.0, Vec3{-3.0, -3.0, -3.0}, 1.0, 50.0));
    REQUIRE(nf.nutrientGrid.setNode(3U, 3U, 3U, 40.0));
    REQUIRE(nf.isValid());

    BiologyConstants bc{};
    bc.nutrientDiffusivity = 5.0; // Raw r = 0.5 >> 1/6 -> triggers auto-substepping
    std::vector<Real> scratch;
    const Real n0 = nf.totalNutrientEnergy();
    REQUIRE(nf.stepDiffusion(0.1, bc, scratch) == ThermalStatus::Ok);
    REQUIRE(isRelativelyClose(nf.totalNutrientEnergy(), n0, 1e-12));
    REQUIRE(nf.nutrientGrid.getNode(3U, 3U, 3U) < 40.0);

    // 3. Chemotaxis gradient points strictly toward nutrient peak
    const Vec3 gLeft = nf.sampleGradient({-1.5, 0.0, 0.0});
    const Vec3 gRight = nf.sampleGradient({+1.5, 0.0, 0.0});
    REQUIRE(gLeft.x > 0.0);
    REQUIRE(gRight.x < 0.0);

    // 4. Transactional non-negative harvest never creates energy or turns node negative
    NutrientField dry{};
    REQUIRE(dry.initialize(3U, 3U, 3U, 1.0, Vec3{-1.0, -1.0, -1.0}, 0.1, 10.0));
    const Real got = dry.harvest({0.0, 0.0, 0.0}, 100.0);
    REQUIRE(got > 0.0 && got <= 0.1 + 1e-12);
    REQUIRE(dry.isValid());
    REQUIRE(dry.harvest({0.0, 0.0, 0.0}, 10.0) == 0.0);

    // 5. Carrying-capacity influx cap
    const Real added = dry.applyInflux(1.0, 50.0);
    REQUIRE(added > 0.0);
    REQUIRE(dry.nutrientGrid.getNode(1U, 1U, 1U) == 10.0);
    REQUIRE(dry.applyInflux(1.0, 50.0) == 0.0);
}

void testForagingStarvationRecyclingAndClosedMatterAccounting() {
    NutrientField nf{};
    REQUIRE(nf.initialize(5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0}, 0.0, 50.0));
    // Place zero nutrients anywhere so cell must burn energy and starve cleanly!
    ThermalField tf{};
    tf.disable();
    ThermalBoundary box{};
    box.minBounds = {-3.5, -3.5, -3.5};
    box.maxBounds = {+3.5, +3.5, +3.5};
    box.setEnabled(true);

    BiologyConstants bc{};
    bc.baseMetabolicCost = 2.0;
    bc.genomeMaintenanceCostPerBase = 0.001;
    bc.divisionEnergyThreshold = 100.0;
    bc.setThermalDamageEnabled(false);

    std::vector<CellEntity> cells = {makeFounderCell(1U, 1U, {0.0, 0.0, 0.0}, 1.5, 1U)};
    EntityID nextCellId = 2U;
    EntityID nextLineageId = 2U;
    DeterministicRNG rng(0x3457A2AEULL);

    const Real totalBefore = nf.totalNutrientEnergy() + cells[0].meta.energyStore + cells[0].meta.biomass;
    Real totalSpent = 0.0;
    std::uint64_t starvationDeaths = 0U;
    Real totalRecycled = 0.0;

    for (Tick t = 0U; t < 200U && !cells.empty(); ++t) {
        MetabolismStepReport rep{};
        MetabolismSystem::stepCells(cells, nextCellId, nextLineageId, nf, tf, box, bc, 0.05, t, rng, &rep);
        totalSpent += rep.energySpentMaintenance + rep.energySpentRepair + rep.energyDissipatedReproduction;
        starvationDeaths += rep.deathsStarvation;
        totalRecycled += rep.biomassRecycled;
    }

    REQUIRE(cells.empty());
    REQUIRE(starvationDeaths == 1U);
    REQUIRE(isRelativelyClose(totalRecycled, MetabolismSystem::kDefaultCellBiomass, 1e-12));
    // Exact closed energy/matter balance: initial == final nutrient + spent upkeep
    const Real totalAfter = nf.totalNutrientEnergy() + totalSpent;
    REQUIRE(isRelativelyClose(totalAfter, totalBefore, 1e-11));
}

void testThermalLysisSenescenceAndDnaDamageDeaths() {
    NutrientField nf{};
    REQUIRE(nf.initialize(4U, 4U, 4U, 3.0, Vec3{-4.5, -4.5, -4.5}, 10.0, 50.0));
    ThermalBoundary box{};
    box.minBounds = {-4.0, -4.0, -4.0};
    box.maxBounds = {+4.0, +4.0, +4.0};
    box.setEnabled(true);

    BiologyConstants bc{};
    bc.divisionEnergyThreshold = 1000.0;
    bc.thermalDenaturationTemp = 5.0;
    DeterministicRNG rng(0x34D3A740ULL);

    // 1. Acute Thermal Lysis in extreme hot zone
    {
        ThermalField hot{};
        REQUIRE(hot.initialize(4U, 4U, 4U, 3.0, Vec3{-4.5, -4.5, -4.5}, 30.0, 10.0));
        std::vector<CellEntity> cells = {makeFounderCell(1U, 1U, {0.0, 0.0, 0.0}, 10.0, 1U)};
        EntityID nextId = 2U, nextLin = 2U;
        MetabolismStepReport rep{};
        MetabolismSystem::stepCells(cells, nextId, nextLin, nf, hot, box, bc, 0.05, 1U, rng, &rep);
        REQUIRE(rep.deathsThermalLysis == 1U);
        REQUIRE(cells.empty());
    }

    // 2. Senescence at maxCellLifespanTicks
    {
        ThermalField mild{};
        mild.disable();
        BiologyConstants agingC = bc;
        agingC.maxCellLifespanTicks = 10U;
        agingC.setThermalDamageEnabled(false);
        std::vector<CellEntity> cells = {makeFounderCell(1U, 1U, {0.0, 0.0, 0.0}, 10.0, 1U)};
        EntityID nextId = 2U, nextLin = 2U;
        std::uint64_t agedOut = 0U;
        for (Tick t = 0U; t < 15U && !cells.empty(); ++t) {
            MetabolismStepReport rep{};
            MetabolismSystem::stepCells(cells, nextId, nextLin, nf, mild, box, agingC, 0.01, t, rng, &rep);
            agedOut += rep.deathsSenescence;
        }
        REQUIRE(agedOut == 1U);
        REQUIRE(cells.empty());
    }

    // 3. Unrepaired DNA damage collapse
    {
        ThermalField mild{};
        mild.disable();
        std::vector<CellEntity> cells = {makeFounderCell(1U, 1U, {0.0, 0.0, 0.0}, 10.0, 1U)};
        cells[0].meta.dnaDamage = MetabolismSystem::kMaxUnrepairedDnaLesions;
        EntityID nextId = 2U, nextLin = 2U;
        MetabolismStepReport rep{};
        MetabolismSystem::stepCells(cells, nextId, nextLin, nf, mild, box, bc, 0.01, 1U, rng, &rep);
        REQUIRE(rep.deathsDnaDamage == 1U);
        REQUIRE(cells.empty());
    }
}

void testMitosisSexualReproductionAndAbiogenesisBridge() {
    NutrientField nf{};
    REQUIRE(nf.initialize(5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0}, 20.0, 50.0));
    ThermalBoundary box{};
    box.minBounds = {-3.5, -3.5, -3.5};
    box.maxBounds = {+3.5, +3.5, +3.5};
    box.setEnabled(true);
    ThermalField warm{};
    REQUIRE(warm.initialize(5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0}, 0.8, 10.0));

    BiologyConstants bc{};
    bc.divisionEnergyThreshold = 10.0;
    bc.maxCells = 6U;
    bc.setEvolutionEnabled(false); // Isolate pure reproduction mechanics
    bc.setThermalDamageEnabled(false);
    DeterministicRNG rng(0x342E9200ULL);

    // 1. Two co-located diploid parents mate sexually and produce generation 1 offspring
    std::vector<CellEntity> cells = {
        makeFounderCell(1U, 1U, {0.0, 0.0, 0.0}, 12.0, 2U),
        makeFounderCell(2U, 2U, {0.2, 0.0, 0.0}, 12.0, 2U)
    };
    EntityID nextId = 3U, nextLin = 3U;
    MetabolismStepReport rep{};
    MetabolismSystem::stepCells(cells, nextId, nextLin, nf, warm, box, bc, 0.01, 1U, rng, &rep);
    REQUIRE(rep.birthsSexual == 1U);
    REQUIRE(rep.energyDissipatedReproduction > 0.0);
    REQUIRE(cells.size() == 3U);
    REQUIRE(cells.back().meta.parentIdA == 1U && cells.back().meta.parentIdB == 2U);
    REQUIRE(cells.back().meta.generation == 1U);

    // 2. Single haploid cell divides asexually (mitosis) and population cap maxCells is strictly enforced
    std::vector<CellEntity> clones = {makeFounderCell(1U, 1U, {0.0, 0.0, 0.0}, 15.0, 1U)};
    nextId = 2U;
    std::uint64_t asexualBirths = 0U;
    for (Tick t = 0U; t < 200U; ++t) {
        MetabolismStepReport r{};
        MetabolismSystem::stepCells(clones, nextId, nextLin, nf, warm, box, bc, 0.05, t, rng, &r);
        asexualBirths += r.birthsAsexual;
        REQUIRE(clones.size() <= bc.maxCells);
    }
    REQUIRE(asexualBirths >= 5U);
    REQUIRE(clones.size() == bc.maxCells);

    // 3. Layer 2 Abiogenesis Bridge: 4-atom emergent CH3+O cluster nucleates a haploid RNA-world protocell
    const SpeciesTable sp = SpeciesTable::createPrebioticDefaults();
    const BondRule* chRule = sp.getBondRule(StandardSpecies::kCarbon, StandardSpecies::kHydrogen);
    REQUIRE(chRule != nullptr);

    ParticlePool pool{};
    BondGraph bonds{};
    REQUIRE(pool.addParticle(1U, {.position = {0.0, 0.0, 0.0}, .mass = 3.0, .speciesId = StandardSpecies::kCarbon}));
    REQUIRE(pool.addParticle(2U, {.position = {1.1, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}));
    REQUIRE(pool.addParticle(3U, {.position = {-1.1, 0.0, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}));
    REQUIRE(pool.addParticle(4U, {.position = {0.0, 1.1, 0.0}, .mass = 1.0, .speciesId = StandardSpecies::kHydrogen}));
    REQUIRE(bonds.addBondFromRule(1U, 2U, *chRule, 0U) != kInvalidBondID);
    REQUIRE(bonds.addBondFromRule(1U, 3U, *chRule, 0U) != kInvalidBondID);
    REQUIRE(bonds.addBondFromRule(1U, 4U, *chRule, 0U) != kInvalidBondID);

    // Rejected when frozen (T = 0)
    ThermalField frozen{};
    REQUIRE(frozen.initialize(5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0}, 0.0, 10.0));
    std::vector<CellEntity> life{};
    EntityID lifeId = 1U, linId = 1U;
    REQUIRE(MetabolismSystem::tryAbiogenesis(pool, bonds, frozen, nf, life, lifeId, linId, bc, 10U, 1.0, rng) == 0U);
    REQUIRE(life.empty());

    // Rejected when boiling above denaturation threshold
    ThermalField boiling{};
    REQUIRE(boiling.initialize(5U, 5U, 5U, 2.0, Vec3{-4.0, -4.0, -4.0}, 15.0, 10.0));
    REQUIRE(MetabolismSystem::tryAbiogenesis(pool, bonds, boiling, nf, life, lifeId, linId, bc, 10U, 1.0, rng) == 0U);
    REQUIRE(life.empty());

    // Succeeds inside habitable Goldilocks window and deducts exact seed energy
    const Real nfBefore = nf.totalNutrientEnergy();
    Real seedSpent = 0.0;
    REQUIRE(MetabolismSystem::tryAbiogenesis(pool, bonds, warm, nf, life, lifeId, linId, bc, 10U, 1.0, rng, &seedSpent) == 1U);
    REQUIRE(life.size() == 1U);
    REQUIRE(life[0].genome.ploidy == 1U);
    REQUIRE(life[0].phenotype.viable());
    REQUIRE(isRelativelyClose(seedSpent, MetabolismSystem::kAbiogenesisSeedEnergy, 1e-12));
    REQUIRE(isRelativelyClose(nfBefore - nf.totalNutrientEnergy(), seedSpent, 1e-11));
}

} // namespace

void runMetabolismTests() {
    testCellMetaAbiAndNutrientFieldConservation();
    testForagingStarvationRecyclingAndClosedMatterAccounting();
    testThermalLysisSenescenceAndDnaDamageDeaths();
    testMitosisSexualReproductionAndAbiogenesisBridge();
}

} // namespace demiurge::test