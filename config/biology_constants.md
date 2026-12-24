# Biology & Genetics Constants (`biology_constants.json`)

## Overview
External runtime configuration for Layer 3 molecular genetics, three-tier replication fidelity, DNA damage/repair, metabolism, resource diffusion, and evolution. Kept strictly separate from Layer 1 and Layer 2 config files to preserve Zero-Rewrite modularity.

## Parameters
- **`baseReplicationErrorRate` (`[0, 1]`):** Raw per-base nucleotide misincorporation probability before error correction.
- **`proofreadingRetentionFactor` (`[0, 1]`):** Fraction of raw errors escaping exonuclease proofreading (e.g., `0.005` $\approx 200\times$ reduction).
- **`mismatchRepairRetentionFactor` (`[0, 1]`):** Fraction of remaining errors escaping post-replication mismatch repair (e.g., `0.05` $\approx 20\times$ reduction; combined $\approx 4000\times$).
- **`transitionTransversionKappa` ($\kappa > 0$):** Per-site rate bias favoring transitions over transversions ($\kappa = 4.0$ yields aggregate Ti/Tv $\approx 2.0$).
- **`oxidativeGToTBias` (`[0, 1]`):** Fraction of transversions skewed toward oxidative `G/C -> T/A` lesions.
- **`indelToSubstitutionRatio` ($\ge 0$):** Ratio of short insertions/deletions to single-base substitutions.
- **`structuralMutationRate` (`[0, 1]`):** Per-replication probability of chromosomal duplication, deletion, or inversion.
- **`thermalDamageRate` ($\ge 0$):** Multiplier scaling DNA lesion rate with local `ThermalField` temperature.
- **`repairEnergyCost`, `baseMetabolicCost`, `genomeMaintenanceCostPerBase`, `proteotoxicityCostPerMisfold` ($\ge 0$):** Cellular ATP/energy upkeep costs creating real evolutionary trade-offs.
- **`divisionEnergyThreshold` ($> 0$):** Minimum energy required to undergo mitosis or meiosis.
- **`nutrientDiffusivity`, `nutrientInfluxRate` ($\ge 0$):** Finite 3D `NutrientField` diffusion and influx parameters.
- **`sexualRecombinationRate`, `horizontalTransferRate` (`[0, 1]`):** Probabilities of meiotic crossing-over and horizontal gene transfer.
- **`thermalDenaturationTemp` ($> 0$):** Local temperature above which proteins denature and DNA damage accelerates.
- **`maxCells`, `maxGenomeLengthBases` (`6..65536`), `maxCellLifespanTicks`, `abiogenesisMinMolSize` ($\ge 2$):** Safety, senescence, and abiogenesis bounds.
- **Boolean Toggles:** `enableEvolution`, `enableProofreading`, `enableMismatchRepair`, `enableThermalDamage`, `enableSexualRecomb`, `enableHorizontalTransfer`.