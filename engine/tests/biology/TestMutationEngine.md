# TestMutationEngine (`TestMutationEngine.cpp`)

## Overview
Strict verification suite for **Subtask 3.3 (`MutationEngine.hpp`)**.

## Verified Invariants
- **Binary ABI & Ti/Tv/Oxidative Bias:** `sizeof(MutationLedger) == 160` over `0xAA` memory; `40,000` draws prove $\text{Ti}/\text{Tv} \approx 2.0$ at $\kappa = 4.0$ and `G -> T` oxidative skew matches `oxidativeGToTBias`.
- **Three-Tier Fidelity & Collapse:** Compares healthy, proofreading-dead, and double-knockout lineages across `1,500` replications each, verifying orders-of-magnitude mutation surges and real lethal meltdown.
- **Indels & Structural Validity:** Stresses frameshift/in-frame indels, gene duplication, gene deletion, and double-stranded inversion over `400` rounds, guaranteeing `Chromosome::isValid()` holds after every event.
- **Thermal Damage, Repair Economy & GC Stability:** Proves zero cold damage, ATP-costing MMR repair vs. starved failure, and lower damage on GC-rich DNA vs. AT-rich DNA.
- **Mendelian Genetics, Crossing-Over & HGT:** Proves ~25% recessive lethal segregation in `Aa x Aa` across `2,000` offspring, Muller's Ratchet rescue via homologous crossing-over, intact horizontal gene transfer, and bit-for-bit determinism.