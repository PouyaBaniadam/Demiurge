# TestGeneExpression (`TestGeneExpression.cpp`)

## Overview
Strict verification suite for **Subtask 3.2 (`Genome.hpp` & `GeneExpression.hpp`)**.

## Verified Invariants
- **Binary ABI Contracts (`static_assert`):** Guarantees `sizeof(GeneLocus) == 48`, `sizeof(PhenotypeProfile) == 88`, trivial copyability, standard layout, and zero implicit padding leakage across `0xAA` memory.
- **Founders & DNA Chemistry:** Verifies wild-type vs. suboptimal founder phenotypes and antiparallel reverse-complement involution (`RC(RC(s)) == s`).
- **Molecular Failure Modes:** Proves bit-identical synonymous silence (`Gly -> Gly`), conservative (`Asp -> Glu`) vs. radical (`Asp -> Trp`) Grantham impact, haploid lethal premature stop (`NonsenseKnockout`), `StartLoss`, promoter weakening vs. silencing (`PromoterSilenced`), and `StopLoss` read-through defects.
- **Frameshift vs. In-Frame Indel:** Proves a 1-bp deletion right after `ATG` destroys downstream active sites, whereas a 3-bp codon deletion in the tuning region keeps all 8 active-site residues perfectly aligned.
- **Diploid Genetics, Epistasis & Buffering:** Verifies recessive masking (`Aa` carrier viable with `geneticLoad >= 0.9` vs. `aa` lethal), dominant-negative interference (`50%` truncated subunit poisoning healthy partner), pleiotropic `RegulatoryFactor` epistasis, Hsp90-like chaperone proteotoxicity buffering, missing essential gene lethality, and codominant blending.