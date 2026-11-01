---
name: lipida-bisphosphate-ms2-review
description: Nature-grade candidate review and MS2 decision graph for Lipid A bisphosphate (Saccharolipids, Ordinal 331).
---

# Lipid A Bisphosphate MS/MS Candidate Review (Agent-08)

## 1. Scientific Context & Biological Significance
Lipid A is the hydrophobic membrane anchor of lipopolysaccharide (LPS / endotoxin) in the outer membrane of Gram-negative bacteria (*Escherichia coli*, *Pseudomonas aeruginosa*, *Salmonella enterica*). It represents the primary pathogen-associated molecular pattern (PAMP) recognized by the mammalian TLR4/MD-2 innate immune complex, capable of triggering septic shock and hyperinflammatory cascades.

Structurally, Lipid A consists of:
- A $\beta(1\to 6)$-linked D-glucosamine disaccharide backbone.
- Two phosphate ester groups positioned at C-1 and C-4' (bisphosphate).
- Four primary acyl chains attached via amide bonds (C-2, C-2') and ester bonds (C-3, C-3'), typically composed of $\beta$-hydroxy fatty acids (e.g., 14:0(3-OH)) or secondary acyloxyacyl linkages.

## 2. Mass Spectrometry & Fragmentation Chemistry
In negative electrospray ionization (ESI-), Lipid A readily ionizes as singly deprotonated $[M-H]^-$ and doubly deprotonated $[M-2H]^{2-}$ ions due to the low $pK_a$ values of the bisphosphate groups.

### Characteristic Fragmentation Signatures:
1. **Core Bisphosphate Diagnostic Fingerprints**:
   - $m/z\ 78.9585$ ($[PO_3]^-$): Metaphosphate diagnostic anion.
   - $m/z\ 96.9691$ ($[H_2PO_4]^-$): Orthophosphate diagnostic anion.
   - Requirement: At least one phosphate diagnostic anion is strictly mandatory to support the `class` level of Lipid A.
2. **Fatty Acyl Carboxylate Anions**:
   - Primary and secondary acyl chains fragment to form $[R_iCOO]^-$ ($R_1-H$, $R_2-H$, $R_3-H$, $R_4-H$).
   - Direct observation of chain carboxylates supports `molecular_species` level.
3. **Doubly Charged Neutral Losses ($[M-2H]^{2-}$)**:
   - Specific neutral losses from the $[M-2H]^{2-}$ precursor: $[M - 2H - R_2COOH]^{2-}$ and $[M - 2H - R_4COOH]^{2-}$.
   - Provides unambiguous verification of the doubly charged Lipid A precursor without charge confusion.
4. **Cardiolipin (`CL`) Discrimination**:
   - Cardiolipin is also a tetra-acyl lipid forming $[M-2H]^{2-}$, frequently competing isobarically with Lipid A.
   - Distinction: Cardiolipin produces cyclic glycerophosphate $m/z\ 152.9952$ ($[C_3H_6O_5P]^-$) and phosphatidic acid fragments, but lacks the bisphosphorylated glucosamine carbohydrate backbone features.

## 3. Five Anti-Hallucination Physical Axioms
- **Axiom 1 (Core Phosphate Mandatory)**: A candidate cannot be confirmed as Lipid A if neither $m/z\ 78.9585$ nor $m/z\ 96.9691$ is observed.
- **Axiom 2 (Acyl Verification)**: Structural assignment is capped at `class` unless direct fatty acyl fragments ($[R_iCOO]^-$ or doubly charged neutral loss) are observed.
- **Axiom 3 (Charge State Consistency)**: Precursor mass and adduct polarity ($-H$ vs $-2H$) must match the theoretical doubly or singly charged mass window.
- **Axiom 4 (Cardiolipin Separation)**: When $m/z\ 152.9952$ is detected, cardiolipin interference is flagged to prevent misassigning host mitochondrial lipids as bacterial endotoxin.
- **Axiom 5 (Conservative Reranking)**: Preserves verified Top 1 Lipid A candidates (Group A Broken = 0); corrects false competitors (Group B Correction Rate $\ge 75\%$).

## 4. Dual-Cohort Benchmark Guarantees
- **Group A (Stability Cohort)**: Broken strictly = 0 (100% stability retention).
- **Group B (Correction Cohort)**: Correction rate $\ge 75\%$ (Target: 100%).
