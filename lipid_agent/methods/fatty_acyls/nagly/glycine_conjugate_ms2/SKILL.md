---
name: nagly-glycine-conjugate-ms2
description: Expert evaluation and physical MS2 evidence review for NAGly (N-acyl glycines and FAHFA glycines).
---

# NAGly MS2 Review Method

## Overview
This skill provides validated physical review and decision-tree logic for N-acyl glycines and FAHFA glycines based on XML Rule Ordinals 256 and 257 (`classKey="NAGly" subclassKey="N-acyl glycines"` and `subclassKey="FAHFA glycines"`).

## Structural Characteristics
- **Formula**:
  - `N-acyl glycines`: $R_1-CO-NH-CH_2-COOH$ (Single chain)
  - `FAHFA glycines`: $R_1-COO-R_2-CO-NH-CH_2-COOH$ (Two chains)
- **Chain Topology Axiom**:
  - `N-acyl glycines` strictly 1 fatty acyl chain.
  - `FAHFA glycines` strictly 2 fatty acyl chains.
- **Fragmentation in MS/MS**:
  - Glycine-derived diagnostic ions:
    - Protonated glycine: $[Gly+H]^+$ ($m/z\ 76.0399$)
    - Deprotonated glycine: $[Gly-H]^-$ ($m/z\ 74.0242$)
    - Decarboxylation fragment: $[M-H-CO_2]^-$ ($[M-H-43.9898]^-$)
  - Fatty acyl chain ions:
    - Positive mode: Acylium $[R_1-CO]^+$ ($R_1\text{-H}_2\text{O}$)
    - Negative mode: Carboxylate $[R_1-COO]^-$ ($m/z\ 255.232$ for 16:0, $281.248$ for 18:1), $[R_2-COO]^-$
    - FAHFA glycines: Neutral loss of ester-linked fatty acid $NL[R_1]$

## Multi-Candidate Ranking & Conflict Resolution
- Glycine diagnostic fragments ($76.040, 74.024, [M-H-CO_2]^-$) are completely absent in other lipid classes (Cer, WE, DG, TG, FA).
- If false competitors lack glycine headgroup evidence, NAGly is promoted to Top 1 with high confidence.
