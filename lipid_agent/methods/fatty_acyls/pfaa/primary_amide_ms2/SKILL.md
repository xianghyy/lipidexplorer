---
name: pfaa-primary-amide-ms2
description: Expert evaluation and physical MS2 evidence review for PFAA (Primary fatty acid amides).
---

# PFAA Primary Fatty Acid Amides MS2 Review Method

## Overview
This skill provides validated physical review and decision-tree logic for primary fatty acid amides ($R-CONH_2$) based on XML Rule Ordinal 10 (`classKey="PFAA" subclassKey="Primary amides"`).

## Structural Characteristics
- **Formula**: $R-CONH_2$
- **Single Acyl Chain Axiom**: strictly 1 acyl chain attached via primary amide bond.
- **Fragmentation**:
  - Homologous series of charge-remote primary amide fragments:
    - $[C_3H_8NO]^+$ ($m/z\ 74.0606$)
    - $[C_4H_{10}NO]^+$ ($m/z\ 88.0762$)
    - $[C_5H_{12}NO]^+$ ($m/z\ 102.0919$)
    - $[C_6H_{14}NO]^+$ ($m/z\ 116.1075$)
  - Aliphatic amine fragments:
    - $[C_6H_{11}N]^+$ ($m/z\ 97.0891$)
    - $[C_7H_{13}N]^+$ ($m/z\ 111.1048$)
  - Neutral loss and acylium ions:
    - $[R-H_2O-NH_3]^+$ ($[M+H-H_2O-NH_3]^+$)
    - $[R_1-CO]^+$ ($[M+H-NH_3]^+$)
    - $NL[C_4H_9]$ ($57.0704$ Da)

## Multi-Candidate Ranking & Conflict Resolution
- Primary amides possess unique homologous series ($88.076, 102.092$) that are completely absent in Wax Esters (WE), Free Fatty Acids (FA), or Ceramides (Cer).
- If false competitors lack primary amide diagnostic fragments, PFAA is promoted with high confidence.
