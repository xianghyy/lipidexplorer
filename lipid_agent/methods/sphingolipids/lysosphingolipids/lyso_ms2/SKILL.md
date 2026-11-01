---
name: lyso_sphingolipid_ms2
description: Nature-grade MS2 review and arbitration method for Lysosphingolipids (LSM, Lysodihydrosphingomyelins, LysoHexCer / Psychosines).
---

# Lysosphingolipid MS2 Review Method

## Overview
This method provides expert-level identification, verification, and candidate re-ranking for Lysosphingolipids across tandem mass spectrometry (MS/MS) datasets.

## Supported Lipid Classes (3 XML Rules)
- `LSM` (Lysosphingomyelins, Ordinal 74 / Idx 73)
- `LSM` (Lysodihydrosphingomyelins, Ordinal 75 / Idx 74)
- `LysoHexCer` (Monoacylglycerol monosaccharides / Psychosines, Ordinal 314 / Idx 313)

## Core Analytical Rules & Physical Mechanisms
1. **Single Chain Principle**:
   - Strictly 1 sphingoid long-chain base (fa-chain = 1).
2. **Phosphocholine Signature (LSM)**:
   - $m/z\ 184.0733$ (`(P-Cho)+H`), $m/z\ 104.1070$, $m/z\ 86.0964$ (positive mode).
   - $m/z\ 168.0426$ (`(P-CHO)-CH3-H`, negative mode).
3. **Hexose Signature (LysoHexCer / Psychosines)**:
   - $m/z\ 203.0526$ (`Hex+Na`).
   - Neutral loss of anhydrohexose $\Delta m = 162.0528$.
4. **Sphingoid Base Fragments**:
   - $m/z\ 264.2690$ (`SPH+H-2H2O`) / $282.2800$ (`SPH+H-H2O`) for d18:1.
   - $m/z\ 266.2848$ / $284.2953$ for d18:0 (dihydrosphingosine).
