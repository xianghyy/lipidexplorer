---
name: SMGDG Diacyl MS2 Review
description: Physical-evidence review and false-positive deconvolution for Sulfo-monogalactosyldiacylglycerol (SMGDG) candidates.
---

# SMGDG Diacyl Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Sulfo-monogalactosyl Glycerol Topology**: 1,2-diacyl-3-O-(6'-sulfo-$\beta$-D-galactopyranosyl)-glycerol.
- **Negative Mode ($[M-H]^-$)**:
  - Strong sulfo-sugar diagnostic headgroup anion: $[C_6H_9O_8S]^-$ at $m/z\ 241.0018$.
  - Bisulfate characteristic ion: $[HSO_4]^-$ at $m/z\ 96.9596$, with sulfite $[SO_3]^-$ at $m/z\ 79.9568$.
  - Diagnostic fatty carboxylate anions: $[R_1COO]^-$ and $[R_2COO]^-$.
  - Characteristic neutral loss of fatty acids: $[M - H - R_iCOOH]^-$ and $[M - H - R_iCOOH - H_2O]^-$.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `SMGDG`, strictly maintain top ranking (`preserve`).
- **Group B Correction**: When false competitors (e.g., cardiolipins `CL`, `BisMePA`, `PA`, `PEth`) are placed at Rank 1 due to overlapping nominal precursor masses, apply rigorous deconvolution:
  - Demote `CL` when cardiolipin four-chain / phosphatidylglycerol fragment ions are missing ($\Delta S = -35.0$).
  - Demote phospholipid competitors lacking phosphate headgroup fragments.
  - Promote authentic `SMGDG` candidate with verified sulfo-hexose ($m/z\ 241.002$), bisulfate ($m/z\ 96.960$), and fatty carboxylate anions.
- **Supported Structure Level**:
  - `molecular_species`: Both individual acyl chains matched by physical carboxylate or neutral loss fragments.
  - `sum_composition`: Precursor and sulfo-sugar class matched without full chain resolution.
