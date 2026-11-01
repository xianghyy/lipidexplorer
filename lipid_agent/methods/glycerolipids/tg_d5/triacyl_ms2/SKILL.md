---
name: TG[D5] Triacyl MS2 Review
description: Physical-evidence review and false-positive deconvolution for D5-labeled Triacylglycerol (TG[D5]) candidates.
---

# TG[D5] Triacyl Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Deuterated Glycerol Backbone**: Carries a 1,2,3-propanetriol-d5 backbone ($C_3D_5$).
- **Mass Shift Axiom**: All fragment ions containing the glycerol core retain a $+5.0314\text{ Da}$ mass shift compared to unlabeled triacylglycerols.
- **Three Acyl Chains**: Composed of three fatty acyl substituents ($R_1, R_2, R_3$) esterified to the glycerol-d5 core.
- **Fragmentation in Positive Mode ($[M+H]^+$, $[M+Na]^+$, $[M+NH_4]^+$)**:
  - Neutral loss of fatty acid from $[M+NH_4]^+$ produces diacylglycerol-d5 cations: $[DG(d5) - OH]^+ = [M + NH_4 - R_iCOOH - NH_3]^+$.
  - Acylium cations: $[R_i - OH]^+ = [R_iCO]^+$.
  - Ammonia neutral loss: $[M + NH_4 - NH_3]^+ = [M+H]^+$.
  - Monoacylglycerol-d5 cations: $[MG(d5) - OH]^+$.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `TG[D5]`, strictly maintain top ranking (`preserve`).
- **Group B Correction**: When false unlabeled competitors (e.g., unlabeled `TG`, `OxTG`, `PC`, `DG`) are placed at Rank 1, apply rigorous deconvolution:
  - Demote unlabeled TG claiming false isotopic/adduct matches.
  - Promote authentic `TG[D5]` candidate with verified acyl neutral losses and acylium ions.
- **Supported Structure Level**:
  - `molecular_species`: At least two or three individual acyl chains matched by physical fragments.
  - `sum_composition`: Precursor and class matched without full chain resolution.
