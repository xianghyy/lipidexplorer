---
name: TG TG-EST MS2 Review
description: Physical-evidence review and false-positive deconvolution for Triacylglycerol estolide (TG TG-EST) candidates.
---

# TG TG-EST Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Triacylglycerol Estolide Topology**: Glycerol backbone esterified with two standard fatty acyl chains ($R_1$, $R_3$ from `FA4`), and one hydroxy fatty acid ($R_2$ from `TG_EST_HFA_acyl`) which is in turn esterified at its hydroxyl group by a fourth fatty acid ($R_4$ from `FA4`). SMILES: `${R1}OCC(CO${R2}${R4})O${R3}`.
- **Ionization in ESI+**:
  - Dominant precursor in ammonium mobile phases: $[M+NH_4]^+$, with ammonia loss $[M+H]^+$ (`NL[NH3]`).
  - Sodiated adduct in alkali mobile phases: $[M+Na]^+$.
  - Protonated adduct in acidic mobile phases: $[M+H]^+$.
- **Estolide Specific Fragmentation Chemistry**:
  - **Loss of Entire Estolide Branch ($R_2+R_4$)**:
    - Generates diacylglycerol carbocation `[DG(R1/R3)+H]+` (`M-FAHFA+H` or `NL[R2+R4]`).
  - **Diagnostic Estolide Ions ($C_2$)**:
    - Cleavage of the glycerol-ester bond releases the estolide acylium cation `FAHFA-Acyl` ($[FAHFA-OH+H]^+$).
    - In $+Na$ mode, releases sodiated estolide `FAHFA+Na` ($[FAHFA+Na]^+$).
  - **Cleavage of Branching Fatty Acid ($R_4$)**:
    - Neutral loss of $R_4$ leaves `NL[R4]` or `M-R4OH`.
    - Generates acylium cation `R4-OH` ($[R_4CO]^+$) or sodiated acid `R4-acid+Na`.
  - **Cleavage of Backbone Fatty Acids ($R_1$, $R_3$)**:
    - Neutral loss of $R_1$: `NL[R1]`, `M-R1OH`, and acylium ion `R1-OH`.
    - Neutral loss of $R_3$: `NL[R3]`, `M-R3OH`, and acylium ion `R3-OH`.
    - In $+Na$ mode: `R1-acid+Na`, `R3-acid+Na`, `R2-acid+Na`.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `TG TG-EST`, strictly maintain top ranking (`preserve`, Broken = 0).
- **Group B Correction**: When false competitors (e.g. unbranched triacyl `TG`, `PC`, `PE`, `SM`, `Cer`) occupy Rank 1 due to isobaric precursor overlap:
  - Demote standard triacyl `TG` candidates when MS2 displays estolide-specific fragments (`FAHFA-Acyl`, `FAHFA+Na`, `M-FAHFA+H`, `NL[R2+R4]`, `NL[R4]`) ($\Delta S = -25.0$).
  - Demote phospholipids lacking phosphate headgroups ($\Delta S = -25.0$).
  - Demote sphingolipids lacking sphingoid bases ($\Delta S = -25.0$).
  - Promote authentic `TG TG-EST` candidates with confirmed estolide diagnostic ions and multi-chain cleavage ($\Delta S = +35.0$).

## 3. Supported Structure Levels
- `molecular_species`: Precursor verified, estolide diagnostic evidence confirmed (`FAHFA-Acyl`, `FAHFA+Na`, `M-FAHFA+H`, or `NL[R2+R4]`), and individual chain evidence ($R_1$, $R_3$, $R_4$) observed.
- `sum_composition`: Precursor verified with estolide diagnostic evidence observed.
- `class`: Precursor adduct verified consistent with TG-EST without detailed chain cleavage.
- `unresolved`: Precursor or class unconfirmed.
