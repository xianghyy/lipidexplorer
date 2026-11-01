---
name: OxTG Oxidized MS2 Review
description: Physical-evidence review and false-positive deconvolution for Oxidized triradylglycerol (OxTG oxidized) candidates.
---

# OxTG Oxidized Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Oxidized Triradylglycerol Topology**: Glycerol backbone esterified with two unmodified fatty acyl chains (R1, R2 from `FA1`) and one oxidized fatty acyl chain (R3 from `OxFA`). SMILES: `${R1}OCC(CO${R2})O${R3}`.
- **Ionization in ESI+**:
  - Dominant precursor in ammonium mobile phases: $[M+NH_4]^+$, with facile neutral water loss $[M+NH_4-H_2O]^+$.
  - Sodiated adduct in alkali mobile phases: $[M+Na]^+$.
  - Protonated adduct in acidic mobile phases: $[M+H]^+$, with dehydration $[M+H-H_2O]^+$.
- **Chain Cleavage Chemistry & Evidence Condition**:
  - **Diacylglycerol (DG) Fragment Ions (C01)**:
    - Neutral loss of oxidized chain $R_3$: gives unmodified diacylglycerol carbocation `DG(R1/R2)+H` ($[DG(R_1/R_2)+H]^+$).
    - Neutral loss of unmodified chain $R_2$: gives oxidized diacylglycerol carbocation `DG(R1/R3)+H` ($[DG(R_1/R_3)+H]^+$).
    - Neutral loss of unmodified chain $R_1$: gives oxidized diacylglycerol carbocation `DG(R2/R3)+H` ($[DG(R_2/R_3)+H]^+$).
  - **Fatty Acylium Ions (C1)**:
    - Acylium ions of unmodified chains: `R1-OH` ($[R_1CO]^+$) and `R2-OH` ($[R_2CO]^+$).
    - Diagnostic oxidized acylium ion: `R3-OH` ($[R_3CO]^+$).
  - **Sodiated Neutral Loss Ions (+Na Mode)**:
    - Sodiated loss of unmodified chains: `NL[R1]+Na` and `NL[R2]+Na`.
    - Sodiated loss of oxidized chain: `NL[R3]+Na` ($[DG(R_1/R_2)+Na]^+$).
  - **Strict Evidence Condition**:
    - The presence of the oxidized chain $R_3$ MUST be directly confirmed by detecting at least ONE of:
      `DG(R1/R3)+H`, `DG(R2/R3)+H`, `R3-OH`, or `NL[R3]+Na`.
    - Candidates lacking all oxidized chain fragments cannot be confirmed as `OxTG`.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `OxTG`, strictly maintain top ranking (`preserve`, Broken = 0).
- **Group B Correction**: When false competitors (e.g., unmodified `TG`, `PC`, `PE`, `SM`, `Cer`) occupy Rank 1 due to isobaric precursor overlap:
  - Demote unmodified `TG` candidates when MS2 displays oxidized DG fragments or oxidized acylium ions but lacks standard triacyl unoxidized patterns ($\Delta S = -25.0$).
  - Demote phospholipids lacking phosphate headgroup fragments ($\Delta S = -25.0$).
  - Demote sphingolipids lacking sphingoid base fragments ($\Delta S = -25.0$).
  - Promote authentic `OxTG` candidates with verified oxidized chain evidence (`DG(R1/R3)+H`, `DG(R2/R3)+H`, `R3-OH`, or `NL[R3]+Na`) ($\Delta S = +35.0$).

## 3. Supported Structure Levels
- `molecular_species`: Precursor verified, XML evidence condition satisfied (at least one oxidized chain fragment confirmed), and complementary unmodified chain evidence observed.
- `sum_composition`: Precursor verified with one oxidized chain fragment observed.
- `class`: Precursor adduct verified consistent with OxTG without detailed chain cleavage.
- `unresolved`: Precursor or class unconfirmed.
