---
name: EtherDG MS2 Review
description: Physical-evidence review and false-positive deconvolution for Ether diacylglycerol (DG EtherDG) candidates.
---

# EtherDG Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Ether Diacylglycerol Topology**: 1-O-alkyl/alkenyl-2-O-acylglycerol (`${R1}OCC(CO)O${R2}`).
- **Ionization in ESI+**:
  - Dominant precursor in ammonium mobile phases: $[M+NH_4]^+$ (`M+NH4`).
  - Characteristic in-source/MS2 dehydration ion: $[M+H-H_2O]^+$ (`M+H-H2O`).
- **Chain Cleavage Chemistry (Ether vs Ester)**:
  - **sn-2 Ester Cleavage**:
    - Generates acylium ion `[R2CO]+` (`R2-CO`) directly from the ester-linked fatty acid.
    - Loss of sn-1 ether fatty alcohol along with ammonia leaves sn-2 monoacylglycerol carbocation `[MG(R2)-H2O+H]+` (`NL[SN1]-EtherDG`).
  - **sn-1 Ether Cleavage**:
    - Ether bond does NOT cleave into a free fatty acid or direct acylium.
    - Neutral loss of the sn-2 ester fatty acid leaves the intact 1-monoalkylglycerol core `[MG(O-R1)+H]+` (`NL[R2]-H2O`).
  - Together, `R2-CO` (or `NL[SN1]-EtherDG`) and `NL[R2]-H2O` provide mutually orthogonal confirmation of both sn-2 acyl and sn-1 ether chains at the molecular species level.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `EtherDG`, strictly maintain top ranking (`preserve`, Broken = 0).
- **Group B Correction**: When false competitors (e.g., `TG`, `PC`, `PE`, `SM`, `Cer`) occupy Rank 1 due to isobaric precursor overlap:
  - Demote `TG` candidates when MS2 exhibits the monoalkyl ether core `NL[R2]-H2O` and lacks 3 distinct fatty acyl neutral losses ($\Delta S = -25.0$).
  - Demote phospholipids lacking phosphate headgroup fragments (e.g., phosphocholine 184.07, phosphoethanolamine neutral loss 141.02) ($\Delta S = -25.0$).
  - Demote sphingolipids lacking sphingoid base fragments ($\Delta S = -25.0$).
  - Promote authentic `EtherDG` candidates with verified `R2-CO`, `NL[R2]-H2O`, and `NL[SN1]-EtherDG` fragments ($\Delta S = +35.0$).

## 3. Supported Structure Levels
- `molecular_species`: Precursor verified, and both sn-1 ether chain and sn-2 acyl chain verified via diagnostic fragments (`NL[R2]-H2O` + `R2-CO` / `NL[SN1]-EtherDG`).
- `sum_composition`: Precursor verified with one chain or sum composition consistent.
- `class`: Precursor adduct verified without distinct chain assignment.
- `unresolved`: Precursor or class unconfirmed.
