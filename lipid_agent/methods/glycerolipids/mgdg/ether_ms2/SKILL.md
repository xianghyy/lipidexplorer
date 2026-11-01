---
name: EtherMGDG MS2 Review
description: Physical-evidence review and false-positive deconvolution for Ether monogalactosyldiacylglycerol (EtherMGDG) candidates.
---

# EtherMGDG Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Ether Monogalactosyl Glycerol Topology**: 1-O-alkyl/alkenyl-2-O-acyl-3-O-($\beta$-D-galactopyranosyl)-glycerol.
- **Positive Mode ($[M+NH_4]^+$)**:
  - Characteristic neutral loss of galactose headgroup and ammonia/water: $[DG_{ether}-OH]^+$ (`M-Hex-NH3-H`).
  - Characteristic galactose neutral losses: $NL[Hex] = [M+NH_4-Hex]^+$ and $NL[Hex+NH_3] = [DG_{ether}+H]^+$.
  - sn-2 ester acylium/acylglycerol fragment: `R2-Dmag+H` ($[R_2COO-C_3H_5]^+$).
- **Negative Mode ($[M+HCOO]^-$, $[M+CH_3COO]^-$, $[M-H]^-$)**:
  - sn-2 fatty carboxylate anion: $[R_2COO]^-$ (`R2-H`).
  - sn-1 ether-linked galactosylglycerol remnant: $[M - H - R_2COOH]^-$ (`NL[R2]-H`).
- **Asymmetric Chain Cleavage (Ether vs Ester)**:
  - **Physical Axiom**: The sn-1 alkyl/alkenyl linkage is an ether bond and CANNOT form a free carboxylate anion $[R_1COO]^-$. Any claim of $[R_1COO]^-$ is chemically forbidden.
  - Identification of sn-2 ester chain combined with precursor mass and ether-containing remnant uniquely confirms the sn-1 ether chain via mass conservation.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `EtherMGDG`, strictly maintain top ranking (`preserve`).
- **Group B Correction**: When false competitors (e.g., `TG`, `HexCer`, `OxTG`, `PC`, `PE`, `SM`) occupy Rank 1 due to isobaric overlap, apply physical evidence deconvolution:
  - Demote `TG` when hexose neutral loss is missing and false 3-chain claims are made ($\Delta S = -30.0$).
  - Demote `HexCer` when sphingoid base fragments are missing ($\Delta S = -30.0$).
  - Demote `OxTG` and phospholipids lacking phosphate headgroups ($\Delta S = -25.0$).
  - Promote authentic `EtherMGDG` candidate with verified galactosyl neutral loss / core and matching sn-2 carboxylate/neutral loss fragments.
- **Supported Structure Level**:
  - `molecular_species`: Galactose headgroup/core verified, sn-2 ester chain verified by carboxylate or neutral loss (and sn-1 ether chain constrained by precursor mass).
  - `sum_composition`: Precursor and headgroup confirmed, but sn-2 chain fragments unresolved.
  - `unresolved`: Headgroup absent or unconfirmed.
