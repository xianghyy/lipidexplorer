---
name: EtherDGDG MS2 Review
description: Physical-evidence review and false-positive deconvolution for Ether digalactosyldiacylglycerol (EtherDGDG) candidates.
---

# EtherDGDG Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Ether Digalactosyl Glycerol Topology**: 1-O-alkyl/alkenyl-2-O-acyl-3-O-($\alpha$-D-galactopyranosyl-(1$\to$6)-$\beta$-D-galactopyranosyl)-glycerol.
- **Positive Mode ($[M+NH_4]^+$)**:
  - Characteristic neutral loss of digalactose headgroup and ammonia/water: $[DG_{ether}-OH]^+$ (`M-Hex2-NH3-H`).
  - Digalactosyl and monogalactosyl neutral losses: $NL[Hex_2] = [M+NH_4-Hex_2]^+$ and $NL[Hex] = [M+NH_4-Hex]^+$.
  - sn-1 ether chain neutral loss: `NL[SN1]-EtherDGDG` ($[M+NH_4-NH_3-R_1+H_2]^+$).
  - sn-2 ester acylium/acylglycerol fragment: `[R2CO]^+` and `R2-Dmag+H` ($[R_2COO-C_3H_5]^+$).
  - Digalactosyl headgroup oxonium / core fragments at m/z 343.10, 325.09, 179.08, 163.06.
- **Negative Mode ($[M+HCOO]^-$, $[M+CH_3COO]^-$, $[M-H]^-$)**:
  - Intact deprotonated precursor $[M-H]^-$ via acetate loss `M-FA-Hac` or formate loss `M-FA-HCOOH`.
  - sn-2 fatty carboxylate anion: $[R_2COO]^-$ (`R2-H`).
  - sn-1 ether-linked digalactosylglycerol remnant: $[NL[SN2]-EtherDGDG]^-$ ($R_1 + C_{15}H_{25}O_{13}$, core mass $413.1295\text{ Da}$).
- **Asymmetric Chain Cleavage (Ether vs Ester)**:
  - **Physical Axiom**: The sn-1 alkyl/alkenyl linkage is an ether bond and CANNOT form a free carboxylate anion $[R_1COO]^-$. Any claim of $[R_1COO]^-$ is chemically forbidden.
  - Identification of sn-2 ester chain combined with precursor mass and ether-containing remnant uniquely confirms the sn-1 ether chain via mass conservation.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `EtherDGDG`, strictly maintain top ranking (`preserve`).
- **Group B Correction**: When false competitors (e.g., `TG`, `HexCer`, `OxTG`, `PC`, `PE`, `SM`) occupy Rank 1 due to isobaric overlap, apply physical evidence deconvolution:
  - Demote `TG` when hexose neutral loss is missing and false 3-chain claims are made ($\Delta S = -30.0$).
  - Demote `HexCer` when sphingoid base fragments are missing ($\Delta S = -30.0$).
  - Demote `OxTG` and phospholipids lacking phosphate headgroups ($\Delta S = -25.0$).
  - Promote authentic `EtherDGDG` candidate with verified digalactosyl neutral loss / core and matching sn-2 carboxylate/neutral loss fragments.
- **Supported Structure Level**:
  - `molecular_species`: Digalactose headgroup/core verified, sn-2 ester chain verified by carboxylate or neutral loss (and sn-1 ether chain constrained by precursor mass).
  - `sum_composition`: Precursor and headgroup confirmed, but sn-2 chain fragments unresolved.
  - `unresolved`: Headgroup absent or unconfirmed.
