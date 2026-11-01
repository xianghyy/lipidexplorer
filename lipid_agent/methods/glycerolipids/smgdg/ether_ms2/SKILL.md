---
name: EtherSMGDG MS2 Review
description: Physical-evidence review and false-positive deconvolution for Ether sulfo-monogalactosyldiacylglycerol (EtherSMGDG) candidates.
---

# EtherSMGDG Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Ether Sulfo-monogalactosyl Glycerol Topology**: 1-O-alkyl/alkenyl-2-acyl-3-O-(sulfo-$\beta$-D-galactopyranosyl)-glycerol.
- **Negative Mode ($[M-H]^-$)**:
  - Diagnostic sulfo-sugar headgroup anion: $[C_6H_9O_8S]^-$ at $m/z\ 241.0018$.
  - Characteristic bisulfate ion: $[HSO_4]^-$ at $m/z\ 96.9596$ and sulfite $[SO_3]^-$ at $m/z\ 79.9568$.
  - **Asymmetric Chain Cleavage (Ether vs Ester)**:
    - The sn-2 ester acyl chain cleaves as a fatty carboxylate anion $[R_2COO]^-$ ($R2-H$) and generates neutral loss $[M - H - R_2COOH]^-$ ($NL[R2]$) and $[M - H - R_2COOH - H_2O]^-$.
    - **Physical Axiom**: The sn-1 alkyl/alkenyl linkage is an ether bond and CANNOT form a free carboxylate anion $[R_1COO]^-$. Any claim of $[R_1COO]^-$ is chemically forbidden.
    - Neutral loss $[M - H - R_2COOH]^-$ retains the sn-1 ether-linked glycerol-sulfohexose core, directly verifying both the sn-1 ether chain and sn-2 ester chain.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `EtherSMGDG`, strictly maintain top ranking (`preserve`).
- **Group B Correction**: When false competitors (e.g., `CL`, `BisMePA`, `PA`, `PEth`, `SQDG`) occupy Rank 1 due to isobaric overlap, apply physical evidence deconvolution:
  - Demote `CL` without cardiolipin fragments ($m/z\ 152.995$) by $-35.0$.
  - Demote phospholipid competitors lacking phosphate headgroups by $-30.0$.
  - Demote `SQDG` when $m/z\ 241.002$ is present and $m/z\ 225.007$ is missing by $-25.0$.
  - Promote authentic `EtherSMGDG` candidate with verified sulfo-sugar headgroup ($m/z\ 241.002$) and matching sn-2 carboxylate/neutral loss fragments.
- **Supported Structure Level**:
  - `molecular_species`: Sulfo-hexose headgroup verified, sn-2 ester acyl chain verified by carboxylate or neutral loss (and sn-1 ether chain constrained by precursor mass).
  - `sum_composition`: Precursor and headgroup confirmed, but sn-2 chain fragments unresolved.
  - `unresolved`: Headgroup absent or unconfirmed.
