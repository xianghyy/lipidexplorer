---
name: LDGTS MS2 Review
description: Physical-evidence review and false-positive deconvolution for Monoacylglyceryl trimethylhomoserine (LDGTS) candidates.
---

# LDGTS Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Monoacyl Glyceryl Trimethylhomoserine Topology**: 1-O-acyl or 2-O-acyl-3-O-4'-(N,N,N-trimethyl)-homoserine-glycerol.
- **Positive Mode ($[M+H]^+$, $[M+Na]^+$)**:
  - **Betaine Headgroup Diagnostic Ion**: `[C7H14NO2]+` ($m/z\ 144.102$), the quaternary ammonium trimethylhomoserine (TMHS) cation.
  - **Deacylated Backbone Diagnostic Ion**: `[C10H22NO5]+` ($m/z\ 236.149$), glyceryl-TMHS cation formed by the neutral loss of the single fatty acyl chain $[M+H - R_1COOH]^+$.
  - **Mass Conservation Law**: For any $[M+H]^+$, $[M+H]^+ - 236.1493\text{ Da} = R_1COOH$ ($fa\_mass$).
  - **Single Acyl Chain Confirmation**: Fatty acylium cation `[R1-CO]+` ($[R_1CO]^+$) directly identifies the fatty acid chain length and double bonds.
  - **Minor Betaine Diagnostic Ions**:
    - `[C9H18NO4]+` ($m/z\ 204.123$)
    - `[C8H17NO3]+` ($m/z\ 175.120$)
    - `[C8H15NO3]+` ($m/z\ 173.105$)
    - `[C7H16NO3]+` ($m/z\ 162.113$)
    - `[C6H12NO2]+` ($m/z\ 130.086$)
- **Single-Chain Physical Axiom**:
  - LDGTS contains strictly ONE fatty acyl chain. Any claim of two chains on a monoacyl spectrum is physically impossible and penalized.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `LDGTS`, strictly maintain top ranking (`preserve`).
- **Group B Correction**: When false competitors (e.g. `LPC`, `LPE`, `MG`, `DGTS`) occupy Rank 1 due to isobaric overlap, apply physical evidence deconvolution:
  - Demote `LPC` when phosphocholine headgroup ($m/z\ 184.073$) is absent and betaine $144.102$ / $236.149$ is verified ($\Delta S = -30.0$).
  - Demote `LPE`, `MG`, `Cer` when their class diagnostic ions are absent ($\Delta S = -25.0$).
  - Demote diacyl `DGTS` when the second chain is missing and precursor matches monoacyl ($\Delta S = -20.0$).
  - Promote authentic `LDGTS` candidate with verified TMHS headgroup/backbone and matching acylium $[R_1CO]^+$.
- **Supported Structure Level**:
  - `molecular_species`: Betaine headgroup / backbone confirmed AND single chain $R_1$ confirmed by acylium or neutral loss.
  - `sum_composition`: Precursor and betaine headgroup confirmed, but chain unresolved.
  - `unresolved`: Betaine headgroup absent or unconfirmed.
