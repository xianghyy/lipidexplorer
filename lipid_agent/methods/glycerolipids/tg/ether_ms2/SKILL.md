---
name: EtherTG MS2 Review
description: Physical-evidence review and false-positive deconvolution for Ether alkyldiacylglycerol (TG EtherTG) candidates.
---

# EtherTG Ordinary MS2 Identification Method

## 1. Physical Axioms & Boundary Principles
- **Ether Alkyldiacylglycerol Topology**: 1-O-alkyl/alkenyl-2,3-diacylglycerol (`${R1}OCC(CO${R2})O${R3}`).
- **Ionization in ESI+**:
  - Dominant precursor in ammonium mobile phases: $[M+NH_4]^+$.
  - Sodiated adduct in alkali mobile phases: $[M+Na]^+$.
- **Chain Cleavage Chemistry (Ether vs Ester)**:
  - **sn-1 Ether Cleavage**:
    - Ether bond does NOT cleave into free fatty acid.
    - Neutral loss of the sn-1 ether alcohol along with ammonia leaves the diacylglycerol carbocation `[DG(R2/R3)-H2O+H]+` (`NL[SN1]-EtherTG-NH4`).
  - **sn-2 / sn-3 Ester Cleavages**:
    - Loss of sn-2 fatty acid leaves ether-diacylglycerol carbocation `[DG(O-R1/R3)-H2O+H]+` (`NL[SN2]-EtherTG-NH4`) or sodiated product (`NL[SN2]-EtherTG-Na`).
    - Loss of sn-3 fatty acid leaves ether-diacylglycerol carbocation `[DG(O-R1/R2)-H2O+H]+` (`NL[SN3]-EtherTG-NH4`) or sodiated product (`NL[SN3]-EtherTG-Na`).
  - The combination of neutral losses directly and unambiguously establishes all 3 chain identities at the molecular species level.

## 2. Decision Tree & Ranking Policy
- **Group A Stability**: When the engine top candidate is already `EtherTG`, strictly maintain top ranking (`preserve`, Broken = 0).
- **Group B Correction**: When false competitors (e.g., standard triacyl `TG`, `PC`, `PE`, `SM`, `Cer`) occupy Rank 1 due to isobaric precursor overlap:
  - Demote standard triacyl `TG` candidates when MS2 displays the ether alcohol neutral loss `NL[SN1]-EtherTG-NH4` and ether-diacylglycerol cores, but lacks standard triacyl triple neutral loss patterns ($\Delta S = -25.0$).
  - Demote phospholipids lacking phosphate headgroup fragments ($\Delta S = -25.0$).
  - Demote sphingolipids lacking sphingoid base fragments ($\Delta S = -25.0$).
  - Promote authentic `EtherTG` candidates with verified `NL[SN1]-EtherTG-NH4`, `NL[SN2]-EtherTG-NH4`, and `NL[SN3]-EtherTG-NH4` fragments ($\Delta S = +35.0$).

## 3. Supported Structure Levels
- `molecular_species`: Precursor verified, and at least two distinct chain neutral losses verified (with the third constrained by mass conservation).
- `sum_composition`: Precursor verified with one chain neutral loss observed.
- `class`: Precursor adduct verified without distinct chain assignment.
- `unresolved`: Precursor or class unconfirmed.
