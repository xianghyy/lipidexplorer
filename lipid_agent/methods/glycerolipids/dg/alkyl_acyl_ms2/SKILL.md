---
name: dg_alkyl_acyl_ms2
description: Deterministic ordinary-MS2 review method for 1-alkyl,2-acylglycerol (DG alkyl-acyl / DG(O-)) ether-linked neutral glycerolipids.
---

# DG Alkyl-Acyl (DG(O-)) Ordinary-MS2 Method

## 1. Scope & Biological Physics
- **Lipid Class**: 1-alkyl,2-acylglycerol (`DG alkyl-acyl`, `DG(O-)`), an ether-linked neutral glycerolipid consisting of a glycerol backbone with an alkyl ether bond at the sn-1 position and a fatty acyl ester bond at the sn-2 position.
- **Ether Bond Physics**: The sn-1 alkyl ether linkage (`-O-CH2-`) is chemically stable under low-energy collision-induced dissociation (CID) and does not release free carboxylate anions or free fatty acid neutral losses.
- **Ester Bond Physics**: The sn-2 fatty acyl ester linkage (`-O-CO-`) readily cleaves under CID to yield carboxylate anions `[R2-H]-` in negative mode or neutral loss of carboxylic acid `[M+H-R2COOH]+` in positive mode.
- **Chain Mass Balance**: The sn-1 alkyl chain is resolved by subtracting the sn-2 acyl moiety and glycerol core from the intact precursor ion.

## 2. Mass Spectrometry Characteristics
- **Ionization**: Positive mode commonly forms `[M+NH4]+`, `[M+Na]+`, and `[M+H]+`. Negative mode forms `[M-H]-`, `[M+HCOO]-`, and `[M+CH3COO]-`.
- **Negative Mode Fragments**:
  - Fatty acyl carboxylate: `[R2-H]-` uniquely diagnostic for the sn-2 esterified fatty acid.
  - Absence of alkyl ether carboxylate: `[R1-H]-` is not formed from the ether bond.
- **Positive Mode Fragments**:
  - Neutral loss of water: `[M+H-H2O]+`.
  - Neutral loss of fatty acid: `[M+H-R2COOH]+` or `[M+NH4-NH3-R2COOH]+`.
- **Distinguishing from Ether Phospholipids**:
  - Strict absence of polar headgroup fragments (e.g., phosphocholine `m/z 184.0733`, phosphoethanolamine neutral loss `NL 141.0191`).
- **Distinguishing from Ceramides**:
  - Strict absence of long-chain sphingoid base signature ions (e.g., `d18:1` at `m/z 264.2691`, `m/z 282.2797`).

## 3. Supported Structural Levels
- `molecular_species`: Supported when the sn-2 fatty acyl chain is confirmed by direct fragment/neutral loss evidence and the sn-1 alkyl chain satisfies precursor mass conservation.
- `sum_composition`: Supported when precursor matches DG(O-) formula but specific acyl fragment evidence is ambiguous or absent.
- `class`: Supported conditionally when neutral glycerolipid core features are identified without chain resolution.
- `sn_position`, `double_bond_position`, `double_bond_geometry`: Unconfirmed under low-energy CID.
