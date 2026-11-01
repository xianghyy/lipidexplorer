---
name: dg_alkenyl_acyl_ms2
description: Deterministic ordinary-MS2 review method for alkenylacylglycerol (DG alkenyl-acyl / DG(P-) / Plasmenyl-DG) plasmenyl ether neutral glycerolipids.
---

# DG Alkenyl-Acyl (DG(P-)) Ordinary-MS2 Method

## 1. Scope & Biological Physics
- **Lipid Class**: Alkenylacylglycerol (`DG alkenyl-acyl`, `DG(P-)`, `Plasmenyl-DG`), a plasmenyl ether-linked neutral glycerolipid with an alkenyl ether (vinyl ether, `-O-CH=CH-`) linkage at the sn-1 position and a fatty acyl ester bond at the sn-2 position.
- **Vinyl Ether Bond Physics**: The sn-1 alkenyl ether linkage contains an $\alpha,\beta$-unsaturated ether bond (`-O-CH=CH-`). It differs from alkyl ether (`DG(O-)`) by having one additional degree of unsaturation (2.016 Da lower mass for identical carbon chain).
- **Ester Bond Physics**: The sn-2 fatty acyl ester linkage readily cleaves under CID to yield carboxylate anions `[R2-H]-` in negative mode or neutral loss of carboxylic acid `[M+H-R2COOH]+` / `[M+NH4-NH3-R2COOH]+` in positive mode.
- **Chain Mass Balance**: The sn-1 alkenyl ether chain is resolved by subtracting the sn-2 acyl moiety and glycerol core from the intact precursor ion.

## 2. Mass Spectrometry Characteristics
- **Ionization**: Positive mode commonly forms `[M+NH4]+`, `[M+Na]+`, and `[M+H]+`. Negative mode forms `[M-H]-`, `[M+HCOO]-`, and `[M+CH3COO]-`.
- **Negative Mode Fragments**:
  - Fatty acyl carboxylate: `[R2-H]-` uniquely diagnostic for the sn-2 esterified fatty acid.
  - Alkenyl fragments: `[R1-H]-` or vinyl ether derivatives may be observed conditionally.
- **Positive Mode Fragments**:
  - Neutral loss of water: `[M+H-H2O]+` (`M-OH`).
  - Neutral loss of sn-2 fatty acid: `[M+H-R2COOH]+` or `[M+NH4-NH3-R2COOH]+` (`M-R2OH` / `NL[R2]`).
- **Distinguishing from Alkyl Ether DG(O-)**:
  - Strict 2.016 Da mass separation corresponding to the vinyl double bond of the alkenyl ether.
- **Distinguishing from Ether Phospholipids & Ceramides**:
  - Absence of polar headgroup fragments (phosphocholine `m/z 184.0733`, phosphoethanolamine `NL 141.0191`) and absence of sphingoid base signature ions (`d18:1` at `m/z 264.2691`, `m/z 282.2797`).

## 3. Supported Structural Levels
- `molecular_species`: Supported when the sn-2 fatty acyl chain is confirmed by direct fragment/neutral loss evidence and the sn-1 alkenyl chain satisfies precursor mass conservation.
- `sum_composition`: Supported when precursor matches DG(P-) formula but specific acyl fragment evidence is ambiguous or absent.
- `class`: Supported conditionally when neutral glycerolipid core features are identified without chain resolution.
- `sn_position`, `double_bond_position`, `double_bond_geometry`: Unconfirmed under low-energy CID.
