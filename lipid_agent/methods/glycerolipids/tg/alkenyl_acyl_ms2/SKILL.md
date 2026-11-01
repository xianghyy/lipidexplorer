---
name: tg_alkenyl_acyl_ms2
description: Deterministic ordinary-MS2 review method for alkenyldiacylglycerol (TG alkenyl-acyl / TG(P-) / Plasmenyl-TG) ether-linked neutral glycerolipids.
---

# TG Alkenyl-Acyl (TG(P-) / Plasmenyl-TG) Ordinary-MS2 Method

## 1. Scope & Biological Physics
- **Lipid Class**: Alkenyldiacylglycerol (`TG alkenyl-acyl`, `TG(P-)`, `Plasmenyl-TG`), an ether-linked neutral triradylglycerol consisting of a glycerol backbone with a 1Z-alkenyl ether bond at the sn-1 position and two fatty acyl ester bonds at the sn-2 and sn-3 positions.
- **Ether Bond Physics**: The sn-1 alkenyl ether linkage (`-O-CH=CH-`) exhibits vinyl ether resonance stability under low-energy collision-induced dissociation (CID) and does not release free carboxylate anions or free fatty acid neutral losses.
- **Ester Bond Physics**: The sn-2 and sn-3 fatty acyl ester linkages (`-O-CO-`) readily cleave under CID to yield neutral losses of carboxylic acid `[M+NH4-R2COOH]+`, `[M+NH4-R3COOH]+`, `[M+H-R2COOH]+`, `[M+H-R3COOH]+` in positive mode or carboxylate anions `[R2-H]-`, `[R3-H]-` in negative mode.
- **Chain Mass Balance**: The sn-1 alkenyl chain is resolved by subtracting the sn-2 and sn-3 acyl moieties and glycerol core from the intact precursor ion, and confirmed by monoalkenylglycerol-like fragment `MG(R1)-OH`.

## 2. Mass Spectrometry Characteristics
- **Ionization**: Positive mode predominantly forms `[M+NH4]+`, `[M+H]+`, and `[M+Na]+`. Negative mode forms `[M+HCOO]-`, `[M+CH3COO]-`, and `[M-H]-`.
- **Positive Mode Fragments**:
  - Neutral loss of ammonia: `[M+NH4-NH3]+ = [M+H]+`.
  - Neutral loss of fatty acids: `NL[R2]`, `NL[R3]`.
  - Double fatty acid loss: `NL[R2-R3]`.
  - Alkenyl backbone core: `MG(R1)-OH`.
  - Acylium ions: `R2-OH` (`[R2]+`), `R3-OH` (`[R3]+`).
- **Distinguishing from Isobaric and Near-Isobaric Species**:
  - Distinguishing from `TG(O-)`: `TG(P-)` has one extra degree of unsaturation ($H_2$, 2.0156 Da lower mass) in the ether chain.
  - Distinguishing from `DG` diacyl and `DG(P-)`: `TG(P-)` exhibits two ester losses preserving the alkenyl ether glycerol core.
- **Distinguishing from Ether Phospholipids**:
  - Strict absence of polar headgroup fragments (e.g., phosphocholine `m/z 184.0733`, phosphoethanolamine neutral loss `NL 141.0191`).

## 3. Supported Structural Levels
- `molecular_species`: Supported when the acyl chains are confirmed by direct fragment/neutral loss evidence and the sn-1 alkenyl chain satisfies precursor mass conservation.
- `sum_composition`: Supported when precursor matches TG(P-) formula but specific acyl fragment evidence is ambiguous or absent.
- `class`: Supported conditionally when neutral triradylglycerol core features are identified without chain resolution.
- `sn_position`, `double_bond_position`, `double_bond_geometry`: Unconfirmed under low-energy CID.
