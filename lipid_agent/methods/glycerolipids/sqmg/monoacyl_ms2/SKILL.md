---
name: sqmg_monoacyl_ms2
description: Deterministic ordinary-MS2 review method for Sulfoquinovosylmonoacylglycerol (SQMG) single fatty acyl lipids.
---

# SQMG Monoacyl Ordinary-MS2 Method

## 1. Scope & Biological Physics
- **Lipid Class**: Sulfoquinovosylmonoacylglycerol (`SQMG`), an acidic plant/algal sulfolipid monoacyl derivative formed by lipolytic cleavage of SQDG.
- **Acyl Chains**: Exactly 1 fatty acyl chain (`R1`).
- **Ionization**: Readily ionizes in negative mode as `[M-H]-` and `[M+HCOO]-`.

## 2. Mass Spectrometry Characteristics
- **Headgroup Anion**: Sulfoquinovose anion `C6H9O7S-` at *m/z* 225.0074.
- **Cross-Ring Fragment**: `C3H5O6S-` at *m/z* 168.9812.
- **Sulfur Fragments**: `HSO3-` (*m/z* 80.9652) and `SO3-.` (*m/z* 79.9574).
- **Sulfoquinovosylglycerol Backbone**: `[M-R1+H2O-H]-` at *m/z* 317.0548 following neutral loss of the single FA chain.
- **Fatty Acyl Carboxylate**: `[R1-H]-` uniquely identifying the single acyl chain.

## 3. Supported Structural Levels
- `molecular_species`: Supported when exact chain `R1` carboxylate is confirmed by direct observation.
- `sum_composition`: Supported when precursor agrees but chain carboxylate is ambiguous or absent.
- `class`: Supported conditionally when headgroup/sulfate fragments are confirmed.
- `sn_position`, `double_bond_position`, `double_bond_geometry`: Unconfirmed under low-energy CID.
