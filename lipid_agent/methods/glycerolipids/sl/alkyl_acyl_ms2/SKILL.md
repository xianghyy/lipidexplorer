# Seminolipid (SL) Ordinary MS2 Review Method

## Method Summary
- **Method ID**: `sl_alkyl_acyl_ms2`
- **Class**: `SL` (Seminolipids, 精子脂)
- **Subclass**: `Seminolipid` (XML Ordinal 32)
- **Supported Adducts**: `+H`, `+Na`, `+NH4`, `-H`, `+HCOO`
- **Supported Structure Levels**: `class`, `sum_composition`, `molecular_species`
- **Forbidden Claims**: `sn_position`, `double_bond_position`, `double_bond_geometry`

## Core Fragmentation & Physics
1. **Sulfated Galactosyl Diagnosis**:
   - Sulfated galactosylglycerol core fragment anion `C9H15O9S` ($m/z\ 299.043$) and oxygenated variant `C9H15O10S` ($m/z\ 315.038$).
   - Bisulfate anion `HSO4-` ($m/z\ 96.960$) and sulfite radical anion `SO3-` ($m/z\ 79.957$).
   - Positive mode neutral loss of sulfuric acid ($H_2SO_4$, 98 Da): `M-H2SO4+H` and `M-H2SO4+NH4`.
2. **Chain Evidence**:
   - sn-2 fatty acyl carboxylate anion `R2-H` in negative mode.
   - sn-1 alkyl ether retaining lyso-seminolipid anion `LSL(R1)-H2O-H` in negative mode.
   - Composition balance inference for the second chain when one chain is directly observed and precursor mass matches.
3. **Competitive Adjudication**:
   - Defeats phospholipids lacking diagnostic headgroup (no 184/140/241/etc.).
   - Defeats non-sulfated neutral lipids (DG/TG) and non-sulfur galactolipids (MGDG/DGDG).
   - Preserves correct Top 1 candidates under the Incumbent Preservation Rule.
