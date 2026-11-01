# MGDG Diacyl Ordinary MS2 Review Method

## Method Summary
- **Method ID**: `mgdg_diacyl_ms2`
- **Class**: `MGDG` (Monogalactosyldiacylglycerols, 单半乳糖二酰甘油)
- **Subclass**: `Monogalactosyldiacylglycerol` (XML Ordinal 29)
- **Supported Adducts**: `+Na`, `+NH4`, `-H`, `+HCOO`, `+CH3COO`
- **Supported Structure Levels**: `class`, `sum_composition`, `molecular_species`
- **Forbidden Claims**: `sn_position`, `double_bond_position`, `double_bond_geometry`

## Core Fragmentation & Physics
1. **Galactosyl Diagnosis**:
   - Sodiated dehydrated galactosylglycerol `[Hex]OCC=C + Na` at $m/z\ 243.084$.
   - Loss of galactose and ammonia in `+NH4`: `M-Hex-NH3-H` ($[DG+H]^+$) and `M-Hex-NH3-H3O` ($[DG+H-H_2O]^+$).
   - Negative mode lyso-MGDG anions: `MGMG{R1}-H` and `MGMG{R2}-H`.
2. **Chain Evidence**:
   - Direct fatty acyl carboxylates `R1-H`, `R2-H` in ESI-.
   - Fatty acid loss with sodium `M-R1+Na`, `M-R2+Na` in ESI+.
   - Composition balance inference for the second chain when one chain is directly observed and precursor mass matches.
3. **Competitive Adjudication**:
   - Defeats phospholipids lacking diagnostic headgroup (no 184/140/241/etc.).
   - Defeats neutral lipids (DG/TG) lacking galactosyl headgroup.
   - Preserves correct Top 1 candidates under the Incumbent Preservation Rule.
