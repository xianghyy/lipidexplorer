# DGDG Diacyl Ordinary MS2 Review Method

## Method Summary
- **Method ID**: `dgdg_diacyl_ms2`
- **Class**: `DGDG` (Digalactosyldiacylglycerols, 双半乳糖二酰甘油)
- **Subclass**: `Digalactosyldiacylglycerol` (XML Ordinal 30)
- **Supported Adducts**: `+Na`, `+NH4`, `-H`, `+HCOO`, `+CH3COO`
- **Supported Structure Levels**: `class`, `sum_composition`, `molecular_species`
- **Forbidden Claims**: `sn_position`, `double_bond_position`, `double_bond_geometry`

## Core Fragmentation & Physics
1. **Digalactosyl Diagnosis**:
   - Sodiated dehydrated digalactosylglycerol `[Hex2]OCC=C + Na` at $m/z\ 405.137$ and monogalactosyl `[Hex]OCC=C + Na` at $m/z\ 243.084$.
   - Hexose neutral loss: `M-Hex1+Na` ($[MGDG+Na]^+$) and `M-Hex1+NH4` ($[MGDG+NH_4]^+$).
   - Dihexose and ammonia loss in `+NH4`: `M-Hex2-NH3-H` ($[DG+H]^+$) and `M-Hex2-NH3-H3O` ($[DG+H-H_2O]^+$).
   - Negative mode lyso-DGDG anions: `DGMG{R1}-H` and `DGMG{R2}-H`.
   - Deacylated digalactosylglycerol anion: `NL[R1,R2]-H` at $m/z\ 415.145$.
2. **Chain Evidence**:
   - Direct fatty acyl carboxylates `R1-H`, `R2-H` in ESI-.
   - Fatty acid loss with sodium `M-R1+Na`, `M-R2+Na` in ESI+.
   - Composition balance inference for the second chain when one chain is directly observed and precursor mass matches.
3. **Competitive Adjudication**:
   - Defeats phospholipids lacking diagnostic headgroup (no 184/140/241/etc.).
   - Defeats neutral lipids (DG/TG) or MGDG lacking digalactosyl headgroup.
   - Preserves correct Top 1 candidates under the Incumbent Preservation Rule.
