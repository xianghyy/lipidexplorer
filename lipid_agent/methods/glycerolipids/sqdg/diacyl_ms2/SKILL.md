# SQDG Diacyl Ordinary MS2 Review Method

## Method Summary
- **Method ID**: `sqdg_diacyl_ms2`
- **Class**: `SQDG` (Sulfoquinovosyldiacylglycerols, 磺基异喹啉糖二酰甘油)
- **Subclass**: `Sulfoquinovosyldiacylglycerol` (XML Ordinal 31)
- **Supported Adducts**: `+NH4`, `-H`, `+HCOO`
- **Supported Structure Levels**: `class`, `sum_composition`, `molecular_species`
- **Forbidden Claims**: `sn_position`, `double_bond_position`, `double_bond_geometry`

## Core Fragmentation & Physics
1. **Sulfoquinovosyl Diagnosis**:
   - Sulfoquinovose diagnostic headgroup anion `C6H9O7S` and `M-FA1-FA2-GB+2H2O-H` at $m/z\ 225.0068$.
   - Deacylated sulfoquinovosylglycerol anion `NL[R1,R2]-H` at $m/z\ 299.043$ ($C_9H_{15}O_9S^-$) and dehydrated variants.
   - Triose sulfate related fragment `C3H5O6S` at $m/z\ 168.981$ and `SO3`/`HSO3` ($m/z\ 79.957$ / $80.965$).
   - In ESI+ `+NH4`: Neutral loss of sulfoquinovose and ammonia yielding $[DG+H]^+$ (`M-SQ-NH3-H`) and $[DG+H-H_2O]^+$ (`M-SQ-NH3-H3O`).
2. **Chain Evidence**:
   - Direct fatty acyl carboxylates `R1-H`, `R2-H` in ESI-.
   - Lyso-SQDG monoacyl anions `SQMG{R1}-H`, `SQMG{R2}-H` in ESI-.
   - Acylium glycerol derivatives `R1OCCC=O`, `R2OCCC=O` in ESI+.
   - Composition balance inference for the second chain when one chain is directly observed and precursor mass matches.
3. **Competitive Adjudication**:
   - Defeats phospholipids lacking diagnostic headgroup (no 184/140/241/etc.).
   - Defeats neutral lipids (DG/TG) and non-sulfur galactolipids (MGDG/DGDG).
   - Preserves correct Top 1 candidates under the Incumbent Preservation Rule.
