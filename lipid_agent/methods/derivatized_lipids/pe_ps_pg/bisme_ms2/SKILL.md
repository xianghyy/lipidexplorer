# Method: bisme_pe_ps_pg_ms2

## Scientific Objective
Review ordinary-MS2 candidates for BisMePE (Bis-methyl Diacylglycerophosphoethanolamines), BisMePS (Bis-methyl Diacylglycerophosphoserines), and BisMePG (Bis-methyl Diacylglycerophosphoglycerols) derivatized lipids against saved identity-verified physical evidence. Resolve class support, sum composition, and molecular species levels without guessing sn-position or double-bond stereochemistry.

## Scope & Applicability
- **Classes**:
  - `BisMePE`: diacyl (2 chains), adduct `+H` (Ordinal 218)
  - `BisMePS`: diacyl (2 chains), adduct `+NH4` (Ordinal 219)
  - `BisMePG`: diacyl (2 chains), adduct `+(CH3)2NH2` (Ordinal 220)
- **Library Binding**: XML ordinals 218, 219, 220 in `libraryadd.xml`.

## Diagnostic Fragments
- **BisMePE (`+H`)**:
  - Headgroup diagnostic: $(OCH_3)_2(P=O)O\text{-CH}_2\text{CH}_2\text{NH}_3^+$ ($m/z\ 170.058$) and neutral loss of headgroup $[M+H-\text{C}_4\text{H}_{12}\text{O}_4\text{NP}]^+$
  - Chains: $R_1\text{-OH}$, $R_2\text{-OH}$, $[R_x\text{-CH=CH-CH}_2\text{-OH}]+H$
- **BisMePS (`+NH4`)**:
  - Headgroup diagnostic: neutral loss of methyl serine phosphate derivative $[M+\text{NH}_4]-\text{NH}_3-\text{C}_5\text{H}_{12}\text{O}_6\text{NP}$
  - Chains: $[R_x\text{-CH=CH-CH}_2\text{-OH}]+H$, $R_x\text{-CO}$
- **BisMePG (`+(CH3)2NH2`)**:
  - Headgroup diagnostic: neutral loss of dimethylamine + methyl glycerol phosphate derivative $[M+(\text{CH}_3)_2\text{NH}_2]-\text{C}_2\text{H}_7\text{N}-\text{C}_5\text{H}_{13}\text{O}_6\text{P}$
  - Chains: $[R_x\text{-C}_3\text{H}_4\text{OH}]+H$, $R_x\text{-CO}$

## Physical Axioms
1. **Diacyl Constraint**: All three classes require 2 fatty acyl chains.
2. **Derivatization Specificity**: Underivatized phospholipids (PE, PS, PG, PC, etc.) cannot claim BisMe status without characteristic methylated headgroup or neutral losses.
3. **Stereochemical Ambiguity**: Stereochemical sn-position and double-bond stereochemistry are unconfirmed by ordinary MS2.
