---
name: biotinyl_pe_ms2
description: Structural review, cross-class competitor discrimination, and fragment validation for Biotinylated Phosphatidylethanolamines (BiotinylPE, Ordinal 223).
---

# Biotinylated Phosphatidylethanolamine (BiotinylPE) MS2 Review Method

## Method Summary
- **Method ID**: `biotinyl_pe_ms2`
- **Class Covered**: `BiotinylPE` (Ordinal 223)
- **Subclass**: `diacyl`
- **Adducts**: `+H`, `+Na`, `-H`
- **Modes**: Positive (`+H`, `+Na`), Negative (`-H`)

## Physical Derivatization & Fragmentation
Biotinylation introduces a covalent biotin label onto the primary amine of PE via an amide bond:
$$\Delta m = +226.077\ \text{Da}\quad (\text{Biotin radical: } \text{C}_{10}\text{H}_{15}\text{N}_2\text{O}_2\text{S})$$

### Diagnostic Ions by Adduct Mode
1. **Positive mode `+H`**:
   - `Biotin-OH` ($m/z\ 227.085$, $\text{C}_{10}\text{H}_{15}\text{N}_2\text{O}_2\text{S}^+$)
   - `C10H15N2O2S-HNCH2CH2` ($m/z\ 270.127$, Biotinyl-vinylamine)
   - `C10H15N2O2S-HNCH2CH2OH3PO3` ($m/z\ 368.104$, Phospho-biotinyl-ethanolamine headgroup)
   - `NL[C10H15N2O2S-HNCH=CH2]` (Neutral loss of biotinyl-vinylamine, generating PA-like ion)
   - Chains: `FA1-OH`, `FA2-OH`, `NL[R1OH]-OH`, `NL[R2OH]-OH`
2. **Positive mode `+Na`**:
   - `C10H15N2O2S-HNCH2CH2+Na` ($m/z\ 292.109$)
   - `C10H15N2O2S-HNCH2CH2OH3PO3+Na` ($m/z\ 390.086$)
   - `C12H20N3O2S-PO3Na` ($m/z\ 388.071$)
   - `H3PO4+Na+` ($m/z\ 120.967$)
   - Chains: `NL[R2,C10H15N2O2S-HNCH=CH2]`, `NL[R1OH,C10H15N2O2S-HNCH=CH2]`
3. **Negative mode `-H`**:
   - `C12H20N3O2S-(OH)PO3` ($m/z\ 366.089$, $[M - \text{DAG}]^-$)
   - `C12H20N3O2S-(OH)PO3-H2O` ($m/z\ 348.079$)
   - `C15H23O6N3PS` ($m/z\ 404.105$)
   - `PO3` ($m/z\ 78.959$), `H2PO4` ($m/z\ 96.969$), `C3H6O5P1` ($m/z\ 153.000$)
   - Chains: Carboxylate anions `FA1-H`, `FA2-H`, and lyso anions `LPA[R1]-H`, `LPA[R2]-H`

## Acceptance Criteria
- **Class Level**: Must observe at least 1 diagnostic biotin headgroup fragment.
- **Molecular Species Level**: Must observe both fatty acyl chains directly or 1 chain directly + verified mass-balance inference.
- **sn-Position / Double Bond**: Forbidden without specialized stereochemical fragmentation techniques.
