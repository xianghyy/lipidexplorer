# Method: pa_diacyl_ms2

## Scientific Objective
Review ordinary-MS2 candidates for diacyl-PA (phosphatidic acid) lipids against saved identity-verified evidence. Resolve class support, sum composition, and molecular species levels without exceeding candidate boundaries or guessing sn-position or double-bond stereochemistry.

## Scope & Applicability
- **Class**: Phosphatidic Acid (PA)
- **Subclass**: diacyl
- **Charge / Polarity**: Negative mode (`-H`), Positive mode (`+H`, `+Na`, `+NH4`)
- **Library Binding**: XML ordinal 121 in `libraryadd.xml`

## Diagnostic Fragments
- **Negative Mode (`-H`)**:
  - Headgroup: $m/z\ 78.959$ (`PO3`), $m/z\ 96.969$ (`H2PO4`), $m/z\ 152.995$ (`M-FA1-FA2+H2O-H`, dehydrated glycerolphosphate)
  - Chains: $[R_1COO]^-$ (`R1-H`), $[R_2COO]^-$ (`R2-H`), $[LPA(R_1)-H_2O-H]^-$, $[LPA(R_2)-H_2O-H]^-$
- **Positive Mode (`+Na`, `+NH4`, `+H`)**:
  - $[M+Na]^+$: `(PA)+Na`, `NL[NAH2PO4]` (loss of $120\ \text{Da}$)
  - $[M+NH_4]^+$: `NL[NH4+H2PO4]` (loss of $115\ \text{Da}$), `NL[R+H2PO4+NH4]`, `GP+H-H2O`
  - $[M+H]^+$: `M-H3PO4` (loss of $98\ \text{Da}$)

## Discrimination Principles
1. **vs PG**:
   - PG contains an additional external glycerol ($+74.037\ \text{Da}$); in negative mode, PG fragments by loss of dehydrated glycerol ($[M-H-74]^-$) and forms $m/z\ 171.006$ (`GP-H`).
   - PA lacks the external glycerol; when precursor matches PA formula and lacks PG-specific glycerol loss, PA is preferred over PG competitors.
2. **vs OxPA**:
   - Oxidized PA contains oxygenated modifications. Unoxidized PA candidates require clean fatty acid chain evidence without oxygenation shifts.
3. **vs Nitrogenous Phospholipids (PC, PE, PS, PI)**:
   - PA lacks nitrogen and inositol/serine headgroups.
4. **Adduct Ambiguity**:
   - Shared neutral losses ($98\ \text{Da}$) do NOT favor $+H$ over $+Na$ or $+NH_4$. Diagnostic adduct evidence is strictly required for preference.
