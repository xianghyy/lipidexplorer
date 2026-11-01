# Method: lyso_phospholipid_ms2

## Scientific Objective
Review ordinary-MS2 candidates for lysophospholipids (LPC, LPE, LPS, LPG, LPA, LPI) against saved identity-verified evidence. Model exact 1-chain physics (exactly 1 acyl chain R1, without requiring sn-2 chain support) and diagnostic headgroup fragmentation in ESI+ and ESI- modes. Resolve class support, sum composition, and molecular species levels without exceeding candidate boundaries or asserting sn-position, double-bond position, or double-bond geometry.

## Scope & Applicability
- **Classes**: LPC, LPE, LPS, LPG, LPA, LPI
- **Subclass**: monoacyl (monoalkyl, monoalkenyl also handled)
- **Charge / Polarity**: Negative mode (`-H`, `-CH3`, `+HCOO`, `+CH3COO`), Positive mode (`+H`, `+Na`, `+NH4`)
- **Library Binding**: XML ordinals 92-95 (LPC), 102-105 (LPE), 110-113 (LPS), 118-121 (LPG), 126-129 (LPA), 134-137 (LPI) in `libraryadd.xml`.

## Diagnostic Fragments by Class
1. **LPC**:
   - ESI+: $m/z\ 184.0739$ (`(P-Cho)+H`), choline-related ions ($m/z\ 104.11$, $m/z\ 86.10$), neutral loss of phosphocholine.
   - ESI-: Demethylated precursor $[M-CH_3]^-$, demethylated phosphocholine fragment $m/z\ 168.0426$ (`(P-CHO)-CH3-H`), carboxylate anion $[R_1COO]^-$ (`R1-H`).
2. **LPE**:
   - ESI+: Neutral loss of phosphoethanolamine headgroup ($141.019\ \text{Da}$, `NL[PE]`), ethanolamine ion ($m/z\ 62.06$).
   - ESI-: Carboxylate anion $[R_1COO]^-$ (`R1-H`), phosphoethanolamine anion $m/z\ 140.011$ (`PH(ETHANOLAMINE)-H`), $m/z\ 78.959$ (`PO3`), cyclic glycerophosphate $m/z\ 152.995$.
3. **LPA**:
   - ESI+: Neutral loss of $H_3PO_4$ ($97.977\ \text{Da}$, `NL[PA]`).
   - ESI-: Carboxylate anion $[R_1COO]^-$ (`R1-H`), cyclic glycerophosphate $m/z\ 152.995$ (`GP-H3O` / `GP-H`), $m/z\ 78.959$ (`PO3`), $[M-H]^-$.
4. **LPS**:
   - ESI+: Neutral loss of serine ($87.032\ \text{Da}$) and phosphoserine ($185.009\ \text{Da}$).
   - ESI-: Carboxylate anion $[R_1COO]^-$ (`R1-H`), neutral loss of serine ($87.032\ \text{Da}$, `M-SERINE+H2O-H` yielding $[LPA(R_1)-H]^-$), $m/z\ 152.995$ (`GP-H3O`), $m/z\ 78.959$ (`PO3`), $[M-H]^-$.
5. **LPG**:
   - ESI+: Neutral loss of phosphoglycerol ($172.014\ \text{Da}$, `NL[PG]`), neutral loss of glycerol ($74.037\ \text{Da}$).
   - ESI-: Carboxylate anion $[R_1COO]^-$ (`R1-H`), neutral loss of glycerol ($74.037\ \text{Da}$, `LPA(R1)-H` yielding $[LPA(R_1)-H]^-$), $m/z\ 152.995$ (`GP-H3O`), $m/z\ 78.959$ (`PO3`), $[M-H]^-$.
6. **LPI**:
   - ESI+: Neutral loss of inositol headgroup ($260.030\ \text{Da}$, `NL[PI]`).
   - ESI-: Carboxylate anion $[R_1COO]^-$ (`R1-H`), inositol 1,2-cyclic phosphate $m/z\ 241.011$ (`PH(INOSITOL)-H2O-H`), inositol phosphate dehydration product $m/z\ 223.001$, $m/z\ 152.995$ (`GP-H3O`), $m/z\ 78.959$ (`PO3`), $[M-H]^-$.

## Single-Chain Decision Architecture
- A candidate is resolved at `molecular_species` level when its single acyl chain $R_1$ has direct physical evidence (e.g. $[R_1COO]^-$ in ESI- or acyl-specific fragment in ESI+).
- There is NO requirement for an sn-2 chain; lysophospholipids are intrinsically single-radyl phospholipids.
