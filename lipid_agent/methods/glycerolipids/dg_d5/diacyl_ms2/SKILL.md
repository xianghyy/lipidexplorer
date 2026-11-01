# DG[D5] diacyl (D5-labeled Diacylglycerol) MS2 Review Skill

## Method Identification
- Method ID: `dg_d5_diacyl_ms2`
- Version: `1.0.0`
- Class Key: `DG[D5]`
- Subclass Key: `D5labeledDG`
- Subclass Name: `D5labeledDG`
- Library Binding: Rule #35 (0-indexed XML ordinal 34), adducts: `+H`, `+Na`, `+NH4`, 52 products.

## Biochemical & Physical Background
DG[D5] (1,2-diacyl-sn-glycerol-d5, formula base: `${R1}OC(D)(D)C(D)(C(D)(D)O)O${R2}`) is a stable-isotope deuterated internal standard widely utilized in quantitative lipidomics (e.g. SPLASH Lipidomix and customized standard mixtures).
The glycerol backbone is fully deuterated with five deuterium atoms at the sn-1, sn-2, and sn-3 carbon positions ($-CD_2-CD(O-R_2)-CD_2-O-$), introducing a fixed monoisotopic mass shift of $+5.031385$ Da relative to unlabeled endogenous diacylglycerols.

## Diagnostic MS2 Fragmentation Axioms
Under positive electrospray ionization (ESI+):
1. **Ammonium Adducts ($[M+NH_4]^+$)**:
   - Facile neutral loss of ammonia: $NL[NH_3]$ ($M_{prec} - 17.02654$ Da) generating the $[M+H]^+$ intact ion.
   - Sequential neutral loss of fatty acyl chains: $[M+H - R_iCOOH]^+$ (monoacyl d5-glycerol cation) and $[M+H - R_i'=C=O]^+$ (ketene loss).
   - Acylium ions: $[R_i-OH]^+$ or $[R_i-OH+NH_4]^+$.
   - Hydrocarbon fragments: $C_5H_7, C_5H_9, C_6H_7, \dots, C_{18}H_{27}$.
2. **Sodium Adducts ($[M+Na]^+$)**:
   - Sodium coordination creates a strongly bound complex with low fragmentation efficiency under typical collision energies.
   - The intact precursor $[M+Na]^+$ remains dominant with small mass error (< 5.0 ppm).
   - Trace neutral losses: $[M+Na - R_iCOOH]^+$ or $[M+Na - R_iOH]^+$.
   - Critically, sodium adducts do NOT exhibit $NL[NH_3]$.

## Competitor Adjudication & Deconvolution Logic
- **False Triacylglycerol (TG) Competitor Demotion**:
  - In automated search engines (e.g., LipidSearch), low-mass hydrocarbon ions ($C_5-C_{13}$) frequently cause false matches to triacylglycerols claiming ammonium adducts (e.g. `TG alkyl-acyl` or `TG alkenyl-acyl` $[M+NH_4]^+$) with high precursor mass errors (~8.4 ppm).
  - Physical contradiction:
    1. The experimental spectra lack the required $NL[NH_3]$ ($M_{prec} - 17.0265$), immediately falsifying the ammonium adduct hypothesis.
    2. The spurious TG candidates assert 3 chains with odd total carbon counts (e.g. `TG(35:6)`, `TG(36:7)`), chemically incompatible with authentic analytical internal standards.
    3. The true `DG[D5]` candidate has a precursor mass error ~2.5x smaller (< 5.0 ppm).
  - When precursor matches `DG[D5]` (< 10 ppm) and `DG[D5]` is in the candidate pool:
    If a competitor claims `+NH4` without $NL[NH_3]$ and asserts 3 chains while `DG[D5]` is an analytical internal standard, the competitor is strongly demoted and `DG[D5]` is promoted to Top 1.
- **Unlabeled Diacylglycerol (DG) Competitor Demotion**:
  - Unlabeled DG competitors claiming $[M+NH_4]^+$ to match a $[M+Na]^+$ peak of `DG[D5]` lack the $+5.031$ Da deuteration shift and fail $NL[NH_3]$ verification.

## Bounded Structure Level Rules
1. `molecular_species`:
   - Both acyl chains ($R_1$ and $R_2$) are assigned from specific neutral losses or candidate chain bindings.
2. `sum_composition`:
   - Precursor mass is consistent with `DG[D5]` total carbons and double bonds, but individual acyl chain positions or identities are not separately resolved.
3. `class`:
   - Precursor mass and deuterated isotopic pattern confirm the class `DG[D5]`.
4. `unresolved`:
   - Insufficient evidence or conflicting hypotheses.
