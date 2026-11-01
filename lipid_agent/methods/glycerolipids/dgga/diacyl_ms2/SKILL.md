# DGGA diacyl (Diacylglyceryl glucuronide) MS2 Review Skill

## Method Identification
- Method ID: `dgga_diacyl_ms2`
- Version: `1.0.0`
- Class Key: `DGGA`
- Subclass Key: `diacyl`
- Subclass Name: `Diacylglyceryl glucuronide`
- Library Binding: Rule #255 (0-indexed XML ordinal 254), adducts: `-H`, `+NH4`, 5 products.

## Biochemical & Physical Background
DGGA (1,2-diacylglyceryl-3-O-$\beta$-D-glucuronide) is an acidic glycoglycerolipid found in photosynthetic and non-photosynthetic bacteria (e.g. *Rhodobacter sphaeroides*), microalgae, fungi, and specific plant/marine tissues.
Structurally, it consists of a glycerol backbone esterified at sn-1 and sn-2 with two fatty acyl chains, and glycosidically linked at sn-3 to a D-glucuronic acid moiety (formula base: `${R1}OC(CO${R2})COC1OC(C(=O)O)C(O)C(O)C1O`).
Unlike neutral galactolipids (MGDG, DGDG), the presence of the C-6 carboxyl group gives DGGA an intrinsic negative charge in physiological solutions, making it ionize readily in negative electrospray mode ($[M-H]^-$), while also readily forming ammonium adducts ($[M+NH_4]^+$) in positive mode with ammonium salts.

## Diagnostic MS2 Fragmentation Axioms
1. **Negative Mode ($[M-H]^-$)**:
   - **Glucuronate Headgroup Diagnostic Ions**:
     - `[C6H9O7]-` ($m/z\ 193.035$): D-glucuronate carboxylate headgroup anion cleavage.
     - `[C6H7O6]-` ($m/z\ 175.025$): Glucuronate headgroup dehydration product ($193.035 - 18.011$).
   - **Fatty Acyl Carboxylate Anions**:
     - `[R1-H]-` ($[R_1COO]^-$) and `[R2-H]-` ($[R_2COO]^-$): Facile release of free fatty acyl carboxylate anions directly revealing the carbon chain length and double bond count of each acyl substituent.
   - **Glycosidic Neutral Losses**:
     - Neutral loss of anhydro-glucuronic acid: $[M-H - 176.032]^-$ ($[M-H - C_6H_8O_6]^-$).
     - Neutral loss of glucuronic acid: $[M-H - 194.043]^-$ ($[DG-H]^-$).
2. **Positive Mode ($[M+NH_4]^+$)**:
   - Facile glycosidic cleavage yielding the diacylglycerol fragment $[DG+H]^+$ or $[DG+H-H_2O]^+$.
   - Sequential neutral loss of individual fatty acyl chains to form monoacylglycerol cations $[R_i-MG - H_2O + H]^+$ and acylium ions $[R_i-OH+H]^+$.
   - Ammonia neutral loss $NL[NH_3]$ ($M_{prec} - 17.0265$ Da).

## Competitor Adjudication & Exclusion Logic
- **Phospholipid Exclusion (PC, PE, PS, PG, CL)**:
  - In positive mode, PC competitors require the intense $m/z\ 184.073$ phosphocholine headgroup ion. In its absence, PC candidates are strictly excluded.
  - In negative mode, cardiolipin (CL) $[M-2H]^{2-}$ claims a doubly charged ion with identical nominal $m/z$. However:
    1. CL requires four fatty acyl chains and phosphate/glycerol bridge fragments.
    2. Spectra exhibiting exactly two fatty carboxylate anions ($R_1^-, R_2^-$) and glucuronate headgroup fragments ($193.035 / 175.025$) definitively disprove cardiolipin.
  - PG requires $m/z\ 152.995$ (phosphoglycerol headgroup) or neutral loss of 172. Absence of phosphorus confirms DGGA.
- **Triacylglycerol (TG) Exclusion**:
  - TG competitors claim three fatty acyl chains, which contradicts the two-chain mass balance of DGGA.

## Bounded Structure Level Rules
1. `molecular_species`:
   - Both acyl chains ($R_1$ and $R_2$) are directly observed via their respective carboxylate anions ($[R_i-H]^-$) or monoacyl/acylium ions.
2. `sum_composition`:
   - Glucuronic acid headgroup is confirmed and precursor mass aligns with DGGA, but individual acyl chain identities are unresolved.
3. `class`:
   - Glucuronate diagnostic ions ($m/z\ 193.035 / 175.025$) or $[DG+H]^+$ glycosidic cleavage confirms DGGA class.
4. `unresolved`:
   - Conflicting hypotheses or absent diagnostic evidence.
