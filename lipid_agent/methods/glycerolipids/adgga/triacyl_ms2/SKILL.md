# ADGGA triacyl (Acyl diacylglyceryl glucuronide) MS2 Review Skill

## Method Identification
- Method ID: `adgga_triacyl_ms2`
- Version: `1.0.0`
- Class Key: `ADGGA`
- Subclass Key: `triacyl`
- Subclass Name: `Acyl diacylglyceryl glucuronide`
- Library Binding: Rule #256 (0-indexed XML ordinal 255), adducts: `-H`, `+NH4`, 5 products.

## Biochemical & Physical Background
ADGGA (Acyl-diacylglyceryl glucuronide, 1,2-diacyl-3-O-(acyl-$\beta$-D-glucuronosyl)-glycerol) is an acylated glycoglycerolipid found in photosynthetic bacteria, microalgae, and specific extremophilic microorganisms.
Structurally, it consists of a diacylglycerol core glycosidically linked to a D-glucuronic acid sugar ring whose hydroxyl group is further esterified by a third fatty acyl chain ($R_3$), forming a triacylated glycoglycerolipid (formula base: `${R1}OC(CO${R2})COC1OC(C(=O)O)C(O${R3})C(O)C1O`).
Because of the free C-6 carboxylic acid on the glucuronic acid ring, ADGGA carries a net negative charge in physiological solutions and ionizes predominantly as $[M-H]^-$ in negative ESI, while also forming ammonium adducts $[M+NH_4]^+$ in positive ESI.

## Diagnostic MS2 Fragmentation Axioms
1. **Negative Mode ($[M-H]^-$)**:
   - **Fatty Acyl Carboxylate Anions**:
     - `[R1-H]-`, `[R2-H]-`, and `[R3-H]-`: Under collision-induced dissociation (CID), ester bonds at the glycerol backbone and the sugar ring undergo facile cleavage, generating three distinct carboxylate anions $[R_iCOO]^-$ ($R_1^-, R_2^-, R_3^-$).
   - **Neutral Losses of Fatty Acyl Chains**:
     - $[M-H - R_iCOOH]^-$: Prominent loss of each fatty acyl chain from the precursor.
   - **Glucuronide / DGGA-like Core Fragments**:
     - Loss of the sugar-acyl moiety or loss of a fatty acid from the precursor (e.g. $[DGGA-H]^-$ at $m/z\ M_{prec} - FA_3$).
2. **Positive Mode ($[M+NH_4]^+$)**:
   - Loss of ammonia $NL[NH_3]$ ($M_{prec} - 17.0265$ Da) to form $[M+H]^+$.
   - Cleavage of the acylated glucuronic acid headgroup yielding the diacylglycerol fragment $[DG+H]^+$ or $[DG+H-H_2O]^+$.
   - Sequential acylium and monoacylglycerol fragments.

## Competitor Adjudication & Exclusion Logic
- **Triacylglycerol (TG) Exclusion**:
  - Triacylglycerols also have three fatty acyl chains, but completely lack the glucuronic acid core ($C_6H_8O_6$, $176.032$ Da).
  - In negative mode, standard TG does not ionize efficiently as $[M-H]^-$. If a TG competitor is falsely matched, the absence of glucuronide-related neutral losses and the inability to form stable deprotonated pseudomolecular ions rules out TG.
- **Cardiolipin (CL) Exclusion**:
  - Cardiolipin $[M-2H]^{2-}$ requires four acyl chains and two phosphate groups.
  - Observing exactly three fatty carboxylate anions ($R_1^-, R_2^-, R_3^-$) and zero diphosphatidylglycerol fragments excludes cardiolipin.
- **Diacylglyceryl Glucuronide (DGGA) Distinction**:
  - DGGA contains exactly two fatty acyl chains, whereas ADGGA contains three.

## Bounded Structure Level Rules
1. `molecular_species`:
   - All three acyl chains ($R_1, R_2, R_3$) are directly observed via their corresponding carboxylate anions ($[R_i-H]^-$) or neutral loss fragments.
2. `sum_composition`:
   - Triacylated glucuronide core is confirmed and precursor mass aligns with ADGGA, but individual acyl chain identities are unresolved or incomplete.
3. `class`:
   - Characteristic glucuronate/acyl-glucuronate fragments confirm ADGGA class.
4. `unresolved`:
   - Absent diagnostic evidence or contradictory observations.
