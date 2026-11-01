# DGCC diacyl (Diacylglyceryl carboxyhydroxymethylcholine) MS2 Review Skill

## Method Identification
- Method ID: `dgcc_diacyl_ms2`
- Version: `1.0.0`
- Class Key: `DGCC`
- Subclass Key: `diacyl`
- Subclass Name: `Diacylglyceryl carboxyhydroxymethylcholine`
- Library Binding: Rule #253 (0-indexed XML ordinal 253), adduct: `+H`, 7 products.

## Biochemical & Physical Background
DGCC (1,2-diacylglyceryl-3-O-2'-(carboxyhydroxymethylcholine)) is a phosphorus-free zwitterionic betaine lipid found characteristically in chromophyte algae (e.g. Chrysophyceae, Haptophyceae, Pavlova, Isochrysis). Structurally, it consists of a glycerol backbone esterified with two fatty acid chains (sn-1 and sn-2) and ether-linked at sn-3 to a carboxyhydroxymethylcholine headgroup ($-CH_2-C(OH)(COO^-)-CH_2-N^+(CH_3)_3$).
Like other betaine lipids, it contains no phosphorus, carrying a permanent quaternary ammonium cation and an ionized carboxylate group.

## Diagnostic MS2 Fragmentation Axioms
Under positive electrospray ionization collision-induced dissociation (ESI-CID-MS/MS, $[M+H]^+$):
1. **Choline / Headgroup Diagnostic Ions**:
   - `[C5H14NO]+` ($m/z\ 104.1070$): Choline-related fragment ion ($[(CH_3)_3 N^+ CH_2 CH_2 OH]$ or $[(CH_3)_3 N^+ CH_2 CHO + H]^+$). Highly prominent.
   - `[C6H14NO2]+` ($m/z\ 132.1019$): Carboxyhydroxymethylcholine headgroup fragment ion ($[(CH_3)_3 N^+ CH_2 C(OH)=CH_2 + H]^+$ or $[(CH_3)_3 N^+ CH_2 CH(OH)COOH - H_2O + H]^+$).
2. **Chain-Specific Neutral Losses**:
   - `NL[R1]`: $[M+H - R_1COOH]^+$ (monoacyl DGCC remnant ion).
   - `NL[R2]`: $[M+H - R_2COOH]^+$ (monoacyl DGCC remnant ion).
   - Ketene losses: $[M+H - (R_iCOOH - H_2O)]^+$.
3. **Fatty Acylium Cations**:
   - `[R1-CO]+` and `[R2-CO]+`: Direct fatty acyl cation fragments.

## Competitor Adjudication Logic
- **Phosphatidylcholine (PC) False Positives**:
   - PC shares the quaternary ammonium moiety and high abundance in algal extracts, but strictly requires the phosphocholine headgroup ion at $m/z\ 184.0733$ ($[C_5 H_{15} N O_4 P]^+$).
   - DGCC lacks phosphorus and has no $184.0733$ peak; instead, DGCC produces $m/z\ 104.1070$ and $m/z\ 132.1019$.
   - When $m/z\ 104.1070$ or $132.1019$ is present and $184.0733$ is absent, PC is strongly demoted and DGCC is accepted.
- **DGTS / DGTA Competitors**:
   - DGTS produces $m/z\ 144.1019$ (TMHS) and $m/z\ 236.1492$ (glyceryl-TMHS).
   - DGCC does NOT produce $144.1019$; it produces $104.1070$ and $132.1019$.
- **TG / OxTG False Positives**:
   - TG lacks the quaternary ammonium headgroup ions ($104.1070, 132.1019$).

## Bounded Structure Level Rules
1. `molecular_species`:
   - Both acyl chains ($R_1$ and $R_2$) are verified via either fatty acid neutral loss $[M+H - R_iCOOH]^+$, ketene neutral loss, or acylium cations $[R_i-CO]^+$, and headgroup is confirmed.
2. `sum_composition`:
   - Precursor mass and total carbon/DB composition match DGCC, and headgroup ($104.1070$ or $132.1019$) is confirmed, but individual chain losses are incomplete.
3. `class`:
   - Headgroup ions confirm DGCC class, but chain composition is unresolved.
