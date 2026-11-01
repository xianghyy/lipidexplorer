# LDGCC monoacyl (Monoacylglyceryl carboxyhydroxymethylcholine) MS2 Review Skill

## Method Identification
- Method ID: `ldgcc_monoacyl_ms2`
- Version: `1.0.0`
- Class Key: `LDGCC`
- Subclass Key: `monoacyl`
- Subclass Name: `Monoacylglyceryl carboxyhydroxymethylcholine`
- Library Binding: Rule #254 (0-indexed XML ordinal 254), adduct: `+H`, 5 products.

## Biochemical & Physical Background
LDGCC (LysoDGCC / 1-monoacylglyceryl-3-O-2'-(carboxyhydroxymethylcholine)) is a lysolipid derivative of DGCC formed through the enzymatic hydrolysis of one fatty acyl chain from diacyl DGCC. Structurally, it consists of a glycerol backbone esterified with a single fatty acid chain (sn-1 or sn-2) and ether-linked at sn-3 to the carboxyhydroxymethylcholine headgroup ($-CH_2-C(OH)(COO^-)-CH_2-N^+(CH_3)_3$).
Like DGCC, it carries a permanent quaternary ammonium positive charge and an ionized carboxylate, but no phosphorus.

## Diagnostic MS2 Fragmentation Axioms
Under positive electrospray ionization collision-induced dissociation (ESI-CID-MS/MS, $[M+H]^+$):
1. **Choline / Headgroup Diagnostic Ions**:
   - `[C5H14NO]+` ($m/z\ 104.1070$): Choline-related fragment ion ($[(CH_3)_3 N^+ CH_2 CH_2 OH]$ or $[(CH_3)_3 N^+ CH_2 CHO + H]^+$). Highly prominent.
   - `[C6H14NO2]+` ($m/z\ 132.1019$): Carboxyhydroxymethylcholine headgroup fragment ion ($[(CH_3)_3 N^+ CH_2 C(OH)=CH_2 + H]^+$).
2. **Deacylated Backbone Diagnostic Ion**:
   - `[C10H22NO6]+` ($m/z\ 252.1447$): Deacylated glyceryl-carboxyhydroxymethylcholine backbone cation resulting from the neutral loss of ketene $[M+H - (R_1COOH - H_2O)]^+$.
   - Loss of free fatty acid $[M+H - R_1COOH]^+$ leaves $m/z\ 234.1342$ ($[C_{10} H_{20} N O_5]^+$).
3. **Single Acyl Chain Verification**:
   - Single fatty acylium cation `[R1-CO]+` or corresponding neutral loss directly identifies the fatty acyl chain $R_1$.

## Competitor Adjudication Logic
- **Lysophosphatidylcholine (LPC) False Positives**:
   - LPC strictly requires the phosphocholine headgroup ion at $m/z\ 184.0733$ ($[C_5 H_{15} N O_4 P]^+$).
   - LDGCC produces $m/z\ 104.1070$ and $m/z\ 132.1019$, and lacks $184.0733$.
   - When $104.1070$ or $132.1019$ is present and $184.0733$ is absent, LPC is demoted and LDGCC promoted.
- **Diacyl DGCC Demotion**:
   - Diacyl DGCC has two acyl chains; monoacyl LDGCC has only one acyl chain.
- **Monoacylglycerol (MG) Demotion**:
   - MG lacks nitrogen and quaternary ammonium headgroup ions.

## Bounded Structure Level Rules
1. `molecular_species`:
   - Single acyl chain ($R_1$) is verified via either fatty acid neutral loss, ketene neutral loss, or acylium cation $[R_1-CO]^+$, and headgroup is confirmed.
2. `sum_composition`:
   - Precursor mass matches LDGCC and headgroup is confirmed, but chain evidence is incomplete.
3. `class`:
   - Headgroup ions confirm LDGCC class.
