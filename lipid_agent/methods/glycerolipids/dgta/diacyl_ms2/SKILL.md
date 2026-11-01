# DGTA diacyl (Diacylglyceryl hydroxymethyltrimethyl-beta-alanine) MS2 Review Skill

## Method Identification
- Method ID: `dgta_diacyl_ms2`
- Version: `1.0.0`
- Class Key: `DGTA`
- Subclass Key: `diacyl`
- Subclass Name: `Diacylglyceryl hydroxymethyltrimethyl-beta-alanine`
- Library Binding: Rule #298 (0-indexed XML ordinal 298), adducts: `+H`, `+Na`, `+Li`, 12 products.

## Biochemical & Physical Background
DGTA (1,2-diacylglyceryl-3-O-2'-(hydroxymethyl)-(N,N,N-trimethyl)-$\beta$-alanine) is an important betaine lipid isomeric with DGTS. While DGTS contains a 4'-(N,N,N-trimethyl)-homoserine headgroup, DGTA contains a 2'-(hydroxymethyl)-(N,N,N-trimethyl)-$\beta$-alanine headgroup. Both lipids are phosphorus-free polar glycerolipids found widely in algae (e.g. brown algae, diatom algae, haptophytes) and aquatic photosynthetic organisms.

## Diagnostic MS2 Fragmentation Axioms
Under positive electrospray ionization collision-induced dissociation (ESI-CID-MS/MS, $[M+H]^+$):
1. **Universal Betaine Diagnostic Ions**:
   - `[C7H14NO2]+` ($m/z\ 144.102$): Quaternary ammonium betaine headgroup cleavage ion.
   - `[C10H22NO5]+` ($m/z\ 236.150$): Glyceryl-betaine core fragment (cleavage of both fatty acyl chains).
2. **DGTA-Specific Diagnostic Fragment Ions**:
   - `[C7H14NO3]+` ($m/z\ 160.097$): Hydroxymethyl-substituted betaine fragment.
   - `[C7H16NO3]+` ($m/z\ 162.112$): Reduced / protonated hydroxymethyl betaine headgroup fragment.
   - `[C10H20NO3]+` ($m/z\ 202.144$) and `[C9H18NO4]+` ($m/z\ 204.123$).
3. **Chain Neutral Losses**:
   - Free fatty acid neutral loss: $[M+H - R_iCOOH]^+$ (monoacyl betaine ion).
   - Ketene neutral loss: $[M+H - R_i'=C=O]^+$ (monoacyl betaine ion minus water).
4. **Lithium Adduct Diagnostic Ion ($[M+Li]^+$)**:
   - `NL[103]_Li`: Loss of 103 Da ($C_4H_9NO_2$) specific for lithium adducts.

## Competitor Adjudication Logic
- **TG Aldehyde / OxTG False Positives**:
  - Precursor $[M+NH_4]^+$ of TG aldehydes ($C_{38}H_{70}O_7 + NH_4^+ = 656.546$) closely mirrors $[M+H]^+$ of DGTA ($C_{38}H_{74}NO_7 + H^+ = 656.547$).
  - When betaine headgroup ($m/z\ 144.102$, $160.097$, $162.112$) or backbone ($m/z\ 236.150$) is observed, and TG aldehyde ester neutral losses are absent, TG aldehyde / OxTG candidates are strongly demoted and DGTA is promoted.
- **Phospholipid Competitors (PC, PE)**:
  - Ruled out by absence of phosphocholine ($m/z\ 184.073$) or PE headgroups.
- **Sphingolipid Competitors (HexCer, SM)**:
  - Ruled out by absence of long-chain sphingoid bases ($m/z\ 264.269$).

## Bounded Structure Level Rules
1. `molecular_species`:
   - Both acyl chains ($R_1$ and $R_2$) are directly observed via their neutral loss monoacyl ions ($[M+H - R_iCOOH]^+$ or $[M+H - R_i'=C=O]^+$).
2. `sum_composition`:
   - Precursor mass and total carbons/double bonds are consistent with DGTA, and class headgroup ($m/z\ 144.102$ or $236.150$) is verified, but individual chain neutral losses are incomplete or ambiguous.
3. `class`:
   - Headgroup or backbone diagnostic ions are observed confirming the betaine lipid class, but total carbon/DB composition is not resolved.
4. `unresolved`:
   - No candidates or contradictory evidence.
