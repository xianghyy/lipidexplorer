# DGTS diacyl (Diacylglyceryl trimethylhomoserine) MS2 Review Skill

## Method Identification
- Method ID: `dgts_diacyl_ms2`
- Version: `1.0.0`
- Class Key: `DGTS`
- Subclass Key: `diacyl`
- Subclass Name: `Diacylglyceryl trimethylhomoserine`
- Library Binding: Rule #250 (0-indexed XML ordinal 250), adducts: `+H`, `+Na`, 10 products.

## Biochemical & Physical Background
DGTS (1,2-diacylglyceryl-3-O-4'-(N,N,N-trimethyl)-homoserine) is a zwitterionic betaine lipid widespread in non-vascular plants, microalgae, fungi, and some bacteria. Structurally, it consists of a glycerol backbone esterified with two fatty acid chains (sn-1 and sn-2) and ether-linked at sn-3 to a 4'-(N,N,N-trimethyl)-homoserine betaine headgroup.
It contains no phosphorus (phosphorus-free polar lipid) but carries a permanent positive quaternary ammonium charge counterbalanced by an ionized carboxylate group.

## Diagnostic MS2 Fragmentation Axioms
Under positive electrospray ionization collision-induced dissociation (ESI-CID-MS/MS, $[M+H]^+$):
1. **Betaine Headgroup Diagnostic Ion**:
   - `[C7H14NO2]+` ($m/z\ 144.102$): Homoserine betaine headgroup cleavage ion. Highly specific for trimethylhomoserine betaine lipids.
2. **Backbone + Headgroup Diagnostic Ion**:
   - `[C10H22NO5]+` ($m/z\ 236.150$): Glyceryl betaine ion formed by the simultaneous or sequential loss of both fatty acyl chains as ketenes / free fatty acids.
3. **Chain-Specific Neutral Losses**:
   - Neutral loss of fatty acids: $[M+H - R_iCOOH]^+$ (monoacyl betaine ion).
   - Ketene loss: $[M+H - R_i'=C=O]^+$ (monoacyl betaine ion minus water).
   These two peaks unambiguously identify the acyl chain lengths and unsaturations ($R_1$, $R_2$).
4. **Minor Diagnostic Ions**:
   - `[C10H20NO3]+` ($m/z\ 202.144$)
   - `[C9H18NO4]+` ($m/z\ 204.123$)
   - `[C8H17NO3]+` ($m/z\ 176.128$)
   - `[C6H12NO2]+` ($m/z\ 130.086$)

## Competitor Adjudication Logic
- **TG Aldehyde / OxTG False Positives**:
  - In low-resolution or automated database search, $[M+NH_4]^+$ of TG aldehydes ($C_{38}H_{70}O_7 + NH_4^+ = 656.546$) can overlap within < 2 ppm with $[M+H]^+$ of DGTS ($C_{38}H_{74}NO_7 + H^+ = 656.547$).
  - However, TG aldehydes lack the characteristic quaternary ammonium betaine headgroup ion ($m/z\ 144.102$) and backbone ion ($m/z\ 236.150$).
  - Furthermore, TG aldehydes exhibit characteristic triester neutral losses ($[M+NH_4 - R_iOH - R_jCOOH]^+$), which are physically impossible in DGTS.
  - When $m/z\ 144.102$ or $236.150$ is observed and TG aldehyde ester losses are missing, TG aldehyde / OxTG candidates are strongly demoted and DGTS is promoted.
- **Phospholipid Competitors (PC, PE)**:
  - Phospholipids require their phosphorus-containing headgroups ($m/z\ 184.073$ for PC; NL 141 for PE). Absence of phosphorus headgroups rules out PC/PE.
- **Sphingolipid Competitors (HexCer, SM)**:
  - Require sphingoid long-chain bases (e.g. $d18:1$ $m/z\ 264.269$). Lacking LCB rules out HexCer.

## Bounded Structure Level Rules
1. `molecular_species`:
   - Both acyl chains ($R_1$ and $R_2$) are directly observed via their corresponding neutral loss monoacyl ions ($[M+H - R_iCOOH]^+$ or $[M+H - R_i'=C=O]^+$).
2. `sum_composition`:
   - Precursor mass and total carbons/double bonds are consistent with DGTS, and class headgroup ($m/z\ 144.102$ or $236.150$) is verified, but individual chain neutral losses are incomplete or ambiguous.
3. `class`:
   - Headgroup or backbone diagnostic ions are observed confirming the betaine lipid class, but total carbon/DB composition is not resolved.
4. `unresolved`:
   - No candidates or contradictory evidence.
