# MGMG (Monogalactosylmonoacylglycerol) Monoacyl MS2 Method Skill

## Overview
This skill provides deterministic adjudication and structural review for Monogalactosylmonoacylglycerol (`MGMG`) ordinary MS2 spectra under XML rule ordinal 27.

## Chemical Structure and Fragmentation Physics
MGMG is a plant/microbial glycosylglycerol consisting of a single fatty acyl chain (`R1`) esterified to a glycerol backbone that is linked to a $\beta$-D-galactosyl headgroup:
$$\text{Structure: } R_1\text{-O-CH}_2\text{-CH(OH)-CH}_2\text{-O-Gal}$$

### Adducts & Fragmentation Signatures
1. **Negative Mode (`-H`, `+HCOO`)**:
   - `R1-H`: Direct fatty acyl carboxylate anion $[R_1 - H]^-$.
   - `R1-H - CO2`: Decarboxylation fragment $[R_1 - H - CO_2]^-$.
   - `R1-H2O`: Dehydrated fatty acyl fragment $[R_1 - H_2O]^-$.
   - `M-R1-H`: Deacylated monogalactosylglycerol backbone $[M - R_1 - H]^-$ ($m/z\ 251.077$).
   - `M-R1+H2O-H`: Hydrated deacylated monogalactosylglycerol backbone $[M - R_1 + H_2O - H]^-$ ($m/z\ 269.088$).

2. **Positive Mode (`+NH4`, `+Na`)**:
   - `C9H17O8`: Galactosylglycerol cation $[Gal-Gro+H]^+$ ($m/z\ 253.092$).
   - `C6H11O5`: Galactosyl oxonium ion $[Hex+H-H_2O]^+$ ($m/z\ 163.060$).
   - `M-Hex-NH3-H`: Neutral loss of galactose residue ($162\ \text{Da}$) and ammonia $[M + NH_4 - Hex - NH_3]^+$.
   - Acylium ion $[R_1 - OH + H]^+$ (e.g. $[C_{18}H_{31}O]^+$ at $m/z\ 263.237$ for 18:2).

## Anti-Hallucination Constraints
1. **Forbidden Structural Claims**:
   - `sn_position` is unconfirmed under collision-induced dissociation.
   - `double_bond_position` and `double_bond_geometry` are strictly unconfirmed.
2. **Competitor Adjudication**:
   - Non-MGMG competitors (such as artifactual PE or PC candidates matching generic hydrocarbons) are defeated when MGMG has precursor mass consistency and diagnostic acylium or galactose fragments.
   - Competitors possessing verified diagnostic phospholipid headgroups (e.g. phosphocholine $m/z\ 184$) are never overturned.
