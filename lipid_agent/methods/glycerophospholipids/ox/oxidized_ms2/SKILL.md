# Method: ox_phospholipid_ms2

## Scientific Objective
Review ordinary-MS2 candidates for oxidized glycerophospholipids (OxPC, OxPE, OxPS, OxPG, OxPI, OxPA, EtherOxPC, EtherOxPE) against saved identity-verified evidence. Model exact oxidation fragmentation physics:
1. $sn-2$ polyunsaturated fatty acyl chain oxidation products (hydroperoxides, hydroxides, ketones, truncated aldehydes/carboxylates such as POVPC, PGPC, PECPC).
2. Diagnostic neutral loss of headgroups and water/peroxide ($NL[H_2O]$, $NL[PE]$, $NL[Serine]$).
3. Highly specific oxidized fatty acid diagnostic fragments (e.g. 5/12/15-HETE, 9/13-HODE).
4. Strictly enforce the **Ether Oxidation Axiom**: For `EtherOxPC` and `EtherOxPE`, sn-1 is an alkyl ether linkage and **MUST NOT** cleave to generate free carboxylate anions $[R_1COO]^-$.

## Scope & Applicability
- **Classes**: OxPC, OxPE, OxPS, OxPG, OxPI, OxPA, EtherOxPC, EtherOxPE
- **Subclasses**: `oxidized`, `alkyl-oxidized`
- **Polarity / Adducts**:
  - Positive mode: `+H`, `+NH4`
  - Negative mode: `-H`, `-CH3`, `+HCOO`, `+CH3COO`
- **Library Binding**: XML ordinals 291-296 (`OxPC`, `OxPE`, `OxPS`, `OxPI`, `OxPG`, `OxPA`) and 308-309 (`EtherOxPC`, `EtherOxPE`) in `libraryadd.xml`.

## Diagnostic Fragments by Class
1. **OxPC**:
   - ESI+: $m/z\ 184.0739$ (`(P-Cho)+H`), neutral loss of water.
   - ESI-: $[M-CH_3]^-$, demethylated phosphocholine head $m/z\ 168.0426$, demethylated glycerophosphate $m/z\ 224.0688$, carboxylates $[R_1COO]^-$ and $[R_2COO]^-$, water-loss from oxidized carboxylate $[R_2-H-H_2O]^-$, and specific diagnostic ions (5-HETE $m/z\ 115.0395$, 12-HETE $m/z\ 179.1072$, 15-HETE $m/z\ 219.1385$, 13-HODE $m/z\ 195.1385$).
2. **OxPE**:
   - ESI+: Neutral loss of phosphoethanolamine headgroup ($NL[141.019\ \text{Da}]$).
   - ESI-: Phosphoethanolamine headgroup $m/z\ 140.0113$, carboxylates $[R_1COO]^-$ and $[R_2COO]^-$, $[R_2-H-H_2O]^-$, oxFA diagnostics (5-HETE, 12-HETE, 9-HODE, 13-HODE).
3. **OxPS**:
   - ESI-: Neutral loss of serine ($NL[87.032\ \text{Da}]$), headgroup $m/z\ 185.0089$, glycerophosphate $m/z\ 152.9953$, carboxylates, and $[R_2-H-H_2O]^-$.
4. **OxPI**:
   - ESI-: Inositol cyclic phosphate $m/z\ 241.0113$, $[R_1COO]^-$, $[R_2COO]^-$, $[R_2-H-H_2O]^-$, oxFA diagnostics (12-HETE, 15-HETE, 9-HODE, 13-HODE).
5. **OxPG**:
   - ESI-: Cyclic glycerophosphate $m/z\ 152.9953$, carboxylates, $[R_2-H-H_2O]^-$, and lyso fragments.
6. **OxPA**:
   - ESI-: Phosphate fragments $m/z\ 78.9585$ ($[PO_3]^-$), $m/z\ 96.9691$ ($[H_2PO_4]^-$), $m/z\ 152.9953$ ($[GP-H_3O]^-$), carboxylates, $[R_2-H-H_2O]^-$.
7. **EtherOxPC & EtherOxPE**:
   - Strictly single carboxylate (sn-2 $[R_2COO]^-$ only)! sn-1 alkyl confirmed via lyso fragments (`LPC(R1)-CH3` / `LPE(R1)-H`) and precursor mass conservation.

## Anti-Hallucination & Arbitration Axioms
- Absence of oxidation-specific evidence ($[R_2-H-H_2O]^-$, HETE/HODE, or valid oxidized chain observation) strictly downgrades candidates to `class` or `sum_composition`.
- Prohibits false claims on sn-position, double-bond position, and double-bond stereochemistry.
