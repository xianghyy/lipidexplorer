---
name: phosphoceramide_ms2
description: Phosphoceramides (CerPE, CerP, IPC, CerPG, MIPC, MIP2C) MS2 evaluation skill based on first-principles physical cleavages and LSI hierarchy.
---

# Phosphoceramides MS2 Review Method

## Supported Subclasses and Rules (XML Ordinals)
- `CerP` (ceramide 1-phosphate, dihydroceramide 1-phosphates): Ordinal 71, 72 (Seq 072, 073)
- `CerPE` (Ceramide phosphoethanolamines, oxidized): Ordinal 81, 332 (Seq 082, 333)
- `IPC` (Ceramide phosphoinositol, oxidized): Ordinal 82, 333 (Seq 083, 334)
- `CerPG` (Ceramide phosphoglycerol): Ordinal 83 (Seq 084)
- `MIPC` (Mannosylinositol phosphoceramides): Ordinal 232 (Seq 233)
- `MIP2C` (Mannosyl-diinositolphosphoceramides): Ordinal 300 (Seq 301)

## Physical Cleavage Axioms
1. **Positive Mode Neutral Losses**:
   - `NL[PE]` (-141.019 Da) diagnostic for CerPE.
   - `NL[H3PO4]` (-97.977 Da), `NL[H3PO4,H2O]` (-115.987 Da) diagnostic for CerP.
   - `NL[PG]` (-172.014 Da) diagnostic for CerPG.
   - `Cer-H2O` / `NL[Inositol]` diagnostic for IPC/MIPC.
2. **Negative Mode Diagnostic Headgroup Ions**:
   - `CerPE`: C2H7NO4P (m/z 140.012), C2H5NO3P (m/z 121.999), PO3 (m/z 78.959).
   - `CerP`: PO3- (m/z 78.959), H2PO4- (m/z 96.969).
   - `IPC`: Inositol-P (m/z 259.022), Inositol-P-H2O (m/z 241.012), M-H-Inositol (-162.053 Da).
   - `CerPG`: GP-H (m/z 171.006), GP-H3O (m/z 152.996), CerP-H.
   - `MIPC`: MIPC-head-H (m/z 421.075), MIP-H.
   - `MIP2C`: IP-H (m/z 259.022), IP-H2O-H (m/z 241.012).
3. **Sphingoid Base (LCB) and Acyl Chain (FA) Diagnostics**:
   - Positive LCB: `SPH(R1)+H-2H2O`, `SPH(R1)+H-H2O`, `SPH(R1)+H`, `CH(NH3)=CHOH`.
   - Negative FA: `[FA-H]-`, `[FA(R2)-H]-`.
4. **LSI Level Support**:
   - Headgroup + LCB/FA -> `molecular_species`
   - Headgroup only -> `sum_composition`
   - Class-only ions -> `class`
