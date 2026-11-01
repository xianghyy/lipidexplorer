# DAP (Dialkyl Phthalates) MS2 Review Skill

## Purpose
Specialized investigation and decision engine for Dialkyl Phthalates (DAP) in high-resolution MS/MS spectra.

## Key Diagnostic Mechanisms
1. **Phthalate Core Diagnostic Ions (ESI+)**:
   - **Protonated phthalic anhydride base peak**:
     - $[C_8H_5O_3]^+$ at $m/z\ 149.0233$ (almost universal fingerprint for phthalate plasticizers)
   - **Protonated phthalic acid**:
     - $[C_8H_7O_4]^+$ ($[M+H-(R_1-H)-(R_2-H)]^+$) at $m/z\ 167.0339$

2. **Alkyl Chain Loss & Carbocation Fragments (ESI+)**:
   - Neutral loss of alcohol: $[M+H-R_1OH]^+$
   - Alkyl carbocations: $[R_1]^+$ (e.g. $C_8H_{17}^+$ for dioctyl phthalate)
   - Alkene fragments: $C_7H_{11}$ ($m/z\ 95.0855$)

3. **Anionic Diagnostic Ions (ESI-)**:
   - Phthalate monoanion: $[Phthalate-H]^-$ ($[C_8H_5O_4]^-$) at $m/z\ 165.0193$
   - Free carboxylates/alkoxides

4. **Discrimination against Endogenous Lipids**:
   - DAP compounds are common exogenous plasticizers / environmental contaminants that frequently co-elute with endogenous lipids (e.g. DG, PC, PE).
   - Accurately discriminates DAP from isobaric lipid species and prevents cross-class misannotation.
