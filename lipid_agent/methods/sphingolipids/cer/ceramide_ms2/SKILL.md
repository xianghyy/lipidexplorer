# Cer (Ceramide) MS2 Review Skill

## Purpose
Specialized investigation and decision engine for Ceramide (Cer) and Hexosylceramide (HexCer) subclasses in high-resolution MS/MS spectra.

## Key Diagnostic Mechanisms
1. **Sphingoid Base (LCB, R1) Diagnostic Ions (ESI+)**:
   - **Sphingosine (d18:1 base)**:
     - $[LCB+H-2H_2O]^+$ at $m/z\ 264.269$
     - $[LCB+H-H_2O]^+$ at $m/z\ 282.280$
     - $[LCB+H]^+$ at $m/z\ 300.290$
     - Diagnostic amine fragment $CH(NH_3)=CHOH$ at $m/z\ 60.045$
   - **Sphinganine / Dihydro (d18:0 base)**:
     - $[LCB+H-2H_2O]^+$ at $m/z\ 266.284$ (+2.016 Da shift)
     - $[LCB+H-H_2O]^+$ at $m/z\ 284.295$
     - $[LCB+H]^+$ at $m/z\ 302.306$
   - **Phytosphingosine (t18:0 base)**:
     - $[LCB+H-2H_2O]^+$ at $m/z\ 282.280$ (+16.000 Da shift relative to d18:0)
     - $[LCB+H-H_2O]^+$ at $m/z\ 300.290$

2. **Fatty Acid Amide / Carboxylate Ions (ESI-)**:
   - $[M-H]^-$ precursor ion
   - $[FAMIDE(R2)-H]^-$ fatty acid amide anion (confirms R2 fatty acyl chain)
   - $[R2COO]^-$ fatty acid carboxylate anion ($R2-OH$ or $R2-H$)

3. **Subclass Discrimination**:
   - Distinguishes standard acylsphingosines (Cer, d18:1), acylsphinganines (dhCer, d18:0), and phytoceramides (phCer, t18:0).
   - Accurately discriminates Ceramides from non-sphingolipid isobaric competitors (e.g. DG, PC, PE, fatty esters).
