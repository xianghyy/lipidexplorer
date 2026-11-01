# SM (Sphingomyelin) MS2 Review Skill

## Purpose
Specialized investigation and decision engine for Sphingomyelin (SM) in high-resolution MS/MS spectra.

## Key Diagnostic Mechanisms
1. **Headgroup Consistency**:
   - Positive mode: Phosphocholine cation $(P-Cho)+H$ at $m/z\ 184.0733$.
   - Negative mode: Demethylated headgroup $[M-CH_3]^-$ and $(P-CHO)-CH_3-H$ at $m/z\ 168.043$.
2. **SM vs PC Discrimination**:
   - Both PC and SM share the $184.0733$ headgroup.
   - SM possesses sphingoid base (LCB) fragment $SPH(R1)+H-2H2O$ (e.g. $m/z\ 264.269$ for d18:1, $266.284$ for d18:0) and lacks diacylglycerol LPC fragments.
3. **SM vs PG/TG Competition**:
   - Discards PG/TG false positives when choline/sphingoid fragments dominate the spectrum.
4. **Fidelity Preservation**:
   - Automatically locks correct engine Top 1 to prevent over-defense regression.
