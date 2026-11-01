---
name: bile_acid_ms2
description: Bile Acid (CA, DCA, etc.) MS2 candidate review, core fragmentation inspection, and neutral loss validation.
---

# Bile Acid MS2 Investigation Method (Rule 1: CA)

## Scientific Principles
1. **Rule Binding**:
   - `CA` (XML Ordinal 272, Table Ordinal 273), Subclass: `freeBileAcid`, Monoisotopic Mass: 408.28757.
2. **Fragmentation Physics**:
   - ESI- mode: $[M-H]^-$ at $m/z\ 407.2798$.
   - Diagnostic dehydration series: $[M-H_2O-H]^-$ ($389.2692$), $[M-2H_2O-H]^-$ ($371.2586$), $[M-3H_2O-H]^-$ ($353.2481$).
   - Combined neutral losses: $[M-H_2O-CO_2-H]^-$ ($343.2637$), $[M-2H_2O-CO_2-H]^-$ ($325.2532$).
   - ESI+ mode: $[M+H]^+$ at $m/z\ 409.2954$ with sequential water losses.
3. **Decoupled Architecture**:
   - Zero hardcoded assumptions. Full support for high-resolution 20 ppm gating and incumbent candidate preservation.
