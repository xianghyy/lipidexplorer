---
name: naglyser-structural-resolution
description: Resolves NAGlySer (FAHFA glycylserines) molecular species from MS/MS spectra across positive and negative modes
---

# NAGlySer (FAHFA Glycylserines) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NAGlySer` (FAHFA glycylserines)
- XML Rule: Ordinal 258 (`${R1}O${R2}NCC(=O)NC(CO)C(=O)O`)
- Structure: Dual fatty acyl chains ($R_1$ esterified onto hydroxy FA $R_2$) linked to a glycylserine dipeptide headgroup.
- Modes: Positive ($[M+H]^+$, $[M+NH_4]^+$) and Negative ($[M-H]^-$).

## Diagnostic Fragment Hierarchy
1. Positive Ion Mode:
   - $m/z\ 145.0608$ (`C5 H9 N2 O3`): $[GlySer-OH]^+$ / cyclized dipeptide cation
   - $m/z\ 106.0499$ (`C3 H8 N1 O3`): $[Ser+H]^+$ protonated serine cation
   - $m/z\ 76.0399$ (`C2 H6 N1 O2`): $[Gly+H]^+$ protonated glycine cation
   - $NL[R_1COOH]$: $[M+H-R_1COOH]^+$ neutral loss of esterified fatty acid
   - $[R_1-CO]^+$, $[R_2-CO]^+$: Acylium cations
2. Negative Ion Mode:
   - $m/z\ 74.0242$ (`C2 H4 N1 O2`): $[Gly-H]^-$ deprotonated glycine anion
   - $m/z\ 117.0669$ (`C4 H9 N2 O2`): $[GlySer-H-CO_2]^-$ decarboxylated dipeptide anion
   - $m/z\ 161.0568$ (`C5 H9 N2 O4`): $[GlySer-H]^-$ intact dipeptide headgroup anion
   - $m/z\ 104.0353$ (`C3 H6 N1 O3`): $[Ser-H]^-$ deprotonated serine anion
   - $m/z\ M-H-43.9898$: $[M-H-CO_2]^-$ decarboxylation of precursor
   - $[R_1-COO]^-$, $[R_2-COO]^-$: Carboxylate anions of $R_1$ and $R_2$
   - $NL[R_1]$: $[M-H-R_1COOH]^-$ neutral loss of esterified fatty acid

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NAGlySer strictly requires at least one diagnostic dipeptide/headgroup fragment.
- **Axiom 2**: Chain topology requires exactly two fatty acyl chains. Monoradyl or triacyl claims are unresolved.
- **Axiom 3**: Competing DG, TG, or Ceramide candidates lacking glycylserine fragments are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NAGlySer with supporting MS/MS evidence, original rank is preserved (Broken = 0).
