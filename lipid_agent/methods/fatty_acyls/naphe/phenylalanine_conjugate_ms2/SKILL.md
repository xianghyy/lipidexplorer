---
name: naphe-structural-resolution
description: Resolves NAPhe (N-acyl phenylalanines) molecular species from MS/MS spectra across negative and positive modes
---

# NAPhe (N-Acyl Phenylalanines) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NAPhe` (N-acyl phenylalanines)
- XML Rule: Ordinal 261 / XML 262 (`${R1}NC(CC1=CC=CC=C1)C(=O)O`)
- Structure: Single fatty acyl chain ($R_1$) amide-linked to an L-phenylalanine headgroup.
- Modes: Negative ($[M-H]^-$) and Positive ($[M+H]^+$, $[M+NH_4]^+$).

## Diagnostic Fragment Hierarchy
1. Negative Ion Mode:
   - $m/z\ 164.0712$ (`C9 H10 N1 O2`): $[Phe-H]^-$ deprotonated phenylalanine headgroup anion
   - $[R_1-COO]^-$ (`R1-H`): Fatty acid carboxylate anion
   - Neutral Loss: $[M-H-CO_2]^-$ ($43.9898\ \text{Da}$)
2. Positive Ion Mode:
   - $m/z\ 166.0868$ (`C9 H12 N1 O2`): $[Phe+H]^+$ protonated phenylalanine cation
   - $m/z\ 120.0813$ (`C8 H10 N1`): $[C_8H_{10}N]^+$ phenylalanine immonium cation
   - $[R_1-CO]^+$ (`R1-CO`): Fatty acylium cation
   - $[R_1-CO-H_2O]^+$ (`R1-H2O`): Acyl dehydration fragment
   - Neutral Loss: $[M+H-H_2O]^+$ ($18.0106\ \text{Da}$)

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NAPhe strictly requires at least one diagnostic phenylalanine fragment ($m/z\ 164.071, 166.087, 120.081$).
- **Axiom 2**: Chain topology requires strictly one fatty acyl chain. Multi-chain assignments (e.g. DG, PE, Cer) when only 1 acyl chain exists are penalized or rejected.
- **Axiom 3**: Competing FA, WE, DG, TG, PE, or Ceramide candidates lacking phenylalanine headgroup markers are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NAPhe with supporting MS/MS evidence, original rank is preserved (Broken = 0).
