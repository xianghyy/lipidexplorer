---
name: naleu-structural-resolution
description: Resolves NALeu (N-acyl leucines) molecular species from MS/MS spectra across negative and positive modes
---

# NALeu (N-Acyl Leucines) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NALeu` (N-acyl leucines)
- XML Rule: Ordinal 321 (`${R1}NC(CC(C)C)C(=O)O`)
- Structure: Single fatty acyl chain ($R_1$) amide-linked to an L-leucine / L-isoleucine headgroup.
- Modes: Negative ($[M-H]^-$) and Positive ($[M+H]^+$, $[M+NH_4]^+$).

## Diagnostic Fragment Hierarchy
1. Negative Ion Mode:
   - $m/z\ 130.0874$ (`C6 H12 N1 O2`): $[Leu-H]^-$ deprotonated leucine headgroup anion
   - $[M-H-CO_2]^-$ (`M-CO2-H`): Decarboxylation fragment anion ($[M-H]^- - 43.9898\ \text{Da}$)
   - $[R_1-COO]^-$ (`R1-H`): Fatty acid carboxylate anion
2. Positive Ion Mode:
   - $m/z\ 132.1019$ (`C6 H14 N1 O2`): $[Leu+H]^+$ protonated leucine cation
   - $[R_1-CO]^+$ (`R1-CO`): Fatty acylium cation
   - $[R_1-CO-H_2O]^+$ (`R1-H2O`): Acyl dehydration fragment
   - Neutral Loss: $[M+H-H_2O]^+$ ($18.0106\ \text{Da}$) and $[M-H-CO_2]^-$ ($43.9898\ \text{Da}$)

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NALeu strictly requires at least one diagnostic leucine fragment ($m/z\ 130.087, 132.102, \text{or } [M-H-CO_2]^-$).
- **Axiom 2**: Chain topology requires strictly one fatty acyl chain. Multi-chain assignments (e.g. DG, Cer, WE, PE) when only 1 acyl chain exists are penalized or rejected.
- **Axiom 3**: Competing FA, WE, DG, TG, Cer, or PFAA candidates lacking leucine headgroup markers are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NALeu with supporting MS/MS evidence, original rank is preserved (Broken = 0).
