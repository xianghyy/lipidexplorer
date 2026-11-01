---
name: naser-structural-resolution
description: Resolves NASer (N-acyl serines) molecular species from MS/MS spectra across negative and positive modes
---

# NASer (N-Acyl Serines) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NASer` (N-acyl serines)
- XML Rule: Ordinal 323 (`${R1}NC(CO)C(=O)O`)
- Structure: Single fatty acyl chain ($R_1$) amide-linked to an L-serine headgroup.
- Modes: Negative ($[M-H]^-$) and Positive ($[M+H]^+$, $[M+NH_4]^+$).

## Diagnostic Fragment Hierarchy
1. Negative Ion Mode:
   - $m/z\ 104.0348$ (`C3 H6 N1 O3`): $[Ser-H]^-$ deprotonated serine headgroup anion
   - $[M-H-CO_2]^-$ (`M-CO2-H`): Decarboxylation fragment anion ($[M-H]^- - 43.9898\ \text{Da}$)
   - $[R_1-COO]^-$ (`R1-H`): Fatty acid carboxylate anion
2. Positive Ion Mode:
   - $m/z\ 106.0504$ (`C3 H8 N1 O3`): $[Ser+H]^+$ protonated serine cation
   - $[R_1-CO]^+$ (`R1-CO`): Fatty acylium cation
   - $[R_1-CO-H_2O]^+$ (`R1-H2O`): Acyl dehydration fragment
   - Neutral Loss: $[M+H-H_2O]^+$ ($18.0106\ \text{Da}$) and $[M-H-CO_2]^-$ ($43.9898\ \text{Da}$)

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NASer strictly requires at least one diagnostic serine fragment ($m/z\ 104.035, 106.050, \text{or } [M-H-CO_2]^-$).
- **Axiom 2**: Chain topology requires strictly one fatty acyl chain. Multi-chain assignments (e.g. DG, Cer, WE, PE) when only 1 acyl chain exists are penalized or rejected.
- **Axiom 3**: Competing FA, WE, DG, TG, Cer, or PFAA candidates lacking serine headgroup markers are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NASer with supporting MS/MS evidence, original rank is preserved (Broken = 0).
