---
name: nagln-structural-resolution
description: Resolves NAGln (N-acyl glutamines) molecular species from MS/MS spectra across negative and positive modes
---

# NAGln (N-Acyl Glutamines) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NAGln` (N-acyl glutamines)
- XML Rule: Ordinal 320 (`${R1}NC(CCC(=O)N)C(=O)O`)
- Structure: Single fatty acyl chain ($R_1$) amide-linked to an L-glutamine headgroup.
- Modes: Negative ($[M-H]^-$) and Positive ($[M+H]^+$, $[M+NH_4]^+$).

## Diagnostic Fragment Hierarchy
1. Negative Ion Mode:
   - $m/z\ 145.0608$ (`C5 H9 N2 O3`): $[Gln-H]^-$ deprotonated glutamine headgroup anion
   - $[M-H-CO_2]^-$ (`M-CO2-H`): Decarboxylation fragment anion ($[M-H]^- - 43.9898\ \text{Da}$)
   - $[R_1-COO]^-$ (`R1-H`): Fatty acid carboxylate anion
2. Positive Ion Mode:
   - $m/z\ 147.0764$ (`C5 H11 N2 O3`): $[Gln+H]^+$ protonated glutamine cation
   - $[R_1-CO]^+$ (`R1-CO`): Fatty acylium cation
   - $[R_1-CO-H_2O]^+$ (`R1-H2O`): Acyl dehydration fragment
   - Neutral Loss: $[M+H-H_2O]^+$ ($18.0106\ \text{Da}$) and $[M+H-NH_3]^+$ ($17.0265\ \text{Da}$)

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NAGln strictly requires at least one diagnostic glutamine fragment ($m/z\ 145.061, 147.076, \text{or } [M-H-CO_2]^-$).
- **Axiom 2**: Chain topology requires strictly one fatty acyl chain. Multi-chain assignments (e.g. DG, Cer, PE) when only 1 acyl chain exists are penalized or rejected.
- **Axiom 3**: Competing FA, WE, DG, TG, Cer, or PFAA candidates lacking glutamine headgroup markers are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NAGln with supporting MS/MS evidence, original rank is preserved (Broken = 0).
