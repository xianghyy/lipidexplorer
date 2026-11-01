---
name: nagaba-structural-resolution
description: Resolves NAGABA (N-acyl aminobutanoates) molecular species from MS/MS spectra across negative and positive modes
---

# NAGABA (N-Acyl Aminobutanoates) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NAGABA` (N-acyl aminobutanoates)
- XML Rule: Ordinal 324 (`${R1}NCCCC(=O)O`)
- Structure: Single fatty acyl chain ($R_1$) amide-linked to a $\gamma$-aminobutyric acid (GABA) headgroup.
- Modes: Negative ($[M-H]^-$) and Positive ($[M+H]^+$, $[M+NH_4]^+$).

## Diagnostic Fragment Hierarchy
1. Negative Ion Mode:
   - $m/z\ 102.0555$ (`C4 H8 N1 O2`): $[GABA-H]^-$ deprotonated GABA headgroup anion
   - $[M-H-CO_2]^-$ (`M-CO2-H`): Decarboxylation fragment anion ($[M-H]^- - 43.9898\ \text{Da}$)
   - $[R_1-COO]^-$ (`R1-H`): Fatty acid carboxylate anion
2. Positive Ion Mode:
   - $m/z\ 104.0712$ (`C4 H10 N1 O2`): $[GABA+H]^+$ protonated GABA cation
   - $[R_1-CO]^+$ (`R1-CO`): Fatty acylium cation
   - $[R_1-CO-H_2O]^+$ (`R1-H2O`): Acyl dehydration fragment
   - Neutral Loss: $[M+H-H_2O]^+$ ($18.0106\ \text{Da}$) and $[M-H-CO_2]^-$ ($43.9898\ \text{Da}$)

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NAGABA strictly requires at least one diagnostic GABA fragment ($m/z\ 102.056, 104.071, \text{or } [M-H-CO_2]^-$).
- **Axiom 2**: Chain topology requires strictly one fatty acyl chain. Multi-chain assignments (e.g. DG, Cer, WE, PE) when only 1 acyl chain exists are penalized or rejected.
- **Axiom 3**: Competing FA, WE, DG, TG, Cer, or PFAA candidates lacking GABA headgroup markers are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NAGABA with supporting MS/MS evidence, original rank is preserved (Broken = 0).
