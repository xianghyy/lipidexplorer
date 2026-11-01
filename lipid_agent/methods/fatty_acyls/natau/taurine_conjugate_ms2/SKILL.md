---
name: natau-structural-resolution
description: Resolves NATau (N-acyl taurines) molecular species from MS/MS spectra across negative and positive modes
---

# NATau (N-Acyl Taurines) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NATau` (N-acyl taurines)
- XML Rule: Ordinal 260 (`${R1}NCCS(=O)(=O)O`)
- Structure: Single fatty acyl chain ($R_1$) amide-linked to a taurine headgroup (2-aminoethanesulfonic acid).
- Modes: Negative ($[M-H]^-$ - dominant due to sulfonic acid group) and Positive ($[M+H]^+$, $[M+NH_4]^+$).

## Diagnostic Fragment Hierarchy
1. Negative Ion Mode:
   - $m/z\ 124.0068$ (`C2 H6 N1 O3 S1`): $[Tau-H]^-$ deprotonated taurine headgroup anion
   - $m/z\ 79.9568$ (`O3 S1`): $[SO_3]^-$ sulfite radical anion / sulfur trioxide anion
   - $m/z\ 80.9646$ (`H1 O3 S1`): $[HSO_3]^-$ bisulfite anion
   - $m/z\ 106.9803$ (`C2 H3 O3 S1`): $[C_2H_3O_3S]^-$ ethenesulfonate fragment anion
   - $[R_1-COO]^-$ (`R1-H`): Fatty acid carboxylate anion
2. Positive Ion Mode:
   - $m/z\ 126.0225$ (`C2 H8 N1 O3 S1`): $[Tau+H]^+$ protonated taurine cation
   - $[R_1-CO]^+$ (`R1-CO`): Fatty acylium cation
   - $[R_1-CO-H_2O]^+$ (`R1-H2O`): Acyl dehydration fragment

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NATau strictly requires at least one diagnostic taurine sulfonic fragment ($m/z\ 124.007, 79.957, 106.980, 126.023$).
- **Axiom 2**: Chain topology requires strictly one fatty acyl chain. Multi-chain claims are unresolved.
- **Axiom 3**: Competing FA, WE, DG, TG, or Ceramide candidates lacking taurine sulfonic fragments are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NATau with supporting MS/MS evidence, original rank is preserved (Broken = 0).
