---
name: natrp-structural-resolution
description: Resolves NATrp (N-acyl tryptophans) molecular species from MS/MS spectra across negative and positive modes
---

# NATrp (N-Acyl Tryptophans) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NATrp` (N-acyl tryptophans)
- XML Rule: Ordinal 325 (`${R1}NC(CC1=CNC2=CC=CC=C12)C(=O)O`)
- Structure: Single fatty acyl chain ($R_1$) amide-linked to an L-tryptophan (indole-containing amino acid) headgroup.
- Modes: Negative ($[M-H]^-$) and Positive ($[M+H]^+$, $[M+NH_4]^+$).

## Diagnostic Fragment Hierarchy
1. Negative Ion Mode:
   - $m/z\ 203.0826$ (`C11 H11 N2 O2`): $[Trp-H]^-$ deprotonated tryptophan headgroup anion
   - $[M-H-CO_2]^-$ (`M-CO2-H`): Decarboxylation fragment anion ($[M-H]^- - 43.9898\ \text{Da}$)
   - $[R_1-COO]^-$ (`R1-H`): Fatty acid carboxylate anion
2. Positive Ion Mode:
   - $m/z\ 205.0972$ (`C11 H13 N2 O2`): $[Trp+H]^+$ protonated tryptophan cation
   - $[R_1-CO]^+$ (`R1-CO`): Fatty acylium cation
   - $[R_1-CO-H_2O]^+$ (`R1-H2O`): Acyl dehydration fragment
   - Neutral Loss: $[M+H-H_2O]^+$ ($18.0106\ \text{Da}$) and $[M-H-CO_2]^-$ ($43.9898\ \text{Da}$)

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NATrp strictly requires at least one diagnostic tryptophan fragment ($m/z\ 203.0826, 205.0972, \text{or } [M-H-CO_2]^-$).
- **Axiom 2**: Chain topology requires strictly one fatty acyl chain. Multi-chain assignments (e.g. DG, Cer, WE, PE) when only 1 acyl chain exists are penalized or rejected.
- **Axiom 3**: Competing FA, WE, DG, TG, Cer, LPC, or PFAA candidates lacking tryptophan indole headgroup markers are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NATrp with supporting MS/MS evidence, original rank is preserved (Broken = 0).
