---
name: naorn-structural-resolution
description: Resolves NAOrn (Ornithine lipids) molecular species from MS/MS spectra across positive and negative modes
---

# NAOrn (Ornithine Lipids) MS/MS Structural Resolution Skill

## Scientific Scope
- Lipid Class: `NAOrn` (Ornithine lipids)
- XML Rule: Ordinal 259 (`${R1}O${R2}NC(CCCN)C(=O)O`)
- Structure: Bacterial ornithine lipid consisting of a 3-hydroxy fatty acid ($R_2$) amide-linked to an ornithine headgroup, with its 3-hydroxy group esterified by a second fatty acid ($R_1$). Exactly two fatty acyl chains.
- Modes: Positive ($[M+H]^+$, $[M+NH_4]^+$) and Negative ($[M-H]^-$).

## Diagnostic Fragment Hierarchy
1. Positive Ion Mode:
   - $m/z\ 115.0866$ (`C5 H11 N2 O1`): $[Orn+H-H_2O]^+$ / dehydrated cyclized ornithine lactam cation
   - $m/z\ 70.0651$ (`C4 H8 N1`): $[C_4H_8N]^+$ pyrrolinium cation from ornithine sidechain
   - $m/z\ 133.0972$ (`C5 H13 N2 O2`): $[Orn+H]^+$ intact protonated ornithine cation
   - $NL[R_1COOH]$: $[M+H-R_1COOH]^+$ neutral loss of esterified fatty acid
   - $[R_1-CO]^+$, $[R_2-CO]^+$: Acylium cations
2. Negative Ion Mode:
   - $m/z\ 131.0826$ (`C5 H11 N2 O2`): $[Orn-H]^-$ deprotonated ornithine headgroup anion
   - $m/z\ 87.0928$ (`C4 H11 N2`): $[Orn-H-CO_2]^-$ decarboxylated ornithine headgroup anion
   - $m/z\ M-H-43.9898$: $[M-H-CO_2]^-$ decarboxylation of precursor
   - $[R_1-COO]^-$, $[R_2-COO]^-$: Carboxylate anions of $R_1$ and $R_2$
   - $NL[R_1]$: $[M-H-R_1COOH]^-$ neutral loss of esterified fatty acid

## Anti-Hallucination Axioms
- **Axiom 1**: Positive identification of NAOrn strictly requires at least one diagnostic ornithine fragment ($m/z\ 115.087, 70.065, 131.083, 87.093$).
- **Axiom 2**: Chain topology requires exactly two fatty acyl chains. Single-chain or three-chain candidates are unresolved.
- **Axiom 3**: Competing DG, TG, WE, or Ceramide candidates lacking ornithine fragments are rejected.
- **Axiom 4**: Precursor mass agreement must be within experimental tolerance ($\le 15\ \text{ppm}$).
- **Axiom 5**: When baseline Top 1 correctly identifies NAOrn with supporting MS/MS evidence, original rank is preserved (Broken = 0).
