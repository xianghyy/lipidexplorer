---
name: n-acyl-serotonin-serotonin-amide-ms2
description: Expert evaluation and physical MS2 evidence review for N-acyl serotonin (Acyl Serotonin).
---

# N-Acyl Serotonin MS2 Review Method

## Overview
This skill provides validated physical review and decision-tree logic for N-acyl serotonins (fatty acid amides of 5-hydroxytryptamine, NA-5HT) based on XML Rule Ordinal 11 (`classKey="N-acyl serotonin" subclassKey="Acyl Serotonin"`).

## Structural Characteristics
- **Formula**: $C_{10}H_{11}N_2O-CO-R$ (Fatty acyl coupled via amide bond to serotonin primary amine)
- **Single Acyl Chain Axiom**: strictly 1 fatty acyl chain.
- **Fragmentation in MS/MS**:
  - Serotonin-derived diagnostic ions:
    - Base peak / deaminated fragment: $[C_{10}H_{10}NO]^+$ ($m/z\ 160.0762$)
    - Protonated serotonin core: $[C_{10}H_{13}N_2O]^+$ ($m/z\ 177.1028$)
    - Dehydrogenated serotonin: $[C_{10}H_{11}N_2O]^+$ ($m/z\ 175.0871$)
    - Hydroxyindole fragment: $[C_{10}H_8NO]^+$ ($m/z\ 158.0606$)
  - Neutral losses:
    - $NL[176.0950]$ ($NL[C_{10}H_{12}N_2O]$) yielding acylium $[R_1-CO]^+$
    - $NL[160.0762]$ ($NL[C_{10}H_{10}NO]$)

## Multi-Candidate Ranking & Conflict Resolution
- Serotonin diagnostic fragments ($160.076, 177.103$) are completely absent in other lipid classes (WE, FA, Cer, DG, TG).
- If false competitors lack serotonin headgroup evidence, N-acyl serotonin is promoted to Top 1 with high confidence.
