---
name: special_cer_ms2
description: Specialized Ceramides and Sphingomyelins MS2 precision review method covering 12 rules (D7/D9-labeled Cer/SM, 1-deoxyceramides, oxidized SM, Cer_BS, Cer_BDS, AHexCer, ASM, Cer-EOS, Cer-EODS, Cer-EBDS).
---

# Specialized Ceramides and Sphingomyelins MS2 Review Method

## 1. Overview & Scope
This method provides high-fidelity MS2 arbitration and candidate review for 12 specialized sphingolipid subclasses from `libraryadd.xml`:
- **XML Ordinal 38**: `Cer` `acylsphingosines_D7LCB` (Ord #39)
- **XML Ordinal 39**: `Cer` `1-deoxyceramides` (Ord #40)
- **XML Ordinal 40**: `Cer` `acylsphingosines_D9LCB` (Ord #41)
- **XML Ordinal 45**: `SM` `sphingomyelin_D7LCB` (Ord #46)
- **XML Ordinal 310**: `AHexCer` `acyl` (Ord #311, 3 chains)
- **XML Ordinal 312**: `ASM` `acyl` (Ord #313, 3 chains)
- **XML Ordinal 331**: `SM` `oxidized` (Ord #332, SM+O)
- **XML Ordinal 518**: `Cer` `acylsphinganines_beta_hydroxy` (Ord #519, Cer_BDS, 4O)
- **XML Ordinal 519**: `Cer` `acylsphingosines_beta_hydroxy` (Ord #520, Cer_BS, 4O)
- **XML Ordinal 523**: `Cer` `Cer-EBDS` (Ord #524, 3 chains)
- **XML Ordinal 524**: `Cer` `Cer-EODS` (Ord #525, 3 chains)
- **XML Ordinal 525**: `Cer` `Cer-EOS` (Ord #526, 3 chains)

## 2. Physical Fragmentation Mechanisms
1. **1-Deoxyceramides (1-deoxyCer / m18:1)**:
   - Lacking the C1-hydroxyl group, 1-deoxyceramides cannot form standard CH2O loss or bis-dehydration products.
   - Diagnostic fragments: 1-deoxy sphingoid base ion $m/z\ 268.2996$ (`SPH(R1)+H`) and dehydrated base $m/z\ 250.2890$ (`SPH(R1)+H-H2O`).
2. **$\beta$-Hydroxy Ceramides (Cer_BS / Cer_BDS, 4O)**:
   - Contain an extra hydroxyl group on the N-acyl chain ($\beta$-position), totaling 4 oxygen atoms.
   - Diagnostic fragments in negative mode: `Sph+C2H2O-H`, `Sph-NCC-3H` ($m/z\ 254.2486$ for BDS), `Sph-C2H7NO-H` ($m/z\ 236.2380$ for BS), and $\beta$-hydroxy FA carboxylate $m/z$ `R2-H`.
3. **Epidermal Esterified Ceramides (Cer-EOS, Cer-EODS, Cer-EBDS)**:
   - Tri-acyl architecture where an ultra-long chain $\omega$-hydroxy (or $\beta$-hydroxy) fatty acid is esterified to linoleic acid (FA 18:2).
   - Diagnostic fragments: Linoleic acid carboxylate $m/z\ 279.2330$ (`FA3-H`), neutral loss of linoleate `NL[FA3]`, `FA3-OH` ($m/z\ 263.2369$), and bis-dehydrated sphingoid base ions `SPH(R1)-2H2O`.
4. **Acylated Ceramide Monosaccharides & Sphingomyelins (AHexCer & ASM)**:
   - AHexCer (3 chains): acylated hexose sodiated cation `Hex(R3)+Na`, individual carboxylate anions `R2-H`, `R3-H`, and sphingoid base fragments.
   - ASM (3 chains): phosphocholine cation $m/z\ 184.0733$, third acyl chain neutral loss `NL[R3]`, and headgroup neutral loss `NL[PC]_Na`.
5. **Oxidized Sphingomyelins (SM+O)**:
   - Diagnostic phosphocholine headgroup fragments ($m/z\ 184.0733$, $104.1070$, $86.0964$) paired with +16 Da mass shifts across precursor and fragment ions.
6. **Deuterium-Labeled Ceramides & Sphingomyelins (D7 / D9 LCB)**:
   - Fixed mass shifts matching specific stable isotope labeling patterns.

## 3. Review & Arbitration Principles
- **Group A (Stability Redline)**: When baseline engine Top 1 is already a correct specialized candidate, preserve it unconditionally (**Broken = 0**).
- **Group B (Correction Cohort)**: When Top 1 was misassigned to a non-specific competitor (e.g., standard PC, TG, OxTG), promote the true specialized candidate based on MS2 diagnostic evidence.
