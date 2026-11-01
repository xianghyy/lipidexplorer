---
name: ganglioside_ms2
description: Nature-grade MS2 review and arbitration method for Gangliosides (GM, GD, GT, GQ, NGcGM3, SPHG1).
---

# Ganglioside MS2 Review Method

## Overview
This method provides expert-level identification, verification, and candidate re-ranking for Gangliosides (acidic glycosphingolipids) across tandem mass spectrometry (MS/MS) datasets.

## Supported Lipid Classes (18 XML Rules)
- `SPHG1` (Simple Glc series, Ordinal 47)
- `GM3` (Gangliosides, Ordinal 48; Dlabeled FA, Ordinal 49)
- `GM2` (Gangliosides, Ordinal 50)
- `GM1` (Gangliosides, Ordinal 51; Dlabeled FA, Ordinal 52)
- `GD3` (Gangliosides, Ordinal 53)
- `GD2` (Gangliosides, Ordinal 54)
- `GD1a` (Gangliosides, Ordinal 55)
- `GD1b` (Gangliosides, Ordinal 56)
- `GT1a` (Gangliosides, Ordinal 57)
- `GT1b` (Gangliosides, Ordinal 58)
- `GT1c` (Gangliosides, Ordinal 59)
- `GT2` (Gangliosides, Ordinal 60)
- `GT3` (Gangliosides, Ordinal 61)
- `GQ1c` (Gangliosides, Ordinal 62)
- `GQ1b` (Gangliosides, Ordinal 63)
- `NGcGM3` (Gangliosides, Ordinal 307)

## Core Analytical Rules & Physical Mechanisms
1. **Sialic Acid Fragment Anions (Negative Mode)**:
   - $m/z\ 290.0881$ ($\text{Neu5Ac}-\text{H}_2\text{O}-\text{H}$, glycosidic $B_1$ oxonium anion)
   - $m/z\ 272.0775$ ($\text{Neu5Ac}-2\text{H}_2\text{O}-\text{H}$, dehydrated)
   - $m/z\ 308.0987$ ($\text{Neu5Ac}-\text{H}$, intact $C_1$ carboxylate anion)
   - $m/z\ 324.0936$ / $306.0830$ (Neu5Gc specific anions)
   - $m/z\ 581.1830$ (tandem disialic acid anion for GD/GT/GQ series)
2. **Glycan Oxonium Cations (Positive Mode)**:
   - $m/z\ 274.0921$ / $292.1027$ ($\text{NeuAc}+\text{H}$)
   - $m/z\ 204.0867$ ($\text{HexNAc}+\text{H}-\text{H}_2\text{O}$)
   - $m/z\ 454.1555$ ($\text{NeuAc}-\text{Hex}+\text{H}$)
   - $m/z\ 657.2349$ ($\text{NeuAc}-\text{Hex}-\text{HexNAc}+\text{H}$)
   - $m/z\ 264.2690$ / $282.2800$ (Sphingoid base $\text{d}18:1$)
3. **Multi-Charge Gating**:
   - Accounts for $[M-\text{H}]^-$, $[M-2\text{H}]^{2-}$, $[M-3\text{H}]^{3-}$, $[M-4\text{H}]^{4-}$, $[M+\text{H}]^+$, $[M+\text{Na}]^+$, $[M+\text{NH}_4]^+$, $[M+2\text{H}]^{2+}$, $[M+2\text{NH}_4]^{2+}$.
