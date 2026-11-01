---
name: mepc_ms2
description: Structural review, cross-class competitor discrimination, and fragment validation for Methylated Phosphatidylcholines (MePC, Ordinal 224).
---

# Methylated Phosphatidylcholine (MePC) MS2 Review Method

## Method Summary
- **Method ID**: `mepc_ms2`
- **Class Covered**: `MePC` (Ordinal 224)
- **Subclass**: `diacyl`
- **Adducts**: `+M`, `+H`
- **Modes**: Positive (`+M`, `+H`)

## Physical Derivatization & Fragmentation
Methylation of phosphatidylcholine esterifies the negatively charged phosphate oxygen, yielding a neutral phosphotriester core while retaining the permanent positive charge on the quaternary trimethylammonium headgroup ($[M]^+$ molecular cation):
$$\text{Base Formula: } \text{C}_6\text{H}_{17}\text{N}_1\text{O}_4\text{P}_1 + \text{diacyl glycerol backbone}$$

### Diagnostic Headgroup and Backbone Fragments
1. **Methylated Phosphocholine Cation**:
   - `C6H17NO4P` ($m/z\ 198.089$, $[(\text{CH}_3)_3\text{N}^+\text{CH}_2\text{CH}_2\text{OP}(=\text{O})(\text{OCH}_3)\text{OH}]$)
2. **Classic Phosphocholine Cation**:
   - `C5H14NO4P` ($m/z\ 184.073$, $[(\text{CH}_3)_3\text{N}^+\text{CH}_2\text{CH}_2\text{OPO}_3\text{H}_2]$)
3. **Choline / Vinylammonium Cation**:
   - `C5H12N` ($m/z\ 86.096$, $[(\text{CH}_3)_3\text{N}^+\text{CH}=\text{CH}_2]$)
4. **Fatty Acyl / Lyso Fragments**:
   - Carboxonium / acylium cations: `[R1CO]^+`, `[R2CO]^+`
   - Neutral losses of fatty acids from molecular ion: `NL[R1OH]`, `NL[R2OH]`
   - Lyso-MePC cations: `[MeLPC(R1)]^+`, `[MeLPC(R2)]^+`

## Acceptance Criteria
- **Class Level**: Requires detection of diagnostic methylated phosphocholine cation ($m/z\ 198.089$) or classic phosphocholine ($m/z\ 184.073$) / choline ($m/z\ 86.096$).
- **Molecular Species Level**: Requires observation of both acyl chains directly or 1 acyl chain directly + verified precursor mass-balance inference.
- **Cross-Class Arbitration**: Underivatized competitors (e.g. `TG` or `PE`) lack quaternary ammonium choline fragments ($m/z\ 198.089$, $184.073$, $86.096$). When these nitrogenous fragments are observed, MePC candidates are promoted over nitrogen-free TG false positives.
