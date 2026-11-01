# Method: bisme_pa_ms2

## Scientific Objective
Review ordinary-MS2 candidates for BisMePA (Bis-methyl Diacylglycerophosphates) and BisMeLPA (Bis-methyl Monoacylglycerophosphates) derivatized lipids against saved identity-verified evidence. Resolve class support, sum composition, and molecular species levels without exceeding candidate boundaries or guessing sn-position or double-bond stereochemistry.

## Scope & Applicability
- **Classes**:
  - `BisMePA`: diacyl (2 chains)
  - `BisMeLPA`: monoacyl (1 chain)
- **Charge / Polarity**:
  - Positive mode: `+H`, `+NH4`, `+Na`
  - Negative mode: `-CH3` (demethylation), `-H`
- **Library Binding**: XML ordinals 221 (BisMePA) and 222 (BisMeLPA) in `libraryadd.xml`.

## Diagnostic Fragments
- **Positive Mode**:
  - Headgroup diagnostic:
    - $m/z\ 127.016$ (`HO-P(OH)(OCH3)2+`) in `+H`
    - $m/z\ 149.00$ (`HO-P(OH)(OCH3)2+Na+`) in `+Na`
    - Loss of dimethylphosphate: `NL[BisMePA,+NH4]+H`, `M+H-HO-PO(OCH3)2`
  - Chains:
    - `[M+Na]-R1`, `[M+Na]-R2` in `+Na`
    - `[M+NH4]-NH3-R1`, `[M+NH4]-NH3-R2` in `+NH4`
    - `R1-OH`, `R2-OH`, `R1+H`
- **Negative Mode**:
  - Headgroup diagnostic:
    - Demethylation neutral loss: `M-CH3`
  - Chains:
    - Free carboxylates: $[R_1COO]^-$ (`R1-H`), $[R_2COO]^-$ (`R2-H`)

## Physical Axioms
1. **Monoacyl Axiom for BisMeLPA**:
   - `BisMeLPA` is strictly monoacyl (1 fatty acid chain). Any candidate claiming an $R_2$ or $sn-2$ chain is rejected or marked invalid.
2. **Derivatized Headgroup Specificity**:
   - Dimethylated phosphate ester shifts the precursor mass by $+28.031\ \text{Da}$ relative to native PA/LPA. Underivatized lipids (PA, PE, DG, etc.) cannot claim BisMe status without dimethylphosphate headgroup or demethylation fingerprints.
3. **Stereochemical Ambiguity**:
   - Stereochemical $sn$ position and double-bond stereochemistry are unconfirmed by ordinary MS2.
