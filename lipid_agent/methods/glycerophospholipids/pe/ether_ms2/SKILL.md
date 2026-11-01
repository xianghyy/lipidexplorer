# PE Ether & Plasmalogen MS2 Investigation Method (`pe_ether_ms2`)

## Scope
- Lipid Class: Phosphatidylethanolamines (PE)
- Subclasses:
  - `alkyl-acyl`: 1-alkyl,2-acylglycerophosphoethanolamines (`PE(O-)`)
  - `alkenyl-acyl`: 1-alkenyl,2-acylglycerophosphoethanolamines / plasmalogens (`PE(P-)`)
- Supported ion modes: ESI+ (`+H`, `+Na`), ESI- (`-H`)

## Physical Axioms and Fragmentation Rules
1. **Ether Linkage Non-Cleavage Axiom**:
   - The sn-1 position is an ether (`-O-CH2-CH2-`) or vinyl-ether (`-O-CH=CH-`) linkage.
   - It **NEVER** cleaves to form a free fatty acyl carboxylate anion `[R1COO]^-`.
   - Any claim attributing a carboxylate anion to sn-1 ether/vinyl-ether is physically invalid and must be rejected.
2. **sn-2 Acyl Cleavage**:
   - The sn-2 position is an ester linkage (`-O-CO-R2`), which readily cleaves in ESI- to yield the free carboxylate anion `[R2COO]^-` (`R2-H`, m/z corresponding to R2 carboxylate).
3. **sn-1 Chain Verification**:
   - In ESI+, sn-1 is directly verified via ether-LPE / alkenyl-ether LPE fragment `LPE(R1)+H` (or `LPE(R1)-OH`).
   - In ESI-, sn-1 is verified via ether-LPA / cyclic ether-LPA fragments `LPA(R1)-H`, `LPA(R1)-H3O`, or via intact precursor mass balance deduction from the verified sn-2 carboxylate (`composition_balance_inference`).
4. **Headgroup Diagnostics**:
   - ESI+: Neutral loss of phosphoethanolamine headgroup `NL[PE]` (141.019 Da) produces `[M+H - 141.019]^+`.
   - ESI-: Headgroup fragment `PH(ETHANOLAMINE)-H` at m/z 140.011 and `PO3^-` at m/z 78.959.
5. **Rejection of False Diacyl Claims**:
   - In ESI-, diacyl PE yields two distinct carboxylates `[R1COO]^-` and `[R2COO]^-`. Ether PE yields only one carboxylate `[R2COO]^-`.
   - Diacyl claims based on an ether precursor mass or lacking the second carboxylate cannot defeat ether PE candidates.
