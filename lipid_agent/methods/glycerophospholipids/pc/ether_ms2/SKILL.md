# PC Ether, Plasmalogen & Dialkyl MS2 Investigation Method (`pc_ether_ms2`)

## Scope
- Lipid Class: Phosphatidylcholines (PC)
- Subclasses:
  - `alkyl-acyl`: 1-alkyl,2-acylglycerophosphocholines (`PC(O-)`)
  - `alkenyl-acyl`: 1-alkenyl,2-acylglycerophosphocholines / plasmalogens (`PC(P-)`)
  - `dialkyl`: 1,2-dialkylglycerophosphocholines (`PC(O-O-)`)
- Supported ion modes: ESI+ (`+H`, `+Na`), ESI- (`+CH3COO`, `+HCOO`, `-CH3`)

## Physical Axioms and Fragmentation Rules
1. **Ether Linkage Non-Cleavage Axiom**:
   - sn-1 ether/vinyl-ether linkages do **NOT** cleave to produce free fatty acyl carboxylate anions `[R1COO]^-`.
   - In dialkyl PC (`PC(O-O-)`), both sn-1 and sn-2 are ether linkages; neither forms a carboxylate.
   - Any claim assigning a carboxylate anion to an ether linkage is physically invalid and must be rejected.
2. **Positive Mode (ESI+)**:
   - Highly characteristic phosphocholine headgroup ion at m/z 184.0739 (`(P-Cho)+H`).
   - Ether-LPC fragment `LPC(R1)+H` (and `LPC(R1)-OH`) identifies the sn-1 ether chain directly.
3. **Negative Mode (ESI-)**:
   - Adducts formed with acetate `[M+CH3COO]^-` or formate `[M+HCOO]^-`.
   - Adduct decomposition / in-source demethylation yields `[M-CH3]^-` (`M-CH3` at m/z [M - 15]^-).
   - Demethylated phosphocholine headgroup at m/z 168.0426 (`(P-CHO)-CH3-H`).
   - sn-2 ester cleavage releases free carboxylate `[R2COO]^-` (`R2-H`).
   - Neutral loss of R2 or formation of ether-LPA `LPA(R1)-H`, `LPA(R1)-H3O` directly indicates sn-1 ether chain.
   - sn-1 can also be verified by precursor mass balance deduction from the confirmed sn-2 carboxylate.
4. **Rejection of False Diacyl Claims**:
   - Diacyl PC requires two carboxylates `[R1COO]^-` and `[R2COO]^-` in ESI- (or two lyso PC ions in ESI+), and its precursor mass differs from ether PC.
   - Diacyl PC claims cannot defeat ether PC candidates when ether-specific diagnostic fragments or mass consistency with single carboxylate are present.
