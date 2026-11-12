"""
physical_evidence_core.py
Unified Physical Evidence Extraction and Arbitration Core for MS/MS Lipidomics.

Adheres strictly to the 4 Foundational Benchmarks:
1. Tiered Evidence Ladder:
   - Tier 1: Full structure (Headgroup + All acyl chains detected + Mass balance closed).
   - Tier 2: Molecular Species (All acyl chains detected + Mass balance closed; headgroup tolerated absent in low-intensity/high-energy spectra).
   - Tier 3: Partial / Orphan chain or headgroup only.
   - Tier 4: Unmatched.
2. Co-elution / Chimeric Spectra Decoupling:
   - Computes candidate explained intensity fraction E_cand. Unassigned peaks are treated as co-eluting impurities, NOT death penalties.
3. Structured Evidence Dossier:
   - Standardized physical JSON format with quantitative metrics.
4. Regression-Grounded:
   - Validated against real benchmark datasets across all Glycerophospholipids:
     PE, PC, PG, PS, PI, PA, CL, LPC, LPE, LPG, LPI, LPS, LPA.
"""
from __future__ import annotations

import re
import math
from typing import Dict, List, Tuple, Optional, Any, Set

# ── IUPAC High-Precision Monoisotopic Masses ─────────────────────────────────
MASS_C = 12.0
MASS_H = 1.00782503207
MASS_O = 15.99491461956
MASS_N = 14.0030740048
MASS_P = 30.97376163
MASS_S = 31.97207100
MASS_NA = 22.9897692809
MASS_K = 38.96370668
MASS_ELECTRON = 0.000548579909
MASS_H2O = 2 * MASS_H + MASS_O            # 18.01056468
MASS_C3H8O3 = 3 * MASS_C + 8 * MASS_H + 3 * MASS_O # 92.0473441

# ── Neutral Lipids & Glycerolipids Physical Constants ─────────────────────────
MASS_GLYCEROL = 92.0473441
MASS_C3H3 = 3 * MASS_C + 3 * MASS_H      # 39.0234751 (Glycerol backbone [DG]+ linkage)
MASS_C3H2 = 3 * MASS_C + 2 * MASS_H      # 38.0156501 (Glycerol backbone [DG+Na]+ linkage)
MASS_C3H4O = 3 * MASS_C + 4 * MASS_H + MASS_O  # 56.0262147 (Glycerol core for DG)
MASS_C3H6O2 = 3 * MASS_C + 6 * MASS_H + 2 * MASS_O # 74.0367794 (Glycerol core for MG)
MASS_NH4 = MASS_N + 4 * MASS_H           # 18.0343741
MASS_NH3 = MASS_N + 3 * MASS_H           # 17.0265491
CHOLESTEROL_CORE_MZ = 369.3516
CHOLESTEROL_D7_CORE_MZ = 376.3955
CHOLESTEROL_NEUTRAL = 27 * MASS_C + 46 * MASS_H + MASS_O # 386.354865

# ── Headgroup and Backbone Constants ──────────────────────────────────────────
# Negative Mode [M - H]- / [M - CH3]- Backbones
# Exact mass balance: Precursor[M-H]- = sum([FA_i - H]-) + Backbone_Delta
# Diacyl Glycerophospholipids & Neutral/Glycolipids:
CLASS_BACKBONE_DELTA_NEG = {
    # PA: C3H6O4P
    'PA': 137.00037030,
    # PE: C5H11NO4P
    'PE': 180.04256947,
    # PC: Demethylated [M-CH3]- = C7H15NO4P
    'PC': 208.07386959,
    'PC_acetate': 282.1106494,  # [M + CH3COO]-
    'PC_formate': 268.0949994,  # [M + HCOO]-
    # PG / LBPA / BMP: C6H12O6P
    'PG': 211.03714973,
    'LBPA': 211.03714973,
    'BMP': 211.03714973,
    # PS: C6H11NO6P
    'PS': 224.03239870,
    # PI: C9H16O9P
    'PI': 299.05319372,
    # PIP: C9H17O12P2
    'PIP': 379.019524,
    # PIP2: C9H18O15P3
    'PIP2': 458.985854,
    # DG: C3H5O
    'DG': 57.034039,
    # MGDG: C9H15O6
    'MGDG': 219.086854,
    # DGDG: C15H25O11
    'DGDG': 381.139669,
    # SQDG: C9H15O9S
    'SQDG': 299.043644,
    # SMGDG / EtherSMGDG: C9H15O9S
    'SMGDG': 299.043644,
    'EtherSMGDG': 299.043644,
    # DGGA / ADGGA: C9H13O7 (diacyl glucuronosylglycerol)
    'DGGA': 233.066119,
    'ADGGA': 233.066119,
    # PMe: methyl phosphate
    'PMe': 151.016020,
    # PEth / BisMePA: ethyl / dimethyl phosphate
    'PEth': 165.031670,
    'BisMePA': 165.031670,
    # BisMePE:
    'BisMePE': 208.073869,
    # BiotinylPE:
    'BiotinylPE': 406.120168,
    # OxPE / EtherOxPE:
    'OxPE': 196.037484,
    'EtherOxPE': 196.037484,
}

# Lyso Glycerophospholipids & Monoacylglycerols:
# Precursor[M-H]- = [FA1 - H]- + Lyso_Delta
LYSO_BACKBONE_DELTA_NEG = {
    # LPA: C3H7O5P
    'LPA': 154.00310995,
    # LPE: C5H12NO5P
    'LPE': 197.04530912,
    # LPC: Demethylated [M-CH3]- = C7H17NO5P
    'LPC': 226.08443428,
    'LPC_acetate': 300.1212141,  # [M + CH3COO]-
    'LPC_formate': 286.1055641,  # [M + HCOO]-
    # LPG: C6H13O7P
    'LPG': 228.03988938,
    # LPS: C6H12NO7P
    'LPS': 241.03513836,
    # LPI: C9H17O10P
    'LPI': 316.05593337,
    # MG / MAG: C3H6O2
    'MG': 74.0367794,
    'MAG': 74.0367794,
    # LPMe / LPMt:
    'LPMe': 168.018760,
    'LPMt': 168.018760,
    # LPEth / LPEt:
    'LPEth': 182.034410,
    'LPEt': 182.034410,
}

# Positive Mode Lyso Glycerophospholipids & Monoacylglycerols (FA_neutral + Delta):
LYSO_BACKBONE_DELTA_POS = {
    # LPC:
    'LPC_H': 240.1001,
    'LPC_Na': 262.0820,
    'LPC': 240.1001,
    # LPE:
    'LPE_H': 198.0531,
    'LPE_Na': 220.0351,
    'LPE': 198.0531,
    # LPG:
    'LPG_H': 229.0477,
    'LPG_Na': 251.0296,
    'LPG_NH4': 246.0743,
    'LPG': 229.0477,
    # LPS:
    'LPS_H': 242.0430,
    'LPS_Na': 264.0249,
    'LPS': 242.0430,
    # LPI:
    'LPI_H': 317.0638,
    'LPI_Na': 339.0457,
    'LPI_NH4': 334.0903,
    'LPI': 317.0638,
    # LPA:
    'LPA_H': 155.0110,
    'LPA_Na': 176.9929,
    'LPA_NH4': 172.0375,
    'LPA': 155.0110,
}

# Positive Mode Betaine / Glycolipid Backbones (fa1 + fa2 + Delta):
CLASS_BACKBONE_DELTA_POS = {
    # DGTS / DGTA: C10H20NO4
    'DGTS': 218.139229,
    'DGTA': 218.139229,
    'DGTS_Na': 240.121173,
    'DGTA_Na': 240.121173,
    # DGCC: C13H26NO4
    'DGCC': 260.186179,
    'DGCC_Na': 282.168123,
    # MGDG:
    'MGDG_H': 219.086854,
    'MGDG_NH4': 236.113412,
    'MGDG_Na': 241.068798,
    'MGDG': 219.086854,
    # DGDG:
    'DGDG_H': 381.139669,
    'DGDG_NH4': 398.166236,
    'DGDG_Na': 403.121613,
    'DGDG': 381.139669,
    # SQDG:
    'SQDG_H': 283.048864,
    'SQDG_NH4': 300.075312,
    'SQDG_Na': 305.030808,
    'SQDG': 283.048864,
    # MGMG (monoacyl MGDG, fa1 + Delta):
    'MGMG_H': 236.08960,
    'MGMG_NH4': 253.11616,
    'MGMG_Na': 258.07154,
    'MGMG': 236.08960,
    # SQMG (monoacyl SQDG, fa1 + Delta):
    'SQMG_H': 316.04639,
    'SQMG_NH4': 333.07295,
    'SQMG_Na': 338.02833,
    'SQMG': 316.04639,
    # DGMG (monoacyl DGDG, fa1 + Delta):
    'DGMG_H': 399.14971,
    'DGMG_NH4': 416.17626,
    'DGMG_Na': 421.13165,
    'DGMG': 399.14971,
    # SMGDG / EtherSMGDG:
    'SMGDG_H': 283.048864,
    'SMGDG_NH4': 300.075312,
    'SMGDG_Na': 305.030808,
    'SMGDG': 283.048864,
    'EtherSMGDG_H': 283.048864,
    'EtherSMGDG_NH4': 300.075312,
    'EtherSMGDG_Na': 305.030808,
    'EtherSMGDG': 283.048864,
    # DGGA:
    'DGGA_H': 233.066119,
    'DGGA_NH4': 250.092677,
    'DGGA_Na': 255.048063,
    'DGGA': 233.066119,
    # LDGTS / LDGTA:
    'LDGTS_H': 236.1498,
    'LDGTS_Na': 258.1317,
    'LDGTS': 236.1498,
    'LDGTA_H': 236.1498,
    'LDGTA_Na': 258.1317,
    'LDGTA': 236.1498,
    # LDGCC:
    'LDGCC_H': 278.1967,
    'LDGCC_Na': 300.1786,
    'LDGCC': 278.1967,
}

# Cardiolipin (CL, Tetraacyl):
# 4 chains: R1, R2, R3, R4
CL_BACKBONE_DELTA_NEG = {
    # [CL - H]- (singly charged): C9H17O9P2
    'singly_charged': 331.03478038,
    # [CL - 2H]2- (doubly charged): C9H16O9P2 -> m/z = (sum(4 FAs) + 330.02696) / 2
    'doubly_charged': 330.02695535,
}

# Diagnostic reporter ions and neutral losses by class & polarity
CLASS_DIAGNOSTICS = {
    'MLCL': {
        'neg': [
            {'name': 'PA-fragment', 'role': 'backbone'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
            {'name': 'C3H6O5P', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'DLCL': {
        'neg': [
            {'name': 'PA-fragment', 'role': 'backbone'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
            {'name': 'C3H6O5P', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'MMPE': {
        'pos': [
            {'name': 'NL[MMPE]', 'nl_mass': 155.0344, 'role': 'headgroup_nl'},
            {'name': 'MMPE-Head+H', 'mz': 156.0426, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'MMPE-Head-H', 'mz': 154.0269, 'role': 'headgroup'},
            {'name': 'NL[MMPE]', 'nl_mass': 155.0344, 'role': 'headgroup_nl'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ],
    },
    'DMPE': {
        'pos': [
            {'name': 'NL[DMPE]', 'nl_mass': 169.0501, 'role': 'headgroup_nl'},
            {'name': 'DMPE-Head+H', 'mz': 170.0582, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'DMPE-Head-H', 'mz': 168.0426, 'role': 'headgroup'},
            {'name': 'NL[DMPE]', 'nl_mass': 169.0501, 'role': 'headgroup_nl'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ],
    },
    'PE': {
        'pos': [
            {'name': 'NL[PE]', 'nl_mass': 141.0190, 'role': 'headgroup_nl'},
            {'name': 'C2H8NO4P+H', 'mz': 142.0264, 'role': 'headgroup'},
            {'name': 'NH3(CH2)2OH', 'mz': 62.0600, 'role': 'headgroup'},
            {'name': '(P-ETR)+Na', 'mz': 164.0083, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'PH(ETHANOLAMINE)-H', 'mz': 140.0118, 'role': 'headgroup'},
            {'name': 'NL[PE]', 'nl_mass': 141.0190, 'role': 'headgroup_nl'},
            {'name': 'M-FA1-FA2+H2O-H', 'mz': 196.0375, 'role': 'backbone'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
            {'name': 'LPE(R1)-H', 'role': 'headgroup_lpe'},
            {'name': 'LPE(R2)-H', 'role': 'headgroup_lpe'},
        ]
    },
    'PC': {
        'pos': [
            {'name': 'Phosphocholine', 'mz': 184.0739, 'role': 'headgroup'},
            {'name': 'C2H4O4P+Na', 'mz': 146.9819, 'role': 'headgroup'},
            {'name': 'NL[N(CH3)3]', 'nl_mass': 59.0734, 'role': 'headgroup_nl'},
            {'name': 'NL[Phosphocholine]', 'nl_mass': 183.0660, 'role': 'headgroup_nl'},
            {'name': 'C5H12N', 'mz': 86.0964, 'role': 'secondary'},
            {'name': 'C5H14NO', 'mz': 104.1070, 'role': 'backbone'},
            {'name': 'C2H6O4P', 'mz': 125.0000, 'role': 'secondary'},
            {'name': 'C5H15NO4P+Na-H', 'mz': 206.0558, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'NL[CH3COOCH3]', 'nl_mass': 74.0368, 'role': 'headgroup_nl'},
            {'name': 'NL[HCOOCH3]', 'nl_mass': 60.0211, 'role': 'headgroup_nl'},
            {'name': 'C4H11NO4P', 'mz': 168.0426, 'role': 'headgroup'},
            {'name': 'C5H14NO4P-CH3', 'mz': 224.0688, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
        ]
    },
    'PG': {
        'pos': [
            {'name': 'NL[Glycerol]', 'nl_mass': 74.0368, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol+H2O]', 'nl_mass': 92.0473, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol+NH3]', 'nl_mass': 91.0633, 'role': 'headgroup_nl'},
            {'name': 'NL[C3H9O6P]', 'nl_mass': 172.0137, 'role': 'headgroup_nl'},
            {'name': 'C3H9O6P+H', 'mz': 173.0210, 'role': 'headgroup'},
            {'name': 'C3H8O6P+Na', 'mz': 195.0030, 'role': 'headgroup_na'},
            {'name': 'C3H6O5P+Na', 'mz': 176.9924, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'GP-H2O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'GP-H', 'mz': 171.0064, 'role': 'headgroup'},
            {'name': 'GP+C3H6O2-H', 'mz': 227.0326, 'role': 'headgroup'},
            {'name': 'NL[Glycerol]', 'nl_mass': 74.0368, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol+H2O]', 'nl_mass': 92.0473, 'role': 'headgroup_nl'},
            {'name': 'C3H6O5P', 'mz': 153.9958, 'role': 'headgroup'},
            {'name': 'LPG(R1)-H', 'role': 'headgroup_lpg'},
            {'name': 'LPG(R2)-H', 'role': 'headgroup_lpg'},
        ]
    },
    'LBPA': {
        'pos': [
            {'name': 'NL[C3H9O6P]', 'nl_mass': 172.0137, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol]', 'nl_mass': 74.0368, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol+H2O]', 'nl_mass': 92.0473, 'role': 'headgroup_nl'},
            {'name': 'LPA[R]+Na', 'role': 'headgroup_lpa'},
            {'name': 'LPA[R1]+Na', 'role': 'headgroup_lpa'},
            {'name': 'LPA[R2]+Na', 'role': 'headgroup_lpa'},
            {'name': 'C3H8O6P+Na', 'mz': 195.0030, 'role': 'headgroup_na'},
            {'name': 'C3H6O5P+Na', 'mz': 176.9924, 'role': 'headgroup_na'},
            {'name': 'C3H9O6P+H', 'mz': 173.0210, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'GP-H2O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'GP-H', 'mz': 171.0064, 'role': 'headgroup'},
            {'name': 'LPA-H', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R1)-H', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R2)-H', 'role': 'headgroup_lpa'},
            {'name': 'NL[R1]', 'role': 'headgroup_nl'},
            {'name': 'NL[R2]', 'role': 'headgroup_nl'},
            {'name': 'LPG(R1)-H', 'role': 'headgroup_lpg'},
            {'name': 'LPG(R2)-H', 'role': 'headgroup_lpg'},
            {'name': 'LPG(R1)-H2O-H', 'role': 'headgroup_lpg'},
            {'name': 'LPG(R2)-H2O-H', 'role': 'headgroup_lpg'},
        ]
    },
    'BMP': {
        'pos': [
            {'name': 'NL[C3H9O6P]', 'nl_mass': 172.0137, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol]', 'nl_mass': 74.0368, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol+H2O]', 'nl_mass': 92.0473, 'role': 'headgroup_nl'},
            {'name': 'LPA[R]+Na', 'role': 'headgroup_lpa'},
            {'name': 'LPA[R1]+Na', 'role': 'headgroup_lpa'},
            {'name': 'LPA[R2]+Na', 'role': 'headgroup_lpa'},
            {'name': 'C3H8O6P+Na', 'mz': 195.0030, 'role': 'headgroup_na'},
            {'name': 'C3H6O5P+Na', 'mz': 176.9924, 'role': 'headgroup_na'},
            {'name': 'C3H9O6P+H', 'mz': 173.0210, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'GP-H2O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'GP-H', 'mz': 171.0064, 'role': 'headgroup'},
            {'name': 'LPA-H', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R1)-H', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R2)-H', 'role': 'headgroup_lpa'},
            {'name': 'NL[R1]', 'role': 'headgroup_nl'},
            {'name': 'NL[R2]', 'role': 'headgroup_nl'},
            {'name': 'LPG(R1)-H', 'role': 'headgroup_lpg'},
            {'name': 'LPG(R2)-H', 'role': 'headgroup_lpg'},
            {'name': 'LPG(R1)-H2O-H', 'role': 'headgroup_lpg'},
            {'name': 'LPG(R2)-H2O-H', 'role': 'headgroup_lpg'},
        ]
    },
    'PS': {
        'pos': [
            {'name': 'NL[Serine]', 'nl_mass': 87.0320, 'role': 'headgroup_nl'},
            {'name': 'NL[Serine+H2O]', 'nl_mass': 105.0426, 'role': 'headgroup_nl'},
            {'name': 'NL[Phosphoserine]', 'nl_mass': 185.0089, 'role': 'headgroup_nl'},
            {'name': 'NL[PS]', 'nl_mass': 185.0089, 'role': 'headgroup_nl'},
            {'name': 'Phosphoserine', 'mz': 186.0167, 'role': 'headgroup'},
            {'name': 'Serine-P', 'mz': 186.0167, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'NL[Serine]', 'nl_mass': 87.0320, 'role': 'headgroup_nl'},
            {'name': 'NL[Serine+H2O]', 'nl_mass': 105.0426, 'role': 'headgroup_nl'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
            {'name': 'C3H8NO6P-H', 'mz': 184.0016, 'role': 'headgroup'},
            {'name': 'NL[PS]', 'nl_mass': 87.0320, 'role': 'headgroup_nl'},
            {'name': 'LPS(R1)-H', 'role': 'headgroup_lps'},
            {'name': 'LPS(R2)-H', 'role': 'headgroup_lps'},
            {'name': 'LPS(R1)-H2O-H', 'role': 'headgroup_lps'},
            {'name': 'LPS(R2)-H2O-H', 'role': 'headgroup_lps'},
            {'name': 'M-SERINE+H2O-H', 'role': 'headgroup_nl'},
        ]
    },
    'PI': {
        'pos': [
            {'name': 'NL[Inositol-P]', 'nl_mass': 260.0297, 'role': 'headgroup_nl'},
            {'name': 'NL[Inositol-P+NH3]', 'nl_mass': 277.0562, 'role': 'headgroup_nl'},
            {'name': 'NL[Inositol-P+H2O]', 'nl_mass': 278.0403, 'role': 'headgroup_nl'},
            {'name': 'NL[Inositol]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'NL[Inositol+H2O]', 'nl_mass': 180.0634, 'role': 'headgroup_nl'},
            {'name': 'C6H13O9P+H', 'mz': 261.0375, 'role': 'headgroup'},
            {'name': 'C6H11O8P+H', 'mz': 243.0270, 'role': 'headgroup'},
            {'name': 'Inositol-H2O+H', 'mz': 163.0606, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'Inositol-P-H2O', 'mz': 223.0013, 'role': 'headgroup'},
            {'name': 'Inositol-P', 'mz': 241.0118, 'role': 'headgroup'},
            {'name': 'GP-Inositol-H2O', 'mz': 297.0376, 'role': 'headgroup'},
            {'name': 'GP-Inositol', 'mz': 315.0481, 'role': 'headgroup'},
            {'name': 'C6H11O8P', 'mz': 242.0191, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
            {'name': 'NL[Inositol]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'LPI(R1)-H', 'role': 'headgroup_lpi'},
            {'name': 'LPI(R2)-H', 'role': 'headgroup_lpi'},
            {'name': 'LPI(R1)-H2O-H', 'role': 'headgroup_lpi'},
            {'name': 'LPI(R2)-H2O-H', 'role': 'headgroup_lpi'},
        ]
    },
    'PA': {
        'pos': [
            {'name': 'NL[H3PO4]', 'nl_mass': 97.9769, 'role': 'headgroup_nl'},
            {'name': 'NL[H3PO4+H2O]', 'nl_mass': 115.9875, 'role': 'headgroup_nl'},
            {'name': 'C3H7O5P+H', 'mz': 155.0110, 'role': 'headgroup'},
            {'name': 'C3H6O5P+Na', 'mz': 176.9924, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
            {'name': 'C3H6O5P', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'LPA(R1)-H', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R2)-H', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R1)-H2O-H', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R2)-H2O-H', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R1)-H3O', 'role': 'headgroup_lpa'},
            {'name': 'LPA(R2)-H3O', 'role': 'headgroup_lpa'},
        ]
    },
    'CL': {
        'neg': [
            {'name': 'PA-fragment', 'role': 'backbone'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
            {'name': 'C3H6O5P', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'LPC': {
        'pos': [
            {'name': 'Phosphocholine', 'mz': 184.0739, 'role': 'headgroup'},
            {'name': 'C2H4O4P+Na', 'mz': 146.9819, 'role': 'headgroup'},
            {'name': 'NL[N(CH3)3]', 'nl_mass': 59.0734, 'role': 'headgroup_nl'},
            {'name': 'NL[Phosphocholine]', 'nl_mass': 183.0660, 'role': 'headgroup_nl'},
            {'name': 'C5H12N', 'mz': 86.0964, 'role': 'secondary'},
            {'name': 'C5H14NO', 'mz': 104.1070, 'role': 'backbone'},
            {'name': 'C2H6O4P', 'mz': 125.0000, 'role': 'secondary'},
            {'name': 'C5H15NO4P+Na-H', 'mz': 206.0558, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'NL[CH3COOCH3]', 'nl_mass': 74.0368, 'role': 'headgroup_nl'},
            {'name': 'NL[HCOOCH3]', 'nl_mass': 60.0211, 'role': 'headgroup_nl'},
            {'name': 'C4H11NO4P', 'mz': 168.0426, 'role': 'headgroup'},
            {'name': 'C5H14NO4P-CH3', 'mz': 224.0688, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
        ]
    },
    'LPE': {
        'pos': [
            {'name': 'NL[PE]', 'nl_mass': 141.0190, 'role': 'headgroup_nl'},
            {'name': 'C2H8NO4P+H', 'mz': 142.0264, 'role': 'headgroup'},
            {'name': 'NH3(CH2)2OH', 'mz': 62.0600, 'role': 'headgroup'},
            {'name': '(P-ETR)+Na', 'mz': 164.0083, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'PH(ETHANOLAMINE)-H', 'mz': 140.0118, 'role': 'headgroup'},
            {'name': 'M-FA1-FA2+H2O-H', 'mz': 196.0375, 'role': 'backbone'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'NL[PE]', 'nl_mass': 141.0190, 'role': 'headgroup_nl'},
        ]
    },
    'LPG': {
        'pos': [
            {'name': 'NL[Glycerol]', 'nl_mass': 74.0368, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol+H2O]', 'nl_mass': 92.0473, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol+NH3]', 'nl_mass': 91.0633, 'role': 'headgroup_nl'},
            {'name': 'NL[C3H9O6P]', 'nl_mass': 172.0137, 'role': 'headgroup_nl'},
            {'name': 'C3H9O6P+H', 'mz': 173.0210, 'role': 'headgroup'},
            {'name': 'C3H8O6P+Na', 'mz': 195.0030, 'role': 'headgroup_na'},
            {'name': 'C3H6O5P+Na', 'mz': 176.9924, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'GP-H2O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'GP-H', 'mz': 171.0064, 'role': 'headgroup'},
            {'name': 'GP+C3H6O2-H', 'mz': 227.0326, 'role': 'headgroup'},
            {'name': 'NL[Glycerol]', 'nl_mass': 74.0368, 'role': 'headgroup_nl'},
            {'name': 'NL[Glycerol+H2O]', 'nl_mass': 92.0473, 'role': 'headgroup_nl'},
            {'name': 'C3H6O5P', 'mz': 153.9958, 'role': 'headgroup'},
        ]
    },
    'LPS': {
        'pos': [
            {'name': 'NL[Serine]', 'nl_mass': 87.0320, 'role': 'headgroup_nl'},
            {'name': 'NL[Serine+H2O]', 'nl_mass': 105.0426, 'role': 'headgroup_nl'},
            {'name': 'NL[Phosphoserine]', 'nl_mass': 185.0089, 'role': 'headgroup_nl'},
            {'name': 'Phosphoserine', 'mz': 186.0167, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'NL[Serine]', 'nl_mass': 87.0320, 'role': 'headgroup_nl'},
            {'name': 'NL[Serine+H2O]', 'nl_mass': 105.0426, 'role': 'headgroup_nl'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'C3H8NO6P-H', 'mz': 184.0016, 'role': 'headgroup'},
        ]
    },
    'LPI': {
        'pos': [
            {'name': 'NL[Inositol-P]', 'nl_mass': 260.0297, 'role': 'headgroup_nl'},
            {'name': 'NL[Inositol-P+NH3]', 'nl_mass': 277.0562, 'role': 'headgroup_nl'},
            {'name': 'NL[Inositol-P+H2O]', 'nl_mass': 278.0403, 'role': 'headgroup_nl'},
            {'name': 'NL[Inositol]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'C6H13O9P+H', 'mz': 261.0375, 'role': 'headgroup'},
            {'name': 'C6H11O8P+H', 'mz': 243.0270, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'Inositol-P-H2O', 'mz': 223.0013, 'role': 'headgroup'},
            {'name': 'Inositol-P', 'mz': 241.0118, 'role': 'headgroup'},
            {'name': 'GP-Inositol-H2O', 'mz': 297.0376, 'role': 'headgroup'},
            {'name': 'GP-Inositol', 'mz': 315.0481, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'LPA': {
        'pos': [
            {'name': 'NL[H3PO4]', 'nl_mass': 97.9769, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
        ]
    },
    'TG': {
        'pos': [
            {'name': 'NL[NH3]', 'nl_mass': 17.0265, 'role': 'adduct_nl'},
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'adduct_nl'},
        ]
    },
    'DG': {
        'pos': [
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'backbone_nl'},
        ],
        'neg': [
            {'name': 'Glycerol_core', 'mz': 57.0340, 'role': 'backbone'}
        ]
    },
    'MG': {
        'pos': [
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'backbone_nl'},
        ],
        'neg': [
            {'name': 'Glycerol_mono', 'mz': 74.0368, 'role': 'backbone'}
        ]
    },
    'MGDG': {
        'pos': [
            {'name': 'NL[NH3+Gal]', 'nl_mass': 179.0793, 'role': 'headgroup_nl'},
            {'name': 'NL[NH3+Gal+H2O]', 'nl_mass': 197.0899, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal+H2O]', 'nl_mass': 180.0634, 'role': 'headgroup_nl'},
            {'name': '[Hex]OCC=C+Na', 'mz': 243.0845, 'role': 'headgroup_na'},
            {'name': 'Gal+H-H2O', 'mz': 163.0607, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'Gal-H2O-H', 'mz': 219.0869, 'role': 'headgroup'},
            {'name': 'Gal-H', 'mz': 235.0818, 'role': 'headgroup'},
            {'name': 'NL[Gal]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal+H2O]', 'nl_mass': 180.0634, 'role': 'headgroup_nl'},
        ]
    },
    'DGDG': {
        'pos': [
            {'name': 'NL[NH3+Gal-Gal]', 'nl_mass': 341.1321, 'role': 'headgroup_nl'},
            {'name': 'NL[NH3+Gal-Gal+H2O]', 'nl_mass': 359.1428, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal-Gal]', 'nl_mass': 324.1056, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal-Gal+H2O]', 'nl_mass': 342.1162, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': '[Hex]OCC=C+Na', 'mz': 243.0845, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'Gal-Gal-H', 'mz': 341.1084, 'role': 'headgroup'},
            {'name': 'Gal-Gal-H2O-H', 'mz': 323.0978, 'role': 'headgroup'},
            {'name': 'NL[Gal-Gal]', 'nl_mass': 324.1056, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal-Gal+H2O]', 'nl_mass': 342.1162, 'role': 'headgroup_nl'},
        ]
    },
    'DGMG': {
        'pos': [
            {'name': 'NL[NH3+Gal-Gal]', 'nl_mass': 341.1321, 'role': 'headgroup_nl'},
            {'name': 'NL[NH3+Gal-Gal+H2O]', 'nl_mass': 359.1428, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal-Gal]', 'nl_mass': 324.1056, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal-Gal+H2O]', 'nl_mass': 342.1162, 'role': 'headgroup_nl'},
            {'name': 'NL[Gal]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': '[Hex]OCC=C+Na', 'mz': 243.0845, 'role': 'headgroup_na'},
        ],
        'neg': [
            {'name': 'Gal-Gal-H', 'mz': 341.1084, 'role': 'headgroup'},
            {'name': 'Gal-Gal-H2O-H', 'mz': 323.0978, 'role': 'headgroup'},
            {'name': 'Gal-H', 'mz': 235.0818, 'role': 'headgroup'},
            {'name': 'NL[Gal-Gal]', 'nl_mass': 324.1056, 'role': 'headgroup_nl'},
        ]
    },
    'SQDG': {
        'pos': [
            {'name': 'NL[NH3+Sulfoquinovose]', 'nl_mass': 261.0518, 'role': 'headgroup_nl'},
            {'name': 'NL[NH3+SQ+H2O]', 'nl_mass': 279.0624, 'role': 'headgroup_nl'},
            {'name': 'NL[Sulfoquinovose]', 'nl_mass': 244.0253, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'Sulfoquinovose-H', 'mz': 225.0069, 'role': 'headgroup'},
            {'name': 'C3H5O5S', 'mz': 152.9858, 'role': 'headgroup'},
            {'name': 'HSO4', 'mz': 96.9601, 'role': 'headgroup'},
            {'name': 'SO3', 'mz': 79.9568, 'role': 'headgroup'},
            {'name': 'NL[Sulfoquinovose]', 'nl_mass': 244.0253, 'role': 'headgroup_nl'},
        ]
    },
    'MGMG': {
        'pos': [
            {'name': 'NL[NH3+Gal]', 'nl_mass': 179.0793, 'role': 'headgroup_nl'},
            {'name': 'Gal+H-H2O', 'mz': 163.0607, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'Gal-H2O-H', 'mz': 219.0869, 'role': 'headgroup'},
            {'name': 'Gal-H', 'mz': 235.0818, 'role': 'headgroup'},
        ]
    },
    'SQMG': {
        'pos': [
            {'name': 'NL[NH3+Sulfoquinovose]', 'nl_mass': 261.0518, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'Sulfoquinovose-H', 'mz': 225.0069, 'role': 'headgroup'},
            {'name': 'HSO4', 'mz': 96.9601, 'role': 'headgroup'},
            {'name': 'SO3', 'mz': 79.9568, 'role': 'headgroup'},
        ]
    },
    'DGTS': {
        'pos': [
            {'name': 'Betaine_core', 'mz': 236.1498, 'role': 'headgroup'},
            {'name': 'Betaine_loss', 'mz': 218.1392, 'role': 'headgroup'},
            {'name': 'C7H14NO2', 'mz': 144.1025, 'role': 'headgroup'},
        ]
    },
    'DGTA': {
        'pos': [
            {'name': 'Betaine_core', 'mz': 236.1498, 'role': 'headgroup'},
            {'name': 'Betaine_loss', 'mz': 218.1392, 'role': 'headgroup'},
            {'name': 'C7H14NO2', 'mz': 144.1025, 'role': 'headgroup'},
        ]
    },
    'DGCC': {
        'pos': [
            {'name': 'DGCC_core', 'mz': 278.1967, 'role': 'headgroup'},
            {'name': 'DGCC_loss', 'mz': 260.1862, 'role': 'headgroup'},
            {'name': 'DGCC_tail', 'mz': 104.1075, 'role': 'headgroup'},
        ]
    },
    'CE': {
        'pos': [
            {'name': 'Cholesteryl_ion', 'mz': 369.3516, 'role': 'headgroup'},
            {'name': 'Cholesterol_D7', 'mz': 376.3955, 'role': 'headgroup'},
        ]
    },
    'HexCer': {
        'pos': [
            {'name': 'NL[Hexose]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'Hexose-H2O', 'mz': 163.0607, 'role': 'headgroup'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 'd18:0-2H2O', 'mz': 266.2842, 'role': 'lcb'},
            {'name': 'd18:2-2H2O', 'mz': 262.2529, 'role': 'lcb'},
        ],
        'neg': [
            {'name': 'Hexose-H', 'mz': 179.0561, 'role': 'headgroup'},
            {'name': 'Hexose-H2O-H', 'mz': 161.0455, 'role': 'headgroup'},
            {'name': 'NL[Hexose]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
        ]
    },
    'Cer': {
        'pos': [
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 'd18:0-2H2O', 'mz': 266.2842, 'role': 'lcb'},
            {'name': 'd18:2-2H2O', 'mz': 262.2529, 'role': 'lcb'},
            {'name': 't18:0-2H2O', 'mz': 282.2791, 'role': 'lcb'},
        ],
        'neg': [
            {'name': 'M-H-H2CO', 'role': 'lcb_loss', 'nl_mass': 30.0106},
            {'name': 'M-H-H2O', 'role': 'dehydration', 'nl_mass': 18.0106},
        ]
    },
    'SM': {
        'pos': [
            {'name': 'Phosphocholine', 'mz': 184.0739, 'role': 'headgroup'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
        ],
        'neg': [
            {'name': 'M-CH3', 'role': 'demethylation', 'nl_mass': 15.0235},
            {'name': 'C4H11NO4P', 'mz': 168.0426, 'role': 'headgroup'},
        ]
    },
    'Sulfatides': {
        'neg': [
            {'name': 'HSO4', 'mz': 96.9596, 'role': 'headgroup'},
            {'name': 'SO3', 'mz': 79.9568, 'role': 'headgroup'},
            {'name': 'GalSO4-H2O-H', 'mz': 241.0019, 'role': 'headgroup'},
            {'name': 'GalSO4-H', 'mz': 259.0124, 'role': 'headgroup'},
            {'name': 'NL[GalSO4]', 'nl_mass': 242.0096, 'role': 'headgroup_nl'},
        ],
        'pos': [
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
        ]
    },
    'Gangliosides': {
        'neg': [
            {'name': 'Neu5Ac-H2O-H', 'mz': 290.0878, 'role': 'headgroup'},
            {'name': 'Neu5Ac-2H2O-H', 'mz': 272.0772, 'role': 'headgroup'},
            {'name': 'Neu5Ac-H', 'mz': 308.0984, 'role': 'headgroup'},
            {'name': 'NL[Neu5Ac]', 'nl_mass': 291.0954, 'role': 'headgroup_nl'},
        ],
        'pos': [
            {'name': 'Neu5Ac-H2O+H', 'mz': 292.1027, 'role': 'headgroup'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
        ]
    },
    'LDGTS': {
        'pos': [
            {'name': 'Betaine_core', 'mz': 236.1498, 'role': 'headgroup'},
            {'name': 'Betaine_loss', 'mz': 218.1392, 'role': 'headgroup'},
            {'name': 'C7H14NO2', 'mz': 144.1025, 'role': 'headgroup'},
        ]
    },
    'LDGTA': {
        'pos': [
            {'name': 'Betaine_core', 'mz': 236.1498, 'role': 'headgroup'},
            {'name': 'Betaine_loss', 'mz': 218.1392, 'role': 'headgroup'},
            {'name': 'C7H14NO2', 'mz': 144.1025, 'role': 'headgroup'},
        ]
    },
    'LDGCC': {
        'pos': [
            {'name': 'DGCC_core', 'mz': 278.1967, 'role': 'headgroup'},
            {'name': 'DGCC_loss', 'mz': 260.1862, 'role': 'headgroup'},
            {'name': 'DGCC_tail', 'mz': 104.1075, 'role': 'headgroup'},
        ]
    },
    'DGGA': {
        'neg': [
            {'name': 'GlcA-H', 'mz': 193.0354, 'role': 'headgroup'},
            {'name': 'GlcA-H2O-H', 'mz': 175.0248, 'role': 'headgroup'},
            {'name': 'C5H5O3', 'mz': 113.0239, 'role': 'headgroup'},
            {'name': 'NL[GlcA]', 'nl_mass': 176.0321, 'role': 'headgroup_nl'},
        ]
    },
    'ADGGA': {
        'neg': [
            {'name': 'GlcA-H', 'mz': 193.0354, 'role': 'headgroup'},
            {'name': 'GlcA-H2O-H', 'mz': 175.0248, 'role': 'headgroup'},
            {'name': 'C5H5O3', 'mz': 113.0239, 'role': 'headgroup'},
            {'name': 'NL[GlcA]', 'nl_mass': 176.0321, 'role': 'headgroup_nl'},
        ],
        'pos': [
            {'name': 'GlcA+H-H2O', 'mz': 177.0394, 'role': 'headgroup'},
        ]
    },
    'SMGDG': {
        'pos': [
            {'name': 'NL[NH3+Sulfoquinovose]', 'nl_mass': 261.0518, 'role': 'headgroup_nl'},
            {'name': 'NL[Sulfoquinovose]', 'nl_mass': 244.0253, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'Sulfoquinovose-H', 'mz': 225.0069, 'role': 'headgroup'},
            {'name': 'C3H5O5S', 'mz': 152.9858, 'role': 'headgroup'},
            {'name': 'HSO4', 'mz': 96.9601, 'role': 'headgroup'},
            {'name': 'SO3', 'mz': 79.9568, 'role': 'headgroup'},
            {'name': 'NL[Sulfoquinovose]', 'nl_mass': 244.0253, 'role': 'headgroup_nl'},
        ]
    },
    'EtherSMGDG': {
        'pos': [
            {'name': 'NL[NH3+Sulfoquinovose]', 'nl_mass': 261.0518, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'Sulfoquinovose-H', 'mz': 225.0069, 'role': 'headgroup'},
            {'name': 'HSO4', 'mz': 96.9601, 'role': 'headgroup'},
            {'name': 'SO3', 'mz': 79.9568, 'role': 'headgroup'},
        ]
    },
    'BisMePE': {
        'pos': [
            {'name': 'NL[BisMePE]', 'nl_mass': 169.0501, 'role': 'headgroup_nl'},
            {'name': 'BisMePE-Head+H', 'mz': 170.0582, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'BisMePE-Head-H', 'mz': 168.0426, 'role': 'headgroup'},
            {'name': 'NL[BisMePE]', 'nl_mass': 169.0501, 'role': 'headgroup_nl'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'BisMePA': {
        'pos': [
            {'name': 'NL[BisMePA]', 'nl_mass': 126.0082, 'role': 'headgroup_nl'},
            {'name': 'NL[BisMePA,+NH4]', 'nl_mass': 141.0191, 'role': 'headgroup_nl'},
            {'name': 'C2H8O4P+H', 'mz': 127.0155, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'C2H6O4P', 'mz': 125.0009, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
        ]
    },
    'BiotinylPE': {
        'pos': [
            {'name': 'Biotin-OH', 'mz': 227.0849, 'role': 'headgroup'},
            {'name': 'Biotin+H', 'mz': 245.0954, 'role': 'headgroup'},
            {'name': 'C10H15N2O2S-HNCH2CH2', 'mz': 270.1271, 'role': 'headgroup'},
            {'name': 'C10H15N2O2S-HNCH2CH2OH3PO3', 'mz': 368.1039, 'role': 'headgroup'},
            {'name': 'NL[Biotinyl-PE]', 'nl_mass': 367.0961, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'Biotin-H', 'mz': 243.0809, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
        ]
    },
    'PEth': {
        'pos': [
            {'name': 'NL[PEth]', 'nl_mass': 126.0082, 'role': 'headgroup_nl'},
            {'name': 'C2H8O4P', 'mz': 127.0155, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'C2H6O4P', 'mz': 125.0009, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
        ]
    },
    'LPEth': {
        'pos': [
            {'name': 'NL[PEth]', 'nl_mass': 126.0082, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'C2H6O4P', 'mz': 125.0009, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'PMe': {
        'pos': [
            {'name': 'NL[PMe]', 'nl_mass': 111.9926, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'C1H4O4P', 'mz': 110.9853, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'LPMe': {
        'neg': [
            {'name': 'C1H4O4P', 'mz': 110.9853, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'LNAPE': {
        'pos': [
            {'name': 'NL[PE]', 'nl_mass': 141.0190, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'PH(ETHANOLAMINE)-H', 'mz': 140.0118, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'OxPE': {
        'pos': [
            {'name': 'NL[PE]', 'nl_mass': 141.0190, 'role': 'headgroup_nl'},
            {'name': 'C2H8NO4P+H', 'mz': 142.0264, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'PH(ETHANOLAMINE)-H', 'mz': 140.0118, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'EtherOxPE': {
        'pos': [
            {'name': 'NL[PE]', 'nl_mass': 141.0190, 'role': 'headgroup_nl'},
        ],
        'neg': [
            {'name': 'PH(ETHANOLAMINE)-H', 'mz': 140.0118, 'role': 'headgroup'},
            {'name': 'GP-H3O', 'mz': 152.9958, 'role': 'backbone'},
        ]
    },
    'DAP': {
        'pos': [
            {'name': 'Phthalate_anhydride', 'mz': 149.0233, 'role': 'headgroup'},
            {'name': 'Phthalate_acid', 'mz': 167.0339, 'role': 'headgroup'},
            {'name': 'Phthalate_acid_Na', 'mz': 189.0158, 'role': 'headgroup'},
            {'name': 'Tropylium_benzyl', 'mz': 91.0548, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'Phthalate_anion', 'mz': 165.0193, 'role': 'headgroup'},
        ]
    }
}


def calc_fa_exact_mass(c: int, db: int, prefix: str = '') -> float:
    """Calculate monoisotopic neutral mass of fatty acyl / alkyl / alkenyl chain."""
    if prefix in ('O-', 'e'):  # Alkyl ether
        return c * MASS_C + (2 * c - 2 * db + 2) * MASS_H + MASS_O
    elif prefix in ('P-', 'p'):  # Alkenyl ether (plasmalogen)
        return c * MASS_C + (2 * c - 2 * db) * MASS_H + MASS_O
    else:  # Standard ester acyl chain
        return c * MASS_C + (2 * c - 2 * db) * MASS_H + 2 * MASS_O


def calc_carboxylate_mz(c: int, db: int) -> float:
    """Calculate m/z of [FA - H]- carboxylate anion."""
    return calc_fa_exact_mass(c, db, '') - MASS_H


def calc_acylium_mz(c: int, db: int) -> float:
    """Calculate m/z of [R-CO]+ acylium ion."""
    return c * MASS_C + (2 * c - 2 * db - 1) * MASS_H + MASS_O


def calc_dg_product_ion_mz(c1: int, db1: int, c2: int, db2: int, p1: str = '', p2: str = '') -> float:
    """Calculate m/z of protonated diacylglycerol fragment ion [DG]+ = [M+H - FA - H2O]+."""
    fa1 = calc_fa_exact_mass(c1, db1, p1)
    fa2 = calc_fa_exact_mass(c2, db2, p2)
    return fa1 + fa2 + MASS_C3H3


def calc_dg_sodiated_ion_mz(c1: int, db1: int, c2: int, db2: int, p1: str = '', p2: str = '') -> float:
    """Calculate m/z of sodiated diacylglycerol fragment ion [DG+Na]+ = [M+Na - FA]+."""
    fa1 = calc_fa_exact_mass(c1, db1, p1)
    fa2 = calc_fa_exact_mass(c2, db2, p2)
    return fa1 + fa2 + MASS_C3H2 + MASS_NA


def calc_mg_product_ion_mz(c: int, db: int, p: str = '') -> float:
    """Calculate m/z of monoacylglycerol fragment ion [MG-H2O+H]+ = FA + C3H5O."""
    fa = calc_fa_exact_mass(c, db, p)
    return fa + MASS_C3H4O + MASS_H


def calc_mg_sodiated_ion_mz(c: int, db: int, p: str = '') -> float:
    """Calculate m/z of sodiated monoacylglycerol fragment ion [MG-H2O+Na]+."""
    fa = calc_fa_exact_mass(c, db, p)
    return fa + MASS_C3H4O + MASS_NA


def parse_chain_string(chain_str: str) -> Tuple[str, int, int]:
    """Parse '18:1', 'P-18:0', 'O-16:0', 'd18:1', '8,9-EET', '9-OxoODE' into (prefix, c, db)."""
    if not chain_str:
        return '', 0, 0
    s = str(chain_str).strip()
    prefix = ''
    if s.startswith(('O-', 'P-', 'd', 't', 'm', 'h')):
        m = re.match(r'^([A-Za-z]+[-]?)(.*)', s)
        if m:
            prefix, s_inner = m.group(1), m.group(2)
        else:
            s_inner = s
    else:
        s_inner = s
    m_cdb = re.search(r'(\d+):(\d+)', s_inner)
    if m_cdb:
        return prefix, int(m_cdb.group(1)), int(m_cdb.group(2))
    try:
        from subkey_chemistry_db import lookup_subkey_chemistry
    except ImportError:
        try:
            from .subkey_chemistry_db import lookup_subkey_chemistry
        except ImportError:
            try:
                from lipid_agent.analysis.subkey_chemistry_db import lookup_subkey_chemistry
            except ImportError:
                lookup_subkey_chemistry = None
    if lookup_subkey_chemistry is not None:
        info = lookup_subkey_chemistry(s) or lookup_subkey_chemistry(s_inner)
        if info is not None:
            p_lk, c_lk, db_lk, _ = info
            return p_lk or prefix, c_lk, db_lk
    return prefix, 0, 0


def detect_carboxylate_anions(peaks: List[List[float]], tol_ppm: float = 25.0, tol_da: float = 0.08) -> Dict[str, Dict[str, Any]]:
    """Scan spectrum for carboxylate anions [FA - H]- (C2 to C38, DB 0 to 12)."""
    detected = {}
    is_hrms = any(len(str(p[0]).split('.')[-1]) >= 3 for p in peaks[:10]) if peaks else True
    for mz, inten in peaks:
        for c in range(2, 38):
            for db in range(0, min(12, c // 2 + 1)):
                theo_mz = calc_carboxylate_mz(c, db)
                diff = abs(mz - theo_mz)
                ppm = diff / theo_mz * 1e6
                eff_tol = min(tol_da, max(0.015, theo_mz * tol_ppm * 1e-6)) if is_hrms else tol_da
                if ppm <= tol_ppm or diff <= eff_tol:
                    fa_key = f"{c}:{db}"
                    if fa_key not in detected or inten > detected[fa_key]['intensity']:
                        detected[fa_key] = {
                            'chain': fa_key,
                            'mz': mz,
                            'theoretical_mz': theo_mz,
                            'intensity': inten,
                            'ppm_error': (mz - theo_mz) / theo_mz * 1e6
                        }
    return detected


def extract_candidate_chains(candidate: Dict[str, Any]) -> List[str]:
    """Extract list of fatty acyl chains from candidate object."""
    c_name = candidate.get('name', '')
    key_id = candidate.get('class_keyID', '') or c_name
    vars_sub = candidate.get('variables_sub_key') or (candidate.get('details') or {}).get('variables_sub_key') or candidate.get('chain_bindings') or {}

    try:
        from subkey_chemistry_db import lookup_subkey_chemistry
    except ImportError:
        try:
            from .subkey_chemistry_db import lookup_subkey_chemistry
        except ImportError:
            try:
                from lipid_agent.analysis.subkey_chemistry_db import lookup_subkey_chemistry
            except ImportError:
                lookup_subkey_chemistry = None

    def _is_valid_chain(val_str: str) -> bool:
        if not val_str:
            return False
        if ':' in val_str:
            return True
        if lookup_subkey_chemistry is not None:
            return lookup_subkey_chemistry(val_str) is not None
        return False

    # 1. Direct variables
    if vars_sub:
        chains = [str(vars_sub[k]).strip() for k in sorted(vars_sub.keys()) if k.startswith('R') and _is_valid_chain(str(vars_sub[k]).strip())]
        if chains:
            return chains

    # 2. Extract from parenthesized format: e.g. (16:0/18:1), (19:4_19:0COOH), (18:1;O), (16:0), (13:0/30:0/89-DiHETE)
    for s in (key_id, c_name):
        if not s:
            continue
        m = re.search(r'\((.*?)\)', s)
        if m:
            inside = m.group(1)
            parts = re.split(r'[/_]', inside)
            extracted = []
            for p in parts:
                p_clean = p.strip()
                cm = re.search(r'([O\-Pedth]*\d+:\d+[A-Za-z+]*)', p_clean)
                if cm:
                    extracted.append(cm.group(1))
                elif _is_valid_chain(p_clean):
                    extracted.append(p_clean)
            if extracted:
                return extracted

    # 3. Fallback to all C:DB in string
    matches = re.findall(r'([O\-Pedth]*\d+:\d+[A-Za-z+]*)', key_id)
    if not matches:
        matches = re.findall(r'([O\-Pedth]*\d+:\d+[A-Za-z+]*)', c_name)
    return matches



def is_chain_detected(
    ch_str: str,
    detected_fas: Dict[str, Any],
    matched_details: List[Dict[str, Any]],
    base_intensity: float = 1000.0,
    polarity: str = 'positive',
    used_peak_indices: Optional[Set[int]] = None,
    tol_ppm: float = 20.0
) -> Tuple[bool, Optional[Dict[str, Any]]]:
    """Verify if a specific chain (e.g. 18:1, 22:6, 4:0) is physically detected in the spectrum."""
    prefix, c, db = parse_chain_string(ch_str)
    if c == 0:
        return False, None
    fa_k = f"{c}:{db}"
    base_i = max(100.0, float(base_intensity or 1000.0))
    if fa_k in detected_fas:
        f_info = dict(detected_fas[fa_k])
        f_int = float(f_info.get('intensity', 100.0) or 100.0)
        rel_i = f_int / base_i
        sqrt_rel = math.sqrt(max(0.0, rel_i))
        f_info['rel_intensity'] = rel_i
        f_info['confidence'] = min(1.0, sqrt_rel / 0.20)
        return True, f_info

    theo_neg = calc_carboxylate_mz(c, db)
    theo_mg_pos = calc_mg_product_ion_mz(c, db)
    theo_acylium = calc_acylium_mz(c, db)

    for m in matched_details:
        pk_idx = m.get('peak_index')
        if used_peak_indices is not None and pk_idx is not None and pk_idx in used_peak_indices:
            continue

        obs_mz = m.get('observed_mz')
        pk = str(m.get('product_key', ''))
        m_inten = float(m.get('intensity', 0.0) or 0.0)
        rel_i = m_inten / base_i
        # Noise filter: fragments below 30 counts or negligible baseline noise (< 0.2% of base peak) cannot justify chain claims
        if m_inten < 30.0 or rel_i < 0.002:
            continue

        sqrt_rel = math.sqrt(max(0.0, rel_i))
        conf = min(1.0, sqrt_rel / 0.20)

        # Negative mode carboxylate match (STRICTLY negative polarity with high-resolution ppm)
        if polarity == 'negative' and obs_mz:
            ppm_neg = abs(obs_mz - theo_neg) / theo_neg * 1e6
            if ppm_neg <= tol_ppm or abs(obs_mz - theo_neg) <= 0.015:
                if used_peak_indices is not None and pk_idx is not None:
                    used_peak_indices.add(pk_idx)
                return True, {
                    'chain': fa_k,
                    'mz': obs_mz,
                    'theoretical_mz': theo_neg,
                    'intensity': m_inten,
                    'rel_intensity': rel_i,
                    'confidence': conf,
                    'ppm_error': (obs_mz - theo_neg) / theo_neg * 1e6
                }

        # Positive mode monoacyl or acylium match (STRICTLY positive polarity with high-resolution ppm)
        if polarity == 'positive' and obs_mz:
            ppm_mg = abs(obs_mz - theo_mg_pos) / theo_mg_pos * 1e6
            ppm_acyl = abs(obs_mz - theo_acylium) / theo_acylium * 1e6
            if (ppm_mg <= tol_ppm or abs(obs_mz - theo_mg_pos) <= 0.015) or (ppm_acyl <= tol_ppm or abs(obs_mz - theo_acylium) <= 0.015):
                best_theo = theo_mg_pos if abs(obs_mz - theo_mg_pos) <= abs(obs_mz - theo_acylium) else theo_acylium
                if used_peak_indices is not None and pk_idx is not None:
                    used_peak_indices.add(pk_idx)
                return True, {
                    'chain': fa_k,
                    'mz': obs_mz,
                    'theoretical_mz': best_theo,
                    'intensity': m_inten,
                    'rel_intensity': rel_i,
                    'confidence': conf,
                    'ppm_error': (obs_mz - best_theo) / best_theo * 1e6
                }

        # Product key or name annotation from engine
        if fa_k in pk or (pk in ('MG(R1)-OH', 'MG(R2)-OH', 'MG(R)-OH', 'R1', 'R2') and m.get('chain') == fa_k):
            if used_peak_indices is not None and pk_idx is not None:
                used_peak_indices.add(pk_idx)
            return True, {
                'chain': fa_k,
                'mz': obs_mz or (theo_mg_pos if polarity == 'positive' else theo_neg),
                'theoretical_mz': (theo_mg_pos if polarity == 'positive' else theo_neg),
                'intensity': m_inten,
                'rel_intensity': rel_i,
                'confidence': conf,
                'ppm_error': 0.0
            }

    return False, None

def detect_headgroup_evidence(
    spectrum: Dict[str, Any],
    candidate: Dict[str, Any],
    class_key: str,
    adduct: str,
    polarity: str,
    tol_ppm: float = 25.0,
    tol_da: float = 0.05
) -> Tuple[bool, bool, List[str], Set[int]]:
    """
    Detect headgroup diagnostic evidence in spectrum or matched products.
    Returns: (has_headgroup, has_backbone, evidence_list, matched_hg_indices)
    """
    peaks = spectrum.get('peaks', [])
    prec_mz = float(spectrum.get('precursor_mz') or spectrum.get('precursorMz') or candidate.get('precursor_mz') or candidate.get('precursor_theoretical_mz') or 0.0)
    matched_details = candidate.get('details', {}).get('matched', [])
    matched_pkeys = {m.get('product_key', '') for m in matched_details if m.get('product_key')}

    has_hg = False
    has_bb = False
    evidence_list = []
    matched_hg_indices = set()

    diag_info = CLASS_DIAGNOSTICS.get(class_key, {}).get('pos' if polarity == 'positive' else 'neg', [])

    # 1. Direct matched product keys from candidate details
    for d in diag_info:
        target_name = d['name']
        role = d.get('role', '')
        # Prevent false matching of secondary chain fragments like 'R2-H-CO2_M-CH3' as intact headgroup
        if target_name in ('M-CH3', 'NL[CH3]'):
            matched = any(k.strip().lower() in ('m-ch3', '[m-ch3]-', 'm-ch3_lv3', 'm-ch3-h', 'nl[ch3]') for k in matched_pkeys)
        elif target_name == 'GP-H':
            # Strictly distinguish PG phosphoglycerol headgroup GP-H (171.0064) from common glycerophosphate backbone GP-H3O (152.9958)
            matched = any(k.strip().lower() in ('gp-h', '[gp-h]-', 'gp-h_lv1', 'gp-h_lv2', 'gp-h_lv3') for k in matched_pkeys)
        elif 'n(ch3)3' in target_name.lower():
            # Strictly match intact neutral loss of trimethylamine, not chain loss like M+Na-N(CH3)3-R1
            matched = any(k.strip().lower() in ('nl[n(ch3)3]', 'm+na-n(ch3)3', 'm+h-n(ch3)3') or ('n(ch3)3' in k.lower() and not any(x in k.lower() for x in ('-r1', '-r2', '-fa', '-sn'))) for k in matched_pkeys)
        elif target_name in ('NL[R1]', 'NL[R2]', 'LPG(R1)-H', 'LPG(R2)-H', 'LPG(R1)-H2O-H', 'LPG(R2)-H2O-H'):
            matched = any(target_name.lower() in k.lower() or target_name.replace('-', '_').lower() in k.lower() for k in matched_pkeys)
        else:
            base_target = target_name.rstrip(']').lower()
            matched = any(target_name.lower() in k.lower() or (len(base_target) >= 4 and base_target in k.lower()) for k in matched_pkeys)
        if matched:
            is_sodiated = ('+na' in (adduct or '').lower() or '[m+na]+' in (adduct or '').lower())
            if is_sodiated and target_name in ('Phosphocholine', '(P-Cho)+H'):
                # Sodiated PC/LPC/SM cannot claim protonated phosphocholine as its diagnostic headgroup
                pass
            else:
                if role.startswith('headgroup'):
                    has_hg = True
                elif role == 'backbone':
                    has_bb = True
            evidence_list.append(f"Matched product: {target_name} ({role})")

    # Determine resolution regime: allow slight instrument calibration drift (Orbitrap/Q-TOF, tol_da <= 0.05)
    is_hrms = any(len(str(p[0]).split('.')[-1]) >= 3 for p in peaks[:5])
    eff_tol_da = max(tol_da, 0.05) if is_hrms else max(tol_da, 0.50)
    eff_tol_ppm = min(tol_ppm, 35.0) if is_hrms else max(tol_ppm, 500.0)

    base_i = float(spectrum.get('base_peak_intensity') or (max((p[1] for p in peaks), default=1000.0) if peaks else 1000.0))
    min_valid_inten = max(100.0, 0.005 * base_i)

    # 2. Positive / Negative Mode Neutral Loss (e.g. PE NL 141.0190, PS NL 87.0320, PG NL 74.0368 / 92.0473, PC NL 74.0368 / 60.0211)
    for d in diag_info:
        role = d.get('role', '')
        if 'nl_mass' in d and prec_mz > d['nl_mass']:
            # For adduct-specific neutral losses:
            if d['name'] == 'NL[CH3COOCH3]' and not any(x in (adduct or '').lower() for x in ('ch3coo', 'acetate', 'hac')):
                continue
            if d['name'] == 'NL[HCOOCH3]' and not any(x in (adduct or '').lower() for x in ('hcoo', 'formate', 'fa')):
                continue
            target_mz = prec_mz - d['nl_mass']
            for p_idx, (mz, inten) in enumerate(peaks):
                if inten < min_valid_inten:
                    continue
                diff = abs(mz - target_mz)
                ppm = diff / target_mz * 1e6
                if ppm <= eff_tol_ppm or diff <= eff_tol_da:
                    if role.startswith('headgroup'):
                        has_hg = True
                    matched_hg_indices.add(p_idx)
                    evidence_list.append(f"NL[{d['name']}]: observed {mz:.4f} (theo {target_mz:.4f}, inten {inten:.1f})")
                    break

        # 3. Reporter Ion (e.g. PC 184.0739, PE 140.0118, PC neg 168.0426 / 224.0688, etc.)
        if 'mz' in d:
            target_mz = d['mz']
            is_184 = abs(target_mz - 184.0739) <= 0.001 and polarity == 'positive'
            tol_mz_da = 0.085 if is_184 else eff_tol_da
            for p_idx, (mz, inten) in enumerate(peaks):
                diff = abs(mz - target_mz)
                ppm = diff / target_mz * 1e6
                if ppm <= eff_tol_ppm or diff <= tol_mz_da:
                    is_sodiated = ('+na' in (adduct or '').lower() or '[m+na]+' in (adduct or '').lower())
                    if role == 'headgroup_na':
                        if is_sodiated:
                            has_hg = True
                            matched_hg_indices.add(p_idx)
                    elif role.startswith('headgroup'):
                        # Physical First-Principle: 184.0739 is [C5H15NO4P]+, which is specifically the protonated [Headgroup+H]+.
                        # Sodiated precursor [M+Na]+ cannot produce [Headgroup+H]+ as a diagnostic ion (it requires 146.98 or NL 59).
                        if is_sodiated and d.get('name') == 'Phosphocholine':
                            pass
                        else:
                            has_hg = True
                            matched_hg_indices.add(p_idx)
                    elif role == 'backbone':
                        has_bb = True
                        matched_hg_indices.add(p_idx)
                    evidence_list.append(f"Reporter [{d['name']}]: observed {mz:.4f} (theo {target_mz:.4f}, inten {inten:.1f})")
                    break

    # 4. In negative mode, note demethylation adduct for PC/LPC:
    # MS-DIAL 5 Principle: [M-CH3]- is an adduct ionization mode, NOT a diagnostic headgroup reporter!
    # Authentic PC headgroup in negative CID strictly requires m/z 168.0426 or 224.0688.
    if polarity == 'negative' and class_key in ('PC', 'LPC'):
        if any(k.strip().lower() in ('m-ch3', '[m-ch3]-') for k in matched_pkeys):
            evidence_list.append("PC demethylation [M-CH3]- adduct detected (requires 168/224 for headgroup)")

    return has_hg, has_bb, evidence_list, matched_hg_indices


def verify_diacyl_mass_balance(
    prec_mz: float,
    class_key: str,
    r1_str: str,
    r2_str: str,
    adduct: str = '',
    polarity: str = 'negative',
    peaks: Optional[List[List[float]]] = None,
    tol_ppm: float = 25.0,
    tol_da: float = 0.03,
    candidate: Optional[Dict[str, Any]] = None
) -> Tuple[bool, float]:
    """
    Verify if R1 + R2 chemically and mathematically close the precursor mass for diacyl class_key.
    Precursor[M-H]- = [FA1-H]- + [FA2-H]- + Delta(class, adduct)
    """
    if prec_mz <= 0:
        return False, 999.0
    if candidate and candidate.get('precursor_theoretical_mz'):
        theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
        if theo_c > 0:
            diff = abs(prec_mz - theo_c)
            ppm = diff / prec_mz * 1e6
            if ppm <= tol_ppm or diff <= tol_da:
                return True, (prec_mz - theo_c) / prec_mz * 1e6

    p1, c1, db1 = parse_chain_string(r1_str)
    p2, c2, db2 = parse_chain_string(r2_str)
    if c1 == 0 or c2 == 0:
        return False, 999.0

    is_ether = (class_key in ('PE', 'EtherPE', 'PC', 'EtherPC', 'PG', 'EtherPG', 'PI', 'EtherPI', 'PS', 'EtherPS', 'PA', 'EtherPA')) and (p1 in ('O-', 'P-') or p2 in ('O-', 'P-'))
    if is_ether:
        eth_p, c_eth, db_eth = (p1, c1, db1) if p1 in ('O-', 'P-') else (p2, c2, db2)
        c_est, db_est = (c2, db2) if p1 in ('O-', 'P-') else (c1, db1)
        db_tot = db_eth + db_est
        if class_key in ('PC', 'EtherPC'):
            c_tot = c_eth + c_est + 8
            h_neutral = 2 * (c_eth + c_est) - 2 * db_tot + (18 if eth_p in ('O-', 'e') else 16)
            m_neutral = c_tot * MASS_C + h_neutral * MASS_H + 14.003074 + 7 * 15.99491462 + 30.973762
        else:
            c_tot = c_eth + c_est + 5
            h_neutral = 2 * (c_eth + c_est) - 2 * db_tot + (12 if eth_p in ('O-', 'e') else 10)
            m_neutral = c_tot * MASS_C + h_neutral * MASS_H + 14.003074 + 7 * 15.99491462 + 30.973762
        if polarity == 'negative':
            theo_prec = m_neutral - MASS_H
        else:
            theo_prec = m_neutral + (MASS_NA if '+na' in adduct.lower() else (MASS_NH4 if '+nh4' in adduct.lower() else MASS_H))

        diff = abs(prec_mz - theo_prec)
        ppm = diff / prec_mz * 1e6
        is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
        return is_closed, (prec_mz - theo_prec) / prec_mz * 1e6

    if polarity == 'negative':
        delta_class = None
        if class_key == 'PC':
            if adduct in ('+CH3COO', '[M+CH3COO]-', '[M+Hac-H]-'):
                delta_class = CLASS_BACKBONE_DELTA_NEG['PC_acetate']
            elif adduct in ('+HCOO', '[M+HCOO]-'):
                delta_class = CLASS_BACKBONE_DELTA_NEG['PC_formate']
            else:
                delta_class = CLASS_BACKBONE_DELTA_NEG['PC']
        else:
            delta_class = CLASS_BACKBONE_DELTA_NEG.get(class_key)

        if delta_class is None:
            return False, 999.0

        fa1_mz = calc_carboxylate_mz(c1, db1)
        fa2_mz = calc_carboxylate_mz(c2, db2)
        theo_prec = fa1_mz + fa2_mz + delta_class

        diff = abs(prec_mz - theo_prec)
        ppm = diff / prec_mz * 1e6
        is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
        return is_closed, (prec_mz - theo_prec) / prec_mz * 1e6

    elif polarity == 'positive':
        if peaks:
            nl_dict = {'PE': 141.0190, 'PS': 87.0320, 'PG': 74.0368}
            if class_key in nl_dict and prec_mz > nl_dict[class_key]:
                dag_mz = prec_mz - nl_dict[class_key]
                for mz, inten in peaks:
                    if abs(mz - dag_mz) <= tol_da or (abs(mz - dag_mz) / dag_mz * 1e6 <= tol_ppm):
                        return True, (prec_mz - (mz + nl_dict[class_key])) / prec_mz * 1e6

        _, c1, db1 = parse_chain_string(r1_str)
        _, c2, db2 = parse_chain_string(r2_str)
        if c1 == 0 or c2 == 0:
            return False, 999.0

        fa1_m = calc_fa_exact_mass(c1, db1)
        fa2_m = calc_fa_exact_mass(c2, db2)
        if class_key == 'PC':
            backbone_pos = 222.08951965
        elif class_key == 'PE':
            backbone_pos = 180.04256946
        elif class_key in ('PG', 'LBPA', 'BMP'):
            backbone_pos = 211.03714973
        elif class_key == 'PS':
            backbone_pos = 224.03239870
        elif class_key == 'PI':
            backbone_pos = 299.05319372
        elif class_key == 'PA':
            backbone_pos = 137.00037030
        else:
            return False, 999.0

        theo_prec = fa1_m + fa2_m + backbone_pos
        if '+na' in adduct.lower():
            theo_prec += (MASS_NA - MASS_H)
        elif '+nh4' in adduct.lower():
            theo_prec += (MASS_N + 4 * MASS_H - MASS_H)

        diff = abs(prec_mz - theo_prec)
        ppm = diff / prec_mz * 1e6
        is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
        return is_closed, (prec_mz - theo_prec) / prec_mz * 1e6

    return False, 999.0


def verify_lyso_mass_balance(
    prec_mz: float,
    class_key: str,
    r1_str: str,
    adduct: str = '',
    polarity: str = 'negative',
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 25.0,
    tol_da: float = 0.03
) -> Tuple[bool, float]:
    """Verify single chain mass balance for Lyso glycerophospholipids (LPA, LPE, LPC, LPG, LPS, LPI)."""
    # 1. Candidate theoretical mass fallback if within tolerance
    if candidate and candidate.get('precursor_theoretical_mz'):
        theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
        if theo_c > 0 and abs(prec_mz - theo_c) / prec_mz * 1e6 <= tol_ppm:
            return True, (prec_mz - theo_c) / prec_mz * 1e6

    prefix, c1, db1 = parse_chain_string(r1_str)
    if c1 == 0:
        return False, 999.0

    ck = class_key
    if ck == 'PC' and c1 <= 24:
        ck = 'LPC'
    elif ck == 'PE' and c1 <= 24:
        ck = 'LPE'
    elif ck == 'PG' and c1 <= 24:
        ck = 'LPG'
    elif ck == 'PI' and c1 <= 24:
        ck = 'LPI'
    elif ck == 'PS' and c1 <= 24:
        ck = 'LPS'
    elif ck == 'PA' and c1 <= 24:
        ck = 'LPA'

    adduct_l = adduct.lower()

    if polarity == 'negative':
        delta_class = None
        if ck == 'LPC':
            if any(x in adduct_l for x in ('ch3coo', 'acetate')):
                delta_class = LYSO_BACKBONE_DELTA_NEG['LPC_acetate']
            elif any(x in adduct_l for x in ('hcoo', 'formate')):
                delta_class = LYSO_BACKBONE_DELTA_NEG['LPC_formate']
            else:
                delta_class = LYSO_BACKBONE_DELTA_NEG['LPC']
        else:
            delta_class = LYSO_BACKBONE_DELTA_NEG.get(ck)

        if delta_class is None:
            return False, 999.0

        is_alkyl = prefix in ('O-', 'e') or (candidate and candidate.get('subclass_key') == 'monoalkyl')
        is_alkenyl = prefix in ('P-', 'p') or (candidate and candidate.get('subclass_key') == 'monoalkenyl')

        if is_alkyl:
            fa1_mz = calc_fa_exact_mass(c1, db1, prefix='O-') - MASS_H
        elif is_alkenyl:
            fa1_mz = calc_fa_exact_mass(c1, db1, prefix='P-') - MASS_H
        else:
            fa1_mz = calc_carboxylate_mz(c1, db1)

        theo_prec = fa1_mz + delta_class
        if prec_mz > 0:
            diff = abs(prec_mz - theo_prec)
            ppm = diff / prec_mz * 1e6
            is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
            return is_closed, (prec_mz - theo_prec) / prec_mz * 1e6
        elif candidate and candidate.get('precursor_ppm_error') is not None:
            ppm_err = abs(float(candidate['precursor_ppm_error']))
            return (ppm_err <= tol_ppm), float(candidate['precursor_ppm_error'])
        else:
            return False, 999.0

    elif polarity == 'positive':
        delta_class = None
        if '+na' in adduct_l:
            delta_class = LYSO_BACKBONE_DELTA_POS.get(f"{ck}_Na", LYSO_BACKBONE_DELTA_POS.get(ck))
        elif '+nh4' in adduct_l:
            delta_class = LYSO_BACKBONE_DELTA_POS.get(f"{ck}_NH4", LYSO_BACKBONE_DELTA_POS.get(ck))
        else:
            delta_class = LYSO_BACKBONE_DELTA_POS.get(f"{ck}_H", LYSO_BACKBONE_DELTA_POS.get(ck))

        if delta_class is None:
            return False, 999.0

        fa1_m = calc_fa_exact_mass(c1, db1, prefix=prefix)
        theo_prec = fa1_m + delta_class
        if prec_mz > 0:
            diff = abs(prec_mz - theo_prec)
            ppm = diff / prec_mz * 1e6
            is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
            return is_closed, (prec_mz - theo_prec) / prec_mz * 1e6
        elif candidate and candidate.get('precursor_ppm_error') is not None:
            ppm_err = abs(float(candidate['precursor_ppm_error']))
            return (ppm_err <= tol_ppm), float(candidate['precursor_ppm_error'])
        else:
            return False, 999.0

    return False, 999.0


def verify_cl_mass_balance(
    prec_mz: float,
    chains: List[str],
    charge: Optional[int] = -1,
    adduct: str = '',
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """Verify mass balance for Cardiolipin (CL: 4 chains, MLCL: 3 chains, DLCL: 2 chains)."""
    n_chains = len(chains)
    if n_chains not in (2, 3, 4):
        return False, 999.0

    adduct_l = adduct.lower()
    # In negative mode, if charge is not explicitly -2, [M-2H]2- is a physical charge conflict!
    if (charge is None or charge in (-1, 1)) and ('-2h' in adduct_l or '[m-2h]2-' in adduct_l):
        return False, 999.0

    fa_mzs = []
    for r in chains:
        _, c, db = parse_chain_string(r)
        if c == 0:
            return False, 999.0
        fa_mzs.append(calc_carboxylate_mz(c, db))

    sum_fa = sum(fa_mzs)
    is_doubly = (charge == -2 or '-2h' in adduct_l or '[m-2h]2-' in adduct_l)

    # CL (4 chains): singly 331.03478, doubly 330.02696
    # MLCL (3 chains): singly 348.0383, doubly 347.0305
    # DLCL (2 chains): singly 365.0414, doubly 364.0336
    if n_chains == 4:
        theo_delta = 330.02695535 if is_doubly else 331.03478038
    elif n_chains == 3:
        theo_delta = 347.0305 if is_doubly else 348.0383
    else:  # 2 chains (DLCL)
        theo_delta = 364.0336 if is_doubly else 365.0414

    if is_doubly:
        theo_prec = (sum_fa + theo_delta) / 2.0
    else:
        theo_prec = sum_fa + theo_delta

    diff = abs(prec_mz - theo_prec)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_prec) / prec_mz * 1e6


def verify_tg_mass_balance(
    prec_mz: float,
    adduct: str,
    chains: List[str],
    peaks: List[List[float]],
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 25.0,
    tol_da: float = 0.025
) -> Dict[str, Any]:
    """
    Benchmark 1 for TG (Triacylglycerol):
    Verifies Tiered Evidence Ladder across acyl chains:
      - Tier 1: All 3 chains resolved via complementary [DG]+ ions and mass balance closure:
                m/z(DG_jk) + FA_i = Precursor (- NH3 for [M+NH4]+).
      - Tier 2: 2 of 3 chains resolved with mass balance, OR intact sum-composition TG with closed mass balance.
      - Tier 3: 1 chain identified / partial DG pair.
      - Tier 4: Unmatched.

    MS-DIAL 5 sn-2 Kinetic Abundance Ratio:
    Under CID of [M+NH4]+, neutral loss of secondary ester (sn-2) is sterically hindered and
    thermodynamically disfavored: I([M+NH4-NH3-R_sn2 COOH]+) << I([M+NH4-NH3-R_sn1/3 COOH]+).
    """
    if len(chains) == 1:
        # Sum-composition TG (e.g. TG(52:11), TG(60:10), TG(19:0))
        p, c, db = parse_chain_string(chains[0])
        theo_prec = 0.0
        if candidate and candidate.get('precursor_theoretical_mz'):
            theo_prec = float(candidate['precursor_theoretical_mz'] or 0.0)
        else:
            fa_m = calc_fa_exact_mass(c, db, p)
            m_tg = fa_m + MASS_C3H2
            is_na = ('+na' in adduct.lower() or '[m+na]+' in adduct.lower())
            is_nh4 = ('+nh4' in adduct.lower() or '[m+nh4]+' in adduct.lower())
            theo_prec = (m_tg + MASS_NA) if is_na else (m_tg + MASS_NH4) if is_nh4 else (m_tg + MASS_H)

        prec_delta_ppm = (prec_mz - theo_prec) / prec_mz * 1e6 if theo_prec > 0 else 999.0
        prec_closed = (abs(prec_delta_ppm) <= tol_ppm) or (abs(prec_mz - theo_prec) <= tol_da)

        matched_dg_ions = []
        has_genuine_dag_or_nl = False
        if candidate:
            matched_details = candidate.get('details', {}).get('matched', [])
            for m in matched_details:
                pi = m.get('peak_index')
                obs_mz = float(m.get('observed_mz', 0.0) or 0.0)
                if prec_mz > 0 and abs(obs_mz - prec_mz) <= 1.5:
                    continue
                pkey = str(m.get('product_key', ''))
                if obs_mz > 250.0 or 'NL[' in pkey or 'DG' in pkey:
                    has_genuine_dag_or_nl = True
                matched_dg_ions.append({
                    'pair': (f"{c}:{db}", ""),
                    'pair_str': f"{c}:{db}",
                    'complementary_loss': "",
                    'loss_idx': 0,
                    'peak_index': pi,
                    'observed_mz': obs_mz,
                    'theoretical_mz': float(m.get('theoretical_mz', 0.0) or obs_mz),
                    'intensity': float(m.get('intensity', 100.0) or 100.0),
                    'ppm_error': 0.0,
                    'mass_balance_closed': prec_closed,
                    'mb_ppm': prec_delta_ppm
                })

        is_biologically_plausible = (c >= 24 and db <= 18 and (db <= max(1, c // 2)))

        if prec_closed and is_biologically_plausible and has_genuine_dag_or_nl:
            tier = 2
            status = 'Tier2_TG_Sum_Composition_Closed'
        else:
            tier = 4
            status = 'Tier4_TG_Decoy_Or_Unmatched'

        return {
            'tier': tier,
            'status': status,
            'mass_balance_closed': prec_closed if has_genuine_dag_or_nl else False,
            'matched_dg_ions': matched_dg_ions if has_genuine_dag_or_nl else [],
            'explained_chains': [f"{c}:{db}"] if (prec_closed and is_biologically_plausible and has_genuine_dag_or_nl) else [],
            'delta_ppm': prec_delta_ppm,
            'sn2_kinetic_ratio': None,
            'sn2_kinetic_consistency': False,
            'sn2_kinetic_penalty': False,
            'sn2_kinetic_bonus': 0.0
        }

    if len(chains) != 3:
        return {
            'tier': 4,
            'status': 'Invalid_Chains',
            'mass_balance_closed': False,
            'matched_dg_ions': [],
            'explained_chains': [],
            'delta_ppm': 999.0,
            'sn2_kinetic_ratio': None,
            'sn2_kinetic_consistency': False,
            'sn2_kinetic_penalty': False,
            'sn2_kinetic_bonus': 0.0
        }

    is_na = ('+na' in adduct.lower() or '[m+na]+' in adduct.lower())
    is_nh4 = ('+nh4' in adduct.lower() or '[m+nh4]+' in adduct.lower())

    parsed = [parse_chain_string(c) for c in chains]
    # Enforce biological fatty acid limits for TG (C2 to C34)
    for p, c, db in parsed:
        if c < 2 or c > 34:
            return {
                'tier': 4,
                'status': 'Tier4_Nonbiological_Chain_Length',
                'mass_balance_closed': False,
                'matched_dg_ions': [],
                'explained_chains': [],
                'delta_ppm': 999.0,
                'sn2_kinetic_ratio': None,
                'sn2_kinetic_consistency': False,
                'sn2_kinetic_penalty': False,
                'sn2_kinetic_bonus': 0.0
            }
    fa_masses = [calc_fa_exact_mass(c, db, p) for p, c, db in parsed]
    m_tg = sum(fa_masses) + MASS_C3H2
    theo_prec = (m_tg + MASS_NA) if is_na else (m_tg + MASS_NH4) if is_nh4 else (m_tg + MASS_H)
    prec_delta_ppm = (prec_mz - theo_prec) / prec_mz * 1e6

    # Support modified/oxidized TG (e.g. aldehyde, carboxylic acid, ether, deuterated) via candidate theoretical mz
    if candidate and candidate.get('precursor_theoretical_mz'):
        theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
        if theo_c > 0:
            diff_c = abs(prec_mz - theo_c)
            ppm_c = diff_c / prec_mz * 1e6
            if ppm_c <= tol_ppm or diff_c <= tol_da:
                theo_prec = theo_c
                prec_delta_ppm = (prec_mz - theo_c) / prec_mz * 1e6

    pairs = [
        ((1, 2), 0),
        ((0, 2), 1),
        ((0, 1), 2)
    ]

    matched_dg_ions = []
    chains_confirmed = set()

    for (j, k), i in pairs:
        pj, cj, dbj = parsed[j]
        pk, ck, dbk = parsed[k]
        pi, ci, dbi = parsed[i]
        fa_i_mass = fa_masses[i]

        # 1. Candidate details match (e.g. LipidSearch confirmed NL[Ri] or DAG fragment)
        cand_matched = candidate.get('details', {}).get('matched', []) if candidate else []
        r_name = f"R{i+1}"
        for cm in cand_matched:
            cm_key = str(cm.get('product_key', ''))
            if f"NL[{r_name}]" in cm_key or f"NL[R{i+1}" in cm_key or f"DG({cj}:{dbj}" in cm_key or f"DG({ck}:{dbk}" in cm_key:
                chains_confirmed.add(i)
                break

        targets_to_check = []
        if is_na:
            theo_dg = calc_dg_sodiated_ion_mz(cj, dbj, ck, dbk, pj, pk)
            mb_target = prec_mz - fa_i_mass
            targets_to_check = [theo_dg, mb_target]
        elif is_nh4:
            theo_dg = calc_dg_product_ion_mz(cj, dbj, ck, dbk, pj, pk)
            mb_target = (prec_mz - MASS_NH3) - fa_i_mass
            # Support both standard deammoniated [DAG-H2O+H]+ and intact ether [AlkylAcyl+H]+ / NL[FA]
            targets_to_check = [theo_dg, mb_target, prec_mz - fa_i_mass]
        else: # +H
            theo_dg = calc_dg_product_ion_mz(cj, dbj, ck, dbk, pj, pk)
            mb_target = prec_mz - fa_i_mass
            targets_to_check = [theo_dg, mb_target]

        best_peak = None
        best_diff = 999.0
        best_idx = None
        for p_idx, p in enumerate(peaks):
            for t_mz in targets_to_check:
                diff = abs(p[0] - t_mz)
                ppm = diff / t_mz * 1e6
                if (ppm <= tol_ppm or diff <= tol_da) and diff < best_diff:
                    best_diff = diff
                    best_peak = p
                    best_idx = p_idx

        if best_peak is not None:
            # Test mass balance against mb_target or direct prec_mz - fa_i_mass
            mb_diff = min(abs(best_peak[0] - mb_target), abs(best_peak[0] - (prec_mz - fa_i_mass)))
            mb_ppm = mb_diff / prec_mz * 1e6
            is_closed = (mb_ppm <= tol_ppm or mb_diff <= tol_da)

            matched_dg_ions.append({
                'pair': (f"{cj}:{dbj}", f"{ck}:{dbk}"),
                'pair_str': f"{cj}:{dbj}_{ck}:{dbk}",
                'complementary_loss': f"{ci}:{dbi}",
                'loss_idx': i,
                'peak_index': best_idx,
                'observed_mz': best_peak[0],
                'theoretical_mz': theo_dg,
                'intensity': best_peak[1],
                'ppm_error': (best_peak[0] - theo_dg) / theo_dg * 1e6,
                'mass_balance_closed': is_closed,
                'mb_ppm': mb_ppm
            })
            if is_closed:
                chains_confirmed.add(i)

    unique_chain_defs = set(f"{c[1]}:{c[2]}" for c in parsed)
    num_unique = len(unique_chain_defs)
    num_matched_pairs = len(matched_dg_ions)

    if len(chains_confirmed) >= 2 or (num_unique == 1 and len(chains_confirmed) >= 1):
        chains_confirmed.update({0, 1, 2})

    # MS-DIAL 5 sn-2 Kinetic Abundance Ratio:
    # Secondary ester (sn-2, i=1) neutral loss is sterically hindered and disfavored:
    # I([M+NH4-NH3-R_sn2 COOH]+) << I([M+NH4-NH3-R_sn1/3 COOH]+).
    sn2_ion = next((m for m in matched_dg_ions if m.get('loss_idx') == 1), None)
    primary_ions = [m for m in matched_dg_ions if m.get('loss_idx') in (0, 2)]

    sn2_kinetic_ratio = None
    sn2_kinetic_consistency = False
    sn2_kinetic_penalty = False
    sn2_kinetic_bonus = 0.0

    if sn2_ion and primary_ions:
        i_sn2 = sn2_ion['intensity']
        max_primary = max(m['intensity'] for m in primary_ions)
        sn2_kinetic_ratio = i_sn2 / max(max_primary, 1e-6)
        if sn2_kinetic_ratio <= 0.70:
            # Consistent with secondary ester suppression
            sn2_kinetic_consistency = True
            sn2_kinetic_bonus = 2500.0
        elif sn2_kinetic_ratio > 1.25:
            # Inconsistent: secondary ester loss is dominant, indicating swapped isomer
            sn2_kinetic_penalty = True
            sn2_kinetic_bonus = -3000.0
    elif primary_ions and not sn2_ion:
        # Primary losses observed while sn-2 is unobserved / suppressed: consistent
        sn2_kinetic_consistency = True
        sn2_kinetic_bonus = 1500.0
    elif sn2_ion and not primary_ions:
        # Only sn-2 loss observed: inconsistent
        sn2_kinetic_penalty = True
        sn2_kinetic_bonus = -2000.0

    is_ether = parsed[0][0] in ('O-', 'P-') or parsed[1][0] in ('O-', 'P-') or parsed[2][0] in ('O-', 'P-')

    all_chains_resolved = (
        (num_unique == 3 and len(chains_confirmed) >= 2) or
        (num_unique == 2 and len(chains_confirmed) >= 2) or
        (num_unique == 1 and len(chains_confirmed) >= 1 and any(m['mass_balance_closed'] for m in matched_dg_ions)) or
        (is_ether and len(chains_confirmed) >= 2 and any(m['mass_balance_closed'] for m in matched_dg_ions))
    )

    prec_closed = (abs(prec_delta_ppm) <= tol_ppm) or (abs(prec_mz - theo_prec) <= tol_da)

    if not prec_closed:
        tier = 4
        status = 'Tier4_Precursor_Mismatch'
        mb_closed = False
    elif all_chains_resolved:
        tier = 1
        status = 'Tier1_All_Chains_Resolved'
        mb_closed = True
    elif len(chains_confirmed) >= 2:
        tier = 2
        status = 'Tier2_Two_Chains_Resolved'
        mb_closed = True
    elif len(chains_confirmed) == 1 and any(m['mass_balance_closed'] for m in matched_dg_ions):
        tier = 3
        status = 'Tier3_Single_Chain_Resolved'
        mb_closed = True
    elif num_matched_pairs >= 1:
        tier = 3
        status = 'Tier3_Partial_Pairs'
        mb_closed = True
    else:
        mg_matched = False
        for p, c, db in parsed:
            theo_mg = calc_mg_product_ion_mz(c, db, p) if not is_na else calc_mg_sodiated_ion_mz(c, db, p)
            if any(abs(pk[0] - theo_mg) <= tol_da for pk in peaks):
                mg_matched = True
                break
        if mg_matched:
            tier = 3
            status = 'Tier3_Single_Chain_Identified'
            mb_closed = True
        else:
            tier = 4
            status = 'Tier4_Precursor_Closed_No_Fragments'
            mb_closed = True

    return {
        'tier': tier,
        'status': status,
        'mass_balance_closed': mb_closed,
        'matched_dg_ions': matched_dg_ions,
        'explained_chains': [f"{c[1]}:{c[2]}" for c in parsed] if (is_ether and all_chains_resolved) else [f"{parsed[idx][1]}:{parsed[idx][2]}" for idx in chains_confirmed],
        'delta_ppm': prec_delta_ppm,
        'sn2_kinetic_ratio': sn2_kinetic_ratio,
        'sn2_kinetic_consistency': sn2_kinetic_consistency,
        'sn2_kinetic_penalty': sn2_kinetic_penalty,
        'sn2_kinetic_bonus': sn2_kinetic_bonus
    }


def verify_dg_mass_balance(
    prec_mz: float,
    adduct: str,
    polarity: str,
    chains: List[str],
    peaks: List[List[float]],
    detected_fas: Dict[str, Dict[str, Any]],
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 25.0,
    tol_da: float = 0.025
) -> Dict[str, Any]:
    """
    Benchmark 1 for DG:
    In negative mode:
      Precursor[M-H]- = [FA1-H]- + [FA2-H]- + 57.03404 Da.
    In positive mode:
      Loss of NH3 + FA_i -> [MG_j - H2O + H]+ or [MG_j + Na - H2O]+.
    """
    if len(chains) != 2:
        return {'tier': 4, 'status': 'Invalid_Chains', 'mass_balance_closed': False,
                'matched_ions': [], 'explained_chains': [], 'delta_ppm': 999.0}

    parsed = [parse_chain_string(c) for c in chains]
    ch1, ch2 = parsed[0], parsed[1]
    fa1_str = f"{ch1[1]}:{ch1[2]}"
    fa2_str = f"{ch2[1]}:{ch2[2]}"

    if ch1[1] < 2 or ch1[1] > 34 or ch2[1] < 2 or ch2[1] > 34:
        return {'tier': 4, 'status': 'Tier4_Nonbiological_Chain_Length', 'mass_balance_closed': False,
                'matched_ions': [], 'explained_chains': [], 'delta_ppm': 999.0}

    # Allow double bonds up to 8 per chain and 12 total (polyunsaturated ether/plasmalogen DGs)
    if ch1[2] > 8 or ch2[2] > 8 or (ch1[2] + ch2[2]) > 12:
        return {'tier': 4, 'status': 'Tier4_Nonbiological_Double_Bonds', 'mass_balance_closed': False,
                'matched_ions': [], 'explained_chains': [], 'delta_ppm': 999.0}

    if polarity == 'negative':
        has_fa1 = fa1_str in detected_fas
        has_fa2 = fa2_str in detected_fas
        fa1_mz = calc_carboxylate_mz(ch1[1], ch1[2])
        fa2_mz = calc_carboxylate_mz(ch2[1], ch2[2])
        theo_prec = fa1_mz + fa2_mz + CLASS_BACKBONE_DELTA_NEG['DG']
        diff = abs(prec_mz - theo_prec)
        ppm = diff / prec_mz * 1e6
        is_closed = (ppm <= tol_ppm or diff <= tol_da)

        is_symmetric = (ch1[1] == ch2[1] and ch1[2] == ch2[2] and ch1[0] == ch2[0])
        is_ether = (ch1[0] in ('O-', 'P-') or ch2[0] in ('O-', 'P-'))
        both_resolved = (has_fa1 and has_fa2) or (has_fa1 and is_symmetric) or (is_ether and (has_fa1 or has_fa2))

        if both_resolved and is_closed:
            tier = 1
            status = 'Tier1_EtherDG_Ester_Loss_Closed' if is_ether else 'Tier1_Both_Chains_Closed'
        elif has_fa1 or has_fa2:
            tier = 3
            status = 'Tier3_Orphan_Chain'
        elif is_closed:
            tier = 3
            status = 'Tier3_Precursor_Closed'
        else:
            tier = 4
            status = 'Tier4_Unmatched'

        return {
            'tier': tier,
            'status': status,
            'mass_balance_closed': is_closed,
            'matched_ions': [detected_fas[k] for k in (fa1_str, fa2_str) if k in detected_fas],
            'explained_chains': [k for k in (fa1_str, fa2_str) if k in detected_fas],
            'delta_ppm': (prec_mz - theo_prec) / prec_mz * 1e6
        }
    else:
        is_na = ('+na' in adduct.lower() or '[m+na]+' in adduct.lower())
        is_nh4 = ('+nh4' in adduct.lower() or '[m+nh4]+' in adduct.lower())
        fa1_m = calc_fa_exact_mass(ch1[1], ch1[2], ch1[0])
        fa2_m = calc_fa_exact_mass(ch2[1], ch2[2], ch2[0])
        tot_m = fa1_m + fa2_m + MASS_C3H4O
        theo_prec = (tot_m + MASS_NA) if is_na else (tot_m + MASS_NH4) if is_nh4 else (tot_m + MASS_H)

        matched_ions = []
        chains_found = set()

        for idx, (p, c, db) in enumerate([ch1, ch2]):
            theo_mg_pos = calc_mg_product_ion_mz(c, db, p)
            theo_mg_na = calc_mg_sodiated_ion_mz(c, db, p) if is_na else -999.0
            for p_idx, pk in enumerate(peaks):
                diff_pos = abs(pk[0] - theo_mg_pos)
                diff_na = abs(pk[0] - theo_mg_na) if is_na else 999.0
                if diff_pos <= tol_da or (diff_pos / theo_mg_pos * 1e6) <= tol_ppm:
                    matched_ions.append({'type': 'MG', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1], 'chain': f"{c}:{db}"})
                    chains_found.add(idx)
                    break
                elif is_na and (diff_na <= tol_da or (diff_na / theo_mg_na * 1e6) <= tol_ppm):
                    matched_ions.append({'type': 'MG+Na', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1], 'chain': f"{c}:{db}"})
                    chains_found.add(idx)
                    break

        if candidate:
            matched_details = candidate.get('details', {}).get('matched', [])
            for m in matched_details:
                obs_mz = float(m.get('observed_mz', 0.0) or 0.0)
                if obs_mz < 130.0:
                    continue
                pk = str(m.get('product_key', ''))
                if 'EtherDG' in pk or 'NL[SN1]' in pk:
                    chains_found.add(1)
                    matched_ions.append({'type': 'EtherDG_Loss', 'peak_index': m.get('peak_index'), 'observed_mz': obs_mz, 'intensity': m.get('intensity', 100.0)})
                for idx, ch in enumerate([ch1, ch2]):
                    fa_k = f"{ch[1]}:{ch[2]}"
                    if fa_k in pk or f"R{idx+1}" in pk or pk in (f"M-R{idx+1}OH", f"NL[R{idx+1}]"):
                        chains_found.add(idx)

        dg_loss_theo = fa1_m + fa2_m + (MASS_C3H2 + MASS_NA if is_na else MASS_C3H3)
        for p_idx, pk in enumerate(peaks):
            if abs(pk[0] - dg_loss_theo) <= tol_da:
                matched_ions.append({'type': 'DG-H2O', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1]})
                break

        prec_ppm = abs(prec_mz - theo_prec) / prec_mz * 1e6
        mb_closed = (prec_ppm <= tol_ppm)
        if not mb_closed and candidate and candidate.get('precursor_theoretical_mz'):
            theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
            if theo_c > 0 and abs(prec_mz - theo_c) / prec_mz * 1e6 <= tol_ppm:
                mb_closed = True
                prec_ppm = (prec_mz - theo_c) / prec_mz * 1e6

        is_symmetric = (ch1[1] == ch2[1] and ch1[2] == ch2[2] and ch1[0] == ch2[0])
        is_ether = (ch1[0] in ('O-', 'P-') or ch2[0] in ('O-', 'P-'))
        if len(chains_found) == 2 and mb_closed:
            tier = 1
            status = 'Tier1_Both_Chains_Closed'
            exp_chains = [f"{parsed[i][1]}:{parsed[i][2]}" for i in chains_found]
        elif len(chains_found) == 1 and is_ether and mb_closed:
            tier = 1
            status = 'Tier1_EtherDG_Ester_Loss_Closed'
            exp_chains = [f"{parsed[0][1]}:{parsed[0][2]}", f"{parsed[1][1]}:{parsed[1][2]}"]
        elif len(chains_found) == 1 and is_symmetric and mb_closed:
            tier = 2
            status = 'Tier2_Symmetric_Single_Chain_Closed'
            exp_chains = [f"{parsed[0][1]}:{parsed[0][2]}", f"{parsed[1][1]}:{parsed[1][2]}"]
        elif len(chains_found) >= 1 or matched_ions:
            tier = 3
            status = 'Tier3_Partial_Observed'
            exp_chains = [f"{parsed[i][1]}:{parsed[i][2]}" for i in chains_found]
        elif mb_closed:
            tier = 3
            status = 'Tier3_Precursor_Closed'
            exp_chains = []
        else:
            tier = 4
            status = 'Tier4_Unmatched'
            exp_chains = []

        return {
            'tier': tier,
            'status': status,
            'mass_balance_closed': mb_closed,
            'matched_ions': matched_ions,
            'explained_chains': exp_chains,
            'delta_ppm': prec_ppm
        }


def verify_mg_mass_balance(
    prec_mz: float,
    adduct: str,
    polarity: str,
    chains: List[str],
    peaks: List[List[float]],
    detected_fas: Dict[str, Dict[str, Any]],
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 25.0,
    tol_da: float = 0.025
) -> Dict[str, Any]:
    """Benchmark 1 for MG (Monoacylglycerol)."""
    if not chains:
        return {'tier': 4, 'status': 'Invalid_Chains', 'mass_balance_closed': False,
                'matched_ions': [], 'explained_chains': [], 'delta_ppm': 999.0}

    p, c, db = parse_chain_string(chains[0])
    if c < 8 or c > 28:
        return {'tier': 4, 'status': 'Tier4_Nonbiological_Chain_Length', 'mass_balance_closed': False,
                'matched_ions': [], 'explained_chains': [], 'delta_ppm': 999.0}
    fa_str = f"{c}:{db}"
    fa_m = calc_fa_exact_mass(c, db, p)
    matched_details = candidate.get('details', {}).get('matched', []) if candidate else []

    if polarity == 'negative':
        has_fa = fa_str in detected_fas
        if not has_fa:
            theo_fa = calc_carboxylate_mz(c, db)
            for p_idx, pk in enumerate(peaks):
                diff = abs(pk[0] - theo_fa)
                if diff <= tol_da or (diff / theo_fa * 1e6) <= tol_ppm:
                    has_fa = True
                    break
        if not has_fa and matched_details:
            has_fa = any(fa_str in str(m.get('product_key', '')) or 'R1' in str(m.get('product_key', '')) for m in matched_details)

        # Precursor calculation
        adduct_l = (adduct or '').lower()
        if 'ch3coo' in adduct_l or 'acetate' in adduct_l:
            theo_prec = calc_carboxylate_mz(c, db) + 74.036779 + 60.021129
        elif 'hcoo' in adduct_l or 'formate' in adduct_l:
            theo_prec = calc_carboxylate_mz(c, db) + 74.036779 + 46.005479
        else: # [M-H]-
            theo_prec = calc_carboxylate_mz(c, db) + 74.036779

        diff = abs(prec_mz - theo_prec)
        mb_closed = (diff / prec_mz * 1e6 <= tol_ppm or diff <= tol_da)
        if not mb_closed and candidate and candidate.get('precursor_theoretical_mz'):
            theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
            if theo_c > 0 and abs(prec_mz - theo_c) / prec_mz * 1e6 <= tol_ppm:
                mb_closed = True
                theo_prec = theo_c

        if has_fa and mb_closed:
            tier = 1
        elif mb_closed:
            tier = 4 if (c % 2 == 1 and db >= 2 and c <= 25) else 3
        elif has_fa:
            tier = 3
        else:
            tier = 4
        return {
            'tier': tier,
            'status': f'Tier{tier}',
            'mass_balance_closed': mb_closed,
            'matched_ions': [detected_fas[fa_str]] if (fa_str in detected_fas) else [{'chain': fa_str, 'intensity': 100.0}] if has_fa else [],
            'explained_chains': [fa_str] if has_fa else [],
            'delta_ppm': (prec_mz - theo_prec) / prec_mz * 1e6
        }
    else:
        adduct_l = (adduct or '').lower()
        is_na = ('+na' in adduct_l or '[m+na]+' in adduct_l)
        is_nh4 = ('+nh4' in adduct_l or '[m+nh4]+' in adduct_l)
        is_k = ('+k' in adduct_l or '[m+k]+' in adduct_l)

        # Precursor calculation
        sub_k = (candidate.get('subclass_key') or '').lower() if candidate else ''
        if p in ('O-', 'e') or sub_k == 'monoalkyl':
            tot_m = fa_m + MASS_C3H8O3 - MASS_H2O - MASS_O
        elif p in ('P-', 'p') or sub_k == 'monoalkenyl':
            tot_m = fa_m + MASS_C3H8O3 - MASS_H2O - MASS_O - 2 * MASS_H
        else:
            tot_m = fa_m + MASS_C3H6O2

        theo_prec = (tot_m + MASS_NA) if is_na else (tot_m + MASS_NH4) if is_nh4 else (tot_m + MASS_K) if is_k else (tot_m + MASS_H)
        diff = abs(prec_mz - theo_prec)
        mb_closed = (diff / prec_mz * 1e6 <= tol_ppm or diff <= tol_da)
        if not mb_closed and candidate and candidate.get('precursor_theoretical_mz'):
            theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
            if theo_c > 0 and abs(prec_mz - theo_c) / prec_mz * 1e6 <= tol_ppm:
                mb_closed = True
                theo_prec = theo_c

        # Fragment matching
        acylium_mz = calc_acylium_mz(c, db)
        mg_loss_mz = fa_m + 57.034039  # [MG(R)-OH]+
        nl_nh3 = prec_mz - MASS_NH3 if is_nh4 else 0.0
        nl_nh3_h2o = prec_mz - MASS_NH3 - MASS_H2O if is_nh4 else 0.0
        nl_h2o = prec_mz - MASS_H2O

        matched = []
        for p_idx, pk in enumerate(peaks):
            if abs(pk[0] - acylium_mz) <= tol_da or (abs(pk[0] - acylium_mz) / acylium_mz * 1e6 <= tol_ppm):
                matched.append({'type': 'Acylium', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1]})
            elif abs(pk[0] - mg_loss_mz) <= tol_da or (abs(pk[0] - mg_loss_mz) / mg_loss_mz * 1e6 <= tol_ppm):
                matched.append({'type': 'MG-H2O', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1]})
            elif is_nh4 and (abs(pk[0] - nl_nh3) <= tol_da or abs(pk[0] - nl_nh3) / nl_nh3 * 1e6 <= tol_ppm):
                matched.append({'type': 'NL[NH3]', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1]})
            elif is_nh4 and (abs(pk[0] - nl_nh3_h2o) <= tol_da or abs(pk[0] - nl_nh3_h2o) / nl_nh3_h2o * 1e6 <= tol_ppm):
                matched.append({'type': 'NL[NH3+H2O]', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1]})
            elif abs(pk[0] - nl_h2o) <= tol_da or (abs(pk[0] - nl_h2o) / nl_h2o * 1e6 <= tol_ppm):
                matched.append({'type': 'NL[H2O]', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1]})

        if matched_details:
            for m in matched_details:
                pk = str(m.get('product_key', ''))
                if any(x in pk for x in ('M-OH', 'NL[H2O]', 'NL[NH3]', 'R1-OH', 'Acylium', 'R1')):
                    matched.append({'type': pk, 'observed_mz': m.get('observed_mz', 0.0), 'intensity': m.get('intensity', 100.0)})

        # Positive mode tier assignment:
        # Tier 1 requires physical fragment matching + closed mass balance.
        # Without physical fragment matching:
        # - Odd-chain PUFA (e.g. 23:5, 21:2) is unbiological noise -> Tier 4
        # - Even-chain / saturated odd-chain with closed mass balance -> Tier 3 (Precursor only)
        if matched and mb_closed:
            tier = 1
        elif mb_closed:
            tier = 4 if (c % 2 == 1 and db >= 2 and c <= 25) else 3
        elif matched:
            tier = 3
        else:
            tier = 4
        return {
            'tier': tier,
            'status': f'Tier{tier}',
            'mass_balance_closed': mb_closed,
            'matched_ions': matched,
            'explained_chains': [fa_str] if matched else [],
            'delta_ppm': (prec_mz - theo_prec) / prec_mz * 1e6
        }


def verify_glycolipid_mass_balance(
    prec_mz: float,
    class_key: str,
    adduct: str,
    polarity: str,
    chains: List[str],
    peaks: List[List[float]],
    detected_fas: Dict[str, Dict[str, Any]],
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 25.0,
    tol_da: float = 0.04
) -> Dict[str, Any]:
    """
    Benchmark 1 for Glycolipids & Betaine lipids (Cluster 7):
    MGDG, DGDG, SQDG, MGMG, SQMG, DGTS, DGTA, DGCC.

    Positive Mode Ion Chemistry:
      - MGDG [M+NH4]+ / [M+H]+:
        * NL[NH3+Gal] (179.0793 Da) -> [DG+H]+ (m/z = fa1 + fa2 + 39.023475)
        * NL[NH3+Gal+H2O] (197.0899 Da) -> [DG-OH]+ (m/z = fa1 + fa2 + 21.012910)
        * [MG(R)-OH]+ at m/z = fa_m + 57.034039 Da
        * Sodiated [M+Na]+: complementary losses [MGMG(R)+Na]+ at m/z = prec - fa_loss
        * Positive deltas: [M+NH4]+ = 236.113412, [M+H]+ = 219.086854, [M+Na]+ = 241.068798
      - DGDG [M+NH4]+ / [M+H]+:
        * NL[NH3+Gal-Gal] (341.1321 Da) -> [DG+H]+
        * NL[NH3+Gal-Gal+H2O] (359.0427 Da) -> [DG-OH]+
        * [MG(R)-OH]+ at m/z = fa_m + 57.034039 Da
        * Positive deltas: [M+NH4]+ = 398.166236, [M+H]+ = 381.139669, [M+Na]+ = 403.121613
      - SQDG [M+NH4]+ / [M+H]+:
        * NL[NH3+SQ] (261.0518 Da) -> [DG+H]+
        * NL[NH3+SQ+H2O] (279.0624 Da) -> [DG-OH]+
        * [MG(R)-OH]+ at m/z = fa_m + 57.034039 Da (base peak in real spectra)
        * Positive deltas: [M+NH4]+ = 300.075312, [M+H]+ = 283.048864, [M+Na]+ = 305.030808
      - DGTS / DGTA:
        * Betaine reporter ions: 236.1498, 218.1392, 144.1025
        * Positive deltas: [M+H]+ = 218.139229, [M+Na]+ = 240.121173
      - DGCC:
        * Betaine reporter ions: 278.1967, 260.1862, 104.1075
        * Positive deltas: [M+H]+ = 260.186179, [M+Na]+ = 282.168123

    Negative Mode Ion Chemistry:
      - Carboxylate anions [FA1-H]- and [FA2-H]-
      - Headgroup reporter ions:
        * MGDG: Gal-H2O-H (219.0869), Gal-H (235.0818)
        * DGDG: Gal-Gal-H (341.1084), Gal-Gal-H2O-H (323.0978)
        * SQDG: Sulfoquinovose-H (225.0069), HSO4- (96.9601), SO3- (79.9568)
    """
    if not chains:
        return {'tier': 4, 'status': 'Invalid_Chains', 'mass_balance_closed': False,
                'has_headgroup': False, 'matched_ions': [], 'explained_chains': [], 'delta_ppm': 999.0}

    parsed = [parse_chain_string(c) for c in chains]
    if len(parsed) == 1:
        p, c, db = parsed[0]
        if c < 6 or c > 56:
            return {'tier': 4, 'status': 'Tier4_Nonbiological_Chain_Length', 'mass_balance_closed': False,
                    'has_headgroup': False, 'matched_ions': [], 'explained_chains': [], 'delta_ppm': 999.0}
    elif len(parsed) >= 2:
        for p, c, db in parsed:
            if c < 6 or c > 34:
                return {'tier': 4, 'status': 'Tier4_Nonbiological_Chain_Length', 'mass_balance_closed': False,
                        'has_headgroup': False, 'matched_ions': [], 'explained_chains': [], 'delta_ppm': 999.0}

    adduct_l = (adduct or '').lower()
    is_na = ('+na' in adduct_l or '[m+na]+' in adduct_l)
    is_nh4 = ('+nh4' in adduct_l or '[m+nh4]+' in adduct_l)
    ck_upper = class_key.upper()

    # 1. Theoretical Precursor & Mass Balance
    if len(parsed) >= 2:
        ch1, ch2 = parsed[0], parsed[1]
        fa1_str = f"{ch1[1]}:{ch1[2]}"
        fa2_str = f"{ch2[1]}:{ch2[2]}"
        fa1_m = calc_fa_exact_mass(ch1[1], ch1[2], ch1[0])
        fa2_m = calc_fa_exact_mass(ch2[1], ch2[2], ch2[0])
        sum_fa = fa1_m + fa2_m

        if polarity == 'negative':
            extra_neg = 46.00548 if any(x in adduct_l for x in ('hcoo', 'formate')) else (60.02113 if any(x in adduct_l for x in ('ch3coo', 'acetate')) else 0.0)
            delta_neg = CLASS_BACKBONE_DELTA_NEG.get(class_key, 219.086854) + extra_neg
            fa1_mz = calc_carboxylate_mz(ch1[1], ch1[2])
            fa2_mz = calc_carboxylate_mz(ch2[1], ch2[2])
            theo_prec = fa1_mz + fa2_mz + delta_neg
        else:
            if ck_upper in ('MGDG', 'ETHERMGDG'):
                delta_pos = 241.068798 if is_na else 236.113412 if is_nh4 else 219.086854
            elif ck_upper in ('DGDG', 'ETHERDGDG'):
                delta_pos = 403.121613 if is_na else 398.166236 if is_nh4 else 381.139669
            elif ck_upper in ('SQDG',):
                delta_pos = 305.030808 if is_na else 300.075312 if is_nh4 else 283.048864
            elif ck_upper in ('DGTS', 'DGTA', 'LDGTS', 'LDGTA'):
                delta_pos = 240.121173 if is_na else 218.139229
            elif ck_upper in ('DGCC', 'LDGCC'):
                delta_pos = 282.168123 if is_na else 260.186179
            else:
                delta_pos = CLASS_BACKBONE_DELTA_POS.get(class_key, 218.13923)
            theo_prec = sum_fa + delta_pos
    else:
        # Monoacyl (MGMG, SQMG) or sum composition (DGDG, MGDG)
        ch1 = parsed[0]
        fa1_str = f"{ch1[1]}:{ch1[2]}"
        fa2_str = None
        fa1_m = calc_fa_exact_mass(ch1[1], ch1[2], ch1[0])
        fa2_m = 0.0
        sum_fa = fa1_m
        if polarity == 'negative':
            extra_neg = 46.00548 if any(x in adduct_l for x in ('hcoo', 'formate')) else (60.02113 if any(x in adduct_l for x in ('ch3coo', 'acetate')) else 0.0)
            if ck_upper in ('DGDG', 'ETHERDGDG', 'DGMG'):
                delta_neg = 381.139669 + extra_neg
            elif ck_upper in ('MGDG', 'ETHERMGDG'):
                delta_neg = 219.086854 + extra_neg
            elif ck_upper.startswith('MG'):
                delta_neg = 236.08960 + extra_neg
            else:
                delta_neg = 316.04639 + extra_neg
            theo_prec = calc_carboxylate_mz(ch1[1], ch1[2]) + delta_neg
        else:
            if ck_upper in ('DGDG', 'ETHERDGDG'):
                delta_pos = 403.121613 if is_na else 398.166236 if is_nh4 else 381.139669
            elif ck_upper == 'DGMG':
                delta_pos = 421.13165 if is_na else 416.17626 if is_nh4 else 399.14971
            elif ck_upper in ('MGDG', 'ETHERMGDG'):
                delta_pos = 241.068798 if is_na else 236.113412 if is_nh4 else 219.086854
            elif ck_upper in ('SQDG',):
                delta_pos = 305.030808 if is_na else 300.075312 if is_nh4 else 283.048864
            elif ck_upper.startswith('MG'):
                delta_pos = 258.07154 if is_na else 253.11616 if is_nh4 else 236.08960
            else:
                delta_pos = 338.02833 if is_na else 333.07295 if is_nh4 else 316.04639
            theo_prec = fa1_m + delta_pos

    diff_prec = abs(prec_mz - theo_prec)
    ppm_prec = diff_prec / prec_mz * 1e6
    mb_closed = (ppm_prec <= tol_ppm or diff_prec <= tol_da)
    if not mb_closed and candidate:
        if candidate.get('precursor_theoretical_mz'):
            theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
            if theo_c > 0 and prec_mz > 0 and (abs(prec_mz - theo_c) / prec_mz * 1e6 <= tol_ppm or abs(prec_mz - theo_c) <= 0.03):
                mb_closed = True
                diff_prec = abs(prec_mz - theo_c)
                ppm_prec = diff_prec / prec_mz * 1e6
        if not mb_closed and candidate.get('precursor_ppm_error') is not None:
            ppm_err = abs(float(candidate['precursor_ppm_error']))
            if ppm_err <= tol_ppm:
                mb_closed = True
                ppm_prec = ppm_err
                delta_ppm = float(candidate['precursor_ppm_error'])

    # 2. Headgroup and Neutral Loss Detection
    has_hg = False
    diag_ions = CLASS_DIAGNOSTICS.get(class_key, {}).get('neg' if polarity == 'negative' else 'pos', [])
    matched_ions = []

    for d in diag_ions:
        if 'mz' in d:
            target = d['mz']
            for p_idx, pk in enumerate(peaks):
                if abs(pk[0] - target) <= tol_da or (abs(pk[0] - target) / target * 1e6 <= tol_ppm):
                    has_hg = True
                    matched_ions.append({'type': d.get('name', 'headgroup'), 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1]})
                    break
        elif 'nl_mass' in d:
            target = prec_mz - d['nl_mass']
            for p_idx, pk in enumerate(peaks):
                if abs(pk[0] - target) <= tol_da or (abs(pk[0] - target) / target * 1e6 <= tol_ppm):
                    has_hg = True
                    matched_ions.append({'type': d.get('name', 'headgroup_nl'), 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1]})
                    break

    if not has_hg and candidate:
        matched_details = candidate.get('details', {}).get('matched', [])
        for m in matched_details:
            pk = str(m.get('product_key', '')).lower()
            if any(x in pk for x in ('gal', 'sq', 'sulfo', 'hex', 'betaine', 'dgts', 'dgta', 'dgcc')):
                has_hg = True
                matched_ions.append({'type': pk, 'observed_mz': m.get('observed_mz', 0.0), 'intensity': m.get('intensity', 100.0)})
                break

    # 3. Chain-Specific Fragment Detection
    chains_confirmed = set()

    if polarity == 'negative':
        matched_details = candidate.get('details', {}).get('matched', []) if candidate else []
        for ch_str in [fa1_str, fa2_str]:
            if not ch_str:
                continue
            if ch_str in detected_fas:
                chains_confirmed.add(ch_str)
                matched_ions.append(detected_fas[ch_str])
            else:
                det, info = is_chain_detected(ch_str, detected_fas, matched_details, polarity=polarity)
                if det and info:
                    chains_confirmed.add(ch_str)
                    matched_ions.append(info)
    else:
        # Positive Mode Fragments:
        matched_details = candidate.get('details', {}).get('matched', []) if candidate else []
        if len(parsed) >= 2:
            # a) Monoacyl fragments [MG(R)-OH]+ at m/z = fa_m + 57.034039
            for idx, (chain_str, fa_m) in enumerate([(fa1_str, fa1_m), (fa2_str, fa2_m)]):
                target_mg = fa_m + 57.034039
                c, db = parsed[idx][1], parsed[idx][2]
                theo_acyl = calc_acylium_mz(c, db)
                theo_fah = fa_m + MASS_H
                found = False
                for p_idx, pk in enumerate(peaks):
                    if abs(pk[0] - target_mg) <= tol_da or (abs(pk[0] - target_mg) / target_mg * 1e6 <= tol_ppm):
                        chains_confirmed.add(chain_str)
                        matched_ions.append({
                            'type': 'MG(R)-OH',
                            'peak_index': p_idx,
                            'observed_mz': pk[0],
                            'theoretical_mz': target_mg,
                            'intensity': pk[1],
                            'chain': chain_str
                        })
                        found = True
                        break
                    elif abs(pk[0] - theo_acyl) <= tol_da or (abs(pk[0] - theo_acyl) / theo_acyl * 1e6 <= tol_ppm):
                        chains_confirmed.add(chain_str)
                        matched_ions.append({
                            'type': 'Acylium',
                            'peak_index': p_idx,
                            'observed_mz': pk[0],
                            'theoretical_mz': theo_acyl,
                            'intensity': pk[1],
                            'chain': chain_str
                        })
                        found = True
                        break
                    elif abs(pk[0] - theo_fah) <= tol_da or (abs(pk[0] - theo_fah) / theo_fah * 1e6 <= tol_ppm):
                        chains_confirmed.add(chain_str)
                        matched_ions.append({
                            'type': 'FA+H',
                            'peak_index': p_idx,
                            'observed_mz': pk[0],
                            'theoretical_mz': theo_fah,
                            'intensity': pk[1],
                            'chain': chain_str
                        })
                        found = True
                        break
                if not found and matched_details:
                    for m in matched_details:
                        pk = str(m.get('product_key', ''))
                        if chain_str in pk or f"R{idx+1}" in pk:
                            chains_confirmed.add(chain_str)
                            break

            # b) Sodiated monoacyl losses for [M+Na]+: [MGMG(R)+Na]+ = prec - fa_loss
            if is_na:
                targets_na = [
                    (fa1_str, prec_mz - fa2_m), # loss of R2 reveals R1
                    (fa2_str, prec_mz - fa1_m), # loss of R1 reveals R2
                ]
                for chain_str, target_loss in targets_na:
                    for p_idx, pk in enumerate(peaks):
                        if abs(pk[0] - target_loss) <= tol_da or (abs(pk[0] - target_loss) / target_loss * 1e6 <= tol_ppm):
                            chains_confirmed.add(chain_str)
                            matched_ions.append({
                                'type': 'M-FA+Na',
                                'peak_index': p_idx,
                                'observed_mz': pk[0],
                                'theoretical_mz': target_loss,
                                'intensity': pk[1],
                                'chain': chain_str
                            })
                            break

            # c) Diacylglycerol fragments [DG+H]+ (39.023475) and [DG-OH]+ (21.012910)
            dg_h_target = sum_fa + 39.023475
            dg_oh_target = sum_fa + 21.012910
            for target_dg, dg_type in [(dg_h_target, 'DG+H'), (dg_oh_target, 'DG-OH')]:
                for p_idx, pk in enumerate(peaks):
                    if abs(pk[0] - target_dg) <= tol_da or (abs(pk[0] - target_dg) / target_dg * 1e6 <= tol_ppm):
                        matched_ions.append({
                            'type': dg_type,
                            'peak_index': p_idx,
                            'observed_mz': pk[0],
                            'theoretical_mz': target_dg,
                            'intensity': pk[1]
                        })
                        has_hg = True # Headgroup cleavage confirmed
                        break

            # d) Betaine loss of fatty acid
            if ck_upper in ('DGTS', 'DGTA', 'DGCC'):
                for chain_str, fa_m in [(fa1_str, fa1_m), (fa2_str, fa2_m)]:
                    target_lyso = prec_mz - fa_m
                    for p_idx, pk in enumerate(peaks):
                        if abs(pk[0] - target_lyso) <= tol_da or (abs(pk[0] - target_lyso) / target_lyso * 1e6 <= tol_ppm):
                            chains_confirmed.add(chain_str)
                            matched_ions.append({
                                'type': 'M-FA',
                                'peak_index': p_idx,
                                'observed_mz': pk[0],
                                'theoretical_mz': target_lyso,
                                'intensity': pk[1],
                                'chain': chain_str
                            })
                            break
        else:
            # Single chain (MGMG, SQMG)
            target_mg = fa1_m + 57.034039
            for p_idx, pk in enumerate(peaks):
                if abs(pk[0] - target_mg) <= tol_da or (abs(pk[0] - target_mg) / target_mg * 1e6 <= tol_ppm):
                    chains_confirmed.add(fa1_str)
                    matched_ions.append({'type': 'MG(R)-OH', 'peak_index': p_idx, 'observed_mz': pk[0], 'intensity': pk[1], 'chain': fa1_str})
                    break

    # 4. Ladder Tier Assignment (Benchmark 1)
    num_expected = len(parsed)
    num_confirmed = len(chains_confirmed)

    if num_expected == 2:
        all_chains_resolved = (num_confirmed == 2) or (ch1 == ch2 and num_confirmed == 1)
        if all_chains_resolved and mb_closed and has_hg:
            tier = 1
            status = 'Tier1_Both_Chains_And_Headgroup_Closed'
        elif all_chains_resolved and mb_closed:
            tier = 2
            status = 'Tier2_Molecular_Species_Closed'
        elif has_hg and mb_closed and num_confirmed >= 1:
            tier = 2
            status = 'Tier2_Headgroup_And_Chain_Closed'
        elif num_confirmed >= 1 or has_hg or matched_ions:
            tier = 3
            status = 'Tier3_Partial_Observed'
        else:
            tier = 4
            status = 'Tier4_Unmatched'
    else:
        if ck_upper in ('MGMG', 'DGMG', 'SQMG'):
            if mb_closed and has_hg and len(chains_confirmed) >= 1:
                tier = 1
                status = 'Tier1_Monoacyl_Headgroup_And_Chain_Closed'
            elif mb_closed and (has_hg or len(chains_confirmed) >= 1):
                tier = 2
                status = 'Tier2_Monoacyl_Closed'
            elif mb_closed:
                tier = 2
                status = 'Tier2_Monoacyl_Closed'
            elif len(chains_confirmed) >= 1 or has_hg or matched_ions:
                tier = 3
                status = 'Tier3_Partial_Observed'
            else:
                tier = 4
                status = 'Tier4_Unmatched'
        elif mb_closed and has_hg:
            tier = 1
            status = 'Tier1_Closed_With_Headgroup'
        elif num_confirmed >= 1 and mb_closed:
            tier = 2
            status = 'Tier2_Chain_Closed'
        elif mb_closed:
            tier = 2
            status = 'Tier2_Sum_Composition_Closed'
        elif num_confirmed >= 1 or has_hg or matched_ions:
            tier = 3
            status = 'Tier3_Partial_Observed'
        else:
            tier = 4
            status = 'Tier4_Unmatched'

    return {
        'tier': tier,
        'status': status,
        'mass_balance_closed': mb_closed,
        'has_headgroup': has_hg,
        'matched_ions': matched_ions,
        'explained_chains': list(chains_confirmed),
        'delta_ppm': (prec_mz - theo_prec) / prec_mz * 1e6
    }


def verify_ce_mass_balance(
    prec_mz: float,
    adduct: str,
    polarity: str,
    chains: List[str],
    peaks: List[List[float]],
    detected_fas: Optional[Dict[str, Dict[str, Any]]] = None,
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 40.0,
    tol_da: float = 0.05
) -> Dict[str, Any]:
    """
    CE (Cholesteryl Esters) physical mass balance & evidence verification.
    - Dominant cholesterol carbocation [C27H45]+ at m/z 369.3516 (or 376.3955 for d7).
    - Neutral loss of fatty acid: Precursor -> 369.3516.
    - Precursor mass balance: prec_mz vs theoretical CE mass.
    """
    matched_ions = []
    chains_confirmed = set()
    mb_closed = False
    core_found = False
    adduct_clean = adduct.strip() if adduct else '+NH4'
    is_d7 = False
    if candidate:
        name_str = (candidate.get('name', '') + ' ' + candidate.get('systematic_name', '')).lower()
        if 'd7' in name_str or '[d7]' in name_str:
            is_d7 = True
    core_target_mz = CHOLESTEROL_D7_CORE_MZ if is_d7 else CHOLESTEROL_CORE_MZ

    # 1. Search cholesterol core carbocation
    for p_idx, pk in enumerate(peaks):
        diff = abs(pk[0] - core_target_mz)
        if diff <= tol_da or (diff / core_target_mz * 1e6 <= tol_ppm):
            core_found = True
            matched_ions.append({
                'type': 'Cholesteryl_ion',
                'peak_index': p_idx,
                'observed_mz': pk[0],
                'theoretical_mz': core_target_mz,
                'intensity': pk[1]
            })
            break

    # Also check candidate matched details
    if not core_found and candidate:
        matched_details = candidate.get('details', {}).get('matched', [])
        for m in matched_details:
            obs = m.get('observed_mz', 0.0)
            if abs(obs - core_target_mz) <= tol_da or (abs(obs - core_target_mz) / core_target_mz * 1e6 <= tol_ppm):
                core_found = True
                matched_ions.append({
                    'type': 'Cholesteryl_ion',
                    'peak_index': m.get('peak_index'),
                    'observed_mz': obs,
                    'theoretical_mz': core_target_mz,
                    'intensity': m.get('intensity', 100.0)
                })
                break

    # 2. Check fatty acyl chain and precursor theoretical mass
    fa_c, fa_db = 0, 0
    fa_str = chains[0] if chains else ''
    if fa_str:
        _, fa_c, fa_db = parse_chain_string(fa_str)

    # Biological chain bounds for CE
    if fa_c > 0 and (fa_c < 8 or fa_c > 32):
        return {
            'tier': 4,
            'status': 'Tier4_NonBiological_CE_Chain',
            'mass_balance_closed': False,
            'has_headgroup': core_found,
            'matched_ions': matched_ions,
            'explained_chains': [],
            'delta_ppm': 999.0
        }

    theo_prec = 0.0
    if candidate and candidate.get('precursor_theoretical_mz'):
        try:
            theo_prec = float(candidate['precursor_theoretical_mz'])
        except (ValueError, TypeError):
            theo_prec = 0.0

    if theo_prec <= 0.0 and fa_c > 0:
        fa_m = calc_fa_exact_mass(fa_c, fa_db)
        ce_neutral = CHOLESTEROL_NEUTRAL + fa_m - MASS_H2O
        if adduct_clean in ('+NH4', '[M+NH4]+'):
            theo_prec = ce_neutral + MASS_NH4
        elif adduct_clean in ('+H', '[M+H]+'):
            theo_prec = ce_neutral + MASS_H
        elif adduct_clean in ('+Na', '[M+Na]+'):
            theo_prec = ce_neutral + MASS_NA
        elif adduct_clean in ('+H-H2O', '[M+H-H2O]+'):
            theo_prec = ce_neutral - MASS_H2O + MASS_H
        elif adduct_clean in ('-H', '[M-H]-'):
            theo_prec = ce_neutral - MASS_H
        else:
            theo_prec = ce_neutral + MASS_NH4

    delta_ppm = 999.0
    if theo_prec > 0:
        diff_prec = abs(prec_mz - theo_prec)
        delta_ppm = (prec_mz - theo_prec) / prec_mz * 1e6
        if diff_prec <= tol_da or abs(delta_ppm) <= tol_ppm:
            mb_closed = True

    # 3. Look for acylium or FA+H ions if peaks available
    if fa_c > 0:
        theo_acyl = calc_acylium_mz(fa_c, fa_db)
        theo_fah = calc_fa_exact_mass(fa_c, fa_db) + MASS_H
        for p_idx, pk in enumerate(peaks):
            if abs(pk[0] - theo_acyl) <= tol_da or (abs(pk[0] - theo_acyl) / theo_acyl * 1e6 <= tol_ppm):
                chains_confirmed.add(fa_str)
                matched_ions.append({
                    'type': 'Acylium',
                    'peak_index': p_idx,
                    'observed_mz': pk[0],
                    'theoretical_mz': theo_acyl,
                    'intensity': pk[1],
                    'chain': fa_str
                })
                break
            elif abs(pk[0] - theo_fah) <= tol_da or (abs(pk[0] - theo_fah) / theo_fah * 1e6 <= tol_ppm):
                chains_confirmed.add(fa_str)
                matched_ions.append({
                    'type': 'FA+H',
                    'peak_index': p_idx,
                    'observed_mz': pk[0],
                    'theoretical_mz': theo_fah,
                    'intensity': pk[1],
                    'chain': fa_str
                })
                break

    # 4. Tier assignment:
    # In CE, cholesterol carbocation (369.3516) proves the sterol core.
    # Closing mass balance proves the single fatty acyl chain R (Precursor - Core - Adduct).
    if mb_closed and core_found:
        chains_confirmed.add(fa_str)
        tier = 1
        status = 'Tier1_CE_Core_And_Precursor_Closed'
    elif core_found:
        tier = 3
        status = 'Tier3_CE_Core_Only'
    elif mb_closed:
        tier = 3
        status = 'Tier3_CE_Precursor_Only'
    else:
        tier = 4
        status = 'Tier4_Unmatched'

    return {
        'tier': tier,
        'status': status,
        'mass_balance_closed': mb_closed,
        'has_headgroup': core_found,
        'matched_ions': matched_ions,
        'explained_chains': list(chains_confirmed),
        'delta_ppm': delta_ppm
    }


def analyze_co_elution_and_explained_energy(
    peaks: List[List[float]],
    matched_peak_indices: Set[int],
    base_intensity: float,
    prec_mz: float = 0.0
) -> Tuple[float, float, List[Dict[str, Any]]]:
    """
    Benchmark 2: Decouple co-eluting / chimeric spectra without false death penalties.
    Computes candidate explained intensity fraction E_cand on MS/MS product ions.
    Excludes unfragmented precursor ion (residual precursor peak) to prevent artificial score inflation.
    Unassigned peaks are treated as co-eluting impurities, NOT death penalties.
    """
    if not peaks:
        return 0.0, 0.0, []

    sig_thresh = 0.015 * base_intensity
    total_sig_intensity = 0.0
    matched_sig_intensity = 0.0
    unexplained_peaks = []

    for idx, (mz, inten) in enumerate(peaks):
        # Exclude residual unfragmented precursor ion from MS/MS product ion energy calculation
        if prec_mz > 0 and abs(mz - prec_mz) <= 1.5:
            continue
        if idx in matched_peak_indices:
            total_sig_intensity += inten
            matched_sig_intensity += inten
        elif inten >= sig_thresh:
            total_sig_intensity += inten
            unexplained_peaks.append({
                'peak_index': idx,
                'mz': mz,
                'intensity': inten,
                'fraction_of_base': inten / max(base_intensity, 1e-6)
            })

    if total_sig_intensity <= 0:
        return 0.0, 0.0, []

    explained_fraction = matched_sig_intensity / total_sig_intensity
    co_eluting_fraction = 1.0 - explained_fraction
    return explained_fraction, co_eluting_fraction, unexplained_peaks


def build_candidate_evidence_dossier(
    candidate: Dict[str, Any],
    spectrum: Dict[str, Any],
    detected_fas: Dict[str, Dict[str, Any]]
) -> Dict[str, Any]:
    """
    Construct Standardized Physical Evidence Dossier for a candidate (Benchmark 1, 2, 3).
    Assigns:
      - Tier 1: Full structure (Headgroup + All acyl chains detected + Mass balance closed)
      - Tier 2: Molecular Species (All acyl chains detected + Mass balance closed; headgroup tolerated absent)
      - Tier 3: Species/Partial (Only 1 chain observed or only headgroup observed; orphan chains)
      - Tier 4: Unmatched (Neither chain nor headgroup matched)
    """
    c_name = candidate.get('name', '')
    ck = candidate.get('class_key', '')
    key_id = candidate.get('class_keyID', '') or c_name
    adduct = candidate.get('adduct', '') or ''
    orig_score = float(candidate.get('final_score', candidate.get('score', 0)) or 0)
    prec_mz = float(spectrum.get('precursor_mz', 0.0))
    polarity = spectrum.get('polarity', 'negative')
    charge = int(spectrum.get('charge', -1 if polarity == 'negative' else 1) or (-1 if polarity == 'negative' else 1))
    peaks = spectrum.get('peaks', [])
    base_i = float(spectrum.get('base_peak_intensity') or (max(p[1] for p in peaks) if peaks else 1000.0))

    # 1. Parse chains
    chains = extract_candidate_chains(candidate)

    # 2. Check headgroup & backbone diagnostic ions and neutral losses
    has_hg, has_bb, hg_evidence, hg_indices = detect_headgroup_evidence(spectrum, candidate, ck, adduct, polarity)

    # 3. Check chain evidence & mass balance
    chain_status = 'None'
    mass_balance_closed = False
    delta_ppm = 999.0
    chain_intensity = 0.0
    explained_chains = []
    matched_peak_indices = set(hg_indices)
    used_chain_peak_indices = set()

    # Collect matched product indices and keys (excluding unfragmented precursor ion)
    matched_details = candidate.get('details', {}).get('matched', [])
    for m in matched_details:
        pi = m.get('peak_index')
        obs_mz = float(m.get('observed_mz', 0.0) or 0.0)
        if pi is not None:
            # Precursor ion peak itself (within 1.5 Da of prec_mz) must NOT be counted as a fragment
            if prec_mz > 0 and abs(obs_mz - prec_mz) <= 1.5:
                continue
            matched_peak_indices.add(pi)

    is_glycolipid = ck in ('MGDG', 'DGDG', 'SQDG', 'MGMG', 'DGMG', 'SQMG', 'DGTS', 'DGTA', 'DGCC', 'SMGDG', 'ADGGA', 'DGGA', 'LDGTS', 'LDGTA', 'LDGCC', 'EtherMGDG', 'EtherDGDG', 'EtherSMGDG')
    is_cl = (ck in ('CL', 'MLCL', 'DLCL') or ck.endswith('CL') or len(chains) == 4)
    is_tg = (ck in ('TG', 'EtherTG', 'OxTG') or ck.endswith('TG') or len(chains) == 3) and not is_glycolipid and not is_cl
    is_dg = (ck == 'DG' or (ck.endswith('DG') and not is_glycolipid and not is_tg)) and not is_cl
    is_mg = (ck in ('MG', 'MAG') or (ck.startswith('MG') and ck not in ('MGDG', 'MGMG', 'EtherMGDG', 'EtherSMGDG')))
    is_ce = (ck == 'CE')
    is_dap = (ck in ('DAP', 'DiAcylP', 'Phthalate') or 'phthalate' in c_name.lower())
    
    first_c = 0
    if len(chains) == 1:
        _, first_c, _ = parse_chain_string(chains[0])
    is_lyso = (
        ck.startswith('L') or 
        (ck in LYSO_BACKBONE_DELTA_NEG and not is_mg and not is_glycolipid) or
        (ck in ('PC', 'PE', 'PG', 'PI', 'PS', 'PA') and len(chains) == 1 and (first_c <= 24 or prec_mz < 650.0))
    ) and ck not in ('LBPA', 'BMP', 'LNAPE', 'LDGTS', 'LDGTA', 'LDGCC')

    tier = 4

    if is_tg and (len(chains) == 3 or len(chains) == 1):
        tg_res = verify_tg_mass_balance(prec_mz, adduct, chains, peaks, candidate=candidate)
        tier = tg_res['tier']
        chain_status = tg_res['status']
        mass_balance_closed = tg_res['mass_balance_closed']
        delta_ppm = tg_res['delta_ppm']
        explained_chains = [{'chain': c, 'intensity': 100.0} for c in tg_res['explained_chains']]
        chain_intensity = sum(m.get('intensity', 0.0) for m in tg_res['matched_dg_ions'])
        for m in tg_res['matched_dg_ions']:
            if m.get('peak_index') is not None:
                matched_peak_indices.add(m['peak_index'])

    elif is_dap:
        # Dialkyl Phthalates (DAP):
        # Closed precursor mass balance + diagnostic headgroup (149.0233 / 167.0339 in pos, 165.0193 in neg)
        diff_c = 999.0
        if candidate and candidate.get('precursor_theoretical_mz'):
            theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
            if theo_c > 0:
                diff_c = abs(prec_mz - theo_c)
                if diff_c / prec_mz * 1e6 <= 25.0 or diff_c <= 0.025:
                    mass_balance_closed = True
                    delta_ppm = (prec_mz - theo_c) / prec_mz * 1e6

        if mass_balance_closed:
            if has_hg:
                tier = 1
                chain_status = 'Tier1_DAP_Reporter_And_Precursor_Closed'
            else:
                tier = 2
                chain_status = 'Tier2_DAP_Precursor_Closed'
            explained_chains = [{'chain': c, 'intensity': 100.0} for c in chains]
        elif has_hg:
            tier = 3
            chain_status = 'Tier3_DAP_Reporter_Only'
        else:
            tier = 4
            chain_status = 'Tier4_DAP_Unmatched'

    elif is_dg and len(chains) == 2:
        dg_res = verify_dg_mass_balance(prec_mz, adduct, polarity, chains, peaks, detected_fas, candidate=candidate)
        tier = dg_res['tier']
        chain_status = dg_res['status']
        mass_balance_closed = dg_res['mass_balance_closed']
        delta_ppm = dg_res['delta_ppm']
        explained_chains = [{'chain': c, 'intensity': 100.0} for c in dg_res['explained_chains']]
        chain_intensity = sum(m.get('intensity', 0.0) for m in dg_res.get('matched_ions', []))
        for m in dg_res.get('matched_ions', []):
            if m.get('peak_index') is not None:
                matched_peak_indices.add(m['peak_index'])

    elif is_mg and len(chains) >= 1:
        mg_res = verify_mg_mass_balance(prec_mz, adduct, polarity, chains, peaks, detected_fas, candidate=candidate)
        tier = mg_res['tier']
        chain_status = mg_res['status']
        mass_balance_closed = mg_res['mass_balance_closed']
        delta_ppm = mg_res['delta_ppm']
        explained_chains = [{'chain': c, 'intensity': 100.0} for c in mg_res['explained_chains']]
        chain_intensity = sum(m.get('intensity', 0.0) for m in mg_res.get('matched_ions', []))
        for m in mg_res.get('matched_ions', []):
            if m.get('peak_index') is not None:
                matched_peak_indices.add(m['peak_index'])

    elif is_glycolipid and len(chains) >= 1:
        glyco_res = verify_glycolipid_mass_balance(prec_mz, ck, adduct, polarity, chains, peaks, detected_fas, candidate=candidate)
        tier = glyco_res['tier']
        chain_status = glyco_res['status']
        mass_balance_closed = glyco_res['mass_balance_closed']
        has_hg = glyco_res.get('has_headgroup', has_hg)
        delta_ppm = glyco_res['delta_ppm']
        explained_chains = [{'chain': c, 'intensity': 100.0} for c in glyco_res['explained_chains']]
        chain_intensity = sum(m.get('intensity', 0.0) for m in glyco_res.get('matched_ions', []))
        for m in glyco_res.get('matched_ions', []):
            if m.get('peak_index') is not None:
                matched_peak_indices.add(m['peak_index'])
        if ck in ('MGMG', 'DGMG', 'SQMG'):
            if mass_balance_closed and has_hg and len(explained_chains) >= 1:
                tier = 1
                chain_status = 'Tier1_Monoacyl_Headgroup_And_Chain_Closed'
            elif mass_balance_closed and (has_hg or len(explained_chains) >= 1):
                tier = 2
                chain_status = 'Tier2_Monoacyl_Closed'

    elif is_ce and len(chains) >= 1:
        ce_res = verify_ce_mass_balance(prec_mz, adduct, polarity, chains, peaks, detected_fas, candidate=candidate)
        tier = ce_res['tier']
        chain_status = ce_res['status']
        mass_balance_closed = ce_res['mass_balance_closed']
        has_hg = ce_res.get('has_headgroup', has_hg)
        delta_ppm = ce_res['delta_ppm']
        explained_chains = [{'chain': c, 'intensity': 100.0} for c in ce_res['explained_chains']]
        chain_intensity = sum(m.get('intensity', 0.0) for m in ce_res.get('matched_ions', []))
        for m in ce_res.get('matched_ions', []):
            if m.get('peak_index') is not None:
                matched_peak_indices.add(m['peak_index'])

    elif is_cl:
        # Cardiolipin (CL: 4 chains, MLCL: 3 chains, DLCL: 2 chains, or sum composition)
        detected_cl_chains = []
        for ch in chains:
            det, info = is_chain_detected(ch, detected_fas, matched_details, base_intensity=base_i, polarity='negative' if charge < 0 else 'positive', used_peak_indices=used_chain_peak_indices)
            if det and info:
                detected_cl_chains.append(info['chain'])
                chain_intensity += info.get('intensity', 0.0)
                explained_chains.append(info)
        if len(chains) in (2, 3, 4):
            mass_balance_closed, delta_ppm = verify_cl_mass_balance(prec_mz, chains, charge, adduct)
        else:
            mass_balance_closed = False
            delta_ppm = 999.0
        if not mass_balance_closed and candidate.get('precursor_theoretical_mz'):
            theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
            if theo_c > 0 and (abs(prec_mz - theo_c) <= 0.03 or abs(prec_mz - theo_c) / prec_mz * 1e6 <= 25.0):
                mass_balance_closed = True
                delta_ppm = (prec_mz - theo_c) / prec_mz * 1e6
        if len(detected_cl_chains) == len(chains) and mass_balance_closed:
            chain_status = 'All_Chains_Closed'
        elif len(detected_cl_chains) >= 1:
            chain_status = f'Partial_{len(detected_cl_chains)}_Chains'

        if mass_balance_closed and chain_status == 'All_Chains_Closed' and has_hg:
            tier = 1
        elif mass_balance_closed and chain_status == 'All_Chains_Closed':
            tier = 2
        elif len(explained_chains) >= 1 or has_hg or has_bb:
            tier = 3
        else:
            tier = 4

    elif is_lyso and len(chains) >= 1:
        # Lyso Glycerophospholipid (1 chain)
        ch1 = chains[0]
        det, info = is_chain_detected(ch1, detected_fas, matched_details, base_intensity=base_i, polarity=polarity, used_peak_indices=used_chain_peak_indices)
        if det and info:
            chain_status = 'Single_Chain_Detected'
            chain_intensity += info.get('intensity', 0.0)
            explained_chains.append(info)
        mass_balance_closed, delta_ppm = verify_lyso_mass_balance(prec_mz, ck, ch1, adduct, polarity, candidate)
        prefix, c_cnt, db_cnt = parse_chain_string(ch1)
        if c_cnt > 26 or (c_cnt < 6 and c_cnt > 0):
            tier = 4
            mass_balance_closed = False
            chain_status = 'Lyso_Chain_Length_Conflict'
        elif chain_status == 'Single_Chain_Detected' and mass_balance_closed:
            chain_status = 'Monoacyl_Closed'
            if not explained_chains:
                explained_chains.append({'chain': ch1, 'intensity': 100.0})

            if has_hg:
                tier = 1  # Tier 1: Full monoacyl structure (Headgroup + Acyl Chain + Closed Mass Balance)
            else:
                tier = 2  # Tier 2: Monoacyl Molecular Species
        elif (has_hg or has_bb) and mass_balance_closed:
            chain_status = 'Monoacyl_Precursor_Closed'
            if not explained_chains:
                explained_chains.append({'chain': ch1, 'intensity': 100.0})
            tier = 2 if has_hg else 3
        elif chain_status == 'Single_Chain_Detected' or has_hg or has_bb:
            tier = 3
        else:
            tier = 4

    elif len(chains) == 2:
        # Diacyl Glycerophospholipid (2 chains: R1, R2)
        r1, r2 = chains[0], chains[1]
        p1, c1, db1 = parse_chain_string(r1)
        p2, c2, db2 = parse_chain_string(r2)

        is_ether_pl = (ck in ('PE', 'EtherPE', 'PG', 'EtherPG', 'PS', 'EtherPS', 'PI', 'EtherPI', 'PC', 'EtherPC', 'PA', 'EtherPA')) and (p1 in ('O-', 'P-') or p2 in ('O-', 'P-'))
        if is_ether_pl:
            # MS-DIAL 5 / LipidBlast Dedicated Ether-PL CID Fragmentation Model:
            # Sn-1 ether bond does NOT cleave into free carboxylate in negative CID.
            # Only sn-2 ester bond cleaves to generate [FA_ester - H]-.
            eth_chain, eth_p, c_eth, db_eth = (r1, p1, c1, db1) if p1 in ('O-', 'P-') else (r2, p2, c2, db2)
            est_chain, est_p, c_est, db_est = (r2, p2, c2, db2) if p1 in ('O-', 'P-') else (r1, p1, c1, db1)

            det_est, info_est = is_chain_detected(est_chain, detected_fas, matched_details, base_intensity=base_i, polarity=polarity, used_peak_indices=used_chain_peak_indices)
            mass_balance_closed, delta_ppm = verify_diacyl_mass_balance(prec_mz, ck, r1, r2, adduct, polarity, peaks, candidate=candidate)
            if not mass_balance_closed and candidate.get('precursor_theoretical_mz'):
                theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
                if theo_c > 0 and (abs(prec_mz - theo_c) <= 0.03 or abs(prec_mz - theo_c) / prec_mz * 1e6 <= 25.0):
                    mass_balance_closed = True
                    delta_ppm = (prec_mz - theo_c) / prec_mz * 1e6

            fa_est_neutral = calc_fa_exact_mass(c_est, db_est)
            min_valid_inten = max(100.0, 0.005 * base_i)
            if polarity == 'negative':
                theo_nl_fa = prec_mz - fa_est_neutral
                theo_lyso_pe = prec_mz - (fa_est_neutral - 18.010565)
                has_ether_nl = any(
                    (abs(p[0] - theo_nl_fa) <= 0.03 or abs(p[0] - theo_nl_fa) / max(theo_nl_fa, 1.0) * 1e6 <= 25.0) or
                    (abs(p[0] - theo_lyso_pe) <= 0.03 or abs(p[0] - theo_lyso_pe) / max(theo_lyso_pe, 1.0) * 1e6 <= 25.0)
                    for p in peaks
                )
                if ck in ('PE', 'EtherPE'):
                    has_pl_hg = has_hg or any(
                        (abs(p[0] - 140.0118) <= 0.02 or abs(p[0] - 196.0375) <= 0.02) and p[1] >= min_valid_inten for p in peaks
                    )
                elif ck in ('PC', 'EtherPC'):
                    has_pl_hg = has_hg or any(
                        (abs(p[0] - 168.0426) <= 0.02 or abs(p[0] - 224.0688) <= 0.02) and p[1] >= min_valid_inten for p in peaks
                    )
                elif ck in ('PG', 'EtherPG'):
                    has_pl_hg = has_hg or any(
                        (abs(p[0] - 171.0064) <= 0.02 or abs(p[0] - 227.0326) <= 0.02) and p[1] >= min_valid_inten for p in peaks
                    )
                elif ck in ('PI', 'EtherPI'):
                    has_pl_hg = has_hg or any(
                        (abs(p[0] - 241.0118) <= 0.02 or abs(p[0] - 297.0376) <= 0.02) and p[1] >= min_valid_inten for p in peaks
                    )
                else:
                    has_pl_hg = has_hg
            else:
                theo_nl_hg = prec_mz - 141.0190
                theo_nl_fa = prec_mz - fa_est_neutral
                has_ether_nl = any(
                    abs(p[0] - theo_nl_fa) <= 0.03 or abs(p[0] - theo_nl_fa) / max(theo_nl_fa, 1.0) * 1e6 <= 25.0
                    for p in peaks
                )
                if ck in ('PE', 'EtherPE'):
                    has_pl_hg = has_hg or any(
                        (abs(p[0] - theo_nl_hg) <= 0.02 or abs(p[0] - 142.0264) <= 0.02) and p[1] >= min_valid_inten for p in peaks
                    )
                    if any(m.get('product_key', '') in ('NL[PE]', 'NL[141]', 'NL[headgroup]') for m in matched_details):
                        has_pl_hg = True
                elif ck in ('PC', 'EtherPC'):
                    is_sodiated = any(x in (adduct or '').lower() for x in ('+na', '[m+na]+'))
                    has_pl_hg = has_hg or (not is_sodiated and any(
                        abs(p[0] - 184.0739) <= 0.085 and p[1] >= min_valid_inten for p in peaks
                    ))
                else:
                    has_pl_hg = has_hg
                if any(m.get('product_key', '') in (f"NL[{est_chain}]", f"M-{est_chain}", f"R2-OH") for m in matched_details):
                    det_est = True

            if det_est and info_est:
                explained_chains.append(info_est)
                chain_intensity += info_est.get('intensity', 0.0)

            if mass_balance_closed and det_est:
                total_eth_c = c_eth + c_est
                if total_eth_c > 44 and not (has_ether_nl and has_pl_hg and chain_intensity >= max(100.0, 0.05 * base_i)):
                    chain_status = 'Ether_UltraLong_Decoy_Demoted'
                    tier = 3
                    explained_chains.append({'chain': eth_chain, 'intensity': 50.0})
                elif has_ether_nl or has_pl_hg:
                    chain_status = 'Ether_Sn2_Closed'
                    tier = 1  # Full molecular species!
                    has_hg = True if has_pl_hg else has_hg
                    explained_chains.append({'chain': eth_chain, 'intensity': 50.0})
                else:
                    chain_status = 'Ether_Sn2_Closed_No_HG'
                    tier = 2
                    explained_chains.append({'chain': eth_chain, 'intensity': 50.0})
            elif mass_balance_closed and (has_ether_nl or has_pl_hg):
                chain_status = 'Ether_Partial'
                # A candidate with 0 resolved chains cannot be Tier 2 Molecular Species!
                tier = 3
            elif det_est or has_pl_hg or has_ether_nl:
                chain_status = 'Ether_Partial'
                tier = 3
            else:
                tier = 4

        else:
            # Standard Diacyl Glycerophospholipid (both chains ester)
            det1, info1 = is_chain_detected(r1, detected_fas, matched_details, base_intensity=base_i, polarity=polarity, used_peak_indices=used_chain_peak_indices)
            det2, info2 = is_chain_detected(r2, detected_fas, matched_details, base_intensity=base_i, polarity=polarity, used_peak_indices=used_chain_peak_indices)

            if det1 and info1:
                explained_chains.append(info1)
                chain_intensity += info1.get('intensity', 0.0)
            if det2 and info2 and r2 != r1:
                explained_chains.append(info2)
                chain_intensity += info2.get('intensity', 0.0)

            mass_balance_closed, delta_ppm = verify_diacyl_mass_balance(prec_mz, ck, r1, r2, adduct, polarity, peaks, candidate=candidate)
            if not mass_balance_closed and candidate.get('precursor_theoretical_mz'):
                theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
                if theo_c > 0 and (abs(prec_mz - theo_c) <= 0.03 or abs(prec_mz - theo_c) / prec_mz * 1e6 <= 25.0):
                    mass_balance_closed = True
                    delta_ppm = (prec_mz - theo_c) / prec_mz * 1e6

            if r1 == r2 and det1 and info1:
                c_inten = float(info1.get('intensity', 0.0) or 0.0)
                is_sym_valid = (c_inten >= max(50.0, 0.01 * base_i)) if polarity == 'positive' else (c_inten >= max(20.0, 0.005 * base_i))
                if is_sym_valid:
                    det2 = True
                    info2 = dict(info1, is_symmetrical=True)
                    explained_chains.append(info2)
                    chain_intensity += c_inten

            if det1 and det2 and mass_balance_closed:
                chain_status = 'Both_Closed'
            elif det1 and det2:
                chain_status = 'Both_Detected_Open'
            elif det1:
                chain_status = 'Single_R1'
            elif det2:
                chain_status = 'Single_R2'

            conf1 = float(info1.get('confidence', 1.0) or 1.0) if info1 else 0.0
            conf2 = float(info2.get('confidence', 1.0) or 1.0) if info2 else 0.0
            min_conf = min(conf1, conf2)

            total_diacyl_c = c1 + c2
            if total_diacyl_c > 44 and not has_hg and chain_intensity < max(100.0, 0.05 * base_i):
                tier = 3  # Ultra-long diacyl PL without confirmed headgroup and substantial chain intensity cannot be Tier 1/2
            elif mass_balance_closed and chain_status == 'Both_Closed' and has_hg:
                tier = 1 if min_conf >= 0.35 else 2  # Adequate confidence (rel_i >= 0.5%) required for Tier 1 Full Structure
            elif mass_balance_closed and chain_status == 'Both_Closed':
                tier = 2  # Molecular Species (Both Chains + Closed Mass Balance, Headgroup tolerated absent)
            elif chain_status.startswith('Single') or chain_status == 'Both_Detected_Open' or has_hg or has_bb:
                tier = 3  # Partial / Orphan chain or Headgroup only
            else:
                tier = 4  # Unmatched
    else:
        tier = 4

    # Precursor theoretical mass fallback for sum-composition or single-chain lipids (strictly NOT for CL)
    if ck != 'CL' and not mass_balance_closed and delta_ppm == 999.0 and candidate.get('precursor_theoretical_mz'):
        theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
        if theo_c > 0:
            diff_c = abs(prec_mz - theo_c)
            ppm_c = diff_c / prec_mz * 1e6
            if ppm_c <= 25.0:
                mass_balance_closed = True
                delta_ppm = (prec_mz - theo_c) / prec_mz * 1e6

    # For sum-composition candidates (e.g. PE(38:7), PG(34:1), PI(36:4), PS(38:4)):
    # If headgroup/backbone is confirmed AND mass balance is closed, this is verified at sum-composition level (Tier 3)
    if len(chains) == 1 and not is_lyso and not is_mg and not is_ce:
        prefix, c_cnt, db_cnt = parse_chain_string(chains[0])
        if ck in ('PC', 'PE', 'PG', 'PI', 'PS', 'PA', 'PMe', 'PEth') and c_cnt < 24:
            tier = 4
            mass_balance_closed = False
            chain_status = 'Monoacyl_Carbon_Conflict'
        elif (has_hg or has_bb) and mass_balance_closed:
            tier = 3
            chain_status = 'Sum_Composition_Headgroup_Closed'
        elif (has_hg or has_bb or explained_chains):
            tier = 3
            chain_status = 'Partial_Headgroup_Or_Chain'
        else:
            tier = 4

    # 4. Determine Evidence Tier (Benchmark 1: Tiered Evidence Ladder)
    is_sym = False
    if len(chains) == 2 and chains[0] == chains[1]:
        if len(explained_chains) == 2 and any(isinstance(c, dict) and c.get('is_symmetrical') for c in explained_chains):
            is_sym = True

    if is_sym:
        continuous_coverage = 1.0
    elif explained_chains and isinstance(explained_chains[0], dict) and 'confidence' in explained_chains[0]:
        continuous_coverage = sum(float(c.get('confidence', 1.0) or 1.0) for c in explained_chains) / max(len(chains), 1)
    else:
        continuous_coverage = len(explained_chains) / max(len(chains), 1)
    chain_coverage = min(1.0, continuous_coverage)

    # 5. Co-elution and explained intensity analysis (Benchmark 2)
    exp_frac, co_el_frac, co_el_peaks = analyze_co_elution_and_explained_energy(
        peaks, matched_peak_indices, base_i, prec_mz=prec_mz
    )

    # 6. Quantitative Arbitration Priority Score:
    tier_base_score = {1: 100000.0, 2: 50000.0, 3: 10000.0, 4: 0.0}[tier]
    ppm_bonus = max(0.0, 50.0 - abs(delta_ppm)) if mass_balance_closed else 0.0
    hg_bonus = 5000.0 if has_hg else (1000.0 if has_bb else 0.0)

    sn2_bonus = tg_res.get('sn2_kinetic_bonus', 0.0) if (is_tg and 'tg_res' in locals()) else 0.0

    arbitration_score = (
        tier_base_score +
        hg_bonus +
        ppm_bonus * 10.0 +
        chain_coverage * 1000.0 +
        chain_intensity * 0.1 +
        exp_frac * 500.0 +
        sn2_bonus +
        orig_score
    )

    tier_names = {
        1: "Tier 1: Full Structure (Headgroup + All Chains + Closed Mass Balance)",
        2: "Tier 2: Molecular Species (All Chains + Closed Mass Balance)",
        3: "Tier 3: Partial Structure (Single Chain / Headgroup Only)",
        4: "Tier 4: Unmatched"
    }

    return {
        'candidate_id': candidate.get('candidate_id', c_name),
        'name': c_name,
        'class_keyID': key_id,
        'class_key': ck,
        'adduct': adduct,
        'evidence_tier': tier,
        'evidence_tier_name': tier_names[tier],
        'chain_status': chain_status,
        'chain_coverage': chain_coverage,
        'mass_balance_closed': mass_balance_closed,
        'delta_ppm': delta_ppm,
        'has_headgroup': has_hg,
        'has_backbone': has_bb,
        'headgroup_evidence': hg_evidence,
        'explained_chains': [c['chain'] for c in explained_chains],
        'chains_expected': chains,
        'chain_intensity': chain_intensity,
        'explained_intensity_fraction': exp_frac,
        'co_eluting_fraction': co_el_frac,
        'co_eluting_peaks_count': len(co_el_peaks),
        'sn2_kinetic_ratio': tg_res.get('sn2_kinetic_ratio') if (is_tg and 'tg_res' in locals()) else None,
        'sn2_kinetic_consistency': tg_res.get('sn2_kinetic_consistency', False) if (is_tg and 'tg_res' in locals()) else False,
        'sn2_kinetic_penalty': tg_res.get('sn2_kinetic_penalty', False) if (is_tg and 'tg_res' in locals()) else False,
        'arbitration_score': arbitration_score,
        'orig_score': orig_score,
        'formula': candidate.get('formula') or '',
        'precursor_theoretical_mz': float(candidate.get('precursor_theoretical_mz') or 0.0),
        'orig_obj': candidate
    }


def arbitrate_candidate_list(results: List[Dict[str, Any]], spectrum: Dict[str, Any]) -> List[Dict[str, Any]]:
    """
    Arbitrate and re-rank candidate list based on the 4 Foundational Benchmarks.
    Resolves cross-class conflicts (e.g. PE vs PC, PG vs LBPA, PG vs CL, PC vs DG) and co-eluting mixtures.
    Preserves Group A stability while correcting Group B misidentifications.
    """
    if not results or len(results) <= 1:
        return results

    # Delegate to specialized sphingolipid, sterol, bile acid, prenol core (Cluster 10) if applicable
    sphingo_sterol_classes = {
        'Cer', 'SM', 'HexCer', 'Hex2Cer', 'Sulfatides', 'SHexCer', 'ASHexCer', 'Gangliosides', 'Phosphoceramides',
        'CerPE', 'IPC', 'CerP', 'CerPG', 'SPB', 'SPBP', 'CE', 'SE', 'Sterol_Esters', 'SterolEsters',
        'BA', 'CA', 'CDCA', 'DCA', 'LCA', 'UDCA', 'GCA', 'GCDCA', 'GDCA', 'GLCA', 'GUDCA',
        'TCA', 'TCDCA', 'TDCA', 'TLCA', 'TUDCA', 'BASulfate', 'BAHex', 'FreeBileAcid', 'GlycineBileAcid', 'TaurineBileAcid',
        'FC', 'FC[D7]', 'Cholesterol', 'Campesterol', 'Sitosterol', 'Stigmasterol', 'Ergosterol',
        'Brassicasterol', 'Desmosterol', 'Dihydrocholesterol', 'Dehydroergosterol', 'Zymosterol', 'Vitamin D', 'VitaminD',
        'SSulfate', 'Cholesterol Sulfate', 'Cholesterol_Sulfate',
        'CoQ', 'CoQ6', 'CoQ7', 'CoQ8', 'CoQ9', 'CoQ10', 'Coenzyme Q', 'Coenzyme_Q', 'Ubiquinone',
        'alpha-Tocopherol', 'beta-Tocopherol', 'gamma-Tocopherol', 'delta-Tocopherol', 'Tocopherol', 'Tocopherols', 'Vitamin E', 'VitaminE'
    }
    gp_classes = {'PE', 'PC', 'PG', 'PS', 'PI', 'PA', 'CL', 'LPC', 'LPE', 'LPG', 'LPI', 'LPS', 'LPA'}
    top0_ck = results[0].get('class_key', '')
    top0_name = results[0].get('name', '')
    top0_is_gp = top0_ck in gp_classes
    top0_is_sphingo_sterol = top0_ck in sphingo_sterol_classes or any(sc in top0_name.lower() for sc in ('cer', 'sm', 'coq', 'tocoph', 'cholic', 'cholest', 'bile', 'ergost', 'sitost', 'sulfate'))

    if top0_is_sphingo_sterol or (not top0_is_gp and any(r.get('class_key') in sphingo_sterol_classes for r in results[:10])):
        from lipid_agent.analysis.sphingolipid_sterol_evidence_core import arbitrate_sphingolipid_candidates
        return arbitrate_sphingolipid_candidates(results, spectrum)

    peaks = spectrum.get('peaks', [])
    polarity = spectrum.get('polarity', 'negative')
    detected_fas = detect_carboxylate_anions(peaks) if polarity == 'negative' else {}

    dossiers = []
    for r in results:
        d = build_candidate_evidence_dossier(r, spectrum, detected_fas)
        dossiers.append(d)

    top1 = dossiers[0]

    # Group A Stability:
    if top1['evidence_tier'] == 1:
        return results

    if top1['evidence_tier'] == 2:
        tier1_cands = [d for d in dossiers[1:] if d['evidence_tier'] == 1]
        if not tier1_cands:
            return results

    # Group B Correction:
    tier1_cands = [d for d in dossiers if d['evidence_tier'] == 1]
    tier2_cands = [d for d in dossiers if d['evidence_tier'] == 2]

    best_cands = tier1_cands if tier1_cands else tier2_cands
    if best_cands:
        gp_cands = [d for d in best_cands if d['has_headgroup'] or d['has_backbone'] or d['class_key'] in CLASS_DIAGNOSTICS]
        pool = gp_cands if gp_cands else best_cands

        pool.sort(
            key=lambda x: (
                1.0 if x['has_headgroup'] else (0.5 if x['has_backbone'] else 0.0),
                x['chain_coverage'],
                x['explained_intensity_fraction'],
                -abs(x['delta_ppm']),
                x['chain_intensity'],
                x['arbitration_score'],
                x['orig_score']
            ),
            reverse=True
        )
        winner = pool[0]
        rest = [d['orig_obj'] for d in dossiers if d['candidate_id'] != winner['candidate_id']]
        return [winner['orig_obj']] + rest

    # Fallback for Tier 3: if top1 is missing headgroup but a lower candidate has headgroup diagnostic
    hg_cands = [d for d in dossiers[1:] if d['has_headgroup']]
    if not top1['has_headgroup'] and hg_cands:
        hg_cands.sort(key=lambda x: (x['chain_coverage'], x['arbitration_score'], x['orig_score']), reverse=True)
        winner = hg_cands[0]
        rest = [d['orig_obj'] for d in dossiers if d['candidate_id'] != winner['candidate_id']]
        return [winner['orig_obj']] + rest

    return results
