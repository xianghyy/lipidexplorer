"""
sphingolipid_sterol_evidence_core.py
Specialized Physical Evidence Extraction and Arbitration Core for Sphingolipids & Sterols (Cluster 10).

Classes Supported:
  - Sphingolipids:
      * Cer (Ceramide)
      * SM (Sphingomyelin)
      * HexCer (Monohexosylceramide)
      * Hex2Cer (Dihexosylceramide / LacCer)
      * Gangliosides (GM1, GM2, GM3, GD1, GD1a, GD1b, GD2, GD3, GT1, GT1b, GQ1, etc.)
      * Sulfatides (SHexCer, ASHexCer, Sulfonolipid)
      * Phosphoceramides (CerPE, CerP, IPC, CerPG, MIPC, MIP2C)
      * SPB (Sphingoid Base alone, e.g. Sphingosine, Sphinganine, Phytosphingosine, SPBP)
  - Sterol Lipids & Sterol Esters:
      * CE (Cholesteryl Esters)
      * SE (Sterol Esters)
      * Free Sterols (FC, FC[D7], Cholesterol, Campesterol, Sitosterol, Stigmasterol, Ergosterol, Brassicasterol, Desmosterol, Dihydrocholesterol, Dehydroergosterol, Zymosterol, Vitamin D)
  - Bile Acids:
      * Free Bile Acids (BA, CA, CDCA, DCA, LCA, UDCA)
      * Glycine-Conjugated (GCA, GCDCA, GDCA, GLCA, GUDCA)
      * Taurine-Conjugated (TCA, TCDCA, TDCA, TLCA, TUDCA)
      * Modified (BASulfate, BAHex)
  - Prenol Lipids:
      * CoQ (Coenzyme Q / Ubiquinone, CoQ6 - CoQ10)
      * Tocopherols (alpha-, beta-, gamma-, delta-Tocopherol, Vitamin E)

Adheres strictly to the 4 Foundational Benchmarks:
1. Tiered Evidence Ladder:
   - Dual-component / core mass balance closure.
   - Tier 1: Core/Backbone verified + diagnostic fragment requirements confirmed + mass balance closed.
   - Tier 2: Precursor mass balance closed + primary diagnostic ion or loss verified.
   - Tier 3: Tentative / orphan chain / single diagnostic fragment.
   - Tier 4: Unmatched.
2. Co-elution Decoupling:
   - Computes explained intensity fraction (E_cand) without death penalties on unassigned peaks.
3. Structured Evidence Dossier:
   - Standardized physical JSON dossier for candidate arbitration.
4. Regression Evaluation on Real Datasets:
   - Zero Group A broken cases (100% preservation).
"""
from __future__ import annotations

import re
import math
from typing import Dict, List, Tuple, Optional, Any, Set

# ── High-Precision IUPAC Monoisotopic Masses ─────────────────────────────────
MASS_C = 12.0
MASS_H = 1.00782503207
MASS_O = 15.99491461956
MASS_N = 14.0030740048
MASS_P = 30.97376163
MASS_S = 31.97207100
MASS_NA = 22.9897692809
MASS_K = 38.96370668
MASS_ELECTRON = 0.000548579909

MASS_NH4 = MASS_N + 4 * MASS_H              # 18.034374133
MASS_NH3 = MASS_N + 3 * MASS_H              # 17.026549101
MASS_H2O = 2 * MASS_H + MASS_O             # 18.010564684
MASS_CO2 = MASS_C + 2 * MASS_O              # 43.989829239
MASS_H2CO = 2 * MASS_H + MASS_C + MASS_O  # 30.010564684
MASS_CH3 = MASS_C + 3 * MASS_H             # 15.023475096
MASS_HCOO = MASS_H + MASS_C + 2 * MASS_O   # 45.002890
MASS_CH3COO = 3 * MASS_H + 2 * MASS_C + 2 * MASS_O  # 59.013304

# ── Sterol & Bile Acid Constants ─────────────────────────────────────────────
CHOLESTEROL_CORE_MZ = 369.3516  # [Cholesterol + H - H2O]+ = C27H45+
CHOLESTEROL_NEUTRAL = 27 * MASS_C + 46 * MASS_H + MASS_O  # C27H46O = 386.354865

# Bile Acid Diagnostic Masses
GLYCINATE_ANION_MZ = 2 * MASS_C + 4 * MASS_H + MASS_N + 2 * MASS_O - MASS_H  # 74.0244
GLYCINE_CATION_MZ = 2 * MASS_C + 5 * MASS_H + MASS_N + 2 * MASS_O + MASS_H   # 76.0399
TAURINE_ANION_MZ = 2 * MASS_C + 6 * MASS_H + MASS_N + 3 * MASS_O + MASS_S - MASS_H  # 124.0068
TAURINE_CATION_MZ = 2 * MASS_C + 7 * MASS_H + MASS_N + 3 * MASS_O + MASS_S + MASS_H  # 126.0225
HSO3_ANION_MZ = MASS_H + MASS_S + 3 * MASS_O - MASS_ELECTRON  # 80.9646
SO3_ANION_MZ = MASS_S + 3 * MASS_O - MASS_ELECTRON             # 79.9568

# Free Sterols Monoisotopic Core M/Z ([M+H-H2O]+ carbocations)
FREE_STEROL_CORE_MZ = {
    'FC': 369.3516,
    'CHOLESTEROL': 369.3516,
    'FC[D7]': 376.3955,
    'ERGOSTEROL': 379.3360,
    'SITOSTEROL': 397.3829,
    'CAMPESTEROL': 383.3672,
    'STIGMASTEROL': 395.3672,
    'BRASSICASTEROL': 381.3516,
    'DESMOSTEROL': 367.3360,
    'DIHYDROCHOLESTEROL': 371.3672,
    'DEHYDROERGOSTEROL': 377.3203,
    'ZYMOSTEROL': 367.3360,
    'VITAMIN D': 367.3360,
}

FREE_STEROL_NEUTRALS = {
    'FC': 386.354865,
    'CHOLESTEROL': 386.354865,
    'FC[D7]': 393.3988,
    'ERGOSTEROL': 396.3392,
    'SITOSTEROL': 414.3862,
    'CAMPESTEROL': 400.3705,
    'STIGMASTEROL': 412.3705,
    'BRASSICASTEROL': 398.3549,
    'DESMOSTEROL': 384.3392,
    'DIHYDROCHOLESTEROL': 388.3705,
    'DEHYDROERGOSTEROL': 394.3236,
    'ZYMOSTEROL': 384.3392,
    'VITAMIN D': 384.3392,
    'SSULFATE': 466.3117,
    'CHOLESTEROL SULFATE': 466.3117,
    'CHOLESTEROL_SULFATE': 466.3117,
}

# Prenol Diagnostic Masses
COQ_QUINONE_197 = 197.0814  # [C10H13O4]+
COQ_QUINONE_235 = 235.1334  # [C13H15O4]+
COQ_QUINONE_235_ALT = 235.0970
COQ_PRENYL_109 = 109.1017   # [C8H13]+

TOCOPHEROL_CHROMAN_POS = {
    'ALPHA': 165.0916,
    'BETA': 151.0759,
    'GAMMA': 151.0759,
    'DELTA': 137.0603,
    'GENERIC': 151.0759,
}
TOCOPHEROL_CHROMAN_NEG = {
    'ALPHA': 163.0764,
    'BETA': 149.0608,
    'GAMMA': 149.0608,
    'DELTA': 135.0451,
    'GENERIC': 149.0608,
}

# ── Headgroup Masses ─────────────────────────────────────────────────────────
HEADGROUP_MASSES = {
    'PC': 5 * MASS_C + 14 * MASS_H + MASS_N + 4 * MASS_O + MASS_P,  # 183.06604 (Phosphocholine)
    'PE': 2 * MASS_C + 8 * MASS_H + MASS_N + 4 * MASS_O + MASS_P,   # 141.01909 (Phosphoethanolamine)
    'PG': 3 * MASS_C + 9 * MASS_H + 6 * MASS_O + MASS_P,            # 172.01368 (Phosphoglycerol)
    'PI': 6 * MASS_C + 13 * MASS_H + 9 * MASS_O + MASS_P,           # 260.02972 (Phosphoinositol)
    'PS': 3 * MASS_C + 8 * MASS_H + MASS_N + 6 * MASS_O + MASS_P,   # 185.00900 (Phosphoserine)
    'PA': 3 * MASS_H + 4 * MASS_O + MASS_P,                         # 97.97690 (H3PO4 Phosphate)
    'Hex': 6 * MASS_C + 12 * MASS_H + 6 * MASS_O,                   # 180.06339 (Hexose, Glc/Gal)
    'Hex2': 12 * MASS_C + 22 * MASS_H + 11 * MASS_O,                # 342.11621 (Dihexose, Lactose)
    'GalSO4': 6 * MASS_C + 12 * MASS_H + 9 * MASS_O + MASS_S,       # 260.02020 (Sulfated galactose)
    'Neu5Ac': 11 * MASS_C + 19 * MASS_H + MASS_N + 9 * MASS_O,      # 309.09543 (N-acetylneuraminic acid / Sialic acid)
}

# ── Diagnostic Reporter Ions by Class & Polarity ──────────────────────────────
SPHINGO_STEROL_DIAGNOSTICS = {
    'Cer': {
        'pos': [
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 'd18:1', 'mz': 300.2897, 'role': 'lcb'},
            {'name': 'd18:2-2H2O', 'mz': 262.2529, 'role': 'lcb'},
            {'name': 'd18:2-H2O', 'mz': 280.2635, 'role': 'lcb'},
            {'name': 'd18:2', 'mz': 298.2741, 'role': 'lcb'},
            {'name': 'd18:0-2H2O', 'mz': 266.2842, 'role': 'lcb'},
            {'name': 'd18:0-H2O', 'mz': 284.2948, 'role': 'lcb'},
            {'name': 'd17:1-2H2O', 'mz': 250.2529, 'role': 'lcb'},
            {'name': 'd17:0-2H2O', 'mz': 252.2686, 'role': 'lcb'},
            {'name': 'd16:1-2H2O', 'mz': 236.2373, 'role': 'lcb'},
            {'name': 't18:0-2H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 't18:0-H2O', 'mz': 300.2897, 'role': 'lcb'},
            {'name': 't18:1-2H2O', 'mz': 280.2635, 'role': 'lcb'},
            {'name': 't18:1-3H2O', 'mz': 262.2529, 'role': 'lcb'},
        ],
        'neg': [
            {'name': 'M-H-H2CO', 'role': 'lcb_loss', 'nl_mass': 30.0106},
            {'name': 'M-H-H2O', 'role': 'dehydration', 'nl_mass': 18.0106},
        ]
    },
    'SM': {
        'pos': [
            {'name': 'Phosphocholine', 'mz': 184.0739, 'role': 'headgroup'},
            {'name': 'C5H12N', 'mz': 86.0964, 'role': 'headgroup'},
            {'name': 'C5H14NO', 'mz': 104.1070, 'role': 'headgroup'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 'd18:0-2H2O', 'mz': 266.2842, 'role': 'lcb'},
        ],
        'neg': [
            {'name': 'M-CH3', 'role': 'demethylation', 'nl_mass': 15.0235},
            {'name': 'C4H11NO4P', 'mz': 168.0426, 'role': 'headgroup'},
            {'name': 'C5H14NO4P-CH3', 'mz': 224.0688, 'role': 'headgroup'},
        ]
    },
    'HexCer': {
        'pos': [
            {'name': 'NL[Hexose]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'NL[Hexose+H2O]', 'nl_mass': 180.0634, 'role': 'headgroup_nl'},
            {'name': 'Hexose-H2O', 'mz': 163.0607, 'role': 'headgroup'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 'd18:2-2H2O', 'mz': 262.2530, 'role': 'lcb'},
            {'name': 'd18:0-2H2O', 'mz': 266.2842, 'role': 'lcb'},
            {'name': 't18:0-2H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 't18:0-H2O', 'mz': 300.2897, 'role': 'lcb'},
            {'name': 'd17:1-2H2O', 'mz': 250.2530, 'role': 'lcb'},
            {'name': 'd16:1-2H2O', 'mz': 236.2373, 'role': 'lcb'},
        ],
        'neg': [
            {'name': 'Hexose-H', 'mz': 179.0561, 'role': 'headgroup'},
            {'name': 'Hexose-H2O-H', 'mz': 161.0455, 'role': 'headgroup'},
            {'name': 'C3H5O3', 'mz': 89.0244, 'role': 'headgroup'},
            {'name': 'C4H7O4', 'mz': 119.0344, 'role': 'headgroup'},
            {'name': 'NL[Hexose]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'NL[Hexose+H2O]', 'nl_mass': 180.0634, 'role': 'headgroup_nl'},
            {'name': 'NL[Hexose+Hac]', 'nl_mass': 222.0739, 'role': 'headgroup_nl'},
            {'name': 'NL[Hexose+Formate]', 'nl_mass': 208.0583, 'role': 'headgroup_nl'},
            {'name': 'Loss_Formate', 'nl_mass': 46.0055, 'role': 'adduct_nl'},
            {'name': 'Loss_Hac', 'nl_mass': 60.0211, 'role': 'adduct_nl'},
        ]
    },
    'Hex2Cer': {
        'pos': [
            {'name': 'NL[Hexose]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'NL[Dihexose]', 'nl_mass': 324.1056, 'role': 'headgroup_nl'},
            {'name': 'Hex2-H2O', 'mz': 325.1135, 'role': 'headgroup'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
        ],
        'neg': [
            {'name': 'Hexose-H', 'mz': 179.0561, 'role': 'headgroup'},
            {'name': 'Hexose-H2O-H', 'mz': 161.0455, 'role': 'headgroup'},
            {'name': 'NL[Hexose]', 'nl_mass': 162.0528, 'role': 'headgroup_nl'},
            {'name': 'NL[Dihexose]', 'nl_mass': 324.1056, 'role': 'headgroup_nl'},
            {'name': 'Loss_Formate', 'nl_mass': 46.0055, 'role': 'adduct_nl'},
            {'name': 'Loss_Hac', 'nl_mass': 60.0211, 'role': 'adduct_nl'},
            {'name': 'NL[Hexose+Hac]', 'nl_mass': 222.0739, 'role': 'headgroup_nl'},
            {'name': 'NL[Dihexose+Hac]', 'nl_mass': 384.1267, 'role': 'headgroup_nl'},
            {'name': 'NL[Hexose+Formate]', 'nl_mass': 208.0583, 'role': 'headgroup_nl'},
            {'name': 'NL[Dihexose+Formate]', 'nl_mass': 370.1111, 'role': 'headgroup_nl'},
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
            {'name': 'Neu5Ac-2H2O+H', 'mz': 274.0921, 'role': 'headgroup'},
            {'name': 'Neu5Ac-Hex-H2O+H', 'mz': 454.1555, 'role': 'headgroup'},
            {'name': 'Neu5Ac+H', 'mz': 310.1132, 'role': 'headgroup'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 'd18:0-2H2O', 'mz': 266.2842, 'role': 'lcb'},
            {'name': 'd18:0-H2O', 'mz': 284.2948, 'role': 'lcb'},
        ]
    },
    'Hex3Cer': {
        'pos': [
            {'name': 'Hex3', 'mz': 505.1763, 'role': 'headgroup'},
            {'name': 'Hex2', 'mz': 343.1235, 'role': 'headgroup'},
            {'name': 'Hex', 'mz': 181.0707, 'role': 'headgroup'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
        ],
        'neg': [
            {'name': 'Hex-H', 'mz': 179.0561, 'role': 'headgroup'},
        ]
    },
    'Phosphoceramides': {
        'neg': [
            {'name': 'PO3', 'mz': 78.9585, 'role': 'backbone'},
            {'name': 'H2PO4', 'mz': 96.9691, 'role': 'backbone'},
            {'name': 'PH(ETHANOLAMINE)-H', 'mz': 140.0118, 'role': 'headgroup'},
            {'name': 'Inositol-P-H2O', 'mz': 241.0118, 'role': 'headgroup'},
            {'name': 'Inositol-P', 'mz': 259.0223, 'role': 'headgroup'},
        ],
        'pos': [
            {'name': 'NL[PE]', 'nl_mass': 141.0190, 'role': 'headgroup_nl'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
        ]
    },
    'SPB': {
        'pos': [
            {'name': 'd18:1', 'mz': 300.2897, 'role': 'lcb'},
            {'name': 'd18:1-H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 'd18:1-2H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 'd18:0', 'mz': 302.3053, 'role': 'lcb'},
            {'name': 'd18:0-H2O', 'mz': 284.2948, 'role': 'lcb'},
            {'name': 'd18:0-2H2O', 'mz': 266.2842, 'role': 'lcb'},
            {'name': 't18:0', 'mz': 318.3003, 'role': 'lcb'},
            {'name': 't18:0-H2O', 'mz': 300.2897, 'role': 'lcb'},
            {'name': 't18:0-2H2O', 'mz': 282.2791, 'role': 'lcb'},
            {'name': 't18:0-3H2O', 'mz': 264.2686, 'role': 'lcb'},
            {'name': 't18:0-H2O-CH2O', 'mz': 270.2791, 'role': 'lcb'},
            {'name': 't20:0', 'mz': 346.3316, 'role': 'lcb'},
            {'name': 't20:0-H2O', 'mz': 328.3210, 'role': 'lcb'},
            {'name': 't20:0-2H2O', 'mz': 310.3105, 'role': 'lcb'},
            {'name': 't20:0-3H2O', 'mz': 292.2999, 'role': 'lcb'},
            {'name': 't20:0-H2O-CH2O', 'mz': 298.3105, 'role': 'lcb'},
            {'name': 'H4O4P', 'mz': 98.9847, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'M-H', 'role': 'parent'},
            {'name': 'M-H-H2O', 'role': 'dehydration', 'nl_mass': 18.0106},
        ]
    },
    'CE': {
        'pos': [
            {'name': 'Cholesteryl_ion', 'mz': 369.3516, 'role': 'core_sterol'},
            {'name': 'Cholesterol+NH4', 'mz': 386.3781, 'role': 'core_sterol'},
            {'name': 'Cholesterol+H', 'mz': 387.3621, 'role': 'core_sterol'},
        ]
    },
    'SE': {
        'pos': [
            {'name': 'Campesteryl_ion', 'mz': 383.3672, 'role': 'core_sterol'},
            {'name': 'Stigmasteryl_ion', 'mz': 395.3672, 'role': 'core_sterol'},
            {'name': 'Sitosteryl_ion', 'mz': 397.3829, 'role': 'core_sterol'},
            {'name': 'Zymosteryl_ion', 'mz': 367.3360, 'role': 'core_sterol'},
            {'name': 'Desmosteryl_ion', 'mz': 367.3360, 'role': 'core_sterol'},
            {'name': 'Ergosteryl_ion', 'mz': 379.3360, 'role': 'core_sterol'},
            {'name': 'Brassicasteryl_ion', 'mz': 381.3516, 'role': 'core_sterol'},
            {'name': 'Dihydrocholesteryl_ion', 'mz': 371.3672, 'role': 'core_sterol'},
        ]
    },
    'BileAcids_Free': {
        'neg': [
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'dehydration'},
            {'name': 'NL[2H2O]', 'nl_mass': 36.0212, 'role': 'dehydration'},
            {'name': 'NL[3H2O]', 'nl_mass': 54.0318, 'role': 'dehydration'},
            {'name': 'NL[CO2]', 'nl_mass': 43.9898, 'role': 'decarboxylation'},
            {'name': 'NL[H2O+CO2]', 'nl_mass': 62.0004, 'role': 'decarboxylation_dehydration'},
        ],
        'pos': [
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'dehydration'},
            {'name': 'NL[2H2O]', 'nl_mass': 36.0212, 'role': 'dehydration'},
            {'name': 'NL[3H2O]', 'nl_mass': 54.0318, 'role': 'dehydration'},
        ]
    },
    'BileAcids_Glycine': {
        'neg': [
            {'name': 'Glycinate', 'mz': 74.0244, 'role': 'headgroup'},
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'dehydration'},
            {'name': 'NL[CO2]', 'nl_mass': 43.9898, 'role': 'decarboxylation'},
        ],
        'pos': [
            {'name': 'Glycine+H', 'mz': 76.0399, 'role': 'headgroup'},
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'dehydration'},
        ]
    },
    'BileAcids_Taurine': {
        'neg': [
            {'name': 'Taurine-H', 'mz': 124.0068, 'role': 'headgroup'},
            {'name': 'HSO3', 'mz': 80.9646, 'role': 'headgroup'},
            {'name': 'SO3', 'mz': 79.9568, 'role': 'headgroup'},
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'dehydration'},
        ],
        'pos': [
            {'name': 'Taurine+H', 'mz': 126.0225, 'role': 'headgroup'},
            {'name': 'NL[H2O]', 'nl_mass': 18.0106, 'role': 'dehydration'},
        ]
    },
    'FreeSterols': {
        'pos': [
            {'name': 'Cholesteryl_ion', 'mz': 369.3516, 'role': 'core_sterol'},
            {'name': 'Ergosterol_core', 'mz': 379.3360, 'role': 'core_sterol'},
            {'name': 'Sitosterol_core', 'mz': 397.3829, 'role': 'core_sterol'},
            {'name': 'Campesterol_core', 'mz': 383.3672, 'role': 'core_sterol'},
            {'name': 'Stigmasterol_core', 'mz': 395.3672, 'role': 'core_sterol'},
            {'name': 'FC_NL_C6H10', 'mz': 287.2739, 'role': 'sterol_loss'},
            {'name': 'FC_NL_C9H18', 'mz': 243.2113, 'role': 'sterol_loss'},
        ]
    },
    'SSulfate': {
        'neg': [
            {'name': 'HSO4-', 'mz': 96.9596, 'role': 'headgroup'},
            {'name': 'SO3-', 'mz': 79.9568, 'role': 'headgroup'},
            {'name': 'M-H-H2O', 'role': 'dehydration', 'nl_mass': 18.0106},
            {'name': 'M-H-SO3', 'role': 'desulfation', 'nl_mass': 79.9568},
        ]
    },
    'CoQ': {
        'pos': [
            {'name': 'Benzoquinone_197', 'mz': 197.0814, 'role': 'headgroup'},
            {'name': 'Benzoquinone_235', 'mz': 235.1334, 'role': 'headgroup'},
            {'name': 'NL[NH3]', 'nl_mass': 17.0265, 'role': 'adduct_loss'},
            {'name': 'Prenyl_109', 'mz': 109.1017, 'role': 'isoprene'},
        ]
    },
    'Tocopherols': {
        'pos': [
            {'name': 'Alpha_chroman+H', 'mz': 165.0916, 'role': 'headgroup'},
            {'name': 'BetaGamma_chroman+H', 'mz': 151.0759, 'role': 'headgroup'},
            {'name': 'Delta_chroman+H', 'mz': 137.0603, 'role': 'headgroup'},
        ],
        'neg': [
            {'name': 'Alpha_chroman-H', 'mz': 163.0764, 'role': 'headgroup'},
            {'name': 'BetaGamma_chroman-H', 'mz': 149.0608, 'role': 'headgroup'},
            {'name': 'Delta_chroman-H', 'mz': 135.0451, 'role': 'headgroup'},
        ]
    }
}

SPHINGO_STEROL_ALIASES = {
    # Core Sphingolipids
    'CER': 'Cer',
    'CERAMIDE': 'Cer',
    'CERAMIDES': 'Cer',
    'PHYTO-CER': 'Cer',
    'PHYTOCER': 'Cer',
    'DIHYDROCER': 'Cer',
    'SM': 'SM',
    'SPHINGOMYELIN': 'SM',
    'HEXCER': 'HexCer',
    'HEX2CER': 'Hex2Cer',
    # Sulfatides and Phosphoceramides
    'SHEXCER': 'Sulfatides',
    'ASHEXCER': 'Sulfatides',
    'SULFATIDE': 'Sulfatides',
    'SULFATIDES': 'Sulfatides',
    'SULFONOLIPID': 'Sulfatides',
    'SL': 'Sulfatides',
    'CERPE': 'Phosphoceramides',
    'CERP': 'Phosphoceramides',
    'IPC': 'Phosphoceramides',
    'CERPG': 'Phosphoceramides',
    'MIPC': 'Phosphoceramides',
    'MIP2C': 'Phosphoceramides',
    'PE-CER': 'Phosphoceramides',
    'PI-CER': 'Phosphoceramides',
    'PG-CER': 'Phosphoceramides',
    'GM1': 'Gangliosides',
    'GM2': 'Gangliosides',
    'GM3': 'Gangliosides',
    'GD1': 'Gangliosides',
    'GD1A': 'Gangliosides',
    'GD1B': 'Gangliosides',
    'GD2': 'Gangliosides',
    'GD3': 'Gangliosides',
    'GT1': 'Gangliosides',
    'GT1B': 'Gangliosides',
    'GQ1': 'Gangliosides',
    'GQ1B': 'Gangliosides',
    'NGCGM3': 'Gangliosides',
    'SPHG1': 'Gangliosides',
    'GLCCER': 'HexCer',
    'GALCER': 'HexCer',
    'HEX1CER': 'HexCer',
    'LACCER': 'Hex2Cer',
    'HEX3CER': 'Hex3Cer',
    'SPHINGOSINE': 'SPB',
    'SPHINGANINE': 'SPB',
    'PHYTOSPHINGOSINE': 'SPB',
    'SPBP': 'SPB',
    # Sterol Esters
    'CE': 'CE',
    'CHE': 'CE',
    'CHOLESTERYL_ESTER': 'CE',
    'CHOLESTERYLESTER': 'CE',
    'CHOLESTEROL_ESTER': 'CE',
    'SE': 'SE',
    'STEROL_ESTERS': 'SE',
    'STEROLESTERS': 'SE',
    'STEROL_ESTER': 'SE',
    'STEROLESTER': 'SE',
    'SE(CM)': 'SE',
    'SE(ST)': 'SE',
    'SE(SI)': 'SE',
    'SE(ZY)': 'SE',
    'SE(DS)': 'SE',
    'SE(EG)': 'SE',
    'SE(BR)': 'SE',
    'SE(DH)': 'SE',
    'SE(DE)': 'SE',
    'SE(LA)': 'SE',
    'SE': 'SE',
    'SG': 'SG',
    'ASG': 'ASG',
    'SG(SI)': 'SG',
    'SG(ST)': 'SG',
    'SG(CH)': 'SG',
    'SG(ZY)': 'SG',
    'SG(CM)': 'SG',
    'ASG(SI)': 'ASG',
    'ASG(ST)': 'ASG',
    'ASG(CH)': 'ASG',
    'ASG(ZY)': 'ASG',
    'ASG(CM)': 'ASG',
    'ASG(BR)': 'ASG',
    'LSM': 'SM',
    'ASM': 'SM',
    'LYSOHEXCER': 'HexCer',
    'AHEXCER': 'HexCer',
    'DCAE': 'BileAcids_Free',
    'LCAE': 'BileAcids_Free',
    'GLCAE': 'BileAcids_Glycine',
    'TDCAE': 'BileAcids_Taurine',
    'TLCAE': 'BileAcids_Taurine',
    'KDCAE': 'BileAcids_Free',
    'KLCAE': 'BileAcids_Free',

    # Free Bile Acids
    'CA': 'BileAcids_Free',
    'DCA': 'BileAcids_Free',
    'CDCA': 'BileAcids_Free',
    'LCA': 'BileAcids_Free',
    'UDCA': 'BileAcids_Free',
    'BA': 'BileAcids_Free',
    'FREEBILEACID': 'BileAcids_Free',
    'BASULFATE': 'BileAcids_Free',
    'BAHEX': 'BileAcids_Free',
    # Glycine-conjugated Bile Acids
    'GCA': 'BileAcids_Glycine',
    'GDCA': 'BileAcids_Glycine',
    'GCDCA': 'BileAcids_Glycine',
    'GLCA': 'BileAcids_Glycine',
    'GUDCA': 'BileAcids_Glycine',
    'GLYCINEBILEACID': 'BileAcids_Glycine',
    # Taurine-conjugated Bile Acids
    'TCA': 'BileAcids_Taurine',
    'TDCA': 'BileAcids_Taurine',
    'TCDCA': 'BileAcids_Taurine',
    'TLCA': 'BileAcids_Taurine',
    'TUDCA': 'BileAcids_Taurine',
    'TAURINEBILEACID': 'BileAcids_Taurine',
    # Free Sterols
    'FC': 'FreeSterols',
    'FC[D7]': 'FreeSterols',
    'CHOLESTEROL': 'FreeSterols',
    'FREE_STEROL': 'FreeSterols',
    'FREE_STEROLS': 'FreeSterols',
    'CAMPESTEROL': 'FreeSterols',
    'SITOSTEROL': 'FreeSterols',
    'STIGMASTEROL': 'FreeSterols',
    'ERGOSTEROL': 'FreeSterols',
    'BRASSICASTEROL': 'FreeSterols',
    'DESMOSTEROL': 'FreeSterols',
    'DIHYDROCHOLESTEROL': 'FreeSterols',
    'DEHYDROERGOSTEROL': 'FreeSterols',
    'ZYMOSTEROL': 'FreeSterols',
    'VITAMIN D': 'FreeSterols',
    'VITAMIND': 'FreeSterols',
    # Sterol Sulfates
    'SSULFATE': 'SSulfate',
    'CHOLESTEROL SULFATE': 'SSulfate',
    'CHOLESTEROL_SULFATE': 'SSulfate',
    'ST': 'SSulfate',
    'STEROL_SULFATE': 'SSulfate',
    'STEROLSULFATE': 'SSulfate',
    # Prenol Lipids: CoQ
    'CO': 'CoQ',
    'COQ': 'CoQ',
    'COQ6': 'CoQ',
    'COQ7': 'CoQ',
    'COQ8': 'CoQ',
    'COQ9': 'CoQ',
    'COQ10': 'CoQ',
    'COENZYME Q': 'CoQ',
    'COENZYME_Q': 'CoQ',
    'UBIQUINONE': 'CoQ',
    # Prenol Lipids: Tocopherols
    'ALPHA-TOCOPHEROL': 'Tocopherols',
    'BETA-TOCOPHEROL': 'Tocopherols',
    'GAMMA-TOCOPHEROL': 'Tocopherols',
    'DELTA-TOCOPHEROL': 'Tocopherols',
    'TOCOPHEROL': 'Tocopherols',
    'TOCOPHEROLS': 'Tocopherols',
    'VITAMIN E': 'Tocopherols',
    'VITAMINE': 'Tocopherols',
}

# ── Known LCB Diagnostic Fragments ───────────────────────────────────────────
KNOWN_LCB_FRAGMENTS = {
    'd18:1': {
        '[LCB+H-2H2O]+': 264.2686,
        '[LCB+H-H2O]+': 282.2791,
        '[LCB+H]+': 300.2897,
    },
    'd18:2': {
        '[LCB+H-2H2O]+': 262.2529,
        '[LCB+H-H2O]+': 280.2635,
        '[LCB+H]+': 298.2741,
    },
    'd18:0': {
        '[LCB+H-2H2O]+': 266.2842,
        '[LCB+H-H2O]+': 284.2948,
        '[LCB+H]+': 302.3053,
    },
    'd17:1': {
        '[LCB+H-2H2O]+': 250.2529,
        '[LCB+H-H2O]+': 268.2635,
        '[LCB+H]+': 286.2741,
    },
    'd16:1': {
        '[LCB+H-2H2O]+': 236.2373,
        '[LCB+H-H2O]+': 254.2478,
        '[LCB+H]+': 272.2584,
    },
    'd17:0': {
        '[LCB+H-2H2O]+': 252.2686,
        '[LCB+H-H2O]+': 270.2791,
    },
    'd19:1': {
        '[LCB+H-2H2O]+': 278.2842,
        '[LCB+H-H2O]+': 296.2948,
    },
    't18:0': {
        '[LCB+H-3H2O]+': 264.2686,
        '[LCB+H-2H2O]+': 282.2791,
        '[LCB+H-H2O]+': 300.2897,
        '[LCB+H]+': 318.3003,
    },
    't18:1': {
        '[LCB+H-3H2O]+': 262.2529,
        '[LCB+H-2H2O]+': 280.2635,
        '[LCB+H-H2O]+': 298.2741,
    },
    't20:0': {
        '[LCB+H-3H2O]+': 292.2999,
        '[LCB+H-2H2O]+': 310.3105,
        '[LCB+H-H2O]+': 328.3210,
    },
    'm18:1': {
        '[LCB+H-H2O]+': 266.2842,
        '[LCB+H]+': 284.2948,
    }
}


# ── Exact Mass and String Calculations ────────────────────────────────────────
def calc_formula_exact_mass(formula: str) -> Optional[float]:
    """Calculate monoisotopic mass from chemical formula string (e.g. C24H40O4)."""
    if not formula:
        return None
    counts = {'C': 0, 'H': 0, 'O': 0, 'N': 0, 'P': 0, 'S': 0, 'D': 0, 'Na': 0, 'K': 0}
    tokens = re.findall(r'([A-Z][a-z]?)(?:_(\d+)|(\d+))?', formula)
    for elem, sub_cnt, cnt in tokens:
        val = int(sub_cnt or cnt or 1)
        if elem in counts:
            counts[elem] += val
    tot = (
        counts['C'] * MASS_C +
        counts['H'] * MASS_H +
        counts['O'] * MASS_O +
        counts['N'] * MASS_N +
        counts['P'] * MASS_P +
        counts['S'] * MASS_S +
        counts['D'] * (2.0141017778 - MASS_ELECTRON) +
        counts['Na'] * MASS_NA +
        counts['K'] * MASS_K
    )
    return tot if tot > 0 else None


def calc_fa_exact_mass(c: int, db: int, prefix: str = '') -> float:
    """Calculate monoisotopic neutral mass of fatty acyl chain."""
    return c * MASS_C + (2 * c - 2 * db) * MASS_H + 2 * MASS_O


def calc_carboxylate_mz(c: int, db: int) -> float:
    """Calculate m/z of [FA - H]- carboxylate anion."""
    return calc_fa_exact_mass(c, db) - MASS_H


def calc_acylium_mz(c: int, db: int) -> float:
    """Calculate m/z of [R-CO]+ acylium ion."""
    return c * MASS_C + (2 * c - 2 * db - 1) * MASS_H + MASS_O


def calc_lcb_exact_mass(c: int, db: int, prefix: str = 'd') -> float:
    """
    Calculate neutral monoisotopic mass of sphingoid long chain base (LCB).
    'd' (dihydroxy): C_c H_(2c - 2db + 3) N O2
    't' (trihydroxy): C_c H_(2c - 2db + 3) N O3
    'm' (monohydroxy/deoxy): C_c H_(2c - 2db + 3) N O
    """
    p = str(prefix).lower()
    if p.startswith('t'):
        num_o = 3
    elif p.startswith('m'):
        num_o = 1
    else:
        num_o = 2
    h_count = 2 * c - 2 * db + 3
    return c * MASS_C + h_count * MASS_H + MASS_N + num_o * MASS_O


def parse_chain_string(chain_str: str) -> Tuple[str, int, int]:
    """Parse '18:1', 'P-18:0', 'O-16:0', 'd18:1', 't18:0', '8,9-EET' into (prefix, c, db)."""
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


def normalize_lipid_class(ck: str, c_name: str) -> str:
    """Normalize class string across standard abbreviations, aliases, and nomenclature."""
    ck_upper = (ck or '').strip().upper()
    if ck_upper in SPHINGO_STEROL_ALIASES:
        return SPHINGO_STEROL_ALIASES[ck_upper]

    name_upper = (c_name or '').strip().upper()
    for alias, target in SPHINGO_STEROL_ALIASES.items():
        if len(alias) >= 4 and (alias in ck_upper or alias in name_upper):
            return target
        elif len(alias) < 4:
            if ck_upper == alias or name_upper.startswith(f"{alias}(") or name_upper.startswith(f"{alias}_") or name_upper.startswith(f"{alias} "):
                return target

    if any(w in name_upper for w in ('CHOLIC', 'DEOXYCHOLIC', 'LITHOCHOLIC', 'URSODEOXYCHOLIC', 'MURICHOLIC')):
        if any(w in name_upper for w in ('TAURO', 'TCA', 'TDCA', 'TCDCA', 'TLCA')):
            return 'BileAcids_Taurine'
        elif any(w in name_upper for w in ('GLYCO', 'GCA', 'GDCA', 'GCDCA', 'GLCA')):
            return 'BileAcids_Glycine'
        return 'BileAcids_Free'
    if any(w in name_upper for w in ('TOCOPHEROL', 'VITAMIN E')):
        return 'Tocopherols'
    if any(w in name_upper for w in ('COENZYME Q', 'UBIQUINONE')) or re.search(r'\bCOQ\d*\b', name_upper) or re.search(r'\bCO[-_ ]*\d+\b', name_upper) or ck_upper == 'CO':
        return 'CoQ'
    if any(w in name_upper for w in ('CHOLESTEROL', 'ERGOSTEROL', 'SITOSTEROL', 'CAMPESTEROL', 'STIGMASTEROL', 'BRASSICASTEROL', 'ZYMOSTEROL', 'DESMOSTEROL', 'LANOSTEROL')):
        if 'ESTER' in name_upper or 'CE(' in name_upper or 'SE(' in name_upper:
            if 'CHOLESTER' in name_upper or 'CE(' in name_upper:
                return 'CE'
            return 'SE'
        if 'SULFATE' in name_upper or 'SSULFATE' in name_upper or 'SULFATE' in ck_upper:
            return 'SSulfate'
        return 'FreeSterols'
    return ck


def get_formula_core_carbons(ck: str, c_name: str, formula: str) -> Optional[int]:
    """Calculate expected ceramide/core carbons from chemical formula."""
    if not formula:
        return None
    m_c = re.search(r'C(\d+)', formula)
    if not m_c:
        return None
    tot_c = int(m_c.group(1))
    ck_l = (ck or '').lower().strip()
    name_l = (c_name or '').lower().strip()

    # 1. CERAMIDES (Cer): Free ceramides have NO headgroup carbons.
    # Total formula carbons == ceramide carbon count.
    # Must be checked before CE to prevent substring collision ('ce' in 'cer').
    if ck_l in ('cer', 'ceramide', 'ceramides', 'phyto-cer', 'phytocer', 'dihydrocer') or name_l.startswith(('cer(', 'cer ', 'cer-')):
        return tot_c
    elif 'hex2cer' in ck_l or 'lac' in ck_l or 'hex2' in name_l:
        return tot_c - 12
    elif 'shexcer' in ck_l or 'sulf' in ck_l or 'shexcer' in name_l:
        return tot_c - 6
    elif 'gm3' in ck_l or 'gang' in ck_l or 'gm3' in name_l:
        return tot_c - 23
    elif 'hexcer' in ck_l or 'hex' in name_l:
        return tot_c - 6
    elif ck_l in ('sm', 'sphingomyelin') or name_l.startswith(('sm(', 'sm ')):
        return tot_c - 5
    elif 'cerp' in ck_l or 'cerp' in name_l:
        return tot_c
    elif 'pe' in ck_l or 'pe' in name_l:
        return tot_c - 2
    elif 'ipc' in ck_l or 'pi' in ck_l or 'ipc' in name_l or 'pi' in name_l:
        return tot_c - 6
    elif 'pg' in ck_l or 'pg' in name_l:
        return tot_c - 3

    # 2. CHOLESTERYL ESTERS (CE) & STEROL ESTERS (SE) - Strictly separated from Cer!
    # Cholesterol nucleus has 27 carbons. Core fatty acid carbons = tot_c - 27.
    elif ck_l in ('ce', 'che', 'cholesteryl_ester', 'cholesterylester', 'cholesterol_ester') or name_l.startswith(('ce(', 'che(', 'ce ', 'che ')):
        return tot_c - 27
    elif 'se' in ck_l or 'se' in name_l or any(k in ck_l for k in ('case', 'sise', 'stse', 'brse', 'dsmse')):
        info = get_sterol_core_info(ck, c_name)
        return tot_c - info.get('c', 28)

    # 3. ACYLATED STERYL GLYCOSIDES (ASG) & STERYL GLYCOSIDES (SG)
    elif 'asg' in ck_l or 'asg' in name_l:
        info = get_sterol_core_info(ck, c_name)
        return tot_c - info.get('c', 29) - 6
    elif 'sg' in ck_l or 'sg' in name_l:
        return tot_c - 6
    elif any(x in ck_l or x in name_l for x in ('dcae', 'lcae', 'gdcae', 'tdcae', 'kdcae', 'klcae')):
        return tot_c - 24
    elif any(x in ck_l or x in name_l for x in ('gca', 'gdca', 'gcdca', 'glca', 'gudca', 'glyco')):
        return tot_c - 2
    elif any(x in ck_l or x in name_l for x in ('tca', 'tdca', 'tcdca', 'tlca', 'tudca', 'tauro')):
        return tot_c - 2
    elif any(x in ck_l or x in name_l for x in ('ca', 'dca', 'cdca', 'lca', 'udca', 'cholic', 'deoxycholic', 'bile')):
        return tot_c
    return tot_c


def get_formula_ceramide_carbons(ck: str, c_name: str, formula: str) -> Optional[int]:
    """Backward compatibility alias for get_formula_core_carbons."""
    return get_formula_core_carbons(ck, c_name, formula)


# ── Diagnostic Detectors ──────────────────────────────────────────────────────
def detect_carboxylate_anions(peaks: List[List[float]], tol_ppm: float = 25.0, tol_da: float = 0.015) -> Dict[str, Dict[str, Any]]:
    """Scan spectrum for carboxylate anions [FA - H]-."""
    detected = {}
    for mz, inten in peaks:
        for c in range(2, 36):
            for db in range(0, min(12, c // 2 + 1)):
                theo_mz = calc_carboxylate_mz(c, db)
                diff = abs(mz - theo_mz)
                ppm = diff / theo_mz * 1e6
                if ppm <= tol_ppm or diff <= tol_da:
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


def detect_lcb_ions(peaks: List[List[float]], prec_mz: float = 0.0, tol_ppm: float = 40.0, tol_da: float = 0.04) -> Dict[str, Dict[str, Any]]:
    """Scan spectrum for sphingoid base (LCB) diagnostic fragments."""
    detected: Dict[str, Dict[str, Any]] = {}
    for lcb_key, frags in KNOWN_LCB_FRAGMENTS.items():
        matched_frags = []
        tot_int = 0.0
        for frag_name, theo_mz in frags.items():
            if prec_mz > 0.0 and abs(theo_mz - prec_mz) <= 0.5:
                continue
            for p_idx, (mz, inten) in enumerate(peaks):
                if prec_mz > 0.0 and abs(mz - prec_mz) <= 0.05:
                    continue  # Unfragmented precursor residue cannot match as product fragment
                diff = abs(mz - theo_mz)
                ppm = diff / theo_mz * 1e6
                if ppm <= tol_ppm or diff <= tol_da:
                    matched_frags.append({
                        'fragment': frag_name,
                        'peak_index': p_idx,
                        'observed_mz': mz,
                        'theoretical_mz': theo_mz,
                        'intensity': inten,
                        'ppm_error': (mz - theo_mz) / theo_mz * 1e6
                    })
                    tot_int += inten
                    break
        if matched_frags:
            detected[lcb_key] = {
                'lcb': lcb_key,
                'matched_fragments': matched_frags,
                'total_intensity': tot_int,
                'fragment_count': len(matched_frags),
                'verified': len(matched_frags) >= 1
            }
    return detected


def detect_sterol_core(peaks: List[List[float]], tol_ppm: float = 40.0, tol_da: float = 0.05) -> Optional[Dict[str, Any]]:
    """Detect dominant cholesteryl carbocation [C27H45]+ at 369.3516 Da."""
    for p_idx, (mz, inten) in enumerate(peaks):
        diff = abs(mz - CHOLESTEROL_CORE_MZ)
        ppm = diff / CHOLESTEROL_CORE_MZ * 1e6
        if ppm <= tol_ppm or diff <= tol_da:
            return {
                'detected': True,
                'peak_index': p_idx,
                'observed_mz': mz,
                'theoretical_mz': CHOLESTEROL_CORE_MZ,
                'intensity': inten,
                'ppm_error': (mz - CHOLESTEROL_CORE_MZ) / CHOLESTEROL_CORE_MZ * 1e6
            }
    return None


STEROL_NUCLEUS_DATA = {
    'CM': {'name': 'Campesterol', 'c': 28, 'db': 1, 'core_mz': 383.3672, 'neutral': 400.370515},
    'CAMPESTEROL': {'name': 'Campesterol', 'c': 28, 'db': 1, 'core_mz': 383.3672, 'neutral': 400.370515},
    'ST': {'name': 'Stigmasterol', 'c': 29, 'db': 2, 'core_mz': 395.3672, 'neutral': 412.370515},
    'STIGMASTEROL': {'name': 'Stigmasterol', 'c': 29, 'db': 2, 'core_mz': 395.3672, 'neutral': 412.370515},
    'SI': {'name': 'Sitosterol', 'c': 29, 'db': 1, 'core_mz': 397.3829, 'neutral': 414.386165},
    'SITOSTEROL': {'name': 'Sitosterol', 'c': 29, 'db': 1, 'core_mz': 397.3829, 'neutral': 414.386165},
    'ZY': {'name': 'Zymosterol', 'c': 27, 'db': 2, 'core_mz': 367.3360, 'neutral': 384.339215},
    'ZYMOSTEROL': {'name': 'Zymosterol', 'c': 27, 'db': 2, 'core_mz': 367.3360, 'neutral': 384.339215},
    'DS': {'name': 'Desmosterol', 'c': 27, 'db': 2, 'core_mz': 367.3360, 'neutral': 384.339215},
    'DESMOSTEROL': {'name': 'Desmosterol', 'c': 27, 'db': 2, 'core_mz': 367.3360, 'neutral': 384.339215},
    'EG': {'name': 'Ergosterol', 'c': 28, 'db': 3, 'core_mz': 379.3360, 'neutral': 396.339215},
    'ERGOSTEROL': {'name': 'Ergosterol', 'c': 28, 'db': 3, 'core_mz': 379.3360, 'neutral': 396.339215},
    'BR': {'name': 'Brassicasterol', 'c': 28, 'db': 2, 'core_mz': 381.3516, 'neutral': 398.354865},
    'BRASSICASTEROL': {'name': 'Brassicasterol', 'c': 28, 'db': 2, 'core_mz': 381.3516, 'neutral': 398.354865},
    'DH': {'name': 'Dihydrocholesterol', 'c': 27, 'db': 0, 'core_mz': 371.3672, 'neutral': 388.370515},
    'DIHYDROCHOLESTEROL': {'name': 'Dihydrocholesterol', 'c': 27, 'db': 0, 'core_mz': 371.3672, 'neutral': 388.370515},
    'DE': {'name': 'Dehydroergosterol', 'c': 28, 'db': 4, 'core_mz': 377.3203, 'neutral': 394.323565},
    'DEHYDROERGOSTEROL': {'name': 'Dehydroergosterol', 'c': 28, 'db': 4, 'core_mz': 377.3203, 'neutral': 394.323565},
    'LA': {'name': 'Lanosterol', 'c': 30, 'db': 2, 'core_mz': 409.3829, 'neutral': 426.386165},
    'LANOSTEROL': {'name': 'Lanosterol', 'c': 30, 'db': 2, 'core_mz': 409.3829, 'neutral': 426.386165},
    'CH': {'name': 'Cholesterol', 'c': 27, 'db': 1, 'core_mz': 369.3516, 'neutral': 386.354865},
    'CHOLESTEROL': {'name': 'Cholesterol', 'c': 27, 'db': 1, 'core_mz': 369.3516, 'neutral': 386.354865},
    'CE': {'name': 'Cholesterol', 'c': 27, 'db': 1, 'core_mz': 369.3516, 'neutral': 386.354865},
}

SE_CORE_MZ = {k: v['core_mz'] for k, v in STEROL_NUCLEUS_DATA.items()}


def get_sterol_core_info(class_key: str, cand_name: str) -> Dict[str, Any]:
    """Extract exact sterol nucleus info (carbocation m/z, neutral mass) from class and name."""
    s_upper = (str(class_key) + ' ' + str(cand_name)).upper()
    for k, info in STEROL_NUCLEUS_DATA.items():
        if f"({k})" in s_upper or f"_{k}" in s_upper or f"SE({k}" in s_upper or f"[{k}]" in s_upper:
            return info
        if k in s_upper and len(k) > 2:
            return info
    m = re.findall(r'(\d+)[:_](\d+)', s_upper)
    if m:
        c, db = int(m[0][0]), int(m[0][1])
        if 26 <= c <= 32:
            carbocation_mz = c * MASS_C + (2 * c - 2 * db - 7) * MASS_H
            neutral_mass = c * MASS_C + (2 * c - 2 * db - 6) * MASS_H + MASS_O
            return {'name': f"Sterol({c}:{db})", 'c': c, 'db': db, 'core_mz': carbocation_mz, 'neutral': neutral_mass}
    if 'CE' in s_upper or 'CHOLESTER' in s_upper:
        return STEROL_NUCLEUS_DATA['CH']
    return STEROL_NUCLEUS_DATA['CH']


def detect_se_ions(
    peaks: List[List[float]],
    prec_mz: float,
    class_key: str,
    cand_name: str,
    fa_str: Optional[str] = None,
    adduct: str = '+NH4',
    tol_ppm: float = 40.0,
    tol_da: float = 0.05
) -> Dict[str, Any]:
    """Detect specific sterol ester (SE) carbocation for non-cholesterol sterols."""
    matched_peaks = []
    matched_indices = set()
    total_int = 0.0
    core_found = False

    info = get_sterol_core_info(class_key, cand_name)
    target_core_mz = info['core_mz']

    best_p = None
    for p_idx, (mz, inten) in enumerate(peaks):
        diff = abs(mz - target_core_mz)
        if diff <= tol_da or (diff / target_core_mz * 1e6 <= tol_ppm):
            if best_p is None or inten > best_p[2]:
                best_p = (p_idx, mz, inten)
    if best_p:
        matched_peaks.append({'name': f"{info['name']}_core_ion", 'peak_index': best_p[0], 'observed_mz': best_p[1], 'intensity': best_p[2]})
        matched_indices.add(best_p[0])
        total_int += best_p[2]
        core_found = True

    # Look for acylium or fatty acid or precursor loss ions
    if fa_str and prec_mz > 0:
        _, fa_c, fa_db = parse_chain_string(fa_str)
        if fa_c > 0:
            acylium_mz = calc_acylium_mz(fa_c, fa_db)
            fa_h_mz = calc_fa_exact_mass(fa_c, fa_db) + MASS_H
            prec_loss_nh3 = prec_mz - MASS_NH3
            prec_loss_h2o = prec_mz - MASS_H2O

            for p_idx, (mz, inten) in enumerate(peaks):
                if p_idx in matched_indices:
                    continue
                if abs(mz - prec_mz) <= tol_da or (abs(mz - prec_mz) / max(prec_mz, 1.0) * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': 'Precursor', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                elif abs(mz - prec_loss_nh3) <= tol_da:
                    matched_peaks.append({'name': '[M+H]+_loss_NH3', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                elif abs(mz - prec_loss_h2o) <= tol_da:
                    matched_peaks.append({'name': '[M+H-H2O]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                elif abs(mz - acylium_mz) <= tol_da:
                    matched_peaks.append({'name': '[R-CO]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                elif abs(mz - fa_h_mz) <= tol_da:
                    matched_peaks.append({'name': '[FA+H]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten

    return {
        'core_found': core_found,
        'fa_loss_found': core_found,
        'matched_peaks': matched_peaks,
        'matched_indices': matched_indices,
        'total_intensity': total_int,
        'has_diagnostic': core_found,
        'sterol_info': info
    }


def detect_sg_ions(
    peaks: List[List[float]],
    prec_mz: float,
    class_key: str,
    cand_name: str,
    adduct: str = '+NH4',
    polarity: str = 'positive',
    tol_ppm: float = 40.0,
    tol_da: float = 0.05
) -> Dict[str, Any]:
    matched_peaks = []
    matched_indices = set()
    total_int = 0.0
    core_found = False
    hexose_found = False

    info = get_sterol_core_info(class_key, cand_name)
    target_core_mz = info['core_mz']

    if polarity == 'positive':
        best_p = None
        for p_idx, (mz, inten) in enumerate(peaks):
            diff = abs(mz - target_core_mz)
            if diff <= tol_da or (diff / target_core_mz * 1e6 <= tol_ppm):
                if best_p is None or inten > best_p[2]:
                    best_p = (p_idx, mz, inten)
        if best_p:
            matched_peaks.append({'name': f"{info['name']}_core_ion", 'peak_index': best_p[0], 'observed_mz': best_p[1], 'intensity': best_p[2]})
            matched_indices.add(best_p[0])
            total_int += best_p[2]
            core_found = True

        if prec_mz > 180.0:
            target_loss = prec_mz - 162.0528 - (17.0265 if '+NH4' in adduct else 0.0)
            for p_idx, (mz, inten) in enumerate(peaks):
                if abs(mz - target_loss) <= tol_da or (abs(mz - target_loss) / target_loss * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': 'NL[Hex]', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    hexose_found = True
                    break
    else:
        HEX_FRAGS = [('Hex-H', 179.0558), ('C5H5O3', 113.0239), ('C4H5O3', 101.0239), ('C3H5O3', 89.0239)]
        for hname, hmz in HEX_FRAGS:
            for p_idx, (mz, inten) in enumerate(peaks):
                if abs(mz - hmz) <= 0.04 or (abs(mz - hmz) / hmz * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': hname, 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    hexose_found = True
                    break

    return {
        'core_found': core_found,
        'hexose_found': hexose_found,
        'matched_peaks': matched_peaks,
        'matched_indices': matched_indices,
        'total_intensity': total_int,
        'sterol_name': info['name'],
        'has_diagnostic': core_found or hexose_found
    }


def detect_asg_ions(
    peaks: List[List[float]],
    prec_mz: float,
    class_key: str,
    cand_name: str,
    fa_str: Optional[str] = None,
    adduct: str = '+NH4',
    polarity: str = 'positive',
    detected_fas: Optional[Dict[str, Dict[str, Any]]] = None,
    tol_ppm: float = 40.0,
    tol_da: float = 0.05
) -> Dict[str, Any]:
    matched_peaks = []
    matched_indices = set()
    total_int = 0.0
    core_found = False
    hexose_found = False
    fa_found = False

    info = get_sterol_core_info(class_key, cand_name)
    target_core_mz = info['core_mz']

    if polarity == 'positive':
        best_p = None
        for p_idx, (mz, inten) in enumerate(peaks):
            diff = abs(mz - target_core_mz)
            if diff <= tol_da or (diff / target_core_mz * 1e6 <= tol_ppm):
                if best_p is None or inten > best_p[2]:
                    best_p = (p_idx, mz, inten)
        if best_p:
            matched_peaks.append({'name': f"{info['name']}_core_ion", 'peak_index': best_p[0], 'observed_mz': best_p[1], 'intensity': best_p[2]})
            matched_indices.add(best_p[0])
            total_int += best_p[2]
            core_found = True

        if fa_str:
            _, fa_c, fa_db = parse_chain_string(fa_str)
            if fa_c > 0:
                fa_h_mz = calc_fa_exact_mass(fa_c, fa_db) + MASS_H
                acylium_mz = calc_acylium_mz(fa_c, fa_db)
                for p_idx, (mz, inten) in enumerate(peaks):
                    if abs(mz - fa_h_mz) <= tol_da or abs(mz - acylium_mz) <= tol_da or (abs(mz - fa_h_mz) / fa_h_mz * 1e6 <= tol_ppm):
                        matched_peaks.append({'name': '[FA+H]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                        matched_indices.add(p_idx)
                        total_int += inten
                        fa_found = True
                        break
    else:
        if fa_str and detected_fas:
            _, fa_c, fa_db = parse_chain_string(fa_str)
            fa_norm = f"{fa_c}:{fa_db}"
            if fa_norm in detected_fas:
                fa_found = True
                total_int += detected_fas[fa_norm]['intensity']
                if 'peak_index' in detected_fas[fa_norm]:
                    matched_indices.add(detected_fas[fa_norm]['peak_index'])

        HEX_FRAGS = [('Hex-H', 179.0558), ('C5H5O3', 113.0239), ('C4H5O3', 101.0239), ('C3H5O3', 89.0239)]
        for hname, hmz in HEX_FRAGS:
            for p_idx, (mz, inten) in enumerate(peaks):
                if abs(mz - hmz) <= 0.04 or (abs(mz - hmz) / hmz * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': hname, 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    hexose_found = True
                    break

    return {
        'core_found': core_found,
        'hexose_found': hexose_found,
        'fa_found': fa_found,
        'matched_peaks': matched_peaks,
        'matched_indices': matched_indices,
        'total_intensity': total_int,
        'sterol_name': info['name'],
        'has_diagnostic': core_found or hexose_found or fa_found
    }


def detect_ce_ions(
    peaks: List[List[float]],
    prec_mz: float,
    fa_str: Optional[str] = None,
    adduct: str = '+NH4',
    is_d7: bool = False,
    tol_ppm: float = 40.0,
    tol_da: float = 0.05
) -> Dict[str, Any]:
    """
    CE (Cholesteryl Esters) positive mode ([M+NH4]+, [M+H]+, [M+H-H2O]+):
    - Dominant cholesterol carbocation [C27H45]+ at m/z 369.3516 (or 376.3955 for d7).
    - Neutral loss of fatty acid: m/z [M+H - RCOOH]+ or [M+NH4 - NH3 - RCOOH]+ = 369.3516.
    - Intact ammonium adduct [M+NH4]+, protonated [M+H]+, or water-loss carbocation [M+H-H2O]+.
    - Acylium ion [R-CO]+ or [FA+H]+.
    """
    matched_peaks = []
    matched_indices = set()
    total_int = 0.0
    core_found = False
    fa_loss_found = False
    core_target_mz = 376.3955 if is_d7 else CHOLESTEROL_CORE_MZ

    # 1. Search for dominant cholesterol carbocation
    best_p = None
    for p_idx, (mz, inten) in enumerate(peaks):
        diff = abs(mz - core_target_mz)
        if diff <= tol_da or (diff / core_target_mz * 1e6 <= tol_ppm):
            if best_p is None or inten > best_p[2]:
                best_p = (p_idx, mz, inten)
    if best_p:
        matched_peaks.append({'name': 'Cholesteryl_ion', 'peak_index': best_p[0], 'observed_mz': best_p[1], 'intensity': best_p[2]})
        matched_indices.add(best_p[0])
        total_int += best_p[2]
        core_found = True

    # 2. Check precursor & fatty acid relations
    if fa_str and prec_mz > 0:
        _, fa_c, fa_db = parse_chain_string(fa_str)
        if fa_c > 0:
            fa_neutral = calc_fa_exact_mass(fa_c, fa_db)
            if core_found:
                fa_loss_found = True

            # Match intact precursor, water loss, acylium or FA ions in spectrum
            acylium_mz = calc_acylium_mz(fa_c, fa_db)
            fa_h_mz = fa_neutral + MASS_H
            prec_loss_nh3 = prec_mz - MASS_NH3
            prec_loss_h2o = prec_mz - MASS_H2O

            for p_idx, (mz, inten) in enumerate(peaks):
                if p_idx in matched_indices:
                    continue
                if abs(mz - prec_mz) <= tol_da or (abs(mz - prec_mz) / max(prec_mz, 1.0) * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': 'Precursor', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                elif abs(mz - prec_loss_nh3) <= tol_da:
                    matched_peaks.append({'name': '[M+H]+_loss_NH3', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                elif abs(mz - prec_loss_h2o) <= tol_da:
                    matched_peaks.append({'name': '[M+H-H2O]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                elif abs(mz - acylium_mz) <= tol_da:
                    matched_peaks.append({'name': '[R-CO]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                elif abs(mz - fa_h_mz) <= tol_da:
                    matched_peaks.append({'name': '[FA+H]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten

    return {
        'core_found': core_found,
        'fa_loss_found': fa_loss_found,
        'matched_peaks': matched_peaks,
        'matched_indices': matched_indices,
        'total_intensity': total_int,
        'has_diagnostic': (core_found or fa_loss_found)
    }


def detect_bile_acid_evidence(
    peaks: List[List[float]],
    prec_mz: float,
    polarity: str,
    norm_ck: str,
    tol_ppm: float = 25.0,
    tol_da: float = 0.025
) -> Dict[str, Any]:
    """Detect free and conjugated bile acid sequential losses and diagnostic ions."""
    matched_peaks = []
    matched_indices = set()
    total_int = 0.0
    water_losses_found = 0
    decarboxylation_found = False
    glycinate_found = False
    taurine_found = False
    sulfur_oxide_found = False

    is_low_res = False
    if peaks:
        non_integers = sum(1 for p in peaks if abs(round(p[0]) - p[0]) > 0.15)
        if non_integers < len(peaks) * 0.3:
            is_low_res = True
    eff_tol_da = 0.35 if is_low_res else tol_da

    pol = polarity.lower()

    if pol == 'negative':
        # 1. Sequential water losses: -18.0106, -36.0212, -54.0318
        for mult, loss in [(1, 18.0106), (2, 36.0212), (3, 54.0318)]:
            theo_mz = prec_mz - loss
            for p_idx, (mz, inten) in enumerate(peaks):
                diff = abs(mz - theo_mz)
                if diff <= eff_tol_da or (diff / max(theo_mz, 1.0) * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': f'[M-{mult}H2O-H]-', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    water_losses_found += 1
                    break

        # 2. Decarboxylation: -43.9898 and -62.0004
        for name, loss in [('[M-CO2-H]-', 43.9898), ('[M-H2O-CO2-H]-', 62.0004), ('[M-2H2O-CO2-H]-', 80.0110)]:
            theo_mz = prec_mz - loss
            for p_idx, (mz, inten) in enumerate(peaks):
                diff = abs(mz - theo_mz)
                if diff <= eff_tol_da or (diff / max(theo_mz, 1.0) * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': name, 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    decarboxylation_found = True
                    break

        # 3. Glycinate anion: m/z 74.0244
        if 'glycine' in norm_ck.lower() or norm_ck == 'BileAcids_Glycine':
            for p_idx, (mz, inten) in enumerate(peaks):
                diff = abs(mz - GLYCINATE_ANION_MZ)
                if diff <= eff_tol_da or (diff / GLYCINATE_ANION_MZ * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': 'Glycinate', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    glycinate_found = True
                    break

        # 4. Taurine product ions: m/z 124.0068, 80.9646, 79.9568
        if 'taurine' in norm_ck.lower() or norm_ck == 'BileAcids_Taurine':
            for p_idx, (mz, inten) in enumerate(peaks):
                if abs(mz - TAURINE_ANION_MZ) <= eff_tol_da or abs(mz - TAURINE_ANION_MZ) / TAURINE_ANION_MZ * 1e6 <= tol_ppm:
                    matched_peaks.append({'name': 'Taurine-H', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    taurine_found = True
                elif abs(mz - HSO3_ANION_MZ) <= eff_tol_da or abs(mz - HSO3_ANION_MZ) / HSO3_ANION_MZ * 1e6 <= tol_ppm:
                    matched_peaks.append({'name': 'HSO3-', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    sulfur_oxide_found = True
                elif abs(mz - SO3_ANION_MZ) <= eff_tol_da or abs(mz - SO3_ANION_MZ) / SO3_ANION_MZ * 1e6 <= tol_ppm:
                    matched_peaks.append({'name': 'SO3-', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    sulfur_oxide_found = True

    else:  # Positive mode
        for mult, loss in [(1, 18.0106), (2, 36.0212), (3, 54.0318)]:
            theo_mz = prec_mz - loss
            for p_idx, (mz, inten) in enumerate(peaks):
                diff = abs(mz - theo_mz)
                if diff <= eff_tol_da or (diff / max(theo_mz, 1.0) * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': f'[M+H-{mult}H2O]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    water_losses_found += 1
                    break
        if 'taurine' in norm_ck.lower() or norm_ck == 'BileAcids_Taurine':
            for p_idx, (mz, inten) in enumerate(peaks):
                if abs(mz - TAURINE_CATION_MZ) <= eff_tol_da:
                    matched_peaks.append({'name': 'Taurine+H', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    taurine_found = True
                    break
        if 'glycine' in norm_ck.lower() or norm_ck == 'BileAcids_Glycine':
            for p_idx, (mz, inten) in enumerate(peaks):
                if abs(mz - GLYCINE_CATION_MZ) <= eff_tol_da:
                    matched_peaks.append({'name': 'Glycine+H', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    glycinate_found = True
                    break

        # Diagnostic bile acid carbocation core fragments in positive mode:
        core_ions = [
            ('DCA-2H2O+H', 357.2788),
            ('LCA-H2O+H', 359.2945),
            ('CA-3H2O+H', 355.2632),
            ('DCA-H2O+H', 375.2894),
            ('CA-2H2O+H', 373.2737),
            ('CA-H2O+H', 391.2843),
        ]
        for name, c_mz in core_ions:
            for p_idx, (mz, inten) in enumerate(peaks):
                diff = abs(mz - c_mz)
                if diff <= eff_tol_da or (diff / max(c_mz, 1.0) * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': name, 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    water_losses_found += 1
                    break

    return {
        'matched_peaks': matched_peaks,
        'matched_indices': matched_indices,
        'total_intensity': total_int,
        'water_losses_found': water_losses_found,
        'decarboxylation_found': decarboxylation_found,
        'glycinate_found': glycinate_found,
        'taurine_found': taurine_found,
        'sulfur_oxide_found': sulfur_oxide_found,
        'has_diagnostic': (water_losses_found >= 1 or decarboxylation_found or glycinate_found or taurine_found or sulfur_oxide_found)
    }


def detect_free_sterol_evidence(
    peaks: List[List[float]],
    target_class: str,
    tol_ppm: float = 25.0,
    tol_da: float = 0.03
) -> Dict[str, Any]:
    """Scan spectrum for free sterol carbocation core and characteristic fragments."""
    c_upper = (target_class or '').strip().upper()
    target_mz = 369.3516
    for k, mz in FREE_STEROL_CORE_MZ.items():
        if k in c_upper:
            target_mz = mz
            break

    is_low_res = False
    if peaks:
        non_integers = sum(1 for p in peaks if abs(round(p[0]) - p[0]) > 0.15)
        if non_integers < len(peaks) * 0.3:
            is_low_res = True
    eff_tol_da = 0.35 if is_low_res else tol_da

    matched_peaks = []
    matched_indices = set()
    total_int = 0.0
    core_found = False

    for p_idx, (mz, inten) in enumerate(peaks):
        diff = abs(mz - target_mz)
        if diff <= eff_tol_da or (diff / target_mz * 1e6 <= tol_ppm):
            matched_peaks.append({'name': f'[Core-{target_class}]+', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
            matched_indices.add(p_idx)
            total_int += inten
            core_found = True
            break

    if 'SULFATE' in c_upper or 'SSULFATE' in c_upper:
        for p_idx, (mz, inten) in enumerate(peaks):
            if abs(mz - 96.9596) <= 0.08 or abs(mz - 79.9568) <= 0.08:
                matched_peaks.append({'name': 'HSO4-/SO3-', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                matched_indices.add(p_idx)
                total_int += inten
                core_found = True

    for p_idx, (mz, inten) in enumerate(peaks):
        if abs(mz - 287.2739) <= eff_tol_da:
            matched_peaks.append({'name': 'NL[C6H10]', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
            matched_indices.add(p_idx)
            total_int += inten
        elif abs(mz - 243.2113) <= eff_tol_da:
            matched_peaks.append({'name': 'NL[C9H18]', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
            matched_indices.add(p_idx)
            total_int += inten

    return {
        'core_found': core_found,
        'target_mz': target_mz,
        'matched_peaks': matched_peaks,
        'matched_indices': matched_indices,
        'total_intensity': total_int,
        'has_diagnostic': core_found
    }


def detect_coq_evidence(
    peaks: List[List[float]],
    prec_mz: float,
    adduct: str,
    tol_ppm: float = 25.0,
    tol_da: float = 0.025
) -> Dict[str, Any]:
    """Scan spectrum for CoQ benzoquinone product ions and ammonia neutral loss."""
    matched_peaks = []
    matched_indices = set()
    total_int = 0.0
    has_197 = False
    has_235 = False
    has_109 = False
    has_nh3_loss = False

    for p_idx, (mz, inten) in enumerate(peaks):
        if abs(mz - COQ_QUINONE_197) <= tol_da or abs(mz - COQ_QUINONE_197) / COQ_QUINONE_197 * 1e6 <= tol_ppm:
            matched_peaks.append({'name': 'C10H13O4', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
            matched_indices.add(p_idx)
            total_int += inten
            has_197 = True
        elif abs(mz - COQ_QUINONE_235) <= tol_da or abs(mz - COQ_QUINONE_235_ALT) <= tol_da:
            matched_peaks.append({'name': 'C13H15O4', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
            matched_indices.add(p_idx)
            total_int += inten
            has_235 = True
        elif abs(mz - COQ_PRENYL_109) <= tol_da:
            matched_peaks.append({'name': 'C8H13', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
            matched_indices.add(p_idx)
            total_int += inten
            has_109 = True

    if prec_mz > 0 and ('NH4' in str(adduct) or '+NH4' in str(adduct)):
        theo_nh3 = prec_mz - MASS_NH3
        for p_idx, (mz, inten) in enumerate(peaks):
            if abs(mz - theo_nh3) <= tol_da or abs(mz - theo_nh3) / theo_nh3 * 1e6 <= tol_ppm:
                matched_peaks.append({'name': 'NL[NH3]', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                matched_indices.add(p_idx)
                total_int += inten
                has_nh3_loss = True
                break

    return {
        'has_benzoquinone_197': has_197,
        'has_benzoquinone_235': has_235,
        'has_prenyl_109': has_109,
        'has_nh3_loss': has_nh3_loss,
        'matched_peaks': matched_peaks,
        'matched_indices': matched_indices,
        'total_intensity': total_int,
        'has_diagnostic': (has_197 or has_235 or has_nh3_loss)
    }


def detect_tocopherol_evidence(
    peaks: List[List[float]],
    polarity: str,
    target_class: str,
    tol_ppm: float = 25.0,
    tol_da: float = 0.025
) -> Dict[str, Any]:
    """Scan spectrum for Tocopherol chromanol ring product ions."""
    c_upper = (target_class or '').strip().upper()
    iso = 'GENERIC'
    if 'ALPHA' in c_upper:
        iso = 'ALPHA'
    elif 'BETA' in c_upper:
        iso = 'BETA'
    elif 'GAMMA' in c_upper:
        iso = 'GAMMA'
    elif 'DELTA' in c_upper:
        iso = 'DELTA'

    pol = polarity.lower()
    target_map = TOCOPHEROL_CHROMAN_NEG if pol == 'negative' else TOCOPHEROL_CHROMAN_POS
    target_mz = target_map.get(iso, target_map['GENERIC'])

    matched_peaks = []
    matched_indices = set()
    total_int = 0.0
    chroman_found = False

    for p_idx, (mz, inten) in enumerate(peaks):
        diff = abs(mz - target_mz)
        if diff <= tol_da or (diff / target_mz * 1e6 <= tol_ppm):
            matched_peaks.append({'name': f'Chroman_{iso}', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
            matched_indices.add(p_idx)
            total_int += inten
            chroman_found = True
            break

    if not chroman_found:
        for k, tmz in target_map.items():
            for p_idx, (mz, inten) in enumerate(peaks):
                diff = abs(mz - tmz)
                if diff <= tol_da or (diff / tmz * 1e6 <= tol_ppm):
                    matched_peaks.append({'name': f'Chroman_{k}', 'peak_index': p_idx, 'observed_mz': mz, 'intensity': inten})
                    matched_indices.add(p_idx)
                    total_int += inten
                    chroman_found = True
                    break
            if chroman_found:
                break

    return {
        'chroman_found': chroman_found,
        'matched_peaks': matched_peaks,
        'matched_indices': matched_indices,
        'total_intensity': total_int,
        'has_diagnostic': chroman_found
    }


# ── Backbone Closure Verification ─────────────────────────────────────────────
def verify_sphingolipid_backbone_closure(
    prec_mz: float,
    class_key: str,
    lcb_str: str,
    fa_str: str,
    adduct: str,
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Tuple[bool, float, float]:
    """Sphingolipid Dual-Component & Sum-Composition Backbone Closure: Precursor = LCB + FA + Headgroup - H2O."""
    if candidate and candidate.get('precursor_theoretical_mz'):
        try:
            theo_c = float(candidate['precursor_theoretical_mz'])
            if theo_c > 0:
                diff_c = abs(prec_mz - theo_c)
                ppm_c = diff_c / prec_mz * 1e6
                if diff_c <= tol_da or ppm_c <= tol_ppm:
                    return True, (prec_mz - theo_c) / prec_mz * 1e6, theo_c
        except (ValueError, TypeError):
            pass

    ck = str(class_key).upper()
    prefix, lcb_c, lcb_db = parse_chain_string(lcb_str)
    if not prefix and ('d' in lcb_str.lower() or 't' in lcb_str.lower() or 'm' in lcb_str.lower()):
        m_p = re.match(r'^([dtm])', lcb_str.lower())
        if m_p:
            prefix = m_p.group(1)
    if not prefix:
        prefix = 'd'

    _, fa_c, fa_db = parse_chain_string(fa_str)
    if fa_c == 0 and lcb_c >= 26:
        # Sum composition support: e.g. HexCer(34:1), Cer(34:1), SM(34:1), SHexCer(34:1)
        sub_lcb_db = min(1, lcb_db)
        sub_fa_db = lcb_db - sub_lcb_db
        lcb_neutral = calc_lcb_exact_mass(18, sub_lcb_db, prefix)
        fa_neutral = calc_fa_exact_mass(lcb_c - 18, sub_fa_db, '')
        cer_neutral = lcb_neutral + fa_neutral - MASS_H2O
    elif lcb_c == 0 or (fa_c == 0 and ck not in ('SPB', 'SPHINGOSINE', 'SPHINGANINE')):
        return False, 999.0, 0.0
    else:
        lcb_neutral = calc_lcb_exact_mass(lcb_c, lcb_db, prefix)
        fa_neutral = calc_fa_exact_mass(fa_c, fa_db, '')
        cer_neutral = lcb_neutral + fa_neutral - MASS_H2O

    if ck in ('SM', 'SPHINGOMYELIN'):
        neutral = cer_neutral + HEADGROUP_MASSES['PC'] - MASS_H2O
    elif ck in ('HEXCER', 'GLCCER', 'GALCER', 'HEX1CER'):
        neutral = cer_neutral + HEADGROUP_MASSES['Hex'] - MASS_H2O
    elif ck in ('HEX2CER', 'LACCER'):
        neutral = cer_neutral + HEADGROUP_MASSES['Hex2'] - MASS_H2O
    elif ck in ('SHEXCER', 'SULFATIDE', 'SULFATIDES', 'ASHEXCER', 'SULFONOLIPID', 'SL'):
        neutral = cer_neutral + HEADGROUP_MASSES['GalSO4'] - MASS_H2O
    elif ck in ('CERPE', 'PE-CER'):
        neutral = cer_neutral + HEADGROUP_MASSES['PE'] - MASS_H2O
    elif ck in ('CERP',):
        neutral = cer_neutral + HEADGROUP_MASSES['PA'] - MASS_H2O
    elif ck in ('IPC', 'PI-CER'):
        neutral = cer_neutral + HEADGROUP_MASSES['PI'] - MASS_H2O
    elif ck in ('CERPG', 'PG-CER'):
        neutral = cer_neutral + HEADGROUP_MASSES['PG'] - MASS_H2O
    elif ck in ('SPB', 'SPHINGOSINE', 'SPHINGANINE'):
        neutral = lcb_neutral
    elif ck in ('SPBP',):
        neutral = lcb_neutral + HEADGROUP_MASSES['PA'] - MASS_H2O
    else:
        neutral = cer_neutral

    add = str(adduct).strip()
    if add in ('+H', '[M+H]+', 'M+H'):
        theo_mz = neutral + MASS_H
    elif add in ('+H-H2O', '[M+H-H2O]+', 'M+H-H2O'):
        theo_mz = neutral + MASS_H - MASS_H2O
    elif add in ('+Na', '[M+Na]+', 'M+Na'):
        theo_mz = neutral + MASS_NA
    elif add in ('+NH4', '[M+NH4]+', 'M+NH4'):
        theo_mz = neutral + MASS_NH4
    elif add in ('-H', '[M-H]-', 'M-H'):
        theo_mz = neutral - MASS_H
    elif add in ('-CH3', '[M-CH3]-', 'M-CH3'):
        theo_mz = neutral - MASS_CH3
    elif add in ('+HCOO', '[M+HCOO]-', 'M+HCOO', '+HCOO-'):
        theo_mz = neutral + MASS_HCOO
    elif add in ('+CH3COO', '[M+CH3COO]-', 'M+CH3COO', 'Hac', '+Hac'):
        theo_mz = neutral + MASS_CH3COO
    elif add in ('+2H', '[M+2H]2+'):
        theo_mz = (neutral + 2 * MASS_H) / 2.0
    elif add in ('-2H', '[M-2H]2-'):
        theo_mz = (neutral - 2 * MASS_H) / 2.0
    elif add in ('+2NH4', '[M+2NH4]2+'):
        theo_mz = (neutral + 2 * MASS_NH4) / 2.0
    else:
        if abs(prec_mz - (neutral + MASS_H)) < 1.0:
            theo_mz = neutral + MASS_H
        elif abs(prec_mz - (neutral - MASS_H)) < 1.0:
            theo_mz = neutral - MASS_H
        else:
            theo_mz = neutral + MASS_H

    diff = abs(prec_mz - theo_mz)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_mz) / prec_mz * 1e6, theo_mz


def verify_sterol_backbone_closure(
    prec_mz: float,
    class_key: str,
    fa_str: str,
    adduct: str,
    cand_name: str = '',
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Tuple[bool, float, float]:
    """Verify Cholesterol Ester (CE) / Sterol Ester (SE) mass balance closure."""
    if candidate and candidate.get('precursor_theoretical_mz'):
        try:
            theo_c = float(candidate['precursor_theoretical_mz'])
            if theo_c > 0:
                diff_c = abs(prec_mz - theo_c)
                ppm_c = diff_c / prec_mz * 1e6
                if diff_c <= tol_da or ppm_c <= tol_ppm:
                    return True, (prec_mz - theo_c) / prec_mz * 1e6, theo_c
        except (ValueError, TypeError):
            pass

    _, fa_c, fa_db = parse_chain_string(fa_str)
    if fa_c == 0:
        return False, 999.0, 0.0

    info = get_sterol_core_info(class_key, cand_name)
    sterol_neutral = info['neutral']
    fa_neutral = calc_fa_exact_mass(fa_c, fa_db)
    se_neutral = sterol_neutral + fa_neutral - MASS_H2O

    add = str(adduct).strip()
    if add in ('+NH4', '[M+NH4]+', 'M+NH4'):
        theo_mz = se_neutral + MASS_NH4
    elif add in ('+H', '[M+H]+', 'M+H'):
        theo_mz = se_neutral + MASS_H
    elif add in ('+Na', '[M+Na]+', 'M+Na'):
        theo_mz = se_neutral + MASS_NA
    elif add in ('+H-H2O', '[M+H-H2O]+'):
        theo_mz = se_neutral + MASS_H - MASS_H2O
    elif add in ('-H', '[M-H]-', 'M-H'):
        theo_mz = se_neutral - MASS_H
    else:
        theo_mz = se_neutral + MASS_NH4

    diff = abs(prec_mz - theo_mz)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_mz) / prec_mz * 1e6, theo_mz


def verify_sg_backbone_closure(
    prec_mz: float,
    class_key: str,
    adduct: str,
    cand_name: str = '',
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Tuple[bool, float, float]:
    """Verify Steryl Glycoside (SG) mass balance closure."""
    if candidate and candidate.get('precursor_theoretical_mz'):
        try:
            theo_c = float(candidate['precursor_theoretical_mz'])
            if theo_c > 0:
                diff_c = abs(prec_mz - theo_c)
                ppm_c = diff_c / prec_mz * 1e6
                if diff_c <= tol_da or ppm_c <= tol_ppm:
                    return True, (prec_mz - theo_c) / prec_mz * 1e6, theo_c
        except (ValueError, TypeError):
            pass

    info = get_sterol_core_info(class_key, cand_name)
    sterol_neutral = info['neutral']
    # Hexose residue is C6H10O5 = 162.052823 Da
    sg_neutral = sterol_neutral + 162.0528234

    add = str(adduct).strip()
    if add in ('+NH4', '[M+NH4]+', 'M+NH4'):
        theo_mz = sg_neutral + MASS_NH4
    elif add in ('+H', '[M+H]+', 'M+H'):
        theo_mz = sg_neutral + MASS_H
    elif add in ('+Na', '[M+Na]+', 'M+Na'):
        theo_mz = sg_neutral + MASS_NA
    elif add in ('-H', '[M-H]-', 'M-H'):
        theo_mz = sg_neutral - MASS_H
    elif any(k in add for k in ('+CH3COO', '+OAc', 'CH3COO', 'Hac', 'Acetate', '-CH3COO')):
        theo_mz = sg_neutral + 59.013851
    elif any(k in add for k in ('+HCOO', 'HCOO', 'Formate', '-HCOO')):
        theo_mz = sg_neutral + 44.998201
    else:
        theo_mz = sg_neutral + MASS_NH4

    diff = abs(prec_mz - theo_mz)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_mz) / prec_mz * 1e6, theo_mz


def verify_asg_backbone_closure(
    prec_mz: float,
    class_key: str,
    fa_str: str,
    adduct: str,
    cand_name: str = '',
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Tuple[bool, float, float]:
    """Verify Acylated Steryl Glycoside (ASG) mass balance closure."""
    if candidate and candidate.get('precursor_theoretical_mz'):
        try:
            theo_c = float(candidate['precursor_theoretical_mz'])
            if theo_c > 0:
                diff_c = abs(prec_mz - theo_c)
                ppm_c = diff_c / prec_mz * 1e6
                if diff_c <= tol_da or ppm_c <= tol_ppm:
                    return True, (prec_mz - theo_c) / prec_mz * 1e6, theo_c
        except (ValueError, TypeError):
            pass

    _, fa_c, fa_db = parse_chain_string(fa_str)
    if fa_c == 0:
        return False, 999.0, 0.0

    info = get_sterol_core_info(class_key, cand_name)
    sterol_neutral = info['neutral']
    fa_neutral = calc_fa_exact_mass(fa_c, fa_db)
    asg_neutral = sterol_neutral + 162.0528234 + fa_neutral - MASS_H2O

    add = str(adduct).strip()
    if add in ('+NH4', '[M+NH4]+', 'M+NH4'):
        theo_mz = asg_neutral + MASS_NH4
    elif add in ('+H', '[M+H]+', 'M+H'):
        theo_mz = asg_neutral + MASS_H
    elif add in ('+Na', '[M+Na]+', 'M+Na'):
        theo_mz = asg_neutral + MASS_NA
    elif add in ('-H', '[M-H]-', 'M-H'):
        theo_mz = asg_neutral - MASS_H
    elif any(k in add for k in ('+CH3COO', '+OAc', 'CH3COO', 'Hac', 'Acetate', '-CH3COO')):
        theo_mz = asg_neutral + 59.013851
    elif any(k in add for k in ('+HCOO', 'HCOO', 'Formate', '-HCOO')):
        theo_mz = asg_neutral + 44.998201
    else:
        theo_mz = asg_neutral + MASS_NH4

    diff = abs(prec_mz - theo_mz)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_mz) / prec_mz * 1e6, theo_mz


def verify_bile_acid_backbone_closure(
    prec_mz: float,
    norm_ck: str,
    c_name: str,
    adduct: str,
    polarity: str,
    formula: Optional[str] = None,
    tol_ppm: float = 20.0,
    tol_da: float = 0.025
) -> Tuple[bool, float, float]:
    """Verify Bile Acid (free, glycine, taurine conjugated) mass balance closure."""
    name_upper = (c_name or '').upper()
    f_mass = calc_formula_exact_mass(formula) if formula else None

    if f_mass is not None:
        neutral = f_mass
    else:
        if any(k in name_upper for k in ('GCA', 'GLYCOCHOLIC')) or (norm_ck == 'BileAcids_Glycine' and 'CA' in name_upper):
            neutral = 465.30903
        elif any(k in name_upper for k in ('GDCA', 'GCDCA', 'GUDCA', 'GLYCODEOXYCHOLIC', 'GLYCOCHENODEOXYCHOLIC')) or (norm_ck == 'BileAcids_Glycine' and any(k in name_upper for k in ('DCA', 'CDCA', 'UDCA'))):
            neutral = 449.31412
        elif any(k in name_upper for k in ('GLCA', 'GLYCOLITHOCHOLIC')) or (norm_ck == 'BileAcids_Glycine' and 'LCA' in name_upper):
            neutral = 433.31920
        elif any(k in name_upper for k in ('TCA', 'TAUROCHOLIC')) or (norm_ck == 'BileAcids_Taurine' and 'CA' in name_upper):
            neutral = 515.29167
        elif any(k in name_upper for k in ('TDCA', 'TCDCA', 'TUDCA', 'TAURODEOXYCHOLIC', 'TAUROCHENODEOXYCHOLIC')) or (norm_ck == 'BileAcids_Taurine' and any(k in name_upper for k in ('DCA', 'CDCA', 'UDCA'))):
            neutral = 499.29676
        elif any(k in name_upper for k in ('TLCA', 'TAUROLITHOCHOLIC')) or (norm_ck == 'BileAcids_Taurine' and 'LCA' in name_upper):
            neutral = 483.29684
        elif any(k in name_upper for k in ('CA', 'CHOLIC', 'MURICHOLIC')):
            neutral = 408.28757
        elif any(k in name_upper for k in ('DCA', 'CDCA', 'UDCA', 'DEOXYCHOLIC', 'CHENODEOXYCHOLIC', 'URSODEOXYCHOLIC', 'HYODEOXYCHOLIC')):
            neutral = 392.29266
        elif any(k in name_upper for k in ('LCA', 'LITHOCHOLIC')):
            neutral = 376.29774
        else:
            neutral = 392.29266

    add = str(adduct).strip()
    pol = polarity.lower()

    if add in ('-H', '[M-H]-', 'M-H') or (pol == 'negative' and not add):
        theo_mz = neutral - MASS_H
    elif add in ('+H', '[M+H]+', 'M+H') or (pol == 'positive' and not add):
        theo_mz = neutral + MASS_H
    elif add in ('+NH4', '[M+NH4]+', 'M+NH4'):
        theo_mz = neutral + MASS_NH4
    elif add in ('+Na', '[M+Na]+', 'M+Na'):
        theo_mz = neutral + MASS_NA
    elif add in ('+CH3COO', '[M+CH3COO]-', 'M+CH3COO', 'Hac', '+Hac'):
        theo_mz = neutral + MASS_CH3COO
    elif add in ('+HCOO', '[M+HCOO]-', 'M+HCOO'):
        theo_mz = neutral + MASS_HCOO
    elif add in ('2M-H', '[2M-H]-'):
        theo_mz = 2 * neutral - MASS_H
    else:
        theo_mz = (neutral - MASS_H) if pol == 'negative' else (neutral + MASS_H)

    diff = abs(prec_mz - theo_mz)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_mz) / prec_mz * 1e6, theo_mz


def verify_free_sterol_backbone_closure(
    prec_mz: float,
    c_name: str,
    adduct: str,
    polarity: str,
    formula: Optional[str] = None,
    tol_ppm: float = 25.0,
    tol_da: float = 0.03
) -> Tuple[bool, float, float]:
    """Verify Free Sterol (FC, Ergosterol, Sitosterol, Campesterol, etc.) mass balance closure."""
    name_upper = (c_name or '').upper()
    f_mass = calc_formula_exact_mass(formula) if formula else None
    if f_mass is not None:
        neutral = f_mass
    else:
        neutral = 386.354865
        for k, n_mass in FREE_STEROL_NEUTRALS.items():
            if k in name_upper:
                neutral = n_mass
                break

    add = str(adduct).strip()
    pol = polarity.lower()

    if add in ('+H-H2O', '[M+H-H2O]+', 'M+H-H2O'):
        theo_mz = neutral + MASS_H - MASS_H2O
    elif add in ('+H', '[M+H]+', 'M+H'):
        theo_mz = neutral + MASS_H
    elif add in ('+NH4', '[M+NH4]+', 'M+NH4'):
        theo_mz = neutral + MASS_NH4
    elif add in ('+Na', '[M+Na]+', 'M+Na'):
        theo_mz = neutral + MASS_NA
    elif add in ('-H', '[M-H]-', 'M-H'):
        theo_mz = neutral - MASS_H
    else:
        if abs(prec_mz - (neutral + MASS_H - MASS_H2O)) < 1.0:
            theo_mz = neutral + MASS_H - MASS_H2O
        elif abs(prec_mz - (neutral + MASS_H)) < 1.0:
            theo_mz = neutral + MASS_H
        else:
            theo_mz = neutral + MASS_H - MASS_H2O

    diff = abs(prec_mz - theo_mz)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_mz) / prec_mz * 1e6, theo_mz


def verify_coq_backbone_closure(
    prec_mz: float,
    c_name: str,
    adduct: str,
    formula: Optional[str] = None,
    tol_ppm: float = 20.0,
    tol_da: float = 0.025
) -> Tuple[bool, float, float]:
    """Verify Coenzyme Q (CoQ) mass balance closure."""
    f_mass = calc_formula_exact_mass(formula) if formula else None
    if f_mass is not None:
        neutral = f_mass
    else:
        m_n = re.search(r'(?:coq|co|ubiquinone)[-_ ]*(\d+)', (c_name or '').lower())
        n = int(m_n.group(1)) if m_n else 10
        c_count = 9 + 5 * n
        h_count = 10 + 8 * n
        neutral = c_count * MASS_C + h_count * MASS_H + 4 * MASS_O

    add = str(adduct).strip()
    if add in ('+NH4', '[M+NH4]+', 'M+NH4'):
        theo_mz = neutral + MASS_NH4
    elif add in ('+H', '[M+H]+', 'M+H'):
        theo_mz = neutral + MASS_H
    elif add in ('+Na', '[M+Na]+', 'M+Na'):
        theo_mz = neutral + MASS_NA
    else:
        if abs(prec_mz - (neutral + MASS_H)) < 1.0:
            theo_mz = neutral + MASS_H
        elif abs(prec_mz - (neutral + MASS_NH4)) < 1.0:
            theo_mz = neutral + MASS_NH4
        else:
            theo_mz = neutral + MASS_H

    diff = abs(prec_mz - theo_mz)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_mz) / prec_mz * 1e6, theo_mz


def verify_tocopherol_backbone_closure(
    prec_mz: float,
    c_name: str,
    adduct: str,
    polarity: str,
    formula: Optional[str] = None,
    tol_ppm: float = 20.0,
    tol_da: float = 0.025
) -> Tuple[bool, float, float]:
    """Verify Tocopherol (alpha, beta, gamma, delta) mass balance closure."""
    name_upper = (c_name or '').upper()
    f_mass = calc_formula_exact_mass(formula) if formula else None
    if f_mass is not None:
        neutral = f_mass
    else:
        if 'ALPHA' in name_upper:
            neutral = 29 * MASS_C + 50 * MASS_H + 2 * MASS_O
        elif any(k in name_upper for k in ('BETA', 'GAMMA')):
            neutral = 28 * MASS_C + 48 * MASS_H + 2 * MASS_O
        elif 'DELTA' in name_upper:
            neutral = 27 * MASS_C + 46 * MASS_H + 2 * MASS_O
        else:
            neutral = 29 * MASS_C + 50 * MASS_H + 2 * MASS_O

    add = str(adduct).strip()
    pol = polarity.lower()

    if add in ('+H', '[M+H]+', 'M+H') or (pol == 'positive' and not add):
        theo_mz = neutral + MASS_H
    elif add in ('-H', '[M-H]-', 'M-H') or (pol == 'negative' and not add):
        theo_mz = neutral - MASS_H
    elif add in ('+CH3COO', '[M+CH3COO]-', 'M+CH3COO', 'Hac', '+Hac'):
        theo_mz = neutral + MASS_CH3COO
    elif add in ('+NH4', '[M+NH4]+', 'M+NH4'):
        theo_mz = neutral + MASS_NH4
    else:
        theo_mz = (neutral - MASS_H) if pol == 'negative' else (neutral + MASS_H)

    diff = abs(prec_mz - theo_mz)
    ppm = diff / prec_mz * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_mz) / prec_mz * 1e6, theo_mz


# ── Co-Elution and Explained Energy Analysis ──────────────────────────────────
def analyze_co_elution_and_explained_energy(
    peaks: List[List[float]],
    matched_peak_indices: Set[int],
    base_intensity: float,
    prec_mz: float = 0.0
) -> Tuple[float, float, List[Dict[str, Any]]]:
    """
    Benchmark 2: Decouple co-eluting / chimeric spectra without false penalties.
    Computes candidate explained intensity fraction and isolates unassigned peaks.
    Excludes residual unfragmented precursor ion to avoid artificial score inflation.
    """
    if not peaks:
        return 0.0, 0.0, []

    sig_thresh = 0.02 * base_intensity
    total_sig_intensity = 0.0
    matched_sig_intensity = 0.0
    unexplained_peaks = []

    for idx, (mz, inten) in enumerate(peaks):
        if prec_mz > 0.0 and abs(mz - prec_mz) <= 0.8:
            continue
        if inten >= sig_thresh:
            total_sig_intensity += inten
            if idx in matched_peak_indices:
                matched_sig_intensity += inten
            else:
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


def parse_comp_string(name: str) -> Optional[str]:
    """Extract total C:DB composition string from lipid name."""
    if not name:
        return None
    s = str(name).split('|')[0]
    m = re.findall(r'[dt]?(\d+)[:_](\d+)', s)
    if not m:
        return None
    c = sum(int(x[0]) for x in m)
    db = sum(int(x[1]) for x in m)
    return f"{c}:{db}"


# ── Structured Evidence Dossier ───────────────────────────────────────────────
def build_sphingolipid_sterol_dossier(
    candidate: Dict[str, Any],
    spectrum: Dict[str, Any],
    detected_fas: Optional[Dict[str, Dict[str, Any]]] = None,
    detected_lcbs: Optional[Dict[str, Dict[str, Any]]] = None
) -> Dict[str, Any]:
    """
    Build structured JSON physical evidence dossier conforming to Benchmark 1-3.
    """
    c_name = candidate.get('name', '')
    ck = candidate.get('class_key', '')
    key_id = candidate.get('class_keyID', '') or c_name
    adduct = candidate.get('adduct', '')
    orig_score = float(candidate.get('final_score', candidate.get('score', 0)) or 0)
    prec_mz = spectrum.get('precursor_mz', 0.0)
    polarity = spectrum.get('polarity', 'positive')
    peaks = spectrum.get('peaks', [])
    frag_peaks = [p for p in peaks if prec_mz <= 0.0 or abs(p[0] - float(prec_mz)) > 0.8]
    base_i = max(p[1] for p in frag_peaks) if frag_peaks else (spectrum.get('base_peak_intensity') or 1000.0)

    if detected_fas is None:
        detected_fas = detect_carboxylate_anions(peaks) if polarity == 'negative' else {}
    if detected_lcbs is None:
        detected_lcbs = detect_lcb_ions(peaks, prec_mz=prec_mz)

    norm_ck = normalize_lipid_class(ck, c_name)
    is_sphingo = norm_ck in ('Cer', 'SM', 'HexCer', 'Hex2Cer', 'Sulfatides', 'Gangliosides', 'Phosphoceramides', 'SPB')
    is_sterol = (norm_ck in ('CE', 'SE', 'SG', 'ASG') or ck.startswith(('SE(', 'SG(', 'ASG(')) or c_name.startswith(('SE(', 'SG(', 'ASG(')))
    is_bile_acid = norm_ck in ('BileAcids_Free', 'BileAcids_Glycine', 'BileAcids_Taurine')
    is_free_sterol = norm_ck in ('FreeSterols', 'SSulfate')
    is_coq = norm_ck == 'CoQ'
    is_tocopherol = norm_ck == 'Tocopherols'

    # Parse chains
    r1, r2 = None, None
    vars_sub = candidate.get('details', {}).get('variables_sub_key') or {}
    if 'R1' in vars_sub and 'R2' in vars_sub:
        r1, r2 = str(vars_sub['R1']), str(vars_sub['R2'])
    else:
        m_chains = re.search(r'\(?([dtm]?\d+:\d+)[/_]([dtm]?\d+:\d+)\)?', key_id)
        if not m_chains:
            m_chains = re.search(r'\(?([dtm]?\d+:\d+)[/_]([dtm]?\d+:\d+)\)?', c_name)
        if m_chains:
            r1, r2 = m_chains.group(1), m_chains.group(2)
        elif is_sterol:
            m_fa = re.search(r'(\d+:\d+)', c_name)
            if m_fa:
                r1 = m_fa.group(1)
        elif is_sphingo:
            m_sum = re.search(r'\(?([dtm]?\d+:\d+)', key_id)
            if not m_sum:
                m_sum = re.search(r'\(?([dtm]?\d+:\d+)', c_name)
            if m_sum:
                r1 = m_sum.group(1)

    matched_details = candidate.get('details', {}).get('matched', [])
    matched_peak_indices = set()
    for m in matched_details:
        pi = m.get('peak_index')
        obs_mz = float(m.get('observed_mz', 0.0) or 0.0)
        if pi is not None:
            # Precursor ion peak itself (within 0.8 Da of prec_mz) must NOT count as a product fragment
            if prec_mz > 0.0 and abs(obs_mz - prec_mz) <= 0.8:
                continue
            matched_peak_indices.add(pi)
    matched_pkeys = {m.get('product_key', '') for m in matched_details}

    has_hg = False
    has_lcb = False
    has_acyl = False
    has_backbone = False
    pair_closed = False
    delta_ppm = 999.0
    pair_intensity = 0.0
    explained_chains = []

    # Check candidate precursor agreement
    ppm_err = candidate.get('precursor_ppm_error')
    if ppm_err is not None and abs(float(ppm_err)) <= 20.0:
        pair_closed = True
        delta_ppm = float(ppm_err)

    formula = candidate.get('formula', '')
    cand_o = 0
    m_o = re.search(r'O(\d+)', formula)
    if m_o:
        cand_o = int(m_o.group(1))
    elif 'O' in formula:
        cand_o = 1
    else:
        cand_o = 3  # default standard ceramide (d-series)

    if is_sphingo:
        # Negative mode backbone & adduct loss detection
        if polarity == 'negative' or adduct in ('-H', '+HCOO', '+CH3COO'):
            if any(k in matched_pkeys for k in ('M-H', '[M-H]-', 'NL[HCOOH]', 'NL[CH3COOH]', 'Loss_Formate', 'Loss_Hac', 'NL[G,HCOOH]', 'NL[G,CH3COOH]', 'NL[2G,HCOOH]', 'NL[2G,CH3COOH]')):
                has_backbone = True
            if prec_mz > 60.0:
                for nl_m in (46.0055, 60.0211):
                    target_mz = prec_mz - nl_m
                    for p_idx, (mz, inten) in enumerate(peaks):
                        if abs(mz - target_mz) <= 0.04 or abs(mz - target_mz) / target_mz * 1e6 <= 30.0:
                            has_backbone = True
                            matched_peak_indices.add(p_idx)
                            pair_intensity += inten
                            break
            if any(k in matched_pkeys for k in ('NL[G]', 'NL[2G]', 'NL[G1]', 'NL[Hexose]', 'NL[Dihexose]', '[M-H-Hex]-', '[M-H-2Hex]-', 'Hexose-H', 'Hex2-H', 'M-1Glcb')):
                has_hg = True

        diag_ions = SPHINGO_STEROL_DIAGNOSTICS.get(norm_ck, {}).get('neg' if polarity == 'negative' else 'pos', [])
        for d in diag_ions:
            target_name = d['name']
            role = d.get('role', 'headgroup')
            # Specific subclass filtering for Phosphoceramides:
            if norm_ck == 'Phosphoceramides':
                if target_name == 'PH(ETHANOLAMINE)-H' and not (ck in ('CerPE', 'CERPE', 'PE-Cer', 'PE-CER')):
                    continue
                if 'Inositol' in target_name and not (ck in ('IPC', 'MIPC', 'MIP2C', 'PI-Cer', 'PI-CER')):
                    continue
            # 1. Candidate details match
            if any(target_name in k for k in matched_pkeys):
                if cand_o <= 2 and (any(x in target_name for x in ('-2H2O', '-3H2O')) or target_name.startswith(('d', 't'))):
                    pass
                else:
                    if role in ('headgroup', 'headgroup_nl'):
                        has_hg = True
                    elif role.startswith('lcb'):
                        m_lcb_type = re.match(r'([dtm]\d+:\d+)', target_name)
                        if not (r1 and m_lcb_type and m_lcb_type.group(1) != r1):
                            has_lcb = True
                    elif role == 'backbone':
                        has_backbone = True

            # 2. Check neutral losses in peaks (e.g. NL[Hexose]=162.0528, NL[Dihexose]=324.1056, NL[GalSO4]=242.0096, NL[Neu5Ac]=291.0954)
            if 'nl_mass' in d and prec_mz > d['nl_mass']:
                target_mz = prec_mz - d['nl_mass']
                tol_eff = max(0.04, target_mz * 30e-6)
                base_i = float(spectrum.get('base_peak_intensity') or (max((p[1] for p in peaks), default=1000.0) if peaks else 1000.0))
                min_valid_inten = max(100.0, 0.005 * base_i)
                for p_idx, (mz, inten) in enumerate(peaks):
                    if inten < min_valid_inten:
                        continue
                    if abs(mz - target_mz) <= tol_eff or (abs(mz - target_mz) / target_mz * 1e6 <= 40.0):
                        if role in ('headgroup', 'headgroup_nl'):
                            has_hg = True
                        elif role == 'backbone':
                            has_backbone = True
                        matched_peak_indices.add(p_idx)
                        pair_intensity += inten
                        break

            # 3. Check reporter ions and LCB fragments in peaks
            if 'mz' in d:
                # Chemical oxygen consistency check:
                # A 1-deoxy/monohydroxy ceramide (formula O <= 2) cannot produce -2H2O, -3H2O or d/t-series LCB fragments
                if cand_o <= 2 and (any(x in d['name'] for x in ('-2H2O', '-3H2O')) or d['name'].startswith(('d', 't'))):
                    continue
                if cand_o >= 3 and d['name'].startswith('m'):
                    continue
                # Molecular LCB consistency check:
                # If candidate has a specific LCB chain r1 (e.g. d24:1), an LCB fragment must match r1!
                if role.startswith('lcb') and r1:
                    m_lcb_type = re.match(r'([dtm]\d+:\d+)', d['name'])
                    if m_lcb_type and m_lcb_type.group(1) != r1:
                        continue
                target_mz = d['mz']
                if prec_mz > 0.0 and abs(target_mz - prec_mz) <= 0.5:
                    continue
                tol_eff = 0.08 if target_mz < 150.0 else max(0.04, target_mz * 30e-6)
                for p_idx, (mz, inten) in enumerate(peaks):
                    if prec_mz > 0.0 and abs(mz - prec_mz) <= 0.05:
                        continue  # Unfragmented precursor residue cannot match as product fragment
                    if abs(mz - target_mz) <= tol_eff or (abs(mz - target_mz) / max(target_mz, 1.0) * 1e6 <= 40.0):
                        if role in ('headgroup', 'headgroup_nl'):
                            has_hg = True
                        elif role.startswith('lcb'):
                            has_lcb = True
                            if d['name'] not in explained_chains:
                                explained_chains.append(d['name'])
                        elif role == 'backbone':
                            has_backbone = True
                        matched_peak_indices.add(p_idx)
                        pair_intensity += inten
                        break

        if norm_ck == 'SPB':
            # Dynamic dehydration peak detection for any SPB chain (d16, d17, d18, d20, t18, etc.)
            target_precursor = 0.0
            if candidate and candidate.get('precursor_theoretical_mz'):
                try:
                    target_precursor = float(candidate['precursor_theoretical_mz'])
                except (ValueError, TypeError):
                    pass
            if target_precursor <= 0.0 and prec_mz > 0.0:
                target_precursor = prec_mz

            if target_precursor > 0.0 and polarity == 'positive':
                loss_1h2o = target_precursor - 18.0106
                loss_2h2o = target_precursor - 36.0211
                loss_3h2o = target_precursor - 54.0318
                h1_found = False
                h2_found = False
                h3_found = False
                for p_idx, (mz, inten) in enumerate(peaks):
                    if prec_mz > 0.0 and abs(mz - prec_mz) <= 0.05:
                        continue
                    if abs(mz - loss_1h2o) <= 0.04 or abs(mz - loss_1h2o) / max(loss_1h2o, 1.0) * 1e6 <= 40.0:
                        h1_found = True
                        matched_peak_indices.add(p_idx)
                        pair_intensity += inten
                        if 'M-H2O' not in explained_chains:
                            explained_chains.append('M-H2O')
                    if abs(mz - loss_2h2o) <= 0.04 or abs(mz - loss_2h2o) / max(loss_2h2o, 1.0) * 1e6 <= 40.0:
                        h2_found = True
                        matched_peak_indices.add(p_idx)
                        pair_intensity += inten
                        if 'M-2H2O' not in explained_chains:
                            explained_chains.append('M-2H2O')
                    if abs(mz - loss_3h2o) <= 0.04 or abs(mz - loss_3h2o) / max(loss_3h2o, 1.0) * 1e6 <= 40.0:
                        h3_found = True
                        matched_peak_indices.add(p_idx)
                        pair_intensity += inten
                        if 'M-3H2O' not in explained_chains:
                            explained_chains.append('M-3H2O')

                # Physical rule: Authentic SPB has 2+ hydroxyls and undergoes consecutive dehydration (ladder):
                # (h1 and h2) or (h2 and h3) or h2.
                # A lone single water loss (loss_1h2o) is non-specific (shared by NAE, MG, hydroxy acids) and does NOT confirm LCB!
                if (h1_found and h2_found) or (h2_found and h3_found) or h2_found:
                    has_lcb = True

        # Check LCB resolution from detected_lcbs (strictly respecting oxygen count)
        if cand_o <= 2:
            lcb_key = r1 if r1 and r1.startswith('m') else None
        else:
            lcb_key = r1 if r1 and any(r1.startswith(p) for p in ('d', 't')) else 'd18:1'

        if lcb_key and lcb_key in detected_lcbs:
            l_info = detected_lcbs[lcb_key]
            if norm_ck == 'SPB':
                has_ladder = any(x in f['fragment'] for f in l_info.get('matched_fragments', []) for x in ('-2H2O', '-3H2O'))
                if has_ladder or l_info.get('fragment_count', 0) >= 2:
                    has_lcb = True
                    pair_intensity += l_info['total_intensity']
                    if lcb_key not in explained_chains:
                        explained_chains.append(lcb_key)
                    for f in l_info['matched_fragments']:
                        matched_peak_indices.add(f['peak_index'])
            else:
                has_lcb = True
                pair_intensity += l_info['total_intensity']
                if lcb_key not in explained_chains:
                    explained_chains.append(lcb_key)
                for f in l_info['matched_fragments']:
                    matched_peak_indices.add(f['peak_index'])
        elif not r1:
            # Only for sum-composition without specific LCB: check if any detected LCB is verified
            for l_k, l_info in detected_lcbs.items():
                if cand_o <= 2 and not l_k.startswith('m'):
                    continue
                if cand_o >= 3 and l_k.startswith('m'):
                    continue
                if l_info.get('verified'):
                    has_lcb = True
                    pair_intensity += l_info['total_intensity']
                    if l_k not in explained_chains:
                        explained_chains.append(l_k)
                    for f in l_info['matched_fragments']:
                        matched_peak_indices.add(f['peak_index'])
                    break
        if not has_lcb and any(k in matched_pkeys for k in ('SPH', 'SPH(R1)', 'SPH(R1)+H', 'SPH(R1)+H-H2O')):
            has_lcb = True
            if r1 and r1 not in explained_chains:
                explained_chains.append(r1)
        elif not has_lcb and cand_o >= 3 and any(k in matched_pkeys for k in ('d18:1', 'd18:0', 'SPH', 'd18:1-2H2O', 'd18:1-H2O', 't18:0', 'd18:2')):
            if not r1 or any(r1.startswith(p) for p in ('d18', 't18')):
                has_lcb = True
                if r1 and r1 not in explained_chains:
                    explained_chains.append(r1)

        acyl_key = r2 if r2 else None
        if acyl_key:
            _, fa_c, fa_db = parse_chain_string(acyl_key)
            # Biological fatty acyl chains must be >= 8 carbons (excluding solvent acetate 2:0 / propionate 3:0):
            if fa_c >= 8:
                fa_norm = f"{fa_c}:{fa_db}"
                if fa_norm in detected_fas:
                    has_acyl = True
                    pair_intensity += detected_fas[fa_norm]['intensity']
                    if fa_norm not in explained_chains:
                        explained_chains.append(fa_norm)
                elif any(k in matched_pkeys for k in ('R2', 'FAMIDE', 'FA', 'NL[FA]', 'R2-H', 'R1-H', 'R2-H-CO2', 'R2-OH')):
                    has_acyl = True
                    if fa_norm not in explained_chains:
                        explained_chains.append(fa_norm)
        elif any(k in matched_pkeys for k in ('R2', 'FAMIDE', 'FA', 'NL[FA]', 'R2-H', 'R1-H', 'R2-H-CO2', 'R2-OH')):
            has_acyl = True

        if r1 and r2:
            is_c, d_ppm, _ = verify_sphingolipid_backbone_closure(prec_mz, norm_ck, r1, r2, adduct, candidate=candidate)
            if is_c:
                pair_closed = True
                delta_ppm = d_ppm
        elif norm_ck == 'SPB':
            if r1:
                is_c, d_ppm, _ = verify_sphingolipid_backbone_closure(prec_mz, norm_ck, r1, '0:0', adduct, candidate=candidate)
                if is_c:
                    pair_closed = True
                    delta_ppm = d_ppm
            has_acyl = True
        elif r1 and not r2:
            is_c, d_ppm, _ = verify_sphingolipid_backbone_closure(prec_mz, norm_ck, r1, '0:0', adduct, candidate=candidate)
            if is_c:
                pair_closed = True
                delta_ppm = d_ppm

    elif is_sterol:
        is_ce = (norm_ck == 'CE' or ck.startswith('CE') or c_name.startswith('CE') or c_name.startswith('ChE'))
        is_sg = (norm_ck == 'SG' or ck.startswith('SG') or c_name.startswith('SG'))
        is_asg = (norm_ck == 'ASG' or ck.startswith('ASG') or c_name.startswith('ASG'))
        if is_ce:
            is_d7 = ('d7' in c_name.lower() or 'd7' in adduct.lower() or 'd7' in str(key_id).lower())
            ce_ev = detect_ce_ions(peaks, prec_mz, r1, adduct, is_d7=is_d7)
            has_hg = ce_ev['core_found'] or any('369' in k or 'Cholester' in k for k in matched_pkeys)
            has_acyl = ce_ev['fa_loss_found'] or any(k in matched_pkeys for k in ('M-FA', 'R1-CO', '[FA+H]+', 'R1'))
            if ce_ev['core_found']:
                pair_intensity += ce_ev['total_intensity']
                matched_peak_indices.update(ce_ev['matched_indices'])
            if r1:
                is_c, d_ppm, _ = verify_sterol_backbone_closure(prec_mz, 'CE', r1, adduct, cand_name=c_name, candidate=candidate)
                if is_c:
                    pair_closed = True
                    delta_ppm = d_ppm
                    if ce_ev['core_found'] or has_hg:
                        has_acyl = True
                if has_acyl and r1 not in explained_chains:
                    explained_chains.append(r1)
        elif is_sg:
            sg_ev = detect_sg_ions(peaks, prec_mz, ck, c_name, adduct, polarity=polarity)
            has_hg = sg_ev['core_found'] or sg_ev['hexose_found']
            if sg_ev['has_diagnostic']:
                pair_intensity += sg_ev['total_intensity']
                matched_peak_indices.update(sg_ev['matched_indices'])
            is_c, d_ppm, _ = verify_sg_backbone_closure(prec_mz, ck, adduct, cand_name=c_name, candidate=candidate)
            if is_c:
                pair_closed = True
                delta_ppm = d_ppm
            elif (ppm_err is not None and abs(float(ppm_err)) <= 20.0 and sg_ev['has_diagnostic']):
                pair_closed = True
                delta_ppm = float(ppm_err)
            if sg_ev['core_found'] and sg_ev['sterol_name'] not in explained_chains:
                explained_chains.append(sg_ev['sterol_name'])
        elif is_asg:
            asg_ev = detect_asg_ions(peaks, prec_mz, ck, c_name, r1, adduct, polarity=polarity, detected_fas=detected_fas)
            has_hg = asg_ev['core_found'] or asg_ev['hexose_found']
            has_acyl = asg_ev['fa_found']
            if asg_ev['has_diagnostic']:
                pair_intensity += asg_ev['total_intensity']
                matched_peak_indices.update(asg_ev['matched_indices'])
            if r1:
                is_c, d_ppm, _ = verify_asg_backbone_closure(prec_mz, ck, r1, adduct, cand_name=c_name, candidate=candidate)
                if is_c:
                    pair_closed = True
                    delta_ppm = d_ppm
            if not pair_closed and ppm_err is not None and abs(float(ppm_err)) <= 20.0 and asg_ev['has_diagnostic']:
                pair_closed = True
                delta_ppm = float(ppm_err)
            if asg_ev['core_found'] and asg_ev['sterol_name'] not in explained_chains:
                explained_chains.append(asg_ev['sterol_name'])
            if r1 and has_acyl and r1 not in explained_chains:
                explained_chains.append(r1)
        else:
            se_ev = detect_se_ions(peaks, prec_mz, ck, c_name, r1, adduct)
            has_hg = se_ev['core_found']
            has_acyl = se_ev['fa_loss_found'] or any(k in matched_pkeys for k in ('M-FA', 'R1-CO', '[FA+H]+', 'R1'))
            if se_ev['core_found']:
                pair_intensity += se_ev['total_intensity']
                matched_peak_indices.update(se_ev['matched_indices'])
            if r1:
                is_c, d_ppm, _ = verify_sterol_backbone_closure(prec_mz, norm_ck, r1, adduct, cand_name=c_name, candidate=candidate)
                if is_c:
                    pair_closed = True
                    delta_ppm = d_ppm
                if has_acyl and r1 not in explained_chains:
                    explained_chains.append(r1)

    elif is_bile_acid:
        ba_ev = detect_bile_acid_evidence(peaks, prec_mz, polarity, norm_ck)
        has_hg = ba_ev['has_diagnostic'] or any(k in matched_pkeys for k in ('DCA-2H2O+H', 'LCA-H2O+H', 'CA-3H2O+H', 'DCA-H2O+H', 'CA-2H2O+H'))
        pair_intensity += ba_ev['total_intensity']
        matched_peak_indices.update(ba_ev['matched_indices'])
        is_c, d_ppm, _ = verify_bile_acid_backbone_closure(prec_mz, norm_ck, c_name, adduct, polarity, formula)
        if is_c:
            pair_closed = True
            delta_ppm = d_ppm

    elif is_free_sterol:
        sterol_ev = detect_free_sterol_evidence(peaks, norm_ck if norm_ck != 'FreeSterols' else c_name)
        has_hg = sterol_ev['has_diagnostic']
        pair_intensity += sterol_ev['total_intensity']
        matched_peak_indices.update(sterol_ev['matched_indices'])
        is_c, d_ppm, _ = verify_free_sterol_backbone_closure(prec_mz, c_name, adduct, polarity, formula)
        if is_c:
            pair_closed = True
            delta_ppm = d_ppm

    elif is_coq:
        coq_ev = detect_coq_evidence(peaks, prec_mz, adduct)
        has_hg = coq_ev['has_diagnostic']
        pair_intensity += coq_ev['total_intensity']
        matched_peak_indices.update(coq_ev['matched_indices'])
        is_c, d_ppm, _ = verify_coq_backbone_closure(prec_mz, c_name, adduct, formula)
        if is_c:
            pair_closed = True
            delta_ppm = d_ppm

    elif is_tocopherol:
        toc_ev = detect_tocopherol_evidence(peaks, polarity, c_name)
        has_hg = toc_ev['has_diagnostic']
        pair_intensity += toc_ev['total_intensity']
        matched_peak_indices.update(toc_ev['matched_indices'])
        is_c, d_ppm, _ = verify_tocopherol_backbone_closure(prec_mz, c_name, adduct, polarity, formula)
        if is_c:
            pair_closed = True
            delta_ppm = d_ppm

    # Formula consistency check
    f_core_c = get_formula_core_carbons(norm_ck, c_name, formula)
    name_comp = parse_comp_string(c_name)
    formula_consistent = False
    formula_contradicts = False
    if f_core_c is not None and name_comp:
        name_c = int(name_comp.split(':')[0])
        if name_c == f_core_c:
            formula_consistent = True
        else:
            formula_contradicts = True

    # Ladder tier assignment
    if is_sphingo:
        if norm_ck == 'Cer':
            if polarity == 'negative':
                if pair_closed and has_backbone and has_acyl and not formula_contradicts:
                    tier = 1
                elif pair_closed and (has_backbone or has_lcb or has_acyl) and not formula_contradicts:
                    tier = 2
                elif has_backbone or has_lcb or has_acyl or has_hg:
                    tier = 3
                else:
                    tier = 4
            else:
                if pair_closed and has_lcb and has_acyl and not formula_contradicts:
                    tier = 1
                elif pair_closed and (has_lcb or has_acyl) and not formula_contradicts:
                    tier = 2
                elif has_lcb or has_acyl or has_hg:
                    tier = 3
                else:
                    tier = 4
        elif norm_ck == 'SPB':
            if pair_closed and has_lcb and not formula_contradicts:
                tier = 1
            elif pair_closed:
                tier = 2
            elif has_lcb:
                tier = 3
            else:
                tier = 4
        elif norm_ck == 'SM':
            has_both_chains = (has_lcb and has_acyl) or (len(explained_chains) >= 2)
            if pair_closed and has_both_chains and (has_hg or polarity == 'positive') and not formula_contradicts:
                tier = 1
            elif pair_closed and has_both_chains and not formula_contradicts:
                tier = 2
            elif has_both_chains or has_lcb or has_acyl or has_hg:
                tier = 3
            else:
                tier = 4
        elif norm_ck in ('HexCer', 'Hex2Cer', 'Hex3Cer', 'SHexCer'):
            has_chain_ev = has_lcb or has_acyl or has_backbone or len(explained_chains) >= 1
            if pair_closed and (has_hg or has_backbone) and (has_acyl or has_lcb) and not formula_contradicts:
                tier = 1
            elif pair_closed and (has_hg or has_backbone or has_chain_ev) and not formula_contradicts:
                tier = 2
            elif has_hg or has_backbone or has_lcb or has_acyl:
                tier = 3
            else:
                tier = 4
        else:
            has_chain_ev = has_lcb or has_acyl or has_backbone or len(explained_chains) >= 1
            if pair_closed and has_hg and has_chain_ev and not formula_contradicts:
                tier = 1
            elif pair_closed and has_chain_ev and not formula_contradicts:
                tier = 2
            elif pair_closed and has_hg and not formula_contradicts:
                tier = 3
            elif has_hg or has_lcb or has_acyl or has_backbone:
                tier = 3
            else:
                tier = 4

    elif is_sterol:
        is_ce = (norm_ck == 'CE' or ck.startswith('CE') or c_name.startswith('CE') or c_name.startswith('ChE'))
        is_sg = (norm_ck == 'SG' or ck.startswith('SG') or c_name.startswith('SG'))
        is_asg = (norm_ck == 'ASG' or ck.startswith('ASG') or c_name.startswith('ASG'))
        if is_ce:
            if pair_closed and has_hg and not formula_contradicts:
                tier = 1
            elif pair_closed and not formula_contradicts:
                tier = 2
            elif has_hg or has_acyl:
                tier = 3
            else:
                tier = 4
        elif is_sg:
            if pair_closed and has_hg and not formula_contradicts:
                tier = 1
            elif has_hg:
                tier = 2
            else:
                tier = 4
        elif is_asg:
            if pair_closed and has_hg and has_acyl and not formula_contradicts:
                tier = 1
            elif pair_closed and (has_hg or has_acyl) and not formula_contradicts:
                tier = 2
            elif has_hg or has_acyl:
                tier = 3
            else:
                tier = 4
        else:
            # Plant / Fungal Sterol Esters (SE): Must possess its OWN verified sterol core (has_hg=True) to be Tier 1 or Tier 2.
            # Without diagnostic sterol core ion, SE is an unconfirmed ghost (Tier 4)!
            if pair_closed and has_hg and not formula_contradicts:
                tier = 1
            elif has_hg:
                tier = 3
            else:
                tier = 4

    elif is_bile_acid:
        if pair_closed and has_hg and not formula_contradicts:
            tier = 1
        elif has_hg:
            tier = 3
        else:
            tier = 4

    elif is_free_sterol:
        if pair_closed and has_hg and not formula_contradicts:
            tier = 1
        elif has_hg:
            tier = 3
        else:
            tier = 4

    elif is_coq:
        if pair_closed and has_hg and not formula_contradicts:
            tier = 1
        elif has_hg:
            tier = 3
        else:
            tier = 4

    elif is_tocopherol:
        if pair_closed and has_hg and not formula_contradicts:
            tier = 1
        elif has_hg:
            tier = 3
        else:
            tier = 4

    else:
        if pair_closed and has_hg and (has_acyl or has_lcb) and not formula_contradicts:
            tier = 1
        elif pair_closed and (has_hg or has_acyl or has_lcb) and not formula_contradicts:
            tier = 2
        elif has_lcb or has_acyl or has_hg:
            tier = 3
        else:
            tier = 4

    exp_frac, co_el_frac, co_el_peaks = analyze_co_elution_and_explained_energy(
        peaks, matched_peak_indices, base_i, prec_mz=prec_mz
    )

    # Physical Rule: In negative mode ESI, Ceramide without diagnostic LCB or headgroup
    # and zero explained intensity is an unconfirmed precursor ghost. Demote to Tier 4!
    if polarity == 'negative' and (norm_ck in ('Cer', 'Ceramide') or ck.startswith('Cer')):
        if not has_lcb and not has_hg and exp_frac <= 0.001:
            tier = 4

    tier_base_score = {1: 100000.0, 2: 50000.0, 3: 10000.0, 4: 0.0}[tier]
    prec_bonus = 50.0 if (pair_closed and abs(delta_ppm) <= 15.0) else 0.0
    formula_bonus = 100.0 if formula_consistent else (-100.0 if formula_contradicts else 0.0)

    arbitration_score = tier_base_score + pair_intensity * 0.1 + exp_frac * 500.0 + prec_bonus + formula_bonus + orig_score

    tier_names = {
        1: "Tier 1: Full Structure (Core/Backbone + Diagnostic Closed)",
        2: "Tier 2: Molecular Species (Precursor Closed + Primary Diagnostic)",
        3: "Tier 3: Partial / Orphan Chain / Single Fragment",
        4: "Tier 4: Unmatched"
    }

    return {
        'candidate_id': candidate.get('candidate_id', c_name),
        'name': c_name,
        'class_keyID': key_id,
        'class_key': ck,
        'normalized_class': norm_ck,
        'adduct': adduct,
        'evidence_tier': tier,
        'evidence_tier_name': tier_names[tier],
        'chain_status': 'Both_Closed' if (pair_closed and has_lcb and has_acyl) else ('Single_Observed' if (has_lcb or has_acyl or has_hg) else 'None'),
        'mass_balance_closed': pair_closed,
        'delta_ppm': delta_ppm,
        'has_headgroup': has_hg,
        'has_lcb': has_lcb,
        'has_acyl': has_acyl,
        'has_backbone': has_backbone,
        'explained_chains': explained_chains,
        'pair_intensity': pair_intensity,
        'explained_intensity_fraction': exp_frac,
        'co_eluting_fraction': co_el_frac,
        'co_eluting_peaks_count': len(co_el_peaks),
        'arbitration_score': arbitration_score,
        'orig_score': orig_score,
        'orig_obj': candidate
    }


# ── Arbitration and Reranking ─────────────────────────────────────────────────
def arbitrate_sphingolipid_candidates(results: List[Dict[str, Any]], spectrum: Dict[str, Any]) -> List[Dict[str, Any]]:
    """
    Arbitrate and re-rank candidate list for Sphingolipids & Sterols (Cluster 10).
    Resolves cross-class conflicts (e.g. TG vs Cer, PC vs SM, PE vs CerPE, TG vs CoQ, FA vs BA) while preserving Group A stability.
    """
    if not results or len(results) <= 1:
        return results

    peaks = spectrum.get('peaks', [])
    prec_mz = float(spectrum.get('precursor_mz', 0.0) or 0.0)
    detected_fas = detect_carboxylate_anions(peaks)
    detected_lcbs = detect_lcb_ions(peaks, prec_mz=prec_mz)

    dossiers = []
    for r in results:
        d = build_sphingolipid_sterol_dossier(r, spectrum, detected_fas, detected_lcbs)
        dossiers.append(d)

    top1 = dossiers[0]

    # Group A Stability Protection:
    # If initial Top 1 already has Tier 1 or Tier 2 verification with valid mass balance, preserve it!
    if top1['evidence_tier'] in (1, 2) and top1['mass_balance_closed']:
        return results

    # Group B Correction:
    # Promote verified Tier 1 or Tier 2 candidates if Top 1 is unverified (Tier 3 or 4)
    tier1_cands = [d for d in dossiers if d['evidence_tier'] == 1 and d['mass_balance_closed']]
    tier2_cands = [d for d in dossiers if d['evidence_tier'] == 2 and d['mass_balance_closed']]

    best_pool = tier1_cands if tier1_cands else tier2_cands
    if best_pool:
        best_pool.sort(
            key=lambda x: (
                x['has_headgroup'],
                len(x['explained_chains']),
                x['explained_intensity_fraction'],
                x['arbitration_score'],
                x['orig_score']
            ),
            reverse=True
        )
        winner = best_pool[0]
        rest = [d['orig_obj'] for d in dossiers if d['candidate_id'] != winner['candidate_id']]
        return [winner['orig_obj']] + rest

    # If neither Tier 1 nor Tier 2 candidate exists, preserve original ranking (Group A stability)
    return results
