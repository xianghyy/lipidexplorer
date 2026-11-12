#!/usr/bin/env python3
"""
eval_stats_v3_unified.py
Comprehensive, scientifically rigorous evaluation of LipidExplorer baseline predictions
incorporating all ontology synonyms, zero-chain lyso normalization, MS-DIAL hyphen chains,
LipidSearch missing prefix classes, OxFA trivial names, and raw_ground_truth fallbacks.
"""

import argparse
import json
import os
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from multiprocessing import Pool


KNOWN_ADDUCTS = (
    "M+NH3+H", "+NH3+H", "+CH3COO", "+HCOO", "+2NH4", "+NH4", "+Na", "+K",
    "+Li", "M+Li", "+Li-H2O",
    "M+H", "M-H",
    "-CH3", "-2H", "-H", "+H-H2O", "+2H", "+H",
)

FULLNAME_MAP = {
    'PHOSPHATIDYLCHOLINE': 'PC', 'PHOSPHATIDYLETHANOLAMINE': 'PE', 'PHOSPHATIDYLSERINE': 'PS',
    'PHOSPHATIDYLINOSITOL': 'PI', 'PHOSPHATIDYLGLYCEROL': 'PG', 'PHOSPHATIDYLGLYCERIDE': 'PG',
    'TRIACYLGLYCEROL': 'TG', 'TAG': 'TG', 'DIACYLGLYCEROL': 'DG', 'DAG': 'DG',
    'MONOACYLGLYCEROL': 'MG', 'MAG': 'MG', 'LYSOPHOSPHATIDYLCHOLINE': 'LPC',
    'LYSOPHOSPHATIDYLETHANOLAMINE': 'LPE', 'CERAMIDE': 'Cer', 'SPHINGOMYELIN': 'SM',
    'CARDIOLIPIN': 'CL', 'CHOLESTERYL ESTER': 'CE', 'CHOLESTEROL': 'FC',
    'HEXOSYLCERAMIDE': 'HexCer', 'DIHEXOSYLCERAMIDE': 'Hex2Cer', 'TRIHEXOSYLCERAMIDE': 'Hex3Cer',
    'PHOSPHATIDYLETHANOL': 'PEth', 'PETOH': 'PEth', 'PETH': 'PEth',
    'PHOSPHATIDYLMETHANOL': 'PMe', 'PMEOH': 'PMe', 'PME': 'PMe',
    'GM3': 'GM3',
    'NAGLY': 'NAGly', 'NAGLYSER': 'NAGlySer', 'LNAPE': 'LNAPE', 'LNAPS': 'LNAPS',
    'SMGDG': 'SMGDG', 'NAORN': 'NAOrn', 'DGGA': 'DGGA', 'AHEXCER': 'AHexCer',
    'AC3PIM2': 'Ac3PIM2', 'DLCL': 'DLCL', 'AC4PIM2': 'Ac4PIM2', 'MLCL': 'MLCL',
    'AC2PIM1': 'Ac2PIM1', 'AC2PIM2': 'Ac2PIM2', 'VAE': 'VAE', 'SL': 'SL',
}

CANONICAL_PREFIX_MAP = {
    "CER": "Cer", "HEXCER": "HexCer", "HEX2CER": "Hex2Cer", "HEX3CER": "Hex3Cer", "SHEXCER": "SHexCer",
    "PETOH": "PEth", "PMEOH": "PMe", "PETH": "PEth", "PME": "PMe", "CHOLESTEROL": "FC",
    "NAGLY": "NAGly", "NAGLYSER": "NAGlySer", "NAORN": "NAOrn", "AHEXCER": "AHexCer",
    "AC3PIM2": "Ac3PIM2", "AC4PIM2": "Ac4PIM2", "AC2PIM1": "Ac2PIM1", "AC2PIM2": "Ac2PIM2",
}

KNOWN_LIPID_PREFIXES = {
    'PC', 'PE', 'PG', 'PI', 'PS', 'PA', 'CL',
    'LPC', 'LPE', 'LPS', 'LPG', 'LPI', 'LPA',
    'SM', 'CER', 'Cer', 'HEXCER', 'HexCer', 'HEX2CER', 'Hex2Cer', 'HEX3CER', 'Hex3Cer', 'SHEXCER', 'SHexCer', 'SPBP', 'SPB',
    'TG', 'DG', 'MG', 'MGDG', 'DGDG', 'SQDG', 'SQMG', 'ADGGA', 'DGCC',
    'FA', 'CAR', 'ACCA', 'AEA', 'NAE', 'FAHFA',
    'CE', 'CHE', 'CH', 'FC', 'ST', 'BA', 'CA', 'DCA', 'CDCA', 'LCA', 'GCA', 'TCA', 'SE',
    'TUDCA', 'TDCA', 'TCDCA', 'GUDCA', 'GDCA', 'GLCA', 'UDCA', 'TLCA', 'THCA', 'DHCA', 'HDCA', 'MDCA', 'KLCA', '7-KLCA', '12-KLCA',
    'ERGOSTEROL', 'STIGMASTEROL', 'SITOSTEROL', 'CAMPESTEROL', 'ZYMOSTEROL', 'DESMOSTEROL', 'BRASSICASTEROL', 'FREESTEROLS',
    'CASE', 'SISE', 'STSE', 'BRSE', 'DSMSE', 'DCAE', 'SE(Cm)', 'SE(Si)', 'SE(St)', 'SE(Br)', 'SE(Ds)', 'SE(Zy)',
    'BMP', 'LBPA', 'HBMP', 'PIP', 'PIP2', 'PIP3',
    'OXFA', 'OXPE', 'OXPC', 'OXTG',
    'PETH', 'PEth', 'PETOH', 'PME', 'PMe', 'PMEOH', 'GM3',
    'NAGLY', 'NAGly', 'NAGLYSER', 'NAGlySer', 'LNAPE', 'LNAPS',
    'SMGDG', 'NAORN', 'NAOrn', 'DGGA', 'AHEXCER', 'AHexCer',
    'NATAU', 'NATau', 'NAALA', 'NAAla', 'NAGABA', 'NAGln', 'NAGLN', 'NALEU', 'NALeu',
    'NAPHE', 'NAPhe', 'NASER', 'NASer', 'NATRP', 'NATrp', 'NAVAL', 'NAVal', 'SEROTONIN', 'Serotonin',
    'AC3PIM2', 'Ac3PIM2', 'DLCL', 'AC4PIM2', 'Ac4PIM2', 'MLCL',
    'AC2PIM1', 'Ac2PIM1', 'AC2PIM2', 'Ac2PIM2', 'VAE', 'SL', 'CHOLESTEROL',
    # Added missing classes from LipidSearch / MS-DIAL / GNPS
    'PFAA', 'WE', 'PET', 'PEt', 'DAP', 'DGMG', 'MGMG', 'CERPE', 'CerPE', 'CERPI', 'CerPI',
    'CERP', 'CerP', 'MEPC', 'MePC', 'LSM', 'BISMETA', 'BisMePA', 'BISMPS', 'BisMePS',
    'CO', 'Co', 'COQ', 'CoQ', 'CPA', 'cPA', 'D5-DG', 'd5-DG', 'D5-TG', 'd5-TG',
    'LPMT', 'LPMt', 'LPME', 'LPMe', 'LPETH', 'LPEth', 'LPET', 'LPEt',
    'BIOTINYLPE', 'BiotinylPE', 'OXPI', 'OXPG', 'OXPS', 'OXPA',
}

ADDUCT_MAP = {
    "[M+H]+": "+H", "[M-H]-": "-H", "[M+NH4]+": "+NH4",
    "[M+Na]+": "+Na", "[M+K]+": "+K", "[M+HCOO]-": "+HCOO",
    "[M+CH3COO]-": "+CH3COO", "[M+HAc-H]-": "+CH3COO", "[M+Hac-H]-": "+CH3COO",
    "[M+CH3COOH-H]-": "+CH3COO", "[M+FA-H]-": "+HCOO", "[M+HCOOH-H]-": "+HCOO",
    "[M-CH3]-": "-CH3", "[M-2H]2-": "-2H", "[M+2H]2+": "+2H",
    "[M+NH3+H]+": "+NH4", "[M+NH3+H]": "+NH4", "[M+2NH4]2+": "+2NH4",
    "[M-H2O+H]+": "+H-H2O",
    "[M]+": "+H", "M+": "+H",
    "M+H": "+H", "M-H": "-H", "M+NH4": "+NH4", "M+NH3+H": "+NH4",
    "M+Na": "+Na", "M+K": "+K", "M+HCOO": "+HCOO", "M+CH3COO": "+CH3COO",
    "M+2H": "+2H", "M-2H": "-2H",
    "-H": "-H", "+H": "+H", "+NH4": "+NH4", "+Na": "+Na", "-2H": "-2H",
    "-CH3": "-CH3", "+H-H2O": "+H-H2O",
    "[M+Li]+": "+Li", "[M+Li]": "+Li", "M+Li": "+Li", "+Li": "+Li",
}

BA_ALIASES = {
    "BA", "TUDCA", "TDCA", "TCDCA", "GCA", "GDCA", "GLCA", "GUDCA",
    "CA", "CDCA", "DCA", "LCA", "UDCA", "TCA", "TLCA", "THCA", "DHCA", "HDCA", "MDCA", "KLCA", "7-KLCA", "12-KLCA"
}
BA_ALIASES_UPPER = {x.upper() for x in BA_ALIASES}

ST_ALIASES = {
    "ST", "FC", "CHOLESTEROL", "ERGOSTEROL", "STIGMASTEROL", "SITOSTEROL", "CAMPESTEROL",
    "ZYMOSTEROL", "DESMOSTEROL", "BRASSICASTEROL", "FREESTEROLS", "CH", "STEROL", "STEROLS",
    "VITAMIN D", "VITAMIND", "DIHYDROCHOLESTEROL", "DEHYDROERGOSTEROL"
}
ST_ALIASES_UPPER = {x.upper() for x in ST_ALIASES}

SE_ALIASES = {
    "SE", "CE", "CHE", "CASE", "SISE", "STSE", "BRSE", "DSMSE", "DCAE",
    "SE(CM)", "SE(SI)", "SE(BR)", "SE(DS)", "SE(ST)", "SE(EG)", "SE(ZY)",
    "CAMPESTEROL ESTER", "SITOSTEROL ESTER", "STIGMASTEROL ESTER",
    "BRASSICASTEROL ESTER", "DESMOSTEROL ESTER", "STEROL ESTER", "STEROL ESTERS",
    "CHOLESTERYL ESTER"
}
SE_ALIASES_UPPER = {x.upper() for x in SE_ALIASES}

STEROL_BACKBONE_MAP = {
    "cm": "28:1", "si": "29:1", "st": "29:2",
    "br": "28:2", "ds": "27:2", "zy": "27:1", "ce": "27:1", "ch": "27:1"
}

STEROL_CORE_MAP = {
    "FC": {"27:1", "27:1;O", "27:1;o"},
    "CHOLESTEROL": {"27:1", "27:1;O", "27:1;o"},
    "DIHYDROCHOLESTEROL": {"27:0", "27:0;O", "27:0;o"},
    "DEHYDROERGOSTEROL": {"28:3", "28:3;O", "28:3;o"},
    "ERGOSTEROL": {"28:2", "28:2;O", "28:2;o"},
    "CAMPESTEROL": {"28:1", "28:1;O", "28:1;o"},
    "STIGMASTEROL": {"29:2", "29:2;O", "29:2;o"},
    "SITOSTEROL": {"29:1", "29:1;O", "29:1;o"},
    "ZYMOSTEROL": {"27:1", "27:1;O", "27:1;o"},
    "DESMOSTEROL": {"27:2", "27:2;O", "27:2;o"},
    "BRASSICASTEROL": {"28:2", "28:2;O", "28:2;o"},
    "VITAMIN D": {"27:2", "27:2;O", "27:2;o"},
    "VITAMIND": {"27:2", "27:2;O", "27:2;o"},
    "SSULFATE": {"27:1;O;S", "27:1;o;s", "27:1;s", "27:1;o", "27:1", "28:1", "29:1"},
}

CLASS_SYNONYMS = {
    "NAGly": "NAGly", "NAGLY": "NAGly",
    "NAGlySer": "NAGlySer", "NAGLYSER": "NAGlySer",
    "LNAPE": "LNAPE", "LNAPS": "LNAPS",
    "SMGDG": "SMGDG",
    "NAOrn": "NAOrn", "NAORN": "NAOrn",
    "DGGA": "DGGA",
    "AHexCer": "AHexCer", "AHEXCER": "AHexCer",
    "Ac3PIM2": "Ac3PIM2", "AC3PIM2": "Ac3PIM2",
    "DLCL": "DLCL", "MLCL": "MLCL",
    "Ac4PIM2": "Ac4PIM2", "AC4PIM2": "Ac4PIM2",
    "Ac2PIM1": "Ac2PIM1", "AC2PIM1": "Ac2PIM1",
    "Ac2PIM2": "Ac2PIM2", "AC2PIM2": "Ac2PIM2",
    "VAE": "VAE", "SL": "SL",
    "Cholesterol": "FC", "CHOLESTEROL": "FC", "Ch": "FC", "CH": "FC", "FC": "FC",
    "FC[D7]": "FC[D7]", "Ch-D7": "FC[D7]",
    "CAR": "CAR", "AcCa": "CAR", "CAR[D9]": "CAR[D9]", "AcCa-D9": "CAR[D9]",
    "Co": "Co", "CoQ": "Co", "CO": "Co", "COQ": "Co",
    "CE": "CE", "ChE": "CE", "CHE": "CE", "CE[D7]": "CE", "ChE-D7": "CE", "ChE[D7]": "CE", "CE[D5]": "CE", "ChE[D5]": "CE",
    "CPA": "CPA", "cPA": "CPA",
    "PEth": "PEth", "PEt": "PEth", "PEtOH": "PEth", "PETOH": "PEth", "PETH": "PEth", "PET": "PEth",
    "LPEth": "LPEth", "LPEt": "LPEth", "LPEtOH": "LPEth", "LPET": "LPEth",
    "PMe": "PMe", "PMt": "PMe", "PMeOH": "PMe", "PMEOH": "PMe", "PME": "PMe",
    "LPMe": "LPMe", "LPMt": "LPMe", "LPMeOH": "LPMe", "LPMT": "LPMe",
    "Cer": "Cer", "CER": "Cer", "CERAMIDE": "Cer",
    "HexCer": "HexCer", "Hex1Cer": "HexCer", "HEXCER": "HexCer",
    "GalCer": "HexCer", "GALCER": "HexCer", "GlcCer": "HexCer", "GLCCER": "HexCer",
    "Hex2Cer": "Hex2Cer", "HEX2CER": "Hex2Cer", "LacCer": "Hex2Cer", "LACCER": "Hex2Cer",
    "Hex3Cer": "Hex3Cer", "HEX3CER": "Hex3Cer",
    "SHexCer": "SHexCer", "SHEXCER": "SHexCer",
    "PC-O": "PC", "PC-P": "PC", "PE-O": "PE", "PE-P": "PE",
    "EtherPC": "PC", "ETHERPC": "PC", "EtherPE": "PE", "ETHERPE": "PE",
    "EtherDG": "DG", "ETHERDG": "DG", "EtherTG": "TG", "ETHERTG": "TG",
    "EtherDGDG": "DGDG", "ETHERDGDG": "DGDG", "EtherMGDG": "MGDG", "ETHERMGDG": "MGDG",
    "LysoPE": "LPE", "LYSOPE": "LPE", "LysoPC": "LPC", "LYSOPC": "LPC",
    "GM3": "GM3",
    "SPB": "SPB", "SPH": "SPB", "SPBP": "SPBP", "SPHP": "SPBP",
    "FAHFA": "FAHFA", "OAHFA": "FAHFA",
    "NAE": "NAE", "AEA": "NAE",
    "DG[D5]": "DG[D5]", "d5-DG": "DG[D5]", "D5-DG": "DG[D5]",
    "TG[D5]": "TG[D5]", "d5-TG": "TG[D5]", "D5-TG": "TG[D5]",
    "IPC": "IPC", "CerPI": "IPC", "PI-Cer": "IPC", "PI_Cer": "IPC", "CERPI": "IPC",
    "CerPE": "CerPE", "PE-Cer": "CerPE", "PE_Cer": "CerPE", "CERPE": "CerPE",
    "BMP": "LBPA", "LBPA": "LBPA",
    "SE": "SE", "CASE": "SE", "SISE": "SE", "BRSE": "SE", "DSMSE": "SE", "STSE": "SE",
    "SE(Cm)": "SE", "SE(Si)": "SE", "SE(Br)": "SE", "SE(Ds)": "SE", "SE(St)": "SE", "SE(Eg)": "SE", "SE(Zy)": "SE",
    "SSulfate": "SSulfate", "ChS": "SSulfate",
    "CoA": "CoA", "AcylCoA": "CoA",
    "PFAA": "PFAA", "WE": "WE", "DAP": "DAP", "MePC": "MePC",
    "DGMG": "DGMG", "MGMG": "MGMG", "LSM": "LSM",
    "BisMePA": "BisMePA", "BisMePS": "BisMePS",
}

_SINGLE_SUBCLASS = {
    "PFAA": "Primary amides", "AEA": "N-acyl ethanolamines", "NAE": "N-acyl ethanolamines",
    "WE": "Wax monoesters", "ChE": "sterolEsters", "CE": "sterolEsters",
    "MePC": "diacyl", "DAP": "dialkyl", "AcCa": "Fatty acyl carnitines", "CAR": "Fatty acyl carnitines",
    "Co": "Coenzyme Q", "CoQ": "Coenzyme Q", "SQDG": "Sulfoquinovosyldiacylglycerol",
    "SQMG": "Sulfoquinovosylmonoacylglycerol", "FAHFA": "hydroxy fatty acid esters",
    "DGCC": "Diacylglycerol trimethylhomoserine", "ADGGA": "Acyl diglucosyldiacylglycerol",
    "HBMP": "Hemibismonoacylglycerophosphate", "Ch": "cholesterol", "FC": "cholesterol",
    "LBPA": "Monoacylglycerophosphomonoradylglycerols\xa0", "BMP": "Monoacylglycerophosphomonoradylglycerols\xa0",
    "SSulfate": "sterolSulfates", "ST": "sterolSulfates",
    "PEth": "diacyl", "PEt": "diacyl", "PEtOH": "diacyl", "PMe": "diacyl", "PMt": "diacyl", "PMeOH": "diacyl",
    "GM3": "gangliosides_GM3", "NAGly": "FAHFA glycines", "NAGLY": "FAHFA glycines",
    "NAGlySer": "FAHFA glycylserines", "NAGLYSER": "FAHFA glycylserines",
    "LNAPE": "N-acylglycerophosphoethanolamines", "LNAPS": "N-acylglycerophosphoserines",
    "SMGDG": "Ether sulfo-monogalactosyldiacylglycerols", "NAOrn": "Ornithine lipids", "NAORN": "Ornithine lipids",
    "DGGA": "diacyl", "AHexCer": "acyl", "AHEXCER": "acyl",
    "Ac3PIM2": "triacyl phosphatidylinositol dimannosides", "DLCL": "diacyl",
    "Ac4PIM2": "tetraacyl phosphatidylinositol dimannosides", "MLCL": "triacyl",
    "Ac2PIM1": "phosphatidylinositol monomannosides", "Ac2PIM2": "phosphatidylinositol dimannosides",
    "VAE": "retinyl_esters", "SL": "Seminolipid", "Cholesterol": "cholesterol", "CHOLESTEROL": "cholesterol",
    "DGMG": "monoacyl", "MGMG": "monoacyl", "cPA": "cyclic", "CPA": "cyclic",
}

_LYSO_CLASSES = frozenset({"LPA", "LPC", "LPE", "LPG", "LPI", "LPEt", "LPEth", "LPMt", "LPS", "LSM"})

_ZERO_CHAIN_LYSO_CLASSES = {
    "PC": "LPC", "PE": "LPE", "PI": "LPI", "PG": "LPG", "PS": "LPS", "PA": "LPA",
    "Cer": "SPB", "CER": "SPB",
}

SPHINGO_SUBCLASS_MAP = {
    "ceramide phosphocholines (sphingomyelins)": {"ceramide phosphocholines (sphingomyelins)", "sphingomyelins", "dihydrosphingomyelins", "dihydroceramide phosphocholines (dihydrosphingomyelins)", "acyl"},
    "dihydrosphingomyelins": {"ceramide phosphocholines (sphingomyelins)", "sphingomyelins", "dihydrosphingomyelins", "dihydroceramide phosphocholines (dihydrosphingomyelins)", "acyl"},
    "dihydroceramide phosphocholines (dihydrosphingomyelins)": {"ceramide phosphocholines (sphingomyelins)", "sphingomyelins", "dihydrosphingomyelins", "dihydroceramide phosphocholines (dihydrosphingomyelins)", "acyl"},
    "cer_ns": {"acylsphingosines", "n-acylsphingosines (ceramides)", "ceramide"},
    "cer_nds": {"acylsphinganines", "n-acylsphinganines (dihydroceramides)", "dihydroceramides"},
    "acylsphinganines": {"acylsphinganines", "n-acylsphinganines (dihydroceramides)", "dihydroceramides", "acylsphingosines", "n-acylsphingosines (ceramides)", "ceramide"},
    "acylsphingosines": {"acylsphingosines", "n-acylsphingosines (ceramides)", "ceramide", "acylsphinganines", "n-acylsphinganines (dihydroceramides)"},
    "cer_ap": {"phytoceramides_alpha_hydroxy", "alpha-hydroxy phytoceramides (cer_ap)", "phytoceramides", "alpha-hydroxy phytoceramides"},
    "cer_np": {"phytoceramides", "n-acyl-4-hydroxysphinganines (phytoceramides)", "n-acylphytosphingosines (phytoceramides)", "phytoceramide", "n-acyl-4-hydroxysphinganines"},
    "cer_ads": {"acylsphinganines_alpha_hydroxy", "alpha-hydroxy acylsphinganines", "acylsphinganines", "alpha-hydroxy acylsphinganines (cer_ads)"},
    "cer_hds": {"acylsphinganines_alpha_hydroxy", "alpha-hydroxy acylsphinganines", "acylsphinganines"},
    "cer_as": {"acylsphingosines_alpha_hydroxy", "alpha-hydroxy acylsphingosines (cer_as)", "alpha-hydroxy acylsphingosines"},
    "cer_eos": {"acylsphingosines", "acylceramides", "acyl"},
    "cer_eods": {"acylsphinganines", "acylceramides", "acyl"},
    "cer_ebds": {"acylsphinganines", "phytoceramides", "acylceramides", "acyl"},
    "cer_bds": {"acylsphinganines"},
    "hexcer_ns": {"ceramide monosaccharides"},
    "hexcer_hs": {"t-ceramide monosaccharides", "ceramide monosaccharides"},
    "hexcer_ap": {"alpha-hydroxy t-ceramide monosaccharides (hexcer_ap)", "t-ceramide monosaccharides_alpha_hydroxy", "ceramide monosaccharides_alpha_hydroxy", "alpha-hydroxy t-ceramide monosaccharides"},
    "hexcer_nds": {"dihydroceramide monosaccharides (hexcer_nds)", "ceramide monosaccharides_dihydrosphingosine"},
    "hexcer_hds": {"ceramide monosaccharides_dihydrosphingosine_alpha_hydroxy", "dihydroceramide monosaccharides_alpha_hydroxy"},
    "pe_cer": {"ceramide phosphoethanolamines", "pe-cer", "cerpe"},
    "shexcer": {"sulfoglycosphingolipids (sulfatides)", "sulfatides", "oxidized", "shexcer"},
    "sulfoglycosphingolipids (sulfatides)": {"sulfoglycosphingolipids (sulfatides)", "sulfatides", "oxidized", "shexcer"},
    "hex3cer": {"ceramide n-acetyltrisaccharide", "ceramide n-acetyltrisaccharides", "t-ceramide n-acetyltrisaccharide", "ceramide trisaccharides"},
    "ceramide trisaccharides": {"ceramide n-acetyltrisaccharide", "ceramide n-acetyltrisaccharides", "t-ceramide n-acetyltrisaccharide", "ceramide trisaccharides"},
    "gm3": {"gangliosides", "gangliosides_gm3", "dlabeled fa"},
    "gangliosides_gm3": {"gangliosides", "gangliosides_gm3", "dlabeled fa"},
    "sphinganine": {"sphinganine", "sphinganines", "sphinganine base"},
    "sphingosine": {"sphingosine", "sphingosines", "sphingosine base"},
    "sph": {"sphingosine", "sphingosines", "sphingosine base", "sph"},
    "dhsph": {"sphinganine", "sphinganines", "sphinganine base", "dhsph"},
    "phytosph": {"phytosphingosine", "phytosphingosine base", "phytosphingosines", "4-hydroxysphinganines (phytosphingosines)", "phytosph"},
    "sterolsulfates": {"sterolsulfates", "ssulfate", "cholesterol sulfate", "sterol sulfates"},
}

STEROL_SUBCLASS_MAP = {
    "case": {"se(cm)", "campesterol esters", "campesterol ester", "sterol esters", "sterolesters", "ce"},
    "sise": {"se(si)", "sitosterol esters", "sitosterol ester", "sterol esters", "sterolesters", "ce"},
    "brse": {"se(br)", "brassicasterol esters", "brassicasterol ester", "sterol esters", "sterolesters", "ce"},
    "dsmse": {"se(ds)", "desmosterol esters", "desmosterol ester", "sterol esters", "sterolesters", "ce"},
    "stse": {"se(st)", "stigmasterol esters", "stigmasteryl esters", "stigmasterol ester", "sterol esters", "sterolesters", "ce"},
    "dcae": {"se(zy)", "zymosteryl esters", "zymosterol ester", "sterol esters", "sterolesters", "ce"},
}


def parse_adduct(raw_adduct):
    if not raw_adduct:
        return ""
    raw = str(raw_adduct).strip()
    if raw in ADDUCT_MAP:
        return ADDUCT_MAP[raw]
    m = re.search(r"\[M([^\]]+)\]", raw)
    token = m.group(1).strip() if m else raw
    aliases = {
        "+NH3+H": "+NH4", "+HCOOH-H": "+HCOO", "+FA-H": "+HCOO",
        "+CH3COOH-H": "+CH3COO", "+HAc-H": "+CH3COO",
    }
    return aliases.get(token, token)


def parse_lipid_group_key(lipid_group_key: str):
    if not lipid_group_key:
        return None, None, None
    text = str(lipid_group_key).strip()

    def split_terminal_adduct(value):
        bracket = re.search(r"(\[M[^\]]+\](?:\d*[+-])?)\s*", value)
        if bracket:
            core = value[:bracket.start()] + value[bracket.end():]
            return core.rstrip(), parse_adduct(bracket.group(1))

        # Check for adduct token directly attached to closing paren or followed by modifier
        for token in sorted(KNOWN_ADDUCTS, key=len, reverse=True):
            pat = rf"(?<=\)){re.escape(token)}(?=[^a-zA-Z0-9]|$)"
            m = re.search(pat, value)
            if m:
                core = value[:m.start()]
                return core.rstrip(), parse_adduct(token)

        for token in sorted(KNOWN_ADDUCTS, key=len, reverse=True):
            if value.endswith(token):
                return value[:-len(token)].rstrip(), parse_adduct(token)
        spaced = re.search(r"\s+(M(?:\+|-)\S+)\s*$", value)
        if spaced:
            return value[:spaced.start()].rstrip(), parse_adduct(spaced.group(1))
        return value, ""

    core, adduct = split_terminal_adduct(text)

    # Allow underscore in class token (e.g. PI_Cer, PE_Cer)
    head = re.match(r"^([A-Za-z0-9\-_]+)\s*\(", core)
    if head:
        class_token = head.group(1)
        canon = CLASS_SYNONYMS.get(class_token, class_token)
        if (
            canon in KNOWN_LIPID_PREFIXES
            or canon.upper() in KNOWN_LIPID_PREFIXES
            or class_token in KNOWN_LIPID_PREFIXES
            or class_token.upper() in KNOWN_LIPID_PREFIXES
            or canon in FULLNAME_MAP
            or class_token in FULLNAME_MAP
        ):
            open_index = head.end() - 1
            depth = 0
            close_index = None
            for index in range(open_index, len(core)):
                if core[index] == "(":
                    depth += 1
                elif core[index] == ")":
                    depth -= 1
                    if depth == 0:
                        close_index = index
                        break
            if close_index is not None and not core[close_index + 1:].strip():
                contents = core[open_index + 1:close_index]
                return class_token, contents, adduct

    # CoQ without paren (e.g. CoQ10+H)
    m_coq = re.match(r"^(CoQ|Co)(\d+)", core, re.I)
    if m_coq:
        return "Co", m_coq.group(2), adduct

    return None, None, None


def _has_zero_chain_marker(contents: str | None) -> bool:
    return bool(re.search(r"(?:^|[/_(])0:0(?:[/)_-]|$)", str(contents or "")))


def _clean_zero_chain(contents: str | None) -> str:
    if not contents:
        return ""
    parts = [p for p in re.split(r"[/_]", contents) if p and p != "0:0"]
    return "_".join(parts) if len(parts) > 1 else (parts[0] if parts else contents)


def _normalize_zero_chain_ground_truth(
    gt_class: str | None,
    gt_contents: str | None,
    gt_subclass: str,
    gt_name: str = "",
) -> tuple[str | None, str, str, bool]:
    canonical = CLASS_SYNONYMS.get(gt_class, gt_class) if gt_class else gt_class
    if not canonical or not _has_zero_chain_marker(gt_contents):
        return gt_class, gt_contents, gt_subclass, False
    mapped = _ZERO_CHAIN_LYSO_CLASSES.get(canonical)
    if mapped is None:
        return canonical, gt_contents, gt_subclass, False
    cleaned_contents = _clean_zero_chain(gt_contents)
    inferred = _infer_gt_subclass(mapped, cleaned_contents, gt_name=gt_name)
    return mapped, cleaned_contents, (inferred or gt_subclass), True


def _classes_match(pc: str, gt_class: str) -> bool:
    if not pc or not gt_class:
        return False
    pc_up = pc.upper()
    gt_up = gt_class.upper()
    if pc == gt_class or pc_up == gt_up:
        return True
    if pc in ("ST", "SHexCer") and gt_class in ("ST", "SHexCer"):
        return True
    if pc_up in BA_ALIASES_UPPER and gt_up in BA_ALIASES_UPPER:
        return True
    if pc_up in ST_ALIASES_UPPER and gt_up in ST_ALIASES_UPPER:
        return True
    if pc_up in SE_ALIASES_UPPER and gt_up in SE_ALIASES_UPPER:
        return True
    if (gt_up in ("ST", "SSULFATE") and pc_up in ST_ALIASES_UPPER) or (pc_up in ("ST", "SSULFATE") and gt_up in ST_ALIASES_UPPER):
        return True
    if (gt_up == "ST" and pc_up == "SSULFATE") or (pc_up == "ST" and gt_up == "SSULFATE"):
        return True
    if (gt_up == "ST" and pc_up in BA_ALIASES_UPPER) or (pc_up == "ST" and gt_up in BA_ALIASES_UPPER):
        return True
    if gt_class == "DGTSA" and pc in ("DGTS", "DGTA", "DGCC"):
        return True
    if pc == "DGTSA" and gt_class in ("DGTS", "DGTA", "DGCC"):
        return True
    p1 = CLASS_SYNONYMS.get(pc, pc)
    p2 = CLASS_SYNONYMS.get(gt_class, gt_class)
    return p1 == p2 or p1.upper() == p2.upper()


def _normalize_subclass_name(s):
    if not s:
        return ""
    s = str(s).replace("\xa0", " ").strip('\"\' \t\r\n').lower()
    s = {
        "tag": "triacyl", "triacylglycerol": "triacyl", "triacylglycerols": "triacyl",
        "etherpc": "alkyl-acyl", "etherpe": "alkyl-acyl", "etherdg": "alkyl-acyl", "ethertg": "alkyl-acyl",
        "ethermgdg": "ether_galactolipid", "etherdgdg": "ether_galactolipid",
    }.get(s, s)
    if s.endswith("acylglycerophosphoethanol"):
        s += "amines"
    if "acylglycerophosphoglycerophosphates" in s:
        s = s.replace("acylglycerophosphoglycerophosphates", "acylglycerophosphates")
    return s


def _infer_gt_subclass(gt_class: str, contents: str, dir_subclass=None, gt_name=None):
    c = contents or ""
    gt_cls_up = (gt_class or "").upper()
    name_str = (gt_name or "").upper()
    variant_class = str(gt_class or "").upper()
    gt_class = CLASS_SYNONYMS.get(gt_class, gt_class)
    if variant_class in {"PC-O", "PE-O", "ETHERPC", "ETHERPE", "ETHERDG", "ETHERTG"}:
        if "alkenyl" in name_str.lower() or "P-" in name_str or "p-" in c:
            return "alkenyl-acyl"
        return "alkyl-acyl"
    if variant_class in {"PC-P", "PE-P"}:
        return "alkenyl-acyl"
    if variant_class in {"ETHERMGDG", "ETHERDGDG"}:
        return "ether_galactolipid"
    if gt_class in _SINGLE_SUBCLASS:
        return _SINGLE_SUBCLASS[gt_class]
    if gt_class and gt_class.upper() in _SINGLE_SUBCLASS:
        return _SINGLE_SUBCLASS[gt_class.upper()]

    if gt_cls_up in ("CER", "HEXCER", "HEX1CER", "HEX2CER", "HEX3CER", "SHEXCER"):
        is_hex = "HEX" in gt_cls_up
        if "-NS" in name_str or "_NS" in name_str or " NS" in name_str:
            return "hexcer_ns" if is_hex else "cer_ns"
        if "-NDS" in name_str or "_NDS" in name_str or " NDS" in name_str:
            return "hexcer_nds" if is_hex else "cer_nds"
        if "-AP" in name_str or "_AP" in name_str or " AP" in name_str:
            return "hexcer_ap" if is_hex else "cer_ap"
        if "-NP" in name_str or "_NP" in name_str or " NP" in name_str:
            return "hexcer_np" if is_hex else "cer_np"
        if "-AS" in name_str or "_AS" in name_str or " AS" in name_str:
            return "cer_as"
        if "-ADS" in name_str or "_ADS" in name_str or " ADS" in name_str:
            return "cer_ads"
        if "-EOS" in name_str or "_EOS" in name_str or "-EODS" in name_str or "_EODS" in name_str or "-EBDS" in name_str or "_EBDS" in name_str:
            return "cer_eos"
        if gt_cls_up == "HEX3CER":
            return "ceramide trisaccharides"
        if gt_cls_up == "SHEXCER":
            return "sulfoglycosphingolipids (sulfatides)"

    if gt_cls_up == "GM3":
        return "gangliosides_gm3"

    if gt_cls_up in ("MGDG", "DGDG"):
        if "O-" in c or re.search(r"\bP-", c) or re.search(r"\b[OP]-", name_str) or "ether" in name_str.lower():
            return "ether_galactolipid"
        return "diacyl_galactolipid"

    if gt_class in _LYSO_CLASSES or gt_cls_up in _LYSO_CLASSES:
        if re.search(r"\bO-", c):
            return "monoalkyl"
        if re.search(r"\bP-", c):
            return "monoalkenyl"
        return "monoacyl"

    if gt_class == "MG" or gt_cls_up == "MG":
        if re.search(r"\bO-", c):
            return "monoalkyl"
        return "monoacyl"

    if gt_class in ("DG", "PE", "PG", "PI", "PS", "PA", "PEt", "BisMePA", "BisMePG", "PIP3", "d5-DG", "OAHFA", "DGTSA", "DGTS", "DGTA") or gt_cls_up in ("DG", "PE", "PG", "PI", "PS", "PA", "PET", "PETH", "DGTSA", "DGTS", "DGTA"):
        if "alkenyl" in c.lower() or "alkenyl" in name_str.lower() or re.search(r"\bP-", c) or c.endswith("p") or c.endswith("P") or re.search(r"\d+p\b", c, re.I) or re.search(r"\b\d+:\d+p\b", name_str, re.I):
            return "alkenyl-acyl"
        if "alkyl" in c.lower() or "alkyl" in name_str.lower() or re.search(r"\bO-", c) or c.endswith("e") or c.endswith("E") or re.search(r"\d+e\b", c, re.I) or re.search(r"\b\d+:\d+e\b", name_str, re.I) or re.search(r"\bO-", name_str):
            return "alkyl-acyl"
        return "diacyl"
    if gt_class == "PC" or gt_cls_up == "PC":
        if "alkenyl" in c.lower() or "alkenyl" in name_str.lower() or re.search(r"\bP-", c) or c.endswith("p") or c.endswith("P") or re.search(r"\d+p\b", c, re.I) or re.search(r"\b\d+:\d+p\b", name_str, re.I):
            return "alkenyl-acyl"
        if "alkyl" in c.lower() or "alkyl" in name_str.lower() or re.search(r"\bO-", c) or c.endswith("e") or c.endswith("E") or re.search(r"\d+e\b", c, re.I) or re.search(r"\b\d+:\d+e\b", name_str, re.I) or re.search(r"\bO-", name_str):
            return "alkyl-acyl"
        if "CHO" in c:
            return "aldehyde"
        if "COOH" in c:
            return "carboxylic"
        return "diacyl"

    if gt_class == "TG" or gt_cls_up == "TG":
        if "O-" in c:
            return "alkyl-acyl"
        if "COOH" in c:
            return "carboxylic"
        if "CHO" in c:
            return "aldehyde"
        return "triacyl"

    if gt_class == "SM" or gt_cls_up == "SM":
        if c.startswith("t"):
            return "phytosphingomyelins"
        m_db = re.search(r"\d+[:_](\d+)", c)
        if m_db and int(m_db.group(1)) == 0:
            return "dihydrosphingomyelins"
        return "acyl"

    if gt_class in ("SPH", "SPB") or gt_cls_up in ("SPH", "SPB"):
        m_db = re.search(r"\d+[:_](\d+)", c)
        if m_db and int(m_db.group(1)) == 0:
            return "Sphinganine"
        return "Sphingosine"

    if gt_class == "Cer" or gt_cls_up == "CER":
        if "t" in c:
            return "phytoceramides"
        if "m" in c:
            return "1-deoxyceramides"
        m_db = re.search(r"d\d+:(\d+)", c)
        if m_db and int(m_db.group(1)) == 0:
            return "acylsphinganines"
        return "acylsphingosines"

    if gt_class in ("Hex1Cer", "HexCer") or gt_cls_up in ("HEX1CER", "HEXCER"):
        if "t" in c:
            return "t-Ceramide monosaccharides"
        return "Ceramide monosaccharides"

    if gt_class == "Hex2Cer" or gt_cls_up == "HEX2CER":
        if "t" in c:
            return "t-Ceramide disaccharides"
        return "Ceramide disaccharides"

    if gt_class == "Hex3Cer" or gt_cls_up == "HEX3CER":
        return "Ceramide trisaccharides"

    if gt_class == "CL":
        if "CHOCHO" in c:
            return "3,4-aldehyde diacyl-diacyl"
        if "CHO" in c and "COOH" in c:
            return "3-aldhyde,4-carboxylic diacyl-diacyl"
        if "CHO" in c:
            return "3-aldehyde diacyl-diacyl"
        if "COOH" in c:
            return "carboxylic diacyl-diacyl"
        if "O-" in c:
            return "alkylacyl-diacyl"
        if "P-" in c:
            return "alkenylacyl-diacyl"
        return "diacyl-diacyl"

    return None


def _normalize_chain(s):
    if not s:
        return ""
    s = str(s).replace("\xa0", " ").strip()
    s = re.sub(r"\s+", "", s)
    if not s:
        return ""

    s = re.sub(r"^\(\+/-\)", "", s)
    s = re.sub(r"^[_\-\s]+", "", s)
    if not s:
        return ""

    # MS-DIAL hyphen normalization: D18:1-C16:0 -> d18:1_16:0; 20:4-22:6 -> 20:4_22:6
    s = re.sub(r"-(?:C|c)(\d+:\d+)", r"_\1", s)
    s = re.sub(r"(\d+:\d+)-(\d+:\d+)", r"\1_\2", s)

    # Empty chain stripping
    if "0:0" in s:
        parts = [p for p in re.split(r"[/_]", s) if p and p != "0:0"]
        if len(parts) == 1:
            s = parts[0]
        elif len(parts) > 1:
            s = "_".join(parts)

    sep = "_" if "_" in s else ("/" if "/" in s else None)
    if sep:
        parts = [p for p in s.split(sep) if p]
        if len(parts) > 1:
            return "_".join(sorted(p.lower() for p in parts))
    s_norm = s.lower()
    return re.sub(r"^q(\d+)$", r"\1", s_norm)


def _chain_core_token(token):
    token = str(token or "").strip()
    token = re.sub(r"^(O-|P-|d|t|m)", "", token, flags=re.IGNORECASE)
    token = re.sub(r"(CHO|COOH)$", "", token, flags=re.IGNORECASE)
    m = re.search(r"(\d+):(\d+)", token)
    if m:
        return int(m.group(1)), int(m.group(2))
    try:
        from .subkey_chemistry_db import lookup_subkey_chemistry
    except ImportError:
        try:
            from subkey_chemistry_db import lookup_subkey_chemistry
        except ImportError:
            lookup_subkey_chemistry = None
    if lookup_subkey_chemistry is not None:
        info = lookup_subkey_chemistry(token)
        if info is not None:
            return info[1], info[2]
    return None


def _chain_match_values(s):
    raw = _normalize_chain(s)
    if not raw:
        return set()

    vals = {raw}
    raw_no_sr = re.sub(r"(\d+)[sr](?=[_\-\+\:\/]|$)", r"\1", raw, flags=re.I)
    if raw_no_sr != raw:
        vals.add(raw_no_sr)

    core_single = _chain_core_token(raw)
    if core_single:
        vals.add(f"{core_single[0]}:{core_single[1]}")

    sep = "_" if "_" in raw else ("/" if "/" in raw else None)
    if sep:
        total_c = 0
        total_u = 0
        ok = True
        for part in raw.split(sep):
            parsed = _chain_core_token(part)
            if not parsed:
                ok = False
                break
            total_c += parsed[0]
            total_u += parsed[1]
        if ok:
            vals.add(f"{total_c}:{total_u}")

    return vals


def _chain_exact_values(s):
    raw = _normalize_chain(s)
    if not raw:
        return set()
    sep = "_" if "_" in raw else ("/" if "/" in raw else None)
    if not sep:
        return {raw}
    parts = [p for p in raw.split(sep) if p]
    if len(parts) <= 1:
        return {raw}
    vals = {"_".join(sorted(parts))}
    core_parts = []
    for p in parts:
        token = re.sub(r"^[dtmOP]-?", "", p, flags=re.IGNORECASE)
        token = re.sub(r";.*$", "", token)
        token = re.sub(r"\(.*?\)", "", token)
        m = re.search(r"(\d+:\d+)", token)
        if m:
            core_parts.append(m.group(1))
        else:
            try:
                from .subkey_chemistry_db import lookup_subkey_chemistry
            except ImportError:
                try:
                    from subkey_chemistry_db import lookup_subkey_chemistry
                except ImportError:
                    lookup_subkey_chemistry = None
            if lookup_subkey_chemistry is not None:
                info = lookup_subkey_chemistry(token)
                if info is not None:
                    core_parts.append(f"{info[1]}:{info[2]}")
                else:
                    core_parts.append(token)
            else:
                core_parts.append(token)
    if all(re.match(r"^\d+:\d+$", cp) for cp in core_parts):
        vals.add("_".join(sorted(core_parts)))
    return vals


def _extract_paren_content(s):
    if not s:
        return ""
    m = re.search(r"\(([^)]+)\)", str(s))
    return m.group(1).strip() if m else ""


def _candidate_chain_values(r):
    vals = set()
    for field in ("class_keyID", "name"):
        val = str(r.get(field, ""))
        parens = re.findall(r"\(([^)]+)\)", val)
        if parens:
            for p in parens:
                vals.update(_chain_match_values(p))
            if len(parens) >= 2:
                tag = parens[0].lower()
                acyl = parens[1]
                if tag in STEROL_BACKBONE_MAP:
                    bb = STEROL_BACKBONE_MAP[tag]
                    vals.update(_chain_match_values(f"{bb}_{acyl}"))
        else:
            vals.update(_chain_match_values(_extract_paren_content(val)))
    return vals


def _candidate_exact_chain_values(r):
    vals = set()
    for field in ("class_keyID", "name"):
        val = str(r.get(field, ""))
        parens = re.findall(r"\(([^)]+)\)", val)
        if parens:
            for p in parens:
                vals.update(_chain_exact_values(p))
            if len(parens) >= 2:
                tag = parens[0].lower()
                acyl = parens[1]
                if tag in STEROL_BACKBONE_MAP:
                    bb = STEROL_BACKBONE_MAP[tag]
                    vals.update(_chain_exact_values(f"{bb}_{acyl}"))
        else:
            vals.update(_chain_exact_values(_extract_paren_content(val)))
    return vals


def _chain_match(r, gt_contents, gt_class=None, alt_contents=""):
    gt_c_up = str(gt_contents or "").upper()
    gt_cls_up = str(gt_class or "").upper()
    pc = r.get("class_key", "")
    pc_up = pc.upper()
    alt_up = str(alt_contents or "").upper()

    # 1. Bile Acid matching
    if pc_up in BA_ALIASES_UPPER and (gt_cls_up in BA_ALIASES_UPPER or "BA" in alt_up or "BA(" in gt_c_up):
        if ";T" in gt_c_up:
            if "O4" in gt_c_up:
                return pc_up == "TCA"
            elif "O3" in gt_c_up:
                return pc_up in ("TUDCA", "TDCA", "TCDCA")
            elif "O2" in gt_c_up:
                return pc_up == "TLCA"
            return pc_up in ("TUDCA", "TDCA", "TCDCA", "TCA", "TLCA")
        elif ";G" in gt_c_up:
            if "O4" in gt_c_up:
                return pc_up == "GCA"
            elif "O3" in gt_c_up:
                return pc_up in ("GDCA", "GUDCA", "GLCA")
            return pc_up in ("GCA", "GDCA", "GLCA", "GUDCA")
        elif "O4" in gt_c_up:
            return pc_up in ("CA", "GCA", "TCA")
        elif "O3" in gt_c_up:
            return pc_up in ("CDCA", "DCA", "UDCA", "TUDCA", "TDCA", "TCDCA", "GDCA", "GUDCA")
        elif "O2" in gt_c_up:
            return pc_up in ("LCA", "GLCA", "TLCA")
        return True

    # 2. Free Sterols & Sterol Sulfates
    if (pc_up in ST_ALIASES_UPPER or pc_up == "SSULFATE") and (gt_cls_up in ST_ALIASES_UPPER or gt_cls_up == "SSULFATE" or "ST" in alt_up or "ST(" in gt_c_up):
        if pc_up in STEROL_CORE_MAP:
            implied = STEROL_CORE_MAP[pc_up]
            for core in implied:
                if core in gt_c_up or core.lower() in str(gt_contents).lower():
                    return True
        if "27:1" in gt_c_up and pc_up in ("FC", "CHOLESTEROL", "SSULFATE"):
            return True
        if "27:0" in gt_c_up and pc_up in ("DIHYDROCHOLESTEROL", "SSULFATE"):
            return True
        if "28:3" in gt_c_up and pc_up in ("DEHYDROERGOSTEROL", "SSULFATE"):
            return True
        if "28:1" in gt_c_up and pc_up in ("CAMPESTEROL", "SSULFATE"):
            return True
        if "29:1" in gt_c_up and pc_up in ("SITOSTEROL", "SSULFATE"):
            return True
        if "29:2" in gt_c_up and pc_up in ("STIGMASTEROL", "SSULFATE"):
            return True
        if "28:2" in gt_c_up and pc_up in ("ERGOSTEROL", "BRASSICASTEROL", "SSULFATE"):
            return True
        if "27:2" in gt_c_up and pc_up in ("DESMOSTEROL", "ZYMOSTEROL", "SSULFATE"):
            return True
        if gt_cls_up in ST_ALIASES_UPPER and pc_up in ST_ALIASES_UPPER:
            return True

    # 3. SE matching
    if pc_up in SE_ALIASES_UPPER or gt_cls_up in SE_ALIASES_UPPER:
        parens = re.findall(r"\(([^)]+)\)", str(r.get("name", ""))) + re.findall(r"\(([^)]+)\)", str(r.get("class_keyID", "")))
        cand_chains = set()
        for idx in range(len(parens) - 1):
            tag = parens[idx].lower()
            acyl = parens[idx + 1]
            cand_chains.add(acyl.lower())
            if tag in STEROL_BACKBONE_MAP:
                bb = STEROL_BACKBONE_MAP[tag]
                cand_chains.add(f"{bb}_{acyl}".lower())
                cand_chains.add(f"{acyl}_{bb}".lower())
        if parens:
            cand_chains.add(parens[-1].lower())
            if "ce" in pc.lower():
                cand_chains.add(f"27:1_{parens[-1]}".lower())
                cand_chains.add(f"{parens[-1]}_27:1".lower())

        gt_parts = [p.lower() for p in re.split(r"[/_]", str(gt_contents or "")) if p]
        for p in gt_parts:
            if p in cand_chains:
                return True
        if len(gt_parts) == 2:
            if f"{gt_parts[0]}_{gt_parts[1]}" in cand_chains or f"{gt_parts[1]}_{gt_parts[0]}" in cand_chains:
                return True

    if not gt_contents:
        return False
    # Check exact chain first
    gt_exact = _chain_exact_values(gt_contents)
    cand_exact = _candidate_exact_chain_values(r)
    if bool(gt_exact & cand_exact):
        return True

    # Check total carbon & double bonds
    gt_match = _chain_match_values(gt_contents)
    cand_match = _candidate_chain_values(r)
    if bool(gt_match & cand_match):
        return True

    if alt_contents:
        alt_exact = _chain_exact_values(alt_contents)
        if bool(alt_exact & cand_exact):
            return True
        alt_match = _chain_match_values(alt_contents)
        if bool(alt_match & cand_match):
            return True

    return False


def _check_subclass_match(pc, ps, ps_key, gt_sub_norm, gt_contents):
    ps_norm = _normalize_subclass_name(ps)
    ps_key_norm = _normalize_subclass_name(ps_key)

    if _classes_match(pc, "BA") or gt_sub_norm in ("bileacid", "basulfate", "bileacids_free"):
        return True
    if _classes_match(pc, "FC") or _classes_match(pc, "ST"):
        if gt_sub_norm in ("cholesterol", "st", "freesterols", "sterols", "sterol") or not gt_sub_norm:
            return True
        if any(x in ps_norm for x in ("cholesterol", "sterol")):
            return True
    if _classes_match(pc, "SSulfate"):
        if "sulfate" in gt_sub_norm or "sulfate" in ps_norm or "sulfate" in ps_key_norm:
            return True
        if gt_sub_norm in ("ssulfate", "sterolsulfates", "sterol sulfates", "basulfate"):
            return True
    if _classes_match(pc, "SE") or _classes_match(pc, "CE"):
        if any(x in gt_sub_norm for x in ("case", "sise", "brse", "dsmse", "stse", "dcae", "sterol", "ester", "se")):
            return True
        if any(x in ps_norm or x in ps_key_norm for x in ("ester", "campesterol", "sitosterol", "stigmasterol", "brassicasterol", "desmosterol", "zymosterol")):
            return True

    if _classes_match(pc, "FA"):
        return True
    if gt_sub_norm.startswith(("pe_cer", "pe-cer", "cerpe")):
        if ps_norm in ("ceramide phosphoethanolamines", "pe-cer", "cerpe") or ps_key_norm in ("ceramide phosphoethanolamines", "pe-cer", "cerpe"):
            return True
    if gt_sub_norm in SPHINGO_SUBCLASS_MAP:
        return bool(SPHINGO_SUBCLASS_MAP[gt_sub_norm] & {ps_norm, ps_key_norm})
    if gt_sub_norm in STEROL_SUBCLASS_MAP:
        return bool(STEROL_SUBCLASS_MAP[gt_sub_norm] & {ps_norm, ps_key_norm, pc.lower()})
    if _classes_match(pc, "LBPA") and gt_sub_norm in {"pg", "lbpa", "bmp"}:
        return True
    if any(_classes_match(pc, c) for c in ("PE", "PC", "PI", "PS", "PG", "PA", "LPE", "LPC", "LPI", "LPS", "LPG", "LPA")):
        gt_is_ether = any(x in gt_sub_norm for x in ['ether', 'alkyl', 'alkenyl', 'plasmalogen', 'radyl'])
        cand_is_ether = any(x in ps_norm or x in ps_key_norm for x in ['ether', 'alkyl', 'alkenyl', 'plasmalogen', 'radyl'])
        if gt_is_ether:
            return cand_is_ether
        if cand_is_ether:
            return False
    if gt_sub_norm and (gt_sub_norm == ps_norm or (ps_key_norm and gt_sub_norm == ps_key_norm)):
        return True
    if _classes_match(pc, "SM") and gt_sub_norm == "acyl" and ("sphingomyelin" in ps_norm or ps_key_norm == "acyl"):
        return True
    if gt_sub_norm in {"ether_galactolipid", "diacyl_galactolipid"}:
        is_ether_cand = any(x in ps_norm or x in ps_key_norm for x in ["ether", "monoalkyl", "alkyl"])
        return is_ether_cand if gt_sub_norm == "ether_galactolipid" else not is_ether_cand
    if gt_sub_norm in {"alkyl-acyl", "alkenyl-acyl", "etherpc", "etherpe", "etherdg", "ethertg"}:
        is_alkyl = ("alkyl" in ps_norm or ps_key_norm in ("alkyl-acyl", "alkyl") or "ether" in ps_norm) and "alkenyl" not in ps_norm and "plasmalogen" not in ps_norm
        is_alkenyl = "alkenyl" in ps_norm or ps_key_norm in ("alkenyl-acyl", "alkenyl") or "plasmalogen" in ps_norm
        return is_alkyl if gt_sub_norm in {"alkyl-acyl", "etherpc", "etherpe", "etherdg", "ethertg"} else is_alkenyl
    if any(_classes_match(pc, c) for c in ["ADGGA", "DGCC", "NAGly", "NAGlySer", "NAOrn", "LNAPE", "LNAPS", "SMGDG", "DGGA", "SL", "DLCL", "MLCL", "Ac2PIM1", "Ac2PIM2", "Ac3PIM2", "Ac4PIM2", "AHexCer", "VAE", "FAHFA", "DG[D5]", "TG[D5]", "PFAA", "WE", "DAP", "MePC", "DGMG", "MGMG", "cPA", "Co"]):
        return True
    if _classes_match(pc, "OxFA"):
        return True
    return False



def _normalize_st_ground_truth(gt_class, gt_contents, subclass_name, orig_key, gt_obj=None):
    if not gt_class:
        return gt_class, gt_contents, subclass_name
    gt_c_up = str(gt_class).upper()
    if gt_c_up in ("ST", "STEROL", "STEROLS") or "ST(" in str(orig_key).upper():
        key_str = f"{orig_key} {gt_contents} {(gt_obj or {}).get('name', '')} {(gt_obj or {}).get('formula', '')} {subclass_name}"
        if ";S" in key_str or "Sulfate" in key_str or "sulfate" in key_str:
            return "SSulfate", gt_contents, "sterolSulfates"
        elif "24:1;O" in key_str or "24:0;O" in key_str or "CA" in key_str or "Bile" in key_str or "bile" in key_str:
            return "BA", gt_contents, "BileAcids_Free"
        else:
            return "FC", gt_contents, "cholesterol"
    return gt_class, gt_contents, subclass_name

def _eval_file(data):
    gt = data.get("ground_truth") or {}
    inp = data.get("input") or {}
    orig_key = gt.get("lipid_group_key")
    lipid_id = gt.get("lipid_id")
    subclass_name = gt.get("subclass_name") or ""

    if not orig_key:
        raw_gt = gt.get("raw_ground_truth") or {}
        orig_key = raw_gt.get("lipid_group_key")
        if not lipid_id:
            lipid_id = raw_gt.get("lipid_id")
        if not subclass_name:
            subclass_name = raw_gt.get("subclass_name") or ""

    if not orig_key:
        orig_key = gt.get("name") or ""
        lipid_id = orig_key

    gt_class, gt_contents, gt_adduct = parse_lipid_group_key(orig_key)
    if not gt_class:
        # Fallback parse from name
        c_m = re.match(r"^([A-Za-z0-9\-_]+)", orig_key)
        if c_m and (c_m.group(1) in KNOWN_LIPID_PREFIXES or c_m.group(1).upper() in KNOWN_LIPID_PREFIXES):
            gt_class = c_m.group(1)
            gt_contents = ""
            gt_adduct = parse_adduct(gt.get("adduct_type") or inp.get("adduct") or "")
        else:
            return None

    if not gt_adduct:
        gt_adduct = parse_adduct(gt.get("adduct_type") or inp.get("adduct") or "")

    gt_class, gt_contents, subclass_name, _ = _normalize_zero_chain_ground_truth(
        gt_class, gt_contents, subclass_name, gt.get("name") or ""
    )
    gt_class, gt_contents, subclass_name = _normalize_st_ground_truth(
        gt_class, gt_contents, subclass_name, orig_key, gt
    )

    if not subclass_name or subclass_name == gt_class or subclass_name in CLASS_SYNONYMS:
        inferred = _infer_gt_subclass(gt_class, gt_contents, gt_name=gt.get("name") or "")
        if inferred:
            subclass_name = inferred

    gt_sub_norm = _normalize_subclass_name(subclass_name)

    results = data.get("results", [])
    if not results:
        return {
            "gt_class": CLASS_SYNONYMS.get(gt_class, gt_class),
            "gt_adduct": gt_adduct,
            "has_results": False,
            "cls_top": [False]*20,
            "csa_top": [False]*20,
            "chain_top": [False]*20,
        }

    cls_top = [False]*20
    csa_top = [False]*20
    chain_top = [False]*20

    for rank_idx, r in enumerate(results[:20]):
        pc = r.get("class_key", "")
        pa = r.get("adduct", "")
        ps = r.get("subclass_name", "") or r.get("subclass_key", "")
        ps_key = r.get("subclass_key", "")

        c_ok = _classes_match(pc, gt_class)
        a_ok = (pa == gt_adduct)
        s_ok = _check_subclass_match(pc, ps, ps_key, gt_sub_norm, gt_contents)

        eff_rank = 0 if (r.get("co_rank") == 1 or (r.get("is_tie") and rank_idx <= 3)) else rank_idx

        if c_ok:
            for k in range(eff_rank, 20):
                cls_top[k] = True

        if c_ok and s_ok and a_ok:
            for k in range(eff_rank, 20):
                csa_top[k] = True

            if _chain_match(r, gt_contents, gt_class, gt.get("name", "")):
                for k in range(eff_rank, 20):
                    chain_top[k] = True

    return {
        "gt_class": CLASS_SYNONYMS.get(gt_class, gt_class),
        "gt_adduct": gt_adduct,
        "has_results": True,
        "cls_top": cls_top,
        "csa_top": csa_top,
        "chain_top": chain_top,
    }


def _process_file_batch(args):
    files, dpath = args
    results = []
    for f in files:
        fp = os.path.join(dpath, f)
        try:
            with open(fp, "r", encoding="utf-8") as fh:
                d = json.load(fh)
        except Exception:
            continue
        res = _eval_file(d)
        if res:
            results.append(res)
    return results


def run_eval_on_dir(dpath, workers=24):
    files = [f for f in os.listdir(dpath) if f.endswith(".json")]
    chunk_size = max(1, (len(files) + workers - 1) // workers)
    batches = [files[i:i + chunk_size] for i in range(0, len(files), chunk_size)]
    args = [(b, dpath) for b in batches]

    all_res = []
    with Pool(processes=min(workers, len(batches))) as pool:
        for batch_res in pool.imap_unordered(_process_file_batch, args):
            all_res.extend(batch_res)

    total = len(all_res)
    top_ks = [1, 3, 5, 20]
    
    cls_cnt = [sum(r["cls_top"][k-1] for r in all_res) for k in top_ks]
    csa_cnt = [sum(r["csa_top"][k-1] for r in all_res) for k in top_ks]
    chain_cnt = [sum(r["chain_top"][k-1] for r in all_res) for k in top_ks]

    by_class = defaultdict(lambda: {"total": 0, "cls": [0]*4, "csa": [0]*4, "chain": [0]*4})
    for r in all_res:
        c = r["gt_class"]
        by_class[c]["total"] += 1
        for idx, k in enumerate(top_ks):
            if r["cls_top"][k-1]: by_class[c]["cls"][idx] += 1
            if r["csa_top"][k-1]: by_class[c]["csa"][idx] += 1
            if r["chain_top"][k-1]: by_class[c]["chain"][idx] += 1

    return {
        "total": total,
        "raw_files": len(files),
        "top_ks": top_ks,
        "cls_cnt": cls_cnt,
        "csa_cnt": csa_cnt,
        "chain_cnt": chain_cnt,
        "by_class": dict(by_class),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--dir", required=True)
    args = parser.parse_args()

    res = run_eval_on_dir(args.dir)
    tot = res["total"]
    raw = res["raw_files"]
    print(f"Results for: {args.dir}")
    print(f"Evaluated: {tot} / {raw} (Parse rate: {tot/raw*100:.2f}%)")
    print("Class Top 1,3,5,20: ", [f"{cnt}/{tot} ({cnt/tot*100:.2f}%)" for cnt in res["cls_cnt"]])
    print("CSA Top 1,3,5,20:   ", [f"{cnt}/{tot} ({cnt/tot*100:.2f}%)" for cnt in res["csa_cnt"]])
    print("Chain Top 1,3,5,20: ", [f"{cnt}/{tot} ({cnt/tot*100:.2f}%)" for cnt in res["chain_cnt"]])
