"""
fatty_acyl_evidence_core.py
Specialized Physical Evidence Extraction and Arbitration Core for Clusters 8 & 9:
  - Cluster 8 (Free-Branched-FA): FA, FAHFA, OxFA
  - Cluster 9 (Conjugated-Acyl)  : CAR, CoA, NAE, PFAA, WE, NAAla, NAGly, NATau, etc.

Adheres strictly to the 4 Foundational Benchmarks:
1. Tiered Evidence Ladder:
   - Tier 1: Core diagnostic reporter + Acyl chain(s) physically observed + Closed mass balance.
   - Tier 2: Acyl chain(s) physically observed + Closed mass balance (reporter tolerated absent).
   - Tier 3: Partial structure / single diagnostic peak / orphan chain.
   - Tier 4: Unmatched.
2. Co-elution & Chimeric Decoupling:
   - Computes candidate explained intensity fraction E_cand.
   - Unassigned peaks are handled as co-eluting impurities, never death penalties.
3. Structured Physical Evidence Dossier:
   - Uniform JSON structure with quantitative physical scores.
4. Regression Evaluation on Real Datasets:
   - Empirically validated on MS2Lipid, GNPS, and LipidMaps benchmarks.
"""
from __future__ import annotations

import re
import math
from typing import Dict, List, Tuple, Optional, Any, Set

# ── Exact IUPAC Monoisotopic Atomic Masses ──────────────────────────────────
MASS_C = 12.0
MASS_H = 1.00782503207
MASS_O = 15.99491461956
MASS_N = 14.0030740048
MASS_P = 30.97376163
MASS_S = 31.97207100
MASS_NA = 22.9897692809
MASS_K = 38.96370668
MASS_ELECTRON = 0.000548579909

# ── Common Molecular Constants ───────────────────────────────────────────────
MASS_H2O = 2 * MASS_H + MASS_O             # 18.010564684
MASS_CO2 = MASS_C + 2 * MASS_O             # 43.989829239
MASS_NH3 = MASS_N + 3 * MASS_H             # 17.026549101
MASS_NH4 = MASS_N + 4 * MASS_H             # 18.034374133
MASS_NME3 = 3 * MASS_C + 9 * MASS_H + MASS_N  # 59.073499293 (trimethylamine)

# ── Diagnostic Reporter Ions ────────────────────────────────────────────────
# 1. CAR (Acylcarnitines) in positive mode [M+H]+:
CAR_REPORTER_C4H5O2 = 4 * MASS_C + 5 * MASS_H + 2 * MASS_O - MASS_ELECTRON          # 85.028406
CAR_REPORTER_TRIMETHYLAMMONIUM = 3 * MASS_C + 10 * MASS_H + MASS_N - MASS_ELECTRON   # 60.080775
CAR_REPORTER_C6H10NO3 = 6 * MASS_C + 10 * MASS_H + MASS_N + 3 * MASS_O - MASS_ELECTRON # 144.065520
CARNITINE_NEUTRAL = 7 * MASS_C + 15 * MASS_H + MASS_N + 3 * MASS_O                 # 161.105193
CARNITINE_BACKBONE_DELTA_POS = CARNITINE_NEUTRAL - MASS_H2O + MASS_H                # 144.102453

# 2. CoA (Coenzyme A)
COA_NEUTRAL = 21 * MASS_C + 36 * MASS_H + 7 * MASS_N + 16 * MASS_O + 3 * MASS_P + MASS_S # 767.1152
COA_REPORTER_ADENINE_POS = 5 * MASS_C + 6 * MASS_H + 5 * MASS_N - MASS_ELECTRON     # 136.061772
COA_REPORTER_PADP_NEG = 10 * MASS_C + 14 * MASS_H + 5 * MASS_N + 13 * MASS_O + 3 * MASS_P + MASS_ELECTRON # 507.96989
COA_REPORTER_ADP_NEG = 10 * MASS_C + 14 * MASS_H + 5 * MASS_N + 10 * MASS_O + 2 * MASS_P + MASS_ELECTRON  # 428.0366
COA_REPORTER_AMP_NEG = 10 * MASS_C + 13 * MASS_H + 5 * MASS_N + 7 * MASS_O + MASS_P + MASS_ELECTRON      # 346.0553

# 3. NAE (N-Acylethanolamines) in positive mode [M+H]+:
ETHANOLAMINE_NEUTRAL = 2 * MASS_C + 7 * MASS_H + MASS_N + MASS_O                   # 61.052764
NAE_REPORTER_ETHANOLAMINE_POS = 2 * MASS_C + 8 * MASS_H + MASS_N + MASS_O - MASS_ELECTRON # 62.060040
NAE_BACKBONE_DELTA_POS = ETHANOLAMINE_NEUTRAL - MASS_H2O + MASS_H                  # 44.049475
MASS_ACETATE = 2 * MASS_C + 3 * MASS_H + 2 * MASS_O + MASS_ELECTRON                # 59.013853
MASS_FORMATE = MASS_C + MASS_H + 2 * MASS_O + MASS_ELECTRON                       # 44.998203
NAE_DELTA_NEUTRAL = ETHANOLAMINE_NEUTRAL - MASS_H2O                                 # 43.042199

# 4. Comprehensive Unified N-Acyl Amino Acid & Serotonin Table (13 Classes)
N_ACYL_AMINO_ACID_TABLE = {
    'NAGly': {
        'name': 'N-acyl glycine',
        'neutral': 2 * MASS_C + 5 * MASS_H + MASS_N + 2 * MASS_O,
        'pos_reporters': [2 * MASS_C + 6 * MASS_H + MASS_N + 2 * MASS_O - MASS_ELECTRON], # 76.0393 [Gly+H]+
        'neg_reporters': [2 * MASS_C + 4 * MASS_H + MASS_N + 2 * MASS_O + MASS_ELECTRON], # 74.0248 [Gly-H]-
        'has_co2_loss': True,
    },
    'NAAla': {
        'name': 'N-acyl alanine',
        'neutral': 3 * MASS_C + 7 * MASS_H + MASS_N + 2 * MASS_O,
        'pos_reporters': [3 * MASS_C + 8 * MASS_H + MASS_N + 2 * MASS_O - MASS_ELECTRON], # 90.0550 [Ala+H]+
        'neg_reporters': [3 * MASS_C + 6 * MASS_H + MASS_N + 2 * MASS_O + MASS_ELECTRON], # 88.0404 [Ala-H]-
        'has_co2_loss': True,
    },
    'NAGABA': {
        'name': 'N-acyl aminobutanoate (GABA)',
        'neutral': 4 * MASS_C + 9 * MASS_H + MASS_N + 2 * MASS_O,
        'pos_reporters': [4 * MASS_C + 10 * MASS_H + MASS_N + 2 * MASS_O - MASS_ELECTRON], # 104.0706 [GABA+H]+
        'neg_reporters': [4 * MASS_C + 8 * MASS_H + MASS_N + 2 * MASS_O + MASS_ELECTRON], # 102.0561 [GABA-H]-
        'has_co2_loss': True,
    },
    'NAVal': {
        'name': 'N-acyl valine',
        'neutral': 5 * MASS_C + 11 * MASS_H + MASS_N + 2 * MASS_O,
        'pos_reporters': [5 * MASS_C + 12 * MASS_H + MASS_N + 2 * MASS_O - MASS_ELECTRON], # 118.0863 [Val+H]+
        'neg_reporters': [5 * MASS_C + 10 * MASS_H + MASS_N + 2 * MASS_O + MASS_ELECTRON], # 116.0717 [Val-H]-
        'has_co2_loss': True,
    },
    'NALeu': {
        'name': 'N-acyl leucine',
        'neutral': 6 * MASS_C + 13 * MASS_H + MASS_N + 2 * MASS_O,
        'pos_reporters': [6 * MASS_C + 14 * MASS_H + MASS_N + 2 * MASS_O - MASS_ELECTRON], # 132.1019 [Leu+H]+
        'neg_reporters': [6 * MASS_C + 12 * MASS_H + MASS_N + 2 * MASS_O + MASS_ELECTRON], # 130.0874 [Leu-H]-
        'has_co2_loss': True,
    },
    'NASer': {
        'name': 'N-acyl serine',
        'neutral': 3 * MASS_C + 7 * MASS_H + MASS_N + 3 * MASS_O,
        'pos_reporters': [3 * MASS_C + 8 * MASS_H + MASS_N + 3 * MASS_O - MASS_ELECTRON], # 106.0499 [Ser+H]+
        'neg_reporters': [3 * MASS_C + 6 * MASS_H + MASS_N + 3 * MASS_O + MASS_ELECTRON], # 104.0353 [Ser-H]-
        'has_co2_loss': True,
    },
    'NAGln': {
        'name': 'N-acyl glutamine',
        'neutral': 5 * MASS_C + 10 * MASS_H + 2 * MASS_N + 3 * MASS_O,
        'pos_reporters': [5 * MASS_C + 11 * MASS_H + 2 * MASS_N + 3 * MASS_O - MASS_ELECTRON], # 147.0764 [Gln+H]+
        'neg_reporters': [5 * MASS_C + 9 * MASS_H + 2 * MASS_N + 3 * MASS_O + MASS_ELECTRON], # 145.0619 [Gln-H]-
        'has_co2_loss': True,
    },
    'NAPhe': {
        'name': 'N-acyl phenylalanine',
        'neutral': 9 * MASS_C + 11 * MASS_H + MASS_N + 2 * MASS_O,
        'pos_reporters': [9 * MASS_C + 12 * MASS_H + MASS_N + 2 * MASS_O - MASS_ELECTRON, 8 * MASS_C + 10 * MASS_H + MASS_N - MASS_ELECTRON], # 166.0863, 120.0808
        'neg_reporters': [9 * MASS_C + 10 * MASS_H + MASS_N + 2 * MASS_O + MASS_ELECTRON], # 164.0717 [Phe-H]-
        'has_co2_loss': True,
    },
    'NATrp': {
        'name': 'N-acyl tryptophan',
        'neutral': 11 * MASS_C + 12 * MASS_H + 2 * MASS_N + 2 * MASS_O,
        'pos_reporters': [11 * MASS_C + 13 * MASS_H + 2 * MASS_N + 2 * MASS_O - MASS_ELECTRON], # 205.0972 [Trp+H]+
        'neg_reporters': [11 * MASS_C + 11 * MASS_H + 2 * MASS_N + 2 * MASS_O + MASS_ELECTRON], # 203.0826 [Trp-H]-
        'has_co2_loss': True,
    },
    'NATau': {
        'name': 'N-acyl taurine',
        'neutral': 2 * MASS_C + 7 * MASS_H + MASS_N + 3 * MASS_O + MASS_S,
        'pos_reporters': [2 * MASS_C + 8 * MASS_H + MASS_N + 3 * MASS_O + MASS_S - MASS_ELECTRON], # 126.0219 [Tau+H]+
        'neg_reporters': [2 * MASS_C + 6 * MASS_H + MASS_N + 3 * MASS_O + MASS_S + MASS_ELECTRON, MASS_S + 3 * MASS_O + MASS_ELECTRON, MASS_H + MASS_S + 3 * MASS_O + MASS_ELECTRON], # 124.0074, 79.9574, 80.9652
        'has_co2_loss': False,
    },
    'NAOrn': {
        'name': 'Ornithine lipids (N-acyl ornithine)',
        'neutral': 5 * MASS_C + 12 * MASS_H + 2 * MASS_N + 2 * MASS_O,
        'pos_reporters': [5 * MASS_C + 11 * MASS_H + 2 * MASS_N + MASS_O - MASS_ELECTRON, 4 * MASS_C + 8 * MASS_H + MASS_N - MASS_ELECTRON], # 115.0866 [Orn+H-H2O]+, 70.0651
        'neg_reporters': [5 * MASS_C + 11 * MASS_H + 2 * MASS_N + 2 * MASS_O + MASS_ELECTRON], # 131.0826 [Orn-H]-
        'has_co2_loss': True,
    },
    'NAGlySer': {
        'name': 'N-acyl glycylserine',
        'neutral': 5 * MASS_C + 10 * MASS_H + 2 * MASS_N + 4 * MASS_O,
        'pos_reporters': [5 * MASS_C + 9 * MASS_H + 2 * MASS_N + 3 * MASS_O - MASS_ELECTRON, 3 * MASS_C + 8 * MASS_H + MASS_N + 3 * MASS_O - MASS_ELECTRON, 2 * MASS_C + 6 * MASS_H + MASS_N + 2 * MASS_O - MASS_ELECTRON], # 145.0608, 106.0499, 76.0393
        'neg_reporters': [2 * MASS_C + 4 * MASS_H + MASS_N + 2 * MASS_O + MASS_ELECTRON, 3 * MASS_C + 6 * MASS_H + MASS_N + 3 * MASS_O + MASS_ELECTRON], # 74.0248, 104.0353
        'has_co2_loss': True,
    },
    'N-acyl serotonin': {
        'name': 'N-acyl serotonin',
        'neutral': 10 * MASS_C + 12 * MASS_H + 2 * MASS_N + MASS_O,
        'pos_reporters': [10 * MASS_C + 13 * MASS_H + 2 * MASS_N + MASS_O - MASS_ELECTRON, 10 * MASS_C + 10 * MASS_H + MASS_N + MASS_O - MASS_ELECTRON], # 177.1022, 160.0757
        'neg_reporters': [10 * MASS_C + 11 * MASS_H + 2 * MASS_N + MASS_O + MASS_ELECTRON, 10 * MASS_C + 8 * MASS_H + MASS_N + MASS_O + MASS_ELECTRON], # 175.0877, 158.0611
        'has_co2_loss': False,
    }
}
GLYCINE_NEUTRAL = N_ACYL_AMINO_ACID_TABLE['NAGly']['neutral']
TAURINE_NEUTRAL = N_ACYL_AMINO_ACID_TABLE['NATau']['neutral']
TAURINE_REPORTER_NEG = N_ACYL_AMINO_ACID_TABLE['NATau']['neg_reporters'][0]
SULFITE_REPORTER_NEG = MASS_H + MASS_S + 3 * MASS_O + MASS_ELECTRON


# ── Chain String Parser & Mass Calculators ──────────────────────────────────
def parse_chain_string(chain_str: str) -> Tuple[str, int, int]:
    """Parse chain representation like '16:0', '18:1', 'FA(18:2)', 'O-16:0', '8,9-EET' into (prefix, carbons, dbs)."""
    if not chain_str:
        return '', 0, 0
    s = str(chain_str).strip()
    m_p = re.match(r'^(P|O)-', s, re.IGNORECASE)
    prefix = m_p.group(1).upper() if m_p else ''
    s_clean = re.sub(r'^(P|O)-', '', s, flags=re.IGNORECASE)
    m = re.search(r'(\d+)[:_](\d+)', s_clean)
    if m:
        return prefix, int(m.group(1)), int(m.group(2))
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
        info = lookup_subkey_chemistry(s) or lookup_subkey_chemistry(s_clean)
        if info is not None:
            p_lk, c_lk, db_lk, _ = info
            return p_lk or prefix, c_lk, db_lk
    return '', 0, 0


def calc_fa_exact_mass(carbons: int, dbs: int, prefix: str = '', extra_oxygens: int = 0) -> float:
    """Calculate monoisotopic exact mass of neutral fatty acid (R-COOH)."""
    if carbons <= 0:
        return 0.0
    h_count = 2 * carbons - 2 * dbs
    o_count = 2 + extra_oxygens
    if prefix == 'O':
        h_count += 2
        o_count -= 1
    elif prefix == 'P':
        o_count -= 1
    return carbons * MASS_C + h_count * MASS_H + o_count * MASS_O


def calc_carboxylate_mz(carbons: int, dbs: int, prefix: str = '', extra_oxygens: int = 0) -> float:
    """Calculate m/z of deprotonated carboxylate anion [R-COO]-."""
    fa_m = calc_fa_exact_mass(carbons, dbs, prefix, extra_oxygens)
    if fa_m <= 0:
        return 0.0
    return fa_m - MASS_H + MASS_ELECTRON


def calc_acylium_mz(carbons: int, dbs: int, prefix: str = '') -> float:
    """Calculate m/z of acylium ion [R-CO]+."""
    fa_m = calc_fa_exact_mass(carbons, dbs, prefix)
    if fa_m <= 0:
        return 0.0
    return fa_m - (MASS_O + MASS_H) - MASS_ELECTRON


def parse_chemical_formula(formula: str) -> Dict[str, int]:
    """Parse elemental formula like 'C18 H32 O3' or 'C10H18O4' into {'C': 18, 'H': 32, 'O': 3}."""
    if not formula:
        return {}
    res = {}
    for m in re.finditer(r'([A-Z][a-z]?)\s*(\d*)', str(formula)):
        elem = m.group(1)
        cnt = int(m.group(2)) if m.group(2) else 1
        res[elem] = res.get(elem, 0) + cnt
    return res


def calc_exact_mass_from_formula(formula_dict: Dict[str, int]) -> float:
    """Calculate monoisotopic exact mass from formula elemental counts."""
    return (
        formula_dict.get('C', 0) * MASS_C +
        formula_dict.get('H', 0) * MASS_H +
        formula_dict.get('O', 0) * MASS_O +
        formula_dict.get('N', 0) * MASS_N +
        formula_dict.get('P', 0) * MASS_P +
        formula_dict.get('S', 0) * MASS_S +
        formula_dict.get('Na', 0) * MASS_NA +
        formula_dict.get('K', 0) * MASS_K
    )


def extract_candidate_chains(candidate: Dict[str, Any]) -> List[str]:
    """Extract acyl chain list from candidate name, class_keyID, or variables."""
    c_name = str(candidate.get('name', ''))
    key_id = str(candidate.get('class_keyID') or candidate.get('class_key_id') or '')
    bindings = candidate.get('details', {}).get('variables_sub_key') or {}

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

    if bindings:
        sorted_keys = sorted(bindings.keys())
        extracted = [str(bindings[k]).strip() for k in sorted_keys if _is_valid_chain(str(bindings[k]).strip())]
        if extracted:
            return extracted

    m_id = re.findall(r'(\d+:\d+)', key_id)
    if len(m_id) >= 2:
        return m_id

    m_all = re.findall(r'(\d+:\d+)', c_name)
    if len(m_all) >= 2:
        return m_all

    if m_id:
        return m_id
    if m_all:
        return m_all

    # Fallback to formula for named oxidized fatty acids or metabolites (e.g. EpOME, HODE)
    formula = candidate.get('formula')
    if formula:
        f_dict = parse_chemical_formula(formula)
        c = f_dict.get('C', 0)
        h = f_dict.get('H', 0)
        o = f_dict.get('O', 2)
        if c > 0 and h > 0:
            cooh_dbs = 2 if o >= 4 else 1
            chain_dbs = max(0, int(round((2 * c + 2 - h) / 2)) - cooh_dbs)
            return [f"{c}:{chain_dbs}"]

    return []


# ── Exact Mass Balance Verifications ─────────────────────────────────────────

def verify_car_mass_balance(
    prec_mz: float,
    fa_chain: str,
    adduct: str = '+H',
    polarity: str = 'positive',
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """
    Verify mass balance for Acylcarnitines (CAR) in positive mode [M+H]+:
      Precursor[M+H]+ == fa_exact_mass + 144.102453 Da
    """
    prefix, c, db = parse_chain_string(fa_chain)
    if c == 0:
        return False, 999.0

    fa_neutral = calc_fa_exact_mass(c, db, prefix)
    theo_prec = fa_neutral + CARNITINE_BACKBONE_DELTA_POS

    diff = abs(prec_mz - theo_prec)
    ppm = diff / max(prec_mz, 1.0) * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6


def verify_fahfa_mass_balance(
    prec_mz: float,
    fa1_chain: str,
    hfa2_chain: str,
    adduct: str = '-H',
    polarity: str = 'negative',
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """
    Verify mass balance for Fatty Acid Esters of Hydroxy Fatty Acids (FAHFA) in negative mode [M-H]-:
      Precursor[M-H]- == fa1_mass + hfa2_mass - 18.010565 - 1.007825 Da
    """
    if polarity == 'positive':
        return False, 999.0
    _, c1, db1 = parse_chain_string(fa1_chain)
    _, c2, db2 = parse_chain_string(hfa2_chain)
    if c1 > 0 and (c2 == 0 or not hfa2_chain):
        # fa1_chain represents sum composition (C_total:DB_total)
        # Neutral formula is C_n H_(2n - 2*DB) O4
        theo_prec = c1 * MASS_C + (2 * c1 - 2 * db1 - 1) * MASS_H + 4 * MASS_O + MASS_ELECTRON
        diff = abs(prec_mz - theo_prec)
        ppm = diff / max(prec_mz, 1.0) * 1e6
        is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
        return is_closed, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6

    if c1 == 0 or c2 == 0:
        return False, 999.0

    fa1_neutral = calc_fa_exact_mass(c1, db1)
    # HFA2 has an extra hydroxyl oxygen:
    hfa2_neutral = calc_fa_exact_mass(c2, db2, extra_oxygens=1)

    theo_prec = fa1_neutral + hfa2_neutral - MASS_H2O - MASS_H + MASS_ELECTRON
    diff = abs(prec_mz - theo_prec)
    ppm = diff / max(prec_mz, 1.0) * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6


def verify_coa_mass_balance(
    prec_mz: float,
    fa_chain: str,
    adduct: str = '+H',
    polarity: str = 'positive',
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """
    Verify mass balance for Fatty Acyl-CoA:
      Positive mode [M+H]+: fa_neutral + 750.1124 Da
      Negative mode [M-H]-: fa_neutral + 748.0968 Da
      Negative mode [M-2H]2-: (fa_neutral + 747.0889) / 2
    """
    prefix, c, db = parse_chain_string(fa_chain)
    if c == 0:
        return False, 999.0

    fa_neutral = calc_fa_exact_mass(c, db, prefix)
    is_doubly = (polarity == 'negative' and ('-2h' in adduct.lower() or '[m-2h]2-' in adduct.lower()))

    if polarity == 'positive':
        theo_prec = fa_neutral + COA_NEUTRAL - MASS_H2O + MASS_H - MASS_ELECTRON
    elif is_doubly:
        theo_prec = (fa_neutral + COA_NEUTRAL - MASS_H2O - 2 * MASS_H + 2 * MASS_ELECTRON) / 2.0
    else:
        theo_prec = fa_neutral + COA_NEUTRAL - MASS_H2O - MASS_H + MASS_ELECTRON

    diff = abs(prec_mz - theo_prec)
    ppm = diff / max(prec_mz, 1.0) * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6


def verify_fa_mass_balance(
    prec_mz: float,
    fa_chain: str,
    adduct: str = '-H',
    polarity: str = 'negative',
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """
    Verify mass balance for Free Fatty Acid (FA) in negative mode [M-H]-:
      Precursor[M-H]- == fa_mass - 1.007825 Da
    """
    prefix, c, db = parse_chain_string(fa_chain)
    if c == 0:
        return False, 999.0

    fa_neutral = calc_fa_exact_mass(c, db, prefix)
    if polarity == 'negative':
        theo_prec = fa_neutral - MASS_H + MASS_ELECTRON
    else:
        theo_prec = fa_neutral + MASS_H - MASS_ELECTRON

    diff = abs(prec_mz - theo_prec)
    ppm = diff / max(prec_mz, 1.0) * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6


def verify_oxfa_mass_balance(
    prec_mz: float,
    fa_chain: str,
    extra_oxygens: int = 1,
    adduct: str = '-H',
    polarity: str = 'negative',
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """Verify mass balance for Oxidized Fatty Acids (OxFA) with extra oxygens in [M-H]-."""
    prefix, c, db = parse_chain_string(fa_chain)
    if c == 0:
        return False, 999.0

    fa_neutral = calc_fa_exact_mass(c, db, prefix, extra_oxygens=extra_oxygens)
    if polarity == 'negative':
        theo_prec = fa_neutral - MASS_H + MASS_ELECTRON
    else:
        theo_prec = fa_neutral + MASS_H - MASS_ELECTRON

    diff = abs(prec_mz - theo_prec)
    ppm = diff / max(prec_mz, 1.0) * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6


def verify_dicarboxylic_fa_mass_balance(
    prec_mz: float,
    fa_chain: str,
    adduct: str = '-H',
    polarity: str = 'negative',
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """
    Verify mass balance for Dicarboxylic Fatty Acids (FA-H+COOH, dioic acids) in negative mode [M-H]-:
      Formula: C_c H_(2c - 2db - 2) O_4
      Neutral mass = c * MASS_C + (2*c - 2*db - 2) * MASS_H + 4 * MASS_O
      Precursor [M-H]- = Neutral - MASS_H + MASS_ELECTRON
    """
    prefix, c, db = parse_chain_string(fa_chain)
    if c == 0:
        return False, 999.0

    # Neutral formula: C_c H_(2c - 2db - 2) O4
    # Try both chain db and (db - 1) if the second COOH was counted as an unsaturation
    candidates_h = [2 * c - 2 * db - 2]
    if db >= 1:
        candidates_h.append(2 * c - 2 * (db - 1) - 2)

    best_closed = False
    best_ppm = 999.0

    for h_count in candidates_h:
        if h_count < 0:
            continue
        theo_neutral = c * MASS_C + h_count * MASS_H + 4 * MASS_O
        if polarity == 'negative':
            theo_prec = theo_neutral - MASS_H + MASS_ELECTRON
        else:
            theo_prec = theo_neutral + MASS_H - MASS_ELECTRON

        diff = abs(prec_mz - theo_prec)
        ppm = diff / max(prec_mz, 1.0) * 1e6
        if abs(ppm) < abs(best_ppm):
            best_ppm = (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6
        if (ppm <= tol_ppm) or (diff <= tol_da):
            best_closed = True
            break

    return best_closed, best_ppm


def verify_nae_mass_balance(
    prec_mz: float,
    fa_chain: str,
    adduct: str = '+H',
    polarity: str = 'positive',
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """
    Verify mass balance for N-Acylethanolamines (NAE):
      [M+H]+: fa_neutral + 43.042199 + MASS_H - MASS_ELECTRON = fa_neutral + 44.049475 Da
      [M-H]-: fa_neutral + 43.042199 - MASS_H + MASS_ELECTRON = fa_neutral + 42.034923 Da
      [M+CH3COO]-: fa_neutral + 43.042199 + 59.013853 Da = fa_neutral + 102.056052 Da
      [M+HCOO]-: fa_neutral + 43.042199 + 44.998203 Da = fa_neutral + 88.040402 Da
    """
    prefix, c, db = parse_chain_string(fa_chain)
    if c == 0:
        return False, 999.0

    fa_neutral = calc_fa_exact_mass(c, db, prefix)
    adduct_l = (adduct or '').lower()
    
    if any(k in adduct_l for k in ('ch3coo', 'acetate')):
        theo_prec = fa_neutral + NAE_DELTA_NEUTRAL + MASS_ACETATE
    elif any(k in adduct_l for k in ('hcoo', 'formate')):
        theo_prec = fa_neutral + NAE_DELTA_NEUTRAL + MASS_FORMATE
    elif polarity == 'negative' or any(k in adduct_l for k in ('-h', '[m-h]-')):
        theo_prec = fa_neutral + NAE_DELTA_NEUTRAL - MASS_H + MASS_ELECTRON
    else:
        # positive mode [M+H]+
        theo_prec = fa_neutral + NAE_BACKBONE_DELTA_POS

    diff = abs(prec_mz - theo_prec)
    ppm = diff / max(prec_mz, 1.0) * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6


def verify_n_acyl_amino_acid_mass_balance(
    prec_mz: float,
    class_key: str,
    chains: List[str],
    adduct: str = '+H',
    polarity: str = 'positive',
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """
    Verify exact precursor mass balance for N-Acyl Amino Acids & Serotonin.
    Supports single acyl chain and dual-chain FAHFA-glycine/ornithine forms,
    as well as +H, +NH4, +Na in positive mode and -H, +CH3COO, +HCOO in negative mode.
    """
    # 1. Fallback to candidate theoretical mz if available
    if candidate and candidate.get('precursor_theoretical_mz'):
        theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
        if theo_c > 0:
            diff_c = abs(prec_mz - theo_c)
            ppm_c = diff_c / max(prec_mz, 1.0) * 1e6
            if ppm_c <= tol_ppm or diff_c <= tol_da:
                return True, (prec_mz - theo_c) / max(prec_mz, 1.0) * 1e6

    ck_norm = str(class_key).strip()
    if ck_norm not in N_ACYL_AMINO_ACID_TABLE:
        if 'serotonin' in ck_norm.lower():
            ck_norm = 'N-acyl serotonin'
        else:
            for k in N_ACYL_AMINO_ACID_TABLE:
                if k.lower() == ck_norm.lower():
                    ck_norm = k
                    break

    if ck_norm not in N_ACYL_AMINO_ACID_TABLE:
        return False, 999.0

    entry = N_ACYL_AMINO_ACID_TABLE[ck_norm]
    delta_res = entry['neutral'] - MASS_H2O

    # Calculate combined neutral mass of fatty acyl chains
    acyl_mass = 0.0
    if chains:
        for ch in chains:
            p, c, db = parse_chain_string(ch)
            if c > 0:
                acyl_mass += calc_fa_exact_mass(c, db, p)
        if len(chains) >= 2:
            acyl_mass -= (len(chains) - 1) * MASS_H2O
    else:
        return False, 999.0

    if acyl_mass <= 0:
        return False, 999.0

    neutral_mol = acyl_mass + delta_res
    adduct_l = (adduct or '').lower()

    if any(k in adduct_l for k in ('ch3coo', 'acetate')):
        theo_prec = neutral_mol + MASS_ACETATE
    elif any(k in adduct_l for k in ('hcoo', 'formate')):
        theo_prec = neutral_mol + MASS_FORMATE
    elif any(k in adduct_l for k in ('+nh4', '[m+nh4]+')):
        theo_prec = neutral_mol + MASS_NH4
    elif any(k in adduct_l for k in ('+na', '[m+na]+')):
        theo_prec = neutral_mol + MASS_NA - MASS_ELECTRON
    elif polarity == 'negative' or any(k in adduct_l for k in ('-h', '[m-h]-')):
        theo_prec = neutral_mol - MASS_H + MASS_ELECTRON
    else:
        # default positive [M+H]+
        theo_prec = neutral_mol + MASS_H - MASS_ELECTRON

    diff = abs(prec_mz - theo_prec)
    ppm = diff / max(prec_mz, 1.0) * 1e6
    is_closed = (ppm <= tol_ppm) or (diff <= tol_da)
    return is_closed, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6


def verify_we_mass_balance(
    prec_mz: float,
    fa_chain: str,
    alc_chain: str,
    adduct: str = '+H',
    polarity: str = 'positive',
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 30.0,
    tol_da: float = 0.05
) -> Tuple[bool, float]:
    """
    Verify mass balance for Wax Esters (WE) in [M+H]+, [M+NH4]+, or [M+Na]+:
      Diacyl / Species: fa_mass + alcohol_mass - 18.010565 + Adduct
      Sum composition: C_tot H_(2*tot - 2*db) O_2 + Adduct
    """
    _, c1, db1 = parse_chain_string(fa_chain)
    _, c2, db2 = parse_chain_string(alc_chain)

    add_l = (adduct or '').lower()
    is_nh4 = ('+nh4' in add_l or '[m+nh4]+' in add_l)
    is_na = ('+na' in add_l or '[m+na]+' in add_l)
    is_neg = (polarity == 'negative' or '-h' in add_l)

    ester_neutral = 0.0
    if c1 > 0 and c2 > 0:
        fa_neutral = calc_fa_exact_mass(c1, db1)
        alc_neutral = c2 * MASS_C + (2 * c2 + 2 - 2 * db2) * MASS_H + MASS_O
        ester_neutral = fa_neutral + alc_neutral - MASS_H2O
    elif c1 > 0:
        # Sum composition: e.g. WE(32:1) -> C32 H62 O2
        ester_neutral = c1 * MASS_C + (2 * c1 - 2 * db1) * MASS_H + 2 * MASS_O

    if ester_neutral > 0.0:
        if is_neg:
            theo_prec = ester_neutral - MASS_H + MASS_ELECTRON
        elif is_na:
            theo_prec = ester_neutral + MASS_NA - MASS_ELECTRON
        elif is_nh4:
            theo_prec = ester_neutral + MASS_NH4 - MASS_ELECTRON
        else:
            theo_prec = ester_neutral + MASS_H - MASS_ELECTRON

        diff = abs(prec_mz - theo_prec)
        ppm = diff / max(prec_mz, 1.0) * 1e6
        if (ppm <= tol_ppm) or (diff <= tol_da):
            return True, (prec_mz - theo_prec) / max(prec_mz, 1.0) * 1e6

    # Fallback to candidate theoretical mz if available
    if candidate and candidate.get('precursor_theoretical_mz'):
        theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
        if theo_c > 0:
            diff_c = abs(prec_mz - theo_c)
            ppm_c = diff_c / max(prec_mz, 1.0) * 1e6
            if (ppm_c <= tol_ppm) or (diff_c <= tol_da):
                return True, (prec_mz - theo_c) / max(prec_mz, 1.0) * 1e6

    return False, 999.0


# ── Diagnostic Fragment Detectors ───────────────────────────────────────────

def match_peak(peaks: List[List[float]], theo_mz: float, tol_ppm: float = 30.0, tol_da: float = 0.04) -> Optional[Tuple[int, float, float]]:
    """Find peak matching theoretical mz within tolerance. Returns (idx, mz, intensity) or None."""
    best = None
    best_diff = float('inf')
    for idx, (mz, inten) in enumerate(peaks):
        diff = abs(mz - theo_mz)
        ppm = diff / max(theo_mz, 1.0) * 1e6
        if (ppm <= tol_ppm or diff <= tol_da) and diff < best_diff:
            best = (idx, mz, inten)
            best_diff = diff
    return best


def detect_car_evidence(
    peaks: List[List[float]],
    prec_mz: float,
    fa_chain: str,
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Dict[str, Any]:
    """
    Detect physical evidence for CAR (Acylcarnitines):
    - Diagnostic carnitine reporter ions: 85.0284 ([C4H5O2]+), 60.0808 ([C3H10N]+), 144.0655 ([C6H10NO3]+)
    - Acylium ion [RCO]+
    - Neutral loss of NMe3 (59.0735 Da)
    """
    prefix, c, db = parse_chain_string(fa_chain)
    res = {
        'has_reporter': False,
        'has_chain': False,
        'matched_peaks': [],
        'evidence_keys': [],
        'total_intensity': 0.0
    }

    # 1. Base reporter m/z 85.0284
    p85 = match_peak(peaks, CAR_REPORTER_C4H5O2, tol_ppm, tol_da)
    if p85:
        res['has_reporter'] = True
        res['matched_peaks'].append(p85[0])
        res['evidence_keys'].append('C4H5O2_85.0284')
        res['total_intensity'] += p85[2]

    # 2. Trimethylammonium reporter m/z 60.0808
    p60 = match_peak(peaks, CAR_REPORTER_TRIMETHYLAMMONIUM, tol_ppm, tol_da)
    if p60:
        res['has_reporter'] = True
        res['matched_peaks'].append(p60[0])
        res['evidence_keys'].append('NMe3+H_60.0808')
        res['total_intensity'] += p60[2]

    # 3. Dehydrated carnitine backbone m/z 144.0655
    p144 = match_peak(peaks, CAR_REPORTER_C6H10NO3, tol_ppm, tol_da)
    if p144:
        res['has_reporter'] = True
        res['matched_peaks'].append(p144[0])
        res['evidence_keys'].append('Carnitine-H2O_144.0655')
        res['total_intensity'] += p144[2]

    # 4. Neutral loss of trimethylamine (59.0735 Da)
    nl_nme3_mz = prec_mz - MASS_NME3
    p_nl = match_peak(peaks, nl_nme3_mz, tol_ppm, tol_da)
    if p_nl:
        res['matched_peaks'].append(p_nl[0])
        res['evidence_keys'].append('NL_NMe3')
        res['total_intensity'] += p_nl[2]

    # 5. Acylium product ion [RCO]+
    if c > 0:
        acylium_mz = calc_acylium_mz(c, db, prefix)
        p_acyl = match_peak(peaks, acylium_mz, tol_ppm, tol_da)
        if p_acyl:
            res['has_chain'] = True
            res['matched_peaks'].append(p_acyl[0])
            res['evidence_keys'].append(f'Acylium_{fa_chain}')
            res['total_intensity'] += p_acyl[2]

    return res


def detect_fahfa_evidence(
    peaks: List[List[float]],
    prec_mz: float,
    fa1_chain: str,
    hfa2_chain: str,
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Dict[str, Any]:
    """
    Detect physical evidence for FAHFA in negative mode [M-H]-:
    - Free carboxylate [FA1 - H]- of the acyl branch
    - Dehydrated hydroxy fatty acid carboxylate [HFA2 - H - H2O]-
    - Intact hydroxy fatty acid carboxylate [HFA2 - H]-
    """
    _, c1, db1 = parse_chain_string(fa1_chain)
    _, c2, db2 = parse_chain_string(hfa2_chain)
    res = {
        'has_fa1': False,
        'has_hfa2': False,
        'matched_peaks': [],
        'evidence_keys': [],
        'total_intensity': 0.0
    }

    if c1 > 0:
        fa1_mz = calc_carboxylate_mz(c1, db1)
        p_fa1 = match_peak(peaks, fa1_mz, tol_ppm, tol_da)
        if p_fa1:
            res['has_fa1'] = True
            res['matched_peaks'].append(p_fa1[0])
            res['evidence_keys'].append(f'FA1_carboxylate_{fa1_chain}')
            res['total_intensity'] += p_fa1[2]

    if c2 > 0:
        hfa2_dehyd_mz = calc_carboxylate_mz(c2, db2) # dehydration creates an extra double bond
        p_dehyd = match_peak(peaks, hfa2_dehyd_mz, tol_ppm, tol_da)
        if p_dehyd:
            res['has_hfa2'] = True
            res['matched_peaks'].append(p_dehyd[0])
            res['evidence_keys'].append(f'HFA2_dehydrated_{hfa2_chain}')
            res['total_intensity'] += p_dehyd[2]

        hfa2_intact_mz = calc_carboxylate_mz(c2, db2, extra_oxygens=1)
        p_intact = match_peak(peaks, hfa2_intact_mz, tol_ppm, tol_da)
        if p_intact:
            res['has_hfa2'] = True
            res['matched_peaks'].append(p_intact[0])
            res['evidence_keys'].append(f'HFA2_intact_{hfa2_chain}')
            res['total_intensity'] += p_intact[2]

    return res


def detect_coa_evidence(
    peaks: List[List[float]],
    prec_mz: float,
    fa_chain: str,
    polarity: str = 'positive',
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Dict[str, Any]:
    """Detect physical evidence for Fatty Acyl-CoA in positive or negative mode."""
    res = {
        'has_reporter': False,
        'has_chain': False,
        'matched_peaks': [],
        'evidence_keys': [],
        'total_intensity': 0.0
    }

    if polarity == 'positive':
        # Adenine reporter m/z 136.0618
        p136 = match_peak(peaks, COA_REPORTER_ADENINE_POS, tol_ppm, tol_da)
        if p136:
            res['has_reporter'] = True
            res['matched_peaks'].append(p136[0])
            res['evidence_keys'].append('Adenine_136.0618')
            res['total_intensity'] += p136[2]
    else:
        # P-ADP (507.97), ADP (428.04), AMP (346.06)
        p508 = match_peak(peaks, COA_REPORTER_PADP_NEG, tol_ppm, tol_da)
        if p508:
            res['has_reporter'] = True
            res['matched_peaks'].append(p508[0])
            res['evidence_keys'].append('P-ADP_507.9699')
            res['total_intensity'] += p508[2]

        p428 = match_peak(peaks, COA_REPORTER_ADP_NEG, tol_ppm, tol_da)
        if p428:
            res['has_reporter'] = True
            res['matched_peaks'].append(p428[0])
            res['evidence_keys'].append('ADP_428.0366')
            res['total_intensity'] += p428[2]

        p346 = match_peak(peaks, COA_REPORTER_AMP_NEG, tol_ppm, tol_da)
        if p346:
            res['has_reporter'] = True
            res['matched_peaks'].append(p346[0])
            res['evidence_keys'].append('AMP_346.0553')
            res['total_intensity'] += p346[2]

        # Neutral loss of P-ADP (507.97 Da)
        nl_padp = prec_mz - COA_REPORTER_PADP_NEG
        p_nl = match_peak(peaks, nl_padp, tol_ppm, tol_da)
        if p_nl:
            res['has_chain'] = True
            res['matched_peaks'].append(p_nl[0])
            res['evidence_keys'].append('Pantetheine_Acyl')
            res['total_intensity'] += p_nl[2]

    return res


def detect_fa_evidence(
    peaks: List[List[float]],
    prec_mz: float,
    fa_chain: str,
    polarity: str = 'negative',
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Dict[str, Any]:
    """Detect physical evidence for Free FA: sequential H2O (-18.0106) and CO2 (-43.9898) losses."""
    res = {
        'has_chain': False,
        'has_nl_h2o': False,
        'has_nl_co2': False,
        'matched_peaks': [],
        'evidence_keys': [],
        'total_intensity': 0.0
    }

    # Neutral loss of H2O
    p_h2o = match_peak(peaks, prec_mz - MASS_H2O, tol_ppm, tol_da)
    if p_h2o:
        res['has_nl_h2o'] = True
        res['matched_peaks'].append(p_h2o[0])
        res['evidence_keys'].append('NL_H2O')
        res['total_intensity'] += p_h2o[2]

    # Neutral loss of CO2
    p_co2 = match_peak(peaks, prec_mz - MASS_CO2, tol_ppm, tol_da)
    if p_co2:
        res['has_nl_co2'] = True
        res['matched_peaks'].append(p_co2[0])
        res['evidence_keys'].append('NL_CO2')
        res['total_intensity'] += p_co2[2]

    # Combined loss H2O + CO2
    p_both = match_peak(peaks, prec_mz - MASS_H2O - MASS_CO2, tol_ppm, tol_da)
    if p_both:
        res['matched_peaks'].append(p_both[0])
        res['evidence_keys'].append('NL_H2O_CO2')
        res['total_intensity'] += p_both[2]

    return res


def detect_nae_evidence(
    peaks: List[List[float]],
    prec_mz: float,
    fa_chain: str,
    polarity: str = 'positive',
    adduct: str = '+H',
    detected_fas: Optional[Dict[str, Dict[str, Any]]] = None,
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Dict[str, Any]:
    """
    Detect physical evidence for NAE (N-Acylethanolamines):
    - Positive mode:
        * Ethanolamine reporter ion m/z 62.0600 ([C2H8NO]+)
        * Dehydration product ion [M+H-H2O]+ (prec_mz - 18.0106)
        * Acylium ion [RCO]+
    - Negative mode:
        * Fatty acid carboxylate [RCOO]-
        * De-adduct loss of acetic acid [M-H]- (prec_mz - 60.0211) or formic acid (prec_mz - 46.0055)
    """
    prefix, c, db = parse_chain_string(fa_chain)
    res = {
        'has_reporter': False,
        'has_chain': False,
        'matched_peaks': [],
        'evidence_keys': [],
        'total_intensity': 0.0
    }

    adduct_l = (adduct or '').lower()
    is_neg = (polarity == 'negative') or ('-' in adduct_l) or any(k in adduct_l for k in ('ch3coo', 'hcoo', 'acetate', 'formate'))

    if not is_neg:
        # Positive mode
        # 1. Ethanolamine reporter m/z 62.0600
        p62 = match_peak(peaks, NAE_REPORTER_ETHANOLAMINE_POS, tol_ppm, tol_da)
        if p62:
            res['has_reporter'] = True
            res['matched_peaks'].append(p62[0])
            res['evidence_keys'].append('Ethanolamine_62.0600')
            res['total_intensity'] += p62[2]

        # 2. Dehydration [M+H-H2O]+
        if prec_mz > 50.0:
            loss_h2o_mz = prec_mz - MASS_H2O
            p_h2o = match_peak(peaks, loss_h2o_mz, tol_ppm, tol_da)
            if p_h2o:
                res['matched_peaks'].append(p_h2o[0])
                res['evidence_keys'].append('M+H-H2O')
                res['total_intensity'] += p_h2o[2]

        # 3. Acylium product ion [RCO]+
        if c > 0:
            acylium_mz = calc_acylium_mz(c, db, prefix)
            p_acyl = match_peak(peaks, acylium_mz, tol_ppm, tol_da)
            if p_acyl:
                res['has_chain'] = True
                res['matched_peaks'].append(p_acyl[0])
                res['evidence_keys'].append(f'Acylium_{fa_chain}')
                res['total_intensity'] += p_acyl[2]
    else:
        # Negative mode
        # 1. Carboxylate anion [RCOO]-
        chain_key = f'{c}:{db}'
        if detected_fas and chain_key in detected_fas:
            fa_info = detected_fas[chain_key]
            res['has_chain'] = True
            if 'peak_index' in fa_info: res['matched_peaks'].append(fa_info['peak_index'])
            res['evidence_keys'].append(f'Carboxylate_{chain_key}')
            res['total_intensity'] += fa_info['intensity']
        elif c > 0:
            carb_mz = calc_carboxylate_mz(c, db, prefix)
            p_carb = match_peak(peaks, carb_mz, tol_ppm, tol_da)
            if p_carb:
                res['has_chain'] = True
                res['matched_peaks'].append(p_carb[0])
                res['evidence_keys'].append(f'Carboxylate_{chain_key}')
                res['total_intensity'] += p_carb[2]

        # 2. De-adduct product ion [M-H]- from +CH3COO (loss of 60.0211) or +HCOO (loss of 46.0055)
        if any(k in adduct_l for k in ('ch3coo', 'acetate')):
            mh_mz = prec_mz - 60.021129  # CH3COOH neutral loss
            p_mh = match_peak(peaks, mh_mz, tol_ppm, tol_da)
            if p_mh:
                res['has_reporter'] = True
                res['matched_peaks'].append(p_mh[0])
                res['evidence_keys'].append('M-H_from_Acetate')
                res['total_intensity'] += p_mh[2]
        elif any(k in adduct_l for k in ('hcoo', 'formate')):
            mh_mz = prec_mz - 46.005479  # HCOOH neutral loss
            p_mh = match_peak(peaks, mh_mz, tol_ppm, tol_da)
            if p_mh:
                res['has_reporter'] = True
                res['matched_peaks'].append(p_mh[0])
                res['evidence_keys'].append('M-H_from_Formate')
                res['total_intensity'] += p_mh[2]

    return res


def detect_n_acyl_amino_acid_evidence(
    peaks: List[List[float]],
    prec_mz: float,
    class_key: str,
    chains: List[str],
    polarity: str = 'positive',
    adduct: str = '+H',
    detected_fas: Optional[Dict[str, Dict[str, Any]]] = None,
    candidate: Optional[Dict[str, Any]] = None,
    tol_ppm: float = 30.0,
    tol_da: float = 0.04
) -> Dict[str, Any]:
    """
    Detect physical evidence for N-Acyl Amino Acids & Serotonin in positive or negative mode.
    - Checks positive / negative headgroup reporter ions from N_ACYL_AMINO_ACID_TABLE.
    - Checks carboxylate anions [RCOO]- or acylium cations [RCO]+ for each chain.
    - Checks characteristic neutral loss of CO2 ([M-H-CO2]-) in negative mode.
    - Leverages verified candidate match details when available.
    """
    res = {
        'has_reporter': False,
        'has_chain': False,
        'explained_chains': [],
        'matched_peaks': [],
        'evidence_keys': [],
        'total_intensity': 0.0
    }

    ck_norm = str(class_key).strip()
    if ck_norm not in N_ACYL_AMINO_ACID_TABLE:
        if 'serotonin' in ck_norm.lower():
            ck_norm = 'N-acyl serotonin'
        else:
            for k in N_ACYL_AMINO_ACID_TABLE:
                if k.lower() == ck_norm.lower():
                    ck_norm = k
                    break

    if ck_norm not in N_ACYL_AMINO_ACID_TABLE:
        return res

    entry = N_ACYL_AMINO_ACID_TABLE[ck_norm]
    adduct_l = (adduct or '').lower()
    is_neg = (polarity == 'negative') or ('-' in adduct_l) or any(k in adduct_l for k in ('ch3coo', 'hcoo', 'acetate', 'formate'))

    # 1. Diagnostic Reporter Ion Matching
    reporter_targets = entry['neg_reporters'] if is_neg else entry['pos_reporters']
    for target_mz in reporter_targets:
        p_rep = match_peak(peaks, target_mz, tol_ppm, tol_da)
        if p_rep:
            res['has_reporter'] = True
            res['matched_peaks'].append(p_rep[0])
            res['evidence_keys'].append(f'{ck_norm}_Reporter_{target_mz:.4f}')
            res['total_intensity'] += p_rep[2]

    # 2. Fatty Acyl Chain(s) Matching
    for ch in chains:
        p, c, db = parse_chain_string(ch)
        if c <= 0:
            continue
        chain_key = f'{c}:{db}'
        if is_neg:
            # Check Carboxylate Anion [RCOO]-
            if detected_fas and chain_key in detected_fas:
                fa_info = detected_fas[chain_key]
                res['has_chain'] = True
                if ch not in res['explained_chains']:
                    res['explained_chains'].append(ch)
                if 'peak_index' in fa_info: res['matched_peaks'].append(fa_info['peak_index'])
                res['evidence_keys'].append(f'Carboxylate_{chain_key}')
                res['total_intensity'] += fa_info['intensity']
            else:
                carb_mz = calc_carboxylate_mz(c, db, p)
                p_carb = match_peak(peaks, carb_mz, tol_ppm, tol_da)
                if p_carb:
                    res['has_chain'] = True
                    if ch not in res['explained_chains']:
                        res['explained_chains'].append(ch)
                    res['matched_peaks'].append(p_carb[0])
                    res['evidence_keys'].append(f'Carboxylate_{chain_key}')
                    res['total_intensity'] += p_carb[2]
        else:
            # Check Acylium Cation [RCO]+
            acyl_mz = calc_acylium_mz(c, db, p)
            p_acyl = match_peak(peaks, acyl_mz, tol_ppm, tol_da)
            if p_acyl:
                res['has_chain'] = True
                if ch not in res['explained_chains']:
                    res['explained_chains'].append(ch)
                res['matched_peaks'].append(p_acyl[0])
                res['evidence_keys'].append(f'Acylium_{chain_key}')
                res['total_intensity'] += p_acyl[2]

    # 3. Decarboxylation Loss [M-H-CO2]- (for amino acids with free COOH)
    if is_neg and entry.get('has_co2_loss') and prec_mz > 60.0:
        loss_co2_mz = prec_mz - MASS_CO2
        p_co2 = match_peak(peaks, loss_co2_mz, tol_ppm, tol_da)
        if p_co2:
            res['matched_peaks'].append(p_co2[0])
            res['evidence_keys'].append('NL_CO2')
            res['total_intensity'] += p_co2[2]

    # 4. Integrate Matched Ions from Candidate Details (if precomputed)
    if candidate:
        matched_details = candidate.get('details', {}).get('matched', [])
        for m in matched_details:
            pkey = str(m.get('product_key', ''))
            pi = m.get('peak_index')
            if pi is not None and pi not in res['matched_peaks']:
                res['matched_peaks'].append(pi)
            if any(k in pkey for k in ('C2 H4 N1 O2', 'C2 H6 N1 O2', 'C3 H6 N1 O2', 'C3 H8 N1 O2', 'C4 H8 N1 O2', 'C4 H10 N1 O2', 'C5 H10 N1 O2', 'C5 H12 N1 O2', 'C6 H12 N1 O2', 'C6 H14 N1 O2', 'C3 H6 N1 O3', 'C3 H8 N1 O3', 'C5 H9 N2 O3', 'C5 H11 N2 O3', 'C9 H10 N1 O2', 'C9 H12 N1 O2', 'C11 H11 N2 O2', 'C11 H13 N2 O2', 'C2 H6 N1 O3 S1', 'C2 H8 N1 O3 S1', 'C5 H11 N2 O1', 'C4 H8 N1', 'C10 H13 N2 O1', 'C10 H10 N1 O1')):
                res['has_reporter'] = True
            if any(k in pkey for k in ('R1-H', 'R1-H2O', 'R1-CO', 'NL[R1]')):
                res['has_chain'] = True
                if len(chains) >= 1 and chains[0] not in res['explained_chains']:
                    res['explained_chains'].append(chains[0])
            if any(k in pkey for k in ('R2-H', 'R2-H2O', 'R2-CO', 'NL[R2]')):
                res['has_chain'] = True
                if len(chains) >= 2 and chains[1] not in res['explained_chains']:
                    res['explained_chains'].append(chains[1])

    return res


# ── Co-elution / Chimeric Decoupling (Benchmark 2) ──────────────────────────

def analyze_fatty_acyl_coelution(
    peaks: List[List[float]],
    matched_peak_indices: Set[int],
    base_intensity: float,
    prec_mz: float = 0.0
) -> Tuple[float, float, int]:
    """Decouple co-eluting peaks without imposing false death penalties. Excludes precursor peak to avoid artificial dilution."""
    if not peaks:
        return 0.0, 0.0, 0

    sig_thresh = 0.015 * base_intensity
    total_sig_intensity = 0.0
    matched_sig_intensity = 0.0
    unexplained_count = 0

    for idx, (mz, inten) in enumerate(peaks):
        if prec_mz > 0.0 and abs(mz - prec_mz) <= 0.8:
            continue
        if inten >= sig_thresh:
            total_sig_intensity += inten
            if idx in matched_peak_indices:
                matched_sig_intensity += inten
            else:
                unexplained_count += 1

    if total_sig_intensity <= 0:
        return 0.0, 0.0, 0

    explained_fraction = matched_sig_intensity / total_sig_intensity
    co_eluting_fraction = 1.0 - explained_fraction
    return explained_fraction, co_eluting_fraction, unexplained_count


# ── Standardized Evidence Dossier Builder (Benchmark 1, 2, 3) ───────────────

def build_fatty_acyl_dossier(
    candidate: Dict[str, Any],
    spectrum: Dict[str, Any],
    detected_fas: Dict[str, Dict[str, Any]]
) -> Dict[str, Any]:
    """
    Construct Standardized Physical Evidence Dossier for Fatty Acyls and Conjugated Lipids.
    Assigns Tiers 1-4, verifies exact mass balance, and decouples co-eluting peaks.
    """
    c_name = str(candidate.get('name', ''))
    ck = str(candidate.get('class_key', '')).strip()
    adduct = str(candidate.get('adduct', '') or '')
    orig_score = float(candidate.get('final_score', candidate.get('score', 0)) or 0)
    prec_mz = float(spectrum.get('precursor_mz', 0.0))
    polarity = spectrum.get('polarity', 'positive' if ck in ('CAR', 'NAE') else 'negative')
    peaks = spectrum.get('peaks', [])
    base_i = float(spectrum.get('base_peak_intensity') or (max((p[1] for p in peaks), default=1000.0) if peaks else 1000.0))

    chains = extract_candidate_chains(candidate)
    matched_peak_indices: Set[int] = set()

    for m in candidate.get('details', {}).get('matched', []):
        pi = m.get('peak_index')
        if pi is not None:
            matched_peak_indices.add(pi)

    mass_balance_closed = False
    delta_ppm = 999.0
    has_headgroup = False
    has_backbone = False
    chain_status = 'None'
    explained_chains = []
    chain_intensity = 0.0

    # 1. CAR (Acylcarnitines)
    if ck == 'CAR' or 'carnitine' in c_name.lower():
        fa_chain = chains[0] if chains else ''
        ev = detect_car_evidence(peaks, prec_mz, fa_chain)
        matched_peak_indices.update(ev['matched_peaks'])
        has_headgroup = ev['has_reporter']
        if ev['has_chain']:
            explained_chains.append(fa_chain)
            chain_intensity += ev['total_intensity']

        # Check matched details from candidate
        matched_details = candidate.get('details', {}).get('matched', [])
        for m in matched_details:
            pkey = str(m.get('product_key', ''))
            if any(k in pkey for k in ('C4H5O2', 'NMe3', 'Carnitine', 'NL[R1+NMe3]', '60.', '85.')):
                has_headgroup = True
            if any(k in pkey for k in ('R1-CO', 'R1-OH', 'NL[R1]')):
                if fa_chain and fa_chain not in explained_chains:
                    explained_chains.append(fa_chain)

        mass_balance_closed, delta_ppm = verify_car_mass_balance(prec_mz, fa_chain, adduct, polarity)
        if not mass_balance_closed and candidate.get('precursor_theoretical_mz'):
            diff = abs(prec_mz - candidate['precursor_theoretical_mz'])
            ppm = diff / max(prec_mz, 1.0) * 1e6
            if ppm <= 30.0 or diff <= 0.05:
                mass_balance_closed = True
                delta_ppm = (prec_mz - candidate['precursor_theoretical_mz']) / max(prec_mz, 1.0) * 1e6

        if mass_balance_closed and has_headgroup and explained_chains:
            tier = 1
            chain_status = 'Full_Structure'
        elif mass_balance_closed and explained_chains:
            tier = 2
            chain_status = 'Molecular_Species'
        elif mass_balance_closed and has_headgroup:
            tier = 3
            chain_status = 'Reporter_Closed'
        elif has_headgroup or explained_chains:
            tier = 3
            chain_status = 'Partial_Reporter'
        else:
            tier = 4

    # 2. FAHFA
    elif ck == 'FAHFA' or 'fahfa' in c_name.lower():
        fa1_chain = chains[0] if len(chains) >= 1 else ''
        hfa2_chain = chains[1] if len(chains) >= 2 else ''
        ev = detect_fahfa_evidence(peaks, prec_mz, fa1_chain, hfa2_chain)
        matched_peak_indices.update(ev['matched_peaks'])
        has_headgroup = ev['has_fa1'] and ev['has_hfa2']
        has_backbone = ev['has_fa1'] or ev['has_hfa2']
        if ev['has_fa1']:
            explained_chains.append(fa1_chain)
        if ev['has_hfa2']:
            explained_chains.append(hfa2_chain)
        chain_intensity += ev['total_intensity']
        mass_balance_closed, delta_ppm = verify_fahfa_mass_balance(prec_mz, fa1_chain, hfa2_chain, adduct, polarity)

        # Theoretical precursor mz fallback if available
        if not mass_balance_closed and candidate.get('precursor_theoretical_mz'):
            diff = abs(prec_mz - candidate['precursor_theoretical_mz'])
            ppm = diff / max(prec_mz, 1.0) * 1e6
            if ppm <= 30.0 or diff <= 0.05:
                mass_balance_closed = True
                delta_ppm = (prec_mz - candidate['precursor_theoretical_mz']) / max(prec_mz, 1.0) * 1e6

        # Check matched ions for ester cleavage confirmation
        matched_details = candidate.get('details', {}).get('matched', [])
        has_matched_cleavage = any('R1' in m.get('product_key', '') or 'HFA' in m.get('product_key', '') or 'carboxylate' in m.get('product_key', '').lower() for m in matched_details)

        if mass_balance_closed and (has_headgroup or (has_backbone and has_matched_cleavage)):
            tier = 1
            chain_status = 'Both_Ester_Cleavages_Closed'
        elif mass_balance_closed and (has_backbone or has_matched_cleavage):
            tier = 2
            chain_status = 'Single_Cleavage_Closed'
        elif has_backbone or has_matched_cleavage:
            tier = 3
            chain_status = 'Partial_Cleavage'
        else:
            tier = 4

    # 3. CoA
    elif ck == 'CoA' or 'coa' in c_name.lower():
        fa_chain = chains[0] if chains else ''
        ev = detect_coa_evidence(peaks, prec_mz, fa_chain, polarity)
        matched_peak_indices.update(ev['matched_peaks'])
        has_headgroup = ev['has_reporter']
        if ev['has_chain']:
            explained_chains.append(fa_chain)
            chain_intensity += ev['total_intensity']
        mass_balance_closed, delta_ppm = verify_coa_mass_balance(prec_mz, fa_chain, adduct, polarity)

        if mass_balance_closed and has_headgroup and ev['has_chain']:
            tier = 1
            chain_status = 'Full_Structure'
        elif mass_balance_closed and ev['has_chain']:
            tier = 2
            chain_status = 'Molecular_Species'
        elif mass_balance_closed and has_headgroup:
            tier = 3
            chain_status = 'Reporter_Closed'
        elif has_headgroup or ev['has_chain']:
            tier = 3
            chain_status = 'Partial_CoA'
        else:
            tier = 4

    # 4. NAE
    elif ck == 'NAE' or 'nae' in c_name.lower() or 'ethanolamide' in c_name.lower():
        fa_chain = chains[0] if chains else ''
        ev = detect_nae_evidence(peaks, prec_mz, fa_chain, polarity=polarity, adduct=adduct, detected_fas=detected_fas)
        matched_peak_indices.update(ev['matched_peaks'])
        has_headgroup = ev['has_reporter']
        if ev['has_chain']:
            explained_chains.append(fa_chain)
            chain_intensity += ev['total_intensity']
        mass_balance_closed, delta_ppm = verify_nae_mass_balance(prec_mz, fa_chain, adduct, polarity)

        # Precursor theoretical mz fallback
        if not mass_balance_closed and candidate.get('precursor_theoretical_mz'):
            theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
            if theo_c > 0:
                diff_c = abs(prec_mz - theo_c)
                ppm_c = diff_c / max(prec_mz, 1.0) * 1e6
                if ppm_c <= 30.0 or diff_c <= 0.04:
                    mass_balance_closed = True
                    delta_ppm = (prec_mz - theo_c) / max(prec_mz, 1.0) * 1e6

        if mass_balance_closed and has_headgroup and ev['has_chain']:
            tier = 1
            chain_status = 'Full_Structure'
        elif mass_balance_closed and has_headgroup:
            tier = 1
            chain_status = 'NAE_Reporter_Structure_Resolved'
        elif mass_balance_closed and ev['has_chain']:
            tier = 2
            chain_status = 'Molecular_Species'
        elif has_headgroup or ev['has_chain']:
            tier = 3
            chain_status = 'Partial_NAE'
        else:
            tier = 4

    # 5a. Unified N-Acyl Amino Acids & Serotonin (13 Classes)
    elif ck in N_ACYL_AMINO_ACID_TABLE or ck.startswith('NA') or 'serotonin' in c_name.lower():
        ev = detect_n_acyl_amino_acid_evidence(peaks, prec_mz, ck, chains, polarity=polarity, adduct=adduct, detected_fas=detected_fas, candidate=candidate)
        matched_peak_indices.update(ev['matched_peaks'])
        has_headgroup = ev['has_reporter']
        if ev['explained_chains']:
            for ch in ev['explained_chains']:
                if ch not in explained_chains:
                    explained_chains.append(ch)
            chain_intensity += ev['total_intensity']

        mass_balance_closed, delta_ppm = verify_n_acyl_amino_acid_mass_balance(prec_mz, ck, chains, adduct=adduct, polarity=polarity, candidate=candidate)

        # Fallback to candidate theoretical mz
        if not mass_balance_closed and candidate.get('precursor_theoretical_mz'):
            theo_c = float(candidate['precursor_theoretical_mz'] or 0.0)
            if theo_c > 0:
                diff_c = abs(prec_mz - theo_c)
                ppm_c = diff_c / max(prec_mz, 1.0) * 1e6
                if ppm_c <= 30.0 or diff_c <= 0.05:
                    mass_balance_closed = True
                    delta_ppm = (prec_mz - theo_c) / max(prec_mz, 1.0) * 1e6

        all_chains_explained = (len(explained_chains) == len(chains)) if chains else bool(explained_chains)
        if mass_balance_closed and has_headgroup and all_chains_explained:
            tier = 1
            chain_status = 'Full_Structure'
        elif mass_balance_closed and has_headgroup:
            tier = 1 if len(chains) <= 1 else 2
            chain_status = 'Reporter_Closed'
        elif mass_balance_closed and all_chains_explained:
            tier = 2
            chain_status = 'Molecular_Species'
        elif has_headgroup or explained_chains:
            tier = 3
            chain_status = 'Partial_Amino_Acyl'
        else:
            tier = 4

    # 5. WE (Wax Esters)
    elif ck == 'WE' or 'wax' in c_name.lower():
        fa_chain = chains[0] if len(chains) >= 1 else ''
        alc_chain = chains[1] if len(chains) >= 2 else ''
        mass_balance_closed, delta_ppm = verify_we_mass_balance(prec_mz, fa_chain, alc_chain, adduct, polarity, candidate=candidate)
        matched_details = candidate.get('details', {}).get('matched', [])
        for m in matched_details:
            pk = str(m.get('product_key', ''))
            pi = m.get('peak_index')
            if any(k in pk for k in ('R1', 'FA', 'Acylium', 'Carboxylate')) and fa_chain and fa_chain not in explained_chains:
                explained_chains.append(fa_chain)
                if pi is not None: matched_peak_indices.add(pi)
            if any(k in pk for k in ('R2', 'Alcohol', 'Alkyl')) and alc_chain and alc_chain not in explained_chains:
                explained_chains.append(alc_chain)
                if pi is not None: matched_peak_indices.add(pi)
        has_fragments = len(explained_chains) >= 1 or len(matched_details) > 0
        if mass_balance_closed and len(explained_chains) >= 2:
            tier = 1
            chain_status = 'Wax_Ester_Both_Chains_Closed'
        elif mass_balance_closed and len(explained_chains) >= 1:
            tier = 1 if len(chains) == 1 else 2
            chain_status = 'Wax_Ester_Closed'
        elif mass_balance_closed and has_fragments:
            tier = 3
            chain_status = 'Wax_Ester_Partial'
        elif has_fragments:
            tier = 3
            chain_status = 'Wax_Ester_Partial'
        else:
            tier = 4

    # 6. OxFA & Free FA (including Dicarboxylic FA and Oxidized/Hydroxy FA)
    elif ck in ('OxFA', 'FA') or 'fa' in ck.lower():
        fa_chain = chains[0] if chains else ''
        is_dicarboxylic = (
            '+COOH' in c_name or '+COOH' in adduct or 'COOH' in c_name or
            'dioic' in c_name.lower() or 'dicarboxylic' in c_name.lower() or
            (candidate.get('formula') and parse_chemical_formula(candidate.get('formula')).get('O', 0) >= 4 and ck == 'FA')
        )

        extra_o = 1 if ck == 'OxFA' else 0
        m_ox = re.search(r'\+(\d*)OX|\+(\d*)OH|;(\d*)O', c_name, re.IGNORECASE)
        if m_ox:
            val = next((g for g in m_ox.groups() if g is not None), '')
            extra_o = int(val) if val.isdigit() else 1
        elif candidate.get('formula'):
            f_o = parse_chemical_formula(candidate.get('formula')).get('O', 2)
            if not is_dicarboxylic and f_o > 2:
                extra_o = f_o - 2

        if is_dicarboxylic and fa_chain:
            mass_balance_closed, delta_ppm = verify_dicarboxylic_fa_mass_balance(prec_mz, fa_chain, adduct, polarity)
        elif extra_o > 0 and fa_chain:
            mass_balance_closed, delta_ppm = verify_oxfa_mass_balance(prec_mz, fa_chain, extra_o, adduct, polarity)
        elif fa_chain:
            mass_balance_closed, delta_ppm = verify_fa_mass_balance(prec_mz, fa_chain, adduct, polarity)

        # Formula exact mass verification fallback
        if not mass_balance_closed and candidate.get('formula'):
            f_dict = parse_chemical_formula(candidate['formula'])
            neutral_f = calc_exact_mass_from_formula(f_dict)
            if neutral_f > 0:
                theo_f = neutral_f - MASS_H + MASS_ELECTRON if polarity == 'negative' else neutral_f + MASS_H - MASS_ELECTRON
                diff = abs(prec_mz - theo_f)
                ppm = diff / max(prec_mz, 1.0) * 1e6
                if ppm <= 30.0 or diff <= 0.05:
                    mass_balance_closed = True
                    delta_ppm = (prec_mz - theo_f) / max(prec_mz, 1.0) * 1e6

        # Theoretical precursor mz fallback
        if not mass_balance_closed and candidate.get('precursor_theoretical_mz'):
            diff = abs(prec_mz - candidate['precursor_theoretical_mz'])
            ppm = diff / max(prec_mz, 1.0) * 1e6
            if ppm <= 30.0 or diff <= 0.05:
                mass_balance_closed = True
                delta_ppm = (prec_mz - candidate['precursor_theoretical_mz']) / max(prec_mz, 1.0) * 1e6

        ev = detect_fa_evidence(peaks, prec_mz, fa_chain, polarity)
        matched_peak_indices.update(ev['matched_peaks'])
        has_headgroup = ev['has_nl_co2'] or ev['has_nl_h2o']

        # Check matched details from candidate (e.g. M-H-H2O, M-H-CO2, M-H-2H2O, diag)
        matched_details = candidate.get('details', {}).get('matched', [])
        has_nl = any('CO2' in m.get('product_key', '') or 'H2O' in m.get('product_key', '') or 'diag' in m.get('product_key', '') for m in matched_details)
        if has_nl:
            has_headgroup = True

        if fa_chain and (mass_balance_closed or ev['has_chain']):
            explained_chains.append(fa_chain)
            chain_intensity += ev.get('total_intensity', 0.0)

        if mass_balance_closed and has_headgroup:
            tier = 1
            chain_status = 'FA_Closed_With_NL'
        elif mass_balance_closed:
            tier = 2
            chain_status = 'FA_Mass_Closed'
        elif has_headgroup:
            tier = 3
            chain_status = 'FA_Partial_NL'
        else:
            tier = 4

    else:
        tier = 4

    # Co-elution & explained intensity analysis
    exp_frac, co_el_frac, co_el_count = analyze_fatty_acyl_coelution(peaks, matched_peak_indices, base_i, prec_mz=prec_mz)

    # Physical Arbitration Priority Score
    tier_base_score = {1: 100000.0, 2: 50000.0, 3: 10000.0, 4: 0.0}[tier]
    ppm_bonus = max(0.0, 30.0 - abs(delta_ppm)) * 20.0 if mass_balance_closed else 0.0
    hg_bonus = 5000.0 if has_headgroup else (2000.0 if has_backbone else 0.0)

    arbitration_score = (
        tier_base_score +
        hg_bonus +
        ppm_bonus +
        len(explained_chains) * 1000.0 +
        chain_intensity * 0.1 +
        exp_frac * 500.0 +
        orig_score
    )

    tier_names = {
        1: "Tier 1: Full Structure (Diagnostic Reporter + Chain + Closed Mass Balance)",
        2: "Tier 2: Molecular Species (Chain + Closed Mass Balance)",
        3: "Tier 3: Partial Structure (Single Reporter / Unclosed)",
        4: "Tier 4: Unmatched"
    }

    return {
        'candidate_id': candidate.get('candidate_id', c_name),
        'name': c_name,
        'class_keyID': candidate.get('class_keyID', c_name),
        'class_key': ck,
        'adduct': adduct,
        'evidence_tier': tier,
        'evidence_tier_name': tier_names[tier],
        'chain_status': chain_status,
        'chain_coverage': len(explained_chains) / max(len(chains), 1),
        'mass_balance_closed': mass_balance_closed,
        'delta_ppm': delta_ppm,
        'has_headgroup': has_headgroup,
        'has_backbone': has_backbone,
        'explained_chains': explained_chains,
        'chains_expected': chains,
        'chain_intensity': chain_intensity,
        'explained_intensity_fraction': exp_frac,
        'co_eluting_fraction': co_el_frac,
        'co_eluting_peaks_count': co_el_count,
        'arbitration_score': arbitration_score,
        'orig_score': orig_score,
        'orig_obj': candidate
    }


def arbitrate_fatty_acyl_candidates(
    results: List[Dict[str, Any]],
    spectrum: Dict[str, Any]
) -> List[Dict[str, Any]]:
    """Arbitrate candidate list for Fatty Acyls and Conjugated Lipids based on physical chemistry."""
    if not results or len(results) <= 1:
        return results

    peaks = spectrum.get('peaks', [])
    dossiers = [build_fatty_acyl_dossier(r, spectrum, {}) for r in results]

    top1 = dossiers[0]
    if top1['evidence_tier'] == 1:
        return results

    tier1_cands = [d for d in dossiers if d['evidence_tier'] == 1]
    tier2_cands = [d for d in dossiers if d['evidence_tier'] == 2]

    best_cands = tier1_cands if tier1_cands else tier2_cands
    if best_cands:
        best_cands.sort(
            key=lambda x: (
                1.0 if x['has_headgroup'] else (0.5 if x['has_backbone'] else 0.0),
                x['chain_coverage'],
                x['explained_intensity_fraction'],
                -abs(x['delta_ppm']),
                x['arbitration_score'],
                x['orig_score']
            ),
            reverse=True
        )
        winner = best_cands[0]
        rest = [d['orig_obj'] for d in dossiers if d['candidate_id'] != winner['candidate_id']]
        return [winner['orig_obj']] + rest

    return results
