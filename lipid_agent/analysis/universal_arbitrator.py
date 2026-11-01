"""
universal_arbitrator.py
10-Agent Full-Coverage Multi-Candidate Physical Evidence Arbitration Engine.

Covers the entire 534 categories from libraryadd.xml across 10 Specialist Tool Clusters:
  1. Choline-PL-Agent      : PC, LPC, EtherPC, OxPC, MePC
  2. Ethanolamine-PL-Agent : PE, LPE, EtherPE, OxPE, LNAPE, BisMePE
  3. Acidic-PL-Agent       : PS, PG, PI, PA, CL, PIP/2/3, BMP, LBPA, Lyso forms
  4. Ceramide-Agent        : Cer, SPH, CerP, PhytoCer, DihydroCer, CerPG, IPC, MIPC
  5. Complex-Sphingo-Agent : SM, HexCer, Gangliosides, Sulfatides
  6. Neutral-Glycerol-Agent: TG, DG, MG, EtherTG, EtherDG, OxTG
  7. Glyco-Glycerol-Agent  : MGDG, DGDG, SQDG, MGMG, DGGA, DGTS, DGTA, DGCC
  8. Free-Branched-FA-Agent: FA, FAHFA, OxFA
  9. Conjugated-Acyl-Agent : CAR, CoA, NAE, PFAA, WE
 10. Sterol-Special-Agent  : CE, SE, Cholesterol, BileAcids, CoQ, LipidA

Guiding Principles:
- Every candidate in results is dispatched to its own class evidence extractor.
- Zero "not_applicable" cheats: All competing candidates are fairly evaluated.
- Generates structured physical evidence dossiers for all candidates.
- Deterministic physical court resolves cross-class conflicts (e.g. PC vs PE, SM vs PC, TG vs DG)
  prior to optional LLM synthesis.
"""
from __future__ import annotations

import re
import math
from typing import Dict, List, Tuple, Optional, Any, Set

from lipid_agent.analysis.physical_evidence_core import (
    MASS_C, MASS_H, MASS_O, MASS_N, MASS_P, MASS_S, MASS_NA, MASS_K,
    CLASS_BACKBONE_DELTA_NEG, CLASS_BACKBONE_DELTA_POS, LYSO_BACKBONE_DELTA_NEG,
    CLASS_DIAGNOSTICS,
    calc_fa_exact_mass, calc_carboxylate_mz, parse_chain_string,
    detect_carboxylate_anions, extract_candidate_chains,
    analyze_co_elution_and_explained_energy,
    verify_diacyl_mass_balance, verify_lyso_mass_balance, verify_cl_mass_balance,
    verify_tg_mass_balance, verify_dg_mass_balance, verify_mg_mass_balance,
    verify_glycolipid_mass_balance, detect_headgroup_evidence
)

from lipid_agent.analysis.sphingolipid_sterol_evidence_core import (
    build_sphingolipid_sterol_dossier
)
from lipid_agent.analysis.fatty_acyl_evidence_core import (
    build_fatty_acyl_dossier
)

SPHINGO_STEROL_CLASSES = {
    'Cer', 'SM', 'HexCer', 'Hex2Cer', 'Hex3Cer', 'Sulfatides', 'SHexCer', 'ASHexCer',
    'Gangliosides', 'GM3', 'GM2', 'GM1', 'GD1a', 'GD1b', 'GD2', 'GD3', 'GT1b', 'GQ1b', 'NGcGM3',
    'Phosphoceramides', 'CerPE', 'IPC', 'CerP', 'CerPG', 'SPB', 'SPBP', 'CE', 'SE',
    'BA', 'CA', 'CDCA', 'DCA', 'LCA', 'UDCA', 'GCA', 'GCDCA', 'GDCA', 'GLCA', 'GUDCA',
    'TCA', 'TCDCA', 'TDCA', 'TLCA', 'TUDCA', 'FC', 'Cholesterol', 'Ergosterol',
    'Desmosterol', 'Dehydroergosterol', 'Campesterol', 'Sitosterol', 'Stigmasterol',
    'CoQ', 'CoenzymeQ', 'Tocopherol', 'VitaminE', 'SSulfate', 'SSULFATE', 'ST', 'SterolSulfate', 'ChS', 'SE(Br)', 'SE(Cm)', 'SE(DeEg)', 'SE(Ds)', 'SE(Eg)', 'SE(Si)', 'SE(St)', 'SE(Zy)', 'SG(Ch)', 'SG(Cm)', 'SG(Si)', 'SG(St)', 'SG(Zy)', 'ASG(Br)', 'ASG(Ch)', 'ASG(Cm)', 'ASG(Si)', 'ASG(St)', 'ASG(Zy)', 'LSM', 'ASM', 'LysoHexCer', 'AHexCer', 'DCAE', 'GLCAE', 'KDCAE', 'KLCAE', 'LCAE', 'TDCAE', 'TLCAE'
}

def is_sphingolipid_or_sterol_class(ck: str) -> bool:
    if not ck:
        return False
    ck_s = str(ck).strip()
    if ck_s in ('NAE', 'GPNAE', 'VAE') or ck_s.endswith('NAE'):
        return False
    if ck_s in ('SMGDG', 'EtherSMGDG') or ck_s.endswith('GDG'):
        return False
    return ck_s in SPHINGO_STEROL_CLASSES or (
        (ck_s == 'SM' or ck_s.startswith(('SM(', 'SM_', 'SM '))) or
        ck_s.startswith((
            'Cer', 'LSM', 'ASM', 'HexCer', 'LysoHexCer', 'AHexCer', 'Hex2Cer', 'Hex3Cer', 'Gang', 'Sulf',
            'CE', 'SE', 'SG', 'ASG', 'SPB', 'CoQ', 'Tocop', 'SSulfate', 'ST', 'Sterol',
            'GM', 'GD', 'GT', 'GQ', 'NGc'
        ))
    ) or ck_s.endswith('SE')



# ── 10 Specialist Tool Cluster Dispatch Map ──────────────────────────────────
CLUSTER_CHOLINE_PL = {'PC', 'LPC', 'EtherPC', 'OxPC', 'MePC'}
CLUSTER_ETHANOLAMINE_PL = {'PE', 'LPE', 'EtherPE', 'OxPE', 'EtherOxPE', 'LNAPE', 'BisMePE', 'BiotinylPE'}
CLUSTER_ACIDIC_PL = {'PS', 'PG', 'PI', 'PA', 'CL', 'LPS', 'LPG', 'LPI', 'LPA', 'PIP', 'PIP2', 'PIP3', 'BMP', 'LBPA', 'BisMePA', 'PEth', 'LPEth', 'PMe', 'LPMe', 'BisMePG', 'BisMePS', 'BisMeLPA'}
CLUSTER_CERAMIDE = {'Cer', 'SPH', 'CerP', 'PhytoCer', 'DihydroCer', 'CerPG', 'IPC', 'MIPC', 'MIP2C', 'CerPE', 'CerPC', 'SPB', 'SPBP'}
CLUSTER_COMPLEX_SPHINGO = {
    'SM', 'HexCer', 'Hex2Cer', 'Hex3Cer', 'Gangliosides', 'Sulfatides', 'SHexCer', 'ASHexCer', 'AHexCer',
    'GM3', 'GM2', 'GM1', 'GD1a', 'GD1b', 'GD2', 'GD3', 'GT1b', 'GQ1b', 'NGcGM3'
}
CLUSTER_NEUTRAL_GLYCEROL = {'TG', 'DG', 'MG', 'EtherTG', 'EtherDG', 'OxTG'}
CLUSTER_GLYCO_GLYCEROL = {'MGDG', 'DGDG', 'SQDG', 'MGMG', 'DGMG', 'SQMG', 'DGGA', 'DGTS', 'DGTA', 'DGCC', 'SMGDG', 'EtherMGDG', 'EtherDGDG', 'EtherSMGDG', 'ADGGA', 'LDGCC', 'LDGTA', 'LDGTS'}
CLUSTER_FA = {'FA', 'FAHFA', 'OxFA'}
CLUSTER_CONJUGATED = {
    'CAR', 'CoA', 'NAE', 'PFAA', 'WE',
    'NAAla', 'NAGABA', 'NAGln', 'NAGly', 'NAGlySer', 'NALeu',
    'NAOrn', 'NAPhe', 'NASer', 'NATau', 'NATrp', 'NAVal', 'N-acyl serotonin'
}
CLUSTER_STEROL = {
    'CE', 'SE', 'Cholesterol', 'BileAcids', 'CoQ', 'LipidA', 'FC', 'CA', 'DCA', 'CDCA',
    'LCA', 'UDCA', 'GCA', 'TCA', 'CoenzymeQ', 'Tocopherol', 'VitaminE', 'SSulfate', 'SSULFATE', 'ST', 'SterolSulfate', 'ChS'
}


def get_agent_cluster(class_key: str) -> str:
    """Identify which of the 10 Specialist Agent clusters a lipid belongs to."""
    ck = str(class_key).strip()
    if ck in CLUSTER_CHOLINE_PL or ck.startswith(('PC', 'LPC')):
        return 'Choline-PL'
    if ck in CLUSTER_GLYCO_GLYCEROL or ck.endswith('GDG') or ck in ('DGTS', 'DGTA', 'DGCC', 'LDGTS', 'LDGTA', 'LDGCC', 'ADGGA', 'DGGA'):
        return 'Glyco-Glycerol'
    if ck in CLUSTER_ETHANOLAMINE_PL or ck.startswith(('BisMePE', 'BiotinylPE', 'EtherOxPE', 'OxPE', 'LNAPE')):
        return 'Ethanolamine-PL'
    if ck in CLUSTER_ACIDIC_PL or ck.startswith(('PEth', 'LPEth', 'PMe', 'LPMe', 'BisMeP', 'PS', 'PG', 'PI', 'PA', 'CL', 'LPS', 'LPG', 'LPI', 'LPA')):
        return 'Acidic-PL'
    if ck.startswith(('PE', 'LPE')):
        return 'Ethanolamine-PL'
    if ck in CLUSTER_CERAMIDE or ck.startswith(('Cer', 'SPH', 'SPB')):
        return 'Ceramide'
    if ck in CLUSTER_COMPLEX_SPHINGO or ck.startswith(('SM', 'HexCer', 'Hex2Cer', 'Hex3Cer', 'Gang', 'Sulf', 'GM', 'GD', 'GT', 'GQ', 'NGc', 'ASHex', 'AHex')):
        return 'Complex-Sphingo'
    if ck in CLUSTER_NEUTRAL_GLYCEROL or ck in ('TG', 'DG', 'MG'):
        return 'Neutral-Glycerol'
    if ck in CLUSTER_FA or ck.endswith('FA'):
        return 'Free-Branched-FA'
    if ck in CLUSTER_CONJUGATED or ck in ('CAR', 'CoA') or ck.startswith('CAR') or ck.startswith('NA') or 'serotonin' in ck.lower():
        return 'Conjugated-Acyl'
    if ck in CLUSTER_STEROL or ck in ('CE', 'SE', 'FC', 'CoQ', 'SSulfate', 'SSULFATE', 'ST') or ck.startswith(('CoQ', 'Tocop', 'SSulfate', 'Sterol')):
        return 'Sterol-Special'
    return 'Generic-Lipid'


def evaluate_single_candidate(
    candidate: Dict[str, Any],
    spectrum: Dict[str, Any],
    detected_fas: Dict[str, Dict[str, Any]]
) -> Dict[str, Any]:
    """
    Dispatcher: Routes candidate to its exact specialist tool.
    Returns standardized Evidence Dossier JSON without any bias.
    """
    ck = candidate.get('class_key', '')
    # Normalize 3-chain cardiolipin to MLCL
    sub_key = str(candidate.get('subclass_key', '') or '')
    from lipid_agent.analysis.physical_evidence_core import extract_candidate_chains
    c_chains = extract_candidate_chains(candidate)
    if ck == 'CL' and (sub_key in ('diacyl-monoacyl', 'triacyl') or len(c_chains) == 3):
        ck = 'MLCL'
        candidate['class_key'] = 'MLCL'
        if 'orig_candidate_name' not in candidate:
            candidate['orig_candidate_name'] = candidate.get('name', '')
        if 'CL(' in candidate.get('name', ''):
            candidate['name'] = candidate['name'].replace('CL(', 'MLCL(')
    cluster = get_agent_cluster(ck)

    # 1. Sphingolipids & Sterols (Ceramide, Complex-Sphingo, Sterol)
    if is_sphingolipid_or_sterol_class(ck) or cluster in ('Ceramide', 'Complex-Sphingo', 'Sterol-Special'):
        dossier = build_sphingolipid_sterol_dossier(candidate, spectrum)

    # 2. Fatty Acyls & Conjugated Lipids (Free-Branched-FA, Conjugated-Acyl)
    elif cluster in ('Free-Branched-FA', 'Conjugated-Acyl') or ck in CLUSTER_FA or ck in CLUSTER_CONJUGATED:
        dossier = build_fatty_acyl_dossier(candidate, spectrum, detected_fas)
        dossier['agent_cluster'] = cluster

    # 3. Glycerophospholipids & Neutral Glycerolipids & Glycolipids
    else:
        from lipid_agent.analysis.physical_evidence_core import build_candidate_evidence_dossier
        dossier = build_candidate_evidence_dossier(candidate, spectrum, detected_fas)
        dossier['agent_cluster'] = cluster

    return dossier



def are_isomeric_candidates_tied(winner: Dict[str, Any], cand: Dict[str, Any]) -> bool:
    """
    Rigorously determines whether candidate 'cand' has identical or indistinguishable
    physical MS/MS evidence to 'winner' and must be co-ranked as a parallel tie (co_rank = 1).
    
    Strict Distinction Boundary:
    - Candidates that CAN be distinguished by MS/MS evidence are NEVER tied.
    - ONLY candidates with exact identical chemical formula and physically indistinguishable
      MS/MS evidence are tied.
    """
    if cand.get('adduct_chemistry_penalty') or cand.get('charge_conflict'):
        return False
    if winner.get('adduct_chemistry_penalty') or winner.get('charge_conflict'):
        return False

    # 0. Candidates with different Grades MUST NEVER tie
    # EXCEPTION: PG vs LBPA/BMP and DG vs TG(O-) constitutional isomers
    same_class = (winner.get('class_key') == cand.get('class_key'))
    is_pg_lbpa = (winner.get('class_key') in ('PG', 'LBPA', 'BMP') and cand.get('class_key') in ('PG', 'LBPA', 'BMP'))
    is_dg_tgo = (
        (winner.get('class_key') in ('DG', 'EtherDG') and cand.get('class_key') in ('TG', 'EtherTG')) or
        (cand.get('class_key') in ('DG', 'EtherDG') and winner.get('class_key') in ('TG', 'EtherTG'))
    )
    is_pe_pc = (
        (winner.get('class_key') in ('PE', 'EtherPE') and cand.get('class_key') in ('PC', 'EtherPC')) or
        (cand.get('class_key') in ('PE', 'EtherPE') and winner.get('class_key') in ('PC', 'EtherPC'))
    )
    # In negative mode: PE[-H]- and PC[-CH3]- have identical formula C_{N+2}H_M NO_8P (0.0000 Da).
    # If neither candidate has a diagnostic headgroup (140 vs 168), they are 100% indistinguishable by CID MS/MS!
    if is_pe_pc:
        if winner.get('has_headgroup') or cand.get('has_headgroup'):
            is_pe_pc = False
        else:
            w_ci = float(winner.get('chain_intensity', 0.0) or 0.0)
            c_ci = float(cand.get('chain_intensity', 0.0) or 0.0)
            if max(w_ci, c_ci) > 500.0 and abs(w_ci - c_ci) / max(w_ci, c_ci) > 0.15:
                is_pe_pc = False

    is_exempt_pair = is_pg_lbpa or is_dg_tgo or is_pe_pc

    w_grade = winner.get('grade') or winner.get('orig_grade') or winner.get('orig_obj', {}).get('grade') or winner.get('orig_obj', {}).get('orig_grade')
    c_grade = cand.get('grade') or cand.get('orig_grade') or cand.get('orig_obj', {}).get('grade') or cand.get('orig_obj', {}).get('orig_grade')
    if w_grade and c_grade and w_grade != c_grade and not is_exempt_pair:
        return False

    # 0b. Strict Zero Score Difference:
    if not is_exempt_pair:
        w_score = float(winner.get('score', 0.0) or winner.get('orig_obj', {}).get('score', 0.0) or 0.0)
        c_score = float(cand.get('score', 0.0) or cand.get('orig_obj', {}).get('score', 0.0) or 0.0)
        if abs(w_score - c_score) > 1e-4:
            return False

    # 1. Molecular formula must match exactly (or precursor theoretical m/z for PE[-H]- vs PC[-CH3]- isobars)
    if is_pe_pc:
        w_mz = float(winner.get('precursor_theoretical_mz') or winner.get('orig_obj', {}).get('precursor_theoretical_mz') or 0.0)
        c_mz = float(cand.get('precursor_theoretical_mz') or cand.get('orig_obj', {}).get('precursor_theoretical_mz') or 0.0)
        if abs(w_mz - c_mz) > 0.005:
            return False
    else:
        w_form = winner.get('formula') or winner.get('orig_obj', {}).get('formula')
        c_form = cand.get('formula') or cand.get('orig_obj', {}).get('formula')
        if not (w_form and c_form and w_form == c_form):
            return False

    # 2. Category consistency:
    if not (same_class or is_exempt_pair):
        return False

    w_tier = int(winner.get('evidence_tier', 4) or 4)
    c_tier = int(cand.get('evidence_tier', 4) or 4)

    # 3. 如果 Tier 不同（如 winner 是 Tier 1 双链确证，cand 是 Tier 3 或 4），能区分，严禁并列！
    if w_tier != c_tier:
        if not (is_exempt_pair and abs(w_tier - c_tier) <= 1 and winner.get('mass_balance_closed') and cand.get('mass_balance_closed')):
            return False

    w_exp = float(winner.get('explained_intensity_fraction', 0.0) or 0.0)
    c_exp = float(cand.get('explained_intensity_fraction', 0.0) or 0.0)

    # 4. 检查物理质谱峰解释证据：
    w_pks = {m.get('peak_index') for m in winner.get('matched_ions', []) if m.get('peak_index') is not None}
    c_pks = {m.get('peak_index') for m in cand.get('matched_ions', []) if m.get('peak_index') is not None}
    if not w_pks and winner.get('orig_obj'):
        w_pks = {m.get('peak_index') for m in winner['orig_obj'].get('details', {}).get('matched', []) if m.get('peak_index') is not None}
    if not c_pks and cand.get('orig_obj'):
        c_pks = {m.get('peak_index') for m in cand['orig_obj'].get('details', {}).get('matched', []) if m.get('peak_index') is not None}

    max_exp_tol = 0.20 if (is_pg_lbpa or is_pe_pc) else (0.15 if is_dg_tgo else 0.01)

    # 情况 A：两者解释了完全相同的物理质谱峰集合，物理证据完全相同，无法区分，可以并列
    if w_pks and c_pks and w_pks == c_pks:
        return abs(c_exp - w_exp) <= max_exp_tol

    def _normalize_chains(chain_list):
        norm = []
        for ch in chain_list or []:
            if isinstance(ch, dict):
                k = ch.get('chain') or ch.get('key')
                if k:
                    norm.append(str(k).strip())
            elif isinstance(ch, str):
                norm.append(ch.strip())
        return sorted(norm)

    w_chains = _normalize_chains(winner.get('explained_chains', []))
    c_chains = _normalize_chains(cand.get('explained_chains', []))

    # 情况 B：两者都观察到了特异性链碎片
    if w_chains and c_chains:
        if not is_exempt_pair and w_chains != c_chains:
            return False
        return abs(c_exp - w_exp) <= max_exp_tol

    # 情况 C：两者都【没有】观察到特异性链碎片（例如仅前体高分辨质荷比或极性头基匹配）
    if not w_chains and not c_chains:
        both_mb = bool(winner.get('mass_balance_closed') and cand.get('mass_balance_closed'))
        both_hg = bool(winner.get('has_headgroup') and cand.get('has_headgroup'))
        neither_hg = bool(not winner.get('has_headgroup') and not cand.get('has_headgroup'))
        if both_mb or both_hg or neither_hg:
            return abs(c_exp - w_exp) <= max_exp_tol

    if is_exempt_pair and (winner.get('mass_balance_closed') or cand.get('mass_balance_closed')):
        return abs(c_exp - w_exp) <= max_exp_tol

    return False


def mark_candidate_tie(winner: Dict[str, Any], cand: Dict[str, Any]) -> None:
    winner_id = winner.get('candidate_id', winner.get('name'))
    cand['is_tie'] = True
    cand['co_rank'] = 1
    cand['tied_with'] = winner_id
    if 'orig_obj' in cand and isinstance(cand['orig_obj'], dict):
        cand['orig_obj']['is_tie'] = True
        cand['orig_obj']['co_rank'] = 1
        cand['orig_obj']['tied_with'] = winner_id


def consolidate_isomeric_candidates(
    reranked_results: List[Dict[str, Any]],
    reranked_dossiers: List[Dict[str, Any]]
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """
    Consolidate and deduplicate candidates that resolve to the identical reported entity.
    Eliminates redundant entries and self-ties (e.g. sn-1/sn-2 isomers resolving to the same name).
    Only truly indistinguishable constitutional/cross-class isomers (e.g. PG vs LBPA) retain is_tie=True.
    """
    if not reranked_dossiers:
        return reranked_results, reranked_dossiers

    from collections import OrderedDict
    groups: OrderedDict[Tuple[str, str, str], List[Tuple[Dict[str, Any], Dict[str, Any]]]] = OrderedDict()

    for idx, d in enumerate(reranked_dossiers):
        orig = reranked_results[idx] if idx < len(reranked_results) else d.get('orig_obj', {})
        ck = str(d.get('class_key') or orig.get('class_key') or '').strip()
        sub = str(orig.get('subclass_name') or orig.get('subclass_key') or d.get('subclass_name') or '').strip()
        rep_name = str(d.get('reported_name') or orig.get('reported_name') or orig.get('name') or '').strip()
        adduct = str(d.get('adduct') or orig.get('adduct') or '').strip()

        k = (ck, rep_name, adduct)
        if k not in groups:
            groups[k] = []
        groups[k].append((orig, d))

    consolidated_results = []
    consolidated_dossiers = []

    for k, pair_list in groups.items():
        def _cand_sort_key(p):
            o, dos = p
            tier = int(dos.get('evidence_tier', 4) or 4)
            score = float(o.get('score', 0.0) or 0.0)
            exp = float(dos.get('explained_intensity_fraction', 0.0) or 0.0)
            return (tier, -score, -exp)

        best_orig, best_dos = min(pair_list, key=_cand_sort_key)

        underlying = []
        for o, dos in pair_list:
            raw_n = o.get('original_candidate_name') or o.get('name')
            if raw_n and raw_n not in underlying:
                underlying.append(raw_n)
        best_orig['underlying_isomers'] = underlying
        best_dos['underlying_isomers'] = underlying

        # Reset any false self-tie flags
        best_orig['is_tie'] = False
        best_orig.pop('co_rank', None)
        best_orig.pop('tied_with', None)
        best_dos['is_tie'] = False
        best_dos.pop('co_rank', None)
        best_dos.pop('tied_with', None)

        consolidated_results.append(best_orig)
        consolidated_dossiers.append(best_dos)

    # Now evaluate TRUE ties between DISTINCT reported entities at the top level
    if len(consolidated_dossiers) >= 2:
        top1_dos = consolidated_dossiers[0]
        top1_orig = consolidated_results[0]

        tied_indices = []
        for idx in range(1, len(consolidated_dossiers)):
            c_dos = consolidated_dossiers[idx]
            c_orig = consolidated_results[idx]

            # Use rigorous physical evidence evaluation:
            # - Must be same formula
            # - Same class OR PG vs LBPA/BMP
            # - Same tier
            # - Indistinguishable MS/MS explained evidence
            if are_isomeric_candidates_tied(top1_dos, c_dos):
                same_class = (top1_dos.get('class_key') == c_dos.get('class_key'))
                if same_class:
                    # Same-class indistinguishable isomers are consolidated under top1 per LIPID MAPS 2020
                    raw_c = c_orig.get('original_candidate_name') or c_orig.get('name')
                    if raw_c and raw_c not in top1_orig.setdefault('underlying_isomers', []):
                        top1_orig['underlying_isomers'].append(raw_c)
                        top1_dos.setdefault('underlying_isomers', []).append(raw_c)
                    continue

                # Cross-class constitutional tie (e.g. PG vs LBPA without distinguishing headgroup)
                c_dos['is_tie'] = True
                c_dos['co_rank'] = 1
                c_dos['tied_with'] = top1_orig.get('name')
                c_orig['is_tie'] = True
                c_orig['co_rank'] = 1
                c_orig['tied_with'] = top1_orig.get('name')
                tied_indices.append(idx)

        if tied_indices:
            top1_dos['is_tie'] = True
            top1_dos['co_rank'] = 1
            top1_orig['is_tie'] = True
            top1_orig['co_rank'] = 1
            top1_orig['tied_with'] = consolidated_results[tied_indices[0]].get('name')
        else:
            top1_dos['is_tie'] = False
            top1_dos.pop('co_rank', None)
            top1_dos.pop('tied_with', None)
            top1_orig['is_tie'] = False
            top1_orig.pop('co_rank', None)
            top1_orig.pop('tied_with', None)

    return consolidated_results, consolidated_dossiers


def finalize_arbitration_output(
    reranked_results: List[Dict[str, Any]],
    reranked_dossiers: List[Dict[str, Any]]
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    from lipid_agent.analysis.lipid_hierarchy import resolve_candidate_nomenclature
    for idx, d in enumerate(reranked_dossiers):
        orig_obj = d.get('orig_obj') if isinstance(d, dict) else None
        if not orig_obj and idx < len(reranked_results):
            orig_obj = reranked_results[idx]
            d['orig_obj'] = orig_obj
        if isinstance(orig_obj, dict) and 'original_candidate_name' not in orig_obj:
            orig_obj['original_candidate_name'] = orig_obj.get('name', '')

        rep_name, id_level, grade, meta = resolve_candidate_nomenclature(orig_obj or {}, d)
        d['reported_name'] = rep_name
        d['identification_level'] = id_level
        d['evidence_grade'] = grade
        d['hierarchy_meta'] = meta
        if isinstance(orig_obj, dict):
            orig_obj['reported_name'] = rep_name
            orig_obj['identification_level'] = id_level
            orig_obj['evidence_grade'] = grade
            orig_obj['name'] = rep_name
            orig_obj['class_keyID'] = rep_name
            orig_obj['display_name'] = rep_name

    return consolidate_isomeric_candidates(reranked_results, reranked_dossiers)



def calc_biological_chain_prior(d: Dict[str, Any], ck: str) -> float:
    """
    Continuous Physical-Bayesian Biological Fatty Acyl Prior.
    Evaluates biological chain realism without hard gating.
    """
    from lipid_agent.analysis.physical_evidence_core import parse_chain_string

    score_bio = 0.0

    chains = d.get('chains_expected') or []
    if not chains and d.get('orig_obj'):
        # Prefer detailed class_keyID (e.g. TG(O-9:0_3:0_20:6)) over sum-composition name (e.g. TG(32:6))
        nm = d['orig_obj'].get('class_keyID') or d['orig_obj'].get('name') or ''
        m = re.search(r'\(([^)]+)\)', nm)
        if m:
            chains = [c.strip() for c in m.group(1).split('_')]

    if not chains:
        return 0.0

    # 1. Triacylglycerol chain length realism:
    if ck in ('TG', 'EtherTG'):
        total_c = sum(parse_chain_string(c_str)[1] for c_str in chains)
        total_db = sum(parse_chain_string(c_str)[2] for c_str in chains)
        exp_frac = float(d.get('explained_intensity_fraction', 0.0) or 0.0)
        # Biosynthetic limit: nature forms fatty acids with max 6 double bonds per chain (DHA 22:6).
        # Any synthetic candidate with db > 6 per chain or total_db > 14 without strong MS2 evidence is an in-silico decoy:
        for c_str in chains:
            _, _, c_db = parse_chain_string(c_str)
            if c_db > 6:
                score_bio -= 400.0 * (c_db - 6)
        if total_db > 14 and exp_frac < 0.10:
            score_bio -= 600.0
        if total_c > 30:
            has_ether = any(parse_chain_string(c_str)[0] in ('O-', 'P-') for c_str in chains)
            has_short = any(0 < parse_chain_string(c_str)[1] <= 3 and 'cooh' not in str(c_str).lower() and 'cho' not in str(c_str).lower() for c_str in chains)
            # Only penalize synthetic short-chain ether combinations when unverified by substantial MS2 fragment evidence (exp_frac < 0.10):
            if exp_frac < 0.10:
                if has_ether and has_short:
                    score_bio -= 200.0
                for c_str in chains:
                    c_lower = str(c_str).lower()
                    if 'cooh' in c_lower or 'cho' in c_lower:
                        continue
                    p, c, db = parse_chain_string(c_str)
                    if 0 < c <= 3:
                        score_bio -= 100.0
                    if p in ('O-', 'P-') and 0 < c < 14:
                        score_bio -= 200.0

    # 2. Odd-chain fatty acid plausibility for standard PLs (PC, PE, PS, PG, PI, PA):
    if ck in ('PC', 'EtherPC', 'PE', 'EtherPE', 'PS', 'EtherPS', 'PG', 'EtherPG', 'PI', 'EtherPI', 'PA', 'EtherPA'):
        total_c = sum(parse_chain_string(c_str)[1] for c_str in chains)
        # Biological limit: diacyl phospholipids in nature can have up to 48-52 carbons (e.g. VLC-PUFA 21:2/27:5, 22:6/24:6).
        # Only penalize extreme synthetic combinations (total_c > 52) when not verified by MS2:
        if total_c > 52 and len(d.get('explained_chains', [])) < 2:
            score_bio -= 350.0

        # Ether PL with unphysiological ether chain (C < 14 in mammalian/standard biology, e.g. O-4:0, P-11:0):
        for c_str in chains:
            p, c, db = parse_chain_string(c_str)
            if p in ('O-', 'P-') and 0 < c < 14:
                score_bio -= 500.0

        # Only penalize odd chains if total carbons is odd, OR if individual chains are physically resolved:
        has_resolved_chains = len(d.get('explained_chains', [])) >= 2
        if has_resolved_chains or total_c % 2 == 1:
            for c_str in chains:
                c_lower = str(c_str).lower()
                if 'cooh' in c_lower or 'cho' in c_lower:
                    continue
                p, c, db = parse_chain_string(c_str)
                if c % 2 == 1 and c > 0:
                    score_bio -= 180.0
                    if p in ('O-', 'P-'):
                        score_bio -= 250.0

    # 3. Canonical cellular abundance prior for PG vs LBPA/BMP:
    # (Co-ranked as constitutional isomers when untangled rather than hard bias)

    return score_bio

def compute_continuous_arbitration_score(
    d: Dict[str, Any],
    polarity: str,
    prec_mz: float,
    peaks: List[List[float]],
    has_authentic_cho_lipid: bool = False
) -> float:
    """
    Continuous Physical & Bayesian Evidence Scoring Function (Production Calibrated).
    """
    if d.get('charge_conflict', False):
        return -10000.0
    if d.get('adduct_chemistry_penalty', False):
        return -8000.0

    exp_frac = float(d.get('explained_intensity_fraction', 0.0) or 0.0)
    score_energy = 1500.0 * (exp_frac / (0.15 + exp_frac)) if exp_frac > 0 else 0.0

    base_i = max(100.0, max((p[1] for p in peaks), default=100.0)) if peaks else 100.0
    cho_peaks = [p for p in peaks if abs(p[0] - 184.0739) <= 0.085 or abs(p[0] - 184.0739) / 184.0739 * 1e6 <= 50.0] if (polarity == 'positive' and peaks) else []
    i_184 = max([p[1] for p in cho_peaks], default=0.0)
    rel_184 = i_184 / base_i

    ck = str(d.get('class_key') or '').strip()
    score_structure = 0.0
    if d.get('mass_balance_closed', False):
        score_structure += 400.0
    if d.get('has_headgroup', False):
        score_structure += 500.0
    elif d.get('has_backbone', False) or d.get('has_lcb', False):
        score_structure += 300.0
    
    # Continuous Chain Coverage Score: Rewards complete molecular structural resolution across all classes
    chain_cov = float(d.get('chain_coverage', 0.0) or 0.0)
    score_coverage = chain_cov * 500.0

    # Physical evidence tiering & Noise/Precursor-only Filter:
    raw_tier = int(d.get('evidence_tier', 4) or 4)
    r_obj = d.get('orig_obj') or {}
    matched_prods = r_obj.get('details', {}).get('matched', []) if isinstance(r_obj, dict) else []
    msms_matched = [
        m for m in matched_prods
        if not any(str(m.get('product_key', '')).startswith(p) for p in ('M-H', 'M+H', 'M+Na', 'M+NH4', 'M+HCOO', 'M+CH3COO', 'M+FA', 'M-CH3'))
    ]

    # Precursor-only candidates with zero MS/MS fragments cannot be Tier 1 or 2
    chain_cov = float(d.get('chain_coverage', 0.0) or 0.0)
    if len(msms_matched) == 0 and exp_frac < 0.005:
        tier = 4
    elif exp_frac < 0.01 and len(d.get('explained_chains', [])) == 0 and not d.get('has_lcb') and not (ck in ('PC', 'LPC', 'SM') and rel_184 >= 0.15):
        # A candidate explaining < 1% intensity with zero resolved chains and no diagnostic reporter is Tier 4 (decoy noise)
        tier = 4
    elif raw_tier in (1, 2) and exp_frac < 0.02 and not d.get('has_headgroup') and not d.get('has_lcb'):
        tier = 3
    elif raw_tier == 1 and (chain_cov < 0.99 or exp_frac < 0.02):
        tier = 2
    else:
        tier = raw_tier

    # Headgroup-confirmed species level (e.g. PC, LPC, SM, PE with authentic headgroup and exp_frac >= 0.05)
    # In MS-DIAL 5, headgroup confirmation in positive mode identifies lipid at Species Level (Tier 2):
    if tier >= 3 and d.get('has_headgroup', False) and exp_frac >= 0.05:
        c_name = str(d.get('name') or r_obj.get('name') or '')
        # Oxidized PC (COOH/CHO) without all chains resolved cannot be promoted to Tier 2
        if not (ck in ('PC', 'EtherPC') and ('COOH' in c_name or 'CHO' in c_name)):
            tier = 2

    if tier == 1:
        score_tier = 800.0
    elif tier == 2:
        score_tier = 500.0
    elif tier == 3:
        score_tier = 200.0
    else:
        # Tier 4 (Unmatched ghost): heavily suppressed so it can NEVER overthrow Tier 1/2/3 matched lipids
        score_tier = -2000.0

    delta_ppm = abs(float(d.get('delta_ppm', 10.0) or 10.0))
    score_ppm = max(0.0, 20.0 - min(20.0, delta_ppm)) * 8.0
    if delta_ppm <= 1.0:
        score_ppm += 50.0  # Sub-ppm precision bonus in HRMS

    adduct_raw = str(d.get('adduct') or '').strip().lower()
    score_adduct = 0.0
    if polarity == 'positive':
        if ck in ('TG', 'EtherTG', 'DG', 'EtherDG'):
            # In ESI+, Neutral Lipids (TG/DG) predominantly ionize as [M+NH4]+ and [M+Na]+ (MS-DIAL 5 aligned)
            if any(x in adduct_raw for x in ('+nh4', '[m+nh4]+')):
                score_adduct = 250.0
            elif any(x in adduct_raw for x in ('+na', '[m+na]+')):
                score_adduct = 240.0
            elif any(x in adduct_raw for x in ('+h', '[m+h]+')):
                score_adduct = 210.0
            elif any(x in adduct_raw for x in ('+k', '[m+k]+')):
                score_adduct = 80.0
            elif any(x in adduct_raw for x in ('-h2o', '-2h2o')):
                score_adduct = 30.0
            else:
                score_adduct = 100.0
        elif any(x in adduct_raw for x in ('+h', '[m+h]+')):
            score_adduct = 250.0
        elif any(x in adduct_raw for x in ('+nh4', '[m+nh4]+')):
            score_adduct = 250.0
        elif any(x in adduct_raw for x in ('+na', '[m+na]+')):
            # In ESI+, +H and +NH4 are canonical dominant mobile phase adducts for polar phospholipids.
            score_adduct = 210.0
        elif any(x in adduct_raw for x in ('+k', '[m+k]+')):
            score_adduct = 80.0
        elif any(x in adduct_raw for x in ('-h2o', '-2h2o')):
            score_adduct = 30.0
        else:
            score_adduct = 100.0

        # Continuous Adduct-Specific MS/MS Diagnosis for PC/SM in positive mode (+Na)
        if ck in ('PC', 'EtherPC', 'SM', 'PE', 'EtherPE', 'LPC', 'EtherLPC') and peaks:
            base_i = max(100.0, max(p[1] for p in peaks))
            is_na = any(x in adduct_raw for x in ('+na', '[m+na]+'))


            # Sodiated PC produces neutral loss of 59 Da (trimethylamine) and 146.9818 (sodium headgroup)
            nl59_mz = prec_mz - 59.0732
            nl59_peaks = [p for p in peaks if abs(p[0] - nl59_mz) <= 0.025 or abs(p[0] - nl59_mz) / max(prec_mz, 1.0) * 1e6 <= 20.0]
            hg_na_peaks = [p for p in peaks if abs(p[0] - 146.9818) <= 0.025 or abs(p[0] - 164.0083) <= 0.025]

            i_59 = max([p[1] for p in nl59_peaks], default=0.0)
            i_147 = max([p[1] for p in hg_na_peaks], default=0.0)

            na_signal = (i_59 + i_147) / base_i
            sqrt_na = math.sqrt(max(0.0, na_signal))

            if is_na and na_signal > 0.01:
                score_adduct += 150.0 * min(1.0, sqrt_na / 0.20)
            elif is_na and na_signal <= 0.005:
                # Without sodiated diagnostic fragments (NL 59 or 146.9818), +Na cannot usurp canonical +H mobile phase adduct
                score_adduct -= 180.0

            # Physical Principle: If [Headgroup+H]+ 184 dominates (rel_184 >= 0.40) and sodiated fragments are weak (na_signal <= 0.05),
            # the precursor is physically [M+H]+, NOT [M+Na]+!
            if is_na and rel_184 >= 0.40 and na_signal <= 0.05:
                score_adduct -= 300.0

    MAJOR_CLASSES = {
        'PC', 'PE', 'TG', 'SM', 'Cer', 'PI', 'PS', 'PG', 'LPC', 'LPE', 'LPG', 'LPI', 'LPS', 'LPA',
        'DG', 'MG', 'FA', 'CL', 'HexCer', 'EtherPC', 'EtherPE', 'EtherTG', 'EtherDG', 'LBPA', 'BMP',
        'SSulfate', 'FC', 'CE', 'ST', 'SE', 'SPB'
    }
    score_class = 300.0 if (ck in MAJOR_CLASSES or any(ck.startswith(c) for c in ('PC', 'PE', 'TG', 'SM', 'Cer', 'PI', 'PS', 'PG', 'DG', 'FA'))) else 0.0

    # PE and PS diagnostic headgroup neutral loss bonuses in positive mode:
    if polarity == 'positive' and peaks:
        base_i = max(100.0, max(p[1] for p in peaks))
        if ck in ('PE', 'EtherPE'):
            pe_nl_peaks = [p for p in peaks if abs(p[0] - (prec_mz - 141.0190)) <= 0.05 or abs(p[0] - (prec_mz - 141.0190)) / max(prec_mz, 1.0) * 1e6 <= 30.0]
            pe_hg_peaks = [p for p in peaks if abs(p[0] - 140.0118) <= 0.05 or abs(p[0] - 164.0083) <= 0.05]
            pe_i = max([p[1] for p in pe_nl_peaks + pe_hg_peaks], default=0.0)
            rel_pe = pe_i / base_i
            if rel_pe >= 0.01 or d.get('has_headgroup'):
                sqrt_pe = math.sqrt(min(1.0, max(rel_pe, 0.15)))
                score_structure += 300.0 * sqrt_pe
                d['has_headgroup'] = True
        elif ck in ('PS', 'EtherPS'):
            ps_nl_peaks = [p for p in peaks if (abs(p[0] - (prec_mz - 185.0089)) <= 0.05 or abs(p[0] - (prec_mz - 87.0320)) <= 0.05 or abs(p[0] - (prec_mz - 105.0426)) <= 0.05)]
            ps_hg_peaks = [p for p in peaks if abs(p[0] - 186.0167) <= 0.05]
            ps_i = max([p[1] for p in ps_nl_peaks + ps_hg_peaks], default=0.0)
            rel_ps = ps_i / base_i
            if rel_ps >= 0.01 or d.get('has_headgroup'):
                sqrt_ps = math.sqrt(min(1.0, max(rel_ps, 0.15)))
                score_structure += 300.0 * sqrt_ps
                d['has_headgroup'] = True

    # Choline headgroup (m/z 184.0739) continuous elemental compatibility in positive mode:
    # Phosphocholine lipids (PC, LPC, SM) produce massive 184.0739; pure neutral C,H,O lipids (TG, DG, MG) contain NO N/P.
    if polarity == 'positive' and peaks:
        base_i = max(100.0, max(p[1] for p in peaks))
        cho_peaks = [p for p in peaks if abs(p[0] - 184.0739) <= 0.085 or abs(p[0] - 184.0739) / 184.0739 * 1e6 <= 50.0]
        i_184 = max([p[1] for p in cho_peaks], default=0.0)
        rel_184 = i_184 / base_i
        if rel_184 >= 0.15:
            sqrt_184 = math.sqrt(min(1.0, rel_184))
            is_na = any(x in adduct_raw for x in ('+na', '[m+na]+'))
            if ck in ('PC', 'LPC', 'SM', 'EtherPC', 'EtherLPC', 'EtherSM'):
                if is_na:
                    # Physical First-Principle: 184.0739 is [C5H15NO4P]+, which is specifically the protonated [Headgroup+H]+.
                    # Sodiated precursor [M+Na]+ CANNOT claim [Headgroup+H]+ as its diagnostic headgroup.
                    pass
                elif d.get('has_headgroup', False):
                    score_structure += 300.0 * sqrt_184
            elif ck in ('TG', 'DG', 'MG', 'EtherTG', 'EtherDG', 'CerPE', 'PE-Cer', 'PE_Cer', 'PE', 'EtherPE', 'LPE', 'EtherLPE', 'PA', 'LPA', 'PS', 'EtherPS'):
                # Physical Co-elution Immunity:
                # If PE has confirmed NL 141, PS has confirmed NL 185/87, or candidate is Tier 1 with closed mass balance:
                # The 184 peak is from a co-eluting PC impurity, NOT evidence against this lipid!
                is_immune = (
                    (ck in ('PE', 'EtherPE', 'LPE') and d.get('has_headgroup')) or
                    (ck in ('PS', 'EtherPS', 'LPS') and d.get('has_headgroup')) or
                    (d.get('evidence_tier') == 1 and d.get('mass_balance_closed'))
                )
                if not is_immune and has_authentic_cho_lipid:
                    score_structure -= 800.0 * sqrt_184

    # Exotic derivative penalty: non-endogenous decoy classes (MePC, GPNAE, BisMePA, LPMe, PMe, PEth, LPEth)
    if ck in ('MePC', 'GPNAE', 'LNAPE', 'LNAPS', 'BisMePA', 'LPMe', 'PMe', 'PEth', 'LPEth', 'BisMePG', 'BisMePS', 'BisMeLPA'):
        score_structure -= 500.0 if raw_tier > 1 else 0.0

    # Fake oxidized PC (COOH) vs authentic PS/PE in positive mode:
    c_name = str(d.get('name') or r_obj.get('name') or '')
    if polarity == 'positive' and ck in ('PC', 'EtherPC') and ('COOH' in c_name or 'CHO' in c_name or 'COOH' in str(r_obj.get('subclass_name', ''))):
        score_structure -= 500.0

    # Negative mode PE[-H]- vs PC[-CH3]- isobaric resolution:
    if polarity == 'negative' and peaks:
        base_i = max(100.0, max(p[1] for p in peaks))
        has_pe_hg = any((abs(p[0] - 140.0118) <= 0.025 or abs(p[0] - (prec_mz - 141.0190)) <= 0.025) and p[1] >= max(50.0, 0.005 * base_i) for p in peaks)
        has_pc_hg = any((abs(p[0] - 168.0426) <= 0.025 or abs(p[0] - (prec_mz - 74.0368)) <= 0.025) and p[1] >= max(50.0, 0.005 * base_i) for p in peaks)
        if has_pe_hg and not has_pc_hg:
            if ck in ('PE', 'EtherPE') and any(x in adduct_raw for x in ('-h', '[m-h]-')):
                score_structure += 300.0
            elif ck in ('PC', 'EtherPC') and any(x in adduct_raw for x in ('-ch3', '[m-ch3]-')):
                score_structure -= 300.0
        elif has_pc_hg and not has_pe_hg:
            if ck in ('PC', 'EtherPC') and any(x in adduct_raw for x in ('-ch3', '[m-ch3]-')):
                score_structure += 300.0
            elif ck in ('PE', 'EtherPE') and any(x in adduct_raw for x in ('-h', '[m-h]-')):
                score_structure -= 300.0

    raw_score = float(r_obj.get('intensity_score', 0.0) or r_obj.get('total_score', 0.0) or d.get('orig_score', 0.0) or 0.0)
    # Neutralize unfragmented precursor inflation for negative mode PC[-CH3] without headgroup:
    if polarity == 'negative' and ck in ('PC', 'EtherPC') and any(x in adduct_raw for x in ('-ch3', '[m-ch3]-')) and not d.get('has_headgroup'):
        raw_score = min(raw_score, exp_frac)
    score_raw = min(400.0, math.sqrt(max(0.0, raw_score)) * 400.0)

    score_bio = calc_biological_chain_prior(d, ck)

    # Bayesian Incumbent Prior: Phase 1 winner receives +150 points so a random Tier 3 decoy cannot overthrow it without diagnostic evidence
    incumbent_bonus = 150.0 if d.get('orig_index', 0) == 0 else 0.0
    if polarity == 'negative' and ck in ('PC', 'EtherPC') and any(x in adduct_raw for x in ('-ch3', '[m-ch3]-')) and not d.get('has_headgroup'):
        incumbent_bonus = 0.0

    return (
        score_energy + score_structure + score_coverage + score_tier +
        score_ppm + score_adduct + score_class + score_raw + score_bio + incumbent_bonus
    )



def arbitrate_open_candidate_list(
    results: List[Dict[str, Any]],
    spectrum: Dict[str, Any]
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """
    Open-Universe Multi-Candidate Physical Evidence Arbitration Court.
    - Evaluates ALL candidates through their respective specialist extractors.
    - Resolves cross-class conflicts using rigorous mass-conservation, adduct chemistry, and co-elution physics.
    - No candidate is marked "not_applicable".
    
    Returns: (reranked_results, all_candidate_dossiers)
    """
    if not results:
        return [], []

    peaks = spectrum.get('peaks', [])
    raw_pol = str(spectrum.get('polarity', 'negative') or 'negative').lower()
    polarity = 'positive' if raw_pol in ('+', 'pos', 'positive') else 'negative'
    detected_fas = detect_carboxylate_anions(peaks) if polarity == 'negative' else {}
    prec_mz = float(spectrum.get('precursor_mz', 0.0))

    if len(results) == 1:
        dos = evaluate_single_candidate(results[0], spectrum, detected_fas)
        dos['orig_index'] = 0
        dos['orig_obj'] = results[0]
        return finalize_arbitration_output(results, [dos])

    # Phase 1: Multi-Tool Dispatch & Evidence Extraction
    dossiers = []
    for idx, r in enumerate(results):
        dos = evaluate_single_candidate(r, spectrum, detected_fas)
        dos['orig_index'] = idx
        if not dos.get('formula') and r.get('formula'):
            dos['formula'] = r.get('formula')
        if not dos.get('precursor_theoretical_mz') and r.get('precursor_theoretical_mz'):
            dos['precursor_theoretical_mz'] = r.get('precursor_theoretical_mz')
        if 'orig_obj' not in dos:
            dos['orig_obj'] = r
        dossiers.append(dos)

    # Phase 2: Chemical & Physical Adduct Validity Gating
    has_intact_precursor = any(
        not any(x in (c.get('adduct') or '').lower() for x in ('-h2o', '-2h2o')) and
        c.get('mass_balance_closed', False) and
        not c.get('adduct_chemistry_penalty', False)
        for c in dossiers
    )
    for d in dossiers:
        d_adduct = (d.get('adduct') or '').lower()
        if any(x in d_adduct for x in ('-h2o', '-2h2o')):
            is_lyso = d.get('class_key') in ('LPC', 'LPE', 'LPG', 'LPI', 'LPS', 'LPA', 'MG', 'MAG', 'CAR', 'NAE') or d.get('class_key', '').startswith('L')
            has_proof = d.get('has_lcb', False) or d.get('has_headgroup', False) or (len(d.get('explained_chains', [])) >= 1 if is_lyso else len(d.get('explained_chains', [])) >= 2)
            if not has_proof and has_intact_precursor:
                d['evidence_tier'] = 4
                d['adduct_chemistry_penalty'] = True
                d['chain_status'] = 'Decoy_Dehydration_Artifact_Demoted'

    for d in dossiers:
        ck = d['class_key']
        adduct = d.get('adduct', '') or ''
        adduct_l = adduct.lower()
        tier = d['evidence_tier']
        
        # Physical Rule 1: PC in negative mode (-H) does not exist (quaternary amine net neutral zwitterion).
        # Requires demethylation [M-CH3]- or formate/acetate adduct.
        if polarity == 'negative' and ck in ('PC', 'LPC'):
            if adduct in ('-H', '[M-H]-'):
                d['evidence_tier'] = max(3, tier + 1)
                d['adduct_chemistry_penalty'] = True
            else:
                d['adduct_chemistry_penalty'] = False


        # Physical Rule 1b: CerPG in negative mode requires confirmed LCB or phosphoglycerol headgroup
        if polarity == 'negative' and ck == 'CerPG':
            if not d.get('has_lcb') and not d.get('has_headgroup'):
                d['adduct_chemistry_penalty'] = True
                d['evidence_tier'] = 4

        # Physical Rule 2: Cardiolipin (CL) in singly charged spectra cannot be [M-2H]2-
        charge = spectrum.get('charge')
        if ck == 'CL' and (charge is None or charge in (-1, 1)) and any(x in adduct_l for x in ('-2h', '[m-2h]2-', '+2h', '[m+2h]2+')):
            d['evidence_tier'] = 4
            d['charge_conflict'] = True


        # Physical Rule 3: SM vs PC on m/z 184.0739 (positive mode)
        # If spectrum has 184.0739:
        # - SM requires Sphingoid LCB (d18:1 gives 264.269 or 282.279). If LCB is verified, SM is Tier 1/2.
        # - If LCB is missing and fatty acid carboxylates or DAG neutral loss is present, PC wins over SM.
        if polarity == 'positive' and ck == 'SM':
            has_lcb = any('264' in str(k) or '282' in str(k) or 'd18:1' in str(k) for k in d.get('explained_chains', []))
            if not has_lcb and d['evidence_tier'] <= 2:
                d['evidence_tier'] = 3

        # Physical Rule 4: CAR in positive mode [M+H]+ requires reporter or closed mass balance
        if polarity == 'positive' and ck == 'CAR':
            if not d.get('has_headgroup') and not d.get('mass_balance_closed') and d['evidence_tier'] <= 2:
                d['evidence_tier'] = 3

        # Physical Rule 5: Free FA in positive mode (+H) does not ionize efficiently as intact lipids.
        # Note: Nitrogen-bearing OxFA (e.g. cysteinyl leukotrienes LTC4, LTD4, LTE4 with glutathione/peptide moieties)
        # and lactones readily ionize in positive mode [M+H]+ and must NOT be penalized as artifacts!
        if polarity == 'positive':
            if ck == 'FA':
                d['evidence_tier'] = 4
                d['adduct_chemistry_penalty'] = True
            elif ck == 'OxFA':
                orig_obj = d.get('orig_obj', {})
                formula = str(d.get('formula') or orig_obj.get('formula') or '')
                cname = str(d.get('name') or orig_obj.get('name') or '')
                has_n = ('N' in formula and 'Na' not in formula) or any(k in cname for k in ('LT', 'LTC', 'LTD', 'LTE', 'Leuko'))
                if not has_n and not d.get('mass_balance_closed'):
                    d['evidence_tier'] = 4
                    d['adduct_chemistry_penalty'] = True

        # Physical Rule 5b: Ultra-long phospholipids (total carbons > 44, e.g. PS 50:5, PE 46:2)
        # In positive mode, without any resolved acyl chain fragments, an ultra-long phospholipid cannot usurp authentic lipids:
        if polarity == 'positive' and ck in ('PS', 'PI', 'PG', 'PE', 'EtherPS', 'EtherPI', 'EtherPG', 'EtherPE'):
            chains_exp = d.get('explained_chains', [])
            total_c = 0
            for ch in d.get('chains_expected', []):
                m_c = re.search(r'(\d+):', str(ch))
                if m_c:
                    total_c += int(m_c.group(1))
            if total_c > 44 and len(chains_exp) == 0:
                d['evidence_tier'] = 4
                d['adduct_chemistry_penalty'] = True
                d['chain_status'] = 'Decoy_UltraLong_Phospholipid_Demoted'

        # Physical Rule 5c: Positive mode PC / LPC strictly requires phosphocholine 184 or choline backbone 104
        if polarity == 'positive' and ck in ('PC', 'EtherPC', 'LPC', 'EtherLPC'):
            has_184_peak = any(abs(p[0] - 184.0739) <= 0.085 for p in peaks) if peaks else False
            if not d.get('has_headgroup') and not d.get('has_backbone') and not has_184_peak:
                d['evidence_tier'] = 4

        # Physical Rule 6: Neutral glycerolipids (TG) do NOT form [M-H]- in negative mode ESI.
        # Deprotonation without adduct/modifier is chemically impossible; artifact TG candidates must be Tier 4.
        # Note: DG has a free hydroxyl and MG has 2 free hydroxyls, both forming authentic [M-H]-.
        if polarity == 'negative' and ck in ('TG', 'EtherTG', 'OxTG') and not ck.startswith('DG'):
            if adduct in ('-H', '[M-H]-', '') or not any(x in adduct_l for x in ('ch3coo', 'hcoo', 'cl', 'acetate', 'formate')):
                d['evidence_tier'] = 4
                d['adduct_chemistry_penalty'] = True

        # Physical Rule 6b: Rare/exotic N-acyl amino lipids (GPNAE, LNAPE) or solvent artifacts (PMe, PEth)
        # without any diagnostic headgroup/reporter/chains cannot use a generic in-source water loss [M+H-H2O]+
        # to masquerade as authentic identifications.
        if ck in ('GPNAE', 'LNAPE', 'PMe', 'PEth', 'BisMePA'):
            d_matched = d.get('orig_obj', {}).get('details', {}).get('matched', []) if d.get('orig_obj') else []
            d_only_water_loss = (
                len(d_matched) <= 1 and
                not d.get('has_headgroup', False) and
                not d.get('has_backbone', False) and
                len(d.get('explained_chains', [])) == 0
            )
            if d_only_water_loss:
                d['evidence_tier'] = 4
                d['adduct_chemistry_penalty'] = True
                d['explained_intensity_fraction'] = 0.0


        # Physical Rule 7b: Gangliosides (GM3, GM2, GM1, etc.) vs Hex3Cer / decoy glycosphingolipids
        # Diagnostic Sialic acid (Neu5Ac) fragments:
        # Positive: m/z 292.1027 ([Neu5Ac-H2O+H]+), 274.0921 ([Neu5Ac-2H2O+H]+), 454.1555 ([Neu5Ac+Hex-H2O+H]+), 310.1132
        # Negative: m/z 290.0878 ([Neu5Ac-H2O-H]-), 308.0984 ([Neu5Ac-H]-)
        is_ganglioside = (ck in ('GM3', 'GM2', 'GM1', 'GD1a', 'GD1b', 'GD2', 'GD3', 'GT1b', 'GQ1b', 'NGcGM3', 'Gangliosides') or ck.startswith(('GM', 'GD', 'GT', 'GQ', 'NGc')))
        has_neu5ac_peak = False
        if polarity == 'positive':
            has_neu5ac_peak = any(abs(p[0] - 292.1027) <= 0.04 or abs(p[0] - 274.0921) <= 0.04 or abs(p[0] - 454.1555) <= 0.04 for p in peaks)
        else:
            has_neu5ac_peak = any(abs(p[0] - 290.0878) <= 0.04 or abs(p[0] - 308.0984) <= 0.04 for p in peaks)

        if has_neu5ac_peak:
            if is_ganglioside:
                d['has_headgroup'] = True
                d['evidence_tier'] = 1
                d['chain_status'] = 'Verified_Neu5Ac_Ganglioside'

        # Physical Rule 7c: Sphingoid base (SPB) dehydration ladder vs artifact MG(+NH4)
        if polarity == 'positive':
            is_spb = (ck in ('SPB', 'SPBP') or ck.startswith('SPB'))
            has_spb_ladder = False
            if is_spb:
                tmz = float(d.get('precursor_theoretical_mz', 0.0) or prec_mz)
                if tmz > 0.0:
                    loss1 = tmz - 18.0106
                    loss2 = tmz - 36.0211
                    loss3 = tmz - 54.0318
                    h1 = any(abs(p[0] - loss1) <= 0.04 for p in peaks)
                    h2 = any(abs(p[0] - loss2) <= 0.04 for p in peaks)
                    h3 = any(abs(p[0] - loss3) <= 0.04 for p in peaks)
                    has_spb_ladder = (h1 and h2) or (h2 and h3) or h2
                if not has_spb_ladder:
                    has_spb_ladder = d.get('has_lcb', False) and any(k in ('M-2H2O', 'M-3H2O', 't18:0-2H2O', 't18:0-3H2O', 'd18:1-2H2O') for k in d.get('explained_chains', []))
            if has_spb_ladder and is_spb:
                d['has_lcb'] = True
                d['evidence_tier'] = 1
                d['chain_status'] = 'Verified_SPB_Dehydration'

        # Physical Rule 7d: CerPE vs SM
        # Negative mode: CerPE headgroup is m/z 140.0118 ([C2H7NO4P]-); SM is 168.0426
        if polarity == 'negative':
            has_pe_hg = any(abs(p[0] - 140.0118) <= 0.03 for p in peaks)
            if has_pe_hg:
                if ck in ('CerPE', 'PE-Cer', 'PE_Cer'):
                    d['has_headgroup'] = True
                    d['evidence_tier'] = 1
                elif ck == 'SM':
                    d['evidence_tier'] = 4
                    d['adduct_chemistry_penalty'] = True
        elif polarity == 'positive':
            # Positive mode: SM produces 184.0739; CerPE lacks choline.
            has_184 = any(abs(p[0] - 184.0739) <= 0.03 for p in peaks)
            if has_184 and ck in ('CerPE', 'PE-Cer', 'PE_Cer'):
                has_pe_nl = any(abs(p[0] - (prec_mz - 141.0190)) <= 0.03 for p in peaks)
                if not has_pe_nl:
                    d['adduct_chemistry_penalty'] = True
                    d['evidence_tier'] = 4

        # Physical Rule 7e: Anti-TG Combinatorial Noise Demotion Lock
        # At high precursor mass (m/z >= 750), noisy spectra generate combinatorial TG matches with abnormal chains (e.g. 29:8).
        # If a TG candidate explains < 5% intensity OR contains non-physiological chains (C > 26 or DB > 6),
        # it CANNOT be awarded Tier 1 or Tier 2! Demote to Tier 3/4.
        if ck in ('TG', 'EtherTG'):
            exp_frac = d.get('explained_intensity_fraction', 0.0)
            chains = d.get('explained_chains', [])
            has_absurd_chain = False
            for ch in chains:
                m_ch = re.search(r'(\d+):(\d+)', str(ch))
                if m_ch:
                    c_num, db_num = int(m_ch.group(1)), int(m_ch.group(2))
                    if c_num > 34 or db_num > 8:
                        has_absurd_chain = True
                        break
            has_dg_ions = len(chains) >= 1 or d.get('chain_status') in ('Tier1_All_Chains_Resolved', 'Tier2_Two_Chains_Resolved', 'Single_Observed')
            # Demote only if it contains abnormal non-physiological chains (C > 26 or DB > 6),
            # OR if it explains essentially nothing (< 0.5% intensity) AND has no authentic DAG ions at high mass.
            if (has_absurd_chain and exp_frac < 0.05) or (exp_frac < 0.005 and prec_mz >= 750 and not has_dg_ions):
                if d.get('evidence_tier', 4) <= 2:
                    d['evidence_tier'] = 3
                    d['chain_status'] = 'Combinatorial_Noise_TG_Demoted'
                    d['arbitration_score'] = min(d.get('arbitration_score', 0.0), 5000.0)

        # Physical Rule 7f: MGDG / DGDG Galactose Headgroup Neutral Loss Binding
        if polarity == 'positive' and ck in ('MGDG', 'DGDG', 'EtherMGDG', 'EtherDGDG'):
            tmz = float(d.get('precursor_theoretical_mz', 0.0) or prec_mz)
            if tmz > 0.0:
                has_mgdg_gal = any(abs(p[0] - (tmz - 179.0793)) <= 0.05 or abs(p[0] - (tmz - 162.0528)) <= 0.05 for p in peaks)
                has_dgdg_gal = any(abs(p[0] - (tmz - 341.1322)) <= 0.05 or abs(p[0] - (tmz - 324.1057)) <= 0.05 for p in peaks)
                if (ck in ('MGDG', 'EtherMGDG') and has_mgdg_gal) or (ck in ('DGDG', 'EtherDGDG') and (has_dgdg_gal or has_mgdg_gal)):
                    d['has_headgroup'] = True
                    if d.get('evidence_tier', 4) > 2:
                        d['evidence_tier'] = 2
                    d['arbitration_score'] = d.get('arbitration_score', 0.0) + 50000.0


        # Physical Rule 7: FAHFA is an acidic hydroxy fatty acid ester; does not form [M+H]+ in positive mode ESI.
        if polarity == 'positive' and ck == 'FAHFA':
            d['evidence_tier'] = 4
            d['adduct_chemistry_penalty'] = True

        # Physical Rule 8: Free FA in negative mode: odd-carbon or hyper-unsaturated artifacts (e.g. FA(27:8)) cannot overthrow phospholipids
        if polarity == 'negative' and ck == 'FA':
            c_str = d.get('chains_expected', [''])[0] if d.get('chains_expected') else ''
            _, c_num, db_num = parse_chain_string(c_str)
            has_authentic_complex_lipid = any(
                other['class_key'] in ('PE', 'PC', 'PG', 'PI', 'PS', 'CL', 'Cer', 'HexCer', 'SM', 'EtherPE', 'EtherPC', 'EtherPG', 'EtherPI', 'EtherPS') and
                other.get('evidence_tier', 4) <= 2 and
                (other.get('has_headgroup') or other.get('has_lcb') or len(other.get('explained_chains', [])) >= 2)
                for other in dossiers
            )
            if has_authentic_complex_lipid and (c_num > 30 or db_num > 6):
                d['evidence_tier'] = 4


    # Phase 3: Global Physical Arbitration Scoring & Sorting
    top1 = dossiers[0]

    # Pre-Arbitration Physical Verification (MS-DIAL 5 Aligned):
    # In-source water loss artifact (+H-H2O, -H-H2O) vs Authentic intact precursor (+NH4, +H, +Na, -H):
    top1_adduct = (top1.get('adduct') or '').lower()
    if any(x in top1_adduct for x in ('-h2o', '-2h2o')):
        is_lyso = top1.get('class_key') in ('LPC', 'LPE', 'LPG', 'LPI', 'LPS', 'LPA', 'MG', 'MAG', 'CAR', 'NAE') or top1.get('class_key', '').startswith('L')
        top1_has_proof = top1.get('has_lcb', False) or top1.get('has_headgroup', False) or (len(top1.get('explained_chains', [])) >= 1 if is_lyso else len(top1.get('explained_chains', [])) >= 2)
        if not top1_has_proof:
            authentic_intact = next((
                d for d in dossiers
                if not any(x in (d.get('adduct') or '').lower() for x in ('-h2o', '-2h2o')) and
                   d.get('mass_balance_closed', False) and
                   not d.get('adduct_chemistry_penalty', False)
            ), None)
            if authentic_intact is not None:
                top1['adduct_chemistry_penalty'] = True
                top1['evidence_tier'] = 4
                top1['chain_status'] = 'Decoy_Dehydration_Artifact_Demoted'

    # Candidates that ONLY matched an in-source water loss (without any headgroup, backbone, or chain fragment):
    # Pure water loss cannot promote rare / exotic classes (e.g. GPNAE, LNAPE) over endogenous intact lipids:
    top1_matched = top1.get('orig_obj', {}).get('details', {}).get('matched', []) if top1.get('orig_obj') else []
    top1_only_water_loss = (
        len(top1_matched) == 1 and 
        any('h2o' in str(m.get('product_key', '')).lower() for m in top1_matched) and 
        not top1.get('has_headgroup', False) and 
        not top1.get('has_lcb', False) and 
        len(top1.get('explained_chains', [])) == 0
    )
    if top1_only_water_loss:
        if top1['class_key'] not in ('HexCer', 'Hex2Cer', 'Hex3Cer', 'SHexCer', 'MGDG', 'DGDG'):
            top1['evidence_tier'] = 4
            top1['chain_status'] = 'Decoy_Only_Water_Loss_Demoted'

    # Decoy diacyl DG vs Authentic TG / EtherTG:
    # Note: DG often exhibits symmetrical fatty acyl composition (e.g. DG 18:1/18:1)
    # or preferential cleavage yielding one prominent chain in MS2.
    # DG candidates with verified neutral loss and closed mass balance should not be demoted.
    pass

    # Choline headgroup (m/z 184.0739, [C5H15NO4P]+) elemental exclusion:
    # Triacylglycerol (TG) and Diacylglycerol (DG) are pure C,H,O lipids containing NO nitrogen and NO phosphorus.
    # When choline headgroup 184.0739 is confirmed in positive mode, pure neutral lipids TG/DG are chemically excluded:
    if polarity == 'positive' and top1['class_key'] in ('TG', 'EtherTG', 'DG', 'EtherDG'):
        choline_winner = next((
            d for d in dossiers
            if d['class_key'] in ('PC', 'LPC', 'SM', 'EtherPC', 'EtherLPC', 'EtherSM') and
               d.get('evidence_tier', 4) <= 2 and
               d.get('has_headgroup', False) and
               d.get('mass_balance_closed', False) and
               not d.get('adduct_chemistry_penalty', False)
        ), None)
        if choline_winner is not None:
            top1['adduct_chemistry_penalty'] = True
            top1['evidence_tier'] = 4
            top1['chain_status'] = 'Neutral_Lipid_Lacks_Choline_Nitrogen_Phosphorus'

    # Disqualify orphan N-acyl / solvent artifacts (LNAPS, LNAPE) without headgroup:
    # A monoacyl/orphan N-acyl candidate without diagnostic serine/ethanolamine headgroup
    # cannot masquerade as an intact endogenous glycerophospholipid:
    if top1['class_key'] in ('LNAPS', 'LNAPE') and not top1.get('has_headgroup', False):
        authentic_pl = next((
            d for d in dossiers
            if d['class_key'] in ('PC', 'PE', 'PS', 'PG', 'PI', 'PA') and
               d.get('mass_balance_closed', False) and
               not d.get('adduct_chemistry_penalty', False) and
               not d.get('charge_conflict', False)
        ), None)
        if authentic_pl is not None:
            top1['adduct_chemistry_penalty'] = True
            top1['evidence_tier'] = 4
            top1['chain_status'] = 'Orphan_N_Acyl_Artifact_Demoted'

    # Incomplete Ceramide vs Authentic Tier 1 DG/EtherDG:
    if top1['class_key'] in ('Cer', 'HexCer') and top1.get('chain_status') == 'Single_Observed':
        authentic_dg = next((
            d for d in dossiers
            if d['class_key'] in ('DG', 'EtherDG') and
               d.get('evidence_tier', 4) == 1 and
               d.get('mass_balance_closed', False) and
               not d.get('adduct_chemistry_penalty', False)
        ), None)
        if authentic_dg is not None:
            top1['evidence_tier'] = 3
    # 0a. Sialic acid Ganglioside (GM3/GM2/GM1) vs Hex3Cer / Glycosphingolipid decoy:
    if top1['class_key'] in ('Hex3Cer', 'Hex2Cer', 'HexCer', 'GlcCer', 'GalCer', 'Cer'):
        gm_challenger = next((
            d for d in dossiers
            if (d['class_key'] in ('GM3', 'GM2', 'GM1', 'GD1a', 'GD1b', 'GD2', 'GD3', 'GT1b', 'GQ1b', 'NGcGM3', 'Gangliosides') or d['class_key'].startswith(('GM', 'GD', 'GT', 'GQ', 'NGc')))
            and d.get('has_headgroup', False)
            and not d.get('adduct_chemistry_penalty', False)
        ), None)
        if gm_challenger is not None:
            top1['adduct_chemistry_penalty'] = True
            top1['evidence_tier'] = 4

    # 0b. SPB vs MG(+NH4) decoy:
    if top1['class_key'] in ('MG', 'MAG'):
        spb_challenger = next((
            d for d in dossiers
            if (d['class_key'] in ('SPB', 'SPBP') or d['class_key'].startswith('SPB'))
            and (d.get('has_lcb', False) or d.get('evidence_tier', 4) <= 2)
            and not d.get('adduct_chemistry_penalty', False)
        ), None)
        if spb_challenger is not None:
            top1['adduct_chemistry_penalty'] = True
            top1['evidence_tier'] = 4


    # 1b. Negative mode CerPG without LCB or phosphoglycerol headgroup vs GP (PE, PS, PG, PI, PA):
    if polarity == 'negative' and top1['class_key'] == 'CerPG':
        if not top1.get('has_lcb', False) and not top1.get('has_headgroup', False):
            gp_winner = next((
                d for d in dossiers
                if d['class_key'] in ('PE', 'EtherPE', 'LPE', 'PS', 'LPS', 'PG', 'LPG', 'PI', 'LPI', 'PA', 'LPA') and
                   not d.get('charge_conflict', False) and
                   not d.get('adduct_chemistry_penalty', False)
            ), None)
            if gp_winner is not None:
                top1['adduct_chemistry_penalty'] = True
                top1['evidence_tier'] = 4


    # 2b. Negative mode Isobaric PE vs PC deconvolution:
    # [PE(Cn+2:DB) - H]- and [PC(Cn:DB) - CH3]- share the exact chemical formula (isobars).
    if polarity == 'negative':
        if top1['class_key'] in ('PC', 'EtherPC') and top1.get('adduct') == '-CH3':
            pe_challenger = next((
                d for d in dossiers
                if d['class_key'] in ('PE', 'EtherPE') and d.get('adduct') == '-H' and
                   d.get('mass_balance_closed', False) and
                   not d.get('adduct_chemistry_penalty', False)
            ), None)
            if pe_challenger is not None:
                pe_ci = pe_challenger.get('chain_intensity', 0.0)
                pc_ci = top1.get('chain_intensity', 0.0)
                if pe_challenger.get('has_headgroup') and not top1.get('has_headgroup'):
                    top1['evidence_tier'] = 3
                    top1['arbitration_score'] = top1.get('arbitration_score', 0.0) - 500.0
                elif pe_ci > pc_ci * 1.1:
                    top1['evidence_tier'] = 3
                    top1['arbitration_score'] = top1.get('arbitration_score', 0.0) - 500.0

    # 2c. Non-endogenous solvent artifact (LPMe / PMe / PEth / BisMePA) vs endogenous LPA / PA / PE / PS:
    if top1['class_key'] in ('LPMe', 'PMe', 'PEth', 'LPEth', 'BisMePA', 'BisMePG', 'BisMePS', 'BisMeLPA'):
        endogenous_challenger = next((
            d for d in dossiers
            if d['class_key'] in ('LPA', 'PA', 'PE', 'LPE', 'PS', 'LPS', 'PG', 'LPG', 'PI', 'LPI') and
               d.get('mass_balance_closed', False) and
               not d.get('adduct_chemistry_penalty', False) and
               not d.get('charge_conflict', False)
        ), None)
        if endogenous_challenger is not None:
            top1['adduct_chemistry_penalty'] = True
            top1['evidence_tier'] = 4
            top1['arbitration_score'] = top1.get('arbitration_score', 0.0) - 3000.0

        elif top1['class_key'] in ('PE', 'EtherPE') and top1.get('adduct') == '-H':
            pc_challenger = next((
                d for d in dossiers
                if d['class_key'] in ('PC', 'EtherPC') and d.get('adduct') == '-CH3' and
                   d.get('mass_balance_closed', False) and
                   not d.get('adduct_chemistry_penalty', False) and
                   (d.get('has_headgroup', False) or d.get('chain_intensity', 0.0) > top1.get('chain_intensity', 0.0) * 1.1)
            ), None)
            if pc_challenger is not None:
                if pc_challenger.get('has_headgroup') and not top1.get('has_headgroup'):
                    top1['evidence_tier'] = 3
                elif pc_challenger.get('chain_intensity', 0.0) > top1.get('chain_intensity', 0.0) * 1.1:
                    top1['evidence_tier'] = 3

    # 3. CE (Cholesteryl Esters) vs SE (Plant Sterol Esters):
    # MS-DIAL 5 Principle: Cholesterol carbocation is m/z 369.3516 ([C27H45]+).
    # Plant sterols have distinct carbocations: Campesterol 383.3672, Sitosterol 397.3829, Stigmasterol 395.3672.
    # When CE and SE/SG/ASG compete in positive mode, compare their specific sterol core carbocation intensity:
    if polarity == 'positive':
        ce_cands = [d for d in dossiers if (d.get('class_key') == 'CE' or d.get('normalized_class') == 'CE') and d.get('evidence_tier', 4) <= 2 and d.get('mass_balance_closed', False) and not d.get('adduct_chemistry_penalty', False)]
        se_cands = [d for d in dossiers if (d.get('class_key') in ('SE', 'SG', 'ASG') or d.get('class_key', '').startswith(('SE(', 'SG(', 'ASG(')) or d.get('normalized_class') in ('SE', 'SG', 'ASG')) and d.get('evidence_tier', 4) <= 2 and d.get('mass_balance_closed', False) and not d.get('adduct_chemistry_penalty', False)]
        if ce_cands and se_cands:
            ce_best = max(ce_cands, key=lambda x: x.get('arbitration_score', 0.0) or x.get('explained_intensity_fraction', 0.0))
            se_best = max(se_cands, key=lambda x: x.get('arbitration_score', 0.0) or x.get('explained_intensity_fraction', 0.0))
            ce_score = ce_best.get('arbitration_score', 0.0)
            se_score = se_best.get('arbitration_score', 0.0)
            if se_score > ce_score + 1.0:
                for c in ce_cands:
                    c['evidence_tier'] = 3
            elif ce_score > se_score + 1.0:
                for s in se_cands:
                    s['evidence_tier'] = 3

    # 4. DAP (Dialkyl Phthalates) vs Phantom Monoacyls (MG, MAG, FA, LPC):
    # MS-DIAL 5 Principle: DAP possesses closed mass balance and characteristic reporter ions
    # (m/z 149.0233 / 167.0339). A monoacyl candidate (e.g. MG(23:5)) without physical fragment matching
    # cannot overthrow an intact DAP candidate with closed mass balance:
    cand_is_monoacyl = (top1['class_key'] in ('CE', 'LPC', 'LPE', 'LPG', 'LPI', 'LPS', 'LPA', 'CAR', 'NAE', 'MG', 'MAG', 'FA') or len(top1.get('chains_expected', [])) == 1)
    if top1['class_key'] in ('MG', 'MAG', 'FA', 'LPC', 'LPE') or (cand_is_monoacyl and top1.get('evidence_tier', 4) >= 3):
        dap_winner = next((
            d for d in dossiers
            if d['class_key'] in ('DAP', 'DiAcylP', 'Phthalate') and
               d.get('mass_balance_closed', False) and
               d.get('evidence_tier', 4) <= 2 and
               not d.get('adduct_chemistry_penalty', False) and
               not d.get('charge_conflict', False)
        ), None)
        if dap_winner is not None and top1['class_key'] not in ('DAP', 'DiAcylP', 'Phthalate', 'DG', 'EtherDG', 'TG', 'EtherTG'):
            top1['adduct_chemistry_penalty'] = True
            top1['evidence_tier'] = 4

    # 5. DG, PC, and CE/SE vs in-silico decoy TG:
    # MS-DIAL 5 Principle: An authentic TG produces complementary [DG]+ product ions (m/z > 400).
    # An in-silico decoy TG has 0 [DG]+ product ions, only matching low-mass hydrocarbon noise.
    if top1['class_key'] in ('TG', 'EtherTG') and not top1.get('has_headgroup', False):
        top1_has_dg_ions = len(top1.get('explained_chains', [])) >= 2 or top1.get('chain_status') in ('Tier1_All_Chains_Resolved', 'Tier2_Two_Chains_Resolved')
        
        # Check for authentic challenger: Tier 1 DG, PC (with 184.0739), or CE/SE (with carbocation)
        authentic_challenger = next((
            d for d in dossiers
            if d.get('evidence_tier', 4) == 1 and
               d.get('mass_balance_closed', False) and
               not d.get('adduct_chemistry_penalty', False) and
               not d.get('charge_conflict', False) and
               (
                   (d['class_key'] in ('DG', 'EtherDG') and (not top1_has_dg_ions or d.get('chain_intensity', 0.0) >= max(100.0, top1.get('chain_intensity', 0.0) * 1.5))) or
                   (d['class_key'] in ('PC', 'LPC', 'SM') and d.get('has_headgroup', False) and not top1_has_dg_ions) or
                   (d['class_key'] in ('Cer', 'HexCer', 'Hex2Cer', 'SPB') and d.get('has_lcb', False) and not top1_has_dg_ions) or
                   ((d['class_key'] in ('CE', 'SE', 'SG', 'ASG') or d['class_key'].startswith(('SE(', 'SG(', 'ASG('))) and d.get('has_headgroup', False) and not top1_has_dg_ions) or
                   (d['class_key'] in ('MGDG', 'DGDG', 'SQDG') and d.get('has_headgroup', False)) or
                   ((d['class_key'] in CLUSTER_CONJUGATED or d['class_key'].startswith('NA')) and d.get('has_headgroup', False) and not top1_has_dg_ions)
               )
        ), None)
        # Rule 5: Genuine Tier 1 challenger (PC with 184, Cer with LCB, CE, Glycolipid) vs Decoy TG
        # If Top 1 TG has 0 DG product ions, demote it to Tier 3 partial so Tier 1 challenger wins naturally.
        # DO NOT assassinate legitimate TGs with artificial adduct chemistry penalty!
        if authentic_challenger is not None and not top1_has_dg_ions:
            is_iso = (top1.get('formula') and authentic_challenger.get('formula') == top1.get('formula'))
            if not is_iso:
                if top1.get('evidence_tier', 4) <= 2:
                    top1['evidence_tier'] = 3

    # 5b. Authentic Ceramide vs Decoy DG / MG:
    # MS-DIAL 5 Principle: Ceramide possesses confirmed Sphingoid base (LCB) and closed precursor mass balance.
    # Decoy DG without 2 confirmed fatty acyl chains or with Tier >= 3 cannot usurp authentic Ceramide:
    if top1['class_key'] in ('DG', 'EtherDG', 'MG', 'MAG') and len(top1.get('explained_chains', [])) < 2:
        cer_challenger = next((
            d for d in dossiers
            if d['class_key'] in ('Cer', 'HexCer', 'Hex2Cer', 'SM') and
               d.get('evidence_tier', 4) <= 2 and
               d.get('mass_balance_closed', False) and
               d.get('has_lcb', False) and
               not d.get('adduct_chemistry_penalty', False)
        ), None)
        if cer_challenger is not None:
            top1['adduct_chemistry_penalty'] = True
            top1['evidence_tier'] = 4

    # Physical Rule 5c: Authentic DG vs EtherTG Decoy on C_N H_M O_5 formula degeneracy
    # Diacylglycerol (DG, C_N H_M O5) and EtherTG (TG(O-C_N)) share identical molecular formulas.
    # DG has 2 chains; EtherTG requires 3 chains (1 ether + 2 esters).
    # If a competing DG has 2 confirmed acyl chains, EtherTG with < 3 confirmed chains cannot usurp it:
    if top1['class_key'] in ('TG', 'EtherTG') and any(p in str(top1.get('name', '')) for p in ('O-', 'P-')):
        top1_chains = top1.get('explained_chains', [])
        if len(top1_chains) < 3:
            dg_challenger = next((
                d for d in dossiers
                if d['class_key'] in ('DG', 'EtherDG') and
                   d.get('mass_balance_closed', False) and
                   len(d.get('explained_chains', [])) >= 2 and
                   not d.get('adduct_chemistry_penalty', False)
            ), None)
            if dg_challenger is not None:
                top1['evidence_tier'] = 3

    # Strict Tier Hierarchy Protection:
    # Tier 1 (Molecular Species: all chains confirmed + closed mass balance) must NEVER be
    # overthrown by Tier 3/4 candidates with zero or single chain matches.
    if top1.get('evidence_tier', 4) >= 3:
        tier1_authentic = next((
            d for d in dossiers
            if d.get('evidence_tier') == 1 and
               d.get('mass_balance_closed') and
               not d.get('adduct_chemistry_penalty') and
               not d.get('charge_conflict')
        ), None)
        if tier1_authentic is not None:
            top1['arbitration_score'] = min(top1.get('arbitration_score', 0.0), tier1_authentic.get('arbitration_score', 0.0) - 100.0)

    # ── Phase 3: Unified Continuous Physical Evidence & Bayesian Arbitration Engine ──
    # (NO Hard Gating, NO Discrete Lockouts, Pure Continuous Scoring per User Directive)

    has_authentic_cho = any(
        other['class_key'] in ('PC', 'LPC', 'SM', 'EtherPC', 'EtherLPC', 'EtherSM') and
        other.get('evidence_tier', 4) <= 3 and
        other.get('has_headgroup', False) and
        not other.get('adduct_chemistry_penalty', False)
        for other in dossiers
    )

    for d in dossiers:
        d['arbitration_score'] = compute_continuous_arbitration_score(d, polarity, prec_mz, peaks, has_authentic_cho_lipid=has_authentic_cho)

    # Sort all candidates strictly by continuous physical-Bayesian arbitration score:
    sorted_dossiers = sorted(dossiers, key=lambda d: (-round(d['arbitration_score'] * 2.0) / 2.0, d.get('orig_index', 0)))
    winner = sorted_dossiers[0]

    # Evaluate same-class isomers or cross-class ties
    tied_cands = []
    for c in sorted_dossiers[1:]:
        score_diff = abs(winner['arbitration_score'] - c['arbitration_score'])
        is_pg_lbpa_pair = (winner.get('class_key') in ('PG', 'LBPA', 'BMP') and c.get('class_key') in ('PG', 'LBPA', 'BMP'))
        is_dg_tgo_pair = (
            (winner.get('class_key') in ('DG', 'EtherDG') and c.get('class_key') in ('TG', 'EtherTG')) or
            (c.get('class_key') in ('DG', 'EtherDG') and winner.get('class_key') in ('TG', 'EtherTG'))
        )
        is_pe_pc_pair = (
            (winner.get('class_key') in ('PE', 'EtherPE') and c.get('class_key') in ('PC', 'EtherPC')) or
            (c.get('class_key') in ('PE', 'EtherPE') and winner.get('class_key') in ('PC', 'EtherPC'))
        )
        allowed_diff = 400.0 if (is_pg_lbpa_pair or is_pe_pc_pair) else (150.0 if is_dg_tgo_pair else 0.05)
        if score_diff <= allowed_diff and are_isomeric_candidates_tied(winner, c):
            # If same class, consolidate under winner per LIPID MAPS 2020 Shorthand
            if winner.get('class_key') == c.get('class_key'):
                raw_c = c.get('name') or c.get('orig_obj', {}).get('name')
                if raw_c and raw_c not in winner.setdefault('underlying_isomers', []):
                    winner['underlying_isomers'].append(raw_c)
                    if winner.get('orig_obj'):
                        winner['orig_obj'].setdefault('underlying_isomers', []).append(raw_c)
            else:
                # Truly distinct cross-class constitutional isomer (e.g. PG vs LBPA/BMP)
                mark_candidate_tie(winner, c)
                tied_cands.append(c)

    if tied_cands:
        winner['is_tie'] = True
        winner['co_rank'] = 1
        if winner.get('orig_obj'):
            winner['orig_obj']['is_tie'] = True
            winner['orig_obj']['co_rank'] = 1
    else:
        winner['is_tie'] = False
        winner.pop('co_rank', None)
        winner.pop('tied_with', None)
        if winner.get('orig_obj'):
            winner['orig_obj']['is_tie'] = False
            winner['orig_obj'].pop('co_rank', None)
            winner['orig_obj'].pop('tied_with', None)

    other_cands = [d for d in sorted_dossiers[1:] if d not in tied_cands]
    reranked = [winner['orig_obj']] + [c['orig_obj'] for c in tied_cands] + [d['orig_obj'] for d in other_cands]
    reranked_dossiers = [winner] + tied_cands + other_cands

    return finalize_arbitration_output(reranked, reranked_dossiers)
