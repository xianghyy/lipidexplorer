"""
lipid_hierarchy.py
MS-DIAL 5 & LipidSearch Dual-Track Evidence-Grounded Nomenclature Hierarchy Engine.

Follows:
  - LIPID MAPS shorthand 2020 (Liebisch et al., Nature Methods / J. Lipid Res. 2020)
  - MS-DIAL 5 Identification Level Decision Tree (Tsugawa et al., Nature Biotech)
  - Thermo LipidSearch Dual-Track Reporting (LipidGroup sum composition + LipidMolec molecular species + Grade A/B/C/D)
"""
from __future__ import annotations

import re
from typing import Dict, List, Tuple, Any, Optional

try:
    from physical_evidence_core import (
        parse_chain_string, extract_candidate_chains, LYSO_BACKBONE_DELTA_NEG
    )
except ImportError:
    from lipid_agent.analysis.physical_evidence_core import (
        parse_chain_string, extract_candidate_chains, LYSO_BACKBONE_DELTA_NEG
    )


def resolve_candidate_nomenclature(
    candidate: Dict[str, Any],
    dossier: Dict[str, Any]
) -> Tuple[str, str, str, Dict[str, Any]]:
    """
    Execute evidence-grounded nomenclature decision tree for a single candidate.
    
    Returns:
      (reported_name, identification_level, evidence_grade, meta_dict)
      
      - reported_name: Strict evidence-bound name (e.g. 'PC 34:1' if only headgroup, 'PC 16:0_18:1' if dual chains verified)
      - identification_level: 'SpeciesLevel' | 'MolecularSpeciesLevel' | 'PositionLevel' | 'PrecursorOnly'
      - evidence_grade: 'Grade A' (full chains) | 'Grade B' (partial chains) | 'Grade C' (class/headgroup only) | 'Grade D' (unconfirmed)
      - meta_dict: Detailed structural metadata for UI inspection and export
    """
    ck = str(candidate.get('class_key') or dossier.get('class_key') or '').strip()
    raw_name = str(candidate.get('name') or dossier.get('name') or '').strip()
    tier = int(dossier.get('evidence_tier', 4) or 4)
    mb_closed = bool(dossier.get('mass_balance_closed', False))
    adduct_penalty = bool(dossier.get('adduct_chemistry_penalty', False))
    charge_conflict = bool(dossier.get('charge_conflict', False))
    
    # Preserve single-chain Lyso class prefix if raw_name designates Lyso
    if raw_name.startswith(('LPC', 'LPE', 'LPG', 'LPI', 'LPS', 'LPA')) and not ck.startswith('L'):
        for lyso_pref in ('LPC', 'LPE', 'LPG', 'LPI', 'LPS', 'LPA'):
            if raw_name.startswith(lyso_pref):
                ck = lyso_pref
                break
    
    # Acyl chains expected from proposed candidate structure
    chains_expected = dossier.get('chains_expected') or extract_candidate_chains(candidate) or []
    
    # Chains actually detected in fragmentation
    explained_raw = dossier.get('explained_chains', []) or []
    verified_chain_keys = set()
    for item in explained_raw:
        if isinstance(item, dict):
            ch = item.get('chain') or item.get('key')
            if ch:
                verified_chain_keys.add(str(ch).strip())
        elif isinstance(item, str):
            verified_chain_keys.add(item.strip())
            
    num_chains = len(chains_expected)
    
    # Compute total carbon and total double bonds, prefixes, and modifications
    total_c = 0
    total_db = 0
    prefix_types = set()
    chain_mods = []
    for ch in chains_expected:
        p, c, db = parse_chain_string(ch)
        total_c += c
        total_db += db
        if p:
            prefix_types.add(p)
        mod_m = re.search(r'\d+:\d+([A-Za-z+]+)', str(ch))
        if mod_m:
            chain_mods.append(mod_m.group(1).strip())
            
    # Fallback to candidate name or key_id if no mods found from chains (e.g. species-level precursor)
    if not chain_mods:
        for s in (candidate.get('class_keyID', ''), raw_name):
            if s:
                m_single = re.search(r'\((?:[OP]-|[dtm])?\d+:\d+([A-Za-z+]+)\)', s)
                if m_single:
                    chain_mods.append(m_single.group(1).strip())
                    break

    # Extract total sum tag if available
    prefix_tag = ""
    if 'P-' in prefix_types:
        prefix_tag = "P-"
    elif 'O-' in prefix_types:
        prefix_tag = "O-"
    elif 't' in prefix_types:
        prefix_tag = "t"
    elif 'd' in prefix_types:
        prefix_tag = "d"
    elif 'm' in prefix_types:
        prefix_tag = "m"

    mod_tag = "".join(sorted(chain_mods))

    # Preserve authentic LipidSearch manual Grade
    orig_grade = candidate.get('grade') or dossier.get('grade') or 'D'
    if not orig_grade.startswith('Grade '):
        orig_grade = f"Grade {orig_grade}"
    grade = orig_grade

    # According to LipidSearch 5.0 Manual Page 28:
    # - Grade C / D: Markush structure (Sum composition, e.g. PC(22:5CHO), PE(29:9COOH))
    # - Grade A / B: Block structure (Molecular species with verified chains, e.g. PG(P-23:4_22:6), PE(2:0_22:6))
    is_block_grade = orig_grade in ('Grade A', 'A', 'Grade B', 'B')

    # Reconstruct multi-chains (Diacyl, MLCL, CL, TG) from verified chain fragments if only sum was given
    DIACYL_CLASSES = {'PC', 'PE', 'PG', 'PS', 'PI', 'PA', 'LBPA', 'BMP', 'DG', 'MGDG', 'DGDG', 'SQDG', 'LNAPE', 'LNAPS'}
    is_diacyl_candidate = ck in DIACYL_CLASSES or any(ck.startswith(c) for c in DIACYL_CLASSES)
    
    # Determine target number of acyl chains
    if ck in ('MLCL', 'LCL'):
        target_chains = 3
    elif ck in ('CL', 'LipidA'):
        target_chains = 4
    elif ck in ('TG', 'EtherTG', 'OxTG', 'ADGGA') or ck.endswith('TG'):
        target_chains = 3
    elif is_diacyl_candidate:
        target_chains = 2
    else:
        target_chains = num_chains

    is_multichain = target_chains >= 2
    if is_multichain and len(chains_expected) < target_chains and is_block_grade:
        matched_list = candidate.get('details', {}).get('matched', []) if candidate.get('details') else []
        if not matched_list and 'matched_details' in candidate:
            matched_list = candidate.get('matched_details', [])
        for m in matched_list:
            pkey = str(m.get('product_key', ''))
            obs_mz = float(m.get('theoretical_mz') or m.get('observed_mz') or 0.0)
            if abs(obs_mz - 327.2330) <= 0.03 or ('R2-H' in pkey and 'CO2' not in pkey and abs(obs_mz - 327.233) <= 0.05) or abs(obs_mz - 283.2426) <= 0.03:
                verified_chain_keys.add('22:6')
            elif abs(obs_mz - 255.2330) <= 0.03:
                verified_chain_keys.add('16:0')
            elif abs(obs_mz - 283.2643) <= 0.03 and 'CO2' not in pkey:
                verified_chain_keys.add('18:0')
            elif abs(obs_mz - 281.2486) <= 0.03:
                verified_chain_keys.add('18:1')
            elif abs(obs_mz - 279.2330) <= 0.03:
                verified_chain_keys.add('18:2')
            elif abs(obs_mz - 303.2330) <= 0.03:
                verified_chain_keys.add('20:4')
            elif abs(obs_mz - 301.2173) <= 0.03:
                verified_chain_keys.add('20:5')

        # Also pull from dossier explained_chains (preserving list for duplicate chains like 16:0 + 16:0)
        v_chain_list = list(verified_chain_keys)
        for item in explained_raw:
            ch_str = item.get('chain') if isinstance(item, dict) else str(item)
            if ch_str:
                _, c_e, _ = parse_chain_string(str(ch_str))
                if c_e > 0:
                    v_chain_list.append(str(ch_str).strip())
                    verified_chain_keys.add(str(ch_str).strip())

        if v_chain_list:
            # If we need target_chains, and have verified chains, deduce remaining:
            known_c = 0
            known_db = 0
            known_prefixes = set()
            used_chains = []
            
            # Sort known chains
            for ch in sorted(v_chain_list, key=lambda x: parse_chain_string(x)[1], reverse=True):
                p_k, c_k, db_k = parse_chain_string(ch)
                if known_c + c_k <= total_c and len(used_chains) < target_chains - 1:
                    known_c += c_k
                    known_db += db_k
                    if p_k:
                        known_prefixes.add(p_k)
                    used_chains.append(ch)

            # If target_chains - len(used_chains) == 1, deduce the final chain
            if len(used_chains) == target_chains - 1 and known_c < total_c:
                c_rem = total_c - known_c
                db_rem = max(0, total_db - known_db)
                p_rem = prefix_tag if not known_prefixes else ""
                rem_ch = f"{p_rem}{c_rem}:{db_rem}"
                chains_expected = [rem_ch] + used_chains
                num_chains = len(chains_expected)

    # Ghost / penalty check or Grade D unconfirmed:
    if adduct_penalty or charge_conflict or orig_grade in ('Grade D', 'D'):
        id_level = "PrecursorOnly"
        grade = orig_grade  # Preserve strict LipidSearch manual Grade
        reported_name = f"{ck}({prefix_tag}{total_c}:{total_db}{mod_tag})" if total_c > 0 else raw_name
        return reported_name, id_level, grade, {
            'total_c': total_c, 'total_db': total_db, 'verified_chains': list(verified_chain_keys),
            'proposed_molecular_name': raw_name, 'chains_expected': chains_expected
        }

    # Grade C check: in LipidSearch 5.0 (Page 28), Grade C outputs Markush structure (SpeciesLevel sum composition)
    if orig_grade in ('Grade C', 'C') or (tier == 4 and not is_block_grade):
        id_level = "SpeciesLevel"
        grade = orig_grade  # Preserve strict LipidSearch manual Grade
        reported_name = f"{ck}({prefix_tag}{total_c}:{total_db}{mod_tag})" if total_c > 0 else raw_name
        return reported_name, id_level, grade, {
            'total_c': total_c, 'total_db': total_db, 'verified_chains': list(verified_chain_keys),
            'proposed_molecular_name': raw_name, 'chains_expected': chains_expected
        }

    # -------------------------------------------------------------------------
    # Grade A & Grade B: Block structure (Molecular Species Level with chains)
    # According to LipidSearch 5.0 Manual Page 28:
    #   "A, B: Block structure, 即具体的结构式"
    #   "C, D: Markush structure, 即用R表示取代基的结构式类型"
    # -------------------------------------------------------------------------

    # -------------------------------------------------------------------------
    # Family 1: Sphingolipids (Cer, SM, HexCer, Gangliosides, Sulfatides, etc.)
    # -------------------------------------------------------------------------
    is_sphingo = ck in (
        'Cer', 'SM', 'HexCer', 'Hex2Cer', 'Hex3Cer', 'Sulfatides', 'SHexCer',
        'Gangliosides', 'GM3', 'GM2', 'GM1', 'GD1a', 'GD1b', 'Phosphoceramides', 'CerPE', 'SPB'
    ) or ck.startswith(('Cer', 'SM', 'HexCer', 'Gang', 'Sulf', 'GM', 'GD'))
    
    if is_sphingo:
        has_lcb = bool(dossier.get('has_lcb', False))
        has_acyl = bool(dossier.get('has_acyl', False)) or len(verified_chain_keys) >= 2 or orig_grade in ('Grade A', 'A')
        
        if has_lcb and has_acyl and mb_closed and tier in (1, 2):
            has_sn_regio = (tier == 1 and float(dossier.get('sn2_bonus', 0.0) or 0.0) > 0.0)
            id_level = "PositionLevel" if has_sn_regio else "MolecularSpeciesLevel"
        else:
            id_level = "MolecularSpeciesLevel"
            
        lcb_str = next((ch for ch in chains_expected if ch.startswith(('d', 't'))), chains_expected[0] if chains_expected else "")
        fa_str = next((ch for ch in chains_expected if not ch.startswith(('d', 't'))), chains_expected[1] if len(chains_expected) > 1 else "")
        if lcb_str and fa_str:
            reported_name = f"{ck}({lcb_str}_{fa_str})"
        elif chains_expected:
            reported_name = f"{ck}({'_'.join(chains_expected)})"
        else:
            reported_name = f"{ck}({prefix_tag}{total_c}:{total_db}{mod_tag})"
            
        return reported_name, id_level, grade, {
            'total_c': total_c, 'total_db': total_db, 'verified_chains': list(verified_chain_keys),
            'proposed_molecular_name': raw_name, 'chains_expected': chains_expected
        }

    # -------------------------------------------------------------------------
    # Family 2: Single-Chain Lipids (Lyso-PL: LPC, LPE, LPG; MG; FA; CAR; CE)
    # -------------------------------------------------------------------------
    is_lyso = (
        ck.startswith('L') or ck in LYSO_BACKBONE_DELTA_NEG
    ) and ck not in ('LBPA', 'BMP', 'LNAPE', 'LNAPS', 'LipidA')
    is_single = ((num_chains == 1 and not is_diacyl_candidate) or is_lyso or ck in ('FA', 'OxFA', 'CAR', 'MG', 'MAG', 'CE')) and ck not in ('LBPA', 'BMP', 'LNAPE', 'LNAPS', 'LipidA')
    
    if is_single:
        single_chain_str = chains_expected[0] if chains_expected else f"{total_c}:{total_db}"
        id_level = "MolecularSpeciesLevel"
        reported_name = f"{ck}({single_chain_str})"
            
        return reported_name, id_level, grade, {
            'total_c': total_c, 'total_db': total_db, 'verified_chains': list(verified_chain_keys),
            'proposed_molecular_name': raw_name, 'chains_expected': chains_expected
        }

    # -------------------------------------------------------------------------
    # Family 3: Triacylglycerol & 3-Chain Lipids (TG, MLCL, ADGGA, etc.)
    # -------------------------------------------------------------------------
    is_tg = ck in ('TG', 'EtherTG', 'OxTG') or ck.endswith('TG') or num_chains == 3
    if is_tg and num_chains == 3:
        tg_chains_confirmed = (len(verified_chain_keys) >= 2 or (is_block_grade and len(verified_chain_keys) >= 1))
        if tg_chains_confirmed and chains_expected:
            id_level = "MolecularSpeciesLevel"
            reported_name = f"{ck}({'_'.join(chains_expected)})"
        else:
            id_level = "SpeciesLevel"
            reported_name = f"{ck}({prefix_tag}{total_c}:{total_db}{mod_tag})"
            
        return reported_name, id_level, grade, {
            'total_c': total_c, 'total_db': total_db, 'verified_chains': list(verified_chain_keys),
            'proposed_molecular_name': raw_name, 'chains_expected': chains_expected
        }

    # -------------------------------------------------------------------------
    # Family 4: Cardiolipin & 4-Chain Lipids (CL, LipidA, 4 chains)
    # -------------------------------------------------------------------------
    if ck in ('CL', 'LipidA') or num_chains == 4:
        cl_chains_confirmed = (len(verified_chain_keys) >= 2 or (is_block_grade and len(verified_chain_keys) >= 1))
        if cl_chains_confirmed and chains_expected:
            id_level = "MolecularSpeciesLevel"
            reported_name = f"{ck}({'_'.join(chains_expected)})"
        else:
            id_level = "SpeciesLevel"
            reported_name = f"{ck}({prefix_tag}{total_c}:{total_db}{mod_tag})"
            
        return reported_name, id_level, grade, {
            'total_c': total_c, 'total_db': total_db, 'verified_chains': list(verified_chain_keys),
            'proposed_molecular_name': raw_name, 'chains_expected': chains_expected
        }

    # -------------------------------------------------------------------------
    # Family 5: Diacyl Lipids (Diacyl Phospholipids: PC, PE, PG, PS, PI, PA; DG; Glycolipids: MGDG, DGDG, SQDG; LBPA)
    # -------------------------------------------------------------------------
    all_2_verified = len(verified_chain_keys) >= 2 and mb_closed and tier in (1, 2)
    has_sn_regio = (all_2_verified and tier == 1 and float(dossier.get('sn2_bonus', 0.0) or 0.0) > 0.0)
    chains_confirmed = (all_2_verified or (is_block_grade and len(verified_chain_keys) >= 1 and len(chains_expected) >= 2))
    
    if has_sn_regio:
        id_level = "PositionLevel"
        reported_name = f"{ck}({'_'.join(chains_expected)})" if chains_expected else f"{ck}({prefix_tag}{total_c}:{total_db}{mod_tag})"
    elif chains_expected and chains_confirmed:
        id_level = "MolecularSpeciesLevel"
        reported_name = f"{ck}({'_'.join(chains_expected)})"
    else:
        id_level = "SpeciesLevel"
        reported_name = f"{ck}({prefix_tag}{total_c}:{total_db}{mod_tag})"
        
    return reported_name, id_level, grade, {
        'total_c': total_c, 'total_db': total_db, 'verified_chains': list(verified_chain_keys),
        'proposed_molecular_name': raw_name, 'chains_expected': chains_expected
    }
