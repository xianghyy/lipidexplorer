import sys
import os
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE_DIR))
sys.path.insert(0, str(BASE_DIR / 'Lipidagent'))

from lipid_agent.analysis.lipid_hierarchy import resolve_candidate_nomenclature
import lipid_agent.analysis.universal_arbitrator as ua

print("Universal Arbitrator loaded successfully!")

# Test 1: PG with 1 chain verified (22:6), total P-45:10
cand_pg = {
    'class_key': 'PG',
    'name': 'PG(P-45:10)',
    'class_keyID': 'PG(P-45:10)',
    'grade': 'Grade B',
    'details': {
        'matched': [
            {'product_key': 'R2-H', 'observed_mz': 327.2331, 'theoretical_mz': 327.2330},
            {'product_key': 'PO3_lv3', 'observed_mz': 78.9591, 'theoretical_mz': 78.9591}
        ]
    }
}
dos_pg = {
    'class_key': 'PG',
    'evidence_tier': 2,
    'mass_balance_closed': True,
    'explained_chains': [{'chain': '22:6'}],
    'grade': 'Grade B'
}
rep_name, id_level, grade, meta = resolve_candidate_nomenclature(cand_pg, dos_pg)
print(f"PG Test -> rep_name: {rep_name}, id_level: {id_level}, grade: {grade}")

# Test 2: MLCL with 2 chains verified (16:0, 16:0), total O-48:5
cand_mlcl = {
    'class_key': 'MLCL',
    'name': 'MLCL(O-48:5)',
    'class_keyID': 'MLCL(O-48:5)',
    'grade': 'Grade B',
    'details': {
        'matched': [
            {'product_key': 'R1-H', 'observed_mz': 255.2331, 'theoretical_mz': 255.2330},
            {'product_key': 'R2-H', 'observed_mz': 255.2331, 'theoretical_mz': 255.2330}
        ]
    }
}
dos_mlcl = {
    'class_key': 'MLCL',
    'evidence_tier': 2,
    'mass_balance_closed': True,
    'explained_chains': [{'chain': '16:0'}, {'chain': '16:0'}],
    'grade': 'Grade B'
}
rep_name, id_level, grade, meta = resolve_candidate_nomenclature(cand_mlcl, dos_mlcl)
print(f"MLCL Test -> rep_name: {rep_name}, id_level: {id_level}, grade: {grade}")

# Test 3: PC with NO verified chains (only 184 headgroup)
cand_pc = {
    'class_key': 'PC',
    'name': 'PC(16:0_18:1)',
    'class_keyID': 'PC(16:0_18:1)',
    'grade': 'Grade C',
    'details': {
        'matched': [
            {'product_key': 'Headgroup_184', 'observed_mz': 184.0739, 'theoretical_mz': 184.0739}
        ]
    }
}
dos_pc = {
    'class_key': 'PC',
    'evidence_tier': 3,
    'has_headgroup': True,
    'mass_balance_closed': True,
    'explained_chains': [],
    'grade': 'Grade C'
}
rep_name, id_level, grade, meta = resolve_candidate_nomenclature(cand_pc, dos_pc)
print(f"PC Test (No chains) -> rep_name: {rep_name}, id_level: {id_level}, grade: {grade}")

# Test Continuous Scoring Function
peaks_pc = [[184.0739, 10000.0], [520.3, 200.0]]
d_pc = {
    'class_key': 'PC',
    'evidence_tier': 2,
    'has_headgroup': True,
    'mass_balance_closed': True,
    'explained_intensity_fraction': 0.75,
    'adduct': '+H',
    'delta_ppm': 1.2
}
d_hexcer = {
    'class_key': 'HexCer',
    'evidence_tier': 1,
    'has_headgroup': False,
    'mass_balance_closed': True,
    'explained_intensity_fraction': 0.03,
    'adduct': '+H',
    'delta_ppm': 3.5
}
score_pc = ua.compute_continuous_arbitration_score(d_pc, 'positive', 760.585, peaks_pc) if hasattr(ua, 'compute_continuous_arbitration_score') else 0
print(f"Testing formula: PC vs HexCer...")

payload_pc = {
    'precursor_mz': 760.585,
    'polarity': 'positive',
    'charge': 1,
    'peaks': [[184.0739, 10000.0], [520.3, 100.0]]
}
results_pc = [
    {
        'class_key': 'HexCer',
        'name': 'HexCer(d18:1_16:0)',
        'class_keyID': 'HexCer(d18:1_16:0)',
        'formula': 'C40H79NO8',
        'adduct': '+H',
        'score': 0.12,
        'details': {'matched': [{'product_key': 'LCB', 'observed_mz': 520.3, 'theoretical_mz': 520.3}]}
    },
    {
        'class_key': 'PC',
        'name': 'PC(16:0_18:1)',
        'class_keyID': 'PC(16:0_18:1)',
        'formula': 'C42H82NO8P',
        'adduct': '+H',
        'score': 0.10,
        'details': {'matched': [{'product_key': 'Headgroup_184', 'observed_mz': 184.0739, 'theoretical_mz': 184.0739}]}
    },
    {
        'class_key': 'PC',
        'name': 'PC(18:0_16:1)',
        'class_keyID': 'PC(18:0_16:1)',
        'formula': 'C42H82NO8P',
        'adduct': '+H',
        'score': 0.10,
        'details': {'matched': [{'product_key': 'Headgroup_184', 'observed_mz': 184.0739, 'theoretical_mz': 184.0739}]}
    }
]

reranked, dossiers = ua.arbitrate_open_candidate_list(results_pc, payload_pc)
print(f"Top 1 Candidate after arbitration: {reranked[0].get('name')} (reported: {reranked[0].get('reported_name')}), is_tie={reranked[0].get('is_tie')}")
print(f"Total returned candidates: {len(reranked)}")
for idx, r in enumerate(reranked):
    print(f"  Rank {idx+1}: {r.get('name')} (reported: {r.get('reported_name')}), is_tie={r.get('is_tie')}, co_rank={r.get('co_rank')}")
