#!/usr/bin/env python3
"""Extract a published aggregate spectrum, never invent or recalibrate peaks.

Table S2 reports common measured ion masses and species-specific means/SD
from three acquisitions. This is a summary spectrum, not an original scan.
Two tolerance settings interrogate the same evidence, not two independent
standards. Raw experimental masses below m/z 100 have up to 16 ppm errors.
"""
from pathlib import Path
import hashlib
import json
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from LipidExplorer.formula import parse_formula, ion_mz_from_neutral_mass
from audit_library_coverage import write_csv

F = ROOT / 'LipidExplorer/docs/validation/library_sparse_paths_20261002'
URL = 'https://doi.org/10.3390/metabo15100674'
SUPP_URL = 'https://mdpi-res.com/d_attachment/metabolites/metabolites-15-00674/article_deploy/metabolites-15-00674-s001.zip'


def main():
    txt = (F / 'references/sterols2025_supp.txt').read_text()
    section = txt.split('Table S2.', 1)[1].split('Table S3.', 1)[0]
    rows = []
    for line in section.splitlines():
        m = re.search(r'\b(C\d+H\d+)\s+([\d.]+)\s+(-?\d+)\s+(.*)', line)
        if not m:
            continue
        cells = re.findall(r'\d+(?:\.\d+)?\s*±\s*\d+(?:\.\d+)?|/', m[4])
        assert len(cells) == 8, line
        if cells[4] == '/':
            continue
        intensity, sd = map(float, re.split(r'\s*±\s*', cells[4]))
        rows.append(dict(formula=m[1], observed_mz=float(m[2]),
                         reported_accuracy_ppm=int(m[3]),
                         relative_intensity_mean=intensity, relative_intensity_sd=sd))
    assert len(rows) == 51
    precursor = next(r for r in rows if r['formula'] == 'C27H47')
    (F / 'references/cholestanol_table_s2.json').write_text(json.dumps(rows, indent=2))
    product_checks = []
    for r in rows:
        theory = ion_mz_from_neutral_mass(parse_formula(r['formula']).exact_mass(), 1)
        ppm = (r['observed_mz']-theory)/theory*1e6
        product_checks.append(dict(**r, theoretical_mz=theory, calculated_error_ppm=ppm,
            is_precursor=r == precursor, within_8ppm=abs(ppm) <= 8, within_20ppm=abs(ppm) <= 20))
    write_csv(F / 'references/cholestanol_table_s2_mass_check.csv', product_checks)
    assert max(abs(r['calculated_error_ppm']) for r in product_checks) < 20
    source_pdf = F / 'references/sterols2025_supp/metabolites-3855604-supplementary.pdf'
    for ppm in (8, 20):
        folder = F / f'published_cholestanol_{ppm}ppm'
        folder.mkdir(exist_ok=True)
        sample = dict(id='Cholestanol_TableS2', source='Published aggregate experimental MS2',
            source_kind='Published table: experimental m/z and mean intensities of three acquisitions; not original raw scans',
            reference_name='Cholestanol (5alpha-cholestan-3beta-ol)', reference_url=URL,
            source_supplement_url=SUPP_URL, source_table='Table S2, cholestanol column (fifth compound)',
            source_file_sha256=hashlib.sha256(source_pdf.read_bytes()).hexdigest(),
            expected_classes=['Dihydrocholesterol'], expected_subclasses=['sterol'],
            expected_adduct='+H-H2O', instrument='Thermo Q Exactive', ionization='APCI positive',
            fragmentation='HCD', collision_energy='NCE 30', resolution='35000 at m/z 200',
            precision_note='Source reports up to 16 ppm errors below m/z 100. Measured m/z unchanged. The 8 and 20 ppm runs use the same spectrum.',
            payload=dict(precursor_mz=precursor['observed_mz'], polarity='positive',
                ms2=[dict(mz=r['observed_mz'], intensity=r['relative_intensity_mean']) for r in rows],
                precursor_tol_ppm=8., product_tol_ppm=float(ppm), product_threshold=0., top_n=10))
        (folder / 'experimental_dataset.json').write_text(json.dumps([sample], ensure_ascii=False, indent=2))
    print(json.dumps(dict(table_rows=len(rows), product_ions=len(rows)-1,
        products_within_8ppm=sum(r['within_8ppm'] for r in product_checks if not r['is_precursor']),
        products_within_20ppm=sum(r['within_20ppm'] for r in product_checks if not r['is_precursor']),
        maximum_absolute_mass_error_ppm=max(abs(r['calculated_error_ppm']) for r in product_checks)), indent=2))


if __name__ == '__main__':
    main()
