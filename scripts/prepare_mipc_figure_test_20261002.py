#!/usr/bin/env python3
"""Transcribe labelled MIPC figure masses; digitized heights are approximate.

These are published MS2 figure reconstructions, not raw centroid spectra or
independent holdouts. Never replace a printed m/z with a theoretical mass.
"""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'LipidExplorer/docs/validation/library_path_closure_20261002'
PDF=ROOT/'LipidExplorer/docs/validation/library_sparse_paths_20261002/references/Ejsing2006.pdf'
URL='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf'

def main():
    # Relative heights manually read from the published y axes. Precision of
    # printed QqTOF masses is 0.01 Da; Orbitrap labels show four decimals.
    cases=[('A_QqTOF',1114.74,8.,25.,80,
        [(223.00,1.5),(241.01,4.5),(259.02,4.5),(403.07,13.5),
         (421.07,100.),(772.62,1.35),(790.63,.52),(1114.74,8.)]),
        ('B_Orbitrap',1114.7246,20.,8.,None,
        [(403.0643,45.),(421.0741,100.),(702.3442,5.5),
         (772.6194,58.),(790.6294,19.),(818.9307,11.5),(1114.7246,34.)])]
    records=[]
    for panel,pre,ptol,ftol,ce,peaks in cases:
        records.append(dict(id='Ejsing2006_MIPC_Fig4_'+panel,
            source='Original paper MS2 figure reconstruction',
            reference_name='MIPC t18:0/h26:0',reference_url=URL,
            expected_classes=['MIPC'],expected_subclasses=['MIPC'],expected_adduct='-H',
            expected_members=['t18:0','h26:0'],experimental=True,raw_spectrum=False,
            source_file_sha256=hashlib.sha256(PDF.read_bytes()).hexdigest(),
            source_page=381,source_panel='Figure 4'+panel[0],collision_energy_eV=ce,
            mass_origin='Printed observed m/z labels, unchanged',
            intensity_origin='Approximate relative heights read from printed y axes',
            limitations='Only labelled peaks; graph heights approximate, no raw file. Development reference, not holdout. Fig4B precursor is about -12.7ppm from composition, requiring 20ppm precursor tolerance; Fig4A printed two-decimal products require 25ppm product tolerance.',
            payload=dict(precursor_mz=pre,polarity='negative',ms2=[dict(mz=m,intensity=i) for m,i in peaks],
                precursor_tol_ppm=ptol,product_tol_ppm=ftol,product_threshold=0.,top_n=10)))
    for out in ['published_mipc']:
        p=F/out;p.mkdir(exist_ok=True)
        (p/'experimental_dataset.json').write_text(json.dumps(records,ensure_ascii=False,indent=2))
    # Same Figure 4B with the routine strict tolerance: expected limitation,
    # not an independent additional experimental spectrum.
    p=F/'mipc_strict8_control';p.mkdir(exist_ok=True)
    b=json.loads(json.dumps(records[1]));b['id']+='__strict8_control'
    b['source']='Same published figure; strict-tolerance program control'
    b['experimental']=False;b['derived_from_experimental_figure']=True
    b['payload']['precursor_tol_ppm']=8.
    (p/'experimental_dataset.json').write_text(json.dumps([b],indent=2))
    print('Prepared two figure reconstructions and one strict-tolerance control')

if __name__=='__main__':main()
