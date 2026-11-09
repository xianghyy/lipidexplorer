"""Compare Python MSP containers to actual MS-DIAL .pai2 oracle records."""
from __future__ import annotations
import argparse
from collections import Counter
import json
from pathlib import Path
import sys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--features', type=Path, required=True, help='Full precision single-file oracle JSON')
    parser.add_argument('--stored', type=Path, required=True, help='Oracle stored-mode JSON from .pai2')
    parser.add_argument('--msp', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args=parser.parse_args()
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    import numpy as np
    from LipidExplorer.dataprocess.align.msp_scoring import MspLibrary
    features=json.loads(args.features.read_text()); stored_rows=json.loads(args.stored.read_text())
    stored={x['peak_id']:x for x in stored_rows}
    if len(stored)!=len(stored_rows) or {x['peak_id'] for x in features}!=set(stored):
        raise SystemExit('Feature identities differ or stored PeakIDs are duplicated')
    library=MspLibrary.read(args.msp); errors=Counter(); examples=[]; annotated=0
    def expected(x):
        return (x['LibraryID'],x['Name'],float(np.float32(x['TotalScore'])),x['IsReferenceMatched'],x['IsAnnotationSuggested'])
    def actual(x):
        return (x.scan_id,x.name,x.total_score,x.reference_matched,x.annotation_suggested)
    for feature in features:
        row=stored[feature['peak_id']]
        known=[x for x in row['results'] if not x['IsUnknown']]
        match=library.annotate_query(feature['precursor_mz'],feature['isotope_weight_number'],[(p['mz'],p['intensity']) for p in feature['ms2']])
        fields=[]
        if (match is None)!=(not known): fields.append('presence')
        if match and known:
            annotated+=1
            if [actual(x) for x in match.container.candidates]!=[expected(x) for x in known]: fields.append('stored_top3')
            if actual(match)!=expected(row['representative']): fields.append('representative')
        errors.update(fields)
        if fields and len(examples)<12: examples.append({'peak_id':feature['peak_id'],'fields':fields})
    report={'features':len(features),'annotated':annotated,'differences':dict(errors),'examples':examples}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2));print(json.dumps(report))
    if errors: raise SystemExit(1)


if __name__=='__main__':
    main()
