import sys
import glob
import json
import os
from multiprocessing import Pool

sys.path.insert(0, '/data/hyxiang/software/dataprosess')
from lipid_agent.analysis.physical_evidence_core import parse_chain_string

def process_file(fpath):
    updated = 0
    total = 0
    tmp_path = fpath + '.tmp'
    try:
        with open(fpath, 'r', encoding='utf-8') as fin, open(tmp_path, 'w', encoding='utf-8') as fout:
            for line in fin:
                total += 1
                rec = json.loads(line)
                chains = rec.get('chains', [])
                if chains:
                    tot_c = 0
                    tot_u = 0
                    for ch in chains:
                        _, c, u = parse_chain_string(str(ch))
                        tot_c += c
                        tot_u += u
                    old_c = rec.get('total_c')
                    old_u = rec.get('total_u')
                    if old_c != tot_c or old_u != tot_u:
                        rec['total_c'] = tot_c
                        rec['total_u'] = tot_u
                        updated += 1
                fout.write(json.dumps(rec, ensure_ascii=False) + '\n')
        os.replace(tmp_path, fpath)
        return (fpath, total, updated, None)
    except Exception as e:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        return (fpath, total, updated, str(e))

def main():
    patterns = [
        "/data/hyxiang/software/graph/synthetic_*balanced*/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_*balanced*/test*/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_multi_expansion_gaussian_700k/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_multi_expansion_gaussian_700k/test*/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_supplement_29_rules/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_supplement_29_rules/test*/*.gt.jsonl"
    ]
    files = set()
    for p in patterns:
        files.update(glob.glob(p))
    file_list = sorted(list(files))
    print(f"Found {len(file_list)} .gt.jsonl files to audit & repair.")

    with Pool(processes=32) as pool:
        results = pool.map(process_file, file_list)

    total_records = sum(r[1] for r in results)
    total_repaired = sum(r[2] for r in results)
    errors = [r for r in results if r[3] is not None]

    print("\n--- Repair Summary ---")
    print(f"Total files processed: {len(results)}")
    print(f"Total records audited: {total_records:,}")
    print(f"Total records repaired: {total_repaired:,} ({(total_repaired/max(1, total_records))*100:.2f}%)")
    if errors:
        print(f"Errors encountered in {len(errors)} files:")
        for e in errors[:5]:
            print(f"  {e[0]}: {e[3]}")
    else:
        print("All files processed successfully with zero errors!")

if __name__ == '__main__':
    main()
