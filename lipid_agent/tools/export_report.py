from pathlib import Path

def export_report(service,run_id,path):
 result=service.get_result(run_id); evidence=service.get_evidence(run_id)
 top=(result.get('results') or [])[:5]
 html=['<!doctype html><meta charset="utf-8"><title>Lipidagent report</title>',f'<h1>{run_id}</h1>',f'<p>Record: {evidence.get("record_id")}</p>','<table border="1"><tr><th>Rank</th><th>Name</th><th>Adduct</th><th>Score</th><th>Grade</th></tr>']
 html += [f'<tr><td>{c.get("rank")}</td><td>{c.get("name")}</td><td>{c.get("adduct")}</td><td>{c.get("final_score")}</td><td>{c.get("grade")}</td></tr>' for c in top]
 html += ['</table>','<p>Claims requiring additional evidence: sn position and double-bond position.</p>']
 p=Path(path); p.parent.mkdir(parents=True,exist_ok=True); p.write_text('\n'.join(html),encoding='utf-8'); return {'path':str(p),'run_id':run_id}
