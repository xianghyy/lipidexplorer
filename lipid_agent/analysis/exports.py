"""Full exports are background work and never enter an LLM response."""
from __future__ import annotations
import csv
import html
import json
from pathlib import Path
import shutil
import zipfile
import time
from .store import identifier, encode

def write_csv(path, rows, fieldnames=None):
    if not rows: return
    keys = fieldnames or list(dict.fromkeys(k for row in rows for k in row))
    with open(path, "w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, delimiter=",", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: encode(v) if isinstance(v, (dict, list)) else v for k, v in row.items()})

def execute_export(service, job):
    from .worker import check_cancel
    request = job["request"]
    formats = request["formats"]
    store = service.store
    directory = store.directory(job["job_id"]) / "exports"
    directory.mkdir(parents=True, exist_ok=True)
    
    result_rows = service.list_results(job["project_id"])["results"]
    if request.get("result_id"):
        result_rows = [r for r in result_rows if r["result_id"] == request["result_id"]]
    
    feature_ids = None
    if request.get("query_id"):
        with store.connection() as db:
            saved = db.execute("SELECT request FROM queries WHERE id=?", (request["query_id"],)).fetchone()
        query = json.loads(saved[0])
        query["offset"] = 0
        query["limit"] = 100
        feature_ids = set()
        while True:
            page = service.query_results(query)
            feature_ids.update(r["feature_id"] for r in page["rows"])
            if page["next_offset"] is None:
                break
            query["offset"] = page["next_offset"]

    all_features = []
    candidates = []
    spectra = []
    packages = []
    
    for i, r in enumerate(result_rows):
        check_cancel(store, job["job_id"])
        package = service.package(r["result_id"], job["project_id"])
        packages.append(package)
        selected = [f for f in package["features"] if feature_ids is None or f["feature_id"] in feature_ids]
        ids = {f["feature_id"] for f in selected}
        all_features.extend(selected)
        candidates.extend(c for c in package.get("candidates", []) if c["feature_id"] in ids)
        spectra.extend(s for s in package.get("spectra", []) if s.get("feature_id") in ids)
        store.update(job["job_id"], state="rendering", progress={"completed": i + 1, "total": len(result_rows)})

    # Map candidates and spectra by feature_id
    cand_by_fid = {}
    for c in candidates:
        fid = c.get("feature_id")
        if fid and (fid not in cand_by_fid or c.get("rank", 99) < cand_by_fid[fid].get("rank", 99)):
            cand_by_fid[fid] = c

    spec_by_fid = {}
    for s in spectra:
        fid = s.get("feature_id")
        if fid and (fid not in spec_by_fid or s.get("is_primary")):
            spec_by_fid[fid] = s

    enriched_features = []
    classes_set = set()
    adducts_set = set()
    grade_counts = {"A": 0, "B": 0, "C": 0, "D": 0}
    identified_count = 0

    for f in all_features:
        fid = f.get("feature_id")
        c = cand_by_fid.get(fid)
        spec = spec_by_fid.get(fid)

        peaks = spec.get("peaks", []) if spec else []
        ms2_str = "; ".join(f"{round(p['mz'], 4)}:{round(p['intensity'], 1)}" for p in peaks) if peaks else ""
        ms2_count = len(peaks)

        is_id = f.get("status") == "candidate" and (f.get("top_name") or c)
        status_str = "已鉴定" if is_id else ("无 MS2" if f.get("status") == "no_ms2" else "无候选")
        if is_id:
            identified_count += 1

        cand_name = c.get("name") if c else (f.get("top_name") or "")
        cls_name = c.get("class_key") if c else (f.get("class_key") or "")
        subclass_name = c.get("subclass_name") or c.get("subclass_key") if c else ""
        adduct_name = c.get("adduct") if c else (f.get("top_adduct") or "")
        formula_str = c.get("formula") if c else ""
        grade_str = c.get("grade") if c else ""
        if grade_str in grade_counts:
            grade_counts[grade_str] += 1

        score_val = round(c.get("score"), 4) if c and c.get("score") is not None else (round(f["score"], 4) if f.get("score") is not None else "")
        matched_ions_str = f"{c.get('matched_ions')}/{c.get('total_theoretical_ions')}" if c and c.get('matched_ions') is not None else ""

        if cls_name: classes_set.add(cls_name)
        if adduct_name: adducts_set.add(adduct_name)

        row = {
            "Peak_ID": f.get("peak_id", ""),
            "RT_min": round(f["rt"], 4) if f.get("rt") is not None else "",
            "Precursor_mz": round(f["precursor_mz"], 5) if f.get("precursor_mz") is not None else "",
            "Status": status_str,
            "Lipid_Name": cand_name,
            "Class": cls_name,
            "Subclass": subclass_name,
            "Adduct": adduct_name,
            "Formula": formula_str,
            "Grade": grade_str,
            "Score": score_val,
            "Matched_MS2_Ions": matched_ions_str,
            "Area": round(f["area"], 2) if f.get("area") is not None else "",
            "Height": round(f["height"], 2) if f.get("height") is not None else "",
            "Signal_to_Noise": round(f.get("signal_to_noise"), 2) if f.get("signal_to_noise") is not None else "",
            "MS2_Peak_Count": ms2_count,
            "MS2_Peaks": ms2_str
        }
        enriched_features.append(row)

    total_feats = len(enriched_features)
    identified_rate = round(identified_count / total_feats * 100, 1) if total_feats else 0
    sample_names = ", ".join(p.get("name", "") for p in packages) or "Lipidomics Sample"

    paths = []
    
    # 1. Always generate features.csv with MS2_Peaks as the last column
    p_csv = directory / "features.csv"
    csv_fieldnames = [
        "Peak_ID", "RT_min", "Precursor_mz", "Status", "Lipid_Name", "Class",
        "Subclass", "Adduct", "Formula", "Grade", "Score", "Matched_MS2_Ions",
        "Area", "Height", "Signal_to_Noise", "MS2_Peaks"
    ]
    write_csv(p_csv, enriched_features, csv_fieldnames)
    paths.append(p_csv)

    # 2. Always generate report.html with complete interactive filtering and MS2 list in the last column
    classes_sorted = sorted(classes_set)
    adducts_sorted = sorted(adducts_set)
    json_data = json.dumps(enriched_features, ensure_ascii=False)
    timestamp_str = time.strftime('%Y-%m-%d %H:%M:%S')

    html_content = f"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>LipidExplorer 脂质组学鉴定与分析报告</title>
<style>
  :root {{
    --primary: #0d7f87;
    --primary-light: #e0f2f1;
    --primary-dark: #00565b;
    --bg: #f8fafc;
    --card-bg: #ffffff;
    --text: #1e293b;
    --text-muted: #64748b;
    --border: #e2e8f0;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "PingFang SC", "Microsoft YaHei", sans-serif;
    background: var(--bg);
    color: var(--text);
    margin: 0;
    padding: 24px 32px;
    font-size: 13px;
    line-height: 1.5;
  }}
  .header {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    border-bottom: 2px solid var(--border);
    padding-bottom: 16px;
    margin-bottom: 20px;
  }}
  .header-left h1 {{
    margin: 0 0 6px 0;
    font-size: 22px;
    color: var(--primary);
    font-weight: 700;
  }}
  .header-left .meta {{
    color: var(--text-muted);
    font-size: 12px;
  }}
  .header-right {{
    display: flex;
    gap: 10px;
    align-items: center;
  }}
  .btn-action {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
    padding: 7px 14px;
    background: #ffffff;
    border: 1px solid var(--border);
    border-radius: 6px;
    color: var(--text);
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
    text-decoration: none;
    transition: all 0.15s ease;
  }}
  .btn-action:hover {{
    background: var(--primary-light);
    border-color: var(--primary);
    color: var(--primary-dark);
  }}
  .cards {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
    gap: 14px;
    margin-bottom: 20px;
  }}
  .card {{
    background: var(--card-bg);
    padding: 14px 18px;
    border-radius: 8px;
    border: 1px solid var(--border);
    box-shadow: 0 1px 3px rgba(0,0,0,0.03);
  }}
  .card .label {{
    font-size: 11px;
    color: var(--text-muted);
    margin-bottom: 4px;
    text-transform: uppercase;
    letter-spacing: 0.5px;
    font-weight: 600;
  }}
  .card .val {{
    font-size: 22px;
    font-weight: 700;
    color: #0f172a;
  }}
  .grades-list {{
    display: flex;
    gap: 6px;
    margin-top: 6px;
    flex-wrap: wrap;
  }}
  .grade-badge {{
    display: inline-flex;
    align-items: center;
    justify-content: center;
    min-width: 22px;
    height: 20px;
    padding: 0 8px;
    font-size: 11px;
    font-weight: 700;
    border-radius: 4px;
  }}
  .grade-A {{ background: #ddf3e9; color: #197454; }}
  .grade-B {{ background: #e3effb; color: #366b9e; }}
  .grade-C {{ background: #fff2da; color: #9a742a; }}
  .grade-D {{ background: #f4e6e2; color: #9b5e50; }}
  .grade-none {{ background: #f1f5f9; color: #94a3b8; }}

  /* Filter toolbar */
  .filter-bar {{
    background: var(--card-bg);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 14px 16px;
    margin-bottom: 16px;
    box-shadow: 0 1px 3px rgba(0,0,0,0.03);
    display: flex;
    flex-direction: column;
    gap: 12px;
  }}
  .filter-controls-row {{
    display: flex;
    gap: 10px;
    align-items: center;
    flex-wrap: wrap;
  }}
  .search-wrap {{
    flex: 1;
    min-width: 240px;
    position: relative;
  }}
  .search-wrap input {{
    width: 100%;
    padding: 7px 12px;
    border: 1px solid var(--border);
    border-radius: 6px;
    font-size: 13px;
    outline: none;
  }}
  .search-wrap input:focus {{
    border-color: var(--primary);
    box-shadow: 0 0 0 2px rgba(13,127,135,0.15);
  }}
  .filter-select {{
    padding: 7px 10px;
    border: 1px solid var(--border);
    border-radius: 6px;
    background: #ffffff;
    font-size: 12px;
    color: var(--text);
    outline: none;
    cursor: pointer;
  }}
  .filter-select:focus {{
    border-color: var(--primary);
  }}
  .btn-reset {{
    padding: 7px 14px;
    background: #f1f5f9;
    border: 1px solid var(--border);
    border-radius: 6px;
    font-size: 12px;
    color: var(--text-muted);
    cursor: pointer;
    font-weight: 600;
  }}
  .btn-reset:hover {{
    background: #e2e8f0;
    color: var(--text);
  }}
  .filter-info-row {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    font-size: 12px;
    color: var(--text-muted);
    border-top: 1px solid var(--border);
    padding-top: 10px;
  }}
  .page-controls {{
    display: flex;
    align-items: center;
    gap: 8px;
  }}
  .page-btn {{
    padding: 4px 10px;
    border: 1px solid var(--border);
    background: #fff;
    border-radius: 4px;
    font-size: 11px;
    cursor: pointer;
    font-weight: 600;
  }}
  .page-btn:disabled {{
    opacity: 0.4;
    cursor: not-allowed;
  }}
  .page-btn:hover:not(:disabled) {{
    background: var(--primary-light);
    color: var(--primary-dark);
    border-color: var(--primary);
  }}

  /* Table styling */
  .table-box {{
    background: var(--card-bg);
    border: 1px solid var(--border);
    border-radius: 8px;
    overflow: auto;
    max-height: 68vh;
    box-shadow: 0 1px 3px rgba(0,0,0,0.03);
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    text-align: left;
    font-size: 12px;
  }}
  th {{
    background: #f8fafc;
    color: #475569;
    font-weight: 600;
    padding: 9px 10px;
    border-bottom: 1px solid var(--border);
    position: sticky;
    top: 0;
    z-index: 2;
    white-space: nowrap;
    cursor: pointer;
    user-select: none;
  }}
  th:hover {{
    background: #f1f5f9;
    color: var(--primary);
  }}
  td {{
    padding: 7px 10px;
    border-bottom: 1px solid #f1f5f9;
    white-space: nowrap;
  }}
  tr:hover td {{
    background: #f8fafc;
  }}
  .badge {{
    display: inline-block;
    padding: 2px 6px;
    font-size: 10px;
    border-radius: 4px;
    font-weight: 600;
  }}
  .st-cand {{ background: #ccfbf1; color: #0f766e; }}
  .st-noms2 {{ background: #f1f5f9; color: #64748b; }}
  .st-none {{ background: #fef3c7; color: #b45309; }}
  .font-mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; }}
  .text-center {{ text-align: center; }}
  .text-right {{ text-align: right; }}
  .empty-cell {{ color: #cbd5e1; }}
  
  /* MS2 peak column */
  .ms2-cell {{
    display: flex;
    align-items: center;
    gap: 6px;
    max-width: 340px;
  }}
  .ms2-count-badge {{
    display: inline-block;
    background: #e0f2fe;
    color: #0369a1;
    font-weight: 700;
    font-size: 10px;
    padding: 1px 5px;
    border-radius: 3px;
    flex-shrink: 0;
  }}
  .ms2-preview {{
    color: #475569;
    font-size: 11px;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
    cursor: pointer;
    border-bottom: 1px dashed #cbd5e1;
  }}
  .ms2-preview:hover {{
    color: var(--primary);
    border-color: var(--primary);
  }}
  
  /* Toast notification */
  .toast {{
    position: fixed;
    bottom: 24px;
    right: 32px;
    background: #0f172a;
    color: #fff;
    padding: 10px 18px;
    border-radius: 6px;
    font-size: 12px;
    font-weight: 600;
    box-shadow: 0 4px 12px rgba(0,0,0,0.15);
    opacity: 0;
    transform: translateY(10px);
    transition: all 0.2s ease;
    pointer-events: none;
    z-index: 100;
  }}
  .toast.show {{
    opacity: 1;
    transform: translateY(0);
  }}
  
  .footer {{
    margin-top: 16px;
    text-align: right;
    font-size: 11px;
    color: var(--text-muted);
  }}
</style>
</head>
<body>

  <div class="header">
    <div class="header-left">
      <h1>LipidExplorer 脂质组学鉴定与分析报告</h1>
      <div class="meta">样本: {sample_names} · 导出时间: {timestamp_str}</div>
    </div>
    <div class="header-right">
      <a href="features.csv" download="features.csv" class="btn-action">
        <svg width="14" height="14" viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="2"><path d="M10 2v10m-4-4 4 4 4-4M3 12v5h14v-5"/></svg>
        下载 features.csv
      </a>
    </div>
  </div>

  <div class="cards">
    <div class="card">
      <div class="label">总特征数 (Total Features)</div>
      <div class="val">{total_feats}</div>
    </div>
    <div class="card">
      <div class="label">已鉴定脂质 (Identified Lipids)</div>
      <div class="val">{identified_count} <small style="font-size: 13px; color: var(--primary); font-weight: normal;">({identified_rate}%)</small></div>
    </div>
    <div class="card">
      <div class="label">鉴定等级分布 (Grade Counts)</div>
      <div class="grades-list">
        <span class="grade-badge grade-A">A: {grade_counts['A']}</span>
        <span class="grade-badge grade-B">B: {grade_counts['B']}</span>
        <span class="grade-badge grade-C">C: {grade_counts['C']}</span>
        <span class="grade-badge grade-D">D: {grade_counts['D']}</span>
      </div>
    </div>
  </div>

  <div class="filter-bar">
    <div class="filter-controls-row">
      <div class="search-wrap">
        <input type="text" id="searchInput" placeholder="搜索脂质名称、类别、子类、分子式、加合物、Peak ID、m/z..." autofocus>
      </div>
      <select id="statusFilter" class="filter-select">
        <option value="">全部状态 (All Status)</option>
        <option value="已鉴定">已鉴定 (Identified)</option>
        <option value="无 MS2">无 MS2 (No MS2)</option>
        <option value="无候选">无候选 (No Candidate)</option>
      </select>
      <select id="gradeFilter" class="filter-select">
        <option value="">全部等级 (All Grades)</option>
        <option value="A">Grade A</option>
        <option value="B">Grade B</option>
        <option value="C">Grade C</option>
        <option value="D">Grade D</option>
      </select>
      <select id="classFilter" class="filter-select">
        <option value="">全部脂质大类 (All Classes)</option>
        {''.join(f'<option value="{c}">{c}</option>' for c in classes_sorted)}
      </select>
      <select id="adductFilter" class="filter-select">
        <option value="">全部加合物 (All Adducts)</option>
        {''.join(f'<option value="{a}">{a}</option>' for a in adducts_sorted)}
      </select>
      <button id="resetBtn" class="btn-reset">重置筛选</button>
    </div>

    <div class="filter-info-row">
      <div id="statCount">正在加载数据...</div>
      <div class="page-controls">
        <label>每页显示:
          <select id="pageSizeSelect" class="filter-select" style="padding: 3px 6px;">
            <option value="50">50</option>
            <option value="100" selected>100</option>
            <option value="200">200</option>
            <option value="500">500</option>
            <option value="all">全部</option>
          </select>
        </label>
        <button id="prevBtn" class="page-btn">上一页</button>
        <span id="pageIndicator" style="font-weight: 600;">1 / 1</span>
        <button id="nextBtn" class="page-btn">下一页</button>
      </div>
    </div>
  </div>

  <div class="table-box">
    <table id="reportTable">
      <thead>
        <tr>
          <th data-key="Peak_ID" class="text-center">Peak ↕</th>
          <th data-key="RT_min" class="text-right">RT (min) ↕</th>
          <th data-key="Precursor_mz" class="text-right">Precursor m/z ↕</th>
          <th data-key="Status" class="text-center">状态 ↕</th>
          <th data-key="Lipid_Name">第一候选 (Lipid Name) ↕</th>
          <th data-key="Class">大类 ↕</th>
          <th data-key="Subclass">结构子类 (Subclass) ↕</th>
          <th data-key="Adduct">加合物 ↕</th>
          <th data-key="Formula">分子式 (Formula) ↕</th>
          <th data-key="Grade" class="text-center">Grade ↕</th>
          <th data-key="Score" class="text-right">Score ↕</th>
          <th data-key="Matched_MS2_Ions" class="text-center">匹配二级峰 ↕</th>
          <th data-key="Area" class="text-right">Area ↕</th>
          <th data-key="Height" class="text-right">Height ↕</th>
          <th data-key="Signal_to_Noise" class="text-right">S/N ↕</th>
          <th>MS2 碎片列表 (MS2 Peak List)</th>
        </tr>
      </thead>
      <tbody id="tableBody">
      </tbody>
    </table>
  </div>

  <div class="footer">
    LipidExplorer Report · 随附完整数据文件: features.csv · 支持实时多维度交互筛选
  </div>

  <div id="toast" class="toast">已复制到剪贴板</div>

  <script>
    const RAW_DATA = {json_data};
    let filteredData = RAW_DATA.slice();
    let currentPage = 1;
    let pageSize = 100;
    let sortKey = null;
    let sortAsc = true;

    const searchInput = document.getElementById('searchInput');
    const statusFilter = document.getElementById('statusFilter');
    const gradeFilter = document.getElementById('gradeFilter');
    const classFilter = document.getElementById('classFilter');
    const adductFilter = document.getElementById('adductFilter');
    const resetBtn = document.getElementById('resetBtn');
    const pageSizeSelect = document.getElementById('pageSizeSelect');
    const prevBtn = document.getElementById('prevBtn');
    const nextBtn = document.getElementById('nextBtn');
    const pageIndicator = document.getElementById('pageIndicator');
    const statCount = document.getElementById('statCount');
    const tableBody = document.getElementById('tableBody');
    const toast = document.getElementById('toast');

    function showToast(msg) {{
      toast.textContent = msg;
      toast.classList.add('show');
      setTimeout(() => toast.classList.remove('show'), 1500);
    }}

    function copyText(txt) {{
      if (!txt) return;
      navigator.clipboard.writeText(txt).then(() => showToast('已复制 MS2 峰列表 (' + txt.split(';').length + ' 峰)'));
    }}

    function applyFilters() {{
      const q = searchInput.value.trim().toLowerCase();
      const st = statusFilter.value;
      const gr = gradeFilter.value;
      const cl = classFilter.value;
      const ad = adductFilter.value;

      filteredData = RAW_DATA.filter(r => {{
        if (st && r.Status !== st) return false;
        if (gr && r.Grade !== gr) return false;
        if (cl && r.Class !== cl) return false;
        if (ad && r.Adduct !== ad) return false;
        if (q) {{
          const hit = (
            String(r.Peak_ID).toLowerCase().includes(q) ||
            r.Lipid_Name.toLowerCase().includes(q) ||
            r.Class.toLowerCase().includes(q) ||
            r.Subclass.toLowerCase().includes(q) ||
            r.Formula.toLowerCase().includes(q) ||
            r.Adduct.toLowerCase().includes(q) ||
            String(r.Precursor_mz).includes(q)
          );
          if (!hit) return false;
        }}
        return true;
      }});

      if (sortKey) {{
        filteredData.sort((a, b) => {{
          let va = a[sortKey];
          let vb = b[sortKey];
          if (va === '' || va === null || va === undefined) return 1;
          if (vb === '' || vb === null || vb === undefined) return -1;
          if (typeof va === 'number' && typeof vb === 'number') {{
            return sortAsc ? va - vb : vb - va;
          }}
          va = String(va).toLowerCase();
          vb = String(vb).toLowerCase();
          return sortAsc ? va.localeCompare(vb) : vb.localeCompare(va);
        }});
      }}

      currentPage = 1;
      renderTable();
    }}

    function renderTable() {{
      const total = filteredData.length;
      const size = pageSize === 'all' ? total : parseInt(pageSize, 10);
      const totalPages = Math.max(1, Math.ceil(total / (size || 1)));
      if (currentPage > totalPages) currentPage = totalPages;

      const startIdx = (currentPage - 1) * size;
      const endIdx = pageSize === 'all' ? total : Math.min(startIdx + size, total);
      const pageRows = filteredData.slice(startIdx, endIdx);

      statCount.textContent = `当前显示 ${{total ? startIdx + 1 : 0}} - ${{endIdx}} 条 / 筛选出 ${{total.toLocaleString()}} 条 (总计 ${{RAW_DATA.length.toLocaleString()}} 特征)`;
      pageIndicator.textContent = `${{currentPage}} / ${{totalPages}}`;
      prevBtn.disabled = currentPage <= 1;
      nextBtn.disabled = currentPage >= totalPages;

      const html = pageRows.map(r => {{
        const gBadge = r.Grade ? `<span class="grade-badge grade-${{r.Grade}}">${{r.Grade}}</span>` : `<span class="empty-cell">—</span>`;
        const stClass = r.Status === '已鉴定' ? 'st-cand' : (r.Status === '无 MS2' ? 'st-noms2' : 'st-none');
        
        let ms2Html = `<span class="empty-cell">—</span>`;
        if (r.MS2_Peak_Count > 0) {{
          const previewText = r.MS2_Peaks.length > 40 ? r.MS2_Peaks.slice(0, 40) + '...' : r.MS2_Peaks;
          ms2Html = `
            <div class="ms2-cell">
              <span class="ms2-count-badge">${{r.MS2_Peak_Count}} 峰</span>
              <span class="ms2-preview font-mono" title="点击复制全部 ${{r.MS2_Peak_Count}} 个二级峰 (m/z:int)" onclick="copyText('${{r.MS2_Peaks}}')">${{previewText}}</span>
            </div>
          `;
        }}

        return `
          <tr>
            <td class="text-center">${{r.Peak_ID}}</td>
            <td class="text-right">${{r.RT_min}}</td>
            <td class="text-right font-mono">${{r.Precursor_mz}}</td>
            <td class="text-center"><span class="badge ${{stClass}}">${{r.Status}}</span></td>
            <td><strong>${{r.Lipid_Name || '<span class="empty-cell">—</span>'}}</strong></td>
            <td>${{r.Class || '<span class="empty-cell">—</span>'}}</td>
            <td>${{r.Subclass || '<span class="empty-cell">—</span>'}}</td>
            <td>${{r.Adduct || '<span class="empty-cell">—</span>'}}</td>
            <td class="font-mono">${{r.Formula || '<span class="empty-cell">—</span>'}}</td>
            <td class="text-center">${{gBadge}}</td>
            <td class="text-right font-mono">${{r.Score !== '' ? r.Score : '<span class="empty-cell">—</span>'}}</td>
            <td class="text-center">${{r.Matched_MS2_Ions || '<span class="empty-cell">—</span>'}}</td>
            <td class="text-right font-mono">${{r.Area ? Number(r.Area).toLocaleString() : ''}}</td>
            <td class="text-right font-mono">${{r.Height ? Number(r.Height).toLocaleString() : ''}}</td>
            <td class="text-right font-mono">${{r.Signal_to_Noise || ''}}</td>
            <td>${{ms2Html}}</td>
          </tr>
        `;
      }}).join('');

      tableBody.innerHTML = html;
    }}

    searchInput.addEventListener('input', applyFilters);
    statusFilter.addEventListener('change', applyFilters);
    gradeFilter.addEventListener('change', applyFilters);
    classFilter.addEventListener('change', applyFilters);
    adductFilter.addEventListener('change', applyFilters);
    
    resetBtn.addEventListener('click', () => {{
      searchInput.value = '';
      statusFilter.value = '';
      gradeFilter.value = '';
      classFilter.value = '';
      adductFilter.value = '';
      sortKey = null;
      applyFilters();
    }});

    pageSizeSelect.addEventListener('change', (e) => {{
      pageSize = e.target.value;
      currentPage = 1;
      renderTable();
    }});

    prevBtn.addEventListener('click', () => {{
      if (currentPage > 1) {{
        currentPage--;
        renderTable();
      }}
    }});

    nextBtn.addEventListener('click', () => {{
      const size = pageSize === 'all' ? filteredData.length : parseInt(pageSize, 10);
      const totalPages = Math.ceil(filteredData.length / (size || 1));
      if (currentPage < totalPages) {{
        currentPage++;
        renderTable();
      }}
    }});

    document.querySelectorAll('#reportTable th[data-key]').forEach(th => {{
      th.addEventListener('click', () => {{
        const key = th.getAttribute('data-key');
        if (sortKey === key) {{
          sortAsc = !sortAsc;
        }} else {{
          sortKey = key;
          sortAsc = true;
        }}
        applyFilters();
      }});
    }});

    applyFilters();
  </script>
</body>
</html>"""
    path_html = directory / "report.html"
    path_html.write_text(html_content, encoding="utf-8")
    paths.append(path_html)

    # 3. If zip is requested, package report.html, features.csv, and result packages so that the zip is a complete, self-contained identification archive
    if "zip" in formats:
        target_zip = directory / "lipidexplorer_analysis.zip"
        with zipfile.ZipFile(target_zip, "w", zipfile.ZIP_DEFLATED) as zipped:
            zipped.write(path_html, path_html.name)
            zipped.write(p_csv, p_csv.name)
            for r in result_rows:
                pkg_path = Path(r["path"])
                if pkg_path.exists():
                    zipped.write(pkg_path, pkg_path.name)
        paths = [target_zip, path_html, p_csv]

    artifacts = []
    for path in paths:
        asset_id = identifier("asset")
        media = "application/zip" if path.suffix == ".zip" else "text/html" if path.suffix == ".html" else "text/csv" if path.suffix == ".csv" else "application/octet-stream"
        with store.connection() as db:
            db.execute("INSERT INTO artifacts VALUES(?,?,?,?,?)", (asset_id, job["job_id"], str(path), media, encode({"filename": path.name})))
        artifacts.append({"asset_id": asset_id, "filename": path.name, "bytes": path.stat().st_size, "media_type": media})
    
    store.update(job["job_id"], state="completed", results=artifacts)
