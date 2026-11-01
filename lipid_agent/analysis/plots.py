"""One PlotSpec feeds interactive ECharts and exported scientific figures."""
from __future__ import annotations

from collections import Counter
from pathlib import Path

PLOT_TYPES = {"ms2_match", "ms2_overview", "candidate_compare", "eic", "cross_sample_eic", "quant_area", "quant_height", "heatmap", "project_overview", "rt_mz"}
COLORS = {"observed": "#8792a4", "matched": "#cf534f", "primary": "#087f8c", "gap_filled": "#df9a3b"}

def build_plot_spec(package, plot_type, feature_id, candidate_ids, sample_ids, selected_spectrum_id=None):
    if plot_type not in PLOT_TYPES: raise ValueError("unsupported plot type")
    feature = next((f for f in package["features"] if f["feature_id"] == feature_id), None)
    spec = {"version": "1.0", "plot_type": plot_type, "result_id": package["result_id"],
        "feature_id": feature_id, "candidate_ids": candidate_ids, "colors": COLORS, "series": [],
        "title": "LipidExplorer", "subtitle": "", "evidence_rows": [], "labels": []}
    if plot_type in {"ms2_match", "ms2_overview", "candidate_compare"}:
        if feature is None: raise ValueError("select a feature with saved MS2")
        if selected_spectrum_id and selected_spectrum_id not in feature['spectrum_ids']: raise ValueError('plot spectrum belongs to another feature')
        if not candidate_ids and plot_type != 'ms2_overview':
            saved=next((s for s in package['spectra'] if s['spectrum_id']==(selected_spectrum_id or feature.get('primary_spectrum_id'))),{})
            candidate_ids=saved.get('candidate_ids',[])[:1];spec['candidate_ids']=candidate_ids
        candidates = [c for c in package["candidates"] if c["candidate_id"] in candidate_ids]
        if len(candidates) != len(set(candidate_ids)): raise ValueError("candidate not found")
        if any(c["feature_id"] != feature_id for c in candidates): raise ValueError("candidate belongs to another feature")
        if candidates and len({c["spectrum_id"] for c in candidates}) > 1: raise ValueError("select candidates in the same CE spectrum")
        spectrum_id = candidates[0]["spectrum_id"] if candidates else selected_spectrum_id or feature.get("primary_spectrum_id")
        if selected_spectrum_id and selected_spectrum_id!=spectrum_id: raise ValueError('plot candidates belong to a different CE')
        if plot_type=='candidate_compare' and len(candidates)!=2: raise ValueError('mirror plot requires exactly two candidates; use evidence comparison for more candidates')
        spectrum = next((s for s in package["spectra"] if s["spectrum_id"] == spectrum_id), None)
        if spectrum is None: raise ValueError("this feature has no saved MS2")
        observed = spectrum["peaks"]; maximum = max([p["intensity"] for p in observed] or [1]) or 1
        spec.update(title="MS2 匹配谱" if candidates else "MS2 观测谱", x_label="m/z", y_label="相对强度 (%)",
            subtitle=" · ".join(c["name"] + (" " + c.get("adduct", "") if c.get("adduct") else "") for c in candidates),
            precursor_mz=spectrum.get("precursor_mz"), spectrum_id=spectrum_id,
            input_provided=spectrum.get("input_provided", {}), collision_energy=spectrum.get("collision_energy"))
        all_matches = [m for m in package["matches"] if m["candidate_id"] in candidate_ids]
        hits = {m.get("peak_id") for m in all_matches}
        spec["series"].append({"name": "未匹配观测峰", "kind": "sticks", "color": COLORS["observed"],
            "data": [[p["mz"], p["intensity"] / maximum * 100] for p in observed if p["peak_id"] not in hits]})
        for i, candidate in enumerate(candidates):
            matches = [m for m in all_matches if m["candidate_id"] == candidate["candidate_id"]]
            peak_ids = {m.get("peak_id") for m in matches}
            spec["series"].append({"name": candidate["name"], "kind": "sticks", "color": [COLORS["matched"], COLORS["primary"], "#ab72a0", "#b58228", "#5575ae"][i % 5],
                "data": [[p["mz"], p["intensity"] / maximum * 100 * (-1 if plot_type == "candidate_compare" and i == 1 else 1)] for p in observed if p["peak_id"] in peak_ids]})
        ranked = sorted((p for p in observed if p["peak_id"] in hits), key=lambda p: -p["intensity"])
        chosen = []
        for p in ranked:
            if len(chosen) >= 8: break
            if not any(abs(p["mz"] - q["mz"]) < 0.025 * (max(x["mz"] for x in observed) - min(x["mz"] for x in observed) or 1) for q in chosen): chosen.append(p)
        spec["labels"] = [{"mz": p["mz"], "intensity": p["intensity"] / maximum * 100} for p in chosen]
        assignments = {}
        for match in all_matches:
            assignments.setdefault(match.get('peak_id'), set()).add(match.get('product_key', ''))
        spec['peak_assignments'] = [{'mz': p['mz'], 'intensity': p['intensity'] / maximum * 100,
            'assignments': sorted(assignments.get(p['peak_id'], set()))} for p in ranked]
        annotations = {a["annotation_id"]: a for a in package["fragment_annotations"]}
        spec["evidence_rows"] = [{"observed_mz": p["mz"], "assignments": sorted({m.get("product_key", "") for m in all_matches if m.get("peak_id") == p["peak_id"]}),
            "proposed_tags": sorted({tag for m in all_matches if m.get("peak_id") == p["peak_id"] for tag in annotations.get(m.get("annotation_id"), {}).get("proposed_tags", [])})} for p in ranked[:8]]
        spec["evidence_total"] = len({m.get("peak_id") for m in all_matches if m.get("peak_id")})
        return spec
    if plot_type in {"eic", "cross_sample_eic"}:
        if feature is None: raise ValueError("select a feature")
        selected = [t for t in package["traces"] if t["feature_id"] == feature_id and (not sample_ids or t["sample_id"] in sample_ids)]
        if not selected: raise ValueError("no saved EIC for this selection; raw mzML is required for additional extraction")
        samples = {s["sample_id"]: s.get("name") or s.get("file_name") or s["sample_id"] for s in package["samples"]}
        if plot_type == "eic":
            representative=feature.get('representative_sample_id') or feature.get('sample_id')
            selected=sorted(selected,key=lambda trace:trace['sample_id']!=representative)[:1]
        spec.update(title="MS1 EIC", subtitle=f"m/z {feature['precursor_mz']:.5f}", x_label="保留时间 (min)", y_label="强度")
        spec["series"] = [{"name": samples.get(t["sample_id"], "Sample"), "kind": "line", "sample_id": t["sample_id"],
            "data": list(zip(t["rt"], t["intensity"])), "integration_indices": t.get("integration_indices"),
            "trace_id": t["trace_id"], "source": t.get("source")} for t in selected]
        return spec
    if plot_type in {"quant_area", "quant_height"}:
        if feature is None: raise ValueError("select an aligned feature")
        metric = "area" if plot_type == "quant_area" else "height"
        values = [q for q in package["quantification"] if q["feature_id"] == feature_id and (not sample_ids or q["sample_id"] in sample_ids)]
        if not values: raise ValueError('this feature has no quantitative matrix')
        names = {s["sample_id"]: s.get("name") or s.get("file_name") or s["sample_id"] for s in package["samples"]}
        spec.update(title="跨样本峰面积" if metric == "area" else "跨样本峰高", x_label="样本", y_label="Area" if metric == "area" else "Height")
        spec["categories"] = [names.get(q["sample_id"], q["sample_id"]) for q in values]
        spec["series"] = [{"name": "检测", "kind": "bar", "data": [q.get(metric) if q["status"] == "detected" else None for q in values], "color": COLORS["primary"]},
            {"name": "补峰", "kind": "bar", "data": [q.get(metric) if q["status"] == "gap_filled" else None for q in values], "color": COLORS["gap_filled"]}]
        spec["statuses"] = [q["status"] for q in values]
        return spec
    if plot_type == "project_overview":
        counts = package["summary"]["feature_status"]
        labels = {"candidate": "有候选", "no_ms2": "无 MS2", "no_candidate": "无候选", "failed": "计算失败"}
        spec.update(title="项目特征概况", x_label="特征状态", y_label="特征数", categories=[labels[k] for k in counts],
            subtitle=f"{package['summary']['feature_count']} 个特征 · {package['summary']['spectrum_count']} 条谱图",
            series=[{"name": "特征数", "kind": "bar", "color": COLORS["primary"], "data": list(counts.values())}])
        return spec
    if plot_type == "rt_mz":
        CLASS_PALETTES = {
            "PC": ["#1d4ed8", "#2563eb", "#3b82f6", "#60a5fa", "#93c5fd"],
            "PE": ["#b45309", "#d97706", "#f59e0b", "#fbbf24", "#fde68a"],
            "TG": ["#047857", "#059669", "#10b981", "#34d399", "#6ee7b7"],
            "DG": ["#0f766e", "#0d9488", "#14b8a6", "#2dd4bf", "#5eead4"],
            "MG": ["#b91c1c", "#dc2626", "#ef4444", "#f87171", "#fca5a5"],
            "SM": ["#6d28d9", "#7c3aed", "#8b5cf6", "#a78bfa", "#c4b5fd"],
            "Cer": ["#be123c", "#e11d48", "#f43f5e", "#fb7185", "#fda4af"],
            "HexCer": ["#9f1239", "#e11d48", "#fb7185", "#fecdd3"],
            "PS": ["#86198f", "#a21caf", "#c026d3", "#d946ef", "#f0abfc"],
            "PG": ["#4d7c0f", "#65a30d", "#84cc16", "#a3e635", "#bef264"],
            "PI": ["#0369a1", "#0284c7", "#0ea5e9", "#38bdf8", "#7dd3fc"],
            "PA": ["#4338ca", "#4f46e5", "#6366f1", "#818cf8", "#a5b4fc"],
            "CL": ["#0e7490", "#0891b2", "#06b6d4", "#22d3ee", "#67e8f9"],
            "IPC": ["#0891b2", "#06b6d4", "#22d3ee", "#67e8f9", "#a5f3fc"],
            "LPC": ["#1e40af", "#3b82f6", "#93c5fd"],
            "LPE": ["#c2410c", "#ea580c", "#fb923c"],
            "CE": ["#a16207", "#ca8a04", "#facc15"],
            "FA": ["#475569", "#64748b", "#94a3b8"],
        }
        CLASS_NAMES_ZH = {
            "PC": "磷脂酰胆碱",
            "PE": "磷脂酰乙醇胺",
            "PG": "磷脂酰甘油",
            "PI": "磷脂酰肌醇",
            "PS": "磷脂酰丝氨酸",
            "PA": "磷脂酸",
            "CL": "心磷脂",
            "LPC": "溶血磷脂酰胆碱",
            "LPE": "溶血磷脂酰乙醇胺",
            "LPG": "溶血磷脂酰甘油",
            "LPI": "溶血磷脂酰肌醇",
            "LPS": "溶血磷脂酰丝氨酸",
            "LPA": "溶血磷脂酸",
            "IPC": "肌醇磷酸神经酰胺",
            "MIPC": "甘露糖肌醇磷酸神经酰胺",
            "MIP2C": "二甘露糖肌醇磷酸神经酰胺",
            "SM": "鞘磷脂",
            "Cer": "神经酰胺",
            "HexCer": "单己糖神经酰胺",
            "Hex2Cer": "双己糖神经酰胺",
            "TG": "甘油三酯",
            "DG": "甘油二酯",
            "MG": "单酰甘油",
            "DGDG": "二半乳糖二酰甘油",
            "MGDG": "单半乳糖二酰甘油",
            "SQDG": "硫代异甘露糖二酰甘油",
            "CE": "胆固醇酯",
            "FA": "脂肪酸",
            "CAR": "酰基肉碱",
            "WE": "蜡酯",
        }
        FALLBACK_COLORS = ["#087f8c", "#cf534f", "#df9a3b", "#5575ae", "#6366f1", "#14b8a6", "#ec4899", "#8b5cf6"]

        top_cands = {}
        for c in package.get("candidates", []):
            fid = c.get("feature_id")
            if fid and (fid not in top_cands or c.get("rank", 99) < top_cands[fid].get("rank", 99)):
                top_cands[fid] = c

        groups = {}
        for f in package.get("features", []):
            if f.get("rt") is None:
                continue
            cand = top_cands.get(f.get("feature_id"))
            # Only features with an actual top-1 identification are grouped by lipid class;
            # unassigned features (no candidate, no ms2, or unverified) strictly belong to "未鉴定".
            if f.get("status") == "candidate" and (f.get("top_name") or cand):
                cls = cand.get("class_key") if cand else (f.get("class_key") or "未鉴定")
            else:
                cls = "未鉴定"
            if not cls:
                cls = "未鉴定"
            if cls not in groups:
                groups[cls] = []
            subclass = (cand.get("subclass_name") or cand.get("subclass_key")) if cand else (f.get("top_subclass_name") or f.get("top_subclass_key"))
            adduct = cand.get("adduct") if cand else f.get("top_adduct")
            name = cand.get("name") if cand else (f.get("top_name") or f.get("name") or f"m/z {f['precursor_mz']:.4f}")
            groups[cls].append({"feature": f, "subclass": subclass, "adduct": adduct, "name": name})

        series_list = []
        # Put "未鉴定" first so unassigned features are prominently grouped,
        # followed by top-1 identified lipid classes in this sample sorted by count.
        sorted_classes = sorted([k for k in groups if k != "未鉴定"], key=lambda k: -len(groups[k]))
        if "未鉴定" in groups:
            sorted_classes.insert(0, "未鉴定")

        for idx, cls in enumerate(sorted_classes):
            items = groups[cls]
            if cls == "未鉴定":
                base_color = "#94a3b8"
                pts = [{"value": [it["feature"]["rt"], it["feature"]["precursor_mz"]], "name": it["name"]} for it in items]
                series_list.append({
                    "name": f"未鉴定 ({len(items)})",
                    "class_key": "未鉴定",
                    "count": len(items),
                    "kind": "scatter",
                    "color": base_color,
                    "data": pts
                })
            else:
                palette = CLASS_PALETTES.get(cls) or [FALLBACK_COLORS[idx % len(FALLBACK_COLORS)]]
                base_color = palette[0]
                sub_keys = {}
                for it in items:
                    sub_tag = it["subclass"] or it["adduct"] or "default"
                    if sub_tag not in sub_keys:
                        sub_keys[sub_tag] = palette[len(sub_keys) % len(palette)]
                
                pts = []
                for it in items:
                    sub_tag = it["subclass"] or it["adduct"] or "default"
                    pt_color = sub_keys[sub_tag]
                    pts.append({
                        "value": [it["feature"]["rt"], it["feature"]["precursor_mz"]],
                        "itemStyle": {"color": pt_color},
                        "name": f"{it['name']} ({it['adduct'] or it['subclass'] or cls})"
                    })
                zh = CLASS_NAMES_ZH.get(cls)
                display_label = f"{cls} ({zh}) ({len(items)})" if zh else f"{cls} ({len(items)})"
                series_list.append({
                    "name": display_label,
                    "class_key": cls,
                    "count": len(items),
                    "kind": "scatter",
                    "color": base_color,
                    "data": pts
                })

        spec.update(
            title="",
            x_label="保留时间 (min)",
            y_label="m/z",
            series=series_list
        )
        return spec
    if plot_type == "heatmap":
        if not package["quantification"]: raise ValueError("this result has no quantitative matrix")
        import math
        sample = [s for s in package["samples"] if not sample_ids or s["sample_id"] in sample_ids]
        columns = {s["sample_id"]: i for i, s in enumerate(sample)}
        
        feature_area = {}
        for q in package["quantification"]:
            fid = q.get("feature_id")
            if fid and q.get("sample_id") in columns and q.get("area") is not None:
                feature_area[fid] = feature_area.get(fid, 0.0) + max(0.0, float(q["area"]))
                
        all_features = [f for f in package["features"] if not feature_id or f["feature_id"] == feature_id]
        if feature_id:
            selected_features = all_features[:1]
        else:
            quant_features = [f for f in all_features if f["feature_id"] in feature_area and feature_area[f["feature_id"]] > 0]
            feature_pool = quant_features if quant_features else all_features
            identified = [f for f in feature_pool if f.get("status") == "candidate" and f.get("top_name")]
            identified.sort(key=lambda f: -feature_area.get(f["feature_id"], 0.0))
            if len(identified) >= 10:
                selected_features = identified[:25]
            else:
                rest = [f for f in feature_pool if f not in identified]
                rest.sort(key=lambda f: -feature_area.get(f["feature_id"], 0.0))
                selected_features = (identified + rest)[:25]
                
        rows = {f["feature_id"]: i for i, f in enumerate(selected_features)}
        data = [[columns[q["sample_id"]], rows[q["feature_id"]], round(math.log10(1 + max(0, q["area"])), 3)]
                for q in package["quantification"]
                if q["feature_id"] in rows and q["sample_id"] in columns and q.get("area") is not None]
        
        def _feature_row_label(f):
            name = f.get("top_name")
            if name:
                adduct = f.get("top_adduct") or ""
                return f"{name} {adduct}".strip()
            rt_str = f"{f['rt']:.2f}min" if f.get("rt") is not None else ""
            return f"m/z {f['precursor_mz']:.4f} ({rt_str})".strip()

        has_identified = any(f.get("top_name") for f in selected_features)
        title = "对齐定量矩阵 (高丰度鉴定脂质)" if has_identified else "对齐定量矩阵 (高丰度色谱峰)"
        spec.update(
            title=title,
            subtitle=f"展示前 {len(selected_features)} 个特征在各样本中的峰面积对比 (对数转换 log10(1+Area))",
            x_label="样本",
            y_label="脂质 / 特征",
            value_label="log10(1 + Area)",
            categories=[s.get("name") or s.get("file_name") or s["sample_id"] for s in sample],
            row_labels=[_feature_row_label(f) for f in selected_features],
            series=[{"name": "Area", "kind": "heatmap", "data": data}],
            displayed_feature_count=len(selected_features),
            total_feature_count=package['summary'].get('feature_count', len(package['features']))
        )
        return spec
    raise ValueError("unsupported plot")

def render_plot(spec, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import fontManager, FontProperties
    import os
    font = Path(os.environ.get('LIPID_PLOT_FONT', '/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'))
    family = FontProperties(fname=font).get_name() if font.is_file() else "DejaVu Sans"
    if font.is_file(): fontManager.addfont(str(font))
    with plt.rc_context({"font.family": family, "font.size": 10, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": "#c4ccd5", "axes.labelcolor": "#334155",
        "xtick.color": "#536174", "ytick.color": "#536174", "savefig.facecolor": "white", "svg.fonttype": "none"}):
        evidence = spec.get("evidence_rows", [])
        if evidence:
            fig = plt.figure(figsize=(11, 7.5), layout="constrained")
            grids = fig.add_gridspec(2, 1, height_ratios=[4, max(1.2, len(evidence) * .19)])
            ax = fig.add_subplot(grids[0]); table_ax = fig.add_subplot(grids[1]); table_ax.axis("off")
            rows = [[f"{r['observed_mz']:.5f}", "; ".join(r["assignments"])[:85]] for r in evidence]
            table = table_ax.table(cellText=rows, colLabels=["观测 m/z", "规则碎片匹配"], loc="center", cellLoc="left", colWidths=[.16, .84])
            table.auto_set_font_size(False); table.set_fontsize(8); table.scale(1, 1.35)
            for (r, c), cell in table.get_celld().items():
                cell.set_edgecolor("#e8ecf1"); cell.set_facecolor("#eef4f7" if r == 0 else "white")
            if spec.get("evidence_total", 0) > len(evidence): table_ax.set_title(f"显示 {len(evidence)} 个观测峰；完整匹配保存在 GZ 结果中", fontsize=8, color="#677487", loc="left")
        else: fig, ax = plt.subplots(figsize=(10, 5.6), layout="constrained")
        fig.suptitle(spec["title"], fontsize=16, fontweight="bold", x=.06, ha="left")
        ax.set_title(spec.get("subtitle", ""), fontsize=10, loc="left", pad=16, color="#536174")
        ax.set_xlabel(spec.get("x_label", "")); ax.set_ylabel(spec.get("y_label", "")); ax.grid(axis="y", color="#edf0f4", lw=.6)
        for i, series in enumerate(spec["series"]):
            kind = series["kind"]; data = series["data"]; color = series.get("color")
            if kind == "sticks" and data:
                ax.vlines([p[0] for p in data], 0, [p[1] for p in data], colors=color, lw=1.3, label=series["name"])
                ax.axhline(0, color="#c4ccd5", lw=.6); ax.set_ylim(-110 if spec["plot_type"] == "candidate_compare" else 0, 118)
            elif kind == "line" and data: ax.plot([p[0] for p in data], [p[1] for p in data], lw=1.6, label=series["name"])
            elif kind == "scatter" and data:
                xs = [p["value"][0] if isinstance(p, dict) else p[0] for p in data]
                ys = [p["value"][1] if isinstance(p, dict) else p[1] for p in data]
                pt_colors = [p.get("itemStyle", {}).get("color", color or "#2563eb") if isinstance(p, dict) else (color or "#2563eb") for p in data]
                ax.scatter(xs, ys, s=12, c=pt_colors, alpha=.75, label=series["name"])
            elif kind == "bar":
                pairs = [(j, v) for j, v in enumerate(data) if v is not None]
                ax.bar([p[0] for p in pairs], [p[1] for p in pairs], color=color, width=.65, label=series["name"])
                ax.set_xticks(range(len(spec["categories"])), spec["categories"], rotation=25 if len(data) > 5 else 0, ha="right" if len(data) > 5 else "center")
            elif kind == "heatmap":
                import numpy as np
                matrix = np.full((len(spec["row_labels"]), len(spec["categories"])), np.nan)
                for x, y, v in data: matrix[y, x] = v
                cmap = plt.get_cmap("viridis").copy(); cmap.set_bad("#eeeeee")
                image = ax.imshow(matrix, cmap=cmap, aspect="auto"); fig.colorbar(image, ax=ax, label=spec["value_label"])
                ax.set_xticks(range(len(spec["categories"])), spec["categories"], rotation=45, ha="right")
                if len(spec["row_labels"]) <= 20: ax.set_yticks(range(len(spec["row_labels"])), spec["row_labels"])
        for label in spec.get("labels", []):
            ax.annotate(f"{label['mz']:.4f}", (label["mz"], label["intensity"]), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=8, color="#526074")
        handles, labels = ax.get_legend_handles_labels()
        if handles: ax.legend(handles, labels, frameon=False, fontsize=8, loc="upper right")
        output = Path(path); output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, dpi=200, bbox_inches="tight"); plt.close(fig)
    return output
