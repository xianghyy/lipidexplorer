"""Deterministic MS2 result plots for Lipidagent.

The renderer reads persisted LipidExplorer input and evidence. It never asks the
language model to calculate ions or construct a figure. PNG/SVG files and a
small machine-readable evidence file are stored below the run directory.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ..errors import AgentError

PLOT_SPEC_VERSION = "1.2"
PLOTTER_VERSION = "0.3.0"
ALLOWED_PLOT_TYPES = {"overview", "candidate_match", "candidate_compare"}
ALLOWED_FORMATS = {"png", "svg"}


def _matplotlib():
    import matplotlib
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    cjk_font = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
    if Path(cjk_font).is_file():
        font_manager.fontManager.addfont(cjk_font)
        plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
    else:
        plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    return plt


def _number(value: Any, default: float | None = None) -> float | None:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return default
    return result if math.isfinite(result) else default


def _safe_text(value: Any, fallback: str = "unknown") -> str:
    text = str(value or "").strip()
    return text or fallback


def _source_label(value: Any) -> str:
    return "已提供" if value is not None and str(value).strip() else "未提供"


def _peaks(normalized: dict[str, Any]) -> list[dict[str, float]]:
    record = normalized.get("record") or {}
    raw = record.get("ms2") or record.get("peaks") or []
    result: list[dict[str, float]] = []
    for index, peak in enumerate(raw):
        if isinstance(peak, dict):
            mz = _number(peak.get("mz"))
            intensity = _number(peak.get("intensity"), 0.0)
        elif isinstance(peak, (list, tuple)) and len(peak) >= 2:
            mz = _number(peak[0])
            intensity = _number(peak[1], 0.0)
        else:
            continue
        if mz is None or mz <= 0 or intensity is None or intensity < 0:
            continue
        result.append({"index": index, "mz": mz, "intensity": intensity})
    return result


def _matches(evidence: dict[str, Any], candidate_id: str | None = None) -> list[dict[str, Any]]:
    rows = evidence.get("matches") or []
    if candidate_id:
        rows = [row for row in rows if row.get("candidate_id") == candidate_id]
    return [
        row for row in rows
        if _number(row.get("observed_mz")) is not None
        and _number(row.get("theoretical_mz")) is not None
    ]


def _candidate_rows(view: dict[str, Any]) -> list[dict[str, Any]]:
    rows = list(view.get("candidates") or [])
    rows.sort(key=lambda row: int(row.get("rank", 10**9)))
    return rows


def _select_candidate(view: dict[str, Any], candidate_id: str | None, candidate_rank: int | None) -> dict[str, Any]:
    rows = _candidate_rows(view)
    if candidate_id:
        for row in rows:
            if row.get("candidate_id") == candidate_id:
                return row
        raise AgentError("CANDIDATE_NOT_FOUND", "candidate_id does not belong to this run")
    if candidate_rank is not None:
        for row in rows:
            if int(row.get("rank", 0)) == candidate_rank:
                return row
        raise AgentError("CANDIDATE_NOT_FOUND", "candidate_rank does not belong to this run")
    if rows:
        return rows[0]
    raise AgentError("CANDIDATE_REQUIRED", "This run has no candidate to plot; request the overview plot instead.")


def _run_metadata(run_id: str, normalized: dict[str, Any], view: dict[str, Any]) -> dict[str, Any]:
    record = normalized.get("record") or {}
    config = normalized.get("config") or {}
    polarity = record.get("polarity") if record.get("polarity") is not None else config.get("polarity")
    adduct = record.get("adduct") if record.get("adduct") is not None else config.get("adduct")
    return {
        "run_id": run_id,
        "precursor_mz": _number(record.get("precursor_mz")),
        "peak_count": len(_peaks(normalized)),
        "precursor_tol_ppm": _number(config.get("precursor_tol_ppm")),
        "product_tol_ppm": _number(config.get("product_tol_ppm")),
        "polarity": _source_label(polarity),
        "adduct": _source_label(adduct),
    }


def _normalization(peaks: list[dict[str, float]]) -> float:
    maximum = max((peak["intensity"] for peak in peaks), default=0.0)
    return maximum if maximum > 0 else 1.0


def _relative_intensity(peak: dict[str, float], scale: float) -> float:
    return peak["intensity"] / scale * 100.0


def _x_limits(peaks: list[dict[str, float]], precursor_mz: float | None) -> tuple[float, float]:
    values = [peak["mz"] for peak in peaks]
    if precursor_mz is not None and precursor_mz > 0:
        values.append(precursor_mz)
    lower = min(values)
    upper = max(values)
    margin = max((upper - lower) * 0.045, 2.0)
    return max(0.0, lower - margin), upper + margin


def _style_spectrum_axis(ax: Any, peaks: list[dict[str, float]], precursor_mz: float | None, *, show_xlabel: bool = True) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#cbd5e1")
    ax.spines["bottom"].set_color("#cbd5e1")
    ax.grid(axis="y", color="#e5e7eb", linewidth=0.7, linestyle="--")
    ax.set_axisbelow(True)
    ax.set_ylim(0, 108)
    ax.set_xlim(*_x_limits(peaks, precursor_mz))
    ax.set_ylabel("相对强度 (%)", fontsize=10, color="#475569")
    if show_xlabel:
        ax.set_xlabel("m/z", fontsize=10, color="#475569")
    ax.tick_params(axis="both", labelsize=9, colors="#64748b", length=3)


def _draw_observed(ax: Any, peaks: list[dict[str, float]], matched_indices: set[int] | None = None) -> None:
    scale = _normalization(peaks)
    matched_indices = matched_indices or set()
    unmatched = [peak for peak in peaks if int(peak["index"]) not in matched_indices]
    matched = [peak for peak in peaks if int(peak["index"]) in matched_indices]
    if unmatched:
        ax.vlines(
            [peak["mz"] for peak in unmatched],
            0,
            [_relative_intensity(peak, scale) for peak in unmatched],
            color="#374151",
            linewidth=1.7,
            label="未匹配观测峰",
            zorder=3,
        )
    if matched:
        ax.vlines(
            [peak["mz"] for peak in matched],
            0,
            [_relative_intensity(peak, scale) for peak in matched],
            color="#dc2626",
            linewidth=2.0,
            label="已匹配观测峰",
            zorder=4,
        )


def _draw_precursor(ax: Any, precursor_mz: float | None) -> None:
    if precursor_mz is None or precursor_mz <= 0:
        return
    # The exact precursor value is already shown in the header. The line keeps
    # the reference visible without competing with a nearby base-peak label.
    ax.axvline(precursor_mz, color="#7c3aed", linewidth=1.2, linestyle=(0, (4, 3)), zorder=2)


def _annotate_peaks(ax: Any, peaks: list[dict[str, float]], scale: float, *, indices: set[int] | None = None, top_n: int = 0) -> None:
    selected = [peak for peak in peaks if indices is None or int(peak["index"]) in indices]
    if indices is None and top_n > 0:
        selected = sorted(peaks, key=lambda peak: peak["intensity"], reverse=True)[:top_n]
    for position, peak in enumerate(sorted(selected, key=lambda item: item["mz"])):
        height = _relative_intensity(peak, scale)
        y = min(height + 2.0 + (position % 2) * 5.0, 99.0)
        ax.annotate(
            f'{peak["mz"]:.4f}',
            (peak["mz"], height),
            xytext=(peak["mz"], y),
            textcoords="data",
            ha="center",
            va="bottom",
            fontsize=7.5,
            color="#991b1b" if indices is not None else "#374151",
        )


def _candidate_label(candidate: dict[str, Any]) -> str:
    name = _safe_text(candidate.get("name"))
    adduct = candidate.get("adduct")
    return f"{name} · 候选加合物 {adduct}" if adduct else name


def _candidate_line(candidate: dict[str, Any], matches: list[dict[str, Any]]) -> str:
    matched = len(matches)
    total = int(candidate.get("total_theoretical_ions", 0) or 0)
    return f'排名 {candidate.get("rank", "?")} · {_candidate_label(candidate)} · 匹配 {matched}/{total} 个理论碎片'


def _figure_header(fig: Any, metadata: dict[str, Any], title: str, *, candidate_line: str | None = None, view: dict[str, Any] | None = None) -> None:
    fig.suptitle(title, x=0.075, y=0.975, ha="left", fontsize=16, fontweight="bold", color="#111827")
    if candidate_line:
        fig.text(0.075, 0.925, candidate_line, ha="left", va="center", fontsize=10.5, color="#334155")
    else:
        fig.text(0.075, 0.925, "观测到的 MS2 峰及其相对强度", ha="left", va="center", fontsize=10.5, color="#334155")
    precursor = metadata.get("precursor_mz")
    precursor_text = f"{precursor:.6f}" if precursor is not None else "未提供"
    left = f'前体 m/z：{precursor_text}  ·  极性：{metadata["polarity"]}  ·  输入加合物：{metadata["adduct"]}'
    peak_summary = f'输入 MS2 峰数：{metadata["peak_count"]}'
    fig.text(0.075, 0.885, left, ha="left", va="center", fontsize=8.5, color="#64748b")
    fig.text(0.925, 0.885, peak_summary, ha="right", va="center", fontsize=8.5, color="#64748b")


def _draw_legend(ax: Any) -> None:
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.02), ncol=2, frameon=False, fontsize=8.5, handlelength=1.8, columnspacing=1.3)


def _draw_match_table(fig: Any, matches: list[dict[str, Any]], peaks: list[dict[str, float]]) -> None:
    ax = fig.add_axes([0.075, 0.055, 0.85, 0.17])
    ax.axis("off")
    total_matches = len(matches)
    max_rows = 8
    if total_matches > max_rows:
        table_title = f"匹配离子证据（显示相对强度最高的 {max_rows}/{total_matches} 条）"
    else:
        table_title = f"匹配离子证据（{total_matches} 条）"
    ax.text(0.0, 1.05, table_title, fontsize=10, fontweight="bold", color="#1f2937", transform=ax.transAxes)
    columns = [("观测 m/z", 0.00), ("理论 m/z", 0.19), ("Δ ppm", 0.38), ("相对强度", 0.53), ("产物离子", 0.70)]
    for label, x in columns:
        ax.text(x, 0.84, label, fontsize=8, color="#64748b", transform=ax.transAxes)
    ax.plot([0, 1], [0.77, 0.77], color="#cbd5e1", linewidth=0.8, transform=ax.transAxes, clip_on=False)
    scale = _normalization(peaks)
    if len(matches) > max_rows:
        shown = sorted(matches, key=lambda row: _number(row.get("intensity"), 0.0) or 0.0, reverse=True)[:max_rows]
    else:
        shown = list(matches)
    if not shown:
        ax.text(0.0, 0.48, "没有可显示的匹配离子证据", fontsize=8.5, color="#64748b", transform=ax.transAxes)
        return
    row_height = min(0.13, 0.65 / max(len(shown), 1))
    for index, row in enumerate(shown):
        y = 0.64 - index * row_height
        observed = _number(row.get("observed_mz"))
        theoretical = _number(row.get("theoretical_mz"))
        ppm = _number(row.get("ppm_error"))
        intensity = _number(row.get("intensity"), 0.0) or 0.0
        values = [
            f"{observed:.4f}" if observed is not None else "—",
            f"{theoretical:.4f}" if theoretical is not None else "—",
            f"{ppm:+.1f}" if ppm is not None else "—",
            f"{intensity / scale * 100:.1f}%",
            _safe_text(row.get("product_key"), "—"),
        ]
        for (label, x), value in zip(columns, values):
            color = "#111827" if label == "产物离子" else "#334155"
            ax.text(x, y, value, fontsize=8.3, color=color, transform=ax.transAxes)
        ax.plot([0, 1], [y - row_height * 0.45, y - row_height * 0.45], color="#eef2f7", linewidth=0.6, transform=ax.transAxes, clip_on=False)
    if len(matches) > len(shown):
        ax.text(1.0, 0.03, f"其余 {len(matches) - len(shown)} 条证据见 JSON", ha="right", fontsize=7.5, color="#94a3b8", transform=ax.transAxes)


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")


def _artifact(path: Path, run_id: str, plot_id: str, plot_type: str, metadata: dict[str, Any], extra: dict[str, Any] | None = None) -> dict[str, Any]:
    item = {
        "plot_id": plot_id,
        "plot_type": plot_type,
        "format": path.suffix.lstrip("."),
        "media_type": "image/svg+xml" if path.suffix == ".svg" else "image/png",
        "path": str(path),
        "run_id": run_id,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "bytes": path.stat().st_size,
        "plot_spec_version": PLOT_SPEC_VERSION,
        "plotter_version": PLOTTER_VERSION,
        "metadata": metadata,
        "created_at": datetime.now(timezone.utc).isoformat(),
    }
    if extra:
        item.update(extra)
    return item


def _safe_plot_id(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._-") or "plot"


def _save_figure(fig: Any, output: Path, fmt: str) -> None:
    fig.savefig(output, format=fmt, dpi=180 if fmt == "png" else None, bbox_inches="tight", facecolor="white")


def _draw_single_spectrum(ax: Any, peaks: list[dict[str, float]], precursor: float | None, matches: list[dict[str, Any]], *, annotate_matched: bool = False, annotate_top_n: int = 0, show_xlabel: bool = True) -> None:
    matched_indices = {int(row["peak_index"]) for row in matches if row.get("peak_index") is not None}
    _draw_observed(ax, peaks, matched_indices)
    _draw_precursor(ax, precursor)
    _style_spectrum_axis(ax, peaks, precursor, show_xlabel=show_xlabel)
    scale = _normalization(peaks)
    if annotate_matched:
        matched_peaks = [peak for peak in peaks if int(peak["index"]) in matched_indices]
        annotation_limit = 4 if len(matched_peaks) > 8 else 8
        selected_indices = {
            int(peak["index"])
            for peak in sorted(matched_peaks, key=lambda item: item["intensity"], reverse=True)[:annotation_limit]
        }
        _annotate_peaks(ax, peaks, scale, indices=selected_indices)
    elif annotate_top_n:
        _annotate_peaks(ax, peaks, scale, top_n=annotate_top_n)
    _draw_legend(ax)


def render_ms2_plot(run_id: str, normalized: dict[str, Any], view: dict[str, Any], evidence: dict[str, Any], output_dir: Path, *, plot_type: str = "overview", candidate_id: str | None = None, candidate_rank: int | None = None, candidate_ids: list[str] | None = None, output_format: str = "png", annotate_top_n: int = 10) -> dict[str, Any]:
    """Render one deterministic MS2 plot and return its artifact record."""
    if plot_type not in ALLOWED_PLOT_TYPES:
        raise AgentError("INVALID_PLOT_TYPE", f"plot_type must be one of {sorted(ALLOWED_PLOT_TYPES)}")
    if output_format not in ALLOWED_FORMATS:
        raise AgentError("INVALID_PLOT_FORMAT", f"format must be one of {sorted(ALLOWED_FORMATS)}")
    if not 0 <= int(annotate_top_n) <= 30:
        raise AgentError("INVALID_PLOT_LIMIT", "annotate_top_n must be between 0 and 30")

    output_dir.mkdir(parents=True, exist_ok=True)
    peaks = _peaks(normalized)
    if not peaks:
        raise AgentError("NO_MS2_PEAKS", "The run contains no valid MS2 peaks to plot")
    metadata = _run_metadata(run_id, normalized, view)
    precursor = metadata.get("precursor_mz")
    rows = _candidate_rows(view)
    plt = _matplotlib()
    selected: list[dict[str, Any]] = []

    if plot_type == "overview":
        fig, ax = plt.subplots(figsize=(12, 6.3))
        top = rows[0] if rows else None
        top_matches = _matches(evidence, top.get("candidate_id") if top else None)
        _draw_single_spectrum(ax, peaks, precursor, top_matches, annotate_top_n=min(int(annotate_top_n), 8))
        _figure_header(fig, metadata, "MS2 观测谱", candidate_line=_candidate_line(top, top_matches) if top else None, view=view)
        selected = [top] if top else []
        plot_id = "ms2_overview"
        extra = {"candidate_ids": [top.get("candidate_id")] if top else []}
        fig.subplots_adjust(left=0.075, right=0.97, top=0.78, bottom=0.13)
    elif plot_type == "candidate_match":
        candidate = _select_candidate(view, candidate_id, candidate_rank)
        candidate_matches = _matches(evidence, candidate.get("candidate_id"))
        selected = [candidate]
        fig = plt.figure(figsize=(12, 7.8))
        ax = fig.add_axes([0.075, 0.26, 0.85, 0.52])
        _draw_single_spectrum(ax, peaks, precursor, candidate_matches, annotate_matched=True)
        _figure_header(fig, metadata, "MS2 候选匹配", candidate_line=_candidate_line(candidate, candidate_matches), view=view)
        _draw_match_table(fig, candidate_matches, peaks)
        plot_id = f'candidate_{int(candidate.get("rank", 1))}_match'
        extra = {"candidate_ids": [candidate.get("candidate_id")], "match_count": len(candidate_matches)}
    else:
        by_id = {row.get("candidate_id"): row for row in rows}
        if candidate_ids:
            unknown = [cid for cid in candidate_ids if cid not in by_id]
            if unknown:
                raise AgentError("CANDIDATE_NOT_FOUND", "candidate_ids do not belong to this run")
            selected = [by_id[cid] for cid in candidate_ids]
        else:
            selected = rows[:3]
        if not selected:
            raise AgentError("CANDIDATE_REQUIRED", "This run has no candidates to compare")
        fig, axes = plt.subplots(len(selected), 1, figsize=(12, max(4.5, 3.7 * len(selected))), sharex=True)
        if len(selected) == 1:
            axes = [axes]
        for index, (ax, candidate) in enumerate(zip(axes, selected)):
            candidate_matches = _matches(evidence, candidate.get("candidate_id"))
            _draw_single_spectrum(ax, peaks, precursor, candidate_matches, annotate_matched=True, show_xlabel=index == len(selected) - 1)
            ax.text(0.0, 1.08, _candidate_line(candidate, candidate_matches), transform=ax.transAxes, ha="left", va="bottom", fontsize=10, color="#334155")
        _figure_header(fig, metadata, "MS2 候选比较", candidate_line="同一观测谱下比较候选级匹配证据", view=view)
        plot_id = "candidate_compare"
        extra = {"candidate_ids": [candidate.get("candidate_id") for candidate in selected]}
        fig.subplots_adjust(left=0.075, right=0.97, top=0.78, bottom=0.12, hspace=0.52)

    output = output_dir / f"{_safe_plot_id(plot_id)}.{output_format}"
    _save_figure(fig, output, output_format)
    plt.close(fig)
    artifact = _artifact(output, run_id, plot_id, plot_type, metadata, extra)
    selected_matches: list[dict[str, Any]] = []
    for candidate in selected:
        selected_matches.extend(_matches(evidence, candidate.get("candidate_id")))
    data_path = output_dir / f"{_safe_plot_id(plot_id)}.json"
    _write_json(data_path, {"plot_spec_version": PLOT_SPEC_VERSION, "run_id": run_id, "plot_id": plot_id, "plot_type": plot_type, "metadata": metadata, "candidates": selected, "observed_peaks": peaks, "matched_ions": selected_matches})
    artifact["data_path"] = str(data_path)
    artifact["data_ref"] = f"run://{run_id}/plots/{data_path.name}"

    manifest_path = output_dir / "manifest.json"
    manifest = {"run_id": run_id, "plot_spec_version": PLOT_SPEC_VERSION, "plots": []}
    if manifest_path.exists():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            pass
    entries = [entry for entry in manifest.get("plots", []) if entry.get("plot_id") != plot_id or entry.get("format") != output_format]
    entries.append(artifact)
    manifest.update({"run_id": run_id, "plot_spec_version": PLOT_SPEC_VERSION, "plots": entries})
    _write_json(manifest_path, manifest)
    return artifact


def list_plot_artifacts(output_dir: Path) -> dict[str, Any]:
    manifest_path = output_dir / "manifest.json"
    if not manifest_path.exists():
        return {"plots": []}
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {"plots": []}
    plots = [entry for entry in manifest.get("plots", []) if Path(entry.get("path", "")).is_file()]
    return {"run_id": manifest.get("run_id"), "plot_spec_version": manifest.get("plot_spec_version", PLOT_SPEC_VERSION), "plots": plots}
