#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = ["matplotlib>=3.8"]
# ///
"""Generate requested-vs-used compute diagnostic plots and an issue-ready summary from Cactus telemetry."""
from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

STAGE_ORDER = (
    "01_preprocess",
    "02_minigraph",
    "03_graphmap",
    "04_graphmap_split",
    "05_cactus_align",
    "06_graphmap_join",
    "07_other",
)
STAGE_LABELS = {
    "01_preprocess": "01 preprocess",
    "02_minigraph": "02 minigraph",
    "03_graphmap": "03 graphmap",
    "04_graphmap_split": "04 split",
    "05_cactus_align": "05 align",
    "06_graphmap_join": "06 join",
    "07_other": "07 other",
}
STAGE_COLORS = {
    "01_preprocess": "#56B4E9",
    "02_minigraph": "#009E73",
    "03_graphmap": "#E69F00",
    "04_graphmap_split": "#CC79A7",
    "05_cactus_align": "#D55E00",
    "06_graphmap_join": "#0072B2",
    "07_other": "#7F7F7F",
}
FAIL_STATUSES = {"FAILED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL", "CANCELLED", "BOOT_FAIL", "DEADLINE", "PREEMPTED"}


def _f(val: Any) -> float:
    if val is None or val == "":
        return 0.0
    try:
        return float(val)
    except (TypeError, ValueError):
        return 0.0


def _median(vals: list[float]) -> float:
    if not vals:
        return 0.0
    s = sorted(vals)
    n = len(s)
    return 0.5 * (s[n // 2] + s[(n - 1) // 2])


def _norm_chrom(raw: str) -> str | None:
    s = (raw or "").strip()
    if not s:
        return None
    if s.lower() == "chrother":
        return "chrOther"
    m = re.match(r"^(?:chr)?([1-9]\d?|X|Y|MT?)$", s, re.I)
    if not m:
        return None
    tok = m.group(1).upper()
    if tok == "M":
        tok = "MT"
    return tok


def _chrom_sort_key(chrom: str) -> tuple[int, int, str]:
    if chrom.isdigit():
        return (0, int(chrom), chrom)
    order = {"X": (1, 0, "X"), "Y": (1, 1, "Y"), "MT": (1, 2, "MT"), "chrOther": (2, 0, "chrOther")}
    return order.get(chrom, (3, 0, chrom))


def load_benchmark_tables(
    timings_path: Path, hotspots_path: Path
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    """Load step_timings.tsv (stages, tasks) and command_hotspots.tsv (jobs + cmds) using stdlib only."""
    stages: list[dict[str, Any]] = []
    tasks: list[dict[str, Any]] = []
    with timings_path.open("r", encoding="utf-8") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            parsed: dict[str, Any] = dict(row)
            for col in (
                "n_jobs", "wall_sec", "worker_hours", "cpu_hours", "req_cores", "cpu_eff_pct",
                "wait_hours", "req_mem_gb", "median_mem_gb", "max_mem_gb", "mem_eff_pct",
                "median_job_sec", "max_job_sec", "straggler_ratio", "cgroup_max_rss_gb",
                "req_wall_sec", "wall_eff_pct",
            ):
                parsed[col] = _f(row.get(col))
            if row.get("scope") == "stage":
                stages.append(parsed)
            elif row.get("scope") == "task":
                tasks.append(parsed)

    hotspots: list[dict[str, Any]] = []
    with hotspots_path.open("r", encoding="utf-8") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            parsed = dict(row)
            for col in ("wall_sec", "req_cores", "req_mem_gb", "peak_mem_gb", "cgroup_rss_gb", "req_wall_sec", "cpu_sec", "eff_threads", "wait_sec"):
                parsed[col] = _f(row.get(col))
            if parsed["eff_threads"] <= 0.0 and parsed["cpu_sec"] > 0.0 and parsed["wall_sec"] > 0.0:
                parsed["eff_threads"] = parsed["cpu_sec"] / parsed["wall_sec"]
            parsed["used_mem_gb"] = max(parsed["peak_mem_gb"], parsed["cgroup_rss_gb"])
            hotspots.append(parsed)

    # Backfill chromosome targets (e.g. cactus_consolidated(X):, 29.batch1of2) and process peaks onto job rows.
    cons_chr_re = re.compile(r"\(([^():]+)\):?$")
    batch_chr_re = re.compile(r"^(.+?)\.batch\d+of\d+$", re.I)
    cmd_chrom_by_sid: dict[str, str] = {}
    cmd_peak_by_sid: dict[str, float] = {}
    for h in hotspots:
        if h.get("kind") != "cmd":
            continue
        sid = str(h.get("slurm_job_id") or "")
        if not sid:
            continue
        if h["peak_mem_gb"] > cmd_peak_by_sid.get(sid, 0.0):
            cmd_peak_by_sid[sid] = h["peak_mem_gb"]
        if sid not in cmd_chrom_by_sid:
            cm = cons_chr_re.search(str(h.get("name") or ""))
            if cm and _norm_chrom(cm.group(1)):
                cmd_chrom_by_sid[sid] = cm.group(1)
            else:
                raw_t = str(h.get("target") or "")
                bm = batch_chr_re.match(raw_t)
                cand = bm.group(1) if bm else raw_t
                if _norm_chrom(cand):
                    cmd_chrom_by_sid[sid] = cand
    for h in hotspots:
        if h.get("kind") != "job":
            continue
        sid = str(h.get("slurm_job_id") or "")
        if not _norm_chrom(str(h.get("target") or "")) and sid in cmd_chrom_by_sid:
            h["target"] = cmd_chrom_by_sid[sid]
        if h["peak_mem_gb"] <= 0.0 and sid in cmd_peak_by_sid:
            h["peak_mem_gb"] = cmd_peak_by_sid[sid]
            h["used_mem_gb"] = max(h["peak_mem_gb"], h["cgroup_rss_gb"])
    return stages, tasks, hotspots


def summarize_resource_efficiency(
    stages: list[dict[str, Any]], tasks: list[dict[str, Any]], hotspots: list[dict[str, Any]]
) -> dict[str, Any]:
    """Compute aggregate requested-vs-used CPU-h, GiB-h, walltime, queue wait, and micro-job stats."""
    jobs = [h for h in hotspots if h.get("kind") == "job"]
    stage_cpu_alloc: dict[str, float] = defaultdict(float)
    stage_cpu_used: dict[str, float] = defaultdict(float)
    stage_mem_alloc: dict[str, float] = defaultdict(float)
    stage_mem_used: dict[str, float] = defaultdict(float)

    n_slurm_jobs = 0
    n_micro_60s = 0
    n_small_1c4g_5m = 0
    micro_60s_run_h = 0.0
    micro_60s_wait_h = 0.0
    small_5m_run_h = 0.0
    small_5m_wait_h = 0.0
    total_wait_h = 0.0

    for j in jobs:
        st = str(j.get("stage") or "07_other")
        w_h = j["wall_sec"] / 3600.0
        wait_h = j["wait_sec"] / 3600.0
        total_wait_h += wait_h
        if j["wall_sec"] > 0.0:
            n_slurm_jobs += 1
            if j["req_cores"] > 0.0 and (j["cpu_sec"] > 0.0 or j.get("status") not in ("RUNNING", "PENDING")):
                stage_cpu_alloc[st] += j["req_cores"] * w_h
                stage_cpu_used[st] += j["cpu_sec"] / 3600.0
            if j["req_mem_gb"] > 0.0 and j["used_mem_gb"] > 0.0:
                stage_mem_alloc[st] += j["req_mem_gb"] * w_h
                stage_mem_used[st] += j["used_mem_gb"] * w_h
            if j["req_cores"] <= 1.0 and j["wall_sec"] <= 60.0:
                n_micro_60s += 1
                micro_60s_run_h += w_h
                micro_60s_wait_h += wait_h
            if j["req_cores"] <= 1.0 and j["req_mem_gb"] <= 4.1 and j["wall_sec"] <= 300.0:
                n_small_1c4g_5m += 1
                small_5m_run_h += w_h
                small_5m_wait_h += wait_h

    # Fallback to step_timings.tsv if hotspots have no per-job CPU records
    if sum(stage_cpu_alloc.values()) <= 0.0:
        for t in tasks:
            st = str(t.get("stage") or "07_other")
            if t["req_cores"] > 0.0 and t["worker_hours"] > 0.0:
                stage_cpu_alloc[st] += t["req_cores"] * t["worker_hours"]
                stage_cpu_used[st] += t["cpu_hours"]

    total_cpu_alloc = sum(stage_cpu_alloc.values())
    total_cpu_used = sum(stage_cpu_used.values())
    total_mem_alloc = sum(stage_mem_alloc.values())
    total_mem_used = sum(stage_mem_used.values())

    ranked_tasks = []
    for t in tasks:
        used_max_m = max(t["max_mem_gb"], t["cgroup_max_rss_gb"])
        eff_t = (t["cpu_hours"] / t["worker_hours"]) if t["worker_hours"] > 0.0 else 0.0
        waste_score = t["req_mem_gb"] * t["worker_hours"] + t["req_cores"] * t["worker_hours"] * 8.0
        ranked_tasks.append({
            "stage": t["stage"],
            "name": t["name"],
            "n_jobs": int(round(t["n_jobs"])),
            "worker_hours": t["worker_hours"],
            "cpu_hours": t["cpu_hours"],
            "wait_hours": t["wait_hours"],
            "req_cores": t["req_cores"],
            "eff_threads": eff_t,
            "cpu_eff_pct": (100.0 * eff_t / t["req_cores"]) if t["req_cores"] > 0.0 else 0.0,
            "req_mem_gb": t["req_mem_gb"],
            "max_proc_mem_gb": t["max_mem_gb"],
            "max_cgroup_mem_gb": t["cgroup_max_rss_gb"],
            "max_used_mem_gb": used_max_m,
            "mem_eff_pct": (100.0 * used_max_m / t["req_mem_gb"]) if t["req_mem_gb"] > 0.0 else 0.0,
            "req_wall_sec": t["req_wall_sec"],
            "median_job_sec": t["median_job_sec"],
            "max_job_sec": t["max_job_sec"],
            "wall_eff_pct": (100.0 * t["max_job_sec"] / t["req_wall_sec"]) if t["req_wall_sec"] > 0.0 else 0.0,
            "waste_score": waste_score,
        })
    ranked_tasks.sort(key=lambda r: (-r["waste_score"], -r["worker_hours"], r["name"]))

    return {
        "stage_cpu_alloc": dict(stage_cpu_alloc),
        "stage_cpu_used": dict(stage_cpu_used),
        "stage_mem_alloc": dict(stage_mem_alloc),
        "stage_mem_used": dict(stage_mem_used),
        "total_cpu_alloc": total_cpu_alloc,
        "total_cpu_used": total_cpu_used,
        "total_mem_alloc": total_mem_alloc,
        "total_mem_used": total_mem_used,
        "total_wait_h": total_wait_h if total_wait_h > 0.0 else sum(t["wait_hours"] for t in tasks),
        "n_jobs": len(jobs),
        "n_slurm_jobs": n_slurm_jobs,
        "n_micro_60s": n_micro_60s,
        "n_small_1c4g_5m": n_small_1c4g_5m,
        "micro_60s_run_h": micro_60s_run_h,
        "micro_60s_wait_h": micro_60s_wait_h,
        "small_5m_run_h": small_5m_run_h,
        "small_5m_wait_h": small_5m_wait_h,
        "ranked_tasks": ranked_tasks,
    }


def write_summary_artifacts(out_dir: Path, summary: dict[str, Any], title_prefix: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    cols = (
        "stage", "name", "n_jobs", "worker_hours", "wait_hours",
        "req_cores", "eff_threads", "cpu_eff_pct",
        "req_mem_gb", "max_proc_mem_gb", "max_cgroup_mem_gb", "max_used_mem_gb", "mem_eff_pct",
        "req_wall_sec", "median_job_sec", "max_job_sec", "wall_eff_pct",
    )
    tsv_lines = ["\t".join(cols)]
    for r in summary["ranked_tasks"]:
        tsv_lines.append("\t".join(
            f"{r[c]:.2f}" if isinstance(r[c], float) else str(r[c])
            for c in cols
        ))
    (out_dir / "resource_summary.tsv").write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    cpu_a, cpu_u = summary["total_cpu_alloc"], summary["total_cpu_used"]
    mem_a, mem_u = summary["total_mem_alloc"], summary["total_mem_used"]
    cpu_pct = (100.0 * cpu_u / cpu_a) if cpu_a > 0 else 0.0
    mem_pct = (100.0 * mem_u / mem_a) if mem_a > 0 else 0.0
    n_sl = max(1, summary["n_slurm_jobs"])
    lines = [
        f"# Resource Efficiency Summary — {title_prefix}",
        "",
        f"- **Allocated vs burned CPU-hours:** {cpu_u:.1f} / {cpu_a:.1f} CPU-h ({cpu_pct:.1f}% efficiency; **{max(0.0, cpu_a - cpu_u):.1f} CPU-h stranded**)",
        f"- **Allocated vs used memory GiB-hours:** {mem_u:.0f} / {mem_a:.0f} GiB-h ({mem_pct:.1f}% efficiency; **{max(0.0, mem_a - mem_u):.0f} GiB-h stranded**)",
        f"- **Total SLURM queue wait:** {summary['total_wait_h']:.2f} h across {summary['n_slurm_jobs']} timed jobs",
        f"- **Small-job scheduling overhead:** `{summary['n_micro_60s']}` ({100.0 * summary['n_micro_60s'] / n_sl:.1f}%) were 1-core `<=60s` (`{summary['micro_60s_run_h']:.2f} h` run vs `{summary['micro_60s_wait_h']:.2f} h` wait); `{summary['n_small_1c4g_5m']}` ({100.0 * summary['n_small_1c4g_5m'] / n_sl:.1f}%) were 1-core `<=4 GiB, <=5 min` (`{summary['small_5m_run_h']:.2f} h` run vs `{summary['small_5m_wait_h']:.2f} h` wait)",
        "",
        "## Top 16 Tasks (Requested vs Used)",
        "",
        "| Stage | Task | N | Req/Eff Cores (CPU%) | Req/Max Used GiB (Mem%) | Req/Max Wall h (Wall%) | Wait h |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for r in summary["ranked_tasks"][:16]:
        req_wh = r["req_wall_sec"] / 3600.0
        max_wh = r["max_job_sec"] / 3600.0
        wall_s = f"{req_wh:.2f} / {max_wh:.2f} ({r['wall_eff_pct']:.0f}%)" if req_wh > 0 else f"— / {max_wh:.2f}"
        lines.append(
            f"| `{r['stage']}` | `{r['name']}` | {r['n_jobs']} | "
            f"{r['req_cores']:.0f} / {r['eff_threads']:.1f} ({r['cpu_eff_pct']:.1f}%) | "
            f"{r['req_mem_gb']:.1f} / {r['max_used_mem_gb']:.1f} ({r['mem_eff_pct']:.1f}%) | "
            f"{wall_s} | {r['wait_hours']:.2f} |"
        )
    (out_dir / "issue_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _annotate_named(
    ax: Any,
    points: list[tuple[float, float, str, str]],
    placements: dict[str, tuple[tuple[float, float], str]],
) -> None:
    """Place exact-name cluster callouts at explicit data-space text positions with clean leader lines."""
    by_name: dict[str, list[tuple[float, float]]] = defaultdict(list)
    for x, y, name, _st in points:
        if x > 0 and y > 0:
            by_name[name].append((x, y))
    for name, (txy, label) in placements.items():
        coords = by_name.get(name)
        if not coords:
            continue
        mx = _median([c[0] for c in coords])
        my = _median([c[1] for c in coords])
        ax.annotate(
            label,
            xy=(mx, my),
            xytext=txy,
            textcoords="data",
            fontsize=7.3,
            fontweight="normal",
            color="#111111",
            bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#888888", alpha=0.92, lw=0.65),
            arrowprops=dict(arrowstyle="-", color="#555555", lw=0.75, shrinkA=0, shrinkB=2.5),
            zorder=6,
        )


def _save_fig(fig: Any, out_dir: Path, stem: str, formats: list[str], dpi: int) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(out_dir / f"{stem}.{fmt}", dpi=dpi, bbox_inches="tight", facecolor="white")


def render_plots(
    stages: list[dict[str, Any]],
    tasks: list[dict[str, Any]],
    hotspots: list[dict[str, Any]],
    summary: dict[str, Any],
    out_dir: Path,
    title_prefix: str,
    formats: list[str],
    dpi: int,
) -> None:
    import random
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    plt.rcParams.update({
        "font.size": 9,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "legend.frameon": True,
        "legend.framealpha": 0.9,
        "legend.edgecolor": "#cccccc",
    })

    jobs = [h for h in hotspots if h.get("kind") == "job"]
    present_stages = [s for s in STAGE_ORDER if any(j.get("stage") == s for j in jobs)]
    stage_handles = [
        Patch(facecolor=STAGE_COLORS[s], edgecolor="none", label=STAGE_LABELS[s])
        for s in present_stages
    ]
    status_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#555555", markersize=5.5, label="Completed"),
        Line2D([0], [0], marker="x", color="#333333", lw=0, markersize=5.5, markeredgewidth=1.2, label="Failed/Timeout/OOM"),
    ]

    # --- Figure 1: Job-level Requested vs Used Parity (1x3) ---
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.5))
    fig.subplots_adjust(wspace=0.25, bottom=0.20, top=0.82)

    # Panel A: Memory
    ax = axes[0]
    mem_pts: list[tuple[float, float, str, str]] = []
    mem_vals: list[float] = []
    for j in jobs:
        rx, ry = j["req_mem_gb"], j["used_mem_gb"]
        if rx <= 0 or ry <= 0:
            continue
        st = str(j.get("stage") or "07_other")
        is_fail = str(j.get("status") or "") in FAIL_STATUSES
        ax.scatter(
            rx, ry,
            c=STAGE_COLORS.get(st, "#7F7F7F"),
            marker="x" if is_fail else "o",
            s=36 if is_fail else 18,
            alpha=0.85 if is_fail else 0.52,
            linewidths=1.1 if is_fail else 0.0,
            zorder=3 if is_fail else 2,
        )
        mem_pts.append((rx, ry, str(j.get("name") or ""), st))
        mem_vals.extend([rx, ry])
    ax.set_xscale("log"); ax.set_yscale("log")
    if mem_vals:
        lo = max(0.05, min(mem_vals) * 0.7)
        hi = max(mem_vals) * 1.45
        xs = [lo, hi]
        ax.plot(xs, xs, color="#222222", lw=1.0, ls="-", label="100%")
        ax.plot(xs, [v * 0.25 for v in xs], color="#666666", lw=0.8, ls="--", label="25%")
        ax.plot(xs, [v * 0.10 for v in xs], color="#999999", lw=0.8, ls=":", label="10%")
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ax.text(hi * 0.65, hi * 0.76, "100%", fontsize=7, color="#222222", rotation=38)
        ax.text(hi * 0.62, hi * 0.165, "25%", fontsize=7, color="#555555", rotation=38)
        ax.text(hi * 0.62, hi * 0.068, "10%", fontsize=7, color="#777777", rotation=38)
    _annotate_named(
        ax,
        mem_pts,
        {
            "make_vg_indexes": ((1.1, 310.0), "make_vg_indexes\n(189 → 129 GiB med)"),
            "cactus_cons": ((4.5, 48.0), "cactus_cons\n(626 → 27 GiB med)"),
            "minigraph_construct": ((0.18, 12.0), "minigraph_construct\n(158 → 29 GiB med)"),
            "filter_paf_deletions": ((18.0, 0.22), "filter_paf_deletions\n(198 → 4.9 GiB med)"),
            "vg_to_gfa": ((0.16, 1.5), "vg_to_gfa"),
        },
    )
    ax.set_xlabel("Requested memory (GiB)")
    ax.set_ylabel("Used peak memory (GiB, max process/cgroup)")
    ax.set_title("A. Memory: requested vs used")

    # Panel B: Walltime
    ax = axes[1]
    wt_pts: list[tuple[float, float, str, str]] = []
    wt_vals: list[float] = []
    for j in jobs:
        rx, ry = j["req_wall_sec"] / 60.0, j["wall_sec"] / 60.0
        if rx <= 0 or ry <= 0:
            continue
        st = str(j.get("stage") or "07_other")
        is_fail = str(j.get("status") or "") in FAIL_STATUSES
        ax.scatter(
            rx, ry,
            c=STAGE_COLORS.get(st, "#7F7F7F"),
            marker="x" if is_fail else "o",
            s=36 if is_fail else 18,
            alpha=0.85 if is_fail else 0.50,
            linewidths=1.1 if is_fail else 0.0,
            zorder=3 if is_fail else 2,
        )
        wt_pts.append((rx, ry, str(j.get("name") or ""), st))
        wt_vals.extend([rx, ry])
    ax.set_xscale("log"); ax.set_yscale("log")
    if wt_vals:
        lo = max(0.02, min(wt_vals) * 0.7)
        hi = max(wt_vals) * 1.45
        xs = [lo, hi]
        ax.plot(xs, xs, color="#222222", lw=1.0, ls="-")
        ax.plot(xs, [v * 0.25 for v in xs], color="#666666", lw=0.8, ls="--")
        ax.plot(xs, [v * 0.05 for v in xs], color="#999999", lw=0.8, ls=":")
        ax.axvline(30.0, color="#0072B2", lw=0.8, ls="-.", alpha=0.65)
        ax.text(30.0 * 1.07, lo * 1.6, "WALLTIME_MIN\n(30 min)", fontsize=6.6, color="#0072B2", va="bottom")
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ax.text(hi * 0.58, hi * 0.72, "100%", fontsize=7, color="#222222", rotation=38)
        ax.text(hi * 0.58, hi * 0.16, "25%", fontsize=7, color="#555555", rotation=38)
        ax.text(hi * 0.58, hi * 0.032, "5%", fontsize=7, color="#777777", rotation=38)
    _annotate_named(
        ax,
        wt_pts,
        {
            "minigraph_map_one": ((0.22, 400.0), "minigraph_map_one\n(184 → 171 min med)"),
            "make_vg_indexes": ((0.22, 85.0), "make_vg_indexes\n(428 → 157 min med)"),
            "cactus_cons": ((0.18, 14.0), "cactus_cons\n(158 → 12 min med)"),
            "minigraph_construct": ((180.0, 1.4), "minigraph_construct"),
            "export_pruned_minigraph_gfa_wrapper": ((110.0, 0.08), "export_pruned_gfa"),
        },
    )
    ax.set_xlabel("Requested walltime (minutes, sacct Timelimit)")
    ax.set_ylabel("Used walltime (minutes, ElapsedRaw)")
    ax.set_title("B. Walltime: requested vs used")

    # Panel C: Threads
    ax = axes[2]
    rng = random.Random(42)
    tier_eff: dict[int, list[float]] = defaultdict(list)
    thr_pts: list[tuple[float, float, str, str]] = []
    max_c = 4.0
    for j in jobs:
        rc = j["req_cores"]
        et = j["eff_threads"]
        if rc <= 0 or et <= 0:
            continue
        max_c = max(max_c, rc, et)
        st = str(j.get("stage") or "07_other")
        is_fail = str(j.get("status") or "") in FAIL_STATUSES
        jx = rc + rng.uniform(-0.35, 0.35) * max(0.3, min(1.0, rc / 8.0))
        ax.scatter(
            jx, et,
            c=STAGE_COLORS.get(st, "#7F7F7F"),
            marker="x" if is_fail else "o",
            s=34 if is_fail else 18,
            alpha=0.85 if is_fail else 0.52,
            linewidths=1.1 if is_fail else 0.0,
            zorder=3 if is_fail else 2,
        )
        tier_eff[int(round(rc))].append(et)
        thr_pts.append((rc, et, str(j.get("name") or ""), st))
    top_c = max_c * 1.08
    ax.plot([0, top_c], [0, top_c], color="#222222", lw=1.0, ls="-")
    for tier, vals in sorted(tier_eff.items()):
        med = _median(vals)
        hw = max(0.45, tier * 0.04)
        ax.plot([tier - hw, tier + hw], [med, med], color="#111111", lw=2.1, zorder=4)
    if thr_pts:
        _annotate_named(
            ax,
            thr_pts,
            {
                "minigraph_map_batch": ((11.5, 23.5), "minigraph_map_batch (13.6)"),
                "cactus_cons": ((15.5, 16.0), "cactus_cons (8.0)"),
                "make_haplo_index": ((17.5, 10.6), "make_haplo_index (2.2)"),
                "deconstruct": ((18.5, 7.6), "deconstruct (1.7)"),
                "make_giraffe_indexes": ((16.8, 4.6), "make_giraffe_indexes (1.8)"),
                "make_vg_indexes": ((16.8, 1.6), "make_vg_indexes (1.5)"),
            },
        )
    ax.set_xlim(0, top_c); ax.set_ylim(0, top_c)
    ax.set_xlabel("Requested cores (ReqCPUS)")
    ax.set_ylabel("Effective used threads (TotalCPU / Elapsed)")
    ax.set_title("C. Threads: requested vs effective used")

    fig.suptitle(f"{title_prefix} — Requested vs Used Compute per SLURM Job", fontsize=13, fontweight="bold", y=0.95)
    fig.legend(handles=stage_handles + status_handles, loc="lower center", ncol=min(9, len(stage_handles) + 2), bbox_to_anchor=(0.5, 0.015), fontsize=8.2)
    _save_fig(fig, out_dir, "01_requested_vs_used_parity", formats, dpi)
    plt.close(fig)

    # --- Figure 2: Top 16 Task Dumbbell / Comparison (1x3) ---
    top_tasks = list(reversed(summary["ranked_tasks"][:16]))
    n_t = max(1, len(top_tasks))
    fig, axes = plt.subplots(1, 3, figsize=(16.5, max(5.2, 0.43 * n_t + 1.8)), sharey=True)
    fig.subplots_adjust(wspace=0.14, left=0.19, bottom=0.15, top=0.86)
    ys = list(range(n_t))
    names = [f"{r['name']} (n={r['n_jobs']})" for r in top_tasks]

    # Col 1: Memory
    ax = axes[0]
    max_mx = max((max(r["req_mem_gb"], r["max_used_mem_gb"]) for r in top_tasks), default=1.0)
    for y, r in zip(ys, top_tasks):
        col = STAGE_COLORS.get(str(r["stage"]), "#7F7F7F")
        ax.barh(y, r["req_mem_gb"], height=0.62, color=col, alpha=0.22, edgecolor=col, lw=0.7)
        ax.barh(y, r["max_used_mem_gb"], height=0.40, color=col, alpha=0.92)
        if r["max_proc_mem_gb"] > 0 and r["max_cgroup_mem_gb"] > 0 and abs(r["max_cgroup_mem_gb"] - r["max_proc_mem_gb"]) > 2.0:
            ax.plot(r["max_proc_mem_gb"], y, marker="d", color="white", markeredgecolor="#111111", markersize=4.8, zorder=5)
        ax.text(max(r["req_mem_gb"], r["max_used_mem_gb"]) + max_mx * 0.015, y, f"{r['mem_eff_pct']:.0f}%", va="center", fontsize=7.6, color="#222222")
    ax.set_yticks(ys); ax.set_yticklabels(names, fontsize=8.3)
    ax.set_xlim(0, max_mx * 1.18)
    ax.set_xlabel("GiB (light = requested, solid = max used)")
    ax.set_title("Memory (GiB, ◆ = proc peak)")
    ax.grid(axis="y", visible=False)

    # Col 2: Threads
    ax = axes[1]
    max_cx = max((max(r["req_cores"], r["eff_threads"]) for r in top_tasks), default=1.0)
    for y, r in zip(ys, top_tasks):
        col = STAGE_COLORS.get(str(r["stage"]), "#7F7F7F")
        ax.barh(y, r["req_cores"], height=0.62, color=col, alpha=0.22, edgecolor=col, lw=0.7)
        ax.barh(y, r["eff_threads"], height=0.40, color=col, alpha=0.92)
        ax.text(max(r["req_cores"], r["eff_threads"]) + max_cx * 0.018, y, f"{r['eff_threads']:.1f}/{r['req_cores']:.0f}", va="center", fontsize=7.6, color="#222222")
    ax.set_xlim(0, max_cx * 1.24)
    ax.set_xlabel("Threads (light = req cores, solid = mean eff)")
    ax.set_title("Threads (mean CPU-h / worker-h)")
    ax.grid(axis="y", visible=False)

    # Col 3: Walltime
    ax = axes[2]
    max_wx = max((max(r["req_wall_sec"], r["max_job_sec"]) / 3600.0 for r in top_tasks), default=1.0)
    for y, r in zip(ys, top_tasks):
        col = STAGE_COLORS.get(str(r["stage"]), "#7F7F7F")
        rq = r["req_wall_sec"] / 3600.0
        mx = r["max_job_sec"] / 3600.0
        md = r["median_job_sec"] / 3600.0
        if rq > 0:
            ax.barh(y, rq, height=0.62, color=col, alpha=0.22, edgecolor=col, lw=0.7)
        ax.barh(y, mx, height=0.40, color=col, alpha=0.92)
        if md > 0:
            ax.plot([md, md], [y - 0.25, y + 0.25], color="#111111", lw=1.6, zorder=5)
        lbl = f"{r['wall_eff_pct']:.0f}%" if rq > 0 else f"{mx:.2f}h"
        ax.text(max(rq, mx) + max_wx * 0.018, y, lbl, va="center", fontsize=7.6, color="#222222")
    ax.set_xlim(0, max_wx * 1.20)
    ax.set_xlabel("Hours (light = req max, solid = max, | = median)")
    ax.set_title("Walltime (hours per job)")
    ax.grid(axis="y", visible=False)

    fig.suptitle(f"{title_prefix} — Top {len(top_tasks)} Tasks Ranked by Reserved Resource Footprint", fontsize=12.8, fontweight="bold", y=0.95)
    fig.legend(handles=stage_handles, loc="lower center", ncol=min(7, len(stage_handles)), bbox_to_anchor=(0.56, 0.015), fontsize=8.3)
    _save_fig(fig, out_dir, "02_task_requested_vs_used_dumbbell", formats, dpi)
    plt.close(fig)

    # --- Figure 3: Stranded Cluster Budget & Queue Overhead (2x2) ---
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.5))
    fig.subplots_adjust(wspace=0.28, hspace=0.34, top=0.89, bottom=0.08)

    plot_stages = [s for s in STAGE_ORDER if s != "07_other" and (summary["stage_cpu_alloc"].get(s, 0) > 0 or summary["stage_mem_alloc"].get(s, 0) > 0)]
    if not plot_stages:
        plot_stages = [s for s in STAGE_ORDER if summary["stage_cpu_alloc"].get(s, 0) > 0]
    x_idx = list(range(len(plot_stages)))
    x_lbls = [STAGE_LABELS[s] for s in plot_stages]

    # Panel A: CPU-hours
    ax = axes[0, 0]
    alloc_cpu = [summary["stage_cpu_alloc"].get(s, 0.0) for s in plot_stages]
    used_cpu = [summary["stage_cpu_used"].get(s, 0.0) for s in plot_stages]
    for i, s in enumerate(plot_stages):
        col = STAGE_COLORS[s]
        ax.bar(i - 0.19, alloc_cpu[i], width=0.36, color=col, alpha=0.28, edgecolor=col, lw=0.8, label="Reserved" if i == 0 else None)
        ax.bar(i + 0.19, used_cpu[i], width=0.36, color=col, alpha=0.92, label="Burned" if i == 0 else None)
        if alloc_cpu[i] > 0:
            ax.text(i, max(alloc_cpu[i], used_cpu[i]) * 1.02 + 2, f"{100.0 * used_cpu[i] / alloc_cpu[i]:.0f}%", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x_idx); ax.set_xticklabels(x_lbls, rotation=18, ha="right", fontsize=8.3)
    ax.set_ylabel("CPU-hours")
    stranded_cpu = max(0.0, summary["total_cpu_alloc"] - summary["total_cpu_used"])
    ax.set_title(f"A. CPU-hours by stage ({stranded_cpu:.0f} CPU-h stranded)")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(axis="x", visible=False)

    # Panel B: Memory GiB-hours
    ax = axes[0, 1]
    alloc_mem = [summary["stage_mem_alloc"].get(s, 0.0) for s in plot_stages]
    used_mem = [summary["stage_mem_used"].get(s, 0.0) for s in plot_stages]
    for i, s in enumerate(plot_stages):
        col = STAGE_COLORS[s]
        ax.bar(i - 0.19, alloc_mem[i], width=0.36, color=col, alpha=0.28, edgecolor=col, lw=0.8, label="Reserved" if i == 0 else None)
        ax.bar(i + 0.19, used_mem[i], width=0.36, color=col, alpha=0.92, label="Peak-used" if i == 0 else None)
        if alloc_mem[i] > 0:
            ax.text(i, max(alloc_mem[i], used_mem[i]) * 1.02 + 50, f"{100.0 * used_mem[i] / alloc_mem[i]:.0f}%", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x_idx); ax.set_xticklabels(x_lbls, rotation=18, ha="right", fontsize=8.3)
    ax.set_ylabel("GiB-hours")
    stranded_mem = max(0.0, summary["total_mem_alloc"] - summary["total_mem_used"])
    ax.set_title(f"B. Memory GiB-hours by stage ({stranded_mem:.0f} GiB-h stranded)")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(axis="x", visible=False)

    # Panel C: Queue wait vs worker hours (top 12 tasks)
    ax = axes[1, 0]
    wt_tasks = sorted(summary["ranked_tasks"], key=lambda r: -(r["wait_hours"] + r["worker_hours"]))[:12]
    wt_tasks = list(reversed(wt_tasks))
    y_c = list(range(len(wt_tasks)))
    for y, r in zip(y_c, wt_tasks):
        col = STAGE_COLORS.get(str(r["stage"]), "#7F7F7F")
        ax.barh(y - 0.18, r["wait_hours"], height=0.34, color="#B22222", alpha=0.72, label="Queue wait" if y == y_c[0] else None)
        ax.barh(y + 0.18, r["worker_hours"], height=0.34, color=col, alpha=0.90, label="Worker runtime" if y == y_c[0] else None)
    ax.set_yticks(y_c)
    ax.set_yticklabels([r["name"] if len(r["name"]) <= 24 else r["name"][:22] + "…" for r in wt_tasks], fontsize=7.9)
    ax.set_xlabel("Hours (summed across jobs)")
    ax.set_title(f"C. Queue wait vs active time (total wait: {summary['total_wait_h']:.1f} h)")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(axis="y", visible=False)

    # Panel D: Job runtime histogram + CDF (log x)
    ax = axes[1, 1]
    durs = sorted(j["wall_sec"] for j in jobs if j["wall_sec"] > 0.0)
    if durs:
        log_lo = max(-0.2, math.log10(max(0.5, durs[0])))
        log_hi = max(log_lo + 1.0, math.log10(durs[-1]) + 0.15)
        n_bins = 28
        edges = [10.0 ** (log_lo + i * (log_hi - log_lo) / n_bins) for i in range(n_bins + 1)]
        counts = [0] * n_bins
        for d in durs:
            idx = min(n_bins - 1, max(0, int((math.log10(max(0.5, d)) - log_lo) / (log_hi - log_lo) * n_bins)))
            counts[idx] += 1
        widths = [edges[i + 1] - edges[i] for i in range(n_bins)]
        ax.bar(edges[:-1], counts, width=widths, align="edge", color="#0072B2", alpha=0.58, edgecolor="white", lw=0.4)
        ax.set_xscale("log")
        ax.axvline(60.0, color="#D55E00", lw=1.3, ls="--")
        ax.axvline(300.0, color="#CC79A7", lw=1.3, ls="--")
        ax2 = ax.twinx()
        ax2.spines["top"].set_visible(False)
        cdf_y = [100.0 * (i + 1) / len(durs) for i in range(len(durs))]
        ax2.plot(durs, cdf_y, color="#111111", lw=1.5, label="Cumulative %")
        ax2.set_ylim(0, 105)
        ax2.set_ylabel("Cumulative % of jobs")
        p60 = 100.0 * summary["n_micro_60s"] / len(durs)
        p5m = 100.0 * summary["n_small_1c4g_5m"] / len(durs)
        ax.text(
            0.97, 0.22,
            f"1-core ≤60 s: {summary['n_micro_60s']} ({p60:.1f}%)\n"
            f"  run {summary['micro_60s_run_h']:.1f} h vs wait {summary['micro_60s_wait_h']:.1f} h\n"
            f"1-core ≤4 GiB, ≤5 m: {summary['n_small_1c4g_5m']} ({p5m:.1f}%)\n"
            f"  run {summary['small_5m_run_h']:.1f} h vs wait {summary['small_5m_wait_h']:.1f} h",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#999999", alpha=0.92),
        )
        ax.text(60.0 * 1.12, max(counts) * 0.94, "60 s", color="#D55E00", fontsize=7.6, fontweight="bold")
        ax.text(
            300.0 * 1.14, max(counts) * 0.72, "5 min", color="#CC79A7", fontsize=7.6, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85),
        )
    ax.set_xlabel("Job runtime (seconds, log scale)")
    ax.set_ylabel("Number of SLURM jobs")
    ax.set_title(f"D. Job runtime distribution (n={len(durs)} SLURM jobs)")

    fig.suptitle(f"{title_prefix} — Stranded Cluster Budget & Queue Overhead", fontsize=13.2, fontweight="bold", y=0.96)
    _save_fig(fig, out_dir, "03_stranded_cluster_budget_and_queue_cost", formats, dpi)
    plt.close(fig)

    # --- Figure 4: Per-chromosome scaling profiles (1x3) ---
    def _best_by_chrom(pred) -> dict[str, dict[str, Any]]:
        grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for j in jobs:
            if not pred(str(j.get("name") or "")):
                continue
            ch = _norm_chrom(str(j.get("target") or ""))
            if ch:
                grouped[ch].append(j)
        out: dict[str, dict[str, Any]] = {}
        for ch, lst in grouped.items():
            # Prefer completed longest job if multiple retries exist for the same chromosome.
            comp = [x for x in lst if x.get("status") == "COMPLETED"] or lst
            out[ch] = max(comp, key=lambda x: x["wall_sec"])
        return out

    cons_chr = _best_by_chrom(lambda n: "cactus_cons" in n.lower())
    mapb_chr = _best_by_chrom(lambda n: "minigraph_map_batch" in n.lower())
    vggfa_chr = _best_by_chrom(lambda n: "vg_to_gfa" in n.lower())
    clip_chr = _best_by_chrom(lambda n: n.lower() in ("clip_vg", "vg_clip_vg"))

    all_chroms = sorted(set(cons_chr) | set(mapb_chr) | set(vggfa_chr) | set(clip_chr), key=_chrom_sort_key)
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))
    fig.subplots_adjust(wspace=0.22, bottom=0.20, top=0.83)

    if all_chroms:
        cx = list(range(len(all_chroms)))
        def _tick_chroms(ax_obj: Any) -> None:
            ax_obj.set_xticks(cx)
            ax_obj.set_xticklabels(all_chroms, rotation=55, ha="right", fontsize=7.0)
            ax_obj.grid(axis="x", visible=False)

        # Panel A: cactus_consolidated memory
        ax = axes[0]
        if cons_chr:
            xs_c = [cx[all_chroms.index(c)] for c in all_chroms if c in cons_chr]
            rq = [cons_chr[c]["req_mem_gb"] for c in all_chroms if c in cons_chr]
            cg = [cons_chr[c]["cgroup_rss_gb"] for c in all_chroms if c in cons_chr]
            pk = [cons_chr[c]["peak_mem_gb"] for c in all_chroms if c in cons_chr]
            ax.plot(xs_c, rq, "o-", color="#D55E00", lw=1.6, ms=4, label="Requested")
            if any(v > 0 for v in cg):
                ax.plot(xs_c, cg, "s-", color="#0072B2", lw=1.5, ms=3.8, label="Cgroup MaxRSS")
            if any(v > 0 for v in pk):
                ax.plot(xs_c, pk, "^--", color="#009E73", lw=1.2, ms=3.6, label="Process peak")
            ax.legend(fontsize=7.6, loc="upper right")
        else:
            ax.text(0.5, 0.5, "No cactus_cons\nchromosome targets", ha="center", va="center", transform=ax.transAxes)
        _tick_chroms(ax)
        ax.set_ylabel("Memory (GiB)")
        ax.set_title("A. cactus_cons memory by chromosome")

        # Panel B: effective threads for cactus_cons & minigraph_map_batch
        ax = axes[1]
        plotted_b = False
        if cons_chr:
            xs_c = [cx[all_chroms.index(c)] for c in all_chroms if c in cons_chr]
            et = [cons_chr[c]["eff_threads"] for c in all_chroms if c in cons_chr]
            ax.plot(xs_c, et, "o-", color="#D55E00", lw=1.5, ms=3.8, label="cactus_cons eff threads")
            plotted_b = True
        if mapb_chr:
            xs_m = [cx[all_chroms.index(c)] for c in all_chroms if c in mapb_chr]
            et_m = [mapb_chr[c]["eff_threads"] for c in all_chroms if c in mapb_chr]
            ax.plot(xs_m, et_m, "s-", color="#E69F00", lw=1.5, ms=3.8, label="map_batch eff threads")
            plotted_b = True
        if plotted_b:
            req_line = max(
                [cons_chr[c]["req_cores"] for c in cons_chr] + [mapb_chr[c]["req_cores"] for c in mapb_chr] + [32.0]
            )
            ax.axhline(req_line, color="#222222", lw=1.0, ls="--", label=f"Requested ({req_line:.0f})")
            ax.set_ylim(0, req_line * 1.12)
            ax.legend(fontsize=7.6, loc="upper left", bbox_to_anchor=(0.01, 0.90))
        else:
            ax.text(0.5, 0.5, "No chromosome-tagged\ncompute jobs", ha="center", va="center", transform=ax.transAxes)
        _tick_chroms(ax)
        ax.set_ylabel("Effective threads (TotalCPU / Elapsed)")
        ax.set_title("B. Thread utilization by chromosome")

        # Panel C: vg_to_gfa memory (or fallback to clip_vg runtime)
        ax = axes[2]
        if vggfa_chr:
            xs_v = [cx[all_chroms.index(c)] for c in all_chroms if c in vggfa_chr]
            rq_v = [vggfa_chr[c]["req_mem_gb"] for c in all_chroms if c in vggfa_chr]
            us_v = [vggfa_chr[c]["used_mem_gb"] for c in all_chroms if c in vggfa_chr]
            ax.bar([i - 0.19 for i in xs_v], rq_v, width=0.38, color="#0072B2", alpha=0.28, edgecolor="#0072B2", lw=0.6, label="Requested")
            ax.bar([i + 0.19 for i in xs_v], us_v, width=0.38, color="#0072B2", alpha=0.92, label="Max used")
            ax.set_ylabel("Memory (GiB)")
            ax.set_title("C. vg_to_gfa memory by chromosome")
            ax.legend(fontsize=7.6, loc="upper right")
        elif clip_chr:
            xs_cl = [cx[all_chroms.index(c)] for c in all_chroms if c in clip_chr]
            wm_cl = [clip_chr[c]["wall_sec"] / 60.0 for c in all_chroms if c in clip_chr]
            ax.bar(xs_cl, wm_cl, width=0.62, color="#0072B2", alpha=0.88)
            ax.set_ylabel("Runtime (minutes, 1 core)")
            ax.set_title("C. clip_vg / vg_clip_vg runtime by chromosome")
        else:
            ax.text(0.5, 0.5, "No vg_to_gfa or clip_vg\nchromosome targets", ha="center", va="center", transform=ax.transAxes)
        _tick_chroms(ax)
    else:
        for ax in axes:
            ax.text(0.5, 0.5, "No chromosome-tagged jobs found\nin command_hotspots.tsv", ha="center", va="center", transform=ax.transAxes)

    fig.suptitle(f"{title_prefix} — Per-Chromosome Scaling Profiles", fontsize=13, fontweight="bold", y=0.95)
    _save_fig(fig, out_dir, "04_chromosome_scaling_profiles", formats, dpi)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Plot requested-vs-used compute metrics from Cactus benchmark TSVs.")
    parser.add_argument("--logs-dir", type=Path, help="Directory containing step_timings.tsv and command_hotspots.tsv")
    parser.add_argument("--timings", type=Path, help="Path to step_timings.tsv")
    parser.add_argument("--hotspots", type=Path, help="Path to command_hotspots.tsv")
    parser.add_argument("--out-dir", type=Path, required=True, help="Output directory for plots and summaries")
    parser.add_argument("--title-prefix", default="Cactus Pangenome", help="Title prefix for figures and issue summary")
    parser.add_argument("--formats", nargs="+", default=["png", "svg"], help="Output image formats (default: png svg)")
    parser.add_argument("--dpi", type=int, default=220, help="Raster DPI for PNG outputs (default: 220)")
    args = parser.parse_args(argv)

    timings_p = args.timings or (args.logs_dir / "step_timings.tsv" if args.logs_dir else None)
    hotspots_p = args.hotspots or (args.logs_dir / "command_hotspots.tsv" if args.logs_dir else None)
    if timings_p is None or hotspots_p is None:
        parser.error("Provide --logs-dir or both --timings and --hotspots")
    if not timings_p.is_file():
        raise SystemExit(f"ERROR: timings file not found: {timings_p}")
    if not hotspots_p.is_file():
        raise SystemExit(f"ERROR: hotspots file not found: {hotspots_p}")

    stages, tasks, hotspots = load_benchmark_tables(timings_p, hotspots_p)
    summary = summarize_resource_efficiency(stages, tasks, hotspots)
    write_summary_artifacts(args.out_dir, summary, args.title_prefix)
    render_plots(stages, tasks, hotspots, summary, args.out_dir, args.title_prefix, args.formats, args.dpi)
    print(f"Wrote 4 figures ({', '.join(args.formats)}), resource_summary.tsv, and issue_summary.md to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
