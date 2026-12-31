#!/usr/bin/env python3
"""Extract stage timings, efficiency metrics, and command hotspots from Cactus/Toil logs and raw stats."""
from __future__ import annotations

import argparse, json, math, re, shlex, sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

STAGES = ("01_preprocess", "02_minigraph", "03_graphmap", "04_graphmap_split", "05_cactus_align", "06_graphmap_join", "07_other")
STAGE_COLS = (
    "scope", "stage", "name", "n_jobs", "wall_sec", "wall_hm", "worker_hours", "cpu_hours",
    "req_cores", "cpu_eff_pct", "wait_hours", "req_mem_gb", "median_mem_gb", "max_mem_gb",
    "mem_eff_pct", "median_job_sec", "max_job_sec", "straggler_ratio",
)
HOT_COLS = ("kind", "stage", "name", "target", "slurm_job_id", "status", "wall_sec", "wall_hm", "req_cores", "req_mem_gb", "peak_mem_gb", "detail")
TS_RE = re.compile(r"(\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}:\d{2}(?:[.,]\d+)?(?:Z|[+-]\d{2}:?\d{2})?)")
ISSUED_RE = re.compile(r"Issued job\s+['\"]?([^'\"\s]+)['\"]?(?:\s+(\S+))?\s+with job batch system ID:\s*(\S+)(?:.*?memory:\s*([\d.]+\s*[KMGT]?i?B?))?(?:.*?cores:\s*([\d.]+))?", re.I)
ENDED_RE = re.compile(r"(Job ended:?|Completely failed job)\s+['\"]?([^'\"\s]+)['\"]?(?:\s+(\S+))?", re.I)
RT_OK_RE = re.compile(r"Successfully ran:?\s+['\"]?(.+?)['\"]?(?:\s+in\s+(\d+:\d{2}:\d{2}(?:\.\d+)?|\d+(?:\.\d+)?)\s*(?:s|sec|seconds)?\b(?:.*?\band\s+([\d.]+\s*[KMGT]?i?B?))?|\s*$)", re.I)
RT_FAIL_RE = re.compile(r"Command\s+(.+?)\s+exited\s+(?:with\s+)?(?:status\s+)?(-?\d+)", re.I)
KB_MEM_RE = re.compile(r"CACTUS-LOGGED-MEMORY-IN-KB:\s*(\d+)")
MEM_RE = re.compile(r"([\d.]+)\s*([KMGT]?)(i?B?)", re.I)
TARGET_EXT_RE = re.compile(r"\.(?:vg|hal|paf|gfa|gbz|vcf|fa|fasta|seqfile)(?:\.gz)?$", re.I)
MEM_SCALE = {"": 1 / 1024**3, "K": 1 / 1024**2, "M": 1 / 1024, "G": 1.0, "T": 1024.0}


def fmt_hm(sec: float | None) -> str:
    if sec is None or sec < 0 or math.isnan(sec): return "NA"
    h, rem = divmod(int(round(sec)), 3600)
    return f"{h:02d}:{rem // 60:02d}:{rem % 60:02d}"


def mem_str_gb(raw: str | None) -> float:
    m = MEM_RE.match((raw or "").strip())
    return float(m.group(1)) * MEM_SCALE[m.group(2).upper()] if m else 0.0


def raw_mem_gb(val: float) -> float:
    return 0.0 if val <= 0 else val / (1024.0**3 if val > 1e7 else 1024.0**2)


def dur_sec(raw: str | None) -> float:
    s = (raw or "").strip()
    if not s: return 0.0
    if ":" in s:
        p = [float(x) for x in s.split(":")]
        return p[0] * 3600 + p[1] * 60 + p[2] if len(p) == 3 else p[0] * 60 + p[1]
    return float(s)


def pct(num: float, den: float) -> str:
    return f"{100.0 * num / den:.1f}" if num > 0 and den > 0 else ""


def median(vals: list[float]) -> float:
    s, n = sorted(vals), len(vals)
    return 0.0 if not n else (s[n // 2] + s[(n - 1) // 2]) / 2.0


def classify(name: str) -> str:
    low = name.lower()
    if any(k in low for k in ("sanitize", "check_unique", "checkunique", "preprocess", "mask")): return "01_preprocess"
    if any(k in low for k in ("rgfa_split", "rgfa-split", "graphmap_split", "chrom_split", "split_gfa")): return "04_graphmap_split"
    if "minigraph_construct" in low or ("minigraph" in low and not any(k in low for k in ("map", "split", "join"))): return "02_minigraph"
    if any(k in low for k in ("minigraph_map", "paf_filter", "filter_paf", "filter-paf", "unalign")) or ("graphmap" in low and "split" not in low and "join" not in low): return "03_graphmap"
    if any(k in low for k in ("consolidated", "cactus_cons", "blast", "caf", "abpoa", "poa", "bar", "hal2vg", "hal_merge", "halappend", "kegalign", "lastz")): return "05_cactus_align"
    if any(k in low for k in ("graphmap_join", "vg_join", "clip", "vg_filter", "gfaffix", "unchop", "gbwt", "giraffe", "haplo", "gbz", "zip", "index", "dist", "vcf", "snarl", "deconstruct", "vg_")): return "06_graphmap_join"
    return "07_other"


def unwrap_cmd(cmd_text: str) -> tuple[str, str]:
    """Return (subcommand-aware tool name, target stem hint)."""
    cleaned = cmd_text.replace('\\"', '"') if '\\"' in cmd_text else cmd_text
    try: toks = shlex.split(cleaned)
    except ValueError: toks = cleaned.split()
    i = 0
    while i < len(toks):
        base = Path(toks[i]).name
        if base in ("time", "env", "nohup"):
            i += 1
            while i < len(toks) and (toks[i].startswith("-") or ("=" in toks[i] and base == "env")):
                i += 2 if toks[i] in ("-f", "-o", "--format", "--output") else 1
            continue
        if base in ("bash", "sh") and i + 2 < len(toks) and toks[i + 1] == "-c": return unwrap_cmd(toks[i + 2])
        break
    if i >= len(toks): return "unknown", ""
    tool, args = Path(toks[i]).name, toks[i + 1 :]
    if tool == "vg" and args and re.match(r"^[a-z][a-z0-9_-]*$", args[0]): tool, args = f"vg_{args[0]}", args[1:]
    cands = [TARGET_EXT_RE.sub("", Path(a).name) for a in args if not a.startswith("-") and TARGET_EXT_RE.search(a)]
    target = next((c for c in cands if c.lower() == "chrother" or re.match(r"^(?:chr)?(?:[1-9]\d?|X|Y|MT?)$", c, re.I)), cands[0] if cands else "")
    return tool, target


def parse_ts(line: str) -> float | None:
    m = TS_RE.search(line)
    if not m: return None
    raw = re.sub(r"([+-]\d{2})(\d{2})$", r"\1:\2", m.group(1).replace(",", ".").replace("Z", "+00:00"))
    try:
        dt = datetime.fromisoformat(raw)
        return (dt if dt.tzinfo else dt.replace(tzinfo=timezone.utc)).timestamp()
    except ValueError: return None


def parse_log(log_path: Path | None) -> tuple[dict[str, float], float | None, list[dict[str, Any]], list[dict[str, Any]]]:
    if not log_path or not log_path.exists(): return {}, None, [], []
    bounds: dict[str, list[float]] = {}; all_lo = all_hi = None
    open_jobs: dict[str, dict[str, Any]] = {}; jobs: list[dict[str, Any]] = []; cmds: list[dict[str, Any]] = []
    def mark(stage: str, ts: float | None) -> None:
        if ts is not None and stage != "07_other":
            bounds[stage] = [min(bounds[stage][0], ts), max(bounds[stage][1], ts)] if stage in bounds else [ts, ts]
    for line in log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        ts = parse_ts(line)
        if ts is not None:
            all_lo = ts if all_lo is None else min(all_lo, ts)
            all_hi = ts if all_hi is None else max(all_hi, ts)
        if (m := ISSUED_RE.search(line)):
            jname, jid, sid = m.group(1), m.group(2) or m.group(1), m.group(3)
            rec = {"kind": "job", "stage": classify(jname), "name": jname, "target": "", "slurm_job_id": sid,
                   "status": "RUNNING", "start_ts": ts, "wall_sec": 0.0, "req_cores": float(m.group(5)) if m.group(5) else 0.0,
                   "req_mem_gb": mem_str_gb(m.group(4)), "peak_mem_gb": 0.0, "detail": jid}
            open_jobs[jid] = rec; jobs.append(rec); mark(rec["stage"], ts)
        elif (m := ENDED_RE.search(line)):
            jname, jid = m.group(2), m.group(3)
            rec = open_jobs.pop(jid, None) if jid else None
            if rec is None: rec = next((j for j in reversed(jobs) if j["status"] == "RUNNING" and j["name"] == jname), None)
            if rec is not None:
                rec["status"] = "FAILED" if "fail" in m.group(1).lower() else "COMPLETED"
                if ts is not None and rec["start_ts"] is not None: rec["wall_sec"] = max(0.0, ts - rec["start_ts"])
                mark(rec["stage"], ts)
        elif (m := RT_OK_RE.search(line)):
            tool, target = unwrap_cmd(m.group(1)); kb = KB_MEM_RE.search(line)
            peak = float(kb.group(1)) / 1024.0**2 if kb else mem_str_gb(m.group(3))
            rec = {"kind": "cmd", "stage": classify(tool), "name": tool, "target": target, "slurm_job_id": "",
                   "status": "COMPLETED", "wall_sec": dur_sec(m.group(2)), "req_cores": 0.0, "req_mem_gb": 0.0,
                   "peak_mem_gb": peak, "detail": m.group(1)[:120]}
            cmds.append(rec); mark(rec["stage"], ts)
        elif (m := RT_FAIL_RE.search(line)):
            tool, target = unwrap_cmd(m.group(1)); kb = KB_MEM_RE.search(line)
            rec = {"kind": "cmd", "stage": classify(tool), "name": tool, "target": target, "slurm_job_id": "",
                   "status": "FAILED", "wall_sec": 0.0, "req_cores": 0.0, "req_mem_gb": 0.0,
                   "peak_mem_gb": float(kb.group(1)) / 1024.0**2 if kb else 0.0, "detail": f"exit={m.group(2)} {m.group(1)[:100]}"}
            cmds.append(rec); mark(rec["stage"], ts)
        elif (m := KB_MEM_RE.search(line)) and cmds and cmds[-1]["peak_mem_gb"] == 0.0:
            cmds[-1]["peak_mem_gb"] = float(m.group(1)) / 1024.0**2
    return {k: max(0.0, hi - lo) for k, (lo, hi) in bounds.items()}, (max(0.0, all_hi - all_lo) if all_lo is not None and all_hi is not None else None), jobs, cmds


def build_reports(raw_path: Path | None, log_path: Path | None, wall_sec: float | None) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    spans, log_total, jobs, cmds = parse_log(log_path)
    entries: dict[str, Any] = {}; jobs_agg: dict[str, Any] | None = None
    if raw_path and raw_path.exists():
        data = json.loads(raw_path.read_text(encoding="utf-8"))
        if isinstance(data.get("job_types"), dict): entries.update(data["job_types"])
        entries.update({k: v for k, v in data.items() if k != "job_types" and isinstance(v, dict) and ("total_time" in v or "total_number" in v)})
        jobs_agg = entries.pop("jobs", None); entries.pop("worker", None)
    jobs_by_name: dict[str, list[dict[str, Any]]] = {}
    for j in jobs: jobs_by_name.setdefault(j["name"], []).append(j)
    cmd_peak_name: dict[str, float] = {}; cmd_peak_stage: dict[str, float] = {}
    for c in cmds:
        cmd_peak_name[c["name"]] = max(cmd_peak_name.get(c["name"], 0.0), c["peak_mem_gb"])
        cmd_peak_stage[c["stage"]] = max(cmd_peak_stage.get(c["stage"], 0.0), c["peak_mem_gb"])

    tasks: list[dict[str, Any]] = []
    if entries:
        for name, info in entries.items():
            matched = jobs_by_name.get(name, [])
            req_c, req_m = max((j["req_cores"] for j in matched), default=0.0), max((j["req_mem_gb"] for j in matched), default=0.0)
            wh, ch = float(info.get("total_time") or 0.0) / 3600.0, float(info.get("total_clock") or 0.0) / 3600.0
            max_m = max(raw_mem_gb(float(info.get("max_memory") or 0.0)), cmd_peak_name.get(name, 0.0))
            med_s, max_s = float(info.get("median_time") or 0.0), float(info.get("max_time") or 0.0)
            tasks.append({"scope": "task", "stage": classify(name), "name": name, "n_jobs": int(round(float(info.get("total_number") or 0))),
                          "wall_sec": "", "wall_hm": "NA", "worker_hours": round(wh, 3), "cpu_hours": round(ch, 3),
                          "req_cores": round(req_c, 1) if req_c else "", "cpu_eff_pct": pct(ch, wh * req_c),
                          "wait_hours": round(float(info.get("total_wait") or 0.0) / 3600.0, 3), "req_mem_gb": round(req_m, 2) if req_m else "",
                          "median_mem_gb": round(raw_mem_gb(float(info.get("median_memory") or 0.0)), 2), "max_mem_gb": round(max_m, 2),
                          "mem_eff_pct": pct(max_m, req_m), "median_job_sec": round(med_s, 1) if med_s else "",
                          "max_job_sec": round(max_s, 1) if max_s else "", "straggler_ratio": f"{max_s / med_s:.2f}" if med_s > 0 and max_s > 0 else ""})
    else:
        for name, jlist in jobs_by_name.items():
            durs = [j["wall_sec"] for j in jlist if j["wall_sec"] > 0]
            wh = sum(durs) / 3600.0
            req_c, req_m = max((j["req_cores"] for j in jlist), default=0.0), max((j["req_mem_gb"] for j in jlist), default=0.0)
            max_m, med_s, max_s = cmd_peak_name.get(name, 0.0), median(durs), max(durs, default=0.0)
            tasks.append({"scope": "task", "stage": classify(name), "name": name, "n_jobs": len(jlist),
                          "wall_sec": "", "wall_hm": "NA", "worker_hours": round(wh, 3), "cpu_hours": 0.0,
                          "req_cores": round(req_c, 1) if req_c else "", "cpu_eff_pct": "", "wait_hours": 0.0,
                          "req_mem_gb": round(req_m, 2) if req_m else "", "median_mem_gb": "", "max_mem_gb": round(max_m, 2),
                          "mem_eff_pct": pct(max_m, req_m), "median_job_sec": round(med_s, 1) if med_s else "",
                          "max_job_sec": round(max_s, 1) if max_s else "", "straggler_ratio": f"{max_s / med_s:.2f}" if med_s > 0 and max_s > 0 else ""})
    tasks.sort(key=lambda r: (-float(r["worker_hours"]), str(r["name"])))

    rows: list[dict[str, Any]] = []
    for st in STAGES:
        sub = [t for t in tasks if t["stage"] == st]
        if not sub and st not in spans and st not in cmd_peak_stage: continue
        w, wh, ch = spans.get(st), sum(float(t["worker_hours"]) for t in sub), sum(float(t["cpu_hours"]) for t in sub)
        c_den = sum(float(t["worker_hours"]) * float(t["req_cores"]) for t in sub if t["req_cores"])
        req_c = max((float(t["req_cores"]) for t in sub if t["req_cores"]), default=0.0)
        req_m = max((float(t["req_mem_gb"]) for t in sub if t["req_mem_gb"]), default=0.0)
        max_m = max([*(float(t["max_mem_gb"]) for t in sub), cmd_peak_stage.get(st, 0.0)], default=0.0)
        max_s = max((float(t["max_job_sec"]) for t in sub if t["max_job_sec"]), default=0.0)
        rows.append({"scope": "stage", "stage": st, "name": st, "n_jobs": sum(int(t["n_jobs"]) for t in sub),
                     "wall_sec": round(w, 2) if w is not None else "", "wall_hm": fmt_hm(w),
                     "worker_hours": round(wh, 3), "cpu_hours": round(ch, 3), "req_cores": round(req_c, 1) if req_c else "",
                     "cpu_eff_pct": pct(ch, c_den), "wait_hours": round(sum(float(t["wait_hours"]) for t in sub), 3),
                     "req_mem_gb": round(req_m, 2) if req_m else "", "median_mem_gb": "", "max_mem_gb": round(max_m, 2),
                     "mem_eff_pct": pct(max_m, req_m), "median_job_sec": "", "max_job_sec": round(max_s, 1) if max_s else "", "straggler_ratio": ""})
    tot_w = wall_sec if wall_sec is not None else log_total
    tot_wh = float(jobs_agg.get("total_time") or 0.0) / 3600.0 if jobs_agg else sum(float(t["worker_hours"]) for t in tasks)
    tot_ch = float(jobs_agg.get("total_clock") or 0.0) / 3600.0 if jobs_agg else sum(float(t["cpu_hours"]) for t in tasks)
    tot_den = sum(float(t["worker_hours"]) * float(t["req_cores"]) for t in tasks if t["req_cores"])
    tot_rm = max((float(t["req_mem_gb"]) for t in tasks if t["req_mem_gb"]), default=0.0)
    tot_mm = max([*(float(t["max_mem_gb"]) for t in tasks), *cmd_peak_stage.values()], default=0.0)
    rows.append({"scope": "stage", "stage": "TOTAL", "name": "TOTAL",
                 "n_jobs": int(round(float(jobs_agg.get("total_number") or 0))) if jobs_agg else sum(int(t["n_jobs"]) for t in tasks),
                 "wall_sec": round(tot_w, 2) if tot_w is not None else "", "wall_hm": fmt_hm(tot_w),
                 "worker_hours": round(tot_wh, 3), "cpu_hours": round(tot_ch, 3), "req_cores": "", "cpu_eff_pct": pct(tot_ch, tot_den),
                 "wait_hours": round(float(jobs_agg.get("total_wait") or 0.0) / 3600.0, 3) if jobs_agg else round(sum(float(t["wait_hours"]) for t in tasks), 3),
                 "req_mem_gb": round(tot_rm, 2) if tot_rm else "", "median_mem_gb": "", "max_mem_gb": round(tot_mm, 2),
                 "mem_eff_pct": pct(tot_mm, tot_rm), "median_job_sec": "", "max_job_sec": "", "straggler_ratio": ""})
    hotspots = sorted(
        [{**r, "wall_sec": round(r["wall_sec"], 2), "wall_hm": fmt_hm(r["wall_sec"]),
          "req_cores": round(r["req_cores"], 1) if r["req_cores"] else "",
          "req_mem_gb": round(r["req_mem_gb"], 2) if r["req_mem_gb"] else "",
          "peak_mem_gb": round(r["peak_mem_gb"], 2) if r["peak_mem_gb"] else ""} for r in (cmds + jobs)],
        key=lambda r: (-float(r["wall_sec"]), str(r["name"])),
    )
    return rows + tasks, hotspots


def _fmt_tsv(cols: tuple[str, ...], rows: list[dict[str, Any]]) -> str:
    return "\n".join(["\t".join(cols), *("\t".join(str(r.get(c, "")) for c in cols) for r in rows)]) + "\n"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Extract Cactus/Toil weakspot telemetry (post-run or mid-run).")
    p.add_argument("toil_raw_pos", nargs="?", type=Path); p.add_argument("cactus_log_pos", nargs="?", type=Path)
    p.add_argument("--toil-raw", type=Path); p.add_argument("--cactus-log", type=Path)
    p.add_argument("--wall-sec", type=float); p.add_argument("-o", "--output", type=Path); p.add_argument("--hotspots", type=Path)
    a = p.parse_args(argv); raw_p, log_p = a.toil_raw or a.toil_raw_pos, a.cactus_log or a.cactus_log_pos
    if raw_p is None and log_p is None: p.error("Provide toil_stats.raw.json and/or --cactus-log")
    stage_rows, hotspots = build_reports(raw_p, log_p, a.wall_sec)
    text = _fmt_tsv(STAGE_COLS, stage_rows)
    if a.output: a.output.parent.mkdir(parents=True, exist_ok=True); a.output.write_text(text, encoding="utf-8")
    else: sys.stdout.write(text)
    hp_out = a.hotspots or (a.output.parent / "command_hotspots.tsv" if a.output else None)
    if hp_out: hp_out.parent.mkdir(parents=True, exist_ok=True); hp_out.write_text(_fmt_tsv(HOT_COLS, hotspots), encoding="utf-8")
    return 0


if __name__ == "__main__": raise SystemExit(main())
