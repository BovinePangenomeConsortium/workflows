#!/usr/bin/env python3
"""Extract stage timings, efficiency metrics, and command hotspots from Cactus/Toil logs, raw stats, and SLURM sacct."""
from __future__ import annotations

import argparse, json, math, re, shlex, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

STAGES = ("01_preprocess", "02_minigraph", "03_graphmap", "04_graphmap_split", "05_cactus_align", "06_graphmap_join", "07_other")
STAGE_COLS = (
    "scope", "stage", "name", "n_jobs", "wall_sec", "wall_hm", "worker_hours", "cpu_hours",
    "req_cores", "cpu_eff_pct", "wait_hours", "req_mem_gb", "median_mem_gb", "max_mem_gb",
    "mem_eff_pct", "median_job_sec", "max_job_sec", "straggler_ratio", "cgroup_max_rss_gb",
    "req_wall_sec", "wall_eff_pct",
)
HOT_COLS = (
    "kind", "stage", "name", "target", "slurm_job_id", "status", "wall_sec", "wall_hm",
    "req_cores", "req_mem_gb", "peak_mem_gb", "detail", "cgroup_rss_gb",
    "req_wall_sec", "cpu_sec", "eff_threads", "wait_sec",
)
TS_RE = re.compile(r"(\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}:\d{2}(?:[.,]\d+)?(?:Z|[+-]\d{2}:?\d{2})?)")
ISSUED_RE = re.compile(
    r"Issued job\s+['\"]?(?P<name>[^'\"\s]+)['\"]?(?:\s+(?P<inst>\S+))?(?:\s+(?P<ver>v\d+))?\s+with job batch system ID:\s*(?P<batch>\S+)"
    r"(?:.*?memory:\s*(?P<mem>[\d.]+\s*[KMGT]?i?B?))?"
    r"(?:.*?cores:\s*(?P<cores>[\d.]+))?"
    r"(?:.*?walltime:\s*(?P<walltime>\d+(?:-\d+)?:\d{2}:\d{2}|\d+(?:\.\d+)?))?",
    re.I,
)
QUEUED_RE = re.compile(
    r"Job\s+['\"]?([^'\"\s]+)['\"]?\s+with batch system ID:?\s*(\S+)\s+queued as job\s+(\S+)",
    re.I,
)
FAILED_ATTEMPT_RE = re.compile(
    r"(?:Job failed with exit value\s+\S+:|indicating failure:|Due to failure we are reducing the remaining try count of job)\s+['\"]?(?P<name>[^'\"\s]+)['\"]?(?:\s+(?P<inst>\S+))?(?:\s+(?P<ver>v\d+))?",
    re.I,
)
ENDED_RE = re.compile(r"(Job ended:?|Completely failed job)\s+['\"]?([^'\"\s]+)['\"]?(?:\s+(\S+))?", re.I)
RT_OK_RE = re.compile(r"Successfully ran:?\s+['\"]?(.+?)['\"]?(?:\s+in\s+(\d+:\d{2}:\d{2}(?:\.\d+)?|\d+(?:\.\d+)?)\s*(?:s|sec|seconds)?\b(?:.*?\band\s+([\d.]+\s*[KMGT]?i?B?))?|\s*$)", re.I)
RT_FAIL_RE = re.compile(r"Command\s+(.+?)\s+exited\s+(?:with\s+)?(?:status\s+)?(-?\d+)", re.I)
KB_MEM_RE = re.compile(r"CACTUS-LOGGED-MEMORY-IN-KB:\s*(\d+)")
TMP_SLURM_RE = re.compile(r"/tmp\.(\d+)\.")
MEM_RE = re.compile(r"^([\d.]+)\s*([KMGT]?)(i?B?)([cn]?)$", re.I)
TARGET_EXT_RE = re.compile(r"\.(?:vg|hal|paf|gfa|gbz|vcf|fa|fasta|seqfile)(?:\.gz)?$", re.I)
MEM_SCALE = {"": 1 / 1024**3, "K": 1 / 1024**2, "M": 1 / 1024, "G": 1.0, "T": 1024.0}
SUBCMD_TOOLS = {"vg", "gfatools", "bcftools", "samtools", "odgi"}
BOILERPLATE_CMDS = {"set", "export", "cd", "mkdir", "rm", "mv", "cp", "ln", "touch", "true", "echo", "printf"}
STREAM_HELPERS = {
    "gzip", "gunzip", "pigz", "unpigz", "bgzip", "zcat", "bzcat", "xzcat", "cat",
    "sed", "awk", "gawk", "mawk", "cut", "sort", "uniq", "tr", "head", "tail",
    "tee", "wc", "grep", "egrep", "fgrep", "xargs",
}
SINGULARITY_2ARG_FLAGS = {"-B", "--bind", "--pwd", "-W", "--workdir", "-H", "--home", "--env", "--env-file", "--mount", "--scratch"}
WRAPPER_2ARG_FLAGS = {"-f", "-o", "--format", "--output", "-n", "--adjustment"}
SACCT_FIELDS = "JobID,JobName,State,Submit,Start,Timelimit,ElapsedRaw,TotalCPU,ReqCPUS,ReqMem,MaxRSS"


def fmt_hm(sec: float | None) -> str:
    if sec is None or sec < 0 or math.isnan(sec): return "NA"
    h, rem = divmod(int(round(sec)), 3600)
    return f"{h:02d}:{rem // 60:02d}:{rem % 60:02d}"


def mem_str_gb(raw: str | None) -> float:
    m = MEM_RE.match((raw or "").strip())
    return float(m.group(1)) * MEM_SCALE[m.group(2).upper()] if m else 0.0


def sacct_mem_gb(raw: str | None, req_cpus: float = 0.0) -> float:
    m = MEM_RE.match((raw or "").strip())
    if not m: return 0.0
    val = float(m.group(1)) * MEM_SCALE[m.group(2).upper()]
    return val * max(1.0, req_cpus) if m.group(4).lower() == "c" else val


def raw_mem_gb(val: float) -> float:
    return 0.0 if val <= 0 else val / 1024.0**2


def dur_sec(raw: str | None) -> float:
    s = (raw or "").strip()
    if not s or s.upper() in ("UNKNOWN", "INVALID", "NONE", "N/A"): return 0.0
    days = 0.0
    if "-" in s and ":" in s:
        d_part, s = s.split("-", 1)
        try: days = float(d_part)
        except ValueError: return 0.0
    if ":" in s:
        try: p = [float(x) for x in s.split(":")]
        except ValueError: return 0.0
        rem = p[0] * 3600 + p[1] * 60 + p[2] if len(p) == 3 else p[0] * 60 + p[1]
        return days * 86400.0 + rem
    try: return float(s)
    except ValueError: return 0.0


def pct(num: float, den: float) -> str:
    return f"{100.0 * num / den:.1f}" if num > 0 and den > 0 else ""


def median(vals: list[float]) -> float:
    s, n = sorted(vals), len(vals)
    return 0.0 if not n else (s[n // 2] + s[(n - 1) // 2]) / 2.0


def classify(name: str) -> str:
    low = name.lower()
    if any(k in low for k in ("sanitize", "check_unique", "checkunique", "preprocess", "mask", "contig_sizes", "unzip_gz", "faidx")): return "01_preprocess"
    if any(k in low for k in ("rgfa_split", "rgfa-split", "rgfa_bin", "rgfa-bin", "kmer_bin", "graphmap_split", "chrom_split", "split_gfa", "paf_to_lastz", "split_fa_into_contigs", "prune_other_contigs", "separate_ref_contigs", "split_fas", "gather_fas", "export_split")): return "04_graphmap_split"
    if any(k in low for k in ("minigraph_map", "minigraph_workflow", "make_minigraph_fasta", "gfatools", "paf_filter", "filter_paf", "filter-paf", "gaffilter", "gaf2paf", "mzgaf2paf", "unalign", "extract_sv", "extract_paf_from_gfa", "merge_pafs", "merge_junction_logs")) or ("graphmap" in low and "split" not in low and "join" not in low): return "03_graphmap"
    if any(k in low for k in ("minigraph_construct", "export_minigraph", "sv_gfa", "last_train", "last-train", "mash", "zip_alleles", "minigraph_gfa_from_pansn")) or ("minigraph" in low and not any(k in low for k in ("map", "split", "join", "fasta"))): return "02_minigraph"
    if any(k in low for k in ("consolidated", "cactus_cons", "make_batch_align", "cactus_align", "blast", "caf", "abpoa", "minipoa", "poa", "bar", "hal2vg", "hal_merge", "halappend", "hal2fasta", "cactus2hal", "kegalign", "lastz", "fastga", "prepare_cons_inputs", "export_hal", "export_vg", "export_align")): return "05_cactus_align"
    if any(k in low for k in ("graphmap_join", "vg_join", "join_vg", "clip", "vg_filter", "gfaffix", "unchop", "gbwt", "giraffe", "minimizer", "haplo", "gbz", "vg_zip", "index", "dist", "vcf", "bcftools", "tabix", "snarl", "deconstruct", "vg_", "pgrealign", "centrolign", "odgi", "panacus", "combine_chrom", "merge_hal", "pangenome_exclusions", "path_coverage_job", "ref_gaps_job", "compute_exclusions", "cat_stats")): return "06_graphmap_join"
    return "07_other"


def classify_cmd(tool: str, cmd_text: str) -> str:
    if tool.lower() == "minigraph":
        if re.search(r"(?:^|\s)-[a-z]*xggs\b|--ggs-cnv|--ggs-ends", cmd_text): return "02_minigraph"
        if re.search(r"(?:^|\s)-[a-z]*xasm\b", cmd_text): return "03_graphmap"
    return classify(tool)


def _split_shell_segments(text: str) -> list[str]:
    segs: list[str] = []; buf: list[str] = []; quote: str | None = None; i = 0; n = len(text)
    while i < n:
        ch = text[i]
        if quote:
            buf.append(ch)
            if ch == "\\" and quote == '"' and i + 1 < n:
                buf.append(text[i + 1]); i += 2; continue
            if ch == quote: quote = None
            i += 1; continue
        if ch in ("'", '"'):
            quote = ch; buf.append(ch); i += 1; continue
        if ch == "\\" and i + 1 < n:
            buf.append(ch); buf.append(text[i + 1]); i += 2; continue
        if text[i : i + 2] in ("&&", "||"):
            seg = "".join(buf).strip()
            if seg: segs.append(seg)
            buf = []; i += 2; continue
        if ch in (";", "|"):
            seg = "".join(buf).strip()
            if seg: segs.append(seg)
            buf = []; i += 1; continue
        buf.append(ch); i += 1
    seg = "".join(buf).strip()
    if seg: segs.append(seg)
    return segs


def _strip_wrappers(toks: list[str]) -> tuple[list[str], str | None]:
    i = 0
    while i < len(toks):
        base = Path(toks[i]).name
        if base in ("time", "env", "nohup", "stdbuf", "nice"):
            i += 1
            while i < len(toks) and (toks[i].startswith("-") or ("=" in toks[i] and base == "env")):
                if toks[i] in WRAPPER_2ARG_FLAGS: i += 2
                else: i += 1
            continue
        if base in ("singularity", "apptainer"):
            i += 1
            while i < len(toks) and toks[i].startswith("-"):
                i += 1
            if i < len(toks) and toks[i] in ("exec", "run"):
                i += 1
                while i < len(toks) and toks[i].startswith("-"):
                    if toks[i] in SINGULARITY_2ARG_FLAGS and i + 1 < len(toks): i += 2
                    else: i += 1
                if i < len(toks):
                    i += 1  # container image (.sif / .simg / docker:// / oras:// / library://)
            continue
        if base in ("bash", "sh") and i + 2 < len(toks) and toks[i + 1] in ("-c", "-lc", "-ec"):
            return [], toks[i + 2]
        break
    return toks[i:], None


def _tok_target_candidates(args: list[str]) -> list[str]:
    out: list[str] = []
    for a in args:
        s = a.lstrip("<>")
        if not s or s.startswith("-") or not TARGET_EXT_RE.search(s): continue
        stem = TARGET_EXT_RE.sub("", Path(s).name)
        stem = re.sub(r"\.sanitized$", "", stem, flags=re.I)
        if stem: out.append(stem)
    return out


def unwrap_cmd(cmd_text: str) -> tuple[str, str]:
    """Return (subcommand-aware tool name, target stem hint)."""
    cleaned = cmd_text.replace('\\"', '"') if '\\"' in cmd_text else cmd_text
    parsed_segs: list[tuple[str, list[str]]] = []
    queue = _split_shell_segments(cleaned)
    while queue:
        seg = queue.pop(0)
        try: toks = shlex.split(seg)
        except ValueError: toks = seg.split()
        if not toks: continue
        rem, nested = _strip_wrappers(toks)
        if nested is not None:
            queue = _split_shell_segments(nested) + queue
            continue
        if not rem: continue
        tool, args = Path(rem[0]).name, rem[1:]
        if tool in BOILERPLATE_CMDS: continue
        if tool in SUBCMD_TOOLS and args and re.match(r"^[a-z][a-z0-9_-]*$", args[0]):
            tool, args = f"{tool}_{args[0]}", args[1:]
        parsed_segs.append((tool, args))
    if not parsed_segs: return "unknown", ""
    chosen = next(((t, a) for t, a in parsed_segs if t.lower() not in STREAM_HELPERS), parsed_segs[0])
    cands: list[str] = []
    for _, args in parsed_segs:
        cands.extend(_tok_target_candidates(args))
    target = next((c for c in cands if c.lower() == "chrother" or re.match(r"^(?:chr)?(?:[1-9]\d?|X|Y|MT?)$", c, re.I)), "")
    if not target:
        target = next((c for c in cands if c.lower() != "mg"), cands[0] if cands else "")
    return chosen[0], target


def detect_default_tz(*paths: Path | None) -> timezone:
    for p in paths:
        if not p or not p.exists(): continue
        with p.open("r", encoding="utf-8", errors="replace") as fin:
            for idx, line in enumerate(fin):
                if idx > 200: break
                m = TS_RE.search(line)
                if not m: continue
                raw = re.sub(r"([+-]\d{2})(\d{2})$", r"\1:\2", m.group(1).replace(",", ".").replace("Z", "+00:00"))
                try:
                    dt = datetime.fromisoformat(raw)
                    if dt.tzinfo is not None: return dt.tzinfo  # type: ignore[return-value]
                except ValueError: continue
    return timezone.utc


def parse_ts(line: str, default_tz: timezone = timezone.utc) -> float | None:
    m = TS_RE.search(line)
    if not m: return None
    raw = re.sub(r"([+-]\d{2})(\d{2})$", r"\1:\2", m.group(1).replace(",", ".").replace("Z", "+00:00"))
    try:
        dt = datetime.fromisoformat(raw)
        return (dt if dt.tzinfo else dt.replace(tzinfo=default_tz)).timestamp()
    except ValueError: return None


def _clean_id(raw: str) -> str:
    return raw.strip().strip(",;:'\"")


def _compute_bounds(jobs: list[dict[str, Any]], cmds: list[dict[str, Any]]) -> dict[str, list[float]]:
    bounds: dict[str, list[float]] = {}

    def mark(stage: str, ts: float | None) -> None:
        if ts is not None and stage != "07_other":
            bounds[stage] = [min(bounds[stage][0], ts), max(bounds[stage][1], ts)] if stage in bounds else [ts, ts]

    for j in jobs:
        st = j["stage"]
        if st == "07_other": continue
        s_ts = j.get("start_ts")
        if s_ts is not None:
            mark(st, s_ts)
            e_ts = j.get("end_ts")
            if e_ts is not None: mark(st, e_ts)
            elif j["wall_sec"] > 0: mark(st, s_ts + j["wall_sec"])
    for c in cmds:
        st = c["stage"]
        ts = c.get("ts")
        if st == "07_other" or ts is None: continue
        mark(st, ts)
        if c["status"] == "COMPLETED" and c["wall_sec"] > 0:
            mark(st, ts - c["wall_sec"])
    return bounds


def _link_cmds_to_jobs(cmds: list[dict[str, Any]], jobs: list[dict[str, Any]]) -> None:
    from collections import Counter
    slurm_to_job = {j["slurm_job_id"]: j for j in jobs if j.get("slurm_job_id")}
    targets_by_sid: dict[str, list[str]] = {}
    cons_chr_re = re.compile(r"\(([^():]+)\):?$")
    batch_chr_re = re.compile(r"^(.+?)\.batch\d+of\d+$", re.I)
    for c in cmds:
        sid = c.get("slurm_job_id")
        if sid and sid in slurm_to_job:
            j = slurm_to_job[sid]
            if j["req_cores"] > 0: c["req_cores"] = j["req_cores"]
            if j["req_mem_gb"] > 0: c["req_mem_gb"] = j["req_mem_gb"]
            if c["peak_mem_gb"] > j["peak_mem_gb"]: j["peak_mem_gb"] = c["peak_mem_gb"]
            if (c["stage"] == "07_other" or c["name"].lower() in STREAM_HELPERS) and j["stage"] != "07_other":
                c["stage"] = j["stage"]
            if cm := cons_chr_re.search(str(c.get("name") or "")):
                targets_by_sid.setdefault(sid, []).append(cm.group(1))
            if c.get("target"):
                raw_t = str(c["target"])
                bm = batch_chr_re.match(raw_t)
                targets_by_sid.setdefault(sid, []).append(bm.group(1) if bm else raw_t)
    chrom_re = re.compile(r"^(?:chrother|(?:chr)?(?:[1-9]\d?|X|Y|MT?))$", re.I)
    for sid, tlist in targets_by_sid.items():
        j = slurm_to_job[sid]
        if j.get("target") and not chrom_re.match(str(j["target"])):
            chrom_hit = next((t for t in tlist if chrom_re.match(t)), "")
            if chrom_hit:
                j["target"] = chrom_hit
        elif not j.get("target"):
            chrom_hit = next((t for t in tlist if chrom_re.match(t)), "")
            j["target"] = chrom_hit if chrom_hit else Counter(tlist).most_common(1)[0][0]


def _as_path_list(paths: Path | list[Path] | None) -> list[Path]:
    if paths is None: return []
    return list(paths) if isinstance(paths, (list, tuple)) else [paths]


def parse_log_files(
    log_path: Path | None, leader_err_path: Path | list[Path] | None = None
) -> tuple[float | None, float | None, list[dict[str, Any]], list[dict[str, Any]]]:
    leader_paths = _as_path_list(leader_err_path)
    default_tz = detect_default_tz(*leader_paths, log_path)
    all_lo = all_hi = None
    jobs: list[dict[str, Any]] = []; cmds: list[dict[str, Any]] = []
    active_by_instance: dict[str, dict[str, Any]] = {}
    inst_ver_to_job: dict[tuple[str, str], dict[str, Any]] = {}
    batch_to_job: dict[tuple[str, str], dict[str, Any]] = {}
    slurm_to_job: dict[str, dict[str, Any]] = {}

    def touch_all(ts: float | None) -> None:
        nonlocal all_lo, all_hi
        if ts is None: return
        all_lo = ts if all_lo is None else min(all_lo, ts)
        all_hi = ts if all_hi is None else max(all_hi, ts)

    def process_file(path: Path | None, parse_cmds: bool, base_session: str) -> None:
        if not path or not path.exists(): return
        last_ts: float | None = None
        file_active_by_instance: dict[str, dict[str, Any]] = {}
        session_idx = 0
        prev_batch_num: int | None = None
        session_id = base_session if base_session.startswith("leader:") else f"{base_session}:{session_idx}"
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            ts = parse_ts(line, default_tz)
            if ts is not None:
                last_ts = ts; touch_all(ts)
            eff_ts = ts if ts is not None else last_ts
            if (m := ISSUED_RE.search(line)):
                jname = m.group("name")
                raw_inst = m.group("inst") or ""
                ver = m.group("ver") or ""
                if raw_inst and not ("/" in raw_inst or raw_inst.startswith("kind-")):
                    if re.match(r"^v\d+$", raw_inst) and not ver: ver = raw_inst
                    inst_id = ""
                else:
                    inst_id = raw_inst
                batch_id = _clean_id(m.group("batch"))
                if not base_session.startswith("leader:") and batch_id.isdigit():
                    bnum = int(batch_id)
                    if prev_batch_num is not None and (
                        (bnum == 1 and prev_batch_num > 1) or (prev_batch_num - bnum > 50)
                    ):
                        session_idx += 1
                        session_id = f"{base_session}:{session_idx}"
                    prev_batch_num = bnum
                req_mem = mem_str_gb(m.group("mem"))
                req_cores = float(m.group("cores")) if m.group("cores") else 0.0
                req_wall = dur_sec(m.group("walltime"))
                detail = f"{inst_id} {ver}".strip() if (inst_id and ver) else (inst_id or jname)
                # Key batch_id per leader/restart session so Toil restarts resetting IDs to 1 never collide.
                rec = inst_ver_to_job.get((inst_id, ver)) if (inst_id and not base_session.startswith("leader:")) else None
                if rec is None:
                    rec = batch_to_job.get((session_id, batch_id))
                if rec is None:
                    if inst_id and inst_id in active_by_instance:
                        prev = active_by_instance[inst_id]
                        if prev["status"] == "RUNNING":
                            prev["status"] = "FAILED"
                            if eff_ts is not None and prev["end_ts"] is None: prev["end_ts"] = eff_ts
                            if prev["start_ts"] is not None and prev["end_ts"] is not None:
                                prev["wall_sec"] = max(prev["wall_sec"], max(0.0, prev["end_ts"] - prev["start_ts"]))
                    rec = {
                        "kind": "job", "stage": classify(jname), "name": jname, "target": "",
                        "slurm_job_id": batch_id, "batch_id": batch_id, "has_external_slurm_id": False,
                        "status": "RUNNING", "start_ts": eff_ts, "end_ts": None, "wall_sec": 0.0,
                        "req_wall_sec": req_wall, "cpu_sec": 0.0, "wait_sec": 0.0,
                        "req_cores": req_cores, "req_mem_gb": req_mem,
                        "peak_mem_gb": 0.0, "cgroup_rss_gb": 0.0, "detail": detail,
                    }
                    jobs.append(rec)
                    if inst_id:
                        active_by_instance[inst_id] = rec
                        inst_ver_to_job[(inst_id, ver)] = rec
                else:
                    if rec["start_ts"] is None and eff_ts is not None: rec["start_ts"] = eff_ts
                    if req_cores > 0 and rec["req_cores"] == 0.0: rec["req_cores"] = req_cores
                    if req_mem > 0 and rec["req_mem_gb"] == 0.0: rec["req_mem_gb"] = req_mem
                    if req_wall > 0 and rec.get("req_wall_sec", 0.0) == 0.0: rec["req_wall_sec"] = req_wall
                    if inst_id and rec["detail"] == jname: rec["detail"] = detail
                    if inst_id and inst_id not in active_by_instance: active_by_instance[inst_id] = rec
                    if inst_id and (inst_id, ver) not in inst_ver_to_job: inst_ver_to_job[(inst_id, ver)] = rec
                batch_to_job[(session_id, batch_id)] = rec
                if inst_id: file_active_by_instance[inst_id] = rec
            elif (m := QUEUED_RE.search(line)):
                jname, batch_id, slurm_id = m.group(1), _clean_id(m.group(2)), _clean_id(m.group(3))
                rec = batch_to_job.get((session_id, batch_id)) or slurm_to_job.get(slurm_id)
                if rec is None:
                    rec = {
                        "kind": "job", "stage": classify(jname), "name": jname, "target": "",
                        "slurm_job_id": slurm_id, "batch_id": batch_id, "has_external_slurm_id": True,
                        "status": "RUNNING", "start_ts": eff_ts, "end_ts": None, "wall_sec": 0.0,
                        "req_wall_sec": 0.0, "cpu_sec": 0.0, "wait_sec": 0.0,
                        "req_cores": 0.0, "req_mem_gb": 0.0,
                        "peak_mem_gb": 0.0, "cgroup_rss_gb": 0.0, "detail": jname,
                    }
                    jobs.append(rec)
                    batch_to_job[(session_id, batch_id)] = rec
                else:
                    rec["slurm_job_id"] = slurm_id
                    rec["has_external_slurm_id"] = True
                slurm_to_job[slurm_id] = rec
            elif (m := FAILED_ATTEMPT_RE.search(line)):
                jname, raw_inst = m.group("name"), m.group("inst") or ""
                inst_id = raw_inst if raw_inst and ("/" in raw_inst or raw_inst.startswith("kind-")) else ""
                rec = (file_active_by_instance.get(inst_id) or active_by_instance.get(inst_id)) if inst_id else None
                if rec is None: rec = next((j for j in reversed(jobs) if j["status"] == "RUNNING" and j["name"] == jname), None)
                if rec is not None:
                    rec["status"] = "FAILED"
                    if eff_ts is not None:
                        if rec["end_ts"] is None or ts is not None: rec["end_ts"] = eff_ts
                        if rec["start_ts"] is not None: rec["wall_sec"] = max(rec["wall_sec"], max(0.0, rec["end_ts"] - rec["start_ts"]))
            elif (m := ENDED_RE.search(line)):
                jname, inst_id = m.group(2), m.group(3) or ""
                rec = (file_active_by_instance.get(inst_id) or active_by_instance.get(inst_id)) if inst_id else None
                if rec is None: rec = next((j for j in reversed(jobs) if j["status"] == "RUNNING" and j["name"] == jname), None)
                if rec is not None:
                    rec["status"] = "FAILED" if "fail" in m.group(1).lower() else "COMPLETED"
                    if eff_ts is not None:
                        if rec["end_ts"] is None or ts is not None: rec["end_ts"] = eff_ts
                        if rec["start_ts"] is not None: rec["wall_sec"] = max(rec["wall_sec"], max(0.0, rec["end_ts"] - rec["start_ts"]))
            elif parse_cmds and (m := RT_OK_RE.search(line)):
                cmd_text = m.group(1)
                tool, target = unwrap_cmd(cmd_text); kb = KB_MEM_RE.search(line)
                tm = TMP_SLURM_RE.search(cmd_text)
                peak = float(kb.group(1)) / 1024.0**2 if kb else mem_str_gb(m.group(3))
                cmds.append({
                    "kind": "cmd", "stage": classify_cmd(tool, cmd_text), "name": tool, "target": target,
                    "slurm_job_id": tm.group(1) if tm else "", "status": "COMPLETED", "wall_sec": dur_sec(m.group(2)),
                    "req_cores": 0.0, "req_mem_gb": 0.0, "peak_mem_gb": peak, "cgroup_rss_gb": 0.0,
                    "ts": eff_ts, "detail": cmd_text[:120],
                })
            elif parse_cmds and (m := RT_FAIL_RE.search(line)):
                cmd_text = m.group(1)
                tool, target = unwrap_cmd(cmd_text); kb = KB_MEM_RE.search(line)
                tm = TMP_SLURM_RE.search(cmd_text)
                cmds.append({
                    "kind": "cmd", "stage": classify_cmd(tool, cmd_text), "name": tool, "target": target,
                    "slurm_job_id": tm.group(1) if tm else "", "status": "FAILED", "wall_sec": 0.0,
                    "req_cores": 0.0, "req_mem_gb": 0.0, "peak_mem_gb": float(kb.group(1)) / 1024.0**2 if kb else 0.0,
                    "cgroup_rss_gb": 0.0, "ts": eff_ts, "detail": f"exit={m.group(2)} {cmd_text[:100]}",
                })
            elif parse_cmds and (m := KB_MEM_RE.search(line)) and cmds and cmds[-1]["peak_mem_gb"] == 0.0:
                cmds[-1]["peak_mem_gb"] = float(m.group(1)) / 1024.0**2

    # Parse leader_err logs first so exact ISO+TZ timestamps populate job records before cactus_pangenome.log is merged.
    parse_leader_cmds = log_path is None or not log_path.exists()
    for idx, lp in enumerate(leader_paths):
        process_file(lp, parse_cmds=parse_leader_cmds, base_session=f"leader:{idx}")
    process_file(log_path, parse_cmds=True, base_session="log")
    _link_cmds_to_jobs(cmds, jobs)
    return all_lo, all_hi, jobs, cmds


def parse_sacct_text(text: str, known_slurm_ids: set[str], default_tz: timezone) -> dict[str, dict[str, Any]]:
    rows: dict[str, dict[str, Any]] = {}
    col_map: dict[str, int] | None = None
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or "|" not in line: continue
        parts = line.split("|")
        if col_map is None and parts[0].strip().lower() == "jobid":
            col_map = {c.strip().lower(): idx for idx, c in enumerate(parts)}
            continue

        def get(field: str, fallback_idx: int | None = None) -> str:
            if col_map is not None:
                idx = col_map.get(field)
                return parts[idx].strip() if idx is not None and idx < len(parts) else ""
            if fallback_idx is not None and fallback_idx < len(parts): return parts[fallback_idx].strip()
            return ""

        if col_map is not None:
            raw_id = get("jobid"); jname = get("jobname"); state = get("state")
            submit_s = get("submit"); start_s = get("start")
            tl_s = get("timelimit"); tl_raw_s = get("timelimitraw")
            elapsed_s = get("elapsedraw") or get("elapsed")
            cpu_s = get("totalcpu"); req_cpus_s = get("reqcpus")
            req_mem_s = get("reqmem"); max_rss_s = get("maxrss")
        elif len(parts) >= 11:
            raw_id, jname, _part, state, submit_s, start_s, elapsed_s, cpu_s, req_cpus_s, req_mem_s, max_rss_s = (x.strip() for x in parts[:11])
            tl_s = tl_raw_s = ""
        elif len(parts) == 10:
            raw_id, jname, state, submit_s, start_s, elapsed_s, cpu_s, req_cpus_s, req_mem_s, max_rss_s = (x.strip() for x in parts[:10])
            tl_s = tl_raw_s = ""
        else:
            continue

        if not raw_id: continue
        base_id = raw_id.split(".", 1)[0]
        is_step = "." in raw_id
        # Strictly scope to this Cactus run's SLURM IDs (or toil_job_* when standalone).
        if known_slurm_ids:
            if base_id not in known_slurm_ids: continue
        elif not is_step and not jname.startswith("toil_job_"):
            continue
        elif is_step and base_id not in rows:
            continue

        entry = rows.setdefault(base_id, {
            "slurm_job_id": base_id, "job_name": "", "status": "", "submit_ts": None, "start_ts": None,
            "req_wall_sec": 0.0, "elapsed_sec": 0.0, "cpu_sec": 0.0, "req_cores": 0.0, "req_mem_gb": 0.0,
            "cgroup_rss_gb": 0.0,
        })
        if not is_step:
            if jname: entry["job_name"] = jname
            if state: entry["status"] = state.split()[0].upper()
            entry["submit_ts"] = parse_ts(submit_s, default_tz)
            entry["start_ts"] = parse_ts(start_s, default_tz)
            tl_sec = dur_sec(tl_s)
            if tl_sec <= 0.0 and tl_raw_s.isdigit():
                tl_sec = float(tl_raw_s) * 60.0
            if tl_sec > 0.0:
                entry["req_wall_sec"] = max(entry["req_wall_sec"], tl_sec)
            entry["elapsed_sec"] = max(entry["elapsed_sec"], dur_sec(elapsed_s))
            try: entry["req_cores"] = float(req_cpus_s) if req_cpus_s else entry["req_cores"]
            except ValueError: pass
            rm = sacct_mem_gb(req_mem_s, entry["req_cores"])
            if rm > 0: entry["req_mem_gb"] = rm
        cpu_val = dur_sec(cpu_s)
        if cpu_val > entry["cpu_sec"]: entry["cpu_sec"] = cpu_val
        rss_val = mem_str_gb(max_rss_s)
        if rss_val > entry["cgroup_rss_gb"]: entry["cgroup_rss_gb"] = rss_val
    return rows


def load_sacct(sacct_arg: str | None, known_slurm_ids: set[str], default_tz: timezone, sacct_out: Path | None = None) -> dict[str, dict[str, Any]]:
    if not sacct_arg: return {}
    if sacct_arg == "auto":
        num_ids = sorted((s for s in known_slurm_ids if s.isdigit()), key=int)
        if not num_ids: return {}
        chunks: list[str] = []
        for i in range(0, len(num_ids), 200):
            cmd = ["sacct", "-j", ",".join(num_ids[i : i + 200]), "--parsable2", f"--format={SACCT_FIELDS}"]
            if i > 0: cmd.append("--noheader")
            try:
                res = subprocess.run(cmd, capture_output=True, text=True, check=False)
            except OSError:
                return {}
            if res.returncode == 0 and res.stdout:
                chunks.append(res.stdout.rstrip("\n"))
        raw_text = "\n".join(chunks) + ("\n" if chunks else "")
        if sacct_out and raw_text:
            sacct_out.parent.mkdir(parents=True, exist_ok=True)
            sacct_out.write_text(raw_text, encoding="utf-8")
        return parse_sacct_text(raw_text, known_slurm_ids, default_tz)
    p = Path(sacct_arg)
    if not p.exists(): return {}
    return parse_sacct_text(p.read_text(encoding="utf-8", errors="replace"), known_slurm_ids, default_tz)


def enrich_with_sacct(
    jobs: list[dict[str, Any]],
    all_lo: float | None,
    all_hi: float | None,
    sacct_rows: dict[str, dict[str, Any]],
) -> tuple[float | None, float | None]:
    by_sid = {j["slurm_job_id"]: j for j in jobs if j.get("slurm_job_id")}
    for sid, s in sacct_rows.items():
        rec = by_sid.get(sid)
        if rec is None:
            m = re.match(r"^toil_job_\d+_(.+)$", s["job_name"])
            jname = m.group(1) if m else (s["job_name"] or f"slurm_{sid}")
            rec = {
                "kind": "job", "stage": classify(jname), "name": jname, "target": "",
                "slurm_job_id": sid, "batch_id": "", "status": s["status"] or "UNKNOWN",
                "start_ts": s["start_ts"], "end_ts": None, "wall_sec": s["elapsed_sec"],
                "req_wall_sec": s["req_wall_sec"], "cpu_sec": s["cpu_sec"], "wait_sec": 0.0,
                "req_cores": s["req_cores"], "req_mem_gb": s["req_mem_gb"], "peak_mem_gb": 0.0,
                "cgroup_rss_gb": s["cgroup_rss_gb"], "detail": s["job_name"] or sid,
            }
            jobs.append(rec); by_sid[sid] = rec
        else:
            if s["status"]: rec["status"] = s["status"]
            if s["elapsed_sec"] > 0: rec["wall_sec"] = s["elapsed_sec"]
            if s["req_wall_sec"] > 0: rec["req_wall_sec"] = s["req_wall_sec"]
            if s["cpu_sec"] > 0: rec["cpu_sec"] = s["cpu_sec"]
            if s["req_cores"] > 0: rec["req_cores"] = s["req_cores"]
            if s["req_mem_gb"] > 0: rec["req_mem_gb"] = s["req_mem_gb"]
            if s["cgroup_rss_gb"] > 0: rec["cgroup_rss_gb"] = max(rec.get("cgroup_rss_gb", 0.0), s["cgroup_rss_gb"])
            if rec.get("start_ts") is None and s["start_ts"] is not None: rec["start_ts"] = s["start_ts"]
        if s["submit_ts"] is not None and s["start_ts"] is not None and s["start_ts"] >= s["submit_ts"]:
            rec["wait_sec"] = s["start_ts"] - s["submit_ts"]
        if s["start_ts"] is not None:
            end_ts = s["start_ts"] + s["elapsed_sec"]
            rec["end_ts"] = end_ts if rec.get("end_ts") is None else max(rec["end_ts"], end_ts)
            all_lo = s["start_ts"] if all_lo is None else min(all_lo, s["start_ts"])
            all_hi = end_ts if all_hi is None else max(all_hi, end_ts)
    return all_lo, all_hi


def build_reports(
    raw_path: Path | None,
    log_path: Path | None,
    wall_sec: float | None,
    leader_err_path: Path | list[Path] | None = None,
    sacct_arg: str | None = None,
    sacct_out: Path | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    leader_paths = _as_path_list(leader_err_path)
    default_tz = detect_default_tz(*leader_paths, log_path)
    all_lo, all_hi, jobs, cmds = parse_log_files(log_path, leader_paths)
    ext_slurm_ids = {j["slurm_job_id"] for j in jobs if j.get("has_external_slurm_id") and j.get("slurm_job_id")}
    if ext_slurm_ids:
        known_slurm_ids = ext_slurm_ids
    else:
        known_slurm_ids = {j["slurm_job_id"] for j in jobs if j.get("slurm_job_id")} | {
            c["slurm_job_id"] for c in cmds if c.get("slurm_job_id")
        }
    sacct_rows = load_sacct(sacct_arg, known_slurm_ids, default_tz, sacct_out)
    if sacct_rows:
        all_lo, all_hi = enrich_with_sacct(jobs, all_lo, all_hi, sacct_rows)
        _link_cmds_to_jobs(cmds, jobs)
    bounds = _compute_bounds(jobs, cmds)
    spans = {k: max(0.0, hi - lo) for k, (lo, hi) in bounds.items()}
    log_total = max(0.0, all_hi - all_lo) if all_lo is not None and all_hi is not None else None

    entries: dict[str, Any] = {}; jobs_agg: dict[str, Any] | None = None
    raw_total_run_time: float | None = None
    if raw_path and raw_path.exists():
        data = json.loads(raw_path.read_text(encoding="utf-8"))
        raw_total_run_time = float(data.get("total_run_time") or 0.0) or None
        if isinstance(data.get("job_types"), dict): entries.update(data["job_types"])
        entries.update({k: v for k, v in data.items() if k != "job_types" and isinstance(v, dict) and ("total_time" in v or "total_number" in v)})
        jobs_agg = entries.pop("jobs", None); entries.pop("worker", None)
        if (jobs_agg is not None and float(jobs_agg.get("total_number") or 0) <= 0) or not any(
            float(v.get("total_number") or 0) > 0 for v in entries.values()
        ):
            entries = {}; jobs_agg = None

    jobs_by_name: dict[str, list[dict[str, Any]]] = {}
    for j in jobs: jobs_by_name.setdefault(j["name"], []).append(j)
    cmd_peak_name: dict[str, float] = {}; cmd_peak_stage: dict[str, float] = {}
    for c in cmds:
        cmd_peak_name[c["name"]] = max(cmd_peak_name.get(c["name"], 0.0), c["peak_mem_gb"])
        cmd_peak_stage[c["stage"]] = max(cmd_peak_stage.get(c["stage"], 0.0), c["peak_mem_gb"])

    def _completed_cpu_den(jlist: list[dict[str, Any]]) -> float:
        cpu_jobs = [
            j for j in jlist
            if j["wall_sec"] > 0 and j["req_cores"] > 0
            and (float(j.get("cpu_sec", 0.0)) > 0 or j.get("status") not in ("RUNNING", "PENDING"))
        ]
        return sum(j["wall_sec"] / 3600.0 * j["req_cores"] for j in cpu_jobs)

    tasks: list[dict[str, Any]] = []
    if entries:
        short_counts: dict[str, int] = {}
        for k in entries:
            sk = k.rsplit(".", 1)[-1]
            short_counts[sk] = short_counts.get(sk, 0) + 1
        for name, info in entries.items():
            short_name = name.rsplit(".", 1)[-1]
            display_name = short_name if short_counts[short_name] == 1 else name
            matched = jobs_by_name.get(name) or jobs_by_name.get(short_name, [])
            req_c = max((j["req_cores"] for j in matched), default=0.0) or float(info.get("max_cores") or info.get("median_cores") or 0.0)
            req_m = max((j["req_mem_gb"] for j in matched), default=0.0)
            wh = float(info.get("total_time") or 0.0) / 3600.0
            raw_ch = float(info.get("total_clock") or 0.0) / 3600.0
            if raw_ch > 0.0:
                avg_c = float(info.get("average_cores") or req_c)
                ch = raw_ch; c_den = wh * avg_c
            else:
                ch = sum(float(j.get("cpu_sec", 0.0)) for j in matched) / 3600.0 if matched else 0.0
                c_den = _completed_cpu_den(matched)
            if sacct_rows or any(float(j.get("wait_sec", 0.0)) > 0 for j in matched):
                wait_h = sum(float(j.get("wait_sec", 0.0)) for j in matched) / 3600.0
            else:
                wait_h = float(info.get("total_wait") or 0.0) / 3600.0
            job_peak = max((j["peak_mem_gb"] for j in matched), default=0.0)
            cmd_peak = max(cmd_peak_name.get(name, 0.0), cmd_peak_name.get(short_name, 0.0))
            max_m = max(raw_mem_gb(float(info.get("max_memory") or 0.0)), cmd_peak, job_peak)
            cg_max = max((float(j.get("cgroup_rss_gb", 0.0)) for j in matched), default=0.0)
            req_w = max((float(j.get("req_wall_sec", 0.0)) for j in matched), default=0.0)
            med_s, max_s = float(info.get("median_time") or 0.0), float(info.get("max_time") or 0.0)
            tasks.append({
                "scope": "task", "stage": classify(name), "name": display_name, "n_jobs": int(round(float(info.get("total_number") or 0))),
                "wall_sec": "", "wall_hm": "NA", "worker_hours": round(wh, 3), "cpu_hours": round(ch, 3),
                "req_cores": round(req_c, 1) if req_c else "", "cpu_eff_pct": pct(ch, c_den),
                "wait_hours": round(wait_h, 3), "req_mem_gb": round(req_m, 2) if req_m else "",
                "median_mem_gb": round(raw_mem_gb(float(info.get("median_memory") or 0.0)), 2),
                "max_mem_gb": round(max_m, 2), "mem_eff_pct": pct(max_m, req_m),
                "median_job_sec": round(med_s, 1) if med_s else "", "max_job_sec": round(max_s, 1) if max_s else "",
                "straggler_ratio": f"{max_s / med_s:.2f}" if med_s > 0 and max_s > 0 else "",
                "cgroup_max_rss_gb": round(cg_max, 2) if cg_max > 0 else "",
                "req_wall_sec": round(req_w, 1) if req_w > 0 else "",
                "wall_eff_pct": pct(max_s, req_w),
                "_cpu_den": c_den,
            })
    else:
        for name, jlist in jobs_by_name.items():
            durs = [j["wall_sec"] for j in jlist if j["wall_sec"] > 0]
            wh = sum(durs) / 3600.0
            ch = sum(float(j.get("cpu_sec", 0.0)) for j in jlist) / 3600.0
            wait_h = sum(float(j.get("wait_sec", 0.0)) for j in jlist) / 3600.0
            req_c = max((j["req_cores"] for j in jlist), default=0.0)
            req_m = max((j["req_mem_gb"] for j in jlist), default=0.0)
            req_w = max((float(j.get("req_wall_sec", 0.0)) for j in jlist), default=0.0)
            c_den = _completed_cpu_den(jlist)
            job_peaks = [j["peak_mem_gb"] for j in jlist if j["peak_mem_gb"] > 0]
            max_m = max([*job_peaks, cmd_peak_name.get(name, 0.0)], default=0.0)
            cg_max = max((float(j.get("cgroup_rss_gb", 0.0)) for j in jlist), default=0.0)
            med_s, max_s = median(durs), max(durs, default=0.0)
            tasks.append({
                "scope": "task", "stage": classify(name), "name": name, "n_jobs": len(jlist),
                "wall_sec": "", "wall_hm": "NA", "worker_hours": round(wh, 3), "cpu_hours": round(ch, 3),
                "req_cores": round(req_c, 1) if req_c else "", "cpu_eff_pct": pct(ch, c_den),
                "wait_hours": round(wait_h, 3), "req_mem_gb": round(req_m, 2) if req_m else "",
                "median_mem_gb": round(median(job_peaks), 2) if job_peaks else "",
                "max_mem_gb": round(max_m, 2), "mem_eff_pct": pct(max_m, req_m),
                "median_job_sec": round(med_s, 1) if med_s else "", "max_job_sec": round(max_s, 1) if max_s else "",
                "straggler_ratio": f"{max_s / med_s:.2f}" if med_s > 0 and max_s > 0 else "",
                "cgroup_max_rss_gb": round(cg_max, 2) if cg_max > 0 else "",
                "req_wall_sec": round(req_w, 1) if req_w > 0 else "",
                "wall_eff_pct": pct(max_s, req_w),
                "_cpu_den": c_den,
            })
    tasks.sort(key=lambda r: (-float(r["worker_hours"]), str(r["name"])))

    rows: list[dict[str, Any]] = []
    for st in STAGES:
        sub = [t for t in tasks if t["stage"] == st]
        if not sub and st not in spans and st not in cmd_peak_stage: continue
        w = spans.get(st)
        wh = sum(float(t["worker_hours"]) for t in sub)
        ch = sum(float(t["cpu_hours"]) for t in sub)
        c_den = sum(float(t["_cpu_den"]) for t in sub)
        req_c = max((float(t["req_cores"]) for t in sub if t["req_cores"]), default=0.0)
        req_m = max((float(t["req_mem_gb"]) for t in sub if t["req_mem_gb"]), default=0.0)
        max_m = max([*(float(t["max_mem_gb"]) for t in sub), cmd_peak_stage.get(st, 0.0)], default=0.0)
        cg_max = max((float(t["cgroup_max_rss_gb"]) for t in sub if t["cgroup_max_rss_gb"]), default=0.0)
        max_s = max((float(t["max_job_sec"]) for t in sub if t["max_job_sec"]), default=0.0)
        max_req_w = max((float(t["req_wall_sec"]) for t in sub if t["req_wall_sec"]), default=0.0)
        rows.append({
            "scope": "stage", "stage": st, "name": st, "n_jobs": sum(int(t["n_jobs"]) for t in sub),
            "wall_sec": round(w, 2) if w is not None else "", "wall_hm": fmt_hm(w),
            "worker_hours": round(wh, 3), "cpu_hours": round(ch, 3),
            "req_cores": round(req_c, 1) if req_c else "", "cpu_eff_pct": pct(ch, c_den),
            "wait_hours": round(sum(float(t["wait_hours"]) for t in sub), 3),
            "req_mem_gb": round(req_m, 2) if req_m else "", "median_mem_gb": "",
            "max_mem_gb": round(max_m, 2), "mem_eff_pct": pct(max_m, req_m),
            "median_job_sec": "", "max_job_sec": round(max_s, 1) if max_s else "", "straggler_ratio": "",
            "cgroup_max_rss_gb": round(cg_max, 2) if cg_max > 0 else "",
            "req_wall_sec": round(max_req_w, 1) if max_req_w > 0 else "",
            "wall_eff_pct": pct(max_s, max_req_w),
        })

    tot_w = wall_sec if wall_sec is not None else (max(log_total or 0.0, raw_total_run_time or 0.0) or None)
    tot_wh = float(jobs_agg.get("total_time") or 0.0) / 3600.0 if jobs_agg else sum(float(t["worker_hours"]) for t in tasks)
    tot_ch = float(jobs_agg.get("total_clock") or 0.0) / 3600.0 if jobs_agg else sum(float(t["cpu_hours"]) for t in tasks)
    tot_den = sum(float(t["_cpu_den"]) for t in tasks)
    tot_rm = max((float(t["req_mem_gb"]) for t in tasks if t["req_mem_gb"]), default=0.0)
    tot_mm = max([*(float(t["max_mem_gb"]) for t in tasks), *cmd_peak_stage.values()], default=0.0)
    tot_cg = max((float(t["cgroup_max_rss_gb"]) for t in tasks if t["cgroup_max_rss_gb"]), default=0.0)
    tot_req_w = max((float(t["req_wall_sec"]) for t in tasks if t["req_wall_sec"]), default=0.0)
    tot_wait_h = (
        round(sum(float(t["wait_hours"]) for t in tasks), 3)
        if (sacct_rows or not jobs_agg)
        else round(float(jobs_agg.get("total_wait") or 0.0) / 3600.0, 3)
    )
    rows.append({
        "scope": "stage", "stage": "TOTAL", "name": "TOTAL",
        "n_jobs": int(round(float(jobs_agg.get("total_number") or 0))) if jobs_agg else sum(int(t["n_jobs"]) for t in tasks),
        "wall_sec": round(tot_w, 2) if tot_w is not None else "", "wall_hm": fmt_hm(tot_w),
        "worker_hours": round(tot_wh, 3), "cpu_hours": round(tot_ch, 3),
        "req_cores": "", "cpu_eff_pct": pct(tot_ch, tot_den),
        "wait_hours": tot_wait_h,
        "req_mem_gb": round(tot_rm, 2) if tot_rm else "", "median_mem_gb": "",
        "max_mem_gb": round(tot_mm, 2), "mem_eff_pct": pct(tot_mm, tot_rm),
        "median_job_sec": "", "max_job_sec": "", "straggler_ratio": "",
        "cgroup_max_rss_gb": round(tot_cg, 2) if tot_cg > 0 else "",
        "req_wall_sec": round(tot_req_w, 1) if tot_req_w > 0 else "",
        "wall_eff_pct": "",
    })

    hotspots = sorted(
        [{
            **r,
            "wall_sec": round(r["wall_sec"], 2), "wall_hm": fmt_hm(r["wall_sec"]),
            "req_cores": round(r["req_cores"], 1) if r["req_cores"] else "",
            "req_mem_gb": round(r["req_mem_gb"], 2) if r["req_mem_gb"] else "",
            "peak_mem_gb": round(r["peak_mem_gb"], 2) if r["peak_mem_gb"] else "",
            "cgroup_rss_gb": round(r["cgroup_rss_gb"], 2) if r.get("cgroup_rss_gb") else "",
            "req_wall_sec": round(float(r.get("req_wall_sec", 0.0)), 2) if r.get("req_wall_sec") else "",
            "cpu_sec": round(float(r.get("cpu_sec", 0.0)), 2) if r.get("cpu_sec") else "",
            "eff_threads": round(float(r["cpu_sec"]) / float(r["wall_sec"]), 2)
            if (float(r.get("cpu_sec", 0.0)) > 0 and float(r.get("wall_sec", 0.0)) > 0) else "",
            "wait_sec": round(float(r.get("wait_sec", 0.0)), 2) if r.get("wait_sec") else "",
        } for r in (cmds + jobs)],
        key=lambda r: (-float(r["wall_sec"]), str(r["name"])),
    )
    return rows + tasks, hotspots


def _fmt_tsv(cols: tuple[str, ...], rows: list[dict[str, Any]]) -> str:
    return "\n".join(["\t".join(cols), *("\t".join(str(r.get(c, "")) for c in cols) for r in rows)]) + "\n"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Extract Cactus/Toil weakspot telemetry (post-run or mid-run).")
    p.add_argument("toil_raw_pos", nargs="?", type=Path); p.add_argument("cactus_log_pos", nargs="?", type=Path)
    p.add_argument("--toil-raw", type=Path); p.add_argument("--cactus-log", type=Path)
    p.add_argument("--leader-err", type=Path, action="append", default=[])
    p.add_argument("--sacct", help="Path to sacct --parsable2 output, or 'auto' to query SLURM sacct for known job IDs.")
    p.add_argument("--sacct-out", type=Path, help="Optional path to save queried sacct --parsable2 output when --sacct auto.")
    p.add_argument("--wall-sec", type=float); p.add_argument("-o", "--output", type=Path); p.add_argument("--hotspots", type=Path)
    a = p.parse_args(argv); raw_p, log_p = a.toil_raw or a.toil_raw_pos, a.cactus_log or a.cactus_log_pos
    if raw_p is None and log_p is None and not a.leader_err and not a.sacct:
        p.error("Provide toil_stats.raw.json, --cactus-log, --leader-err, and/or --sacct")
    stage_rows, hotspots = build_reports(raw_p, log_p, a.wall_sec, a.leader_err, a.sacct, a.sacct_out)
    text = _fmt_tsv(STAGE_COLS, stage_rows)
    if a.output: a.output.parent.mkdir(parents=True, exist_ok=True); a.output.write_text(text, encoding="utf-8")
    else: sys.stdout.write(text)
    hp_out = a.hotspots or (a.output.parent / "command_hotspots.tsv" if (a.output and str(a.output) != "/dev/stdout") else None)
    if hp_out: hp_out.parent.mkdir(parents=True, exist_ok=True); hp_out.write_text(_fmt_tsv(HOT_COLS, hotspots), encoding="utf-8")
    return 0


if __name__ == "__main__": raise SystemExit(main())
