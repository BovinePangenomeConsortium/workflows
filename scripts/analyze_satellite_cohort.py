#!/usr/bin/env python3
"""Automated cohort-level statistical, structural, sex, and lineage satellite analysis.

Runs identically on Phase 1 (per-sample membership + SRF CSV), Phase 2 (unified catalog
abundances + BED summaries + assembly verification + de novo X/Y scans + QC/SNP PCA),
or any future assembly collection. Implemented using only the Python 3.14+ standard library.

Strict privacy default (--privacy-mode): breed names and un-obscured animal labels are
never emitted into any output table or Markdown report.
"""

import sys

if sys.version_info < (3, 14):
    raise SystemExit(
        f"Python 3.14+ is required (found {sys.version_info.major}.{sys.version_info.minor})."
    )

import argparse
import collections
import csv
import io
import math
import re
import statistics
from collections.abc import Sequence
from compression import gzip, zstd
from dataclasses import dataclass, field
from itertools import chain
from pathlib import Path

_BOS_TAURUS_GROUP: frozenset[str] = frozenset(
    {"Bos taurus", "Bos indicus", "Bos taurus x Bos indicus"}
)
_FAM_RE = re.compile(r"^(C\d+)_S\d+")
_SUB_RE = re.compile(r"^(C\d+_S\d+)")
_LEN_RE = re.compile(r"_L\d+$")

type EntityKey = tuple[str, str]


@dataclass(slots=True)
class SampleRecord:
    sample: str
    sex: str = "unknown"
    species: str = "unknown"
    genome_size_gb: float = float("nan")
    ng50_mb: float = float("nan")
    snps: float = float("nan")
    auto_covered: float = float("nan")
    x_covered: float = float("nan")
    y_covered: float = float("nan")
    mt_covered: float = float("nan")
    snp_pcs: list[float] = field(default_factory=list)
    subspecies: str = ""


@dataclass(slots=True)
class EntityInfo:
    id: str
    family_id: str
    catalog_id: str
    ref_name: str = "unannotated"
    rep_length: int = 0
    gc_pct: str = "NA"
    cpg_oe: str = "NA"
    internal_subperiod_bp: str = "NA"
    superfamily_links: str = "NA"


@dataclass(slots=True)
class CollapsedChromBucket:
    bp: int = 0
    max_arr: int = 0
    n50_wsum: float = 0.0
    bp_ge: int = 0
    prox: float = 0.0
    peri: float = 0.0
    deep: float = 0.0
    dist: float = 0.0
    mid: float = 0.0


@dataclass(slots=True)
class ChromAggStats:
    tot_bp: int = 0
    plc_bp: int = 0
    unp_bp: int = 0
    samples_any: set[str] = field(default_factory=set)
    samples_plc: set[str] = field(default_factory=set)
    max_arr: int = 0
    n50_list: list[float] = field(default_factory=list)
    bp_ge: int = 0
    prox: float = 0.0
    peri: float = 0.0
    deep: float = 0.0
    dist: float = 0.0
    mid: float = 0.0
    by_chrom: collections.defaultdict[str, int] = field(
        default_factory=lambda: collections.defaultdict(int)
    )


def open_text(path: Path, *, newline: str | None = None) -> io.TextIOBase:
    with path.open("rb") as probe:
        magic = probe.read(4)
    if magic.startswith(b"\x1f\x8b"):
        return gzip.open(path, "rt", encoding="utf-8", newline=newline)
    if magic == b"\x28\xb5\x2f\xfd":
        return zstd.open(path, "rt", encoding="utf-8", newline=newline)
    return path.open("rt", encoding="utf-8", newline=newline)


def safe_float(val: object) -> float:
    if val is None:
        return float("nan")
    s = str(val).strip()
    if not s or s.upper() in ("NA", "NAN", "NONE", "."):
        return float("nan")
    try:
        return float(s)
    except ValueError:
        return float("nan")


def safe_int(val: object, default: int = 0) -> int:
    f = safe_float(val)
    return default if math.isnan(f) else int(round(f))


def _first_nonempty(row: dict[str, str], *keys: str) -> str:
    for k in keys:
        if k in row and row[k] is not None:
            v = str(row[k]).strip()
            if v:
                return v
    return ""


def read_delimited(path: Path) -> list[dict[str, str]]:
    with open_text(path, newline="") as fin:
        first_line = next((line for line in fin if line.strip()), "")
        if not first_line:
            return []
        first_line = first_line.lstrip("\ufeff")
        delim = "\t" if "\t" in first_line else ","
        return [
            {
                k.strip().lstrip("\ufeff"): (v.strip() if isinstance(v, str) else v)
                for k, v in r.items()
                if k is not None
            }
            for r in csv.DictReader(chain((first_line,), fin), delimiter=delim)
        ]


def resolve_sample_id(row: dict[str, str]) -> str | None:
    aid = _first_nonempty(row, "Animal ID", "animal_id")
    hap = _first_nonempty(row, "Haplotype", "haplotype")
    if aid and hap:
        return f"{aid}_{hap}"
    if v := _first_nonempty(row, "sample", "Sample", "Filename", "filename", "IID", "#IID"):
        return v
    return None


def fallback_fam_sub(cid: str) -> tuple[str, str]:
    mf = _FAM_RE.match(cid)
    ms = _SUB_RE.match(cid)
    if mf and ms:
        return mf.group(1), ms.group(1)
    if cid.startswith(("REF_", "EXTRA_")):
        stripped = _LEN_RE.sub("", cid)
        return stripped, stripped
    return cid, cid


def log_comb(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact(a: int, b: int, c: int, d: int) -> tuple[float, float]:
    """Return (two_sided_p, greater_one_sided_p) for 2x2 table [[a, b], [c, d]]."""
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    if n == 0 or r1 == 0 or r2 == 0 or c1 == 0 or c1 == n:
        return 1.0, 1.0
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    denom = log_comb(n, c1)
    p_obs = math.exp(log_comb(r1, a) + log_comb(r2, c) - denom)
    p_two = 0.0
    p_gt = 0.0
    tol = p_obs * (1.0 + 1e-12)
    for x in range(lo, hi + 1):
        px = math.exp(log_comb(r1, x) + log_comb(r2, c1 - x) - denom)
        if px <= tol:
            p_two += px
        if x >= a:
            p_gt += px
    return min(1.0, p_two), min(1.0, p_gt)


def bh_fdr(pvals: Sequence[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    qvals = [1.0] * n
    prev = 1.0
    for rank_rev in range(n - 1, -1, -1):
        idx = order[rank_rev]
        rank = rank_rev + 1
        val = min(prev, pvals[idx] * n / rank)
        qvals[idx] = max(0.0, min(1.0, val))
        prev = qvals[idx]
    return qvals


def average_ranks(vals: Sequence[float]) -> list[float]:
    n = len(vals)
    order = sorted(range(n), key=lambda i: vals[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i + 1
        while j < n and vals[order[j]] == vals[order[i]]:
            j += 1
        avg_r = 0.5 * (i + j - 1) + 1.0
        for k in range(i, j):
            ranks[order[k]] = avg_r
        i = j
    return ranks


def _corr_pvalue(r: float, n: int) -> float:
    if n < 6:
        return float("nan")
    ar = abs(r)
    if ar >= 1.0 - 1e-12:
        return 0.0
    # Wallace approximation mapping Student-t(df=n-2) to standard normal
    df = n - 2
    t2 = df * (ar * ar) / (1.0 - ar * ar)
    z = math.sqrt((df - 0.5) * math.log1p(t2 / df))
    return min(1.0, math.erfc(z / math.sqrt(2.0)))


def pearson_corr(xs: Sequence[float], ys: Sequence[float]) -> tuple[float, float, int]:
    pairs = [(x, y) for x, y in zip(xs, ys) if not (math.isnan(x) or math.isnan(y))]
    n = len(pairs)
    if n < 4:
        return float("nan"), float("nan"), n
    mx = sum(x for x, _ in pairs) / n
    my = sum(y for _, y in pairs) / n
    dx_vals = [x - mx for x, _ in pairs]
    dy_vals = [y - my for _, y in pairs]
    num = math.sumprod(dx_vals, dy_vals)
    dx = math.sumprod(dx_vals, dx_vals)
    dy = math.sumprod(dy_vals, dy_vals)
    den = math.sqrt(dx * dy)
    if den <= 1e-15:
        return float("nan"), float("nan"), n
    r = max(-1.0, min(1.0, num / den))
    return r, _corr_pvalue(r, n), n


def spearman_corr(xs: Sequence[float], ys: Sequence[float]) -> tuple[float, float, int]:
    pairs = [(x, y) for x, y in zip(xs, ys) if not (math.isnan(x) or math.isnan(y))]
    n = len(pairs)
    if n < 4:
        return float("nan"), float("nan"), n
    rx = average_ranks([x for x, _ in pairs])
    ry = average_ranks([y for _, y in pairs])
    return pearson_corr(rx, ry)


def jacobi_eigen(
    matrix: list[list[float]], max_sweeps: int = 80
) -> tuple[list[float], list[list[float]]]:
    """Exact cyclic Jacobi eigendecomposition for a symmetric P x P matrix.

    Returns (eigenvalues_desc, eigenvectors_columns) where eigenvectors_columns[j][i]
    gives feature i's loading on component j (max-abs element oriented positive).
    """
    p = len(matrix)
    if p == 0:
        return [], []
    a = [row[:] for row in matrix]
    v = [[1.0 if i == j else 0.0 for j in range(p)] for i in range(p)]

    for _ in range(max_sweeps):
        off_norm = 0.0
        for i in range(p):
            for j in range(i + 1, p):
                off_norm += a[i][j] * a[i][j]
        if off_norm <= 1e-22:
            break
        for r in range(p):
            for q in range(r + 1, p):
                g = a[r][q]
                if abs(g) <= 1e-14 * (abs(a[r][r]) + abs(a[q][q]) + 1.0):
                    continue
                h = a[q][q] - a[r][r]
                if abs(h) <= 1e-30:
                    t = 1.0
                else:
                    tau = h / (2.0 * g)
                    t = (1.0 if tau >= 0.0 else -1.0) / (
                        abs(tau) + math.sqrt(1.0 + tau * tau)
                    )
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                tau_rot = s / (1.0 + c)

                a[r][r] -= t * g
                a[q][q] += t * g
                a[r][q] = 0.0
                a[q][r] = 0.0

                for k in range(p):
                    if k == r or k == q:
                        continue
                    akr = a[k][r]
                    akq = a[k][q]
                    a[k][r] = a[r][k] = akr - s * (akq + tau_rot * akr)
                    a[k][q] = a[q][k] = akq + s * (akr - tau_rot * akq)

                for k in range(p):
                    vkr = v[k][r]
                    vkq = v[k][q]
                    v[k][r] = vkr - s * (vkq + tau_rot * vkr)
                    v[k][q] = vkq + s * (vkr - tau_rot * vkq)

    order = sorted(range(p), key=lambda i: a[i][i], reverse=True)
    evals: list[float] = []
    evecs: list[list[float]] = []
    for idx in order:
        ev = max(0.0, a[idx][idx])
        vec = [v[row][idx] for row in range(p)]
        if vec:
            max_i = max(range(p), key=lambda r: abs(vec[r]))
            if vec[max_i] < 0.0:
                vec = [-x for x in vec]
        evals.append(ev)
        evecs.append(vec)
    return evals, evecs


def compute_yanai_tau(values: Sequence[float]) -> float:
    if len(values) < 2:
        return 0.0
    vmax = max(values)
    if vmax <= 0.0:
        return 0.0
    return sum(1.0 - (v / vmax) for v in values) / (len(values) - 1)


def _populate_qc_fields(
    rec: SampleRecord, row: dict[str, str], *, overwrite: bool
) -> None:
    gs = safe_float(row.get("genome size"))
    if not math.isnan(gs) and (overwrite or math.isnan(rec.genome_size_gb)):
        rec.genome_size_gb = gs / 1e9 if gs > 1e6 else gs
    ng50 = safe_float(row.get("NG50"))
    if not math.isnan(ng50) and (overwrite or math.isnan(rec.ng50_mb)):
        rec.ng50_mb = ng50 / 1e6 if ng50 > 1e4 else ng50
    snps = safe_float(row.get("SNPs"))
    if not math.isnan(snps) and (overwrite or math.isnan(rec.snps)):
        rec.snps = snps
    for src_k, attr in (
        ("autosomes covered", "auto_covered"),
        ("X covered", "x_covered"),
        ("Y covered", "y_covered"),
        ("MT covered", "mt_covered"),
    ):
        val = safe_float(row.get(src_k))
        if not math.isnan(val) and (overwrite or math.isnan(getattr(rec, attr))):
            setattr(rec, attr, val)


def load_metadata_and_qc(
    meta_path: Path | None,
    qc_path: Path | None,
    eigenvec_path: Path | None,
    privacy_mode: bool,
) -> tuple[dict[str, SampleRecord], int]:
    """Merge metadata, QC_summary, and plink2 eigenvec into sample -> SampleRecord."""
    samples: dict[str, SampleRecord] = {}
    alias_to_sid: dict[str, str] = {}

    def ensure_sample(sid: str) -> SampleRecord:
        rec = samples.get(sid)
        if rec is None:
            rec = SampleRecord(sample=sid)
            samples[sid] = rec
        return rec

    if meta_path:
        for row in read_delimited(meta_path):
            sid = resolve_sample_id(row)
            if not sid:
                continue
            alias_to_sid[sid] = sid
            for col in ("Filename", "filename", "sample", "Sample", "IID", "#IID"):
                if alias := (row.get(col) or "").strip():
                    alias_to_sid[alias] = sid
            rec = ensure_sample(sid)
            if sex_val := _first_nonempty(row, "Sex", "sex", "inferred_sex"):
                rec.sex = sex_val
            if sp_val := _first_nonempty(row, "Species", "species"):
                rec.species = sp_val
            _populate_qc_fields(rec, row, overwrite=True)
            # Strictly never retain Breed or raw Animal ID when privacy_mode is True
            if not privacy_mode and (sub_val := _first_nonempty(row, "Subspecies", "subspecies")):
                rec.subspecies = sub_val

    if qc_path:
        for row in read_delimited(qc_path):
            raw_sid = resolve_sample_id(row)
            if not raw_sid:
                continue
            sid = alias_to_sid.get(raw_sid, raw_sid)
            _populate_qc_fields(ensure_sample(sid), row, overwrite=False)

    max_snp_pcs = 0
    if eigenvec_path and eigenvec_path.exists():
        with open_text(eigenvec_path) as fin:
            header_cols: list[str] | None = None
            id_col = 0
            pc_cols: list[int] = []
            for raw in fin:
                line = raw.lstrip("\ufeff").strip()
                if not line:
                    continue
                toks = line.split()
                if line.startswith("#") or (
                    header_cols is None
                    and any(
                        t.upper().startswith("PC") or t.upper() in ("IID", "FID")
                        for t in toks
                    )
                ):
                    clean_hdr = [t.lstrip("#") for t in toks]
                    header_cols = clean_hdr
                    up = [h.upper() for h in clean_hdr]
                    if "IID" in up:
                        id_col = up.index("IID")
                    elif "FID" in up:
                        id_col = up.index("FID")
                    else:
                        id_col = 0
                    pc_cols = [i for i, h in enumerate(up) if re.match(r"^PC\d+$", h)]
                    if not pc_cols:
                        pc_cols = list(range(id_col + 1, len(clean_hdr)))
                    continue
                if header_cols is None:
                    # Headerless plink eigenvec: IID PC1 PC2 ... or FID IID PC1 ...
                    if len(toks) >= 3 and math.isnan(safe_float(toks[1])):
                        id_col = 1
                        pc_cols = list(range(2, len(toks)))
                    else:
                        id_col = 0
                        pc_cols = list(range(1, len(toks)))
                    header_cols = []
                if len(toks) <= id_col:
                    continue
                raw_sid = toks[id_col]
                sid = alias_to_sid.get(raw_sid, raw_sid)
                pcs = [
                    safe_float(toks[i]) if i < len(toks) else float("nan")
                    for i in pc_cols
                ]
                if pcs:
                    rec = ensure_sample(sid)
                    rec.snp_pcs = pcs
                    max_snp_pcs = max(max_snp_pcs, len(pcs))

    return samples, min(5, max_snp_pcs)


def fmt_num(val: float, digits: int = 4) -> str:
    if math.isnan(val):
        return "NA"
    return f"{val:.{digits}f}"


def fmt_sci(val: float) -> str:
    if math.isnan(val):
        return "NA"
    if val == 0.0:
        return "0.0"
    if abs(val) < 1e-4:
        return f"{val:.3e}"
    return f"{val:.6f}"


def run_analysis(args: argparse.Namespace) -> None:
    args.out_dir.mkdir(parents=True, exist_ok=True)
    meta, n_snp_pcs = load_metadata_and_qc(
        args.metadata, args.qc_summary, args.eigenvec, args.privacy_mode
    )

    # 1. Load catalog summary metadata if available
    entity_info: dict[EntityKey, EntityInfo] = {}
    fam_sub_reps: dict[str, tuple[int, str, str]] = {}

    if args.catalog_summary:
        for row in read_delimited(args.catalog_summary):
            cid = row["catalog_id"]
            fam = row["family_id"]
            sub = row["subfamily_id"]
            ref_name = row.get("ref_name", "unannotated")
            rep_len = safe_int(row.get("rep_length"))
            tot_bp = safe_int(row.get("total_bp"))
            gc_pct = row.get("gc_pct", "NA")
            cpg_oe = row.get("cpg_oe", "NA")
            subperiod = row.get("internal_subperiod_bp", "NA")
            sf_links = row.get("superfamily_links", "NA")

            entity_info[("subfamily", sub)] = EntityInfo(
                id=sub,
                family_id=fam,
                catalog_id=cid,
                ref_name=ref_name,
                rep_length=rep_len,
                gc_pct=gc_pct,
                cpg_oe=cpg_oe,
                internal_subperiod_bp=subperiod,
                superfamily_links=sf_links,
            )
            if fam not in fam_sub_reps or tot_bp > fam_sub_reps[fam][0]:
                fam_sub_reps[fam] = (tot_bp, sub, cid)
                entity_info[("family", fam)] = EntityInfo(
                    id=fam,
                    family_id=fam,
                    catalog_id=cid,
                    ref_name=ref_name,
                    rep_length=rep_len,
                    gc_pct=gc_pct,
                    cpg_oe=cpg_oe,
                    internal_subperiod_bp=subperiod,
                    superfamily_links=sf_links,
                )

    # 2. Load abundance data (--unified-abun preferred, else --membership)
    fam_bp: collections.defaultdict[str, collections.defaultdict[str, int]] = (
        collections.defaultdict(lambda: collections.defaultdict(int))
    )
    sub_bp: collections.defaultdict[str, collections.defaultdict[str, int]] = (
        collections.defaultdict(lambda: collections.defaultdict(int))
    )
    sample_sat_bp: collections.defaultdict[str, int] = collections.defaultdict(int)
    all_samples_set: set[str] = set()

    def register_entity(
        fam: str, sub: str, cid: str, ref_name: str, rep_len: int
    ) -> None:
        if ("subfamily", sub) not in entity_info:
            entity_info[("subfamily", sub)] = EntityInfo(
                id=sub,
                family_id=fam,
                catalog_id=cid,
                ref_name=ref_name,
                rep_length=rep_len,
            )
        if ("family", fam) not in entity_info:
            entity_info[("family", fam)] = EntityInfo(
                id=fam,
                family_id=fam,
                catalog_id=cid,
                ref_name=ref_name,
                rep_length=rep_len,
            )
        elif rep_len > 0 and entity_info[("family", fam)].rep_length == 0:
            entity_info[("family", fam)].rep_length = rep_len

    if args.unified_abun:
        for row in read_delimited(args.unified_abun):
            s = (row.get("sample") or "").strip()
            if not s:
                continue
            cid = row["catalog_id"].strip()
            bp = safe_int(row.get("bp"))
            def_fam, def_sub = fallback_fam_sub(cid)
            sub_info = entity_info.get(("subfamily", def_sub))
            fam = (row.get("family_id") or "").strip() or (
                (sub_info.family_id or def_fam) if sub_info else def_fam
            )
            sub = (row.get("subfamily_id") or "").strip() or def_sub
            sub_info_exact = entity_info.get(("subfamily", sub))
            ref_name = (row.get("ref_name") or "").strip() or (
                (sub_info_exact.ref_name or "unannotated")
                if sub_info_exact
                else "unannotated"
            )
            rep_len = safe_int(row.get("rep_length"))
            all_samples_set.add(s)
            if bp > 0:
                fam_bp[fam][s] += bp
                sub_bp[sub][s] += bp
                sample_sat_bp[s] += bp
            register_entity(fam, sub, cid, ref_name, rep_len)

            asm_bp = safe_float(row.get("assembly_bp"))
            if not math.isnan(asm_bp) and asm_bp > 0:
                rec = meta.get(s)
                if rec is None:
                    rec = SampleRecord(sample=s)
                    meta[s] = rec
                if math.isnan(rec.genome_size_gb):
                    rec.genome_size_gb = asm_bp / 1e9 if asm_bp > 1e6 else asm_bp
    else:
        for row in read_delimited(args.membership):
            s = (row.get("sample") or "").strip()
            if not s:
                continue
            fam = row["family_id"].strip()
            sub = row["subfamily_id"].strip()
            cid = row["catalog_id"].strip()
            ref_name = (row.get("ref_name") or "unannotated").strip()
            rep_len = safe_int(row.get("length"))
            bp = safe_int(row.get("bp"))
            all_samples_set.add(s)
            if bp > 0:
                fam_bp[fam][s] += bp
                sub_bp[sub][s] += bp
                sample_sat_bp[s] += bp
            register_entity(fam, sub, cid, ref_name, rep_len)

    all_samples = sorted(all_samples_set)

    # Pre-load direct FASTA array verification & optional family-merged unified arrays
    ver_rows = (
        read_delimited(args.array_verify)
        if args.array_verify and args.array_verify.exists()
        else []
    )
    ver_tandem_counts: collections.defaultdict[EntityKey, list[int]] = collections.defaultdict(
        lambda: [0, 0]
    )
    _confirmed_statuses = {
        "CONFIRMED_TANDEM",
        "CONFIRMED_HOR",
        "CONFIRMED_SUBREPEAT",
        "CONFIRMED_TANDEM_SHIFTED",
    }
    for vr in ver_rows:
        st_val = (vr.get("status") or "").strip()
        is_conf = 1 if st_val in _confirmed_statuses else 0
        for lvl, kcol in (("family", "family_id"), ("subfamily", "subfamily_id")):
            eid = (vr.get(kcol) or "").strip()
            if eid:
                ver_tandem_counts[(lvl, eid)][0] += is_conf
                ver_tandem_counts[(lvl, eid)][1] += 1

    fam_merged_stats: dict[str, tuple[int, int, float]] = {}
    if args.unified_arrays and args.unified_arrays.exists():
        by_ctg_fam: collections.defaultdict[
            tuple[str, str, str], list[tuple[int, int, int]]
        ] = collections.defaultdict(list)
        with open_text(args.unified_arrays, newline="") as fin:
            for row in csv.DictReader(fin, delimiter="\t"):
                fam = (row.get("family_id") or "").strip()
                cov = safe_int(row.get("covered_bp"))
                if not fam or cov <= 0:
                    continue
                by_ctg_fam[(row["sample"].strip(), row["contig"].strip(), fam)].append(
                    (safe_int(row.get("contig_start")), safe_int(row.get("contig_end")), cov)
                )
        merged_covs_by_fam: collections.defaultdict[str, list[int]] = collections.defaultdict(list)
        for (_, _, fam), ivs in by_ctg_fam.items():
            ivs.sort()
            cur_e, cur_cov = ivs[0][1], ivs[0][2]
            for s0, e0, cov0 in ivs[1:]:
                if s0 <= cur_e + 10_000:
                    cur_e = max(cur_e, e0)
                    cur_cov += cov0
                else:
                    merged_covs_by_fam[fam].append(cur_cov)
                    cur_e, cur_cov = e0, cov0
            merged_covs_by_fam[fam].append(cur_cov)
        for fam, lens in merged_covs_by_fam.items():
            lens_desc = sorted(lens, reverse=True)
            tot_c = sum(lens_desc) or 1
            half_c = tot_c / 2.0
            acc_c = 0
            n50_val = lens_desc[-1]
            for x in lens_desc:
                acc_c += x
                if acc_c >= half_c:
                    n50_val = x
                    break
            ge50 = sum(x for x in lens_desc if x >= 50_000) / tot_c
            fam_merged_stats[fam] = (n50_val, lens_desc[0], ge50)

    # 3. Parse chrom_summary.tsv if supplied
    chrom_stats: collections.defaultdict[EntityKey, ChromAggStats] = (
        collections.defaultdict(ChromAggStats)
    )
    observed_nuclear_chroms: set[str] = set()

    if args.chrom_summary:
        raw_rows = read_delimited(args.chrom_summary)
        # Key: (level, id, sample, chrom, is_placed)
        collapsed: collections.defaultdict[
            tuple[str, str, str, str, bool], CollapsedChromBucket
        ] = collections.defaultdict(CollapsedChromBucket)
        for row in raw_rows:
            s = (row.get("sample") or "").strip()
            if not s:
                continue
            fam = row["family_id"].strip()
            sub = row["subfamily_id"].strip()
            cid = row["catalog_id"].strip()
            ref_name = (row.get("ref_name") or "unannotated").strip()
            chrom = row["chrom"].strip()
            is_placed = row["is_placed"].strip().upper() == "TRUE"
            bp = safe_int(row.get("bp"))
            if bp <= 0:
                continue
            if is_placed and chrom != "MT":
                observed_nuclear_chroms.add(chrom)
            max_arr = safe_int(row.get("max_array_bp"))
            n50_arr = safe_int(row.get("n50_array_bp"))
            bp_ge = safe_int(row.get("bp_ge_min_array"))
            if "bp_ge_min_array" not in row and "frac_bp_ge_min_array" in row:
                bp_ge = int(round(bp * safe_float(row.get("frac_bp_ge_min_array"))))
            fp = max(0.0, safe_float(row.get("frac_prox_0_5Mb")))
            fpe = max(0.0, safe_float(row.get("frac_pericent_5_15Mb")))
            fde = max(0.0, safe_float(row.get("frac_deep_15_25Mb")))
            fdi = max(0.0, safe_float(row.get("frac_distal_5Mb")))
            fmi = max(0.0, safe_float(row.get("frac_mid_arm")))
            for v_arr in (fp, fpe, fde, fdi, fmi):
                if math.isnan(v_arr):
                    fp = fpe = fde = fdi = fmi = 0.0
                    break
            register_entity(fam, sub, cid, ref_name, 0)

            for lvl, eid in (("family", fam), ("subfamily", sub)):
                b = collapsed[(lvl, eid, s, chrom, is_placed)]
                b.bp += bp
                if max_arr > b.max_arr:
                    b.max_arr = max_arr
                b.n50_wsum += n50_arr * bp
                b.bp_ge += bp_ge
                if is_placed:
                    b.prox += fp * bp
                    b.peri += fpe * bp
                    b.deep += fde * bp
                    b.dist += fdi * bp
                    b.mid += fmi * bp

        for (lvl, eid, s, chrom, is_placed), b in collapsed.items():
            st = chrom_stats[(lvl, eid)]
            bp = b.bp
            st.tot_bp += bp
            st.samples_any.add(s)
            if max(b.max_arr, 0) > st.max_arr:
                st.max_arr = b.max_arr
            if b.n50_wsum > 0:
                st.n50_list.append(b.n50_wsum / bp)
            st.bp_ge += b.bp_ge
            if is_placed:
                st.plc_bp += bp
                st.samples_plc.add(s)
                st.prox += b.prox
                st.peri += b.peri
                st.deep += b.deep
                st.dist += b.dist
                st.mid += b.mid
                st.by_chrom[chrom] += bp
            else:
                st.unp_bp += bp

    nuclear_chrom_list = sorted(
        observed_nuclear_chroms,
        key=lambda c: (0, int(c)) if c.isdigit() else (1, 0 if c == "X" else 1),
    )

    # 4. Sex-chromosome sample classification
    y_only: set[str] = set()
    x_only: set[str] = set()
    xy_both: set[str] = set()
    sex_other: set[str] = set()
    for s in all_samples:
        rec = meta.get(s)
        if not rec:
            sex_other.add(s)
            continue
        xc = rec.x_covered
        yc = rec.y_covered
        if math.isnan(xc) or math.isnan(yc):
            sex_other.add(s)
        elif yc >= args.y_present_thresh and xc < args.x_absent_thresh:
            y_only.add(s)
        elif xc >= args.x_present_thresh and yc < args.y_absent_thresh:
            x_only.add(s)
        elif xc >= args.x_present_thresh and yc >= args.y_present_thresh:
            xy_both.add(s)
        else:
            sex_other.add(s)

    y_has = y_only | xy_both
    y_no = x_only
    x_has = x_only | xy_both
    x_no = y_only

    # 5. Output 1: sex_enrichment.tsv
    sex_rows_tmp: list[dict] = []
    for lvl, bp_dict in (("family", fam_bp), ("subfamily", sub_bp)):
        lvl_items: list[dict] = []
        y_pvals: list[float] = []
        x_pvals: list[float] = []
        for eid, smap in bp_dict.items():
            info = entity_info.get((lvl, eid))
            tot_carriers = sum(1 for v in smap.values() if v > 0)
            tot_bp = sum(smap.values())
            ny_pos = sum(1 for s in y_has if smap.get(s, 0) > 0)
            ny_neg = sum(1 for s in y_no if smap.get(s, 0) > 0)
            nx_pos = sum(1 for s in x_has if smap.get(s, 0) > 0)
            nx_neg = sum(1 for s in x_no if smap.get(s, 0) > 0)

            my_pos = sum(smap.get(s, 0) for s in y_has) / max(1, len(y_has)) / 1e6
            my_neg = sum(smap.get(s, 0) for s in y_no) / max(1, len(y_no)) / 1e6
            mx_pos = sum(smap.get(s, 0) for s in x_has) / max(1, len(x_has)) / 1e6
            mx_neg = sum(smap.get(s, 0) for s in x_no) / max(1, len(x_no)) / 1e6

            if y_has and y_no:
                y_p2, y_pg = fisher_exact(
                    ny_pos, len(y_has) - ny_pos, ny_neg, len(y_no) - ny_neg
                )
                y_p = y_pg if (ny_pos / len(y_has)) >= (ny_neg / len(y_no)) else y_p2
            else:
                y_p = 1.0
            if x_has and x_no:
                x_p2, x_pg = fisher_exact(
                    nx_pos, len(x_has) - nx_pos, nx_neg, len(x_no) - nx_neg
                )
                x_p = x_pg if (nx_pos / len(x_has)) >= (nx_neg / len(x_no)) else x_p2
            else:
                x_p = 1.0

            cst = chrom_stats.get((lvl, eid))
            plc_bp = cst.plc_bp if cst else 0
            x_plc_f = (
                (cst.by_chrom.get("X", 0) / plc_bp)
                if (cst and plc_bp > 0)
                else float("nan")
            )
            y_plc_f = (
                (cst.by_chrom.get("Y", 0) / plc_bp)
                if (cst and plc_bp > 0)
                else float("nan")
            )
            auto_plc_f = (
                sum(bp for c, bp in cst.by_chrom.items() if c not in ("X", "Y", "MT"))
                / plc_bp
                if (cst and plc_bp > 0)
                else float("nan")
            )

            lvl_items.append(
                {
                    "level": lvl,
                    "id": eid,
                    "family_id": info.family_id if info else eid,
                    "catalog_id": info.catalog_id if info else eid,
                    "ref_name": info.ref_name if info else "unannotated",
                    "rep_length": info.rep_length if info else 0,
                    "n_carriers": tot_carriers,
                    "total_mb": tot_bp / 1e6,
                    "ny_pos": ny_pos,
                    "ny_tot": len(y_has),
                    "ny_neg": ny_neg,
                    "ny_no_tot": len(y_no),
                    "y_diff": (ny_pos / len(y_has) - ny_neg / len(y_no))
                    if (y_has and y_no)
                    else float("nan"),
                    "my_pos": my_pos,
                    "my_neg": my_neg,
                    "y_p": y_p,
                    "nx_pos": nx_pos,
                    "nx_tot": len(x_has),
                    "nx_neg": nx_neg,
                    "nx_no_tot": len(x_no),
                    "x_diff": (nx_pos / len(x_has) - nx_neg / len(x_no))
                    if (x_has and x_no)
                    else float("nan"),
                    "mx_pos": mx_pos,
                    "mx_neg": mx_neg,
                    "x_p": x_p,
                    "plc_bp": plc_bp,
                    "x_plc_f": x_plc_f,
                    "y_plc_f": y_plc_f,
                    "auto_plc_f": auto_plc_f,
                }
            )
            y_pvals.append(y_p)
            x_pvals.append(x_p)

        y_qvals = bh_fdr(y_pvals)
        x_qvals = bh_fdr(x_pvals)
        for item, yq, xq in zip(lvl_items, y_qvals, x_qvals):
            item["y_fdr"] = yq
            item["x_fdr"] = xq
            plc_bp = item["plc_bp"]
            yf = item["y_plc_f"]
            xf = item["x_plc_f"]
            is_y_plc = not math.isnan(yf) and plc_bp >= args.min_placed_bp
            is_x_plc = not math.isnan(xf) and plc_bp >= args.min_placed_bp

            if (is_y_plc and yf >= 0.80) or (
                item["ny_neg"] == 0 and item["ny_pos"] >= 3 and yq <= 0.10
            ):
                sclass = "Y_SPECIFIC"
            elif (is_x_plc and xf >= 0.80) or (
                item["nx_no_tot"] >= 3
                and item["nx_neg"] == 0
                and item["nx_pos"] >= 10
                and xq <= 0.15
            ):
                sclass = "X_SPECIFIC"
            elif (
                not math.isnan(item["y_diff"]) and item["y_diff"] > 0 and yq <= 0.10
            ) or (is_y_plc and yf >= 0.30):
                sclass = "Y_ENRICHED"
            elif (
                (
                    item["nx_no_tot"] >= 3
                    and item["nx_neg"] == 0
                    and item["nx_pos"] >= 10
                    and item["x_p"] <= 0.05
                )
                or (
                    not math.isnan(item["x_diff"]) and item["x_diff"] > 0 and xq <= 0.10
                )
                or (is_x_plc and xf >= 0.30)
            ):
                sclass = "X_ENRICHED"
            else:
                sclass = "AUTOSOMAL_OR_SHARED"
            item["sex_class"] = sclass
            sex_rows_tmp.append(item)

    sex_rows_tmp.sort(
        key=lambda d: (
            0 if d["sex_class"] != "AUTOSOMAL_OR_SHARED" else 1,
            d["level"],
            min(d["y_p"], d["x_p"]),
            -d["total_mb"],
        )
    )
    sex_tsv_path = args.out_dir / f"{args.prefix}.sex_enrichment.tsv"
    with sex_tsv_path.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "level",
                "id",
                "family_id",
                "catalog_id",
                "ref_name",
                "rep_length",
                "n_carriers",
                "total_mb",
                "y_has_pos",
                "y_has_total",
                "y_no_pos",
                "y_no_total",
                "y_prevalence_diff",
                "y_has_mean_mb",
                "y_no_mean_mb",
                "y_fisher_p",
                "y_fdr_q",
                "x_has_pos",
                "x_has_total",
                "x_no_pos",
                "x_no_total",
                "x_prevalence_diff",
                "x_has_mean_mb",
                "x_no_mean_mb",
                "x_fisher_p",
                "x_fdr_q",
                "placed_bp",
                "placed_X_frac",
                "placed_Y_frac",
                "placed_auto_frac",
                "sex_class",
            ]
        )
        for d in sex_rows_tmp:
            w.writerow(
                [
                    d["level"],
                    d["id"],
                    d["family_id"],
                    d["catalog_id"],
                    d["ref_name"],
                    str(d["rep_length"]),
                    str(d["n_carriers"]),
                    f"{d['total_mb']:.3f}",
                    str(d["ny_pos"]),
                    str(d["ny_tot"]),
                    str(d["ny_neg"]),
                    str(d["ny_no_tot"]),
                    fmt_num(d["y_diff"], 4),
                    f"{d['my_pos']:.3f}",
                    f"{d['my_neg']:.3f}",
                    fmt_sci(d["y_p"]),
                    fmt_sci(d["y_fdr"]),
                    str(d["nx_pos"]),
                    str(d["nx_tot"]),
                    str(d["nx_neg"]),
                    str(d["nx_no_tot"]),
                    fmt_num(d["x_diff"], 4),
                    f"{d['mx_pos']:.3f}",
                    f"{d['mx_neg']:.3f}",
                    fmt_sci(d["x_p"]),
                    fmt_sci(d["x_fdr"]),
                    str(d["plc_bp"]),
                    fmt_num(d["x_plc_f"], 4),
                    fmt_num(d["y_plc_f"], 4),
                    fmt_num(d["auto_plc_f"], 4),
                    d["sex_class"],
                ]
            )

    # 6. Output 2: chrom_specificity.tsv
    chrom_spec_rows: list[dict] = []
    for (lvl, eid), st in chrom_stats.items():
        info = entity_info.get((lvl, eid))
        tot_bp = st.tot_bp
        plc_bp = st.plc_bp
        unp_bp = st.unp_bp
        if tot_bp <= 0:
            continue
        med_n50 = int(round(statistics.median(st.n50_list))) if st.n50_list else 0
        max_arr = st.max_arr
        w_ge = st.bp_ge / tot_bp
        f_prox = st.prox / plc_bp if plc_bp > 0 else 0.0
        f_peri = st.peri / plc_bp if plc_bp > 0 else 0.0
        f_deep = st.deep / plc_bp if plc_bp > 0 else 0.0
        f_dist = st.dist / plc_bp if plc_bp > 0 else 0.0
        f_mid = st.mid / plc_bp if plc_bp > 0 else 0.0

        by_chr = st.by_chrom
        n_chr_thresh = sum(
            1 for c, v in by_chr.items() if c != "MT" and v >= args.min_placed_bp
        )
        n_chr = (
            n_chr_thresh
            if n_chr_thresh > 0
            else sum(1 for c, v in by_chr.items() if c != "MT" and v > 0)
        )
        vec = [float(by_chr.get(c, 0)) for c in nuclear_chrom_list]
        tau = (
            compute_yanai_tau(vec)
            if (len(nuclear_chrom_list) >= 2 and sum(vec) > 0)
            else 0.0
        )
        top_list = sorted([(bp, c) for c, bp in by_chr.items()], reverse=True)
        top_c = top_list[0][1] if top_list else "NA"
        top_cf = (top_list[0][0] / plc_bp) if (top_list and plc_bp > 0) else 0.0
        top5_str = (
            ";".join(f"{c}:{bp / 1e6:.2f}Mb" for bp, c in top_list[:5])
            if top_list
            else "NA"
        )
        sex_plc_frac = (
            (by_chr.get("X", 0) + by_chr.get("Y", 0)) / plc_bp if plc_bp > 0 else 0.0
        )

        if plc_bp < args.min_placed_bp:
            aclass = (
                "UNPLACED_TANDEM"
                if (max_arr >= args.min_tandem_n50 or w_ge >= 0.25)
                else "UNPLACED_SHORT"
            )
        elif w_ge < 0.15 and med_n50 < args.min_tandem_n50:
            merged_ok = False
            if lvl == "family" and eid in fam_merged_stats:
                m_n50, _, m_ge50 = fam_merged_stats[eid]
                merged_ok = m_ge50 >= 0.25 or m_n50 >= args.min_tandem_n50
            v_conf, v_tot = ver_tandem_counts.get((lvl, eid), (0, 0))
            ver_ok = v_tot >= 5 and (v_conf / v_tot) >= 0.80
            if merged_ok or ver_ok:
                if sex_plc_frac >= 0.80:
                    aclass = "TANDEM_SEX_INTERNAL"
                elif f_prox + f_dist >= 0.50:
                    aclass = "TANDEM_CENTROMERIC_TIP"
                elif (f_peri + f_deep >= 0.40) or (f_prox + f_peri + f_deep >= 0.70):
                    aclass = "TANDEM_PERICENTROMERIC"
                else:
                    aclass = "TANDEM_HOR_VERIFIED"
            else:
                aclass = "DISPERSED_OR_TE_LIKE"
        elif sex_plc_frac >= 0.80:
            aclass = "TANDEM_SEX_INTERNAL"
        elif f_prox + f_dist >= 0.50:
            aclass = "TANDEM_CENTROMERIC_TIP"
        elif (f_peri + f_deep >= 0.40) or (f_prox + f_peri + f_deep >= 0.70):
            aclass = "TANDEM_PERICENTROMERIC"
        else:
            aclass = "TANDEM_AUTOSOMAL_INTERNAL"

        chrom_spec_rows.append(
            {
                "level": lvl,
                "id": eid,
                "family_id": info.family_id if info else eid,
                "catalog_id": info.catalog_id if info else eid,
                "ref_name": info.ref_name if info else "unannotated",
                "n_samples_bed": len(st.samples_any),
                "total_bp": tot_bp,
                "placed_bp": plc_bp,
                "unplaced_bp": unp_bp,
                "placed_frac": plc_bp / tot_bp,
                "median_n50_array_bp": med_n50,
                "max_array_bp": max_arr,
                "weighted_frac_ge_min_array": w_ge,
                "frac_prox_0_5Mb": f_prox,
                "frac_pericent_5_15Mb": f_peri,
                "frac_deep_15_25Mb": f_deep,
                "frac_distal_5Mb": f_dist,
                "frac_mid_arm": f_mid,
                "n_placed_chroms": n_chr,
                "tau_specificity": tau,
                "top_chrom": top_c,
                "top_chrom_frac": top_cf,
                "top5_chroms": top5_str,
                "array_class": aclass,
            }
        )

    chrom_spec_rows.sort(key=lambda d: (d["level"], -d["total_bp"]))
    cs_tsv_path = args.out_dir / f"{args.prefix}.chrom_specificity.tsv"
    with cs_tsv_path.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "level",
                "id",
                "family_id",
                "catalog_id",
                "ref_name",
                "n_samples_bed",
                "total_bp",
                "placed_bp",
                "unplaced_bp",
                "placed_frac",
                "median_n50_array_bp",
                "max_array_bp",
                "weighted_frac_ge_min_array",
                "frac_prox_0_5Mb",
                "frac_pericent_5_15Mb",
                "frac_deep_15_25Mb",
                "frac_distal_5Mb",
                "frac_mid_arm",
                "n_placed_chroms",
                "tau_specificity",
                "top_chrom",
                "top_chrom_frac",
                "top5_chroms",
                "array_class",
            ]
        )
        for d in chrom_spec_rows:
            w.writerow(
                [
                    d["level"],
                    d["id"],
                    d["family_id"],
                    d["catalog_id"],
                    d["ref_name"],
                    str(d["n_samples_bed"]),
                    str(d["total_bp"]),
                    str(d["placed_bp"]),
                    str(d["unplaced_bp"]),
                    f"{d['placed_frac']:.4f}",
                    str(d["median_n50_array_bp"]),
                    str(d["max_array_bp"]),
                    f"{d['weighted_frac_ge_min_array']:.4f}",
                    f"{d['frac_prox_0_5Mb']:.4f}",
                    f"{d['frac_pericent_5_15Mb']:.4f}",
                    f"{d['frac_deep_15_25Mb']:.4f}",
                    f"{d['frac_distal_5Mb']:.4f}",
                    f"{d['frac_mid_arm']:.4f}",
                    str(d["n_placed_chroms"]),
                    f"{d['tau_specificity']:.4f}",
                    d["top_chrom"],
                    f"{d['top_chrom_frac']:.4f}",
                    d["top5_chroms"],
                    d["array_class"],
                ]
            )

    # 7. Lineage binning & Output 3: lineage_enrichment.tsv
    b1, b2, b3 = [float(x.strip()) for x in args.snp_bins.split(",")]
    bos_all: list[str] = []
    taur_all: list[str] = []
    adm_all: list[str] = []
    ind_all: list[str] = []
    outgroups: collections.defaultdict[str, list[str]] = collections.defaultdict(list)
    for s in all_samples:
        rec = meta.get(s)
        if not rec:
            continue
        sp = rec.species
        snps = rec.snps
        if sp not in _BOS_TAURUS_GROUP:
            if sp != "unknown":
                outgroups[sp].append(s)
        elif not math.isnan(snps):
            bos_all.append(s)
            if snps < b1:
                taur_all.append(s)
            elif snps < b2:
                adm_all.append(s)
            elif snps < b3:
                ind_all.append(s)

    bos_hi = [
        s
        for s in bos_all
        if not math.isnan(meta[s].genome_size_gb)
        and meta[s].genome_size_gb >= args.high_completeness_gb
    ]
    bos_hi_set = set(bos_hi)
    taur_hi = [s for s in taur_all if s in bos_hi_set]
    ind_hi = [s for s in ind_all if s in bos_hi_set]

    def rel_log_vec(smap: dict[str, int], slist: Sequence[str]) -> list[float]:
        return [
            math.log10(
                1.0 + 1e6 * smap.get(s, 0) / max(1, sample_sat_bp.get(s, 0))
            )
            for s in slist
        ]

    lin_rows: list[dict] = []
    for lvl, bp_dict in (("family", fam_bp), ("subfamily", sub_bp)):
        lvl_items = []
        hi_pvals = []
        for eid, smap in bp_dict.items():
            info = entity_info.get((lvl, eid))
            rel_all = rel_log_vec(smap, bos_all)
            snps_all_v = [meta[s].snps for s in bos_all]
            gs_all_v = [meta[s].genome_size_gb for s in bos_all]
            rho_all, rho_all_p, _ = spearman_corr(rel_all, snps_all_v)
            r_gs_all, _, _ = pearson_corr(rel_all, gs_all_v)

            rel_hi = rel_log_vec(smap, bos_hi)
            snps_hi_v = [meta[s].snps for s in bos_hi]
            rho_hi, rho_hi_p, _ = spearman_corr(rel_hi, snps_hi_v)

            # Optional SNP PCs correlations (on hi_bos if >=6 else bos_all)
            pc_src = bos_hi if len(bos_hi) >= 6 else bos_all
            rel_pc = rel_log_vec(smap, pc_src)
            snp_pc_rs: list[float] = []
            for pci in range(3):
                if pci < n_snp_pcs:
                    pv = [
                        meta[s].snp_pcs[pci]
                        if pci < len(meta[s].snp_pcs)
                        else float("nan")
                        for s in pc_src
                    ]
                    rr, _, _ = pearson_corr(rel_pc, pv)
                    snp_pc_rs.append(rr)
                else:
                    snp_pc_rs.append(float("nan"))

            n_t_hi = sum(1 for s in taur_hi if smap.get(s, 0) > 0)
            n_i_hi = sum(1 for s in ind_hi if smap.get(s, 0) > 0)
            m_t_hi = sum(smap.get(s, 0) for s in taur_hi) / max(1, len(taur_hi)) / 1e6
            m_i_hi = sum(smap.get(s, 0) for s in ind_hi) / max(1, len(ind_hi)) / 1e6
            if taur_hi and ind_hi:
                p_it, _ = fisher_exact(
                    n_i_hi, len(ind_hi) - n_i_hi, n_t_hi, len(taur_hi) - n_t_hi
                )
            else:
                p_it = 1.0

            n_t_all = sum(1 for s in taur_all if smap.get(s, 0) > 0)
            n_i_all = sum(1 for s in ind_all if smap.get(s, 0) > 0)
            m_t_all = sum(smap.get(s, 0) for s in taur_all) / max(1, len(taur_all)) / 1e6
            m_i_all = sum(smap.get(s, 0) for s in ind_all) / max(1, len(ind_all)) / 1e6

            out_hits = []
            for sp, ss in sorted(outgroups.items()):
                cnt = sum(1 for s in ss if smap.get(s, 0) > 0)
                mb = sum(smap.get(s, 0) for s in ss) / max(1, len(ss)) / 1e6
                if cnt > 0:
                    out_hits.append(f"{sp.replace(' ', '_')}:{cnt}/{len(ss)}({mb:.1f}Mb)")
            out_str = ";".join(out_hits) if out_hits else "NA"
            bos_carriers = sum(1 for s in bos_all if smap.get(s, 0) > 0)
            bos_mb = sum(smap.get(s, 0) for s in bos_all) / max(1, len(bos_all)) / 1e6

            lvl_items.append(
                {
                    "level": lvl,
                    "id": eid,
                    "family_id": info.family_id if info else eid,
                    "catalog_id": info.catalog_id if info else eid,
                    "ref_name": info.ref_name if info else "unannotated",
                    "n_carriers": sum(1 for v in smap.values() if v > 0),
                    "total_mb": sum(smap.values()) / 1e6,
                    "rho_all": rho_all,
                    "rho_all_p": rho_all_p,
                    "r_gs_all": r_gs_all,
                    "rho_hi": rho_hi,
                    "rho_hi_p": rho_hi_p,
                    "snp_pc_rs": snp_pc_rs,
                    "n_t_hi": n_t_hi,
                    "tot_t_hi": len(taur_hi),
                    "m_t_hi": m_t_hi,
                    "n_i_hi": n_i_hi,
                    "tot_i_hi": len(ind_hi),
                    "m_i_hi": m_i_hi,
                    "p_it_hi": p_it,
                    "n_t_all": n_t_all,
                    "tot_t_all": len(taur_all),
                    "m_t_all": m_t_all,
                    "n_i_all": n_i_all,
                    "tot_i_all": len(ind_all),
                    "m_i_all": m_i_all,
                    "out_str": out_str,
                    "has_out": bool(out_hits),
                    "bos_carriers": bos_carriers,
                    "bos_mb": bos_mb,
                }
            )
            hi_pvals.append(p_it)

        hi_qvals = bh_fdr(hi_pvals)
        for d, qv in zip(lvl_items, hi_qvals):
            d["q_it_hi"] = qv
            ind_prev = d["n_i_hi"] / max(1, d["tot_i_hi"])
            taur_prev = d["n_t_hi"] / max(1, d["tot_t_hi"])
            r_hi = d["rho_hi"]
            if (d["bos_carriers"] == 0 or d["bos_mb"] < 0.01) and d["has_out"]:
                lclass = "OUTGROUP_SPECIFIC"
            elif (qv <= 0.05 and ind_prev > taur_prev) or (
                not math.isnan(r_hi)
                and r_hi >= 0.35
                and (not math.isnan(d["rho_hi_p"]) and d["rho_hi_p"] <= 0.01)
                and (
                    ind_prev - taur_prev >= 0.15
                    or d["m_i_hi"] >= 1.5 * max(0.05, d["m_t_hi"])
                )
            ):
                lclass = "INDICINE_ENRICHED"
            elif (
                (qv <= 0.05 and taur_prev > ind_prev)
                or (
                    not math.isnan(r_hi)
                    and r_hi <= -0.35
                    and (not math.isnan(d["rho_hi_p"]) and d["rho_hi_p"] <= 0.01)
                    and (
                        taur_prev - ind_prev >= 0.15
                        or d["m_t_hi"] >= 1.5 * max(0.05, d["m_i_hi"])
                    )
                )
                or (
                    d["m_t_hi"] > 2.0 * max(0.05, d["m_i_hi"])
                    and taur_prev >= 0.8
                    and qv <= 0.10
                )
            ):
                lclass = "TAURINE_ENRICHED"
            else:
                lclass = "SHARED_OR_POLYMORPHIC"
            d["lineage_class"] = lclass
            lin_rows.append(d)

    fam_prev_map = {
        d["id"]: (
            d["n_t_hi"] / max(1, d["tot_t_hi"]),
            d["n_i_hi"] / max(1, d["tot_i_hi"]),
        )
        for d in lin_rows
        if d["level"] == "family"
    }
    for d in lin_rows:
        if d["lineage_class"] == "SHARED_OR_POLYMORPHIC":
            d["interpretation_note"] = "SHARED"
        elif (
            d["level"] == "subfamily"
            and min(fam_prev_map.get(d["family_id"], (0.0, 0.0))) >= 0.50
        ):
            d["interpretation_note"] = "SUBFAMILY_TEMPLATE_SWITCH_WITHIN_SHARED_FAMILY"
        else:
            d["interpretation_note"] = "TRUE_FAMILY_TURNOVER"

    lin_rows.sort(
        key=lambda d: (
            0 if d["lineage_class"] != "SHARED_OR_POLYMORPHIC" else 1,
            0 if d["level"] == "family" else 1,
            d["q_it_hi"],
            -(abs(d["rho_hi"]) if not math.isnan(d["rho_hi"]) else 0.0),
        )
    )
    lin_tsv_path = args.out_dir / f"{args.prefix}.lineage_enrichment.tsv"
    with lin_tsv_path.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "level",
                "id",
                "family_id",
                "catalog_id",
                "ref_name",
                "n_carriers",
                "total_mb",
                "spearman_rho_SNPs_all",
                "spearman_p_all",
                "pearson_r_Gsize_all",
                "spearman_rho_SNPs_hi",
                "spearman_p_hi",
                "pearson_r_SNP_PC1",
                "pearson_r_SNP_PC2",
                "pearson_r_SNP_PC3",
                "hi_taur_pos",
                "hi_taur_total",
                "hi_taur_mean_mb",
                "hi_ind_pos",
                "hi_ind_total",
                "hi_ind_mean_mb",
                "hi_fisher_p",
                "hi_fdr_q",
                "all_taur_pos",
                "all_taur_mean_mb",
                "all_ind_pos",
                "all_ind_mean_mb",
                "outgroup_species_summary",
                "lineage_class",
                "interpretation_note",
            ]
        )
        for d in lin_rows:
            w.writerow(
                [
                    d["level"],
                    d["id"],
                    d["family_id"],
                    d["catalog_id"],
                    d["ref_name"],
                    str(d["n_carriers"]),
                    f"{d['total_mb']:.3f}",
                    fmt_num(d["rho_all"], 4),
                    fmt_sci(d["rho_all_p"]),
                    fmt_num(d["r_gs_all"], 4),
                    fmt_num(d["rho_hi"], 4),
                    fmt_sci(d["rho_hi_p"]),
                    fmt_num(d["snp_pc_rs"][0], 4),
                    fmt_num(d["snp_pc_rs"][1], 4),
                    fmt_num(d["snp_pc_rs"][2], 4),
                    str(d["n_t_hi"]),
                    str(d["tot_t_hi"]),
                    f"{d['m_t_hi']:.3f}",
                    str(d["n_i_hi"]),
                    str(d["tot_i_hi"]),
                    f"{d['m_i_hi']:.3f}",
                    fmt_sci(d["p_it_hi"]),
                    fmt_sci(d["q_it_hi"]),
                    str(d["n_t_all"]),
                    f"{d['m_t_all']:.3f}",
                    str(d["n_i_all"]),
                    f"{d['m_i_all']:.3f}",
                    d["out_str"],
                    d["lineage_class"],
                    d["interpretation_note"],
                ]
            )

    # 8. Label-free satellite PCA: Output 4 (scores) & Output 5 (loadings)
    pca_scores_rows: list[list[str]] = []
    pca_loadings_rows: list[list[str]] = []
    pca_summary_info: dict[str, list[dict]] = {}

    # Feature selection on Bos taurus/indicus (fallback to all samples if bos_all is tiny)
    pca_all_samples = bos_all if len(bos_all) >= 6 else all_samples
    pca_hi_samples = (
        bos_hi
        if len(bos_hi) >= 6
        else [
            s
            for s in all_samples
            if s in meta
            and not math.isnan(meta[s].genome_size_gb)
            and meta[s].genome_size_gb >= args.high_completeness_gb
        ]
    )
    bovinae_meaningful_samples = [
        s for s in all_samples if sample_sat_bp.get(s, 0) >= 10_000_000
    ]

    for subset_name, slist, feat_src in (
        ("all", pca_all_samples, sub_bp),
        ("high_completeness", pca_hi_samples, sub_bp),
        ("high_completeness_families", pca_hi_samples, fam_bp),
        ("bovinae_meaningful", bovinae_meaningful_samples, fam_bp),
    ):
        if len(slist) < 6:
            continue
        feat_cnt: collections.Counter[str] = collections.Counter()
        for s in slist:
            for ft, smap in feat_src.items():
                if smap.get(s, 0) > 0:
                    feat_cnt[ft] += 1
        feats = [
            ft
            for ft, _ in sorted(
                [
                    (ft, sum(feat_src[ft].get(s, 0) for s in slist))
                    for ft, c in feat_cnt.items()
                    if c >= min(args.min_samples_pca, 3 if subset_name == "bovinae_meaningful" else args.min_samples_pca)
                ],
                key=lambda x: -x[1],
            )[: args.max_pca_features]
        ]
        if len(feats) < 3:
            continue

        n_samps, p_feats = len(slist), len(feats)
        x_mat = [
            [
                math.log10(
                    1.0 + 1e6 * feat_src[ft].get(s, 0) / max(1, sample_sat_bp.get(s, 0))
                )
                for ft in feats
            ]
            for s in slist
        ]
        means = [sum(x_mat[i][j] for i in range(n_samps)) / n_samps for j in range(p_feats)]
        stds = [
            math.sqrt(
                sum((x_mat[i][j] - means[j]) ** 2 for i in range(n_samps)) / n_samps
            )
            for j in range(p_feats)
        ]
        keep_idx = [j for j in range(p_feats) if stds[j] > 1e-9]
        if len(keep_idx) < 3:
            continue
        feats = [feats[j] for j in keep_idx]
        p_feats = len(feats)
        z_mat = [[(x_mat[i][j] - means[j]) / stds[j] for j in keep_idx] for i in range(n_samps)]

        z_cols = [[z_mat[k][j] for k in range(n_samps)] for j in range(p_feats)]
        cov = [[0.0] * p_feats for _ in range(p_feats)]
        for i in range(p_feats):
            cov[i][i] = math.sumprod(z_cols[i], z_cols[i]) / n_samps
            for j in range(i + 1, p_feats):
                val = math.sumprod(z_cols[i], z_cols[j]) / n_samps
                cov[i][j] = cov[j][i] = val

        tot_var = sum(cov[i][i] for i in range(p_feats))
        if tot_var <= 1e-12:
            continue
        evals, evecs = jacobi_eigen(cov)
        n_emit = min(args.n_pcs, p_feats)

        scores_by_pc: list[list[float]] = []
        snps_v = [meta[s].snps if s in meta else float("nan") for s in slist]
        gs_v = [meta[s].genome_size_gb if s in meta else float("nan") for s in slist]
        yc_v = [meta[s].y_covered if s in meta else float("nan") for s in slist]
        xc_v = [meta[s].x_covered if s in meta else float("nan") for s in slist]

        subset_pcs_meta: list[dict] = []
        for k in range(n_emit):
            vec = evecs[k]
            sc = [math.sumprod(row, vec) for row in z_mat]
            scores_by_pc.append(sc)
            var_pct = 100.0 * evals[k] / tot_var

            r_snp, _, _ = pearson_corr(sc, snps_v)
            r_gs, _, _ = pearson_corr(sc, gs_v)
            r_yc, _, _ = pearson_corr(sc, yc_v)
            r_xc, _, _ = pearson_corr(sc, xc_v)
            r_spcs = []
            for pci in range(3):
                if pci < n_snp_pcs:
                    pv = [
                        meta[s].snp_pcs[pci]
                        if (s in meta and pci < len(meta[s].snp_pcs))
                        else float("nan")
                        for s in slist
                    ]
                    r_sp, _, _ = pearson_corr(sc, pv)
                    r_spcs.append(r_sp)
                else:
                    r_spcs.append(float("nan"))

            pos_l = sorted(zip(vec, feats), reverse=True)[:5]
            neg_l = sorted(zip(vec, feats))[:5]
            pos_str = ";".join(f"{f}({w:+.2f})" for w, f in pos_l)
            neg_str = ";".join(f"{f}({w:+.2f})" for w, f in neg_l)

            pca_loadings_rows.append(
                [
                    subset_name,
                    f"PC{k + 1}",
                    str(n_samps),
                    str(p_feats),
                    f"{var_pct:.2f}",
                    fmt_num(r_snp, 4),
                    fmt_num(r_gs, 4),
                    fmt_num(r_yc, 4),
                    fmt_num(r_xc, 4),
                    fmt_num(r_spcs[0], 4),
                    fmt_num(r_spcs[1], 4),
                    fmt_num(r_spcs[2], 4),
                    pos_str,
                    neg_str,
                ]
            )
            subset_pcs_meta.append(
                {
                    "pc": f"PC{k + 1}",
                    "n": n_samps,
                    "p": p_feats,
                    "var": var_pct,
                    "r_snp": r_snp,
                    "r_gs": r_gs,
                    "r_yc": r_yc,
                    "r_xc": r_xc,
                    "r_spcs": r_spcs,
                    "pos": pos_str,
                    "neg": neg_str,
                }
            )
        pca_summary_info[subset_name] = subset_pcs_meta

        for i, s in enumerate(slist):
            rec = meta.get(s)
            spcs = rec.snp_pcs if rec else []
            snps_val = rec.snps if rec else float("nan")
            row_vals = [
                subset_name,
                s,
                rec.species if rec else "unknown",
                fmt_num(rec.genome_size_gb if rec else float("nan"), 4),
                str(safe_int(snps_val)) if not math.isnan(snps_val) else "NA",
                fmt_num(rec.x_covered if rec else float("nan"), 4),
                fmt_num(rec.y_covered if rec else float("nan"), 4),
            ]
            for pci in range(3):
                row_vals.append(fmt_num(spcs[pci], 5) if pci < len(spcs) else "NA")
            for k in range(5):
                row_vals.append(f"{scores_by_pc[k][i]:.6f}" if k < n_emit else "NA")
            pca_scores_rows.append(row_vals)

    scores_path = args.out_dir / f"{args.prefix}.satellite_pca_scores.tsv"
    with scores_path.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "subset",
                "sample",
                "Species",
                "genome_size_gb",
                "SNPs",
                "X_covered",
                "Y_covered",
                "SNP_PC1",
                "SNP_PC2",
                "SNP_PC3",
                "PC1",
                "PC2",
                "PC3",
                "PC4",
                "PC5",
            ]
        )
        w.writerows(pca_scores_rows)

    loadings_path = args.out_dir / f"{args.prefix}.satellite_pca_loadings.tsv"
    with loadings_path.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "subset",
                "pc",
                "n_samples",
                "n_features",
                "var_pct",
                "r_SNPs",
                "r_Gsize",
                "r_Ycov",
                "r_Xcov",
                "r_SNP_PC1",
                "r_SNP_PC2",
                "r_SNP_PC3",
                "top_pos_loadings",
                "top_neg_loadings",
            ]
        )
        w.writerows(pca_loadings_rows)

    # 9. Parse optional biological verification, XY scan, and BTSAT1 tables for executive report
    xy_rows = (
        read_delimited(args.xy_tandems)
        if args.xy_tandems and args.xy_tandems.exists()
        else []
    )
    bt_allele_rows = (
        read_delimited(args.btsat1_alleles)
        if args.btsat1_alleles and args.btsat1_alleles.exists()
        else []
    )
    bt_kmc_rows = (
        read_delimited(args.btsat1_kmc)
        if args.btsat1_kmc and args.btsat1_kmc.exists()
        else []
    )

    # 9b. Output 7: Pan-Bovinae turnover across all clades (Bovini + Bubalus)
    def clade_of(s: str) -> str:
        rec = meta.get(s)
        if not rec:
            return "Unknown"
        sp = rec.species
        if sp in _BOS_TAURUS_GROUP:
            if math.isnan(rec.snps):
                return "Bos_unknown"
            if rec.snps < b1:
                return "Taurine"
            if rec.snps < b2:
                return "Admixed"
            return "Indicine"
        if "Bison" in sp:
            return "Bison"
        if sp in ("Bos grunniens", "Bos mutus"):
            return "Yak"
        if sp in ("Bos gaurus", "Bos frontalis", "Bos javanicus"):
            return "Bibos"
        if "Bubalus" in sp:
            return "Bubalus"
        return sp

    clade_order = ("Taurine", "Admixed", "Indicine", "Bison", "Bibos", "Yak", "Bubalus")
    clade_pools: dict[str, list[str]] = {c: [] for c in clade_order}
    for s in all_samples:
        c = clade_of(s)
        if c in clade_pools:
            clade_pools[c].append(s)

    turnover_rows: list[dict[str, str]] = []
    for fam in sorted(fam_bp, key=lambda f: -sum(fam_bp[f].values())):
        smap = fam_bp[fam]
        info = entity_info.get(("family", fam))
        n_car = sum(1 for v in smap.values() if v > 0)
        if n_car < 2:
            continue
        meds: dict[str, float] = {}
        prevs: dict[str, float] = {}
        for c in clade_order:
            pool = clade_pools[c]
            meds[c] = statistics.median(smap.get(s, 0) / 1e6 for s in pool) if pool else 0.0
            prevs[c] = sum(1 for s in pool if smap.get(s, 0) > 0) / max(1, len(pool))
        out_nonbub_max = max(meds["Bison"], meds["Bibos"], meds["Yak"])
        if meds["Bubalus"] >= 0.2 and meds["Taurine"] < 0.01 and meds["Indicine"] < 0.01 and out_nonbub_max < 0.01:
            pol = "BUBALUS_EXCLUSIVE"
        elif out_nonbub_max >= 0.12 and meds["Indicine"] >= 0.4 and meds["Taurine"] < 0.5 * out_nonbub_max:
            pol = "ANCESTRAL_BOVINI_TAURINE_CONTRACTED"
        elif meds["Taurine"] >= 2.0 * max(0.5, meds["Indicine"]) and meds["Bison"] < 2.0:
            pol = "TAURINE_EXPANDED_BISON_LOW"
        elif meds["Yak"] >= 2.0 and meds["Taurine"] < 0.5:
            pol = "YAK_OR_OUTGROUP_EXPANDED"
        elif min(meds["Taurine"], meds["Indicine"], meds["Bison"]) >= 5.0:
            pol = "CONSERVED_BOVINI_CORE"
        else:
            pol = "LINEAGE_MODULATED"
        row_d: dict[str, str] = {
            "level": "family",
            "id": fam,
            "ref_name": info.ref_name if info else "unannotated",
            "total_mb": f"{sum(smap.values()) / 1e6:.2f}",
            "n_carriers": str(n_car),
            "polarity": pol,
        }
        for c in clade_order:
            row_d[f"{c}_med_mb"] = f"{meds[c]:.3f}"
            row_d[f"{c}_prev"] = f"{sum(1 for s in clade_pools[c] if smap.get(s, 0) > 0)}/{len(clade_pools[c])}"
        turnover_rows.append(row_d)

    bov_tsv = args.out_dir / f"{args.prefix}.bovinae_turnover.tsv"
    if turnover_rows:
        with bov_tsv.open("w", encoding="utf-8", newline="") as fout:
            w = csv.DictWriter(fout, fieldnames=list(turnover_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(turnover_rows)
    else:
        bov_tsv.write_text("level\tid\tref_name\ttotal_mb\tn_carriers\tpolarity\n", encoding="utf-8")

    # 10. Output 6: interpretation_report.md (strictly anonymized — NO breed names)
    report_path = args.out_dir / f"{args.prefix}.interpretation_report.md"
    lines: list[str] = []
    lines.append(f"# Satellite & Centromere Interpretation Report: `{args.prefix}`\n")
    lines.append(
        f"- **Privacy mode:** `{'ENABLED' if args.privacy_mode else 'DISABLED'}` (breed names excluded)\n"
    )

    lines.append("## 1. Cohort & Completeness Overview\n")
    lines.append(f"- **Total assemblies analyzed:** {len(all_samples)}")
    lines.append(
        f"- **Total satellite base pairs:** {sum(sample_sat_bp.values()) / 1e9:.2f} Gb"
    )
    lines.append(
        f"- **High-completeness assemblies (`>= {args.high_completeness_gb:.2f} Gb`):** "
        f"{sum(1 for s in all_samples if s in meta and not math.isnan(meta[s].genome_size_gb) and meta[s].genome_size_gb >= args.high_completeness_gb)}"
    )
    lines.append(
        f"- **Sex-chromosome groups:** Y-only `{len(y_only)}`, X+Y `{len(xy_both)}`, "
        f"X-only `{len(x_only)}`, intermediate/unknown `{len(sex_other)}`"
    )
    lines.append(
        f"- **Lineage SNP groups (*Bos taurus/indicus*):** Taurine (`<{b1 / 1e6:.1f}M` SNPs) `{len(taur_all)}` "
        f"(hi-comp `{len(taur_hi)}`), Admixed `{len(adm_all)}`, "
        f"Indicine (`{b2 / 1e6:.1f}–{b3 / 1e6:.1f}M` SNPs) `{len(ind_all)}` (hi-comp `{len(ind_hi)}`), "
        f"Outgroup species `{sum(len(v) for v in outgroups.values())}`\n"
    )

    lines.append("## 2. Verified Tandem Architecture & Array Contiguity QC\n")
    fam_cs = [d for d in chrom_spec_rows if d["level"] == "family"]
    if fam_cs:
        lines.append(
            "| Family | Ref | Total Mb | % Placed | Median N50 | Max Array | % >=MinArr | 0–5 Mb | 5–15 Mb | 15–25 Mb | Mid-arm | Class |"
        )
        lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
        for d in fam_cs[:20]:
            lines.append(
                f"| `{d['id']}` | `{d['ref_name']}` | {d['total_bp'] / 1e6:.2f} | "
                f"{100 * d['placed_frac']:.1f}% | {d['median_n50_array_bp'] / 1e3:.0f} kb | "
                f"{d['max_array_bp'] / 1e3:.0f} kb | {100 * d['weighted_frac_ge_min_array']:.1f}% | "
                f"{100 * d['frac_prox_0_5Mb']:.1f}% | {100 * d['frac_pericent_5_15Mb']:.1f}% | "
                f"{100 * d['frac_deep_15_25Mb']:.1f}% | {100 * d['frac_mid_arm']:.1f}% | `{d['array_class']}` |"
            )
        dispersed = [
            d for d in chrom_spec_rows if d["array_class"] == "DISPERSED_OR_TE_LIKE"
        ]
        if dispersed:
            lines.append(
                "\n- **Dispersed / TE-cross-hit warning (`DISPERSED_OR_TE_LIKE`):** "
                + ", ".join(f"`{d['id']}` (`{d['ref_name']}`)" for d in dispersed[:10])
            )
        lines.append("")
    else:
        lines.append("_No `--chrom-summary` BED summary was supplied._\n")

    if ver_rows:
        st_cnt = collections.Counter(r["status"] for r in ver_rows)
        lines.append(
            "- **Direct FASTA sequence verification (`verify-bed`):** "
            f"{len(ver_rows)} representative arrays checked across `{len({r['sample'] for r in ver_rows})}` samples — "
            + ", ".join(f"`{k}`={v}" for k, v in st_cnt.most_common())
            + "\n"
        )

    lines.append("## 3. Sex-Chromosome-Specific Motifs\n")
    sex_hits = [d for d in sex_rows_tmp if d["sex_class"] != "AUTOSOMAL_OR_SHARED"]
    if sex_hits:
        lines.append(
            "| Level | ID | Ref | Class | Y+ Prev | Y- Prev | X- (Y-only) | Placed X% | Placed Y% | FDR q |"
        )
        lines.append("|---|---|---|---|---:|---:|---:|---:|---:|---:|")
        for d in sex_hits[:20]:
            q_best = min(d["y_fdr"], d["x_fdr"])
            x_pct = f"{100 * d['x_plc_f']:.1f}%" if not math.isnan(d["x_plc_f"]) else "NA"
            y_pct = f"{100 * d['y_plc_f']:.1f}%" if not math.isnan(d["y_plc_f"]) else "NA"
            lines.append(
                f"| {d['level']} | `{d['id']}` | `{d['ref_name']}` | `{d['sex_class']}` | "
                f"{d['ny_pos']}/{d['ny_tot']} | {d['ny_neg']}/{d['ny_no_tot']} | "
                f"{d['nx_neg']}/{d['nx_no_tot']} | {x_pct} | {y_pct} | {fmt_sci(q_best)} |"
            )
        lines.append("")
    else:
        lines.append("_No statistically or physically sex-enriched catalog motifs detected._\n")

    if xy_rows:
        lines.append(
            f"### De Novo X/Y Tandem Scan Summary ({len(xy_rows)} arrays across {len({r['sample'] for r in xy_rows})} samples)\n"
        )
        by_xy: collections.defaultdict[tuple[str, str, str], list[tuple[str, int, int, int]]] = (
            collections.defaultdict(list)
        )
        for r in xy_rows:
            per = safe_int(r.get("modal_period_bp"))
            c = r.get("chrom", "?")
            status = r.get("status", "?")
            cid = r.get("best_catalog_id", "NA")
            key = (
                c,
                status,
                cid if status == "KNOWN_CATALOG" else f"~{round(per, -2)}bp",
            )
            by_xy[key].append(
                (r["sample"], safe_int(r.get("chrom_start")), safe_int(r.get("span_bp")), per)
            )
        lines.append(
            "| Chrom | Status | Motif / Period Bucket | Arrays | Samples | Span Range (kb) | Representative Loci |"
        )
        lines.append("|---|---|---|---:|---:|---|---|")
        for (c, st, lbl), lst in sorted(
            by_xy.items(), key=lambda kv: (-len(kv[1]), kv[0][0])
        )[:15]:
            n_s = len({x[0] for x in lst})
            mn_s = min(x[2] for x in lst) / 1e3
            mx_s = max(x[2] for x in lst) / 1e3
            ex = ", ".join(
                f"{x[0]}:{c}:{x[1] / 1e6:.1f}Mb"
                for x in sorted(lst, key=lambda t: -t[2])[:2]
            )
            lines.append(
                f"| chr{c} | `{st}` | `{lbl}` | {len(lst)} | {n_s} | {mn_s:.0f}–{mx_s:.0f} | {ex} |"
            )
        lines.append("")

    lines.append("## 4. Autosome-Subset-Specific Motifs\n")
    auto_spec = [
        d
        for d in chrom_spec_rows
        if d["array_class"]
        not in ("UNPLACED_SHORT", "DISPERSED_OR_TE_LIKE", "TANDEM_SEX_INTERNAL")
        and d["placed_bp"] >= args.min_placed_bp
        and d["tau_specificity"] >= 0.80
        and 1 <= d["n_placed_chroms"] <= 12
    ]
    if auto_spec:
        auto_spec.sort(key=lambda d: (-d["tau_specificity"], -d["placed_bp"]))
        lines.append(
            "| Level | ID | Ref | Chroms | Yanai tau | Top Chroms | Array Class |"
        )
        lines.append("|---|---|---|---:|---:|---|---|")
        for d in auto_spec[:15]:
            lines.append(
                f"| {d['level']} | `{d['id']}` | `{d['ref_name']}` | {d['n_placed_chroms']} | "
                f"{d['tau_specificity']:.3f} | `{d['top5_chroms']}` | `{d['array_class']}` |"
            )
        lines.append("")
    else:
        lines.append(
            "_No high-tau placed autosome-restricted arrays (tau >= 0.80, 1..12 chroms) found._\n"
        )

    lines.append("## 5. Label-Free Satellite PCA & Lineage Turnover\n")
    if pca_summary_info:
        for sname in ("all", "high_completeness", "high_completeness_families", "bovinae_meaningful"):
            plist = pca_summary_info.get(sname)
            if not plist:
                continue
            unit_lbl = "families" if sname in ("bovinae_meaningful", "high_completeness_families") else "subfamilies"
            lines.append(
                f"### PCA Subset: `{sname}` (`N={plist[0]['n']}`, `P={plist[0]['p']}` {unit_lbl})\n"
            )
            lines.append(
                "| PC | Var% | r(SNPs) | r(Gsize) | r(Ycov) | r(Xcov) | Top + Loadings | Top - Loadings |"
            )
            lines.append("|---|---:|---:|---:|---:|---:|---|---|")
            for p in plist[:3]:
                lines.append(
                    f"| `{p['pc']}` | {p['var']:.1f}% | {fmt_num(p['r_snp'], 3)} | {fmt_num(p['r_gs'], 3)} | "
                    f"{fmt_num(p['r_yc'], 3)} | {fmt_num(p['r_xc'], 3)} | `{p['pos']}` | `{p['neg']}` |"
                )
            lines.append("")
    else:
        lines.append("_Insufficient samples for PCA (< 6 samples)._\n")

    lin_hits = [d for d in lin_rows if d["lineage_class"] != "SHARED_OR_POLYMORPHIC"]
    if lin_hits:
        lines.append("### Lineage-Differentiated Satellites\n")
        lines.append(
            "| Level | ID | Ref | Class | Hi Taur | Hi Ind | rho(SNPs, hi) | FDR q | Outgroups | Note |"
        )
        lines.append("|---|---|---|---|---|---|---|---|---|---|")
        for d in lin_hits[:25]:
            lines.append(
                f"| {d['level']} | `{d['id']}` | `{d['ref_name']}` | `{d['lineage_class']}` | "
                f"{d['n_t_hi']}/{d['tot_t_hi']} ({d['m_t_hi']:.1f}Mb) | "
                f"{d['n_i_hi']}/{d['tot_i_hi']} ({d['m_i_hi']:.1f}Mb) | "
                f"{fmt_num(d['rho_hi'], 3)} | {fmt_sci(d['q_it_hi'])} | `{d['out_str']}` | `{d['interpretation_note']}` |"
            )
        lines.append("")

    if bt_allele_rows or bt_kmc_rows:
        lines.append(
            "## 6. BTSAT1 (1.715) 1400 bp (`6A+T`) vs 1401 bp (`7A+G`) Diagnostics\n"
        )
        kmc_map: dict[str, dict[str, str]] = {}
        for r in bt_kmc_rows:
            if r.get("state") == "7A_G":
                kmc_map[r["sample"]] = r
        all_genome_bt = [
            r
            for r in bt_allele_rows
            if r.get("chrom") in ("GENOME_TOTAL", "ALL") or r.get("is_placed") == "ALL"
        ]
        if all_genome_bt:
            lines.append(
                "| Sample | 6A_T (1400) | 7A_G (1401) | % 7A_G (Assembly) | % 7A_G (KMC max-kmer) | Purity | Mode 6A_T | Mode 7A_G |"
            )
            lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
            for r in all_genome_bt[:15]:
                s = r["sample"]
                kinfo = kmc_map.get(s, {})
                kmc_max = safe_float(kinfo.get("frac_7A_G_by_max"))
                kmc_str = f"{100 * kmc_max:.2f}%" if not math.isnan(kmc_max) else "NA"
                pur_val = safe_float(r.get("purity_frac") or r.get("purity"))
                lines.append(
                    f"| `{s}` | {r['n_6A_T']} | {r['n_7A_G']} | "
                    f"{100 * safe_float(r['frac_7A_G']):.2f}% | "
                    f"{kmc_str} | {100 * pur_val:.2f}% | "
                    f"{r['mode_spacing_6AT']} bp | {r['mode_spacing_7AG']} bp |"
                )
            # Highlight chromosomes consistently enriched for 7A_G
            chr_7ag: collections.defaultdict[str, list[float]] = (
                collections.defaultdict(list)
            )
            for r in bt_allele_rows:
                c = r.get("chrom", "")
                if c in ("GENOME_TOTAL", "ALL", "unplaced") or r.get("is_placed") == "ALL":
                    continue
                n_tot = safe_int(r.get("n_6A_T")) + safe_int(r.get("n_7A_G"))
                fr = safe_float(r.get("frac_7A_G"))
                if n_tot >= 200 and not math.isnan(fr):
                    chr_7ag[c].append(fr)
            if chr_7ag:
                top_c7 = sorted(
                    [
                        (statistics.median(v), len(v), c)
                        for c, v in chr_7ag.items()
                        if statistics.median(v) >= 0.15
                    ],
                    reverse=True,
                )
                if top_c7:
                    lines.append(
                        "\n- **Chromosomes enriched for `7A+G` (1401 bp, >=200 monomers, median >= 15%):** "
                        + ", ".join(
                            f"chr{c} ({100 * m:.1f}%, n={cnt})"
                            for m, cnt, c in top_c7[:8]
                        )
                    )
            lines.append("")

    chrom_end_rows = (
        read_delimited(args.chrom_ends)
        if args.chrom_ends and args.chrom_ends.exists()
        else []
    )
    its_rows = (
        read_delimited(args.its)
        if args.its and args.its.exists()
        else []
    )
    polarity_rows = (
        read_delimited(args.polarity)
        if args.polarity and args.polarity.exists()
        else []
    )
    multi_allele_rows = (
        read_delimited(args.multi_alleles)
        if args.multi_alleles and args.multi_alleles.exists()
        else []
    )

    if chrom_end_rows or its_rows or polarity_rows or multi_allele_rows:
        lines.append(
            "## 7. Chromosome-End Telomeres, ITS, Polarity & Multi-Satellite 1 bp Alleles\n"
        )
        if chrom_end_rows:
            st_cnt = collections.Counter(r.get("end_status", "UNKNOWN") for r in chrom_end_rows)
            n_gapless = sum(1 for r in chrom_end_rows if r.get("is_gapless_t2t") == "TRUE")
            n_samp_ce = len({r.get("sample", "") for r in chrom_end_rows if r.get("sample")})
            gaps = [
                safe_int(r.get("p_telo_to_sat_gap_bp"))
                for r in chrom_end_rows
                if r.get("p_telo_to_sat_gap_bp") not in (None, "", "NA")
            ]
            gap_str = f", median p-telomere-to-satellite gap `{statistics.median(gaps):,.0f} bp` (n={len(gaps)})" if gaps else ""
            lines.append(
                f"- **Terminal telomere status ({len(chrom_end_rows)} chromosome-arm assemblies across `{n_samp_ce}` samples):** "
                + ", ".join(f"`{k}`={v}" for k, v in st_cnt.most_common())
                + f"; gapless T2T={n_gapless}{gap_str}."
            )
        if its_rows:
            n_its_samp = len({r.get("sample", "") for r in its_rows if r.get("sample")})
            lines.append(
                f"- **Interstitial telomeric sequences (`ITS`):** {len(its_rows)} candidate arrays across `{n_its_samp}` carrier samples."
            )
        if polarity_rows:
            sw_rates = [
                safe_float(r.get("switches_per_mb"))
                for r in polarity_rows
                if safe_int(r.get("total_bp")) >= 50000 and not math.isnan(safe_float(r.get("switches_per_mb")))
            ]
            tot_sw = sum(safe_int(r.get("strand_switches")) for r in polarity_rows if safe_int(r.get("total_bp")) >= 50000)
            if sw_rates:
                lines.append(
                    f"- **Satellite strand-switch polarity (placed arrays >= 50 kb, n={len(sw_rates)}):** "
                    f"median `{statistics.median(sw_rates):.2f}` switches/Mb ({tot_sw} total switches)."
                )
        if multi_allele_rows:
            sat_clade: dict[str, dict[str, list[float]]] = collections.defaultdict(
                lambda: collections.defaultdict(list)
            )
            by_samp_sat: dict[tuple[str, str], list[int]] = collections.defaultdict(lambda: [0, 0, 0])
            for r in multi_allele_rows:
                sat = r.get("satellite", "")
                smp = r.get("sample", "")
                if not sat or not smp:
                    continue
                acc = by_samp_sat[(smp, sat)]
                acc[0] += safe_int(r.get("n_allele_1"))
                acc[1] += safe_int(r.get("n_allele_2"))
                acc[2] += safe_int(r.get("n_allele_3"))
            for (smp, sat), (c1, c2, c3) in by_samp_sat.items():
                tot = c1 + c2 + c3
                if tot >= 100:
                    sat_clade[sat][clade_of(smp)].append((c2 + c3) / tot)
            if sat_clade:
                lines.append(
                    "\n| Satellite | Variant Fraction | Clade Summaries (median across samples >= 100 monomers) |"
                )
                lines.append("|---|---|---|")
                label_desc = {
                    "SAT1.711a_C03": "1414_C vs 1413_A",
                    "SAT1.723_C05": "685_1A vs 686_T_2A",
                }
                for sat in sorted(sat_clade):
                    parts = []
                    for c in clade_order:
                        vals = sat_clade[sat].get(c)
                        if vals:
                            parts.append(f"{c} `{100 * statistics.median(vals):.1f}%` (n={len(vals)})")
                    if parts:
                        lines.append(f"| `{sat}` | {label_desc.get(sat, 'allele2+3')} | {'; '.join(parts)} |")
        lines.append("")

    report_path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--unified-abun",
        type=Path,
        help="Unified catalog abundance TSV from srf_catalog_gather",
    )
    parser.add_argument(
        "--membership",
        type=Path,
        help="Per-sample SRF membership TSV from cluster_srf_motifs.py",
    )
    parser.add_argument(
        "--chrom-summary",
        type=Path,
        help="Per-chromosome BED summary TSV from summarize_srf_bed.py",
    )
    parser.add_argument(
        "--catalog-summary",
        type=Path,
        help="Catalog summary TSV from cluster_srf_motifs.py",
    )
    parser.add_argument("--metadata", type=Path, help="Assembly metadata CSV/TSV")
    parser.add_argument(
        "--qc-summary",
        type=Path,
        help="Assembly QC summary CSV/TSV (e.g. QC_summary.<graph>.csv)",
    )
    parser.add_argument(
        "--eigenvec", type=Path, help="Optional plink2 .eigenvec SNP PCA file"
    )
    parser.add_argument(
        "--btsat1-alleles",
        type=Path,
        help="Gathered BTSAT1 direct genotyping alleles TSV",
    )
    parser.add_argument(
        "--btsat1-kmc", type=Path, help="Gathered BTSAT1 KMC check TSV"
    )
    parser.add_argument(
        "--array-verify",
        type=Path,
        help="Gathered verify_satellite_arrays.py verify-bed TSV",
    )
    parser.add_argument(
        "--unified-arrays",
        type=Path,
        help="Optional gathered unified_arrays.tsv for family-level contiguity merging",
    )
    parser.add_argument(
        "--xy-tandems",
        type=Path,
        help="Gathered verify_satellite_arrays.py scan-denovo TSV",
    )
    parser.add_argument(
        "--chrom-ends",
        type=Path,
        default=None,
        help="Optional gathered chrom_ends.tsv from analyze_chrom_ends.py",
    )
    parser.add_argument(
        "--its",
        type=Path,
        default=None,
        help="Optional gathered interstitial_telomeres.tsv from analyze_chrom_ends.py",
    )
    parser.add_argument(
        "--polarity",
        type=Path,
        default=None,
        help="Optional gathered satellite_polarity.tsv from analyze_chrom_ends.py",
    )
    parser.add_argument(
        "--multi-alleles",
        type=Path,
        default=None,
        help="Optional gathered multi_sat_alleles.tsv from analyze_chrom_ends.py",
    )
    parser.add_argument(
        "--out-dir", type=Path, required=True, help="Output directory"
    )
    parser.add_argument(
        "--prefix", required=True, help="Output file prefix (e.g. Bovinae)"
    )
    parser.add_argument("--high-completeness-gb", type=float, default=3.00)
    parser.add_argument("--y-present-thresh", type=float, default=0.45)
    parser.add_argument("--y-absent-thresh", type=float, default=0.30)
    parser.add_argument("--x-present-thresh", type=float, default=0.70)
    parser.add_argument("--x-absent-thresh", type=float, default=0.25)
    parser.add_argument("--snp-bins", default="6000000,10500000,16000000")
    parser.add_argument("--n-pcs", type=int, default=5)
    parser.add_argument("--min-samples-pca", type=int, default=4)
    parser.add_argument("--max-pca-features", type=int, default=40)
    parser.add_argument("--min-tandem-n50", type=int, default=25000)
    parser.add_argument("--min-placed-bp", type=int, default=50000)
    parser.add_argument(
        "--privacy-mode",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Suppress Breed and un-obscured animal labels from all outputs (default: True)",
    )
    args = parser.parse_args()
    if not args.unified_abun and not args.membership:
        parser.error("At least one of --unified-abun or --membership must be provided.")
    run_analysis(args)


if __name__ == "__main__":
    main()
