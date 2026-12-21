#!/usr/bin/env python3
"""Summarize cohort satellite abundance (Mbp & % genome) and completeness confounding.

Aggregates unified-catalog satellite abundances at the family level across all
assemblies, splits lineages into SNP-validated cattle groups (Taurine, Admixed,
Indicine) and Bovinae/Bovidae outgroups (Bison, Yak, Bibos, Bubalus), and tests
within-lineage completeness sensitivity (genome size & NG50).
Implemented using only the Python 3.14+ standard library.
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
import statistics
from collections.abc import Sequence
from compression import gzip, zstd
from dataclasses import dataclass, field
from itertools import chain
from pathlib import Path

_BOS_TAURUS_GROUP: frozenset[str] = frozenset(
    {"Bos taurus", "Bos indicus", "Bos taurus x Bos indicus"}
)
_BISON_SPECIES: frozenset[str] = frozenset({"Bison bison", "Bison bonasus"})
_YAK_SPECIES: frozenset[str] = frozenset({"Bos grunniens", "Bos mutus"})
_BIBOS_SPECIES: frozenset[str] = frozenset(
    {"Bos gaurus", "Bos frontalis", "Bos javanicus"}
)


@dataclass(slots=True)
class SampleMeta:
    sample: str
    species: str = "unknown"
    sex: str = "unknown"
    subspecies: str = ""
    genome_size_bp: float = float("nan")
    ng50_mb: float = float("nan")
    snps: float = float("nan")
    auto_cov: float = float("nan")
    x_cov: float = float("nan")
    y_cov: float = float("nan")
    lineage_group: str = "Unknown"
    sex_karyotype: str = "Unknown"
    snp_pcs: list[float] = field(default_factory=list)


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


def average_ranks(vals: Sequence[float]) -> list[float]:
    n = len(vals)
    indexed = sorted(enumerate(vals), key=lambda kv: kv[1])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and indexed[j + 1][1] == indexed[i][1]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[indexed[k][0]] = avg_r
        i = j + 1
    return ranks


def pearson_r(xs: Sequence[float], ys: Sequence[float]) -> tuple[float, int]:
    pairs = [(x, y) for x, y in zip(xs, ys) if not (math.isnan(x) or math.isnan(y))]
    n = len(pairs)
    if n < 5:
        return float("nan"), n
    mx = sum(x for x, _ in pairs) / n
    my = sum(y for _, y in pairs) / n
    dx = [x - mx for x, _ in pairs]
    dy = [y - my for _, y in pairs]
    denom = math.sqrt(math.sumprod(dx, dx) * math.sumprod(dy, dy))
    if denom <= 1e-15:
        return float("nan"), n
    return max(-1.0, min(1.0, math.sumprod(dx, dy) / denom)), n


def spearman_rho(xs: Sequence[float], ys: Sequence[float]) -> tuple[float, int]:
    pairs = [(x, y) for x, y in zip(xs, ys) if not (math.isnan(x) or math.isnan(y))]
    if len(pairs) < 5:
        return float("nan"), len(pairs)
    rx = average_ranks([x for x, _ in pairs])
    ry = average_ranks([y for _, y in pairs])
    return pearson_r(rx, ry)


def quantile(sorted_vals: Sequence[float], q: float) -> float:
    if not sorted_vals:
        return float("nan")
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = q * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = min(len(sorted_vals) - 1, lo + 1)
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def assign_lineage_group(rec: SampleMeta) -> str:
    sp = rec.species
    if sp in _BOS_TAURUS_GROUP:
        if math.isnan(rec.snps):
            return "Bos_unplaced_SNP"
        if rec.snps < 6_000_000:
            return "Taurine"
        if rec.snps < 10_500_000:
            return "Admixed"
        if rec.snps < 16_000_000:
            return "Indicine"
        return "Bos_gt16M"
    if sp in _BISON_SPECIES:
        return "Bison"
    if sp in _YAK_SPECIES:
        return "Yak"
    if sp in _BIBOS_SPECIES:
        return "Bibos"
    if sp == "Bubalus bubalis":
        return "Bubalus"
    return sp.replace(" ", "_") if sp != "unknown" else "Unknown"


def assign_sex_karyotype(rec: SampleMeta) -> str:
    xc = rec.x_cov
    yc = rec.y_cov
    if math.isnan(xc) or math.isnan(yc):
        return "Unknown"
    if yc >= 0.30 and xc < 0.15:
        return "Y_only"
    if yc >= 0.30 and xc >= 0.50:
        return "X_and_Y"
    if xc >= 0.50 and yc < 0.15:
        return "X_only"
    return "Intermediate"


def load_samples(
    meta_path: Path,
    qc_path: Path | None,
    eigenvec_path: Path | None,
    privacy_mode: bool,
) -> dict[str, SampleMeta]:
    samples: dict[str, SampleMeta] = {}
    alias: dict[str, str] = {}

    def ensure(sid: str) -> SampleMeta:
        rec = samples.get(sid)
        if rec is None:
            rec = SampleMeta(sample=sid)
            samples[sid] = rec
        return rec

    for row in read_delimited(meta_path):
        sid = resolve_sample_id(row)
        if not sid:
            continue
        alias[sid] = sid
        for col in ("Filename", "filename", "sample", "Sample", "IID", "#IID"):
            if a := (row.get(col) or "").strip():
                alias[a] = sid
        rec = ensure(sid)
        if sp := _first_nonempty(row, "Species", "species"):
            rec.species = sp
        if sex := _first_nonempty(row, "Sex", "sex", "inferred_sex"):
            rec.sex = sex
        if not privacy_mode and (sub := _first_nonempty(row, "Subspecies", "subspecies")):
            rec.subspecies = sub

    if qc_path and qc_path.exists():
        for row in read_delimited(qc_path):
            raw_sid = resolve_sample_id(row)
            if not raw_sid:
                continue
            sid = alias.get(raw_sid, raw_sid)
            rec = ensure(sid)
            gs = safe_float(row.get("genome size"))
            if not math.isnan(gs):
                rec.genome_size_bp = gs if gs > 1e6 else gs * 1e9
            ng50 = safe_float(row.get("NG50"))
            if not math.isnan(ng50):
                rec.ng50_mb = ng50 / 1e6 if ng50 > 1e4 else ng50
            snps = safe_float(row.get("SNPs"))
            if not math.isnan(snps):
                rec.snps = snps
            for src, attr in (
                ("autosomes covered", "auto_cov"),
                ("X covered", "x_cov"),
                ("Y covered", "y_cov"),
            ):
                val = safe_float(row.get(src))
                if not math.isnan(val):
                    setattr(rec, attr, val)

    if eigenvec_path and eigenvec_path.exists():
        with open_text(eigenvec_path) as fin:
            header: list[str] | None = None
            id_col = 0
            pc_cols: list[int] = []
            for raw in fin:
                line = raw.lstrip("\ufeff").strip()
                if not line:
                    continue
                toks = line.split()
                if line.startswith("#") or (
                    header is None
                    and any(t.upper().startswith("PC") or t.upper() in ("IID", "FID") for t in toks)
                ):
                    header = [t.lstrip("#") for t in toks]
                    up = [h.upper() for h in header]
                    id_col = up.index("IID") if "IID" in up else (up.index("FID") if "FID" in up else 0)
                    pc_cols = [i for i, h in enumerate(up) if h.startswith("PC") and h[2:].isdigit()]
                    if not pc_cols:
                        pc_cols = list(range(id_col + 1, len(header)))
                    continue
                if len(toks) <= id_col:
                    continue
                sid = alias.get(toks[id_col], toks[id_col])
                rec = ensure(sid)
                rec.snp_pcs = [safe_float(toks[i]) if i < len(toks) else float("nan") for i in pc_cols[:3]]

    for rec in samples.values():
        rec.lineage_group = assign_lineage_group(rec)
        rec.sex_karyotype = assign_sex_karyotype(rec)
    return samples


def fmt(val: float, digits: int = 3) -> str:
    return "NA" if math.isnan(val) else f"{val:.{digits}f}"


def load_catalog_family_seqs(catalog_path: Path | None) -> dict[str, str]:
    """Load representative monomer sequence (preferring S01 / longest) per family_id."""
    if not catalog_path or not catalog_path.exists():
        return {}
    by_fam: dict[str, tuple[int, int, str]] = {}
    cur_id: str | None = None
    cur_fam = ""
    is_s01 = 0
    buf: list[str] = []

    def commit() -> None:
        if cur_id is None or not buf:
            return
        seq = "".join(buf).upper()
        fam = cur_fam or cur_id.split("_", 1)[0]
        prev = by_fam.get(fam)
        rank = (is_s01, len(seq))
        if prev is None or rank > (prev[0], prev[1]):
            by_fam[fam] = (rank[0], rank[1], seq)

    with open_text(catalog_path) as fin:
        for raw in fin:
            s = raw.strip()
            if not s:
                continue
            if s.startswith(">"):
                commit()
                toks = s[1:].split()
                cur_id = toks[0]
                cur_fam = cur_id.split("_", 1)[0]
                is_s01 = 1 if "_S01_" in cur_id else 0
                for tok in toks[1:]:
                    if tok.startswith("family="):
                        cur_fam = tok.split("=", 1)[1]
                        break
                buf = []
            else:
                buf.append(s)
    commit()
    return {fam: seq for fam, (_, _, seq) in by_fam.items()}


_SAT3_LAGS: tuple[int, ...] = (22, 23, 44, 46, 66, 68, 69, 91, 92)


def measure_23_46_subrepeat(seq: str) -> tuple[float, str]:
    """Compute circular 5-mer autocorrelation across 23/46bp SATIII periodicity lags."""
    n = len(seq)
    if n < 120:
        return 0.0, "none"
    dbl = seq + seq
    scores: list[tuple[float, int]] = []
    for lag in _SAT3_LAGS:
        if lag > n // 2:
            continue
        hits = sum(1 for i in range(n) if dbl[i : i + 5] == dbl[i + lag : i + lag + 5])
        scores.append((hits / n, lag))
    if not scores:
        return 0.0, "none"
    scores.sort(reverse=True)
    lag_str = ";".join(f"{lag}bp({val:.2f})" for val, lag in scores[:3] if val >= 0.12) or "none"
    return scores[0][0], lag_str


def classify_superfamilies(
    ordered_families: Sequence[str],
    fam_ref: dict[str, str],
    fam_seqs: dict[str, str],
    fam_tot_mb: dict[str, float],
    fam_tot_placed: dict[str, int],
    fam_tot_all: dict[str, int],
    fam_chr_bp: dict[str, dict[str, int]],
) -> tuple[dict[str, str], dict[str, str], list[dict[str, str]]]:
    """Classify catalog families into species-agnostic evolutionary superfamilies."""
    fam_to_sf: dict[str, str] = {}
    fam_to_role: dict[str, str] = {}
    rows: list[dict[str, str]] = []
    for fam in ordered_families:
        ref = fam_ref.get(fam, "unannotated")
        ref_l = ref.lower()
        seq = fam_seqs.get(fam, "")
        s01_len = len(seq)
        tot_mb = fam_tot_mb.get(fam, 0.0)
        tot_all = fam_tot_all.get(fam, 0)
        plc_bp = fam_tot_placed.get(fam, 0)
        pct_plc = 100.0 * plc_bp / tot_all if tot_all > 0 else float("nan")
        score, lag_str = measure_23_46_subrepeat(seq)

        cmap = fam_chr_bp.get(fam, {})
        x_bp = cmap.get("X", 0)
        y_bp = cmap.get("Y", 0)
        auto_bps = sorted((bp for ch, bp in cmap.items() if ch not in ("X", "Y", "MT", "unplaced", "")), reverse=True)
        auto_sum = sum(auto_bps)
        top2_auto_frac = sum(auto_bps[:2]) / auto_sum if auto_sum > 0 else 0.0

        role = "NA"
        if any(tok in ref_l for tok in ("sat1.723", "bbub_satii")) or ("satii_" in ref_l and "satiii" not in ref_l):
            sf = "SATII_1.723_tip"
        elif any(tok in ref_l for tok in ("sat1.715", "btsat1", "bbub_sati")) and "satii" not in ref_l:
            sf = "SATI_1.715_core"
        elif any(tok in ref_l for tok in ("sat1.709", "sativ")):
            sf = "SATIV_1.709_core"
        elif "sat1.711" in ref_l:
            sf = "SAT1.711a_pericent"
        elif any(tok in ref_l for tok in ("sat1.706", "satiii")):
            sf = "SATIII_23bp_HOR"
            role = "CANONICAL_SAT1.706_2.4KB" if s01_len <= 3000 else "ALTERNATIVE_23BP_HOR"
        elif score >= 0.14:
            sf = "SATIII_23bp_HOR"
            role = "ALTERNATIVE_23BP_HOR"
        elif any(tok in ref_l for tok in ("btdyz1", "bc1.2", "_y")) or (plc_bp > 0 and y_bp / plc_bp >= 0.80):
            sf = "Sex_chrY"
        elif "chrx" in ref_l or (plc_bp > 0 and x_bp / plc_bp >= 0.80):
            sf = "Sex_chrX"
        elif plc_bp >= 5_000_000 and top2_auto_frac >= 0.85:
            sf = "Autosome_specific_niche"
        elif tot_mb >= 500.0 and 2500 <= s01_len <= 4500:
            sf = "Inner_core_3.5kb"
        else:
            sf = "Other_minor"

        fam_to_sf[fam] = sf
        fam_to_role[fam] = role
        rows.append(
            {
                "family_id": fam,
                "ref_name": ref,
                "s01_len_bp": str(s01_len),
                "total_mb": f"{tot_mb:.2f}",
                "subrepeat_23_46_score": f"{score:.4f}",
                "top_subrepeat_lags": lag_str,
                "pct_placed": fmt(pct_plc, 1),
                "superfamily": sf,
                "sat3_hor_role": role,
            }
        )
    return fam_to_sf, fam_to_role, rows


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--unified-abun", type=Path, required=True)
    p.add_argument("--chrom-summary", type=Path, required=True)
    p.add_argument("--catalog-summary", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--qc-summary", type=Path, default=None)
    p.add_argument("--eigenvec", type=Path, default=None)
    p.add_argument("--catalog", type=Path, default=None)
    p.add_argument("--srf-csv", type=Path, default=None)
    p.add_argument("--membership", type=Path, default=None)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--high-completeness-gb", type=float, default=3.0)
    p.add_argument("--privacy-mode", action=argparse.BooleanOptionalAction, default=True)
    args = p.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    samples_meta = load_samples(args.metadata, args.qc_summary, args.eigenvec, args.privacy_mode)

    cat_ref: dict[str, str] = {}
    fam_ref: dict[str, str] = {}
    subfam_in_cat: dict[str, bool] = {}
    with open_text(args.catalog_summary, newline="") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            fam = row["family_id"].strip()
            ref = row["ref_name"].strip()
            cat_ref[row["catalog_id"].strip()] = ref
            if sub_id := (row.get("subfamily_id") or "").strip():
                subfam_in_cat[sub_id] = (row.get("in_catalog") or "").strip().upper() == "TRUE"
            if fam not in fam_ref or (fam_ref[fam] == "unannotated" and ref != "unannotated"):
                fam_ref[fam] = ref

    fam_bp: collections.defaultdict[str, dict[str, int]] = collections.defaultdict(
        lambda: collections.defaultdict(int)
    )
    sample_sat_bp: collections.Counter[str] = collections.Counter()
    asm_bp_fallback: dict[str, float] = {}
    cohort_samples: set[str] = set()

    with open_text(args.unified_abun, newline="") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            s = row["sample"].strip()
            fam = row["family_id"].strip()
            bp = safe_int(row.get("bp"))
            cohort_samples.add(s)
            if bp > 0:
                fam_bp[fam][s] += bp
                sample_sat_bp[s] += bp
            abp = safe_float(row.get("assembly_bp"))
            if not math.isnan(abp) and abp > 0:
                asm_bp_fallback[s] = abp
            if fam not in fam_ref and (rname := (row.get("ref_name") or "").strip()) != "unannotated":
                fam_ref[fam] = rname

    # Placed vs unplaced bp per family & sample
    fam_placed_bp: collections.defaultdict[str, dict[str, int]] = collections.defaultdict(
        lambda: collections.defaultdict(int)
    )
    fam_tot_placed: collections.Counter[str] = collections.Counter()
    fam_tot_all: collections.Counter[str] = collections.Counter()
    fam_chr_bp: collections.defaultdict[str, collections.Counter[str]] = collections.defaultdict(
        collections.Counter
    )
    with open_text(args.chrom_summary, newline="") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            s = row["sample"].strip()
            fam = row["family_id"].strip()
            bp = safe_int(row.get("bp"))
            if bp <= 0:
                continue
            fam_tot_all[fam] += bp
            if row.get("is_placed", "").upper() == "TRUE":
                fam_placed_bp[fam][s] += bp
                fam_tot_placed[fam] += bp
                chrom = (row.get("chrom") or "").strip()
                if chrom and chrom not in ("unplaced", "MT"):
                    fam_chr_bp[fam][chrom] += bp

    for s in cohort_samples:
        rec = samples_meta.get(s)
        if rec is None:
            rec = SampleMeta(sample=s)
            samples_meta[s] = rec
        if math.isnan(rec.genome_size_bp) and s in asm_bp_fallback:
            rec.genome_size_bp = asm_bp_fallback[s]

    ordered_samples = sorted(cohort_samples)
    ordered_families = sorted(fam_bp.keys(), key=lambda f: sum(fam_bp[f].values()), reverse=True)

    # 1. sample_family_abundance.tsv
    abun_out = args.out_dir / "sample_family_abundance.tsv"
    with abun_out.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        hdr = [
            "sample",
            "species",
            "lineage_group",
            "sex_meta",
            "sex_karyotype",
            "genome_gb",
            "ng50_mb",
            "snps_millions",
            "is_high_completeness",
            "total_sat_mb",
            "total_sat_pct_genome",
        ]
        for fam in ordered_families:
            hdr.extend([f"{fam}_mb", f"{fam}_pct_genome"])
        w.writerow(hdr)
        for s in ordered_samples:
            rec = samples_meta[s]
            gb = rec.genome_size_bp / 1e9 if not math.isnan(rec.genome_size_bp) else float("nan")
            tot_mb = sample_sat_bp[s] / 1e6
            tot_pct = (
                100.0 * sample_sat_bp[s] / rec.genome_size_bp
                if not math.isnan(rec.genome_size_bp) and rec.genome_size_bp > 0
                else float("nan")
            )
            hi = "TRUE" if (not math.isnan(gb) and gb >= args.high_completeness_gb) else "FALSE"
            row = [
                s,
                rec.species,
                rec.lineage_group,
                rec.sex,
                rec.sex_karyotype,
                fmt(gb, 4),
                fmt(rec.ng50_mb, 2),
                fmt(rec.snps / 1e6 if not math.isnan(rec.snps) else float("nan"), 3),
                hi,
                fmt(tot_mb, 3),
                fmt(tot_pct, 4),
            ]
            for fam in ordered_families:
                bp = fam_bp[fam].get(s, 0)
                pct = (
                    100.0 * bp / rec.genome_size_bp
                    if not math.isnan(rec.genome_size_bp) and rec.genome_size_bp > 0
                    else float("nan")
                )
                row.extend([fmt(bp / 1e6, 4), fmt(pct, 5)])
            w.writerow(row)

    # 2. lineage_family_summary.tsv
    lineage_order = ["Taurine", "Admixed", "Indicine", "Bison", "Yak", "Bibos", "Bubalus"]
    lin_groups: collections.defaultdict[str, list[str]] = collections.defaultdict(list)
    for s in ordered_samples:
        lg = samples_meta[s].lineage_group
        lin_groups[lg].append(s)

    lin_out = args.out_dir / "lineage_family_summary.tsv"
    with lin_out.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "completeness_subset",
                "lineage_group",
                "n_samples",
                "family_id",
                "ref_name",
                "n_carriers",
                "median_mb",
                "q25_mb",
                "q75_mb",
                "mean_mb",
                "max_mb",
                "median_pct_genome",
                "mean_pct_genome",
                "max_pct_genome",
            ]
        )
        for subset_name, hi_only in (("all", False), ("high_completeness", True)):
            for lg in lineage_order:
                pool = [
                    s
                    for s in lin_groups.get(lg, [])
                    if not hi_only
                    or (
                        not math.isnan(samples_meta[s].genome_size_bp)
                        and samples_meta[s].genome_size_bp >= args.high_completeness_gb * 1e9
                    )
                ]
                if not pool:
                    continue
                # Also emit TOTAL row
                tot_mbs = sorted(sample_sat_bp[s] / 1e6 for s in pool)
                tot_pcts = sorted(
                    100.0 * sample_sat_bp[s] / samples_meta[s].genome_size_bp
                    for s in pool
                    if not math.isnan(samples_meta[s].genome_size_bp) and samples_meta[s].genome_size_bp > 0
                )
                w.writerow(
                    [
                        subset_name,
                        lg,
                        len(pool),
                        "TOTAL_ALL_SAT",
                        "all_catalog_families",
                        sum(1 for x in tot_mbs if x > 0),
                        fmt(quantile(tot_mbs, 0.5), 2),
                        fmt(quantile(tot_mbs, 0.25), 2),
                        fmt(quantile(tot_mbs, 0.75), 2),
                        fmt(statistics.fmean(tot_mbs), 2),
                        fmt(tot_mbs[-1], 2),
                        fmt(quantile(tot_pcts, 0.5), 3),
                        fmt(statistics.fmean(tot_pcts) if tot_pcts else float("nan"), 3),
                        fmt(tot_pcts[-1] if tot_pcts else float("nan"), 3),
                    ]
                )
                for fam in ordered_families:
                    mbs = sorted(fam_bp[fam].get(s, 0) / 1e6 for s in pool)
                    if mbs[-1] == 0.0:
                        continue
                    pcts = sorted(
                        100.0 * fam_bp[fam].get(s, 0) / samples_meta[s].genome_size_bp
                        for s in pool
                        if not math.isnan(samples_meta[s].genome_size_bp)
                        and samples_meta[s].genome_size_bp > 0
                    )
                    w.writerow(
                        [
                            subset_name,
                            lg,
                            len(pool),
                            fam,
                            fam_ref.get(fam, "unannotated"),
                            sum(1 for s in pool if fam_bp[fam].get(s, 0) > 0),
                            fmt(quantile(mbs, 0.5), 4),
                            fmt(quantile(mbs, 0.25), 4),
                            fmt(quantile(mbs, 0.75), 4),
                            fmt(statistics.fmean(mbs), 4),
                            fmt(mbs[-1], 4),
                            fmt(quantile(pcts, 0.5), 4),
                            fmt(statistics.fmean(pcts) if pcts else float("nan"), 4),
                            fmt(pcts[-1] if pcts else float("nan"), 4),
                        ]
                    )

    # 3. completeness_confounding_summary.tsv (within Taurine and across Bovinae)
    taur_pool = lin_groups.get("Taurine", [])
    taur_hi = [
        s
        for s in taur_pool
        if not math.isnan(samples_meta[s].genome_size_bp)
        and samples_meta[s].genome_size_bp >= args.high_completeness_gb * 1e9
    ]
    taur_lo = [s for s in taur_pool if s not in set(taur_hi)]
    comp_out = args.out_dir / "completeness_confounding_summary.tsv"
    comp_rows: list[list[str]] = []
    with comp_out.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        hdr = [
            "family_id",
            "ref_name",
            "total_mb",
            "pct_placed",
            "n_carriers_193",
            "taur_hi_mean_mb",
            "taur_lo_mean_mb",
            "taur_hi_vs_lo_ratio",
            "rho_gsize_within_taur",
            "rho_ng50_within_taur",
            "rho_gsize_all_193",
            "assembly_difficulty",
        ]
        w.writerow(hdr)
        for fam in ordered_families:
            tot_mb = sum(fam_bp[fam].values()) / 1e6
            pct_plc = 100.0 * fam_tot_placed[fam] / fam_tot_all[fam] if fam_tot_all[fam] > 0 else float("nan")
            n_car = sum(1 for s in ordered_samples if fam_bp[fam].get(s, 0) > 0)
            hi_mean = statistics.fmean(fam_bp[fam].get(s, 0) / 1e6 for s in taur_hi) if taur_hi else 0.0
            lo_mean = statistics.fmean(fam_bp[fam].get(s, 0) / 1e6 for s in taur_lo) if taur_lo else 0.0
            ratio = (hi_mean / lo_mean) if lo_mean > 0.001 else float("nan")
            rho_taur_gs, _ = spearman_rho(
                [fam_bp[fam].get(s, 0) / 1e6 for s in taur_pool],
                [samples_meta[s].genome_size_bp for s in taur_pool],
            )
            rho_taur_ng, _ = spearman_rho(
                [fam_bp[fam].get(s, 0) / 1e6 for s in taur_pool],
                [samples_meta[s].ng50_mb for s in taur_pool],
            )
            rho_all_gs, _ = spearman_rho(
                [fam_bp[fam].get(s, 0) / 1e6 for s in ordered_samples],
                [samples_meta[s].genome_size_bp for s in ordered_samples],
            )
            if (not math.isnan(rho_taur_gs) and rho_taur_gs >= 0.55) or (
                not math.isnan(ratio) and ratio >= 5.0
            ):
                diff_cls = "T2T_SENSITIVE_HARD"
            elif not math.isnan(rho_taur_gs) and rho_taur_gs >= 0.30:
                diff_cls = "MODERATE_COMPLETENESS_DEP"
            else:
                diff_cls = "ROBUST_OR_LINEAGE_DRIVEN"
            row = [
                fam,
                fam_ref.get(fam, "unannotated"),
                fmt(tot_mb, 2),
                fmt(pct_plc, 1),
                str(n_car),
                fmt(hi_mean, 3),
                fmt(lo_mean, 3),
                fmt(ratio, 2),
                fmt(rho_taur_gs, 3),
                fmt(rho_taur_ng, 3),
                fmt(rho_all_gs, 3),
                diff_cls,
            ]
            w.writerow(row)
            comp_rows.append(row)

    # 4. Markdown summary
    md_out = args.out_dir / "abundance_summary.md"
    with md_out.open("w", encoding="utf-8") as fout:
        fout.write("# Satellite Abundance (Mbp & % Genome) & Completeness Summary\n\n")
        fout.write("## Total Satellite Content by Lineage (High-Completeness `>= 3.00 Gb`, and All Assemblies)\n\n")
        fout.write("| Subset | Lineage | N | Median Mb (IQR) | Max Mb | Median % Genome | Mean % Genome |\n")
        fout.write("|---|---|---:|---|---:|---:|---:|\n")
        with lin_out.open(encoding="utf-8") as fin:
            for r in csv.DictReader(fin, delimiter="\t"):
                if r["family_id"] != "TOTAL_ALL_SAT":
                    continue
                fout.write(
                    f"| {r['completeness_subset']} | {r['lineage_group']} | {r['n_samples']} | "
                    f"{r['median_mb']} ({r['q25_mb']}–{r['q75_mb']}) | {r['max_mb']} | "
                    f"{r['median_pct_genome']}% | {r['mean_pct_genome']}% |\n"
                )
        fout.write("\n## Top Families in High-Completeness Lineages (Median % Genome / Median Mb)\n\n")
        top_fams = ordered_families[:14]
        fout.write("| Family | Ref | " + " | ".join(lineage_order) + " |\n")
        fout.write("|---|---|" + "|".join("---:" for _ in lineage_order) + "|\n")
        lin_lookup: dict[tuple[str, str], dict[str, str]] = {}
        with lin_out.open(encoding="utf-8") as fin:
            for r in csv.DictReader(fin, delimiter="\t"):
                if r["completeness_subset"] == "high_completeness":
                    lin_lookup[(r["lineage_group"], r["family_id"])] = r
        for fam in top_fams:
            cells = []
            for lg in lineage_order:
                r = lin_lookup.get((lg, fam))
                cells.append(f"{r['median_pct_genome']}% ({r['median_mb']})" if r else "0")
            fout.write(f"| `{fam}` | `{fam_ref.get(fam, 'unannotated')}` | " + " | ".join(cells) + " |\n")

        fout.write("\n## Assembly Completeness Confounder Assessment (Within Taurine N={})\n\n".format(len(taur_pool)))
        fout.write("| Family | Ref | Total Mb | % Placed | Hi/Lo Taur Mb | rho(Gsize, Taur) | rho(NG50, Taur) | Class |\n")
        fout.write("|---|---|---:|---:|---:|---:|---:|---|\n")
        for r in comp_rows[:15]:
            fout.write(
                f"| `{r[0]}` | `{r[1]}` | {r[2]} | {r[3]}% | {r[5]}/{r[6]} ({r[7]}x) | {r[8]} | {r[9]} | `{r[11]}` |\n"
            )

    # 5. Superfamily classification & lineage superfamily summary (3-tier framing)
    fam_seqs = load_catalog_family_seqs(args.catalog)
    fam_tot_mb_map = {fam: sum(fam_bp[fam].values()) / 1e6 for fam in ordered_families}
    fam_to_sf, fam_to_role, sf_class_rows = classify_superfamilies(
        ordered_families=ordered_families,
        fam_ref=fam_ref,
        fam_seqs=fam_seqs,
        fam_tot_mb=fam_tot_mb_map,
        fam_tot_placed=fam_tot_placed,
        fam_tot_all=fam_tot_all,
        fam_chr_bp=fam_chr_bp,
    )
    sf_class_out = args.out_dir / "superfamily_classification.tsv"
    sf_cols = [
        "family_id",
        "ref_name",
        "s01_len_bp",
        "total_mb",
        "subrepeat_23_46_score",
        "top_subrepeat_lags",
        "pct_placed",
        "superfamily",
        "sat3_hor_role",
    ]
    with sf_class_out.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(fout, fieldnames=sf_cols, delimiter="\t")
        w.writeheader()
        w.writerows(sf_class_rows)

    sf_order = [
        "SATI_1.715_core",
        "SATII_1.723_tip",
        "SATIV_1.709_core",
        "SAT1.711a_pericent",
        "Inner_core_3.5kb",
        "SATIII_23bp_HOR",
        "Autosome_specific_niche",
        "Sex_chrX",
        "Sex_chrY",
        "Other_minor",
    ]
    sf_bp: collections.defaultdict[str, collections.Counter[str]] = collections.defaultdict(
        collections.Counter
    )
    canon_sat3_fams = {f for f, role in fam_to_role.items() if role == "CANONICAL_SAT1.706_2.4KB"}
    for fam in ordered_families:
        sf = fam_to_sf[fam]
        for s, bp in fam_bp[fam].items():
            sf_bp[sf][s] += bp

    lin_sf_out = args.out_dir / "lineage_superfamily_summary.tsv"
    lin_sf_rows: list[dict[str, str]] = []
    with lin_sf_out.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "completeness_subset",
                "lineage_group",
                "n_samples",
                "superfamily",
                "n_carriers",
                "median_mb",
                "q25_mb",
                "q75_mb",
                "median_pct_genome",
                "median_pct_of_satellites",
            ]
        )
        for subset_name, hi_only in (("all", False), ("high_completeness", True)):
            for lg in lineage_order:
                pool = [
                    s
                    for s in lin_groups.get(lg, [])
                    if not hi_only
                    or (
                        not math.isnan(samples_meta[s].genome_size_bp)
                        and samples_meta[s].genome_size_bp >= args.high_completeness_gb * 1e9
                    )
                ]
                if not pool:
                    continue
                for sf in sf_order:
                    if sf not in sf_bp:
                        continue
                    mbs = sorted(sf_bp[sf].get(s, 0) / 1e6 for s in pool)
                    if mbs[-1] == 0.0:
                        continue
                    pct_g = sorted(
                        100.0 * sf_bp[sf].get(s, 0) / samples_meta[s].genome_size_bp
                        for s in pool
                        if not math.isnan(samples_meta[s].genome_size_bp)
                        and samples_meta[s].genome_size_bp > 0
                    )
                    pct_sat = sorted(
                        100.0 * sf_bp[sf].get(s, 0) / sample_sat_bp[s]
                        for s in pool
                        if sample_sat_bp.get(s, 0) > 0
                    )
                    row_vals = [
                        subset_name,
                        lg,
                        str(len(pool)),
                        sf,
                        str(sum(1 for s in pool if sf_bp[sf].get(s, 0) > 0)),
                        fmt(quantile(mbs, 0.5), 3),
                        fmt(quantile(mbs, 0.25), 3),
                        fmt(quantile(mbs, 0.75), 3),
                        fmt(quantile(pct_g, 0.5), 4),
                        fmt(quantile(pct_sat, 0.5), 2),
                    ]
                    w.writerow(row_vals)
                    lin_sf_rows.append(
                        {
                            "subset": subset_name,
                            "lineage": lg,
                            "n": str(len(pool)),
                            "sf": sf,
                            "med_mb": row_vals[5],
                            "med_pct_sat": row_vals[9],
                        }
                    )
                # Append SATIII canonical C02 share among carriers with >=0.5 Mb SATIII_23bp_HOR
                c02_shares = sorted(
                    100.0
                    * sum(fam_bp[f].get(s, 0) for f in canon_sat3_fams)
                    / sf_bp["SATIII_23bp_HOR"][s]
                    for s in pool
                    if sf_bp["SATIII_23bp_HOR"].get(s, 0) >= 500_000
                )
                if c02_shares:
                    row_vals = [
                        subset_name,
                        lg,
                        str(len(pool)),
                        "SATIII_CANONICAL_C02_SHARE",
                        str(len(c02_shares)),
                        "NA",
                        "NA",
                        "NA",
                        "NA",
                        fmt(quantile(c02_shares, 0.5), 2),
                    ]
                    w.writerow(row_vals)
                    lin_sf_rows.append(
                        {
                            "subset": subset_name,
                            "lineage": lg,
                            "n": str(len(pool)),
                            "sf": "SATIII_CANONICAL_C02_SHARE",
                            "med_mb": "NA",
                            "med_pct_sat": row_vals[9],
                        }
                    )

    # 6. Catalog completeness audit (de novo SRF vs single merged catalog)
    audit_rows: list[dict[str, str]] = []
    has_srf = bool(args.srf_csv and args.srf_csv.exists())
    has_mem = bool(args.membership and args.membership.exists())
    if has_srf or has_mem:
        denovo_bp: collections.Counter[str] = collections.Counter()
        mem_kept_bp: collections.Counter[str] = collections.Counter()
        mem_tot_bp: collections.Counter[str] = collections.Counter()
        if has_srf:
            with open_text(args.srf_csv, newline="") as fin:
                for row in csv.DictReader(fin):
                    s = (row.get("sample") or "").strip()
                    bp = safe_int(row.get("bp"))
                    if s and bp > 0:
                        denovo_bp[s] += bp
        if has_mem:
            with open_text(args.membership, newline="") as fin:
                for row in csv.DictReader(fin, delimiter="\t"):
                    s = (row.get("sample") or "").strip()
                    sub_id = (row.get("subfamily_id") or "").strip()
                    bp = safe_int(row.get("bp"))
                    if not s or bp <= 0:
                        continue
                    mem_tot_bp[s] += bp
                    if subfam_in_cat.get(sub_id, False):
                        mem_kept_bp[s] += bp
                    if not has_srf:
                        denovo_bp[s] += bp

        audit_out = args.out_dir / "catalog_completeness_audit.tsv"
        audit_cols = [
            "group_type",
            "group_name",
            "n_samples",
            "denovo_srf_retained_in_catalog_pct",
            "own_denovo_srf_median_mb",
            "merged_catalog_median_mb",
            "median_gain_mb",
            "median_rescue_ratio",
        ]
        by_lg: collections.defaultdict[str, list[str]] = collections.defaultdict(list)
        by_sp: collections.defaultdict[str, list[str]] = collections.defaultdict(list)
        for s in ordered_samples:
            by_lg[samples_meta[s].lineage_group].append(s)
            by_sp[samples_meta[s].species].append(s)

        for gtype, gmap, keys in (
            ("lineage_group", by_lg, [k for k in lineage_order if k in by_lg]),
            ("species", by_sp, sorted(by_sp)),
        ):
            for gname in keys:
                pool = gmap[gname]
                tot_mem = sum(mem_tot_bp[s] for s in pool)
                kept_pct = (
                    fmt(100.0 * sum(mem_kept_bp[s] for s in pool) / tot_mem, 2)
                    if (has_mem and tot_mem > 0)
                    else "NA"
                )
                own_mbs = sorted(denovo_bp[s] / 1e6 for s in pool)
                cat_mbs = sorted(sample_sat_bp[s] / 1e6 for s in pool)
                gains = sorted((sample_sat_bp[s] - denovo_bp[s]) / 1e6 for s in pool)
                ratios = sorted(
                    sample_sat_bp[s] / denovo_bp[s]
                    for s in pool
                    if denovo_bp[s] > 0
                )
                audit_rows.append(
                    {
                        "group_type": gtype,
                        "group_name": gname,
                        "n_samples": str(len(pool)),
                        "denovo_srf_retained_in_catalog_pct": kept_pct,
                        "own_denovo_srf_median_mb": fmt(quantile(own_mbs, 0.5), 2),
                        "merged_catalog_median_mb": fmt(quantile(cat_mbs, 0.5), 2),
                        "median_gain_mb": fmt(quantile(gains, 0.5), 2),
                        "median_rescue_ratio": fmt(quantile(ratios, 0.5), 3) if ratios else "NA",
                    }
                )
        with audit_out.open("w", encoding="utf-8", newline="") as fout:
            w = csv.DictWriter(fout, fieldnames=audit_cols, delimiter="\t")
            w.writeheader()
            w.writerows(audit_rows)

    # Append Superfamily + Catalog Completeness sections to abundance_summary.md
    with md_out.open("a", encoding="utf-8") as fout:
        sf_lk: dict[tuple[str, str], str] = {
            (r["lineage"], r["sf"]): r["med_pct_sat"]
            for r in lin_sf_rows
            if r["subset"] == "all"
        }
        fout.write("\n## Tier 1 Superfamily Composition (All Assemblies, Median % of Total Satellites)\n\n")
        fout.write("| Superfamily | " + " | ".join(lineage_order) + " |\n")
        fout.write("|---|" + "|".join("---:" for _ in lineage_order) + "|\n")
        for sf in sf_order + ["SATIII_CANONICAL_C02_SHARE"]:
            if not any((lg, sf) in sf_lk for lg in lineage_order):
                continue
            cells = [f"{sf_lk[(lg, sf)]}%" if (lg, sf) in sf_lk else "0" for lg in lineage_order]
            fout.write(f"| `{sf}` | " + " | ".join(cells) + " |\n")

        if audit_rows:
            fout.write("\n## Catalog Completeness Audit (Per-Sample De Novo SRF vs. Single Merged Catalog)\n\n")
            fout.write("| Group Type | Group | N | De Novo Retained % | Own SRF Med Mb | Merged Cat Med Mb | Gain Mb | Rescue Ratio |\n")
            fout.write("|---|---|---:|---:|---:|---:|---:|---:|\n")
            for r in audit_rows:
                fout.write(
                    f"| {r['group_type']} | {r['group_name']} | {r['n_samples']} | "
                    f"{r['denovo_srf_retained_in_catalog_pct']}% | {r['own_denovo_srf_median_mb']} | "
                    f"{r['merged_catalog_median_mb']} | {r['median_gain_mb']} | {r['median_rescue_ratio']} |\n"
                )


if __name__ == "__main__":
    main()
