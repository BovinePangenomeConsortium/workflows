#!/usr/bin/env python3
"""Analyze chromosome-by-family specificity, proximal p-arm layering, divergence gradients, and X/Y tandem loci.

Consumes `unified_chrom_summary.tsv`, `unified_arrays.tsv`, and `xy_denovo_tandems.tsv`
alongside metadata/QC (with internal BOM & filename->hex alias resolution).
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
from itertools import chain
from pathlib import Path

_AUTOSOMES: tuple[str, ...] = tuple(str(i) for i in range(1, 30))
_PLACED_CHROMS: tuple[str, ...] = _AUTOSOMES + ("X", "Y")
_BOS_TAURUS_GROUP: frozenset[str] = frozenset(
    {"Bos taurus", "Bos indicus", "Bos taurus x Bos indicus"}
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


def compute_yanai_tau(vals: Sequence[float]) -> float:
    if len(vals) < 2:
        return 0.0
    vmax = max(vals)
    if vmax <= 0.0:
        return 0.0
    return sum(1.0 - (v / vmax) for v in vals) / (len(vals) - 1)


def load_sample_meta(
    meta_path: Path, qc_path: Path | None
) -> dict[str, tuple[str, str, bool]]:
    """Return sample -> (species, lineage, is_high_completeness >= 3.0 Gb)."""
    sp_map: dict[str, str] = {}
    alias: dict[str, str] = {}
    for row in read_delimited(meta_path):
        sid = resolve_sample_id(row)
        if not sid:
            continue
        alias[sid] = sid
        for col in ("Filename", "filename", "sample", "Sample", "IID", "#IID"):
            if a := (row.get(col) or "").strip():
                alias[a] = sid
        sp_map[sid] = _first_nonempty(row, "Species", "species") or "unknown"

    qc_vals: dict[str, tuple[float, float]] = {}
    if qc_path and qc_path.exists():
        for row in read_delimited(qc_path):
            raw_sid = resolve_sample_id(row)
            if not raw_sid:
                continue
            sid = alias.get(raw_sid, raw_sid)
            gs = safe_float(row.get("genome size"))
            gb = gs / 1e9 if not math.isnan(gs) and gs > 1e6 else gs
            snps = safe_float(row.get("SNPs"))
            qc_vals[sid] = (gb, snps)

    out: dict[str, tuple[str, str, bool]] = {}
    for sid, sp in sp_map.items():
        gb, snps = qc_vals.get(sid, (float("nan"), float("nan")))
        hi = not math.isnan(gb) and gb >= 3.0
        if sp in _BOS_TAURUS_GROUP:
            if math.isnan(snps):
                lin = "Bos_unknown"
            elif snps < 6_000_000:
                lin = "Taurine"
            elif snps < 10_500_000:
                lin = "Admixed"
            else:
                lin = "Indicine"
        elif "Bubalus" in sp:
            lin = "Bubalus"
        elif "Bison" in sp:
            lin = "Bison"
        elif sp in ("Bos grunniens", "Bos mutus"):
            lin = "Yak"
        elif sp in ("Bos gaurus", "Bos frontalis", "Bos javanicus"):
            lin = "Bibos"
        else:
            lin = sp
        out[sid] = (sp, lin, hi)
    return out


def analyze_chrom_matrix(
    chrom_sum_path: Path, meta: dict[str, tuple[str, str, bool]], out_tsv: Path
) -> tuple[list[dict], list[str]]:
    # Group bp per (sample, chrom, family)
    # Also compute zone divergence and bp
    samp_chrom_fam: collections.defaultdict[
        tuple[str, str, str], int
    ] = collections.defaultdict(int)
    fam_tot: collections.Counter[str] = collections.Counter()
    fam_ref: dict[str, str] = {}
    present_chrom_by_sample: collections.defaultdict[str, set[str]] = collections.defaultdict(set)

    with open_text(chrom_sum_path, newline="") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            s = row["sample"].strip()
            ch = row["chrom"].strip()
            if ch not in _PLACED_CHROMS:
                continue
            fam = row["family_id"].strip()
            bp = safe_int(row["bp"])
            if bp <= 0:
                continue
            samp_chrom_fam[(s, ch, fam)] += bp
            fam_tot[fam] += bp
            present_chrom_by_sample[s].add(ch)
            rname = (row.get("ref_name") or "").strip()
            if fam not in fam_ref or (fam_ref[fam] == "unannotated" and rname != "unannotated"):
                fam_ref[fam] = rname

    top_fams = [f for f, _ in fam_tot.most_common(18)]
    hi_samps = [s for s in present_chrom_by_sample if meta.get(s, ("", "", False))[2]]
    taur_hi = [s for s in hi_samps if meta[s][1] == "Taurine"]
    ind_hi = [s for s in hi_samps if meta[s][1] == "Indicine"]

    rows: list[dict] = []
    for fam in top_fams:
        for ch in _PLACED_CHROMS:
            # Denominator: hi-completeness samples where this placed chrom is assembled
            denom_all = [s for s in hi_samps if ch in present_chrom_by_sample[s]]
            denom_tr = [s for s in taur_hi if ch in present_chrom_by_sample[s]]
            denom_in = [s for s in ind_hi if ch in present_chrom_by_sample[s]]
            if not denom_all:
                continue
            vals_all = sorted(samp_chrom_fam.get((s, ch, fam), 0) / 1e3 for s in denom_all)
            vals_tr = [samp_chrom_fam.get((s, ch, fam), 0) / 1e3 for s in denom_tr]
            vals_in = [samp_chrom_fam.get((s, ch, fam), 0) / 1e3 for s in denom_in]
            carriers = sum(1 for v in vals_all if v >= 10.0)
            rows.append(
                {
                    "family_id": fam,
                    "ref_name": fam_ref.get(fam, "unannotated"),
                    "chrom": ch,
                    "n_hi_samples": len(denom_all),
                    "n_carriers_ge10kb": carriers,
                    "carrier_pct": f"{100.0 * carriers / len(denom_all):.1f}",
                    "mean_kb_all_hi": f"{statistics.fmean(vals_all):.1f}",
                    "median_kb_all_hi": f"{statistics.median(vals_all):.1f}",
                    "taur_hi_mean_kb": f"{statistics.fmean(vals_tr):.1f}" if vals_tr else "NA",
                    "ind_hi_mean_kb": f"{statistics.fmean(vals_in):.1f}" if vals_in else "NA",
                }
            )

    with out_tsv.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(
            fout,
            fieldnames=[
                "family_id",
                "ref_name",
                "chrom",
                "n_hi_samples",
                "n_carriers_ge10kb",
                "carrier_pct",
                "mean_kb_all_hi",
                "median_kb_all_hi",
                "taur_hi_mean_kb",
                "ind_hi_mean_kb",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(rows)
    return rows, top_fams


def analyze_arrays(
    arrays_path: Path,
    meta: dict[str, tuple[str, str, bool]],
    div_out: Path,
    order_out: Path,
) -> tuple[list[dict], list[dict]]:
    # 1. Zone divergence across all placed arrays
    zone_div_wsum: collections.defaultdict[tuple[str, str], float] = collections.defaultdict(float)
    zone_bp: collections.defaultdict[tuple[str, str], int] = collections.defaultdict(int)
    zone_n: collections.Counter[tuple[str, str]] = collections.Counter()

    # 2. Proximal autosome (0-15 Mb) array positions (>= 50 kb arrays)
    # Track per (sample, chrom) -> fam -> min_mid_mb / weighted_mid_mb
    prox_positions: collections.defaultdict[str, list[float]] = collections.defaultdict(list)
    prox_divs: collections.defaultdict[str, list[float]] = collections.defaultdict(list)
    per_chr_fam: collections.defaultdict[tuple[str, str], list[tuple[str, float]]] = collections.defaultdict(list)
    fam_ref: dict[str, str] = {}
    fam_bp_tot: collections.Counter[str] = collections.Counter()

    with open_text(arrays_path, newline="") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            fam = row["family_id"].strip()
            cov = safe_int(row["covered_bp"])
            if cov <= 0:
                continue
            fam_bp_tot[fam] += cov
            rname = (row.get("ref_name") or "").strip()
            if fam not in fam_ref or (fam_ref[fam] == "unannotated" and rname != "unannotated"):
                fam_ref[fam] = rname
            zone = row["zone"].strip()
            div = safe_float(row["mean_div"])
            if not math.isnan(div):
                zone_div_wsum[(fam, zone)] += cov * div
                zone_bp[(fam, zone)] += cov
                zone_n[(fam, zone)] += 1

            if row.get("is_placed", "").upper() != "TRUE":
                continue
            ch = row["chrom"].strip()
            if ch not in _AUTOSOMES or cov < 50_000:
                continue
            cs = safe_int(row["chrom_start"])
            ce = safe_int(row["chrom_end"])
            mid_mb = 0.5 * (cs + ce) / 1e6
            if mid_mb <= 15.0:
                prox_positions[fam].append(mid_mb)
                if not math.isnan(div):
                    prox_divs[fam].append(div)
                per_chr_fam[(row["sample"].strip(), ch)].append((fam, mid_mb))

    zones_order = ("prox_0_5Mb", "pericent_5_15Mb", "deep_15_25Mb", "mid_arm", "distal_5Mb", "unplaced")
    top_fams = [f for f, _ in fam_bp_tot.most_common(18)]

    div_rows: list[dict] = []
    for fam in top_fams:
        rec: dict[str, str] = {"family_id": fam, "ref_name": fam_ref.get(fam, "unannotated")}
        for z in zones_order:
            bp = zone_bp.get((fam, z), 0)
            rec[f"{z}_mb"] = f"{bp / 1e6:.2f}"
            rec[f"{z}_div"] = f"{zone_div_wsum[(fam, z)] / bp:.2f}" if bp > 0 else "NA"
        div_rows.append(rec)

    div_fields = ["family_id", "ref_name"]
    for z in zones_order:
        div_fields.extend([f"{z}_mb", f"{z}_div"])
    with div_out.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(fout, fieldnames=div_fields, delimiter="\t")
        w.writeheader()
        w.writerows(div_rows)

    # Compute proximal order vs C01 (if present on same autosome)
    c01_before: collections.Counter[str] = collections.Counter()
    c01_after: collections.Counter[str] = collections.Counter()
    for (s, ch), items in per_chr_fam.items():
        # Earliest major array per family on this chrom
        earliest: dict[str, float] = {}
        for fam, mid in items:
            if fam not in earliest or mid < earliest[fam]:
                earliest[fam] = mid
        if "C01" in earliest:
            c01_pos = earliest["C01"]
            for fam, pos in earliest.items():
                if fam == "C01":
                    continue
                if pos > c01_pos + 0.1:
                    c01_after[fam] += 1
                elif pos + 0.1 < c01_pos:
                    c01_before[fam] += 1

    order_rows: list[dict] = []
    for fam, pos_list in sorted(prox_positions.items(), key=lambda kv: statistics.median(kv[1])):
        if len(pos_list) < 20:
            continue
        aft = c01_after[fam]
        bef = c01_before[fam]
        tot_p = aft + bef
        order_rows.append(
            {
                "family_id": fam,
                "ref_name": fam_ref.get(fam, "unannotated"),
                "n_prox_arrays_ge50kb": len(pos_list),
                "median_mid_mb": f"{statistics.median(pos_list):.3f}",
                "q25_mid_mb": f"{statistics.quantiles(pos_list, n=4)[0]:.3f}",
                "q75_mid_mb": f"{statistics.quantiles(pos_list, n=4)[2]:.3f}",
                "median_array_div_pct": f"{statistics.median(prox_divs[fam]):.2f}" if prox_divs[fam] else "NA",
                "pct_distal_to_C01": f"{100.0 * aft / tot_p:.1f}" if tot_p >= 10 else "NA",
                "n_pairs_vs_C01": str(tot_p),
            }
        )

    with order_out.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(
            fout,
            fieldnames=[
                "family_id",
                "ref_name",
                "n_prox_arrays_ge50kb",
                "median_mid_mb",
                "q25_mid_mb",
                "q75_mid_mb",
                "median_array_div_pct",
                "pct_distal_to_C01",
                "n_pairs_vs_C01",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(order_rows)
    return div_rows, order_rows


def analyze_xy_loci(
    xy_path: Path, meta: dict[str, tuple[str, str, bool]], out_tsv: Path
) -> list[dict]:
    # Bucket X/Y de novo windows into 1 Mb coordinate bins on chrX and chrY (only Bos taurus/indicus scale or all)
    # Actually bin by (chrom, floor(mid / 1e6), status, period_bucket) or merge close bins
    bins: collections.defaultdict[tuple[str, int, str], list[dict]] = collections.defaultdict(list)
    with open_text(xy_path, newline="") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            ch = row["chrom"].strip()
            cs = safe_int(row["chrom_start"])
            ce = safe_int(row["chrom_end"])
            mid = 0.5 * (cs + ce)
            mb_bin = int(mid // 1_000_000)
            best_cat = row["best_catalog_id"].strip()
            status = row["status"].strip()
            per = safe_int(row["modal_period_bp"])
            key_tag = best_cat if status == "KNOWN_CATALOG" else f"NOVEL_{int(round(per, -2))}bp"
            bins[(ch, mb_bin, key_tag)].append(
                {
                    "sample": row["sample"].strip(),
                    "status": status,
                    "best_cat": best_cat,
                    "k15": safe_float(row["best_catalog_k15_cov"]),
                    "per": per,
                    "span": safe_int(row["span_bp"]),
                    "gc": safe_float(row["gc_pct"]),
                    "cpg": safe_float(row["cpg_oe"]),
                }
            )

    rows: list[dict] = []
    for (ch, mb_bin, tag), items in bins.items():
        samps = {x["sample"] for x in items}
        if len(samps) < 10:
            continue
        pers = sorted(x["per"] for x in items)
        spans = sorted(x["span"] / 1e3 for x in items)
        gcs = [x["gc"] for x in items if not math.isnan(x["gc"])]
        cpgs = [x["cpg"] for x in items if not math.isnan(x["cpg"])]
        k15s = [x["k15"] for x in items if not math.isnan(x["k15"])]
        lin_cnt = collections.Counter(meta.get(s, ("", "Unknown", False))[1] for s in samps)
        rows.append(
            {
                "chrom": f"chr{ch}",
                "locus_mb_bin": f"{mb_bin}–{mb_bin + 1}Mb",
                "tag": tag,
                "status": items[0]["status"],
                "n_samples": len(samps),
                "n_arrays": len(items),
                "median_period_bp": f"{statistics.median(pers):.0f}",
                "median_span_kb": f"{statistics.median(spans):.0f}",
                "max_span_kb": f"{max(spans):.0f}",
                "median_gc_pct": f"{statistics.median(gcs):.1f}" if gcs else "NA",
                "median_cpg_oe": f"{statistics.median(cpgs):.2f}" if cpgs else "NA",
                "median_best_cat_k15": f"{statistics.median(k15s):.3f}" if k15s else "NA",
                "lineages": ",".join(f"{k}:{v}" for k, v in lin_cnt.most_common()),
            }
        )

    rows.sort(key=lambda r: (-r["n_samples"], r["chrom"], r["locus_mb_bin"]))
    with out_tsv.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(
            fout,
            fieldnames=[
                "chrom",
                "locus_mb_bin",
                "tag",
                "status",
                "n_samples",
                "n_arrays",
                "median_period_bp",
                "median_span_kb",
                "max_span_kb",
                "median_gc_pct",
                "median_cpg_oe",
                "median_best_cat_k15",
                "lineages",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(rows)
    return rows


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chrom-summary", type=Path, required=True)
    p.add_argument("--unified-arrays", type=Path, required=True)
    p.add_argument("--xy-tandems", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--qc-summary", type=Path, default=None)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--privacy-mode", action=argparse.BooleanOptionalAction, default=True)
    args = p.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    meta = load_sample_meta(args.metadata, args.qc_summary)

    chrom_rows, top_fams = analyze_chrom_matrix(
        args.chrom_summary, meta, args.out_dir / "chrom_family_matrix.tsv"
    )
    div_rows, order_rows = analyze_arrays(
        args.unified_arrays,
        meta,
        args.out_dir / "divergence_by_zone.tsv",
        args.out_dir / "proximal_arm_ordering.tsv",
    )
    xy_rows = analyze_xy_loci(
        args.xy_tandems, meta, args.out_dir / "xy_novel_loci_catalog.tsv"
    )

    # Write markdown summary
    md_path = args.out_dir / "chrom_architecture_summary.md"
    with md_path.open("w", encoding="utf-8") as fout:
        fout.write("# Chromosome Architecture, p-Arm Layering & X/Y Tandem Loci\n\n")
        fout.write("## 1. Acrocentric p-Arm Physical Layering (`0–15 Mb`, Arrays >= 50 kb)\n\n")
        fout.write("| Family | Ref | N Arrays | Median Midpoint (IQR) | Median Array Div% | Distal to C01 (N Pairs) |\n")
        fout.write("|---|---|---:|---|---:|---|\n")
        for r in order_rows:
            fout.write(
                f"| `{r['family_id']}` | `{r['ref_name']}` | {r['n_prox_arrays_ge50kb']} | "
                f"{r['median_mid_mb']} Mb ({r['q25_mid_mb']}–{r['q75_mid_mb']}) | "
                f"{r['median_array_div_pct']}% | {r['pct_distal_to_C01']}% ({r['n_pairs_vs_C01']}) |\n"
            )

        fout.write("\n## 2. Divergence Gradient Across Genomic Zones (Weighted Mean Divergence %)\n\n")
        fout.write("| Family | Ref | 0–5 Mb Div% (Mb) | 5–15 Mb Div% (Mb) | 15–25 Mb Div% (Mb) | Mid-arm Div% (Mb) | Distal 5 Mb Div% |\n")
        fout.write("|---|---|---|---|---|---|---|\n")
        for r in div_rows[:14]:
            fout.write(
                f"| `{r['family_id']}` | `{r['ref_name']}` | "
                f"{r['prox_0_5Mb_div']}% ({r['prox_0_5Mb_mb']}) | "
                f"{r['pericent_5_15Mb_div']}% ({r['pericent_5_15Mb_mb']}) | "
                f"{r['deep_15_25Mb_div']}% ({r['deep_15_25Mb_mb']}) | "
                f"{r['mid_arm_div']}% ({r['mid_arm_mb']}) | "
                f"{r['distal_5Mb_div']}% |\n"
            )

        # Highlight top chromosome-enriched families (high Yanai tau across mean_kb_all_hi)
        by_fam: collections.defaultdict[str, dict[str, dict]] = collections.defaultdict(dict)
        for r in chrom_rows:
            by_fam[r["family_id"]][r["chrom"]] = r
        fout.write("\n## 3. Chromosome Specificity Matrix Highlights (High-Completeness Assemblies)\n\n")
        fout.write("| Family | Ref | Yanai tau | Top 4 Chromosomes (Mean kb, Carrier %) |\n")
        fout.write("|---|---|---:|---|\n")
        tau_items = []
        for fam, cmap in by_fam.items():
            vec = [float(cmap[ch]["mean_kb_all_hi"]) for ch in _PLACED_CHROMS if ch in cmap]
            tau = compute_yanai_tau(vec)
            top4 = sorted(
                cmap.items(), key=lambda kv: float(kv[1]["mean_kb_all_hi"]), reverse=True
            )[:4]
            top_str = "; ".join(
                f"chr{c}:{d['mean_kb_all_hi']}kb({d['carrier_pct']}%)" for c, d in top4
            )
            tau_items.append((tau, fam, top4[0][1]["ref_name"], top_str))
        for tau, fam, rname, top_str in sorted(tau_items, reverse=True):
            fout.write(f"| `{fam}` | `{rname}` | {tau:.3f} | {top_str} |\n")

        fout.write("\n## 4. Recurrent X/Y Tandem Loci (>= 10 Samples in 1 Mb Coordinate Bins)\n\n")
        fout.write("| Chrom | Locus | Tag | Status | N Samples | Period bp | Median Span | GC% / CpG |\n")
        fout.write("|---|---|---|---|---:|---:|---:|---|\n")
        for r in xy_rows[:25]:
            fout.write(
                f"| {r['chrom']} | {r['locus_mb_bin']} | `{r['tag']}` | `{r['status']}` | "
                f"{r['n_samples']} | {r['median_period_bp']} | {r['median_span_kb']} kb (max {r['max_span_kb']}) | "
                f"{r['median_gc_pct']}% / {r['median_cpg_oe']} |\n"
            )


if __name__ == "__main__":
    main()
