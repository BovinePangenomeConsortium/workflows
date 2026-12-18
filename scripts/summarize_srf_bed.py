#!/usr/bin/env python3
"""Summarize an SRF BED file by satellite family/subfamily and chromosome.

Works both on pre-existing per-sample `.srf-aln.bed` files (when `--membership`
from `cluster_srf_motifs.py` is supplied) and on unified-catalog `.bed` files
directly. Normalizes satellite coverage against exact chromosome and total
assembly lengths parsed from the assembly `.fai`.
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
import re
from compression import gzip, zstd
from dataclasses import dataclass, field
from pathlib import Path

_PLACED_CHROMS: frozenset[str] = frozenset(map(str, range(1, 30))) | {"X", "Y", "MT"}
_FAM_PREFIX_RE = re.compile(r"^(C\d+)_S\d+")
_SUBFAM_PREFIX_RE = re.compile(r"^(C\d+_S\d+)")
_LEN_SUFFIX_RE = re.compile(r"_L\d+$")

type BedKey = tuple[str, str, str, str, str, bool]


@dataclass(slots=True)
class MergedArray:
    start: int
    end: int
    covered_bp: int
    n_intervals: int
    div_wsum: float
    div_bp: int
    blocks: list[tuple[int, int]]


@dataclass(slots=True)
class KeyAgg:
    bp: int = 0
    n_int: int = 0
    div_wsum: float = 0.0
    div_bp: int = 0
    array_covs: list[int] = field(default_factory=list)
    zones: collections.Counter[str] = field(default_factory=collections.Counter)


def open_text(path: Path, *, newline: str | None = None) -> io.TextIOBase:
    with path.open("rb") as probe:
        magic = probe.read(4)
    if magic.startswith(b"\x1f\x8b"):
        return gzip.open(path, "rt", encoding="utf-8", newline=newline)
    if magic == b"\x28\xb5\x2f\xfd":
        return zstd.open(path, "rt", encoding="utf-8", newline=newline)
    return path.open("rt", encoding="utf-8", newline=newline)


def parse_chrom(contig_name: str) -> tuple[str, bool]:
    """Extract canonical chromosome label and placed flag from panSN or raw name."""
    parts = contig_name.split("#")
    suffix = parts[2] if len(parts) >= 3 else parts[-1]
    base = suffix.split(":")[0].split("[")[0]
    if base in _PLACED_CHROMS:
        return base, True
    return "unplaced", False


def parse_pansn_contig(contig_name: str, contig_len: int) -> tuple[str, bool, int, int]:
    """Extract (chrom, is_placed, chrom_offset_0based, chrom_end_coord) from panSN contig."""
    parts = contig_name.split("#")
    suffix = parts[2] if len(parts) >= 3 else parts[-1]
    base = suffix.split(":")[0].split("[")[0]
    is_placed = base in _PLACED_CHROMS
    chrom = base if is_placed else "unplaced"
    if is_placed and ":" in suffix:
        coord_part = suffix.split(":", 1)[1].split("[")[0]
        if "-" in coord_part:
            try:
                s_str, e_str = coord_part.split("-", 1)
                c_start = int(s_str)
                c_end = int(e_str)
                off = max(0, c_start - 1)
                return chrom, True, off, max(c_end, off + contig_len)
            except ValueError:
                pass
    return chrom, is_placed, 0, contig_len


def load_fai(fai_path: Path) -> tuple[int, dict[str, int], dict[str, int]]:
    """Return (assembly_bp, chrom_bp_by_chrom, chrom_span_by_chrom) from .fai index."""
    assembly_bp = 0
    chrom_bp: collections.defaultdict[str, int] = collections.defaultdict(int)
    chrom_span: collections.defaultdict[str, int] = collections.defaultdict(int)
    with open_text(fai_path) as fin:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            fields = line.split("\t")
            length = int(fields[1])
            chrom, is_placed, _, end_coord = parse_pansn_contig(fields[0], length)
            assembly_bp += length
            chrom_bp[chrom] += length
            if is_placed:
                chrom_span[chrom] = max(chrom_span[chrom], end_coord)
            else:
                chrom_span[chrom] += length
    for c, bp in chrom_bp.items():
        if chrom_span[c] < bp:
            chrom_span[c] = bp
    return assembly_bp, dict(chrom_bp), dict(chrom_span)


def load_membership(
    membership_path: Path,
) -> dict[str, tuple[str, str, str, str]]:
    """Map original_id -> (family_id, subfamily_id, catalog_id, ref_name)."""
    mapping: dict[str, tuple[str, str, str, str]] = {}
    with open_text(membership_path, newline="") as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        for row in reader:
            mapping[row["original_id"]] = (
                row["family_id"],
                row["subfamily_id"],
                row["catalog_id"],
                row["ref_name"],
            )
    return mapping


def _fallback_ids_from_catalog_id(catalog_id: str) -> tuple[str, str]:
    m_sub = _SUBFAM_PREFIX_RE.match(catalog_id)
    m_fam = _FAM_PREFIX_RE.match(catalog_id)
    if m_sub and m_fam:
        return m_fam.group(1), m_sub.group(1)
    if catalog_id.startswith(("REF_", "EXTRA_")):
        stripped = _LEN_SUFFIX_RE.sub("", catalog_id)
        return stripped, stripped
    return catalog_id, catalog_id


def load_catalog_meta(catalog_fa_path: Path) -> dict[str, tuple[str, str, str]]:
    """Extract catalog_id -> (family_id, subfamily_id, ref_name) from catalog FASTA."""
    meta_map: dict[str, tuple[str, str, str]] = {}
    with open_text(catalog_fa_path) as fin:
        for line in fin:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split()
            cid = parts[0]
            fam: str | None = None
            subfam: str | None = None
            ref_name = "unannotated"
            for tok in parts[1:]:
                if tok.startswith("family="):
                    fam = tok.removeprefix("family=")
                elif tok.startswith("subfamily="):
                    subfam = tok.removeprefix("subfamily=")
                elif tok.startswith("ref="):
                    ref_name = tok.removeprefix("ref=").split("(")[0]
            def_fam, def_sub = _fallback_ids_from_catalog_id(cid)
            if fam is None:
                fam = def_fam
            if subfam is None:
                m_sub = _SUBFAM_PREFIX_RE.match(cid)
                subfam = m_sub.group(1) if m_sub else (fam if fam == def_sub else fam)
            meta_map[cid] = (fam, subfam, ref_name)
    return meta_map


def extract_bed_div(fields: list[str], interval_len: int) -> float | None:
    """Extract numeric divergence from srfutils.js paf2bed extra columns if present."""
    if len(fields) <= 4:
        return None
    candidates: list[tuple[int, float]] = []
    for idx in range(4, len(fields)):
        val_str = fields[idx]
        if val_str in ("+", "-", ".", "NA", "NaN"):
            continue
        try:
            val = float(val_str)
        except ValueError:
            continue
        candidates.append((idx, val))
    if not candidates:
        return None
    # If col 4 is an integer equal to interval_len and col 5 is a float, prefer col 5
    if (
        len(candidates) >= 2
        and candidates[0][0] == 4
        and abs(candidates[0][1] - interval_len) < 1e-6
    ):
        return candidates[1][1]
    return candidates[0][1]


def calc_n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    sorted_lens = sorted(lengths, reverse=True)
    half = sum(sorted_lens) / 2.0
    acc = 0
    for val in sorted_lens:
        acc += val
        if acc >= half:
            return val
    return sorted_lens[-1]


def merge_contig_intervals(
    raw_intervals: list[tuple[int, int, float | None]],
    merge_gap: int,
) -> list[MergedArray]:
    """Sort and merge intervals on one contig into `MergedArray` records."""
    raw_sorted = sorted(raw_intervals, key=lambda x: (x[0], x[1]))
    # First compute non-overlapping gap=0 blocks for exact covered_bp & zone overlap
    blocks: list[tuple[int, int]] = []
    for s, e, _ in raw_sorted:
        if blocks and s <= blocks[-1][1]:
            if e > blocks[-1][1]:
                blocks[-1] = (blocks[-1][0], e)
        else:
            blocks.append((s, e))

    arrays: list[MergedArray] = []
    cur_s = raw_sorted[0][0]
    cur_e = raw_sorted[0][1]
    cur_cnt = 1
    first_len = raw_sorted[0][1] - raw_sorted[0][0]
    cur_div_wsum = (
        raw_sorted[0][2] * first_len if raw_sorted[0][2] is not None else 0.0
    )
    cur_div_bp = first_len if raw_sorted[0][2] is not None else 0

    raw_groups: list[tuple[int, int, int, float, int]] = []
    for s, e, div in raw_sorted[1:]:
        ln = e - s
        if s <= cur_e + merge_gap:
            if e > cur_e:
                cur_e = e
            cur_cnt += 1
            if div is not None:
                cur_div_wsum += div * ln
                cur_div_bp += ln
        else:
            raw_groups.append((cur_s, cur_e, cur_cnt, cur_div_wsum, cur_div_bp))
            cur_s, cur_e, cur_cnt = s, e, 1
            cur_div_wsum = div * ln if div is not None else 0.0
            cur_div_bp = ln if div is not None else 0
    raw_groups.append((cur_s, cur_e, cur_cnt, cur_div_wsum, cur_div_bp))

    b_idx = 0
    for gs, ge, cnt, dw, dbp in raw_groups:
        grp_blocks: list[tuple[int, int]] = []
        cov = 0
        while b_idx < len(blocks) and blocks[b_idx][1] <= ge and blocks[b_idx][0] >= gs:
            bs, be = blocks[b_idx]
            grp_blocks.append((bs, be))
            cov += be - bs
            b_idx += 1
        arrays.append(
            MergedArray(
                start=gs,
                end=ge,
                covered_bp=cov,
                n_intervals=cnt,
                div_wsum=dw,
                div_bp=dbp,
                blocks=grp_blocks,
            )
        )
    return arrays


def zone_bounds(
    c_span: int, prox_bp: int, pericent_bp: int, deep_pericent_bp: int
) -> list[tuple[str, int, int]]:
    """Build mutually exclusive partition of [0, c_span) across 5 chromosome zones."""
    b1 = min(prox_bp, c_span)
    b2 = max(b1, min(pericent_bp, c_span))
    b3 = max(b2, min(deep_pericent_bp, c_span))
    b4 = max(b3, c_span - prox_bp)
    return [
        ("prox_0_5Mb", 0, b1),
        ("pericent_5_15Mb", b1, b2),
        ("deep_15_25Mb", b2, b3),
        ("mid_arm", b3, b4),
        ("distal_5Mb", b4, c_span),
    ]


def _chrom_sort_key(item: tuple[BedKey, KeyAgg]) -> tuple[str, str, int, str]:
    fam, subfam, cid, _, chrom, _ = item[0]
    if chrom.isdigit():
        c_ord = (0, int(chrom))
    else:
        match chrom:
            case "X":
                c_ord = (1, 0)
            case "Y":
                c_ord = (1, 1)
            case "MT":
                c_ord = (1, 2)
            case _:
                c_ord = (2, 0)
    return (fam, subfam, c_ord[0] * 100 + c_ord[1], cid)


def summarize_bed(
    bed_path: Path,
    fai_path: Path,
    sample: str,
    output_path: Path,
    membership_path: Path | None = None,
    catalog_fa_path: Path | None = None,
    merge_gap: int = 10000,
    min_array_bp: int = 50000,
    proximal_bp: int = 5000000,
    pericent_bp: int = 15000000,
    deep_pericent_bp: int = 25000000,
    arrays_output_path: Path | None = None,
    min_array_report_bp: int = 10000,
) -> None:
    assembly_bp, chrom_bp_map, chrom_span_map = load_fai(fai_path)
    membership = load_membership(membership_path) if membership_path else {}
    catalog_meta = load_catalog_meta(catalog_fa_path) if catalog_fa_path else {}

    # Collect intervals per (key, ctg) so contig arrays can be merged cleanly
    ctg_intervals: collections.defaultdict[
        tuple[BedKey, str], list[tuple[int, int, float | None]]
    ] = collections.defaultdict(list)
    ctg_len_map: dict[str, int] = {}
    ctg_offset_map: dict[str, int] = {}

    with open_text(bed_path) as fin:
        for line in fin:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            ctg = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            motif_id = fields[3]
            length = end - start
            if length <= 0:
                continue

            if len(fields) >= 6:
                try:
                    clen = int(fields[5])
                except ValueError:
                    clen = end
            else:
                clen = end

            chrom, is_placed, offset, end_coord = parse_pansn_contig(ctg, clen)
            if ctg not in ctg_len_map or clen > ctg_len_map[ctg]:
                ctg_len_map[ctg] = clen
            ctg_offset_map[ctg] = offset
            if is_placed:
                chrom_span_map[chrom] = max(chrom_span_map.get(chrom, 0), end_coord)

            if motif_id in membership:
                family_id, subfamily_id, catalog_id, ref_name = membership[motif_id]
            elif motif_id in catalog_meta:
                catalog_id = motif_id
                family_id, subfamily_id, ref_name = catalog_meta[motif_id]
            else:
                catalog_id = motif_id
                family_id, subfamily_id = _fallback_ids_from_catalog_id(motif_id)
                ref_name = "unannotated"

            div = extract_bed_div(fields, length)
            key: BedKey = (family_id, subfamily_id, catalog_id, ref_name, chrom, is_placed)
            ctg_intervals[(key, ctg)].append((start, end, div))

    agg: collections.defaultdict[BedKey, KeyAgg] = collections.defaultdict(KeyAgg)
    array_rows: list[tuple[tuple[str, str, str, int], list[str]]] = []

    for (key, ctg), raw_ivs in ctg_intervals.items():
        family_id, subfamily_id, catalog_id, ref_name, chrom, is_placed = key
        offset = ctg_offset_map[ctg]
        c_span = chrom_span_map.get(chrom, ctg_len_map[ctg])
        merged = merge_contig_intervals(raw_ivs, merge_gap)

        entry = agg[key]
        for arr in merged:
            entry.bp += arr.covered_bp
            entry.n_int += arr.n_intervals
            entry.div_wsum += arr.div_wsum
            entry.div_bp += arr.div_bp
            entry.array_covs.append(arr.covered_bp)

            arr_zone = "unplaced"
            if is_placed:
                eff_span = max(c_span, offset + arr.end)
                zdefs = zone_bounds(eff_span, proximal_bp, pericent_bp, deep_pericent_bp)
                arr_zone_bp: collections.Counter[str] = collections.Counter()
                for bs, be in arr.blocks:
                    gs = offset + bs
                    ge = offset + be
                    for zname, za, zb in zdefs:
                        if zb <= gs or za >= ge:
                            continue
                        ov = min(ge, zb) - max(gs, za)
                        if ov > 0:
                            entry.zones[zname] += ov
                            arr_zone_bp[zname] += ov
                if arr_zone_bp:
                    arr_zone = arr_zone_bp.most_common(1)[0][0]
            else:
                eff_span = ctg_len_map[ctg]

            if arrays_output_path and arr.covered_bp >= min_array_report_bp:
                chr_s = offset + arr.start if is_placed else arr.start
                chr_e = offset + arr.end if is_placed else arr.end
                mean_d = f"{arr.div_wsum / arr.div_bp:.6f}" if arr.div_bp > 0 else "-1"
                array_rows.append(
                    (
                        (family_id, subfamily_id, chrom, -arr.covered_bp),
                        [
                            sample,
                            family_id,
                            subfamily_id,
                            catalog_id,
                            ref_name,
                            ctg,
                            chrom,
                            "TRUE" if is_placed else "FALSE",
                            str(arr.start),
                            str(arr.end),
                            str(chr_s),
                            str(chr_e),
                            str(eff_span),
                            str(arr.end - arr.start),
                            str(arr.covered_bp),
                            str(arr.n_intervals),
                            mean_d,
                            arr_zone,
                        ],
                    )
                )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(
            [
                "sample",
                "family_id",
                "subfamily_id",
                "catalog_id",
                "ref_name",
                "chrom",
                "is_placed",
                "bp",
                "n_intervals",
                "weighted_mean_div",
                "chrom_bp",
                "assembly_bp",
                "chrom_frac",
                "genome_frac",
                "n_arrays",
                "max_array_bp",
                "n50_array_bp",
                "bp_ge_min_array",
                "frac_bp_ge_min_array",
                "frac_prox_0_5Mb",
                "frac_pericent_5_15Mb",
                "frac_deep_15_25Mb",
                "frac_distal_5Mb",
                "frac_mid_arm",
            ]
        )
        for key, st in sorted(agg.items(), key=_chrom_sort_key):
            family_id, subfamily_id, catalog_id, ref_name, chrom, is_placed = key
            bp = st.bp
            covs = st.array_covs
            zones = st.zones

            mean_div = f"{st.div_wsum / st.div_bp:.6f}" if st.div_bp > 0 else "-1"
            c_bp = chrom_bp_map.get(chrom, 0)
            c_frac = f"{bp / c_bp:.8f}" if c_bp > 0 else "0"
            g_frac = f"{bp / assembly_bp:.8f}" if assembly_bp > 0 else "0"

            n_arrays = len(covs)
            max_arr = max(covs) if covs else 0
            n50_arr = calc_n50(covs)
            bp_ge_min = sum(x for x in covs if x >= min_array_bp)
            frac_ge_min = f"{bp_ge_min / bp:.6f}" if bp > 0 else "0"

            if is_placed and bp > 0:
                f_prox = f"{zones['prox_0_5Mb'] / bp:.6f}"
                f_peri = f"{zones['pericent_5_15Mb'] / bp:.6f}"
                f_deep = f"{zones['deep_15_25Mb'] / bp:.6f}"
                f_dist = f"{zones['distal_5Mb'] / bp:.6f}"
                f_mid = f"{zones['mid_arm'] / bp:.6f}"
            else:
                f_prox = f_peri = f_deep = f_dist = f_mid = "0"

            writer.writerow(
                [
                    sample,
                    family_id,
                    subfamily_id,
                    catalog_id,
                    ref_name,
                    chrom,
                    "TRUE" if is_placed else "FALSE",
                    str(bp),
                    str(st.n_int),
                    mean_div,
                    str(c_bp),
                    str(assembly_bp),
                    c_frac,
                    g_frac,
                    str(n_arrays),
                    str(max_arr),
                    str(n50_arr),
                    str(bp_ge_min),
                    frac_ge_min,
                    f_prox,
                    f_peri,
                    f_deep,
                    f_dist,
                    f_mid,
                ]
            )

    if arrays_output_path:
        array_rows.sort(key=lambda x: x[0])
        arrays_output_path.parent.mkdir(parents=True, exist_ok=True)
        with arrays_output_path.open("w", encoding="utf-8", newline="") as fout:
            writer = csv.writer(fout, delimiter="\t")
            writer.writerow(
                [
                    "sample",
                    "family_id",
                    "subfamily_id",
                    "catalog_id",
                    "ref_name",
                    "contig",
                    "chrom",
                    "is_placed",
                    "contig_start",
                    "contig_end",
                    "chrom_start",
                    "chrom_end",
                    "chrom_span_bp",
                    "span_bp",
                    "covered_bp",
                    "n_intervals",
                    "mean_div",
                    "zone",
                ]
            )
            writer.writerows(row for _, row in array_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bed", type=Path, required=True, help="Input .srf-aln.bed file")
    parser.add_argument("--fai", type=Path, required=True, help="Input assembly .fai index")
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--output", type=Path, required=True, help="Output TSV file")
    parser.add_argument(
        "--membership",
        type=Path,
        help="Optional <graph>.membership.tsv to map per-sample motif IDs to canonical families",
    )
    parser.add_argument(
        "--catalog",
        type=Path,
        help="Optional <graph>.catalog.fa to annotate family/subfamily/ref_name when --membership is not used",
    )
    parser.add_argument(
        "--merge-gap",
        type=int,
        default=10000,
        help="Max gap (bp) to merge adjacent BED hits on the same contig into one array",
    )
    parser.add_argument(
        "--min-array-bp",
        type=int,
        default=50000,
        help="Minimum covered_bp threshold for contiguous array summary stats",
    )
    parser.add_argument(
        "--proximal-bp",
        type=int,
        default=5000000,
        help="Chromosome-end window size (bp) for proximal and distal end zones",
    )
    parser.add_argument(
        "--pericent-bp",
        type=int,
        default=15000000,
        help="Outer pericentromeric boundary (bp from 0) on placed chromosomes",
    )
    parser.add_argument(
        "--deep-pericent-bp",
        type=int,
        default=25000000,
        help="Deep pericentromeric boundary (bp from 0) on placed chromosomes",
    )
    parser.add_argument(
        "--arrays-output",
        type=Path,
        help="Optional TSV file of individual merged arrays (>= --min-array-report-bp)",
    )
    parser.add_argument(
        "--min-array-report-bp",
        type=int,
        default=10000,
        help="Minimum covered_bp to emit an individual array to --arrays-output",
    )
    args = parser.parse_args()
    summarize_bed(
        bed_path=args.bed,
        fai_path=args.fai,
        sample=args.sample,
        output_path=args.output,
        membership_path=args.membership,
        catalog_fa_path=args.catalog,
        merge_gap=args.merge_gap,
        min_array_bp=args.min_array_bp,
        proximal_bp=args.proximal_bp,
        pericent_bp=args.pericent_bp,
        deep_pericent_bp=args.deep_pericent_bp,
        arrays_output_path=args.arrays_output,
        min_array_report_bp=args.min_array_report_bp,
    )


if __name__ == "__main__":
    main()
