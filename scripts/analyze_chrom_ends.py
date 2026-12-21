#!/usr/bin/env python3
"""Scan chromosome ends for telomeres, ITS, satellite polarity, and multi-satellite 1bp alleles.

Performs a single streaming pass over an assembly FASTA (.fa, .fa.gz, or .fa.zst)
and optional unified-catalog `.paf` alignments to emit:
  1. `--out-ends`: Per-chromosome T2T telomere status (`T2T_COMPLETE`, `P_TELO_ONLY`,
     `Q_TELO_ONLY`, `NO_TELO`), telomere span, subtelomeric GC/CpG, and p-telomere to
     first-satellite gap distance.
  2. `--out-its`: Interstitial telomeric sequence (ITS) arrays (>100 kb from chromosome ends).
  3. `--out-polarity`: Per-(chromosome, family) satellite strand-switch / inversion rates.
  4. `--out-alleles`: Direct assembly 1bp allele & spacing genotyping for SAT1.711a
     (1413 vs 1414 bp) and SAT1.723/SATII (686 vs 685 bp).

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
from collections.abc import Iterator
from compression import gzip, zstd
from dataclasses import dataclass, field
from pathlib import Path

_PLACED_CHROMS: frozenset[str] = frozenset(map(str, range(1, 30))) | {"X", "Y", "MT"}
_FAM_PREFIX_RE = re.compile(r"^(C\d+)_S\d+|^(REF_SAT_[^_]+(?:_[^_]+)*?)_L\d+|^(EXTRA_[^_]+)_L\d+")
_TELO_SEED_RE = re.compile(r"TTAGGGTTAGGG|CCCTAACCCTAA")

_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
_BASES = ("A", "C", "G", "T")
_SAT711_FWD_PRE = "CATGCACTGATC"
_SAT711_FWD_SUF = "TGTGCCGGGAGC"
_SAT711_REV_PRE = "GCTCCCGGCACA"
_SAT711_REV_SUF = "GATCAGTGCATG"

_SAT723_FWD_CORE = "GGGCTCCAAACCTGGGACCAAAGT"
_SAT723_FWD_HEAD = "TTCCGGGCAT"
_SAT723_FWD_TAIL = "CTGCCCGG"
_SAT723_REV_CORE = "ACTTTGGTCCCAGGTTTGGAGCCC"
_SAT723_REV_HEAD = "CCGGGCAG"
_SAT723_REV_TAIL = "ATGCCCGGAA"


def _scan_sat711a(seq: str) -> list[tuple[int, str]]:
    """Find SAT1.711a 1413_A vs 1414_C anchor hits via C-level str.find()."""
    hits: list[tuple[int, str]] = []
    n = len(seq)
    for pre, suf, rev in (
        (_SAT711_FWD_PRE, _SAT711_FWD_SUF, False),
        (_SAT711_REV_PRE, _SAT711_REV_SUF, True),
    ):
        lp = len(pre)
        ls = len(suf)
        find = seq.find
        starts_with = seq.startswith
        idx = find(pre)
        while idx != -1:
            apos = idx + lp
            if apos + 1 + ls <= n:
                b = seq[apos]
                if b in _BASES and starts_with(suf, apos + 1):
                    allele = _COMP[b] if rev else b
                    state = "1413_A" if allele == "A" else ("1414_C" if allele == "C" else f"other_{allele}")
                    hits.append((idx, state))
            idx = find(pre, idx + 1)
    if len(hits) > 1:
        hits.sort()
    return hits


def _scan_sat723(seq: str) -> list[tuple[int, str]]:
    """Find SAT1.723/SATII multi-allele anchor hits via C-level str.find()."""
    hits: list[tuple[int, str]] = []
    n = len(seq)
    find = seq.find
    starts_with = seq.startswith

    lfc = len(_SAT723_FWD_CORE)
    lfh = len(_SAT723_FWD_HEAD)
    lft = len(_SAT723_FWD_TAIL)
    idx = find(_SAT723_FWD_CORE)
    while idx != -1:
        hpos = idx - lfh - 1
        if hpos >= 0 and starts_with(_SAT723_FWD_HEAD, hpos):
            b644 = seq[idx - 1]
            if b644 in _BASES:
                p = idx + lfc
                na = 0
                while na < 3 and p + na < n and seq[p + na] == "A":
                    na += 1
                if na >= 1 and p + na + lft <= n and starts_with(_SAT723_FWD_TAIL, p + na):
                    if b644 == "T" and na == 2:
                        state = "686_T_2A"
                    elif b644 == "A" and na == 1:
                        state = "685_A_1A"
                    elif b644 == "T" and na == 1:
                        state = "685_T_1A"
                    else:
                        state = f"other_{b644}_{na}A"
                    hits.append((hpos, state))
        idx = find(_SAT723_FWD_CORE, idx + 1)

    lrc = len(_SAT723_REV_CORE)
    lrh = len(_SAT723_REV_HEAD)
    lrt = len(_SAT723_REV_TAIL)
    idx = find(_SAT723_REV_CORE)
    while idx != -1:
        apos = idx + lrc
        if apos + 1 + lrt <= n and starts_with(_SAT723_REV_TAIL, apos + 1):
            rc_b = seq[apos]
            if rc_b in _BASES:
                nt = 0
                while nt < 3 and idx - 1 - nt >= 0 and seq[idx - 1 - nt] == "T":
                    nt += 1
                hpos = idx - nt - lrh
                if nt >= 1 and hpos >= 0 and starts_with(_SAT723_REV_HEAD, hpos):
                    b644 = _COMP[rc_b]
                    if b644 == "T" and nt == 2:
                        state = "686_T_2A"
                    elif b644 == "A" and nt == 1:
                        state = "685_A_1A"
                    elif b644 == "T" and nt == 1:
                        state = "685_T_1A"
                    else:
                        state = f"other_{b644}_{nt}A"
                    hits.append((hpos, state))
        idx = find(_SAT723_REV_CORE, idx + 1)

    if len(hits) > 1:
        hits.sort()
    return hits


@dataclass(slots=True)
class AlleleStats:
    counts: collections.Counter[str] = field(default_factory=collections.Counter)
    trans_same: int = 0
    trans_mixed: int = 0
    spacings: collections.Counter[int] = field(default_factory=collections.Counter)
    prev_state: str | None = None
    prev_pos: int | None = None


def open_text(path: Path, *, newline: str | None = None) -> io.TextIOBase:
    with path.open("rb") as probe:
        magic = probe.read(4)
    if magic.startswith(b"\x1f\x8b"):
        return gzip.open(path, "rt", encoding="utf-8", newline=newline)
    if magic == b"\x28\xb5\x2f\xfd":
        return zstd.open(path, "rt", encoding="utf-8", newline=newline)
    return path.open("rt", encoding="utf-8", newline=newline)


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    hdr: str | None = None
    chunks: list[str] = []
    with open_text(path) as fin:
        for line in fin:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(chunks).upper()
                hdr = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
        if hdr is not None:
            yield hdr, "".join(chunks).upper()


def parse_pansn(hdr: str) -> tuple[str, bool, int]:
    """Return (chrom, is_placed, offset_0based)."""
    if "#" in hdr:
        parts = hdr.split("#", 2)
        chrom_part = parts[2] if len(parts) == 3 else hdr
        if ":" in chrom_part:
            ch_raw, coords = chrom_part.split(":", 1)
            ch = ch_raw.removeprefix("chr")
            offset = 0
            if "-" in coords:
                s_str = coords.split("-", 1)[0]
                if s_str.isdigit():
                    offset = max(0, int(s_str) - 1)
            return ch, ch in _PLACED_CHROMS, offset
        ch = chrom_part.removeprefix("chr")
        return ch, ch in _PLACED_CHROMS, 0
    return hdr, False, 0


def calc_gc_cpg(seq: str) -> tuple[float, float]:
    n = len(seq)
    if n == 0:
        return 0.0, 0.0
    c_cnt = seq.count("C")
    g_cnt = seq.count("G")
    gc = 100.0 * (c_cnt + g_cnt) / n
    if c_cnt == 0 or g_cnt == 0:
        return gc, 0.0
    cg = seq.count("CG")
    cpg_oe = (cg / n) / ((c_cnt / n) * (g_cnt / n))
    return gc, cpg_oe


def find_telomere_blocks(
    subseq: str, merge_gap: int = 500, min_hex_bp: int = 240, min_density: float = 0.45
) -> list[tuple[int, int, int, str]]:
    """Find merged (TTAGGG|CCCTAA) blocks returning (start, end, hex_bp, dom_motif)."""
    n = len(subseq)
    if n < 12:
        return []
    raw_hits: list[tuple[int, int]] = []
    for seed in ("TTAGGGTTAGGG", "CCCTAACCCTAA"):
        pos = subseq.find(seed)
        while pos != -1:
            raw_hits.append((pos, pos + 12))
            pos = subseq.find(seed, pos + 6)
    if not raw_hits:
        return []
    raw_hits.sort()
    spans: list[tuple[int, int]] = []
    cs, ce = raw_hits[0]
    for s, e in raw_hits[1:]:
        if s <= ce + merge_gap:
            ce = max(ce, e)
        else:
            spans.append((cs, ce))
            cs, ce = s, e
    spans.append((cs, ce))

    merged: list[tuple[int, int, int, str]] = []
    for cs, ce in spans:
        seg = subseq[cs:ce]
        t_bp = seg.count("TTAGGG") * 6
        c_bp = seg.count("CCCTAA") * 6
        hex_bp = t_bp + c_bp
        span = ce - cs
        if hex_bp >= min_hex_bp and (hex_bp / max(1, span)) >= min_density:
            merged.append((cs, ce, hex_bp, "TTAGGG" if t_bp >= c_bp else "CCCTAA"))
    return merged


def parse_paf(
    paf_path: Path, catalog_map: dict[str, str], min_aln_bp: int = 1000
) -> tuple[dict[str, tuple[int, str, int]], list[tuple]]:
    """Parse PAF via global non-overlapping sweep returning (earliest_sat, polarity_summary)."""
    earliest: dict[str, tuple[int, str, int]] = {}  # chrom -> (start, fam, cov_bp)
    cands_by_chr: collections.defaultdict[
        str, list[tuple[int, int, int, int, str, str]]
    ] = collections.defaultdict(list)

    with open_text(paf_path) as fin:
        for line in fin:
            if not line.strip():
                continue
            toks = line.split("\t", 11)
            if len(toks) < 11:
                continue
            qname = toks[0]
            qstart = int(toks[2])
            qend = int(toks[3])
            strand = toks[4]
            tname = toks[5]
            aln_bp = qend - qstart
            if aln_bp < min_aln_bp:
                continue
            try:
                nmatch = int(toks[9])
            except ValueError:
                nmatch = aln_bp
            ch, is_placed, off = parse_pansn(qname)
            if not is_placed or ch == "MT":
                continue
            gstart = off + qstart
            gend = off + qend
            fam = catalog_map.get(tname)
            if fam is None:
                m = _FAM_PREFIX_RE.match(tname)
                if m:
                    fam = next(g for g in m.groups() if g is not None)
                else:
                    fam = tname
            cands_by_chr[ch].append((nmatch, aln_bp, gstart, gend, strand, fam))

    bucket_bp = 100_000
    by_chr_fam: collections.defaultdict[
        tuple[str, str], list[tuple[int, int, str]]
    ] = collections.defaultdict(list)

    for ch, cands in cands_by_chr.items():
        # Highest-scoring non-overlapping primary blocks win per chromosome
        cands.sort(key=lambda t: (-t[0], -t[1], t[2]))
        buckets: collections.defaultdict[int, list[tuple[int, int]]] = collections.defaultdict(list)
        accepted: list[tuple[int, int, str, str]] = []
        for _, aln_bp, s, e, st, fam in cands:
            b0, b1 = s // bucket_bp, (e - 1) // bucket_bp
            seen: set[tuple[int, int]] = set()
            ov_bp = 0
            for bk in range(b0, b1 + 1):
                for a_s, a_e in buckets.get(bk, ()):
                    if (a_s, a_e) in seen:
                        continue
                    seen.add((a_s, a_e))
                    lo = s if s > a_s else a_s
                    hi = e if e < a_e else a_e
                    if hi > lo:
                        ov_bp += hi - lo
            if ov_bp <= 0.20 * aln_bp:
                for bk in range(b0, b1 + 1):
                    buckets[bk].append((s, e))
                accepted.append((s, e, st, fam))
        if not accepted:
            continue
        accepted.sort(key=lambda t: t[0])
        # Find earliest >=5 kb tandem cluster (gap <= 10 kb) so lone 1 kb hits don't shadow centromere start
        cl_s, cl_e, cl_cov, cl_fam = accepted[0][0], accepted[0][1], accepted[0][1] - accepted[0][0], accepted[0][3]
        chosen_earliest: tuple[int, str, int] | None = None
        for s, e, _, fam in accepted[1:]:
            if s <= cl_e + 10_000:
                if e > cl_e:
                    cl_e = e
                cl_cov += e - s
            else:
                if cl_cov >= 5000:
                    chosen_earliest = (cl_s, cl_fam, cl_cov)
                    break
                cl_s, cl_e, cl_cov, cl_fam = s, e, e - s, fam
        if chosen_earliest is None and cl_cov >= 5000:
            chosen_earliest = (cl_s, cl_fam, cl_cov)
        if chosen_earliest is None:
            chosen_earliest = (accepted[0][0], accepted[0][3], accepted[0][1] - accepted[0][0])
        earliest[ch] = chosen_earliest
        for s, e, st, fam in accepted:
            by_chr_fam[(ch, fam)].append((s, e, st))

    pol_summary: list[tuple] = []
    for (ch, fam), ivs in by_chr_fam.items():
        ivs.sort()
        tot_bp = sum(e - s for s, e, _ in ivs)
        if tot_bp < 50_000:
            continue
        switches = sum(
            1 for idx in range(len(ivs) - 1) if ivs[idx][2] != ivs[idx + 1][2]
        )
        plus_bp = sum(e - s for s, e, st in ivs if st == "+")
        pol_summary.append(
            (
                ch,
                fam,
                len(ivs),
                tot_bp,
                switches,
                switches / max(0.01, tot_bp / 1e6),
                plus_bp / tot_bp,
            )
        )
    return earliest, pol_summary


def load_catalog_family_map(catalog_path: Path | None) -> dict[str, str]:
    if not catalog_path or not catalog_path.exists():
        return {}
    out: dict[str, str] = {}
    with open_text(catalog_path) as fin:
        for line in fin:
            if not line.startswith(">"):
                continue
            toks = line[1:].strip().split()
            cid = toks[0]
            fam = cid
            for t in toks[1:]:
                if t.startswith("family="):
                    fam = t.split("=", 1)[1]
                    break
            out[cid] = fam
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--paf", type=Path, default=None)
    p.add_argument("--catalog", type=Path, default=None)
    p.add_argument("--out-ends", type=Path, required=True)
    p.add_argument("--out-its", type=Path, required=True)
    p.add_argument("--out-polarity", type=Path, required=True)
    p.add_argument("--out-alleles", type=Path, required=True)
    p.add_argument("--telo-window", type=int, default=50000)
    p.add_argument("--min-telo-bp", type=int, default=300)
    p.add_argument("--min-its-bp", type=int, default=180)
    args = p.parse_args()

    for path_out in (args.out_ends, args.out_its, args.out_polarity, args.out_alleles):
        path_out.parent.mkdir(parents=True, exist_ok=True)

    cat_map = load_catalog_family_map(args.catalog)
    earliest_sat, pol_summary = (
        parse_paf(args.paf, cat_map) if (args.paf and args.paf.exists()) else ({}, [])
    )

    chrom_contigs: collections.defaultdict[str, list[dict]] = collections.defaultdict(list)
    its_rows: list[list[str]] = []
    sat711_by_chr: collections.defaultdict[str, AlleleStats] = collections.defaultdict(AlleleStats)
    sat723_by_chr: collections.defaultdict[str, AlleleStats] = collections.defaultdict(AlleleStats)

    for hdr, seq in iter_fasta(args.fasta):
        n_bp = len(seq)
        ch, is_placed, off = parse_pansn(hdr)
        if ch == "MT":
            continue

        # 1. Terminal telomeres
        win = min(args.telo_window, n_bp)
        p_blocks = find_telomere_blocks(seq[:win], min_hex_bp=args.min_telo_bp)
        q_blocks = find_telomere_blocks(seq[max(0, n_bp - win) :], min_hex_bp=args.min_telo_bp)
        p_telo_bp = sum(b[2] for b in p_blocks) if p_blocks else 0
        p_telo_end = max(b[1] for b in p_blocks) if p_blocks else 0
        p_motif = p_blocks[0][3] if p_blocks else "NA"
        q_telo_bp = sum(b[2] for b in q_blocks) if q_blocks else 0
        q_telo_start = (max(0, n_bp - win) + min(b[0] for b in q_blocks)) if q_blocks else n_bp
        q_motif = q_blocks[-1][3] if q_blocks else "NA"

        sub_start = min(n_bp, p_telo_end)
        sub_end = min(n_bp, sub_start + 20_000)
        sub_gc, sub_cpg = calc_gc_cpg(seq[sub_start:sub_end])

        if is_placed:
            chrom_contigs[ch].append(
                {
                    "contig": hdr,
                    "start": off,
                    "end": off + n_bp,
                    "len": n_bp,
                    "p_telo_bp": p_telo_bp,
                    "p_telo_end": off + p_telo_end,
                    "p_motif": p_motif,
                    "q_telo_bp": q_telo_bp,
                    "q_telo_start": off + q_telo_start,
                    "q_motif": q_motif,
                    "sub_gc": sub_gc,
                    "sub_cpg": sub_cpg,
                }
            )

        # 2. Interstitial telomeric sequences (>100 kb from both ends of contig)
        if n_bp >= 300_000:
            margin = 100_000
            mid_seq = seq[margin : n_bp - margin]
            for is0, ie0, ihbp, imotif in find_telomere_blocks(
                mid_seq, merge_gap=200, min_hex_bp=args.min_its_bp, min_density=0.40
            ):
                gs = off + margin + is0
                ge = off + margin + ie0
                near_fam = earliest_sat[ch][1] if ch in earliest_sat else "NA"
                its_rows.append(
                    [
                        args.sample,
                        ch,
                        "TRUE" if is_placed else "FALSE",
                        hdr,
                        str(gs),
                        str(ge),
                        str(ge - gs),
                        str(ihbp),
                        f"{ihbp / max(1, ge - gs):.3f}",
                        imotif,
                        near_fam,
                    ]
                )

        # 3. Direct multi-satellite 1bp allele scan (SAT1.711a & SAT1.723/SATII)
        st3 = sat711_by_chr[ch if is_placed else "unplaced"]
        for mstart, state in _scan_sat711a(seq):
            st3.counts[state] += 1
            if is_placed:
                pos = off + mstart
                if st3.prev_state in ("1413_A", "1414_C") and state in ("1413_A", "1414_C"):
                    if st3.prev_pos is not None and 1300 <= (pos - st3.prev_pos) <= 1550:
                        if st3.prev_state == state:
                            st3.trans_same += 1
                        else:
                            st3.trans_mixed += 1
                        if state == st3.prev_state:
                            st3.spacings[pos - st3.prev_pos] += 1
                st3.prev_state = state
                st3.prev_pos = pos
        st3.prev_state = None
        st3.prev_pos = None

        st5 = sat723_by_chr[ch if is_placed else "unplaced"]
        for mstart, state in _scan_sat723(seq):
            st5.counts[state] += 1
            if is_placed:
                pos = off + mstart
                if st5.prev_state is not None and st5.prev_pos is not None and 620 <= (pos - st5.prev_pos) <= 760:
                    if st5.prev_state == state:
                        st5.trans_same += 1
                        st5.spacings[pos - st5.prev_pos] += 1
                    else:
                        st5.trans_mixed += 1
                st5.prev_state = state
                st5.prev_pos = pos
        st5.prev_state = None
        st5.prev_pos = None

    # Emit --out-ends (aggregated per placed chromosome)
    chrom_order = [str(i) for i in range(1, 30)] + ["X", "Y"]
    with args.out_ends.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "sample",
                "chrom",
                "n_contigs",
                "chrom_span_bp",
                "p_telo_bp",
                "p_telo_motif",
                "q_telo_bp",
                "q_telo_motif",
                "end_status",
                "is_gapless_t2t",
                "p_subtelo_gc_pct",
                "p_subtelo_cpg_oe",
                "first_sat_family",
                "first_sat_start_bp",
                "p_telo_to_sat_gap_bp",
            ]
        )
        for ch in chrom_order:
            ctgs = chrom_contigs.get(ch)
            if not ctgs:
                continue
            ctgs.sort(key=lambda d: (d["start"], -d["len"]))
            p_ctg = ctgs[0]
            q_ctg = max(ctgs, key=lambda d: d["end"])
            span_bp = q_ctg["end"] - p_ctg["start"]
            has_p = p_ctg["p_telo_bp"] >= args.min_telo_bp and p_ctg["start"] <= 50_000
            has_q = q_ctg["q_telo_bp"] >= args.min_telo_bp
            if has_p and has_q:
                estatus = "T2T_COMPLETE"
            elif has_p:
                estatus = "P_TELO_ONLY"
            elif has_q:
                estatus = "Q_TELO_ONLY"
            else:
                estatus = "NO_TELO"
            gapless = "TRUE" if (len(ctgs) == 1 and has_p and has_q) else "FALSE"
            es_fam, es_start = "NA", "NA"
            gap_bp = "NA"
            if ch in earliest_sat:
                es_start_i, es_fam, _ = earliest_sat[ch]
                es_start = str(es_start_i)
                if has_p:
                    gap_bp = str(max(0, es_start_i - p_ctg["p_telo_end"]))
            w.writerow(
                [
                    args.sample,
                    ch,
                    str(len(ctgs)),
                    str(span_bp),
                    str(p_ctg["p_telo_bp"] if has_p else 0),
                    p_ctg["p_motif"] if has_p else "NA",
                    str(q_ctg["q_telo_bp"] if has_q else 0),
                    q_ctg["q_motif"] if has_q else "NA",
                    estatus,
                    gapless,
                    f"{p_ctg['sub_gc']:.2f}",
                    f"{p_ctg['sub_cpg']:.3f}",
                    es_fam,
                    es_start,
                    gap_bp,
                ]
            )

    # Emit --out-its
    with args.out_its.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "sample",
                "chrom",
                "is_placed",
                "contig",
                "chrom_start",
                "chrom_end",
                "span_bp",
                "hexamer_bp",
                "hexamer_density",
                "motif",
                "earliest_sat_on_chrom",
            ]
        )
        w.writerows(its_rows)

    # Emit --out-polarity
    with args.out_polarity.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "sample",
                "chrom",
                "family_id",
                "n_blocks",
                "total_bp",
                "strand_switches",
                "switches_per_mb",
                "frac_plus_strand",
            ]
        )
        for ch, fam, nb, tbp, sw, sw_mb, fp in sorted(pol_summary):
            w.writerow([args.sample, ch, fam, str(nb), str(tbp), str(sw), f"{sw_mb:.2f}", f"{fp:.4f}"])

    # Emit --out-alleles
    with args.out_alleles.open("w", encoding="utf-8", newline="") as fout:
        w = csv.writer(fout, delimiter="\t")
        w.writerow(
            [
                "sample",
                "satellite",
                "chrom",
                "n_allele_1",
                "n_allele_2",
                "n_allele_3",
                "n_other",
                "allele1_label",
                "allele2_label",
                "allele3_label",
                "frac_allele2_plus_3",
                "trans_same",
                "trans_mixed",
                "purity_frac",
                "mode_spacing_bp",
            ]
        )
        for sat_name, by_chr, labels in (
            ("SAT1.711a_C03", sat711_by_chr, ("1413_A", "1414_C", "NONE")),
            ("SAT1.723_C05", sat723_by_chr, ("686_T_2A", "685_A_1A", "685_T_1A")),
        ):
            for ch in chrom_order + ["unplaced"]:
                st = by_chr.get(ch)
                if not st or sum(st.counts.values()) == 0:
                    continue
                c1 = st.counts[labels[0]]
                c2 = st.counts[labels[1]]
                c3 = st.counts[labels[2]]
                c_oth = sum(v for k, v in st.counts.items() if k not in labels)
                denom = c1 + c2 + c3
                fr23 = (c2 + c3) / denom if denom > 0 else 0.0
                tt = st.trans_same + st.trans_mixed
                pur = st.trans_same / tt if tt > 0 else float("nan")
                mode_sp = st.spacings.most_common(1)[0][0] if st.spacings else "NA"
                w.writerow(
                    [
                        args.sample,
                        sat_name,
                        ch,
                        str(c1),
                        str(c2),
                        str(c3),
                        str(c_oth),
                        labels[0],
                        labels[1],
                        labels[2],
                        f"{fr23:.5f}",
                        str(st.trans_same),
                        str(st.trans_mixed),
                        f"{pur:.5f}" if tt > 0 else "NA",
                        str(mode_sp),
                    ]
                )


if __name__ == "__main__":
    main()
