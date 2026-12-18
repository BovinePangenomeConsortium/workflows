#!/usr/bin/env python3
"""Direct assembly sequence verification and de novo tandem repeat scanning.

Two subcommands:
  - verify-bed: Inspects representative merged BED intervals directly inside the
    assembly FASTA (.fa, .fa.gz, or .fa.zst), verifying raw DNA k-mer tandem
    periodicity, self-identity at the detected monomer/HOR period, GC/CpG
    composition, and single-strand k-mer coverage of the assigned catalog motif.
  - scan-denovo: Scans target chromosomes (e.g. X,Y) in sliding windows for
    tandemly repeated arrays directly from assembly sequence, annotates known
    catalog matches vs novel low-copy arrays, and optionally exports novel
    monomer sequences for downstream clustering.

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
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path

_PLACED_CHROMS: frozenset[str] = frozenset(map(str, range(1, 30))) | {"X", "Y", "MT"}
_RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_LEN_TAG_RE = re.compile(r"(?:_L|-|circ\d+-)(\d+)$")


@dataclass(slots=True)
class PeriodicityResult:
    rep_frac: float
    primary_period: int
    primary_hits: int
    secondary_period: int
    secondary_hits: int
    self_id: float


@dataclass(slots=True)
class CandidateArray:
    covered_bp: int
    is_placed: bool
    family_id: str
    subfamily_id: str
    catalog_id: str
    ref_name: str
    expected_len: int
    contig: str
    chrom: str
    offset: int
    start: int
    end: int


@dataclass(slots=True)
class MergedWindow:
    start: int
    end: int
    max_rep_frac: float
    modal_period: int
    best_hits: int
    best_win_start: int
    best_win_end: int


def open_text(path: Path, *, newline: str | None = None) -> io.TextIOBase:
    with path.open("rb") as probe:
        magic = probe.read(4)
    if magic.startswith(b"\x1f\x8b"):
        return gzip.open(path, "rt", encoding="utf-8", newline=newline)
    if magic == b"\x28\xb5\x2f\xfd":
        return zstd.open(path, "rt", encoding="utf-8", newline=newline)
    return path.open("rt", encoding="utf-8", newline=newline)


def revcomp(seq: str) -> str:
    return seq.translate(_RC_TRANS)[::-1]


def parse_pansn_contig(contig_name: str, contig_len: int = 0) -> tuple[str, bool, int]:
    """Return (chrom, is_placed, chrom_offset_0based)."""
    parts = contig_name.split("#")
    suffix = parts[2] if len(parts) >= 3 else parts[-1]
    base = suffix.split(":")[0].split("[")[0]
    is_placed = base in _PLACED_CHROMS
    chrom = base if is_placed else "unplaced"
    if is_placed and ":" in suffix:
        coord_part = suffix.split(":", 1)[1].split("[")[0]
        if "-" in coord_part:
            try:
                c_start = int(coord_part.split("-", 1)[0])
                return chrom, True, max(0, c_start - 1)
            except ValueError:
                pass
    return chrom, is_placed, 0


def iter_fasta(
    path: Path, keep_names: set[str] | frozenset[str] | None = None
) -> Iterator[tuple[str, str]]:
    """Stream (contig_name, upper_seq) from .fa, .fa.gz, or .fa.zst, skipping unneeded contigs."""
    hdr: str | None = None
    keep = True
    chunks: list[str] = []
    with open_text(path) as fin:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None and keep:
                    yield hdr, "".join(chunks).upper()
                hdr = line[1:].split()[0]
                keep = True if keep_names is None else (hdr in keep_names)
                chunks = []
            elif keep:
                chunks.append(line)
        if hdr is not None and keep:
            yield hdr, "".join(chunks).upper()


def load_motif_sequences(
    catalog_path: Path | None, refs_path: Path | None
) -> dict[str, str]:
    """Load motif_id/accession/short_name -> sequence from catalog and reference FASTAs."""
    seqs: dict[str, str] = {}
    for path in (catalog_path, refs_path):
        if not path:
            continue
        for hdr, seq in iter_fasta(path):
            if not seq:
                continue
            seqs.setdefault(hdr, seq)
            if "|" in hdr:
                parts = hdr.split("|")
                if parts[0]:
                    seqs.setdefault(parts[0], seq)
                if len(parts) > 1 and parts[1]:
                    seqs.setdefault(parts[1], seq)
    return seqs


def load_catalog_k15(catalog_path: Path | None) -> list[tuple[str, set[str], set[str]]]:
    """Return list of (catalog_id, fwd_circular_kmers, rc_circular_kmers)."""
    if not catalog_path:
        return []
    out: list[tuple[str, set[str], set[str]]] = []
    for cid, seq in iter_fasta(catalog_path):
        if not seq:
            continue
        k = min(15, len(seq))
        f_ext = seq + seq[: k - 1]
        r_seq = revcomp(seq)
        r_ext = r_seq + r_seq[: k - 1]
        fk = {f_ext[i : i + k] for i in range(len(seq)) if "N" not in f_ext[i : i + k]}
        rk = {r_ext[i : i + k] for i in range(len(seq)) if "N" not in r_ext[i : i + k]}
        if fk:
            out.append((cid, fk, rk))
    return out


def calc_gc_cpg(seq: str) -> tuple[float, float]:
    n = len(seq)
    if n == 0:
        return 0.0, 0.0
    c_cnt = seq.count("C")
    g_cnt = seq.count("G")
    gc_pct = 100.0 * (c_cnt + g_cnt) / n
    if c_cnt == 0 or g_cnt == 0:
        return gc_pct, 0.0
    cg_cnt = seq.count("CG")
    cpg_oe = (cg_cnt / n) / ((c_cnt / n) * (g_cnt / n))
    return gc_pct, cpg_oe


def analyze_slice_periodicity(
    dna: str, kmer: int = 17, stride: int = 2, min_period: int = 20
) -> PeriodicityResult:
    """Compute tandem periodicity metrics across a DNA slice."""
    n = len(dna)
    if n < 60:
        return PeriodicityResult(0.0, 0, 0, 0, 0, 0.0)
    k_eff = min(kmer, max(6, n // 4))
    pos: collections.defaultdict[str, list[int]] = collections.defaultdict(list)
    tot_k = 0
    for i in range(0, n - k_eff + 1, stride):
        km = dna[i : i + k_eff]
        tot_k += 1
        if "N" not in km:
            pos[km].append(i)

    rep_k = 0
    dists: collections.Counter[int] = collections.Counter()
    for ps in pos.values():
        m = len(ps)
        if m >= 2:
            rep_k += m
            if m <= 2500:
                for a, b in pairwise(ps):
                    d = b - a
                    if d >= min_period:
                        dists[d] += 1

    rep_frac = rep_k / max(1, tot_k)
    if not dists:
        return PeriodicityResult(rep_frac, 0, 0, 0, 0, 0.0)

    ranked = dists.most_common()
    p1, h1 = ranked[0]
    p2, h2 = 0, 0
    for cand_p, cand_h in ranked[1:]:
        if abs(cand_p - p1) > 2:
            p2, h2 = cand_p, cand_h
            break

    self_id = 0.0
    if 0 < p1 < n - 30:
        denom = n - p1
        matches = sum(1 for a, b in zip(dna, dna[p1:]) if a == b and a != "N")
        self_id = matches / denom

    return PeriodicityResult(rep_frac, p1, h1, p2, h2, self_id)


def single_strand_kmer_cov(motif_seq: str, dna: str, k: int = 15) -> float:
    """Normalized single-strand k-mer coverage max(fwd, rc) in [0.0, 1.0]."""
    if not motif_seq or not dna:
        return 0.0
    k_eff = min(k, len(motif_seq), len(dna))
    if k_eff < 6:
        return 0.0
    m_fwd = motif_seq + motif_seq[: k_eff - 1]
    m_rc_s = revcomp(motif_seq)
    m_rc = m_rc_s + m_rc_s[: k_eff - 1]
    fk = {m_fwd[i : i + k_eff] for i in range(len(motif_seq)) if "N" not in m_fwd[i : i + k_eff]}
    rk = {m_rc[i : i + k_eff] for i in range(len(motif_seq)) if "N" not in m_rc[i : i + k_eff]}
    if not fk:
        return 0.0
    dna_k = {dna[i : i + k_eff] for i in range(len(dna) - k_eff + 1)}
    return max(len(fk & dna_k) / len(fk), len(rk & dna_k) / max(1, len(rk)))


def classify_verified_array(
    rep_frac: float, primary_period: int, expected_bp: int
) -> str:
    if rep_frac < 0.60 or primary_period <= 0:
        return "DISPERSED_OR_WEAK"
    if expected_bp <= 0:
        return "CONFIRMED_TANDEM_SHIFTED"
    ratio = primary_period / expected_bp
    if 0.85 <= ratio <= 1.15:
        return "CONFIRMED_TANDEM"
    for m in range(2, 7):
        if abs(ratio - m) <= 0.12 * m:
            return "CONFIRMED_HOR"
    inv_ratio = expected_bp / primary_period
    for d in range(2, 101):
        if abs(inv_ratio - d) <= 0.12 * d:
            return "CONFIRMED_SUBREPEAT"
    return "CONFIRMED_TANDEM_SHIFTED"


def _load_membership_map(path: Path | None) -> dict[str, tuple[str, str, str, str, int]]:
    if not path:
        return {}
    out: dict[str, tuple[str, str, str, str, int]] = {}
    with open_text(path, newline="") as fin:
        for r in csv.DictReader(fin, delimiter="\t"):
            out[r["original_id"]] = (
                r["family_id"],
                r["subfamily_id"],
                r["catalog_id"],
                r["ref_name"],
                int(r["length"]),
            )
    return out


def _load_catalog_header_map(path: Path | None) -> dict[str, tuple[str, str, str, int]]:
    if not path:
        return {}
    out: dict[str, tuple[str, str, str, int]] = {}
    hdr: str | None = None
    fam = subfam = ref_name = ""
    seq_len = 0
    with open_text(path) as fin:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    out[hdr] = (fam, subfam, ref_name, seq_len)
                parts = line[1:].split()
                hdr = parts[0]
                fam = hdr.split("_")[0]
                subfam = "_".join(hdr.split("_")[:2]) if "_" in hdr else hdr
                ref_name = "unannotated"
                for tok in parts[1:]:
                    if tok.startswith("family="):
                        fam = tok.removeprefix("family=")
                    elif tok.startswith("subfamily="):
                        subfam = tok.removeprefix("subfamily=")
                    elif tok.startswith("ref="):
                        ref_name = tok.removeprefix("ref=").split("(")[0]
                seq_len = 0
            else:
                seq_len += len(line)
        if hdr is not None:
            out[hdr] = (fam, subfam, ref_name, seq_len)
    return out


def _infer_expected_len(motif_id: str, fields: list[str], cat_len: int) -> int:
    if len(fields) >= 7:
        try:
            val = int(fields[6])
            if val > 0:
                return val
        except ValueError:
            pass
    if cat_len > 0:
        return cat_len
    m = _LEN_TAG_RE.search(motif_id)
    return int(m.group(1)) if m else 0


def run_verify_bed(args: argparse.Namespace) -> None:
    membership = _load_membership_map(args.membership)
    catalog_hdr = _load_catalog_header_map(args.catalog)
    motif_seqs = load_motif_sequences(args.catalog, args.refs)

    # Collect intervals per (ctg, family_id)
    by_cf: collections.defaultdict[
        tuple[str, str], list[tuple[int, int, str, str, str, int]]
    ] = collections.defaultdict(list)
    with open_text(args.bed) as fin:
        for line in fin:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            ctg = fields[0]
            s = int(fields[1])
            e = int(fields[2])
            mid = fields[3]
            if e <= s:
                continue
            if mid in membership:
                fam, sub, cid, ref_name, mlen = membership[mid]
            elif mid in catalog_hdr:
                fam, sub, ref_name, mlen = catalog_hdr[mid]
                cid = mid
            else:
                cid = mid
                if mid.startswith(("REF_", "EXTRA_")):
                    fam = re.sub(r"_L\d+$", "", mid)
                    sub = fam
                elif "_" in mid and mid.startswith("C"):
                    fam = mid.split("_")[0]
                    sub = "_".join(mid.split("_")[:2])
                else:
                    fam = mid
                    sub = mid
                ref_name = "unannotated"
                mlen = 0
            exp_len = _infer_expected_len(mid, fields, mlen)
            by_cf[(ctg, fam)].append((s, e, sub, cid, ref_name, exp_len))

    arrays_by_fam: collections.defaultdict[str, list[CandidateArray]] = (
        collections.defaultdict(list)
    )
    for (ctg, fam), raw_ivs in by_cf.items():
        chrom, is_placed, offset = parse_pansn_contig(ctg)
        raw_ivs.sort(key=lambda x: (x[0], x[1]))

        # Build non-overlapping gap=0 blocks for exact covered_bp
        blocks: list[tuple[int, int]] = []
        for s, e, _, _, _, _ in raw_ivs:
            if blocks and s <= blocks[-1][1]:
                if e > blocks[-1][1]:
                    blocks[-1] = (blocks[-1][0], e)
            else:
                blocks.append((s, e))

        groups: list[tuple[int, int, collections.Counter[tuple[str, str, str, int]]]] = []
        cs, ce = raw_ivs[0][0], raw_ivs[0][1]
        votes: collections.Counter[tuple[str, str, str, int]] = collections.Counter()
        votes[(raw_ivs[0][2], raw_ivs[0][3], raw_ivs[0][4], raw_ivs[0][5])] += ce - cs
        for s, e, sub, cid, ref_name, elen in raw_ivs[1:]:
            if s <= ce + args.merge_gap:
                if e > ce:
                    ce = e
                votes[(sub, cid, ref_name, elen)] += e - s
            else:
                groups.append((cs, ce, votes))
                cs, ce = s, e
                votes = collections.Counter()
                votes[(sub, cid, ref_name, elen)] += e - s
        groups.append((cs, ce, votes))

        b_idx = 0
        for gs, ge, vmap in groups:
            cov_bp = 0
            while b_idx < len(blocks) and blocks[b_idx][1] <= ge and blocks[b_idx][0] >= gs:
                cov_bp += blocks[b_idx][1] - blocks[b_idx][0]
                b_idx += 1
            if cov_bp < args.min_array_bp:
                continue
            dom_sub, dom_cid, dom_ref, dom_elen = max(vmap.items(), key=lambda kv: kv[1])[0]
            arrays_by_fam[fam].append(
                CandidateArray(
                    covered_bp=cov_bp,
                    is_placed=is_placed,
                    family_id=fam,
                    subfamily_id=dom_sub,
                    catalog_id=dom_cid,
                    ref_name=dom_ref,
                    expected_len=dom_elen,
                    contig=ctg,
                    chrom=chrom,
                    offset=offset,
                    start=gs,
                    end=ge,
                )
            )

    selected: list[CandidateArray] = []
    for fam in sorted(arrays_by_fam):
        cands = arrays_by_fam[fam]
        placed_cands = [x for x in cands if x.is_placed]
        if args.placed_only:
            pool = placed_cands
        else:
            pool = placed_cands if placed_cands else cands
        pool.sort(key=lambda x: -x.covered_bp)
        selected.extend(pool[: args.top_k])

    need_ctgs = {x.contig for x in selected}
    contig_seqs: dict[str, str] = {}
    if need_ctgs:
        for hdr, seq in iter_fasta(args.fasta, keep_names=need_ctgs):
            contig_seqs[hdr] = seq

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as fout:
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
                "chrom_start",
                "chrom_end",
                "array_covered_bp",
                "slice_bp",
                "expected_motif_bp",
                "raw_rep_kmer_frac",
                "primary_period_bp",
                "primary_period_hits",
                "secondary_period_bp",
                "period_ratio",
                "self_id_at_period",
                "catalog_k15_cov",
                "gc_pct",
                "cpg_oe",
                "status",
            ]
        )
        for cand in selected:
            full_seq = contig_seqs.get(cand.contig, "")
            if not full_seq:
                continue
            clen = len(full_seq)
            gs_clamped = max(0, min(cand.start, clen))
            ge_clamped = max(gs_clamped, min(cand.end, clen))
            if ge_clamped - gs_clamped <= args.slice_bp:
                s0, e0 = gs_clamped, ge_clamped
            else:
                mid = (gs_clamped + ge_clamped) // 2
                s0 = max(gs_clamped, mid - args.slice_bp // 2)
                e0 = min(ge_clamped, s0 + args.slice_bp)
            dna = full_seq[s0:e0]
            if not dna:
                continue

            per = analyze_slice_periodicity(dna, kmer=args.kmer, stride=args.stride)
            gc_pct, cpg_oe = calc_gc_cpg(dna)
            mseq = (
                motif_seqs.get(cand.catalog_id)
                or motif_seqs.get(cand.subfamily_id)
                or motif_seqs.get(cand.family_id)
                or motif_seqs.get(cand.ref_name.split("(")[0])
                or ""
            )
            exp_len = cand.expected_len
            if mseq:
                cat_cov = f"{single_strand_kmer_cov(mseq, dna, 15):.4f}"
                if exp_len <= 0:
                    exp_len = len(mseq)
            else:
                cat_cov = "NA"

            p_ratio = (
                f"{per.primary_period / exp_len:.4f}"
                if (exp_len > 0 and per.primary_period > 0)
                else "NA"
            )
            status = classify_verified_array(per.rep_frac, per.primary_period, exp_len)
            chr_s = cand.offset + gs_clamped if cand.is_placed else gs_clamped
            chr_e = cand.offset + ge_clamped if cand.is_placed else ge_clamped

            writer.writerow(
                [
                    args.sample,
                    cand.family_id,
                    cand.subfamily_id,
                    cand.catalog_id,
                    cand.ref_name,
                    cand.contig,
                    cand.chrom,
                    "TRUE" if cand.is_placed else "FALSE",
                    str(chr_s),
                    str(chr_e),
                    str(cand.covered_bp),
                    str(len(dna)),
                    str(exp_len),
                    f"{per.rep_frac:.4f}",
                    str(per.primary_period),
                    str(per.primary_hits),
                    str(per.secondary_period),
                    p_ratio,
                    f"{per.self_id:.4f}",
                    cat_cov,
                    f"{gc_pct:.2f}",
                    f"{cpg_oe:.2f}",
                    status,
                ]
            )


def _compatible_periods(p1: int, p2: int) -> bool:
    if p1 <= 0 or p2 <= 0:
        return False
    hi, lo = max(p1, p2), min(p1, p2)
    if abs(hi - lo) <= max(50, int(0.15 * hi)):
        return True
    ratio = hi / lo
    nearest = round(ratio)
    return 2 <= nearest <= 6 and abs(ratio - nearest) <= 0.12 * nearest


def run_scan_denovo(args: argparse.Namespace) -> None:
    target_all = args.chroms.strip().upper() == "ALL"
    target_chroms = (
        set() if target_all else {c.strip() for c in args.chroms.split(",") if c.strip()}
    )
    catalog_k15 = load_catalog_k15(args.catalog)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.out_monomers:
        args.out_monomers.parent.mkdir(parents=True, exist_ok=True)

    rows: list[tuple[int, list[str]]] = []
    monomer_records: list[tuple[str, str, str]] = []

    for ctg, seq in iter_fasta(args.fasta):
        chrom, _, offset = parse_pansn_contig(ctg)
        if not target_all and chrom not in target_chroms:
            continue
        n = len(seq)
        if n < 5000:
            continue

        win_hits: list[tuple[int, int, float, int, int]] = []
        starts = list(range(0, max(1, n - args.window_bp + 1), args.step_bp))
        if (
            starts
            and starts[-1] + args.window_bp < n
            and n - (starts[-1] + args.step_bp) >= 5000
        ):
            starts.append(n - args.window_bp)
        for ws in starts:
            we = min(n, ws + args.window_bp)
            sub = seq[ws:we]
            if len(sub) < 5000:
                continue
            per = analyze_slice_periodicity(
                sub, kmer=args.kmer, stride=args.stride, min_period=20
            )
            if per.rep_frac >= args.min_rep_frac and per.primary_period > 0:
                win_hits.append((ws, we, per.rep_frac, per.primary_period, per.primary_hits))

        if not win_hits:
            continue

        # Merge adjacent/overlapping tandem windows with compatible periods
        w0 = win_hits[0]
        merged: list[MergedWindow] = [
            MergedWindow(
                start=w0[0],
                end=w0[1],
                max_rep_frac=w0[2],
                modal_period=w0[3],
                best_hits=w0[4],
                best_win_start=w0[0],
                best_win_end=w0[1],
            )
        ]
        for ws, we, rf, p1, h1 in win_hits[1:]:
            prev = merged[-1]
            if ws <= prev.end + args.window_bp and _compatible_periods(prev.modal_period, p1):
                if we > prev.end:
                    prev.end = we
                if rf > prev.max_rep_frac:
                    prev.max_rep_frac = rf
                if h1 > prev.best_hits:
                    prev.modal_period = p1
                    prev.best_hits = h1
                    prev.best_win_start = ws
                    prev.best_win_end = we
            else:
                merged.append(
                    MergedWindow(
                        start=ws,
                        end=we,
                        max_rep_frac=rf,
                        modal_period=p1,
                        best_hits=h1,
                        best_win_start=ws,
                        best_win_end=we,
                    )
                )

        for mw in merged:
            span = mw.end - mw.start
            if span < args.min_span_bp:
                continue
            mid = (mw.start + mw.end) // 2
            slice_s = max(mw.start, mid - 15000)
            slice_e = min(mw.end, slice_s + 30000)
            slice_dna = seq[slice_s:slice_e]
            gc_pct, cpg_oe = calc_gc_cpg(slice_dna)

            best_cid = "NA"
            best_cov = 0.0
            if catalog_k15:
                dna_k15 = {
                    slice_dna[i : i + 15]
                    for i in range(max(0, len(slice_dna) - 14))
                }
                for cid, fk, rk in catalog_k15:
                    cov = max(
                        len(fk & dna_k15) / len(fk),
                        len(rk & dna_k15) / max(1, len(rk)),
                    )
                    if cov > best_cov:
                        best_cov = cov
                        best_cid = cid
                status = (
                    "KNOWN_CATALOG" if best_cov >= args.known_cov_thresh else "NOVEL_TANDEM"
                )
            else:
                status = "NOVEL_TANDEM"

            chr_s = offset + mw.start
            chr_e = offset + mw.end
            cov_str = f"{best_cov:.4f}" if catalog_k15 else "NA"
            rows.append(
                (
                    span,
                    [
                        args.sample,
                        ctg,
                        chrom,
                        str(chr_s),
                        str(chr_e),
                        str(span),
                        f"{mw.max_rep_frac:.4f}",
                        str(mw.modal_period),
                        f"{gc_pct:.2f}",
                        f"{cpg_oe:.2f}",
                        best_cid,
                        cov_str,
                        status,
                    ],
                )
            )

            if args.out_monomers and status == "NOVEL_TANDEM":
                mon_len = min(mw.modal_period, 15000)
                w_mid = (mw.best_win_start + mw.best_win_end) // 2
                m_s = max(0, min(w_mid - mon_len // 2, n - mon_len))
                mon_seq = seq[m_s : m_s + mon_len]
                mon_id = f"{args.sample}_{chrom}_{chr_s}_{chr_e}_P{mw.modal_period}"
                mon_meta = (
                    f"chrom={chrom} span={span} period={mw.modal_period} gc={gc_pct:.1f}"
                )
                monomer_records.append((mon_id, mon_meta, mon_seq))

    rows.sort(key=lambda x: -x[0])
    with args.output.open("w", encoding="utf-8", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(
            [
                "sample",
                "contig",
                "chrom",
                "chrom_start",
                "chrom_end",
                "span_bp",
                "max_rep_frac",
                "modal_period_bp",
                "gc_pct",
                "cpg_oe",
                "best_catalog_id",
                "best_catalog_k15_cov",
                "status",
            ]
        )
        writer.writerows(r for _, r in rows)

    if args.out_monomers:
        with args.out_monomers.open("w", encoding="utf-8") as fout:
            for mid, meta, mseq in monomer_records:
                fout.write(f">{mid} {meta}\n")
                for i in range(0, len(mseq), 80):
                    fout.write(mseq[i : i + 80] + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    p_ver = subparsers.add_parser(
        "verify-bed",
        help="Verify placed/unplaced BED arrays directly in assembly FASTA",
    )
    p_ver.add_argument(
        "--fasta", type=Path, required=True, help="Assembly .fa, .fa.gz, or .fa.zst"
    )
    p_ver.add_argument("--bed", type=Path, required=True, help="Input .bed file")
    p_ver.add_argument("--sample", required=True, help="Sample identifier")
    p_ver.add_argument("--output", type=Path, required=True, help="Output TSV file")
    p_ver.add_argument("--membership", type=Path, help="Optional <graph>.membership.tsv")
    p_ver.add_argument("--catalog", type=Path, help="Optional <graph>.catalog.fa")
    p_ver.add_argument("--refs", type=Path, help="Optional curated reference FASTA")
    p_ver.add_argument("--merge-gap", type=int, default=10000)
    p_ver.add_argument("--min-array-bp", type=int, default=20000)
    p_ver.add_argument("--top-k", type=int, default=3)
    p_ver.add_argument("--slice-bp", type=int, default=30000)
    p_ver.add_argument("--kmer", type=int, default=17)
    p_ver.add_argument("--stride", type=int, default=2)
    p_ver.add_argument("--placed-only", action="store_true")
    p_ver.set_defaults(func=run_verify_bed)

    p_scan = subparsers.add_parser(
        "scan-denovo",
        help="De novo sliding-window tandem periodicity scan on target chromosomes",
    )
    p_scan.add_argument(
        "--fasta", type=Path, required=True, help="Assembly .fa, .fa.gz, or .fa.zst"
    )
    p_scan.add_argument("--sample", required=True, help="Sample identifier")
    p_scan.add_argument("--output", type=Path, required=True, help="Output TSV file")
    p_scan.add_argument(
        "--chroms",
        default="X,Y",
        help="Comma-separated chromosomes to scan, or ALL (default: X,Y)",
    )
    p_scan.add_argument("--window-bp", type=int, default=20000)
    p_scan.add_argument("--step-bp", type=int, default=10000)
    p_scan.add_argument("--kmer", type=int, default=17)
    p_scan.add_argument("--stride", type=int, default=4)
    p_scan.add_argument("--min-rep-frac", type=float, default=0.35)
    p_scan.add_argument("--min-span-bp", type=int, default=20000)
    p_scan.add_argument(
        "--catalog", type=Path, help="Optional catalog FASTA to annotate known arrays"
    )
    p_scan.add_argument("--known-cov-thresh", type=float, default=0.25)
    p_scan.add_argument(
        "--out-monomers",
        type=Path,
        help="Optional FASTA for NOVEL_TANDEM representative monomers",
    )
    p_scan.set_defaults(func=run_scan_denovo)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
