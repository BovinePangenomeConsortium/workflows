#!/usr/bin/env python3
"""Build a single self-contained, copyable satellite results bundle for a cohort.

Runs all cohort-level analyses (`analyze_satellite_cohort.py`,
`summarize_satellite_abundance.py`, `build_satellite_haplotypes.py`,
`analyze_chrom_architecture.py`, plus Pan-Bovinae comparative monomer homology &
chromosomal niche summaries) into one directory (`--out-dir`, typically
`analyses/satellites/results/{graph}/`) and stages all compact cohort tables,
sanitized sample metadata, reports, and Newick trees alongside an index `README.md`.

Copying `--out-dir` gives everything needed for local downstream plotting and
interpretation without per-sample FASTA/PAF/BED/KMC files.
Implemented using only the Python 3.14+ standard library.
"""
from __future__ import annotations

import sys

if sys.version_info < (3, 14):
    raise SystemExit(
        f"Python 3.14+ is required (found {sys.version_info.major}.{sys.version_info.minor})."
    )

import argparse
import collections
import csv
import difflib
import math
import shutil
import statistics
import subprocess
from pathlib import Path

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_PRIVATE_META_COLS = {
    "breed",
    "filename",
    "animal name",
    "name",
    "owner",
    "farm",
    "herd",
    "notes",
    "animal_id",
    "external_id",
    "source",
    "chrom_map",
    "exclude_reason",
    "checksum",
}


def _first_nonempty(row: dict[str, str], *keys: str) -> str:
    for k in keys:
        if k in row and row[k] is not None:
            v = str(row[k]).strip()
            if v:
                return v
    return ""


def rc(seq: str) -> str:
    return seq.translate(_RC)[::-1]


def open_text(path: Path):
    return path.open("r", encoding="utf-8-sig", newline="")


def detect_delimiter(path: Path) -> str:
    with open_text(path) as fin:
        first = fin.readline()
    return "\t" if first.count("\t") >= first.count(",") else ","


def load_fasta(path: Path) -> dict[str, tuple[str, str]]:
    """Return {seq_id: (header_desc, sequence)}."""
    out: dict[str, tuple[str, str]] = {}
    cur_id: str | None = None
    cur_desc = ""
    buf: list[str] = []
    with open_text(path) as fin:
        for line in fin:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur_id is not None:
                    out[cur_id] = (cur_desc, "".join(buf).upper())
                parts = s[1:].split(None, 1)
                cur_id = parts[0]
                cur_desc = parts[1] if len(parts) > 1 else ""
                buf = []
            else:
                buf.append(s)
        if cur_id is not None:
            out[cur_id] = (cur_desc, "".join(buf).upper())
    return out


def circ_kmers(seq: str, k: int) -> set[str]:
    if len(seq) < k:
        return set()
    dbl = seq + seq[: k - 1]
    return {dbl[i : i + k] for i in range(len(seq))}


def best_circ_align(a: str, b: str, k: int = 9) -> tuple[str, float, list[tuple[int, int, int]], str]:
    """Orient and circularly rotate b onto a maximizing SequenceMatcher identity."""
    if not a or not b:
        return "+", 0.0, [], b
    ak = {a[i : i + k]: i for i in range(max(0, len(a) - k + 1))}
    best_cand = b
    best_strand = "+"
    best_r = -1.0
    for strand, seq in (("+", b), ("-", rc(b))):
        n = len(seq)
        dbl = seq + seq[: max(0, k - 1)]
        shifts: collections.Counter[int] = collections.Counter()
        for j in range(n):
            if j + k <= len(dbl):
                km = dbl[j : j + k]
                if km in ak:
                    shifts[(j - ak[km]) % n] += 1
        cand_shifts = [s for s, _ in shifts.most_common(4)] or [0]
        if len(shifts) < 5:
            cand_shifts.extend(range(0, n, max(1, n // 24)))
        for sh in cand_shifts:
            rot = seq[sh:] + seq[:sh]
            r = difflib.SequenceMatcher(None, a, rot, autojunk=False).ratio()
            if r > best_r:
                best_r = r
                best_strand = strand
                best_cand = rot
    sm = difflib.SequenceMatcher(None, a, best_cand, autojunk=False)
    blocks = [(blk.a, blk.b, blk.size) for blk in sm.get_matching_blocks() if blk.size >= 8]
    return best_strand, best_r, blocks, best_cand


def describe_indels(ref: str, qry: str, min_block: int = 40) -> list[str]:
    sm = difflib.SequenceMatcher(None, ref, qry, autojunk=False)
    notes: list[str] = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        rlen, qlen = i2 - i1, j2 - j1
        if tag == "equal" and rlen >= min_block:
            notes.append(f"MATCH(ref:{i1}-{i2}={rlen}bp)")
        elif tag == "insert" and qlen >= min_block:
            notes.append(f"INS@{i1}(+{qlen}bp)")
        elif tag == "delete" and rlen >= min_block:
            notes.append(f"DEL@{i1}-{i2}(-{rlen}bp)")
        elif tag == "replace" and (abs(rlen - qlen) >= min_block or max(rlen, qlen) >= 120):
            notes.append(f"DIV_BLOCK(ref:{i1}-{i2}[{rlen}bp]->qry[{qlen}bp])")
    return notes


def sanitize_metadata(
    src: Path, dst: Path, privacy_mode: bool
) -> tuple[dict[str, dict[str, str]], dict[str, str], set[str]]:
    """Write privacy-sanitized sample_metadata.tsv and return (sample_info, fn_to_hex, valid_hex)."""
    delim = detect_delimiter(src)
    with open_text(src) as fin:
        rdr = csv.DictReader(fin, delimiter=delim)
        fields = [f.strip().lstrip("\ufeff") for f in (rdr.fieldnames or []) if f is not None]
        rows = [
            {k.strip().lstrip("\ufeff"): (v.strip() if isinstance(v, str) else (v or "")) for k, v in r.items() if k is not None}
            for r in rdr
        ]

    field_set = set(fields)
    col_aliases: dict[str, tuple[str, ...]] = {
        "Species": ("Species", "species"),
        "Subspecies": ("Subspecies", "subspecies"),
        "Sex": ("Sex", "sex", "inferred_sex"),
        "Graphs": ("Graphs", "graphs"),
        "Public download": ("Public download", "public_download"),
        "QC Fail": ("QC Fail", "qc_fail"),
        "Breed": ("Breed", "breed"),
        "Filename": ("Filename", "filename"),
    }
    keep_cols = ["sample", "Species", "Subspecies", "Sex", "Graphs", "Public download", "QC Fail"]
    if not privacy_mode:
        for col in ("Breed", "Filename"):
            if any(alias in field_set for alias in col_aliases[col]) and col not in keep_cols:
                keep_cols.append(col)

    sample_info: dict[str, dict[str, str]] = {}
    fn_to_hex: dict[str, str] = {}
    valid_hex: set[str] = set()
    out_rows: list[dict[str, str]] = []
    for r in rows:
        aid = _first_nonempty(r, "Animal ID", "animal_id")
        hap = _first_nonempty(r, "Haplotype", "haplotype")
        fn = _first_nonempty(r, "Filename", "filename")
        sid = f"{aid}_{hap}" if (aid and hap) else (_first_nonempty(r, "sample", "Sample") or fn)
        if not sid:
            continue
        out_r = {"sample": sid}
        for col in keep_cols[1:]:
            out_r[col] = _first_nonempty(r, *col_aliases[col])
        out_rows.append(out_r)
        sample_info[sid] = dict(out_r)
        valid_hex.add(sid)
        fn_to_hex[sid] = sid
        if fn:
            fn_to_hex[fn] = sid
            if fn not in sample_info:
                sample_info[fn] = dict(out_r)
        if aid and not hap:
            fn_to_hex[aid] = sid

    with dst.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(fout, fieldnames=keep_cols, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    return sample_info, fn_to_hex, valid_hex


_SAMPLE_ID_COLS = {"sample", "iid", "#iid", "fid", "#fid"}


def _clean_raw_id(raw: str, fn_to_hex: dict[str, str]) -> str:
    s = raw.strip()
    if s in fn_to_hex:
        return fn_to_hex[s]
    for suf in (".fa.gz", ".fasta.gz", ".fa", ".fasta"):
        if s.endswith(suf) and s[: -len(suf)] in fn_to_hex:
            return fn_to_hex[s[: -len(suf)]]
    return s


def copy_table(
    src: Path,
    dst: Path,
    *,
    privacy_mode: bool = True,
    fn_to_hex: dict[str, str] | None = None,
    valid_hex: set[str] | None = None,
) -> None:
    """Copy tabular file, anonymizing IDs and stripping sensitive columns when privacy_mode."""
    if not privacy_mode or src.suffix.lower() not in (".csv", ".tsv", ".txt", ".eigenvec"):
        shutil.copy2(src, dst)
        return
    with open_text(src) as fin:
        first = fin.readline()
    if not first.strip():
        shutil.copy2(src, dst)
        return
    delim = "\t" if "\t" in first else ("," if "," in first else None)

    if delim is None:
        # Whitespace-delimited table (e.g., space-separated plink .eigenvec)
        out_lines: list[str] = []
        with open_text(src) as fin:
            hdr = fin.readline().strip().split()
            id_idxs = [i for i, c in enumerate(hdr) if c.strip().lower() in _SAMPLE_ID_COLS]
            out_lines.append("\t".join(hdr))
            for line in fin:
                toks = line.strip().split()
                if not toks:
                    continue
                drop = False
                if fn_to_hex and id_idxs:
                    for idx in id_idxs:
                        if idx < len(toks):
                            mapped = _clean_raw_id(toks[idx], fn_to_hex)
                            toks[idx] = mapped
                            if valid_hex and mapped not in valid_hex:
                                drop = True
                if not drop:
                    out_lines.append("\t".join(toks))
        dst.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        return

    with open_text(src) as fin:
        rdr = csv.DictReader(fin, delimiter=delim)
        fields = rdr.fieldnames or []
        has_priv = any(c.strip().lower() in _PRIVATE_META_COLS for c in fields)
        id_cols = [c for c in fields if c.strip().lower() in _SAMPLE_ID_COLS]
        if not has_priv and not (fn_to_hex and id_cols):
            shutil.copy2(src, dst)
            return
        keep = [c for c in fields if c.strip().lower() not in _PRIVATE_META_COLS]
        out_rows: list[dict[str, str]] = []
        for r in rdr:
            row_out: dict[str, str] = {}
            drop = False
            for c in keep:
                val = r.get(c, "")
                if fn_to_hex and c in id_cols:
                    mapped = _clean_raw_id(val, fn_to_hex)
                    if valid_hex and mapped not in valid_hex:
                        drop = True
                    val = mapped
                row_out[c] = val
            if not drop:
                out_rows.append(row_out)

    with dst.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(fout, fieldnames=keep, delimiter=delim)
        w.writeheader()
        w.writerows(out_rows)


def _select_homology_pairs(
    cat_seqs: dict[str, tuple[str, str]],
    cat_summary_path: Path,
) -> list[tuple[str, str, str]]:
    """Dynamically choose cross-family outgroup orthologs and intra-family indel variants."""
    with open_text(cat_summary_path) as fin:
        sum_rows = list(csv.DictReader(fin, delimiter="\t"))

    pairs: list[tuple[str, str, str]] = []
    seen: set[tuple[str, str]] = set()

    # Representative (S01 / highest total_bp) per family & ref lookup
    by_fam: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    for r in sum_rows:
        cid = r.get("catalog_id", "")
        if cid not in cat_seqs:
            continue
        by_fam[r.get("family_id", cid)].append(r)

    fam_rep: dict[str, str] = {}
    for fam, rows in by_fam.items():
        rows.sort(key=lambda r: -int(r.get("total_bp", "0") or 0))
        fam_rep[fam] = rows[0]["catalog_id"]

    def find_rep_matching(substrs: tuple[str, ...], exclude: tuple[str, ...] = ()) -> str | None:
        cands = []
        for fam, rep in fam_rep.items():
            row = by_fam[fam][0]
            refn = (row.get("ref_name") or "").lower()
            if any(e in refn for e in exclude):
                continue
            if any(s in refn for s in substrs):
                cands.append((int(row.get("total_bp", "0") or 0), rep))
        cands.sort(reverse=True)
        return cands[0][1] if cands else None

    # 1. Cross-family deep orthologs (e.g., Bos SAT1.715/SAT1.723 vs Bubalus SATI/SATII)
    cross_targets = [
        ("SAT1.715_vs_Bbub_SATI", ("sat1.715", "btsat1"), ("bbub",), ("bbub_sati",), ("satii",)),
        ("SAT1.723_vs_Bbub_SATII", ("sat1.723", "satii_"), ("bbub", "satiii"), ("bbub_satii",), ()),
    ]
    for label, sub_a, ex_a, sub_b, ex_b in cross_targets:
        a_id = find_rep_matching(sub_a, ex_a)
        b_id = find_rep_matching(sub_b, ex_b)
        if a_id and b_id and a_id != b_id:
            pairs.append((label, a_id, b_id))
            seen.add((a_id, b_id))

    # 2. Intra-family modular structural variants (S01 vs S02/S03 with len diff >= 5 bp, non-multimer)
    top_fams = sorted(
        by_fam.keys(),
        key=lambda f: -sum(int(r.get("total_bp", "0") or 0) for r in by_fam[f]),
    )[:15]
    intra_added = 0
    for fam in top_fams:
        if intra_added >= 10:
            break
        rows = by_fam[fam]
        if len(rows) < 2:
            continue
        rep_id = rows[0]["catalog_id"]
        la = len(cat_seqs[rep_id][1])
        if not (200 <= la <= 8000):
            continue
        for sub_r in rows[1:]:
            sub_id = sub_r["catalog_id"]
            if (rep_id, sub_id) in seen or (sub_id, rep_id) in seen:
                continue
            lb = len(cat_seqs[sub_id][1])
            if not (200 <= lb <= 8000):
                continue
            diff = abs(la - lb)
            if diff < 5:
                continue
            ratio = max(la, lb) / max(1, min(la, lb))
            # Skip simple 2x/3x multimers unless slightly offset
            if any(abs(ratio - m) <= 0.04 for m in (2.0, 3.0, 4.0)):
                continue
            pairs.append((f"{rep_id}_vs_{sub_id}", rep_id, sub_id))
            seen.add((rep_id, sub_id))
            intra_added += 1
            break  # top representative variant per family so multiple families are compared

    return pairs


def run_pan_bovinae_evolution(
    *,
    catalog_fa: Path,
    catalog_summary: Path,
    chrom_summary: Path,
    sample_info: dict[str, dict[str, str]],
    qc_summary: Path | None,
    out_dir: Path,
) -> None:
    """Compute structural monomer homology across outgroups/variants and clade chromosome niches."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cat_seqs = load_fasta(catalog_fa)
    pairs = _select_homology_pairs(cat_seqs, catalog_summary)

    hom_rows: list[dict[str, str]] = []
    for comp_name, a_id, b_id in pairs:
        a = cat_seqs[a_id][1]
        b = cat_seqs[b_id][1]
        st, id_r, blocks, best_rot = best_circ_align(a, b, k=9)
        ak11, bk11 = circ_kmers(a, 11), circ_kmers(b, 11) | circ_kmers(rc(b), 11)
        b11 = circ_kmers(b, 11)
        k11_ov = len(ak11 & bk11) / max(1, min(len(ak11), len(b11))) if (ak11 and b11) else 0.0
        ak9, bk9 = circ_kmers(a, 9), circ_kmers(b, 9) | circ_kmers(rc(b), 9)
        b9 = circ_kmers(b, 9)
        k9_ov = len(ak9 & bk9) / max(1, min(len(ak9), len(b9))) if (ak9 and b9) else 0.0
        struct = "; ".join(describe_indels(a, best_rot, min_block=40)[:10])
        max_blk = max((blk[2] for blk in blocks), default=0)
        tot_exact = sum(blk[2] for blk in blocks)
        hom_rows.append(
            {
                "comparison": comp_name,
                "seq_a": a_id,
                "len_a": str(len(a)),
                "seq_b": b_id,
                "len_b": str(len(b)),
                "strand": st,
                "circ_identity": f"{id_r:.4f}",
                "k11_containment": f"{k11_ov:.4f}",
                "k9_containment": f"{k9_ov:.4f}",
                "max_exact_block_bp": str(max_blk),
                "sum_exact_blocks_bp": str(tot_exact),
                "structural_layout": struct,
            }
        )

    hom_cols = [
        "comparison",
        "seq_a",
        "len_a",
        "seq_b",
        "len_b",
        "strand",
        "circ_identity",
        "k11_containment",
        "k9_containment",
        "max_exact_block_bp",
        "sum_exact_blocks_bp",
        "structural_layout",
    ]
    with (out_dir / "outgroup_structural_homology.tsv").open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(fout, fieldnames=hom_cols, delimiter="\t")
        w.writeheader()
        w.writerows(hom_rows)

    # Chromosomal niches across clades
    qc_snps: dict[str, float] = {}
    if qc_summary and qc_summary.exists():
        delim = detect_delimiter(qc_summary)
        with open_text(qc_summary) as fin:
            for r in csv.DictReader(fin, delimiter=delim):
                s = (r.get("sample") or "").strip()
                if s and r.get("SNPs"):
                    try:
                        qc_snps[s] = float(r["SNPs"])
                    except ValueError:
                        pass

    def clade_of(s: str) -> str:
        rec = sample_info.get(s, {})
        sp = rec.get("Species", "unknown")
        if sp in ("Bos taurus", "Bos indicus", "Bos taurus x Bos indicus"):
            sn = qc_snps.get(s, float("nan"))
            if math.isnan(sn):
                sub = rec.get("Subspecies", "").lower()
                if "indicus" in sub or "zebu" in sub:
                    return "Indicine"
                if "taurus" in sub:
                    return "Taurine"
                return "Bos_taurus"
            return "Taurine" if sn < 6e6 else ("Admixed" if sn < 10.5e6 else "Indicine")
        if "Bison" in sp:
            return "Bison"
        if sp in ("Bos grunniens", "Bos mutus"):
            return "Yak"
        if sp in ("Bos gaurus", "Bos frontalis", "Bos javanicus"):
            return "Bibos"
        if "Bubalus" in sp:
            return "Bubalus"
        return sp or "Unknown"

    fam_clade_chr: dict[tuple[str, str], dict[str, int]] = collections.defaultdict(
        lambda: collections.defaultdict(int)
    )
    fam_clade_samp: dict[tuple[str, str, str], set[str]] = collections.defaultdict(set)
    fam_tot: collections.Counter[str] = collections.Counter()
    with open_text(chrom_summary) as fin:
        for r in csv.DictReader(fin, delimiter="\t"):
            ch = r.get("chrom", "")
            if r.get("is_placed") != "TRUE" or ch in ("unplaced", "MT", ""):
                continue
            fam = r.get("family_id") or r.get("motif_id") or ""
            smp = r.get("sample", "")
            if not fam or not smp:
                continue
            bp = int(r.get("bp") or r.get("sat_bp") or 0)
            cl = clade_of(smp)
            fam_clade_chr[(fam, cl)][ch] += bp
            fam_clade_samp[(fam, cl, ch)].add(smp)
            fam_tot[fam] += bp

    clade_order = ("Bubalus", "Bison", "Bibos", "Yak", "Indicine", "Admixed", "Taurine", "Bos_taurus")
    niche_rows: list[dict[str, str]] = []
    for fam, _ in fam_tot.most_common(25):
        for cl in clade_order:
            cmap = fam_clade_chr.get((fam, cl))
            if not cmap:
                continue
            tot_cl = sum(cmap.values())
            for rank, (ch, bp) in enumerate(sorted(cmap.items(), key=lambda kv: -kv[1])[:5], start=1):
                if bp <= 0:
                    continue
                niche_rows.append(
                    {
                        "family_id": fam,
                        "clade": cl,
                        "rank": str(rank),
                        "chrom": ch,
                        "placed_mb": f"{bp / 1e6:.3f}",
                        "clade_share": f"{bp / max(1, tot_cl):.4f}",
                        "n_samples": str(len(fam_clade_samp[(fam, cl, ch)])),
                    }
                )

    niche_cols = ["family_id", "clade", "rank", "chrom", "placed_mb", "clade_share", "n_samples"]
    with (out_dir / "outgroup_chrom_niches.tsv").open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(fout, fieldnames=niche_cols, delimiter="\t")
        w.writeheader()
        w.writerows(niche_rows)

    md = ["# Pan-Bovinae Comparative Monomer Homology & Chromosomal Niches\n"]
    md.append("## 1. Circular Monomer Homology & Structural Indel Remodeling\n")
    if hom_rows:
        md.append("| Comparison | Len A | Len B | Circ ID | k11 Cont | k9 Cont | Max Block | Structural Layout |")
        md.append("|---|---:|---:|---:|---:|---:|---:|---|")
        for r in hom_rows:
            md.append(
                f"| `{r['comparison']}` | {r['len_a']} | {r['len_b']} | {r['circ_identity']} | "
                f"{r['k11_containment']} | {r['k9_containment']} | {r['max_exact_block_bp']} bp | "
                f"`{r['structural_layout'][:110]}` |"
            )
    else:
        md.append("_No eligible monomer pairs (>=200 bp) matched comparison criteria._")
    md.append("\n## 2. Top Placed Chromosomal Niches Across Clades\n")
    if niche_rows:
        md.append("| Family | Clade | Top Chromosomes (Placed Mb, Samples) |")
        md.append("|---|---|---|")
        grouped: dict[tuple[str, str], list[dict[str, str]]] = collections.defaultdict(list)
        for r in niche_rows:
            grouped[(r["family_id"], r["clade"])].append(r)
        for fam, _ in fam_tot.most_common(12):
            for cl in clade_order:
                lst = grouped.get((fam, cl))
                if not lst:
                    continue
                s_str = ", ".join(
                    f"chr{r['chrom']} ({float(r['placed_mb']):.2f} Mb, n={r['n_samples']})"
                    for r in lst[:4]
                )
                md.append(f"| `{fam}` | {cl} | {s_str} |")
    else:
        md.append("_No placed autosomal/sex-chromosome arrays observed._")

    (out_dir / "pan_bovinae_summary.md").write_text("\n".join(md).rstrip() + "\n", encoding="utf-8")


def _count_lines(path: Path) -> int:
    try:
        with path.open("rb") as fin:
            return sum(1 for _ in fin)
    except OSError:
        return 0


def _fmt_size(n_bytes: int) -> str:
    if n_bytes >= 1_048_576:
        return f"{n_bytes / 1_048_576:.1f} MB"
    return f"{n_bytes / 1024:.1f} KB"


def write_manifest(
    *,
    graph: str,
    out_dir: Path,
    optional_status: dict[str, bool],
) -> None:
    lines = [
        f"# Satellite & Centromere Results Bundle: `{graph}`\n",
        "Self-contained directory containing all cohort tables, reports, Newick trees, and Pan-Bovinae comparative summaries (no per-sample FASTA/PAF/BED/KMC intermediates).\n",
        "## Included Modules & Inputs\n",
    ]
    for key, present in optional_status.items():
        lines.append(f"- `{key}`: {'**PRESENT**' if present else 'not supplied'}")
    lines.append("\n## Copy Locally in One Command\n")
    lines.append("```bash")
    lines.append(f"scp -r <user>@euler.ethz.ch:<workflow_workdir>/analyses/satellites/results/{graph} ./")
    lines.append("```\n")
    lines.append("## Directory Inventory\n")
    lines.append("| Path | Size | Lines |")
    lines.append("|---|---:|---:|")
    for f in sorted(out_dir.rglob("*")):
        if f.is_file() and f.name != "README.md":
            rel = f.relative_to(out_dir)
            lines.append(f"| `{rel}` | {_fmt_size(f.stat().st_size)} | {_count_lines(f):,} |")
    (out_dir / "README.md").write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")


def resolve_sibling_script(script_name: str, scripts_dir: Path | None = None) -> Path:
    """Resolve sibling analysis script across direct runs and Snakemake source-cache staging."""
    checked: list[Path] = []
    if scripts_dir is not None:
        cand = scripts_dir / script_name
        checked.append(cand)
        if cand.is_file():
            return cand

    self_path = Path(__file__).resolve()
    local_cand = self_path.parent / script_name
    checked.append(local_cand)
    if local_cand.is_file():
        return local_cand

    parts = self_path.parts
    if "snakemake-runtime-cache" in parts:
        idx = parts.index("snakemake-runtime-cache")
        if idx + 3 < len(parts) and parts[idx + 2] == "file":
            orig_dir = Path("/").joinpath(*parts[idx + 3 :]).parent
            orig_cand = orig_dir / script_name
            checked.append(orig_cand)
            if orig_cand.is_file():
                return orig_cand

    checked_str = ", ".join(str(p) for p in checked)
    raise FileNotFoundError(
        f"Could not locate sibling script '{script_name}'. Checked: {checked_str}"
    )


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--graph", required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--unified-abun", type=Path, required=True)
    p.add_argument("--chrom-summary", type=Path, required=True)
    p.add_argument("--unified-arrays", type=Path, required=True)
    p.add_argument("--catalog", type=Path, required=True)
    p.add_argument("--catalog-summary", type=Path, required=True)
    p.add_argument("--membership", type=Path, required=True)
    p.add_argument("--srf-csv", type=Path, required=True)
    p.add_argument("--btsat1-alleles", type=Path, required=True)
    p.add_argument("--btsat1-spacing", type=Path, default=None)
    p.add_argument("--btsat1-kmc", type=Path, required=True)
    p.add_argument("--array-verify", type=Path, required=True)
    p.add_argument("--xy-tandems", type=Path, required=True)
    p.add_argument("--chrom-ends", type=Path, default=None)
    p.add_argument("--its", type=Path, default=None)
    p.add_argument("--polarity", type=Path, default=None)
    p.add_argument("--multi-alleles", type=Path, default=None)
    p.add_argument("--qc-summary", type=Path, default=None)
    p.add_argument("--eigenvec", type=Path, default=None)
    p.add_argument(
        "--scripts-dir",
        type=Path,
        default=None,
        help="Optional directory containing sibling satellite scripts",
    )
    p.add_argument(
        "--privacy-mode",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Strip Breed, Filename, and raw animal labels from bundled outputs (default: True)",
    )
    args = p.parse_args()

    out_dir = args.out_dir
    tables_dir = out_dir / "tables"
    report_dir = out_dir / "report"
    abun_dir = out_dir / "abundance"
    hap_dir = out_dir / "haplotypes"
    arch_dir = out_dir / "architecture"
    evo_dir = out_dir / "evolution"
    for d in (tables_dir, report_dir, abun_dir, hap_dir, arch_dir, evo_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1. Stage sanitized metadata & compact cohort tables
    sample_info, fn_to_hex, valid_hex = sanitize_metadata(
        args.metadata, tables_dir / "sample_metadata.tsv", privacy_mode=args.privacy_mode
    )
    staged_copies = [
        (args.catalog, f"{args.graph}.catalog.fa"),
        (args.catalog_summary, f"{args.graph}.catalog_summary.tsv"),
        (args.membership, f"{args.graph}.membership.tsv"),
        (args.srf_csv, f"{args.graph}.srf_motifs.csv"),
        (args.unified_abun, f"{args.graph}.unified_abun.tsv"),
        (args.chrom_summary, f"{args.graph}.unified_chrom_summary.tsv"),
        (args.unified_arrays, f"{args.graph}.unified_arrays.tsv"),
        (args.btsat1_alleles, f"{args.graph}.btsat1_alleles.tsv"),
        (args.btsat1_kmc, f"{args.graph}.btsat1_kmc_check.tsv"),
        (args.array_verify, f"{args.graph}.array_verification.tsv"),
        (args.xy_tandems, f"{args.graph}.xy_denovo_tandems.tsv"),
    ]
    for src, dest_name in staged_copies:
        copy_table(
            src,
            tables_dir / dest_name,
            privacy_mode=args.privacy_mode,
            fn_to_hex=fn_to_hex,
            valid_hex=valid_hex,
        )

    optional_copies = [
        (args.btsat1_spacing, f"{args.graph}.btsat1_spacing.tsv"),
        (args.chrom_ends, f"{args.graph}.chrom_ends.tsv"),
        (args.its, f"{args.graph}.interstitial_telomeres.tsv"),
        (args.polarity, f"{args.graph}.satellite_polarity.tsv"),
        (args.multi_alleles, f"{args.graph}.multi_sat_alleles.tsv"),
        (args.qc_summary, "qc_summary.csv"),
        (args.eigenvec, "snp_pca.eigenvec"),
    ]
    for src, dest_name in optional_copies:
        if src and src.exists():
            copy_table(
                src,
                tables_dir / dest_name,
                privacy_mode=args.privacy_mode,
                fn_to_hex=fn_to_hex,
                valid_hex=valid_hex,
            )

    # 2. Run sibling cohort analysis scripts into bundle subdirectories
    priv_flag = "--privacy-mode" if args.privacy_mode else "--no-privacy-mode"
    qc_flags = ["--qc-summary", str(args.qc_summary)] if args.qc_summary and args.qc_summary.exists() else []
    ev_flags = ["--eigenvec", str(args.eigenvec)] if args.eigenvec and args.eigenvec.exists() else []
    end_flags: list[str] = []
    if args.chrom_ends and args.chrom_ends.exists():
        end_flags += ["--chrom-ends", str(args.chrom_ends)]
    if args.its and args.its.exists():
        end_flags += ["--its", str(args.its)]
    if args.polarity and args.polarity.exists():
        end_flags += ["--polarity", str(args.polarity)]
    if args.multi_alleles and args.multi_alleles.exists():
        end_flags += ["--multi-alleles", str(args.multi_alleles)]

    def run_sub(script_name: str, extra: list[str]) -> None:
        script_path = resolve_sibling_script(script_name, args.scripts_dir)
        cmd = [sys.executable, "-B", str(script_path)] + extra
        subprocess.run(cmd, check=True)

    run_sub(
        "analyze_satellite_cohort.py",
        [
            "--unified-abun", str(args.unified_abun),
            "--chrom-summary", str(args.chrom_summary),
            "--unified-arrays", str(args.unified_arrays),
            "--catalog-summary", str(args.catalog_summary),
            "--metadata", str(args.metadata),
            "--btsat1-alleles", str(args.btsat1_alleles),
            "--btsat1-kmc", str(args.btsat1_kmc),
            "--array-verify", str(args.array_verify),
            "--xy-tandems", str(args.xy_tandems),
            *qc_flags,
            *ev_flags,
            *end_flags,
            "--out-dir", str(report_dir),
            "--prefix", args.graph,
            priv_flag,
        ],
    )
    run_sub(
        "summarize_satellite_abundance.py",
        [
            "--unified-abun", str(args.unified_abun),
            "--chrom-summary", str(args.chrom_summary),
            "--catalog-summary", str(args.catalog_summary),
            "--catalog", str(args.catalog),
            "--srf-csv", str(args.srf_csv),
            "--membership", str(args.membership),
            "--metadata", str(args.metadata),
            *qc_flags,
            *ev_flags,
            "--out-dir", str(abun_dir),
            priv_flag,
        ],
    )
    run_sub(
        "build_satellite_haplotypes.py",
        [
            "--srf-csv", str(args.srf_csv),
            "--membership", str(args.membership),
            "--catalog", str(args.catalog),
            "--metadata", str(args.metadata),
            "--btsat1-alleles", str(args.btsat1_alleles),
            *qc_flags,
            *ev_flags,
            "--out-dir", str(hap_dir),
            priv_flag,
        ],
    )
    run_sub(
        "analyze_chrom_architecture.py",
        [
            "--chrom-summary", str(args.chrom_summary),
            "--unified-arrays", str(args.unified_arrays),
            "--xy-tandems", str(args.xy_tandems),
            "--metadata", str(args.metadata),
            *qc_flags,
            "--out-dir", str(arch_dir),
            priv_flag,
        ],
    )

    # 3. Run Pan-Bovinae comparative evolution analysis
    staged_qc = tables_dir / "qc_summary.csv"
    run_pan_bovinae_evolution(
        catalog_fa=args.catalog,
        catalog_summary=args.catalog_summary,
        chrom_summary=args.chrom_summary,
        sample_info=sample_info,
        qc_summary=staged_qc if staged_qc.exists() else None,
        out_dir=evo_dir,
    )

    # 4. Write manifest README.md
    write_manifest(
        graph=args.graph,
        out_dir=out_dir,
        optional_status={
            "qc_summary": bool(args.qc_summary and args.qc_summary.exists()),
            "snp_pca_eigenvec": bool(args.eigenvec and args.eigenvec.exists()),
            "chrom_ends_telomeres": bool(args.chrom_ends and args.chrom_ends.exists()),
            "interstitial_telomeres": bool(args.its and args.its.exists()),
            "satellite_polarity": bool(args.polarity and args.polarity.exists()),
            "multi_sat_alleles": bool(args.multi_alleles and args.multi_alleles.exists()),
        },
    )


if __name__ == "__main__":
    main()
