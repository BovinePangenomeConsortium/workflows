#!/usr/bin/env python3
"""Filter miniprot PAF/PAF.gz alignments by query protein ID allowlist and gene blocklist.

Designed to build nested pangene graphs (e.g., core / curated / inclusive tiers)
directly from a single superset miniprot alignment run without re-running miniprot.
"""

from __future__ import annotations

import argparse
import gzip
import os
import sys
from typing import Iterable, List, Set


def load_nonempty_lines(path: str) -> Set[str]:
    items: Set[str] = set()
    with open(path, "rt", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                items.add(s.split()[0])
    return items


def open_in(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")


def open_out(path: str, use_gzip: bool):
    if use_gzip:
        return gzip.open(path, "wt", encoding="utf-8")
    return open(path, "wt", encoding="utf-8")


def paf_stem(path: str) -> str:
    base = os.path.basename(path)
    if base.endswith(".paf.gz"):
        return base[:-7]
    if base.endswith(".paf"):
        return base[:-4]
    if base.endswith(".gz"):
        return base[:-3]
    return base


def filter_pafs(
    paf_paths: Iterable[str],
    allowed_ids: Set[str],
    excluded_genes: Set[str],
    outdir: str,
    use_gzip: bool = False,
) -> List[str]:
    """Filter each PAF/PAF.gz into outdir and return list of written output paths."""
    os.makedirs(outdir, exist_ok=True)
    written: List[str] = []
    total_lines = 0
    kept_lines = 0
    ext = ".paf.gz" if use_gzip else ".paf"

    for paf_path in paf_paths:
        out_path = os.path.join(outdir, paf_stem(paf_path) + ext)
        with open_in(paf_path) as fin, open_out(out_path, use_gzip) as fout:
            for line in fin:
                if not line.strip() or line[0] == "#":
                    continue
                total_lines += 1
                tab = line.find("\t")
                qname = line[:tab] if tab != -1 else line.strip()
                if qname not in allowed_ids:
                    continue
                if excluded_genes:
                    gene = qname.split(":", 1)[0]
                    if gene in excluded_genes:
                        continue
                fout.write(line)
                kept_lines += 1
        written.append(out_path)

    sys.stderr.write(
        f"[pangene_filter_paf] Kept {kept_lines}/{total_lines} alignments across {len(written)} PAF(s)\n"
    )
    return written


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Filter miniprot PAF files by query ID allowlist.")
    p.add_argument("--ids", required=True, help="File with allowed query IDs (one per line)")
    p.add_argument("--exclude-genes", default="", help="Optional file of gene prefixes to exclude")
    p.add_argument("--outdir", required=True, help="Output directory for filtered PAF files")
    p.add_argument("--gzip", action="store_true", default=False, help="Write .paf.gz instead of .paf")
    p.add_argument("pafs", nargs="+", help="Input .paf or .paf.gz files")
    return p


def main() -> None:
    args = build_parser().parse_args()
    allowed_ids = load_nonempty_lines(args.ids)
    excluded_genes = load_nonempty_lines(args.exclude_genes) if args.exclude_genes else set()
    filter_pafs(
        paf_paths=args.pafs,
        allowed_ids=allowed_ids,
        excluded_genes=excluded_genes,
        outdir=args.outdir,
        use_gzip=args.gzip,
    )


if __name__ == "__main__":
    main()
