#!/usr/bin/env python3
"""Validate candidate pangene loci directly from miniprot PAF/PAF.gz alignments.

Extracts exon/intron counts (via '~' splice operations in cg:Z), amino-acid identity,
query coverage, frameshifts (fs:i), in-frame stop codons (st:i), and multi-copy ranks
to distinguish processed retrocopies (n_introns == 0) from DNA-mediated segmental
duplications, and sequence divergence from true deletions.
"""

from __future__ import annotations

import argparse
import csv
import glob
import gzip
import os
import re
from collections import defaultdict
from typing import Dict, List, Set


def open_text(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")


def infer_sample_name(path: str) -> str:
    base = os.path.basename(path)
    return base.split(".", 1)[0]


def count_introns_from_cg(cg: str) -> int:
    """Count splice/intron operators (~) in miniprot cg:Z cigar string."""
    if not cg:
        return 0
    return len(re.findall(r"\d+~", cg))


def parse_target_genes(genes_arg: str, gene_file: str) -> Set[str]:
    targets: Set[str] = set()
    if genes_arg:
        for g in genes_arg.split(","):
            g = g.strip()
            if g:
                targets.add(g)
    if gene_file:
        with open(gene_file, "r", encoding="utf-8") as f:
            for line in f:
                g = line.strip()
                if g and not g.startswith("#"):
                    targets.add(g)
    return targets


def validate_pafs(
    paf_paths: List[str],
    target_genes: Set[str],
    min_qcov: float,
    include_cs: bool = False,
) -> List[dict]:
    rows: List[dict] = []
    for path in paf_paths:
        sample = infer_sample_name(path)
        per_gene_hits: Dict[str, List[dict]] = defaultdict(list)
        with open_text(path) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 12:
                    continue
                qname = p[0]
                gene = qname.split(":", 1)[0]
                if target_genes and gene not in target_genes and qname not in target_genes:
                    continue
                qlen = int(p[1])
                qstart = int(p[2])
                qend = int(p[3])
                strand = p[4]
                tname = p[5]
                tlen = int(p[6])
                tstart = int(p[7])
                tend = int(p[8])
                nmatch = int(p[9])
                alen = int(p[10])
                qcov = (qend - qstart) / qlen if qlen > 0 else 0.0
                if qcov < min_qcov:
                    continue
                aa_id = nmatch / alen if alen > 0 else 0.0

                tags: Dict[str, str] = {}
                for field in p[12:]:
                    parts = field.split(":", 2)
                    if len(parts) == 3:
                        tags[parts[0]] = parts[2]

                cg = tags.get("cg", "")
                n_introns = count_introns_from_cg(cg)
                fs = int(tags.get("fs", 0))
                st = int(tags.get("st", 0))
                as_score = int(tags.get("AS", 0))
                ms_score = int(tags.get("ms", 0))
                rk_tag = tags.get("rk", tags.get("rl", ""))

                rec = {
                    "sample": sample,
                    "gene": gene,
                    "query_id": qname,
                    "qlen": qlen,
                    "qstart": qstart,
                    "qend": qend,
                    "qcov": round(qcov, 4),
                    "strand": strand,
                    "tname": tname,
                    "tlen": tlen,
                    "tstart": tstart,
                    "tend": tend,
                    "nmatch": nmatch,
                    "alen": alen,
                    "aa_identity": round(aa_id, 4),
                    "rank": rk_tag,
                    "AS": as_score,
                    "ms": ms_score,
                    "n_introns": n_introns,
                    "n_exons": n_introns + 1,
                    "fs": fs,
                    "st": st,
                    "copy_mechanism": "intronless_or_single_exon" if n_introns == 0 else "multi_exon",
                }
                if include_cs:
                    cs = tags.get("cs", "")
                    rec["cs_snippet"] = cs[:120]
                per_gene_hits[gene].append(rec)

        for gene, hits in per_gene_hits.items():
            hits.sort(key=lambda r: (r["AS"], r["ms"], r["nmatch"]), reverse=True)
            for idx, h in enumerate(hits, 1):
                if h["rank"] == "":
                    h["rank"] = str(idx)
                rows.append(h)

    rows.sort(key=lambda r: (r["gene"], r["sample"], -r["AS"]))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect miniprot PAF alignments for candidate pangene loci.")
    parser.add_argument("--pafs", nargs="*", default=[], help="Input .paf or .paf.gz files")
    parser.add_argument("--paf-dir", default="", help="Optional directory to glob for PAF files")
    parser.add_argument("--glob", default="*.paf.gz", help="Glob pattern within --paf-dir")
    parser.add_argument("--genes", default="", help="Comma-separated gene symbols to extract")
    parser.add_argument("--gene-file", default="", help="File with one gene symbol per line")
    parser.add_argument("--min-qcov", type=float, default=0.30)
    parser.add_argument("--include-cs", action="store_true")
    parser.add_argument("--out", required=True, help="Output TSV path")
    args = parser.parse_args()

    paf_paths = list(args.pafs)
    if args.paf_dir:
        paf_paths.extend(sorted(glob.glob(os.path.join(args.paf_dir, args.glob))))
    if not paf_paths:
        raise SystemExit("No PAF input files supplied via --pafs or --paf-dir.")

    targets = parse_target_genes(args.genes, args.gene_file)
    rows = validate_pafs(paf_paths, targets, args.min_qcov, include_cs=args.include_cs)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fieldnames = [
        "sample", "gene", "query_id", "qlen", "qstart", "qend", "qcov",
        "strand", "tname", "tlen", "tstart", "tend", "nmatch", "alen", "aa_identity",
        "rank", "AS", "ms", "n_introns", "n_exons", "fs", "st", "copy_mechanism",
    ]
    if args.include_cs:
        fieldnames.append("cs_snippet")
    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
