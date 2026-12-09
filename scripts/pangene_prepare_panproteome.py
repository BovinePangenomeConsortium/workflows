#!/usr/bin/env python3
"""Prepare, self-QC filter, merge, and relabel pan-proteomes for pangene.

Subcommands:
  merge   Merge one or more pangene-formatted peptide FASTAs with priority order,
          optional self-alignment PAF QC filtering (fs/st/qcov), and exact-sequence
          deduplication.
  relabel Relabel CD-HIT cluster representatives so canonical named genes and
          highest-priority source symbols are preserved without node collisions,
          updating both the FASTA and .clstr file and emitting cluster_catalog.tsv.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
from collections import defaultdict
from typing import Dict, Iterable, List, Optional, Tuple


def open_text(path: str, mode: str = "rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8")
    return open(path, mode, encoding="utf-8")


def parse_header(header_line: str) -> Tuple[str, str, str]:
    """Return (token, gene_symbol, prot_id) from a FASTA header line (without leading '>')."""
    token = header_line.strip().split()[0]
    if ":" in token:
        gene, prot_id = token.split(":", 1)
    else:
        gene, prot_id = token, token
    return token, gene, prot_id


def is_named_gene(gene: str) -> bool:
    if not gene:
        return False
    if gene.startswith("ENSBTAG") or gene.startswith("LOC"):
        return False
    if re.match(r"^ENS[A-Z]*G\d+", gene):
        return False
    return True


def read_fasta(path: str) -> Iterable[Tuple[str, str]]:
    """Yield (header_without_gt, sequence) from a FASTA or .fa.gz file."""
    header: Optional[str] = None
    seq_parts: List[str] = []
    with open_text(path, "rt") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts)
                header = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
        if header is not None:
            yield header, "".join(seq_parts)


def parse_self_paf(path: str) -> Dict[str, Tuple[int, int, float, int]]:
    """Parse miniprot self-alignment PAF into best hit per query:
    qname -> (fs, st, qcov, score).
    """
    best: Dict[str, Tuple[int, int, float, int]] = {}
    with open_text(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            qname = p[0]
            qlen = int(p[1])
            qstart = int(p[2])
            qend = int(p[3])
            nmatch = int(p[9])
            qcov = (qend - qstart) / qlen if qlen > 0 else 0.0
            tags = {}
            for field in p[12:]:
                parts = field.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]
            fs = int(tags.get("fs", 0))
            st = int(tags.get("st", 0))
            score = int(tags.get("AS", tags.get("ms", nmatch)))
            prev = best.get(qname)
            if prev is None or score > prev[3]:
                best[qname] = (fs, st, qcov, score)
    return best


def cmd_merge(args: argparse.Namespace) -> None:
    parsed_inputs: List[Tuple[str, int, str]] = []
    for spec in args.inputs:
        parts = spec.split(":", 2)
        if len(parts) != 3:
            raise ValueError(f"--inputs must be NAME:PRIORITY:PATH, got {spec!r}")
        parsed_inputs.append((parts[0], int(parts[1]), parts[2]))

    self_pafs: Dict[str, Dict[str, Tuple[int, int, float, int]]] = {}
    for spec in args.self_paf or []:
        parts = spec.split(":", 1)
        if len(parts) != 2:
            raise ValueError(f"--self-paf must be NAME:PATH, got {spec!r}")
        self_pafs[parts[0]] = parse_self_paf(parts[1])

    records = []
    for source, priority, path in parsed_inputs:
        qc_map = self_pafs.get(source)
        for header, seq in read_fasta(path):
            token, gene, prot_id = parse_header(header)
            named = is_named_gene(gene)
            aa_len = len(seq)
            qc_status = "not_checked"
            qc_fs = ""
            qc_st = ""
            qc_cov = ""
            passed_qc = True
            drop_reason = ""

            if qc_map is not None:
                hit = qc_map.get(token) or qc_map.get(prot_id)
                if hit is None:
                    qc_status = "unaligned"
                    passed_qc = False
                    drop_reason = "self_unaligned"
                else:
                    fs, st, qcov, _ = hit
                    qc_fs = str(fs)
                    qc_st = str(st)
                    qc_cov = f"{qcov:.4f}"
                    reasons = []
                    if fs > args.max_self_fs:
                        reasons.append(f"fs={fs}>{args.max_self_fs}")
                    if st > args.max_self_st:
                        reasons.append(f"st={st}>{args.max_self_st}")
                    if qcov < args.min_self_qcov:
                        reasons.append(f"qcov={qcov:.3f}<{args.min_self_qcov}")
                    if reasons:
                        qc_status = "fail"
                        passed_qc = False
                        drop_reason = ";".join(reasons)
                    else:
                        qc_status = "pass"

            records.append({
                "token": token,
                "gene": gene,
                "prot_id": prot_id,
                "source": source,
                "priority": priority,
                "aa_len": aa_len,
                "is_named": int(named),
                "qc_status": qc_status,
                "qc_fs": qc_fs,
                "qc_st": qc_st,
                "qc_cov": qc_cov,
                "passed_qc": passed_qc,
                "drop_reason": drop_reason,
                "seq": seq,
                "kept": 0,
            })

    # Exact-sequence deduplication across sources for QC-passing sequences
    by_seq: Dict[str, List[dict]] = defaultdict(list)
    for rec in records:
        if rec["passed_qc"]:
            by_seq[rec["seq"]].append(rec)

    kept_records: List[dict] = []
    for seq, grp in by_seq.items():
        grp.sort(key=lambda r: (r["priority"], 0 if r["is_named"] else 1, r["token"]))
        winner = grp[0]
        winner["kept"] = 1
        kept_records.append(winner)
        for loser in grp[1:]:
            loser["drop_reason"] = f"dup_of:{winner['token']}({winner['source']})"

    # Ensure unique FASTA tokens across kept records
    seen_tokens: Dict[str, int] = defaultdict(int)
    kept_records.sort(key=lambda r: (r["priority"], 0 if r["is_named"] else 1, -r["aa_len"], r["token"]))

    os.makedirs(os.path.dirname(os.path.abspath(args.out_faa)), exist_ok=True)
    with open_text(args.out_faa, "wt") as out_f:
        for rec in kept_records:
            tok = rec["token"]
            seen_tokens[tok] += 1
            if seen_tokens[tok] > 1:
                tok = f"{rec['gene']}:{rec['prot_id']}_{rec['source']}_{seen_tokens[tok]}"
                rec["out_token"] = tok
            else:
                rec["out_token"] = tok
            out_f.write(f">{tok} src={rec['source']} prio={rec['priority']}\n")
            seq = rec["seq"]
            for i in range(0, len(seq), 80):
                out_f.write(seq[i : i + 80] + "\n")

    os.makedirs(os.path.dirname(os.path.abspath(args.out_provenance)), exist_ok=True)
    with open(args.out_provenance, "w", newline="", encoding="utf-8") as pf:
        w = csv.writer(pf, delimiter="\t")
        w.writerow([
            "protein_header", "out_header", "gene_symbol", "protein_id",
            "source", "priority", "aa_len", "is_named",
            "self_qc_status", "self_fs", "self_st", "self_qcov",
            "kept", "drop_reason",
        ])
        for rec in records:
            w.writerow([
                rec["token"], rec.get("out_token", ""), rec["gene"], rec["prot_id"],
                rec["source"], rec["priority"], rec["aa_len"], rec["is_named"],
                rec["qc_status"], rec["qc_fs"], rec["qc_st"], rec["qc_cov"],
                rec["kept"], rec["drop_reason"],
            ])


def parse_clstr(path: str) -> List[Tuple[str, List[dict]]]:
    """Parse CD-HIT .clstr file into [(cluster_id, [member_dicts]), ...]."""
    clusters: List[Tuple[str, List[dict]]] = []
    cur_id: Optional[str] = None
    cur_members: List[dict] = []
    pat = re.compile(r"^\d+\s+(\d+)aa,\s+>([^\s]+?)\.\.\.\s+(.*)$")
    with open(path, "rt", encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if line.startswith(">Cluster "):
                if cur_id is not None:
                    clusters.append((cur_id, cur_members))
                cur_id = line.split()[1]
                cur_members = []
            elif line.strip():
                m = pat.match(line.strip())
                if not m:
                    continue
                aa_len = int(m.group(1))
                tok = m.group(2)
                tail = m.group(3)
                is_rep = tail.strip() == "*"
                cur_members.append({
                    "raw_line": line,
                    "token": tok,
                    "aa_len": aa_len,
                    "is_orig_rep": is_rep,
                })
        if cur_id is not None:
            clusters.append((cur_id, cur_members))
    return clusters


def cmd_relabel(args: argparse.Namespace) -> None:
    # Load provenance if supplied
    prov_by_token: Dict[str, dict] = {}
    if args.provenance and os.path.exists(args.provenance):
        with open(args.provenance, "r", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["kept"] == "1":
                    key = r["out_header"] or r["protein_header"]
                    prov_by_token[key] = {
                        "gene": r["gene_symbol"],
                        "prot_id": r["protein_id"],
                        "source": r["source"],
                        "priority": int(r["priority"]),
                        "is_named": int(r["is_named"]),
                    }

    clusters = parse_clstr(args.in_clstr)

    # First pass: select ideal gene symbol for each cluster
    # Order clusters so largest / primary-source / named clusters claim symbols first
    cluster_plans = []
    for cid, members in clusters:
        orig_reps = [m for m in members if m["is_orig_rep"]]
        orig_rep = orig_reps[0] if orig_reps else members[0]

        enriched = []
        sources_present = set()
        min_prio = 999
        for m in members:
            tok = m["token"]
            if tok in prov_by_token:
                info = prov_by_token[tok]
                gene = info["gene"]
                prot_id = info["prot_id"]
                src = info["source"]
                prio = info["priority"]
                named = info["is_named"]
            else:
                _, gene, prot_id = parse_header(tok)
                src = "primary"
                prio = 1
                named = 1 if is_named_gene(gene) else 0
            sources_present.add(src)
            if prio < min_prio:
                min_prio = prio
            enriched.append({
                **m,
                "gene": gene,
                "prot_id": prot_id,
                "source": src,
                "priority": prio,
                "is_named": named,
            })

        # Best gene symbol: prefer named > priority > original rep > length > name
        enriched_sorted = sorted(
            enriched,
            key=lambda x: (0 if x["is_named"] else 1, x["priority"], 0 if x["is_orig_rep"] else 1, -x["aa_len"], x["gene"], x["token"]),
        )
        best = enriched_sorted[0]
        _, orig_gene, orig_prot = parse_header(orig_rep["token"])
        cluster_plans.append({
            "cid": cid,
            "members": enriched,
            "orig_rep_token": orig_rep["token"],
            "orig_prot_id": orig_prot,
            "preferred_gene": best["gene"],
            "is_named": best["is_named"],
            "min_prio": min_prio,
            "sources_present": sorted(sources_present),
            "n_members": len(enriched),
        })

    # Assign unique gene prefixes across clusters to prevent pangene node collisions
    # Higher-priority / named / larger clusters get the bare symbol; subsequent collisions get _c{cid}
    claim_order = sorted(
        range(len(cluster_plans)),
        key=lambda idx: (
            cluster_plans[idx]["min_prio"],
            0 if cluster_plans[idx]["is_named"] else 1,
            -cluster_plans[idx]["n_members"],
            int(cluster_plans[idx]["cid"]),
        ),
    )
    used_genes: set = set()
    rep_remap: Dict[str, str] = {}
    for idx in claim_order:
        cp = cluster_plans[idx]
        g = cp["preferred_gene"]
        final_gene = g if g not in used_genes else f"{g}_c{cp['cid']}"
        used_genes.add(final_gene)
        new_rep_tok = f"{final_gene}:{cp['orig_prot_id']}"
        cp["final_gene"] = final_gene
        cp["new_rep_token"] = new_rep_tok
        rep_remap[cp["orig_rep_token"]] = new_rep_tok

    # Write relabeled representative FASTA (keeping original longest rep sequence)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_faa)), exist_ok=True)
    with open_text(args.out_faa, "wt") as out_f:
        for header, seq in read_fasta(args.in_faa):
            tok = header.strip().split()[0]
            rest = header.strip()[len(tok):].strip()
            new_tok = rep_remap.get(tok, tok)
            new_hdr = f"{new_tok} {rest}".strip()
            out_f.write(f">{new_hdr}\n")
            for i in range(0, len(seq), 80):
                out_f.write(seq[i : i + 80] + "\n")

    # Write relabeled .clstr (updating representative lines so pangene.js gfa2matrix -d matches)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_clstr)), exist_ok=True)
    with open(args.out_clstr, "w", encoding="utf-8") as cf:
        for cp in cluster_plans:
            cf.write(f">Cluster {cp['cid']}\n")
            for m in cp["members"]:
                if m["is_orig_rep"]:
                    old = f">{m['token']}..."
                    new = f">{cp['new_rep_token']}..."
                    cf.write(m["raw_line"].replace(old, new, 1) + "\n")
                else:
                    cf.write(m["raw_line"] + "\n")

    # Write cluster catalog TSV
    os.makedirs(os.path.dirname(os.path.abspath(args.out_catalog)), exist_ok=True)
    with open(args.out_catalog, "w", newline="", encoding="utf-8") as tf:
        w = csv.writer(tf, delimiter="\t")
        w.writerow([
            "cluster_id", "rep_header", "gene_symbol", "original_rep_header",
            "n_members", "sources_present", "is_primary_present",
            "is_non_primary_only", "member_genes",
        ])
        for cp in cluster_plans:
            is_prim = 1 if cp["min_prio"] == 1 else 0
            member_genes = ",".join(sorted({m["gene"] for m in cp["members"]}))
            w.writerow([
                cp["cid"], cp["new_rep_token"], cp["final_gene"], cp["orig_rep_token"],
                cp["n_members"], ";".join(cp["sources_present"]), is_prim,
                0 if is_prim else 1, member_genes,
            ])


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Prepare and relabel pan-proteomes for pangene.")
    sub = p.add_subparsers(dest="cmd", required=True)

    pm = sub.add_parser("merge", help="Merge, self-QC filter, and deduplicate proteomes")
    pm.add_argument("--inputs", action="append", required=True, help="NAME:PRIORITY:PATH")
    pm.add_argument("--self-paf", action="append", default=[], help="Optional NAME:SELF_PAF_PATH")
    pm.add_argument("--max-self-fs", type=int, default=0)
    pm.add_argument("--max-self-st", type=int, default=0)
    pm.add_argument("--min-self-qcov", type=float, default=0.70)
    pm.add_argument("--out-faa", required=True)
    pm.add_argument("--out-provenance", required=True)
    pm.set_defaults(func=cmd_merge)

    pr = sub.add_parser("relabel", help="Relabel CD-HIT cluster representatives")
    pr.add_argument("--in-faa", required=True)
    pr.add_argument("--in-clstr", required=True)
    pr.add_argument("--provenance", default="")
    pr.add_argument("--all-faa", default="")
    pr.add_argument("--out-faa", required=True)
    pr.add_argument("--out-clstr", required=True)
    pr.add_argument("--out-catalog", required=True)
    pr.set_defaults(func=cmd_relabel)
    return p


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
