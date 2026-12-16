#!/usr/bin/env python3
"""Prepare, self-QC filter, merge, and relabel pan-proteomes for pangene.

Subcommands:
  merge   Filter (MT, short AA, internal stop, high X, LQP/partial, TE/ERV,
          optional self-PAF QC), collapse within-source isoforms (match_anchor,
          longest, or all), optionally deduplicate already-anchored gene
          symbols, deduplicate exact sequences across prioritized sources, and
          write provenance + per-source QC summaries.
  relabel Relabel CD-HIT cluster representatives (preserving canonical named
          genes without node collisions and optionally swapping representative
          sequences to the highest-priority member), updating both the FASTA
          and .clstr file and emitting cluster_catalog.tsv, tiered subsets
          (core/curated/inclusive), a QC JSON summary, and a same-symbol
          split table.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import re
import statistics
from collections import Counter, defaultdict
from typing import Dict, Iterable, List, Optional, Set, Tuple

MT_CONTIG_NAMES = {"MT", "CHRM", "CHRMT"}
MT_GENE_NAMES = {
    "ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB",
    "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6",
}
MT_LOCUS_TAG_RE = re.compile(r"^[A-Z0-9]+_(?:mgp|p)\d+$", re.IGNORECASE)
MT_MGP_RE = re.compile(r"^[A-Z0-9]+_mgp\d+$", re.IGNORECASE)
MT_CORE_DESC_RE = re.compile(
    r"\b(?:NADH dehydrogenase subunit|cytochrome c oxidase subunit|cytochrome b|ATP synthase F0 subunit)\b",
    re.IGNORECASE,
)
TE_KEYWORDS = (
    "endogenous retrovirus",
    "retrovirus",
    "retrotransposon",
    "line-1",
    "reverse transcriptase",
    "transposase",
    "gag-pol",
    "pol polyprotein",
    "env polyprotein",
)


def open_text(path: str, mode: str = "rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8")
    return open(path, mode, encoding="utf-8")


def parse_header(header_line: str) -> Tuple[str, str, str]:
    """Return (token, gene_symbol, prot_id) from a FASTA header line (without leading '>')."""
    parts = header_line.strip().split()
    token = parts[0] if parts else ""
    if ":" in token:
        gene, prot_id = token.split(":", 1)
    else:
        gene, prot_id = token, token
    return token, gene, prot_id


def parse_header_contig(header_line: str) -> str:
    """Return optional sequence/chromosome token (2nd whitespace field) if present."""
    parts = header_line.strip().split()
    return parts[1] if len(parts) > 1 else ""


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


def parse_raw_pep_descriptions(path: str) -> Dict[str, str]:
    """Read raw protein FASTA descriptions keyed by protein ID."""
    desc: Dict[str, str] = {}
    with open_text(path, "rt") as f:
        for raw in f:
            if not raw.startswith(">"):
                continue
            parts = raw[1:].strip().split(None, 1)
            if not parts:
                continue
            pid = parts[0].split("|")[0]
            desc[pid] = parts[1] if len(parts) > 1 else ""
    return desc


def parse_gtf_cds_exons(path: str) -> Dict[str, int]:
    """Count CDS exon records per protein_id (or protein_id.protein_version)."""
    exons: Counter = Counter()
    re_pid = re.compile(r'protein_id "([^"]+)"')
    re_pver = re.compile(r'protein_version "([^"]+)"')
    with open_text(path, "rt") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            p = line.split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            m = re_pid.search(p[8])
            if not m:
                continue
            pid = m.group(1)
            mv = re_pver.search(p[8])
            if mv:
                pid = f"{pid}.{mv.group(1)}"
            exons[pid] += 1
    return dict(exons)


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


def detect_mt_contigs(
    raw_entries: List[Tuple[str, str]],
    desc_map: Optional[Dict[str, str]] = None,
) -> Set[str]:
    """Identify mitochondrial contigs in a source FASTA.

    Marks any contig named MT/chrM/chrMT, any contig whose gene symbols
    overlap >= 4 of the 13 standard vertebrate mitochondrial genes, OR any
    small organelle-sized contig (<= 30 loci) with >= 4 mitogenome locus tags
    (*_mgp* / *_p*) or >= 4 core OXPHOS organelle product descriptions.
    """
    mt_contigs: Set[str] = set()
    contig_mt_genes: Dict[str, Set[str]] = defaultdict(set)
    contig_total_genes: Counter = Counter()
    contig_locus_tags: Dict[str, Set[str]] = defaultdict(set)
    contig_core_mt_descs: Dict[str, Set[str]] = defaultdict(set)
    dmap = desc_map or {}
    for header, _ in raw_entries:
        _, gene, prot_id = parse_header(header)
        contig = parse_header_contig(header)
        if not contig:
            continue
        contig_total_genes[contig] += 1
        if contig.upper() in MT_CONTIG_NAMES:
            mt_contigs.add(contig)
        g_up = gene.upper()
        if g_up in MT_GENE_NAMES:
            contig_mt_genes[contig].add(g_up)
        if MT_LOCUS_TAG_RE.match(gene):
            contig_locus_tags[contig].add(g_up)
        desc = dmap.get(prot_id, "")
        if desc and MT_CORE_DESC_RE.search(desc):
            contig_core_mt_descs[contig].add(g_up)
    for contig, genes in contig_mt_genes.items():
        if len(genes) >= 4:
            mt_contigs.add(contig)
    for contig, tot in contig_total_genes.items():
        if tot <= 30 and (
            len(contig_locus_tags[contig]) >= 4
            or len(contig_core_mt_descs[contig]) >= 4
        ):
            mt_contigs.add(contig)
    return mt_contigs


def select_best_isoform_longest(group: List[dict]) -> dict:
    """Pick one isoform per (source, gene), preferring curated NP_ >= 80% max_len."""
    if len(group) == 1:
        return group[0]
    max_len = max(r["aa_len"] for r in group)
    np_candidates = [
        r for r in group
        if r["prot_id"].startswith("NP_") and r["aa_len"] >= 0.80 * max_len
    ]
    pool = np_candidates if np_candidates else group
    pool_sorted = sorted(
        pool,
        key=lambda r: (
            -r["aa_len"],
            0 if r["prot_id"].startswith("NP_") else 1,
            r["prot_id"],
            r["token"],
        ),
    )
    return pool_sorted[0]


def select_best_isoform_match_anchor(
    group: List[dict],
    is_primary_priority: bool,
    target_len: Optional[int],
) -> dict:
    """Pick isoform matching anchor length or NP_/median consensus."""
    if len(group) == 1:
        return group[0]
    if is_primary_priority:
        np_cands = [r for r in group if r["prot_id"].startswith("NP_")]
        if np_cands:
            return sorted(np_cands, key=lambda r: (-r["aa_len"], r["prot_id"], r["token"]))[0]
        lens = sorted(r["aa_len"] for r in group)
        med = lens[len(lens) // 2]
        return sorted(
            group,
            key=lambda r: (
                abs(r["aa_len"] - med),
                0 if r["prot_id"].startswith("NP_") else 1,
                -r["aa_len"],
                r["prot_id"],
                r["token"],
            ),
        )[0]

    if target_len is not None:
        return sorted(
            group,
            key=lambda r: (
                abs(r["aa_len"] - target_len),
                0 if r["prot_id"].startswith("NP_") else 1,
                -r["aa_len"],
                r["prot_id"],
                r["token"],
            ),
        )[0]

    lens = sorted(r["aa_len"] for r in group)
    med = lens[len(lens) // 2]
    return sorted(
        group,
        key=lambda r: (
            abs(r["aa_len"] - med),
            0 if r["prot_id"].startswith("NP_") else 1,
            -r["aa_len"],
            r["prot_id"],
            r["token"],
        ),
    )[0]


def parse_named_path_args(specs: Optional[List[str]], flag: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for spec in specs or []:
        parts = spec.split(":", 1)
        if len(parts) != 2:
            raise ValueError(f"{flag} must be NAME:PATH, got {spec!r}")
        out[parts[0]] = parts[1]
    return out


def cmd_merge(args: argparse.Namespace) -> None:
    parsed_inputs: List[Tuple[str, int, str]] = []
    for spec in args.inputs:
        parts = spec.split(":", 2)
        if len(parts) != 3:
            raise ValueError(f"--inputs must be NAME:PRIORITY:PATH, got {spec!r}")
        parsed_inputs.append((parts[0], int(parts[1]), parts[2]))
    parsed_inputs.sort(key=lambda x: (x[1], x[0]))

    self_pafs = {
        k: parse_self_paf(v)
        for k, v in parse_named_path_args(args.self_paf, "--self-paf").items()
    }
    raw_peps = {
        k: parse_raw_pep_descriptions(v)
        for k, v in parse_named_path_args(args.raw_pep, "--raw-pep").items()
    }
    gtf_exons = {
        k: parse_gtf_cds_exons(v)
        for k, v in parse_named_path_args(args.gtf, "--gtf").items()
    }

    min_priority = min(p for _, p, _ in parsed_inputs)
    anchor_len: Dict[str, int] = {}
    claimed_anchor_symbols: Dict[str, int] = {}

    records: List[dict] = []
    source_stats: Dict[str, dict] = {}

    for source, priority, path in parsed_inputs:
        raw_entries = list(read_fasta(path))
        desc_map = raw_peps.get(source, {})
        mt_contigs = detect_mt_contigs(raw_entries, desc_map=desc_map)
        qc_map = self_pafs.get(source)
        exon_map = gtf_exons.get(source, {})

        stats = source_stats.setdefault(
            source,
            {
                "source": source,
                "priority": priority,
                "raw_records": 0,
                "dropped_mt": 0,
                "dropped_short": 0,
                "dropped_internal_stop": 0,
                "dropped_high_x": 0,
                "dropped_lqp_partial": 0,
                "dropped_te": 0,
                "dropped_self_qc": 0,
                "dropped_anchor_symbol": 0,
                "collapsed_isoforms": 0,
                "dedup_exact_seq": 0,
                "kept_for_cdhit": 0,
                "kept_named": 0,
                "kept_unnamed": 0,
                "kept_lengths": [],
            },
        )

        src_records: List[dict] = []
        for header, raw_seq in raw_entries:
            stats["raw_records"] += 1
            seq = raw_seq.strip().rstrip("*")
            token, gene, prot_id = parse_header(header)
            contig = parse_header_contig(header)
            named = is_named_gene(gene)
            aa_len = len(seq)
            x_frac = (seq.upper().count("X") / aa_len) if aa_len > 0 else 1.0
            desc = desc_map.get(prot_id, "")
            dl = desc.lower()
            n_exons = exon_map.get(prot_id, "")

            qc_status = "not_checked"
            qc_fs = ""
            qc_st = ""
            qc_cov = ""
            passed = True
            drop_reason = ""

            # 1. Hygiene & product-description filters
            is_mt = (
                (contig in mt_contigs)
                or (contig.upper() in MT_CONTIG_NAMES)
                or bool(MT_MGP_RE.match(gene))
            )
            if not args.keep_mt and is_mt:
                passed = False
                drop_reason = "mitochondrial"
                stats["dropped_mt"] += 1
            elif aa_len < args.min_aa:
                passed = False
                drop_reason = "short_aa"
                stats["dropped_short"] += 1
            elif not args.keep_internal_stop and "*" in seq:
                passed = False
                drop_reason = "internal_stop"
                stats["dropped_internal_stop"] += 1
            elif x_frac > args.max_x_frac:
                passed = False
                drop_reason = "high_x"
                stats["dropped_high_x"] += 1
            elif not args.keep_lqp and ("low quality protein" in dl or "partial" in dl):
                passed = False
                drop_reason = "lqp_or_partial"
                stats["dropped_lqp_partial"] += 1
            elif not args.keep_te and any(k in dl for k in TE_KEYWORDS):
                passed = False
                drop_reason = "te_or_erv"
                stats["dropped_te"] += 1

            # 2. Optional self-alignment PAF QC check
            if passed and qc_map is not None:
                hit = qc_map.get(token) or qc_map.get(prot_id)
                if hit is None:
                    qc_status = "unaligned"
                    passed = False
                    drop_reason = "self_unaligned"
                    stats["dropped_self_qc"] += 1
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
                        passed = False
                        drop_reason = ";".join(reasons)
                        stats["dropped_self_qc"] += 1
                    else:
                        qc_status = "pass"

            # 3. Anchor symbol deduplication against strictly higher-priority anchor sources
            if (
                passed
                and args.dedup_anchor_symbols
                and priority >= 2
                and named
                and gene.upper() in claimed_anchor_symbols
                and claimed_anchor_symbols[gene.upper()] < priority
            ):
                passed = False
                drop_reason = "anchor_symbol_covered"
                stats["dropped_anchor_symbol"] += 1

            src_records.append({
                "token": token,
                "gene": gene,
                "prot_id": prot_id,
                "contig": contig,
                "source": source,
                "priority": priority,
                "aa_len": aa_len,
                "is_named": int(named),
                "qc_status": qc_status,
                "qc_fs": qc_fs,
                "qc_st": qc_st,
                "qc_cov": qc_cov,
                "n_exons": n_exons,
                "description": desc,
                "passed_qc": passed,
                "drop_reason": drop_reason,
                "seq": seq,
                "kept": 0,
            })

        # Record anchor symbols and anchor lengths from passing records if priority <= anchor_max_priority
        is_primary_prio = priority == min_priority
        if priority <= args.anchor_max_priority:
            by_named_up: Dict[str, List[dict]] = defaultdict(list)
            for rec in src_records:
                if rec["passed_qc"] and rec["is_named"]:
                    g_up = rec["gene"].upper()
                    by_named_up[g_up].append(rec)
                    prev_p = claimed_anchor_symbols.get(g_up)
                    if prev_p is None or priority < prev_p:
                        claimed_anchor_symbols[g_up] = priority
            for g_up, grp in by_named_up.items():
                if g_up not in anchor_len:
                    nps = [r["aa_len"] for r in grp if r["prot_id"].startswith("NP_")]
                    if nps:
                        anchor_len[g_up] = max(nps)
                    else:
                        lens = sorted(r["aa_len"] for r in grp)
                        anchor_len[g_up] = lens[len(lens) // 2]

        # 4. Within-source isoform collapsing
        if args.isoform_mode != "all":
            by_gene: Dict[str, List[dict]] = defaultdict(list)
            for rec in src_records:
                if rec["passed_qc"]:
                    by_gene[rec["gene"]].append(rec)
            for gene, grp in by_gene.items():
                if len(grp) <= 1:
                    continue
                if args.isoform_mode == "longest":
                    winner = select_best_isoform_longest(grp)
                else:
                    winner = select_best_isoform_match_anchor(
                        grp,
                        is_primary_priority=is_primary_prio,
                        target_len=anchor_len.get(gene.upper()) if is_named_gene(gene) else None,
                    )
                for rec in grp:
                    if rec is not winner:
                        rec["passed_qc"] = False
                        rec["drop_reason"] = "isoform_collapsed"
                        stats["collapsed_isoforms"] += 1

        records.extend(src_records)

    # 5. Exact-sequence deduplication across sources for passing sequences
    by_seq: Dict[str, List[dict]] = defaultdict(list)
    for rec in records:
        if rec["passed_qc"]:
            by_seq[rec["seq"]].append(rec)

    kept_records: List[dict] = []
    for _, grp in by_seq.items():
        grp.sort(key=lambda r: (r["priority"], 0 if r["is_named"] else 1, r["token"]))
        winner = grp[0]
        winner["kept"] = 1
        kept_records.append(winner)
        wstats = source_stats[winner["source"]]
        wstats["kept_for_cdhit"] += 1
        if winner["is_named"]:
            wstats["kept_named"] += 1
        else:
            wstats["kept_unnamed"] += 1
        wstats["kept_lengths"].append(winner["aa_len"])

        for loser in grp[1:]:
            loser["drop_reason"] = f"dup_of:{winner['token']}({winner['source']})"
            source_stats[loser["source"]]["dedup_exact_seq"] += 1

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
            "kept", "drop_reason", "n_exons", "description",
        ])
        for rec in records:
            w.writerow([
                rec["token"], rec.get("out_token", ""), rec["gene"], rec["prot_id"],
                rec["source"], rec["priority"], rec["aa_len"], rec["is_named"],
                rec["qc_status"], rec["qc_fs"], rec["qc_st"], rec["qc_cov"],
                rec["kept"], rec["drop_reason"], rec["n_exons"], rec["description"],
            ])

    if args.out_qc_tsv:
        os.makedirs(os.path.dirname(os.path.abspath(args.out_qc_tsv)), exist_ok=True)
        with open(args.out_qc_tsv, "w", newline="", encoding="utf-8") as qf:
            qw = csv.writer(qf, delimiter="\t")
            qw.writerow([
                "source", "priority", "raw_records", "dropped_mt", "dropped_short",
                "dropped_internal_stop", "dropped_high_x", "dropped_lqp_partial",
                "dropped_te", "dropped_self_qc", "dropped_anchor_symbol",
                "collapsed_isoforms", "dedup_exact_seq", "kept_for_cdhit",
                "kept_named", "kept_unnamed", "median_aa_len",
            ])
            for source, _, _ in parsed_inputs:
                st = source_stats[source]
                med_len = (
                    f"{statistics.median(st['kept_lengths']):.1f}"
                    if st["kept_lengths"] else "0.0"
                )
                qw.writerow([
                    st["source"], st["priority"], st["raw_records"],
                    st["dropped_mt"], st["dropped_short"], st["dropped_internal_stop"],
                    st["dropped_high_x"], st["dropped_lqp_partial"],
                    st["dropped_te"], st["dropped_self_qc"], st["dropped_anchor_symbol"],
                    st["collapsed_isoforms"], st["dedup_exact_seq"],
                    st["kept_for_cdhit"], st["kept_named"], st["kept_unnamed"], med_len,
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


def classify_gene_families(cluster_plans: List[dict]) -> Dict[str, int]:
    """Count clusters belonging to known multi-gene/polymorphic families."""
    patterns = [
        ("OR", re.compile(r"^OR\d")),
        ("ZNF", re.compile(r"^ZNF\d")),
        ("BOLA/HLA", re.compile(r"^(BOLA|HLA)")),
        ("WC1", re.compile(r"^WC1")),
        ("ULBP", re.compile(r"^ULBP")),
        ("PAG", re.compile(r"^PAG\d")),
        ("DEFB", re.compile(r"^DEFB")),
        ("IFN", re.compile(r"^IFN")),
        ("KRT", re.compile(r"^(KRT\d|KRTAP)")),
        ("HIST/H2-H4", re.compile(r"^(HIST|H2A|H2B|H3|H4)")),
    ]
    counts: Dict[str, int] = {name: 0 for name, _ in patterns}
    for cp in cluster_plans:
        g_up = cp["final_gene"].upper()
        for name, rx in patterns:
            if rx.match(g_up):
                counts[name] += 1
    return counts


def format_clstr_lines(cp: dict) -> List[str]:
    """Render updated CD-HIT .clstr lines for one cluster."""
    lines = [f">Cluster {cp['cid']}"]
    seq_rep_tok = cp["seq_rep"]["token"]
    new_rep_tok = cp["new_rep_token"]
    for m in cp["members"]:
        if m["token"] == seq_rep_tok:
            prefix = m["raw_line"].split(">", 1)[0]
            lines.append(f"{prefix}>{new_rep_tok}... *")
        elif m["is_orig_rep"]:
            lines.append(re.sub(r"\.\.\.\s+\*$", "... at 90.00%", m["raw_line"]))
        else:
            lines.append(m["raw_line"])
    return lines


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
                        "aa_len": int(r["aa_len"]) if r.get("aa_len") else 0,
                        "n_exons": r.get("n_exons", ""),
                        "description": r.get("description", ""),
                    }

    # Preload full sequence pool if swapping representative sequences by priority
    all_seqs: Dict[str, Tuple[str, str]] = {}
    if args.all_faa and os.path.exists(args.all_faa):
        for header, seq in read_fasta(args.all_faa):
            tok = header.strip().split()[0]
            rest = header.strip()[len(tok):].strip()
            all_seqs[tok] = (rest, seq)

    in_faa_seqs: Dict[str, Tuple[str, str]] = {}
    for header, seq in read_fasta(args.in_faa):
        tok = header.strip().split()[0]
        rest = header.strip()[len(tok):].strip()
        in_faa_seqs[tok] = (rest, seq)

    clusters = parse_clstr(args.in_clstr)

    # First pass: select ideal gene symbol and sequence representative for each cluster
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
                n_exons = info["n_exons"]
                desc = info["description"]
            else:
                _, gene, prot_id = parse_header(tok)
                src = "primary"
                prio = 1
                named = 1 if is_named_gene(gene) else 0
                n_exons = ""
                desc = ""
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
                "n_exons": n_exons,
                "description": desc,
            })

        # Best gene symbol: prefer named > priority > original rep > length > name
        enriched_sorted = sorted(
            enriched,
            key=lambda x: (
                0 if x["is_named"] else 1,
                x["priority"],
                0 if x["is_orig_rep"] else 1,
                -x["aa_len"],
                x["gene"],
                x["token"],
            ),
        )
        best = enriched_sorted[0]

        if args.prefer_priority_rep_seq and all_seqs:
            seq_rep = sorted(
                enriched,
                key=lambda x: (
                    x["priority"],
                    0 if x["is_named"] else 1,
                    0 if x["prot_id"].startswith("NP_") else 1,
                    0 if x["is_orig_rep"] else 1,
                    -x["aa_len"],
                    x["prot_id"],
                    x["token"],
                ),
            )[0]
        else:
            seq_rep = next((m for m in enriched if m["is_orig_rep"]), enriched[0])

        # Tier assignment
        if min_prio <= args.anchor_max_priority:
            tier = "core"
        elif best["is_named"] or len(sources_present) >= 2:
            tier = "curated"
        else:
            tier = "inclusive"

        cluster_plans.append({
            "cid": cid,
            "members": enriched,
            "orig_rep_token": orig_rep["token"],
            "seq_rep": seq_rep,
            "rep_aa_len": seq_rep["aa_len"],
            "preferred_gene": best["gene"],
            "is_named": best["is_named"],
            "min_prio": min_prio,
            "sources_present": sorted(sources_present),
            "n_members": len(enriched),
            "tier": tier,
        })

    # Assign unique gene prefixes across clusters to prevent pangene node collisions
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
    for idx in claim_order:
        cp = cluster_plans[idx]
        g = cp["preferred_gene"]
        final_gene = g if g not in used_genes else f"{g}_c{cp['cid']}"
        used_genes.add(final_gene)
        new_rep_tok = f"{final_gene}:{cp['seq_rep']['prot_id']}"
        cp["final_gene"] = final_gene
        cp["new_rep_token"] = new_rep_tok

    # Write relabeled representative FASTA
    os.makedirs(os.path.dirname(os.path.abspath(args.out_faa)), exist_ok=True)
    with open_text(args.out_faa, "wt") as out_f:
        for cp in cluster_plans:
            sr = cp["seq_rep"]
            if sr["token"] in all_seqs:
                rest, seq = all_seqs[sr["token"]]
            elif cp["orig_rep_token"] in in_faa_seqs:
                rest, seq = in_faa_seqs[cp["orig_rep_token"]]
            else:
                raise KeyError(f"Sequence not found for {sr['token']} or {cp['orig_rep_token']}")
            new_hdr = f"{cp['new_rep_token']} {rest}".strip()
            out_f.write(f">{new_hdr}\n")
            for i in range(0, len(seq), 80):
                out_f.write(seq[i : i + 80] + "\n")

    # Write relabeled .clstr
    os.makedirs(os.path.dirname(os.path.abspath(args.out_clstr)), exist_ok=True)
    with open(args.out_clstr, "w", encoding="utf-8") as cf:
        for cp in cluster_plans:
            cl_lines = format_clstr_lines(cp)
            cp["clstr_lines"] = cl_lines
            for ln in cl_lines:
                cf.write(ln + "\n")

    # Build and write cluster catalog TSV
    catalog_header = [
        "cluster_id", "rep_header", "gene_symbol", "original_rep_header",
        "n_members", "sources_present", "is_primary_present",
        "is_non_primary_only", "member_genes",
        "tier", "rep_aa_len", "n_exons", "description",
    ]
    for cp in cluster_plans:
        is_prim = 1 if cp["min_prio"] == 1 else 0
        member_genes = ",".join(sorted({m["gene"] for m in cp["members"]}))
        sr = cp["seq_rep"]
        cp["catalog_row"] = [
            cp["cid"], cp["new_rep_token"], cp["final_gene"], cp["orig_rep_token"],
            cp["n_members"], ";".join(cp["sources_present"]), is_prim,
            0 if is_prim else 1, member_genes,
            cp["tier"], cp["rep_aa_len"], sr["n_exons"], sr["description"],
        ]

    os.makedirs(os.path.dirname(os.path.abspath(args.out_catalog)), exist_ok=True)
    with open(args.out_catalog, "w", newline="", encoding="utf-8") as tf:
        w = csv.writer(tf, delimiter="\t")
        w.writerow(catalog_header)
        for cp in cluster_plans:
            w.writerow(cp["catalog_row"])

    # Emit cumulative tiered subset files if requested
    if args.out_tier_prefix:
        prefix = args.out_tier_prefix
        tier_specs = [
            ("core", {"core"}),
            ("curated", {"core", "curated"}),
            ("inclusive", {"core", "curated", "inclusive"}),
        ]
        for tier_name, allowed_tiers in tier_specs:
            tier_cps = [cp for cp in cluster_plans if cp["tier"] in allowed_tiers]
            ids_path = f"{prefix}.tier_{tier_name}.ids"
            clstr_path = f"{prefix}.tier_{tier_name}.clstr"
            cat_path = f"{prefix}.tier_{tier_name}.catalog.tsv"
            os.makedirs(os.path.dirname(os.path.abspath(ids_path)), exist_ok=True)
            with open(ids_path, "w", encoding="utf-8") as idf:
                for cp in tier_cps:
                    idf.write(cp["new_rep_token"] + "\n")
            with open(clstr_path, "w", encoding="utf-8") as tcf:
                for cp in tier_cps:
                    for ln in cp["clstr_lines"]:
                        tcf.write(ln + "\n")
            with open(cat_path, "w", newline="", encoding="utf-8") as ttf:
                tw = csv.writer(ttf, delimiter="\t")
                tw.writerow(catalog_header)
                for cp in tier_cps:
                    tw.writerow(cp["catalog_row"])

    # Identify same-symbol splits across clusters
    gene_cluster_hits: Dict[str, List[Tuple[dict, Set[str], str]]] = defaultdict(list)
    for cp in cluster_plans:
        by_upper: Dict[str, Tuple[Set[str], List[Tuple[int, str]]]] = {}
        for m in cp["members"]:
            if not m["is_named"]:
                continue
            g_up = m["gene"].upper()
            if g_up not in by_upper:
                by_upper[g_up] = (set(), [])
            by_upper[g_up][0].add(m["source"])
            by_upper[g_up][1].append((m["priority"], m["gene"]))
        for g_up, (srcs, prio_names) in by_upper.items():
            best_disp = sorted(prio_names)[0][1]
            gene_cluster_hits[g_up].append((cp, srcs, best_disp))

    split_rows: List[dict] = []
    for g_up, hits in gene_cluster_hits.items():
        if len(hits) < 2:
            continue
        src_cluster_counts: Counter = Counter()
        for _, srcs, _ in hits:
            for s in srcs:
                src_cluster_counts[s] += 1
        split_type = (
            "within_source_paralog"
            if any(cnt >= 2 for cnt in src_cluster_counts.values())
            else "cross_source_only"
        )
        disp_symbol = sorted(
            [(min(m["priority"] for m in cp["members"] if m["gene"].upper() == g_up), disp) for cp, _, disp in hits]
        )[0][1]
        split_rows.append({
            "gene_symbol": disp_symbol,
            "n_clusters": len(hits),
            "cluster_ids": ";".join(cp["cid"] for cp, _, _ in hits),
            "rep_headers": ";".join(cp["new_rep_token"] for cp, _, _ in hits),
            "sources_by_cluster": ";".join(",".join(sorted(srcs)) for _, srcs, _ in hits),
            "aa_lengths_by_cluster": ";".join(str(cp["rep_aa_len"]) for cp, _, _ in hits),
            "split_type": split_type,
        })

    split_rows.sort(
        key=lambda r: (
            0 if r["split_type"] == "cross_source_only" else 1,
            -r["n_clusters"],
            r["gene_symbol"],
        )
    )

    if args.out_splits_tsv:
        os.makedirs(os.path.dirname(os.path.abspath(args.out_splits_tsv)), exist_ok=True)
        with open(args.out_splits_tsv, "w", newline="", encoding="utf-8") as sf:
            sw = csv.writer(sf, delimiter="\t")
            sw.writerow([
                "gene_symbol", "n_clusters", "cluster_ids", "rep_headers",
                "sources_by_cluster", "aa_lengths_by_cluster", "split_type",
            ])
            for r in split_rows:
                sw.writerow([
                    r["gene_symbol"], r["n_clusters"], r["cluster_ids"], r["rep_headers"],
                    r["sources_by_cluster"], r["aa_lengths_by_cluster"], r["split_type"],
                ])

    if args.out_qc_json:
        clusters_per_source: Counter = Counter()
        unique_clusters_per_source: Counter = Counter()
        total_members = 0
        named_clusters = 0
        primary_supported = 0

        for cp in cluster_plans:
            total_members += cp["n_members"]
            if cp["is_named"]:
                named_clusters += 1
            if cp["min_prio"] == 1:
                primary_supported += 1
            for s in cp["sources_present"]:
                clusters_per_source[s] += 1
            if len(cp["sources_present"]) == 1:
                unique_clusters_per_source[cp["sources_present"][0]] += 1

        n_core = sum(1 for cp in cluster_plans if cp["tier"] == "core")
        n_curated_add = sum(1 for cp in cluster_plans if cp["tier"] == "curated")
        n_inclusive_add = sum(1 for cp in cluster_plans if cp["tier"] == "inclusive")
        tier_counts = {
            "core": n_core,
            "curated_add": n_curated_add,
            "inclusive_add": n_inclusive_add,
            "curated_cumulative": n_core + n_curated_add,
            "inclusive_cumulative": n_core + n_curated_add + n_inclusive_add,
        }

        largest = sorted(cluster_plans, key=lambda c: (-c["n_members"], int(c["cid"])))[:20]
        qc_summary = {
            "total_clusters": len(cluster_plans),
            "total_input_members": total_members,
            "named_clusters": named_clusters,
            "unnamed_clusters": len(cluster_plans) - named_clusters,
            "primary_supported_clusters": primary_supported,
            "non_primary_only_clusters": len(cluster_plans) - primary_supported,
            "clusters_per_source": dict(sorted(clusters_per_source.items())),
            "unique_clusters_per_source": dict(sorted(unique_clusters_per_source.items())),
            "tier_counts": tier_counts,
            "n_same_symbol_splits": len(split_rows),
            "n_cross_source_symbol_splits": sum(
                1 for r in split_rows if r["split_type"] == "cross_source_only"
            ),
            "largest_clusters": [
                {
                    "cluster_id": cp["cid"],
                    "rep_header": cp["new_rep_token"],
                    "gene_symbol": cp["final_gene"],
                    "n_members": cp["n_members"],
                    "sources_present": cp["sources_present"],
                    "member_genes": sorted({m["gene"] for m in cp["members"]}),
                }
                for cp in largest
            ],
            "family_counts": classify_gene_families(cluster_plans),
        }
        os.makedirs(os.path.dirname(os.path.abspath(args.out_qc_json)), exist_ok=True)
        with open(args.out_qc_json, "w", encoding="utf-8") as jf:
            json.dump(qc_summary, jf, indent=2)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Prepare and relabel pan-proteomes for pangene.")
    sub = p.add_subparsers(dest="cmd", required=True)

    pm = sub.add_parser("merge", help="Merge, self-QC filter, and deduplicate proteomes")
    pm.add_argument("--inputs", action="append", required=True, help="NAME:PRIORITY:PATH")
    pm.add_argument("--self-paf", action="append", default=[], help="Optional NAME:SELF_PAF_PATH")
    pm.add_argument("--raw-pep", action="append", default=[], help="Optional NAME:RAW_PEP_FAA_GZ")
    pm.add_argument("--gtf", action="append", default=[], help="Optional NAME:GTF_GZ")
    pm.add_argument("--max-self-fs", type=int, default=0)
    pm.add_argument("--max-self-st", type=int, default=0)
    pm.add_argument("--min-self-qcov", type=float, default=0.70)
    pm.add_argument("--isoform-mode", choices=["match_anchor", "longest", "all"], default="match_anchor")
    pm.add_argument("--anchor-max-priority", type=int, default=2)
    pm.add_argument("--dedup-anchor-symbols", action="store_true", default=False)
    pm.add_argument("--min-aa", type=int, default=50)
    pm.add_argument("--keep-internal-stop", action="store_true", default=False)
    pm.add_argument("--max-x-frac", type=float, default=0.05)
    pm.add_argument("--keep-mt", action="store_true", default=False)
    pm.add_argument("--keep-lqp", action="store_true", default=False)
    pm.add_argument("--keep-te", action="store_true", default=False)
    pm.add_argument("--out-faa", required=True)
    pm.add_argument("--out-provenance", required=True)
    pm.add_argument("--out-qc-tsv", default="")
    pm.set_defaults(func=cmd_merge)

    pr = sub.add_parser("relabel", help="Relabel CD-HIT cluster representatives")
    pr.add_argument("--in-faa", required=True)
    pr.add_argument("--in-clstr", required=True)
    pr.add_argument("--provenance", default="")
    pr.add_argument("--all-faa", default="")
    pr.add_argument("--prefer-priority-rep-seq", action="store_true", default=False)
    pr.add_argument("--anchor-max-priority", type=int, default=2)
    pr.add_argument("--out-faa", required=True)
    pr.add_argument("--out-clstr", required=True)
    pr.add_argument("--out-catalog", required=True)
    pr.add_argument("--out-tier-prefix", default="")
    pr.add_argument("--out-qc-json", default="")
    pr.add_argument("--out-splits-tsv", default="")
    pr.set_defaults(func=cmd_relabel)
    return p


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
