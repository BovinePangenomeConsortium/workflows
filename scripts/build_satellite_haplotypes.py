#!/usr/bin/env python3
"""Assembly-error-robust monomer haplotypes, NJ dendrograms, and linked-SNP splits.

Orients and circularly rotates per-sample SRF consensus monomers from `Bovinae.csv`
onto family representatives, masks homopolymer runs (>=4 bp) and homopolymer indels,
collapses non-homopolymer monomer haplotypes, tests length-vs-SNP associations
(e.g., 1400/1401 bp, 1413/1414 bp, 686/685 bp), builds Saitou-Nei NJ Newick trees,
and summarizes direct-assembly BTSAT1 7A+G haplotypes by lineage and chromosome.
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
import difflib
import io
import math
import statistics
from collections.abc import Sequence
from compression import gzip, zstd
from dataclasses import dataclass, field
from itertools import chain
from pathlib import Path

_RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_BOS_TAURUS_GROUP: frozenset[str] = frozenset(
    {"Bos taurus", "Bos indicus", "Bos taurus x Bos indicus"}
)
_BISON_SPECIES: frozenset[str] = frozenset({"Bison bison", "Bison bonasus"})
_YAK_SPECIES: frozenset[str] = frozenset({"Bos grunniens", "Bos mutus"})
_BIBOS_SPECIES: frozenset[str] = frozenset(
    {"Bos gaurus", "Bos frontalis", "Bos javanicus"}
)
_LINEAGES = ("Taurine", "Admixed", "Indicine", "Bison", "Yak", "Bibos", "Bubalus")


@dataclass(slots=True)
class SampleInfo:
    sample: str
    species: str = "unknown"
    lineage: str = "Unknown"
    genome_gb: float = float("nan")
    snps: float = float("nan")
    snp_pc1: float = float("nan")


@dataclass(slots=True)
class TargetSpec:
    name: str
    level: str  # "subfamily" or "family"
    match_id: str
    catalog_id: str
    min_len: int
    max_len: int
    desc: str


_TARGETS: tuple[TargetSpec, ...] = (
    TargetSpec("C01_S01_monomer", "subfamily", "C01_S01", "C01_S01_L1401", 1370, 1435, "SAT1.715 Taurine/Indicine monomers"),
    TargetSpec("C01_all_monomer", "family", "C01", "C01_S01_L1401", 1370, 1435, "SAT1.715 family monomers (incl. Bison 1404/1406)"),
    TargetSpec("C02_S01_monomer", "subfamily", "C02_S01", "C02_S01_L2387", 2300, 2460, "SAT1.706 / SATIII 2387 bp repeat"),
    TargetSpec("C03_S01_monomer", "subfamily", "C03_S01", "C03_S01_L1414", 1380, 1450, "SAT1.711a 1413/1414 bp repeat"),
    TargetSpec("C04_S01_monomer", "subfamily", "C04_S01", "C04_S01_L3813", 3750, 3900, "SAT1.709 / SATIV 3.8 kb repeat"),
    TargetSpec("C05_S01_monomer", "subfamily", "C05_S01", "C05_S01_L686", 650, 720, "SAT1.723 / SATII 686/685 bp repeat"),
    TargetSpec("C06_all_monomer", "family", "C06", "C06_S01_L1601", 1550, 1650, "C06 1601 bp Bovinae satellite"),
    TargetSpec("C16_S01_monomer", "subfamily", "C16_S01", "C16_S01_L1414", 1380, 1450, "chrX-specific 1414 bp repeat"),
)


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


def assign_lineage(species: str, snps: float) -> str:
    if species in _BOS_TAURUS_GROUP:
        if math.isnan(snps):
            return "Bos_unknown_SNP"
        if snps < 6_000_000:
            return "Taurine"
        if snps < 10_500_000:
            return "Admixed"
        if snps < 16_000_000:
            return "Indicine"
        return "Bos_gt16M"
    if species in _BISON_SPECIES:
        return "Bison"
    if species in _YAK_SPECIES:
        return "Yak"
    if species in _BIBOS_SPECIES:
        return "Bibos"
    if species == "Bubalus bubalis":
        return "Bubalus"
    return species.replace(" ", "_") if species != "unknown" else "Unknown"


def load_sample_info(
    meta_path: Path, qc_path: Path | None, eigenvec_path: Path | None
) -> dict[str, SampleInfo]:
    samples: dict[str, SampleInfo] = {}
    alias: dict[str, str] = {}

    def ensure(sid: str) -> SampleInfo:
        rec = samples.get(sid)
        if rec is None:
            rec = SampleInfo(sample=sid)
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

    if qc_path and qc_path.exists():
        for row in read_delimited(qc_path):
            raw_sid = resolve_sample_id(row)
            if not raw_sid:
                continue
            sid = alias.get(raw_sid, raw_sid)
            rec = ensure(sid)
            gs = safe_float(row.get("genome size"))
            if not math.isnan(gs):
                rec.genome_gb = gs / 1e9 if gs > 1e6 else gs
            snps = safe_float(row.get("SNPs"))
            if not math.isnan(snps):
                rec.snps = snps

    if eigenvec_path and eigenvec_path.exists():
        with open_text(eigenvec_path) as fin:
            id_col = 0
            pc1_col = 1
            seen_hdr = False
            for raw in fin:
                line = raw.lstrip("\ufeff").strip()
                if not line:
                    continue
                toks = line.split()
                if line.startswith("#") or (
                    not seen_hdr and any(t.upper() in ("IID", "FID", "PC1") for t in toks)
                ):
                    up = [t.lstrip("#").upper() for t in toks]
                    id_col = up.index("IID") if "IID" in up else 0
                    pc1_col = up.index("PC1") if "PC1" in up else id_col + 1
                    seen_hdr = True
                    continue
                if len(toks) > max(id_col, pc1_col):
                    sid = alias.get(toks[id_col], toks[id_col])
                    ensure(sid).snp_pc1 = safe_float(toks[pc1_col])

    for rec in samples.values():
        rec.lineage = assign_lineage(rec.species, rec.snps)
    return samples


def load_catalog_seqs(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    with open_text(path) as fin:
        for line in fin:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf).upper()
                cur = s[1:].split()[0]
                buf = []
            else:
                buf.append(s)
        if cur is not None:
            out[cur] = "".join(buf).upper()
    return out


def homopolymer_mask(seq: str, min_run: int = 4) -> list[bool]:
    n = len(seq)
    mask = [False] * n
    i = 0
    while i < n:
        j = i + 1
        while j < n and seq[j] == seq[i]:
            j += 1
        if j - i >= min_run:
            for k in range(i, j):
                mask[k] = True
        i = j
    return mask


def is_homopolymer_base_near(ref: str, pos: int, str_ins: str, min_flank_run: int = 3) -> bool:
    if not str_ins or len(set(str_ins)) != 1:
        return False
    ch = str_ins[0]
    # Check left and right in ref around pos
    left = pos - 1
    lrun = 0
    while left >= 0 and ref[left] == ch:
        lrun += 1
        left -= 1
    right = pos
    rrun = 0
    while right < len(ref) and ref[right] == ch:
        rrun += 1
        right += 1
    return (lrun + rrun) >= min_flank_run


def rotate_fine(seq: str, ref: str) -> str:
    best = seq
    best_r = -1.0
    n = len(seq)
    win = min(160, n, len(ref))
    r_head, r_tail = ref[:win], ref[-win:]
    for d in (0, -1, 1, -2, 2, -3, 3, -4, 4, -5, 5):
        sh = d % n
        cand = seq[sh:] + seq[:sh]
        r = (
            difflib.SequenceMatcher(None, r_head, cand[:win], autojunk=False).ratio()
            + difflib.SequenceMatcher(None, r_tail, cand[-win:], autojunk=False).ratio()
        )
        if r > best_r + 1e-9:
            best_r = r
            best = cand
    return best


def project_to_ref(
    ref: str, qry: str, hp_mask: Sequence[bool]
) -> tuple[list[str], list[tuple[int, str, str]], list[tuple[int, str, str]], float]:
    """Align qry to ref, returning (aligned_ref_bases, hp_indels, non_hp_indels, similarity)."""
    sm = difflib.SequenceMatcher(None, ref, qry, autojunk=False)
    aligned = ["-"] * len(ref)
    hp_indels: list[tuple[int, str, str]] = []
    non_hp_indels: list[tuple[int, str, str]] = []

    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            for off in range(i2 - i1):
                aligned[i1 + off] = ref[i1 + off]
        elif tag == "replace":
            rsub = ref[i1:i2]
            qsub = qry[j1:j2]
            mlen = min(len(rsub), len(qsub))
            for off in range(mlen):
                aligned[i1 + off] = qsub[off]
            if len(qsub) > mlen:
                extra = qsub[mlen:]
                pos = i1 + mlen
                if is_homopolymer_base_near(ref, pos, extra):
                    hp_indels.append((pos, "I", extra))
                else:
                    non_hp_indels.append((pos, "I", extra))
            elif len(rsub) > mlen:
                deleted = rsub[mlen:]
                pos = i1 + mlen
                if all(hp_mask[k] for k in range(pos, i2)) or is_homopolymer_base_near(ref, pos, deleted):
                    hp_indels.append((pos, "D", deleted))
                else:
                    non_hp_indels.append((pos, "D", deleted))
        elif tag == "delete":
            deleted = ref[i1:i2]
            if all(hp_mask[k] for k in range(i1, i2)) or is_homopolymer_base_near(ref, i1, deleted):
                hp_indels.append((i1, "D", deleted))
            else:
                non_hp_indels.append((i1, "D", deleted))
        elif tag == "insert":
            ins = qry[j1:j2]
            if (0 <= i1 < len(ref) and hp_mask[i1]) or is_homopolymer_base_near(ref, i1, ins):
                hp_indels.append((i1, "I", ins))
            else:
                non_hp_indels.append((i1, "I", ins))
    return aligned, hp_indels, non_hp_indels, sm.ratio()


def neighbor_joining_newick(labels: list[str], dist: list[list[float]]) -> str:
    """Exact Saitou-Nei Neighbor-Joining clustering returning a Newick string."""
    n = len(labels)
    if n == 0:
        return ";"
    if n == 1:
        return f"{labels[0]}:0.0;"
    if n == 2:
        d = max(0.0, dist[0][1]) * 0.5
        return f"({labels[0]}:{d:.6f},{labels[1]}:{d:.6f});"

    active = list(range(n))
    nodes: dict[int, str] = {i: labels[i] for i in range(n)}
    dmat: dict[tuple[int, int], float] = {}
    for i in range(n):
        for j in range(i + 1, n):
            dmat[(i, j)] = dmat[(j, i)] = dist[i][j]
    next_id = n

    while len(active) > 2:
        m = len(active)
        row_sum = {u: sum(dmat[(u, v)] for v in active if v != u) for u in active}
        best_q = float("inf")
        pair = (active[0], active[1])
        for ai in range(m):
            u = active[ai]
            for aj in range(ai + 1, m):
                v = active[aj]
                q = (m - 2) * dmat[(u, v)] - row_sum[u] - row_sum[v]
                if q < best_q:
                    best_q = q
                    pair = (u, v)
        u, v = pair
        duv = dmat[(u, v)]
        bu = max(0.0, 0.5 * duv + (row_sum[u] - row_sum[v]) / (2.0 * (m - 2)))
        bv = max(0.0, duv - bu)
        new_node = f"({nodes[u]}:{bu:.6f},{nodes[v]}:{bv:.6f})"
        nodes[next_id] = new_node
        remaining = [w for w in active if w != u and w != v]
        for w in remaining:
            dw = max(0.0, 0.5 * (dmat[(u, w)] + dmat[(v, w)] - duv))
            dmat[(next_id, w)] = dmat[(w, next_id)] = dw
        active = remaining + [next_id]
        next_id += 1

    u, v = active
    last_d = max(0.0, dmat[(u, v)]) * 0.5
    return f"({nodes[u]}:{last_d:.6f},{nodes[v]}:{last_d:.6f});"


def safe_tip(text: str) -> str:
    return "".join(c if (c.isalnum() or c in "._-") else "_" for c in text)


def analyze_target(
    spec: TargetSpec,
    rep_seq: str,
    member_rows: list[dict[str, str]],
    raw_seqs: dict[tuple[str, str], str],
    samples_info: dict[str, SampleInfo],
    trees_dir: Path,
) -> dict[str, str] | None:
    # Select highest-bp sequence per sample matching spec & length range
    best_per_sample: dict[str, tuple[int, dict[str, str]]] = {}
    for r in member_rows:
        key_val = r["subfamily_id"] if spec.level == "subfamily" else r["family_id"]
        if key_val != spec.match_id:
            continue
        slen = safe_int(r["length"])
        if not (spec.min_len <= slen <= spec.max_len):
            continue
        samp = r["sample"]
        bp = safe_int(r["bp"])
        if (samp, r["contig"]) not in raw_seqs:
            continue
        prev = best_per_sample.get(samp)
        if prev is None or bp > prev[0]:
            best_per_sample[samp] = (bp, r)

    if len(best_per_sample) < 4:
        return None

    hp_mask = homopolymer_mask(rep_seq, min_run=4)
    unmasked_idx = [i for i, m in enumerate(hp_mask) if not m]
    hp_idx = [i for i, m in enumerate(hp_mask) if m]

    sample_records: list[dict] = []
    for samp in sorted(best_per_sample):
        bp, r = best_per_sample[samp]
        raw = raw_seqs[(samp, r["contig"])]
        b = revcomp(raw) if r["strand_vs_rep"] == "-" else raw
        sh = safe_int(r["shift_vs_rep"]) % len(b)
        rot0 = b[sh:] + b[:sh]
        rot = rotate_fine(rot0, rep_seq)
        aligned, hp_ind, non_hp_ind, sim = project_to_ref(rep_seq, rot, hp_mask)

        unmasked_sig_chars = [aligned[i] for i in unmasked_idx]
        # Canonical haplotype key uses unmasked bases + sorted non-HP indels
        hap_vec = tuple(unmasked_sig_chars)
        non_hp_indel_sig = ";".join(f"{p}:{t}{s}" for p, t, s in sorted(non_hp_ind))
        hap_full_key = (hap_vec, non_hp_indel_sig)

        n_unmasked_snps = sum(
            1 for i in unmasked_idx if aligned[i] != "-" and aligned[i] != rep_seq[i]
        )
        n_hp_events = len(hp_ind) + sum(
            1 for i in hp_idx if aligned[i] != "-" and aligned[i] != rep_seq[i]
        )
        sinfo = samples_info.get(samp, SampleInfo(sample=samp))
        sample_records.append(
            {
                "sample": samp,
                "lineage": sinfo.lineage,
                "length": len(raw),
                "bp": bp,
                "sim": sim,
                "aligned": aligned,
                "hap_vec": hap_vec,
                "hap_key": hap_full_key,
                "non_hp_indel_sig": non_hp_indel_sig or "none",
                "n_unmasked_snps": n_unmasked_snps,
                "n_hp_events": n_hp_events,
                "n_non_hp_indels": len(non_hp_ind),
            }
        )

    # Collapse identical homopolymer-masked haplotypes
    hap_groups: collections.defaultdict[tuple, list[dict]] = collections.defaultdict(list)
    for rec in sample_records:
        hap_groups[rec["hap_key"]].append(rec)

    sorted_haps = sorted(
        hap_groups.items(),
        key=lambda kv: (-len(kv[1]), -sum(x["bp"] for x in kv[1])),
    )

    hap_rows_out: list[dict] = []
    hap_vecs: list[tuple[str, ...]] = []
    hap_labels: list[str] = []
    # Find informative non-HP SNPs vs rep sequence
    rep_unmasked = [rep_seq[i] for i in unmasked_idx]
    seg_positions = [
        k
        for k, pos in enumerate(unmasked_idx)
        if len({rec["hap_vec"][k] for rec in sample_records if rec["hap_vec"][k] != "-"}) >= 2
    ]

    for h_idx, (h_key, members) in enumerate(sorted_haps, start=1):
        hid = f"H{h_idx:02d}"
        lin_cnt = collections.Counter(x["lineage"] for x in members)
        len_cnt = collections.Counter(x["length"] for x in members)
        dom_lin = lin_cnt.most_common(1)[0][0]
        dom_len = len_cnt.most_common(1)[0][0]
        diffs = [
            f"{unmasked_idx[k] + 1}{rep_unmasked[k]}>{h_key[0][k]}"
            for k in range(len(unmasked_idx))
            if h_key[0][k] != rep_unmasked[k]
        ]
        lin_str = ",".join(f"{lg}:{lin_cnt[lg]}" for lg in _LINEAGES if lin_cnt[lg] > 0)
        extra_lins = [lg for lg in sorted(lin_cnt) if lg not in _LINEAGES]
        if extra_lins:
            lin_str = ",".join([lin_str] + [f"{lg}:{lin_cnt[lg]}" for lg in extra_lins if lin_cnt[lg] > 0]).strip(",")
        len_str = ",".join(f"{l}:{c}" for l, c in len_cnt.most_common(6))
        hap_rows_out.append(
            {
                "hap_id": hid,
                "n_samples": len(members),
                "frac_samples": f"{len(members) / len(sample_records):.4f}",
                "total_mb": f"{sum(x['bp'] for x in members) / 1e6:.2f}",
                "lengths": len_str,
                "lineages": lin_str,
                "non_hp_indels": h_key[1] or "none",
                "n_snps_vs_rep": len(diffs),
                "snp_diffs_vs_rep": ";".join(diffs[:20]),
                "example_samples": ",".join(x["sample"] for x in members[:5]),
            }
        )
        hap_vecs.append(h_key[0])
        hap_labels.append(safe_tip(f"{hid}_n{len(members)}_{dom_lin}_L{dom_len}"))

    haps_tsv = trees_dir / f"{spec.name}.haplotypes.tsv"
    with haps_tsv.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(
            fout,
            fieldnames=[
                "hap_id",
                "n_samples",
                "frac_samples",
                "total_mb",
                "lengths",
                "lineages",
                "non_hp_indels",
                "n_snps_vs_rep",
                "snp_diffs_vs_rep",
                "example_samples",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(hap_rows_out)

    # Write per-sample haplotype assignment + NJ trees
    if len(hap_vecs) >= 3:
        m = len(hap_vecs)
        hdist = [[0.0] * m for _ in range(m)]
        denom = max(1, len(unmasked_idx))
        for i in range(m):
            vi = hap_vecs[i]
            for j in range(i + 1, m):
                vj = hap_vecs[j]
                mm = sum(1 for a, b in zip(vi, vj) if a != b)
                d = mm / denom
                hdist[i][j] = hdist[j][i] = d
        (trees_dir / f"{spec.name}.haplotypes.nwk").write_text(
            neighbor_joining_newick(hap_labels, hdist) + "\n", encoding="utf-8"
        )

    # Sample-level NJ tree (fast lookup via haplotype distance matrix)
    hap_index = {h_key: idx for idx, (h_key, _) in enumerate(sorted_haps)}
    if len(hap_vecs) >= 3:
        ns = len(sample_records)
        sdist = [[0.0] * ns for _ in range(ns)]
        denom = max(1, len(unmasked_idx))
        for i in range(ns):
            hi = hap_index[sample_records[i]["hap_key"]]
            vi = hap_vecs[hi]
            for j in range(i + 1, ns):
                hj = hap_index[sample_records[j]["hap_key"]]
                if hi == hj:
                    continue
                vj = hap_vecs[hj]
                d = sum(1 for a, b in zip(vi, vj) if a != b) / denom
                sdist[i][j] = sdist[j][i] = d
        slabels = [
            safe_tip(f"{r['sample']}_{r['lineage']}_L{r['length']}") for r in sample_records
        ]
        (trees_dir / f"{spec.name}.samples.nwk").write_text(
            neighbor_joining_newick(slabels, sdist) + "\n", encoding="utf-8"
        )

    # Test top 2 monomer length modes against best non-homopolymer SNP marker
    len_counts = collections.Counter(r["length"] for r in sample_records)
    top_lens = len_counts.most_common(3)
    top2_link = "NA"
    if len(top_lens) >= 2 and seg_positions:
        l1, c1 = top_lens[0]
        l2, c2 = top_lens[1]
        if c2 >= 5:
            sub = [r for r in sample_records if r["length"] in (l1, l2)]
            best_acc = 0.0
            best_pos_info = "NA"
            for k in seg_positions:
                tab: collections.defaultdict[str, collections.Counter[int]] = collections.defaultdict(
                    collections.Counter
                )
                for r in sub:
                    tab[r["hap_vec"][k]][r["length"]] += 1
                correct = sum(max(cnt[l1], cnt[l2]) for cnt in tab.values())
                acc = correct / len(sub)
                if acc > best_acc:
                    best_acc = acc
                    alleles_str = ",".join(
                        f"{base}=({cnt[l1]}/{cnt[l2]})"
                        for base, cnt in sorted(tab.items())
                        if cnt[l1] + cnt[l2] > 0
                    )
                    best_pos_info = f"pos{unmasked_idx[k] + 1}:{best_acc:.3f}[{alleles_str}]"
            top2_link = f"L{l1}({c1})_vs_L{l2}({c2}) -> {best_pos_info}"

    median_snps = statistics.median(r["n_unmasked_snps"] for r in sample_records)
    median_hp = statistics.median(r["n_hp_events"] for r in sample_records)
    top_hap_pct = 100.0 * len(sorted_haps[0][1]) / len(sample_records)
    return {
        "target": spec.name,
        "description": spec.desc,
        "n_samples": str(len(sample_records)),
        "rep_length": str(len(rep_seq)),
        "unmasked_bp": str(len(unmasked_idx)),
        "n_unique_haplotypes": str(len(sorted_haps)),
        "top_hap_share_pct": f"{top_hap_pct:.1f}",
        "n_segregating_non_hp_snps": str(len(seg_positions)),
        "median_non_hp_snps_vs_rep": f"{median_snps:.1f}",
        "median_hp_events_vs_rep": f"{median_hp:.1f}",
        "length_distribution": ",".join(f"{l}:{c}" for l, c in len_counts.most_common(6)),
        "length_vs_nonhp_snp_link": top2_link,
    }


def summarize_btsat1_alleles(
    alleles_path: Path, samples_info: dict[str, SampleInfo], out_tsv: Path
) -> tuple[list[dict], list[dict]]:
    # Sample-level genome totals + per-(lineage, chrom) summaries
    samp_tot: collections.defaultdict[str, collections.Counter[str]] = collections.defaultdict(
        collections.Counter
    )
    chrom_lin: collections.defaultdict[tuple[str, str], list[dict]] = collections.defaultdict(list)
    with open_text(alleles_path, newline="") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            s = row["sample"].strip()
            ch = row["chrom"].strip()
            n6t = safe_int(row["n_6A_T"])
            n7g = safe_int(row["n_7A_G"])
            n6g = safe_int(row["n_6A_G"])
            n7t = safe_int(row["n_7A_T"])
            t6 = safe_int(row["trans_6AT_6AT"])
            t7 = safe_int(row["trans_7AG_7AG"])
            tm = safe_int(row["trans_mixed"])
            lin = samples_info.get(s, SampleInfo(sample=s)).lineage
            if row.get("is_placed", "").upper() == "TRUE" and (n6t + n7g) >= 100:
                chrom_lin[(lin, ch)].append(
                    {
                        "sample": s,
                        "n_diag": n6t + n7g,
                        "frac_7ag": n7g / (n6t + n7g),
                        "purity": (t6 + t7) / (t6 + t7 + tm) if (t6 + t7 + tm) > 0 else float("nan"),
                        "ctrl": (n6g + n7t) / max(1, n6t + n7g + n6g + n7t),
                    }
                )
            d = samp_tot[s]
            d["n6t"] += n6t
            d["n7g"] += n7g
            d["n6g"] += n6g
            d["n7t"] += n7t
            d["t6"] += t6
            d["t7"] += t7
            d["tm"] += tm
            d["p6_1400"] += safe_int(row["n_pairs_6AT_1400"])
            d["p6_1401"] += safe_int(row["n_pairs_6AT_1401"])
            d["p7_1400"] += safe_int(row["n_pairs_7AG_1400"])
            d["p7_1401"] += safe_int(row["n_pairs_7AG_1401"])

    lin_rows: list[dict] = []
    for lin in _LINEAGES:
        pool = [
            (s, d)
            for s, d in samp_tot.items()
            if samples_info.get(s, SampleInfo(sample=s)).lineage == lin
            and (d["n6t"] + d["n7g"]) >= 1000
        ]
        if not pool:
            continue
        f7s = sorted(d["n7g"] / (d["n6t"] + d["n7g"]) for _, d in pool)
        purs = sorted(
            (d["t6"] + d["t7"]) / (d["t6"] + d["t7"] + d["tm"])
            for _, d in pool
            if (d["t6"] + d["t7"] + d["tm"]) > 0
        )
        ctrls = sorted(
            (d["n6g"] + d["n7t"]) / max(1, d["n6t"] + d["n7g"] + d["n6g"] + d["n7t"])
            for _, d in pool
        )
        lin_rows.append(
            {
                "scope": "lineage_genomewide",
                "group": lin,
                "chrom": "ALL",
                "n_samples": len(pool),
                "median_frac_7A_G": f"{statistics.median(f7s):.4f}",
                "min_max_frac_7A_G": f"{f7s[0]:.4f}–{f7s[-1]:.4f}",
                "median_purity": f"{statistics.median(purs):.5f}" if purs else "NA",
                "median_hp_control_rate": f"{statistics.median(ctrls):.4f}",
                "pct_6AT_at_1400bp": f"{100.0 * sum(d['p6_1400'] for _, d in pool) / max(1, sum(d['p6_1400'] + d['p6_1401'] for _, d in pool)):.2f}",
                "pct_7AG_at_1401bp": f"{100.0 * sum(d['p7_1401'] for _, d in pool) / max(1, sum(d['p7_1400'] + d['p7_1401'] for _, d in pool)):.2f}",
            }
        )

    chrom_rows: list[dict] = []
    chrom_order = [str(i) for i in range(1, 30)] + ["X", "Y"]
    for lin in ("Taurine", "Admixed", "Indicine"):
        for ch in chrom_order:
            items = chrom_lin.get((lin, ch), [])
            if len(items) < 2:
                continue
            f7s = sorted(x["frac_7ag"] for x in items)
            purs = sorted(x["purity"] for x in items if not math.isnan(x["purity"]))
            chrom_rows.append(
                {
                    "scope": f"chrom_{lin}",
                    "group": lin,
                    "chrom": ch,
                    "n_samples": len(items),
                    "median_frac_7A_G": f"{statistics.median(f7s):.4f}",
                    "min_max_frac_7A_G": f"{f7s[0]:.4f}–{f7s[-1]:.4f}",
                    "median_purity": f"{statistics.median(purs):.5f}" if purs else "NA",
                    "median_hp_control_rate": f"{statistics.median(x['ctrl'] for x in items):.4f}",
                    "pct_6AT_at_1400bp": "NA",
                    "pct_7AG_at_1401bp": "NA",
                }
            )

    all_rows = lin_rows + chrom_rows
    with out_tsv.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(
            fout,
            fieldnames=[
                "scope",
                "group",
                "chrom",
                "n_samples",
                "median_frac_7A_G",
                "min_max_frac_7A_G",
                "median_purity",
                "median_hp_control_rate",
                "pct_6AT_at_1400bp",
                "pct_7AG_at_1401bp",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(all_rows)
    return lin_rows, chrom_rows


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--srf-csv", type=Path, required=True)
    p.add_argument("--membership", type=Path, required=True)
    p.add_argument("--catalog", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--qc-summary", type=Path, default=None)
    p.add_argument("--eigenvec", type=Path, default=None)
    p.add_argument("--btsat1-alleles", type=Path, default=None)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--privacy-mode", action=argparse.BooleanOptionalAction, default=True)
    args = p.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    trees_dir = args.out_dir / "trees"
    trees_dir.mkdir(parents=True, exist_ok=True)

    samples_info = load_sample_info(args.metadata, args.qc_summary, args.eigenvec)
    cat_seqs = load_catalog_seqs(args.catalog)

    raw_seqs: dict[tuple[str, str], str] = {}
    with open_text(args.srf_csv, newline="") as fin:
        for row in csv.DictReader(fin):
            raw_seqs[(row["sample"].strip(), row["contig"].strip())] = row["fasta"].strip().upper()

    with open_text(args.membership, newline="") as fin:
        member_rows = list(csv.DictReader(fin, delimiter="\t"))

    summaries: list[dict[str, str]] = []
    for spec in _TARGETS:
        rep_seq = cat_seqs.get(spec.catalog_id)
        if not rep_seq:
            continue
        res = analyze_target(spec, rep_seq, member_rows, raw_seqs, samples_info, trees_dir)
        if res:
            summaries.append(res)

    sum_tsv = args.out_dir / "monomer_haplotype_summary.tsv"
    with sum_tsv.open("w", encoding="utf-8", newline="") as fout:
        w = csv.DictWriter(
            fout,
            fieldnames=[
                "target",
                "description",
                "n_samples",
                "rep_length",
                "unmasked_bp",
                "n_unique_haplotypes",
                "top_hap_share_pct",
                "n_segregating_non_hp_snps",
                "median_non_hp_snps_vs_rep",
                "median_hp_events_vs_rep",
                "length_distribution",
                "length_vs_nonhp_snp_link",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(summaries)

    lin_bt: list[dict] = []
    chr_bt: list[dict] = []
    if args.btsat1_alleles and args.btsat1_alleles.exists():
        lin_bt, chr_bt = summarize_btsat1_alleles(
            args.btsat1_alleles,
            samples_info,
            args.out_dir / "btsat1_7ag_by_lineage_and_chrom.tsv",
        )

    md_path = args.out_dir / "haplotype_summary.md"
    with md_path.open("w", encoding="utf-8") as fout:
        fout.write("# Assembly-Error-Robust Monomer Haplotypes & BTSAT1 7A+G Summary\n\n")
        fout.write("## 1. Homopolymer-Masked Monomer Haplotypes Across Conserved Satellites\n\n")
        fout.write("| Target | N Samples | Rep bp | Unmasked bp | Unique Haps | Top Hap % | Seg Non-HP SNPs | Median HP Events | Length Modes & Non-HP SNP Link |\n")
        fout.write("|---|---:|---:|---:|---:|---:|---:|---:|---|\n")
        for r in summaries:
            fout.write(
                f"| `{r['target']}` | {r['n_samples']} | {r['rep_length']} | {r['unmasked_bp']} | "
                f"{r['n_unique_haplotypes']} | {r['top_hap_share_pct']}% | {r['n_segregating_non_hp_snps']} | "
                f"{r['median_hp_events_vs_rep']} | {r['length_vs_nonhp_snp_link']} |\n"
            )

        if lin_bt:
            fout.write("\n## 2. Direct-Assembly BTSAT1 `6A+T` (1400 bp) vs `7A+G` (1401 bp) by Lineage\n\n")
            fout.write("| Lineage | N | Median % 7A+G | Range | Transition Purity | HP Control Rate | 6A+T @ 1400bp | 7A+G @ 1401bp |\n")
            fout.write("|---|---:|---:|---|---:|---:|---:|---:|\n")
            for r in lin_bt:
                fout.write(
                    f"| {r['group']} | {r['n_samples']} | {100*float(r['median_frac_7A_G']):.2f}% | "
                    f"{r['min_max_frac_7A_G']} | {r['median_purity']} | {r['median_hp_control_rate']} | "
                    f"{r['pct_6AT_at_1400bp']}% | {r['pct_7AG_at_1401bp']}% |\n"
                )

            fout.write("\n## 3. Top Taurine vs Indicine Chromosomes by % `7A+G` (1401 bp)\n\n")
            by_ch: collections.defaultdict[str, dict[str, dict]] = collections.defaultdict(dict)
            for r in chr_bt:
                by_ch[r["chrom"]][r["group"]] = r
            ranked_ch = sorted(
                by_ch.items(),
                key=lambda kv: max(
                    float(kv[1].get("Taurine", {}).get("median_frac_7A_G", 0.0)),
                    float(kv[1].get("Indicine", {}).get("median_frac_7A_G", 0.0)),
                ),
                reverse=True,
            )
            fout.write("| Chrom | Taurine Median 7A+G (n) | Indicine Median 7A+G (n) | Taurine Purity | Indicine Purity |\n")
            fout.write("|---|---|---|---|---|\n")
            for ch, d in ranked_ch[:15]:
                tr = d.get("Taurine")
                ind = d.get("Indicine")
                t_str = f"{100*float(tr['median_frac_7A_G']):.1f}% ({tr['n_samples']})" if tr else "NA"
                i_str = f"{100*float(ind['median_frac_7A_G']):.1f}% ({ind['n_samples']})" if ind else "NA"
                tp = tr["median_purity"] if tr else "NA"
                ip = ind["median_purity"] if ind else "NA"
                fout.write(f"| chr{ch} | {t_str} | {i_str} | {tp} | {ip} |\n")


if __name__ == "__main__":
    main()
