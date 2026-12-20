#!/usr/bin/env python3
"""Automated lineage- and subspecies-level analysis of a pangene GFA graph.

Outputs in --outdir:
  - lineage_sample_table.tsv
  - top_cnv_expansions.tsv
  - top_pav_deletions.tsv (with span-confirmation and allelic_split_partner flags)
  - allelic_splits.tsv (mutually exclusive gene pairs sharing identical flanks)
  - nonref_genes.tsv
  - multigene_cnv_blocks.tsv
  - lineage_inversions.tsv
  - ectopic_translocations.tsv
  - lineage_novel_edges.tsv
  - lineage_lf_disruptions.tsv
  - gene_copy_number_summary.tsv
  - cnv_modules.tsv
  - cnv_sample_pca.tsv
  - cnv_pca_loadings.tsv
  - gene_copy_number_matrix.tsv.gz
  - summary.json
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import random
import re
from collections import Counter, defaultdict
from itertools import chain
from typing import Callable, Dict, List, Optional, Set, Tuple

AUTOSOMES = {str(i) for i in range(1, 30)}

LINEAGE_ORDER = [
    "Bubalus_River",
    "Bubalus_Swamp",
    "Bison",
    "Yak",
    "Bibos",
    "Indicine_SA_Am",
    "Indicine_EastAsian",
    "Indicine_African",
    "Sanga_African",
    "Taurine_African",
    "Taurine_EastAsian",
    "Taurine_European",
]
GRP7_ORDER = ["Bubalus", "Bison", "Yak", "Bibos", "Indicine", "Sanga", "Taurine"]
BT7_ORDER = [
    "Indicine_SA_Am",
    "Indicine_EastAsian",
    "Indicine_African",
    "Sanga_African",
    "Taurine_African",
    "Taurine_EastAsian",
    "Taurine_European",
]

IND_EA_BREEDS = {
    "Leiqiong", "Dabieshan", "Jinjiang", "Xiangxi", "Weizhou",
    "Lincanggaofeng", "Wenshangaofeng", "Yiling", "Guanling",
    "Liangshan", "Yunling", "Weining",
}
IND_AF_BREEDS = {"Angoni", "Gudali", "Iringa Red", "Singidi White", "Mpwapwa"}
TAUR_AF_BREEDS = {"Ndama", "Muturu", "Lagune"}
TAUR_EA_BREEDS = {"Hanwoo", "Wagyu", "Red Wagyu", "Mongolian", "Yanbian", "Tibetan", "Xizang", "Guyuan"}


def safe_float(val: str, default: float = 0.0) -> float:
    try:
        v = val.strip()
        return float(v) if v != "" else default
    except (ValueError, AttributeError):
        return default


def safe_int(val: str, default: int = 0) -> int:
    try:
        v = val.strip()
        return int(float(v)) if v != "" else default
    except (ValueError, AttributeError):
        return default


def classify_gene(g: str) -> str:
    if g.startswith("ENSBTAG") or re.match(r"^ENS[A-Z]*G\d+", g):
        return "ENSBTAG"
    if re.match(r"^OR\d", g):
        return "OR"
    if re.match(
        r"^(TRAV|TRBV|TRDV|TRGV|TRDJ|TRAJ|IGH|IGK|IGL|WC1|KLR|KIR|BOLA|BLA|ULBP|CD1[A-E]|IFNT|IFNW|DEFB|LYZ|MHC|NKG2)",
        g,
    ):
        return "Immune_Array"
    return "Named"


def mann_whitney_z_p(x: List[int], y: List[int]) -> Tuple[float, float, float]:
    nx, ny = len(x), len(y)
    if nx == 0 or ny == 0:
        return 0.0, 1.0, 0.0
    combined = [(v, 0) for v in x] + [(v, 1) for v in y]
    combined.sort(key=lambda t: t[0])
    n = nx + ny
    rx_sum = 0.0
    tie_corr = 0.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and combined[j][0] == combined[i][0]:
            j += 1
        avg_rank = 0.5 * (i + 1 + j)
        cnt_x = sum(1 for k in range(i, j) if combined[k][1] == 0)
        rx_sum += cnt_x * avg_rank
        t = j - i
        if t > 1:
            tie_corr += t * (t * t - 1)
        i = j
    u1 = rx_sum - nx * (nx + 1) / 2.0
    mu = nx * ny / 2.0
    var = (nx * ny / 12.0) * ((n + 1) - tie_corr / (n * (n - 1))) if n > 1 else 0.0
    if var <= 0:
        return 0.0, 1.0, 0.0
    z = (u1 - mu) / math.sqrt(var)
    p = math.erfc(abs(z) / math.sqrt(2.0))
    rb = 2.0 * u1 / (nx * ny) - 1.0
    return z, p, rb


def fisher_exact_2x2(a: int, b: int, c: int, d: int) -> float:
    row1 = a + b
    row2 = c + d
    col1 = a + c
    tot = row1 + row2
    if tot == 0 or col1 == 0 or col1 == tot:
        return 1.0

    def log_comb(n: int, k: int) -> float:
        return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)

    denom = log_comb(tot, col1)

    def prob(x: int) -> float:
        return math.exp(log_comb(row1, x) + log_comb(row2, col1 - x) - denom)

    p0 = prob(a)
    lo = max(0, col1 - row2)
    hi = min(row1, col1)
    p = 0.0
    for x in range(lo, hi + 1):
        px = prob(x)
        if px <= p0 * (1.0 + 1e-12):
            p += px
    return min(1.0, p)


def chi2_sf(x: float, df: int) -> float:
    """Upper-tail chi-square survival probability P(chi2_df >= x) via incomplete gamma."""
    if x <= 0.0 or df <= 0:
        return 1.0
    a = df / 2.0
    z = x / 2.0
    if z < a + 1.0:
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(300):
            ap += 1.0
            term *= z / ap
            total += term
            if abs(term) < abs(total) * 1e-14:
                break
        p_low = total * math.exp(-z + a * math.log(z) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - p_low))
    b = z + 1.0 - a
    c = 1e30
    d = 1.0 / b if abs(b) > 1e-30 else 1e30
    h = d
    for i in range(1, 300):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1e-30:
            d = 1e-30
        c = b + an / c
        if abs(c) < 1e-30:
            c = 1e-30
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return max(0.0, min(1.0, math.exp(-z + a * math.log(z) - math.lgamma(a)) * h))


def kruskal_wallis(vals: List[int], groups: List[str]) -> Tuple[float, float, float]:
    """Tie-corrected Kruskal-Wallis H, chi2 p-value, and epsilon-squared effect size."""
    pairs = [(v, g) for v, g in zip(vals, groups) if g]
    n = len(pairs)
    if n < 3:
        return 0.0, 1.0, 0.0
    g_counts = Counter(g for _, g in pairs)
    k = len(g_counts)
    if k < 2:
        return 0.0, 1.0, 0.0
    pairs.sort(key=lambda t: t[0])
    rank_sums: Dict[str, float] = defaultdict(float)
    tie_corr = 0.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and pairs[j][0] == pairs[i][0]:
            j += 1
        avg_r = 0.5 * (i + 1 + j)
        for m in range(i, j):
            rank_sums[pairs[m][1]] += avg_r
        t = j - i
        if t > 1:
            tie_corr += t * (t * t - 1)
        i = j
    denom_tie = 1.0 - tie_corr / (n * (n * n - 1)) if n > 1 else 0.0
    if denom_tie <= 0.0:
        return 0.0, 1.0, 0.0
    h_raw = (12.0 / (n * (n + 1))) * sum((rank_sums[g] ** 2) / c for g, c in g_counts.items()) - 3.0 * (n + 1)
    h_stat = max(0.0, h_raw / denom_tie)
    eps2 = max(0.0, (h_stat - k + 1.0) / (n - k)) if n > k else 0.0
    return h_stat, chi2_sf(h_stat, k - 1), eps2


def bh_fdr(pvals: List[float]) -> List[float]:
    """Benjamini-Hochberg FDR q-values preserving input order."""
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda idx: pvals[idx])
    qvals = [1.0] * m
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        val = min(1.0, prev, pvals[idx] * m / (rank + 1))
        qvals[idx] = val
        prev = val
    return qvals


def sample_eta2(vals: List[int], groups: List[str]) -> float:
    """Standard sample-weighted ANOVA eta^2 (SS_between / SS_total)."""
    pairs = [(v, g) for v, g in zip(vals, groups) if g]
    n = len(pairs)
    if n < 2:
        return 0.0
    mu = sum(v for v, _ in pairs) / n
    ss_tot = sum((v - mu) ** 2 for v, _ in pairs)
    if ss_tot <= 0.0:
        return 0.0
    by_g: Dict[str, List[int]] = defaultdict(list)
    for v, g in pairs:
        by_g[g].append(v)
    if len(by_g) < 2:
        return 0.0
    ss_between = sum(len(vs) * (sum(vs) / len(vs) - mu) ** 2 for vs in by_g.values())
    return max(0.0, min(1.0, ss_between / ss_tot))


def balanced_eta2_and_max_pair_vst(vals: List[int], groups: List[str]) -> Tuple[float, float, str]:
    """Equal-weight group V_ST/eta^2 and max pairwise balanced V_ST across groups with n>=2."""
    by_g: Dict[str, List[int]] = defaultdict(list)
    for v, g in zip(vals, groups):
        if g:
            by_g[g].append(v)
    active = {g: vs for g, vs in by_g.items() if len(vs) >= 2}
    if len(active) < 2:
        return 0.0, 0.0, ""
    means = {g: sum(vs) / len(vs) for g, vs in active.items()}
    vpop = {g: sum((v - means[g]) ** 2 for v in vs) / len(vs) for g, vs in active.items()}
    k = len(active)
    mu_bal = sum(means.values()) / k
    vb = sum((m - mu_bal) ** 2 for m in means.values()) / k
    vw = sum(vpop.values()) / k
    eta2_bal = vb / (vb + vw) if (vb + vw) > 0.0 else 0.0

    gnames = sorted(active.keys())
    max_pv = 0.0
    best_pair = ""
    for i in range(k):
        for j in range(i + 1, k):
            ga, gb = gnames[i], gnames[j]
            pvb = 0.25 * (means[ga] - means[gb]) ** 2
            pvw = 0.5 * (vpop[ga] + vpop[gb])
            pv = pvb / (pvb + pvw) if (pvb + pvw) > 0.0 else 0.0
            if pv > max_pv:
                max_pv = pv
                best_pair = f"{ga}_vs_{gb}"
    return eta2_bal, max_pv, best_pair


def map_taxonomic_levels(lineage: str) -> Tuple[str, str, str, str, str]:
    """Map lineage label to nested Bovinae taxonomic partitions: (genus, species_grp, grp7, bt_sub3, bt_tvi)."""
    if lineage.startswith("Bubalus_"):
        return "Bubalus", "Bubalus", "Bubalus", "", ""
    if lineage == "Bubalus":
        return "Bubalus", "Bubalus", "Bubalus", "", ""
    if lineage in {"Bison", "Yak", "Bibos"}:
        return "Bovina", lineage, lineage, "", ""
    if lineage.startswith("Taurine_"):
        return "Bovina", "Bos_taurus", "Taurine", "Taurine", "Taurine"
    if lineage.startswith("Indicine_"):
        return "Bovina", "Bos_taurus", "Indicine", "Indicine", "Indicine"
    if lineage.startswith("Sanga_"):
        return "Bovina", "Bos_taurus", "Sanga", "Sanga", ""
    return "Bovina", lineage or "Other", lineage or "Other", "", ""


def _zscore_vec(vec: List[float]) -> List[float]:
    n = len(vec)
    if n == 0:
        return []
    mu = sum(vec) / n
    sd = math.sqrt(sum((x - mu) ** 2 for x in vec) / n)
    if sd <= 1e-12:
        return [0.0] * n
    return [(x - mu) / sd for x in vec]


def _norm_vec(vec: List[float]) -> List[float]:
    nrm = math.sqrt(sum(x * x for x in vec))
    if nrm <= 1e-12:
        return [0.0] * len(vec)
    return [x / nrm for x in vec]


def spherical_kmeans_corr(
    z_vecs: List[List[float]], k: int, seed: int = 42, n_init: int = 12
) -> Tuple[List[int], List[List[float]], float, List[float]]:
    """Deterministic spherical k-means++ (Pearson correlation distance on z-scored vectors)."""
    n = len(z_vecs)
    if n == 0:
        return [], [], 0.0, []
    d = len(z_vecs[0])
    xn = [_norm_vec(v) for v in z_vecs]
    k = max(1, min(k, n))
    if k == 1:
        cent = _norm_vec([sum(v[t] for v in xn) / n for t in range(d)])
        return [0] * n, [cent], 0.0, [0.0] * n

    rng = random.Random(seed)
    best_inertia = 1e30
    best_assign = [0] * n
    best_cents = [xn[0]] * k

    for _ in range(n_init):
        cents = [xn[rng.randrange(n)]]
        for _c in range(1, k):
            dists = [max(0.0, min(1.0 - sum(a * b for a, b in zip(x, c)) for c in cents)) for x in xn]
            tot = sum(dists)
            if tot <= 1e-12:
                cents.append(xn[rng.randrange(n)])
                continue
            target = rng.random() * tot
            acc = 0.0
            chosen = n - 1
            for idx, dv in enumerate(dists):
                acc += dv
                if acc >= target:
                    chosen = idx
                    break
            cents.append(xn[chosen])

        assign = [-1] * n
        for _it in range(60):
            changed = False
            for i, x in enumerate(xn):
                best_j = max(range(k), key=lambda j: sum(a * b for a, b in zip(x, cents[j])))
                if best_j != assign[i]:
                    assign[i] = best_j
                    changed = True
            if not changed:
                break
            counts = Counter(assign)
            for j in range(k):
                if counts[j] == 0:
                    far_i = min(range(n), key=lambda idx: sum(a * b for a, b in zip(xn[idx], cents[assign[idx]])))
                    assign[far_i] = j
            for j in range(k):
                members = [xn[i] for i in range(n) if assign[i] == j]
                if members:
                    mean_v = [sum(v[t] for v in members) / len(members) for t in range(d)]
                    cents[j] = _norm_vec(mean_v)

        inertia = sum(1.0 - sum(a * b for a, b in zip(xn[i], cents[assign[i]])) for i in range(n))
        if inertia < best_inertia:
            best_inertia = inertia
            best_assign = assign[:]
            best_cents = [c[:] for c in cents]

    by_c: Dict[int, List[int]] = defaultdict(list)
    for i, c in enumerate(best_assign):
        by_c[c].append(i)
    sils = [0.0] * n
    if len(by_c) >= 2:
        for i in range(n):
            ci = best_assign[i]
            xi = xn[i]
            same = by_c[ci]
            if len(same) > 1:
                a = sum(1.0 - sum(p * q for p, q in zip(xi, xn[j])) for j in same if j != i) / (len(same) - 1)
            else:
                a = 0.0
            b = min(
                sum(1.0 - sum(p * q for p, q in zip(xi, xn[j])) for j in members) / len(members)
                for c, members in by_c.items()
                if c != ci and members
            )
            denom = max(a, b)
            sils[i] = (b - a) / denom if denom > 0.0 else 0.0
    mean_sil = sum(sils) / n if n > 0 else 0.0
    return best_assign, best_cents, mean_sil, sils


def cluster_cn_profiles(
    sig_records: List[dict],
    all_records: List[dict],
    group_order: List[str],
    vec_key: str,
    target_k: int,
    scope_name: str,
    scope_prefix: str,
    effect_key: str,
) -> Tuple[List[dict], Dict[str, Tuple[str, str, float]]]:
    """Cluster significant gene CN profiles into correlated modules and score nearest module for all CNVs."""
    active_groups = [g for g in group_order if any(g in r[vec_key] for r in sig_records)]
    if len(active_groups) < 2 or len(sig_records) < 4:
        return [], {}

    def _profile_z(rec: dict) -> Optional[List[float]]:
        mp = rec[vec_key]
        obs = [mp[g] for g in active_groups if g in mp]
        if len(obs) < 2:
            return None
        fill = sum(obs) / len(obs)
        raw = [mp.get(g, fill) for g in active_groups]
        z = _zscore_vec(raw)
        if sum(abs(x) for x in z) <= 1e-12:
            return None
        return z

    fit_recs: List[dict] = []
    fit_z: List[List[float]] = []
    for rec in sig_records:
        z = _profile_z(rec)
        if z is not None:
            fit_recs.append(rec)
            fit_z.append(z)

    if len(fit_recs) < 4:
        return [], {}

    k = min(target_k, len(active_groups), max(2, len(fit_recs) // 4))
    assign, raw_cents, mean_sil, _ = spherical_kmeans_corr(fit_z, k, seed=42, n_init=12)

    raw_clusters: Dict[int, List[int]] = defaultdict(list)
    for idx, cid in enumerate(assign):
        raw_clusters[cid].append(idx)

    # Sort clusters deterministically by (peak_group_idx, -size)
    cluster_meta = []
    d = len(active_groups)
    for cid, idxs in raw_clusters.items():
        mz = [sum(fit_z[i][t] for i in idxs) / len(idxs) for t in range(d)]
        peak_idx = max(range(d), key=lambda t: mz[t])
        cluster_meta.append((peak_idx, -len(idxs), cid, idxs, mz, raw_cents[cid]))
    cluster_meta.sort(key=lambda t: (t[0], t[1]))

    old_to_new_id: Dict[int, str] = {}
    ordered_cents: List[Tuple[str, List[float]]] = []
    module_rows: List[dict] = []
    sig_assign_by_gene: Dict[str, str] = {}

    for new_i, (peak_idx, _, old_cid, idxs, mz, cent) in enumerate(cluster_meta):
        mod_id = f"{scope_prefix}{new_i + 1}"
        old_to_new_id[old_cid] = mod_id
        ordered_cents.append((mod_id, cent))
        for rec_idx in idxs:
            sig_assign_by_gene[fit_recs[rec_idx]["gene"]] = mod_id

        high_groups = sorted(
            [active_groups[t] for t in range(d) if mz[t] >= 0.70],
            key=lambda grp: mz[active_groups.index(grp)],
            reverse=True,
        )
        low_groups = sorted(
            [active_groups[t] for t in range(d) if mz[t] <= -0.70],
            key=lambda grp: mz[active_groups.index(grp)],
        )
        if high_groups and min(mz) <= -1.20 and len(high_groups) == 1 and low_groups:
            mod_label = f"{mod_id}_{high_groups[0]}_high_{low_groups[0]}_low"
        elif high_groups:
            mod_label = f"{mod_id}_{'+'.join(high_groups[:2])}_high"
        elif low_groups:
            mod_label = f"{mod_id}_{'+'.join(low_groups[:2])}_low"
        else:
            mod_label = f"{mod_id}_{active_groups[peak_idx]}_high"

        recs = [fit_recs[i] for i in idxs]
        named_recs = sorted(
            [r for r in recs if r["gene_class"] in {"Named", "Immune_Array"} and not r["gene"].startswith("LOC")],
            key=lambda r: r[effect_key],
            reverse=True,
        )
        if not named_recs:
            named_recs = sorted(recs, key=lambda r: r[effect_key], reverse=True)

        module_rows.append({
            "scope": scope_name,
            "module_id": mod_id,
            "module_label": mod_label,
            "n_genes": len(recs),
            "n_named": sum(1 for r in recs if r["gene_class"] in {"Named", "Immune_Array"}),
            "n_low_copy": sum(1 for r in recs if r["cn_regime"] == "low_copy_cnv"),
            "n_moderate": sum(1 for r in recs if r["cn_regime"] == "moderate_cnv"),
            "n_multicopy": sum(1 for r in recs if r["cn_regime"] == "multicopy_array"),
            "mean_silhouette": f"{mean_sil:.4f}",
            "high_groups": "; ".join(f"{grp}({mz[active_groups.index(grp)]:+.2f})" for grp in high_groups),
            "low_groups": "; ".join(f"{grp}({mz[active_groups.index(grp)]:+.2f})" for grp in low_groups),
            "centroid_zscores": " | ".join(f"{active_groups[t]}:{mz[t]:+.2f}" for t in range(d)),
            "top_named_genes": ", ".join(r["gene"] for r in named_recs[:10]),
        })

    # Nearest module assignment & cosine r for every CNV record
    gene_module_info: Dict[str, Tuple[str, str, float]] = {}
    for rec in all_records:
        g = rec["gene"]
        z = _profile_z(rec)
        if z is None or not ordered_cents:
            gene_module_info[g] = ("", "", 0.0)
            continue
        zn = _norm_vec(z)
        best_id = ""
        best_r = -2.0
        for mid, cent in ordered_cents:
            r_val = sum(a * b for a, b in zip(zn, cent))
            if r_val > best_r:
                best_r = r_val
                best_id = mid
        assigned_id = sig_assign_by_gene.get(g, "")
        gene_module_info[g] = (assigned_id, best_id, best_r)

    return module_rows, gene_module_info


def compute_cn_pca(
    sample_ids: List[str],
    gene_names: List[str],
    cn_dict: Dict[str, Counter],
    n_pcs: int = 5,
    seed: int = 42,
) -> Tuple[List[float], List[List[float]], List[List[Tuple[str, float]]]]:
    """Pure-Python sample CN-PCA on log1p(cn) z-scored per gene via N x N Gram matrix."""
    n = len(sample_ids)
    if n < 3 or len(gene_names) < 2:
        return [], [], []

    mat: List[List[float]] = [[] for _ in range(n)]
    kept_genes: List[str] = []
    for g in gene_names:
        vals = [math.log1p(cn_dict[g][sid]) for sid in sample_ids]
        mu = sum(vals) / n
        sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / n)
        if sd <= 1e-9:
            continue
        kept_genes.append(g)
        inv_sd = 1.0 / sd
        for i in range(n):
            mat[i].append((vals[i] - mu) * inv_sd)

    p = len(kept_genes)
    if p < 2:
        return [], [], []

    inv_p = 1.0 / p
    gram = [[0.0] * n for _ in range(n)]
    for i in range(n):
        mi = mat[i]
        for j in range(i, n):
            mj = mat[j]
            dot = sum(a * b for a, b in zip(mi, mj)) * inv_p
            gram[i][j] = dot
            gram[j][i] = dot

    tot_var = sum(gram[i][i] for i in range(n))
    if tot_var <= 1e-12:
        return [], [], []

    k_pcs = min(n_pcs, n - 1, p)
    gwork = [row[:] for row in gram]
    var_pcts: List[float] = []
    scores_by_pc: List[List[float]] = []
    loadings_by_pc: List[List[Tuple[str, float]]] = []

    for pc_idx in range(k_pcs):
        rng = random.Random(seed + pc_idx)
        v = [rng.random() - 0.5 for _ in range(n)]
        vn = math.sqrt(sum(x * x for x in v))
        v = [x / vn if vn > 1e-12 else 0.0 for x in v]
        for _ in range(150):
            w = [sum(gwork[i][j] * v[j] for j in range(n)) for i in range(n)]
            wn = math.sqrt(sum(x * x for x in w))
            if wn <= 1e-12:
                break
            w_norm = [x / wn for x in w]
            diff = max(abs(w_norm[i] - v[i]) for i in range(n))
            v = w_norm
            if diff < 1e-10:
                break
        lam = sum(v[i] * sum(gwork[i][j] * v[j] for j in range(n)) for i in range(n))
        if lam <= 1e-10:
            break

        raw_loads = [sum(mat[i][g_i] * v[i] for i in range(n)) for g_i in range(p)]
        max_g_idx = max(range(p), key=lambda g_i: abs(raw_loads[g_i]))
        if raw_loads[max_g_idx] < 0.0:
            v = [-x for x in v]
            raw_loads = [-x for x in raw_loads]

        scale = math.sqrt(lam)
        var_pcts.append(100.0 * lam / tot_var)
        scores_by_pc.append([scale * x for x in v])
        loadings_by_pc.append(list(zip(kept_genes, raw_loads)))

        for i in range(n):
            vi = v[i]
            for j in range(n):
                gwork[i][j] -= lam * vi * v[j]

    return var_pcts, scores_by_pc, loadings_by_pc


def assign_lineage(r: dict, pc: List[float], has_pca: bool) -> str:
    sp = r.get("Species", "").strip()
    sub = r.get("Subspecies", "").strip()
    br = r.get("Breed", "").strip()
    if sp == "Bubalus bubalis":
        return f"Bubalus_{sub}" if sub else "Bubalus"
    if sp in {"Bos gaurus", "Bos frontalis", "Bos javanicus"}:
        return "Bibos"
    if sp in {"Bos grunniens", "Bos mutus"}:
        return "Yak"
    if sp in {"Bison bison", "Bison bonasus"}:
        return "Bison"
    if sp == "Bos taurus":
        if sub == "Indicine":
            return "Indicine_African" if br in IND_AF_BREEDS else "Indicine_SA_Am"
        if sub == "Sanga" or br in {"Kuri", "Tuli", "Bonsmara"}:
            return "Sanga_African"
        if br in IND_EA_BREEDS and (not has_pca or pc[0] < -0.01):
            return "Indicine_EastAsian"
        if br in TAUR_AF_BREEDS:
            return "Taurine_African"
        if br in TAUR_EA_BREEDS:
            return "Taurine_EastAsian"
        return "Taurine_European"
    if sp and sub:
        return f"{sp}_{sub}".replace(" ", "_")
    return (sp or sub or "Unknown").replace(" ", "_")


def _first_nonempty(row: dict, *keys: str) -> str:
    for k in keys:
        if k in row and row[k] is not None:
            v = str(row[k]).strip()
            if v != "":
                return v
    return ""


def load_metadata_table(path: str) -> Dict[str, dict]:
    """Load legacy BPC_assemblies.csv, data_ingest assemblies.tsv, or BPC_metadata_with_QC TSV."""
    meta: Dict[str, dict] = {}
    with open(path, encoding="utf-8-sig") as f:
        first_line = next((line for line in f if line.strip()), "")
        if not first_line:
            return meta
        first_line = first_line.lstrip("\ufeff")
        delim = "\t" if "\t" in first_line else ","
        for r in csv.DictReader(chain((first_line,), f), delimiter=delim):
            clean_r = {
                k.strip().lstrip("\ufeff"): (v.strip() if isinstance(v, str) else v)
                for k, v in r.items()
                if k is not None
            }
            aid = _first_nonempty(clean_r, "Animal ID", "animal_id")
            hap = _first_nonempty(clean_r, "Haplotype", "haplotype")
            if aid and hap:
                sid = f"{aid}_{hap}"
            else:
                sid = _first_nonempty(clean_r, "sample", "Sample", "Filename", "filename")
            if not sid:
                continue
            norm = {
                **clean_r,
                "Animal ID": aid,
                "Haplotype": hap,
                "Filename": _first_nonempty(clean_r, "Filename", "filename"),
                "Sex": _first_nonempty(clean_r, "Sex", "sex"),
                "Species": _first_nonempty(clean_r, "Species", "species"),
                "Subspecies": _first_nonempty(clean_r, "Subspecies", "subspecies"),
                "Breed": _first_nonempty(clean_r, "Breed", "breed"),
                "Graphs": _first_nonempty(clean_r, "Graphs", "graphs"),
                "Reference annotation": _first_nonempty(clean_r, "Reference annotation", "reference_annotation"),
                "X covered": _first_nonempty(clean_r, "X covered", "x_covered"),
                "autosomes covered": _first_nonempty(clean_r, "autosomes covered", "autosomes_covered"),
                "NG50": _first_nonempty(clean_r, "NG50", "ng50"),
                "SNPs": _first_nonempty(clean_r, "SNPs", "snps"),
                "InDels": _first_nonempty(clean_r, "InDels", "indels"),
            }
            meta[sid] = norm
    return meta


def write_tsv(path: str, rows: List[dict], columns: Optional[List[str]] = None) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    if not rows:
        with open(path, "w", newline="", encoding="utf-8") as f:
            if columns:
                csv.writer(f, delimiter="\t").writerow(columns)
        return
    cols = columns or list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def flip_dir(d: str) -> str:
    return "<" if d == ">" else ">"


def canon_edge(u: str, du: str, v: str, dv: str) -> Tuple[str, str, str, str]:
    e1 = (u, du, v, dv)
    e2 = (v, flip_dir(dv), u, flip_dir(du))
    return e1 if e1 <= e2 else e2


def _open_text_maybe_gz(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")


def load_ref_annotation_status(ref_gtf_path: str, ref_pep_path: str) -> Tuple[Dict[str, str], Set[str]]:
    """Parse reference GTF gene biotypes and RefSeq protein headers for LQP flags."""
    ref_biotypes: Dict[str, str] = {}
    pid_to_gene: Dict[str, str] = {}
    if ref_gtf_path and os.path.exists(ref_gtf_path):
        re_gene = re.compile(r'(?:gene|gene_name)\s+"([^"]+)"')
        re_bt = re.compile(r'(?:gene_biotype|biotype)\s+"([^"]+)"')
        re_pid = re.compile(r'protein_id\s+"([^"]+)"')
        with _open_text_maybe_gz(ref_gtf_path) as f:
            for line in f:
                if not line or line[0] == "#":
                    continue
                p = line.split("\t", 9)
                if len(p) < 9:
                    continue
                ftype = p[2]
                if ftype == "gene":
                    mg = re_gene.search(p[8])
                    mb = re_bt.search(p[8])
                    if mg and mb:
                        gname, bt = mg.group(1), mb.group(1)
                        prev = ref_biotypes.get(gname)
                        if prev is None or (prev != "protein_coding" and bt == "protein_coding"):
                            ref_biotypes[gname] = bt
                elif ftype == "CDS":
                    mp = re_pid.search(p[8])
                    if mp:
                        mg = re_gene.search(p[8])
                        if mg:
                            pid_to_gene[mp.group(1)] = mg.group(1)

    lqp_genes: Set[str] = set()
    if ref_pep_path and os.path.exists(ref_pep_path):
        with _open_text_maybe_gz(ref_pep_path) as f:
            for line in f:
                if not line.startswith(">"):
                    continue
                if "low quality protein" not in line.lower():
                    continue
                tok = line[1:].strip().split()[0]
                if ":" in tok:
                    g_prefix, pid = tok.split(":", 1)
                    lqp_genes.add(g_prefix)
                    if pid in pid_to_gene:
                        lqp_genes.add(pid_to_gene[pid])
                elif tok in pid_to_gene:
                    lqp_genes.add(pid_to_gene[tok])
    return ref_biotypes, lqp_genes


def analyze_gfa(
    gfa_path: str,
    metadata_path: str,
    outdir: str,
    pca_path: str = "",
    grouping_map_path: str = "",
    cluster_catalog_path: str = "",
    ref_sample: str = "85D7A68E_0",
    sample_aliases: Optional[Dict[str, str]] = None,
    ref_gtf_path: str = "",
    ref_pep_path: str = "",
) -> dict:
    os.makedirs(outdir, exist_ok=True)

    alias_map: Dict[str, str] = {}
    if sample_aliases:
        for old_id, new_id in sample_aliases.items():
            ok = str(old_id).strip().replace("#", "_")
            nk = str(new_id).strip().replace("#", "_")
            if ok and nk:
                alias_map[ok] = nk
    applied_aliases: Dict[str, str] = {}
    ref_biotypes, ref_lqp_genes = load_ref_annotation_status(ref_gtf_path, ref_pep_path)
    has_ref_annot = bool((ref_gtf_path and os.path.exists(ref_gtf_path)) or (ref_pep_path and os.path.exists(ref_pep_path)))

    # 1. Load metadata, optional grouping map, optional PCA, optional cluster catalog
    meta = load_metadata_table(metadata_path)

    fn2sid: Dict[str, str] = {}
    for sid, rec in meta.items():
        fn2sid[sid] = sid
        if rec.get("Filename"):
            fn2sid[rec["Filename"]] = sid
        if rec.get("sample"):
            fn2sid[rec["sample"]] = sid
    if grouping_map_path and os.path.exists(grouping_map_path):
        with open(grouping_map_path, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                clean_g = {
                    k.strip().lstrip("\ufeff"): (v.strip() if isinstance(v, str) else v)
                    for k, v in r.items()
                    if k is not None
                }
                fn = _first_nonempty(clean_g, "filename", "Filename")
                mapped_sid = _first_nonempty(clean_g, "sample ID", "sample_id", "sample")
                if fn and mapped_sid:
                    fn2sid[fn] = mapped_sid

    pca: Dict[str, List[float]] = {}
    has_pca = bool(pca_path and os.path.exists(pca_path))
    if has_pca:
        with open(pca_path, encoding="utf-8") as f:
            _ = f.readline()
            for line in f:
                p = line.strip().split()
                if not p:
                    continue
                sid = fn2sid.get(p[0], p[0])
                vals = [safe_float(x) for x in p[1:11]]
                while len(vals) < 10:
                    vals.append(0.0)
                pca[sid] = vals

    catalog: Dict[str, dict] = {}
    if cluster_catalog_path and os.path.exists(cluster_catalog_path):
        with open(cluster_catalog_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                catalog[r["gene_symbol"]] = r

    # 2. Parse GFA
    seg_info: Dict[str, Tuple[int, int, int, int, int, str]] = {}
    walks_by_sid: Dict[str, List[Tuple[str, int, int, List[Tuple[str, str]], List[int]]]] = defaultdict(list)
    cn: Dict[str, Counter] = defaultdict(Counter)
    lf_copies: Dict[str, Dict[str, List[int]]] = defaultdict(lambda: defaultdict(list))
    gfa_samples: Set[str] = set()
    walk_counts: Counter = Counter()
    lf_sample_tot: Counter = Counter()
    lf_sample_nz: Counter = Counter()
    x_genes_by_sample: Counter = Counter()

    with open(gfa_path, encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            tag = line[0]
            if tag == "S":
                p = line.rstrip("\n").split("\t")
                g = p[1]
                kv = {}
                for field in p[3:]:
                    parts = field.split(":", 2)
                    if len(parts) == 3:
                        kv[parts[0]] = parts[2]
                seg_info[g] = (
                    safe_int(kv.get("LN", "0")),
                    safe_int(kv.get("ng", "0")),
                    safe_int(kv.get("nc", "0")),
                    safe_int(kv.get("c1", "0")),
                    safe_int(kv.get("c2", "0")),
                    kv.get("pp", g),
                )
            elif tag == "W":
                p = line.rstrip("\n").split("\t")
                raw_sid = f"{p[1]}_{p[2]}"
                sid = alias_map.get(raw_sid, raw_sid)
                if sid != raw_sid:
                    applied_aliases[raw_sid] = sid
                gfa_samples.add(sid)
                walk_counts[sid] += 1
                ctg = p[3]
                start, end = safe_int(p[4]), safe_int(p[5])
                tokens = re.findall(r"([><])([^><]+)", p[6])
                lf_list = None
                for field in p[7:]:
                    if field.startswith("lf:B:i,"):
                        lf_list = [int(x) for x in field[7:].split(",")]
                        break
                if lf_list is None:
                    lf_list = [0] * len(tokens)
                walks_by_sid[sid].append((ctg, start, end, tokens, lf_list))
                if ctg in {"X", "chrX"}:
                    x_genes_by_sample[sid] += len(tokens)
                for (_, g), lfv in zip(tokens, lf_list):
                    cn[g][sid] += 1
                    lf_copies[g][sid].append(lfv)
                    lf_sample_tot[sid] += 1
                    if lfv > 0:
                        lf_sample_nz[sid] += 1

    # Ensure every segment appearing in walks is in seg_info
    for g in cn:
        if g not in seg_info:
            seg_info[g] = (0, 0, 0, 0, 0, g)

    all_genes = sorted(seg_info.keys())

    # Resolve reference sample
    if ref_sample in gfa_samples:
        effective_ref = ref_sample
    else:
        ann = [s for s in sorted(gfa_samples) if s in meta and meta[s].get("Reference annotation") == "Y"]
        effective_ref = ann[0] if ann else sorted(gfa_samples)[0]

    # Build sample records for annotated GFA haplotypes
    ref_x_genes = x_genes_by_sample.get(effective_ref, 0)
    if ref_x_genes == 0 and x_genes_by_sample:
        ref_x_genes = max(x_genes_by_sample.values())

    samples: Dict[str, dict] = {}
    unannotated = sorted(gfa_samples - set(meta.keys()))
    for s in sorted(gfa_samples & set(meta.keys())):
        r = meta[s]
        pc = pca.get(s, [0.0] * 10)
        lin = assign_lineage(r, pc, has_pca)
        x_cov_str = r.get("X covered", "").strip()
        if x_cov_str != "":
            is_x = 1 if safe_float(x_cov_str) >= 0.70 else 0
        elif ref_x_genes > 0:
            x_cov = x_genes_by_sample.get(s, 0) / ref_x_genes
            x_cov_str = f"{x_cov:.4f}"
            is_x = 1 if x_cov >= 0.30 else 0
        else:
            is_x = 1
        auto_cov_str = r.get("autosomes covered", "").strip()
        ng50_str = r.get("NG50", "").strip()
        if auto_cov_str != "" and ng50_str != "":
            is_hqc = 1 if (safe_float(auto_cov_str) >= 0.985 and safe_float(ng50_str) >= 5.0) else 0
        else:
            is_hqc = 1

        tot_g = lf_sample_tot[s]
        nz_g = lf_sample_nz[s]
        lf_frac = nz_g / tot_g if tot_g else 0.0
        if lin.startswith("Bubalus"):
            is_clean_lf = 1 if lf_frac < 0.12 else 0
        elif lin in {"Bibos", "Bison", "Yak"}:
            is_clean_lf = 1 if lf_frac < 0.11 else 0
        else:
            is_clean_lf = 1 if lf_frac < 0.085 else 0

        samples[s] = {
            "sample_id": s,
            "animal_id": r.get("Animal ID", ""),
            "haplotype": r.get("Haplotype", ""),
            "sex": r.get("Sex", ""),
            "species": r.get("Species", ""),
            "subspecies": r.get("Subspecies", ""),
            "breed": r.get("Breed", ""),
            "lineage": lin,
            "is_X": is_x,
            "is_hqc": is_hqc,
            "is_clean_lf": is_clean_lf,
            "NG50": safe_float(ng50_str),
            "autosomes_covered": auto_cov_str,
            "X_covered": x_cov_str,
            "SNPs": r.get("SNPs", ""),
            "InDels": r.get("InDels", ""),
            "PC1": pc[0], "PC2": pc[1], "PC3": pc[2], "PC4": pc[3],
            "n_walks": walk_counts[s],
            "lf_total_genes": tot_g,
            "lf_gt0_genes": nz_g,
            "lf_gt0_frac": lf_frac,
        }

    all_sids = sorted(samples.keys())
    lineages = sorted({r["lineage"] for r in samples.values()})

    # Nearest-neighbor identification for any unannotated haplotypes
    unannotated_nn: Dict[str, List[dict]] = {}
    for us in unannotated:
        dists = []
        for s in all_sids:
            l1 = sum(abs(cn[g][us] - cn[g][s]) for g in all_genes)
            dists.append((l1, s, samples[s]["lineage"], samples[s]["breed"]))
        dists.sort()
        unannotated_nn[us] = [
            {"neighbor": s, "L1": l1, "lineage": lin, "breed": br}
            for l1, s, lin, br in dists[:5]
        ]

    # Write lineage_sample_table.tsv
    sample_rows = []
    for s in all_sids:
        r = samples[s]
        sample_rows.append({
            "sample_id": r["sample_id"],
            "animal_id": r["animal_id"],
            "haplotype": r["haplotype"],
            "sex": r["sex"],
            "species": r["species"],
            "subspecies": r["subspecies"],
            "breed": r["breed"],
            "lineage": r["lineage"],
            "is_X_bearing": r["is_X"],
            "is_high_qc": r["is_hqc"],
            "is_clean_lf": r["is_clean_lf"],
            "NG50": r["NG50"],
            "autosomes_covered": r["autosomes_covered"],
            "X_covered": r["X_covered"],
            "SNPs": r["SNPs"],
            "InDels": r["InDels"],
            "PC1": f"{r['PC1']:.6f}",
            "PC2": f"{r['PC2']:.6f}",
            "PC3": f"{r['PC3']:.6f}",
            "PC4": f"{r['PC4']:.6f}",
            "n_walks": r["n_walks"],
            "lf_total_genes": r["lf_total_genes"],
            "lf_gt0_genes": r["lf_gt0_genes"],
            "lf_gt0_frac": f"{r['lf_gt0_frac']:.5f}",
        })
    write_tsv(os.path.join(outdir, "lineage_sample_table.tsv"), sample_rows)

    # 3. Reference map
    ref_locs: Dict[str, List[Tuple[str, int, str, int, int]]] = defaultdict(list)
    ref_chrom_walks: Dict[str, List[Tuple[str, str]]] = {}
    for ctg, start, end, tokens, _ in walks_by_sid[effective_ref]:
        ref_chrom_walks[ctg] = tokens
        for idx, (d, g) in enumerate(tokens):
            ref_locs[g].append((ctg, idx, d, start, end))

    gene_chrom_class: Dict[str, str] = {}
    gene_primary_ref: Dict[str, Tuple[str, int, str]] = {}
    gene_unique_ref: Dict[str, Tuple[str, int, str]] = {}
    ref_flanks: Dict[str, Tuple[str, Set[str], Set[str]]] = {}

    for g in all_genes:
        locs = ref_locs.get(g, [])
        if not locs:
            gene_chrom_class[g] = "NonRef"
        else:
            placed = [l for l in locs if l[0] in AUTOSOMES or l[0] == "X"]
            if any(l[0] == "X" for l in placed) and not any(l[0] in AUTOSOMES for l in placed):
                gene_chrom_class[g] = "ChrX"
            elif placed:
                gene_chrom_class[g] = "Autosome"
            else:
                gene_chrom_class[g] = "Unplaced"
            chosen = placed[0] if placed else locs[0]
            gene_primary_ref[g] = (chosen[0], chosen[1], chosen[2])
            if len(locs) == 1 and (locs[0][0] in AUTOSOMES or locs[0][0] == "X"):
                ctg, idx, d, _, _ = locs[0]
                gene_unique_ref[g] = (ctg, idx, d)
                w = ref_chrom_walks[ctg]
                left_set = {w[k][1] for k in range(max(0, idx - 3), idx) if w[k][1] != g}
                right_set = {w[k][1] for k in range(idx + 1, min(len(w), idx + 4)) if w[k][1] != g}
                if left_set and right_set:
                    ref_flanks[g] = (ctg, left_set, right_set)

    # Precompute per-haplotype positions for span-confirmation
    hap_gene_pos: Dict[str, Dict[str, List[Tuple[int, int]]]] = {}
    for sid in all_sids:
        gpos: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        for wi, (_, _, _, tokens, _) in enumerate(walks_by_sid[sid]):
            for pi, (_, g) in enumerate(tokens):
                gpos[g].append((wi, pi))
        hap_gene_pos[sid] = gpos

    def is_span_confirmed_deletion(g: str, sid: str) -> bool:
        if g not in ref_flanks:
            return False
        _, left_set, right_set = ref_flanks[g]
        gpos = hap_gene_pos[sid]
        l_locs: List[Tuple[int, int]] = []
        for la in left_set:
            l_locs.extend(gpos.get(la, []))
        if not l_locs:
            return False
        r_locs: List[Tuple[int, int]] = []
        for ra in right_set:
            r_locs.extend(gpos.get(ra, []))
        if not r_locs:
            return False
        for wi1, pi1 in l_locs:
            for wi2, pi2 in r_locs:
                if wi1 == wi2 and abs(pi1 - pi2) <= 12:
                    return True
        return False

    def valid_sids_for_gene(g: str) -> List[str]:
        if gene_chrom_class[g] == "ChrX":
            return [s for s in all_sids if samples[s]["is_X"] == 1]
        return all_sids

    # 4. Mutually Exclusive Allelic-Split Detector
    # Index polymorphic genes by immediate flanking neighbor pairs (left_gene, right_gene)
    pair_to_genes: Dict[Tuple[str, str], Counter] = defaultdict(Counter)
    poly_genes: Set[str] = set()
    for g in all_genes:
        vsids = valid_sids_for_gene(g)
        if not vsids:
            continue
        pres = sum(1 for s in vsids if cn[g][s] > 0)
        if 0 < pres < len(vsids):
            min_cnt = min(5, max(2, len(vsids) // 4))
            if pres >= min_cnt and (len(vsids) - pres) >= min_cnt:
                poly_genes.add(g)

    for sid in all_sids:
        for _, _, _, tokens, _ in walks_by_sid[sid]:
            ntok = len(tokens)
            for idx in range(1, ntok - 1):
                g = tokens[idx][1]
                if g not in poly_genes:
                    continue
                lg = tokens[idx - 1][1]
                rg = tokens[idx + 1][1]
                if lg != g and rg != g:
                    flank_pair = tuple(sorted((lg, rg)))
                    pair_to_genes[flank_pair][g] += 1

    candidate_pairs: Dict[Tuple[str, str], Set[Tuple[str, str]]] = defaultdict(set)
    for flank_pair, gcnts in pair_to_genes.items():
        if len(gcnts) < 2:
            continue
        glist = sorted(gcnts.keys())
        for i in range(len(glist)):
            for j in range(i + 1, len(glist)):
                candidate_pairs[(glist[i], glist[j])].add(flank_pair)

    allelic_split_rows: List[dict] = []
    allelic_partner_map: Dict[str, Set[str]] = defaultdict(set)
    for (ga, gb), shared_flanks in sorted(candidate_pairs.items()):
        if gene_chrom_class[ga] == "ChrX" or gene_chrom_class[gb] == "ChrX":
            vsids = [s for s in all_sids if samples[s]["is_X"] == 1]
        else:
            vsids = all_sids
        if not vsids:
            continue
        min_cnt = min(5, max(2, len(vsids) // 4))
        n10 = sum(1 for s in vsids if cn[ga][s] == 1 and cn[gb][s] == 0)
        n01 = sum(1 for s in vsids if cn[ga][s] == 0 and cn[gb][s] == 1)
        n00 = sum(1 for s in vsids if cn[ga][s] == 0 and cn[gb][s] == 0)
        n_ge2 = len(vsids) - n10 - n01 - n00
        excl_rate = (n10 + n01) / len(vsids)
        if n10 >= min_cnt and n01 >= min_cnt and excl_rate >= 0.90 and n_ge2 <= max(2, int(0.05 * len(vsids))):
            allelic_partner_map[ga].add(gb)
            allelic_partner_map[gb].add(ga)
            lin_a = " | ".join(
                f"{l}:{sum(1 for s in vsids if samples[s]['lineage']==l and cn[ga][s]>0)}/{sum(1 for s in vsids if samples[s]['lineage']==l)}"
                for l in lineages if any(samples[s]["lineage"] == l for s in vsids)
            )
            lin_b = " | ".join(
                f"{l}:{sum(1 for s in vsids if samples[s]['lineage']==l and cn[gb][s]>0)}/{sum(1 for s in vsids if samples[s]['lineage']==l)}"
                for l in lineages if any(samples[s]["lineage"] == l for s in vsids)
            )
            flank_str = "; ".join(f"{fp[0]}..{fp[1]}" for fp in sorted(shared_flanks)[:5])
            allelic_split_rows.append({
                "gene_a": ga,
                "gene_b": gb,
                "ref_chr_a": gene_primary_ref.get(ga, ("NonRef", -1, "*"))[0],
                "ref_chr_b": gene_primary_ref.get(gb, ("NonRef", -1, "*"))[0],
                "n_valid": len(vsids),
                "n_10": n10,
                "n_01": n01,
                "n_00": n00,
                "n_ge2": n_ge2,
                "exclusivity_rate": f"{excl_rate:.4f}",
                "shared_flanks": flank_str,
                "lineage_a_rates": lin_a,
                "lineage_b_rates": lin_b,
            })

    allelic_split_rows.sort(key=lambda r: float(r["exclusivity_rate"]), reverse=True)
    write_tsv(
        os.path.join(outdir, "allelic_splits.tsv"),
        allelic_split_rows,
        columns=[
            "gene_a", "gene_b", "ref_chr_a", "ref_chr_b", "n_valid",
            "n_10", "n_01", "n_00", "n_ge2", "exclusivity_rate",
            "shared_flanks", "lineage_a_rates", "lineage_b_rates",
        ],
    )

    # 5. Contrasts for CNVs & PAVs
    CONTRASTS: List[Tuple[str, Callable[[dict], bool], Callable[[dict], bool]]] = [
        ("Taurine_vs_Indicine_all", lambda r: r["lineage"].startswith("Taurine_"), lambda r: r["lineage"].startswith("Indicine_")),
        ("Taurine_Eur_vs_Indicine_SAAm", lambda r: r["lineage"] == "Taurine_European", lambda r: r["lineage"] == "Indicine_SA_Am"),
        ("Indicine_EA_vs_Indicine_SAAm", lambda r: r["lineage"] == "Indicine_EastAsian", lambda r: r["lineage"] == "Indicine_SA_Am"),
        ("Taurine_Af_vs_Taurine_Eur", lambda r: r["lineage"] == "Taurine_African", lambda r: r["lineage"] == "Taurine_European"),
        ("Sanga_Af_vs_Taurine_Eur", lambda r: r["lineage"] == "Sanga_African", lambda r: r["lineage"] == "Taurine_European"),
        ("Indicine_Af_vs_Indicine_SAAm", lambda r: r["lineage"] == "Indicine_African", lambda r: r["lineage"] == "Indicine_SA_Am"),
        ("Yak_vs_BosTaurus", lambda r: r["lineage"] == "Yak", lambda r: r["species"] == "Bos taurus"),
        ("Bison_vs_BosTaurus", lambda r: r["lineage"] == "Bison", lambda r: r["species"] == "Bos taurus"),
        ("Bibos_vs_BosTaurus", lambda r: r["lineage"] == "Bibos", lambda r: r["species"] == "Bos taurus"),
        ("NonTaurusBovina_vs_BosTaurus", lambda r: r["lineage"] in {"Yak", "Bison", "Bibos"}, lambda r: r["species"] == "Bos taurus"),
        ("Bubalus_vs_Bovina", lambda r: r["lineage"].startswith("Bubalus_"), lambda r: not r["lineage"].startswith("Bubalus_")),
        ("Bubalus_River_vs_Swamp", lambda r: r["lineage"] == "Bubalus_River", lambda r: r["lineage"] == "Bubalus_Swamp"),
        ("Tibetan_Yak_vs_LowlandTaurine", lambda r: r["breed"] in {"Tibetan", "Xizang"} or r["lineage"] == "Yak", lambda r: r["lineage"] == "Taurine_European"),
    ]
    fn_map = {c[0]: (c[1], c[2]) for c in CONTRASTS}

    def summarize_group(g: str, sids: List[str]) -> Tuple[int, float, float, float, int, int]:
        if not sids:
            return 0, 0.0, 0.0, 0.0, 0, 0
        vals = [cn[g][s] for s in sids]
        n = len(vals)
        return n, sum(vals) / n, sum(1 for v in vals if v == 0) / n, sum(1 for v in vals if v >= 2) / n, min(vals), max(vals)

    expansion_rows: List[dict] = []
    pav_rows: List[dict] = []
    nonref_rows: List[dict] = []
    gene_best_signal: Dict[str, Tuple[float, str, float, str, str]] = {}

    for g in all_genes:
        vsids = valid_sids_for_gene(g)
        if not vsids:
            continue
        gclass = classify_gene(g)
        cclass = gene_chrom_class[g]
        ref_pos = gene_primary_ref.get(g, ("NonRef", -1, "*"))
        ref_cn = cn[g][effective_ref]
        ln = seg_info[g][0]
        cat_info = catalog.get(g, {})
        sources_present = cat_info.get("sources_present", "")
        non_prim_only = cat_info.get("is_non_primary_only", "")

        lin_stats = {lin: summarize_group(g, [s for s in vsids if samples[s]["lineage"] == lin]) for lin in lineages}
        active_lins = [lin for lin in lineages if lin_stats[lin][0] > 0]
        if not active_lins:
            continue
        means = [lin_stats[lin][1] for lin in active_lins]
        global_spread = max(means) - min(means)
        max_lin = max(active_lins, key=lambda l: lin_stats[l][1])
        min_lin = min(active_lins, key=lambda l: lin_stats[l][1])

        if cclass == "NonRef":
            tot_pres = sum(1 for s in vsids if cn[g][s] > 0)
            if tot_pres >= 2 or (len(vsids) <= 10 and tot_pres >= 1):
                lin_str = "; ".join(
                    f"{l}:{sum(1 for s in vsids if samples[s]['lineage']==l and cn[g][s]>0)}/{lin_stats[l][0]}"
                    for l in active_lins if sum(1 for s in vsids if samples[s]["lineage"] == l and cn[g][s] > 0) > 0
                )
                base_g = re.sub(r"_c\d+$", "", g)
                ars_bt = ref_biotypes.get(g) or ref_biotypes.get(base_g) or ""
                has_ars_src = any(s.startswith("ARS_UCD2.0") for s in sources_present.split(";") if s)
                frac_pres = tot_pres / len(vsids)
                if has_ars_src or ars_bt == "protein_coding":
                    nonref_cls = "ref_assembly_dropout"
                elif frac_pres >= 0.80:
                    nonref_cls = "core_bovinae_unannotated_in_ars"
                else:
                    nonref_cls = "polymorphic_or_lineage_accessory"
                nonref_rows.append({
                    "gene": g, "gene_class": gclass, "nonref_class": nonref_cls, "LN": ln,
                    "n_present": tot_pres,
                    "frac_present": f"{frac_pres:.3f}",
                    "max_cn": max(cn[g][s] for s in vsids),
                    "top_lineage": max_lin, "top_lin_mean": f"{lin_stats[max_lin][1]:.3f}",
                    "allelic_split_partner": ";".join(sorted(allelic_partner_map.get(g, set()))),
                    "ars_gtf_biotype": ars_bt,
                    "sources_present": sources_present,
                    "is_non_primary_only": non_prim_only,
                    "lineage_presence": lin_str,
                })

        ea_mean = lin_stats.get("Indicine_EastAsian", (0, 0.0))[1]
        bib_mean = lin_stats.get("Bibos", (0, 0.0))[1]
        sa_mean = lin_stats.get("Indicine_SA_Am", (0, 0.0))[1]
        eur_mean = lin_stats.get("Taurine_European", (0, 0.0))[1]
        introg_gain = (
            min(ea_mean, bib_mean) - max(sa_mean, eur_mean)
            if all(k in lin_stats and lin_stats[k][0] > 0 for k in ("Indicine_EastAsian", "Bibos", "Indicine_SA_Am", "Taurine_European"))
            else 0.0
        )

        best_exp = None
        best_pav = None
        best_block_delta = 0.0
        best_block_lin = ""

        for cname, fnA, fnB in CONTRASTS:
            sA = [s for s in vsids if fnA(samples[s])]
            sB = [s for s in vsids if fnB(samples[s])]
            if not sA or not sB:
                continue
            vA = [cn[g][s] for s in sA]
            vB = [cn[g][s] for s in sB]
            mA = sum(vA) / len(vA)
            mB = sum(vB) / len(vB)
            delta = mA - mB

            if abs(delta) >= 0.35 and (max(mA, mB) >= 1.35 or max(max(vA), max(vB)) >= 3):
                _, p, rb = mann_whitney_z_p(vA, vB)
                f2A = sum(1 for v in vA if v >= 2) / len(vA)
                f2B = sum(1 for v in vB if v >= 2) / len(vB)
                if p < 0.05:
                    score = abs(delta) * (1.0 + abs(rb)) * min(15.0, -math.log10(max(p, 1e-30)))
                    cand = (score, cname, len(sA), len(sB), mA, mB, delta, f2A, f2B, max(vA), max(vB), p, rb)
                    if best_exp is None or cand[0] > best_exp[0]:
                        best_exp = cand

            z0A = sum(1 for v in vA if v == 0)
            z0B = sum(1 for v in vB if v == 0)
            f0A = z0A / len(vA)
            f0B = z0B / len(vB)
            df0 = abs(f0A - f0B)
            if df0 >= 0.35:
                p_fish = fisher_exact_2x2(z0A, len(vA) - z0A, z0B, len(vB) - z0B)
                if p_fish < 0.05:
                    score = df0 * min(20.0, -math.log10(max(p_fish, 1e-30)))
                    cand = (score, cname, len(sA), len(sB), f0A, f0B, f0A - f0B, mA, mB, p_fish)
                    if best_pav is None or cand[0] > best_pav[0]:
                        best_pav = cand

            if abs(delta) > abs(best_block_delta):
                best_block_delta = delta
                best_block_lin = cname

        if global_spread >= 1.2 and lin_stats[max_lin][1] >= 1.8:
            s_hi = [s for s in vsids if samples[s]["lineage"] == max_lin]
            s_lo = [s for s in vsids if samples[s]["lineage"] == min_lin]
            _, p, rb = mann_whitney_z_p([cn[g][s] for s in s_hi], [cn[g][s] for s in s_lo])
            if p < 0.05:
                score = global_spread * min(10.0, -math.log10(max(p, 1e-30)))
                cand = (
                    score, f"{max_lin}_vs_{min_lin}", len(s_hi), len(s_lo),
                    lin_stats[max_lin][1], lin_stats[min_lin][1], global_spread,
                    lin_stats[max_lin][3], lin_stats[min_lin][3],
                    lin_stats[max_lin][5], lin_stats[min_lin][5], p, rb,
                )
                if best_exp is None or cand[0] > best_exp[0]:
                    best_exp = cand

        if best_exp is not None:
            (score, cname, nA, nB, mA, mB, delta, f2A, f2B, maxA, maxB, p, rb) = best_exp
            lin_summary = " | ".join(f"{l}:{lin_stats[l][1]:.2f}" for l in active_lins)
            expansion_rows.append({
                "score": round(score, 2),
                "gene": g, "gene_class": gclass, "chrom_class": cclass,
                "ref_chr": ref_pos[0], "ref_idx": ref_pos[1], "ref_CN": ref_cn, "LN": ln,
                "contrast": cname, "nA": nA, "nB": nB,
                "meanA": f"{mA:.3f}", "meanB": f"{mB:.3f}", "delta_mean": f"{delta:+.3f}",
                "frac_ge2_A": f"{f2A:.3f}", "frac_ge2_B": f"{f2B:.3f}",
                "maxA": maxA, "maxB": maxB,
                "p_mwu": f"{p:.2e}", "rank_biserial": f"{rb:+.3f}",
                "introg_Bibos_IndEA_gain": f"{introg_gain:+.3f}",
                "sources_present": sources_present,
                "is_non_primary_only": non_prim_only,
                "lineage_means": lin_summary,
            })

        if best_pav is not None:
            (score, cname, nA, nB, f0A, f0B, df0, mA, mB, p_fish) = best_pav
            high_del_is_A = f0A > f0B
            del_sids = [s for s in vsids if cn[g][s] == 0]
            span_yes = sum(1 for s in del_sids if is_span_confirmed_deletion(g, s))
            span_rate = span_yes / len(del_sids) if del_sids else 0.0
            fnA, fnB = fn_map[cname]
            s_del_grp = [s for s in vsids if (fnA(samples[s]) if high_del_is_A else fnB(samples[s])) and cn[g][s] == 0]
            s_del_hqc = [s for s in s_del_grp if samples[s]["is_hqc"] == 1 or samples[s]["NG50"] >= 10.0]
            span_grp = sum(1 for s in s_del_grp if is_span_confirmed_deletion(g, s))
            span_hqc = sum(1 for s in s_del_hqc if is_span_confirmed_deletion(g, s))
            span_grp_rate = span_grp / len(s_del_grp) if s_del_grp else 0.0
            span_hqc_rate = span_hqc / len(s_del_hqc) if s_del_hqc else 0.0

            lin_del_str = " | ".join(f"{l}:{lin_stats[l][2]:.2f}" for l in active_lins)
            pav_rows.append({
                "score": round(score, 2),
                "gene": g, "gene_class": gclass, "chrom_class": cclass,
                "ref_chr": ref_pos[0], "ref_idx": ref_pos[1], "ref_CN": ref_cn, "LN": ln,
                "contrast": cname, "nA": nA, "nB": nB,
                "frac0_A": f"{f0A:.3f}", "frac0_B": f"{f0B:.3f}", "delta_frac0": f"{df0:+.3f}",
                "meanA": f"{mA:.3f}", "meanB": f"{mB:.3f}",
                "p_fisher": f"{p_fish:.2e}",
                "has_ref_anchors": int(g in ref_flanks),
                "total_CN0": len(del_sids), "span_confirmed_total": span_yes, "span_rate_total": f"{span_rate:.3f}",
                "grp_CN0": len(s_del_grp), "span_confirmed_grp": span_grp, "span_rate_grp": f"{span_grp_rate:.3f}",
                "grp_hqc_CN0": len(s_del_hqc), "span_confirmed_hqc": span_hqc, "span_rate_hqc": f"{span_hqc_rate:.3f}",
                "allelic_split_partner": ";".join(sorted(allelic_partner_map.get(g, set()))),
                "sources_present": sources_present,
                "is_non_primary_only": non_prim_only,
                "lineage_frac0": lin_del_str,
            })

        if cclass in {"Autosome", "ChrX"} and best_block_lin and (abs(best_block_delta) >= 0.45 or global_spread >= 0.85):
            gene_best_signal[g] = (best_block_delta, best_block_lin, global_spread, max_lin, min_lin)

    expansion_rows.sort(key=lambda r: r["score"], reverse=True)
    pav_rows.sort(key=lambda r: (r["span_confirmed_grp"] > 0, r["score"]), reverse=True)
    nonref_rows.sort(key=lambda r: (r["gene_class"] == "Named", r["n_present"]), reverse=True)

    write_tsv(os.path.join(outdir, "top_cnv_expansions.tsv"), expansion_rows)
    write_tsv(os.path.join(outdir, "top_pav_deletions.tsv"), pav_rows)
    nonref_cols = [
        "gene", "gene_class", "nonref_class", "LN", "n_present", "frac_present",
        "max_cn", "top_lineage", "top_lin_mean", "allelic_split_partner",
        "ars_gtf_biotype", "sources_present", "is_non_primary_only", "lineage_presence",
    ]
    write_tsv(os.path.join(outdir, "nonref_genes.tsv"), nonref_rows, columns=nonref_cols)

    # 6. Multi-gene contiguous CNV blocks
    blocks: List[dict] = []
    for ctg, tokens in ref_chrom_walks.items():
        if ctg not in AUTOSOMES and ctg != "X":
            continue
        sig_indices = []
        for idx, (_, g) in enumerate(tokens):
            if g in gene_best_signal:
                delta, cname, gspread, max_l, min_l = gene_best_signal[g]
                sig_indices.append((idx, g, delta, cname, gspread, max_l, min_l))
        if len(sig_indices) < 2:
            continue
        clusters = []
        cur = [sig_indices[0]]
        for item in sig_indices[1:]:
            if item[0] - cur[-1][0] <= 3:
                cur.append(item)
            else:
                if len(cur) >= 2:
                    clusters.append(cur)
                cur = [item]
        if len(cur) >= 2:
            clusters.append(cur)

        for cl in clusters:
            uniq_genes = []
            seen = set()
            for item in cl:
                if item[1] not in seen:
                    seen.add(item[1])
                    uniq_genes.append(item)
            if len(uniq_genes) < 2:
                continue
            dom_c = Counter(x[3] for x in uniq_genes).most_common(1)[0][0]
            fnA, fnB = fn_map[dom_c]
            glist = [x[1] for x in uniq_genes]
            vsids = [s for s in all_sids if (samples[s]["is_X"] == 1 if ctg == "X" else True)]
            sA = [s for s in vsids if fnA(samples[s])]
            sB = [s for s in vsids if fnB(samples[s])]
            if not sA or not sB:
                continue
            sumA = [sum(cn[g][s] for g in glist) for s in sA]
            sumB = [sum(cn[g][s] for g in glist) for s in sB]
            _, p, _ = mann_whitney_z_p(sumA, sumB)
            lin_block_means = {}
            for lin in lineages:
                ls = [s for s in vsids if samples[s]["lineage"] == lin]
                if ls:
                    lin_block_means[lin] = sum(sum(cn[g][s] for g in glist) for s in ls) / len(ls)
            if not lin_block_means:
                continue
            max_bl_lin = max(lin_block_means, key=lin_block_means.get)
            min_bl_lin = min(lin_block_means, key=lin_block_means.get)
            bl_spread = lin_block_means[max_bl_lin] - lin_block_means[min_bl_lin]
            named_genes = [g for g in glist if classify_gene(g) in {"Named", "Immune_Array"}]
            blocks.append({
                "ref_chr": ctg,
                "start_idx": cl[0][0],
                "end_idx": cl[-1][0],
                "n_unique_genes": len(glist),
                "n_named_or_immune": len(named_genes),
                "dominant_contrast": dom_c,
                "block_meanA": f"{sum(sumA)/len(sumA):.2f}",
                "block_meanB": f"{sum(sumB)/len(sumB):.2f}",
                "p_mwu": f"{p:.2e}",
                "max_lineage": max_bl_lin,
                "max_lin_mean": f"{lin_block_means[max_bl_lin]:.2f}",
                "min_lineage": min_bl_lin,
                "min_lin_mean": f"{lin_block_means[min_bl_lin]:.2f}",
                "lineage_spread": f"{bl_spread:.2f}",
                "genes": ",".join(glist),
            })

    blocks.sort(key=lambda r: (r["n_named_or_immune"] > 0, float(r["lineage_spread"])), reverse=True)
    write_tsv(os.path.join(outdir, "multigene_cnv_blocks.tsv"), blocks)

    # 7. Breakpoint-spanning inversions
    inv_events: Dict[Tuple[str, Tuple[str, ...]], dict] = defaultdict(lambda: {"sids": set(), "ctg_examples": []})
    for sid in all_sids:
        for ctg, _, _, tokens, _ in walks_by_sid[sid]:
            mapped = []
            for wi, (d, g) in enumerate(tokens):
                if g in gene_unique_ref:
                    rchr, ridx, rdir = gene_unique_ref[g]
                    mapped.append((wi, g, d, rchr, ridx, rdir))
            if len(mapped) < 5:
                continue
            by_chr = defaultdict(list)
            for item in mapped:
                by_chr[item[3]].append(item)
            for rchr, items in by_chr.items():
                if len(items) < 5:
                    continue
                same_pol = sum(1 for it in items if it[2] == it[5])
                dom_pol = 1 if same_pol >= (len(items) - same_pol) else -1
                inv_flags = [((it[2] != it[5]) if dom_pol == 1 else (it[2] == it[5])) for it in items]
                i = 0
                while i < len(items):
                    if not inv_flags[i]:
                        i += 1
                        continue
                    j = i
                    while j < len(items) and inv_flags[j]:
                        j += 1
                    if i > 0 and j < len(items):
                        left_anchor = items[i - 1]
                        right_anchor = items[j]
                        block = items[i:j]
                        if 1 <= len(block) <= 100:
                            min_r = min(x[4] for x in block)
                            max_r = max(x[4] for x in block)
                            anchor_min = min(left_anchor[4], right_anchor[4])
                            anchor_max = max(left_anchor[4], right_anchor[4])
                            if abs(anchor_max - anchor_min) <= len(block) + 40 and anchor_min <= min_r + 15 and max_r <= anchor_max + 15:
                                block_genes = tuple(sorted({x[1] for x in block}))
                                key = (rchr, block_genes)
                                inv_events[key]["sids"].add(sid)
                                if len(inv_events[key]["ctg_examples"]) < 3:
                                    inv_events[key]["ctg_examples"].append(
                                        f"{sid}:{ctg}[{left_anchor[1]}..{block[0][1]}..{block[-1][1]}..{right_anchor[1]}]"
                                    )
                    i = j

    inv_rows: List[dict] = []
    for (rchr, bgenes), info in inv_events.items():
        sids_hit = info["sids"]
        if len(sids_hit) < 2 or effective_ref in sids_hit:
            continue
        vsids = [s for s in all_sids if (samples[s]["is_X"] == 1 if rchr == "X" else True)]
        hqc_hit = sum(1 for s in sids_hit if samples[s]["is_hqc"])
        lin_hits = []
        max_frac, min_frac, max_lin = 0.0, 1.0, ""
        for lin in lineages:
            ls = [s for s in vsids if samples[s]["lineage"] == lin]
            if not ls:
                continue
            h = sum(1 for s in ls if s in sids_hit)
            fr = h / len(ls)
            if fr > max_frac:
                max_frac, max_lin = fr, lin
            if fr < min_frac:
                min_frac = fr
            if h > 0:
                lin_hits.append(f"{lin}:{h}/{len(ls)}")
        n_named = sum(1 for g in bgenes if classify_gene(g) in {"Named", "Immune_Array"})
        score = (max_frac - min_frac) * math.log2(1 + len(sids_hit)) * (1.5 if n_named > 0 else 0.7)
        inv_rows.append({
            "score": round(score, 2),
            "inversion_class": "multi_gene" if len(bgenes) >= 2 else "single_gene_flip",
            "ref_chr": rchr,
            "n_genes": len(bgenes),
            "n_named_or_immune": n_named,
            "n_haplotypes": len(sids_hit),
            "hqc_haplotypes": hqc_hit,
            "top_lineage": max_lin,
            "top_lin_frac": f"{max_frac:.3f}",
            "min_lin_frac": f"{min_frac:.3f}",
            "lineage_breakdown": " | ".join(lin_hits),
            "genes": ",".join(bgenes[:25]) + ("..." if len(bgenes) > 25 else ""),
            "examples": "; ".join(info["ctg_examples"]),
        })

    inv_rows.sort(key=lambda r: (r["n_named_or_immune"] > 0, r["score"]), reverse=True)
    write_tsv(os.path.join(outdir, "lineage_inversions.tsv"), inv_rows)

    # 8. Ectopic / Inter-chromosomal duplications & translocations
    ectopic_events: Dict[tuple, dict] = defaultdict(lambda: {"sids": set(), "disp_dup": 0, "transloc": 0, "lf0": 0, "lf_gt0": 0, "examples": []})
    for sid in all_sids:
        if sid == effective_ref:
            continue
        for ctg, _, _, tokens, lf_list in walks_by_sid[sid]:
            ntok = len(tokens)
            if ntok < 7:
                continue
            for pos, ((d, g), lfv) in enumerate(zip(tokens, lf_list)):
                if g not in gene_unique_ref:
                    continue
                rchr, ridx, _ = gene_unique_ref[g]
                left_chrs = [gene_unique_ref[tokens[k][1]] for k in range(max(0, pos - 3), pos) if tokens[k][1] in gene_unique_ref and tokens[k][1] != g]
                right_chrs = [gene_unique_ref[tokens[k][1]] for k in range(pos + 1, min(ntok, pos + 4)) if tokens[k][1] in gene_unique_ref and tokens[k][1] != g]
                if not left_chrs or not right_chrs:
                    continue
                common_flank_chrs = {x[0] for x in left_chrs} & {x[0] for x in right_chrs}
                if not common_flank_chrs:
                    continue
                flank_chr = next(iter(common_flank_chrs))
                etype = None
                if flank_chr != rchr:
                    etype = "inter_chr"
                else:
                    l_near = [x[1] for x in left_chrs if x[0] == flank_chr]
                    r_near = [x[1] for x in right_chrs if x[0] == flank_chr]
                    if min(abs(x - ridx) for x in l_near) >= 60 and min(abs(x - ridx) for x in r_near) >= 60:
                        if min(abs(x - y) for x in l_near for y in r_near) <= 15:
                            etype = "distant_intra_chr"
                if etype is None:
                    continue
                lg_name = next((tokens[k][1] for k in range(pos - 1, max(-1, pos - 4), -1) if tokens[k][1] in gene_unique_ref and gene_unique_ref[tokens[k][1]][0] == flank_chr), "?")
                rg_name = next((tokens[k][1] for k in range(pos + 1, min(ntok, pos + 4)) if tokens[k][1] in gene_unique_ref and gene_unique_ref[tokens[k][1]][0] == flank_chr), "?")
                key = (g, rchr, etype, flank_chr, lg_name, rg_name)
                ev = ectopic_events[key]
                if sid not in ev["sids"]:
                    ev["sids"].add(sid)
                    if cn[g][sid] >= 2:
                        ev["disp_dup"] += 1
                    else:
                        ev["transloc"] += 1
                    if lfv == 0:
                        ev["lf0"] += 1
                    else:
                        ev["lf_gt0"] += 1
                    if len(ev["examples"]) < 3:
                        ev["examples"].append(f"{sid}:{ctg}:{lg_name}->{d}{g}(lf={lfv})->{rg_name}")

    ectopic_rows: List[dict] = []
    for (g, rchr, etype, flank_chr, lg_name, rg_name), ev in ectopic_events.items():
        sids_hit = ev["sids"]
        if len(sids_hit) < 2:
            continue
        vsids = [s for s in all_sids if (samples[s]["is_X"] == 1 if (rchr == "X" or flank_chr == "X") else True)]
        hqc_hit = sum(1 for s in sids_hit if samples[s]["is_hqc"])
        lin_hits = []
        max_frac, min_frac, max_lin = 0.0, 1.0, ""
        for lin in lineages:
            ls = [s for s in vsids if samples[s]["lineage"] == lin]
            if not ls:
                continue
            h = sum(1 for s in ls if s in sids_hit)
            fr = h / len(ls)
            if fr > max_frac:
                max_frac, max_lin = fr, lin
            if fr < min_frac:
                min_frac = fr
            if h > 0:
                lin_hits.append(f"{lin}:{h}/{len(ls)}")
        gclass = classify_gene(g)
        hi_freq = len(sids_hit) >= max(4, int(0.75 * len(vsids)))
        if hi_freq and ev["transloc"] > ev["disp_dup"]:
            event_class = "ref_placement_anomaly"
        elif hi_freq:
            event_class = "ubiquitous_dispersed_paralog"
        else:
            event_class = "lineage_specific_ectopic"
        score = (max_frac - min_frac) * math.log2(1 + len(sids_hit)) * (1.5 if gclass in {"Named", "Immune_Array"} else 0.6)
        ectopic_rows.append({
            "score": round(score, 2),
            "event_class": event_class,
            "gene": g, "gene_class": gclass, "LN": seg_info[g][0],
            "ref_chr": rchr, "type": etype, "ectopic_chr": flank_chr,
            "left_flank": lg_name, "right_flank": rg_name,
            "n_haplotypes": len(sids_hit), "hqc_haplotypes": hqc_hit,
            "dispersed_dup_haps": ev["disp_dup"], "transloc_haps": ev["transloc"],
            "lf0_haps": ev["lf0"], "lf_gt0_haps": ev["lf_gt0"],
            "top_lineage": max_lin, "top_lin_frac": f"{max_frac:.3f}", "min_lin_frac": f"{min_frac:.3f}",
            "lineage_breakdown": " | ".join(lin_hits),
            "examples": "; ".join(ev["examples"]),
        })

    ectopic_rows.sort(
        key=lambda r: (
            r["event_class"] == "lineage_specific_ectopic",
            r["gene_class"] in {"Named", "Immune_Array"},
            r["score"],
        ),
        reverse=True,
    )
    write_tsv(os.path.join(outdir, "ectopic_translocations.tsv"), ectopic_rows)

    # 9. Novel GFA adjacencies
    ref_edges: Set[Tuple[str, str, str, str]] = set()
    for _, _, _, tokens, _ in walks_by_sid[effective_ref]:
        for i in range(len(tokens) - 1):
            du, u = tokens[i]
            dv, v = tokens[i + 1]
            ref_edges.add(canon_edge(u, du, v, dv))

    edge_sids: Dict[Tuple[str, str, str, str], Set[str]] = defaultdict(set)
    for sid in all_sids:
        if sid == effective_ref:
            continue
        for _, _, _, tokens, _ in walks_by_sid[sid]:
            for i in range(len(tokens) - 1):
                du, u = tokens[i]
                dv, v = tokens[i + 1]
                ce = canon_edge(u, du, v, dv)
                if ce not in ref_edges:
                    edge_sids[ce].add(sid)

    def classify_edge(u: str, du: str, v: str, dv: str) -> str:
        if u == v:
            return "tandem_dup" if du == dv else "inv_tandem_dup"
        ru = gene_unique_ref.get(u)
        rv = gene_unique_ref.get(v)
        if not ru or not rv:
            return "involving_multicopy_or_nonref"
        cu, iu, rdu = ru
        cv, iv, rdv = rv
        if cu != cv:
            return "inter_chr"
        dist = abs(iu - iv)
        expected = canon_edge(u, rdu, v, rdv) if iu < iv else canon_edge(v, rdv, u, rdu)
        same_orient = (canon_edge(u, du, v, dv) == expected)
        if not same_orient and dist <= 50:
            return "local_inversion_bp"
        if same_orient and 2 <= dist <= 25:
            return "local_skip_del"
        if dist > 50:
            return "distant_intra_chr"
        return "local_rearrangement"

    novel_edge_rows: List[dict] = []
    for (u, du, v, dv), sids_hit in edge_sids.items():
        if len(sids_hit) < 2:
            continue
        etype = classify_edge(u, du, v, dv)
        hqc_hit = sum(1 for s in sids_hit if samples[s]["is_hqc"])
        lin_hits = []
        max_frac, min_frac, max_lin = 0.0, 1.0, ""
        for lin in lineages:
            ls = [s for s in all_sids if samples[s]["lineage"] == lin]
            if not ls:
                continue
            h = sum(1 for s in ls if s in sids_hit)
            fr = h / len(ls)
            if fr > max_frac:
                max_frac, max_lin = fr, lin
            if fr < min_frac:
                min_frac = fr
            if h > 0:
                lin_hits.append(f"{lin}:{h}/{len(ls)}")
        if (max_frac - min_frac) < 0.35 and len(sids_hit) < 10:
            continue
        both_named = classify_gene(u) in {"Named", "Immune_Array"} and classify_gene(v) in {"Named", "Immune_Array"}
        score = (max_frac - min_frac) * math.log2(1 + len(sids_hit)) * (1.5 if both_named else 0.8)
        ru = gene_unique_ref.get(u, ("?", -1, "*"))
        rv = gene_unique_ref.get(v, ("?", -1, "*"))
        novel_edge_rows.append({
            "score": round(score, 2),
            "edge": f"{du}{u} -> {dv}{v}",
            "edge_type": etype,
            "u_ref": f"{ru[0]}:{ru[1]}", "v_ref": f"{rv[0]}:{rv[1]}",
            "both_named": int(both_named),
            "n_haplotypes": len(sids_hit), "hqc_haplotypes": hqc_hit,
            "top_lineage": max_lin, "top_lin_frac": f"{max_frac:.3f}", "min_lin_frac": f"{min_frac:.3f}",
            "lineage_breakdown": " | ".join(lin_hits),
        })

    novel_edge_rows.sort(key=lambda r: (r["both_named"], r["score"]), reverse=True)
    write_tsv(os.path.join(outdir, "lineage_novel_edges.tsv"), novel_edge_rows[:1500])

    # 10. Clean ORF-disruption (lf) shifts
    lf_rows: List[dict] = []
    min_clean_tot = min(20, max(4, len(all_sids) // 2))
    for g in all_genes:
        gclass = classify_gene(g)
        cclass = gene_chrom_class[g]
        if cclass not in {"Autosome", "ChrX"} or gclass not in {"Named", "Immune_Array"}:
            continue
        vsids = [s for s in valid_sids_for_gene(g) if samples[s]["is_clean_lf"] == 1 and cn[g][s] == 1]
        if len(vsids) < min_clean_tot:
            continue
        lin_lf = {}
        for lin in lineages:
            ls = [s for s in vsids if samples[s]["lineage"] == lin]
            if not ls:
                continue
            dis = sum(1 for s in ls if lf_copies[g][s][0] > 0)
            lin_lf[lin] = (dis, len(ls), dis / len(ls))
        if len(lin_lf) < 2:
            continue
        max_lin = max(lin_lf, key=lambda l: lin_lf[l][2])
        min_lin = min(lin_lf, key=lambda l: lin_lf[l][2])
        max_d, max_n, max_r = lin_lf[max_lin]
        min_d, min_n, min_r = lin_lf[min_lin]
        min_low_n = min(3, min_n)
        if max_r >= 0.75 and min_r <= 0.15 and max_d >= 2 and min_n >= min_low_n:
            p_fish = fisher_exact_2x2(max_d, max_n - max_d, min_d, min_n - min_d)
            if p_fish < 0.05:
                ref_lf = lf_copies[g][effective_ref][0] if cn[g][effective_ref] == 1 else -1
                ref_pos = gene_primary_ref.get(g, ("?", -1, "*"))
                lin_str = " | ".join(f"{l}:{lin_lf[l][0]}/{lin_lf[l][1]}" for l in sorted(lin_lf))
                score = (max_r - min_r) * min(15.0, -math.log10(max(p_fish, 1e-30))) * (1.2 if max_n >= 3 else 0.8)
                cat_info = catalog.get(g, {})
                srcs = cat_info.get("sources_present", "")
                has_ars_src = any(s.startswith("ARS_UCD2.0") for s in srcs.split(";") if s)
                n_exons_raw = str(cat_info.get("n_exons", "") or "")
                n_exons_val = safe_int(n_exons_raw, 0)
                desc_str = str(cat_info.get("description", "") or "")
                base_g = re.sub(r"_c\d+$", "", g)
                ars_bt = ref_biotypes.get(g) or ref_biotypes.get(base_g) or ""
                is_lqp = (g in ref_lqp_genes) or (base_g in ref_lqp_genes)
                ars_lqp_str = ("1" if is_lqp else "0") if has_ref_annot else ""
                if ref_lf == 0:
                    lf_pol = "derived_lineage_disruption"
                elif ref_lf < 0:
                    lf_pol = "ref_cn_ne1"
                elif is_lqp or ars_bt.endswith("pseudogene"):
                    lf_pol = "taurus_lqp_or_pseudogene"
                elif has_ars_src or ars_bt == "protein_coding":
                    lf_pol = "isoform_or_ref_self_qc_divergence"
                elif n_exons_val >= 4 or "isoform x" in desc_str.lower():
                    lf_pol = "unannotated_in_ars_multiexon_candidate"
                else:
                    lf_pol = "taurus_unannotated_pseudogene_candidate"
                lf_rows.append({
                    "score": round(score, 2),
                    "gene": g, "gene_class": gclass, "lf_polarity_class": lf_pol,
                    "ref_chr": ref_pos[0], "ref_idx": ref_pos[1], "LN": seg_info[g][0],
                    "ref_lf": ref_lf, "ars_gtf_biotype": ars_bt, "ars_refseq_lqp": ars_lqp_str,
                    "n_exons": n_exons_raw, "sources_present": srcs,
                    "high_disrupt_lin": max_lin, "high_disrupt": f"{max_d}/{max_n} ({max_r:.2f})",
                    "low_disrupt_lin": min_lin, "low_disrupt": f"{min_d}/{min_n} ({min_r:.2f})",
                    "p_fisher": f"{p_fish:.2e}",
                    "lineage_lf_counts": lin_str,
                })

    lf_rows.sort(key=lambda r: r["score"], reverse=True)
    lf_cols = [
        "score", "gene", "gene_class", "lf_polarity_class", "ref_chr", "ref_idx", "LN",
        "ref_lf", "ars_gtf_biotype", "ars_refseq_lqp", "n_exons", "sources_present",
        "high_disrupt_lin", "high_disrupt", "low_disrupt_lin", "low_disrupt",
        "p_fisher", "lineage_lf_counts",
    ]
    write_tsv(os.path.join(outdir, "lineage_lf_disruptions.tsv"), lf_rows, columns=lf_cols)

    # 11. General Copy-Number Quantification, Taxonomic Decomposition, Module Clustering & CN-PCA
    active_lineages_ordered = [l for l in LINEAGE_ORDER if l in lineages] + [
        l for l in sorted(lineages) if l not in LINEAGE_ORDER
    ]
    sample_tax = {s: map_taxonomic_levels(samples[s]["lineage"]) for s in all_sids}

    # Precompute walk-aware per-sample positions and ectopic targets for CNV architecture classification
    sid_g_locs: Dict[str, Dict[str, List[Tuple[int, str, int]]]] = {}
    for sid in all_sids:
        gmap: Dict[str, List[Tuple[int, str, int]]] = defaultdict(list)
        for wi, (ctg, _, _, tokens, _) in enumerate(walks_by_sid[sid]):
            for ti, (_, gname) in enumerate(tokens):
                gmap[gname].append((wi, ctg, ti))
        sid_g_locs[sid] = gmap

    ectopic_targets_by_gene: Dict[str, Set[str]] = defaultdict(set)
    for er in ectopic_rows:
        if er["event_class"] != "ref_placement_anomaly" and er.get("ectopic_chr"):
            ectopic_targets_by_gene[er["gene"]].add(str(er["ectopic_chr"]))

    cn_summary_rows: List[dict] = []
    multicopy_records: List[dict] = []
    regime_counts: Counter = Counter()

    cn_summary_cols = [
        "gene", "gene_class", "chrom_class", "ref_chr", "ref_idx", "ref_CN", "LN",
        "n_valid", "cn_regime", "cnv_architecture", "multi_cn_haps", "tandem_hap_frac", "ectopic_chr_targets",
        "min_cn", "median_cn", "mean_cn", "max_cn", "sd_cn",
        "mode_cn", "n_non_modal", "n_states", "frac_cn0", "frac_cn1", "frac_cn2",
        "frac_ge2", "frac_ge3", "cn_hist",
        "kw_p_lineage", "kw_fdr_lineage", "kw_eps2_lineage",
        "kw_p_grp7", "kw_fdr_grp7", "kw_eps2_grp7",
        "kw_p_bt_lineage", "kw_fdr_bt_lineage", "kw_eps2_bt_lineage",
        "kw_p_tvi", "kw_fdr_tvi", "kw_eps2_tvi",
        "eta2_lineage", "eta2_bal_lineage", "eta2_bal_grp7", "eta2_bal_tvi",
        "max_pair_vst", "max_pair_contrast",
        "d_eta2_genus", "d_eta2_species", "d_eta2_subspecies", "d_eta2_fine_lineage",
        "dominant_level",
        "bovinae_module", "nearest_bovinae_module", "bovinae_module_r",
        "bt_module", "nearest_bt_module", "bt_module_r",
        "sources_present", "is_non_primary_only",
        "grp7_means", "lineage_means",
    ]

    with gzip.open(os.path.join(outdir, "gene_copy_number_matrix.tsv.gz"), "wt", encoding="utf-8") as mf:
        mw = csv.writer(mf, delimiter="\t", lineterminator="\n")
        mw.writerow(["gene", "gene_class", "chrom_class", "ref_chr", "cn_regime"] + all_sids)

        for g in sorted(all_genes):
            vsids = valid_sids_for_gene(g)
            gclass = classify_gene(g)
            cclass = gene_chrom_class[g]
            ref_pos = gene_primary_ref.get(g, ("NonRef", -1, "*"))
            if not vsids:
                regime_counts["no_valid_samples"] += 1
                mw.writerow([g, gclass, cclass, ref_pos[0], "no_valid_samples"] + [cn[g][s] for s in all_sids])
                continue

            vals = [cn[g][s] for s in vsids]
            n_val = len(vals)
            mn_cn, mx_cn = min(vals), max(vals)
            if mn_cn == mx_cn:
                regime_counts["invariant"] += 1
                mw.writerow([g, gclass, cclass, ref_pos[0], "invariant"] + [cn[g][s] for s in all_sids])
                continue

            c_hist = Counter(vals)
            mode_cn, mode_n = sorted(c_hist.items(), key=lambda t: (-t[1], t[0]))[0]
            n_non_modal = n_val - mode_n
            n_ge2 = sum(1 for v in vals if v >= 2)
            n_0 = sum(1 for v in vals if v == 0)
            min_non_modal = min(4, max(2, n_val // 5))

            if n_ge2 < min_non_modal:
                reg = "pav_dominated" if n_0 >= min_non_modal else "rare_singleton"
            elif n_non_modal < min_non_modal:
                reg = "rare_singleton"
            elif mx_cn <= 4:
                reg = "low_copy_cnv"
            elif mx_cn <= 10:
                reg = "moderate_cnv"
            else:
                reg = "multicopy_array"

            regime_counts[reg] += 1
            mw.writerow([g, gclass, cclass, ref_pos[0], reg] + [cn[g][s] for s in all_sids])

            svals = sorted(vals)
            mid = n_val // 2
            med_cn = svals[mid] if n_val % 2 == 1 else 0.5 * (svals[mid - 1] + svals[mid])
            mean_cn = sum(vals) / n_val
            sd_cn = math.sqrt(sum((v - mean_cn) ** 2 for v in vals) / n_val)
            hist_str = ",".join(f"{k}:{c_hist[k]}" for k in sorted(c_hist))

            g_lin = [samples[s]["lineage"] for s in vsids]
            g_gen = [sample_tax[s][0] for s in vsids]
            g_sp = [sample_tax[s][1] for s in vsids]
            g_grp7 = [sample_tax[s][2] for s in vsids]
            g_tvi = [sample_tax[s][4] for s in vsids]
            g_bt_lin = [samples[s]["lineage"] if samples[s]["lineage"] in BT7_ORDER else "" for s in vsids]

            _, p_lin, eps_lin = kruskal_wallis(vals, g_lin)
            _, p_grp7, eps_grp7 = kruskal_wallis(vals, g_grp7)
            _, p_bt, eps_bt = kruskal_wallis(vals, g_bt_lin)
            _, p_tvi, eps_tvi = kruskal_wallis(vals, g_tvi)

            eta_gen = sample_eta2(vals, g_gen)
            eta_sp = sample_eta2(vals, g_sp)
            eta_sub = sample_eta2(vals, g_grp7)
            eta_lin = sample_eta2(vals, g_lin)
            d_gen = eta_gen
            d_sp = max(0.0, eta_sp - eta_gen)
            d_sub = max(0.0, eta_sub - eta_sp)
            d_lin = max(0.0, eta_lin - eta_sub)

            eta_bal_lin, max_pv, max_pc = balanced_eta2_and_max_pair_vst(vals, g_lin)
            eta_bal_grp7, _, _ = balanced_eta2_and_max_pair_vst(vals, g_grp7)
            eta_bal_tvi, _, _ = balanced_eta2_and_max_pair_vst(vals, g_tvi)

            by_l: Dict[str, List[int]] = defaultdict(list)
            by_g7: Dict[str, List[int]] = defaultdict(list)
            by_bt: Dict[str, List[int]] = defaultdict(list)
            for v, s in zip(vals, vsids):
                lin_s = samples[s]["lineage"]
                by_l[lin_s].append(v)
                by_g7[sample_tax[s][2]].append(v)
                if lin_s in BT7_ORDER:
                    by_bt[lin_s].append(v)

            lin_means_dict = {l: sum(by_l[l]) / len(by_l[l]) for l in active_lineages_ordered if by_l[l]}
            grp7_means_dict = {grp: sum(by_g7[grp]) / len(by_g7[grp]) for grp in GRP7_ORDER if by_g7[grp]}
            if not grp7_means_dict:
                grp7_means_dict = {grp: sum(vs) / len(vs) for grp, vs in sorted(by_g7.items())}
            bt_means_dict = {grp: sum(by_bt[grp]) / len(by_bt[grp]) for grp in BT7_ORDER if by_bt[grp]}

            n_multi_haps = 0
            n_same_local = 0
            n_same_dist = 0
            n_inter_ctg = 0
            for s in vsids:
                locs = sid_g_locs[s].get(g)
                if not locs or len(locs) < 2:
                    continue
                n_multi_haps += 1
                ctgs = {loc[1] for loc in locs}
                if len(ctgs) > 1:
                    n_inter_ctg += 1
                else:
                    wis = {loc[0] for loc in locs}
                    idxs = [loc[2] for loc in locs]
                    if len(wis) == 1 and (max(idxs) - min(idxs) <= 15):
                        n_same_local += 1
                    else:
                        n_same_dist += 1
            if n_multi_haps == 0:
                cnv_arch = "single_copy_or_pav"
                tandem_frac = ""
            else:
                tandem_frac = f"{n_same_local / n_multi_haps:.3f}"
                if n_same_local / n_multi_haps >= 0.75:
                    cnv_arch = "local_tandem"
                elif n_inter_ctg / n_multi_haps >= 0.50:
                    cnv_arch = "dispersed_inter_chr"
                elif n_same_dist / n_multi_haps >= 0.50:
                    cnv_arch = "intra_chr_distant"
                else:
                    cnv_arch = "mixed_local_and_dispersed"

            cat_info = catalog.get(g, {})
            row = {
                "gene": g,
                "gene_class": gclass,
                "chrom_class": cclass,
                "ref_chr": ref_pos[0],
                "ref_idx": ref_pos[1],
                "ref_CN": cn[g][effective_ref],
                "LN": seg_info[g][0],
                "n_valid": n_val,
                "cn_regime": reg,
                "cnv_architecture": cnv_arch,
                "multi_cn_haps": n_multi_haps,
                "tandem_hap_frac": tandem_frac,
                "ectopic_chr_targets": ";".join(sorted(ectopic_targets_by_gene.get(g, set()))),
                "min_cn": mn_cn,
                "median_cn": f"{med_cn:.2f}",
                "mean_cn": f"{mean_cn:.3f}",
                "max_cn": mx_cn,
                "sd_cn": f"{sd_cn:.3f}",
                "mode_cn": mode_cn,
                "n_non_modal": n_non_modal,
                "n_states": len(c_hist),
                "frac_cn0": f"{c_hist.get(0, 0) / n_val:.3f}",
                "frac_cn1": f"{c_hist.get(1, 0) / n_val:.3f}",
                "frac_cn2": f"{c_hist.get(2, 0) / n_val:.3f}",
                "frac_ge2": f"{n_ge2 / n_val:.3f}",
                "frac_ge3": f"{sum(1 for v in vals if v >= 3) / n_val:.3f}",
                "cn_hist": hist_str,
                "kw_p_lineage": p_lin,
                "kw_fdr_lineage": 1.0,
                "kw_eps2_lineage": eps_lin,
                "kw_p_grp7": p_grp7,
                "kw_fdr_grp7": 1.0,
                "kw_eps2_grp7": eps_grp7,
                "kw_p_bt_lineage": p_bt,
                "kw_fdr_bt_lineage": 1.0,
                "kw_eps2_bt_lineage": eps_bt,
                "kw_p_tvi": p_tvi,
                "kw_fdr_tvi": 1.0,
                "kw_eps2_tvi": eps_tvi,
                "eta2_lineage": eta_lin,
                "eta2_bal_lineage": eta_bal_lin,
                "eta2_bal_grp7": eta_bal_grp7,
                "eta2_bal_tvi": eta_bal_tvi,
                "max_pair_vst": max_pv,
                "max_pair_contrast": max_pc,
                "d_eta2_genus": d_gen,
                "d_eta2_species": d_sp,
                "d_eta2_subspecies": d_sub,
                "d_eta2_fine_lineage": d_lin,
                "dominant_level": "unstructured",
                "bovinae_module": "",
                "nearest_bovinae_module": "",
                "bovinae_module_r": "",
                "bt_module": "",
                "nearest_bt_module": "",
                "bt_module_r": "",
                "sources_present": cat_info.get("sources_present", ""),
                "is_non_primary_only": cat_info.get("is_non_primary_only", ""),
                "grp7_means": " | ".join(f"{k}:{v:.2f}" for k, v in grp7_means_dict.items()),
                "lineage_means": " | ".join(f"{k}:{v:.2f}" for k, v in lin_means_dict.items()),
                "_grp7_dict": grp7_means_dict,
                "_bt_dict": bt_means_dict,
            }
            cn_summary_rows.append(row)
            if reg in {"low_copy_cnv", "moderate_cnv", "multicopy_array"}:
                multicopy_records.append(row)

    # Apply BH-FDR separately to multi-copy CNVs vs PAV/singleton tiers
    other_cn_rows = [r for r in cn_summary_rows if r["cn_regime"] not in {"low_copy_cnv", "moderate_cnv", "multicopy_array"}]
    for subset in (multicopy_records, other_cn_rows):
        if not subset:
            continue
        for pcol, qcol in (
            ("kw_p_lineage", "kw_fdr_lineage"),
            ("kw_p_grp7", "kw_fdr_grp7"),
            ("kw_p_bt_lineage", "kw_fdr_bt_lineage"),
            ("kw_p_tvi", "kw_fdr_tvi"),
        ):
            qvals = bh_fdr([r[pcol] for r in subset])
            for r, q in zip(subset, qvals):
                r[qcol] = q

    dom_level_counts: Counter = Counter()
    arch_counts_sig: Counter = Counter()
    for r in cn_summary_rows:
        if r["kw_fdr_lineage"] < 0.05:
            jumps = [
                ("genus_Bubalus", r["d_eta2_genus"]),
                ("species_Bovina", r["d_eta2_species"]),
                ("subspecies_BosTaurus", r["d_eta2_subspecies"]),
                ("fine_lineage", r["d_eta2_fine_lineage"]),
            ]
            r["dominant_level"] = max(jumps, key=lambda t: t[1])[0]
        else:
            r["dominant_level"] = "unstructured"
        if r["cn_regime"] in {"low_copy_cnv", "moderate_cnv", "multicopy_array"}:
            dom_level_counts[r["dominant_level"]] += 1
            if r["kw_fdr_lineage"] < 0.05:
                arch_counts_sig[r["cnv_architecture"]] += 1

    # Cluster significantly stratified multi-copy CNVs at Bovinae and within-Bos taurus scopes
    sig_bov_recs = [r for r in multicopy_records if r["kw_fdr_grp7"] < 0.05]
    bov_grp_order = [g for g in GRP7_ORDER if any(g in r["_grp7_dict"] for r in sig_bov_recs)]
    if not bov_grp_order and sig_bov_recs:
        bov_grp_order = sorted({k for r in sig_bov_recs for k in r["_grp7_dict"]})
    bov_modules, bov_gene_map = cluster_cn_profiles(
        sig_bov_recs,
        multicopy_records,
        bov_grp_order,
        "_grp7_dict",
        target_k=6,
        scope_name="bovinae_7group",
        scope_prefix="M",
        effect_key="kw_eps2_grp7",
    )

    sig_bt_recs = [r for r in multicopy_records if r["kw_fdr_bt_lineage"] < 0.05]
    bt_modules, bt_gene_map = cluster_cn_profiles(
        sig_bt_recs,
        multicopy_records,
        BT7_ORDER,
        "_bt_dict",
        target_k=4,
        scope_name="bos_taurus_7lineage",
        scope_prefix="BT",
        effect_key="kw_eps2_bt_lineage",
    )

    all_module_rows = bov_modules + bt_modules
    cnv_module_cols = [
        "scope", "module_id", "module_label", "n_genes", "n_named",
        "n_low_copy", "n_moderate", "n_multicopy", "mean_silhouette",
        "high_groups", "low_groups", "centroid_zscores", "top_named_genes",
    ]
    write_tsv(os.path.join(outdir, "cnv_modules.tsv"), all_module_rows, columns=cnv_module_cols)

    # Sort and serialize gene_copy_number_summary.tsv
    cn_summary_rows.sort(
        key=lambda r: (
            r["cn_regime"] in {"low_copy_cnv", "moderate_cnv", "multicopy_array"},
            r["kw_fdr_lineage"] < 0.05,
            r["eta2_bal_lineage"],
            r["kw_eps2_lineage"],
        ),
        reverse=True,
    )
    formatted_cn_rows: List[dict] = []
    for r in cn_summary_rows:
        g = r["gene"]
        bm, nbm, br = bov_gene_map.get(g, ("", "", 0.0))
        btm, nbtm, btr = bt_gene_map.get(g, ("", "", 0.0))
        formatted_cn_rows.append({
            **{k: r[k] for k in cn_summary_cols},
            "kw_p_lineage": f"{r['kw_p_lineage']:.2e}",
            "kw_fdr_lineage": f"{r['kw_fdr_lineage']:.2e}",
            "kw_eps2_lineage": f"{r['kw_eps2_lineage']:.4f}",
            "kw_p_grp7": f"{r['kw_p_grp7']:.2e}",
            "kw_fdr_grp7": f"{r['kw_fdr_grp7']:.2e}",
            "kw_eps2_grp7": f"{r['kw_eps2_grp7']:.4f}",
            "kw_p_bt_lineage": f"{r['kw_p_bt_lineage']:.2e}",
            "kw_fdr_bt_lineage": f"{r['kw_fdr_bt_lineage']:.2e}",
            "kw_eps2_bt_lineage": f"{r['kw_eps2_bt_lineage']:.4f}",
            "kw_p_tvi": f"{r['kw_p_tvi']:.2e}",
            "kw_fdr_tvi": f"{r['kw_fdr_tvi']:.2e}",
            "kw_eps2_tvi": f"{r['kw_eps2_tvi']:.4f}",
            "eta2_lineage": f"{r['eta2_lineage']:.4f}",
            "eta2_bal_lineage": f"{r['eta2_bal_lineage']:.4f}",
            "eta2_bal_grp7": f"{r['eta2_bal_grp7']:.4f}",
            "eta2_bal_tvi": f"{r['eta2_bal_tvi']:.4f}",
            "max_pair_vst": f"{r['max_pair_vst']:.4f}",
            "d_eta2_genus": f"{r['d_eta2_genus']:.4f}",
            "d_eta2_species": f"{r['d_eta2_species']:.4f}",
            "d_eta2_subspecies": f"{r['d_eta2_subspecies']:.4f}",
            "d_eta2_fine_lineage": f"{r['d_eta2_fine_lineage']:.4f}",
            "bovinae_module": bm,
            "nearest_bovinae_module": nbm,
            "bovinae_module_r": f"{br:.4f}" if nbm else "",
            "bt_module": btm,
            "nearest_bt_module": nbtm,
            "bt_module_r": f"{btr:.4f}" if nbtm else "",
        })
    write_tsv(os.path.join(outdir, "gene_copy_number_summary.tsv"), formatted_cn_rows, columns=cn_summary_cols)

    # Haplotype CN-PCA on autosomal multi-copy CNVs (fallback to all non-ChrX if Autosome empty)
    pca_genes = [r["gene"] for r in multicopy_records if r["chrom_class"] == "Autosome"]
    if not pca_genes:
        pca_genes = [r["gene"] for r in multicopy_records if r["chrom_class"] != "ChrX"]

    bt_sids = [s for s in all_sids if samples[s]["species"] == "Bos taurus"]
    pca_scopes = [("all_bovinae", all_sids)]
    if len(bt_sids) >= 10:
        pca_scopes.append(("bos_taurus", bt_sids))

    pca_sample_rows: List[dict] = []
    pca_loading_rows: List[dict] = []
    pca_var_summary: Dict[str, List[float]] = {}

    for scope_name, scope_sids in pca_scopes:
        var_pcts, scores_by_pc, loadings_by_pc = compute_cn_pca(scope_sids, pca_genes, cn, n_pcs=5, seed=42)
        pca_var_summary[scope_name] = [round(v, 3) for v in var_pcts]
        for idx, sid in enumerate(scope_sids):
            rec_s = samples[sid]
            srow = {
                "scope": scope_name,
                "sample_id": sid,
                "species": rec_s["species"],
                "subspecies": rec_s["subspecies"],
                "breed": rec_s["breed"],
                "lineage": rec_s["lineage"],
                "grp7": sample_tax[sid][2],
            }
            for pc_i in range(5):
                srow[f"CN_PC{pc_i + 1}"] = f"{scores_by_pc[pc_i][idx]:.6f}" if pc_i < len(scores_by_pc) else "0.000000"
            pca_sample_rows.append(srow)

        for pc_i, loads in enumerate(loadings_by_pc):
            pc_name = f"CN_PC{pc_i + 1}"
            loads_sorted = sorted(loads, key=lambda t: t[1], reverse=True)
            pos_top = [(g_name, val, "positive", rank_i + 1) for rank_i, (g_name, val) in enumerate(loads_sorted[:25]) if val > 0]
            neg_top = [(g_name, val, "negative", rank_i + 1) for rank_i, (g_name, val) in enumerate(loads_sorted[-25:][::-1]) if val < 0]
            for g_name, val, direction, rank_val in pos_top + neg_top:
                pca_loading_rows.append({
                    "scope": scope_name,
                    "pc": pc_name,
                    "var_explained_pct": f"{var_pcts[pc_i]:.3f}",
                    "direction": direction,
                    "rank": rank_val,
                    "gene": g_name,
                    "gene_class": classify_gene(g_name),
                    "loading": f"{val:.6f}",
                })

    pca_sample_cols = ["scope", "sample_id", "species", "subspecies", "breed", "lineage", "grp7", "CN_PC1", "CN_PC2", "CN_PC3", "CN_PC4", "CN_PC5"]
    pca_loading_cols = ["scope", "pc", "var_explained_pct", "direction", "rank", "gene", "gene_class", "loading"]
    write_tsv(os.path.join(outdir, "cnv_sample_pca.tsv"), pca_sample_rows, columns=pca_sample_cols)
    write_tsv(os.path.join(outdir, "cnv_pca_loadings.tsv"), pca_loading_rows, columns=pca_loading_cols)

    summary = {
        "gfa": gfa_path,
        "ref_sample": effective_ref,
        "n_segments": len(all_genes),
        "n_gfa_samples": len(gfa_samples),
        "n_annotated_samples": len(all_sids),
        "applied_sample_aliases": applied_aliases,
        "unannotated_samples": unannotated,
        "unannotated_nearest_neighbors": unannotated_nn,
        "lineage_counts": dict(Counter(samples[s]["lineage"] for s in all_sids)),
        "counts": {
            "top_cnv_expansions": len(expansion_rows),
            "top_pav_deletions": len(pav_rows),
            "allelic_splits": len(allelic_split_rows),
            "nonref_genes": len(nonref_rows),
            "nonref_class_counts": dict(Counter(r["nonref_class"] for r in nonref_rows)),
            "multigene_cnv_blocks": len(blocks),
            "lineage_inversions": len(inv_rows),
            "lineage_inversions_multigene": sum(1 for r in inv_rows if r["inversion_class"] == "multi_gene"),
            "ectopic_translocations": len(ectopic_rows),
            "ectopic_lineage_specific": sum(1 for r in ectopic_rows if r["event_class"] == "lineage_specific_ectopic"),
            "ectopic_ref_placement_anomalies": sum(1 for r in ectopic_rows if r["event_class"] == "ref_placement_anomaly"),
            "lineage_novel_edges_reported": min(1500, len(novel_edge_rows)),
            "lineage_lf_disruptions": len(lf_rows),
            "lf_polarity_counts": dict(Counter(r["lf_polarity_class"] for r in lf_rows)),
            "cn_variable_genes": len(cn_summary_rows),
            "cnv_multicopy_total": len(multicopy_records),
            "cnv_multicopy_kw_fdr05": sum(1 for r in multicopy_records if r["kw_fdr_lineage"] < 0.05),
            "cnv_bovinae_modules": len(bov_modules),
            "cnv_bt_modules": len(bt_modules),
        },
        "cn_analysis": {
            "cn_regime_counts": dict(regime_counts),
            "cnv_dominant_level_counts": dict(dom_level_counts),
            "cnv_architecture_counts": dict(arch_counts_sig),
            "bovinae_modules": [
                {"module_id": m["module_id"], "module_label": m["module_label"], "n_genes": m["n_genes"], "mean_silhouette": m["mean_silhouette"]}
                for m in bov_modules
            ],
            "bt_modules": [
                {"module_id": m["module_id"], "module_label": m["module_label"], "n_genes": m["n_genes"], "mean_silhouette": m["mean_silhouette"]}
                for m in bt_modules
            ],
            "cnv_pca_var_explained_pct": pca_var_summary,
        },
    }
    with open(os.path.join(outdir, "summary.json"), "w", encoding="utf-8") as sf:
        json.dump(summary, sf, indent=2)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze pangene GFA for lineage/subspecies CNVs and structural events.")
    parser.add_argument("--gfa", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--pca", default="")
    parser.add_argument("--grouping-map", default="")
    parser.add_argument("--cluster-catalog", default="")
    parser.add_argument("--ref-sample", default="85D7A68E_0")
    parser.add_argument("--sample-alias", action="append", default=[], help="OLD=NEW sample ID alias for GFA walk labels (repeatable).")
    parser.add_argument("--ref-gtf", default="", help="Reference annotation GTF (.gtf or .gtf.gz) for gene biotype status.")
    parser.add_argument("--ref-pep", default="", help="Reference protein FASTA (.faa or .faa.gz) for LOW QUALITY PROTEIN flags.")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    aliases: Dict[str, str] = {}
    for spec in args.sample_alias:
        if "=" not in spec:
            raise ValueError(f"--sample-alias must be OLD=NEW, got {spec!r}")
        old_id, new_id = spec.split("=", 1)
        aliases[old_id.strip()] = new_id.strip()

    analyze_gfa(
        gfa_path=args.gfa,
        metadata_path=args.metadata,
        outdir=args.outdir,
        pca_path=args.pca,
        grouping_map_path=args.grouping_map,
        cluster_catalog_path=args.cluster_catalog,
        ref_sample=args.ref_sample,
        sample_aliases=aliases,
        ref_gtf_path=args.ref_gtf,
        ref_pep_path=args.ref_pep,
    )


if __name__ == "__main__":
    main()
