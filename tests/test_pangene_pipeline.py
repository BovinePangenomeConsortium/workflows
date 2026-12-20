#!/usr/bin/env python3
"""Unit and integration tests for the refined pangene workflow scripts and Snakemake rules."""

import csv
import gzip
import json
import os
import py_compile
import re
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(REPO_ROOT, "scripts")
sys.path.insert(0, SCRIPTS_DIR)

import pangene_analyze_gfa
import pangene_filter_paf
import pangene_prepare_panproteome
import pangene_validate_paf


class TestPangenePipeline(unittest.TestCase):
    def test_merge_priority_and_self_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            f1 = os.path.join(tmp, "ens.faa.gz")
            f2 = os.path.join(tmp, "yak.faa")
            paf1 = os.path.join(tmp, "ens.self.paf.gz")
            out_faa = os.path.join(tmp, "merged.faa.gz")
            out_prov = os.path.join(tmp, "merged.prov.tsv")

            with gzip.open(f1, "wt", encoding="utf-8") as fh:
                fh.write(">GENE1:ENSBTAP1\nMAAAAAAAAAAAAAAA\n")
                fh.write(">BADFS:ENSBTAP2\nMCCCCCCCCCCCCCCC\n")
                fh.write(">LOWCOV:ENSBTAP3\nMDDDDDDDDDDDDDDD\n")
                fh.write(">ENSBTAG00001:ENSBTAP4\nMEEEEEEEEEEEEEEE\n")

            with open(f2, "w", encoding="utf-8") as fh:
                fh.write(">GENE1:YAKP1\nMAAAAAAAAAAAAAAA\n")  # identical to ens GENE1 -> deduplicated
                fh.write(">YAKNOVEL:YAKP2\nMFFFFFFFFFFFFFFF\n")
                fh.write(">GENE1_ALT:YAKP3\nMEEEEEEEEEEEEEEE\n")  # identical to ens ENSBTAG00001 -> keeps ens priority=1

            with gzip.open(paf1, "wt", encoding="utf-8") as fh:
                fh.write("GENE1:ENSBTAP1\t16\t0\t16\t+\t1\t1000\t10\t60\t16\t16\t60\tAS:i:80\tfs:i:0\tst:i:0\n")
                fh.write("BADFS:ENSBTAP2\t16\t0\t16\t+\t1\t1000\t10\t60\t15\t16\t60\tAS:i:70\tfs:i:1\tst:i:0\n")
                fh.write("LOWCOV:ENSBTAP3\t16\t0\t6\t+\t1\t1000\t10\t30\t6\t6\t60\tAS:i:30\tfs:i:0\tst:i:0\n")
                fh.write("ENSBTAG00001:ENSBTAP4\t16\t0\t16\t+\t1\t1000\t10\t60\t16\t16\t60\tAS:i:80\tfs:i:0\tst:i:0\n")

            cmd = [
                sys.executable, os.path.join(SCRIPTS_DIR, "pangene_prepare_panproteome.py"), "merge",
                "--inputs", f"ARS_Ensembl:1:{f1}",
                "--inputs", f"Yak:2:{f2}",
                "--self-paf", f"ARS_Ensembl:{paf1}",
                "--out-faa", out_faa,
                "--out-provenance", out_prov,
                "--min-aa", "10",
            ]
            subprocess.run(cmd, check=True)

            with gzip.open(out_faa, "rt", encoding="utf-8") as fh:
                headers = [line[1:].split()[0] for line in fh if line.startswith(">")]
            self.assertIn("GENE1:ENSBTAP1", headers)
            self.assertIn("YAKNOVEL:YAKP2", headers)
            self.assertIn("ENSBTAG00001:ENSBTAP4", headers)
            self.assertNotIn("BADFS:ENSBTAP2", headers)
            self.assertNotIn("LOWCOV:ENSBTAP3", headers)
            self.assertNotIn("GENE1:YAKP1", headers)

            with open(out_prov, "r", encoding="utf-8") as fh:
                prov = {r["protein_header"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(prov["BADFS:ENSBTAP2"]["kept"], "0")
            self.assertIn("fs=1>0", prov["BADFS:ENSBTAP2"]["drop_reason"])
            self.assertEqual(prov["LOWCOV:ENSBTAP3"]["kept"], "0")
            self.assertIn("qcov=", prov["LOWCOV:ENSBTAP3"]["drop_reason"])
            self.assertEqual(prov["GENE1:YAKP1"]["kept"], "0")
            self.assertIn("dup_of:GENE1:ENSBTAP1", prov["GENE1:YAKP1"]["drop_reason"])

    def test_relabel_clusters_and_prevent_collisions(self):
        with tempfile.TemporaryDirectory() as tmp:
            in_faa = os.path.join(tmp, "raw.faa")
            in_clstr = os.path.join(tmp, "raw.faa.clstr")
            prov_tsv = os.path.join(tmp, "prov.tsv")
            out_faa = os.path.join(tmp, "relabeled.faa")
            out_clstr = os.path.join(tmp, "relabeled.clstr")
            out_cat = os.path.join(tmp, "catalog.tsv")
            out_qc_json = os.path.join(tmp, "qc.json")
            out_splits = os.path.join(tmp, "splits.tsv")

            with open(in_faa, "w", encoding="utf-8") as fh:
                fh.write(">ENSBTAG00009:ENSBTAP9\nMAAAAAAAAA\n")
                fh.write(">MYGENE:YAKP9\nMCCCCCCCCC\n")
                fh.write(">YAKONLY:YAKP10\nMDDDDDDDDD\n")

            with open(in_clstr, "w", encoding="utf-8") as fh:
                fh.write(">Cluster 0\n")
                fh.write("0\t120aa, >ENSBTAG00009:ENSBTAP9... *\n")
                fh.write("1\t110aa, >MYGENE:ENSBTAP99... at 95.00%\n")
                fh.write(">Cluster 1\n")
                fh.write("0\t100aa, >MYGENE:YAKP9... *\n")
                fh.write(">Cluster 2\n")
                fh.write("0\t90aa, >YAKONLY:YAKP10... *\n")

            with open(prov_tsv, "w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh, delimiter="\t")
                w.writerow(["protein_header", "out_header", "gene_symbol", "protein_id", "source", "priority", "aa_len", "is_named", "self_qc_status", "self_fs", "self_st", "self_qcov", "kept", "drop_reason"])
                w.writerow(["ENSBTAG00009:ENSBTAP9", "ENSBTAG00009:ENSBTAP9", "ENSBTAG00009", "ENSBTAP9", "ARS_Ensembl", "1", "120", "0", "pass", "0", "0", "1.0", "1", ""])
                w.writerow(["MYGENE:ENSBTAP99", "MYGENE:ENSBTAP99", "MYGENE", "ENSBTAP99", "ARS_Ensembl", "1", "110", "1", "pass", "0", "0", "1.0", "1", ""])
                w.writerow(["MYGENE:YAKP9", "MYGENE:YAKP9", "MYGENE", "YAKP9", "Yak", "2", "100", "1", "pass", "0", "0", "1.0", "1", ""])
                w.writerow(["YAKONLY:YAKP10", "YAKONLY:YAKP10", "YAKONLY", "YAKP10", "Yak", "2", "90", "1", "pass", "0", "0", "1.0", "1", ""])

            cmd = [
                sys.executable, os.path.join(SCRIPTS_DIR, "pangene_prepare_panproteome.py"), "relabel",
                "--in-faa", in_faa,
                "--in-clstr", in_clstr,
                "--provenance", prov_tsv,
                "--out-faa", out_faa,
                "--out-clstr", out_clstr,
                "--out-catalog", out_cat,
                "--out-qc-json", out_qc_json,
                "--out-splits-tsv", out_splits,
            ]
            subprocess.run(cmd, check=True)

            with open(out_faa, "r", encoding="utf-8") as fh:
                reps = [line[1:].strip() for line in fh if line.startswith(">")]
            self.assertEqual(reps, ["MYGENE:ENSBTAP9", "MYGENE_c1:YAKP9", "YAKONLY:YAKP10"])

            with open(out_clstr, "r", encoding="utf-8") as fh:
                clstr_txt = fh.read()
            self.assertIn(">MYGENE:ENSBTAP9... *", clstr_txt)
            self.assertIn(">MYGENE_c1:YAKP9... *", clstr_txt)

            with open(out_cat, "r", encoding="utf-8") as fh:
                cat = {r["cluster_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(cat["0"]["gene_symbol"], "MYGENE")
            self.assertEqual(cat["0"]["is_non_primary_only"], "0")
            self.assertEqual(cat["1"]["gene_symbol"], "MYGENE_c1")
            self.assertEqual(cat["2"]["is_non_primary_only"], "1")

            with open(out_qc_json, "r", encoding="utf-8") as fh:
                qc_data = json.load(fh)
            self.assertEqual(qc_data["total_clusters"], 3)
            self.assertEqual(qc_data["n_same_symbol_splits"], 1)
            self.assertEqual(qc_data["n_cross_source_symbol_splits"], 1)
            self.assertEqual(qc_data["clusters_per_source"]["ARS_Ensembl"], 1)
            self.assertEqual(qc_data["unique_clusters_per_source"]["Yak"], 2)

            with open(out_splits, "r", encoding="utf-8") as fh:
                splits = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(splits), 1)
            self.assertEqual(splits[0]["gene_symbol"], "MYGENE")
            self.assertEqual(splits[0]["split_type"], "cross_source_only")
            self.assertEqual(splits[0]["cluster_ids"], "0;1")

    def test_merge_hygiene_isoforms_and_qc_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            ref_faa = os.path.join(tmp, "refseq.faa.gz")
            out_faa = os.path.join(tmp, "merged.faa.gz")
            out_prov = os.path.join(tmp, "prov.tsv")
            out_qc = os.path.join(tmp, "merge_qc.tsv")

            long_ok = "M" + ("A" * 59)       # 60 aa
            longer_xp = "M" + ("A" * 69)     # 70 aa
            np_ok = "M" + ("A" * 61)         # 62 aa (>= 0.80 * 70 = 56) -> preferred NP_ over XP_!
            np_short = "M" + ("C" * 51)      # 52 aa (< 0.80 * 80 = 64) -> loses to longer XP_
            xp_long = "M" + ("C" * 79)       # 80 aa
            too_short = "M" + ("D" * 30)     # 31 aa (< 50)
            int_stop = "M" + ("E" * 30) + "*" + ("E" * 29)  # 61 aa, internal *
            trailing_stop = "M" + ("F" * 59) + "*"          # trailing * stripped -> 60 aa OK!
            high_x = "M" + ("X" * 10) + ("G" * 49)          # 10/60 = 16.7% > 5%

            with gzip.open(ref_faa, "wt", encoding="utf-8") as fh:
                # 4 MT genes on accession NC_006853.1 -> auto-detected as MT contig
                fh.write(f">ND1:YP_1 NC_006853.1\n{long_ok}\n")
                fh.write(f">ND2:YP_2 NC_006853.1\n{long_ok}\n")
                fh.write(f">COX1:YP_3 NC_006853.1\n{long_ok}\n")
                fh.write(f">CYTB:YP_4 NC_006853.1\n{long_ok}\n")
                # Explicit MT contig name
                fh.write(f">CUSTOMMT:YP_5 chrM\n{long_ok}\n")
                # Isoforms: NP_ >= 0.8 * max_len beats slightly longer XP_
                fh.write(f">GENEA:NP_100 1\n{np_ok}\n")
                fh.write(f">GENEA:XP_200 1\n{longer_xp}\n")
                # Isoforms: NP_ < 0.8 * max_len loses to longer XP_
                fh.write(f">GENEB:NP_101 2\n{np_short}\n")
                fh.write(f">GENEB:XP_201 2\n{xp_long}\n")
                # Hygiene drops & trailing * survival
                fh.write(f">SHORTG:XP_300 3\n{too_short}\n")
                fh.write(f">STOPG:XP_301 3\n{int_stop}\n")
                fh.write(f">HIGHXG:XP_302 3\n{high_x}\n")
                fh.write(f">CLEANSTOP:NP_303 3\n{trailing_stop}\n")

            cmd = [
                sys.executable, os.path.join(SCRIPTS_DIR, "pangene_prepare_panproteome.py"), "merge",
                "--inputs", f"TestRef:1:{ref_faa}",
                "--isoform-mode", "longest",
                "--out-faa", out_faa,
                "--out-provenance", out_prov,
                "--out-qc-tsv", out_qc,
            ]
            subprocess.run(cmd, check=True)

            with gzip.open(out_faa, "rt", encoding="utf-8") as fh:
                seqs = {}
                cur = None
                for line in fh:
                    if line.startswith(">"):
                        cur = line[1:].split()[0]
                        seqs[cur] = []
                    else:
                        seqs[cur].append(line.strip())
                seqs = {k: "".join(v) for k, v in seqs.items()}

            self.assertEqual(set(seqs.keys()), {"GENEA:NP_100", "GENEB:XP_201", "CLEANSTOP:NP_303"})
            self.assertEqual(seqs["CLEANSTOP:NP_303"], trailing_stop[:-1])

            with open(out_qc, "r", encoding="utf-8") as fh:
                qc_rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(qc_rows), 1)
            r = qc_rows[0]
            self.assertEqual(r["raw_records"], "13")
            self.assertEqual(r["dropped_mt"], "5")
            self.assertEqual(r["dropped_short"], "1")
            self.assertEqual(r["dropped_internal_stop"], "1")
            self.assertEqual(r["dropped_high_x"], "1")
            self.assertEqual(r["collapsed_isoforms"], "2")
            self.assertEqual(r["kept_for_cdhit"], "3")

    def test_anchor_dedup_priority_rep_tiers_and_filter_paf(self):
        with tempfile.TemporaryDirectory() as tmp:
            ars_ref = os.path.join(tmp, "ars_ref.faa.gz")
            ars_ens = os.path.join(tmp, "ars_ens.faa.gz")
            ind_ref = os.path.join(tmp, "ind_ref.faa.gz")
            buf_ref = os.path.join(tmp, "buf_ref.faa.gz")

            raw_ars = os.path.join(tmp, "raw_ars.pep.faa.gz")
            raw_ind = os.path.join(tmp, "raw_ind.pep.faa.gz")
            gtf_ars = os.path.join(tmp, "ars.gtf.gz")

            s50 = "M" + ("A" * 49)
            s60 = "M" + ("A" * 59)
            s80 = "M" + ("A" * 79)
            s_novel = "M" + ("C" * 59)
            s_multi = "M" + ("D" * 59)
            s_single = "M" + ("E" * 59)
            s_ens_only = "M" + ("F" * 59)

            with gzip.open(ars_ref, "wt", encoding="utf-8") as fh:
                # ANKGENE: NP_ 60aa vs XP_ 80aa -> match_anchor prio=1 picks NP_ (60aa)
                fh.write(f">ANKGENE:NP_1 1\n{s60}\n")
                fh.write(f">ANKGENE:XP_1 1\n{s80}\n")
                # BADLQP: dropped by LQP filter -> rescued by ARS_Ensembl prio=2
                fh.write(f">BADLQP:XP_2 1\n{s60}\n")
                # ERV1: dropped as TE/ERV
                fh.write(f">LOC999:XP_3 1\n{s60}\n")

            with gzip.open(ars_ens, "wt", encoding="utf-8") as fh:
                fh.write(f">ANKGENE:ENSBTAP1 1\n{s80}\n")  # covered by prio 1 -> anchor_symbol_covered
                fh.write(f">BADLQP:ENSBTAP2 1\n{s_ens_only}\n")  # prio 1 failed LQP -> rescued here!

            with gzip.open(ind_ref, "wt", encoding="utf-8") as fh:
                fh.write(f">ANKGENE:XP_IND1 1\n{s60}\n")  # covered by anchor -> dropped
                fh.write(f">INDNOVEL:XP_IND2 1\n{s_novel}\n")  # novel named -> curated
                fh.write(f">LOC1001:XP_IND3 1\n{s_multi}\n")  # shared LOC -> curated
                fh.write(f">LOC1002:XP_IND4 1\n{s_single}\n")  # single-source LOC -> inclusive

            with gzip.open(buf_ref, "wt", encoding="utf-8") as fh:
                fh.write(f">LOC2001:XP_BUF1 1\n{s_multi}\n")  # exact match to LOC1001 -> deduped in merge

            with gzip.open(raw_ars, "wt", encoding="utf-8") as fh:
                fh.write(">NP_1 ankyrin gene\n")
                fh.write(">XP_1 ankyrin gene isoform X1\n")
                fh.write(">XP_2 LOW QUALITY PROTEIN: bad gene\n")
                fh.write(">XP_3 endogenous retrovirus group K\n")
            with gzip.open(raw_ind, "wt", encoding="utf-8") as fh:
                fh.write(">XP_IND1 ankyrin gene\n")
                fh.write(">XP_IND2 novel immune factor\n")
                fh.write(">XP_IND3 butyrophilin-like protein\n")
                fh.write(">XP_IND4 uncharacterized protein LOC1002\n")
            with gzip.open(gtf_ars, "wt", encoding="utf-8") as fh:
                fh.write('1\tRefSeq\tCDS\t10\t50\t.\t+\t0\tgene_id "ANKGENE"; protein_id "NP_1";\n')
                fh.write('1\tRefSeq\tCDS\t100\t160\t.\t+\t0\tgene_id "ANKGENE"; protein_id "NP_1";\n')

            merged_faa = os.path.join(tmp, "merged.faa.gz")
            prov_tsv = os.path.join(tmp, "prov.tsv")
            qc_tsv = os.path.join(tmp, "merge_qc.tsv")
            subprocess.run([
                sys.executable, os.path.join(SCRIPTS_DIR, "pangene_prepare_panproteome.py"), "merge",
                "--inputs", f"ARS_Ref:1:{ars_ref}",
                "--inputs", f"ARS_Ens:2:{ars_ens}",
                "--inputs", f"Ind_Ref:3:{ind_ref}",
                "--inputs", f"Buf_Ref:4:{buf_ref}",
                "--raw-pep", f"ARS_Ref:{raw_ars}",
                "--raw-pep", f"Ind_Ref:{raw_ind}",
                "--gtf", f"ARS_Ref:{gtf_ars}",
                "--isoform-mode", "match_anchor",
                "--anchor-max-priority", "2",
                "--dedup-anchor-symbols",
                "--out-faa", merged_faa,
                "--out-provenance", prov_tsv,
                "--out-qc-tsv", qc_tsv,
            ], check=True)

            with gzip.open(merged_faa, "rt", encoding="utf-8") as fh:
                kept_toks = [l[1:].split()[0] for l in fh if l.startswith(">")]
            self.assertEqual(
                set(kept_toks),
                {"ANKGENE:NP_1", "BADLQP:ENSBTAP2", "INDNOVEL:XP_IND2", "LOC1001:XP_IND3", "LOC1002:XP_IND4"},
            )
            with open(prov_tsv, "r", encoding="utf-8") as fh:
                prov = {r["protein_header"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(prov["ANKGENE:NP_1"]["n_exons"], "2")
            self.assertEqual(prov["BADLQP:XP_2"]["drop_reason"], "lqp_or_partial")
            self.assertEqual(prov["LOC999:XP_3"]["drop_reason"], "te_or_erv")
            self.assertEqual(prov["ANKGENE:ENSBTAP1"]["drop_reason"], "anchor_symbol_covered")

            # Simulate CD-HIT where Ind_Ref longer protein sits alongside ARS_Ref protein in Cluster 0
            # and verify --prefer-priority-rep-seq restores ARS_Ref's shorter NP_1 sequence + '*' marker
            in_raw_faa = os.path.join(tmp, "cdhit.raw.faa")
            in_clstr = os.path.join(tmp, "cdhit.raw.faa.clstr")
            with open(in_raw_faa, "w", encoding="utf-8") as fh:
                fh.write(f">INDNOVEL:XP_IND2\n{s80}\n")  # suppose CD-HIT picked longer Ind seq as rep
                fh.write(f">BADLQP:ENSBTAP2\n{s_ens_only}\n")
                fh.write(f">LOC1001:XP_IND3\n{s_multi}\n")
                fh.write(f">LOC1002:XP_IND4\n{s_single}\n")
            with open(in_clstr, "w", encoding="utf-8") as fh:
                fh.write(">Cluster 0\n")
                fh.write("0\t80aa, >INDNOVEL:XP_IND2... *\n")
                fh.write("1\t60aa, >ANKGENE:NP_1... at 95.00%\n")
                fh.write(">Cluster 1\n")
                fh.write("0\t60aa, >BADLQP:ENSBTAP2... *\n")
                fh.write(">Cluster 2\n")
                fh.write("0\t60aa, >LOC1001:XP_IND3... *\n")
                fh.write(">Cluster 3\n")
                fh.write("0\t60aa, >LOC1002:XP_IND4... *\n")

            # Note: use synthetic Cluster 0 testing seq swap (pretend Cluster 2 is Ind+Buf via prov or named INDNOVEL)
            out_prefix = os.path.join(tmp, "pan.pep.clustered")
            subprocess.run([
                sys.executable, os.path.join(SCRIPTS_DIR, "pangene_prepare_panproteome.py"), "relabel",
                "--in-faa", in_raw_faa,
                "--in-clstr", in_clstr,
                "--all-faa", merged_faa,
                "--prefer-priority-rep-seq",
                "--anchor-max-priority", "2",
                "--provenance", prov_tsv,
                "--out-faa", f"{out_prefix}.faa",
                "--out-clstr", f"{out_prefix}.clstr",
                "--out-catalog", f"{out_prefix}.catalog.tsv",
                "--out-tier-prefix", out_prefix,
                "--out-qc-json", f"{out_prefix}.qc.json",
                "--out-splits-tsv", f"{out_prefix}.splits.tsv",
            ], check=True)

            # Cluster 0 had prio=1 (ANKGENE:NP_1) + prio=3 (INDNOVEL:XP_IND2) -> seq_rep becomes ANKGENE:NP_1 (60aa = s60)!
            with open(f"{out_prefix}.faa", "r", encoding="utf-8") as fh:
                faa_seqs = {}
                cur = None
                for l in fh:
                    if l.startswith(">"):
                        cur = l[1:].split()[0]
                        faa_seqs[cur] = []
                    else:
                        faa_seqs[cur].append(l.strip())
                faa_seqs = {k: "".join(v) for k, v in faa_seqs.items()}
            self.assertEqual(faa_seqs["ANKGENE:NP_1"], s60)

            with open(f"{out_prefix}.clstr", "r", encoding="utf-8") as fh:
                clstr_txt = fh.read()
            self.assertIn(">ANKGENE:NP_1... *", clstr_txt)
            self.assertNotIn(">INDNOVEL:XP_IND2... *", clstr_txt)

            with open(f"{out_prefix}.tier_core.ids", encoding="utf-8") as fh:
                core_ids = set(fh.read().splitlines())
            with open(f"{out_prefix}.tier_curated.ids", encoding="utf-8") as fh:
                cur_ids = set(fh.read().splitlines())
            with open(f"{out_prefix}.tier_inclusive.ids", encoding="utf-8") as fh:
                inc_ids = set(fh.read().splitlines())
            self.assertEqual(core_ids, {"ANKGENE:NP_1", "BADLQP:ENSBTAP2"})
            # LOC1001:XP_IND3 is single-source in kept (Buf dup dropped in merge), so here curated == core unless multi-src or named
            self.assertTrue(core_ids.issubset(cur_ids))
            self.assertTrue(cur_ids.issubset(inc_ids))
            self.assertEqual(inc_ids, {"ANKGENE:NP_1", "BADLQP:ENSBTAP2", "LOC1001:XP_IND3", "LOC1002:XP_IND4"})

            # Test pangene_filter_paf.py
            paf_gz = os.path.join(tmp, "SAMPLE1.paf.gz")
            with gzip.open(paf_gz, "wt", encoding="utf-8") as fh:
                fh.write("ANKGENE:NP_1\t60\t0\t60\t+\t1\t1000\t0\t180\t60\t60\t60\n")
                fh.write("BADLQP:ENSBTAP2\t60\t0\t60\t+\t1\t1000\t200\t380\t60\t60\t60\n")
                fh.write("LOC1002:XP_IND4\t60\t0\t60\t+\t2\t1000\t0\t180\t60\t60\t60\n")
            excl = os.path.join(tmp, "excl.txt")
            with open(excl, "w", encoding="utf-8") as fh:
                fh.write("BADLQP\n")
            fdir = os.path.join(tmp, "filtered")
            written = pangene_filter_paf.filter_pafs(
                [paf_gz],
                allowed_ids=core_ids,
                excluded_genes={"BADLQP"},
                outdir=fdir,
                use_gzip=False,
            )
            self.assertEqual(len(written), 1)
            with open(written[0], encoding="utf-8") as fh:
                lines = fh.read().splitlines()
            self.assertEqual(len(lines), 1)
            self.assertTrue(lines[0].startswith("ANKGENE:NP_1\t"))

    def test_validate_paf_intron_and_retrocopy(self):
        with tempfile.TemporaryDirectory() as tmp:
            paf = os.path.join(tmp, "IND01.pan.clustered.outs097.paf.gz")
            out_tsv = os.path.join(tmp, "val.tsv")
            with gzip.open(paf, "wt", encoding="utf-8") as fh:
                # Multi-exon original copy (3 introns)
                fh.write("SNRNP35:ENSBTAP1\t245\t0\t245\t+\t17\t10000\t100\t5000\t240\t245\t60\tAS:i:1100\tms:i:1080\tfs:i:0\tst:i:0\tcg:Z:60M1000~gt60M1200~ag60M800~gc65M\n")
                # Intronless retrocopy on chr12 with 1 frameshift
                fh.write("SNRNP35:ENSBTAP1\t245\t0\t240\t+\t12\t10000\t2000\t2720\t210\t240\t60\tAS:i:850\tms:i:830\tfs:i:1\tst:i:0\tcg:Z:240M\n")

            rows = pangene_validate_paf.validate_pafs([paf], {"SNRNP35"}, min_qcov=0.5, include_cs=False)
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["sample"], "IND01")
            self.assertEqual(rows[0]["n_introns"], 3)
            self.assertEqual(rows[0]["n_exons"], 4)
            self.assertEqual(rows[0]["copy_mechanism"], "multi_exon")
            self.assertEqual(rows[1]["n_introns"], 0)
            self.assertEqual(rows[1]["fs"], 1)
            self.assertEqual(rows[1]["copy_mechanism"], "intronless_or_single_exon")

            cmd = [
                sys.executable, os.path.join(SCRIPTS_DIR, "pangene_validate_paf.py"),
                "--pafs", paf, "--genes", "SNRNP35", "--out", out_tsv,
            ]
            subprocess.run(cmd, check=True)
            self.assertTrue(os.path.exists(out_tsv))

    def test_analyze_gfa_end_to_end_synthetic(self):
        with tempfile.TemporaryDirectory() as tmp:
            meta_csv = os.path.join(tmp, "meta.csv")
            gfa_path = os.path.join(tmp, "test.gfa")
            outdir = os.path.join(tmp, "out")

            # 6 Taurine_European (2 male Y-bearing with X_cov=0.01), 5 Indicine_SA_Am (1 noisy LF)
            samples = [
                ("REF_0", "0", "F", "Bos taurus", "Taurine", "Hereford", "All;Bovinae_n1", "0.996", "0.99", "80"),
                ("TAU1_0", "0", "F", "Bos taurus", "Taurine", "Jersey", "All;Bovinae_n1", "0.995", "0.95", "60"),
                ("TAU2_0", "0", "F", "Bos taurus", "Taurine", "Holstein", "All;Bovinae_n1", "0.995", "0.95", "60"),
                ("TAU3_0", "0", "F", "Bos taurus", "Taurine", "Brown Swiss", "All;Bovinae_n1", "0.995", "0.95", "60"),
                ("TAUM1_0", "0", "M", "Bos taurus", "Taurine", "Angus", "All;Bovinae_n1", "0.995", "0.01", "60"),
                ("TAUM2_0", "0", "M", "Bos taurus", "Taurine", "Simmental", "All;Bovinae_n1", "0.995", "0.01", "60"),
                ("IND1_0", "0", "F", "Bos taurus", "Indicine", "Gyr", "All;Bovinae_n1", "0.994", "0.95", "60"),
                ("IND2_0", "0", "F", "Bos taurus", "Indicine", "Nelore", "All;Bovinae_n1", "0.994", "0.95", "60"),
                ("IND3_0", "0", "F", "Bos taurus", "Indicine", "Sahiwal", "All;Bovinae_n1", "0.994", "0.95", "60"),
                ("IND4_0", "0", "F", "Bos taurus", "Indicine", "Tharparkar", "All;Bovinae_n1", "0.994", "0.95", "60"),
                ("INDNOISE_0", "0", "F", "Bos taurus", "Indicine", "Brahman", "All;Bovinae_n1", "0.994", "0.95", "60"),
            ]
            with open(meta_csv, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(["Animal ID", "Haplotype", "Sex", "Species", "Subspecies", "Breed", "Graphs", "autosomes covered", "X covered", "NG50", "SNPs", "InDels"])
                for aid, hap, sex, sp, sub, br, gr, ac, xc, ng in samples:
                    w.writerow([aid.split("_")[0], hap, sex, sp, sub, br, gr, ac, xc, ng, "5000000", "900000"])

            genes = ["FL1", "SKIDA1", "FL2", "GLO1", "GLO1ALT", "FL3", "INV1", "INV2", "INV3", "FL4", "EXP1", "FL5", "CDC6", "ECT1", "XGENE"]
            with open(gfa_path, "w", encoding="utf-8") as fh:
                for g in genes:
                    fh.write(f"S\t{g}\t*\tLN:i:300\tng:i:11\tnc:i:11\tc1:i:11\tc2:i:0\tpp:Z:{g}:P1\n")

                for aid, hap, sex, sp, sub, br, gr, ac, xc, ng in samples:
                    sid_parts = aid.split("_")
                    is_ind = sub == "Indicine"
                    is_male = sex == "M"
                    is_noise = aid == "INDNOISE_0"

                    # Chr 1 walk:
                    # - SKIDA1 deleted cleanly in all Indicine (FL1 -> FL2)
                    # - GLO1 vs GLO1ALT mutually exclusive between FL2 and FL3
                    # - INV1/INV2/INV3 inverted in all Indicine
                    # - EXP1 expanded 4x in Indicine vs 1x in Taurine
                    # - CDC6 lf=1 in clean Indicine, lf=0 in Taurine (and noisy sample has many lf=1)
                    walk1 = [">FL1"]
                    lf1 = [0]
                    if not is_ind:
                        walk1.append(">SKIDA1")
                        lf1.append(1 if is_noise else 0)
                    walk1.append(">FL2")
                    lf1.append(1 if is_noise else 0)
                    walk1.append(">GLO1ALT" if is_ind else ">GLO1")
                    lf1.append(1 if is_noise else 0)
                    walk1.append(">FL3")
                    lf1.append(0)
                    if is_ind:
                        walk1.extend(["<INV3", "<INV2", "<INV1"])
                    else:
                        walk1.extend([">INV1", ">INV2", ">INV3"])
                    lf1.extend([0, 0, 0])
                    walk1.append(">FL4")
                    lf1.append(1 if is_noise else 0)
                    for _ in range(4 if is_ind else 1):
                        walk1.append(">EXP1")
                        lf1.append(0)
                    walk1.append(">FL5")
                    lf1.append(1 if is_noise else 0)
                    if is_ind:
                        walk1.append(">ECT1")  # ectopic dup of Chr 2 ECT1 onto Chr 1
                        lf1.append(0)
                    walk1.append(">CDC6")
                    lf1.append(1 if is_ind else 0)

                    fh.write(f"W\t{sid_parts[0]}\t{hap}\t1\t1\t10000\t{''.join(walk1)}\tlf:B:i,{','.join(map(str, lf1))}\n")

                    # Chr 2 walk with ECT1 flanked by FL1/FL2-like unique Chr 2 genes (reuse clean Chr2 anchors)
                    # Wait: ensure Chr2 has enough genes for ectopic test (>= 7 tokens)
                    walk2 = [">FL1", ">FL2", ">FL3", ">ECT1", ">FL4", ">FL5", ">CDC6"] if False else None
                    # Better: separate Chr 2 anchors in S lines? We can add 6 Chr2 anchors above or test ectopic on Chr 1!
                    if not is_male:
                        fh.write(f"W\t{sid_parts[0]}\t{hap}\tX\t1\t1000\t>XGENE\tlf:B:i,0\n")

            # Add Chr 2 genes for ectopic test properly by rewriting with C2_1..C2_6
            c2_genes = ["C2A", "C2B", "C2C", "C2D", "C2E", "C2F"]
            with open(gfa_path, "r", encoding="utf-8") as fh:
                old = fh.read()
            with open(gfa_path, "w", encoding="utf-8") as fh:
                for g in c2_genes:
                    fh.write(f"S\t{g}\t*\tLN:i:300\tng:i:11\tnc:i:11\tc1:i:11\tc2:i:0\tpp:Z:{g}:P1\n")
                fh.write(old)
                for aid, hap, *_ in samples:
                    sid_parts = aid.split("_")
                    fh.write(f"W\t{sid_parts[0]}\t{hap}\t2\t1\t5000\t>C2A>C2B>C2C>ECT1>C2D>C2E>C2F\tlf:B:i,0,0,0,0,0,0,0\n")

            summary = pangene_analyze_gfa.analyze_gfa(
                gfa_path=gfa_path,
                metadata_path=meta_csv,
                outdir=outdir,
                ref_sample="REF_0",
            )
            self.assertEqual(summary["n_annotated_samples"], 11)

            # Verify Chr X stratification: XGENE has 0% deletion among the 9 X-bearing haplotypes (NOT flagged as male-biased PAV!)
            with open(os.path.join(outdir, "top_pav_deletions.tsv"), "r", encoding="utf-8") as fh:
                pavs = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertNotIn("XGENE", pavs)
            self.assertIn("SKIDA1", pavs)
            self.assertEqual(pavs["SKIDA1"]["span_confirmed_grp"], "5")
            self.assertEqual(pavs["SKIDA1"]["allelic_split_partner"], "")
            self.assertIn("GLO1", pavs)
            self.assertEqual(pavs["GLO1"]["allelic_split_partner"], "GLO1ALT")

            # Verify allelic_splits.tsv caught GLO1 <-> GLO1ALT
            with open(os.path.join(outdir, "allelic_splits.tsv"), "r", encoding="utf-8") as fh:
                splits = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(splits), 1)
            self.assertEqual({splits[0]["gene_a"], splits[0]["gene_b"]}, {"GLO1", "GLO1ALT"})
            self.assertEqual(splits[0]["exclusivity_rate"], "1.0000")

            # Verify EXP1 expansion
            with open(os.path.join(outdir, "top_cnv_expansions.tsv"), "r", encoding="utf-8") as fh:
                exps = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertIn("EXP1", exps)
            self.assertEqual(exps["EXP1"]["maxA"], "1")
            self.assertEqual(exps["EXP1"]["maxB"], "4")

            # Verify inversion INV1,INV2,INV3
            with open(os.path.join(outdir, "lineage_inversions.tsv"), "r", encoding="utf-8") as fh:
                invs = list(csv.DictReader(fh, delimiter="\t"))
            self.assertTrue(any("INV1,INV2,INV3" in r["genes"] for r in invs))

            # Verify ECT1 ectopic duplication on Chr 1
            with open(os.path.join(outdir, "ectopic_translocations.tsv"), "r", encoding="utf-8") as fh:
                ects = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertIn("ECT1", ects)
            self.assertEqual(ects["ECT1"]["ectopic_chr"], "1")
            self.assertEqual(ects["ECT1"]["dispersed_dup_haps"], "5")

            # Verify CDC6 clean-LF shift (excluding noisy INDNOISE_0)
            with open(os.path.join(outdir, "lineage_lf_disruptions.tsv"), "r", encoding="utf-8") as fh:
                lfs = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertIn("CDC6", lfs)
            self.assertEqual(lfs["CDC6"]["high_disrupt"], "4/4 (1.00)")

    def test_analyze_gfa_data_ingest_tsv_and_qc_tsv(self):
        with tempfile.TemporaryDirectory() as tmp:
            gfa_path = os.path.join(tmp, "ingest.gfa")
            asm_tsv = os.path.join(tmp, "assemblies.tsv")
            qc_tsv = os.path.join(tmp, "BPC_metadata_with_QC.All.tsv")

            # 4 Taurine (2 males without Chr X walk, 2 females with Chr X) + 4 Indicine females
            rows = [
                ("REF", "0", "F", "Bos taurus", "Taurine", "Hereford", "All;Bovinae_n1", "Y", "0.99", "0.99", "60"),
                ("TAU1", "0", "F", "Bos taurus", "Taurine", "Jersey", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
                ("TAUM1", "0", "M", "Bos taurus", "Taurine", "Angus", "All;Bovinae_n1", "", "0.99", "0.01", "60"),
                ("TAUM2", "0", "M", "Bos taurus", "Taurine", "Angus", "All;Bovinae_n1", "", "0.99", "0.01", "60"),
                ("IND1", "0", "F", "Bos taurus", "Indicine", "Gyr", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
                ("IND2", "0", "F", "Bos taurus", "Indicine", "Gyr", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
                ("IND3", "0", "F", "Bos taurus", "Indicine", "Nelore", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
                ("IND4", "0", "F", "Bos taurus", "Indicine", "Sahiwal", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
            ]

            with open(asm_tsv, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh, delimiter="\t")
                w.writerow(["animal_id", "haplotype", "sex", "species", "subspecies", "breed", "graphs", "reference_annotation"])
                for aid, hap, sex, sp, sub, br, gr, ref_ann, *_ in rows:
                    w.writerow([aid, hap, sex, sp, sub, br, gr, ref_ann])

            with open(qc_tsv, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh, delimiter="\t")
                w.writerow(["sample", "animal_id", "haplotype", "sex", "species", "subspecies", "breed", "graphs", "autosomes covered", "X covered", "NG50", "SNPs", "InDels"])
                for aid, hap, sex, sp, sub, br, gr, _, ac, xc, ng in rows:
                    w.writerow([f"{aid}_{hap}", aid, hap, sex, sp, sub, br, gr, ac, xc, ng, "5000000", "900000"])

            with open(gfa_path, "w", encoding="utf-8") as fh:
                for g in ("FL1", "SKIDA1", "FL2", "XGENE"):
                    fh.write(f"S\t{g}\t*\tLN:i:300\tng:i:8\tnc:i:8\tc1:i:8\tc2:i:0\tpp:Z:{g}:P1\n")
                for aid, hap, sex, sp, sub, *_ in rows:
                    walk = ">FL1>FL2" if sub == "Indicine" else ">FL1>SKIDA1>FL2"
                    lf = "0,0" if sub == "Indicine" else "0,0,0"
                    fh.write(f"W\t{aid}\t{hap}\t1\t1\t3000\t{walk}\tlf:B:i,{lf}\n")
                    if sex != "M":
                        fh.write(f"W\t{aid}\t{hap}\tX\t1\t1000\t>XGENE\tlf:B:i,0\n")

            out_asm = os.path.join(tmp, "out_asm")
            sum_asm = pangene_analyze_gfa.analyze_gfa(gfa_path, asm_tsv, out_asm, ref_sample="REF_0")
            self.assertEqual(sum_asm["n_annotated_samples"], 8)
            with open(os.path.join(out_asm, "lineage_sample_table.tsv"), encoding="utf-8") as fh:
                st_asm = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(st_asm["TAUM1_0"]["is_X_bearing"], "0")
            self.assertEqual(st_asm["TAU1_0"]["is_X_bearing"], "1")
            with open(os.path.join(out_asm, "top_pav_deletions.tsv"), encoding="utf-8") as fh:
                pav_asm = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertNotIn("XGENE", pav_asm)
            self.assertIn("SKIDA1", pav_asm)

            out_qc = os.path.join(tmp, "out_qc")
            sum_qc = pangene_analyze_gfa.analyze_gfa(gfa_path, qc_tsv, out_qc, ref_sample="REF_0")
            self.assertEqual(sum_qc["n_annotated_samples"], 8)
            with open(os.path.join(out_qc, "top_pav_deletions.tsv"), encoding="utf-8") as fh:
                pav_qc = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertNotIn("XGENE", pav_qc)
            self.assertIn("SKIDA1", pav_qc)

    def test_analyze_gfa_bom_and_filename_alias(self):
        with tempfile.TemporaryDirectory() as tmp:
            gfa_path = os.path.join(tmp, "alias.gfa")
            csv_path = os.path.join(tmp, "BPC_metadata.csv")
            pca_path = os.path.join(tmp, "pca.eigenvec")

            rows = [
                ("REF", "0", "Hereford_ref", "F", "Bos taurus", "Taurine", "Hereford", "All;Bovinae_n1", "Y", "0.99", "0.99", "60"),
                ("TAU1", "0", "Jersey_1", "F", "Bos taurus", "Taurine", "Jersey", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
                ("TAUM1", "0", "Angus_m1", "M", "Bos taurus", "Taurine", "Angus", "All;Bovinae_n1", "", "0.99", "0.01", "60"),
                ("TAUM2", "0", "Angus_m2", "M", "Bos taurus", "Taurine", "Angus", "All;Bovinae_n1", "", "0.99", "0.01", "60"),
                ("IND1", "0", "Gyr_1", "F", "Bos taurus", "Indicine", "Gyr", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
                ("IND2", "0", "Gyr_2", "F", "Bos taurus", "Indicine", "Gyr", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
                ("IND3", "0", "Nelore_1", "F", "Bos taurus", "Indicine", "Nelore", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
                ("INDEA", "0", "Leiqiong_1", "F", "Bos taurus", "", "Leiqiong", "All;Bovinae_n1", "", "0.99", "0.95", "60"),
            ]

            with open(csv_path, "w", newline="", encoding="utf-8") as fh:
                fh.write("\ufeff")
                w = csv.writer(fh)
                w.writerow(["Animal ID", "Haplotype", "Filename", "Sex", "Species", "Subspecies", "Breed", "Graphs", "Reference annotation", "autosomes covered", "X covered", "NG50", "SNPs", "InDels"])
                for aid, hap, fn, sex, sp, sub, br, gr, ref_ann, ac, xc, ng in rows:
                    w.writerow([aid, hap, fn, sex, sp, sub, br, gr, ref_ann, ac, xc, ng, "5000000", "900000"])

            with open(pca_path, "w", encoding="utf-8") as fh:
                fh.write("#IID PC1 PC2\n")
                for _, _, fn, _, _, sub, br, *_ in rows:
                    pc1 = "-0.05" if (sub == "Indicine" or br == "Leiqiong") else "0.05"
                    fh.write(f"{fn} {pc1} 0.0\n")

            with open(gfa_path, "w", encoding="utf-8") as fh:
                for g in ("FL1", "SKIDA1", "FL2", "XGENE"):
                    fh.write(f"S\t{g}\t*\tLN:i:300\tng:i:8\tnc:i:8\tc1:i:8\tc2:i:0\tpp:Z:{g}:P1\n")
                for aid, hap, _, sex, sp, sub, br, *_ in rows:
                    is_ind = (sub == "Indicine" or br == "Leiqiong")
                    walk = ">FL1>FL2" if is_ind else ">FL1>SKIDA1>FL2"
                    lf = "0,0" if is_ind else "0,0,0"
                    fh.write(f"W\t{aid}\t{hap}\t1\t1\t3000\t{walk}\tlf:B:i,{lf}\n")
                    if sex != "M":
                        fh.write(f"W\t{aid}\t{hap}\tX\t1\t1000\t>XGENE\tlf:B:i,0\n")

            out_alias = os.path.join(tmp, "out_alias")
            res = pangene_analyze_gfa.analyze_gfa(gfa_path, csv_path, out_alias, pca_path=pca_path, ref_sample="REF_0")
            self.assertEqual(res["n_annotated_samples"], 8)
            self.assertEqual(res["unannotated_samples"], [])
            with open(os.path.join(out_alias, "lineage_sample_table.tsv"), encoding="utf-8") as fh:
                st = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(st["INDEA_0"]["lineage"], "Indicine_EastAsian")
            with open(os.path.join(out_alias, "top_pav_deletions.tsv"), encoding="utf-8") as fh:
                pav = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertIn("SKIDA1", pav)
            self.assertNotIn("XGENE", pav)

    def test_euler_slurm_rules_and_syntax(self):
        # Compile all python scripts cleanly
        for name in ("pangene_prepare_panproteome.py", "pangene_analyze_gfa.py", "pangene_validate_paf.py", "pangene_filter_paf.py"):
            py_compile.compile(os.path.join(SCRIPTS_DIR, name), doraise=True)

        # Ensure pangene.smk uses mem_mb_per_cpu and never per-node mem_mb or --mem
        with open(os.path.join(REPO_ROOT, "snakepit", "pangene.smk"), "r", encoding="utf-8") as fh:
            smk = fh.read()
        self.assertNotIn("--mem=", smk)
        self.assertIsNone(re.search(r"\bmem_mb\s*=", smk))
        self.assertIn("mem_mb_per_cpu=", smk)
        self.assertIn("-aL {params.cov_long}", smk)
        self.assertIn("pangene_lineage_analysis", smk)
        self.assertIn("pangene_tiered", smk)
        self.assertIn("pangene_lineage_analysis_tiered", smk)
        self.assertIn("rule pangene_gfa:", smk)
        self.assertIn("rule pangene_bundle:", smk)
        self.assertIn("-G {params.max_intron}", smk)
        self.assertNotIn(" -I ", smk)

        with open(os.path.join(REPO_ROOT, "Snakefile"), "r", encoding="utf-8") as fh:
            sf = fh.read()
        self.assertIn("rule pangene:", sf)
        self.assertIn("pangene_target_outputs()", sf)

    def test_self_sample_config_honours_assemblies_dir(self):
        with open(os.path.join(REPO_ROOT, "snakepit", "pangene.smk"), "r", encoding="utf-8") as fh:
            smk = fh.read()
        self.assertIn("def resolve_peptide_self_fasta(", smk)
        self.assertIn("resolve_peptide_self_fasta(wildcards.peptides)", smk)
        self.assertIn("def _as_bool(", smk)

        for cfg_name in ("pangene_panproteome.yaml", "pangene_panproteome.example.yaml"):
            cfg_path = os.path.join(REPO_ROOT, "config", cfg_name)
            with open(cfg_path, "r", encoding="utf-8") as fh:
                cfg_text = fh.read()
            self.assertNotIn('self_fasta: "data/assemblies/', cfg_text, msg=cfg_name)
            self.assertIn('self_sample: "85D7A68E_0"', cfg_text, msg=cfg_name)
            self.assertIn('miniprot_max_intron: "600k"', cfg_text, msg=cfg_name)
            self.assertIn('pca: ""', cfg_text, msg=cfg_name)
            self.assertIn('grouping_map: ""', cfg_text, msg=cfg_name)
            self.assertIn('target_graph: "Bovinae"', cfg_text, msg=cfg_name)
            self.assertIn('target_peptides: "Bovinae_PanProteome"', cfg_text, msg=cfg_name)
            self.assertIn('target_tiers: ["core", "curated", "inclusive"]', cfg_text, msg=cfg_name)

    def test_filter_organelle_mt_locus_tags_keeps_nuclear_mito(self):
        with tempfile.TemporaryDirectory() as tmp:
            anchor_faa = os.path.join(tmp, "anchor.faa")
            yak_faa = os.path.join(tmp, "yak.faa")
            yak_raw = os.path.join(tmp, "yak.raw.faa")
            out_faa = os.path.join(tmp, "merged.faa")
            out_prov = os.path.join(tmp, "prov.tsv")
            out_qc = os.path.join(tmp, "qc.tsv")

            with open(anchor_faa, "w", encoding="utf-8") as fh:
                fh.write(">ANCH1:NP_001 1\n" + "M" + "A" * 69 + "\n")

            # Yak input includes:
            # - 5 KEG14_p* organelle proteins on small contig NC_006853
            # - 1 H0I40_mgp04 without contig field
            # - 1 nuclear-encoded mitochondrial protein OPA1 on chr1 (must be KEPT)
            with open(yak_faa, "w", encoding="utf-8") as fh:
                for i in range(1, 6):
                    fh.write(f">KEG14_p0{i}:YP_000{i} NC_006853\n" + "M" + "C" * (60 + i) + "\n")
                fh.write(">H0I40_mgp04:YP_0099\n" + "M" + "D" * 64 + "\n")
                fh.write(">OPA1:XP_001 1\n" + "M" + "E" * 69 + "\n")

            with open(yak_raw, "w", encoding="utf-8") as fh:
                fh.write(">XP_001 dynamin-like GTPase OPA1, mitochondrial [Bos grunniens]\n")

            argv_save = sys.argv
            try:
                sys.argv = [
                    "pangene_prepare_panproteome.py",
                    "merge",
                    "--inputs", f"ARS:1:{anchor_faa}",
                    "--inputs", f"Yak:4:{yak_faa}",
                    "--raw-pep", f"Yak:{yak_raw}",
                    "--out-faa", out_faa,
                    "--out-provenance", out_prov,
                    "--out-qc-tsv", out_qc,
                ]
                pangene_prepare_panproteome.main()
            finally:
                sys.argv = argv_save

            kept_tokens = [h.split()[0] for h, _ in pangene_prepare_panproteome.read_fasta(out_faa)]
            self.assertIn("ANCH1:NP_001", kept_tokens)
            self.assertIn("OPA1:XP_001", kept_tokens)
            self.assertFalse(any("KEG14_p" in t or "H0I40_mgp" in t for t in kept_tokens))

    def test_haplotype_level_bubalus_lf_and_stratification(self):
        with tempfile.TemporaryDirectory() as tmp:
            gfa_path = os.path.join(tmp, "strat.gfa")
            meta_csv = os.path.join(tmp, "meta.csv")
            outdir = os.path.join(tmp, "out")

            # 8 haplotypes across 7 animals (F1 cross F1X_1 Taurine & F1X_2 Indicine share animal_id F1X)
            # Both F1 haplotypes must be kept in haplotype-level analysis; BUB2 has 2/12 lf>0 = 0.1667 (>= 0.12 -> excluded)
            samples = [
                ("REF", "0", "F", "Bos taurus", "Taurine", "Hereford", "All;Bovinae", "Y"),
                ("F1X", "1", "M", "Bos taurus", "Taurine", "Angus", "All;Bovinae", ""),
                ("F1X", "2", "M", "Bos taurus", "Indicine", "Nellore", "All;Bovinae", ""),
                ("TAU2", "0", "F", "Bos taurus", "Taurine", "Jersey", "All;Bovinae", ""),
                ("BUB1", "0", "F", "Bubalus bubalis", "River", "Nili Ravi", "All;Bovinae", ""),
                ("BUB2", "0", "F", "Bubalus bubalis", "River", "Murrah", "All;Bovinae", ""),
                ("IND1", "0", "F", "Bos taurus", "Indicine", "Gyr", "All;Bovinae", ""),
                ("IND2", "0", "F", "Bos taurus", "Indicine", "Nelore", "All;Bovinae", ""),
            ]
            with open(meta_csv, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(["Animal ID", "Haplotype", "Sex", "Species", "Subspecies", "Breed", "Graphs", "Reference annotation"])
                w.writerows(samples)

            chr1_genes = ["G1A", "G1B", "G1C", "INV1", "INV2", "G1D", "G1E", "G1F"]
            chr2_genes = ["G2A", "G2B", "G2C", "MISREF", "LINEC", "G2D", "G2E"]
            with open(gfa_path, "w", encoding="utf-8") as fh:
                for g in chr1_genes + chr2_genes:
                    fh.write(f"S\t{g}\t*\tLN:i:300\tng:i:8\tnc:i:8\tc1:i:8\tc2:i:0\tpp:Z:{g}:P1\n")
                for aid, hap, _, sp, sub, *_ in samples:
                    sid = f"{aid}_{hap}"
                    is_bub = (sp == "Bubalus bubalis")
                    is_ind = (sub == "Indicine")
                    # Chr 1: Bubalus has INV1/INV2 inverted; all 7 non-ref have MISREF between G1D and G1E (ref_placement_anomaly); Indicine has LINEC (lineage_specific_ectopic)
                    w1 = [">G1A", ">G1B", ">G1C"]
                    if is_bub:
                        w1.extend(["<INV2", "<INV1"])
                    else:
                        w1.extend([">INV1", ">INV2"])
                    w1.append(">G1D")
                    if sid != "REF_0":
                        w1.append(">MISREF")
                    if is_ind:
                        w1.append(">LINEC")
                    w1.extend([">G1E", ">G1F"])
                    lf1 = [1, 1] + [0] * (len(w1) - 2) if sid == "BUB2_0" else [0] * len(w1)
                    fh.write(f"W\t{aid}\t{hap}\t1\t1\t3000\t{''.join(w1)}\tlf:B:i,{','.join(map(str, lf1))}\n")

                    # Chr 2 reference placement for MISREF and LINEC
                    w2 = ">G2A>G2B>G2C>MISREF>LINEC>G2D>G2E" if sid == "REF_0" else ">G2A>G2B>G2C>LINEC>G2D>G2E"
                    n2 = 7 if sid == "REF_0" else 6
                    fh.write(f"W\t{aid}\t{hap}\t2\t1\t3000\t{w2}\tlf:B:i,{','.join(['0']*n2)}\n")

            res = pangene_analyze_gfa.analyze_gfa(gfa_path, meta_csv, outdir, ref_sample="REF_0")
            self.assertEqual(res["n_annotated_samples"], 8)
            self.assertNotIn("n_n1_animals", res)
            self.assertEqual(res["lineage_counts"]["Taurine_European"], 3)
            self.assertEqual(res["lineage_counts"]["Indicine_SA_Am"], 3)
            self.assertEqual(res["counts"]["lineage_inversions_multigene"], 1)
            self.assertEqual(res["counts"]["ectopic_lineage_specific"], 1)
            self.assertEqual(res["counts"]["ectopic_ref_placement_anomalies"], 1)

            with open(os.path.join(outdir, "lineage_sample_table.tsv"), encoding="utf-8") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                self.assertNotIn("in_Bovinae_n1", reader.fieldnames or [])
                st = {r["sample_id"]: r for r in reader}
            self.assertEqual(st["F1X_1"]["lineage"], "Taurine_European")
            self.assertEqual(st["F1X_2"]["lineage"], "Indicine_SA_Am")
            self.assertEqual(st["BUB1_0"]["is_clean_lf"], "1")
            self.assertEqual(st["BUB2_0"]["is_clean_lf"], "0")

            with open(os.path.join(outdir, "lineage_inversions.tsv"), encoding="utf-8") as fh:
                invs = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(invs[0]["inversion_class"], "multi_gene")

            with open(os.path.join(outdir, "ectopic_translocations.tsv"), encoding="utf-8") as fh:
                ects = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(ects[0]["gene"], "LINEC")
            self.assertEqual(ects[0]["event_class"], "lineage_specific_ectopic")
            self.assertEqual(ects[0]["n_haplotypes"], "3")
            by_g = {r["gene"]: r for r in ects}
            self.assertEqual(by_g["MISREF"]["event_class"], "ref_placement_anomaly")
            # New general CN outputs exist with valid headers even with 0 multi-copy CNVs
            for fname in (
                "gene_copy_number_summary.tsv",
                "cnv_modules.tsv",
                "cnv_sample_pca.tsv",
                "cnv_pca_loadings.tsv",
                "gene_copy_number_matrix.tsv.gz",
            ):
                self.assertTrue(os.path.exists(os.path.join(outdir, fname)), msg=fname)
            with open(os.path.join(outdir, "cnv_modules.tsv"), encoding="utf-8") as fh:
                hdr = fh.readline().strip().split("\t")
                self.assertIn("module_label", hdr)

    def test_cn_quantification_math_helpers(self):
        # chi2_sf known critical values (p ~ 0.05) and boundaries
        self.assertAlmostEqual(pangene_analyze_gfa.chi2_sf(3.8414588, 1), 0.05, delta=1e-3)
        self.assertAlmostEqual(pangene_analyze_gfa.chi2_sf(12.591587, 6), 0.05, delta=1e-3)
        self.assertEqual(pangene_analyze_gfa.chi2_sf(0.0, 3), 1.0)
        self.assertLess(pangene_analyze_gfa.chi2_sf(500.0, 1), 1e-10)

        # kruskal_wallis exact separation vs invariant
        _, p_sep, eps_sep = pangene_analyze_gfa.kruskal_wallis([1, 1, 1, 1, 2, 2, 2, 2], ["A", "A", "A", "A", "B", "B", "B", "B"])
        self.assertLess(p_sep, 0.05)
        self.assertGreater(eps_sep, 0.8)
        _, p_flat, eps_flat = pangene_analyze_gfa.kruskal_wallis([1, 1, 1, 1], ["A", "A", "B", "B"])
        self.assertEqual(p_flat, 1.0)
        self.assertEqual(eps_flat, 0.0)

        # bh_fdr monotonicity & bounds
        pvals = [0.001, 0.04, 0.02, 0.5]
        qvals = pangene_analyze_gfa.bh_fdr(pvals)
        self.assertEqual(len(qvals), 4)
        self.assertLessEqual(qvals[0], qvals[2])
        self.assertLessEqual(qvals[2], qvals[1])
        self.assertLessEqual(qvals[1], qvals[3])
        for p, q in zip(pvals, qvals):
            self.assertGreaterEqual(q, p)
            self.assertLessEqual(q, 1.0)

        # balanced_eta2_and_max_pair_vst invariance to sample-size imbalance
        eta_small, pv_small, pair_small = pangene_analyze_gfa.balanced_eta2_and_max_pair_vst(
            [1, 2, 2, 3] * 1 + [2, 3, 3, 4] * 1,
            ["Tau"] * 4 + ["Ind"] * 4,
        )
        eta_imbal, pv_imbal, pair_imbal = pangene_analyze_gfa.balanced_eta2_and_max_pair_vst(
            [1, 2, 2, 3] * 10 + [2, 3, 3, 4] * 1,
            ["Tau"] * 40 + ["Ind"] * 4,
        )
        self.assertAlmostEqual(eta_small, eta_imbal, places=10)
        self.assertAlmostEqual(pv_small, pv_imbal, places=10)
        self.assertEqual(pair_small, pair_imbal)

        # Nested eta^2 jump additivity: d_gen + d_sp + d_sub + d_lin == eta_lin
        vals = [3, 3, 2, 2, 1, 1, 1, 2, 3, 3, 1, 1]
        lins = [
            "Bubalus_River", "Bubalus_River", "Bison", "Yak",
            "Bibos", "Bibos", "Taurine_European", "Taurine_African",
            "Indicine_SA_Am", "Indicine_EastAsian", "Sanga_African", "Taurine_European",
        ]
        tax = [pangene_analyze_gfa.map_taxonomic_levels(l) for l in lins]
        eta_gen = pangene_analyze_gfa.sample_eta2(vals, [t[0] for t in tax])
        eta_sp = pangene_analyze_gfa.sample_eta2(vals, [t[1] for t in tax])
        eta_sub = pangene_analyze_gfa.sample_eta2(vals, [t[2] for t in tax])
        eta_lin = pangene_analyze_gfa.sample_eta2(vals, lins)
        self.assertLessEqual(eta_gen, eta_sp + 1e-12)
        self.assertLessEqual(eta_sp, eta_sub + 1e-12)
        self.assertLessEqual(eta_sub, eta_lin + 1e-12)
        d_gen = eta_gen
        d_sp = max(0.0, eta_sp - eta_gen)
        d_sub = max(0.0, eta_sub - eta_sp)
        d_lin = max(0.0, eta_lin - eta_sub)
        self.assertAlmostEqual(d_gen + d_sp + d_sub + d_lin, eta_lin, places=10)

    def test_general_cn_quantification_modules_and_pca(self):
        with tempfile.TemporaryDirectory() as tmp:
            gfa_path = os.path.join(tmp, "cn_multi.gfa")
            meta_csv = os.path.join(tmp, "meta.csv")
            out1 = os.path.join(tmp, "out1")
            out2 = os.path.join(tmp, "out2")

            # 24 haplotypes across 6 lineages spanning genus, species, subspecies
            samples = [
                ("REF", "0", "F", "Bos taurus", "Taurine", "Hereford", "All", "Y"),
                ("TE1", "0", "F", "Bos taurus", "Taurine", "Angus", "All", ""),
                ("TE2", "0", "F", "Bos taurus", "Taurine", "Holstein", "All", ""),
                ("TE3", "0", "M", "Bos taurus", "Taurine", "Simmental", "All", ""),
                ("TA1", "0", "F", "Bos taurus", "Taurine", "Ndama", "All", ""),
                ("TA2", "0", "F", "Bos taurus", "Taurine", "Muturu", "All", ""),
                ("TA3", "0", "F", "Bos taurus", "Taurine", "Lagune", "All", ""),
                ("TA4", "0", "M", "Bos taurus", "Taurine", "Ndama", "All", ""),
                ("IN1", "0", "F", "Bos taurus", "Indicine", "Gyr", "All", ""),
                ("IN2", "0", "F", "Bos taurus", "Indicine", "Nelore", "All", ""),
                ("IN3", "0", "F", "Bos taurus", "Indicine", "Sahiwal", "All", ""),
                ("IN4", "0", "F", "Bos taurus", "Indicine", "Brahman", "All", ""),
                ("BU1", "0", "F", "Bubalus bubalis", "River", "Murrah", "All", ""),
                ("BU2", "0", "F", "Bubalus bubalis", "River", "Murrah", "All", ""),
                ("BU3", "0", "F", "Bubalus bubalis", "River", "Nili Ravi", "All", ""),
                ("BU4", "0", "F", "Bubalus bubalis", "River", "Jaffarabadi", "All", ""),
                ("BI1", "0", "F", "Bison bison", "", "Plains Bison", "All", ""),
                ("BI2", "0", "F", "Bison bison", "", "Plains Bison", "All", ""),
                ("BI3", "0", "F", "Bison bison", "", "Wood Bison", "All", ""),
                ("BI4", "0", "F", "Bison bison", "", "Plains Bison", "All", ""),
                ("YK1", "0", "F", "Bos grunniens", "", "Yak", "All", ""),
                ("YK2", "0", "F", "Bos grunniens", "", "Yak", "All", ""),
                ("YK3", "0", "F", "Bos grunniens", "", "Yak", "All", ""),
                ("YK4", "0", "F", "Bos grunniens", "", "Yak", "All", ""),
            ]
            with open(meta_csv, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(["Animal ID", "Haplotype", "Sex", "Species", "Subspecies", "Breed", "Graphs", "Reference annotation"])
                w.writerows(samples)

            bub_cnvs = ["BUB_C1", "BUB_C2", "BUB_C3", "BUB_C4"]
            ind_cnvs = ["IND_C1", "IND_C2", "IND_C3", "IND_C4"]
            bis_cnvs = ["BIS_C1", "BIS_C2", "BIS_C3", "BIS_C4"]
            tau_cnvs = ["TAU_C1", "TAU_C2", "TAU_C3", "TAU_C4"]
            anchors = ["INVARIANT", "PAVONLY", "FL_END"]
            all_chr1 = anchors + bub_cnvs + ind_cnvs + bis_cnvs + tau_cnvs

            with open(gfa_path, "w", encoding="utf-8") as fh:
                for g in all_chr1 + ["XCNV"]:
                    fh.write(f"S\t{g}\t*\tLN:i:500\tng:i:24\tnc:i:24\tc1:i:24\tc2:i:0\tpp:Z:{g}:P1\n")
                for aid, hap, sex, sp, sub, *_ in samples:
                    is_bub = (sp == "Bubalus bubalis")
                    is_bis = (sp == "Bison bison")
                    is_ind = (sub == "Indicine")
                    is_tau = (sub == "Taurine")
                    w1 = [">INVARIANT"]
                    if not is_bub:
                        w1.append(">PAVONLY")
                    for g in bub_cnvs:
                        w1.extend([f">{g}"] * (3 if is_bub else 1))
                    for g in ind_cnvs:
                        w1.extend([f">{g}"] * (3 if is_ind else 1))
                    for g in bis_cnvs:
                        w1.extend([f">{g}"] * (2 if is_bis else 1))
                    for g in tau_cnvs:
                        w1.extend([f">{g}"] * (2 if is_tau else 1))
                    w1.append(">FL_END")
                    lf1 = ",".join(["0"] * len(w1))
                    fh.write(f"W\t{aid}\t{hap}\t1\t1\t10000\t{''.join(w1)}\tlf:B:i,{lf1}\n")
                    if sex != "M":
                        # All X-bearing haps have exactly 1 copy of XCNV; males lack ChrX
                        fh.write(f"W\t{aid}\t{hap}\tX\t1\t1000\t>XCNV\tlf:B:i,0\n")

            sum1 = pangene_analyze_gfa.analyze_gfa(gfa_path, meta_csv, out1, ref_sample="REF_0")
            sum2 = pangene_analyze_gfa.analyze_gfa(gfa_path, meta_csv, out2, ref_sample="REF_0")

            self.assertEqual(sum1["counts"]["cnv_multicopy_total"], 16)
            self.assertEqual(sum1["counts"]["cnv_multicopy_kw_fdr05"], 16)
            self.assertGreaterEqual(sum1["counts"]["cnv_bovinae_modules"], 2)
            self.assertEqual(sum1["cn_analysis"]["cn_regime_counts"]["invariant"], 3)  # INVARIANT, FL_END, XCNV
            self.assertEqual(sum1["cn_analysis"]["cn_regime_counts"]["pav_dominated"], 1)

            # Check gzipped matrix includes every segment
            with gzip.open(os.path.join(out1, "gene_copy_number_matrix.tsv.gz"), "rt", encoding="utf-8") as fh:
                mrows = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(len(mrows), len(all_chr1) + 1)
            self.assertEqual(mrows["INVARIANT"]["cn_regime"], "invariant")
            self.assertEqual(mrows["XCNV"]["cn_regime"], "invariant")
            self.assertEqual(mrows["PAVONLY"]["cn_regime"], "pav_dominated")
            self.assertEqual(mrows["BUB_C1"]["BU1_0"], "3")
            self.assertEqual(mrows["BUB_C1"]["REF_0"], "1")

            # Check gene_copy_number_summary.tsv rankings and dominant levels
            with open(os.path.join(out1, "gene_copy_number_summary.tsv"), encoding="utf-8") as fh:
                srows = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertNotIn("XCNV", srows)
            self.assertNotIn("INVARIANT", srows)
            self.assertEqual(srows["BUB_C1"]["cn_regime"], "low_copy_cnv")
            self.assertEqual(srows["BUB_C1"]["dominant_level"], "genus_Bubalus")
            self.assertEqual(srows["BIS_C1"]["dominant_level"], "species_Bovina")
            self.assertEqual(srows["IND_C1"]["dominant_level"], "subspecies_BosTaurus")
            self.assertNotEqual(srows["BUB_C1"]["bovinae_module"], "")
            self.assertNotEqual(srows["BUB_C1"]["nearest_bovinae_module"], "")

            # Verify determinism across repeated runs
            for fname in ("gene_copy_number_summary.tsv", "cnv_modules.tsv", "cnv_sample_pca.tsv", "cnv_pca_loadings.tsv"):
                with open(os.path.join(out1, fname), encoding="utf-8") as f1, open(os.path.join(out2, fname), encoding="utf-8") as f2:
                    t1, t2 = f1.read(), f2.read()
                    self.assertTrue(len(t1) > 0, msg=fname)
                    self.assertEqual(t1, t2, msg=fname)

    def test_annotations_alias_and_gfa2matrix_no_d(self):
        with open(os.path.join(REPO_ROOT, "snakepit", "pangene.smk"), "r", encoding="utf-8") as fh:
            smk = fh.read()
        self.assertNotIn("-d {input.clusters}", smk)
        self.assertNotIn("collapse_paralogs", smk)
        self.assertIn("get_pangene_sample_alias_flags()", smk)
        self.assertIn("get_pangene_ref_annot_path(", smk)

        with tempfile.TemporaryDirectory() as tmp:
            gfa_path = os.path.join(tmp, "annot.gfa")
            meta_csv = os.path.join(tmp, "meta.csv")
            cat_tsv = os.path.join(tmp, "catalog.tsv")
            ref_gtf = os.path.join(tmp, "ref.gtf.gz")
            ref_pep = os.path.join(tmp, "ref.faa.gz")
            outdir = os.path.join(tmp, "out")

            # 10 haplotypes: 5 European Taurine (including REF_0), 5 Bison (one labeled 7FE8E942_2 in GFA -> B7C6E035_2 in metadata)
            samples = [
                ("REF", "0", "F", "Bos taurus", "Taurine", "Hereford", "All", "Y"),
                ("TE1", "0", "F", "Bos taurus", "Taurine", "Angus", "All", ""),
                ("TE2", "0", "F", "Bos taurus", "Taurine", "Holstein", "All", ""),
                ("TE3", "0", "F", "Bos taurus", "Taurine", "Jersey", "All", ""),
                ("TE4", "0", "F", "Bos taurus", "Taurine", "Simmental", "All", ""),
                ("BI1", "0", "F", "Bison bison", "", "Plains Bison", "All", ""),
                ("BI2", "0", "F", "Bison bison", "", "Plains Bison", "All", ""),
                ("BI3", "0", "F", "Bison bison", "", "Wood Bison", "All", ""),
                ("BI4", "0", "F", "Bison bison", "", "Wood Bison", "All", ""),
                ("B7C6E035", "2", "F", "Bison bison", "", "American Bison", "All", ""),
            ]
            with open(meta_csv, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(["Animal ID", "Haplotype", "Sex", "Species", "Subspecies", "Breed", "Graphs", "Reference annotation"])
                w.writerows(samples)

            with open(cat_tsv, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh, delimiter="\t")
                w.writerow(["cluster_id", "rep_header", "gene_symbol", "original_rep_header", "n_members", "sources_present", "is_primary_present", "is_non_primary_only", "member_genes", "tier", "rep_aa_len", "n_exons", "description"])
                w.writerow(["1", "SYCE1:NP_1", "SYCE1", "SYCE1:NP_1", "1", "ARS_UCD2.0_RefSeq", "1", "0", "SYCE1", "core", "300", "5", "synaptonemal"])
                w.writerow(["2", "ADGRE2:XP_2", "ADGRE2", "ADGRE2:XP_2", "2", "Bosgru_T2T_RefSeq;RiverBuffalo_RefSeq", "0", "1", "ADGRE2", "curated", "800", "12", "adhesion"])
                w.writerow(["3", "LOC_ACC:XP_3", "LOC_ACC", "LOC_ACC:XP_3", "1", "Banteng_RefSeq", "0", "1", "LOC_ACC", "curated", "250", "3", "accessory"])
                w.writerow(["4", "DERIVED:NP_4", "DERIVED", "DERIVED:NP_4", "1", "ARS_UCD2.0_RefSeq", "1", "0", "DERIVED", "core", "300", "4", "derived"])
                w.writerow(["5", "TAS2R41:XP_5", "TAS2R41", "TAS2R41:XP_5", "1", "Banteng_RefSeq", "0", "1", "TAS2R41", "curated", "325", "1", "taste receptor"])
                w.writerow(["6", "OAS2:XP_6", "OAS2", "OAS2:XP_6", "1", "Tharparkar_RefSeq", "0", "1", "OAS2", "curated", "583", "9", "oligoadenylate isoform X2"])
                w.writerow(["7", "TCP10L:XP_7", "TCP10L", "TCP10L:XP_7", "1", "Tharparkar_RefSeq", "0", "1", "TCP10L", "curated", "442", "10", "T-complex isoform X1"])

            with gzip.open(ref_gtf, "wt", encoding="utf-8") as fh:
                fh.write('4\tRefSeq\tgene\t1\t1000\t.\t+\t.\tgene "TAS2R41"; gene_biotype "protein_coding";\n')
                fh.write('4\tRefSeq\tCDS\t1\t900\t.\t+\t0\tgene "TAS2R41"; protein_id "XP_002687168.3";\n')
                fh.write('17\tRefSeq\tgene\t1\t1000\t.\t+\t.\tgene "OAS2"; gene_biotype "protein_coding";\n')
                fh.write('17\tRefSeq\tCDS\t1\t900\t.\t+\t0\tgene "OAS2"; protein_id "NP_001019728.1";\n')
                fh.write('1\tRefSeq\tgene\t1\t1000\t.\t+\t.\tgene "DERIVED"; gene_biotype "protein_coding";\n')

            with gzip.open(ref_pep, "wt", encoding="utf-8") as fh:
                fh.write(">XP_002687168.3 LOW QUALITY PROTEIN: taste receptor type 2 member 41 [Bos taurus]\nMAAAA\n")
                fh.write(">NP_001019728.1 2'-5'-oligoadenylate synthase 2 [Bos taurus]\nMCCCC\n")

            chr1_genes = ["A1", "A2", "A3", "TAND", "DISP", "DERIVED", "TAS2R41", "OAS2", "TCP10L", "A4", "A5", "A6"]
            chr2_genes = ["B1", "B2", "B3", "B4", "B5", "B6"] + [f"C2F{i}" for i in range(30)]
            nonref_genes = ["SYCE1", "ADGRE2", "LOC_ACC"]
            with open(gfa_path, "w", encoding="utf-8") as fh:
                for g in chr1_genes + chr2_genes + nonref_genes:
                    fh.write(f"S\t{g}\t*\tLN:i:300\tng:i:10\tnc:i:10\tc1:i:10\tc2:i:0\tpp:Z:{g}:P1\n")
                for aid, hap, _, sp, *_ in samples:
                    w_aid = "7FE8E942" if (aid == "B7C6E035" and hap == "2") else aid
                    is_bis = (sp == "Bison bison")
                    w1 = [">A1", ">A2", ">A3"]
                    w1.extend([">TAND"] * (2 if is_bis else 1))
                    w1.extend([">DISP", ">DERIVED", ">TAS2R41", ">OAS2", ">TCP10L", ">A4", ">A5"])
                    if aid != "REF":
                        w1.append(">SYCE1")
                        w1.append(">ADGRE2")
                    if is_bis:
                        w1.append(">LOC_ACC")
                    w1.append(">A6")
                    lf1 = [0] * len(w1)
                    for idx, tok in enumerate(w1):
                        g = tok[1:]
                        if g == "DERIVED" and is_bis:
                            lf1[idx] = 1
                        elif g in {"TAS2R41", "OAS2", "TCP10L"} and not is_bis:
                            lf1[idx] = 1
                    fh.write(f"W\t{w_aid}\t{hap}\t1\t1\t10000\t{''.join(w1)}\tlf:B:i,{','.join(map(str, lf1))}\n")

                    w2 = [">B1", ">B2", ">B3"]
                    if is_bis:
                        w2.append(">DISP")
                    w2.extend([">B4", ">B5", ">B6"] + [f">C2F{i}" for i in range(30)])
                    fh.write(f"W\t{w_aid}\t{hap}\t2\t1\t10000\t{''.join(w2)}\tlf:B:i,{','.join(['0']*len(w2))}\n")

            res = pangene_analyze_gfa.analyze_gfa(
                gfa_path=gfa_path,
                metadata_path=meta_csv,
                outdir=outdir,
                cluster_catalog_path=cat_tsv,
                ref_sample="REF_0",
                sample_aliases={"7FE8E942_2": "B7C6E035_2"},
                ref_gtf_path=ref_gtf,
                ref_pep_path=ref_pep,
            )
            self.assertEqual(res["n_annotated_samples"], 10)
            self.assertEqual(res["unannotated_samples"], [])
            self.assertEqual(res["applied_sample_aliases"], {"7FE8E942_2": "B7C6E035_2"})
            self.assertEqual(res["lineage_counts"]["Bison"], 5)

            with open(os.path.join(outdir, "gene_copy_number_summary.tsv"), encoding="utf-8") as fh:
                cn_rows = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(cn_rows["TAND"]["cnv_architecture"], "local_tandem")
            self.assertEqual(cn_rows["DISP"]["cnv_architecture"], "dispersed_inter_chr")
            self.assertEqual(cn_rows["DISP"]["ectopic_chr_targets"], "2")

            with open(os.path.join(outdir, "nonref_genes.tsv"), encoding="utf-8") as fh:
                nr_rows = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(nr_rows["SYCE1"]["nonref_class"], "ref_assembly_dropout")
            self.assertEqual(nr_rows["ADGRE2"]["nonref_class"], "core_bovinae_unannotated_in_ars")
            self.assertEqual(nr_rows["LOC_ACC"]["nonref_class"], "polymorphic_or_lineage_accessory")

            with open(os.path.join(outdir, "lineage_lf_disruptions.tsv"), encoding="utf-8") as fh:
                lf_rows = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(lf_rows["DERIVED"]["lf_polarity_class"], "derived_lineage_disruption")
            self.assertEqual(lf_rows["TAS2R41"]["lf_polarity_class"], "taurus_lqp_or_pseudogene")
            self.assertEqual(lf_rows["OAS2"]["lf_polarity_class"], "isoform_or_ref_self_qc_divergence")
            self.assertEqual(lf_rows["TCP10L"]["lf_polarity_class"], "unannotated_in_ars_multiexon_candidate")


if __name__ == "__main__":
    unittest.main()
