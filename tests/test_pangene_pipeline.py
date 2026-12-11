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

    def test_euler_slurm_rules_and_syntax(self):
        # Compile all python scripts cleanly
        for name in ("pangene_prepare_panproteome.py", "pangene_analyze_gfa.py", "pangene_validate_paf.py"):
            py_compile.compile(os.path.join(SCRIPTS_DIR, name), doraise=True)

        # Ensure pangene.smk uses mem_mb_per_cpu and never per-node mem_mb or --mem
        with open(os.path.join(REPO_ROOT, "snakepit", "pangene.smk"), "r", encoding="utf-8") as fh:
            smk = fh.read()
        self.assertNotIn("--mem=", smk)
        self.assertIsNone(re.search(r"\bmem_mb\s*=", smk))
        self.assertIn("mem_mb_per_cpu=", smk)
        self.assertIn("-aL {params.cov_long}", smk)
        self.assertIn("pangene_lineage_analysis", smk)


if __name__ == "__main__":
    unittest.main()
