#!/usr/bin/env python3
"""Tests for satellite workflow harmonization, Euler SLURM compliance, and manifest compatibility."""

from __future__ import annotations

import csv
import importlib.util
import os
import py_compile
import re
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = REPO_ROOT / "scripts"

SATELLITE_SCRIPTS = (
    "analyze_chrom_architecture.py",
    "analyze_chrom_ends.py",
    "analyze_satellite_cohort.py",
    "build_satellite_haplotypes.py",
    "build_satellite_results.py",
    "check_kmc_btsat1.py",
    "cluster_srf_motifs.py",
    "fetch_bovine_satellite_refs.py",
    "genotype_btsat1_alleles.py",
    "summarize_satellite_abundance.py",
    "summarize_srf_bed.py",
    "verify_satellite_arrays.py",
)

ACTIVE_SMK_FILES = (
    "centomeres.smk",
    "pangene.smk",
    "ingest.smk",
    "pangenome.smk",
    "QC_assemblies.smk",
    "cactus.smk",
    "minigraph.smk",
)


def _load_script_module(name: str):
    path = SCRIPTS_DIR / name
    mod_name = f"test_{path.stem}"
    spec = importlib.util.spec_from_file_location(mod_name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod
    spec.loader.exec_module(mod)
    return mod


class TestSatellitesPipeline(unittest.TestCase):
    def test_compile_all_satellite_scripts(self) -> None:
        for name in SATELLITE_SCRIPTS:
            py_compile.compile(str(SCRIPTS_DIR / name), doraise=True)

    def test_euler_slurm_rules_across_active_workflows(self) -> None:
        for smk_name in ACTIVE_SMK_FILES:
            smk_path = REPO_ROOT / "snakepit" / smk_name
            text = smk_path.read_text(encoding="utf-8")
            self.assertNotIn("--mem=", text, msg=smk_name)
            self.assertIsNone(re.search(r"\bmem_mb\s*=", text), msg=smk_name)
            self.assertNotIn("mem_per_cpu_mb", text, msg=smk_name)
            self.assertNotIn("mem_mb_per_cpu_per_cpu", text, msg=smk_name)
            self.assertIn("mem_mb_per_cpu=", text.replace(" ", ""), msg=smk_name)

    def test_snakefile_top_level_targets(self) -> None:
        sf = (REPO_ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn("default_target: True", sf)
        for rule_name in ("all", "ingest", "qc", "pca", "satellites", "satellite", "pangene", "minigraph", "cactus"):
            self.assertIn(f"rule {rule_name}:", sf)

    def test_satellite_scripts_accept_all_manifest_schemas_and_privacy(self) -> None:
        bsr = _load_script_module("build_satellite_results.py")
        asc = _load_script_module("analyze_satellite_cohort.py")
        ssa = _load_script_module("summarize_satellite_abundance.py")
        bsh = _load_script_module("build_satellite_haplotypes.py")
        aca = _load_script_module("analyze_chrom_architecture.py")

        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)

            # 1. data_ingest assemblies.tsv (snake_case columns)
            assemblies_tsv = tmp_dir / "assemblies.tsv"
            assemblies_tsv.write_text(
                "\t".join([
                    "animal_id", "haplotype", "sex", "species", "subspecies", "breed",
                    "source", "format_mode", "chrom_map", "checksum", "qc_fail",
                    "exclude_reason", "graphs", "tags", "reference_annotation",
                ]) + "\n"
                + "\t".join([
                    "ABCD1234", "1", "M", "Bos taurus", "Taurine", "SecretBreed",
                    "/raw/secret_file.fa.gz", "intact", "", "", "N", "", "All;Bovinae", "primary", "",
                ]) + "\n",
                encoding="utf-8",
            )

            # 2. BPC_metadata_with_QC.All.tsv (snake_case + inferred_sex fallback)
            qc_tsv = tmp_dir / "BPC_metadata_with_QC.All.tsv"
            qc_tsv.write_text(
                "\t".join([
                    "sample", "animal_id", "haplotype", "sex", "inferred_sex",
                    "species", "subspecies", "breed", "format_mode", "qc_fail",
                    "exclude_reason", "auto_qc_flags", "genome size", "NG50", "SNPs",
                ]) + "\n"
                + "\t".join([
                    "ABCD1234_1", "ABCD1234", "1", "", "M",
                    "Bos taurus", "Taurine", "SecretBreed", "intact", "N",
                    "", "PASS", "2850000000", "45000000", "5100000",
                ]) + "\n",
                encoding="utf-8",
            )

            # 3. Legacy BPC_metadata.csv with UTF-8 BOM
            legacy_csv = tmp_dir / "BPC_metadata.csv"
            legacy_csv.write_text(
                "\ufeffAnimal ID,Haplotype,Sex,Species,Subspecies,Breed,Filename,Public download,QC Fail,Graphs\n"
                "ABCD1234,1,M,Bos taurus,Taurine,SecretBreed,SecretAnimalName,Y,,All;Bovinae\n",
                encoding="utf-8",
            )

            for label, meta_path in (
                ("assemblies_tsv", assemblies_tsv),
                ("qc_tsv", qc_tsv),
                ("legacy_csv", legacy_csv),
            ):
                with self.subTest(manifest=label):
                    # build_satellite_results.sanitize_metadata with privacy_mode=True
                    out_meta = tmp_dir / f"sanitized_{label}.tsv"
                    s_info, fn_to_hex, valid_hex = bsr.sanitize_metadata(
                        meta_path, out_meta, privacy_mode=True
                    )
                    self.assertIn("ABCD1234_1", valid_hex)
                    self.assertEqual(s_info["ABCD1234_1"]["Species"], "Bos taurus")
                    self.assertEqual(s_info["ABCD1234_1"]["Sex"], "M")
                    sanitized_text = out_meta.read_text(encoding="utf-8")
                    self.assertNotIn("SecretBreed", sanitized_text)
                    self.assertNotIn("SecretAnimalName", sanitized_text)
                    self.assertNotIn("/raw/secret_file.fa.gz", sanitized_text)
                    with out_meta.open("r", encoding="utf-8", newline="") as fh:
                        hdr = next(csv.reader(fh, delimiter="\t"))
                    self.assertNotIn("Breed", hdr)
                    self.assertNotIn("Filename", hdr)
                    self.assertNotIn("animal_id", hdr)

                    # copy_table privacy stripping on manifest-like tables
                    copied = tmp_dir / f"copied_{label}.tsv"
                    bsr.copy_table(
                        meta_path, copied, privacy_mode=True, fn_to_hex=fn_to_hex, valid_hex=valid_hex
                    )
                    copied_text = copied.read_text(encoding="utf-8")
                    self.assertNotIn("SecretBreed", copied_text)
                    self.assertNotIn("SecretAnimalName", copied_text)
                    self.assertNotIn("/raw/secret_file.fa.gz", copied_text)

                    # analyze_satellite_cohort.load_metadata_and_qc
                    cohort_recs, _ = asc.load_metadata_and_qc(
                        meta_path, None, None, privacy_mode=True
                    )
                    self.assertIn("ABCD1234_1", cohort_recs)
                    self.assertEqual(cohort_recs["ABCD1234_1"].species, "Bos taurus")
                    self.assertEqual(cohort_recs["ABCD1234_1"].sex, "M")
                    self.assertEqual(cohort_recs["ABCD1234_1"].subspecies, "")

                    # summarize_satellite_abundance.load_samples
                    abun_recs = ssa.load_samples(meta_path, None, None, privacy_mode=True)
                    self.assertIn("ABCD1234_1", abun_recs)
                    self.assertEqual(abun_recs["ABCD1234_1"].species, "Bos taurus")
                    self.assertEqual(abun_recs["ABCD1234_1"].sex, "M")
                    self.assertEqual(abun_recs["ABCD1234_1"].subspecies, "")

                    # build_satellite_haplotypes.load_sample_info
                    hap_recs = bsh.load_sample_info(meta_path, None, None)
                    self.assertIn("ABCD1234_1", hap_recs)
                    self.assertEqual(hap_recs["ABCD1234_1"].species, "Bos taurus")

                    # analyze_chrom_architecture.load_sample_meta
                    arch_recs = aca.load_sample_meta(meta_path, None)
                    self.assertIn("ABCD1234_1", arch_recs)
                    self.assertEqual(arch_recs["ABCD1234_1"][0], "Bos taurus")


if __name__ == "__main__":
    unittest.main()
