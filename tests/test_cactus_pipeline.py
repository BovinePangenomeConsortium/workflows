#!/usr/bin/env python3
"""Unit tests for the minimal Cactus Toil launcher (GitHub tip) and weakspot telemetry report."""
from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import os
import re
import stat
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"

BASE_XML = """<?xml version="1.0"?>
<cactus_workflow_config>
  <graphmap minigraphMapOptions="-c -xasm -j 0.05"
            minigraphConstructOptions="-c -xggs -j0.1"
            minigraphSortInput="mash"
            PAFDivergentStretchFilter="1"
            collapse="single"/>
  <graphmap_split minQueryCoverages="0.75 0.5 0.25"
                  minQueryCoverageThresholds="100000 1000000"
                  minQueryUniqueness="3"/>
</cactus_workflow_config>
"""


class MinimalCactusTests(unittest.TestCase):
    def test_launcher_tip_env_telemetry_flags_and_dry_run(self) -> None:
        launcher = SCRIPTS_DIR / "run_cactus_pangenome_toil.sh"
        subprocess.run(["bash", "-n", str(launcher)], check=True)
        for p in (launcher, SCRIPTS_DIR / "cactus_benchmark_report.py"):
            self.assertTrue(bool(p.stat().st_mode & stat.S_IXUSR), msg=f"Not executable: {p}")

        text = launcher.read_text(encoding="utf-8")
        self.assertIn("#SBATCH --cpus-per-task=16", text)
        self.assertIn("#SBATCH --mem-per-cpu=4000", text)
        self.assertIn("#SBATCH --tmp=128000", text)
        self.assertNotIn("--mem=", text)

        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            out_dir, js, seqfile = t / "out", t / "js", t / "seqfile.tsv"
            seqfile.write_text("ARS_UCD2.0\t/data/ARS.fa\n", encoding="utf-8")
            cactus_root = t / "cactus_src"
            (cactus_root / "bin").mkdir(parents=True)
            (cactus_root / "src" / "cactus").mkdir(parents=True)
            (cactus_root / "src" / "cactus" / "cactus_progressive_config.xml").write_text(BASE_XML, encoding="utf-8")

            env = {
                **os.environ,
                "OUT_DIR": str(out_dir),
                "SEQFILE": str(seqfile),
                "JOBSTORE": str(js),
                "CACTUS_ROOT": str(cactus_root),
                "BATCH_SYSTEM": "slurm",
                "SLURM_MEM_PER_CPU": "4000",
                "TMPDIR": "/scratch/tmp.999999.user",
                "TOIL_SLURM_ARGS": "-A myacct -p long",
                "DRY_RUN": "1",
            }
            res = subprocess.run(
                ["bash", str(launcher), "Bovina", "--consCores", "32"],
                env=env, capture_output=True, text=True, check=True,
            )
            self.assertIn("RUN_MODE=all\n", res.stdout)
            self.assertIn("KEEP_JOBSTORE=1\n", res.stdout)
            self.assertIn("TOIL_SLURM_ARGS=-A myacct -p long\n", res.stdout)
            self.assertNotIn("-t 2880", res.stdout)
            self.assertNotIn("--workDir", res.stdout)
            self.assertIn("CACTUS_LOG_MEMORY=1", res.stdout)
            self.assertIn(f"PATH={cactus_root / 'bin'}:", res.stdout)
            self.assertIn("--binariesMode local", res.stdout)
            self.assertIn("--batchLogsDir", res.stdout)
            self.assertIn("--writeLogsGzip", res.stdout)
            self.assertIn("--maxLogFileSize 50000000", res.stdout)
            self.assertIn("--writeLogsFromAllJobs", res.stdout)
            self.assertIn("--slurmMemPerCpu", res.stdout)
            self.assertRegex(res.stdout, r"--slurmTimeBuckets 4h\\?,24h\\?,120h")
            self.assertIn("--slurmAllocateScratch True", res.stdout)
            self.assertIn("--slurmMaxScratch 800Gi", res.stdout)
            self.assertIn("--slurmLocalSmallJobs True", res.stdout)
            self.assertIn("--maxLocalJobs 14", res.stdout)
            self.assertIn("--maxJobs 180", res.stdout)
            self.assertIn("--maxMemory 450Gi", res.stdout)
            self.assertIn("--indexMemory 350Gi", res.stdout)
            self.assertIn("--mgMemory 120Gi", res.stdout)
            self.assertIn("--maxWalltime 432000", res.stdout)
            self.assertIn("--stats", res.stdout)
            self.assertNotIn("--realTimeLogging", res.stdout)
            self.assertIn("--gbz clip filter", res.stdout)
            self.assertNotIn(" --gfa ", res.stdout)
            self.assertIn("--snarlStats --chrom-vg clip", res.stdout)
            self.assertIn("--mgCores 16", res.stdout)
            self.assertIn("--indexCores 16", res.stdout)
            self.assertIn("--mapCores 12", res.stdout)
            self.assertEqual(res.stdout.count("--consCores"), 1)
            self.assertIn("--consCores 32", res.stdout)
            self.assertNotIn("--hal", res.stdout)
            self.assertNotIn("--restart", res.stdout)

            with self.subTest(default_jobstore="inside_out_dir"):
                no_js_env = {k: v for k, v in env.items() if k != "JOBSTORE"}
                res_js = subprocess.run(["bash", str(launcher), "Bovina"], env=no_js_env, capture_output=True, text=True, check=True)
                self.assertIn(f"cactus-pangenome {out_dir / 'jobstore'} ", res_js.stdout)

            with self.subTest(smaller_graph_defaults_and_slurm_account="BosTaurus_n1"):
                acct_env = {k: v for k, v in env.items() if k != "TOIL_SLURM_ARGS"}
                acct_env["SLURM_ACCOUNT"] = "ls_pausch"
                res_bt = subprocess.run(["bash", str(launcher), "BosTaurus_n1"], env=acct_env, capture_output=True, text=True, check=True)
                self.assertIn("TOIL_SLURM_ARGS=-A ls_pausch\n", res_bt.stdout)
                self.assertIn("KEEP_JOBSTORE=0\n", res_bt.stdout)
                self.assertIn("--maxMemory 235Gi", res_bt.stdout)
                self.assertNotIn("--indexMemory", res_bt.stdout)

            with self.subTest(toil9_bool_write_logs="explicit_true_large_help"):
                mock_bin = t / "mock_help_bin"
                mock_bin.mkdir()
                stub = mock_bin / "cactus-pangenome"
                padding = ("x" * 90 + "\n") * 950  # >85 KB to catch SIGPIPE under pipefail
                stub.write_text(
                    "#!/usr/bin/env bash\n"
                    "cat <<'EOF'\n"
                    "  --writeLogsFromAllJobs BOOL\n"
                    "  --slurmMemPerCpu\n"
                    "  --slurmTimeBuckets SLURM_TIME_BUCKETS\n"
                    "  --slurmAllocateScratch SLURM_ALLOCATE_SCRATCH\n"
                    "  --slurmMaxScratch SLURM_MAX_SCRATCH\n"
                    "  --slurmLocalSmallJobs SLURM_LOCAL_SMALL_JOBS\n"
                    "  --maxWalltime MAXWALLTIME\n"
                    "  --containerImage CONTAINERIMAGE\n"
                    f"{padding}"
                    "EOF\n",
                    encoding="utf-8",
                )
                stub.chmod(0o755)
                sif_help = t / "help_cactus.sif"
                sif_help.write_text("", encoding="utf-8")
                help_env = {**env, "PATH": f"{mock_bin}:{env['PATH']}", "CACTUS_IMAGE": str(sif_help)}
                res_h = subprocess.run(["bash", str(launcher), "Bovina"], env=help_env, capture_output=True, text=True, check=True)
                self.assertIn("--writeLogsFromAllJobs True", res_h.stdout)
                self.assertIn("--slurmMemPerCpu", res_h.stdout)
                self.assertRegex(res_h.stdout, r"--slurmTimeBuckets 4h\\?,24h\\?,120h")
                self.assertIn("--slurmAllocateScratch True", res_h.stdout)
                self.assertIn("--slurmLocalSmallJobs True", res_h.stdout)
                self.assertIn(f"--containerImage {sif_help}", res_h.stdout)
                self.assertIn("SINGULARITY_CACHEDIR=/scratch/tmp.999999.user/singularity_cache\n", res_h.stdout)

            with self.subTest(slurm_time_min="opt_in"):
                res_t = subprocess.run(
                    ["bash", str(launcher), "Bovina"],
                    env={**env, "SLURM_TIME_MIN": "2880"},
                    capture_output=True, text=True, check=True,
                )
                self.assertIn("TOIL_SLURM_ARGS=-A myacct -p long -t 2880\n", res_t.stdout)

            with self.subTest(workdir_modes="explicit_and_single_machine"):
                res_wd = subprocess.run(
                    ["bash", str(launcher), "Bovina"],
                    env={**env, "WORK_DIR": "/shared/work"},
                    capture_output=True, text=True, check=True,
                )
                self.assertIn("--workDir /shared/work", res_wd.stdout)
                res_sm = subprocess.run(
                    ["bash", str(launcher), "Bovina"],
                    env={**env, "BATCH_SYSTEM": "single_machine"},
                    capture_output=True, text=True, check=True,
                )
                self.assertIn("--workDir /scratch/tmp.999999.user", res_sm.stdout)

            with self.subTest(auto_ref_and_default_cores="from_seqfile"):
                seqfile_hex = t / "seqfile_hex.tsv"
                seqfile_hex.write_text("85D7A68E#0\t/cluster/work/agc_3/85D7A68E_0.fa.gz\n", encoding="utf-8")
                auto_env = {k: v for k, v in env.items() if k != "REFERENCE"}
                auto_env["SEQFILE"] = str(seqfile_hex)
                res_auto = subprocess.run(["bash", str(launcher), "Bovina"], env=auto_env, capture_output=True, text=True, check=True)
                self.assertIn("--reference 85D7A68E#0", res_auto.stdout)
                self.assertIn("--mgCores 16", res_auto.stdout)
                self.assertIn("--consCores 16", res_auto.stdout)
                self.assertIn("--indexCores 16", res_auto.stdout)
                self.assertIn("--mapCores 12", res_auto.stdout)

            root = ET.parse(out_dir / "cactus_config.xml").getroot()
            gm, gms, cons_xml = root.find(".//graphmap"), root.find(".//graphmap_split"), root.find(".//consolidated")
            assert gm is not None and gms is not None and cons_xml is not None
            self.assertEqual(gm.attrib["minigraphSortInput"], "mash")
            self.assertEqual(gm.attrib["dotHaplotypes"], "0")
            self.assertEqual(gm.attrib["PAFDivergentStretchFilter"], "0")
            self.assertEqual(gm.attrib["collapse"], "none")
            self.assertEqual(gm.attrib["minigraphMapBatchCores"], "16")
            self.assertEqual(cons_xml.attrib["memory_coefficient_gb"], "45")
            self.assertIn("--ggs-cnv", gm.attrib["minigraphConstructOptions"])
            self.assertIn("--ggs-ends", gm.attrib["minigraphConstructOptions"])
            self.assertIn("-j 0.10", gm.attrib["minigraphConstructOptions"])
            self.assertIn("--gc-rescue", gm.attrib["minigraphMapOptions"])
            self.assertIn("-j 0.10", gm.attrib["minigraphMapOptions"])
            self.assertEqual(gms.attrib["minQueryCoverages"], "0.80 0.70 0.60 0.55")
            self.assertEqual(gms.attrib["minQueryCoverageThresholds"], "10000 100000 1000000")
            self.assertEqual(gms.attrib["minQueryUniqueness"], "2")

            # Auto-restart and -t/--time deduplication
            js.mkdir()
            (js / "rootJobStoreID").write_text("id1\n", encoding="utf-8")
            for existing in ("-t 1440", "-A myacct --time=12:00:00"):
                with self.subTest(existing=existing):
                    res2 = subprocess.run(
                        ["bash", str(launcher), "Bovina"],
                        env={**env, "TOIL_SLURM_ARGS": existing, "SLURM_TIME_MIN": "2880"},
                        capture_output=True, text=True, check=True,
                    )
                    self.assertIn(f"TOIL_SLURM_ARGS={existing}\n", res2.stdout)
                    self.assertNotIn("-t 2880", res2.stdout)
                    self.assertIn("--restart", res2.stdout)

            with self.subTest(toil9_shared_restart="rootJobStoreID_in_shared"):
                js9 = t / "js9"
                (js9 / "shared").mkdir(parents=True)
                (js9 / "shared" / "rootJobStoreID").write_text("id9\n", encoding="utf-8")
                res9 = subprocess.run(
                    ["bash", str(launcher), "Bovina"],
                    env={**env, "JOBSTORE": str(js9)},
                    capture_output=True, text=True, check=True,
                )
                self.assertIn("--restart", res9.stdout)

            with self.subTest(container="custom_master_docker"):
                c_env = {k: v for k, v in env.items() if k not in {"BINARIES_MODE", "CACTUS_DOCKER_ORG", "CACTUS_DOCKER_TAG", "SINGULARITY_CACHEDIR", "APPTAINER_CACHEDIR"}}
                c_env["CACTUS_IMAGE"] = "ghcr.io/bpc/cactus:master-deadbeef"
                res3 = subprocess.run(["bash", str(launcher), "Bovina"], env=c_env, capture_output=True, text=True, check=True)
                self.assertIn("--binariesMode singularity", res3.stdout)
                self.assertIn("CACTUS_DOCKER_ORG=ghcr.io/bpc\n", res3.stdout)
                self.assertIn("CACTUS_DOCKER_TAG=master-deadbeef\n", res3.stdout)
                self.assertIn(f"SINGULARITY_CACHEDIR={out_dir / 'logs' / 'singularity_cache'}\n", res3.stdout)

            with self.subTest(container="local_sif"):
                sif = t / "cactus_hpc.sif"
                sif.write_text("", encoding="utf-8")
                s_env = {k: v for k, v in env.items() if k not in {"BINARIES_MODE", "CACTUS_DOCKER_ORG", "CACTUS_DOCKER_TAG", "SINGULARITY_CACHEDIR", "APPTAINER_CACHEDIR"}}
                s_env["CACTUS_IMAGE"] = str(sif)
                res4 = subprocess.run(["bash", str(launcher), "Bovina"], env=s_env, capture_output=True, text=True, check=True)
                self.assertIn("--binariesMode singularity", res4.stdout)
                self.assertIn(f"--containerImage {sif}", res4.stdout)
                self.assertIn("--slurmMemPerCpu", res4.stdout)

            with self.subTest(env_handoff="cactus_env_sh"):
                (cactus_root / "cactus_env.sh").write_text('export LD_LIBRARY_PATH="/mock/hdf5/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"\n', encoding="utf-8")
                res5 = subprocess.run(["bash", str(launcher), "Bovina"], env=env, capture_output=True, text=True, check=True)
                self.assertIn("LD_LIBRARY_PATH=/mock/hdf5/lib", res5.stdout)

    def test_post_run_weakspot_telemetry_and_mid_run_log_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            raw_json = t / "toil_stats.raw.json"
            raw_json.write_text(
                json.dumps({
                    "jobs": {"total_number": 4, "total_time": 6000.0, "total_clock": 48000.0, "total_wait": 600.0, "max_memory": 2000000},
                    "cactus_consolidated": {"total_number": 2, "total_time": 4200.0, "median_time": 600.0, "max_time": 3600.0, "total_clock": 33600.0, "total_wait": 300.0, "median_memory": 20971520, "max_memory": 41943040},
                    "vg_gbwt": {"total_number": 1, "total_time": 1200.0, "median_time": 1200.0, "max_time": 1200.0, "total_clock": 9600.0, "total_wait": 200.0, "median_memory": 16777216, "max_memory": 33554432},
                    "vg_deconstruct": {"total_number": 1, "total_time": 600.0, "median_time": 600.0, "max_time": 600.0, "total_clock": 4800.0, "total_wait": 100.0, "median_memory": 1048576, "max_memory": 2097152},
                }),
                encoding="utf-8",
            )
            log_file = t / "cactus_pangenome.log"
            log_file.write_text(
                "[2026-12-30T10:00:00+0000] [I] toil.leader: Issued job 'cactus_consolidated' kind-cons/1 with job batch system ID: 1001 and disk: 100.0 Gi, memory: 64.0 Gi, cores: 16\n"
                "[2026-12-30T11:00:00+0000] [I] toil.leader: Job ended 'cactus_consolidated' kind-cons/1\n"
                "[2026-12-30T10:05:00+0000] [I] toil.leader: Issued job 'cactus_consolidated' kind-cons/2 with job batch system ID: 1002 and disk: 50.0 Gi, memory: 64.0 Gi, cores: 16\n"
                "[2026-12-30T10:15:00+0000] [I] toil.leader: Job ended 'cactus_consolidated' kind-cons/2\n"
                '[2026-12-30T11:00:00+0000] [I] toil-rt: Successfully ran "/usr/bin/time -f \'CACTUS-LOGGED-MEMORY-IN-KB: %M\' cactus_consolidated --x chrX.vg" in 3600.0s\n'
                "CACTUS-LOGGED-MEMORY-IN-KB: 41943040\n"
                '[2026-12-30T11:00:30+0000] [I] toil-rt: Successfully ran: "/usr/bin/time -f \\"CACTUS-LOGGED-MEMORY-IN-KB: %M\\" cactus_consolidated --x chr1.vg" in 0:20:00.50 and 16.0 GB\n'
                "[2026-12-30T11:01:00+0000] [I] toil.leader: Issued job 'vg_gbwt' kind-gbwt/1 with job batch system ID: 1003 and disk: 50.0 Gi, memory: 64.0 Gi, cores: 16\n"
                "[2026-12-30T11:21:00+0000] [I] toil.leader: Job ended 'vg_gbwt' kind-gbwt/1\n"
                '[2026-12-30T11:21:00+0000] [I] toil-rt: Successfully ran "vg gbwt --out graph.gbz" in 1200.0s\n'
                '[2026-12-30T11:31:00+0000] [I] toil-rt: Successfully ran "vg deconstruct graph.gbz" in 600.0s\n'
                "[2026-12-30T11:32:00+0000] [I] toil.leader: Issued job 'vg_deconstruct' kind-dec/1 with job batch system ID: 1004 and disk: 20.0 Gi, memory: 16.0 Gi, cores: 4\n",
                encoding="utf-8",
            )
            out_tsv = t / "step_timings.tsv"
            hot_tsv = t / "command_hotspots.tsv"
            subprocess.run(
                [sys.executable, str(SCRIPTS_DIR / "cactus_benchmark_report.py"), str(raw_json), str(log_file), "--wall-sec", "5400", "-o", str(out_tsv)],
                check=True,
            )
            with out_tsv.open("r", encoding="utf-8") as fin:
                by_key = {(r["scope"], r["name"]): r for r in csv.DictReader(fin, delimiter="\t")}
            cons = by_key[("task", "cactus_consolidated")]
            self.assertEqual(cons["req_cores"], "16.0")
            self.assertEqual(cons["cpu_eff_pct"], "50.0")
            self.assertEqual(cons["req_mem_gb"], "64.0")
            self.assertEqual(cons["mem_eff_pct"], "62.5")
            self.assertEqual(cons["straggler_ratio"], "6.00")
            self.assertEqual(by_key[("task", "vg_gbwt")]["max_mem_gb"], "32.0")
            self.assertEqual(by_key[("task", "vg_deconstruct")]["max_mem_gb"], "2.0")
            self.assertEqual(by_key[("stage", "TOTAL")]["wall_sec"], "5400.0")

            with hot_tsv.open("r", encoding="utf-8") as fin:
                hot_rows = list(csv.DictReader(fin, delimiter="\t"))
            self.assertEqual(hot_rows[0]["wall_sec"], "3600.0")
            self.assertIn("chrX", {r["target"] for r in hot_rows if r["kind"] == "cmd"})
            self.assertIn("1001", {r["slurm_job_id"] for r in hot_rows if r["kind"] == "job"})
            self.assertEqual({r["name"] for r in hot_rows if r["kind"] == "cmd" and r["name"].startswith("vg_")}, {"vg_gbwt", "vg_deconstruct"})
            self.assertEqual(next(r["peak_mem_gb"] for r in hot_rows if r["kind"] == "cmd" and r["name"] == "cactus_consolidated"), "40.0")
            chr1_cmd = next(r for r in hot_rows if r["kind"] == "cmd" and r["target"] == "chr1")
            self.assertEqual(chr1_cmd["name"], "cactus_consolidated")
            self.assertEqual(chr1_cmd["wall_sec"], "1200.5")
            self.assertEqual(chr1_cmd["peak_mem_gb"], "16.0")

            # Mid-run log-only mode (no toil_stats.raw.json yet)
            mid_tsv, mid_hot = t / "mid_timings.tsv", t / "mid_hotspots.tsv"
            subprocess.run(
                [sys.executable, str(SCRIPTS_DIR / "cactus_benchmark_report.py"), "--cactus-log", str(log_file), "-o", str(mid_tsv), "--hotspots", str(mid_hot)],
                check=True,
            )
            with mid_tsv.open("r", encoding="utf-8") as fin:
                mid_by_key = {(r["scope"], r["name"]): r for r in csv.DictReader(fin, delimiter="\t")}
            self.assertEqual(mid_by_key[("task", "cactus_consolidated")]["max_mem_gb"], "40.0")
            self.assertEqual(mid_by_key[("task", "cactus_consolidated")]["mem_eff_pct"], "62.5")
            with mid_hot.open("r", encoding="utf-8") as fin:
                mid_jobs = [r for r in csv.DictReader(fin, delimiter="\t") if r["kind"] == "job"]
            self.assertIn("RUNNING", {r["status"] for r in mid_jobs})

    def test_euler_legacy_reference_id_and_agc3_pansn_seqfile(self) -> None:
        manifest_spec = importlib.util.spec_from_file_location("bpc_manifest_test", str(SCRIPTS_DIR / "manifest.py"))
        assert manifest_spec is not None and manifest_spec.loader is not None
        manifest_mod = importlib.util.module_from_spec(manifest_spec)
        sys.modules["bpc_manifest_test"] = manifest_mod
        manifest_spec.loader.exec_module(manifest_mod)

        def _extract_section(text: str, start_marker: str, end_marker: str) -> str:
            s_idx = text.index(start_marker)
            e_idx = text.index(end_marker, s_idx)
            return text[s_idx:e_idx]

        snake_text = (REPO_ROOT / "Snakefile").read_text(encoding="utf-8")
        qc_text = (REPO_ROOT / "snakepit" / "QC_assemblies.smk").read_text(encoding="utf-8")
        pangenome_text = (REPO_ROOT / "snakepit" / "pangenome.smk").read_text(encoding="utf-8")
        cactus_text = (REPO_ROOT / "snakepit" / "cactus.smk").read_text(encoding="utf-8")

        # Verify no eager parse-time config["references"][REFERENCE_ID] remains in QC/pangenome rules.
        self.assertNotIn('config["references"][REFERENCE_ID]', qc_text)
        self.assertNotIn('config["references"][REFERENCE_ID]', pangenome_text)
        self.assertIn("resolve_reference_fasta(", qc_text)
        self.assertIn("LINEAR_REFERENCE_ID", qc_text)
        self.assertIn("LINEAR_REFERENCE_ID", pangenome_text)
        self.assertIn("ancient(", cactus_text)

        helpers_src = _extract_section(snake_text, "_configured_asm_dir =", "graph_choices =")
        cactus_helpers_src = _extract_section(cactus_text, "import gzip", "rule cactus_make_seqfile:")
        all_chroms = list(manifest_mod.DEFAULT_CHROMOSOMES)

        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            meta = t / "BPC_metadata.csv"
            meta.write_text(
                "Animal ID,Haplotype,Sex,Species,Reference annotation,QC Fail,Graphs\n"
                "85D7A68E,0,F,Bos taurus,Y,,All;Bovinae;Bovina\n"
                "AAAA0000,1,M,Bos taurus,,,All;Bovinae;Bovina\n"
                "BBBB1111,2,M,Bubalus bubalis,,,All;Bovinae\n"
                "FAIL9999,1,F,Bos taurus,,Y,All;Bovinae;Bovina\n",
                encoding="utf-8",
            )
            agc3 = t / "agc_3"
            agc3.mkdir()

            def _write_gz(path: Path, body: str) -> None:
                with gzip.open(path, "wt", encoding="utf-8") as fout:
                    fout.write(body)

            _write_gz(
                agc3 / "85D7A68E_0.fa.gz",
                ">85D7A68E#0#1:1-4\nACGT\n"
                ">85D7A68E#0#X:1-4\nTGCA\n"
                ">85D7A68E#0#unplaced_1:1-4\nGGGG\n"
                ">85D7A68E#0#scafA:1-2\nAA\n"
                ">85D7A68E#0#scafA:3-4\nTT\n",
            )
            _write_gz(agc3 / "AAAA0000_1.fa.gz", ">AAAA0000#1#1:1-4\nACGT\n")
            _write_gz(agc3 / "BBBB1111_2.fa.gz", ">BBBB1111#2#1:1-4\nACGT\n")
            _write_gz(agc3 / "FAIL9999_1.fa.gz", ">FAIL9999#1#1:1-4\nACGT\n")

            config = {
                "metadata": str(meta),
                "reference_ID": "85D7A68E.0",
                "references": {"ARS_UCD2.0": "/data/ARS.fa"},
                "assemblies_dir": "data/assemblies",
            }
            old_cwd = os.getcwd()
            try:
                os.chdir(t)
                ns: dict[str, object] = {
                    "Path": Path,
                    "re": re,
                    "config": config,
                    "REFERENCE_ID": config["reference_ID"],
                    "ALL_CHROMOSOME": all_chroms,
                    "_bpc_manifest": manifest_mod,
                    "pl": type("FakePL", (), {"DataFrame": staticmethod(lambda rows: rows)})(),
                    "ancient": lambda p: f"ANCIENT:{p}",
                }
                exec(compile(helpers_src, "Snakefile_helpers", "exec"), ns)
                self.assertEqual(ns["ASSEMBLIES_DIR"], Path("agc_3"))
                self.assertEqual(ns["LINEAR_REFERENCE_ID"], "ARS_UCD2.0")
                self.assertEqual(ns["resolve_reference_fasta"]("ARS_UCD2.0"), "/data/ARS.fa")
                self.assertEqual(Path(ns["resolve_reference_fasta"]("85D7A68E.0")), Path("agc_3/85D7A68E_0.fa.gz"))
                for ref_alias in ("85D7A68E#0", "85D7A68E_0"):
                    rec_alias = ns["resolve_reference_record"](ref_alias)
                    self.assertIsNotNone(rec_alias)
                    self.assertEqual(rec_alias.sample, "85D7A68E_0")
                    self.assertEqual(f"{rec_alias.animal_id}#{rec_alias.haplotype}", "85D7A68E#0")

                def _det_samples(wc):
                    return manifest_mod.resolve_graph_samples(ns["manifest_list"], wc.graph, config)

                ns["determine_pangenome_samples"] = _det_samples
                exec(compile(cactus_helpers_src, "cactus_helpers", "exec"), ns)

                wc = type("WC", (), {"graph": "Bovina"})()
                sample_inputs = ns["_cactus_sample_inputs"](wc)
                self.assertEqual(sample_inputs, ["ANCIENT:agc_3/85D7A68E_0.fa.gz", "ANCIENT:agc_3/AAAA0000_1.fa.gz"])
                self.assertEqual(ns["_cactus_ref_seq_name"](), "85D7A68E#0")

                # Subtest 1: :start-end headers trigger sanitized reference copy preserving split unplaced uniqueness.
                out_dir = t / "analyses" / "cactus" / "Bovina"
                ref_copy = out_dir / "reference.85D7A68E_0.fa.gz"
                prepared = ns["_prepare_cactus_reference_fasta"](agc3 / "85D7A68E_0.fa.gz", ref_copy, set(all_chroms))
                self.assertEqual(prepared, ref_copy.resolve())
                with gzip.open(ref_copy, "rt", encoding="utf-8") as fin:
                    headers = [ln.strip() for ln in fin if ln.startswith(">")]
                self.assertEqual(
                    headers,
                    [
                        ">85D7A68E#0#1",
                        ">85D7A68E#0#X",
                        ">85D7A68E#0#unplaced_1",
                        ">85D7A68E#0#scafA:1-2",
                        ">85D7A68E#0#scafA:3-4",
                    ],
                )

                # Subtest 2: clean headers return original agc_3 path without creating a copy.
                clean_ref = agc3 / "clean_85D7A68E_0.fa.gz"
                _write_gz(clean_ref, ">85D7A68E#0#1\nACGT\n>85D7A68E#0#X\nTGCA\n")
                clean_out = out_dir / "reference.clean.fa.gz"
                prepared_clean = ns["_prepare_cactus_reference_fasta"](clean_ref, clean_out, set(all_chroms))
                self.assertEqual(prepared_clean, clean_ref.resolve())
                self.assertFalse(clean_out.exists())

                # Verify rule cactus_make_seqfile emits 85D7A68E#0 once first, then AAAA0000#1 only.
                seq_rows = [f"{ns['_cactus_ref_seq_name']()}\t{prepared}"]
                ref_rec = ns["resolve_reference_record"]()
                for s in _det_samples(wc):
                    rec = ns["manifest_records"][s]
                    if ref_rec is not None and rec.sample == ref_rec.sample:
                        continue
                    seq_rows.append(f"{rec.animal_id}#{rec.haplotype}\t{ns['resolve_assembly_fasta'](rec.sample).resolve()}")
                self.assertEqual(
                    [r.split("\t")[0] for r in seq_rows],
                    ["85D7A68E#0", "AAAA0000#1"],
                )
            finally:
                os.chdir(old_cwd)

    def test_spooled_out_of_tree_sbatch_resolves_report_script(self) -> None:
        launcher = SCRIPTS_DIR / "run_cactus_pangenome_toil.sh"
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            spool_dir = t / "spool"
            spool_dir.mkdir()
            spooled = spool_dir / "slurm_script"
            spooled.write_bytes(launcher.read_bytes())
            spooled.chmod(0o755)

            mock_bin = t / "mock_bin"
            mock_bin.mkdir()
            scontrol = mock_bin / "scontrol"
            scontrol.write_text(
                f"#!/usr/bin/env bash\necho '   Command={launcher} BosTaurus_n1'\n",
                encoding="utf-8",
            )
            scontrol.chmod(0o755)
            for tool in ("cactus_consolidated", "minigraph", "hal2vg", "vg", "gfaffix"):
                stub = mock_bin / tool
                stub.write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8")
                stub.chmod(0o755)
            mock_cactus = mock_bin / "cactus-pangenome"
            mock_cactus.write_text(
                "#!/usr/bin/env bash\n"
                "while [[ $# -gt 0 ]]; do\n"
                "  if [[ \"$1\" == \"--logFile\" ]]; then echo '[2026-12-31T12:00:00+0000] [I] toil-rt: Successfully ran \"vg gbwt --out graph.gbz\" in 12.0s' > \"$2\"; shift 2; else shift; fi\n"
                "done\n"
                "exit 0\n",
                encoding="utf-8",
            )
            mock_cactus.chmod(0o755)

            workdir = t / "workdir"
            out_dir = workdir / "analyses" / "cactus" / "BosTaurus_n1"
            out_dir.mkdir(parents=True)
            (out_dir / "seqfile.tsv").write_text("85D7A68E#0\t/data/85D7A68E_0.fa.gz\n", encoding="utf-8")
            (out_dir / "cactus_config.xml").write_text(BASE_XML, encoding="utf-8")

            env = {
                **os.environ,
                "PATH": f"{mock_bin}:{os.environ['PATH']}",
                "BATCH_SYSTEM": "single_machine",
                "BINARIES_MODE": "local",
                "CACTUS_VENV": "",
                "VIRTUAL_ENV": "",
                "SLURM_JOB_ID": "999999",
                "SLURM_SUBMIT_DIR": str(workdir),
                "JOBSTORE": str(t / "js"),
            }
            subprocess.run(["bash", str(spooled), "BosTaurus_n1"], cwd=workdir, env=env, check=True, capture_output=True, text=True)
            timings = out_dir / "logs" / "step_timings.tsv"
            hotspots = out_dir / "logs" / "command_hotspots.tsv"
            self.assertTrue(timings.exists())
            self.assertTrue(hotspots.exists())
            self.assertIn("vg_gbwt", hotspots.read_text(encoding="utf-8"))

    def test_toil9_singularity_log_and_sacct_enrichment(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            leader_err = t / "cactus_toil.27004839.err"
            leader_err.write_text(
                "[2026-12-31T14:40:00+0100] [I] toil.leader: Issued job 'sanitize_fasta_header_batch' kind-sanitize_fasta_header_batch/instance-xyz v1 with job batch system ID: 2 and disk: 10.0 Gi, memory: 4.0 Gi, cores: 1\n"
                "[2026-12-31T14:40:01+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job sanitize_fasta_header_batch with batch system ID 2 queued as job 27005072\n"
                "[2026-12-31T14:42:15+0100] [I] toil.leader: Job ended: 'sanitize_fasta_header_batch' kind-sanitize_fasta_header_batch/instance-xyz v1\n"
                "[2026-12-31T15:30:00+0100] [I] toil.leader: Issued job 'make_minigraph_fasta' kind-make_minigraph_fasta/instance-abc123 v1 with job batch system ID: 98 and disk: 20.0 Gi, memory: 16.0 Gi, cores: 2\n"
                "[2026-12-31T15:30:01+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job make_minigraph_fasta with batch system ID 98 queued as job 27011585\n"
                "[2026-12-31T15:39:00+0100] [I] toil.leader: Job ended: 'make_minigraph_fasta' kind-make_minigraph_fasta/instance-abc123 v1\n"
                "[2026-12-31T15:31:00+0100] [I] toil.leader: Issued job 'minigraph_map_one' kind-minigraph_map_one/instance-fckq4k_f v1 with job batch system ID: 173 and disk: 41.2 Gi, memory: 209.2 Gi, cores: 6, accelerators: [], preemptible: False, walltime: 00-03:03:04\n"
                "[2026-12-31T15:31:02+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job minigraph_map_one with batch system ID 173 queued as job 27011666\n"
                "[2026-12-31T18:22:55+0100] [I] toil.leader: Job ended: 'minigraph_map_one' kind-minigraph_map_one/instance-fckq4k_f v1\n"
                "[2026-12-31T15:31:05+0100] [I] toil.leader: Issued job 'minigraph_map_one' kind-minigraph_map_one/instance-72ubv8t5 v1 with job batch system ID: 174 and disk: 41.3 Gi, memory: 209.8 Gi, cores: 6, accelerators: [], preemptible: False, walltime: 00-03:03:04\n"
                "[2026-12-31T15:31:06+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job minigraph_map_one with batch system ID 174 queued as job 27011669\n"
                "[2026-12-31T18:35:13+0100] [W] toil.leader: Job failed with exit value 77: 'minigraph_map_one' kind-minigraph_map_one/instance-72ubv8t5 v1\n"
                "[2026-12-31T18:35:13+0100] [W] toil.leader: The job seems to have left a log file, indicating failure: 'minigraph_map_one' kind-minigraph_map_one/instance-72ubv8t5 v2\n"
                "[2026-12-31T18:35:13+0100] [W] toil.job: Due to failure we are reducing the remaining try count of job 'minigraph_map_one' kind-minigraph_map_one/instance-72ubv8t5 v2 with ID kind-minigraph_map_one/instance-72ubv8t5 to 5\n"
                "[2026-12-31T18:35:15+0100] [I] toil.leader: Issued job 'minigraph_map_one' kind-minigraph_map_one/instance-72ubv8t5 v3 with job batch system ID: 179 and disk: 41.3 Gi, memory: 209.8 Gi, cores: 6, accelerators: [], preemptible: False, walltime: 00-06:07:18\n"
                "[2026-12-31T18:35:17+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job minigraph_map_one with batch system ID 179 queued as job 27033604\n",
                encoding="utf-8",
            )
            log_file = t / "cactus_pangenome.log"
            log_file.write_text(
                "Issued job 'sanitize_fasta_header_batch' kind-sanitize_fasta_header_batch/instance-xyz v1 with job batch system ID: 2 and disk: 10.0 Gi, memory: 4.0 Gi, cores: 1\n"
                "Job sanitize_fasta_header_batch with batch system ID 2 queued as job 27005072\n"
                '2026-12-31 14:41:05.100000: Successfully ran: "singularity --silent exec -u -B /scratch/tmp.27005072.alleonard/toilwf-1/job:/mnt --pwd /mnt /cluster/work/pausch/alex/software/cactus_hpc.sif bash -c \'set -eo pipefail && gzip -dc 051E5476_0.fa.gz | cactus_sanitizeFastaHeaders - 051E5476#0 -p > 051E5476_0.sanitized.fa\'" in 48.2 seconds and 43.4 Mi memory\n'
                '2026-12-31 14:42:00.000000: Successfully ran: "singularity --silent exec -u -B /scratch/tmp.27005072.alleonard/toilwf-1/job:/mnt --pwd /mnt /cluster/work/pausch/alex/software/cactus_hpc.sif bgzip -@ 1 051E5476_0.sanitized.fa" in 50.0 seconds and 30.0 Mi memory\n'
                "Issued job 'make_minigraph_fasta' kind-make_minigraph_fasta/instance-abc123 v1 with job batch system ID: 98 and disk: 20.0 Gi, memory: 16.0 Gi, cores: 2\n"
                "Job make_minigraph_fasta with batch system ID 98 queued as job 27011585\n"
                '2026-12-31 15:38:26.712798: Successfully ran: "singularity --silent exec -u -B /scratch/tmp.27011585.alleonard/toilwf-60cb/b791/job:/mnt --pwd /mnt /cluster/work/pausch/alex/software/cactus_hpc.sif bash -c \'set -eo pipefail && gfatools gfa2fa tmpide3wc2b/mg.gfa | sed -e \\"s/^>/>_MINIGRAPH_|/\\" | bgzip --threads 1\'" in 428.7099 seconds and 2.7 Gi memory\n'
                "Issued job 'minigraph_map_one' kind-minigraph_map_one/instance-fckq4k_f v1 with job batch system ID: 173 and disk: 41.2 Gi, memory: 209.2 Gi, cores: 6, accelerators: [], preemptible: False, walltime: 00-03:03:04\n"
                "Job minigraph_map_one with batch system ID 173 queued as job 27011666\n"
                "Issued job 'minigraph_map_one' kind-minigraph_map_one/instance-72ubv8t5 v1 with job batch system ID: 174 and disk: 41.3 Gi, memory: 209.8 Gi, cores: 6, accelerators: [], preemptible: False, walltime: 00-03:03:04\n"
                "Job minigraph_map_one with batch system ID 174 queued as job 27011669\n"
                "Job failed with exit value 77: 'minigraph_map_one' kind-minigraph_map_one/instance-72ubv8t5 v1\n"
                "Issued job 'minigraph_map_one' kind-minigraph_map_one/instance-72ubv8t5 v3 with job batch system ID: 179 and disk: 41.3 Gi, memory: 209.8 Gi, cores: 6, accelerators: [], preemptible: False, walltime: 00-06:07:18\n"
                "Job minigraph_map_one with batch system ID 179 queued as job 27033604\n",
                encoding="utf-8",
            )
            sacct_file = t / "sacct.parsable.tsv"
            sacct_file.write_text(
                "JobID|JobName|State|Submit|Start|ElapsedRaw|TotalCPU|ReqCPUS|ReqMem|MaxRSS\n"
                "27005072|toil_job_2_sanitize_fasta_header_batch|COMPLETED|2026-12-31T14:40:00|2026-12-31T14:40:15|120|01:50.339|1|4000Mc|\n"
                "27005072.batch|batch|COMPLETED|2026-12-31T14:40:15|2026-12-31T14:40:15|120|01:50.339|1||4181880K\n"
                "27011585|toil_job_98_make_minigraph_fasta|COMPLETED|2026-12-31T15:30:01|2026-12-31T15:30:31|500|00:08:20|2|8000Mc|\n"
                "27011585.batch|batch|COMPLETED|2026-12-31T15:30:31|2026-12-31T15:30:31|500|00:08:20|2||6291456K\n"
                "27011666|toil_job_173_minigraph_map_one|COMPLETED|2026-12-31T15:31:02|2026-12-31T15:31:43|10272|16:46:27|6|35702Mc|\n"
                "27011666.batch|batch|COMPLETED|2026-12-31T15:31:43|2026-12-31T15:31:43|10272|16:46:27|6||59731876K\n"
                "27011669|toil_job_174_minigraph_map_one|FAILED|2026-12-31T15:31:06|2026-12-31T15:31:43|11006|18:12:02|6|35812Mc|\n"
                "27011669.batch|batch|FAILED|2026-12-31T15:31:43|2026-12-31T15:31:43|11006|18:12:02|6||57695188K\n"
                "27033604|toil_job_179_minigraph_map_one|RUNNING|2026-12-31T18:35:17|2026-12-31T18:35:48|3481|00:00:00|6|35812Mc|\n"
                "27013402|mg_ablat|RUNNING|2026-12-31T16:00:00|2026-12-31T16:00:00|900|00:15:00|4|4000Mc|\n",
                encoding="utf-8",
            )
            out_tsv = t / "step_timings.tsv"
            hot_tsv = t / "command_hotspots.tsv"
            subprocess.run(
                [
                    sys.executable, str(SCRIPTS_DIR / "cactus_benchmark_report.py"),
                    "--cactus-log", str(log_file),
                    "--leader-err", str(leader_err),
                    "--sacct", str(sacct_file),
                    "-o", str(out_tsv),
                    "--hotspots", str(hot_tsv),
                ],
                check=True,
            )
            with out_tsv.open("r", encoding="utf-8") as fin:
                by_key = {(r["scope"], r["name"]): r for r in csv.DictReader(fin, delimiter="\t")}
            with hot_tsv.open("r", encoding="utf-8") as fin:
                hot_rows = list(csv.DictReader(fin, delimiter="\t"))

            # Unrelated SLURM job must be excluded completely.
            self.assertNotIn("27013402", {r["slurm_job_id"] for r in hot_rows})
            self.assertNotIn(("task", "mg_ablat"), by_key)

            # No phantom 06_graphmap_join stage from bgzip matching "zip".
            self.assertNotIn(("stage", "06_graphmap_join"), by_key)
            bgzip_cmd = next(r for r in hot_rows if r["kind"] == "cmd" and r["name"] == "bgzip")
            self.assertEqual(bgzip_cmd["stage"], "01_preprocess")

            # Verify no cross-log duplication AND failed retry attempt preserved separately.
            job_rows = [r for r in hot_rows if r["kind"] == "job"]
            self.assertEqual(len(job_rows), 5)
            job_status = {r["slurm_job_id"]: r["status"] for r in job_rows}
            self.assertEqual(job_status["27011666"], "COMPLETED")
            self.assertEqual(job_status["27011669"], "FAILED")
            self.assertEqual(job_status["27033604"], "RUNNING")

            # Unwrapped Singularity + pipeline commands and SLURM ID extraction from /tmp.<ID>.
            san_cmd = next(r for r in hot_rows if r["kind"] == "cmd" and r["name"] == "cactus_sanitizeFastaHeaders")
            self.assertEqual(san_cmd["stage"], "01_preprocess")
            self.assertEqual(san_cmd["slurm_job_id"], "27005072")
            self.assertEqual(san_cmd["target"], "051E5476_0")
            self.assertEqual(san_cmd["req_mem_gb"], "3.91")
            self.assertEqual(san_cmd["peak_mem_gb"], "0.04")

            gfa_cmd = next(r for r in hot_rows if r["kind"] == "cmd" and r["name"] == "gfatools_gfa2fa")
            self.assertEqual(gfa_cmd["stage"], "03_graphmap")
            self.assertEqual(gfa_cmd["slurm_job_id"], "27011585")
            self.assertEqual(gfa_cmd["wall_sec"], "428.71")
            self.assertEqual(gfa_cmd["peak_mem_gb"], "2.7")

            # Verify task-level sacct CPU, wait, per-CPU memory scaling, and process vs cgroup RSS separation.
            san_task = by_key[("task", "sanitize_fasta_header_batch")]
            self.assertEqual(san_task["n_jobs"], "1")
            self.assertEqual(san_task["req_mem_gb"], "3.91")
            self.assertEqual(san_task["max_mem_gb"], "0.04")
            self.assertEqual(san_task["cgroup_max_rss_gb"], "3.99")
            self.assertEqual(san_task["cpu_eff_pct"], "91.9")
            self.assertEqual(san_task["wait_hours"], "0.004")

            # minigraph_map_one excludes RUNNING retry (TotalCPU=00:00:00) from cpu_eff_pct denominator.
            map_task = by_key[("task", "minigraph_map_one")]
            self.assertEqual(map_task["stage"], "03_graphmap")
            self.assertEqual(map_task["n_jobs"], "3")
            self.assertEqual(map_task["req_cores"], "6.0")
            self.assertEqual(map_task["req_mem_gb"], "209.84")
            self.assertEqual(map_task["cpu_hours"], "34.975")
            self.assertEqual(map_task["cpu_eff_pct"], "98.6")
            self.assertEqual(map_task["cgroup_max_rss_gb"], "56.96")

    def test_toil9_raw_json_kib_multi_leader_restart_and_zero_guard(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            raw_json = t / "toil_stats.raw.json"
            raw_json.write_text(
                json.dumps({
                    "total_run_time": 110922.69,
                    "jobs": {"total_number": 2.0, "total_time": 7201.0, "total_clock": 14400.5, "total_wait": 360000.0, "max_memory": 163318772.0},
                    "job_types": {
                        "JobFunctionWrappingJob.cactus.refmap.cactus_graphmap_join.make_vg_indexes": {
                            "total_number": 1.0,
                            "total_time": 7200.0,
                            "median_time": 7200.0,
                            "max_time": 7200.0,
                            "total_clock": 14400.0,
                            "total_wait": 360000.0,
                            "median_memory": 134867796.0,
                            "max_memory": 163318772.0,
                            "average_cores": 19.6,
                            "max_cores": 32.0,
                        },
                        "Job": {
                            "total_number": 1.0,
                            "total_time": 1.0,
                            "median_time": 1.0,
                            "max_time": 1.0,
                            "total_clock": 0.5,
                            "total_wait": 0.5,
                            "median_memory": 145696.0,
                            "max_memory": 200000.0,
                            "average_cores": 1.0,
                            "max_cores": 1.0,
                        },
                    },
                }),
                encoding="utf-8",
            )
            leader1 = t / "cactus_toil.101.err"
            leader1.write_text(
                "[2026-12-31T10:00:00+0100] [I] toil.leader: Issued job 'make_vg_indexes' kind-make_vg_indexes/instance-aaa v1 with job batch system ID: 1 and disk: 100.0 Gi, memory: 188.6 Gi, cores: 32\n"
                "[2026-12-31T10:00:01+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job make_vg_indexes with batch system ID 1 queued as job 900101\n"
                "[2026-12-31T12:00:00+0100] [I] toil.leader: Job ended: 'make_vg_indexes' kind-make_vg_indexes/instance-aaa v1\n",
                encoding="utf-8",
            )
            leader2 = t / "cactus_toil.102.err"
            leader2.write_text(
                "[2027-01-01T10:00:00+0100] [I] toil.leader: Issued job 'path_coverage_job' kind-path_coverage_job/instance-bbb v1 with job batch system ID: 2 and disk: 10.0 Gi, memory: 8.0 Gi, cores: 1\n"
                "[2027-01-01T10:00:01+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job path_coverage_job with batch system ID 2 queued as job 900102\n"
                "[2027-01-01T10:01:00+0100] [I] toil.leader: Job ended: 'path_coverage_job' kind-path_coverage_job/instance-bbb v1\n",
                encoding="utf-8",
            )
            sacct_file = t / "sacct.parsable.tsv"
            sacct_file.write_text(
                "JobID|JobName|State|Submit|Start|ElapsedRaw|TotalCPU|ReqCPUS|ReqMem|MaxRSS\n"
                "900101|toil_job_1_make_vg_indexes|COMPLETED|2026-12-31T10:00:01|2026-12-31T10:01:01|7200|04:00:00|32|6035Mc|\n"
                "900101.batch|batch|COMPLETED|2026-12-31T10:01:01|2026-12-31T10:01:01|7200|04:00:00|32||162625536K\n"
                "900102|toil_job_2_path_coverage_job|COMPLETED|2027-01-01T10:00:01|2027-01-01T10:00:11|50|00:00:45|1|8192Mc|\n"
                "900102.batch|batch|COMPLETED|2027-01-01T10:00:11|2027-01-01T10:00:11|50|00:00:45|1||4194304K\n",
                encoding="utf-8",
            )
            out_tsv = t / "step_timings.tsv"
            hot_tsv = t / "hotspots.tsv"
            subprocess.run(
                [
                    sys.executable, str(SCRIPTS_DIR / "cactus_benchmark_report.py"),
                    "--toil-raw", str(raw_json),
                    "--leader-err", str(leader1),
                    "--leader-err", str(leader2),
                    "--sacct", str(sacct_file),
                    "-o", str(out_tsv),
                    "--hotspots", str(hot_tsv),
                ],
                check=True,
            )
            with out_tsv.open("r", encoding="utf-8") as fin:
                by_key = {(r["scope"], r["name"]): r for r in csv.DictReader(fin, delimiter="\t")}
            idx = by_key[("task", "make_vg_indexes")]
            self.assertEqual(idx["stage"], "06_graphmap_join")
            self.assertEqual(idx["max_mem_gb"], "155.75")
            self.assertEqual(idx["cpu_eff_pct"], "10.2")
            self.assertEqual(idx["wait_hours"], "0.017")
            self.assertEqual(by_key[("task", "Job")]["cpu_eff_pct"], "50.0")
            self.assertEqual(by_key[("stage", "TOTAL")]["wait_hours"], "0.017")
            self.assertEqual(by_key[("stage", "TOTAL")]["wall_sec"], "110922.69")

            # Zeroed mid-run toil_stats.raw.json falls back cleanly to leader logs + sacct.
            zero_json = t / "zero.json"
            zero_json.write_text(
                json.dumps({"total_run_time": 10.0, "jobs": {"total_number": 0.0}, "job_types": {}}),
                encoding="utf-8",
            )
            out_zero = t / "zero_timings.tsv"
            subprocess.run(
                [
                    sys.executable, str(SCRIPTS_DIR / "cactus_benchmark_report.py"),
                    "--toil-raw", str(zero_json),
                    "--leader-err", str(leader1),
                    "--leader-err", str(leader2),
                    "--sacct", str(sacct_file),
                    "-o", str(out_zero),
                    "--hotspots", str(hot_tsv),
                ],
                check=True,
            )
            with out_zero.open("r", encoding="utf-8") as fin:
                z_by_key = {(r["scope"], r["name"]): r for r in csv.DictReader(fin, delimiter="\t")}
            self.assertEqual(z_by_key[("stage", "TOTAL")]["n_jobs"], "2")
            self.assertIn(("task", "path_coverage_job"), z_by_key)

    def test_preflight_qc_checks(self) -> None:
        qc_script = SCRIPTS_DIR / "cactus_preflight_qc.py"
        self.assertTrue(bool(qc_script.stat().st_mode & stat.S_IXUSR))
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            ref = t / "ref.fa.gz"
            with gzip.open(ref, "wt", encoding="utf-8") as f:
                f.write(">85D7A68E#0#1\nACGTACGT\n>85D7A68E#0#2\nGGGG\n")
            q1 = t / "q1.fa.gz"
            with gzip.open(q1, "wt", encoding="utf-8") as f:
                f.write(">AAAA#1#1:1-4\nACGT\n>AAAA#1#2\nTT\n")
            q1_fai = Path(f"{q1}.fai")
            q1_fai.write_text("AAAA#1#1:1-4\t4\t1\t4\t5\nAAAA#1#2\t2\t10\t2\t3\n", encoding="utf-8")
            seq = t / "seqfile.tsv"
            seq.write_text(f"85D7A68E#0\t{ref}\nAAAA#1\t{q1}\n", encoding="utf-8")
            rep = t / "qc.tsv"
            ok = subprocess.run(
                [sys.executable, str(qc_script), str(seq), "--reference", "85D7A68E#0", "--ref-contigs", "1", "2", "--out", str(rep)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(ok.returncode, 0, msg=ok.stderr)
            self.assertTrue(rep.exists())

            # Mismatched header span (A234D56C_2 regression)
            q_bad = t / "q_bad.fa.gz"
            q_bad.write_text("", encoding="utf-8")
            Path(f"{q_bad}.fai").write_text("BAD#2#4:1-100\t90\t1\t90\t91\n", encoding="utf-8")
            seq_bad = t / "seq_bad.tsv"
            seq_bad.write_text(f"85D7A68E#0\t{ref}\nBAD#2\t{q_bad}\n", encoding="utf-8")
            bad = subprocess.run(
                [sys.executable, str(qc_script), str(seq_bad), "--reference", "85D7A68E#0", "--ref-contigs", "1", "2"],
                capture_output=True, text=True, check=False,
            )
            self.assertNotEqual(bad.returncode, 0)
            self.assertIn("span mismatch", bad.stderr)

            # Duplicate assembly signature (A234D56C_2 vs Brangus_maternal regression)
            q_dup = t / "q_dup.fa.gz"
            q_dup.write_text("", encoding="utf-8")
            Path(f"{q_dup}.fai").write_text("DUP#2#1:1-4\t4\t1\t4\t5\nDUP#2#2\t2\t10\t2\t3\n", encoding="utf-8")
            seq_dup = t / "seq_dup.tsv"
            seq_dup.write_text(f"85D7A68E#0\t{ref}\nAAAA#1\t{q1}\nDUP#2\t{q_dup}\n", encoding="utf-8")
            dup = subprocess.run(
                [sys.executable, str(qc_script), str(seq_dup), "--reference", "85D7A68E#0", "--ref-contigs", "1", "2"],
                capture_output=True, text=True, check=False,
            )
            self.assertNotEqual(dup.returncode, 0)
            self.assertIn("Duplicate assembly content signature", dup.stderr)

            # Unstripped reference ':1-<len>' suffix rejected
            ref_range = t / "ref_range.fa.gz"
            ref_range.write_text("", encoding="utf-8")
            Path(f"{ref_range}.fai").write_text("85D7A68E#0#1:1-8\t8\t1\t8\t9\n85D7A68E#0#2\t4\t12\t4\t5\n", encoding="utf-8")
            seq_rr = t / "seq_rr.tsv"
            seq_rr.write_text(f"85D7A68E#0\t{ref_range}\nAAAA#1\t{q1}\n", encoding="utf-8")
            rr = subprocess.run(
                [sys.executable, str(qc_script), str(seq_rr), "--reference", "85D7A68E#0", "--ref-contigs", "1", "2"],
                capture_output=True, text=True, check=False,
            )
            self.assertNotEqual(rr.returncode, 0)
            self.assertIn("':start-end' suffix", rr.stderr)

    def test_restart_run_env_seqfile_input_and_run_modes(self) -> None:
        launcher = SCRIPTS_DIR / "run_cactus_pangenome_toil.sh"
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            out_dir = t / "out"
            (out_dir / "logs").mkdir(parents=True)
            (out_dir / "cactus_config.xml").write_text(BASE_XML, encoding="utf-8")
            # Simulate Cactus update_seqfile mutating seqfile.tsv while seqfile.input.tsv stays intact.
            (out_dir / "seqfile.input.tsv").write_text("85D7A68E#0\t/data/ref.fa.gz\n", encoding="utf-8")
            (out_dir / "seqfile.tsv").write_text("85D7A68E\tfile:///data/ref.fa.gz\n_MINIGRAPH_\tfile:///data/mg.fa.gz\n", encoding="utf-8")
            (out_dir / "logs" / "run.env").write_text(
                "REFERENCE=85D7A68E\\#0\n"
                "MG_MEMORY=96Gi\n"
                "MAX_MEMORY=220Gi\n"
                "SLURM_ACCOUNT=ls_pausch\n",
                encoding="utf-8",
            )
            js = out_dir / "jobstore"
            (js / "shared").mkdir(parents=True)
            (js / "shared" / "rootJobStoreID").write_text("root-1\n", encoding="utf-8")

            base_env = {
                **os.environ,
                "OUT_DIR": str(out_dir),
                "BATCH_SYSTEM": "slurm",
                "BINARIES_MODE": "local",
                "CACTUS_VENV": "",
                "VIRTUAL_ENV": "",
                "DRY_RUN": "1",
            }
            res_r = subprocess.run(["bash", str(launcher), "BosTaurus_n1"], env=base_env, capture_output=True, text=True, check=True)
            self.assertIn("--restart", res_r.stdout)
            self.assertIn("--reference 85D7A68E#0", res_r.stdout)
            self.assertIn("--mgMemory 96Gi", res_r.stdout)
            self.assertIn("--maxMemory 220Gi", res_r.stdout)
            self.assertIn("TOIL_SLURM_ARGS=-A ls_pausch\n", res_r.stdout)

            # RUN_MODE=align disables clip/filter/indexing while keeping --mgSplit and full unchopped GFA.
            align_env = {**base_env, "RUN_MODE": "align", "JOBSTORE": str(t / "js_align")}
            res_a = subprocess.run(["bash", str(launcher), "Bovina"], env=align_env, capture_output=True, text=True, check=True)
            self.assertIn("RUN_MODE=align\n", res_a.stdout)
            self.assertIn("--mgSplit --delFilter 10000000 --clip 0 --filter 0 --unchopped-gfa full", res_a.stdout)
            self.assertNotIn("--gbz", res_a.stdout)
            self.assertNotIn("--giraffe", res_a.stdout)

            # RUN_MODE=join invokes cactus-graphmap-join with *.raw.vg, *.hal, pruned *.sv.gfa.gz only, and --inputContigSizes.
            (out_dir / "chrom-alignments").mkdir()
            (out_dir / "chrom-alignments" / "chr1.raw.vg").write_text("", encoding="utf-8")
            (out_dir / "chrom-alignments" / "chr1.hal").write_text("", encoding="utf-8")
            (out_dir / "chrom-minigraph").mkdir()
            (out_dir / "chrom-minigraph" / "chr1.sv.gfa.gz").write_text("", encoding="utf-8")
            (out_dir / "chrom-minigraph" / "chr1.sv.unzipped.gfa.gz").write_text("", encoding="utf-8")
            (out_dir / "graph.input-contig-sizes.tsv.gz").write_text("", encoding="utf-8")

            join_env = {**base_env, "RUN_MODE": "join"}
            res_j = subprocess.run(["bash", str(launcher), "Bovina"], env=join_env, capture_output=True, text=True, check=True)
            self.assertIn("RUN_MODE=join\n", res_j.stdout)
            self.assertIn(f"JOBSTORE={out_dir / 'jobstore_join'}\n", res_j.stdout)
            self.assertIn("cactus-graphmap-join", res_j.stdout)
            self.assertIn("chr1.raw.vg", res_j.stdout)
            self.assertIn("chr1.hal", res_j.stdout)
            self.assertIn("chr1.sv.gfa.gz", res_j.stdout)
            self.assertNotIn("unzipped.gfa.gz", res_j.stdout)
            self.assertIn("--inputContigSizes", res_j.stdout)
            self.assertIn("--gbz clip filter", res_j.stdout)
            self.assertNotIn("--mgCores", res_j.stdout)

    def test_restart_batch_id_collision_and_local_job_sacct_scoping(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            leader1 = t / "cactus_toil.101.err"
            leader1.write_text(
                "[2026-12-31T10:00:00+0100] [I] toil.leader: Issued job 'sanitize_fasta_header_batch' kind-sanitize/inst-a v1 with job batch system ID: 7 and disk: 10.0 Gi, memory: 4.0 Gi, cores: 1\n"
                "[2026-12-31T10:00:01+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job sanitize_fasta_header_batch with batch system ID 7 queued as job 900101\n"
                "[2026-12-31T10:02:00+0100] [I] toil.leader: Job ended: 'sanitize_fasta_header_batch' kind-sanitize/inst-a v1\n",
                encoding="utf-8",
            )
            leader2 = t / "cactus_toil.102.err"
            leader2.write_text(
                "[2027-01-01T10:00:00+0100] [I] toil.leader: Issued job 'path_coverage_job' kind-pathcov/inst-b v1 with job batch system ID: 7 and disk: 10.0 Gi, memory: 13.6 Gi, cores: 1\n"
                "[2027-01-01T10:00:01+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job path_coverage_job with batch system ID 7 queued as job 900102\n"
                "[2027-01-01T10:01:00+0100] [I] toil.leader: Job ended: 'path_coverage_job' kind-pathcov/inst-b v1\n"
                "[2027-01-01T10:02:00+0100] [I] toil.leader: Issued job 'clean_jobstore_files' kind-clean/inst-c v1 with job batch system ID: 8 and disk: 1.0 Gi, memory: 2.0 Gi, cores: 1\n"
                "[2027-01-01T10:02:02+0100] [I] toil.leader: Job ended: 'clean_jobstore_files' kind-clean/inst-c v1\n",
                encoding="utf-8",
            )
            cactus_log = t / "cactus_pangenome.log"
            cactus_log.write_text(
                '2027-01-01 10:02:01.000000: Successfully ran: "singularity exec -B /scratch/tmp.102.user/job:/mnt img.sif echo ok" in 1.0 seconds and 10.0 Mi memory\n',
                encoding="utf-8",
            )
            sacct_file = t / "sacct.parsable.tsv"
            sacct_file.write_text(
                "JobID|JobName|State|Submit|Start|ElapsedRaw|TotalCPU|ReqCPUS|ReqMem|MaxRSS\n"
                "102|cactus_pangenome|RUNNING|2027-01-01T09:59:00|2027-01-01T09:59:30|3600|00:10:00|16|4000Mc|\n"
                "900101|toil_job_7_sanitize_fasta_header_batch|COMPLETED|2026-12-31T10:00:01|2026-12-31T10:00:11|100|00:01:30|1|4096Mc|\n"
                "900102|toil_job_7_path_coverage_job|COMPLETED|2027-01-01T10:00:01|2027-01-01T10:00:06|50|00:00:45|1|13926Mc|\n",
                encoding="utf-8",
            )
            out_tsv, hot_tsv = t / "timings.tsv", t / "hotspots.tsv"
            subprocess.run(
                [
                    sys.executable, str(SCRIPTS_DIR / "cactus_benchmark_report.py"),
                    "--cactus-log", str(cactus_log),
                    "--leader-err", str(leader1),
                    "--leader-err", str(leader2),
                    "--sacct", str(sacct_file),
                    "-o", str(out_tsv),
                    "--hotspots", str(hot_tsv),
                ],
                check=True,
            )
            with out_tsv.open("r", encoding="utf-8") as fin:
                by_key = {(r["scope"], r["name"]): r for r in csv.DictReader(fin, delimiter="\t")}
            with hot_tsv.open("r", encoding="utf-8") as fin:
                hot_rows = list(csv.DictReader(fin, delimiter="\t"))

            # Both batch_id=7 jobs remain distinct with their own req_mem_gb and SLURM IDs.
            self.assertEqual(by_key[("task", "sanitize_fasta_header_batch")]["req_mem_gb"], "4.0")
            self.assertEqual(by_key[("task", "path_coverage_job")]["req_mem_gb"], "13.6")
            job_ids = {r["slurm_job_id"] for r in hot_rows if r["kind"] == "job"}
            self.assertIn("900101", job_ids)
            self.assertIn("900102", job_ids)
            # Head runner job 102 leaked via /scratch/tmp.102.user must NOT appear as a worker job row.
            self.assertNotIn("102", job_ids)

    def test_requested_walltime_eff_threads_job_target_and_plot_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            leader_err = t / "cactus_toil.201.err"
            leader_err.write_text(
                "[2026-12-31T15:31:00+0100] [I] toil.leader: Issued job 'minigraph_map_one' kind-map/inst-1 v1 with job batch system ID: 173 and disk: 41.2 Gi, memory: 209.2 Gi, cores: 6, accelerators: [], preemptible: False, walltime: 00-03:03:04\n"
                "[2026-12-31T15:31:02+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job minigraph_map_one with batch system ID 173 queued as job 27011666\n"
                "[2026-12-31T18:22:55+0100] [I] toil.leader: Job ended: 'minigraph_map_one' kind-map/inst-1 v1\n"
                "[2026-12-31T16:00:00+0100] [I] toil.leader: Issued job 'cactus_cons' kind-cons/inst-2 v1 with job batch system ID: 200 and disk: 50.0 Gi, memory: 600.0 Gi, cores: 32, accelerators: [], preemptible: False, walltime: 00-04:00:00\n"
                "[2026-12-31T16:00:02+0100] [I] toil.batchSystems.abstractGridEngineBatchSystem: Job cactus_cons with batch system ID 200 queued as job 27012000\n"
                "[2026-12-31T17:00:02+0100] [I] toil.leader: Job ended: 'cactus_cons' kind-cons/inst-2 v1\n",
                encoding="utf-8",
            )
            cactus_log = t / "cactus_pangenome.log"
            cactus_log.write_text(
                '2026-12-31 16:55:00.000000: Successfully ran: "singularity exec -B /scratch/tmp.27012000.user/job:/mnt img.sif cactus_consolidated --x chrX.vg" in 3000.0 seconds and 42.0 Gi memory\n',
                encoding="utf-8",
            )
            sacct_file = t / "sacct.parsable.tsv"
            sacct_file.write_text(
                "JobID|JobName|State|Submit|Start|Timelimit|ElapsedRaw|TotalCPU|ReqCPUS|ReqMem|MaxRSS\n"
                "27011666|toil_job_173_minigraph_map_one|COMPLETED|2026-12-31T15:31:02|2026-12-31T15:31:42|03:04:00|10000|15:00:00|6|35702Mc|\n"
                "27011666.batch|batch|COMPLETED|2026-12-31T15:31:42|2026-12-31T15:31:42||10000|15:00:00|6||59731876K\n"
                "27012000|toil_job_200_cactus_cons|COMPLETED|2026-12-31T16:00:02|2026-12-31T16:01:02|04:00:00|3600|08:00:00|32|19200Mc|\n"
                "27012000.batch|batch|COMPLETED|2026-12-31T16:01:02|2026-12-31T16:01:02||3600|08:00:00|32||61865984K\n",
                encoding="utf-8",
            )
            out_tsv, hot_tsv = t / "step_timings.tsv", t / "command_hotspots.tsv"
            subprocess.run(
                [
                    sys.executable, str(SCRIPTS_DIR / "cactus_benchmark_report.py"),
                    "--cactus-log", str(cactus_log),
                    "--leader-err", str(leader_err),
                    "--sacct", str(sacct_file),
                    "-o", str(out_tsv),
                    "--hotspots", str(hot_tsv),
                ],
                check=True,
            )
            with out_tsv.open("r", encoding="utf-8") as fin:
                by_key = {(r["scope"], r["name"]): r for r in csv.DictReader(fin, delimiter="\t")}
            with hot_tsv.open("r", encoding="utf-8") as fin:
                hot_rows = list(csv.DictReader(fin, delimiter="\t"))

            # Timelimit (03:04:00 = 11040.0s) overrides Toil's 00-03:03:04 (10984.0s).
            map_job = next(r for r in hot_rows if r["kind"] == "job" and r["slurm_job_id"] == "27011666")
            self.assertEqual(map_job["req_wall_sec"], "11040.0")
            self.assertEqual(map_job["eff_threads"], "5.4")
            self.assertEqual(map_job["wait_sec"], "40.0")
            self.assertEqual(by_key[("task", "minigraph_map_one")]["req_wall_sec"], "11040.0")
            self.assertEqual(by_key[("task", "minigraph_map_one")]["wall_eff_pct"], "90.6")

            # Chromosome target propagated from command onto cactus_cons job row.
            cons_job = next(r for r in hot_rows if r["kind"] == "job" and r["slurm_job_id"] == "27012000")
            self.assertEqual(cons_job["target"], "chrX")
            self.assertEqual(cons_job["eff_threads"], "8.0")
            self.assertEqual(cons_job["req_wall_sec"], "14400.0")

            # Pure-stdlib summary logic in plot_cactus_benchmark.py works without matplotlib.
            plot_spec = importlib.util.spec_from_file_location("plot_cactus_benchmark_test", str(SCRIPTS_DIR / "plot_cactus_benchmark.py"))
            assert plot_spec is not None and plot_spec.loader is not None
            plot_mod = importlib.util.module_from_spec(plot_spec)
            plot_spec.loader.exec_module(plot_mod)
            stages, tasks, hotspots = plot_mod.load_benchmark_tables(out_tsv, hot_tsv)
            summary = plot_mod.summarize_resource_efficiency(stages, tasks, hotspots)
            self.assertAlmostEqual(summary["total_cpu_alloc"], (6 * 10000 + 32 * 3600) / 3600.0, places=2)
            self.assertAlmostEqual(summary["total_cpu_used"], (15 * 3600 + 8 * 3600) / 3600.0, places=2)
            self.assertEqual(summary["n_slurm_jobs"], 2)
            plot_out = t / "plots"
            plot_mod.write_summary_artifacts(plot_out, summary, "TestGraph")
            self.assertTrue((plot_out / "resource_summary.tsv").exists())
            self.assertTrue((plot_out / "issue_summary.md").exists())
            self.assertIn("TestGraph", (plot_out / "issue_summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
