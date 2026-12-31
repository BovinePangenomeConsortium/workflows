#!/usr/bin/env python3
"""Unit tests for the minimal Cactus Toil launcher (GitHub tip) and weakspot telemetry report."""
from __future__ import annotations

import csv
import json
import os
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
        self.assertIn("#SBATCH --mem-per-cpu=4000", text)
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
                "TOIL_SLURM_ARGS": "-A myacct -p long",
                "DRY_RUN": "1",
            }
            res = subprocess.run(
                ["bash", str(launcher), "Bovina", "--consCores", "32"],
                env=env, capture_output=True, text=True, check=True,
            )
            self.assertIn("TOIL_SLURM_ARGS=-A myacct -p long -t 2880", res.stdout)
            self.assertIn("CACTUS_LOG_MEMORY=1", res.stdout)
            self.assertIn(f"PATH={cactus_root / 'bin'}:", res.stdout)
            self.assertIn("--binariesMode local", res.stdout)
            self.assertIn("--batchLogsDir", res.stdout)
            self.assertIn("--writeLogsGzip", res.stdout)
            self.assertIn("--maxLogFileSize 50000000", res.stdout)
            self.assertIn("--writeLogsFromAllJobs", res.stdout)
            self.assertIn("--slurmMemPerCpu", res.stdout)
            self.assertIn("--stats", res.stdout)
            self.assertIn("--realTimeLogging", res.stdout)
            self.assertIn("--consCores 32", res.stdout)
            self.assertNotIn("--hal", res.stdout)
            self.assertNotIn("--restart", res.stdout)

            root = ET.parse(out_dir / "cactus_config.xml").getroot()
            gm, gms = root.find(".//graphmap"), root.find(".//graphmap_split")
            assert gm is not None and gms is not None
            self.assertEqual(gm.attrib["minigraphSortInput"], "mash")
            self.assertEqual(gm.attrib["PAFDivergentStretchFilter"], "0")
            self.assertEqual(gm.attrib["collapse"], "none")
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
                        env={**env, "TOIL_SLURM_ARGS": existing},
                        capture_output=True, text=True, check=True,
                    )
                    self.assertIn(f"TOIL_SLURM_ARGS={existing}\n", res2.stdout)
                    self.assertNotIn("-t 2880", res2.stdout)
                    self.assertIn("--restart", res2.stdout)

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
                    "cactus_consolidated": {"total_number": 2, "total_time": 4200.0, "median_time": 600.0, "max_time": 3600.0, "total_clock": 33600.0, "total_wait": 300.0, "median_memory": 21474836480, "max_memory": 42949672960},
                    "vg_gbwt": {"total_number": 1, "total_time": 1200.0, "median_time": 1200.0, "max_time": 1200.0, "total_clock": 9600.0, "total_wait": 200.0, "median_memory": 17179869184, "max_memory": 34359738368},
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


if __name__ == "__main__":
    unittest.main()
