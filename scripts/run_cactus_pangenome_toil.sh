#!/usr/bin/env bash
#SBATCH --job-name=cactus_pangenome
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4000
#SBATCH --time=120:00:00
#SBATCH --output=analyses/cactus/logs/cactus_toil.%j.out
#SBATCH --error=analyses/cactus/logs/cactus_toil.%j.err
set -euo pipefail

# Usage: [CACTUS_ROOT=/path/to/cactus] [CACTUS_VENV=/path/to/activate] sbatch scripts/run_cactus_pangenome_toil.sh [GRAPH] [extra args...]
if [[ -z "${SCRIPT_DIR:-}" || ! -f "${SCRIPT_DIR}/cactus_benchmark_report.py" ]]; then
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi
if [[ ! -f "${SCRIPT_DIR}/cactus_benchmark_report.py" && -n "${WORKFLOW_ROOT:-}" && -f "${WORKFLOW_ROOT}/scripts/cactus_benchmark_report.py" ]]; then
  SCRIPT_DIR="${WORKFLOW_ROOT}/scripts"
fi
if [[ ! -f "${SCRIPT_DIR}/cactus_benchmark_report.py" && -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/scripts/cactus_benchmark_report.py" ]]; then
  SCRIPT_DIR="${SLURM_SUBMIT_DIR}/scripts"
fi
if [[ ! -f "${SCRIPT_DIR}/cactus_benchmark_report.py" && -n "${SLURM_JOB_ID:-}" ]] && command -v scontrol >/dev/null 2>&1; then
  _slurm_cmd="$(scontrol show job "${SLURM_JOB_ID}" 2>/dev/null | sed -n 's/^[[:space:]]*Command=\(.*\)$/\1/p' | head -n1)"
  _slurm_cmd="${_slurm_cmd%% *}"
  if [[ -n "${_slurm_cmd}" && -f "$(dirname "${_slurm_cmd}")/cactus_benchmark_report.py" ]]; then
    SCRIPT_DIR="$(dirname "${_slurm_cmd}")"
  fi
fi
GRAPH="Bovina"; if [[ $# -gt 0 && "$1" != -* ]]; then GRAPH="$1"; shift; fi
OUT_DIR="${OUT_DIR:-analyses/cactus/${GRAPH}}"
SEQFILE="${SEQFILE:-${OUT_DIR}/seqfile.tsv}"
if [[ -z "${REFERENCE:-}" && -f "${SEQFILE}" ]]; then
  REFERENCE="$(awk 'NF>=2 && $1 !~ /^#/ && $1 !~ /^\(/ {sub(/^\*/, "", $1); print $1; exit}' "${SEQFILE}")"
fi
REFERENCE="${REFERENCE:-ARS_UCD2.0}"
REF_CONTIGS="${REF_CONTIGS:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 X Y MT}"
MINIGRAPH_DIV="${MINIGRAPH_DIV:-0.10}"
MG_CORES="${MG_CORES:-16}"; CONS_CORES="${CONS_CORES:-32}"; INDEX_CORES="${INDEX_CORES:-32}"; MAP_CORES="${MAP_CORES:-}"
CACTUS_VENV="${CACTUS_VENV:-}"; CACTUS_ROOT="${CACTUS_ROOT:-}"; BASE_XML="${BASE_XML:-}"
MAX_LOG_BYTES="${MAX_LOG_BYTES:-50000000}"; WRITE_ALL_LOGS="${WRITE_ALL_LOGS:-1}"; DRY_RUN="${DRY_RUN:-0}"
export CACTUS_LOG_MEMORY="${CACTUS_LOG_MEMORY:-1}"

if [[ -z "${CACTUS_VENV}" && -z "${VIRTUAL_ENV:-}" && -f "${HOME:-}/.venvs/cactus/bin/activate" ]]; then CACTUS_VENV="${HOME}/.venvs/cactus/bin/activate"; fi
if [[ -d "${CACTUS_VENV}" ]]; then CACTUS_VENV="${CACTUS_VENV%/}/bin/activate"; fi
if [[ -n "${CACTUS_VENV}" ]]; then if [[ -f "${CACTUS_VENV}" ]]; then source "${CACTUS_VENV}"; elif [[ "${DRY_RUN}" -ne 1 ]]; then echo "ERROR: CACTUS_VENV not found: ${CACTUS_VENV}" >&2; exit 1; fi; fi
if [[ -n "${CACTUS_ROOT}" ]]; then
  if [[ -f "${CACTUS_ROOT}/cactus_env.sh" ]]; then source "${CACTUS_ROOT}/cactus_env.sh"; fi
  if [[ -d "${CACTUS_ROOT}/bin" ]]; then export PATH="${CACTUS_ROOT}/bin:${PATH}"; fi
  if [[ -z "${BASE_XML}" && -f "${CACTUS_ROOT}/src/cactus/cactus_progressive_config.xml" ]]; then BASE_XML="${CACTUS_ROOT}/src/cactus/cactus_progressive_config.xml"; fi
fi

if [[ "${CACTUS_IMAGE:-}" =~ ^(docker://)?(.+)/cactus:([^/:]+)$ ]]; then
  export CACTUS_DOCKER_ORG="${CACTUS_DOCKER_ORG:-${BASH_REMATCH[2]}}"
  export CACTUS_DOCKER_TAG="${CACTUS_DOCKER_TAG:-${BASH_REMATCH[3]}}"
fi
BATCH_SYSTEM="${BATCH_SYSTEM:-$(command -v sbatch >/dev/null 2>&1 && echo slurm || echo single_machine)}"
BINARIES_MODE="${BINARIES_MODE:-$([[ -n "${CACTUS_IMAGE:-}${CACTUS_DOCKER_ORG:-}${CACTUS_DOCKER_TAG:-}" ]] && echo singularity || echo local)}"
if [[ "${BINARIES_MODE}" == "singularity" ]]; then
  DEFAULT_SC="${OUT_DIR}/logs/singularity_cache"
  if [[ -n "${USER:-}" && -d "/cluster/scratch/${USER}" ]]; then DEFAULT_SC="/cluster/scratch/${USER}/singularity_cache"; fi
  export SINGULARITY_CACHEDIR="${SINGULARITY_CACHEDIR:-${DEFAULT_SC}}"
  export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-${SINGULARITY_CACHEDIR}}"
  mkdir -p "${SINGULARITY_CACHEDIR}"
fi
JOBSTORE="${JOBSTORE:-${OUT_DIR}/jobstore}"
if [[ "${BATCH_SYSTEM}" == "single_machine" || "${BATCH_SYSTEM}" == "singleMachine" ]]; then
  WORK_DIR="${WORK_DIR:-${TMPDIR:-/tmp}}"
else
  WORK_DIR="${WORK_DIR:-}"
fi
CONFIG_XML="${CONFIG_XML:-${OUT_DIR}/cactus_config.xml}"
LOG="${OUT_DIR}/logs/cactus_pangenome.log"; RAW_STATS="${OUT_DIR}/logs/toil_stats.raw.json"; PROVENANCE="${OUT_DIR}/logs/provenance.txt"
BATCH_LOGS="${OUT_DIR}/logs/toil_batch"; WORKER_LOGS="${OUT_DIR}/logs/worker_logs"
TIMINGS_TSV="${OUT_DIR}/logs/step_timings.tsv"; HOTSPOTS_TSV="${OUT_DIR}/logs/command_hotspots.tsv"
mkdir -p "${BATCH_LOGS}" "${WORKER_LOGS}"

if [[ "${DRY_RUN}" -ne 1 ]]; then
  if [[ "${BINARIES_MODE}" == "local" ]]; then
    missing=()
    for tool in cactus-pangenome cactus_consolidated minigraph hal2vg vg gfaffix; do
      if ! command -v "${tool}" >/dev/null 2>&1; then missing+=("${tool}"); fi
    done
    if [[ "${#missing[@]}" -gt 0 ]]; then
      echo "ERROR: Missing binaries for BINARIES_MODE=local: ${missing[*]}. Set CACTUS_ROOT=/path/to/cactus (after 'make -j && ./build-tools/downloadPangenomeTools') or CACTUS_VENV." >&2
      exit 1
    fi
  elif [[ "${BINARIES_MODE}" == "singularity" && -z "${CACTUS_IMAGE:-}${CACTUS_DOCKER_ORG:-}${CACTUS_DOCKER_TAG:-}" ]]; then
    python3 - <<'PY' >&2 || exit 1
import re, sys
try: from cactus.shared.version import cactus_commit
except Exception: sys.exit(0)
if cactus_commit and not re.match(r"^v?\d+\.\d+\.\d+$", str(cactus_commit)):
    sys.exit(f"ERROR: Quay does not publish images for master commit '{cactus_commit}'. Set CACTUS_IMAGE=ghcr.io/<org>/cactus:<tag> (or CACTUS_DOCKER_ORG + CACTUS_DOCKER_TAG) or BINARIES_MODE=local with CACTUS_ROOT.")
PY
  fi
fi

if [[ "${BATCH_SYSTEM}" == "slurm" ]]; then
  TOIL_ARGS="${TOIL_SLURM_ARGS:-}"
  if [[ -n "${SLURM_TIME_MIN:-}" && ! "${TOIL_ARGS}" =~ (^|[[:space:]])(-t|--time)([[:space:]=]|$) ]]; then TOIL_ARGS="${TOIL_ARGS:+${TOIL_ARGS} }-t ${SLURM_TIME_MIN}"; fi
  export TOIL_SLURM_ARGS="${TOIL_ARGS}"
fi

# Generate patched Cactus XML once if absent (forward-compatible with master).
if [[ ! -f "${CONFIG_XML}" ]]; then
  if [[ -n "${BASE_XML}" && -f "${BASE_XML}" ]] || python3 -c "import importlib.util,sys; sys.exit(0 if importlib.util.find_spec('cactus') else 1)" 2>/dev/null; then
    python3 - "${CONFIG_XML}" "${MINIGRAPH_DIV}" "${BASE_XML}" <<'PY'
import importlib.util, re, sys, xml.etree.ElementTree as ET
from pathlib import Path
out_xml, div, base_xml = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
src = Path(base_xml) if base_xml else Path(importlib.util.find_spec("cactus").origin).parent / "cactus_progressive_config.xml"
root = ET.fromstring(src.read_text(encoding="utf-8"))
gm = root.find(".//graphmap")
if gm is None: gm = ET.SubElement(root, "graphmap")
gms = root.find(".//graphmap_split")
if gms is None: gms = ET.SubElement(root, "graphmap_split")
def add_flags(attr, flags):
    toks = re.sub(r"(?:^|\s)-j\s*\S+", "", gm.attrib.get(attr, "")).split()
    return " ".join(toks + [f for f in flags if f not in toks] + ["-j", div])
gm.attrib.update({
    "dotHaplotypes": "0",
    "PAFDivergentStretchFilter": "0",
    "collapse": "0" if gm.attrib.get("collapse") == "0" else "none",
    "minigraphConstructOptions": add_flags("minigraphConstructOptions", ["--ggs-cnv", "--ggs-ends"]),
    "minigraphMapOptions": add_flags("minigraphMapOptions", ["--gc-rescue"]),
})
gms.attrib.update({"minQueryCoverageThresholds": "10000 100000 1000000", "minQueryCoverages": "0.80 0.70 0.60 0.55", "minQueryUniqueness": "2"})
ET.indent(root, space="  ")
out_xml.write_text(ET.tostring(root, encoding="unicode", xml_declaration=True) + "\n", encoding="utf-8")
PY
  elif [[ "${DRY_RUN}" -ne 1 ]]; then
    echo "ERROR: Set BASE_XML or CACTUS_ROOT (or run inside Cactus env) to create ${CONFIG_XML}." >&2; exit 1
  fi
fi

# shellcheck disable=SC2206
REF_ARR=(${REFERENCE}); CONTIG_ARR=(${REF_CONTIGS})
CMD=(
  cactus-pangenome "${JOBSTORE}" "${SEQFILE}"
  --outDir "${OUT_DIR}" --outName graph
  --reference "${REF_ARR[@]}" --refContigs "${CONTIG_ARR[@]}" --otherContig chrOther
  --mgSplit --clip 25000 --filter 2 --delFilter 10000000
  --unchopped-gfa full clip --gfa full clip --gbz full clip filter
  --haplo clip --giraffe filter --lrGiraffe filter --vcf clip --snarlStats --chrom-vg clip
  --configFile "${CONFIG_XML}" --batchSystem "${BATCH_SYSTEM}" --binariesMode "${BINARIES_MODE}"
  --batchLogsDir "${BATCH_LOGS}" --writeLogsGzip "${WORKER_LOGS}" --maxLogFileSize "${MAX_LOG_BYTES}"
  --cleanWorkDir onSuccess --stats --logInfo --logFile "${LOG}"
)
if [[ -n "${WORK_DIR}" ]]; then
  CMD+=(--workDir "${WORK_DIR}")
fi
HELP_TEXT=""
if command -v cactus-pangenome >/dev/null 2>&1; then
  HELP_TEXT="$(cactus-pangenome --help 2>&1 || true)"
fi
if [[ "${WRITE_ALL_LOGS}" -eq 1 ]]; then
  if [[ "${HELP_TEXT}" == *"--writeLogsFromAllJobs BOOL"* || "${HELP_TEXT}" == *"--writeLogsFromAllJobs="* ]]; then
    CMD+=(--writeLogsFromAllJobs True)
  elif [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--writeLogsFromAllJobs"* ]]; then
    CMD+=(--writeLogsFromAllJobs)
  fi
fi
if [[ "${BATCH_SYSTEM}" == "slurm" && "${TOIL_SLURM_MEM_PER_CPU:-1}" -eq 1 && " $* " != *" --slurmMemPerCpu "* ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--slurmMemPerCpu"* ]]; then
  CMD+=(--slurmMemPerCpu)
fi
if [[ "${BINARIES_MODE}" == "singularity" && -n "${CACTUS_IMAGE:-}" && -f "${CACTUS_IMAGE}" ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--containerImage"* ]]; then
  CMD+=(--containerImage "${CACTUS_IMAGE}")
fi
if [[ "${BATCH_SYSTEM}" != "single_machine" && "${BATCH_SYSTEM}" != "singleMachine" ]]; then
  if [[ " $* " != *" --mgCores "* && " $* " != *" --mgCores="* ]]; then CMD+=(--mgCores "${MG_CORES}"); fi
  if [[ " $* " != *" --consCores "* && " $* " != *" --consCores="* ]]; then CMD+=(--consCores "${CONS_CORES}"); fi
  if [[ " $* " != *" --indexCores "* && " $* " != *" --indexCores="* ]]; then CMD+=(--indexCores "${INDEX_CORES}"); fi
  if [[ -n "${MAP_CORES}" && " $* " != *" --mapCores "* && " $* " != *" --mapCores="* ]]; then CMD+=(--mapCores "${MAP_CORES}"); fi
fi
IS_RESTART=0
if [[ " $* " == *" --restart "* ]]; then
  IS_RESTART=1
elif [[ -e "${JOBSTORE}/rootJobStoreID" || -e "${JOBSTORE}/shared/rootJobStoreID" ]]; then
  CMD+=(--restart)
  IS_RESTART=1
fi
if [[ $# -gt 0 ]]; then CMD+=("$@"); fi

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "TOIL_SLURM_ARGS=${TOIL_SLURM_ARGS:-}"
  echo "CACTUS_LOG_MEMORY=${CACTUS_LOG_MEMORY}"
  echo "PATH=${PATH} LD_LIBRARY_PATH=${LD_LIBRARY_PATH:-}"
  if [[ "${BINARIES_MODE}" == "singularity" ]]; then printf 'CACTUS_DOCKER_ORG=%s\nCACTUS_DOCKER_TAG=%s\nSINGULARITY_CACHEDIR=%s\n' "${CACTUS_DOCKER_ORG:-}" "${CACTUS_DOCKER_TAG:-}" "${SINGULARITY_CACHEDIR:-}"; fi
  printf ' %q' "${CMD[@]}"; echo; exit 0
fi

{
  echo "start_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "host=$(hostname) slurm_job_id=${SLURM_JOB_ID:-local} binaries_mode=${BINARIES_MODE} cactus_log_memory=${CACTUS_LOG_MEMORY}"
  echo "toil_slurm_args=${TOIL_SLURM_ARGS:-}"
  if [[ "${BINARIES_MODE}" == "singularity" ]]; then printf 'CACTUS_DOCKER_ORG=%s\nCACTUS_DOCKER_TAG=%s\nSINGULARITY_CACHEDIR=%s\n' "${CACTUS_DOCKER_ORG:-}" "${CACTUS_DOCKER_TAG:-}" "${SINGULARITY_CACHEDIR:-}"; fi
  if [[ -n "${CACTUS_ROOT}" && -d "${CACTUS_ROOT}/.git" ]]; then echo "cactus_root_git=$(git -C "${CACTUS_ROOT}" rev-parse HEAD 2>/dev/null || echo unknown)"; fi
  python3 -c '
import importlib
for mod, attr in (("cactus", "__file__"), ("cactus.shared.version", "cactus_commit"), ("toil", "__version__"), ("toil", "__file__")):
    try: m = importlib.import_module(mod); print(f"{mod}.{attr}={getattr(m, attr, None)}")
    except Exception as e: print(f"{mod}.{attr}=UNAVAILABLE ({e})")
'
  for t in minigraph vg gfaffix abpoa; do
    if command -v "${t}" >/dev/null 2>&1; then
      ver="$("${t}" --version 2>&1 || "${t}" version 2>&1 || true)"
      echo "tool_${t}=${ver%%$'\n'*}"
    fi
  done
  printf 'cmd='; printf ' %q' "${CMD[@]}"; echo
} > "${PROVENANCE}.tmp.$$"
if [[ "${IS_RESTART}" -eq 1 && -f "${PROVENANCE}" ]]; then
  { echo "--- restart ---"; cat "${PROVENANCE}.tmp.$$"; } >> "${PROVENANCE}"
  rm -f "${PROVENANCE}.tmp.$$"
else
  mv -f "${PROVENANCE}.tmp.$$" "${PROVENANCE}"
fi

T0="$(python3 -c 'import time; print("%.3f" % time.time())')"
finalize() {
  local exit_rc=$?
  local wall="${WALL_SEC:-}"
  if [[ -z "${wall}" ]]; then
    wall="$(python3 -c 'import sys,time; print("%.3f" % max(0.0,time.time()-float(sys.argv[1])))' "${T0}")"
  fi
  if command -v toil >/dev/null 2>&1 && [[ -e "${JOBSTORE}" ]]; then
    toil stats "${JOBSTORE}" > "${OUT_DIR}/logs/toil_stats.txt" 2>/dev/null || true
    toil stats --raw "${JOBSTORE}" > "${RAW_STATS}" 2>/dev/null || true
  fi
  local report_args=(--toil-raw "${RAW_STATS}" --cactus-log "${LOG}" -o "${TIMINGS_TSV}" --hotspots "${HOTSPOTS_TSV}")
  if [[ "${IS_RESTART}" -eq 0 ]]; then
    report_args+=(--wall-sec "${wall}")
  fi
  local seen_ids="" _sid=""
  if [[ -f "${PROVENANCE}" ]]; then
    while IFS= read -r _sid; do
      if [[ -n "${_sid}" && "${_sid}" != "local" && " ${seen_ids} " != *" ${_sid} "* ]]; then
        seen_ids="${seen_ids:+${seen_ids} }${_sid}"
      fi
    done < <(sed -n 's/.*slurm_job_id=\([^[:space:]]*\).*/\1/p' "${PROVENANCE}")
  fi
  if [[ -n "${SLURM_JOB_ID:-}" && " ${seen_ids} " != *" ${SLURM_JOB_ID} "* ]]; then
    seen_ids="${seen_ids:+${seen_ids} }${SLURM_JOB_ID}"
  fi
  for _sid in ${seen_ids}; do
    if [[ -f "analyses/cactus/logs/cactus_toil.${_sid}.err" ]]; then
      report_args+=(--leader-err "analyses/cactus/logs/cactus_toil.${_sid}.err")
    fi
  done
  if [[ "${BATCH_SYSTEM}" == "slurm" ]] && command -v sacct >/dev/null 2>&1; then
    report_args+=(--sacct auto --sacct-out "${OUT_DIR}/logs/sacct.parsable.tsv")
  fi
  python3 "${SCRIPT_DIR}/cactus_benchmark_report.py" "${report_args[@]}" || true
  if [[ "${exit_rc}" -ne 0 ]]; then echo "cactus-pangenome failed (exit ${exit_rc}); jobStore retained at ${JOBSTORE}." >&2
  elif [[ "${KEEP_JOBSTORE:-0}" -eq 0 && -e "${JOBSTORE}" ]]; then toil clean "${JOBSTORE}" >/dev/null 2>&1 || rm -rf "${JOBSTORE}"; fi
}
trap finalize EXIT
if [[ "${BATCH_SYSTEM}" == "slurm" && -z "${WORK_DIR}" ]]; then
  unset TMPDIR
fi
"${CMD[@]}"
