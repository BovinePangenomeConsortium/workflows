#!/usr/bin/env bash
#SBATCH --job-name=cactus_pangenome
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=4000
#SBATCH --tmp=128000
#SBATCH --time=120:00:00
#SBATCH --open-mode=append
#SBATCH --output=analyses/cactus/logs/cactus_toil.%j.out
#SBATCH --error=analyses/cactus/logs/cactus_toil.%j.err
set -euo pipefail

# Usage: [RUN_MODE=all|align|join] [CACTUS_IMAGE=/path/to.sif] [SLURM_ACCOUNT=acct] sbatch scripts/run_cactus_pangenome_toil.sh [GRAPH] [extra args...]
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
RUN_MODE="${RUN_MODE:-all}"
case "${RUN_MODE}" in
  all|align|join) ;;
  *) echo "ERROR: Invalid RUN_MODE='${RUN_MODE}' (expected all, align, or join)." >&2; exit 1 ;;
esac

if [[ "${RUN_MODE}" == "join" ]]; then
  JOBSTORE="${JOBSTORE:-${OUT_DIR}/jobstore_join}"
  LOG="${OUT_DIR}/logs/cactus_join.log"
  RAW_STATS="${OUT_DIR}/logs/toil_stats.join.raw.json"
  STATS_TXT="${OUT_DIR}/logs/toil_stats.join.txt"
  PROVENANCE="${OUT_DIR}/logs/provenance.join.txt"
  TIMINGS_TSV="${OUT_DIR}/logs/step_timings.join.tsv"
  HOTSPOTS_TSV="${OUT_DIR}/logs/command_hotspots.join.tsv"
  SACCT_OUT="${OUT_DIR}/logs/sacct.join.parsable.tsv"
  RUN_ENV="${OUT_DIR}/logs/run.join.env"
else
  JOBSTORE="${JOBSTORE:-${OUT_DIR}/jobstore}"
  LOG="${OUT_DIR}/logs/cactus_pangenome.log"
  RAW_STATS="${OUT_DIR}/logs/toil_stats.raw.json"
  STATS_TXT="${OUT_DIR}/logs/toil_stats.txt"
  PROVENANCE="${OUT_DIR}/logs/provenance.txt"
  TIMINGS_TSV="${OUT_DIR}/logs/step_timings.tsv"
  HOTSPOTS_TSV="${OUT_DIR}/logs/command_hotspots.tsv"
  SACCT_OUT="${OUT_DIR}/logs/sacct.parsable.tsv"
  RUN_ENV="${OUT_DIR}/logs/run.env"
fi

IS_RESTART=0
if [[ " $* " == *" --restart "* || -e "${JOBSTORE}/rootJobStoreID" || -e "${JOBSTORE}/shared/rootJobStoreID" ]]; then
  IS_RESTART=1
fi

# On restart, restore frozen run parameters for variables not explicitly overridden by the caller.
if [[ "${IS_RESTART}" -eq 1 && -f "${RUN_ENV}" ]]; then
  while IFS= read -r _line || [[ -n "${_line}" ]]; do
    [[ -z "${_line}" || "${_line}" == \#* || "${_line}" != *=* ]] && continue
    _key="${_line%%=*}"
    _val="${_line#*=}"
    case "${_key}" in
      REFERENCE|REF_CONTIGS|CACTUS_IMAGE|CACTUS_VENV|CACTUS_ROOT|BINARIES_MODE|\
      MG_CORES|CONS_CORES|INDEX_CORES|MAP_CORES|MAP_BATCH_CORES|\
      MG_MEMORY|CONS_MEMORY|INDEX_MEMORY|MAX_MEMORY|MAX_JOBS|\
      SLURM_ACCOUNT|SLURM_TIME_BUCKETS|KEEP_JOBSTORE)
        if eval "[[ -z \"\${${_key}+x}\" ]]"; then
          eval "${_key}=${_val}"
        fi
        ;;
    esac
  done < "${RUN_ENV}"
fi

SEQFILE="${SEQFILE:-${OUT_DIR}/seqfile.tsv}"
SEQFILE_INPUT="${SEQFILE_INPUT:-${OUT_DIR}/seqfile.input.tsv}"
DRY_RUN="${DRY_RUN:-0}"
if [[ "${RUN_MODE}" != "join" && "${DRY_RUN}" -eq 0 && "${IS_RESTART}" -eq 0 && -f "${SEQFILE}" ]]; then
  mkdir -p "${OUT_DIR}"
  if [[ ! -f "${SEQFILE_INPUT}" ]] || ! grep -q '^_MINIGRAPH_[[:space:]]' "${SEQFILE}"; then
    cp -f "${SEQFILE}" "${SEQFILE_INPUT}"
  fi
fi
SEQFILE_SOURCE="${SEQFILE}"
if [[ -f "${SEQFILE_INPUT}" ]]; then
  SEQFILE_SOURCE="${SEQFILE_INPUT}"
fi

if [[ -z "${REFERENCE:-}" && -f "${SEQFILE_SOURCE}" ]]; then
  REFERENCE="$(awk 'NF>=2 && $1 !~ /^#/ && $1 !~ /^\(/ {sub(/^\*/, "", $1); if ($1 != "_MINIGRAPH_") {print $1; exit}}' "${SEQFILE_SOURCE}")"
fi
REFERENCE="${REFERENCE:-ARS_UCD2.0}"
REF_CONTIGS="${REF_CONTIGS:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 X Y MT}"
MINIGRAPH_DIV="${MINIGRAPH_DIV:-0.10}"

MG_CORES="${MG_CORES:-16}"
CONS_CORES="${CONS_CORES:-16}"
INDEX_CORES="${INDEX_CORES:-16}"
MAP_CORES="${MAP_CORES:-12}"
MAP_BATCH_CORES="${MAP_BATCH_CORES:-16}"
CONS_MEM_COEFF_GB="${CONS_MEM_COEFF_GB:-45}"
MG_MEMORY="${MG_MEMORY:-120Gi}"
CONS_MEMORY="${CONS_MEMORY:-}"

case "${GRAPH}" in
  Bovina*|Bovinae*|All*)
    _default_max_mem="450Gi"; _default_index_mem="350Gi"; _default_keep_js="1" ;;
  *)
    _default_max_mem="235Gi"; _default_index_mem=""; _default_keep_js="0" ;;
esac
if [[ -z "${MAX_MEMORY+x}" ]]; then MAX_MEMORY="${_default_max_mem}"; fi
if [[ -z "${INDEX_MEMORY+x}" ]]; then INDEX_MEMORY="${_default_index_mem}"; fi
if [[ -z "${KEEP_JOBSTORE+x}" ]]; then KEEP_JOBSTORE="${_default_keep_js}"; fi
for _mv in MG_MEMORY CONS_MEMORY INDEX_MEMORY MAX_MEMORY; do
  eval "_mval=\"\${${_mv}}\""
  case "${_mval}" in
    none|None|NONE|0) eval "${_mv}=\"\"" ;;
  esac
done

MAX_JOBS="${MAX_JOBS:-180}"
MAX_WALLTIME="${MAX_WALLTIME:-432000}"
SLURM_ACCOUNT="${SLURM_ACCOUNT:-}"
SLURM_TIME_BUCKETS="${SLURM_TIME_BUCKETS:-4h,24h,120h}"
TOIL_SLURM_ALLOCATE_SCRATCH="${TOIL_SLURM_ALLOCATE_SCRATCH:-1}"
SLURM_MAX_SCRATCH="${SLURM_MAX_SCRATCH:-800Gi}"
TOIL_SLURM_LOCAL_SMALL_JOBS="${TOIL_SLURM_LOCAL_SMALL_JOBS:-1}"
MAX_LOCAL_JOBS="${MAX_LOCAL_JOBS:-14}"
LOCAL_JOB_MAX_CORES="${LOCAL_JOB_MAX_CORES:-1}"
LOCAL_JOB_MAX_MEM="${LOCAL_JOB_MAX_MEM:-4Gi}"
LOCAL_JOB_MAX_DISK="${LOCAL_JOB_MAX_DISK:-20Gi}"
LOCAL_JOB_MAX_WALLTIME="${LOCAL_JOB_MAX_WALLTIME:-1h}"
LOCAL_MAX_BACKLOG="${LOCAL_MAX_BACKLOG:-56}"

CACTUS_VENV="${CACTUS_VENV:-}"; CACTUS_ROOT="${CACTUS_ROOT:-}"; BASE_XML="${BASE_XML:-}"
MAX_LOG_BYTES="${MAX_LOG_BYTES:-50000000}"; WRITE_ALL_LOGS="${WRITE_ALL_LOGS:-1}"
export CACTUS_LOG_MEMORY="${CACTUS_LOG_MEMORY:-1}"

UNCHOPPED_GFA_TYPES="${UNCHOPPED_GFA_TYPES:-full clip}"
GFA_TYPES="${GFA_TYPES:-}"
GBZ_TYPES="${GBZ_TYPES:-clip filter}"
HAPLO_TYPES="${HAPLO_TYPES:-clip}"
GIRAFFE_TYPES="${GIRAFFE_TYPES:-filter}"
LR_GIRAFFE_TYPES="${LR_GIRAFFE_TYPES:-filter}"
VCF_TYPES="${VCF_TYPES:-clip}"
CHROM_VG_TYPES="${CHROM_VG_TYPES:-clip}"
SNARL_STATS="${SNARL_STATS:-1}"
SKIP_HAL_IN_JOIN="${SKIP_HAL_IN_JOIN:-0}"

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
PREFLIGHT_QC="${PREFLIGHT_QC:-$([[ "${BATCH_SYSTEM}" == "slurm" && "${RUN_MODE}" != "join" ]] && echo 1 || echo 0)}"
if [[ "${BINARIES_MODE}" == "singularity" ]]; then
  if [[ -n "${CACTUS_IMAGE:-}" && -f "${CACTUS_IMAGE}" ]]; then
    if [[ -n "${TMPDIR:-}" && ( "${DRY_RUN}" -eq 1 || ( -d "${TMPDIR}" && -w "${TMPDIR}" ) ) ]]; then
      DEFAULT_SC="${TMPDIR%/}/singularity_cache"
    else
      DEFAULT_SC="${OUT_DIR}/logs/singularity_cache"
    fi
  elif [[ -n "${USER:-}" && -d "/cluster/scratch/${USER}" ]]; then
    DEFAULT_SC="/cluster/scratch/${USER}/singularity_cache"
  else
    DEFAULT_SC="${OUT_DIR}/logs/singularity_cache"
  fi
  export SINGULARITY_CACHEDIR="${SINGULARITY_CACHEDIR:-${DEFAULT_SC}}"
  export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-${SINGULARITY_CACHEDIR}}"
  if [[ "${DRY_RUN}" -ne 1 ]]; then
    mkdir -p "${SINGULARITY_CACHEDIR}"
  fi
fi

if [[ "${BATCH_SYSTEM}" == "single_machine" || "${BATCH_SYSTEM}" == "singleMachine" ]]; then
  WORK_DIR="${WORK_DIR:-${TMPDIR:-/tmp}}"
else
  WORK_DIR="${WORK_DIR:-}"
fi
CONFIG_XML="${CONFIG_XML:-${OUT_DIR}/cactus_config.xml}"
BATCH_LOGS="${OUT_DIR}/logs/toil_batch"; WORKER_LOGS="${OUT_DIR}/logs/worker_logs"
mkdir -p "${BATCH_LOGS}" "${WORKER_LOGS}"

HELP_BIN="cactus-pangenome"
if [[ "${RUN_MODE}" == "join" ]]; then HELP_BIN="cactus-graphmap-join"; fi

if [[ "${DRY_RUN}" -ne 1 ]]; then
  if [[ "${BINARIES_MODE}" == "local" ]]; then
    missing=()
    for tool in "${HELP_BIN}" cactus_consolidated minigraph hal2vg vg gfaffix; do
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
  if [[ -n "${SLURM_ACCOUNT}" && ! "${TOIL_ARGS}" =~ (^|[[:space:]])(-A|--account)([[:space:]=]|$) ]]; then
    TOIL_ARGS="${TOIL_ARGS:+${TOIL_ARGS} }-A ${SLURM_ACCOUNT}"
  fi
  if [[ -n "${SLURM_TIME_MIN:-}" && ! "${TOIL_ARGS}" =~ (^|[[:space:]])(-t|--time)([[:space:]=]|$) ]]; then
    TOIL_ARGS="${TOIL_ARGS:+${TOIL_ARGS} }-t ${SLURM_TIME_MIN}"
  fi
  export TOIL_SLURM_ARGS="${TOIL_ARGS}"
fi

# Generate patched Cactus XML once if absent (forward-compatible with master).
if [[ ! -f "${CONFIG_XML}" ]]; then
  if [[ -n "${BASE_XML}" && -f "${BASE_XML}" ]] || python3 -c "import importlib.util,sys; sys.exit(0 if importlib.util.find_spec('cactus') else 1)" 2>/dev/null; then
    python3 - "${CONFIG_XML}" "${MINIGRAPH_DIV}" "${BASE_XML}" "${MAP_BATCH_CORES}" "${CONS_MEM_COEFF_GB}" <<'PY'
import importlib.util, re, sys, xml.etree.ElementTree as ET
from pathlib import Path
out_xml, div, base_xml, map_batch_cores, cons_mem_coeff = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
src = Path(base_xml) if base_xml else Path(importlib.util.find_spec("cactus").origin).parent / "cactus_progressive_config.xml"
root = ET.fromstring(src.read_text(encoding="utf-8"))
gm = root.find(".//graphmap")
if gm is None: gm = ET.SubElement(root, "graphmap")
gms = root.find(".//graphmap_split")
if gms is None: gms = ET.SubElement(root, "graphmap_split")
cons = root.find(".//consolidated")
if cons is None: cons = ET.SubElement(root, "consolidated")
def add_flags(attr, flags):
    toks = re.sub(r"(?:^|\s)-j\s*\S+", "", gm.attrib.get(attr, "")).split()
    return " ".join(toks + [f for f in flags if f not in toks] + ["-j", div])
gm.attrib.update({
    "dotHaplotypes": "0",
    "PAFDivergentStretchFilter": "0",
    "collapse": "0" if gm.attrib.get("collapse") == "0" else "none",
    "minigraphMapBatchCores": map_batch_cores,
    "minigraphConstructOptions": add_flags("minigraphConstructOptions", ["--ggs-cnv", "--ggs-ends"]),
    "minigraphMapOptions": add_flags("minigraphMapOptions", ["--gc-rescue"]),
})
gms.attrib.update({"minQueryCoverageThresholds": "10000 100000 1000000", "minQueryCoverages": "0.80 0.70 0.60 0.55", "minQueryUniqueness": "2"})
cons.attrib["memory_coefficient_gb"] = cons_mem_coeff
ET.indent(root, space="  ")
out_xml.write_text(ET.tostring(root, encoding="unicode", xml_declaration=True) + "\n", encoding="utf-8")
PY
  elif [[ "${DRY_RUN}" -ne 1 ]]; then
    echo "ERROR: Set BASE_XML or CACTUS_ROOT (or run inside Cactus env) to create ${CONFIG_XML}." >&2; exit 1
  fi
fi

# shellcheck disable=SC2206
REF_ARR=(${REFERENCE}); CONTIG_ARR=(${REF_CONTIGS})
# shellcheck disable=SC2206
UGFA_ARR=(${UNCHOPPED_GFA_TYPES}); GFA_ARR=(${GFA_TYPES}); GBZ_ARR=(${GBZ_TYPES})
# shellcheck disable=SC2206
HAPLO_ARR=(${HAPLO_TYPES}); GIR_ARR=(${GIRAFFE_TYPES}); LRGIR_ARR=(${LR_GIRAFFE_TYPES})
# shellcheck disable=SC2206
VCF_ARR=(${VCF_TYPES}); CHROM_VG_ARR=(${CHROM_VG_TYPES})

append_stage06_outputs() {
  if [[ "${#UGFA_ARR[@]}" -gt 0 ]]; then CMD+=(--unchopped-gfa "${UGFA_ARR[@]}"); fi
  if [[ "${#GFA_ARR[@]}" -gt 0 ]]; then CMD+=(--gfa "${GFA_ARR[@]}"); fi
  if [[ "${#GBZ_ARR[@]}" -gt 0 ]]; then CMD+=(--gbz "${GBZ_ARR[@]}"); fi
  if [[ "${#HAPLO_ARR[@]}" -gt 0 ]]; then CMD+=(--haplo "${HAPLO_ARR[@]}"); fi
  if [[ "${#GIR_ARR[@]}" -gt 0 ]]; then CMD+=(--giraffe "${GIR_ARR[@]}"); fi
  if [[ "${#LRGIR_ARR[@]}" -gt 0 ]]; then CMD+=(--lrGiraffe "${LRGIR_ARR[@]}"); fi
  if [[ "${#VCF_ARR[@]}" -gt 0 ]]; then CMD+=(--vcf "${VCF_ARR[@]}"); fi
  if [[ "${SNARL_STATS}" -eq 1 ]]; then CMD+=(--snarlStats); fi
  if [[ "${#CHROM_VG_ARR[@]}" -gt 0 ]]; then CMD+=(--chrom-vg "${CHROM_VG_ARR[@]}"); fi
}

if [[ "${RUN_MODE}" == "join" ]]; then
  VG_FILES=()
  for _f in "${OUT_DIR}/chrom-alignments"/*.raw.vg; do
    if [[ -f "${_f}" ]]; then VG_FILES+=("${_f}"); fi
  done
  if [[ "${#VG_FILES[@]}" -eq 0 ]]; then
    for _f in "${OUT_DIR}/chrom-alignments"/*.vg; do
      if [[ -f "${_f}" ]]; then VG_FILES+=("${_f}"); fi
    done
  fi
  if [[ "${#VG_FILES[@]}" -eq 0 ]]; then
    echo "ERROR: RUN_MODE=join found no chromosome .vg files under ${OUT_DIR}/chrom-alignments/" >&2
    exit 1
  fi
  CMD=(cactus-graphmap-join "${JOBSTORE}" --vg "${VG_FILES[@]}")
  if [[ "${SKIP_HAL_IN_JOIN}" -ne 1 ]]; then
    HAL_FILES=()
    for _f in "${OUT_DIR}/chrom-alignments"/*.hal; do
      if [[ -f "${_f}" ]]; then HAL_FILES+=("${_f}"); fi
    done
    if [[ "${#HAL_FILES[@]}" -gt 0 ]]; then CMD+=(--hal "${HAL_FILES[@]}"); fi
  fi
  SV_GFA_FILES=()
  for _f in "${OUT_DIR}/chrom-minigraph"/*.sv.gfa.gz; do
    if [[ -f "${_f}" && "${_f}" != *.unzipped.gfa.gz ]]; then SV_GFA_FILES+=("${_f}"); fi
  done
  if [[ "${#SV_GFA_FILES[@]}" -gt 0 ]]; then CMD+=(--sv-gfa "${SV_GFA_FILES[@]}"); fi
  if [[ -f "${OUT_DIR}/graph.input-contig-sizes.tsv.gz" ]]; then
    CMD+=(--inputContigSizes "${OUT_DIR}/graph.input-contig-sizes.tsv.gz")
  fi
  CMD+=(--outDir "${OUT_DIR}" --outName graph --reference "${REF_ARR[@]}" --clip 25000 --filter 2)
  append_stage06_outputs
else
  CMD=(
    cactus-pangenome "${JOBSTORE}" "${SEQFILE}"
    --outDir "${OUT_DIR}" --outName graph
    --reference "${REF_ARR[@]}" --refContigs "${CONTIG_ARR[@]}" --otherContig chrOther
    --mgSplit --delFilter 10000000
  )
  if [[ "${RUN_MODE}" == "align" ]]; then
    CMD+=(--clip 0 --filter 0 --unchopped-gfa full)
  else
    CMD+=(--clip 25000 --filter 2)
    append_stage06_outputs
  fi
fi

CMD+=(
  --configFile "${CONFIG_XML}" --batchSystem "${BATCH_SYSTEM}" --binariesMode "${BINARIES_MODE}"
  --batchLogsDir "${BATCH_LOGS}" --writeLogsGzip "${WORKER_LOGS}" --maxLogFileSize "${MAX_LOG_BYTES}"
  --cleanWorkDir onSuccess --stats --logInfo --logFile "${LOG}"
)
if [[ -n "${WORK_DIR}" ]]; then
  CMD+=(--workDir "${WORK_DIR}")
fi

HELP_TEXT=""
if command -v "${HELP_BIN}" >/dev/null 2>&1; then
  HELP_TEXT="$("${HELP_BIN}" --help 2>&1 || true)"
fi
if [[ "${WRITE_ALL_LOGS}" -eq 1 ]]; then
  if [[ "${HELP_TEXT}" == *"--writeLogsFromAllJobs BOOL"* || "${HELP_TEXT}" == *"--writeLogsFromAllJobs="* ]]; then
    CMD+=(--writeLogsFromAllJobs True)
  elif [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--writeLogsFromAllJobs"* ]]; then
    CMD+=(--writeLogsFromAllJobs)
  fi
fi
if [[ "${BINARIES_MODE}" == "singularity" && -n "${CACTUS_IMAGE:-}" && -f "${CACTUS_IMAGE}" ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--containerImage"* ]]; then
  CMD+=(--containerImage "${CACTUS_IMAGE}")
fi

if [[ "${BATCH_SYSTEM}" != "single_machine" && "${BATCH_SYSTEM}" != "singleMachine" ]]; then
  if [[ "${RUN_MODE}" != "join" ]]; then
    if [[ " $* " != *" --mgCores "* && " $* " != *" --mgCores="* ]]; then CMD+=(--mgCores "${MG_CORES}"); fi
    if [[ " $* " != *" --consCores "* && " $* " != *" --consCores="* ]]; then CMD+=(--consCores "${CONS_CORES}"); fi
    if [[ -n "${MAP_CORES}" && " $* " != *" --mapCores "* && " $* " != *" --mapCores="* ]]; then CMD+=(--mapCores "${MAP_CORES}"); fi
    if [[ -n "${MG_MEMORY}" && " $* " != *" --mgMemory "* && " $* " != *" --mgMemory="* ]]; then CMD+=(--mgMemory "${MG_MEMORY}"); fi
    if [[ -n "${CONS_MEMORY}" && " $* " != *" --consMemory "* && " $* " != *" --consMemory="* ]]; then CMD+=(--consMemory "${CONS_MEMORY}"); fi
  fi
  if [[ " $* " != *" --indexCores "* && " $* " != *" --indexCores="* ]]; then CMD+=(--indexCores "${INDEX_CORES}"); fi
  if [[ -n "${INDEX_MEMORY}" && " $* " != *" --indexMemory "* && " $* " != *" --indexMemory="* ]]; then CMD+=(--indexMemory "${INDEX_MEMORY}"); fi
  if [[ -n "${MAX_MEMORY}" && " $* " != *" --maxMemory "* && " $* " != *" --maxMemory="* ]]; then CMD+=(--maxMemory "${MAX_MEMORY}"); fi
  if [[ -n "${MAX_JOBS}" && " $* " != *" --maxJobs "* && " $* " != *" --maxJobs="* ]]; then CMD+=(--maxJobs "${MAX_JOBS}"); fi
  if [[ -n "${MAX_WALLTIME}" && " $* " != *" --maxWalltime "* && " $* " != *" --maxWalltime="* ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--maxWalltime"* ]]; then
    CMD+=(--maxWalltime "${MAX_WALLTIME}")
  fi
fi

if [[ "${BATCH_SYSTEM}" == "slurm" ]]; then
  if [[ "${TOIL_SLURM_MEM_PER_CPU:-1}" -eq 1 && " $* " != *" --slurmMemPerCpu "* ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--slurmMemPerCpu"* ]]; then
    CMD+=(--slurmMemPerCpu)
  fi
  if [[ -n "${SLURM_TIME_BUCKETS}" && " $* " != *" --slurmTimeBuckets "* && " $* " != *" --slurmTimeBuckets="* ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--slurmTimeBuckets"* ]]; then
    CMD+=(--slurmTimeBuckets "${SLURM_TIME_BUCKETS}")
  fi
  if [[ "${TOIL_SLURM_ALLOCATE_SCRATCH}" -eq 1 && " $* " != *" --slurmAllocateScratch "* ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--slurmAllocateScratch"* ]]; then
    CMD+=(--slurmAllocateScratch True)
    if [[ -n "${SLURM_MAX_SCRATCH}" && " $* " != *" --slurmMaxScratch "* && " $* " != *" --slurmMaxScratch="* ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--slurmMaxScratch"* ]]; then
      CMD+=(--slurmMaxScratch "${SLURM_MAX_SCRATCH}")
    fi
  fi
  if [[ "${TOIL_SLURM_LOCAL_SMALL_JOBS}" -eq 1 && " $* " != *" --slurmLocalSmallJobs "* ]] && [[ -z "${HELP_TEXT}" || "${HELP_TEXT}" == *"--slurmLocalSmallJobs"* ]]; then
    CMD+=(--slurmLocalSmallJobs True)
    if [[ -n "${MAX_LOCAL_JOBS}" && " $* " != *" --maxLocalJobs "* && " $* " != *" --maxLocalJobs="* ]]; then CMD+=(--maxLocalJobs "${MAX_LOCAL_JOBS}"); fi
    if [[ -n "${LOCAL_JOB_MAX_CORES}" && " $* " != *" --slurmLocalJobMaxCores "* ]]; then CMD+=(--slurmLocalJobMaxCores "${LOCAL_JOB_MAX_CORES}"); fi
    if [[ -n "${LOCAL_JOB_MAX_MEM}" && " $* " != *" --slurmLocalJobMaxMem "* ]]; then CMD+=(--slurmLocalJobMaxMem "${LOCAL_JOB_MAX_MEM}"); fi
    if [[ -n "${LOCAL_JOB_MAX_DISK}" && " $* " != *" --slurmLocalJobMaxDisk "* ]]; then CMD+=(--slurmLocalJobMaxDisk "${LOCAL_JOB_MAX_DISK}"); fi
    if [[ -n "${LOCAL_JOB_MAX_WALLTIME}" && " $* " != *" --slurmLocalJobMaxWalltime "* ]]; then CMD+=(--slurmLocalJobMaxWalltime "${LOCAL_JOB_MAX_WALLTIME}"); fi
    if [[ -n "${LOCAL_MAX_BACKLOG}" && " $* " != *" --slurmLocalMaxBacklog "* ]]; then CMD+=(--slurmLocalMaxBacklog "${LOCAL_MAX_BACKLOG}"); fi
  fi
fi

if [[ "${IS_RESTART}" -eq 1 && " $* " != *" --restart "* ]]; then
  CMD+=(--restart)
fi
if [[ $# -gt 0 ]]; then CMD+=("$@"); fi

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "RUN_MODE=${RUN_MODE}"
  echo "JOBSTORE=${JOBSTORE}"
  echo "KEEP_JOBSTORE=${KEEP_JOBSTORE}"
  echo "TOIL_SLURM_ARGS=${TOIL_SLURM_ARGS:-}"
  echo "CACTUS_LOG_MEMORY=${CACTUS_LOG_MEMORY}"
  echo "PATH=${PATH} LD_LIBRARY_PATH=${LD_LIBRARY_PATH:-}"
  if [[ "${BINARIES_MODE}" == "singularity" ]]; then printf 'CACTUS_DOCKER_ORG=%s\nCACTUS_DOCKER_TAG=%s\nSINGULARITY_CACHEDIR=%s\n' "${CACTUS_DOCKER_ORG:-}" "${CACTUS_DOCKER_TAG:-}" "${SINGULARITY_CACHEDIR:-}"; fi
  printf ' %q' "${CMD[@]}"; echo; exit 0
fi

# Freeze run parameters on initial start so later restarts are self-contained.
if [[ "${IS_RESTART}" -eq 0 ]]; then
  {
    for _k in REFERENCE REF_CONTIGS CACTUS_IMAGE CACTUS_VENV CACTUS_ROOT BINARIES_MODE \
              MG_CORES CONS_CORES INDEX_CORES MAP_CORES MAP_BATCH_CORES \
              MG_MEMORY CONS_MEMORY INDEX_MEMORY MAX_MEMORY MAX_JOBS \
              SLURM_ACCOUNT SLURM_TIME_BUCKETS KEEP_JOBSTORE; do
      eval "printf '%s=%q\n' \"\${_k}\" \"\${${_k}:-}\""
    done
  } > "${RUN_ENV}"
fi

# Pre-flight QC gate on initial start (skipped for RUN_MODE=join and --restart).
if [[ "${RUN_MODE}" != "join" && "${IS_RESTART}" -eq 0 && "${PREFLIGHT_QC}" -eq 1 && -f "${SCRIPT_DIR}/cactus_preflight_qc.py" ]]; then
  python3 "${SCRIPT_DIR}/cactus_preflight_qc.py" "${SEQFILE_SOURCE}" \
    --reference "${REF_ARR[@]}" --ref-contigs "${CONTIG_ARR[@]}" \
    --out "${OUT_DIR}/preflight_qc.tsv"
fi

{
  echo "start_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "host=$(hostname) slurm_job_id=${SLURM_JOB_ID:-local} run_mode=${RUN_MODE} binaries_mode=${BINARIES_MODE} cactus_log_memory=${CACTUS_LOG_MEMORY}"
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
    toil stats "${JOBSTORE}" > "${STATS_TXT}" 2>/dev/null || true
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
    report_args+=(--sacct auto --sacct-out "${SACCT_OUT}")
  fi
  python3 "${SCRIPT_DIR}/cactus_benchmark_report.py" "${report_args[@]}" || true
  if [[ -f "${SCRIPT_DIR}/plot_cactus_benchmark.py" ]] && python3 -c "import matplotlib" >/dev/null 2>&1; then
    python3 "${SCRIPT_DIR}/plot_cactus_benchmark.py" --timings "${TIMINGS_TSV}" --hotspots "${HOTSPOTS_TSV}" --out-dir "${OUT_DIR}/logs/plots" --title-prefix "${GRAPH}" >/dev/null 2>&1 || true
  fi
  if [[ "${exit_rc}" -ne 0 ]]; then echo "${HELP_BIN} failed (exit ${exit_rc}); jobStore retained at ${JOBSTORE}." >&2
  elif [[ "${KEEP_JOBSTORE:-0}" -eq 0 && -e "${JOBSTORE}" ]]; then toil clean "${JOBSTORE}" >/dev/null 2>&1 || rm -rf "${JOBSTORE}"; fi
}
trap finalize EXIT
# Only unset TMPDIR on Slurm when the active Toil lacks --slurmLocalSmallJobs (updated Toil strips TMPDIR per sbatch).
if [[ "${BATCH_SYSTEM}" == "slurm" && -z "${WORK_DIR}" && -n "${HELP_TEXT}" && "${HELP_TEXT}" != *"--slurmLocalSmallJobs"* ]]; then
  unset TMPDIR
fi
"${CMD[@]}"
