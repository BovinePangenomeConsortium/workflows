import importlib.util
import json
from pathlib import Path
import polars as pl
import re
import sys

_manifest_spec = importlib.util.spec_from_file_location(
    "bpc_manifest", str(workflow.source_path("scripts/manifest.py"))
)
_bpc_manifest = importlib.util.module_from_spec(_manifest_spec)
sys.modules["bpc_manifest"] = _bpc_manifest
_manifest_spec.loader.exec_module(_bpc_manifest)

ALL_CHROMOSOME = [str(c) for c in config.get("chromosomes", _bpc_manifest.DEFAULT_CHROMOSOMES)]
REFERENCE_ID = config.get(
    "reference_ID",
    next(iter(config.get("references", {"ARS_UCD2.0": ""})), "ARS_UCD2.0"),
)
RAW_ASSEMBLIES_DIR = Path(config.get("raw_assemblies_dir", "data/raw_assemblies"))
STAGED_ASSEMBLIES_DIR = Path(config.get("staged_assemblies_dir", "data/staged_assemblies"))
_configured_asm_dir = config.get("assemblies_dir")
if _configured_asm_dir and (
    _configured_asm_dir != "data/assemblies"
    or Path("data/assemblies").exists()
    or not Path("agc_3").is_dir()
):
    ASSEMBLIES_DIR = Path(_configured_asm_dir)
elif not Path("data/assemblies").exists() and Path("agc_3").is_dir():
    ASSEMBLIES_DIR = Path("agc_3")
else:
    ASSEMBLIES_DIR = Path(_configured_asm_dir or "data/assemblies")

manifest_list = _bpc_manifest.load_manifest(config["metadata"], config=config)
manifest_records = {r.sample: r for r in manifest_list}
metadata = pl.DataFrame([r.to_metadata_row() for r in manifest_list])


def _resolve_linear_reference_id():
    refs = config.get("references") or {}
    for cand in (REFERENCE_ID, str(REFERENCE_ID).replace(".", "_"), "ARS_UCD2.0"):
        if cand in refs and str(refs[cand]).strip():
            return cand
    for k, v in refs.items():
        if str(v).strip():
            return k
    return REFERENCE_ID


LINEAR_REFERENCE_ID = _resolve_linear_reference_id()


def resolve_assembly_fasta(sample):
    candidates = [ASSEMBLIES_DIR / f"{sample}.fa.gz"]
    rec = manifest_records.get(sample)
    if rec is not None:
        candidates.append(ASSEMBLIES_DIR / f"{rec.animal_id}.{rec.haplotype}.fa.gz")
    candidates.extend([
        ASSEMBLIES_DIR / f"{sample}.fa",
        ASSEMBLIES_DIR / f"{sample}.fasta.gz",
    ])
    if rec is not None:
        candidates.append(ASSEMBLIES_DIR / f"{rec.animal_id}.{rec.haplotype}.fa")
    for cand in candidates:
        if cand.exists():
            return cand
    return ASSEMBLIES_DIR / f"{sample}.fa.gz"


def resolve_reference_record(ref_id=None):
    rid = str(ref_id or REFERENCE_ID).strip()
    for cand in (rid, rid.replace(".", "_"), rid.replace("#", "_"), f"{rid}_0"):
        if cand in manifest_records:
            return manifest_records[cand]
    stem = re.split(r"[.#]", rid, maxsplit=1)[0]
    if stem and f"{stem}_0" in manifest_records:
        return manifest_records[f"{stem}_0"]
    alias_candidates = [config.get("cactus_ref_sample")]
    cactus_cfg = config.get("cactus")
    if isinstance(cactus_cfg, dict):
        alias_candidates.append(cactus_cfg.get("ref_sample"))
    peptides_cfg = config.get("peptides") or {}
    if isinstance(peptides_cfg, dict):
        for suffix in ("_Ensembl", "_RefSeq"):
            entry = peptides_cfg.get(f"{rid}{suffix}")
            if isinstance(entry, dict):
                alias_candidates.append(entry.get("self_sample"))
    for raw_alias in alias_candidates:
        alias = str(raw_alias or "").strip()
        if not alias:
            continue
        for cand in (alias, alias.replace(".", "_")):
            if cand in manifest_records:
                return manifest_records[cand]
    return None


def resolve_reference_fasta(ref_key=None):
    refs = config.get("references") or {}
    key = str(ref_key or LINEAR_REFERENCE_ID).strip()
    lookup_keys = [key, key.replace(".", "_")]
    if ref_key is None:
        lookup_keys.append("ARS_UCD2.0")
    for k in lookup_keys:
        if k in refs and str(refs[k]).strip():
            return str(refs[k])
    if ref_key is None:
        for v in refs.values():
            if str(v).strip():
                return str(v)
    rec = resolve_reference_record(key)
    if rec is not None:
        return str(resolve_assembly_fasta(rec.sample))
    raise KeyError(f"Reference {key!r} not found in config['references'] or manifest")


graph_choices = _bpc_manifest.resolve_graph_choices(manifest_list, config)
_ref_constraint_keys = list(config.get("references", {}).keys()) or [LINEAR_REFERENCE_ID]


wildcard_constraints:
    sample=r"[\w+\.\-_]+",
    graph="|".join(graph_choices),
    chromosome="|".join(ALL_CHROMOSOME),
    L=r"\d+",
    reference="|".join(re.escape(str(k)) for k in _ref_constraint_keys if str(k)),
    peptides="|".join(
        list(config.get("peptides", {}).keys())
        + list(config.get("panproteomes", {}).keys())
    ),
    clustered=r"unclustered|clustered(?:_c\d+)?",
    tier=r"core|curated|inclusive",
    outs=r"\d+",


ANNOTATED_GENOMES = [
    r.sample
    for r in manifest_list
    if r.reference_annotation or r.format_mode == "ragtag_preserve"
]

alignment_metadata = (
    pl.read_csv(config["alignment_metadata"], infer_schema_length=10000)
    if config.get("alignment_metadata") and Path(config["alignment_metadata"]).exists()
    else pl.DataFrame()
)


def determine_pangenome_samples(wildcards):
    return _bpc_manifest.resolve_graph_samples(manifest_list, wildcards.graph, config)


def determine_pangenome_subset(wildcards):
    samples = determine_pangenome_samples(wildcards)
    return metadata.filter(pl.col("Filename").is_in(samples))


# Assembly ingestion & formatting
include: "snakepit/ingest.smk"
include: "snakepit/pangenome.smk"
# Assembly level analyses
include: "snakepit/QC_assemblies.smk"
include: "snakepit/centomeres.smk"
# Pangenome graph builders
include: "snakepit/minigraph.smk"
include: "snakepit/pangene.smk"
include: "snakepit/cactus.smk"

# Pangenome alignment
include: "snakepit/alignment.smk"

# include: 'snakepit/pggb.smk'

# Pangenome graph analyses
# include: 'snakepit/pangenome_alignment.smk'


def _parse_graph_list(val):
    if not val:
        return []
    if isinstance(val, str):
        return [g.strip() for g in val.split(",") if g.strip()]
    return [str(g).strip() for g in val if str(g).strip()]


def _resolve_workflow_graphs(section, default_candidates, allow_global_target=True):
    sec_cfg = config.get(section)
    sec_dict = sec_cfg if isinstance(sec_cfg, dict) else {}
    raw = (
        config.get(f"{section}_graphs")
        or config.get(f"{section}_target_graph")
        or sec_dict.get("graphs")
        or sec_dict.get("target_graph")
        or (config.get("target_graph") if allow_global_target else None)
    )
    graphs = _parse_graph_list(raw)
    if graphs:
        return graphs
    for cand in default_candidates:
        if cand in graph_choices:
            return [cand]
    if graph_choices:
        return [graph_choices[0]]
    return [default_candidates[0]]


def qc_target_outputs():
    graphs = _resolve_workflow_graphs("qc", ("All", "Bovinae"), allow_global_target=False)
    outputs = []
    for g in graphs:
        outputs.append(f"analyses/QC_summary.{g}.csv")
        outputs.append(f"analyses/QC/BPC_metadata_with_QC.{g}.tsv")
    return outputs


def pca_target_outputs():
    graphs = _resolve_workflow_graphs("pca", ("Bovinae", "All"))
    pca_cfg = config.get("pca")
    pca_dict = pca_cfg if isinstance(pca_cfg, dict) else {}
    variants = config.get("pca_variants") or pca_dict.get("variants") or "biSNPs"
    return [f"analyses/QC/PCA/{g}.{variants}.eigenvec" for g in graphs]


def minigraph_target_outputs():
    graphs = _resolve_workflow_graphs("minigraph", ("Bovina", "Bovinae", "All"))
    mg_cfg = config.get("minigraph")
    mg_dict = mg_cfg if isinstance(mg_cfg, dict) else {}
    L = config.get("minigraph_L") or mg_dict.get("L") or 50
    return [f"analyses/minigraph/{g}/L{L}/mg.gfa" for g in graphs]


def cactus_prepare_target_outputs():
    graphs = _resolve_workflow_graphs("cactus", ("Bovina", "Bovinae", "BosTaurus_n1", "All"))
    return [
        p
        for g in graphs
        for p in (
            f"analyses/cactus/{g}/seqfile.tsv",
            f"analyses/cactus/{g}/preflight_qc.tsv",
        )
    ]


def cactus_target_outputs():
    graphs = _resolve_workflow_graphs("cactus", ("Bovina", "Bovinae", "BosTaurus_n1", "All"))
    return [f"analyses/cactus/{g}/graph.gbz" for g in graphs]


rule ingest:
    input:
        expand(
            str(ASSEMBLIES_DIR / "{sample}.fa.gz"),
            sample=[r.sample for r in manifest_list],
        ),
        "analyses/ingest/ingest_summary.tsv",
    localrule: True


rule qc:
    input:
        qc_target_outputs(),
    localrule: True


rule pca:
    input:
        pca_target_outputs(),
    localrule: True


rule satellites:
    input:
        satellite_target_outputs(),
    localrule: True


rule satellite:
    input:
        rules.satellites.input,
    localrule: True


rule pangene:
    input:
        pangene_target_outputs(),
    localrule: True


rule minigraph:
    input:
        minigraph_target_outputs(),
    localrule: True


rule cactus_prepare:
    input:
        cactus_prepare_target_outputs(),
    localrule: True


rule cactus:
    input:
        cactus_target_outputs(),
    localrule: True


rule all:
    default_target: True
    input:
        rules.ingest.input,
        rules.qc.input,
        rules.pca.input,
        rules.satellites.input,
        rules.pangene.input,
        rules.minigraph.input,
        rules.cactus.input,
    localrule: True
