def _as_bool(val, default=False):
    if val is None:
        return default
    if isinstance(val, bool):
        return val
    if isinstance(val, (int, float)):
        return bool(val)
    s = str(val).strip().lower()
    if s in ("true", "yes", "1", "t", "y", "on"):
        return True
    if s in ("false", "no", "0", "f", "n", "off", ""):
        return False
    return default


def pangene_cfg(key, default=None):
    prefixed = f"pangene_{key}"
    if prefixed in config:
        return config[prefixed]
    if key != "metadata" and key in config:
        return config[key]
    return config.get("pangene", {}).get(key, default)


def resolve_peptide_self_fasta(peptides_name):
    entry = config.get("peptides", {}).get(peptides_name, {})
    self_sample = str(entry.get("self_sample", "") or "").strip()
    if self_sample:
        candidate = ASSEMBLIES_DIR / f"{self_sample}.fa.gz"
        if self_sample in manifest_records or candidate.exists():
            return str(candidate)
        return None
    raw_fasta = str(entry.get("self_fasta", "") or "").strip()
    if not raw_fasta:
        return None
    if "{assemblies_dir}" in raw_fasta:
        return raw_fasta.format(assemblies_dir=str(ASSEMBLIES_DIR))
    default_prefix = "data/assemblies/"
    if (
        raw_fasta.startswith(default_prefix)
        and ASSEMBLIES_DIR != Path("data/assemblies")
        and not Path(raw_fasta).exists()
    ):
        return str(ASSEMBLIES_DIR / raw_fasta[len(default_prefix):])
    return raw_fasta


def is_panproteome(peptides_name):
    return peptides_name in config.get("panproteomes", {})


def get_cdhit_identity(clustered_wc):
    if clustered_wc == "clustered":
        return float(pangene_cfg("cdhit_identity", 0.90))
    m = re.match(r"^clustered_c(\d+)$", clustered_wc)
    if m:
        digits = m.group(1)
        return float(int(digits) / (10 ** len(digits)))
    return float(pangene_cfg("cdhit_identity", 0.90))


def get_miniprot_outs_token(graph_wc):
    by_graph = pangene_cfg("miniprot_outs_by_graph", {})
    val = float(by_graph.get(graph_wc, pangene_cfg("miniprot_outs_default", 0.97)))
    return f"{val:.4f}".rstrip("0").rstrip(".").replace(".", "")


def outs_token_to_float(outs_wc):
    return float(int(outs_wc) / (10 ** (len(outs_wc) - 1)))


def get_pangene_target_tiers(clustered_wc=None):
    if clustered_wc == "unclustered":
        return []
    raw = pangene_cfg("target_tiers", None)
    if raw is None:
        return ["core", "curated", "inclusive"]
    if isinstance(raw, str):
        tiers = [t.strip() for t in raw.split(",") if t.strip() and t.strip().lower() != "none"]
        return tiers
    return [str(t).strip() for t in raw if str(t).strip()]


def pangene_target_outputs():
    graph = str(pangene_cfg("target_graph", "Bovinae"))
    if graph not in graph_choices and graph_choices:
        graph = graph_choices[0]
    peptides = pangene_cfg("target_peptides", None)
    if not peptides:
        panprots = list(config.get("panproteomes", {}).keys())
        peps = list(config.get("peptides", {}).keys())
        peptides = (panprots[0] if panprots else (peps[0] if peps else "ARS_UCD2.0_Ensembl"))
    clustered = str(pangene_cfg("target_clustered", "clustered"))
    return [
        f"analyses/pangene/results/{graph}.{peptides}.{clustered}/bundle_manifest.json",
        f"analyses/pangene/results/{graph}.{peptides}.{clustered}.tar.gz",
    ]


def get_pangene_sample_alias_flags():
    raw = pangene_cfg("sample_aliases", {})
    pairs = []
    if isinstance(raw, dict):
        for k, v in sorted(raw.items()):
            ks, vs = str(k).strip(), str(v).strip()
            if ks and vs:
                pairs.append(f"--sample-alias {ks}={vs}")
    elif isinstance(raw, str) and raw.strip():
        for item in raw.split(","):
            item = item.strip()
            if "=" in item:
                pairs.append(f"--sample-alias {item}")
    return " ".join(pairs)


def get_pangene_ref_annot_path(peptides_name, kind):
    if is_panproteome(peptides_name):
        sources = config["panproteomes"][peptides_name].get("sources", {})
        if "ARS_UCD2.0_RefSeq" in sources:
            if kind == "gtf":
                return "analyses/pangene/peptides/ARS_UCD2.0_RefSeq.gtf.gz"
            if kind == "pep":
                return "analyses/pangene/peptides/ARS_UCD2.0_RefSeq.pep.faa.gz"
    return []


def get_pangene_bundle_inputs(wildcards):
    deps = {
        "gfa": [],
        "tsv": [],
        "call": [],
        "summary": [],
        "tier_catalog": [],
        "panproteome_qc": [],
        "cluster_qc": [],
        "cluster_splits": [],
        "cluster_catalog": [],
    }
    tiers = get_pangene_target_tiers(wildcards.clustered)
    if tiers:
        for tier in tiers:
            deps["gfa"].append(f"analyses/pangene/{wildcards.graph}.{wildcards.peptides}.{wildcards.clustered}.{tier}.gfa")
            deps["tsv"].append(f"analyses/pangene/{wildcards.graph}.{wildcards.peptides}.{wildcards.clustered}.{tier}.tsv")
            deps["call"].append(f"analyses/pangene/{wildcards.graph}.{wildcards.peptides}.{wildcards.clustered}.{tier}.call")
            deps["summary"].append(f"analyses/pangene/lineage_events/{wildcards.graph}.{wildcards.peptides}.{wildcards.clustered}.{tier}/summary.json")
            deps["tier_catalog"].append(f"analyses/pangene/peptides/{wildcards.peptides}.pep.{wildcards.clustered}.tier_{tier}.catalog.tsv")
    else:
        deps["gfa"].append(f"analyses/pangene/{wildcards.graph}.{wildcards.peptides}.{wildcards.clustered}.gfa")
        deps["tsv"].append(f"analyses/pangene/{wildcards.graph}.{wildcards.peptides}.{wildcards.clustered}.tsv")
        deps["call"].append(f"analyses/pangene/{wildcards.graph}.{wildcards.peptides}.{wildcards.clustered}.call")
        deps["summary"].append(f"analyses/pangene/lineage_events/{wildcards.graph}.{wildcards.peptides}.{wildcards.clustered}/summary.json")

    if is_panproteome(wildcards.peptides):
        deps["panproteome_qc"].append(f"analyses/pangene/peptides/{wildcards.peptides}.merge_qc.tsv")
    if wildcards.clustered != "unclustered":
        deps["cluster_qc"].append(f"analyses/pangene/peptides/{wildcards.peptides}.pep.{wildcards.clustered}.qc.json")
        deps["cluster_splits"].append(f"analyses/pangene/peptides/{wildcards.peptides}.pep.{wildcards.clustered}.symbol_splits.tsv")
        deps["cluster_catalog"].append(f"analyses/pangene/peptides/{wildcards.peptides}.pep.{wildcards.clustered}.catalog.tsv")
    return deps


def get_panproteome_sources(peptides_name):
    sources = config["panproteomes"][peptides_name]["sources"]
    return sorted(sources.items(), key=lambda kv: (int(kv[1].get("priority", 10)), kv[0]))


def get_panproteome_merge_inputs(wildcards):
    deps = []
    use_self_qc = _as_bool(pangene_cfg("self_qc_filter", True), True) and not _as_bool(config.get("skip_self_qc", False), False)
    for src, _ in get_panproteome_sources(wildcards.peptides):
        deps.append(f"analyses/pangene/peptides/{src}.pangene.faa.gz")
        deps.append(f"analyses/pangene/peptides/{src}.pep.faa.gz")
        deps.append(f"analyses/pangene/peptides/{src}.gtf.gz")
        if use_self_qc and resolve_peptide_self_fasta(src):
            deps.append(f"analyses/pangene/peptides/{src}.self_qc.paf.gz")
    return deps


def get_panproteome_merge_cli_args(wildcards):
    args = []
    use_self_qc = _as_bool(pangene_cfg("self_qc_filter", True), True) and not _as_bool(config.get("skip_self_qc", False), False)
    for src, meta in get_panproteome_sources(wildcards.peptides):
        prio = int(meta.get("priority", 10))
        args.append(f"--inputs {src}:{prio}:analyses/pangene/peptides/{src}.pangene.faa.gz")
        args.append(f"--raw-pep {src}:analyses/pangene/peptides/{src}.pep.faa.gz")
        args.append(f"--gtf {src}:analyses/pangene/peptides/{src}.gtf.gz")
        if use_self_qc and resolve_peptide_self_fasta(src):
            args.append(f"--self-paf {src}:analyses/pangene/peptides/{src}.self_qc.paf.gz")
    return " ".join(args)


SINGLE_PEPTIDE_NAMES = list(config.get("peptides", {}).keys())
PANPROTEOME_NAMES = list(config.get("panproteomes", {}).keys())


# We want to rename RefSeq but not Ensembl to match 1-30, X, Y, MT naming
rule download_annotated_peptides:
    output:
        multiext(
            "analyses/pangene/peptides/{peptides}",
            peptides=".pep.faa.gz",
            GTF=".gtf.gz",
        ),
    wildcard_constraints:
        peptides="|".join(SINGLE_PEPTIDE_NAMES) if SINGLE_PEPTIDE_NAMES else r"__none__",
    params:
        url_peptides=lambda wildcards: config["peptides"][wildcards.peptides][
            "proteins"
        ],
        url_GTF=lambda wildcards: config["peptides"][wildcards.peptides]["GTF"],
        url_chromalias=lambda wildcards: config["peptides"][wildcards.peptides].get(
            "chrom_alias", ""
        ),
        source_type=lambda wildcards: config["peptides"][wildcards.peptides].get(
            "source",
            "RefSeq" if "RefSeq" in wildcards.peptides else "Ensembl",
        ),
    localrule: True
    shell:
        """
curl -fsSL --retry 5 --retry-delay 3 -o {output.peptides} {params.url_peptides}
curl -fsSL --retry 5 --retry-delay 3 -o {output.GTF}.TMP.gtf.gz {params.url_GTF}

if [[ -n "{params.url_chromalias}" ]]; then
    curl -fsSL --retry 5 --retry-delay 3 -o {output.GTF}.chromAlias.txt {params.url_chromalias}
    gzip -dc {output.GTF}.TMP.gtf.gz | awk -F'\\t' -v OFS='\\t' 'NR==FNR{{if($0!~/^#/){{key=$1;val=$4;if(val=="")val=key;a[key]=val}}next}} !/^#/{{if($1 in a)$1=a[$1]}}1' {output.GTF}.chromAlias.txt - | bgzip -c > {output.GTF}
    rm -f {output.GTF}.chromAlias.txt {output.GTF}.TMP.gtf.gz
else
    mv {output.GTF}.TMP.gtf.gz {output.GTF}
fi
        """


# No observed difference in protein_coding transcripts for Ensembl, and no record for RefSeq, so don't use `-e`
# Need to use pangene.js fork
rule pangene_getaa:
    input:
        peptides=rules.download_annotated_peptides.output["peptides"],
        GTF=rules.download_annotated_peptides.output["GTF"],
    output:
        multiext(
            "analyses/pangene/peptides/{peptides}.pangene",
            peptides=".faa.gz",
            log=".log",
        ),
    wildcard_constraints:
        peptides="|".join(SINGLE_PEPTIDE_NAMES) if SINGLE_PEPTIDE_NAMES else r"__none__",
    params:
        canonical=lambda wildcards: (
            "-c"
            if config["peptides"][wildcards.peptides].get(
                "canonical", wildcards.peptides.endswith("Ensembl")
            )
            else ""
        ),
    localrule: True
    shell:
        """
pangene.js getaa {params.canonical} {input.GTF} {input.peptides} 2> {output.log} | bgzip -c > {output.peptides}
        """


rule miniprot_self_qc:
    input:
        peptides="analyses/pangene/peptides/{peptides}.pangene.faa.gz",
        fasta=lambda wildcards: (
            resolve_peptide_self_fasta(wildcards.peptides)
            or str(
                ASSEMBLIES_DIR
                / f"{config['peptides'][wildcards.peptides].get('self_sample', wildcards.peptides)}.fa.gz"
            )
        ),
    output:
        paf="analyses/pangene/peptides/{peptides}.self_qc.paf.gz",
    wildcard_constraints:
        peptides="|".join(SINGLE_PEPTIDE_NAMES) if SINGLE_PEPTIDE_NAMES else r"__none__",
    params:
        max_intron=lambda wildcards: str(pangene_cfg("miniprot_max_intron", "600k")),
    threads: 4
    resources:
        mem_mb_per_cpu=5000,
        runtime="1h",
    shell:
        """
miniprot -t {threads} --outs=0.90 -G {params.max_intron} -u {input.fasta} {input.peptides} |\
pigz -p {threads} -c > {output.paf}
        """


rule build_panproteome:
    input:
        get_panproteome_merge_inputs,
    output:
        peptides="analyses/pangene/peptides/{peptides}.pangene.faa.gz",
        provenance="analyses/pangene/peptides/{peptides}.provenance.tsv",
        qc="analyses/pangene/peptides/{peptides}.merge_qc.tsv",
    wildcard_constraints:
        peptides="|".join(PANPROTEOME_NAMES) if PANPROTEOME_NAMES else r"__none__",
    params:
        cli_inputs=get_panproteome_merge_cli_args,
        max_fs=lambda wildcards: int(pangene_cfg("self_qc_max_fs", 0)),
        max_st=lambda wildcards: int(pangene_cfg("self_qc_max_st", 0)),
        min_qcov=lambda wildcards: float(pangene_cfg("self_qc_min_qcov", 0.70)),
        isoform_mode=lambda wildcards: str(pangene_cfg("isoform_mode", "match_anchor")),
        anchor_max_priority=lambda wildcards: int(pangene_cfg("anchor_max_priority", 2)),
        dedup_anchor_flag=lambda wildcards: (
            "--dedup-anchor-symbols" if _as_bool(pangene_cfg("dedup_anchor_symbols", True), True) else ""
        ),
        min_aa=lambda wildcards: int(pangene_cfg("min_aa", 50)),
        max_x_frac=lambda wildcards: float(pangene_cfg("max_x_frac", 0.05)),
    localrule: True
    shell:
        """
python3 {workflow.basedir}/scripts/pangene_prepare_panproteome.py merge \
  {params.cli_inputs} \
  --max-self-fs {params.max_fs} \
  --max-self-st {params.max_st} \
  --min-self-qcov {params.min_qcov} \
  --isoform-mode {params.isoform_mode} \
  --anchor-max-priority {params.anchor_max_priority} \
  {params.dedup_anchor_flag} \
  --min-aa {params.min_aa} \
  --max-x-frac {params.max_x_frac} \
  --out-faa {output.peptides} \
  --out-provenance {output.provenance} \
  --out-qc-tsv {output.qc}
        """


rule cd_hit_collapse_genes:
    input:
        peptides="analyses/pangene/peptides/{peptides}.pangene.faa.gz",
    output:
        peptides="analyses/pangene/peptides/{peptides}.pep.{clustered}.raw.faa",
        clusters="analyses/pangene/peptides/{peptides}.pep.{clustered}.raw.faa.clstr",
    wildcard_constraints:
        clustered=r"clustered(?:_c\d+)?",
    params:
        identity=lambda wildcards: get_cdhit_identity(wildcards.clustered),
        cov_short=lambda wildcards: float(pangene_cfg("cdhit_cov_short", 0.80)),
        cov_long=lambda wildcards: float(pangene_cfg("cdhit_cov_long", 0.80)),
        bandwidth=lambda wildcards: int(pangene_cfg("cdhit_bandwidth", 200)),
    threads: 2
    resources:
        mem_mb_per_cpu=2500,
        runtime="30m",
    shell:
        """
tmp_in=$(mktemp "${{TMPDIR:-/tmp}}/cdhit_{wildcards.peptides}_{wildcards.clustered}.XXXXXX.faa")
trap 'rm -f "$tmp_in"' EXIT
gzip -dc {input.peptides} > "$tmp_in"
cd-hit -i "$tmp_in" -o {output.peptides} -c {params.identity} -aS {params.cov_short} -aL {params.cov_long} -b {params.bandwidth} -d 0 -n 5 -T {threads} -g 1
        """


rule relabel_cdhit_clusters:
    input:
        peptides=rules.cd_hit_collapse_genes.output["peptides"],
        clusters=rules.cd_hit_collapse_genes.output["clusters"],
        all_faa="analyses/pangene/peptides/{peptides}.pangene.faa.gz",
        provenance=lambda wildcards: (
            f"analyses/pangene/peptides/{wildcards.peptides}.provenance.tsv"
            if is_panproteome(wildcards.peptides)
            else []
        ),
    output:
        peptides="analyses/pangene/peptides/{peptides}.pep.{clustered}.faa",
        clusters="analyses/pangene/peptides/{peptides}.pep.{clustered}.clstr",
        catalog="analyses/pangene/peptides/{peptides}.pep.{clustered}.catalog.tsv",
        qc="analyses/pangene/peptides/{peptides}.pep.{clustered}.qc.json",
        splits="analyses/pangene/peptides/{peptides}.pep.{clustered}.symbol_splits.tsv",
        tier_core_ids="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_core.ids",
        tier_core_clstr="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_core.clstr",
        tier_core_catalog="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_core.catalog.tsv",
        tier_curated_ids="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_curated.ids",
        tier_curated_clstr="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_curated.clstr",
        tier_curated_catalog="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_curated.catalog.tsv",
        tier_inclusive_ids="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_inclusive.ids",
        tier_inclusive_clstr="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_inclusive.clstr",
        tier_inclusive_catalog="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_inclusive.catalog.tsv",
    wildcard_constraints:
        clustered=r"clustered(?:_c\d+)?",
    params:
        prov_flag=lambda wildcards, input: (
            f"--provenance {input.provenance}" if input.provenance else ""
        ),
        anchor_max_priority=lambda wildcards: int(pangene_cfg("anchor_max_priority", 2)),
        tier_prefix=lambda wildcards: (
            f"analyses/pangene/peptides/{wildcards.peptides}.pep.{wildcards.clustered}"
        ),
    localrule: True
    shell:
        """
python3 {workflow.basedir}/scripts/pangene_prepare_panproteome.py relabel \
  --in-faa {input.peptides} \
  --in-clstr {input.clusters} \
  --all-faa {input.all_faa} \
  --prefer-priority-rep-seq \
  --anchor-max-priority {params.anchor_max_priority} \
  {params.prov_flag} \
  --out-faa {output.peptides} \
  --out-clstr {output.clusters} \
  --out-catalog {output.catalog} \
  --out-tier-prefix {params.tier_prefix} \
  --out-qc-json {output.qc} \
  --out-splits-tsv {output.splits}
        """


rule minisplice_model:
    output:
        multiext("analyses/pangene/vi2-7k.kan", "", ".cali", ".log"),
    params:
        _dir=lambda wildcards, output: Path(output[0]).parent,
        url="https://zenodo.org/records/15931054/files/vi2-7k.tgz",
    localrule: True
    shell:
        """
mkdir -p {params._dir}

wget -O- {params.url} | tar -xz -C {params._dir}
        """


rule minisplice_predict:
    input:
        fasta=rules.panSN_renaming.output["fasta"],
        cali=rules.minisplice_model.output,
    output:
        splicing="analyses/pangene/{sample}.minisplice.tsv",
    threads: 8
    resources:
        mem_mb_per_cpu=1000,
    shell:
        """
minisplice predict -t {threads} -c {input.cali[1]} {input.cali[0]} {input.fasta[0]} > {output.splicing}
        """


rule miniprot_index:
    input:
        fasta=rules.panSN_renaming.output["fasta"][0],
    output:
        index="analyses/pangene/{sample}.mpi",
    threads: 4
    resources:
        mem_mb_per_cpu=10000,
        runtime="30m",
    shell:
        """
miniprot -t {threads} -d {output.index} {input.fasta}
        """


rule miniprot_align:
    input:
        fasta=(
            rules.miniprot_index.output["index"]
            if _as_bool(config.get("miniprot_index", False), False)
            else rules.panSN_renaming.output["fasta"][0]
        ),
        splicing=rules.minisplice_predict.output["splicing"],
        peptides=lambda wildcards: (
            f"analyses/pangene/peptides/{wildcards.peptides}.pep.{wildcards.clustered}.faa"
            if wildcards.clustered != "unclustered"
            else f"analyses/pangene/peptides/{wildcards.peptides}.pangene.faa.gz"
        ),
    output:
        paf="analyses/pangene/{sample}.{peptides}.{clustered}.outs{outs}.paf.gz",
    params:
        outs=lambda wildcards: outs_token_to_float(wildcards.outs),
        max_intron=lambda wildcards: str(pangene_cfg("miniprot_max_intron", "600k")),
    threads: 8
    resources:
        mem_mb_per_cpu=5000,
        runtime="2h",
    shell:
        """
miniprot -t {threads} --outs={params.outs} -G {params.max_intron} -u --spsc={input.splicing} {input.fasta} {input.peptides} |\
pigz -p {threads} -c > {output.paf}
        """


# note: uses custom ASLeonard/pangene fork with panSN naming scheme support
rule pangene_gfa:
    input:
        paf=lambda wildcards: expand(
            rules.miniprot_align.output["paf"],
            sample=determine_pangenome_samples(wildcards),
            peptides=wildcards.peptides,
            clustered=wildcards.clustered,
            outs=get_miniprot_outs_token(wildcards.graph),
        ),
    output:
        gfa="analyses/pangene/{graph}.{peptides}.{clustered}.gfa",
    threads: 1
    resources:
        mem_mb_per_cpu=5000,
        runtime="1h",
    shell:
        """
pangene -N {input.paf} > {output.gfa}
        """


rule pangene_matrix:
    input:
        gfa=rules.pangene_gfa.output["gfa"],
    output:
        tsv="analyses/pangene/{graph}.{peptides}.{clustered}.tsv",
    localrule: True
    shell:
        """
pangene.js gfa2matrix -c {input.gfa} > {output.tsv}
        """


rule pangene_call:
    input:
        gfa=rules.pangene_gfa.output["gfa"],
    output:
        "analyses/pangene/{graph}.{peptides}.{clustered}.call",
    localrule: True
    shell:
        """
pangene.js call -p -s {input.gfa} > {output}
        """


rule pangene_lineage_analysis:
    input:
        gfa=rules.pangene_gfa.output["gfa"],
        metadata=lambda wildcards: pangene_cfg("metadata", config["metadata"]),
        catalog=lambda wildcards: (
            f"analyses/pangene/peptides/{wildcards.peptides}.pep.{wildcards.clustered}.catalog.tsv"
            if wildcards.clustered != "unclustered"
            else []
        ),
        pca=lambda wildcards: (
            pangene_cfg("pca") if pangene_cfg("pca") else []
        ),
        grouping_map=lambda wildcards: (
            pangene_cfg("grouping_map") if pangene_cfg("grouping_map") else []
        ),
        ref_gtf=lambda wildcards: get_pangene_ref_annot_path(wildcards.peptides, "gtf"),
        ref_pep=lambda wildcards: get_pangene_ref_annot_path(wildcards.peptides, "pep"),
    output:
        summary="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/summary.json",
        expansions="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/top_cnv_expansions.tsv",
        pavs="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/top_pav_deletions.tsv",
        allelic_splits="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/allelic_splits.tsv",
        ectopic="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/ectopic_translocations.tsv",
        inversions="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/lineage_inversions.tsv",
        cn_summary="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/gene_copy_number_summary.tsv",
        cn_modules="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/cnv_modules.tsv",
        cn_pca="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/cnv_sample_pca.tsv",
        cn_pca_loadings="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/cnv_pca_loadings.tsv",
        cn_matrix="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}/gene_copy_number_matrix.tsv.gz",
    params:
        outdir=lambda wildcards, output: str(Path(output.summary).parent),
        ref_sample=lambda wildcards: pangene_cfg("ref_sample", "85D7A68E_0"),
        catalog_flag=lambda wildcards, input: f"--cluster-catalog {input.catalog}" if input.catalog else "",
        pca_flag=lambda wildcards, input: f"--pca {input.pca}" if input.pca else "",
        map_flag=lambda wildcards, input: f"--grouping-map {input.grouping_map}" if input.grouping_map else "",
        alias_flags=lambda wildcards: get_pangene_sample_alias_flags(),
        ref_gtf_flag=lambda wildcards, input: f"--ref-gtf {input.ref_gtf}" if input.ref_gtf else "",
        ref_pep_flag=lambda wildcards, input: f"--ref-pep {input.ref_pep}" if input.ref_pep else "",
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime="30m",
    shell:
        """
python3 {workflow.basedir}/scripts/pangene_analyze_gfa.py \
  --gfa {input.gfa} \
  --metadata {input.metadata} \
  --ref-sample {params.ref_sample} \
  {params.catalog_flag} \
  {params.pca_flag} \
  {params.map_flag} \
  {params.alias_flags} \
  {params.ref_gtf_flag} \
  {params.ref_pep_flag} \
  --outdir {params.outdir}
        """


rule pangene_tiered:
    input:
        paf=lambda wildcards: expand(
            rules.miniprot_align.output["paf"],
            sample=determine_pangenome_samples(wildcards),
            peptides=wildcards.peptides,
            clustered=wildcards.clustered,
            outs=get_miniprot_outs_token(wildcards.graph),
        ),
        ids="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_{tier}.ids",
    output:
        gfa="analyses/pangene/{graph}.{peptides}.{clustered}.{tier}.gfa",
    threads: 1
    resources:
        mem_mb_per_cpu=5000,
        runtime="1h",
    shell:
        """
tmpdir=$(mktemp -d "${{TMPDIR:-/tmp}}/pangene_{wildcards.graph}_{wildcards.peptides}_{wildcards.clustered}_{wildcards.tier}.XXXXXX")
trap 'rm -rf "$tmpdir"' EXIT
python3 {workflow.basedir}/scripts/pangene_filter_paf.py \
  --ids {input.ids} \
  --outdir "$tmpdir" \
  {input.paf}
pangene -N "$tmpdir"/*.paf > {output.gfa}
        """


rule pangene_matrix_tiered:
    input:
        gfa=rules.pangene_tiered.output["gfa"],
    output:
        tsv="analyses/pangene/{graph}.{peptides}.{clustered}.{tier}.tsv",
    localrule: True
    shell:
        """
pangene.js gfa2matrix -c {input.gfa} > {output.tsv}
        """


rule pangene_call_tiered:
    input:
        gfa=rules.pangene_tiered.output["gfa"],
    output:
        "analyses/pangene/{graph}.{peptides}.{clustered}.{tier}.call",
    localrule: True
    shell:
        """
pangene.js call -p -s {input.gfa} > {output}
        """


rule pangene_lineage_analysis_tiered:
    input:
        gfa=rules.pangene_tiered.output["gfa"],
        metadata=lambda wildcards: pangene_cfg("metadata", config["metadata"]),
        catalog="analyses/pangene/peptides/{peptides}.pep.{clustered}.tier_{tier}.catalog.tsv",
        pca=lambda wildcards: (
            pangene_cfg("pca") if pangene_cfg("pca") else []
        ),
        grouping_map=lambda wildcards: (
            pangene_cfg("grouping_map") if pangene_cfg("grouping_map") else []
        ),
        ref_gtf=lambda wildcards: get_pangene_ref_annot_path(wildcards.peptides, "gtf"),
        ref_pep=lambda wildcards: get_pangene_ref_annot_path(wildcards.peptides, "pep"),
    output:
        summary="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/summary.json",
        expansions="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/top_cnv_expansions.tsv",
        pavs="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/top_pav_deletions.tsv",
        allelic_splits="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/allelic_splits.tsv",
        ectopic="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/ectopic_translocations.tsv",
        inversions="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/lineage_inversions.tsv",
        cn_summary="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/gene_copy_number_summary.tsv",
        cn_modules="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/cnv_modules.tsv",
        cn_pca="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/cnv_sample_pca.tsv",
        cn_pca_loadings="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/cnv_pca_loadings.tsv",
        cn_matrix="analyses/pangene/lineage_events/{graph}.{peptides}.{clustered}.{tier}/gene_copy_number_matrix.tsv.gz",
    params:
        outdir=lambda wildcards, output: str(Path(output.summary).parent),
        ref_sample=lambda wildcards: pangene_cfg("ref_sample", "85D7A68E_0"),
        pca_flag=lambda wildcards, input: f"--pca {input.pca}" if input.pca else "",
        map_flag=lambda wildcards, input: f"--grouping-map {input.grouping_map}" if input.grouping_map else "",
        alias_flags=lambda wildcards: get_pangene_sample_alias_flags(),
        ref_gtf_flag=lambda wildcards, input: f"--ref-gtf {input.ref_gtf}" if input.ref_gtf else "",
        ref_pep_flag=lambda wildcards, input: f"--ref-pep {input.ref_pep}" if input.ref_pep else "",
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime="30m",
    shell:
        """
python3 {workflow.basedir}/scripts/pangene_analyze_gfa.py \
  --gfa {input.gfa} \
  --metadata {input.metadata} \
  --ref-sample {params.ref_sample} \
  --cluster-catalog {input.catalog} \
  {params.pca_flag} \
  {params.map_flag} \
  {params.alias_flags} \
  {params.ref_gtf_flag} \
  {params.ref_pep_flag} \
  --outdir {params.outdir}
        """


rule pangene_bundle:
    input:
        unpack(get_pangene_bundle_inputs),
    output:
        manifest="analyses/pangene/results/{graph}.{peptides}.{clustered}/bundle_manifest.json",
        tarball="analyses/pangene/results/{graph}.{peptides}.{clustered}.tar.gz",
    params:
        tiers=lambda wildcards: get_pangene_target_tiers(wildcards.clustered),
        max_intron=lambda wildcards: str(pangene_cfg("miniprot_max_intron", "600k")),
        outs=lambda wildcards: get_miniprot_outs_token(wildcards.graph),
    localrule: True
    run:
        import json
        import shutil
        import tarfile

        bundle_dir = Path(output.manifest).parent
        for sub in ("panproteome", "tiers", "lineage_events"):
            target_sub = bundle_dir / sub
            if target_sub.exists():
                shutil.rmtree(target_sub)

        pp_dir = bundle_dir / "panproteome"
        pp_dir.mkdir(parents=True, exist_ok=True)
        for src_path in list(input.panproteome_qc) + list(input.cluster_qc) + list(input.cluster_splits) + list(input.cluster_catalog):
            shutil.copy2(src_path, pp_dir / Path(src_path).name)

        tiers_list = list(params.tiers)
        tier_summaries = {}
        if tiers_list:
            for idx, tier in enumerate(tiers_list):
                tdir = bundle_dir / "tiers" / tier
                tdir.mkdir(parents=True, exist_ok=True)
                shutil.copy2(input.gfa[idx], tdir / Path(input.gfa[idx]).name)
                shutil.copy2(input.tsv[idx], tdir / Path(input.tsv[idx]).name)
                shutil.copy2(input.call[idx], tdir / Path(input.call[idx]).name)
                shutil.copy2(input.tier_catalog[idx], tdir / Path(input.tier_catalog[idx]).name)
                le_src = Path(input.summary[idx]).parent
                le_dst = tdir / "lineage_events"
                shutil.copytree(le_src, le_dst, dirs_exist_ok=True)
                tier_summaries[tier] = json.loads(Path(input.summary[idx]).read_text(encoding="utf-8"))
        else:
            bundle_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(input.gfa[0], bundle_dir / Path(input.gfa[0]).name)
            shutil.copy2(input.tsv[0], bundle_dir / Path(input.tsv[0]).name)
            shutil.copy2(input.call[0], bundle_dir / Path(input.call[0]).name)
            le_src = Path(input.summary[0]).parent
            shutil.copytree(le_src, bundle_dir / "lineage_events", dirs_exist_ok=True)
            tier_summaries["untiered"] = json.loads(Path(input.summary[0]).read_text(encoding="utf-8"))

        manifest_data = {
            "graph": wildcards.graph,
            "peptides": wildcards.peptides,
            "clustered": wildcards.clustered,
            "tiers": tiers_list,
            "miniprot_max_intron": params.max_intron,
            "miniprot_outs_token": params.outs,
            "summaries": {
                k: {
                    "n_segments": v.get("n_segments"),
                    "n_gfa_samples": v.get("n_gfa_samples"),
                    "n_annotated_samples": v.get("n_annotated_samples"),
                    "unannotated_samples": v.get("unannotated_samples"),
                    "counts": v.get("counts"),
                    "cn_analysis": v.get("cn_analysis"),
                }
                for k, v in tier_summaries.items()
            },
        }
        Path(output.manifest).write_text(json.dumps(manifest_data, indent=2) + "\n", encoding="utf-8")

        with tarfile.open(output.tarball, "w:gz") as tf:
            tf.add(bundle_dir, arcname=bundle_dir.name)
        
