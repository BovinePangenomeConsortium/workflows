# Minimal Minigraph-Cactus workflow: write PanSN seqfile + invoke single `cactus-pangenome` leader.


rule cactus_make_seqfile:
    input:
        fastas=lambda wildcards: expand(
            str(ASSEMBLIES_DIR / "{sample}.fa.gz"),
            sample=determine_pangenome_samples(wildcards),
        ),
        metadata=config["metadata"],
    output:
        seqfile="analyses/cactus/{graph}/seqfile.tsv",
    localrule: True
    run:
        ref_id = config.get("reference_ID", REFERENCE_ID)
        ref_fa = config.get("references", {}).get(ref_id, "")
        Path(output.seqfile).parent.mkdir(parents=True, exist_ok=True)
        with open(output.seqfile, "w", encoding="utf-8") as fout:
            if ref_fa:
                fout.write(f"{ref_id}\t{Path(ref_fa).resolve()}\n")
            for sample in determine_pangenome_samples(wildcards):
                rec = manifest_records[sample]
                if ref_fa and (rec.sample == ref_id or rec.animal_id == ref_id):
                    continue
                seq_name = ref_id if (rec.sample == ref_id or rec.animal_id == ref_id) else f"{rec.animal_id}#{rec.haplotype}"
                fout.write(f"{seq_name}\t{(ASSEMBLIES_DIR / f'{rec.sample}.fa.gz').resolve()}\n")


rule cactus_pangenome:
    input:
        seqfile=rules.cactus_make_seqfile.output["seqfile"],
        fastas=lambda wildcards: expand(
            str(ASSEMBLIES_DIR / "{sample}.fa.gz"),
            sample=determine_pangenome_samples(wildcards),
        ),
    output:
        gbz="analyses/cactus/{graph}/graph.gbz",
        gfa="analyses/cactus/{graph}/graph.unchopped.gfa.gz",
        gfa_full="analyses/cactus/{graph}/graph.full.unchopped.gfa.gz",
        hal="analyses/cactus/{graph}/graph.full.hal",
        vcf="analyses/cactus/{graph}/graph.vcf.gz",
        timings="analyses/cactus/{graph}/logs/step_timings.tsv",
        hotspots="analyses/cactus/{graph}/logs/command_hotspots.tsv",
    params:
        launcher=workflow.source_path("../scripts/run_cactus_pangenome_toil.sh"),
        ref_id=config.get("reference_ID", REFERENCE_ID),
        ref_contigs=" ".join(ALL_CHROMOSOME),
    threads: 2
    resources:
        mem_mb_per_cpu=4000,
        runtime="120h",
    shell:
        """
REFERENCE="{params.ref_id}" REF_CONTIGS="{params.ref_contigs}" bash {params.launcher} {wildcards.graph}
        """
