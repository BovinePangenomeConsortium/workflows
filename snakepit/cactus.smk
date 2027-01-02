# Minimal Minigraph-Cactus workflow: write PanSN seqfile + invoke single `cactus-pangenome` leader.
import gzip
import os
import shutil
import subprocess
from collections import Counter


def _cactus_ref_seq_name():
    ref_rec = resolve_reference_record()
    if ref_rec is not None:
        return f"{ref_rec.animal_id}#{ref_rec.haplotype}"
    rid = str(config.get("reference_ID", REFERENCE_ID)).strip()
    return rid if "#" in rid else f"{rid}#0"


def _cactus_sample_inputs(wildcards):
    samples = list(determine_pangenome_samples(wildcards))
    ref_rec = resolve_reference_record()
    if ref_rec is not None and ref_rec.sample not in samples:
        samples.insert(0, ref_rec.sample)
    inputs = []
    for s in samples:
        p = resolve_assembly_fasta(s)
        inputs.append(ancient(str(p)) if p.exists() else str(p))
    if ref_rec is None:
        ext_ref = Path(resolve_reference_fasta())
        inputs.append(ancient(str(ext_ref)) if ext_ref.exists() else str(ext_ref))
    return inputs


def _open_fasta_text(path):
    with path.open("rb") as probe:
        is_gz = probe.read(2) == b"\x1f\x8b"
    if is_gz:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def _read_fasta_header_tokens(src_fa):
    fai = Path(f"{src_fa}.fai")
    if fai.exists():
        tokens = []
        with fai.open("r", encoding="utf-8") as fin:
            for line in fin:
                if line.strip():
                    tokens.append(line.split("\t", 1)[0].strip())
        return tokens
    tokens = []
    with _open_fasta_text(src_fa) as fin:
        for line in fin:
            if line.startswith(">"):
                tokens.append(line[1:].strip().split(None, 1)[0])
    return tokens


def _prepare_cactus_reference_fasta(src_fa, out_fa, valid_chroms):
    """Strip ':start-end' suffixes from unique PanSN headers in the Cactus reference copy.

    Pre-data_ingest agc_3 FASTAs carry ':1-<len>' on chromosome headers, which
    cactus_sanitizeFastaHeaders -p converts into '<chrom>_sub_0_<len>', causing
    cactus-graphmap-split to miss --refContigs and collapse them into chrOther.

    TODO(data_ingest): Fix at ingestion by omitting ':1-<len>' base spans on
    single-piece/full-span reference chromosomes (and using format_mode='intact'
    rather than 'ragtag_preserve' for unbroken references), then remove this helper.
    """
    src_fa = Path(src_fa)
    out_fa = Path(out_fa)
    tokens = _read_fasta_header_tokens(src_fa)
    range_re = re.compile(r"^(?P<base>.+):\d+-\d+$")

    has_chrom_range = False
    base_counts = Counter()
    for tok in tokens:
        base_tok = range_re.sub(r"\g<base>", tok)
        base_counts[base_tok] += 1
        leaf = tok.rsplit("#", 1)[-1]
        m = range_re.match(leaf)
        if m and m.group("base") in valid_chroms:
            has_chrom_range = True

    if not has_chrom_range:
        return src_fa.resolve()

    out_fa.parent.mkdir(parents=True, exist_ok=True)
    tmp_fa = out_fa.parent / f".{out_fa.name}.tmp.{os.getpid()}"
    bgzip_bin = shutil.which("bgzip")

    def _rewrite_stream(src_fh, dst_fh):
        for line in src_fh:
            if line.startswith(">"):
                rest = line[1:].strip()
                parts = rest.split(None, 1)
                tok = parts[0] if parts else ""
                base_tok = range_re.sub(r"\g<base>", tok)
                new_tok = base_tok if base_counts[base_tok] == 1 else tok
                if len(parts) > 1:
                    dst_fh.write(f">{new_tok} {parts[1]}\n")
                else:
                    dst_fh.write(f">{new_tok}\n")
            else:
                dst_fh.write(line)

    try:
        with _open_fasta_text(src_fa) as src_fh:
            if bgzip_bin:
                with tmp_fa.open("wb") as raw_out:
                    proc = subprocess.Popen(
                        [bgzip_bin, "-@", "2", "-c"],
                        stdin=subprocess.PIPE,
                        stdout=raw_out,
                        text=True,
                        encoding="utf-8",
                    )
                    assert proc.stdin is not None
                    _rewrite_stream(src_fh, proc.stdin)
                    proc.stdin.close()
                    rc = proc.wait()
                    if rc != 0:
                        raise subprocess.CalledProcessError(rc, [bgzip_bin, "-@", "2", "-c"])
            else:
                with gzip.open(tmp_fa, "wt", encoding="utf-8", compresslevel=6) as dst_fh:
                    _rewrite_stream(src_fh, dst_fh)
        os.replace(tmp_fa, out_fa)
    except Exception:
        if tmp_fa.exists():
            tmp_fa.unlink()
        raise

    return out_fa.resolve()


rule cactus_make_seqfile:
    input:
        fastas=_cactus_sample_inputs,
        metadata=config["metadata"],
    output:
        seqfile="analyses/cactus/{graph}/seqfile.tsv",
        seqfile_input="analyses/cactus/{graph}/seqfile.input.tsv",
    localrule: True
    run:
        ref_rec = resolve_reference_record()
        ref_seq_name = _cactus_ref_seq_name()
        if ref_rec is not None:
            ref_src_fa = resolve_assembly_fasta(ref_rec.sample)
            ref_out_name = f"reference.{ref_rec.sample}.fa.gz"
        else:
            ref_src_fa = Path(resolve_reference_fasta())
            safe_ref = re.sub(r"[^A-Za-z0-9._-]+", "_", ref_seq_name)
            ref_out_name = f"reference.{safe_ref}.fa.gz"

        seqfile_path = Path(output.seqfile)
        seqfile_path.parent.mkdir(parents=True, exist_ok=True)
        (seqfile_path.parent.parent / "logs").mkdir(parents=True, exist_ok=True)
        prepared_ref_fa = _prepare_cactus_reference_fasta(
            ref_src_fa,
            seqfile_path.parent / ref_out_name,
            set(ALL_CHROMOSOME),
        )

        lines = [f"{ref_seq_name}\t{prepared_ref_fa}\n"]
        for sample in determine_pangenome_samples(wildcards):
            rec = manifest_records[sample]
            if ref_rec is not None and rec.sample == ref_rec.sample:
                continue
            lines.append(
                f"{rec.animal_id}#{rec.haplotype}\t{resolve_assembly_fasta(rec.sample).resolve()}\n"
            )
        body = "".join(lines)
        seqfile_path.write_text(body, encoding="utf-8")
        Path(output.seqfile_input).write_text(body, encoding="utf-8")


rule cactus_preflight_qc:
    input:
        seqfile=rules.cactus_make_seqfile.output["seqfile_input"],
        fastas=_cactus_sample_inputs,
    output:
        report="analyses/cactus/{graph}/preflight_qc.tsv",
    params:
        qc_script=workflow.source_path("../scripts/cactus_preflight_qc.py"),
        ref_id=lambda wildcards: _cactus_ref_seq_name(),
        ref_contigs=" ".join(ALL_CHROMOSOME),
    localrule: True
    shell:
        """
python3 {params.qc_script} {input.seqfile} --reference "{params.ref_id}" --ref-contigs {params.ref_contigs} --out {output.report}
        """


# Recommended on HPC: run `snakemake ... cactus_prepare`, then submit directly with
# `sbatch scripts/run_cactus_pangenome_toil.sh <GRAPH>` to avoid nesting Toil inside Snakemake.
rule cactus_pangenome:
    input:
        seqfile=rules.cactus_make_seqfile.output["seqfile"],
        qc=rules.cactus_preflight_qc.output["report"],
        fastas=_cactus_sample_inputs,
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
        ref_id=lambda wildcards: _cactus_ref_seq_name(),
        ref_contigs=" ".join(ALL_CHROMOSOME),
    threads: 16
    resources:
        mem_mb_per_cpu=4000,
        runtime="120h",
    shell:
        """
REFERENCE="{params.ref_id}" REF_CONTIGS="{params.ref_contigs}" bash {params.launcher} {wildcards.graph}
        """
