"""Assembly evaluation: BUSCO completeness, QUAST contiguity, MultiQC summary."""

BUSCO_LINEAGE = config["busco"]["lineage"]
BUSCO_DB = config["busco"]["download_path"]
BUSCO_LINEAGE_DIR = f"{BUSCO_DB}/lineages/{BUSCO_LINEAGE}"


localrules:
    busco_download,


rule busco_download:
    """Fetch the lineage once, so parallel BUSCO jobs never download concurrently.

    Local rule: runs on the submit host, which usually has internet access.
    """
    output:
        directory(BUSCO_LINEAGE_DIR),
    params:
        lineage=BUSCO_LINEAGE,
        db=BUSCO_DB,
    log:
        f"logs/busco_download.{BUSCO_LINEAGE}.log",
    container:
        container_for("busco")
    conda:
        "../envs/busco.yaml"
    shell:
        "busco --download {params.lineage} --download_path {params.db} > {log} 2>&1"


rule busco:
    input:
        fa="results/{sample}/assembly/{asm}/{sample}.{asm}.fa",
        lineage=BUSCO_LINEAGE_DIR,
    output:
        summary="results/{sample}/busco/{sample}.{asm}.short_summary.txt",
    params:
        outdir="results/{sample}/busco",
        name="{sample}.{asm}",
    log:
        "logs/{sample}/busco.{asm}.log",
    threads: threads_for("busco")
    resources:
        mem_mb=mem_mb_for("busco"),
        runtime=runtime_for("busco"),
    container:
        container_for("busco")
    conda:
        "../envs/busco.yaml"
    shell:
        """
        busco -i {input.fa} -m genome -l {input.lineage} --offline -c {threads} \
            -o {params.name} --out_path {params.outdir} -f > {log} 2>&1
        cp {params.outdir}/{params.name}/short_summary.specific.*.{params.name}.txt {output.summary}
        """


rule busco_reference:
    """BUSCO on the same-species reference, as a baseline for the assemblies."""
    input:
        fa=lambda wc: reference_for(wc.sample),
        lineage=BUSCO_LINEAGE_DIR,
    output:
        summary="results/{sample}/busco/{sample}.reference.short_summary.txt",
    params:
        outdir="results/{sample}/busco",
        name="{sample}.reference",
    log:
        "logs/{sample}/busco.reference.log",
    threads: threads_for("busco")
    resources:
        mem_mb=mem_mb_for("busco"),
        runtime=runtime_for("busco"),
    container:
        container_for("busco")
    conda:
        "../envs/busco.yaml"
    shell:
        """
        busco -i {input.fa} -m genome -l {input.lineage} --offline -c {threads} \
            -o {params.name} --out_path {params.outdir} -f > {log} 2>&1
        cp {params.outdir}/{params.name}/short_summary.specific.*.{params.name}.txt {output.summary}
        """


def _quast_inputs(wildcards):
    s = wildcards.sample
    d = {
        "asms": [assembly_path(s, a) for a in ASSEMBLERS],
        "gsize": f"results/{s}/stats/genome_size.txt",
    }
    if reference_for(s):
        d["ref"] = reference_for(s)
    return d


rule quast:
    input:
        unpack(_quast_inputs),
    output:
        tsv="results/{sample}/quast/report.tsv",
    params:
        outdir="results/{sample}/quast",
        labels=",".join(ASSEMBLERS),
        min_contig=config["quast"]["min_contig"],
        ref=lambda wc, input: f"-r {input.ref}" if "ref" in input.keys() else "",
    log:
        "logs/{sample}/quast.log",
    threads: threads_for("quast")
    resources:
        mem_mb=mem_mb_for("quast"),
        runtime=runtime_for("quast"),
    container:
        container_for("quast")
    conda:
        "../envs/quast.yaml"
    shell:
        """
        GS=$(cut -f1 {input.gsize})
        quast.py {input.asms} -l "{params.labels}" -o {params.outdir} -t {threads} \
            --eukaryote --min-contig {params.min_contig} --est-ref-size $GS {params.ref} \
            > {log} 2>&1
        """


rule multiqc:
    input:
        expand("results/{sample}/fastp/{sample}.fastp.json", sample=SAMPLES),
        expand(
            "results/{sample}/fastqc/{sample}_R{n}.trimmed_fastqc.zip",
            sample=SAMPLES,
            n=[1, 2],
        ),
        expand("results/{sample}/quast/report.tsv", sample=SAMPLES),
        all_busco(),
    output:
        "results/multiqc/multiqc_report.html",
    log:
        "logs/multiqc.log",
    threads: threads_for("multiqc")
    resources:
        mem_mb=mem_mb_for("multiqc"),
        runtime=runtime_for("multiqc"),
    container:
        container_for("multiqc")
    conda:
        "../envs/multiqc.yaml"
    shell:
        "multiqc -f -o results/multiqc results > {log} 2>&1"
