"""K-mer profiling (jellyfish + GenomeScope2) and the per-sample genome size."""


rule jellyfish:
    input:
        unpack(trimmed_pair),
    output:
        jf=temp("results/{sample}/genomescope/{sample}.jf"),
        histo="results/{sample}/genomescope/{sample}.histo",
    params:
        k=config["kmer"]["k"],
        hash_size=config["kmer"]["hash_size"],
        histo_max=config["kmer"]["histo_max"],
    log:
        "logs/{sample}/jellyfish.log",
    threads: threads_for("jellyfish")
    resources:
        mem_mb=mem_mb_for("jellyfish"),
        runtime=runtime_for("jellyfish"),
    container:
        container_for("jellyfish")
    conda:
        "../envs/jellyfish.yaml"
    shell:
        """
        jellyfish count -C -m {params.k} -s {params.hash_size} -t {threads} \
            -o {output.jf} <(gzip -dc {input.r1}) <(gzip -dc {input.r2}) > {log} 2>&1
        jellyfish histo -t {threads} -h {params.histo_max} {output.jf} > {output.histo} 2>> {log}
        """


rule genomescope:
    input:
        "results/{sample}/genomescope/{sample}.histo",
    output:
        summary="results/{sample}/genomescope/summary.txt",
    params:
        outdir="results/{sample}/genomescope",
        k=config["kmer"]["k"],
        ploidy=config["kmer"]["ploidy"],
    log:
        "logs/{sample}/genomescope.log",
    threads: threads_for("genomescope")
    resources:
        mem_mb=mem_mb_for("genomescope"),
        runtime=runtime_for("genomescope"),
    container:
        container_for("genomescope")
    conda:
        "../envs/genomescope.yaml"
    shell:
        """
        genomescope2 -i {input} -o {params.outdir} -k {params.k} -p {params.ploidy} > {log} 2>&1
        """


def _genome_size_input(wildcards):
    if SAMPLES[wildcards.sample].get("genome_size"):
        return []
    return {"summary": f"results/{wildcards.sample}/genomescope/summary.txt"}


rule genome_size:
    """Genome size from the config, or GenomeScope2's estimate when config says 0."""
    input:
        unpack(_genome_size_input),
    output:
        "results/{sample}/stats/genome_size.txt",
    run:
        configured = SAMPLES[wildcards.sample].get("genome_size")
        if configured:
            size, source = int(configured), "config"
        else:
            size, source = parse_genomescope_haploid_length(input.summary), "genomescope2"
        Path(output[0]).write_text(f"{size}\t{source}\n")
