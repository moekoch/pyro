"""Read trimming/QC, coverage gate and insert-size estimate."""


rule fastp:
    input:
        unpack(raw_reads),
    output:
        r1="results/{sample}/reads/{sample}_R1.trimmed.fastq.gz",
        r2="results/{sample}/reads/{sample}_R2.trimmed.fastq.gz",
        json="results/{sample}/fastp/{sample}.fastp.json",
        html="results/{sample}/fastp/{sample}.fastp.html",
    params:
        extra=config["fastp"]["extra"],
    log:
        "logs/{sample}/fastp.log",
    threads: threads_for("fastp")
    resources:
        mem_mb=mem_mb_for("fastp"),
        runtime=runtime_for("fastp"),
    container:
        container_for("fastp")
    conda:
        "../envs/fastp.yaml"
    shell:
        # fastp caps worker threads at 16
        """
        fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} \
            -j {output.json} -h {output.html} \
            -w $(( {threads} > 16 ? 16 : {threads} )) {params.extra} > {log} 2>&1
        """


rule fastqc:
    input:
        "results/{sample}/reads/{sample}_R{n}.trimmed.fastq.gz",
    output:
        html="results/{sample}/fastqc/{sample}_R{n}.trimmed_fastqc.html",
        zip="results/{sample}/fastqc/{sample}_R{n}.trimmed_fastqc.zip",
    log:
        "logs/{sample}/fastqc_R{n}.log",
    threads: threads_for("fastqc")
    resources:
        mem_mb=mem_mb_for("fastqc"),
        runtime=runtime_for("fastqc"),
    container:
        container_for("fastqc")
    conda:
        "../envs/fastqc.yaml"
    shell:
        "fastqc -t {threads} -o results/{wildcards.sample}/fastqc {input} > {log} 2>&1"


rule read_summary:
    """Post-trimming yield, coverage and insert size; stops early if coverage is too low."""
    input:
        json="results/{sample}/fastp/{sample}.fastp.json",
        gsize="results/{sample}/stats/genome_size.txt",
    output:
        tsv="results/{sample}/stats/read_summary.tsv",
        ins="results/{sample}/stats/insert_size.txt",
    log:
        "logs/{sample}/read_summary.log",
    run:
        sample = wildcards.sample
        c = SAMPLES[sample]
        data = json.loads(Path(input.json).read_text())
        after = data["summary"]["after_filtering"]
        bases = int(after["total_bases"])
        pairs = int(after["total_reads"]) // 2
        gsize = int(Path(input.gsize).read_text().split()[0])
        cov = bases / gsize

        mean, sd, unknown = insert_size_from_fastp(input.json)
        if c.get("insert_mean"):
            mean, sd, source = int(c["insert_mean"]), int(c.get("insert_sd") or max(1, int(c["insert_mean"]) // 10)), "config"
        elif mean is None:
            mean, sd, source = 300, 50, "fallback (fastp could not size any pair)"
        else:
            source = f"fastp overlap ({unknown:.0%} of pairs too long to size)"

        notes = []
        warn_below = float(config["coverage"]["warn_below"])
        fail_below = float(config["coverage"]["fail_below"])
        if cov < warn_below:
            notes.append(
                f"WARNING: {cov:.1f}x coverage is below {warn_below:g}x; de novo "
                "assemblies will be highly fragmented. Consider more sequencing "
                "or reference-guided assembly."
            )
        if unknown > 0.5 and not c.get("insert_mean"):
            notes.append(
                "WARNING: most pairs do not overlap, so the fastp insert size is "
                "biased low. Measure it by mapping reads to a reference "
                "(bowtie2 + samtools stats) and set insert_mean/insert_sd."
            )

        with open(output.tsv, "w") as fh:
            fh.write("sample\tread_pairs\tbases\tgenome_size\tcoverage\tinsert_mean\tinsert_sd\tinsert_source\n")
            fh.write(f"{sample}\t{pairs}\t{bases}\t{gsize}\t{cov:.2f}\t{mean}\t{sd}\t{source}\n")
            for note in notes:
                fh.write(f"# {note}\n")
        Path(output.ins).write_text(f"{mean} {sd}\n")
        with open(log[0], "w") as fh:
            fh.write(f"{sample}: {pairs} pairs, {bases} bp, {cov:.2f}x of {gsize} bp; insert {mean}+-{sd} ({source})\n")
            for note in notes:
                fh.write(note + "\n")
        for note in notes:
            print(f"[{sample}] {note}", file=sys.stderr)

        if fail_below and cov < fail_below:
            Path(output.tsv).unlink()
            Path(output.ins).unlink()
            raise ValueError(
                f"[{sample}] coverage {cov:.1f}x is below coverage.fail_below "
                f"({fail_below:g}x); stopping before assembly."
            )
