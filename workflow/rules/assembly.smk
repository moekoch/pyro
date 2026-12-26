"""De novo assemblers. Each writes results/{sample}/assembly/{asm}/{sample}.{asm}.fa.

Every assembler waits for read_summary, so low coverage is reported (or stops
the run, if coverage.fail_below is set) before any long job starts. Assemblers
work in results/{sample}/assembly/{asm}/work, which is deleted afterwards only
when cleanup_workdirs is true.
"""

CLEANUP = "true" if config.get("cleanup_workdirs") else "false"


def asm_inputs(wildcards):
    s = wildcards.sample
    return {
        "r1": trimmed(s, 1),
        "r2": trimmed(s, 2),
        "gsize": f"results/{s}/stats/genome_size.txt",
        "ins": f"results/{s}/stats/insert_size.txt",
        "summary": f"results/{s}/stats/read_summary.tsv",
    }


def asm_inputs_uncompressed(wildcards):
    d = asm_inputs(wildcards)
    d["r1"] = f"results/{wildcards.sample}/reads/{wildcards.sample}_R1.trimmed.fastq"
    d["r2"] = f"results/{wildcards.sample}/reads/{wildcards.sample}_R2.trimmed.fastq"
    return d


rule decompress_reads:
    """Plain FASTQ for assemblers that cannot read gzip; deleted once they finish."""
    input:
        "results/{sample}/reads/{sample}_R{n}.trimmed.fastq.gz",
    output:
        temp("results/{sample}/reads/{sample}_R{n}.trimmed.fastq"),
    log:
        "logs/{sample}/decompress_R{n}.log",
    resources:
        mem_mb=1024,
        runtime=240,
    container:
        container_for("fastp")
    conda:
        "../envs/fastp.yaml"
    shell:
        "gzip -dc {input} > {output} 2> {log}"


rule platanus_allee:
    input:
        unpack(asm_inputs),
    output:
        fa="results/{sample}/assembly/platanus_allee/{sample}.platanus_allee.fa",
        phased="results/{sample}/assembly/platanus_allee/{sample}.platanus_allee.allPhased.fa",
    params:
        work="results/{sample}/assembly/platanus_allee/work",
        mem_gb=res("platanus_allee", "mem_gb"),
        cleanup=CLEANUP,
    log:
        "logs/{sample}/platanus_allee.log",
    threads: threads_for("platanus_allee")
    resources:
        mem_mb=mem_mb_for("platanus_allee"),
        runtime=runtime_for("platanus_allee"),
    container:
        container_for("platanus_allee")
    shell:
        """
        set -euo pipefail
        R1=$(readlink -f {input.r1}); R2=$(readlink -f {input.r2}); LOG=$(readlink -f {log})
        OUT=$(readlink -f $(dirname {output.fa}))
        mkdir -p {params.work} && cd {params.work}

        platanus_allee assemble -o allee -f $R1 $R2 -t {threads} -m {params.mem_gb} -tmp . 2> $LOG
        platanus_allee phase -o allee -c allee_contig.fa -IP1 $R1 $R2 -t {threads} -tmp . 2>> $LOG
        platanus_allee consensus -o allee -c allee_consensusInput.fa -IP1 $R1 $R2 -t {threads} -tmp . 2>> $LOG

        cp allee_consensusScaffold.fa $OUT/{wildcards.sample}.platanus_allee.fa
        cp allee_allPhasedScaffold.fa $OUT/{wildcards.sample}.platanus_allee.allPhased.fa
        cd $OUT && if {params.cleanup}; then rm -rf work; fi
        """


rule soapdenovo2:
    input:
        unpack(asm_inputs_uncompressed),
    output:
        fa="results/{sample}/assembly/soapdenovo2/{sample}.soapdenovo2.fa",
    params:
        work="results/{sample}/assembly/soapdenovo2/work",
        k=config["soapdenovo2"]["kmer"],
        mode=config["soapdenovo2"]["mode"],
        read_len=config["read_length"],
        cleanup=CLEANUP,
    log:
        "logs/{sample}/soapdenovo2.log",
    threads: threads_for("soapdenovo2")
    resources:
        mem_mb=mem_mb_for("soapdenovo2"),
        runtime=runtime_for("soapdenovo2"),
    container:
        container_for("soapdenovo2")
    conda:
        "../envs/soapdenovo2.yaml"
    shell:
        """
        set -euo pipefail
        R1=$(readlink -f {input.r1}); R2=$(readlink -f {input.r2}); LOG=$(readlink -f {log})
        OUT=$(readlink -f $(dirname {output.fa}))
        GS=$(cut -f1 {input.gsize}); read INS SD < {input.ins}
        mkdir -p {params.work} && cd {params.work}

        cat > soap.config <<EOF
max_rd_len={params.read_len}
[LIB]
avg_ins=$INS
reverse_seq=0
asm_flags=3
rank=1
pair_num_cutoff=3
map_len=32
q1=$R1
q2=$R2
EOF

        if [ "{params.mode}" = "sparse" ]; then
            SOAPdenovo-127mer sparse_pregraph -s soap.config -K {params.k} -z $GS -R -p {threads} -o soap > $LOG 2>&1
            SOAPdenovo-127mer contig -g soap -R -p {threads} >> $LOG 2>&1
            SOAPdenovo-127mer map -s soap.config -g soap -p {threads} >> $LOG 2>&1
            SOAPdenovo-127mer scaff -g soap -F -p {threads} -N $GS >> $LOG 2>&1
        else
            SOAPdenovo-127mer all -s soap.config -K {params.k} -R -F -p {threads} -N $GS -o soap > $LOG 2>&1
        fi

        cp soap.scafSeq $OUT/{wildcards.sample}.soapdenovo2.fa
        cd $OUT && if {params.cleanup}; then rm -rf work; fi
        """


rule masurca:
    input:
        unpack(asm_inputs),
    output:
        fa="results/{sample}/assembly/masurca/{sample}.masurca.fa",
    params:
        work="results/{sample}/assembly/masurca/work",
        extra=config["masurca"]["extra_params"],
        cleanup=CLEANUP,
    log:
        "logs/{sample}/masurca.log",
    threads: threads_for("masurca")
    resources:
        mem_mb=mem_mb_for("masurca"),
        runtime=runtime_for("masurca"),
    container:
        container_for("masurca")
    conda:
        "../envs/masurca.yaml"
    shell:
        """
        set -euo pipefail
        R1=$(readlink -f {input.r1}); R2=$(readlink -f {input.r2}); LOG=$(readlink -f {log})
        OUT=$(readlink -f $(dirname {output.fa}))
        GS=$(cut -f1 {input.gsize}); read INS SD < {input.ins}
        JF=$(( GS * 20 ))
        mkdir -p {params.work} && cd {params.work}

        cat > masurca.config <<EOF
DATA
PE= pe $INS $SD $R1 $R2
END
PARAMETERS
EXTEND_JUMP_READS=0
GRAPH_KMER_SIZE=auto
USE_LINKING_MATES=1
USE_GRID=0
LHE_COVERAGE=25
MEGA_READS_ONE_PASS=0
LIMIT_JUMP_COVERAGE=300
CA_PARAMETERS=cgwErrorRate=0.15
CLOSE_GAPS=1
NUM_THREADS={threads}
JF_SIZE=$JF
SOAP_ASSEMBLY=0
FLYE_ASSEMBLY=0
{params.extra}
END
EOF

        masurca masurca.config > $LOG 2>&1
        bash assemble.sh >> $LOG 2>&1

        # The final scaffold file name has changed across MaSuRCA releases
        # (4.x: CA/primary.genome.scf.fasta or CA/primary.scf.fasta; 3.x: CA/final.genome.scf.fasta)
        FINAL=""
        for f in CA/primary.genome.scf.fasta CA/primary.scf.fasta CA/final.genome.scf.fasta; do
            if [ -s "$f" ]; then FINAL=$f; break; fi
        done
        if [ -z "$FINAL" ]; then echo "MaSuRCA final scaffolds not found under CA/" >> $LOG; exit 1; fi
        cp $FINAL $OUT/{wildcards.sample}.masurca.fa
        cd $OUT && if {params.cleanup}; then rm -rf work; fi
        """


rule abyss:
    input:
        unpack(asm_inputs),
    output:
        fa="results/{sample}/assembly/abyss/{sample}.abyss.fa",
    params:
        work="results/{sample}/assembly/abyss/work",
        k=config["abyss"]["kmer"],
        kc=config["abyss"]["kc"],
        H=config["abyss"]["H"],
        bloom_gb=config["abyss"]["bloom_gb"],
        cleanup=CLEANUP,
    log:
        "logs/{sample}/abyss.log",
    threads: threads_for("abyss")
    resources:
        mem_mb=mem_mb_for("abyss"),
        runtime=runtime_for("abyss"),
    container:
        container_for("abyss")
    conda:
        "../envs/abyss.yaml"
    shell:
        """
        set -euo pipefail
        R1=$(readlink -f {input.r1}); R2=$(readlink -f {input.r2}); LOG=$(readlink -f {log})
        OUT=$(readlink -f $(dirname {output.fa}))
        GS=$(cut -f1 {input.gsize})
        B={params.bloom_gb}
        if [ "$B" = "0" ]; then B=$(( GS * 16 / 1000000000 + 1 )); fi
        if [ "$B" -lt 2 ]; then B=2; fi
        mkdir -p {params.work} && cd {params.work}

        abyss-pe name=abyss k={params.k} B=${{B}}G H={params.H} kc={params.kc} \
            j={threads} v=-v in="$R1 $R2" > $LOG 2>&1

        cp -L abyss-scaffolds.fa $OUT/{wildcards.sample}.abyss.fa
        cd $OUT && if {params.cleanup}; then rm -rf work; fi
        """


rule megahit:
    input:
        unpack(asm_inputs),
    output:
        fa="results/{sample}/assembly/megahit/{sample}.megahit.fa",
    params:
        work="results/{sample}/assembly/megahit/work",
        mem_bytes=int(res("megahit", "mem_gb") * 0.9 * 1e9),
        cleanup=CLEANUP,
    log:
        "logs/{sample}/megahit.log",
    threads: threads_for("megahit")
    resources:
        mem_mb=mem_mb_for("megahit"),
        runtime=runtime_for("megahit"),
    container:
        container_for("megahit")
    conda:
        "../envs/megahit.yaml"
    shell:
        """
        set -euo pipefail
        rm -rf {params.work}
        megahit -1 {input.r1} -2 {input.r2} -t {threads} -m {params.mem_bytes} \
            -o {params.work} > {log} 2>&1
        cp {params.work}/final.contigs.fa {output.fa}
        if {params.cleanup}; then rm -rf {params.work}; fi
        """


rule spades:
    input:
        unpack(asm_inputs),
    output:
        fa="results/{sample}/assembly/spades/{sample}.spades.fa",
    params:
        work="results/{sample}/assembly/spades/work",
        mem_gb=res("spades", "mem_gb"),
        cleanup=CLEANUP,
    log:
        "logs/{sample}/spades.log",
    threads: threads_for("spades")
    resources:
        mem_mb=mem_mb_for("spades"),
        runtime=runtime_for("spades"),
    container:
        container_for("spades")
    conda:
        "../envs/spades.yaml"
    shell:
        """
        set -euo pipefail
        spades.py -1 {input.r1} -2 {input.r2} -t {threads} -m {params.mem_gb} \
            -o {params.work} > {log} 2>&1
        cp {params.work}/scaffolds.fasta {output.fa}
        if {params.cleanup}; then rm -rf {params.work}; fi
        """
