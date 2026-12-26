Pyro (Illumina-only branch)
===========================

A Snakemake workflow for **de novo assembly of paired-end Illumina reads**,
built to compare several assemblers side by side on the same trimmed reads.
It covers several samples (species) in one run.

This branch is a cut-down rewrite of [Pyro](https://github.com/genomeassembler/pyro)
by Dean Southwood et al. It keeps the original idea (run many assemblers and score
them the same way) and drops the long-read, hybrid and polishing parts. Those
need the original authors' Singularity image, which was never published, plus
paths on their HPC system. The full upstream pipeline is still on `main`.

What it does
------------

For each sample in `config/config.yaml`:

1. **Read QC**: `fastp` (adapter/quality trimming), then `FastQC` on the trimmed reads.
2. **Coverage and insert size**: post-trimming yield divided by genome size, plus
   an insert-size estimate. If coverage is too low, this is reported (or the
   run stops) *before* any assembler starts.
3. **Genome profiling**: `jellyfish` + `GenomeScope2` estimate genome size and
   heterozygosity when `genome_size` is 0.
4. **Assembly** with any of:
   - Platanus-allee
   - SOAPdenovo2
   - MaSuRCA
   - ABySS
   - MEGAHIT
   - SPAdes
5. **Evaluation**:
   - `BUSCO` (mollusca lineage) on every assembly, and on the reference if one is given
   - `QUAST` comparing all assemblies of a sample
   - a `MultiQC` report over everything

Outputs land in `results/<sample>/...`, logs in `logs/<sample>/...`, and the
combined report in `results/multiqc/multiqc_report.html`.

Requirements
------------

- **Linux** (an HPC cluster or a Linux workstation; on Windows use WSL2).
- **Apptainer** (formerly Singularity) for containers, *or* conda/mamba for per-rule envs.
- **Snakemake 8 or 9**:

  ```bash
  conda env create -f environment.yaml
  conda activate pyro
  ```

- **Platanus-allee** has no Bioconda package. Build its container once:

  ```bash
  mkdir -p containers
  apptainer build containers/platanus-allee.sif workflow/containers/platanus-allee.def
  ```

  If you use conda mode, put a `platanus_allee` binary on your `PATH` instead.
  You can also just remove `platanus_allee` from `assemblers`.

Setup
-----

1. Edit `config/config.yaml`:
   - Set `r1`/`r2` for each sample.
   - Set `genome_size` (bp) where it's known, otherwise leave it at 0 for GenomeScope2.
   - Set `reference` for samples that have a same-species reference genome.
2. Check `resources` (threads / memory / wall time per tool) against your hardware.
3. For SLURM, set `slurm_account` and `slurm_partition` in `profiles/slurm/config.yaml`.

Running
-------

Start with QC only. It is cheap, and it tells you whether de novo assembly is
worth running:

```bash
snakemake --profile profiles/local qc
cat results/*/stats/read_summary.tsv
```

Then run everything:

```bash
snakemake --profile profiles/local -n    # dry run: list planned jobs
snakemake --profile profiles/local       # one machine
snakemake --profile profiles/slurm       # SLURM cluster
```

To run one assembler for one sample:

```bash
snakemake --profile profiles/local results/Mcathayensis/assembly/masurca/Mcathayensis.masurca.fa
```

Notes for large (~1.5 Gb) snail genomes
---------------------------------------

- **Check coverage first.** The *Cipangopaludina (Margarya) cathayensis*
  reference is 1.48 Gb (Ma et al. 2023, *Genes* 14:1365), so coverage depends
  heavily on the run.
  - The *M. cathayensis* library (NextSeq 2000, 2x151) is about 112 M read pairs,
    or about 34 Gb. That is roughly 23x before trimming.
  - A single MiSeq 2x150 run (4-8 Gb) would be only 3-5x.
  - De novo short-read assembly works best at about 30x or more
    (`coverage.warn_below`). At about 20x, expect a usable but fragmented assembly.
  - GenomeScope2 cannot fit its model at very low coverage. If it fails, set
    `genome_size` explicitly.
  - For species with a reference, a reference-guided assembly (bowtie2 + samtools)
    is a useful comparison.
- **NextSeq / NovaSeq reads** often end in runs of poly-G. The default fastp
  arguments trim them (`--trim_poly_g`).
- **Insert size.** fastp can only size read pairs that overlap. If most inserts
  are longer than about 2x read length, its estimate is biased low, and
  `read_summary.tsv` says so. For a better number, map a subset of reads to a
  reference with bowtie2 and run `samtools stats`. Then set `insert_mean` and
  `insert_sd` in the config. MaSuRCA and SOAPdenovo2 use this value.
- **Memory.** Lower-memory options:
  - ABySS (Bloom filter, about 16x genome size)
  - MEGAHIT
  - SOAPdenovo2 in `sparse` mode

  MaSuRCA and Platanus-allee typically need several hundred GB for a genome
  this size. SPAdes is not designed for Gb-scale genomes.
- **Heterozygosity.** Check `results/<sample>/genomescope/summary.txt`. If
  heterozygosity is around 1% or higher, Platanus-allee's phased output
  (`*.allPhased.fa`) and consensus output are usually much better than the
  other assemblers.
- **PacBio HiFi (Japanese mystery snail).** Not handled here. Use hifiasm on the
  HiFi reads (`samtools fastq` the BAM first). For a hybrid assembly, use
  MaSuRCA with `-r`.

Layout
------

```
config/config.yaml            samples, assemblers, parameters, resources, containers
workflow/Snakefile            entry point (targets: all, qc)
workflow/rules/*.smk          qc, kmer, assembly, evaluate, common helpers
workflow/envs/*.yaml          pinned conda envs (same versions as the containers)
workflow/containers/          Apptainer recipe for Platanus-allee
profiles/{local,slurm}/       Snakemake 8+ profiles
```

Citations
---------

If you use these results, cite the tools you report. These include:

- fastp
- FastQC
- Jellyfish
- GenomeScope 2.0
- the assembler(s) you report
- BUSCO
- QUAST
- MultiQC

Also cite the original Pyro pipeline: Southwood D, Rane RV, Lee SF, Oakeshott JG,
Ranganathan S, "Pyro: A Comprehensive Pipeline for Eukaryotic Genome Assembly".
