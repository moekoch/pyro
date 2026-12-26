"""Shared helpers: config validation, resource lookups, target lists."""

import json
import math
import re
import sys
from pathlib import Path

SAMPLES = config["samples"]
ASSEMBLERS = list(config["assemblers"])

KNOWN_ASSEMBLERS = {
    "platanus_allee",
    "soapdenovo2",
    "masurca",
    "abyss",
    "megahit",
    "spades",
}

# --------------------------------------------------------------------------- #
# Validate the config early, with messages a person can act on.
# --------------------------------------------------------------------------- #
_unknown = set(ASSEMBLERS) - KNOWN_ASSEMBLERS
if _unknown:
    raise ValueError(
        f"config 'assemblers' has unknown entries {sorted(_unknown)}; "
        f"choose from {sorted(KNOWN_ASSEMBLERS)}"
    )
for _s, _c in SAMPLES.items():
    if not re.fullmatch(r"[A-Za-z0-9_-]+", _s):
        raise ValueError(f"sample name {_s!r} may only use letters, digits, '_' or '-'")
    for _key in ("r1", "r2"):
        if not _c.get(_key):
            raise ValueError(f"sample {_s!r} is missing {_key!r}")


wildcard_constraints:
    sample="|".join(re.escape(s) for s in SAMPLES),
    asm="|".join(sorted(KNOWN_ASSEMBLERS)),
    n="1|2",


# --------------------------------------------------------------------------- #
# Resources
# --------------------------------------------------------------------------- #
def res(rule_name, key, default=None):
    """Look up config['resources'][rule_name][key]."""
    value = config["resources"].get(rule_name, {}).get(key, default)
    if value is None:
        raise KeyError(f"config resources.{rule_name}.{key} is not set")
    return value


def threads_for(rule_name):
    return int(res(rule_name, "threads", 1))


def mem_mb_for(rule_name):
    return int(res(rule_name, "mem_gb", 4)) * 1024


def runtime_for(rule_name):
    return int(res(rule_name, "runtime_min", 60))


def container_for(tool):
    return config["containers"][tool]


# --------------------------------------------------------------------------- #
# Inputs / targets
# --------------------------------------------------------------------------- #
def raw_reads(wildcards):
    c = SAMPLES[wildcards.sample]
    return {"r1": c["r1"], "r2": c["r2"]}


def trimmed(sample, n):
    return f"results/{sample}/reads/{sample}_R{n}.trimmed.fastq.gz"


def trimmed_pair(wildcards):
    return {"r1": trimmed(wildcards.sample, 1), "r2": trimmed(wildcards.sample, 2)}


def assembly_path(sample, asm):
    return f"results/{sample}/assembly/{asm}/{sample}.{asm}.fa"


def all_assemblies():
    return [assembly_path(s, a) for s in SAMPLES for a in ASSEMBLERS]


def reference_for(sample):
    return SAMPLES[sample].get("reference") or ""


def all_busco():
    out = [
        f"results/{s}/busco/{s}.{a}.short_summary.txt" for s in SAMPLES for a in ASSEMBLERS
    ]
    out += [
        f"results/{s}/busco/{s}.reference.short_summary.txt"
        for s in SAMPLES
        if reference_for(s)
    ]
    return out


# --------------------------------------------------------------------------- #
# Parsers used by run: blocks (kept here so they can be unit-tested)
# --------------------------------------------------------------------------- #
def parse_genomescope_haploid_length(summary_path):
    """Return the 'max' Genome Haploid Length (bp) from a GenomeScope2 summary.txt."""
    text = Path(summary_path).read_text()
    m = re.search(r"Genome Haploid Length\s+(\S+)\s*bp\s+(\S+)\s*bp", text)
    if not m:
        raise ValueError(
            f"{summary_path}: GenomeScope2 did not report a haploid length "
            "(model probably failed to fit, often from low coverage). "
            "Set genome_size for this sample in config/config.yaml."
        )
    values = [v.replace(",", "") for v in m.groups()]
    usable = [int(v) for v in values if v.isdigit()]
    if not usable:
        raise ValueError(
            f"{summary_path}: GenomeScope2 reported haploid length {values}. "
            "Set genome_size for this sample in config/config.yaml."
        )
    return max(usable)


def insert_size_from_fastp(fastp_json):
    """Mean, sd, and the fraction of pairs fastp could not size, from fastp JSON.

    fastp only sizes pairs whose reads overlap, so libraries with inserts longer
    than ~2x read length are under-represented and the estimate is biased low.
    """
    data = json.loads(Path(fastp_json).read_text())
    ins = data.get("insert_size", {})
    hist = ins.get("histogram", [])
    unknown = ins.get("unknown", 0)
    sized = sum(hist[1:])
    if sized == 0:
        return None, None, 1.0
    mean = sum(i * c for i, c in enumerate(hist) if i > 0) / sized
    var = sum(c * (i - mean) ** 2 for i, c in enumerate(hist) if i > 0) / sized
    return round(mean), max(1, round(math.sqrt(var))), unknown / (unknown + sized)
