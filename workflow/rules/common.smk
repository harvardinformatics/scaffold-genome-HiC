import re

from snakemake.utils import validate


validate(config, schema="../schemas/config.schema.yaml")


SAMPLE = config["sample"]


def _read_units():
    """Map read-pair names to their {r1, r2} entries from the config."""
    units = {}
    for i, pair in enumerate(config["hic_reads"], start=1):
        name = pair.get("name", f"pair{i}")
        if name in units:
            raise ValueError(
                f"config hic_reads: read-pair name '{name}' is used more than once; "
                "give each pair a unique 'name'."
            )
        units[name] = pair
    return units


UNITS = _read_units()


wildcard_constraints:
    sample=re.escape(SAMPLE),
    unit="|".join(re.escape(u) for u in UNITS),


# ---------------------------------------------------------------------------
# Output paths (all relative to the working directory)
# ---------------------------------------------------------------------------
OUT = "results/{sample}"
LOGS = "logs/{sample}"

# Working copy of the contigs; samtools faidx, bwa index and yahs all expect
# their index files to sit next to the FASTA.
CONTIGS = f"{OUT}/reference/{{sample}}.contigs.fa"
BWA_INDEX = multiext(CONTIGS, ".amb", ".ann", ".bwt", ".pac", ".sa")

MAPPED_BAM = f"{OUT}/bam/{{sample}}.mapped.PT.bam"
YAHS_PREFIX = f"{OUT}/yahs/{{sample}}"
HIC_DIR = f"{OUT}/hic"


# ---------------------------------------------------------------------------
# Resources
# ---------------------------------------------------------------------------
def res(rule_name, key):
    """threads / mem_mb / runtime for a rule, from config['resources']."""
    try:
        return config["resources"][rule_name][key]
    except KeyError:
        raise ValueError(
            f"config resources: missing '{key}' for rule '{rule_name}'"
        ) from None


def mem_fraction(frac, per_thread=False):
    """Memory in MB to hand to a tool, as a fraction of the job's mem_mb.

    Leaves headroom for the tool's own overhead (and for other processes in
    the same pipe), so the job is not killed for exceeding its allocation.
    """

    def _mem(wildcards, threads, resources):
        mem = resources.mem_mb * frac
        if per_thread:
            mem /= max(threads, 1)
        return max(int(mem), 100)

    return _mem


def get_tmpdir(wildcards, resources):
    """Base directory for temporary files: config tmpdir, else Snakemake's.

    Rules that sort make a private directory under it with mktemp ($tmp) and
    remove it when the job exits, so concurrent jobs on a node don't collide.
    """
    return config.get("tmpdir") or resources.tmpdir


# ---------------------------------------------------------------------------
# Input functions
# ---------------------------------------------------------------------------
def get_reads(wildcards):
    pair = UNITS[wildcards.unit]
    return {"r1": pair["r1"], "r2": pair["r2"]}


def get_sorted_pairsam(wildcards):
    """Sorted pairsam to deduplicate: the single read pair's, or the merge."""
    if len(UNITS) == 1:
        (unit,) = UNITS
        return f"results/{wildcards.sample}/pairs/{wildcards.sample}.{unit}.sorted.pairsam"
    return f"results/{wildcards.sample}/pairs/{wildcards.sample}.merged.pairsam"


def get_final_outputs():
    targets = [
        f"{HIC_DIR}/{{sample}}.hic",
        f"{YAHS_PREFIX}_scaffolds_final.fa",
        f"{YAHS_PREFIX}_scaffolds_final.agp",
        f"{YAHS_PREFIX}_scaffolds_final.fa.fai",
        f"{YAHS_PREFIX}_scaffolds_final.chrom.sizes",
    ]
    if config.get("make_jbat", True):
        targets += [
            f"{HIC_DIR}/{{sample}}_JBAT.hic",
            f"{HIC_DIR}/{{sample}}_JBAT.assembly",
            f"{HIC_DIR}/{{sample}}_JBAT.liftover.agp",
            f"{HIC_DIR}/{{sample}}_JBAT.log",
        ]
    return [t.format(sample=SAMPLE) for t in targets]
