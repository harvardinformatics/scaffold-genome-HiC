# scaffold-genome-HiC

Snakemake workflow to scaffold a contig assembly with Hi-C reads using
[YaHS](https://github.com/c-zhou/yahs), and to build Hi-C contact maps of the
scaffolds for viewing and manual curation in Juicebox.

Hi-C reads are aligned and processed following the
[Dovetail Omni-C pipeline](https://omni-c.readthedocs.io/en/latest/):

1. Index the contigs (`samtools faidx`, `bwa index`)
2. Align Hi-C reads, chimeric-read aware (`bwa mem -5SP -T0`)
3. Find valid pairs, sort, merge read pairs if there are several, and remove
   PCR/optical duplicates (`pairtools parse/sort/merge/dedup`). Only pairs
   uniquely mapped (MAPQ >= 40) on both sides and not duplicated are kept.
4. Split into a `.pairs` file and a coordinate-sorted BAM
   (`pairtools split`, `samtools sort`)
5. Scaffold the contigs with the BAM (`yahs`)
6. Make contact maps with `juicer pre` (from YaHS) and `juicer_tools pre`:
   - `<sample>.hic`: scaffolds, for viewing
   - `<sample>_JBAT.hic` + `<sample>_JBAT.assembly`: for manual curation with
     Juicebox Assembly Tools (optional, on by default)

All software comes from bioconda/conda-forge through per-rule conda
environments (`workflow/envs/`); nothing needs to be compiled. YaHS and its
`juicer` tool come from the `yahs` package, and `juicer_tools` (v2.20.00) from
the `juicertools` package.

## Requirements

- Snakemake >= 8 (developed with 9.27)
- conda >= 24.7.1 (required by Snakemake for `--sdm conda`). If the conda on
  your path is older, install a newer one into the Snakemake environment.
- For running on SLURM: `snakemake-executor-plugin-slurm`

For example:

```bash
mamba create -n snakemake -c conda-forge -c bioconda \
    snakemake snakemake-executor-plugin-slurm "conda>=24.7.1"
```

## Configuration

Edit [config/config.yaml](config/config.yaml):

| Key | Description |
|---|---|
| `sample` | Output prefix; results go in `results/<sample>/` |
| `contigs` | Contig assembly FASTA (plain or gzipped) |
| `hic_reads` | List of `r1`/`r2` FASTQ pairs (usually one; add more for several lanes/runs) |
| `tmpdir` | Directory for temporary sort files; empty = `$TMPDIR` on the compute node |
| `make_jbat` | Also make the JBAT contact map for manual curation (default `true`) |
| `params` | Options for bwa mem, pairtools parse, yahs and juicer_tools pre (separately for the scaffold and JBAT maps) |
| `resources` | `threads`, `mem_mb` and `runtime` (minutes) for each rule |

The sort steps (pairtools sort/merge, samtools sort, `juicer pre | sort`)
write temporary files about as large as their input, so point `tmpdir` at a
location with enough space if `$TMPDIR` on the nodes is small.

## Running

Run from the root of this repository (or a copy of it with your own
`config/config.yaml`). Check what will run with a dry run first:

```bash
snakemake -n
```

On the Harvard Cannon cluster, submit each rule as a SLURM job, with
partitions picked automatically from each rule's resources:

```bash
snakemake --sdm conda --executor slurm --jobs 50 \
    --slurm-partition-config /n/holylfs05/LABS/informatics/Everyone/internal-share/cannon-snakemake-cfg/cannon-snakemake.yml
```

Snakemake itself should keep running for the whole workflow (days for large
datasets), so start it inside `tmux`/`screen` or a long, low-resource job.
Conda environments are created in `.snakemake/conda/` on the first run; use
`--conda-prefix <dir>` to share them between runs.

To run locally instead (small data only): `snakemake --sdm conda --cores 8`.

## Outputs

In `results/<sample>/`:

| File | Description |
|---|---|
| `yahs/<sample>_scaffolds_final.fa` | Scaffolded assembly |
| `yahs/<sample>_scaffolds_final.agp` | Scaffold AGP |
| `yahs/<sample>_scaffolds_final.fa.fai`, `.chrom.sizes` | Scaffold index and sizes |
| `yahs/<sample>.bin` | YaHS binary links file (input to `juicer pre`) |
| `hic/<sample>.hic` | Contact map of the scaffolds |
| `hic/<sample>_JBAT.hic`, `hic/<sample>_JBAT.assembly` | Contact map and assembly file for JBAT curation |
| `hic/<sample>_JBAT.liftover.agp` | Needed by `juicer post` after curation |
| `hic/<sample>_JBAT.log` | `juicer pre` log, including the JBAT scale factor |
| `bam/<sample>.mapped.PT.bam` (+ `.bai`) | Coordinate-sorted alignments of the valid, deduplicated pairs (YaHS input) |
| `pairs/<sample>.mapped.pairs.gz` | The same valid, deduplicated pairs in .pairs format |
| `qc/<sample>.dedup.stats.txt` | pairtools pair and duplicate statistics |

Intermediate files (alignments, pairsams, sorted juicer text files) are
deleted once they are no longer needed. Logs for each step are in
`logs/<sample>/`.

## Manual curation with Juicebox (JBAT)

Load `<sample>_JBAT.hic` in Juicebox, then import `<sample>_JBAT.assembly`
(Assembly > Import Map Assembly). The `.hic` files are made with juicer_tools
2.20.00 (`.hic` format version 9), so use a Juicebox 2.x release; Juicebox 1.x
cannot open them.

If the assembly is larger than about 2 Gb, `juicer pre` scales the map so
Juicebox can load it. The scale factor is in `hic/<sample>_JBAT.log`
(`[I::main_pre] scale factor: N`); set it in Juicebox with
Assembly > Set Scale, or the map and assembly will not line up.

After curation, export the reviewed assembly (`<sample>_JBAT.review.assembly`)
and build the final AGP and FASTA with `juicer post`, using the `yahs` conda
environment:

```bash
juicer post -o <sample>_JBAT <sample>_JBAT.review.assembly \
    results/<sample>/hic/<sample>_JBAT.liftover.agp \
    results/<sample>/reference/<sample>.contigs.fa
```

This writes `<sample>_JBAT.FINAL.agp` and `<sample>_JBAT.FINAL.fa`.
