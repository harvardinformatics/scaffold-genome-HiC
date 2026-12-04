# Description
This is a snakemake workflow to align and process Hi-C reads (roughly based on the pipeline from Dovetail Genomics), which is then used to scaffold a contig genome assembly using YaHS.

It is intended to be run on the Harvard Cannon HPC as a series of SLURM jobs, using the config file for partition autoselection (stored on cluster at `/n/holylfs05/LABS/informatics/Everyone/internal-share/cannon-snakemake-cfg/cannon-snakemake.yml`). 

The rules should use `conda` environments, or singularity images if available.

# Workflow

from config file:
- path to reference genome of contigs
- paths to hic reads files
- sample name to use as output prefix

rule all: out.hic

wildcards: sample name (from config file)

rule prealign: index initial contig genome and get sizes file
in: contigs.fa
out: .fai index, .genome sizes file
env: samtools
```
samtools index contigs.fa
cut -f1,2 contigs.fa.fai > contigs.genome
```

rule bwa_index: make bwa index
in: contigs.fa
out: BWA index
NOTE: index command does not specify out file, defaults to input fasta filename in same dir as input contigs; however, is required for alignment step (alignment will look for index suffixes)
env: bwa
```
bwa index contigs.fa
```

rule align_reads: map with BWA (chimeric read-aware)
in: contigs.fa, hic sequencing reads
out: aligned.sam
```
bwa mem -5SP -T0 -t<threads> contigs.fa <R1.fastq> <R2.fastq> -o <aligned.sam>
```

rule parse_pairs: find valid read pairs (high mapq, no unmapped pairs or invalid chimeric pairs)
in: contigs.fa, aligned.sam
out: temporary(parsed.pairsam)
env: pairtools
```
pairtools parse --min-mapq 40 --walks-policy 5unique --max-inter-align-gap 30 --nproc-in <cores> \
--nproc-out <cores> --chroms-path contigs.fa <aligned.sam> > <parsed.pairsam>
```

rule sort_pairs:
in: parsed.pairsam
out: temporary(sorted.pairsam) 
env: pairtools
```
pairtools sort --nproc <cores> --tmpdir=<path/to/tmpdir> <parsed.pairsam> > <sorted.pairsam>
```

rule dedup_pairs: remove optical/PCR duplicates
in: sorted.pairsam
out: temporary(dedup.pairsam)
env: pairtools
```
pairtools dedup --nproc-in <cores> --nproc-out <cores> --mark-dups --output-stats <stats.txt> \
--output <dedup.pairsam> <sorted.pairsam>
```

rule split_pairs: split the pairsam file into SAM/BAM and .pair files
in: dedup.pairsam
out: temporary(unsorted BAM), mapped.pairs
env: pairtools
```
pairtools split --nproc-in <cores> --nproc-out <cores> --output-pairs <mapped.pairs> \
--output-sam <unsorted.bam> <dedup.pairsam>
```

rule sort_bam: sort and index to get final bam file
in: unsorted bam
out: sorted.bam, sorted.bam.bai
env: samtools
```
samtools sort --write-index -@<threads> -T <path/to/tmpdir/tempfile.bam>-o <mapped.PT.bam> <unsorted.bam>
```

rule run_yahs: scaffold the genome using the BAM file
in: sorted BAM, contigs.fa
out: scaffolds.fasta, scaffolds_final.agp, hic-to-contigs.bin
software: source code from yahs.git (require compilation); unsure if docker/singularity container alternative exists
```
yahs contigs.fa sorted.bam
```

rule juicer_bin: use juicer pre utility with BIN file to get file of sorted alignments
in: hic-to-contigs.bin, scaffolds_final.agp, contigs.fa.fai
out: alignments_sorted.txt
software: juicer_pre, available as part of yahs
```
(juicer pre hic-to-contigs.bin scaffolds_final.agp contigs.fa.fai | sort -k2,2d -k6,6d -T <tempdir> --parallel=<threads> -S<mem> | awk 'NF' > alignments_sorted.txt.part) && (mv alignments_sorted.txt.part alignments_sorted.txt)
```

rule juicer_contact_map: use juicer_tools to make .hic contact map for visualization/manual curation
in: alignments_sorted.txt, output file name, contigs.genome
out: out.hic
software: juicer_tools .jar file, available from juicer; unsure if docker/singularity container alternative exists
```
(java -jar -Xmx32G juicer_tools.1.9.9_jcuda.0.8.jar pre alignments_sorted.txt out.hic.part scaffolds_final.chrom.sizes) && (mv out.hic.part out.hic)
```