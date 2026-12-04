# Prepare the contig assembly: working copy, FASTA index/sizes, BWA index.


rule prep_reference:
    """Copy (or decompress) the contigs into results/ so that the index files
    made by samtools, bwa and yahs are written next to it and tracked by
    Snakemake, rather than next to the original FASTA."""
    input:
        config["contigs"],
    output:
        CONTIGS,
    log:
        f"{LOGS}/prep_reference.log",
    threads: res("prep_reference", "threads")
    resources:
        mem_mb=res("prep_reference", "mem_mb"),
        runtime=res("prep_reference", "runtime"),
    conda:
        "../envs/samtools.yaml"
    shell:
        """
        case {input:q} in
            *.gz|*.bgz) gzip -dc {input:q} > {output} 2> {log} ;;
            *) cp {input:q} {output} 2> {log} ;;
        esac
        """


rule faidx_contigs:
    """Index the contigs and write a sizes file (contig, length)."""
    input:
        CONTIGS,
    output:
        fai=f"{CONTIGS}.fai",
        genome=f"{OUT}/reference/{{sample}}.contigs.genome",
    log:
        f"{LOGS}/faidx_contigs.log",
    threads: res("faidx_contigs", "threads")
    resources:
        mem_mb=res("faidx_contigs", "mem_mb"),
        runtime=res("faidx_contigs", "runtime"),
    conda:
        "../envs/samtools.yaml"
    shell:
        """
        samtools faidx {input} 2> {log}
        cut -f1,2 {output.fai} > {output.genome}
        """


rule bwa_index:
    input:
        CONTIGS,
    output:
        BWA_INDEX,
    log:
        f"{LOGS}/bwa_index.log",
    threads: res("bwa_index", "threads")
    resources:
        mem_mb=res("bwa_index", "mem_mb"),
        runtime=res("bwa_index", "runtime"),
    conda:
        "../envs/bwa.yaml"
    shell:
        "bwa index {input} > {log} 2>&1"
