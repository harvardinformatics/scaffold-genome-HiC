# Align Hi-C reads and process them into valid, deduplicated pairs
# (roughly following the Dovetail Omni-C pipeline).
# Each read pair ("unit") is aligned, parsed and sorted separately; with more
# than one unit, the sorted pairsams are merged before deduplication.


rule align_reads:
    """Chimeric-read-aware mapping with bwa mem. Written as a (fast-compressed)
    BAM instead of SAM to save disk; pairtools reads BAM directly."""
    input:
        unpack(get_reads),
        fa=CONTIGS,
        idx=BWA_INDEX,
    output:
        temp(f"{OUT}/align/{{sample}}.{{unit}}.bam"),
    log:
        f"{LOGS}/align_reads.{{unit}}.log",
    params:
        extra=config["params"]["bwa_mem"],
    threads: res("align_reads", "threads")
    resources:
        mem_mb=res("align_reads", "mem_mb"),
        runtime=res("align_reads", "runtime"),
    conda:
        "../envs/bwa.yaml"
    shell:
        "(bwa mem {params.extra} -t {threads} {input.fa} {input.r1:q} {input.r2:q}"
        " | samtools view -1 -o {output} -) 2> {log}"


rule parse_pairs:
    """Find valid read pairs (high mapq, no unmapped or invalid chimeric pairs)."""
    input:
        bam=f"{OUT}/align/{{sample}}.{{unit}}.bam",
        genome=f"{OUT}/reference/{{sample}}.contigs.genome",
    output:
        temp(f"{OUT}/pairs/{{sample}}.{{unit}}.parsed.pairsam"),
    log:
        f"{LOGS}/parse_pairs.{{unit}}.log",
    params:
        extra=config["params"]["pairtools_parse"],
    threads: res("parse_pairs", "threads")
    resources:
        mem_mb=res("parse_pairs", "mem_mb"),
        runtime=res("parse_pairs", "runtime"),
    conda:
        "../envs/pairtools.yaml"
    shell:
        "pairtools parse {params.extra}"
        " --nproc-in {threads} --nproc-out {threads}"
        " --chroms-path {input.genome}"
        " -o {output} {input.bam} 2> {log}"


rule sort_pairs:
    input:
        f"{OUT}/pairs/{{sample}}.{{unit}}.parsed.pairsam",
    output:
        temp(f"{OUT}/pairs/{{sample}}.{{unit}}.sorted.pairsam"),
    log:
        f"{LOGS}/sort_pairs.{{unit}}.log",
    params:
        tmpdir=get_tmpdir,
        mem=mem_fraction(0.8),
    threads: res("sort_pairs", "threads")
    resources:
        mem_mb=res("sort_pairs", "mem_mb"),
        runtime=res("sort_pairs", "runtime"),
    conda:
        "../envs/pairtools.yaml"
    shell:
        """
        mkdir -p {params.tmpdir:q}
        tmp=$(mktemp -d {params.tmpdir:q}/scaffold-hic.XXXXXX)
        trap 'rm -rf "$tmp"' EXIT
        pairtools sort --nproc {threads} --memory {params.mem}M \\
            --tmpdir "$tmp" -o {output} {input} 2> {log}
        """


rule merge_pairs:
    """Only used when there is more than one read pair in the config."""
    input:
        expand(
            f"{OUT}/pairs/{{sample}}.{{unit}}.sorted.pairsam",
            unit=UNITS,
            allow_missing=True,
        ),
    output:
        temp(f"{OUT}/pairs/{{sample}}.merged.pairsam"),
    log:
        f"{LOGS}/merge_pairs.log",
    params:
        tmpdir=get_tmpdir,
        mem=mem_fraction(0.8),
    threads: res("merge_pairs", "threads")
    resources:
        mem_mb=res("merge_pairs", "mem_mb"),
        runtime=res("merge_pairs", "runtime"),
    conda:
        "../envs/pairtools.yaml"
    shell:
        """
        mkdir -p {params.tmpdir:q}
        tmp=$(mktemp -d {params.tmpdir:q}/scaffold-hic.XXXXXX)
        trap 'rm -rf "$tmp"' EXIT
        pairtools merge --nproc {threads} --memory {params.mem}M \\
            --tmpdir "$tmp" -o {output} {input} 2> {log}
        """


rule dedup_pairs:
    """Remove optical/PCR duplicates. As --output-dups and --output-unmapped
    are not given, duplicates and pairs with an unmapped or low-MAPQ side are
    dropped: only pairs uniquely mapped on both sides go on to the BAM/pairs."""
    input:
        get_sorted_pairsam,
    output:
        pairsam=temp(f"{OUT}/pairs/{{sample}}.dedup.pairsam"),
        stats=f"{OUT}/qc/{{sample}}.dedup.stats.txt",
    log:
        f"{LOGS}/dedup_pairs.log",
    threads: res("dedup_pairs", "threads")
    resources:
        mem_mb=res("dedup_pairs", "mem_mb"),
        runtime=res("dedup_pairs", "runtime"),
    conda:
        "../envs/pairtools.yaml"
    shell:
        "pairtools dedup --nproc-in {threads} --nproc-out {threads} --mark-dups"
        " --output-stats {output.stats} --output {output.pairsam} {input} 2> {log}"


rule split_pairs:
    """Split the pairsam into a .pairs file and an (unsorted) BAM."""
    input:
        f"{OUT}/pairs/{{sample}}.dedup.pairsam",
    output:
        pairs=f"{OUT}/pairs/{{sample}}.mapped.pairs.gz",
        bam=temp(f"{OUT}/bam/{{sample}}.unsorted.bam"),
    log:
        f"{LOGS}/split_pairs.log",
    threads: res("split_pairs", "threads")
    resources:
        mem_mb=res("split_pairs", "mem_mb"),
        runtime=res("split_pairs", "runtime"),
    conda:
        "../envs/pairtools.yaml"
    shell:
        "pairtools split --nproc-in {threads} --nproc-out {threads}"
        " --output-pairs {output.pairs} --output-sam {output.bam} {input} 2> {log}"


rule sort_bam:
    """Coordinate-sort and index to get the final BAM."""
    input:
        f"{OUT}/bam/{{sample}}.unsorted.bam",
    output:
        bam=MAPPED_BAM,
        bai=f"{MAPPED_BAM}.bai",
    log:
        f"{LOGS}/sort_bam.log",
    params:
        tmpdir=get_tmpdir,
        mem_per_thread=mem_fraction(0.75, per_thread=True),
    threads: res("sort_bam", "threads")
    resources:
        mem_mb=res("sort_bam", "mem_mb"),
        runtime=res("sort_bam", "runtime"),
    conda:
        "../envs/samtools.yaml"
    shell:
        """
        mkdir -p {params.tmpdir:q}
        tmp=$(mktemp -d {params.tmpdir:q}/scaffold-hic.XXXXXX)
        trap 'rm -rf "$tmp"' EXIT
        samtools sort -@ {threads} -m {params.mem_per_thread}M \\
            -T "$tmp/{wildcards.sample}" --write-index \\
            -o {output.bam}##idx##{output.bai} {input} 2> {log}
        """
