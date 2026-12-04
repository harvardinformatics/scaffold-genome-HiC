# Scaffold with YaHS, then build Hi-C contact maps for the scaffolds.
#
# Contact-map chromosome sizes are taken from the PRE_C_SIZE lines that
# `juicer pre` writes to its log, not from the scaffold FASTA index: if a
# scaffold is longer than 2^31-1 bp (or, for JBAT, the assembly is > ~2 Gb),
# juicer pre scales its coordinates and the sizes must be scaled to match.


rule run_yahs:
    input:
        fa=CONTIGS,
        fai=f"{CONTIGS}.fai",  # yahs looks for <contigs.fa>.fai
        bam=MAPPED_BAM,
    output:
        fa=f"{YAHS_PREFIX}_scaffolds_final.fa",
        agp=f"{YAHS_PREFIX}_scaffolds_final.agp",
        bin=f"{YAHS_PREFIX}.bin",
    log:
        f"{LOGS}/run_yahs.log",
    params:
        prefix=lambda wildcards: YAHS_PREFIX.format(sample=wildcards.sample),
        extra=config["params"]["yahs"],
    threads: res("run_yahs", "threads")
    resources:
        mem_mb=res("run_yahs", "mem_mb"),
        runtime=res("run_yahs", "runtime"),
    conda:
        "../envs/yahs.yaml"
    shell:
        "yahs {params.extra} -o {params.prefix} {input.fa} {input.bam} > {log} 2>&1"


rule faidx_scaffolds:
    """Index the final scaffolds and write a sizes file (scaffold, length)."""
    input:
        f"{YAHS_PREFIX}_scaffolds_final.fa",
    output:
        fai=f"{YAHS_PREFIX}_scaffolds_final.fa.fai",
        sizes=f"{YAHS_PREFIX}_scaffolds_final.chrom.sizes",
    log:
        f"{LOGS}/faidx_scaffolds.log",
    threads: res("faidx_scaffolds", "threads")
    resources:
        mem_mb=res("faidx_scaffolds", "mem_mb"),
        runtime=res("faidx_scaffolds", "runtime"),
    conda:
        "../envs/samtools.yaml"
    shell:
        """
        samtools faidx {input} 2> {log}
        cut -f1,2 {output.fai} > {output.sizes}
        """


# ---------------------------------------------------------------------------
# Contact map of the scaffolds, for viewing
# ---------------------------------------------------------------------------
rule juicer_bin:
    """Convert the YaHS BIN file to sorted alignments for juicer_tools pre."""
    input:
        bin=f"{YAHS_PREFIX}.bin",
        agp=f"{YAHS_PREFIX}_scaffolds_final.agp",
        fai=f"{CONTIGS}.fai",
    output:
        txt=temp(f"{HIC_DIR}/{{sample}}.alignments_sorted.txt"),
        sizes=f"{HIC_DIR}/{{sample}}.juicer_pre.chrom.sizes",
    log:
        f"{LOGS}/juicer_bin.log",
    params:
        tmpdir=get_tmpdir,
        mem=mem_fraction(0.8),
    threads: res("juicer_bin", "threads")
    resources:
        mem_mb=res("juicer_bin", "mem_mb"),
        runtime=res("juicer_bin", "runtime"),
    conda:
        "../envs/yahs.yaml"
    shell:
        """
        mkdir -p {params.tmpdir:q}
        tmp=$(mktemp -d {params.tmpdir:q}/scaffold-hic.XXXXXX)
        trap 'rm -rf "$tmp"' EXIT
        juicer pre {input.bin} {input.agp} {input.fai} 2> {log} \\
            | LC_ALL=C sort -k2,2d -k6,6d -T "$tmp" --parallel={threads} -S {params.mem}M \\
            | awk 'NF' > {output.txt}
        grep '^PRE_C_SIZE' {log} | awk '{{print $2"\\t"$3}}' > {output.sizes}
        """


rule juicer_contact_map:
    """Make the .hic contact map for viewing in Juicebox."""
    input:
        txt=f"{HIC_DIR}/{{sample}}.alignments_sorted.txt",
        sizes=f"{HIC_DIR}/{{sample}}.juicer_pre.chrom.sizes",
    output:
        f"{HIC_DIR}/{{sample}}.hic",
    log:
        f"{LOGS}/juicer_contact_map.log",
    params:
        tmpdir=get_tmpdir,
        xmx=mem_fraction(0.85),
        extra=config["params"]["juicer_tools_pre"],
    threads: res("juicer_contact_map", "threads")
    resources:
        mem_mb=res("juicer_contact_map", "mem_mb"),
        runtime=res("juicer_contact_map", "runtime"),
    conda:
        "../envs/juicertools.yaml"
    shell:
        """
        mkdir -p {params.tmpdir:q}
        tmp=$(mktemp -d {params.tmpdir:q}/scaffold-hic.XXXXXX)
        trap 'rm -rf "$tmp"' EXIT
        juicer_tools -Xmx{params.xmx}m -Djava.awt.headless=true \\
            -Djava.io.tmpdir="$tmp" \\
            pre {params.extra} {input.txt} {output} {input.sizes} > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Contact map for manual curation with Juicebox Assembly Tools (JBAT)
# ---------------------------------------------------------------------------
rule juicer_bin_jbat:
    """juicer pre in assembly mode. Besides the links file, writes the
    .assembly file to load into JBAT with the .hic, and the liftover AGP
    needed by `juicer post` after curation. The log (copied to results/)
    reports the scale factor to set in Juicebox for assemblies > ~2 Gb."""
    input:
        bin=f"{YAHS_PREFIX}.bin",
        agp=f"{YAHS_PREFIX}_scaffolds_final.agp",
        fai=f"{CONTIGS}.fai",
    output:
        txt=temp(f"{HIC_DIR}/{{sample}}_JBAT.txt"),
        assembly=f"{HIC_DIR}/{{sample}}_JBAT.assembly",
        assembly_agp=f"{HIC_DIR}/{{sample}}_JBAT.assembly.agp",
        liftover=f"{HIC_DIR}/{{sample}}_JBAT.liftover.agp",
        sizes=f"{HIC_DIR}/{{sample}}_JBAT.chrom.sizes",
        log=f"{HIC_DIR}/{{sample}}_JBAT.log",
    log:
        f"{LOGS}/juicer_bin_jbat.log",
    params:
        prefix=lambda wildcards: f"{HIC_DIR}/{{sample}}_JBAT".format(
            sample=wildcards.sample
        ),
    threads: res("juicer_bin_jbat", "threads")
    resources:
        mem_mb=res("juicer_bin_jbat", "mem_mb"),
        runtime=res("juicer_bin_jbat", "runtime"),
    conda:
        "../envs/yahs.yaml"
    shell:
        """
        juicer pre -a -o {params.prefix} {input.bin} {input.agp} {input.fai} > {log} 2>&1
        grep '^PRE_C_SIZE' {log} | awk '{{print $2"\\t"$3}}' > {output.sizes}
        cp {log} {output.log}
        """


rule juicer_contact_map_jbat:
    input:
        txt=f"{HIC_DIR}/{{sample}}_JBAT.txt",
        sizes=f"{HIC_DIR}/{{sample}}_JBAT.chrom.sizes",
    output:
        f"{HIC_DIR}/{{sample}}_JBAT.hic",
    log:
        f"{LOGS}/juicer_contact_map_jbat.log",
    params:
        tmpdir=get_tmpdir,
        xmx=mem_fraction(0.85),
        extra=config["params"]["juicer_tools_pre_jbat"],
    threads: res("juicer_contact_map_jbat", "threads")
    resources:
        mem_mb=res("juicer_contact_map_jbat", "mem_mb"),
        runtime=res("juicer_contact_map_jbat", "runtime"),
    conda:
        "../envs/juicertools.yaml"
    shell:
        """
        mkdir -p {params.tmpdir:q}
        tmp=$(mktemp -d {params.tmpdir:q}/scaffold-hic.XXXXXX)
        trap 'rm -rf "$tmp"' EXIT
        juicer_tools -Xmx{params.xmx}m -Djava.awt.headless=true \\
            -Djava.io.tmpdir="$tmp" \\
            pre {params.extra} {input.txt} {output} {input.sizes} > {log} 2>&1
        """
