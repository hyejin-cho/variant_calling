import sys
import os
import re
from pathlib import Path
import pandas as pd

configfile: "config/config.yaml"
configfile: "config/samples.yaml"

include: "preprocessing.snakefile"

rule detect_variants:
    input:
        expand(config["bqsrDirectory"]+"/{sample}.recal.table", samples=config["samples"]),
        expand(config["bqsrDirectory"]+"/{sample}.BQSR.bam", samples=config["samples"]),
        expand(config["bqsrDirectory"]/{sample}.recal.anal.pdf, samples=config["samples"]),
        expand(config["callDirectory"]/{tumor}.somatic.vcf.gz, tumor=config["pairings"]),
        expand(config["callDirectory"]/{tumor}.read-ort-model.tar.gz, tumor=config["pairings"]),
        expand(config["callDirectory"]/{sample}_getpileupsummaries.table, samples=config["samples"]),
        expand(config["callDirectory"]/{tumor}.contamination.table, tumor=config["pairings"]),
        expand(config["callDirectory"]/{tumor}.filtered.vcf, tumor=config["pairings"])
        
if (os.path.exists(config["bqsrDirectory"])):
    rule make_bqsrDir:
        shell: "mkdir "+config["bqsrDirectory"]
  

rule gatkBQSR:
    input:
        ref=config["refFasta"],
        bam=config["bamDirectory"]+"/{sample}.dedup.bam"
    output:
        config["bqsrDirectory"]+"/{sample}.recal.table"
    params:
        gatk_mem=config["gatk_Mem"],
        snp=config["bqsr_SNP"],
        indel=config["bqsr_INDEL"],
        mills=config[basr_MILLS],
        interval=config["bqsr_TARGET_INTERVAL"],
        intv_padding=config["bqsr_INTERVAL_PADDING"]
    log:
        "logs/gatk/{prefix}.runGATK.log"
    run:
        if param.mills == "NA":
            shell("gatk --java-options \"-Xmx{params.gatk_mem}\" BaseRecalibrator -I {input.bam} -R {input.ref} --known-sites {params.mills} --known-sites {params.snp} --known-sites {params.indel} -O {output} -L  {params.interval} --interval-padding {params.intv_padding} > {log} 2 > {log}")
        else:
            shell("gatk --java-options \"-Xmx{params.gatk_mem}\" BaseRecalibrator -I {input.bam} -R {input.ref} --known-sites {params.snp} --known-sites {params.indel} -O {output} -L  {params.interval} --interval-padding {params.intv_padding} > {log} 2 > {log}")

rule applyBQSR:
    input:
        ref=config["refFasta"],
        bam=config["bamDirectory"]+"/{sample}.dedup.bam"
    output:
        config["bqsrDirectory"]/{sample}.BQSR.bam
    params:
        gatk_mem=config["gatk_Mem"],
        bqsr_recal=config["bqsrDirectory"]+"/{sample}.recal.table"
    log:
        "logs/gatk/{sample}.applyGATK.log"
    shell:
        "gatk --java-options \"-Xmx{params.gatk_mem}\" ApplyBQSR -R {input.ref} -I {input.bam} --bqsr-recal-file {params.bqsr_recal} -O {output} > {log} 2 > {log}"
        
rule gatkCOV:
    input:
        config["bqsrDirectory"]/{sample}.recal.table
    output:
        config["bqsrDirectory"]/{sample}.recal.anal.pdf
    params:
        gatk_mem=config["gatk_Mem"]
    log:
        "logs/gatk/{sample}.analGATK.log"
    shell:
        "gatk --java-options \"-Xmx{params.gatk_mem}\" AnalyzeCovariates -bqsr {input} -plots {output} > {log} 2 > {log}"

if (os.path.exists(config["callDirectory"])):
    rule make_callDir:
        shell: "mkdir "+config["callDirectory"]
  

rule mutect2:
    input:
        ref=config["refFasta"],
        tum=config["bqsrDirectory"]+"/{tumor}.BQSR.bam",
        norm=config["bqsrDirectory"]+"/"+config["pairings"][wildcards.tumor]+".BQSR.bam",
        norm_name=config["pairings"][wildcards.tumor]
    output:
        config["callDirectory"]+"/{tumor}.somatic.vcf.gz"
    params:
        mutect2_mem=config["mutect2_Mem"],
        germline_resource=config["mutect2_resource"],
        af_allele=config["mutect2_af_allele"],
        soft_clipped=config["mutect2_soft_clipped"],
        interval=config["bqsr_TARGET_INTERVAL"],
        interval_padding=config["mutect2_interval_padding"],
        f1r2=config["callDirectory"]+"/{tumor}.f1r2.tar.gz"
    log:
        "logs/mutect2/{sample}.mutect2.log"
        run:
            if param.mills == "NA":
                shell("gatk --java-options \"-Xmx{params.mutect2_mem}\" Mutect2 -R {input.ref} -I {input.tum} -I {input.norm} -normal {input.norm_name} --germline-resource {param.germline_resource} --af-of-alleles-not-in-resource {params.af_allele} --dont-use-soft-clipped-bases {params.soft_clipped} -L {params.interval} --interval-padding {params.interval_padding} --f1r2-tar-gz {params.f1r2} -O {output}" )
            else:
                shell("gatk --java-options \"-Xmx{params.mutect2_mem}\" Mutect2 -R {input.ref} -I {input.tum} -I {input.norm} -normal {input.norm_name} --dont-use-soft-clipped-bases {params.soft_clipped} -L {params.interval} --interval-padding {params.interval_padding} --f1r2-tar-gz {params.f1r2} -O {output}" )

rule mutect_filter_orientation:
    input:
        config["callDirectory"]+"/{tumor}.f1r2.tar.gz"
    output:
        config["callDirectory"]+"/{tumor}.read-ort-model.tar.gz"
    params:
        mutect2_mem=config["mutect2_Mem"]
    log:
        "logs/mutect2/{tumor}.read_orientation.log"
    shell:
        "gatk --java-options \"-Xmx{params.mutect2_mem}\ LearnReadOrientationModel -I {input} -O {output}"
        

#start filtration step
if (config["mutect2_biallelic"] != "NA"):
    rule get_pileup:
        input:
            config["bqsrDirectory"]+"/{sample}.BQSR.bam"
        output:
            config["callDirectory"]+"/{sample}_getpileupsummaries.table
        params:
            mutect2_mem=config["mutect2_Mem"],
            biallelic=config["mutect2_biallelic"],
            interval_padding=config["mutect2_interval_padding"]
        log:
            "logs/mutect2/{tumor}.pileup.log"
        shell:
            "gatk --java-options \"-Xmx{params.mutect2_mem}\ GetPileupSummaries -I {input} -V {params.biallelic} --interval-padding {params.interval_padding} -O {output}"
                
    rule calc_contamination:
        input:
            config["callDirectory"]+"/{tumor}_getpileupsummaries.table
        output:
            config["callDirectory"]+"/{tumor}.contamination.table
        params:
            mutect2_mem=config["mutect2_Mem"],
            norm_table=config["callDirectory"]+"/"+config["pairings"][wildcards.tumor]+"_getpileupsummaries.table",
        log:
            "logs/mutect2/{tumor}.contamination.log"
        shell:
            "gatk --java-options \"-Xmx{params.mutect2_mem}\ CalculateContamination -I {input} -matched {params.norm_table} -O {{output}"

rule filter_mutect2:
    input:
        ref=config["refFasta"],
        variant=config["callDirectory"]+"/{tumor}.somatic.vcf.gz"
    output:
        config["callDirectory"]+"/{tumor}.filtered.vcf
    params:
        read_orient=config["callDirectory"]+"/{tumor}.read-ort-model.tar.gz"
    log:
        "logs/mutect2/{tumor}.filtration.log"
    run:
        if config["mutect2_biallelic"] == "NA": #none human
            shell("gatk --java-options \"-Xmx{params.mutect2_mem}\ FilterMutectCalls -R {input.ref} -V {input.variant} --ob-priors {prarms.read_orient} -O {output}")
        else:
            shell("gatk --java-options \"-Xmx{params.mutect2_mem}\ FilterMutectCalls -R {input.ref} -V {input.variant} --contamination-table "+config["callDirectory"]+"/{tumor}.contamination.table --ob-priors {prarms.read_orient} -O {output}")
    
