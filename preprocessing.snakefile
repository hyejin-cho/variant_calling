import sys
import os
import re
from pathlib import Path
import pandas as pd
from snakemake.utils import validate

configfile: "config/config.yaml"
configfile: "config/samples.yaml"


#Sample Info

samples = pd.read_csv(config['samples'])['sample']
READ_ENDS  = ["R1", "R2"]

wildcard_constraints:
    sample="|".join(samples)

rule preprocessing:
    input:
        expand(config["trimDirectory"]+"/{sample}_{end}_trim53.fastq", sample=samples, end=READ_ENDS),
        expand(config["trimDirectory"]+"/{sample}_R1_trimadapter.fastq", sample=samples),
        expand(config["trimDirectory"]+"/{sample}_R2_trimadapter.fastq", sample=samples),
        expand(config["bamDirectory"]+"/{sample}.sam", sample=samples),
        expand(config["bamDirectory"]+"/{sample}.sorted.bam", sample=samples),
        expand(config["bamDirectory"]+"/{sample}.dedup.bam", sample=samples),
        expand(config["bamDirectory"]+"/{sample}.dedup.metrics", sample=samples)
  
if (os.path.exists(config["trimDirectory"])):
    rule make_trimDir:
        shell: "mkdir "+config["trimDirectory"]
        
rule runTrim:
    input:
        config["readsDirectory"]+"/{sample}_{end}.fastq.gz"
    output:
        config["trimDirectory"]+"/{sample}_{end}_trim53.fastq"
    log:
        "logs/trim/{sample}_{end}.log"
    shell:
        "cutadapt -q 19,19 -o {output} {input} 2> {log}"

rule removeAdapter:
    input:
        read1=config["trimDirectory"]+"/{sample}_R1_trim53.fastq",
        read2=config["trimDirectory"]+"/{sample}_R2_trim53.fastq"
    output:
        out_read1=config["trimDirectory"]+"/{sample}_R1_trimadapter.fastq",
        out_read2=config["trimDirectory"]+"/{sample}_R2_trimadapter.fastq"
    params:
        minLength=config["minLength"]
    log:
        "logs/trim/{sample}.no_adapter.log"
    shell:
        "cutadapt -a AGATCGGAAGAGC -A AGATCGGAAGAGC --minimum-length {params.minLength} -o {output.out_read1} -p {output.out_read2} {input.read1} {input.read2}"

if (os.path.exists(config["bamDirectory"])):
    rule make_bamDir:
        shell: "mkdir "+config["bamDirectory"]
        
rule alignBWA:
    input:
        ref=config["refFasta"],
        bwaRead1=config["trimDirectory"]+"/{sample}_R1_trimadapter.fastq",
        bwaRead2=config["trimDirectory"]+"/{sample}_R2_trimadapter.fastq"
    output:
        config["bamDirectory"]+"/{sample}.sam"
    params:
        label="{sample}",
        cn=config["alignCN"],
        pl=config["alignPL"],
        core=config["alignNumCores"]
    log:
        "logs/align/{sample}.align.log"
    shell:
        "bwa mem -t {params.core} -R \"@RG\tID:{params.label}\tSM:{params.label}\tLB:{params.label}\tCN:{params.cn}\tPL:{params.pl}\" {input.ref} {input.bwaRead1} {input.bwaRead1} > {output}"

rule sortBAM:
    input:
        config["bamDirectory"]+"/{sample}.sam"
    output:
        config["bamDirectory"]+"/{sample}.sorted.bam"
    log:
        "logs/align/{sample}.sort.log"
    shell:
        "samtools view -u -f 2 {input} | samtools sort -o {output}"
        

#module load

rule markDUP:
    input:
        config["bamDirectory"]+"/{sample}.sorted.bam"
    output:
        dedupBAM=config["bamDirectory"]+"/{sample}.dedup.bam",
        dupMetrics=config["bamDirectory"]+"/{sample}.dedup.metrics"
    params:
        mem=config["picard_Mem"],
        tempDir=config["bamDirectory"]+"/tmpdir",
        stringency=config["picard_Stringency"],
        sorted=config["picard_Sorted"],
        removeDup=config["picard_removeDup"],
        index=config["picard_createIndex"],
        clearDT=config["picard_clearDT"],
        picardCmd=config["picardTools"]
    log:
        "logs/align/{sample}.dedup.log"
    shell:
        "java -Xmx{params.mem} -Djava.io.tmpdir={params.tempDir} -jar {params.picardCmd} MarkDuplicates VALIDATION_STRINGENCY={param.stringency} ASSUME_SORTED={params.sorted} I={input} O={output.dedupBAM} REMOVE_DUPLICATES={params.removeDup} METRICS_FILE={output.dupMetrics} CREATE_INDEX={param.index} CLEAR_DT={param.clearDT}"
