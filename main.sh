#!/bin/bash

#full script to process illumina reads for variant calling

config=$1

#load config
if [ ! -f "${config}" ]; then
    echo "Error: Config file '${config}' not found."
    exit 1
fi
. ${config}

#initialize mamba environment
mamba activate $MAMBA_ENV_NAME

#create the folders for outputs
#TODO: include more folders
mkdir -p $ALIGNED_READS_FOLDER
mkdir -p $FASTQ_FOLDER/fastqc
mkdir -p $VCF_OUTPUT_FOLDER
mkdir -p ./logs

#Run FastQC on raw reads, starting with lamellae
echo "Starting FastQC on raw reads of lamellae..."
parallel -j $JOBS "fastqc \
                    -o ${FASTQ_FOLDER}/fastqc \
                    -t ${CPUS_PER_JOB} \
                    ${FASTQ_FOLDER}/{}_L_1.fq.gz \
                    ${FASTQ_FOLDER}/{}_L_2.fq.gz \
                    > ./logs/{}_L_fastqc.log 2>&1" :::: ${SAMPLE_LIST}

#And now stipes
echo "Starting FastQC on raw reads of stipes..."
parallel -j $JOBS "fastqc \
                    -o ${FASTQ_FOLDER}/fastqc \
                    -t ${CPUS_PER_JOB} \
                    ${FASTQ_FOLDER}/{}_S_1.fq.gz \
                    ${FASTQ_FOLDER}/{}_S_2.fq.gz \
                    > ./logs/{}_S_fastqc.log 2>&1" :::: ${SAMPLE_LIST}


#Use cutadapt to trim reads to a minimum quality and minimum length
echo "Starting cutadapt to trim reads to a minimum quality of ${MIN_QUALITY} and minimum length of ${MIN_READ_LENGTH}..."
mkdir -p ${FASTQ_FOLDER}/trim_logcat ns
#first lamellae
parallel -j $JOBS "cutadapt \
                    -j ${CPUS_PER_JOB} \
                    -q ${MIN_QUALITY} \
                    -m ${MIN_READ_LENGTH} \
                    -o ${FASTQ_FOLDER}/{}_L_1.trimmed.fq.gz \
                    -p ${FASTQ_FOLDER}/{}_L_2.trimmed.fq.gz \
                    ${FASTQ_FOLDER}/{}_L_1.fq.gz \
                    ${FASTQ_FOLDER}/{}_L_2.fq.gz \
                    > ./logs/{}_L_cutadapt.log" :::: ${SAMPLE_LIST}
#then stipes
parallel -j $JOBS "cutadapt \
                    -j ${CPUS_PER_JOB} \
                    -q ${MIN_QUALITY} \
                    -m ${MIN_READ_LENGTH} \
                    -o ${FASTQ_FOLDER}/{}_S_1.trimmed.fq.gz \
                    -p ${FASTQ_FOLDER}/{}_S_2.trimmed.fq.gz \
                    ${FASTQ_FOLDER}/{}_S_1.fq.gz \
                    ${FASTQ_FOLDER}/{}_S_2.fq.gz \
                    > ./logs/{}_S_cutadapt.log" :::: ${SAMPLE_LIST}

#align to a reference genome
echo "Building a BWA index for the reference genome..."
bwa index ${REFERENCE_GENOME}

#First lamellae
echo "Starting BWA MEM alignment of trimmed reads to the reference genome..."
parallel -j $JOBS "bwa mem \
                    -t ${CPUS_PER_JOB} \
                    ${REFERENCE_GENOME} \
                    ${FASTQ_FOLDER}/{}_L_1.trimmed.fq.gz \
                    ${FASTQ_FOLDER}/{}_L_2.trimmed.fq.gz | \
                    samtools view -bS - | \
                    samtools sort -o ${ALIGNED_READS_FOLDER}/{}_L.sorted.bam \
                    > logs/{}_L_bwa.log 2>&1" :::: ${SAMPLE_LIST}

#Then stipes
parallel -j $JOBS "bwa mem \
                    -t ${CPUS_PER_JOB} \
                    ${REFERENCE_GENOME} \
                    ${FASTQ_FOLDER}/{}_S_1.trimmed.fq.gz \
                    ${FASTQ_FOLDER}/{}_S_2.trimmed.fq.gz | \
                    samtools view -bS - | \
                    samtools sort -o ${ALIGNED_READS_FOLDER}/{}_S.sorted.bam \
                    > logs/{}_S_bwa.log 2>&1" :::: ${SAMPLE_LIST}

#indexing the bam files
echo "Indexing the sorted bam files..."
parallel -j $JOBS "samtools index ${ALIGNED_READS_FOLDER}/{}_L.sorted.bam" :::: ${SAMPLE_LIST}
parallel -j $JOBS "samtools index ${ALIGNED_READS_FOLDER}/{}_S.sorted.bam" :::: ${SAMPLE_LIST}

#next we add read groups to the bam files
#first lamellae
echo "Adding read groups to the aligned bam files..."
parallel -j $JOBS "picard AddOrReplaceReadGroups \
                    I=${ALIGNED_READS_FOLDER}/{}_L.sorted.bam \
                    O=${ALIGNED_READS_FOLDER}/{}_L.rg_added.bam \
                    RGID={#} \
                    RGLB=lib1 \
                    RGPL=ILLUMINA \
                    RGPU=unit1 \
                    RGSM={} \
                    > ./logs/{}_L_addorreplacereadgroup.log 2>&1" :::: ${SAMPLE_LIST}

#then stipes
parallel -j $JOBS "picard AddOrReplaceReadGroups \
                    I=${ALIGNED_READS_FOLDER}/{}_S.sorted.bam \
                    O=${ALIGNED_READS_FOLDER}/{}_S.rg_added.bam \
                    RGID={#} \
                    RGLB=lib1 \
                    RGPL=ILLUMINA \
                    RGPU=unit1 \
                    RGSM={} \
                    > ./logs/{}_S_addorreplacereadgroup.log 2>&1" :::: ${SAMPLE_LIST}

#indexing the bam files with read groups
echo "Indexing the bam files with read groups..."
parallel -j $JOBS "samtools index ${ALIGNED_READS_FOLDER}/{}_L.rg_added.bam" :::: ${SAMPLE_LIST}  
parallel -j $JOBS "samtools index ${ALIGNED_READS_FOLDER}/{}_S.rg_added.bam" :::: ${SAMPLE_LIST}

#then we can start doing MarkDuplicates
echo "Starting MarkDuplicates to mark duplicate reads in aligned bam files..."
mkdir -p ${ALIGNED_READS_FOLDER}/final_bams
#first lamellae
parallel -j $JOBS "picard MarkDuplicates \
                    -I ${ALIGNED_READS_FOLDER}/{}_L.rg_added.bam \
                    -O ${ALIGNED_READS_FOLDER}/final_bams/{}_L.final.bam \
                    -M ${ALIGNED_READS_FOLDER}/final_bams/{}_L.marked_duplicates.metrics.txt \
                    --CREATE_INDEX true \
                    --REMOVE_DUPLICATES true \
                    > ./logs/{}_L_markduplicates.log 2>&1" :::: ${SAMPLE_LIST}
                    # Do not store duplicate reads

#then stipes
parallel -j $JOBS "picard MarkDuplicates \
                    -I ${ALIGNED_READS_FOLDER}/{}_S.rg_added.bam \
                    -O ${ALIGNED_READS_FOLDER}/final_bams/{}_S.final.bam \
                    -M ${ALIGNED_READS_FOLDER}/final_bams/{}_S.marked_duplicates.metrics.txt \
                    --CREATE_INDEX true \
                    --REMOVE_DUPLICATES true \
                    > ./logs/{}_S_markduplicates.log 2>&1" :::: ${SAMPLE_LIST}
                    # Do not store duplicate reads  

#moving intermediate bam files to a separate folder to save space
echo "Moving intermediate bam files to a separate folder to save space..."
mkdir -p ${ALIGNED_READS_FOLDER}/intermediate_files
mv ${ALIGNED_READS_FOLDER}/*.rg_added.bam* ${ALIGNED_READS_FOLDER}/intermediate_files/
mv ${ALIGNED_READS_FOLDER}/*.sorted.bam* ${ALIGNED_READS_FOLDER}/intermediate_files/


#Call variants with Freebayes:
echo "Starting variant calling with Freebayes..."
parallel -j $JOBS "freebayes \
                    --min-base-quality ${FREEBAYES_MIN_BASE_QUALITY} \
                    --min-mapping-quality ${FREEBAYES_MIN_MAPPING_QUALITY} \
                    -f ${REFERENCE_GENOME} \
                    ${ALIGNED_READS_FOLDER}/final_bams/{}_L.final.bam \
                    ${ALIGNED_READS_FOLDER}/final_bams/{}_S.final.bam \
                    > ${VCF_OUTPUT_FOLDER}/{}.vcf" :::: ${FREEBAYES_SAMPLE_LIST}
