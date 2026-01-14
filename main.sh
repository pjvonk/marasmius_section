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
echo "Starting FastQC on raw reads..."
parallel -j $JOBS "fastqc \
                    -o ${FASTQ_FOLDER}/fastqc \
                    -t ${CPUS_PER_JOB} \
                    ${FASTQ_FOLDER}/{1}_{2}_1.fq.gz \
                    ${FASTQ_FOLDER}/{1}_{2}_2.fq.gz \
                    > ./logs/{1}_{2}_fastqc.log 2>&1" :::: ${SAMPLE_LIST} :::: ${TISSUE_LIST}

#Use cutadapt to trim reads to a minimum quality and minimum length
echo "Starting cutadapt to trim reads to a minimum quality of ${MIN_QUALITY} and minimum length of ${MIN_READ_LENGTH}..."
parallel -j $JOBS "cutadapt \
                    -j ${CPUS_PER_JOB} \
                    -q ${MIN_QUALITY} \
                    -m ${MIN_READ_LENGTH} \
                    -o ${FASTQ_FOLDER}/{1}_{2}_1.trimmed.fq.gz \
                    -p ${FASTQ_FOLDER}/{1}_{2}_2.trimmed.fq.gz \
                    ${FASTQ_FOLDER}/{1}_{2}_1.fq.gz \
                    ${FASTQ_FOLDER}/{1}_{2}_2.fq.gz \
                    > ./logs/{1}_{2}_cutadapt.log" :::: ${SAMPLE_LIST} :::: ${TISSUE_LIST}

#align to a reference genome
echo "Building a BWA index for the reference genome..."
bwa index ${REFERENCE_GENOME}

echo "Starting BWA MEM alignment of trimmed reads to the reference genome..."
parallel -j $JOBS "bwa mem \
                    -t ${CPUS_PER_JOB} \
                    ${REFERENCE_GENOME} \
                    ${FASTQ_FOLDER}/{1}_{2}_1.trimmed.fq.gz \
                    ${FASTQ_FOLDER}/{1}_{2}_2.trimmed.fq.gz | \
                    samtools view -bS - | \
                    samtools sort -o ${ALIGNED_READS_FOLDER}/{1}_{2}.sorted.bam \
                    > logs/{1}_{2}_bwa.log 2>&1" :::: ${SAMPLE_LIST} :::: ${TISSUE_LIST}

#indexing the bam files
echo "Indexing the sorted bam files..."
parallel -j $JOBS "samtools index ${ALIGNED_READS_FOLDER}/{1}_{2}.sorted.bam" :::: ${SAMPLE_LIST} :::: ${TISSUE_LIST}

#next we add read groups to the bam files
echo "Adding read groups to the aligned bam files..."
parallel -j $JOBS "picard AddOrReplaceReadGroups \
                    I=${ALIGNED_READS_FOLDER}/{1}_{2}.sorted.bam \
                    O=${ALIGNED_READS_FOLDER}/{1}_{2}.rg_added.bam \
                    RGID={#} \
                    RGLB=lib1 \
                    RGPL=ILLUMINA \
                    RGPU=unit1 \
                    RGSM={1}_{2} \
                    > ./logs/{1}_{2}_addorreplacereadgroup.log 2>&1" :::: ${SAMPLE_LIST} :::: ${TISSUE_LIST}

#indexing the bam files with read groups
echo "Indexing the bam files with read groups..."
parallel -j $JOBS "samtools index ${ALIGNED_READS_FOLDER}/{1}_{2}.rg_added.bam" :::: ${SAMPLE_LIST} :::: ${TISSUE_LIST}

#then we can start doing MarkDuplicates
echo "Starting MarkDuplicates to mark duplicate reads in aligned bam files..."
mkdir -p ${ALIGNED_READS_FOLDER}/final_bams
parallel -j $JOBS "picard MarkDuplicates \
                    -I ${ALIGNED_READS_FOLDER}/{1}_{2}.rg_added.bam \
                    -O ${ALIGNED_READS_FOLDER}/final_bams/{1}_{2}.final.bam \
                    -M ${ALIGNED_READS_FOLDER}/final_bams/{1}_{2}.marked_duplicates.metrics.txt \
                    --CREATE_INDEX true \
                    --REMOVE_DUPLICATES true \
                    > ./logs/{1}_{2}_markduplicates.log 2>&1" :::: ${SAMPLE_LIST} :::: ${TISSUE_LIST}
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
                    --min-coverage ${FREEBAYES_MIN_COVERAGE} \
                    -f ${REFERENCE_GENOME} \
                    ${ALIGNED_READS_FOLDER}/final_bams/{}_L.final.bam \
                    ${ALIGNED_READS_FOLDER}/final_bams/{}_S.final.bam \
                    > ${VCF_OUTPUT_FOLDER}/{}.vcf" :::: ${SAMPLE_LIST}

#then we can filter the VCF files with a separate script
parallel -j $JOBS "./scripts/filter_vcf.sh {}" :::: ${SAMPLE_LIST}

#moving other files to a separate folder to keep things tidy
mkdir -p ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.no_repeats.sorted.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.no_repeats.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/