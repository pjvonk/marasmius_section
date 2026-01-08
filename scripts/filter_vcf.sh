#!/bin/bash
SNP_QUAL=30


echo "filtering the vcf file $1"

sample=$1
mkdir -p ./vcf_output/filtered_vcfs

#first we compress and index the vcf file
bgzip -c ./vcf_output/${sample}.vcf > ./vcf_output/${sample}.vcf.gz
tabix -p vcf ./vcf_output/${sample}.vcf.gz

#now we filter the vcf file for quality and depth
#I determine the read depth of the sample to set a reasonable max depth filter

