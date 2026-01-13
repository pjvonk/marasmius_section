#!/bin/bash

mamba activate peterjan

REPEATS_FILE=./reference_genome/Maror2.repeats.bed

SNP_QUAL=30
MIN_HET=0.4
MAX_HET=0.6

sample=$1
echo "Filtering the vcf file $sample.vcf"

#step 1, create output folder if it doesn't exist
mkdir -p ./vcf_output/filtered_vcfs

#step 2, removing variants in repetitive regions
echo "Removing variants in repetitive regions..."
bedtools intersect -v -header -a ./vcf_output/${sample}.vcf -b ${REPEATS_FILE} > ./vcf_output/filtered_vcfs/${sample}.no_repeats.vcf

#step 3, compressing the vcf file and indexing it with tabix
echo "Compressing and indexing the vcf file..."
bgzip -c ./vcf_output/filtered_vcfs/${sample}.no_repeats.vcf > ./vcf_output/filtered_vcfs/${sample}.no_repeats.vcf.gz
tabix -p vcf ./vcf_output/filtered_vcfs/${sample}.no_repeats.vcf.gz

#removing the uncompressed vcf files to save space
rm ./vcf_output/filtered_vcfs/${sample}.no_repeats.vcf

#at this point we have to ensure the correct order of samples in the VCF file by sorting alphabetically
#step 4, reordering samples
echo "Reordering samples in the VCF file..."
bcftools view -s $(bcftools query -l ./vcf_output/filtered_vcfs/${sample}.no_repeats.vcf.gz | sort | tr '\) \n' ',' | sed 's/,$//') \
./vcf_output/filtered_vcfs/${sample}.no_repeats.vcf.gz -Oz -o ./vcf_output/filtered_vcfs/${sample}.no_repeats.sorted.vcf.gz
#indexing again
tabix -p vcf ./vcf_output/filtered_vcfs/${sample}.no_repeats.sorted.vcf.gz

#step 5, applying the filter
echo "Applying filters..."
bcftools filter -i "QUAL >= 30 && FORMAT/DP[0] >= 10 && FORMAT/DP[1] >= 10 && ( \
  (GT[0] = \"hom\" && GT[1] = \"hom\" && (FORMAT/AD[0:1])/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) >= ${MIN_HET} && (FORMAT/AD[0:1])/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) <= ${MAX_HET}) || \
  (GT[0] = \"hom\" && GT[1] = \"het\" && (FORMAT/AD[1:1])/(FORMAT/AD[1:0]+FORMAT/AD[1:1]) >= ${MIN_HET} && (FORMAT/AD[1:1])/(FORMAT/AD[1:0]+FORMAT/AD[1:1]) <= ${MAX_HET}))" \
   ./vcf_output/filtered_vcfs/${sample}.no_repeats.sorted.vcf.gz -o ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz

echo "Filtering completed for sample $sample. Final filtered VCF is located at ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz"


#moving other files to a separate folder to keep things tidy
mkdir -p ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.no_repeats.sorted.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.no_repeats.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/
