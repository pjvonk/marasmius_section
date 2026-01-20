#!/bin/bash

mamba activate peterjan

REPEATS_FILE=./reference_genome/Maror2.repeats.bed

SNP_QUAL=30
MIN_HET=0.4
MAX_HET=0.6
MIN_DP=0.4
MAX_DP=2.1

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

#step 5, calculate average depth
echo "Filtering variants for depth between ${MIN_DP}x and ${MAX_DP}x of average depth..."

#lamellae sample
DPL=$(samtools depth ./aligned_reads/final_bams/${sample}_L.final.bam | awk '{sum+=$3; cnt++} END {print sum/cnt}')
MINDPL=$(awk -v n=$DPL -v m=$MIN_DP 'BEGIN {print int(n * m + 0.5)}')
MAXDPL=$(awk -v n=$DPL -v m=$MAX_DP 'BEGIN {print int(n * m + 0.5)}')
echo "Average depth for lamellae sample is $DPL, setting min depth to $MINDPL and max depth to $MAXDPL"

#stipe sample
DPS=$(samtools depth ./aligned_reads/final_bams/${sample}_S.final.bam | awk '{sum+=$3; cnt++} END {print sum/cnt}')
MINDPS=$(awk -v n=$DPS -v m=$MIN_DP 'BEGIN {print int(n * m + 0.5)}')
MAXDPS=$(awk -v n=$DPS -v m=$MAX_DP 'BEGIN {print int(n * m + 0.5)}')
echo "Average depth for stipe sample is $DPS, setting min depth to $MINDPS and max depth to $MAXDPS"

#step 6, applying the filter
echo "Applying filters..."
bcftools filter -i "QUAL >= $SNP_QUAL && FORMAT/DP[0] >= $MINDPL && FORMAT/DP[0] <= $MAXDPL && FORMAT/DP[1] >= $MINDPS && FORMAT/DP[1] <= $MAXDPS && ( \
  (GT[0] = \"het\" && GT[1] = \"hom\" && (FORMAT/AD[0:1])/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) >= ${MIN_HET} && (FORMAT/AD[0:1])/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) <= ${MAX_HET}) || \
  (GT[0] = \"hom\" && GT[1] = \"het\" && (FORMAT/AD[1:1])/(FORMAT/AD[1:0]+FORMAT/AD[1:1]) >= ${MIN_HET} && (FORMAT/AD[1:1])/(FORMAT/AD[1:0]+FORMAT/AD[1:1]) <= ${MAX_HET}))" \
   ./vcf_output/filtered_vcfs/${sample}.no_repeats.sorted.vcf.gz -o ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz
tabix -p vcf ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz

echo "Filtering completed for sample $sample. Final filtered VCF is located at ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz"