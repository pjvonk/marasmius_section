#!/bin/bash

mamba activate peterjan

REPEATS_FILE=./reference_genome/Maror2.repeats.bed

SNP_QUAL=30
MIN_DP=0.5
MAX_DP=2.0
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

#step 5, filtering for quality
echo "Filtering variants for quality >= ${SNP_QUAL}..."
bcftools filter \
-i "QUAL>=${SNP_QUAL}" \
./vcf_output/filtered_vcfs/${sample}.no_repeats.sorted.vcf.gz \
-Oz \
-o ./vcf_output/filtered_vcfs/${sample}.qual_filtered.vcf.gz
#indexing again
tabix -p vcf ./vcf_output/filtered_vcfs/${sample}.qual_filtered.vcf.gz

#step 6, filtering for depth
echo "Filtering variants for depth between ${MIN_DP}x and ${MAX_DP}x of average depth..."
#first we need to calculate the average depth of the sample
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

#and then applying the filter
bcftools filter \
-i "((FORMAT/DP[0] > ${MINDPL}) && (FORMAT/DP[0] < ${MAXDPL}) && (FORMAT/DP[1] > ${MINDPS}) && (FORMAT/DP[1] < ${MAXDPS}))" \
./vcf_output/filtered_vcfs/${sample}.qual_filtered.vcf.gz \
-Oz \
-o ./vcf_output/filtered_vcfs/${sample}.qual_depth_filtered.vcf.gz
#indexing again
tabix -p vcf ./vcf_output/filtered_vcfs/${sample}.qual_depth_filtered.vcf.gz

#step 7, filtering for hom/het variants only
echo "Filtering variants for homozygous/heterozygous only..."
bcftools filter \
-i '((GT[0]="hom" && GT[1]="het") || (GT[0]="het" && GT[1]="hom"))' \
./vcf_output/filtered_vcfs/${sample}.qual_depth_filtered.vcf.gz \
-Oz \
-o ./vcf_output/filtered_vcfs/${sample}.hom_het_filtered.vcf.gz
#indexing again
tabix -p vcf ./vcf_output/filtered_vcfs/${sample}.hom_het_filtered.vcf.gz

#step 8, removing low frequency variants
echo "Filtering variants for allele frequency between ${MIN_HET} and ${MAX_HET}..."
bcftools filter \
-i "(GT[0] ~ \"het\" && AD[0:1]/(AD[0:0]+AD[0:1]) >= ${MIN_HET} && AD[0:1]/(AD[0:0]+AD[0:1]) <= ${MAX_HET}) || (GT[1] ~ \"het\" && AD[1:1]/(AD[1:0]+AD[1:1]) >= ${MIN_HET} && AD[1:1]/(AD[1:0]+AD[1:1]) <= ${MAX_HET})" \
./vcf_output/filtered_vcfs/${sample}.hom_het_filtered.vcf.gz \
-Oz \
-o ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz
#indexing again
tabix -p vcf ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz

echo "Filtering completed for sample $sample. Final filtered VCF is located at ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz"

#moving other files to a separate folder to keep things tidy
mkdir -p ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.hom_het_filtered.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.no_repeats.sorted.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.no_repeats.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.qual_depth_filtered.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/
mv ./vcf_output/filtered_vcfs/*.qual_filtered.vcf.gz* ./vcf_output/filtered_vcfs/intermediate_files/