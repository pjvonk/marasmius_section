#!/bin/bash

# This script determines callable sites from each sample with mosdepth and awk

sample=$1 #sample coming from command line

#setting variables
MIN_DP=0.4
MAX_DP=2.1
REPEATS_FILE=../reference_genome/Maror2.repeats.bed

#making output directory
mkdir -p ../aligned_reads/final_bams/callable_sites

BAM_FILE_L=../aligned_reads/final_bams/${sample}_L.final.bam
BAM_FILE_S=../aligned_reads/final_bams/${sample}_S.final.bam

#calculating average depth for lamellae
#lamellae sample
DPL=$(samtools depth $BAM_FILE_L | awk '{sum+=$3; cnt++} END {print sum/cnt}')
MINDPL=$(awk -v n=$DPL -v m=$MIN_DP 'BEGIN {print int(n * m + 0.5)}')
MAXDPL=$(awk -v n=$DPL -v m=$MAX_DP 'BEGIN {print int(n * m + 0.5)}')


#stipe sample
DPS=$(samtools depth $BAM_FILE_S | awk '{sum+=$3; cnt++} END {print sum/cnt}')
MINDPS=$(awk -v n=$DPS -v m=$MIN_DP 'BEGIN {print int(n * m + 0.5)}')
MAXDPS=$(awk -v n=$DPS -v m=$MAX_DP 'BEGIN {print int(n * m + 0.5)}')


#running mosdepth to get per-base depth
mosdepth --quantize 0:${MINDPL}:${MAXDPL}: --no-per-base ../aligned_reads/final_bams/callable_sites/${sample}_L.callable $BAM_FILE_L
mosdepth --quantize 0:${MINDPS}:${MAXDPS}: --no-per-base ../aligned_reads/final_bams/callable_sites/${sample}_S.callable $BAM_FILE_S

#filtering out repetitive regions from callable sites
bedtools subtract -a ../aligned_reads/final_bams/callable_sites/${sample}_L.callable.quantized.bed.gz -b ${REPEATS_FILE} > ../aligned_reads/final_bams/callable_sites/${sample}_L.callable.quantized.no_repeats.bed
bedtools subtract -a ../aligned_reads/final_bams/callable_sites/${sample}_S.callable.quantized.bed.gz -b ${REPEATS_FILE} > ../aligned_reads/final_bams/callable_sites/${sample}_S.callable.quantized.no_repeats.bed

#calculate the actual callable sites
callable_L=$(cat ../aligned_reads/final_bams/callable_sites/${sample}_L.callable.quantized.no_repeats.bed | \
awk -v min="${MINDPL}" -v max="${MAXDPL}" '$4 == min":"max' | \
awk '{sum += ($3 - $2)} END {print sum}')

callable_S=$(cat ../aligned_reads/final_bams/callable_sites/${sample}_S.callable.quantized.no_repeats.bed | \
awk -v min="${MINDPS}" -v max="${MAXDPS}" '$4 == min":"max' | \
awk '{sum += ($3 - $2)} END {print sum}')

printf "%s\t%s\n" "${sample}_L" "${callable_L}"
printf "%s\t%s\n" "${sample}_S" "${callable_S}"