# Analysis of sections of Marasmius oreades

Here we analysize thesequencing results of M. oreades sections from Frescati campus. The goals is to identify variants that can distinguish between the Soma and the Germline. These should be variants that are not present in one sample (Homozygous WT) and present in the other sample (Heterozygous). Or that are present in both alleles of one sample, but only one of the other. This second group may be difficult to find.

### dependencies
* fastqc
* parallel
* cutadapt
* bwa
* samtools
* bamtools
* freebayes
* bcftools

## Rough steps
Roughly, I will use the following steps:

1. Quality control with FastQC
2. Read trimming with cutadapt
3. Mapping to reference
4. Adding read group info
5. Marking duplicates
6. Call variants
7. Variant filtering
8. Performing intersects: Heterozygous in one sample, or homozygous in one sample.

### Note: I will describe the process on an individual file filled in with {} (As I obtain from parallel). The main.sh will parallelize this. 

## preprocessing
All files now contain the sample name, as well as information on the lane and stuff.

I chop it off as follows:
```bash
for f in *_1.fq.gz
do 
    mv $f ${f%%'_MKDN'*}_1.fq.gz
done

for f in *_2.fq.gz
do 
    mv $f ${f%%'_MKDN'*}_2.fq.gz
done
```

I also create a sample file
```bash 
for f in *.gz
do 
    echo ${f%%.*}
done > ../samples.txt
```
## Quality control
Here I run fastqc

```bash
fastqc -t 20 ./fastq_files/*.gz

#move the output to its own folder
mkdir ./fastq_files/fastqc
mv ./fastq_files/*fastqc* ./fastq_files/fastqc
```

Summary of results can be found in ./fastq_files/fastqc/fastqc_summary.xlsx

In general quality was good. There were some problems with the GC content and some duplicated sequences. The first is normal for fungal data, the second will be filtered out with markduplicates. 4 samples had reoccuring reads consisting of only G. I expect these to be filtered out in trimming.

## Trimming

I will trim the reads with cutadapt. Based on FastQC, I don't expect there to be adapters in there. I trim for a minimum quality of 20 for bases and a minimum length of 70 bp.

```bash
cutadapt -q 20 -m 75 \
-o ./fastq_files/{}_1.trim.fq -p ./fastq_files/{}_2.trim.fq \
./fastq_files/{}_1.fq.gz ./fastq_files/{}_2.fq.gz > {}.trim.log
```

<mark>TODO: Write summary of cutadapt output results</mark>

For now i did not see any particular concerns, as there was never more than 0.2 percent lost, so I continue.

## Aligning
Now we will align the reads to the reference genome. I donwloaded the genome from NCBI and renamed it to Maror2.assembly.fasta

Build bwa index: `bwa index Maror2.assembly.fasta`

then I align with bwa mem

I check the alignment stats with bamtools stats
```bash
bamtools stats -in ./aligned_reads/{}.sorted.bam > ./aligned_reads/{}.mapping.stats'
```


<mark>TODO: write alignment stats</mark>

## Adding read group info
```bash
picard AddOrReplaceReadGroups \
I=${ALIGNED_READS_FOLDER}/{}.sorted.bam \
O=${ALIGNED_READS_FOLDER}/{}.rg_added.bam \
RGID={#} \
RGLB=lib1 \
RGPL=ILLUMINA \
RGPU=unit1 \
RGSM={}
```

## Marking duplicates
Markduplicates requires a readgroup to be added to the BAM file. This was very annoying so I went back and included it in the bwa mem alignment. 
I can then remove duplicates as follows: 
```bash
picard MarkDuplicates \
-I {}.sorted.bam \
-O {}.sorted.MD.bam \
-M {}.markdup.metrics \ 
--CREATE_INDEX true \
--KEEP_DUPLICATES false
```


### main pipeline. 
Until here I have now written everything into a main pipeline main.sh


## Calling variants
I call variants with freebayes like so:
```bash 
freebayes -f reference_genome/Maror2.assembly.fasta aligned_reads/final_bams/SUF001_NE_L.final.bam aligned_reads/final_bams/SUF001_NE_S.final.bam > vcf_files/SUF001_NE.vcf
```
I can add two options:
`--min-base-quality 3` and `--min-mapping-quality 1`

I then start filtering:

I test this with SUF001_NE.vcf

I count SNPS with `bcftools query -f '[%SAMPLE %GT\n]' SUF001_NE.vcf | grep -v '0/0' | grep -v '\./\.' | cut -f1 -d' ' | sort | uniq -c`

Initial SNPs: L: 420767, S: 420953

First I make an intersect with the repeats, removing any SNPs in repeat regions:
I obtained the 2.3 repeatmasker gff from Markus and convert this into a bed file as so: 
`gff2bed < Maror2.repeats.gff > Maror2.repeats.bed`

I then remove any overlaps with repeats:
`bedtools intersect -v -header -a SUF001_NE.vcf -b ../../reference_genome/Maror2.repeats.bed > SUF001_NE.nr.vcf`

This reduces SNPs to: 309302 and 309561 for L and S respectively


Then I convert the vcf file to a vcf.gz and index it:
```bash
bgzip -c SUF001_NE.nr.vcf > SUF001_NE.nr.vcf.gz
tabix -p vcf SUF001_NE.nr.vcf.gz
```

Next I can start filtering on quality and depth of the SNPs. 

I start with a quality filtering of 20 and of 30:
```bash
bcftools filter -i 'QUAL > 20' -O z -o SUF001_NE.q20.nr.vcf.gz SUF001_NE.nr.vcf.gz
bcftools filter -i 'QUAL > 30' -O z -o SUF001_NE.q30.nr.vcf.gz SUF001_NE.nr.vcf.gz
```
Q20 SNPs: 302498 and 301888 respectively for L and S

Q30 SNPs: 301933 and 301369 respectively for L and S

I continue with Q30 as this does not substantially reduce the number of SNPs

Next we calculate the depth with the following script:

```bash
samtools depth ../../aligned_reads/final_bams/SUF001_NE_L.final.bam | awk '{sum+=$3; cnt++} END {print sum/cnt}'
samtools depth ../../aligned_reads/final_bams/SUF001_NE_S.final.bam | awk '{sum+=$3; cnt++} END {print sum/cnt}'
```

The depths are 120.95 and 72.9377 respectively

Next I implement this in such a way that I calculate the minimum and maximim depth as 0.5x and 2x the average depth:
```bash
DPL=$(samtools depth ../../aligned_reads/final_bams/SUF001_NE_L.final.bam | awk '{sum+=$3; cnt++} END {print sum/cnt}')
MINDPL=$(awk -v n=$DPL 'BEGIN {print int(n * 0.5 + 0.5)}')
MAXDPL=$(awk -v n=$DPL 'BEGIN {print int(n * 2 + 0.5)}')

DPS=$(samtools depth ../../aligned_reads/final_bams/SUF001_NE_S.final.bam | awk '{sum+=$3; cnt++} END {print sum/cnt}')
MINDPS=$(awk -v n=$DPS 'BEGIN {print int(n * 0.5 + 0.5)}')
MAXDPS=$(awk -v n=$DPS 'BEGIN {print int(n * 2 + 0.5)}')
```

Since it is hard to filter on a specific sample name, I instead sort
`bcftools view -s $(bcftools query -l SUF001_NE.q30.nr.vcf.gz | sort | tr '\n' ',' | sed 's/,$//') SUF001_NE.q30.nr.vcf.gz -O z -o SUF001_NE.ssort.q30.nr.vcf.gz`

I can then apply it as a filter:
```bash
bcftools filter \
-i "((FORMAT/DP[0] > ${MINDPL} && FORMAT/DP[0] < ${MAXDPL}) && (FORMAT/DP[1] > ${MINDPS} && FORMAT/DP[1] < ${MAXDPS}))" \
-O z \
-o SUF001_NE.dp.ssort.q30.nr.vcf.gz \
SUF001_NE.ssort.q30.nr.vcf.gz

tabix -p vcf SUF001_NE.dp.ssort.q30.nr.vcf.gz
```

After that filter I end with 276037 and 275594 SNPs for L and S respectively

Next we select variants that are homozygous in one and heterozygous in another
```bash
bcftools filter \
-i '((GT[0]="hom" && GT[1]="het") || (GT[0]="het" && GT[1]="hom"))' \
-O z \
-o SUF001_NE.homhet.dp.ssort.q30.nr.vcf.gz \
SUF001_NE.dp.ssort.q30.nr.vcf.gz

tabix -p vcf SUF001_NE.homhet.dp.ssort.q30.nr.vcf.gz
```

This substantially reduced the variant count to 1000 and 557 for L and S respectively

Finally, I apply a filter to take a heterozygosity of 0.4 to 0.6
```bash
bcftools filter \
-i '(GT[0] ~ "het" && AD[0:1]/(AD[0:0]+AD[0:1]) >= 0.4 && AD[0:1]/(AD[0:0]+AD[0:1]) <= 0.6) || (GT[1] ~ "het" && AD[1:1]/(AD[1:0]+AD[1:1]) >= 0.4 && AD[1:1]/(AD[1:0]+AD[1:1]) <= 0.6)'  \
-O z \
-o SUF001_NE.AF.homhet.dp.ssort.q30.nr.vcf.gz \
SUF001_NE.homhet.dp.ssort.q30.nr.vcf.gz

tabix -p vcf SUF001_NE.AF.homhet.dp.ssort.q30.nr.vcf.gz
```

This last set has to be checked manually


# Manual analysis

From here on, I cannot rely on computational filtering anymore and insteal have to perform manual filtering.

I create TSV files that I can load into an excel with `bcftools view -H $SAMPLE.vcf > $SAMPLE.tsv`

Then I manually go through everything.

# Run 2

After considering the results I noticed many wrong calls and many missed calls. I think this has to do with two things, namely that I call the filters independently, so if I remove one based on quality, and then select the hom/het, SNPs around poor quality fall out. 
I combined the filters into one as follows:

```bash
bcftools filter -i "QUAL >= 30 && FORMAT/DP[0] >= 10 && FORMAT/DP[1] >= 10 && ( \
  (GT[0] = \"hom\" && GT[1] = \"hom\" && (FORMAT/AD[0:1])/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) >= ${MIN_HET} && (FORMAT/AD[0:1])/(FORMAT/AD[0:0]+FORMAT/AD[0:1]) <= ${MAX_HET}) || \
  (GT[0] = \"hom\" && GT[1] = \"het\" && (FORMAT/AD[1:1])/(FORMAT/AD[1:0]+FORMAT/AD[1:1]) >= ${MIN_HET} && (FORMAT/AD[1:1])/(FORMAT/AD[1:0]+FORMAT/AD[1:1]) <= ${MAX_HET}))" \
   ./vcf_output/filtered_vcfs/${sample}.no_repeats.sorted.vcf.gz -o ./vcf_output/filtered_vcfs/${sample}.final.vcf.gz
```

In addition, I increased the min-mapping-quality and min-base-quality to 20, and included a min-coverage of 10 as well.

I reran the entire pipeline, for future projects I should probably leave out the analysis parts that have already been performed.