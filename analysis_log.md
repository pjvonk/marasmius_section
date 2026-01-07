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

### <mark>Not yet implemented</mark>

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

I start by testing this on SUF001_NE L and S. I get a lot more variants than anticipated
I get 530060 SNPs compared to the reference without quality parameters and 529849 with quality parameters. 

I will now start filtering on multiple levels on the sample without quiality filtering. The depth of SUF001_NE_S and L is 70.9482 and 117.771 respectively. I set their depth allowance to 35-140 and 58-234 respectively.

I start by compressing and indexing: `bgzip -c {}.vcf > {}.vcf.gz && tabix {}.vcf.gz`

Next I can filter on multiple thing. First quality:
`bcftools filter -i 'QUAL > 20' -O z -o SUF001_NE.qualfilt.vcf.gz SUF001_NE.vcf.gz`

We go from 530060 to 393344 variants

Then we also filter on depth: 
So here we say the DP of sample 0 should be between 35 and 140 and sample 1 between 58 and 232
```bash
bcftools filter \
-i '((FMT/DP[0] > 35 && FMT/DP[0] < 140) || (FMT/DP[1] > 58 && FMT/DP[1] < 232))' \
-O z \
-o SUF001_NE.DPfilt.vcf.gz \
SUF001_NE.qualfilt.vcf.gz
```

Then it goes down to 345470

Now I need to select sites where one is heterozygous and the other homozygous.
Here we say either sample 0 is homozygous and 1 is heterozygous, or sample 0 is heterozygous and sample 1 is homozygous. 
```bash
bcftools filter \
-i '((GT[0]="hom" && GT[1]="het") || (GT[0]="het" && GT[1]="hom"))' \
-O z \
-o SUF001_NE.homhet.vcf.gz  \
SUF001_NE.DPfilt.vcf.gz
```

Finally I want to have the allele frequency between 0.3 and 0.7 to ensure that it is a proper heterozygote. 
Here we check if OR sample 0 is het and has an AD (alternative depth) of 0.3 to 0.7 OR sample 1 het and has an AD of 0.3 to 0.7
```bash
bcftools filter \
-i '((GT[0]="het" && (AD[0:1]/FMT/DP[0] >= 0.3 && AD[0:1]/FMT/DP[0] <= 0.7)) || \
(GT[1]="het" && (AD[1:1]/FMT/DP[1] >= 0.3 && AD[1:1]/FMT/DP[1] <= 0.7)))' \
-O z \
-o SUF001_NE.truehet.vcf.gz \
SUF001_NE.homhet.vcf.gz
```

This results in 474 SNPs. This is still more than I expected. Changing it to 0.4 to 0.6 reduces it to 99. which is what I did. 

