# Complete analysis

Though we have striven to make as few assumptions as possible about the steps and tools used to generate the prerequisite data for the use of DRUID, we present here a complete analysis (as done in our lab), including all setup work required to successfully process RNA-seq data.

## Description

For this example we will be analyzing a 4SU metabolic labeling time-course experiment performed with HEK293 cells. Additionally, 4SU-labeled _Drosophila melanogaster_ and unlabeled _Saccharomyces cerevisiae_ RNA were spiked into each sample. We will therefore be mapping reads to a combined reference genomes. Briefly, the steps we will be covering include:

0. [Preparing the reference genome](#step-0-preparing-the-reference-genome)
1. [Obtaining the RNA-seq data](#step-1-obtaining-the-rna-seq-data)
2. [Preprocessing the RNA-seq data](#step-2-preprocessing-the-rna-seq-data)
3. [Aligning reads to genome](#step-3-aligning-reads-to-genome)
4. [Quantifying gene expression with HTSeq](#step-4-quantifying-gene-expression-with-htseq)
5. [Quantifying gene expression with an alternate method](#step-5-quantifying-gene-expression-with-an-alternate-method)
6. [Running DRUID analysis](#step-6-running-druid-analysis)

The following directory structure is assumed:

```shell
.
├── Analysis  # Directory for all analyses
│   └── HEK293_R1  # Data set specific analysis folder
│       └── ...
├── ExternalData
│   ├── Genomes  # Reference genome sequences and annotations
│   │   └── ...
│   └── IndexedGenomes  # STAR indexed reference genomes
│       └── ...
├── RawSequencingData
│   └── HEK293_R1
│       └── ...
└── Scripts  # All in-house scripts
    └── ...
```

Lastly, this analysis was run on a computer with 8 threads and 32 GB of RAM.

## Step 0: Preparing the reference genome

The prerequisites for this step include the twoBitToFa and genePredToGtf binaries from [kentUtils](https://github.com/ENCODE-DCC/kentUtils). 

Prepare a directory for keeping reference genomes.
```shell
mkdir -p ExternalData/Genomes && cd $_
```

Obtain human reference genome.
```shell
mkdir hg38 && cd $_
wget http://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit
twoBitToFa hg38.2bit hg38.fa
genePredToGtf -utr hg38 refGene hg38.gtf
```

The standard gtf and fasta files contain references to additional chromosomes beyond the standard 22 + X/Y/M, so the files were filtered. Additionally, for combining genomes in the future, modify the gtf and fasta files by appending an 'h' to each field in the gtf and each chromosome reference in the fasta file.
```shell
cat hg38.fa | ../../../Scripts/filterFasta.pl > hg38.baseChromosomes.fa
cat hg38.gtf | grep -P "^chr[0-9A-Z]{1,2}\s" > hg38.baseChromosomes.gtf
sed -r 's/chr\S+/&h/g' < hg38.baseChromosomes.fa > hg38_baseChromosomes_label.fa
cat hg38.baseChromosomes.gtf |\
  sed -r 's/(chr\S+)|(gene_id "[^"]+)|(transcript_id "[^"]+)|(exon_id "[^"]+)|(gene_name "[^"]+)/&h/g'>\
  hg38_baseChromosomes_label.gtf
cd ..
```

Perform similar steps for both fly and yeast reference genomes.
```shell
# fly
mkdir dm6 && cd $_
wget http://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips/dm6.2bit
twoBitToFa dm6.2bit dm6.fa
genePredToGtf -utr dm6 refGene dm6.gtf
cat dm6.fa | ../../../Scripts/filterFasta.pl > dm6.baseChromosomes.fa
cat dm6.gtf | grep -P "^chr[0-9A-Z]{1,2}\s" > dm6.baseChromosomes.gtf
sed -r 's/chr\S+/&f/g' < dm6.baseChromosomes.fa > dm6_baseChromosomes_label.fa
cat dm6.baseChromosomes.gtf |\
  sed -r 's/(chr\S+)|(gene_id "[^"]+)|(transcript_id "[^"]+)|(exon_id "[^"]+)|(gene_name "[^"]+)/&f/g'>\
  dm6_baseChromosomes_label.gtf
cd ..

# yeast
mkdir sacCer3 && cd $_
wget http://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/bigZips/sacCer3.2bit
twoBitToFa sacCer3.2bit sacCer3.fa
genePredToGtf -utr sacCer3 sgdGene sacCer3.gtf
sed -r 's/chr\S+/&y/g' < sacCer3.fa > sacCer3_label.fa
cat sacCer3.gtf |\
  sed -r 's/(chr\S+)|(gene_id "[^"]+)|(transcript_id "[^"]+)|(exon_id "[^"]+)|(gene_name "[^"]+)/&y/g'>\
  sacCer3_label.gtf
cd ..
```

Create a single reference genome by merging different species together.
```shell
mkdir hg38dm6sacCer3 && cd $_
cat ../hg38/hg38_baseChromosomes_label.fa ../dm6/dm6_baseChromosomes_label.fa ../sacCer3/sacCer3_label.fa > hg38dm6sacCer3.fa
cat ../hg38/hg38_baseChromosomes_label.gtf ../dm6/dm6_baseChromosomes_label.gtf ../sacCer3/sacCer3_label.gtf > hg38dm6sacCer3.gtf
```

Choose transcript with the longest exonic sequence as representative transcript. Use corresponding introns unless they overlap with any other exon.
```shell
Rscript ../../../Scripts/process_GTF.R hg38dm6sacCer3.gtf
samtools faidx hg38dm6sacCer3.fa
cut -f1,2 hg38dm6sacCer3.fa.fai | sort -k1,1 > sizes.genome
cd ../..
```

The [process_GTF.R](https://github.com/risslandlab/DRUID/blob/master/process_GTF.R) script is in the DRUID repository. Finally we need to index the genome using STAR.
```shell
mkdir IndexedGenomes && cd $_
mkdir hg38dm6sacCer3_50 && cd $_
STAR \
  --runThreadN 8 \
  --runMode genomeGenerate \
  --genomeDir . \
  --genomeFastaFiles ../../Genomes/hg38dm6sacCer3/hg38dm6sacCer3.fa \
  --sjdbGTFfile ../../Genomes/hg38dm6sacCer3/hg38dm6sacCer3.gtf \
  --genomeSAsparseD 2 \
  --sjdbOverhang 50 >STAR_stdout_$(date +%F) 2> STAR_stderr_$(date +%F)
cd ../../..
```

## Step 1: Obtaining the RNA-seq data

The data will be available from [NCBI](https://www.ncbi.nlm.nih.gov/sra) soon. The pipeline assumes that the RNA-seq data is in gzipped fastq format. Specifically, the tutorial expects the following data structure once data is obtained:

```shell
├── RawSequencingData
    └── HEK293_R1
        └── HEK293_R1_01.fastq.gz
        └── HEK293_R1_02.fastq.gz
        └── HEK293_R1_04.fastq.gz
        └── HEK293_R1_08.fastq.gz
        └── HEK293_R1_12.fastq.gz
        └── HEK293_R1_24.fastq.gz
```

## Step 2: Preprocessing the RNA-seq data

Let's make and change into the analysis directory and prepare a file that specifies the path to the files we will be working on.

```shell
mkdir -p Analysis/HEK293_R1 && cd $_
find ../../RawSequencingData/HEK293_R1 | grep fastq.gz$ > data.files.txt
```

Now we can run [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) to check the quality of our libraries. Please refer to the website on how to interpret the results.

```shell
mkdir FastQC
fastqc --outdir FastQC --threads 8 $(cat data.files.txt)
```

Assuming the data files are OK, we can trim them for quality and clip adapters with [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic). The [batch_Trimmomatic.sh](https://github.com/risslandlab/DRUID/blob/master/Scripts/batch_Trimmomatic.sh) script does make some assumptions about location of the Trimmomatic directory, however, it can be easily edited.

``` shell
../../Scripts/batch_Trimmomatic.sh data.files.txt 
find ${PWD}/TrimmedReads/ -iname "*.fastq.gz" > data.files.trimmed.txt
```

A lot of the scripts that follow reference the same files. To reduce the amount of typing, especially if the analysis needs to be rerun, we create a short script that sets some variable.

```shell
cat > setVars.sh
export DATA=${PWD}/TrimmedReads/
export GENOME=${PWD}/../../ExternalData/IndexedGenomes/hg38dm6sacCer3_50/
export FASTA=${PWD}/../../ExternalData/Genomes/hg38dm6sacCer3/hg38dm6sacCer3.fa
export GTF=${PWD}/../../ExternalData/Genomes/hg38dm6sacCer3/hg38dm6sacCer3.gtf
export GTF_EXON=${PWD}/../../ExternalData/Genomes/hg38dm6sacCer3/hg38dm6sacCer3.exons.gtf
export GTF_INTRON=${PWD}/../../ExternalData/Genomes/hg38dm6sacCer3/hg38dm6sacCer3.introns.gtf
export GTF_NO_EXON=${PWD}/../../ExternalData/Genomes/hg38dm6sacCer3/hg38dm6sacCer3.exons.no.gtf
export GENOME_SIZES=${PWD}/../../ExternalData/Genomes/hg38dm6sacCer3/sizes.genome
EOF  # press Ctrl^D
source setVars.sh
```

## Step 3: Aligning reads to genome

Because we set the variables in the previous step, a couple scripts: [batch_STAR.sh](https://github.com/risslandlab/DRUID/blob/master/Scripts/batch_STAR.sh) and [STAR2BAM.sh](https://github.com/risslandlab/DRUID/blob/master/Scripts/STAR2BAM.sh), do all the required work for this step.

```shell
../../Scripts/batch_STAR.sh data.files.trimmed.txt
../../Scripts/STAR2BAM.sh
../../Scripts/STARlogs.sh
```

The above steps should run STAR which maps reads to the reference genome, and then move the resulting bam files to a single directory. They also extract and consolidate some of the mapping statistics in a single Logs directory. We then set the path to that directory as a variable for subsequent steps.

```shell
export BAM_PATH=$PWD/BAM
```

## Step 4: Quantifying gene expression with HTSeq

[htseq-count](http://htseq.readthedocs.io/en/release_0.9.0/count.html?highlight=htseq-count) is a script that's part of the Python package HTSeq and quantifies reads mapping to specific features. The wrapper script [batch_htseq_parallel_exons_introns.sh](https://github.com/risslandlab/DRUID/blob/master/Scripts/batch_htseq_parallel_exons_introns.sh) use htseq-count to quantify reads mapping to exons and introns at the gene level and uses [GNU Parallel](https://www.gnu.org/software/parallel/) to speed up the process. The Perl script [htseqGeneCountsMerge.pl](https://github.com/risslandlab/DRUID/blob/master/Scripts/htseqGeneCountsMerge.pl) merges the multiple result files into a single table. 

```shell
../../Scripts/batch_htseq_parallel_exons_introns.sh
cd htseq_exons_introns
../../../Scripts/htseqGeneCountsMerge.pl
cd ..
```

## Step 5: Quantifying gene expression with an alternate method

Though htseq-count is capable of quantifying reads that map to introns we wanted some more control over how overlapping features, as well as reads spanning exon-intron boundaries are handled so we developed an alternate means quantifying reads mapping to introns. The method we developed is contained within the [preDRUID.sh](https://github.com/risslandlab/DRUID/blob/master/preDRUID.sh) script. Briefly the script used various tools from the [bedtools](http://bedtools.readthedocs.io/en/latest/) suite to determine the intersection of mapped reads and features. 

```shell
../../Scripts/preDRUID.sh
```

This should create a folder called intersect in the present working directory. The folder will contain numerous csv files which will be merged together at a subsequent step. The script does use /dev/shm for the storage of temporary files in memory. The directory used for the storage of temporary files can be changed, however, runtimes can be affected as a result.

## Step 6: Running DRUID analysis

Once the above steps have been completed the final steps take place in an interactive R session. Open R and run all the code in [DRUID.R](https://github.com/risslandlab/DRUID/blob/master/DRUID.R) up to, but not including, the example section. The following steps can then be run to determine half-lives for the tutorial data.

```R
# Gathering required data.

htseq <- read.delim(
  "htseq_exons_introns/combined_exon.txt",
  stringsAsFactors = FALSE
)

# Table of exonic read counts. Row names are genes and column names are
#   the different samples (time points).
data.reads <- htseq[htseq$Organism=='h', -2]
row.names(data.reads) <- data.reads$Gene
data.reads$Gene <- NULL
data.reads <- Filter(data.reads)

# Table of spike-in read counts (not required for DRUID), similar in
#   appearance to the previous table.
spike.reads <- htseq[htseq$Organism=='f', -2]
row.names(spike.reads) <- spike.reads$Gene
spike.reads$Gene <- NULL
spike.reads <- Filter(spike.reads)

# Vector of library sizes e.g. can be obtained from STAR log files.
STAR.logs <- read.delim(
  "Logs/Logs.tsv",
  header=FALSE, sep = " ",
  col.names = c("Sample", "Input", "Unique", "Multi", "TooMany")
)
library.sizes <- STAR.logs$Unique


# Read preDruid results, hopefully the only csvs present in the directory
csvs <- dir("./intersect", pattern = "csv$", full.names = TRUE)  
# Reorder the files so that they are in increasing time order, there are four
#   files per timepoint, positive and negative strand for both exons and
#   introns. The order of these four files should be consistent for each time-
#   point.

#csvs <- csvs[c(5:8, 13:24, 1:4, 9:12, 25:28)]  # no need to do it here

# We will read in preDRUID results for exonic features for completeness, but we
#   wont actually be using them.
suffixes <- c(".1", ".2", ".4", ".8", ".12", ".24")
exons.negative.strand <- ExtractAndMerge(csvs, 4, 0, suffixes = suffixes)
exons.positive.strand <- ExtractAndMerge(csvs, 4, 1, suffixes = suffixes)
exons.all <- rbind(exons.negative.strand, exons.positive.strand)

# Read in and merge the preDRUID results for introns
introns.negative.strand <- ExtractAndMerge(csvs, 4, 2, suffixes = suffixes)
introns.positive.strand <- ExtractAndMerge(csvs, 4, 3, suffixes = suffixes)
introns.all <- rbind(introns.negative.strand, introns.positive.strand)

# Calculate half-lives

# Standard spike-in method
times <- c(1, 2, 4, 8, 12, 24)  # timepoints at which samples were collected
data <- data.reads
norm <- colSums(spike.reads)

half.lives.spikeins <- LeaveOneOut(times, data, norm, HalfLives4SU)

# DRUID
times <- c(1, 2, 4, 8, 12, 24)  # timepoints at which samples were collected
data <- data.reads
# preDRUID results will contain information about reads mapping to all 
#   organisms / spike-ins. We need to specify that we want only those
#   corresponding to the organism under study.
introns.human <- introns.all[introns.all$organism == "h", ]
half.lives.DRUID <- DRUID(
  x = times,
  introns = introns.human,
  data = data,
  lib.sizes = library.sizes,
  path = "DRUID.replicate.1",
  kmeans.seed = 42
)

# Downstream analysis ...
```
