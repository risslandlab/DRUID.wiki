# Complete analysis

Though we have striven to make as few assumptions as possible about the steps and tools used to generate the prerequisite data for the use of DRUID, we present here a complete analysis (as done in our lab), including all setup work required to successfully process RNA-seq data.

## Description

For this example we will be analyzing a 4SU metabolic labeling time-course experiment performed with HEK293 cells. Additionally, 4SU-labeled _Drosophila melanogaster_ and unlabeled _Saccharomyces cerevisiae_ RNA were spiked into each sample. We will therefore be mapping reads to a combined reference genomes. Briefly, the steps we will be covering include:

0. Preparing the reference genome
1. Obtaining the RNA-seq data
2. Preprocessing the RNA-seq data
3. Aligning reads to genome
4. Quantifying gene expression with HTSeq
5. Quantifying gene expression with an alternate method
6. Running DRUID analysis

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
```