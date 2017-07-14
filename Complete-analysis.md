# Complete analysis

Though we have striven to make as few assumptions as possible about the steps and tools used to generate the prerequisite data for the use of DRUID, we present here a complete analysis (as done in our lab), including all setup work required to successfully process RNA-seq data.

## Description

For this example we will be analyzing a 4SU metabolic labeling time-course experiment performed with HEK293 cells. Additionally, 4SU-labeled _Drosophila melanogaster_ and unlabeled _Saccharomyces cerevisiae_ RNA were spiked into each sample. We will therefore be mapping reads to a combined reference genomes. Briefly, the steps we will be covering include:

0. [Preparing the reference genome](#step-0-preparing-the-reference-genome)
1. [Obtaining the RNA-seq data](#step-1-obtaining-the-rna-seq-data)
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
mkdir hg38dm6ce10 && cd $_
cat ../hg38/hg38_baseChromosomes_label.fa ../dm6/dm6_baseChromosomes_label.fa ../ce10/ce10_label.fa > hg38Bdm6Bce10.fa
cat ../hg38/hg38_baseChromosomes_label.gtf ../dm6/dm6_baseChromosomes_label.gtf ../ce10/ce10_label.gtf > hg38Bdm6Bce10.gtf
```

Choose transcript with the longest exonic sequence as representative transcript. Use corresponding introns unless they overlap with any other exon.
```shell
Rscript ../../../Scripts/processGTF.R hg38Bdm6Bce10.gtf
samtools faidx hg38Bdm6Bce10.fa
cut -f1,2 hg38Bdm6Bce10.fa.fai | sort -k1,1 > sizes.genome
cd ../..
```
<details>
<summary>process_GTF.R</summary>
<p>
---
```R
#!/usr/bin/env Rscript

args = commandArgs(trailingOnly=TRUE)

if ( length(args)!=1 ) {
  stop("One argument must be supplied (input gtf).\n", call.=FALSE)
}
if ( !grep("\\.gtf$", args[1], perl=TRUE)) {
  stop("Please ensure supplied file has suffix .gtf.\n", call.=FALSE)
}
gtf <- args[1]

require('GenomicFeatures')
require('rtracklayer')
require('plyr')

txdb <- makeTxDbFromGFF(gtf)

# pick a transcript with the longest processed length
# as the representative transcript for each gene
transcripts.length <- transcriptLengths(txdb)
transcripts.length <- ddply(
  transcripts.length,
  .(gene_id),
  function(x){x[which.max(x$tx_len),]}
)
row.names(transcripts.length) <- transcripts.length$tx_name

# prepare required fields for GTF file and save to disk
exons <- exons(
  txdb,
  columns = c('gene_id', 'tx_name', 'exon_rank', 'exon_name'),
  vals=list(tx_id=transcripts.length$tx_id)
)
mcols(exons)$type <- 'exon'
mcols(exons)$source <- 'refGene'
mcols(exons)$gene_name <- mcols(exons)$gene_id
names(mcols(exons))[2] <- 'transcript_id'
names(mcols(exons))[3] <- 'exon_number'
names(mcols(exons))[4] <- 'exon_id'

export(
  exons,
  sub("\\.gtf$", ".exons.gtf", gtf, perl=TRUE),
  format='gtf'
)

# also save a version where no exons overlap
ov <- findOverlaps(
  exons,
  type="any",
  ignoreSelf=TRUE,
  select="arbitrary"
)
exons <- exons[is.na(ov)]

export(
  exons,
  sub("\\.gtf$", ".exons.no.gtf", gtf, perl=TRUE),
  format='gtf'
)

# pick introns corresponding to representative transcript
# above
introns <- intronsByTranscript(txdb, use.names=TRUE)
introns <- unlist(introns)
mcols(introns)$transcript_id <- names(introns)
mcols(introns)$exon_number <- unlist(sapply(rle(mcols(introns)$transcript_id)$lengths, function(x){seq(1, x)}))
introns <- introns[mcols(introns)$transcript_id %in% transcripts.length$tx_name]

# remove introns overlapping with any annotated exon
exons.all <- exonsBy(txdb, by="tx", use.names=TRUE )
ov <- findOverlaps(
  subject = exons.all,
  query = introns,
  select = 'first'
)
introns <- introns[is.na(ov)]

# prepare required fields for GTF file and save to disk
mcols(introns)$type <- 'exon'
mcols(introns)$source <- 'refGene'
mcols(introns)$gene_id <- transcripts.length[mcols(introns)$transcript_id, "gene_id"]
mcols(introns) <- mcols(introns)[,c(5,1:4)] # rearrange columns to be consistent when writing gtf
mcols(introns)$exon_id <- paste(
  substr( # transcript without suffix
    x = mcols(introns)$transcript_id,
    start = 0,
    stop = nchar( mcols( introns )$transcript_id ) - 1
  ),
  paste(
    mcols(introns)$exon_number, # exon number
    substr( # organism suffix
      x = mcols(introns)$transcript_id,
      start = nchar( mcols( introns )$transcript_id ),
      stop = nchar( mcols( introns )$transcript_id )
    ),
    sep = ''
  ),
  sep = '.'
)
mcols(introns)$gene_name <- mcols(introns)$gene_id
names(introns) <- NULL

export(
  introns,
  sub("\\.gtf$", ".introns.gtf", gtf, perl=TRUE),
  format='gtf'
)
```
---
</p>
</details>

Finally we need to index the genome using STAR.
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
```

## Step 1: Obtaining the RNA-seq data