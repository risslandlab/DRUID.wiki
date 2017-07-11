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


```shell
mkdir -p ExternalData/Genomes && cd $_
$ mkdir -p ExternalData/Genomes && cd $_
```