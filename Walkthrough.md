# Walkthrough

* [Prerequisites](#prerequisites)
* [GTFs](#gtfs)
* [preDRUID](#predruid)
* [DRUID](#druid)

#### Prerequisites

DRUID is meant to be an addition to standard RNA-seq pipelines. Prior to running DRUID we ensure our sequencing results are of high quality using [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and then trim/clip our reads using [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic). Since we usually use exogenous whole organism spike-ins we use [STAR](https://github.com/alexdobin/STAR) to map reads to a merged reference genome comprised of multiple species. We use genomes obtained from UCSC using both their [web interface](https://genome.ucsc.edu/]) and [kentUtils](https://github.com/ENCODE-DCC/kentUtils). Genomes are merged by simply appending an organism specific letter, e.g. 'h' for human, to potential non-unique identifiers such as chromosome and gene names, and then concatenating files. Finally, before proceeding to DRUID specific steps, we quantify gene expression using [htseq-count](http://www-huber.embl.de/HTSeq/doc/count.html) of [HTSeq](http://www-huber.embl.de/HTSeq/doc/overview.html).

After following the above pipeline, we are left with STAR alignments in bam format which we place in a single directory, as well as read counts for each gene across the different samples which we merge into a single table.

#### GTFs

Standard RNA-seq analyses usually only consider reads mapping to exons. For DRUID we are interested in reads mapping to intronic regions and so we have to generate a gtf file with intron coordinates. Because of alternative splicing, a region annotated as intronic in one transcript might be exonic in another. To create a gtf file of intron regions that are never identified as potentially exonic we wrote a helper [R script](https://github.com/risslandlab/DRUID/blob/master/process_GTF.R) that given a standard gtf file of exons obtained using [genePredToGtf](https://github.com/ENCODE-DCC/kentUtils) outputs a gtf of introns, where the introns are taken from the longest transcript for every gene, and removed if they intersect with any exon or an intron from another gene on the same strand. An additional exon gtf file is also output that removes any exons that overlap on the same strand but belong to different genes, this prevents double counting in our preDRUID intersection method. We also index the fasta file and extract genome sizes for subsequent steps.

```shell
$ Rscript path/to/DRUID/process_GTF.R example.gtf
$ samtools faidx example.fa
$ cut -f1,2 example.fa.fai | sort -k1,1 > sizes.genome
```

The use of this script is not a requirement, however, any gtf used should conform to the UCSC style.

#### preDRUID

Once the above steps are completed five shell variables need to be set and exported:

Variable | Description
-------- | -----------
GTF_NO_EXON | path to gtf with exonic coordinates (preferably the one generated using [processGTF.R](https://github.com/risslandlab/DRUID/blob/master/processGTF.R)
GTF_INTRON | path to gtf with intronic coordinates (preferably the one generated using [processGTF.R](https://github.com/risslandlab/DRUID/blob/master/processGTF.R)
GENOME_SIZES | path to table of genome sizes created above
BAM_PATH | path to directory containing bam files
GENOME_SIZES | path to a tsv of chromosome sizes

Once the variables are set the preDRUID script can be run without any parameters:


```shell
$ path/to/DRUID/preDRUID.sh
```

This should create a folder called *intersect* in the present working directory. The folder will contain numerous csv files which will be merged together at a subsequent step.

#### DRUID

When preDRUID.sh has finished running, half-lives can then be calculated using [DRUID.R](https://github.com/risslandlab/DRUID/blob/master/DRUID.R). This R script provides numerous function definitions and is meant to be run interactively. A brief example section towards the end of the script outlines what information needs to be provided for the calculations to complete successfully.