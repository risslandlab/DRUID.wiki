# Walkthrough

* [Prerequisites](####Prerequisites)
* [GTFs](####GTFs)

#### Prerequisites?

DRUID is meant to be an addition to standard RNA-seq pipelines. Prior to running DRUID we ensure our sequencing results are of high quality using [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and then trim/clip our reads using [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic). Since we usually use exogenous whole organism spike-ins we use [STAR](https://github.com/alexdobin/STAR) to map reads to a merged reference genome comprised of multiple species. We use genomes obtained from UCSC using both their [web interface](https://genome.ucsc.edu/]) and [kentUtils](https://github.com/ENCODE-DCC/kentUtils). Genomes are merged by simply appending an organism specific letter, e.g. 'h' for human, to potential non-unique identifiers such as chromosome and gene names, and then concatenating files. Finally, before proceeding to DRUID specific steps, we quantify gene expression using [htseq-count](http://www-huber.embl.de/HTSeq/doc/count.html) of [HTSeq](http://www-huber.embl.de/HTSeq/doc/overview.html).

#### GTFs

cheesesteakjimmys




