# Sequence processing

The sequence processing analyses were performed following the DADA2 pipeline tutorial (version 1.16), available [here](https://benjjneb.github.io/dada2/tutorial.html).

## Starting
This workflow assumes that the sequencing data meets certain criteria:

* Samples have been demultiplexed, i.e. split into individual per-sample fastq files.
* Non-biological nucleotides have been removed, e.g. primers, adapters, linkers, etc.
* If paired-end sequencing data, the forward and reverse fastq files contain reads in matched order. (In our case, we are working with single-end sequences)

1. Loading the dada2 package:
```
library(dada2)
packageVersion("dada2")
```

2. Defining the path where the downloaded sequences are located:
```
path <- "C:/Users/path"
list.files(path)
```

3. Now we read in the names of the fastq files:
```
fnFs <- sort(list.files(path, pattern=".fastq", full.names = TRUE))
fnFs
```

## Quality profiles

4. Visualizing the quality profiles of the reads:
```
plotQualityProfile(fnFs[1:2])
```
![quality](https://github.com/Yef05/Images/blob/main/Quality.png)
In this plot, the mean quality score at each position is shown by the green line. Based on this, we will truncate the reads at position 70 where the quality distribution crashes.

## Filter and trim

5. Assign the filenames for the filtered fastq files.
```
filtFs <- file.path(path, "filtered", paste0(sample.names, "filt.fastq"))
names(filtFs) <- sample.names
```

6. We’ll use standard filtering parameters
```maxN```: After truncation, sequences with more than maxN Ns will
be discarded.
```truncQ```: Truncate reads at the first instance of a quality score less
than or equal to truncQ.
```rm.phix```: If TRUE, discard reads that match against the phiX
genome, as determined by isPhiX.
```maxEE```:  After truncation, reads with higher
than maxEE "expected errors" will be discarded.
```
out <- filterAndTrim(fnFs2, filtFs2, truncLen=c(70),
                      maxN=0, maxEE=c(2), truncQ=13, rm.phix=TRUE,
                      compress=FALSE, multithread=FALSE)
```

## Error Rates

7. The DADA2 algorithm makes use of a parametric error model (```err```) and every amplicon dataset has a different set of error rates. The ```learnErr``` method learns this error model from the data, by alternating estimation of the error rates and inference of sample composition until they converge on a jointly consistent solution.
```
errF2 <- learnErrors(filtFs2, multithread=TRUE)
errF2
```
8.  Visualize the stimated error rates:
```
plotErrors(errF2, nominalQ=TRUE)
```
![Error](https://github.com/Yef05/Images/blob/main/Error.png)

## Sample Inference

9. Apply the core sample inference algorithm to the filtered and trimmed sequence data.
```
dadaFs2 <- dada(filtFs2, err=errF2, multithread=TRUE)
```

10. Inspect the returned ```dada-class``` object:
```
dadaFs2[[1:20]]
```
Here, the DADA2 algorithm infer the true sequence variants from the unique sequences in the first sample.

## Construct sequence table

11. We  now construct an amplicon sequence variant table (ASV) table.
```
seqtab2 <- makeSequenceTable(dadaFs2)
dim(seqtab2)
```

12. Inspect distribution of sequence lengths:
```
table(nchar(getSequences(seqtab2)))
```

## Remove chimeras

13. Chimeric sequences are identified if they can be exactly reconstructed by combining a left-segment and a right-segment from two more abundant “parent” sequences.
```
seqtab2.nochim <- removeBimeraDenovo(seqtab2, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab2.nochim)
```

14. Estimate the frequency of chimeric sequences.
```
sum(seqtab2.nochim)/sum(seqtab2)
```

## Track reads through the pipeline

15. Looking at the number of reads that made it through each step in the pipeline:
```
getN2 <- function(x) sum(getUniques(x))
track2 <- cbind(out2, sapply(dadaFs2, getN2), sapply(dadaFs2, getN2), rowSums(seqtab2.nochim))
colnames(track2) <- c("input", "filtered", "denoisedF", "denoisedR", "nonchim")
rownames(track2) <- sample.names2
head(track2)
```

## Assign taxonomy

16. Downloading the ```silva_nr_v132_train_set.fa.gz``` file, and placing it in the directory with the fastq files.

17. The ```assignTaxonomy``` function takes as input a set of sequences to be classified and a training set of reference sequences with known taxonomy, and outputs taxonomic assignments.
```
taxa2 <- assignTaxonomy(seqtab2.nochim, "C:/Users/directory/silva/silva_nr_v132_train_set.fa.gz", multithread=TRUE)
head(taxa2)
```

18. Inspecting the taxonomic assignments:
```
taxa.print <- taxa
rownames(taxa.print) <- NULL
head(taxa.print)
```

## Phyloseq object

19. Calling the needed libraries:
```
library(phyloseq)
library(Biostrings)
```

20. Assigning the metadata (Treatment):
```
mt <- substr(sample.names2, nchar(sample.names2)-8, nchar(sample.names2)-6)
Treatment <- ifelse(as.numeric(mt) >= 381, "Control", "Fire")
samdf2 <- data.frame(SampleID = samples.out, Treatment = Treatment)
head(samdf2)
```

21. Constructing a phyloseq object
```
ps <- phyloseq(otu_table(seqtab2.nochim, taxa_are_rows=FALSE),
               sample_data(samdf2),
               tax_table(taxa2))
ps
```

22. Removing NAs from the Genus category:
```
taxa2.print <- taxa2
head(taxa2.print)
taxa2.print <- taxa2[!is.na(taxa2[, "Genus"]) & taxa2[, "Genus"] != "", ]
ps <- phyloseq(otu_table(seqtab2.nochim, taxa_are_rows=FALSE),
                   sample_data(samdf2),
                   tax_table(taxa2.print))
```

23. Using short names for the ASVs:
```
dnaNA <- Biostrings::DNAStringSet(taxa_names(ps))
names(dnaNA) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dnaNA)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
```

The Phyloseq object is the one we are going to use for the posterior diversity analyses.


