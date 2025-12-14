#########################Object creation: DADA2 #########################
library(dada2)
set.seed(1)
path <- "C:/Users/kmmuf/Desktop/Aiptasia2Mo/All_runs_16S_fastqs" # CHANGE ME to the directory containing the fastq files after unzipping.
list.files(path)
# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="_R1_001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2_001.fastq.gz", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
plotQualityProfile(fnFs[300:301])
plotQualityProfile(fnRs[300:301])
# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(210,160),
                     maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
                     compress=TRUE, multithread=FALSE) # On Windows set multithread=FALSE
head(out)

errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)
plotErrors(errF, nominalQ=TRUE)
plotErrors(errR, nominalQ=TRUE)
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
table(nchar(getSequences(seqtab)))
seqtab2 <- seqtab[,nchar(colnames(seqtab)) %in% 230:270]
seqtab.nochim <- removeBimeraDenovo(seqtab2, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)
taxa <- assignTaxonomy(seqtab.nochim, "C:/Users/kmmuf/Documents/Silvatrain/KMM_aipmag_added_silva_nr99_v138.1_wSpecies_train_set.fa", multithread=TRUE)
taxa.print <- taxa # Removing sequence rownames for display only
rownames(taxa.print) <- NULL
head(taxa.print)
## Track table
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
write.csv(track, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/tracking.csv")
##
library(phyloseq); packageVersion("phyloseq")
library(Biostrings); packageVersion("Biostrings")
library(ggplot2); packageVersion("ggplot2")
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE), 
               tax_table(taxa))
sample_names(ps)
dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps
sampledata<-as.data.frame(read.csv("C:/Users/kmmuf/Desktop/Aiptasia2Mo/metadata_for_6mo.csv"))
sampledata
sampledata=sample_data(sampledata)
rownames(sampledata)<-(sampledata$sample)
result <- setdiff( unlist(sample_names(ps)), unlist(rownames(sampledata)))
#these were sequences with a poor run
physeq_filtered <- prune_samples(!(sample_names(ps) %in% result), ps)
ps2<-merge_phyloseq(physeq_filtered,sampledata)
ps2
saveRDS(ps2, "C:/Users/kmmuf/Desktop/Aiptasia2Mo/starting_ps_2.rds")

# phyloseq-class experiment-level object
# otu_table()   OTU Table:          [ 2839 taxa and 590 samples ]:
#   sample_data() Sample Data:        [ 590 samples by 11 sample variables ]:
#   tax_table()   Taxonomy Table:     [ 2839 taxa by 7 taxonomic ranks ]:
#   refseq()      DNAStringSet:       [ 2839 reference sequences ]
# taxa are columns

# ###########
# data_otus<-otu_table(ps2)
# data_refseq_flat<-data.frame(refseq(ps2))
# colnames(data_otus)<-data_refseq_flat$refseq.ps2.
# str(refseq(ps2))
# taxawm <- assignTaxonomy(data_otus, "C:/Users/kmmuf/Documents/Silvatrain/KMM_aipmag_added_silva_nr99_v138.1_wSpecies_train_set.fa", multithread=TRUE)
# taxa.print.wm <- taxawm # Removing sequence rownames for display only
# rownames(taxa.print.wm) <- NULL
# head(taxa.print.wm)
# row.names(taxawm)<-taxa_names(ps2)
# ps3 <- phyloseq(sample_data(ps2), otu_table(ps2),
#                                refseq(ps2),tax_table(taxawm))
# saveRDS(ps3, "C:/Users/kmmuf/Desktop/Aiptasia2Mo/ps3.rds")
# View(tax_table
#      (ps3))
