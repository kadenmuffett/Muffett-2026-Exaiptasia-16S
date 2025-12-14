pstissues2 <- readRDS("C:/Users/kmmuf/Desktop/Aiptasia2Mo/pstissues2.rds")
library(phyloseq)
library(microbiome)
pstissues2
# phyloseq-class experiment-level object
# otu_table()   OTU Table:          [ 2058 taxa and 493 samples ]:
#   sample_data() Sample Data:        [ 493 samples by 12 sample variables ]:
#   tax_table()   Taxonomy Table:     [ 2058 taxa by 7 taxonomic ranks ]:
#   refseq()      DNAStringSet:       [ 2058 reference sequences ]
# taxa are columns
commontaxa_names<-read.delim("C:/Users/kmmuf/Desktop/Aiptasia2Mo/Sankey_sets/SankeySetNameList.txt", header = FALSE)
commontaxa_namesls<-commontaxa_names$V1
colnames(pstissues2@tax_table)<-c("Domain", "Phylum",  "Class",   "Order",   "Family",  "Genus",   "Species")

pstissues2a <- microbiome::add_besthit(pstissues2)
pstissues2a<-subset_taxa(pstissues2a, row.names(pstissues2a@tax_table) %in% commontaxa_namesls)
write.csv(refseq(pstissues2a), "C:/Users/kmmuf/Desktop/Aiptasia2Mo/0612_pstissues_heatimpact_refseq_exp.csv")
write.csv(tax_table(pstissues2a), "C:/Users/kmmuf/Desktop/Aiptasia2Mo/0612_pstissues_heatimpact_taxtab_exp.csv")
mccauley_retrain_all <- readRDS("C:/Users/kmmuf/Desktop/Aiptasia2Mo/mccauley_retrain_all.rds")
MCCauley<-readRDS("C:/Users/kmmuf/Desktop/Rdata library/V4 Library.rdata"
)
lsss<-colnames(MCCauley@sam_data)
#(lsss) [fix]
lsss[6]<-"samPhylum"
lsss[7]<-"samClass"
lsss[9]<-"samOrder"
lsss[11]<-"samFamily"
lsss[12]<-"samGenus"
lsss[13]<-"samSp"
colnames(MCCauley@sam_data)<-lsss

data_otus<-otu_table(MCCauley)
data_refseq_flat<-data.frame(refseq(MCCauley))
colnames(data_otus)<-data_refseq_flat$refseq.MCCauley.
str(refseq(MCCauley))
taxa2 <- assignTaxonomy(data_otus, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/KMM_Indicator_species_addition_added_silva_nr99_v138.1_wSpecies_train_set.fa", multithread=TRUE)
taxa.print2 <- taxa2 # Removing sequence rownames for display only
rownames(taxa.print2) <- NULL
head(taxa.print2)
row.names(taxa2)<-taxa_names(MCCauley)
mccauley_retrain_all <- phyloseq(sample_data(MCCauley), otu_table(MCCauley),
                               refseq(MCCauley),tax_table(taxa2))

saveRDS(mccauley_retrain_all, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/mccauley_retrain_all.rds")
############
mccauley_retrain_all
# phyloseq-class experiment-level object
# otu_table()   OTU Table:          [ 189777 taxa and 4356 samples ]:
#   sample_data() Sample Data:        [ 4356 samples by 32 sample variables ]:
#   tax_table()   Taxonomy Table:     [ 189777 taxa by 8 taxonomic ranks ]:
#   refseq()      DNAStringSet:       [ 189777 reference sequences ]
# taxa are columns
hist(taxa_sums(mccauley_retrain_all), breaks = 80)
summary(taxa_sums(mccauley_retrain_all))
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 1       8      22     487      80 4537424 
hist(sample_sums(mccauley_retrain_all)^.5, breaks = 100)

mccauley_retrain_all_filt<-subset_samples(mccauley_retrain_all, sample_sums(mccauley_retrain_all)>200)
mccauley_retrain_all_filt<-subset_taxa(mccauley_retrain_all_filt, taxa_sums(mccauley_retrain_all_filt)>22)
mccauley_retrain_all_filt
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 93051 taxa and 2758 samples ]
# sample_data() Sample Data:       [ 2758 samples by 32 sample variables ]
# tax_table()   Taxonomy Table:    [ 93051 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 93051 reference sequences ]
library(microbiome)
mccauley_retrain_all_filt<-transform(mccauley_retrain_all_filt, "compositional")
saveRDS(mccauley_retrain_all_filt, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/mccauley_retrain_all_filt.rds")

glomed_filt<-tax_glom(
  mccauley_retrain_all_filt,
  taxrank = rank_names(mccauley_retrain_all_filt)[7],
  NArm = TRUE,
  bad_empty = c(NA, "", " ", "\t"))
glomed_filt_g<-tax_glom(
  mccauley_retrain_all_filt,
  taxrank = rank_names(mccauley_retrain_all_filt)[6],
  NArm = FALSE)
saveRDS(glomed_filt, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/speciesmerged_mccauley_checked.rds")
saveRDS(glomed_filt_g, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/genusmerged_mccauley_checked.rds")
glomed_filt_g
glomed_filt
# glomed_filt
# phyloseq-class experiment-level object
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 1518 taxa and 2758 samples ]
# sample_data() Sample Data:       [ 2758 samples by 32 sample variables ]
# tax_table()   Taxonomy Table:    [ 1518 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 1518 reference sequences ]
glomed_filt_g
# phyloseq-class experiment-level object
# otu_table()   OTU Table:          [ 2385 taxa and 2758 samples ]:
#   sample_data() Sample Data:        [ 2758 samples by 32 sample variables ]:
#   tax_table()   Taxonomy Table:     [ 2385 taxa by 8 taxonomic ranks ]:
#   refseq()      DNAStringSet:       [ 2385 reference sequences ]
# taxa are columns
hist(taxa_sums(glomed_filt), breaks = 20)
hist(taxa_sums(glomed_filt_g), breaks = 20)

