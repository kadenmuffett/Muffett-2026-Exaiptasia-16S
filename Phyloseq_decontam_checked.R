#################Object Cleaning physeq decontam #####################
psnocyan<-subset_taxa(ps2, Phylum!="Cyanobacteria")
psnomito<-subset_taxa(psnocyan,Family!="Mitochondria" | is.na(Family))
ps2
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 2839 taxa and 590 samples ]
# sample_data() Sample Data:       [ 590 samples by 11 sample variables ]
# tax_table()   Taxonomy Table:    [ 2839 taxa by 7 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 2839 reference sequences ]
psnomito
# phyloseq-class experiment-level object
# otu_table()   OTU Table:          [ 2422  taxa and 590 samples ]:
#   sample_data() Sample Data:        [ 590 samples by 11 sample variables ]:
#   tax_table()   Taxonomy Table:     [ 2422  taxa by 7 taxonomic ranks ]:
#   refseq()      DNAStringSet:       [ 2422  reference sequences ]
# taxa are columns

library(decontam)

q<-plot_bar(subset_samples(psnomito,subject=="BLNK"),fill="Phylum")         
ggsave("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/Blank_Raw_read_abds_plot.png", plot = q, width = 15, height = 5, units = "in", dpi = 300)
sample_data(psnomito)$is.neg <- sample_data(psnomito)$Is.neg == "TRUE"
contamdf.prev <- isContaminant(psnomito, method="prevalence", neg="Is.neg")
table(contamdf.prev$contaminant)

# Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(psnomito, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$Is.neg == "TRUE", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$Is.neg == "FALSE", ps.pa)
# Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev$contaminant)
neg_prev<-ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")
ggsave("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/Blank_relative negative prevalences_plot.png", plot = neg_prev, width = 15, height = 5, units = "in", dpi = 300)

ps.noncontam <- prune_taxa(!contamdf.prev$contaminant, psnomito)
# phyloseq-class experiment-level object
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 2369  taxa and 590 samples ]
# sample_data() Sample Data:       [ 590 samples by 12 sample variables ]
# tax_table()   Taxonomy Table:    [ 2369  taxa by 7 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 2369  reference sequences ]
# taxa are columns

ps.noblanks<-subset_samples(ps.noncontam,subject!="BLNK")
ps.noblanks<-prune_taxa(taxa_sums(ps.noblanks)>0,ps.noblanks)

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 2261  taxa and 548 samples ]
# sample_data() Sample Data:       [ 548 samples by 12 sample variables ]
# tax_table()   Taxonomy Table:    [ 2261  taxa by 7 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 2261  reference sequences ]



############## Level 2, seawater controlling
q2<-plot_bar(subset_samples(ps.noblanks,subject=="WTR"),fill="Phylum")         
ggsave("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/Water_blank_Raw_read_abds_plot.png", plot = q2, width = 15, height = 5, units = "in", dpi = 300)

contamdf.prev <- isContaminant(ps.noblanks, method="prevalence", neg="Is.ne.2")
table(contamdf.prev$contaminant)

# Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(ps.noblanks, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$Is.ne.2 == "TRUE", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$Is.ne.2 == "FALSE", ps.pa)
# Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev$contaminant)
wtr_blnk_abundances<-ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")
ggsave("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/wtr_blnk_relative_abundances_plot.png", plot = wtr_blnk_abundances, width = 15, height = 5, units = "in", dpi = 300)

ps.disambig <- prune_taxa(!contamdf.prev$contaminant, ps.noblanks)

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 2204 taxa and 548 samples ]
# sample_data() Sample Data:       [ 548 samples by 12 sample variables ]
# tax_table()   Taxonomy Table:    [ 2204 taxa by 7 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 2204 reference sequences ]

ps.tissues<-subset_samples(ps.disambig,subject!="WTR" & subject!="POS")
ps.tissues2<-subset_samples(ps.tissues, !(collection_date == "31" & Temp ==340 ))
ps.tissues2<-subset_samples(ps.tissues2, !(collection_date == "45" & Temp ==340 ))
                                                        
hist(sample_sums(ps.tissues2))
ps.tissues2 = prune_samples(sample_sums(ps.tissues2)>=10000, ps.tissues2)
ps.tissues2 <- prune_taxa(taxa_sums(ps.tissues2)>0,ps.tissues2)

# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 2058 taxa and 493 samples ]
# sample_data() Sample Data:       [ 493 samples by 13 sample variables ]
# tax_table()   Taxonomy Table:    [ 2058  taxa by 7 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 2058  reference sequences ]

saveRDS(ps.tissues2, "C:/Users/kmmuf/Desktop/Aiptasia2Mo/pstissues2.rds")

library(vegan)

#########pstoveg############
#From the jacob price github: https://jacobrprice.github.io/2017/08/26/phyloseq-to-vegan-and-back.html
pssd2veg <- function(physeq) {
  sd <- sample_data(physeq)
  return(as(sd,"data.frame"))
}

# convert the otu_table() within a phyloseq object to a vegan compatible data object
psotu2veg <- function(physeq) {
  OTU <- otu_table(physeq)
  if (taxa_are_rows(OTU)) {
    OTU <- t(OTU)
  }
  return(as(OTU, "matrix"))
}

########### Rarefaction check #################

veg_pst<-psotu2veg(ps.tissues2)
rarplot<-rarecurve(veg_pst, step=50, cex=0.5)

