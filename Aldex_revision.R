################################################ aldex #####
#Its aldex timeeeee
library(tidyr)
library(tidyverse)
library(kableExtra)
library(ggplot2)
library(patchwork)
library(dplyr)
library(lubridate)
library(vegan)
library(ggpubr)
library(rstatix)
library(stringr)
library(emmeans)
library(multcomp)
library(multcompView)
library(dada2)
library(phyloseq)
library(ggh4x)
library(grid)
library(ALDEx2)
library(ggrepel)

## Comparisons
CC726_0_180<-subset_samples(ps.tissues2, c(collection_date == "0"|collection_date =="180") & Genet == "CC7"& c(Temp == "265"|Temp == "Baseline"))
CC726_0_59<-subset_samples(ps.tissues2, c(collection_date == "0"|collection_date =="59") & Genet == "CC7"& c(Temp == "265"|Temp == "Baseline"))
CC726_180_59<-subset_samples(ps.tissues2, c(collection_date == "180"|collection_date =="59") & Genet == "CC7"& c(Temp == "265"|Temp == "Baseline"))
H226_0_180<-subset_samples(ps.tissues2, c(collection_date == "0"|collection_date =="180") & Genet == "H2"& c(Temp == "265"|Temp == "Baseline"))
H226_0_59<-subset_samples(ps.tissues2, c(collection_date == "0"|collection_date =="59") & Genet == "H2"& c(Temp == "265"|Temp == "Baseline"))
H226_180_59<-subset_samples(ps.tissues2, c(collection_date == "180"|collection_date =="59") & Genet == "H2"& c(Temp == "265"|Temp == "Baseline"))
###################H226_180_59#############
pf<-subset_samples(H226_180_59) #subset phyloseq object here, you can copy and paste the next few sections to easily repeat - just change output and input names
conds <- sample_data(pf)$collection_date
reads<-t(data.frame(otu_table(pf)))
reads<-reads[rowSums(reads) > 0,] #removes rows with only 0 in dataframe

#run clr
x <- aldex.clr(reads, conds, mc.samples=128, denom="all", verbose=F)

#run t-test because we are only comparing one variable with two levels
x.tt <- aldex.ttest(x, paired.test=FALSE, verbose=FALSE)
x.kw <- aldex.kw(x)


#run effect
x.effect <- aldex.effect(x, CI=T, verbose=FALSE)
#combine table
x.all <- data.frame(x.tt,x.kw,x.effect)
# Plot 
par(mfrow=c(1,2))
#aldex.plot(x.all, type="MA", test="glm", cutoff.pval=0.05) #can use the glm model test as the sig value 
#aldex.plot(x.all, type="MW", test="glm",cutoff.pval=0.05)

par(mfrow=c(1,2))
aldex.plot(x.all, type="MA", test="welch", cutoff.pval=0.05) #can use the glm model test as the sig value 
aldex.plot(x.all, type="MW", test="welch",cutoff.pval=0.05)

# Check for asymmetry - should be centered around 0
par(mfrow=c(1,2))
hist(x.all$diff.btw)
hist(x.all$effect)

par(mfrow=c(1,2))
plot(x.all$effect, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Effect size", ylab=" BH P value", main="Effect size plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")
abline(v=2, lty=2, col="grey")
abline(v=-2, lty=2, col="grey")

plot(x.all$diff.btw, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Difference", ylab="P value", main="Volcano plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")

x.all.H226_180_59<-x.all

x.all.sig.H226_180_59<-x.all.H226_180_59 %>% filter(effect > 2 | effect < -2) %>% filter(glm.eBH < 0.05) %>% filter(we.eBH < 0.05)

#x.all.sig.abs1.t4 #ASV26y, 56y, 71y, 122y for CC7 2 mo
#x.all.sig.CC7.2mo #ASV 14y, 56y, 48y, 71y, 135y, 122y, 59y, 136, 87y
#x.all.sig.CC7.6mo #ASV 135y, 24y, 49y, 86y, 143yy
#x.all.sig.CC7.6mo #ASV 27y, 28y, 86y, 55y, 143y, 120y

sig_features_H226_180_59<-rownames(x.all.sig.H226_180_59)

length(sig_features_H226_180_59)

###

H226_180_59_plot<-ggplot(x.all.H226_180_59, aes(y=-log10(we.eBH), x=effect)) + 
  geom_point() + 
  geom_point(data=x.all.sig.H226_180_59, aes(y=-log10(we.eBH), x=effect),color='blue') + 
  geom_hline(yintercept = -log10(0.05),color='gray', linetype='dashed') + geom_vline(xintercept = 2, color='gray', linetype='dashed') +  geom_vline(xintercept = -2,color='gray', linetype='dashed')+
  geom_text_repel(data=x.all.sig.H226_180_59,aes(y=-log10(we.eBH), x=effect,label=rownames(x.all.sig.H226_180_59)), min.segment.length=0, max.overlaps = 15) + 
  theme_bw() + ggtitle('H226_180_59')
H226_180_59_plot

ggsave("C:/Users/kmmuf/Desktop/Additional_figs/Aldex/H226_180_59plt.png",H226_180_59_plot, width = 5, height = 4, dpi = 300)
write.csv(sig_features_H226_180_59,"C:/Users/kmmuf/Desktop/Additional_figs/Aldex/sig_features_H226_180_59.csv")

#####
###################CC726_0_180#############
pf<-subset_samples(CC726_0_180) #subset phyloseq object here, you can copy and paste the next few sections to easily repeat - just change output and input names
conds <- sample_data(pf)$collection_date
reads<-t(data.frame(otu_table(pf)))
reads<-reads[rowSums(reads) > 0,] #removes rows with only 0 in dataframe

#run clr
x <- aldex.clr(reads, conds, mc.samples=128, denom="all", verbose=F)

#run t-test because we are only comparing one variable with two levels
x.tt <- aldex.ttest(x, paired.test=FALSE, verbose=FALSE)
x.kw <- aldex.kw(x)


#run effect
x.effect <- aldex.effect(x, CI=T, verbose=FALSE)
#combine table
x.all <- data.frame(x.tt,x.kw,x.effect)
# Plot 
par(mfrow=c(1,2))
#aldex.plot(x.all, type="MA", test="glm", cutoff.pval=0.05) #can use the glm model test as the sig value 
#aldex.plot(x.all, type="MW", test="glm",cutoff.pval=0.05)

par(mfrow=c(1,2))
aldex.plot(x.all, type="MA", test="welch", cutoff.pval=0.05) #can use the glm model test as the sig value 
aldex.plot(x.all, type="MW", test="welch",cutoff.pval=0.05)

# Check for asymmetry - should be centered around 0
par(mfrow=c(1,2))
hist(x.all$diff.btw)
hist(x.all$effect)

par(mfrow=c(1,2))
plot(x.all$effect, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Effect size", ylab=" BH P value", main="Effect size plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")
abline(v=2, lty=2, col="grey")
abline(v=-2, lty=2, col="grey")

plot(x.all$diff.btw, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Difference", ylab="P value", main="Volcano plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")

x.all.CC726_0_180<-x.all

x.all.sig.CC726_0_180<-x.all.CC726_0_180 %>% filter(effect > 2 | effect < -2) %>% filter(glm.eBH < 0.05) %>% filter(we.eBH < 0.05)

#x.all.sig.abs1.t4 #ASV26y, 56y, 71y, 122y for CC7 2 mo
#x.all.sig.CC7.2mo #ASV 14y, 56y, 48y, 71y, 135y, 122y, 59y, 136, 87y
#x.all.sig.CC7.6mo #ASV 135y, 24y, 49y, 86y, 143yy
#x.all.sig.CC7.6mo #ASV 27y, 28y, 86y, 55y, 143y, 120y

sig_features_CC726_0_180<-rownames(x.all.sig.CC726_0_180)

length(sig_features_CC726_0_180)

###

CC726_0_180_plot<-ggplot(x.all.CC726_0_180, aes(y=-log10(we.eBH), x=effect)) + 
  geom_point() + 
  geom_point(data=x.all.sig.CC726_0_180, aes(y=-log10(we.eBH), x=effect),color='blue') + 
  geom_hline(yintercept = -log10(0.05),color='gray', linetype='dashed') + geom_vline(xintercept = 2, color='gray', linetype='dashed') +  geom_vline(xintercept = -2,color='gray', linetype='dashed')+
  geom_text_repel(data=x.all.sig.CC726_0_180,aes(y=-log10(we.eBH), x=effect,label=rownames(x.all.sig.CC726_0_180)), min.segment.length=0, max.overlaps = 15) + 
  theme_bw() + ggtitle('CC726_0_180')
CC726_0_180_plot

ggsave("C:/Users/kmmuf/Desktop/Additional_figs/Aldex/CC726_0_180plt.png",CC726_0_180_plot, width = 5, height = 4, dpi = 300)
write.csv(sig_features_CC726_0_180,"C:/Users/kmmuf/Desktop/Additional_figs/Aldex/sig_features_CC726_0_180.csv")

#####
###################CC726_0_59#############
pf<-subset_samples(CC726_0_59) #subset phyloseq object here, you can copy and paste the next few sections to easily repeat - just change output and input names
conds <- sample_data(pf)$collection_date
reads<-t(data.frame(otu_table(pf)))
reads<-reads[rowSums(reads) > 0,] #removes rows with only 0 in dataframe

#run clr
x <- aldex.clr(reads, conds, mc.samples=128, denom="all", verbose=F)

#run t-test because we are only comparing one variable with two levels
x.tt <- aldex.ttest(x, paired.test=FALSE, verbose=FALSE)
x.kw <- aldex.kw(x)


#run effect
x.effect <- aldex.effect(x, CI=T, verbose=FALSE)
#combine table
x.all <- data.frame(x.tt,x.kw,x.effect)
# Plot 
par(mfrow=c(1,2))
#aldex.plot(x.all, type="MA", test="glm", cutoff.pval=0.05) #can use the glm model test as the sig value 
#aldex.plot(x.all, type="MW", test="glm",cutoff.pval=0.05)

par(mfrow=c(1,2))
aldex.plot(x.all, type="MA", test="welch", cutoff.pval=0.05) #can use the glm model test as the sig value 
aldex.plot(x.all, type="MW", test="welch",cutoff.pval=0.05)

# Check for asymmetry - should be centered around 0
par(mfrow=c(1,2))
hist(x.all$diff.btw)
hist(x.all$effect)

par(mfrow=c(1,2))
plot(x.all$effect, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Effect size", ylab=" BH P value", main="Effect size plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")
abline(v=2, lty=2, col="grey")
abline(v=-2, lty=2, col="grey")

plot(x.all$diff.btw, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Difference", ylab="P value", main="Volcano plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")

x.all.CC726_0_59<-x.all

x.all.sig.CC726_0_59<-x.all.CC726_0_59 %>% filter(effect > 2 | effect < -2) %>% filter(glm.eBH < 0.05) %>% filter(we.eBH < 0.05)

#x.all.sig.abs1.t4 #ASV26y, 56y, 71y, 122y for CC7 2 mo
#x.all.sig.CC7.2mo #ASV 14y, 56y, 48y, 71y, 135y, 122y, 59y, 136, 87y
#x.all.sig.CC7.6mo #ASV 135y, 24y, 49y, 86y, 143yy
#x.all.sig.CC7.6mo #ASV 27y, 28y, 86y, 55y, 143y, 120y

sig_features_CC726_0_59<-rownames(x.all.sig.CC726_0_59)

length(sig_features_CC726_0_59)

###

CC726_0_59_plot<-ggplot(x.all.CC726_0_59, aes(y=-log10(we.eBH), x=effect)) + 
  geom_point() + 
  geom_point(data=x.all.sig.CC726_0_59, aes(y=-log10(we.eBH), x=effect),color='blue') + 
  geom_hline(yintercept = -log10(0.05),color='gray', linetype='dashed') + geom_vline(xintercept = 2, color='gray', linetype='dashed') +  geom_vline(xintercept = -2,color='gray', linetype='dashed')+
  geom_text_repel(data=x.all.sig.CC726_0_59,aes(y=-log10(we.eBH), x=effect,label=rownames(x.all.sig.CC726_0_59)), min.segment.length=0, max.overlaps = 15) + 
  theme_bw() + ggtitle('CC726_0_59')
CC726_0_59_plot

ggsave("C:/Users/kmmuf/Desktop/Additional_figs/Aldex/CC726_0_59plt.png",CC726_0_59_plot, width = 5, height = 4, dpi = 300)
write.csv(sig_features_CC726_0_59,"C:/Users/kmmuf/Desktop/Additional_figs/Aldex/sig_features_CC726_0_59.csv")

#####
###################CC726_180_59#############
pf<-subset_samples(CC726_180_59) #subset phyloseq object here, you can copy and paste the next few sections to easily repeat - just change output and input names
conds <- sample_data(pf)$collection_date
reads<-t(data.frame(otu_table(pf)))
reads<-reads[rowSums(reads) > 0,] #removes rows with only 0 in dataframe

#run clr
x <- aldex.clr(reads, conds, mc.samples=128, denom="all", verbose=F)

#run t-test because we are only comparing one variable with two levels
x.tt <- aldex.ttest(x, paired.test=FALSE, verbose=FALSE)
x.kw <- aldex.kw(x)


#run effect
x.effect <- aldex.effect(x, CI=T, verbose=FALSE)
#combine table
x.all <- data.frame(x.tt,x.kw,x.effect)
# Plot 
par(mfrow=c(1,2))
#aldex.plot(x.all, type="MA", test="glm", cutoff.pval=0.05) #can use the glm model test as the sig value 
#aldex.plot(x.all, type="MW", test="glm",cutoff.pval=0.05)

par(mfrow=c(1,2))
aldex.plot(x.all, type="MA", test="welch", cutoff.pval=0.05) #can use the glm model test as the sig value 
aldex.plot(x.all, type="MW", test="welch",cutoff.pval=0.05)

# Check for asymmetry - should be centered around 0
par(mfrow=c(1,2))
hist(x.all$diff.btw)
hist(x.all$effect)

par(mfrow=c(1,2))
plot(x.all$effect, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Effect size", ylab=" BH P value", main="Effect size plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")
abline(v=2, lty=2, col="grey")
abline(v=-2, lty=2, col="grey")

plot(x.all$diff.btw, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Difference", ylab="P value", main="Volcano plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")

x.all.CC726_180_59<-x.all

x.all.sig.CC726_180_59<-x.all.CC726_180_59 %>% filter(effect > 2 | effect < -2) %>% filter(glm.eBH < 0.05) %>% filter(we.eBH < 0.05)

#x.all.sig.abs1.t4 #ASV26y, 56y, 71y, 122y for CC7 2 mo
#x.all.sig.CC7.2mo #ASV 14y, 56y, 48y, 71y, 135y, 122y, 59y, 136, 87y
#x.all.sig.CC7.6mo #ASV 135y, 24y, 49y, 86y, 143yy
#x.all.sig.CC7.6mo #ASV 27y, 28y, 86y, 55y, 143y, 120y

sig_features_CC726_180_59<-rownames(x.all.sig.CC726_180_59)

length(sig_features_CC726_180_59)

###

CC726_180_59_plot<-ggplot(x.all.CC726_180_59, aes(y=-log10(we.eBH), x=effect)) + 
  geom_point() + 
  geom_point(data=x.all.sig.CC726_180_59, aes(y=-log10(we.eBH), x=effect),color='blue') + 
  geom_hline(yintercept = -log10(0.05),color='gray', linetype='dashed') + geom_vline(xintercept = 2, color='gray', linetype='dashed') +  geom_vline(xintercept = -2,color='gray', linetype='dashed')+
  geom_text_repel(data=x.all.sig.CC726_180_59,aes(y=-log10(we.eBH), x=effect,label=rownames(x.all.sig.CC726_180_59)), min.segment.length=0, max.overlaps = 15) + 
  theme_bw() + ggtitle('CC726_180_59')
CC726_180_59_plot

ggsave("C:/Users/kmmuf/Desktop/Additional_figs/Aldex/CC726_180_59plt.png",CC726_180_59_plot, width = 5, height = 4, dpi = 300)
write.csv(sig_features_CC726_180_59,"C:/Users/kmmuf/Desktop/Additional_figs/Aldex/sig_features_CC726_180_59.csv")

#####
###################H226_0_180#############
pf<-subset_samples(H226_0_180) #subset phyloseq object here, you can copy and paste the next few sections to easily repeat - just change output and input names
conds <- sample_data(pf)$collection_date
reads<-t(data.frame(otu_table(pf)))
reads<-reads[rowSums(reads) > 0,] #removes rows with only 0 in dataframe

#run clr
x <- aldex.clr(reads, conds, mc.samples=128, denom="all", verbose=F)

#run t-test because we are only comparing one variable with two levels
x.tt <- aldex.ttest(x, paired.test=FALSE, verbose=FALSE)
x.kw <- aldex.kw(x)


#run effect
x.effect <- aldex.effect(x, CI=T, verbose=FALSE)
#combine table
x.all <- data.frame(x.tt,x.kw,x.effect)
# Plot 
par(mfrow=c(1,2))
#aldex.plot(x.all, type="MA", test="glm", cutoff.pval=0.05) #can use the glm model test as the sig value 
#aldex.plot(x.all, type="MW", test="glm",cutoff.pval=0.05)

par(mfrow=c(1,2))
aldex.plot(x.all, type="MA", test="welch", cutoff.pval=0.05) #can use the glm model test as the sig value 
aldex.plot(x.all, type="MW", test="welch",cutoff.pval=0.05)

# Check for asymmetry - should be centered around 0
par(mfrow=c(1,2))
hist(x.all$diff.btw)
hist(x.all$effect)

par(mfrow=c(1,2))
plot(x.all$effect, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Effect size", ylab=" BH P value", main="Effect size plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")
abline(v=2, lty=2, col="grey")
abline(v=-2, lty=2, col="grey")

plot(x.all$diff.btw, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Difference", ylab="P value", main="Volcano plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")

x.all.H226_0_180<-x.all

x.all.sig.H226_0_180<-x.all.H226_0_180 %>% filter(effect > 2 | effect < -2) %>% filter(glm.eBH < 0.05) %>% filter(we.eBH < 0.05)

#x.all.sig.abs1.t4 #ASV26y, 56y, 71y, 122y for H2 2 mo
#x.all.sig.H2.2mo #ASV 14y, 56y, 48y, 71y, 135y, 122y, 59y, 136, 87y
#x.all.sig.H2.6mo #ASV 135y, 24y, 49y, 86y, 143yy
#x.all.sig.H2.6mo #ASV 27y, 28y, 86y, 55y, 143y, 120y

sig_features_H226_0_180<-rownames(x.all.sig.H226_0_180)

length(sig_features_H226_0_180)

###

H226_0_180_plot<-ggplot(x.all.H226_0_180, aes(y=-log10(we.eBH), x=effect)) + 
  geom_point() + 
  geom_point(data=x.all.sig.H226_0_180, aes(y=-log10(we.eBH), x=effect),color='blue') + 
  geom_hline(yintercept = -log10(0.05),color='gray', linetype='dashed') + geom_vline(xintercept = 2, color='gray', linetype='dashed') +  geom_vline(xintercept = -2,color='gray', linetype='dashed')+
  geom_text_repel(data=x.all.sig.H226_0_180,aes(y=-log10(we.eBH), x=effect,label=rownames(x.all.sig.H226_0_180)), min.segment.length=0, max.overlaps = 15) + 
  theme_bw() + ggtitle('H226_0_180')
H226_0_180_plot

ggsave("C:/Users/kmmuf/Desktop/Additional_figs/Aldex/H226_0_180plt.png",H226_0_180_plot, width = 5, height = 4, dpi = 300)
write.csv(sig_features_H226_0_180,"C:/Users/kmmuf/Desktop/Additional_figs/Aldex/sig_features_H226_0_180.csv")

#####
###################H226_0_59#############
pf<-subset_samples(H226_0_59) #subset phyloseq object here, you can copy and paste the next few sections to easily repeat - just change output and input names
conds <- sample_data(pf)$collection_date
reads<-t(data.frame(otu_table(pf)))
reads<-reads[rowSums(reads) > 0,] #removes rows with only 0 in dataframe

#run clr
x <- aldex.clr(reads, conds, mc.samples=128, denom="all", verbose=F)

#run t-test because we are only comparing one variable with two levels
x.tt <- aldex.ttest(x, paired.test=FALSE, verbose=FALSE)
x.kw <- aldex.kw(x)


#run effect
x.effect <- aldex.effect(x, CI=T, verbose=FALSE)
#combine table
x.all <- data.frame(x.tt,x.kw,x.effect)
# Plot 
par(mfrow=c(1,2))
#aldex.plot(x.all, type="MA", test="glm", cutoff.pval=0.05) #can use the glm model test as the sig value 
#aldex.plot(x.all, type="MW", test="glm",cutoff.pval=0.05)

par(mfrow=c(1,2))
aldex.plot(x.all, type="MA", test="welch", cutoff.pval=0.05) #can use the glm model test as the sig value 
aldex.plot(x.all, type="MW", test="welch",cutoff.pval=0.05)

# Check for asymmetry - should be centered around 0
par(mfrow=c(1,2))
hist(x.all$diff.btw)
hist(x.all$effect)

par(mfrow=c(1,2))
plot(x.all$effect, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Effect size", ylab=" BH P value", main="Effect size plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")
abline(v=2, lty=2, col="grey")
abline(v=-2, lty=2, col="grey")

plot(x.all$diff.btw, x.all$glm.eBH, log="y", cex=0.7, col=rgb(0,0,1,0.2),
     pch=19, xlab="Difference", ylab="P value", main="Volcano plot")
points(x.all$effect, x.all$we.eBH, cex=0.7, col='red', pch=19)
abline(h=0.05, lty=2, col="grey")

x.all.H226_0_59<-x.all

x.all.sig.H226_0_59<-x.all.H226_0_59 %>% filter(effect > 2 | effect < -2) %>% filter(glm.eBH < 0.05) %>% filter(we.eBH < 0.05)

#x.all.sig.abs1.t4 #ASV26y, 56y, 71y, 122y for H2 2 mo
#x.all.sig.H2.2mo #ASV 14y, 56y, 48y, 71y, 135y, 122y, 59y, 136, 87y
#x.all.sig.H2.6mo #ASV 135y, 24y, 49y, 86y, 143yy
#x.all.sig.H2.6mo #ASV 27y, 28y, 86y, 55y, 143y, 120y

sig_features_H226_0_59<-rownames(x.all.sig.H226_0_59)

length(sig_features_H226_0_59)

###

H226_0_59_plot<-ggplot(x.all.H226_0_59, aes(y=-log10(we.eBH), x=effect)) + 
  geom_point() + 
  geom_point(data=x.all.sig.H226_0_59, aes(y=-log10(we.eBH), x=effect),color='blue') + 
  geom_hline(yintercept = -log10(0.05),color='gray', linetype='dashed') + geom_vline(xintercept = 2, color='gray', linetype='dashed') +  geom_vline(xintercept = -2,color='gray', linetype='dashed')+
  geom_text_repel(data=x.all.sig.H226_0_59,aes(y=-log10(we.eBH), x=effect,label=rownames(x.all.sig.H226_0_59)), min.segment.length=0, max.overlaps = 15) + 
  theme_bw() + ggtitle('H226_0_59')
H226_0_59_plot

ggsave("C:/Users/kmmuf/Desktop/Additional_figs/Aldex/H226_0_59plt.png",H226_0_59_plot, width = 5, height = 4, dpi = 300)
write.csv(sig_features_H226_0_59,"C:/Users/kmmuf/Desktop/Additional_figs/Aldex/sig_features_H226_0_59.csv")

#####
CC726_0__180
CC726_0__59
CC726_180__59
H226_0__180
#####
par(mfrow=c(2,2))
####

require(gridExtra)
####
####
x.all.sig.CC726_0_180$source<-"x.all.sig.CC726_0_180"
x.all.sig.CC726_0_180$asv<-rownames(x.all.sig.CC726_0_180)
x.all.sig.CC726_0_59$source<-"x.all.sig.CC726_0_59"
x.all.sig.CC726_0_59$asv<-rownames(x.all.sig.CC726_0_59)
x.all.sig.CC726_180_59$source<-"x.all.sig.CC726_180_59"
x.all.sig.CC726_180_59$asv<-rownames(x.all.sig.CC726_180_59)
x.all.sig.H226_0_180$source<-"x.all.sig.H226_0_180"
x.all.sig.H226_0_180$asv<-rownames(x.all.sig.H226_0_180)
x.all.sig.H226_0_59$source<-"x.all.sig.H226_0_59"
x.all.sig.H226_0_59$asv<-rownames(x.all.sig.H226_0_59)
x.all.sig.H226_180_59$source<-"x.all.sig.H226_180_59"
x.all.sig.H226_180_59$asv<-rownames(x.all.sig.H226_180_59)

significance_aldex<-bind_rows(x.all.sig.CC726_0_180,
                              x.all.sig.CC726_0_59,
                              x.all.sig.CC726_180_59,
                              x.all.sig.H226_0_180,
                              x.all.sig.H226_0_59,
                              x.all.sig.H226_180_59)
str(significance_aldex
)

significance_aldex$adjustedglobal<-p.adjust(significance_aldex$we.ep, n=1300)
significance_aldex$kwadjustedglobal<-p.adjust(significance_aldex$kw.ep, n=1300)
significance_aldex$gmladjustedglobal<-p.adjust(significance_aldex$glm.ep, n=1300)

true_significant_aldex<-subset(significance_aldex, adjustedglobal<0.05)
str(true_significant_aldex)
#30 significant
unique(true_significant_aldex$asv)
# [1] "ASV4"   "ASV5"   "ASV6"   "ASV24"  "ASV25"  "ASV78"  "ASV13"  "ASV15" 
# [9] "ASV34"  "ASV81"  "ASV86"  "ASV94"  "ASV103" "ASV112" "ASV3"   "ASV20" 
# [17] "ASV40"  "ASV61"  "ASV62"  "ASV12"  "ASV27"  "ASV39"  "ASV41"  "ASV70" 
# [25] "ASV71"  "ASV171" "ASV197"
#H2 and cc7 overlap
# [1] "ASV4"   "ASV5"   "ASV24"  "ASV78"  "ASV81" 
# [6] "ASV86"  "ASV94"  "ASV103"
#Only H2
# [1] "ASV12"  "ASV27"  "ASV39"  "ASV41"  "ASV70" 
# [6] "ASV71"  "ASV133" "ASV171"
#Olnly CC7
# [1] "ASV25"  "ASV13"  "ASV15"  "ASV34"  "ASV112"
# [6] "ASV3"   "ASV20"  "ASV40"  "ASV62"  "ASV93" 
# [11] "ASV140"
true_significant_aldexH2<-subset(true_significant_aldex,true_significant_aldex$source %in% c("x.all.sig.H226_0_180",
                                                                                             "x.all.sig.H226_0_59",
                                                                                             "x.all.sig.H226_180_59"))
unique(true_significant_aldexH2$asv)
# [1] "ASV4"   "ASV5"   "ASV12"  "ASV24"  "ASV27" "ASV34"  "ASV39"  "ASV41"  "ASV55" "ASV70" "ASV71" 
# [10] "ASV78"  "ASV81"  "ASV86"  "ASV94"  "ASV103" "ASV133" "ASV136""ASV197"
true_significant_aldexCC7<-subset(true_significant_aldex,true_significant_aldex$source %in% c("x.all.sig.CC726_0_180",
                                                                                              "x.all.sig.CC726_0_59",
                                                                                              "x.all.sig.CC726_180_59"))
unique(true_significant_aldexCC7$asv)
# [1] "ASV4"   "ASV5"   "ASV24"  "ASV25"  "ASV13"  "ASV15"  "ASV34"  "ASV78"  "ASV81" 
# [10] "ASV86"  "ASV94"  "ASV103" "ASV112" "ASV3"   "ASV20"  "ASV40"  "ASV62"  "ASV93" 
# [19] "ASV140" "ASV61"
#######
#cc7 0 180 4
#cc7 0 59 11
#cc7 180 59 7
#h2 0 180 4
#h2 0 59 14
#h2 59 180 2
### Alluvials ###
library(phyloseq)
library(tidyverse)
library(ggalluvial)
library(pals)

ps_rel <- transform_sample_counts(subset_samples(pstissues2, Temp == "Baseline" | Temp == "265"), function(x) x / sum(x))
ps_rel <- subset_samples(ps_rel, Genet == "H2")
top40_taxa <- names(sort(taxa_sums(ps_rel), decreasing = TRUE))[1:50]
ps_top40 <- prune_taxa(top40_taxa, ps_rel)

# ── 2. Square-root transform ──────────────────────────────────────────────────
ps_sqrt <- transform_sample_counts(ps_top40, sqrt)

# ── 3. Melt and tidy ──────────────────────────────────────────────────────────
# Adjust "TIME" and "TREATMENT" to match your actual sample_data column names
df <- psmelt(ps_sqrt) %>%
  mutate(
    TIME      = as.numeric(collection_date), # ← your time column
    TREATMENT = factor(Genet) # ← your treatment column
    # Choose your preferred taxonomic label; fall back if NA
    # taxon_label = coalesce(Family)
  )
df$CHANGING <- df$OTU %in% unique(true_significant_aldexH2$asv)
unique(df$OTU)
subset(unique(df$OTU), unique(df$OTU) %in% unique(true_significant_aldexH2$asv))
# [1] "ASV5"  "ASV4"  "ASV39" "ASV12" "ASV24"
# [6] "ASV27"
# ── 4. Aggregate replicates: mean sqrt-RA per treatment × time × taxon ───────
df_agg <- df %>%
  group_by(TREATMENT, TIME, OTU, CHANGING, Order) %>%
  summarise(Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  filter(Abundance > 0)
# ── 5. Build colour palette from starting object ───────────────────────────────
df_pal_source <- read.csv("C:/Users/kmmuf/Documents/tax_table_for_pal.csv")
all_orders <- sort(unique(df_pal_source$Order))
# Extend polychrome to provide enough colors for all unique orders
base_colors <- colorRampPalette(pals::polychrome(36))(length(all_orders))
pal <- setNames(base_colors, all_orders)
pal["TRUE"] <- "black"
pal["FALSE"] <- "white"

# ── 6. Sankey / alluvial plot, faceted by treatment ───────────────────────────
df_aggH2<-df_agg
df_aggH2$number<-as.numeric(as.factor(df_aggH2$Order))
# ── 6. Sankey / alluvial plot, faceted by treatment ───────────────────────────
H2ALLU <- ggplot(
  df_aggH2,
  aes(
    x = reorder(TIME, as.numeric(TIME)),
    y = Abundance,
    alluvium = OTU, # unique flow ID per taxon
    stratum = reorder(OTU, number),
    fill = as.factor(Order)
  )
) +
  
  # flowing ribbons between time points
  geom_flow(aes(fill = CHANGING, color = as.factor(Order)),
            stat          = "alluvium",
            lode.guidance = "frontback",
            alpha         = 0.25,
  ) +
  
  # stacked bars at each time point
  geom_stratum(alpha = 0.85, color = "white", linewidth = 0.2) +
  
  # label OTU names only for situations where df$CHANGING=true (but only display them once per graph at the final timepoint)
  geom_text(
    stat = "stratum",
    aes(label = ifelse(CHANGING & as.numeric(TIME) == min(as.numeric(TIME)), as.character(OTU), "")),
    size = 3,
    color = "black",
    fontface = "bold"
  ) +
  scale_color_manual(values = pal) +
  scale_fill_manual(values = pal) +
  scale_x_discrete(expand = c(0.05, 0.05)) +
  # scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  
  # facet_wrap(~ TREATMENT, ncol = 3) +
  
  labs(
    title    = "Baseline taxa shifts in H2",
    subtitle = "Flows show compositional shifts",
    x        = "Time Point",
    y        = "√ Relative Abundance",
    fill     = "Taxon"
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 11) +
  theme(
    plot.margin = margin(5, 5, 5, 50),
    # text = element_text(family="serif"),
    legend.position = "right",
    legend.text = element_text(size = 7),
    legend.key.size = unit(0.4, "cm"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.major.x = element_blank()
  ) +
  guides(fill = guide_legend(ncol = 1, override.aes = list(alpha = 1)), color = "none")
H2ALLU
##################################################################
ps_rel <- transform_sample_counts(subset_samples(pstissues2, Temp == "Baseline" | Temp == "265"), function(x) x / sum(x))
ps_rel <- subset_samples(ps_rel, Genet == "CC7")
top40_taxa <- names(sort(taxa_sums(ps_rel), decreasing = TRUE))[1:50]
ps_top40 <- prune_taxa(top40_taxa, ps_rel)

# ── 2. Square-root transform ──────────────────────────────────────────────────
ps_sqrt <- transform_sample_counts(ps_top40, sqrt)

# ── 3. Melt and tidy ──────────────────────────────────────────────────────────
# Adjust "TIME" and "TREATMENT" to match your actual sample_data column names
df <- psmelt(ps_sqrt) %>%
  mutate(
    TIME      = as.numeric(collection_date), # ← your time column
    TREATMENT = factor(Genet) # ← your treatment column
    # Choose your preferred taxonomic label; fall back if NA
    # taxon_label = coalesce(Family)
  )
df$CHANGING <- df$OTU %in% unique(true_significant_aldexCC7$asv)

# ── 4. Aggregate replicates: mean sqrt-RA per treatment × time × taxon ───────
df_agg <- df %>%
  group_by(TREATMENT, TIME, OTU, CHANGING, Order) %>%
  summarise(Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  filter(Abundance > 0)
# ── 5. Palette is already generated above ──────────────────────────────────────
# pal is reused to seamlessly maintain the color representations between plots
df_aggCC7<-df_agg
df_aggCC7$number<-as.numeric(as.factor(df_aggCC7$Order))
# ── 6. Sankey / alluvial plot, faceted by treatment ───────────────────────────
CC7ALLU <- ggplot(
  df_aggCC7,
  aes(
    x = reorder(TIME, as.numeric(TIME)),
    y = Abundance,
    alluvium = OTU, # unique flow ID per taxon
    stratum = reorder(OTU, number),
    fill = as.factor(Order)
  )
) +
  
  # flowing ribbons between time points
  geom_flow(aes(fill = CHANGING, color = as.factor(Order)),
            stat          = "alluvium",
            lode.guidance = "frontback",
            alpha         = 0.25,
  ) +
  
  # stacked bars at each time point
  geom_stratum(alpha = 0.85, color = "white", linewidth = 0.2) +
  
  # label OTU names only for situations where df$CHANGING=true (but only display them once per graph at the final timepoint)
  geom_text(
    stat = "stratum",
    aes(label = ifelse(CHANGING & as.numeric(TIME) == min(as.numeric(TIME)), as.character(OTU), "")),
    size = 3,
    color = "black",
    fontface = "bold"
  ) +
  scale_color_manual(values = pal) +
  scale_fill_manual(values = pal) +
  scale_x_discrete(expand = c(0.05, 0.05)) +
  # scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  
  # facet_wrap(~ TREATMENT, ncol = 3) +
  
  labs(
    title    = "Baseline taxa shifts in CC7",
    subtitle = "Flows show compositional shifts",
    x        = "Time Point",
    y        = "√ Relative Abundance",
    fill     = "Taxon"
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 11) +
  theme(
    plot.margin = margin(5, 5, 5, 50),
    # text = element_text(family="serif"),
    legend.position = "right",
    legend.text = element_text(size = 7),
    legend.key.size = unit(0.4, "cm"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.major.x = element_blank()
  ) +
  guides(fill = guide_legend(ncol = 1, override.aes = list(alpha = 1)), color = "none")
##################################################################
library(cowplot)
sankey_taxa265 <- plot_grid(CC7ALLU, H2ALLU, ncol = 1, labels=c("a.", "b."))
# ── 7. Save ───────────────────────────────────────────────────────────────────
ggsave("C:/Users/kmmuf/Desktop/Additional_figs/Aldexsankey_taxa265.png", sankey_taxa265,
       width = 8, height = 10, units = "in",dpi=600
)
