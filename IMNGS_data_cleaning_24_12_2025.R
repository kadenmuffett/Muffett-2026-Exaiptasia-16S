library(dplyr)
library(tidyverse)
library(ggplot2)
IMNGS_1PCT<-read.csv("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/IMNGS_99_PRUNED.csv")
str(IMNGS_1PCT)
IMNGS_LONG<-IMNGS_1PCT %>% pivot_longer(cols=!(c("Origins","Match","Sample.Number")), names_to = "ASV", values_to = "Value")
str(IMNGS_LONG)
IMNGS_LONG$asv1<-sub("(.*)\\.(.*)", "\\1", IMNGS_LONG$ASV)
IMNGS_LONG$asv1<-sub("(.*)\\.(.*)", "\\1", IMNGS_LONG$asv1)
#####
c(H2340_up,H2340_down,CC7340_down,CC7340_up,H2315_up,H2315_down,CC7315_down)
#####
alldowns<-unique(c(H2340_down, H2315_down,CC7340_down,CC7315_down))
cdowns<-unique(c(H2315_down,CC7315_down))
allups<-unique(c(H2340_up,CC7340_up,H2315_up))
h2_downs<-c(H2340_down,H2315_down)
cc7_downs<-c(CC7340_down,CC7315_down)
h2_ups<-c(H2340_up,H2315_up)
cc7_ups<-c(CC7340_up)
shareddown<-subset(H2315_down, H2315_down %in% CC7315_down)
unshareddown<-subset(cdowns, !(cdowns %in% shareddown))
conserved_34c_down<-subset(CC7340_down, CC7340_down %in% H2340_down)
conserved_34c_up<-subset(H2340_up, H2340_up %in% CC7340_up)

IMNGS_LONG <- IMNGS_LONG %>%
  mutate(acutecondition = case_when(
    asv1 %in% conserved_34c_down ~ "acute_down",
    asv1 %in% conserved_34c_up   ~ "acute_opportunist",
    TRUE             ~ "NS"
  ))

IMNGS_LONG <- IMNGS_LONG %>%
  mutate(chroniccondition = case_when(
    asv1 %in% shareddown ~ "chronic_sensitive",
    asv1 %in% unshareddown   ~ "chronic_partial_sensitive",
    asv1 %in% H2315_up ~ "chronic_opportunist",
    TRUE             ~ "NS"
  ))
IMNGS_LONG$chronicnum<-as.factor(IMNGS_LONG$chroniccondition)
levels(IMNGS_LONG$chronicnum)<-c("0", "10","20","5")
IMNGS_LONG$chronicnum<-as.character(IMNGS_LONG$chronicnum)
IMNGS_LONG$chronicnum<-as.numeric(IMNGS_LONG$chronicnum)

h2andcc7corecommon<-unique(c(h2_testing_asvs,cc7_testing_asvs))
# [1] "ASV3"  "ASV4"  "ASV6"  "ASV7"  "ASV9"  "ASV12" "ASV13" "ASV14" "ASV15" "ASV16" "ASV18" "ASV20"
# [13] "ASV22" "ASV24" "ASV25" "ASV27" "ASV28" "ASV29" "ASV30" "ASV33" "ASV37" "ASV38" "ASV40" "ASV41"
# [25] "ASV44" "ASV49" "ASV51" "ASV54" "ASV57" "ASV73" "ASV10" "ASV11" "ASV17" "ASV23" "ASV26" "ASV53"
# [37] "ASV65" "ASV67" "ASV8"  "ASV31" "ASV35" "ASV36" "ASV56" "ASV74" "ASV55" "ASV64"
IMNGS_LONG<-subset(IMNGS_LONG, IMNGS_LONG$asv1 %in% h2andcc7corecommon)
IMNGS_LONGASVsum<- IMNGS_LONG%>%
  group_by(ASV, asv1, Match, chroniccondition, chronicnum,acutecondition) %>%
  summarize(samplemeans= mean(Value/Sample.Number), samplesds= sd(Value/Sample.Number), num = sum(Sample.Number))
str(IMNGS_LONG)
IMNGS_LONGASVsum$acutecondition2<-as.factor(IMNGS_LONGASVsum$acutecondition)
levels(IMNGS_LONGASVsum$acutecondition2)<- c("2","0","1")
IMNGS_LONGASVsum$acutecondition2<-as.character(IMNGS_LONGASVsum$acutecondition2)
IMNGS_LONGASVsum$acutecondition2<-as.numeric(IMNGS_LONGASVsum$acutecondition2)
IMNGS_LONGASVsum$combcond<-IMNGS_LONGASVsum$acutecondition2+IMNGS_LONGASVsum$chronicnum
IMNGS_LONGASVsum<-subset(IMNGS_LONGASVsum,samplemeans > 0)
IMNGS_LONGASVsum$Region<-as.factor(IMNGS_LONGASVsum$Match)
IMNGS_LONGASVsum$region_mod<-IMNGS_LONGASVsum$Region
levels(IMNGS_LONGASVsum$region_mod)<-c("2","2","2","2","3","3","3","3","1","1","1")
IMNGS_LONGASVsum$region_mod<-as.character(IMNGS_LONGASVsum$region_mod)
IMNGS_LONGASVsum$region_mod<-as.numeric(IMNGS_LONGASVsum$region_mod)

IMNGS_LONGASVsum$is.coral<-IMNGS_LONGASVsum$Region == "Coral"
HeatsensitiveASVs<-ggplot(subset(IMNGS_LONGASVsum, !(chroniccondition == "NS" & acutecondition =="NS")), aes(reorder(Region,region_mod), reorder(asv1, combcond), size=samplemeans, fill = interaction(chroniccondition, acutecondition)))+geom_point(pch=21)+
  theme_linedraw()+scale_fill_manual(values = c("purple3","purple4","purple", "green2", "green2", "purple2","purple3", "grey"))+
  xlab("Sample Type")+ylab("Heat Sensitive ASVs")+labs(fill="Temperature Group", size= "Prop. of samples")+ scale_size_continuous(range = c(0, 7), transform = "sqrt") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))+facet_wrap(~is.coral, scales = "free", space='free_x') + scale_x_discrete(expand = c(0, 0.5))
ggsave("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/HeatASV_coral_sep.svg",HeatsensitiveASVs, width = 6, height = 8, units = "in")
ggsave("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/HeatASV_coral_sep.png",HeatsensitiveASVs, width = 6, height = 8, dpi = 600, units = "in")

IMNGS_LONG$Heatunimpacted<-(IMNGS_LONG$chroniccondition== "NS" & IMNGS_LONG$acutecondition =="NS")
IMNGS_LONG$Match<-as.factor(IMNGS_LONG$Match)
IMNGS_LONGTypesum<- IMNGS_LONG%>%
  group_by(Match, Heatunimpacted) %>%
  summarize(samplemeans= mean(Value/Sample.Number), samplesds= sd(Value/Sample.Number), samplesum= sum(Sample.Number))
kruskal.test(samplemeans~Heatunimpacted, data=IMNGS_LONGTypesum)
# Kruskal-Wallis rank sum test
# 
# data:  samplemeans by Heatunimpacted
#data:  samplemeans by Heatunimpacted
#Kruskal-Wallis chi-squared = 1.4766, df = 1, p-value = 0.2243
kruskal.test(samplemeans~Match, data=IMNGS_LONGTypesum)
# Kruskal-Wallis rank sum test
# 
# data:  samplemeans by Region
#Kruskal-Wallis chi-squared = 18.246, df = 10, p-value = 0.05047
dunn_IMNGS<-dunn_test(as.data.frame(IMNGS_LONGTypesum),samplemeans~Match, p.adjust.method = "BH", detailed = TRUE)
#nodif

write.csv(dunn_IMNGS, file.path(output_desktop_path, "IMGS_dunn.csv"))
write.csv(IMNGS_LONGTypesum, "~/IMnGS_mean_prop_of_samps.csv")



IMNGS_LONG_97<-IMNGS_97 %>% pivot_longer(cols=!(c("Origins","SIMILARITY","Sample.Number")), names_to = "ASV", values_to = "Value")
IMNGS_LONG_99<-IMNGS_LONG_97%>%
  filter(SIMILARITY == "99PCT")
IMNGS_LONG_99$percentage<-IMNGS_LONG_99$Value/IMNGS_LONG_99$Sample.Number
####################
IMNGS_LONG_99$asv1<-sub("(.*)\\.(.*)", "\\1", IMNGS_LONG_99$ASV)
IMNGS_LONG_99<-subset(IMNGS_LONG_99, IMNGS_LONG_99$asv1 %in% h2andcc7corecommon)
IMNGS_LONG_99 <- IMNGS_LONG_99 %>%
  mutate(acutecondition = case_when(
    asv1 %in% conserved_34c_down ~ "acute_down",
    asv1 %in% conserved_34c_up   ~ "acute_opportunist",
    TRUE             ~ "NS"
  ))

IMNGS_LONG_99 <- IMNGS_LONG_99 %>%
  mutate(chroniccondition = case_when(
    asv1 %in% shareddown ~ "chronic_sensitive",
    asv1 %in% unshareddown   ~ "chronic_partial_sensitive",
    asv1 %in% H2_up ~ "chronic_opportunist",
    TRUE             ~ "NS"
  ))
IMNGS_LONG_99$chronicnum<-as.factor(IMNGS_LONG_99$chroniccondition)
levels(IMNGS_LONG_99$chronicnum)<-c("0", "10","20","5")
IMNGS_LONG_99$chronicnum<-as.character(IMNGS_LONG_99$chronicnum)
IMNGS_LONG_99$chronicnum<-as.numeric(IMNGS_LONG_99$chronicnum)
IMNGS_LONG_99$acutecondition2<-as.factor(IMNGS_LONG_99$acutecondition)
levels(IMNGS_LONG_99$acutecondition2)<- c("2","0","1")
IMNGS_LONG_99$acutecondition2<-as.character(IMNGS_LONG_99$acutecondition2)
IMNGS_LONG_99$acutecondition2<-as.numeric(IMNGS_LONG_99$acutecondition2)
IMNGS_LONG_99$combcond<-IMNGS_LONG_99$acutecondition2+IMNGS_LONG_99$chronicnum
IMNGS_LONG_99<-subset(IMNGS_LONG_99,percentage > 0)
coral_sponge_similarity<-ggplot(subset(IMNGS_LONG_99, !(chroniccondition == "NS" & acutecondition =="NS")), aes(Origins, reorder(asv1, combcond), size=percentage, fill = interaction(chroniccondition, acutecondition)))+geom_point(pch=21)+
  theme_linedraw()+scale_fill_manual(values = c("purple3","purple4","purple", "green2", "green2", "purple2","purple3", "grey"))+
  xlab("Sample Type")+ylab("Heat Sensitive ASVs")+labs(fill="Temperature Group", size= "Prop. of samples")+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave("C:/Users/kmmuf/Desktop/Aiptasia2Mo/coral_sponge_similarity.svg",coral_sponge_similarity, width = 5, height = 8, units = "in")

###################
IMNGS_LONG_99_hs<-subset(IMNGS_LONG_99,!(chroniccondition == "NS" & acutecondition =="NS") )
IMNGS_LONG_99_hs$down<-IMNGS_LONG_99_hs$asv1 %in% alldowns
summary(subset(IMNGS_LONG_99_hs, Origins == "coral metagenome")$percentage)
kruskal_test(as.data.frame(subset(IMNGS_LONG_99_hs, Origins == "coral metagenome")), percentage ~ down)
#percentage    19      5.58     1 0.0182 Kruskal-Wallis

#########
IMNGScompounded<-plot_grid(coral_sponge_similarity,HeatsensitiveASVs, rel_widths = c(1.5,2), labels = c("a","b"))
ggsave("C:/Users/kmmuf/Desktop/Aiptasia2Mo/IMNGScompounded.png",IMNGScompounded, 
       width = 9, height= 9, units = "in", dpi= 300)

