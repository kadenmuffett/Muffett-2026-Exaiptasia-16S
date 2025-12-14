#Respiration
####################
Resp_adj<-read.csv("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/Baseline_adjusted_2_mo_respiration.csv")
library(dplyr)
library(tidyverse)
library(ggplot2)
str(Resp_adj)

Resp_adj$RespTemp<-as.factor(Resp_adj$RespTemp)
Resp_adj$trial<-as.factor(Resp_adj$trial)
Resp_adj$Group<-as.factor(Resp_adj$Group)

Resp_adj2<-subset(Resp_adj, Protein.cont > 0)
Resp_adj2$Protein.cont<-as.numeric(Resp_adj2$Protein.cont)
Resp_adj2$Dark.slope.padj<-Resp_adj2$Baseline.adj.Dark/Resp_adj2$Protein.cont
Resp_adj2$Light.slope.padj<-Resp_adj2$Baseline.adj.Light/Resp_adj2$Protein.cont
Resp_adj2$Dark.slope.padj<-Resp_adj2$Dark.slope.padj-0.5
Resp_adj2$Light.slope.padj<-Resp_adj2$Light.slope.padj-0.5
######computing P:R#########

Resp_adj2$Photos<-(Resp_adj2$Light.slope.padj)-(Resp_adj2$Dark.slope.padj)

Resp_adj2$Photos[Resp_adj2$Photos < 0] <- 0 
#correcting negative values to zeros

# In this case, I am removing a significant outlier datapoint
Resp_adj2$poR<-(Resp_adj2$Photos)/-(Resp_adj2$Dark.slope.padj)
Resp_adj2<-subset(Resp_adj2, poR < 10 & poR > -1)

############P/R graph############

Resp_adj_l<-ggplot(Resp_adj2, aes(x= Group, y= poR, fill= Group))+
  geom_boxplot(alpha=0.7) +
  geom_point() +
  #scale_fill_manual(values = combined_palette6)+
  scale_y_continuous(name = "Photos./Resp. rate") +
  scale_x_discrete(name = "Group") +
  theme_bw() +
  theme(text = element_text(size = 11),legend.position = "none",
        axis.text.x=element_text(angle = 90, vjust = 0.5, hjust=1, size = 11)) +
 facet_grid(. ~ RespTemp~Month)

hist(Resp_adj2$poR) 

Resp_adj2<-Resp_adj2 %>%
  separate(Group, into = c("Genet", "Temp"), "[.]")
Resp_adj2$Group<-paste0(Resp_adj2$Genet, Resp_adj2$Temp)
Resp_adj22<-subset(Resp_adj2, Month == 2)

#Statistical analyses for respiration and p:r
PORLMglm<-glm(poR~RespTemp*Group, data=Resp_adj22)
summary(PORLMglm)
anova(PORLMglm)
RPLMglm<-glm(Dark.slope.padj~RespTemp*Group, data=Resp_adj22)
summary(RPLMglm)
anova(RPLMglm)
PORLMaov<-aov(poR~RespTemp*Group, data=Resp_adj22)
TukeyHSD(PORLMaov, which = "RespTemp:Group")


ggsave("C:/Users/kmmuf/Desktop/Aiptasia2Mo/060625figs/Resp_adj_l.svg", Resp_adj_l, width = 6, height = 2.5, units ="in" )

str(Resp_adjs)

se_test <- function(x){sd(x) / sqrt(length(x))}

#summary document for plotting
Respiration_summary<-(Resp_adj22 %>%
  group_by(Group, RespTemp)%>%
  summarise(Protein_adj_dark_min = min(Dark.slope.padj), Protein_adj_dark_max = max(Dark.slope.padj),
            Protein_adj_dark_mean = mean(Dark.slope.padj),Protein_adj_dark_se = se_test(Dark.slope.padj),
            poR_min = min(poR), poR_max = max(poR),
            poR_mean = mean(poR),poR_se = se_test(poR),
            Photos_min = min(Photos), Photos_max = max(Photos),
            Photos_mean = mean(Photos),Photos_se = se_test(Photos)))


pormeans<-Respiration_summary$poR_mean
pormeans_26<-pormeans[c(1,3,5,7,9,11)]
pormeans_34<-pormeans[c(2,4,6,8,10,12)]
summary(pormeans_26)
summary(pormeans_34)
summary(pormeans_26-pormeans_34)
se_test(pormeans_26-pormeans_34)

# > summary(pormeans_26-pormeans_34)
# Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
# -0.28316  0.01735  0.11919  0.13436  0.29328  0.51624 
# > summary(pormeans_26)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.06805 0.39399 0.48106 0.45689 0.52641 0.80467 
# > summary(pormeans_34)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.2092  0.2925  0.3280  0.3225  0.3597  0.4189 
# > (0.45689 - 0.3225)/0.45689
# [1] 0.2941408
# > (pormeans[12]-pormeans[11])/pormeans[11]
# [1] 4.161146
# > pormeans[11]
# [1] 0.0680496

summary(Resp_adjs$Protein_adj_dark)
# Min.      1st Qu.  Median    Mean   3rd Qu.    Max. 
# -0.28316  0.01735  0.11919  0.13436  0.29328  0.51624 
sd(Resp_adjs$Protein_adj_dark)
write.csv(Respiration_summary, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/respsum.csv")
