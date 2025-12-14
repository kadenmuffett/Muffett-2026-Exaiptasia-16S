library(speedyseq)
library(dplyr)
speciesmerged_mccauley_checked<-readRDS("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/speciesmerged_mccauley_checked.rds")
melted_mccauley_spp<-psmelt(speciesmerged_mccauley_checked)
# 'data.frame':	4186644 obs. of  43 variables:
#   $ OTU                 : chr  "ASV135" "ASV142" "ASV361" "ASV69" ...
# $ Sample              : chr  "ERR2816999" "SRR10355488" "SRR3343746" "SRR12366896" ...
# $ Abundance           : num  1 1 1 1 0.991 ...
# $ Code                : chr  "SAMEA4835189" "SAMN13117989" "SAMN04570368" "SAMN15700785" ...
melted_mccauley_spp_subs <- melted_mccauley_spp %>%
  group_by(Order,Genus,Species,samClass,samOrder,Scientific_Name,Extraction)%>%
  summarize(Abundance = mean(Abundance))
library(ggplot2)
ggplot(melted_mccauley_spp_subs, aes(Extraction, count))+ geom_point()

melted_mccauley_spp_subs_sub<-subset(melted_mccauley_spp_subs, Genus %in% c('KMMASV3G','Aliiroseovarius',
                                                                            'Aliiglaciecola','Lentisphaera',
                                                                            'KMMASV8G','Labrenzia',
                                                                            'Cognatishimia','Aestuariibacter',
                                                                            'KMMASV12G','KMMASV14G','Shimia','CAJXVA01',
                                                                            'Portibacter','Thalassotalea','Vibrio',
                                                                            'gaipMAG16','Oceanospirillum','Pirellula',
                                                                            'Pseudahrensia','Methylophaga','Sandaracinus',
                                                                            'GCA-2402195','Aureliella','Fabibacter',
                                                                            'Marinobacter','Rhodovulum','Hyphomonas',
                                                                            'Qipengyuania','Peredibacter','Pseudohongiella',
                                                                            'Francisella','Filomicrobium',
                                                                            'Thalassobaculum','CandidatusMegaira','Candidatus Megaira','KMMASV10G',
                                                                            'KMMASV129G','KMMASV24G',
                                                                            'KMMASV30G','KMMASV54G','KMMASV55G',
                                                                            'KMMASV65G','KMMASV68G','KMMASV74G','KMMASV75G',
                                                                            'KMMASV77G','KMMASV82G','KMMASV92G'))
#32000 lines

melted_mccauley_spp_gapless<-melted_mccauley_spp_subs_sub %>%
  filter(Abundance > 0)
#1750 lines

##Checking tissue sample type distribution
list_of_species<-unique(melted_mccauley_spp_gapless$Scientific_Name)
Pos_species<-subset(melted_mccauley_spp_subs,melted_mccauley_spp_subs$Scientific_Name %in% list_of_species)
Pos_species$Hard_spp<-Pos_species$samOrder %in% c('Helioporacea','Scleractinia','Zoantharia','Anthoathecata')
Pos_species %>%
  group_by(Extraction, Hard_spp)%>%
  summarise(count=nobs(Abundance),spp = n_distinct(Scientific_Name))
# 1 Arm          FALSE      1518     1
# 2 Bell         FALSE      1518     1
# 3 Gonads       FALSE      6072     4
# 4 Mucus        FALSE      6072     4
# 5 Mucus        TRUE     101706    67
# 6 Oral arms    FALSE      6072     4
# 7 Skeleton     TRUE      81972    54
# 8 Stomach      FALSE      1518     1
# 9 Tissue       FALSE     48576    32
# 10 Tissue       TRUE     129030    85
# 11 Tissue+Mucus TRUE       6072     4
# 12 Umbrella     FALSE      6072     4
#47 soft tissue



##Continuing with melt down
melted_mccauley_spp_gapless_no_spp <- melted_mccauley_spp_gapless %>%
  group_by(Order,Genus,Species,samClass,samOrder,Extraction)%>%
  summarize(Abundance = mean(Abundance),count = n_distinct(Scientific_Name))
write.csv(melted_mccauley_spp_gapless_no_spp, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/binned_cnidarian_ASVs_and_tissues_genus.csv" )

library(ggpattern)

Body_compartment<-read.csv("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/binned_cnidarian_ASVs_and_tissues_genus.csv")
Body_compartment_combined <- Body_compartment %>%
  group_by(Order,Stacking_Order,Genus,Body,Extraction)%>%
  summarize(Counts = sum(count))
Body_compartment_combined$Body<-as.factor(Body_compartment_combined$Body)
levels(Body_compartment_combined$Body)<-c("Hardbodied", 'Softbodied', "Softbodied")
Body_compartment_combined <- Body_compartment_combined %>%
  group_by(Order,Genus,Stacking_Order,Body,Extraction)%>%
  summarize(Counts = sum(Counts))
Body_compartment_combined<-subset(Body_compartment_combined, Genus == 'Thalassobaculum'| Genus == 'Cognatishimia' | Genus == 'Lentisphaera'|
                                    Genus == 'KMMASV10G'| Genus == 'Hyphomonas'| Genus == 'CAJXVA01'| Genus== 'KMMASV24G'| Genus == 'Pirellula'|
                                    Genus == 'Candidatus Megaira'| Genus == 'Francisella'| Genus == "KMMASV65G"| Genus == "Pseudahrensia"|
                                    Genus == 'Thalassotalea'| Genus == 'Qipengyuania'| Genus == 'Rhodovulum' | Genus == 'Shimia'| Genus == 'Aliiroseovarius')
library(tidyverse)
plot_data <- Body_compartment_combined %>%
    filter(Extraction != "Tissue+Mucus")
library(ggpubr)
Genus_Tissue_chart<-ggdotchart(plot_data, x = "Genus", y = "Counts",
           color = "Extraction",pch = 21, stroke = 3,
           sorting = 'none',# Color by groups
           palette = c("darkseagreen1","slategray","plum2"), # Custom color palette
           add = "segments",                             # Add segments from y = 0 to dots
           order=c('Candidatus Megaira','KMMASV65G','Francisella','Pseudahrensia','Thalassotalea','KMMASV24G','CAJXVA01', 'Qipengyuania','Hyphomonas', 'Rhodovulum','Aliiroseovarius','Pirellula','Shimia' , 'Lentisphaera', 'Cognatishimia','KMMASV10G', 'Thalassobaculum'),
           ggtheme = theme_pubr(),
           facet.by = 'Body'# ggplot2 theme
)+geom_point(aes(fill= Extraction),pch=21)
ggsave('C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/Genus_Tissue_chart.png', Genus_Tissue_chart, width = 8, height = 4, dpi=300, units = 'in')

plot_data %>%
  group_by(Body, Extraction)%>%
  summarise(mean = mean(Counts), se=se_test(Counts))
# Body       Extraction  mean     sd
# <fct>      <chr>      <dbl>  <dbl>
#   1 Hardbodied Mucus      10.5  10.3  
# 2 Hardbodied Skeleton    4.87  3.87 
# 3 Hardbodied Tissue     20.2  12.2  
# 4 Softbodied Mucus       1.8   0.919
# 5 Softbodied Tissue      8.25  5.01 