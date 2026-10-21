
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)
library(data.table)
library(randomForest)
library(caret)
library(pROC)
library(ranger)
library(purrr)
library(gmodels)
library(tidyr)

meta_species_diverti <- read.delim("./data_generated/meta_ba_species.tsv")
meta_species_diverti <- subset(meta_species_diverti, select=c(id, s__Methanobrevibacter_smithii, Dehydro_LCA_logz))
meta_pwy_diverti <-  read.delim("./data_generated/meta_ba_pwy_unstra.tsv")
meta_pwy_diverti <- subset(meta_pwy_diverti, select=c(id, 
                                                      p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2,
                                                      p__PWY.7383..anaerobic.energy.metabolism..invertebrates..cytosol.,
                                                      lastbm,
                                                      brist))
diverti_data <- inner_join(meta_species_diverti, meta_pwy_diverti, by="id")
diverti_data$Study <- "diverti"
colnames(diverti_data)[colnames(diverti_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano"
colnames(diverti_data)[colnames(diverti_data) == "p__PWY.7383..anaerobic.energy.metabolism..invertebrates..cytosol."] <- "anaero"
diverti_data$methano2c <- with(diverti_data, ifelse(methano> 0, 1, 0))
diverti_data$anaero2c <- with(diverti_data, ifelse(anaero> 0.002014, 1, 0))
a <- glm(Dehydro_LCA_logz ~ anaero, data = diverti_data)
summary(a)
diverticulitis_data <- diverti_data

meta_species_diverti <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
meta_species_diverti <- subset(meta_species_diverti, select=c(id, s__Methanobrevibacter_smithii, Dehydro_LCA_logz))
meta_pwy_diverti <-  read.delim("./data_generated/meta_ba_pwy_unstra_BtB.tsv")
meta_pwy_diverti <- subset(meta_pwy_diverti, select=c(id, 
                                                      p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2,
                                                      p__PWY.7383..anaerobic.energy.metabolism..invertebrates..cytosol.,
                                                      lastbm,
                                                      brist))
diverti_data <- inner_join(meta_species_diverti, meta_pwy_diverti, by="id")
diverti_data$Study <- "BtB"
colnames(diverti_data)[colnames(diverti_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano"  
colnames(diverti_data)[colnames(diverti_data) == "p__PWY.7383..anaerobic.energy.metabolism..invertebrates..cytosol."] <- "anaero"
diverti_data$methano2c <- with(diverti_data, ifelse(methano> 0, 1, 0))
diverti_data$anaero2c <- with(diverti_data, ifelse(anaero> 0.001936, 1, 0))
a <- glm(Dehydro_LCA_logz ~ anaero, data = diverti_data)
summary(a)
BtB_data <- diverti_data

meta_species_diverti <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
meta_species_diverti <- subset(meta_species_diverti, select=c(id, s__Methanobrevibacter_smithii, Dehydro_LCA_logz))
meta_pwy_diverti <-  read.delim("./data_generated/prescient_meta_pwy.tsv")
meta_pwy_diverti <- subset(meta_pwy_diverti, select=c(id, 
                                                      p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2,
                                                      p__PWY.7383..anaerobic.energy.metabolism..invertebrates..cytosol.,
                                                      lastbm,
                                                      brist))
diverti_data <- inner_join(meta_species_diverti, meta_pwy_diverti, by="id")
diverti_data$Study <- "prescient"
colnames(diverti_data)[colnames(diverti_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano" 
colnames(diverti_data)[colnames(diverti_data) == "p__PWY.7383..anaerobic.energy.metabolism..invertebrates..cytosol."] <- "anaero"
diverti_data$methano2c <- with(diverti_data, ifelse(methano> 0, 1, 0))
diverti_data$anaero2c <- with(diverti_data, ifelse(anaero> 0.002428, 1, 0))
a <- glm(Dehydro_LCA_logz ~ anaero, data = diverti_data)
summary(a)
prescient_data <- diverti_data
combined_data <- rbind(diverticulitis_data, BtB_data, prescient_data)

#####################################
# scatter between anaerobic pathway and 3-oxoLCA #
#####################################
result <- cor.test(asin(sqrt(combined_data$anaero)), combined_data$Dehydro_LCA_logz, method = "spearman")
result$estimate 
result$p.value 

svg(file="./figure_generated/anaerobic_pathway_3oxoLCA_scatter.svg",width=12.7,height=15)
ggplot(combined_data, aes(asin(sqrt(anaero)), Dehydro_LCA_logz)) + 
  geom_point(size=12, colour ="#0da5f2") +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("Spearman r = 0.43\np = 2.3e-66")+
  xlab("PWY-7383\nrelab. (asin-sqrt)")+
  ylab("3-oxoLCA\n(log10 and z-transformed)")+
  theme_classic()+
  theme(title = element_text(color="black",size=60),
        plot.title = element_text(hjust = 0.5, color="black",size=60),
        legend.position="bottom",
        legend.text = element_text(color="black",size=60),
        legend.title = element_text(color="black",size=60),
        axis.title.x = element_text(color="black",size=60),
        axis.title.y = element_text(color="black",size=60),
        axis.text.y=element_text(color="black",size=60),
        axis.text.x=element_text(color="black",size=60),
        axis.line.x = element_line(color="black", size = 2),
        axis.line.y = element_line(color="black", size = 2),
        axis.ticks = element_line(color="black",size = 2),
        axis.ticks.length = unit(0.5, "cm"))
dev.off()

#########################
# anaerobic pathway prevalence by methano carriage #
#########################
combined_data <- combined_data %>%
  mutate(anaero_presence = ifelse(anaero > 0, 1, 0))
a <- glm(anaero_presence ~ methano2c, data = combined_data, family = binomial)
summary(a)
prevalence_data <- combined_data %>%
  group_by(methano2c) %>%
  summarise(
    prevalence = mean(anaero_presence == 1, na.rm = TRUE),
    n = n(),  # Number of observations in each group
    lower_ci = qnorm(0.025, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n)),
    upper_ci = qnorm(0.975, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n))
  )
prevalence_data$methano2c <- as.character(prevalence_data$methano2c)

svg(file = "./figure_generated/anaero_prevalence_by_methano.svg", width = 8, height = 15)
ggplot(prevalence_data, aes(x = as.factor(methano2c), y = prevalence, fill = factor(methano2c))) +
  geom_bar(stat = "identity", color = "black", size = 3) +  
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, color = factor(methano2c)), width = 0.2, size = 6) +  
  scale_fill_manual(values = c("0" = "#d5eed1", "1" = "#eb8c8d")) +  
  scale_color_manual(values = c("0" = "#5AB14C", "1" = "#C50002")) +  
  ylab("PWY-7383 prevalence") + 
  scale_x_discrete(breaks = c("0", "1"), labels = c("No", "Yes")) +  
  theme_bw() +  
  theme(
    legend.position = "none",  
    plot.title = element_blank(),  
    axis.title.x = element_blank(),  
    axis.title.y = element_text(color = "Black", size = 60),  
    axis.text.y = element_text(color = "Black", size = 60),  
    axis.text.x = element_text(color = "Black", size = 60, angle = 45, hjust = 1),  
    axis.line.x = element_line(color = "black", size = 3),  
    axis.line.y = element_line(color = "black", size = 3),  
    axis.ticks = element_line(color = "black", size = 3),  
    axis.ticks.length = unit(0.5, "cm"),  
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    panel.background = element_blank()  
  )
dev.off()

################################
# anaerobic pathway relab in carriers #
################################
mean_values <- tapply(combined_data[combined_data$anaero_presence==1,]$anaero, combined_data[combined_data$anaero_presence==1,]$methano2c, mean)
print(mean_values)
a <- glm(asin(sqrt(anaero)) ~ methano2c, data = combined_data)
summary_a <- summary(a)
summary_a$coefficients

svg(file = "./figure_generated/anaero_relab_by_methano.svg", width = 9, height = 15)
ggplot(combined_data, aes(x = factor(methano2c), y = asin(sqrt(anaero)), fill=methano2c, color=factor(methano2c))) +
  geom_boxplot(colour = "black", lwd=3, fatten=1.5, outlier.shape = NA)+theme_bw()+
  scale_fill_gradientn(colours = c("#ecccac","#8b4512"))+
  geom_jitter(shape=16,size=8,  position=position_jitter(0.2))+ 
  scale_color_manual(values=c("#c7b090","#5f2e0d"))+
  xlab("Methanogenesis\ncarriage")+
  ylab("PWY-7383 relab. (asin-sqrt)") +
  scale_x_discrete(breaks = c("0", "1"), labels = c("No", "Yes"))+
  theme(legend.position = "none",
        plot.title = element_blank(),
        axis.title.x=element_text(color = "Black",size=60),
        axis.title.y=element_text(color = "Black",size=60),
        axis.text.y=element_text(color = "Black",size=60),
        axis.text.x=element_text(color = "Black",size=60),
        strip.text = element_text(color = "Black",size=35),
        axis.line.x = element_line(color="black", size = 3),
        axis.line.y = element_line(color="black", size = 3),
        axis.ticks = element_line(color="black", linewidth = 3),
        axis.ticks.length=unit(0.5, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        #panel.border = element_rect(colour = "black", fill=NA, linewidth = 3),
        panel.border = element_blank(),
        panel.background = element_blank())
dev.off()

############################################################################################################
###   bowel movement - Msmithii-stratified methano pwy, isoallo-LCA, and dehydro-LCA (3 panels)  ###
############################################################################################################
combined_data$lastbm <- factor(combined_data$lastbm, 
                         levels = c("1", "2", "3", "4", "5"),
                         labels = c("In last 6 hrs", ">6 hrs ago", "Yesterday", "2 days ago", ">2 days ago"))
combined_data$lastbm <- as.numeric(as.factor(combined_data$lastbm))

#########################
# 3-oxoLCA relab by bowel movement #
#########################
a <- glm(Dehydro_LCA_logz ~ lastbm, data = combined_data)
summary(a)

svg(file="./figure_generated/bowel_movement_3oxoLCA_scatter.svg",width=10,height=15)
ggplot(combined_data, aes(lastbm, Dehydro_LCA_logz)) + 
  geom_point(size=12, colour ="#0da5f2") +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("p-trend = 1.2e-13")+
  xlab("Time of last bowel movement")+
  ylab("3-oxoLCA\n(log10 and z-trans.)")+
  scale_x_continuous(
    breaks = c(1, 2, 3, 4, 5), 
    labels = c("In last 6 hrs", ">6 hrs ago", "Yesterday", "2 days ago", ">2 days ago")  
  ) +
  theme_classic()+
  theme(title = element_text(color="black",size=80),
        plot.title = element_blank(),
        legend.position="bottom",
        legend.text = element_text(color="black",size=80),
        legend.title = element_text(color="black",size=80),
        axis.title.x = element_blank(),
        axis.title.y = element_text(color="black",size=80),
        axis.text.y=element_text(color="black",size=70),
        axis.text.x=element_text(color="black",size=70, angle = 60, hjust = 1),
        axis.line.x = element_line(color="black", size = 3),
        axis.line.y = element_line(color="black", size = 3),
        axis.ticks = element_line(color="black",size = 3),
        axis.ticks.length = unit(0.5, "cm"),
        plot.margin = unit(c(10, 20, 10, 10), "pt"))
dev.off()

#########################
# methano prevalence by bowel movement #
#########################
combined_data <- combined_data %>%
  mutate(methano_presence = ifelse(methano > 0, 1, 0))
a <- glm(methano_presence ~ lastbm, data = combined_data, family = binomial)
summary(a)
prevalence_data <- combined_data %>%
  group_by(lastbm) %>%
  summarise(
    prevalence = mean(methano_presence == 1, na.rm = TRUE),
    n = n(),
    lower_ci = qnorm(0.025, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n)),
    upper_ci = qnorm(0.975, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n))
  )
prevalence_data$lastbm <- as.character(prevalence_data$lastbm)

svg(file = "./figure_generated/methano_prevalence_by_bowel_movement.svg", width = 10.5, height = 15)
ggplot(prevalence_data, aes(x = as.factor(lastbm), y = prevalence, fill = factor(lastbm))) +
  geom_bar(stat = "identity", color = "black", size = 3) +  
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, color = factor(lastbm)), width = 0.2, size = 6) +  
  scale_y_continuous(limits = c(0, 0.65), breaks = seq(0, 0.6, by = 0.1)) +
  scale_fill_manual(values = c("1" = "#eb8c8d", "2" = "#eb8c8d", "3" = "#eb8c8d", "4" = "#eb8c8d", "5" = "#eb8c8d")) +  
  scale_color_manual(values = c("1" = "#C50002", "2" = "#C50002", "3" = "#C50002", "4" = "#C50002", "5" = "#C50002")) +  
  ylab("Methanogenesis\nprevalence") + 
  scale_x_discrete(
    breaks = c("1", "2", "3", "4", "5"), 
    labels = c("In last 6 hrs", ">6 hrs ago", "Yesterday", "2 days ago", ">2 days ago")  
  ) +
  theme_bw() +  
  theme(
    legend.position = "none",  
    plot.title = element_blank(),  
    axis.title.x = element_blank(),  
    axis.title.y = element_text(color = "Black", size = 80),  
    axis.text.y = element_text(color = "Black", size = 70),  
    axis.text.x=element_text(color="black",size=70, angle = 60, hjust = 1),  
    axis.line.x = element_line(color = "black", size = 3),  
    axis.line.y = element_line(color = "black", size = 3),  
    axis.ticks = element_line(color = "black", size = 3),  
    axis.ticks.length = unit(0.5, "cm"),  
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    panel.background = element_blank()  
  )
dev.off()

################################
# methano relab by bowel movement #
################################
mean_values <- tapply(combined_data[combined_data$methano_presence==1,]$methano, combined_data[combined_data$methano_presence==1,]$lastbm, mean)
print(mean_values)
a <- glm(asin(sqrt(methano)) ~ lastbm, data = combined_data)
summary_a <- summary(a)
summary_a$coefficients

svg(file = "./figure_generated/methano_relab_by_bowel_movement.svg", width = 12, height = 15)
ggplot(combined_data[combined_data$methano_presence==1,], aes(x = factor(lastbm), y = asin(sqrt(methano)), fill=lastbm, color=factor(lastbm))) +
  geom_boxplot(colour = "black", lwd=3, fatten=1.5, outlier.shape = NA)+theme_bw()+
  scale_fill_gradientn(colours = c("#eb8c8d","#eb8c8d","#eb8c8d","#eb8c8d","#eb8c8d"))+
  geom_jitter(shape=16,size=8,  position=position_jitter(0.2))+ 
  scale_color_manual(values=c("#C50002","#C50002","#C50002","#C50002","#C50002"))+
  xlab("Methanogenesis\ncarriage")+
  ylab("PWY-7383 relab. (asin-sqrt)") +
  scale_x_discrete(breaks = c("0", "1"), labels = c("No", "Yes"))+
  theme(legend.position = "none",
        plot.title = element_blank(),
        axis.title.x=element_text(color = "Black",size=60),
        axis.title.y=element_text(color = "Black",size=60),
        axis.text.y=element_text(color = "Black",size=60),
        axis.text.x=element_text(color = "Black",size=60,angle = 45, hjust = 1),
        strip.text = element_text(color = "Black",size=35),
        axis.line.x = element_line(color="black", size = 3),
        axis.line.y = element_line(color="black", size = 3),
        axis.ticks = element_line(color="black", linewidth = 3),
        axis.ticks.length=unit(0.5, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        #panel.border = element_rect(colour = "black", fill=NA, linewidth = 3),
        panel.border = element_blank(),
        panel.background = element_blank())
dev.off()

############################################################################################################
###   Bristal score - Msmithii-stratified methano pwy, isoallo-LCA, and dehydro-LCA (3 panels)  ###
############################################################################################################
combined_data$brist <- factor(combined_data$brist, 
                               levels = c("1", "2", "3", "4", "5", "6"),
                               labels = c("1", "2", "3", "4", "5", "6-7"))
combined_data$brist <- as.numeric(as.factor(combined_data$brist))

#########################
# 3-oxoLCA relab by Bristal score #
#########################
a <- glm(Dehydro_LCA_logz ~ brist, data = combined_data)
summary_a <- summary(a)
summary_a
summary_a$coefficients[2, 4]

svg(file="./figure_generated/brist_3oxoLCA_scatter.svg",width=10,height=11)
ggplot(combined_data, aes(brist, Dehydro_LCA_logz)) + 
  geom_point(size=12, colour ="#0da5f2") +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("p-trend = 1.5e-25")+
  xlab("Bristol stool scale")+
  ylab("3-oxoLCA\n(log10 and z-trans.)")+
  scale_x_reverse(
    breaks = c(1, 2, 3, 4, 5, 6, 7), 
    labels = c("1", "2", "3", "4", "5", "6", "7")  
  ) +
  theme_classic()+
  theme(title = element_text(color="black",size=80),
        plot.title = element_blank(),
        legend.position="bottom",
        legend.text = element_text(color="black",size=80),
        legend.title = element_text(color="black",size=80),
        axis.title.x = element_blank(),
        axis.title.y = element_text(color="black",size=80),
        axis.text.y=element_text(color="black",size=80),
        axis.text.x = element_text(color="black", size=80),
        axis.line.x = element_line(color="black", size = 3),
        axis.line.y = element_line(color="black", size = 3),
        axis.ticks = element_line(color="black",size = 3),
        axis.ticks.length = unit(0.5, "cm"),
        plot.margin = unit(c(10, 10, 10, 10), "pt"))
dev.off()

#########################
# methano prevalence by Bristal score #
#########################
combined_data <- combined_data %>%
  mutate(methano_presence = ifelse(methano > 0, 1, 0))
a <- glm(methano_presence ~ brist, data = combined_data, family = binomial)
summary(a)
prevalence_data <- combined_data %>%
  group_by(brist) %>%
  summarise(
    prevalence = mean(methano_presence == 1, na.rm = TRUE),
    n = n(),  # Number of observations in each group
    lower_ci = qnorm(0.025, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n)),
    upper_ci = qnorm(0.975, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n))
  )

svg(file = "./figure_generated/methano_prevalence_by_brist.svg", width = 10, height = 11)
ggplot(prevalence_data, aes(x = as.factor(brist), y = prevalence, fill = factor(brist))) +
  geom_bar(stat = "identity", color = "black", size = 3) +  
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, color = factor(brist)), width = 0.2, size = 6) +  
  scale_y_continuous(limits = c(0, 0.35), breaks = seq(0, 0.3, by = 0.1)) +
  scale_fill_manual(values = c("1" = "#eb8c8d", "2" = "#eb8c8d", "3" = "#eb8c8d", "4" = "#eb8c8d", "5" = "#eb8c8d", "6" = "#eb8c8d", "7" = "#eb8c8d")) +  
  scale_color_manual(values = c("1" = "#C50002", "2" = "#C50002", "3" = "#C50002", "4" = "#C50002", "5" = "#C50002", "6" = "#C50002", "7" = "#C50002")) +  
  ylab("Methanogenesis\nprevalence") + 
  scale_x_discrete(
    limits = rev(c("1", "2", "3", "4", "5", "6")),  
    labels = rev(c("1", "2", "3", "4", "5", "6-7"))
  ) +
  theme_bw() +  
  theme(
    legend.position = "none",  
    plot.title = element_blank(),  
    axis.title.x = element_blank(),  
    axis.title.y = element_text(color = "black", size = 70),  
    axis.text.y = element_text(color = "black", size = 70),  
    axis.text.x=element_text(color="black",size=70),  
    axis.line.x = element_line(color = "black", size = 3),  
    axis.line.y = element_line(color = "black", size = 3),  
    axis.ticks = element_line(color = "black", size = 3),  
    axis.ticks.length = unit(0.5, "cm"),  
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    panel.background = element_blank()  
  )
dev.off()

################################
# methano relab by Bristal score #
################################
mean_values <- tapply(combined_data[combined_data$methano_presence==1,]$methano, combined_data[combined_data$methano_presence==1,]$lastbm, mean)
print(mean_values)
a <- glm(asin(sqrt(methano)) ~ lastbm, data = combined_data)
summary_a <- summary(a)
summary_a$coefficients

svg(file = "./figure_generated/methano_relab_by_bowel_movement.svg", width = 12, height = 15)
ggplot(combined_data[combined_data$methano_presence==1,], aes(x = factor(lastbm), y = asin(sqrt(methano)), fill=lastbm, color=factor(lastbm))) +
  geom_boxplot(colour = "black", lwd=3, fatten=1.5, outlier.shape = NA)+theme_bw()+
  scale_fill_gradientn(colours = c("#eb8c8d","#eb8c8d","#eb8c8d","#eb8c8d","#eb8c8d"))+
  geom_jitter(shape=16,size=8,  position=position_jitter(0.2))+ 
  scale_color_manual(values=c("#C50002","#C50002","#C50002","#C50002","#C50002"))+
  xlab("Methanogenesis\ncarriage")+
  ylab("PWY-7383 relab. (asin-sqrt)") +
  scale_x_discrete(breaks = c("0", "1"), labels = c("No", "Yes"))+
  theme(legend.position = "none",
        plot.title = element_blank(),
        axis.title.x=element_text(color = "Black",size=60),
        axis.title.y=element_text(color = "Black",size=60),
        axis.text.y=element_text(color = "Black",size=60),
        axis.text.x=element_text(color = "Black",size=60,angle = 45, hjust = 1),
        strip.text = element_text(color = "Black",size=35),
        axis.line.x = element_line(color="black", size = 3),
        axis.line.y = element_line(color="black", size = 3),
        axis.ticks = element_line(color="black", linewidth = 3),
        axis.ticks.length=unit(0.5, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank())
dev.off()
