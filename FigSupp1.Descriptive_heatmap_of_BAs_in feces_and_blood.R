
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(Maaslin2)
library(ggplot2)
library(grid)
library(ggpubr)
library(tidyverse)
library(gridExtra)
library(lmerTest)
library(lme4)
library(reshape2)
library(reshape) 
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
display.brewer.all()

meta_ba_species <- read.delim("./data_generated/meta_ba_species_combined.tsv")
rownames(meta_ba_species) <- meta_ba_species$id
meta_ba <- subset (meta_ba_species, select=c(Iso_LCA_log,
                                     Isoallo_LCA_log,
                                     Leuco_CA_log,
                                     Phenylalano_CA_log,
                                     Tyroso_CA_log,
                                     Dehydro_LCA_log,
                                     LCA_log,
                                     CDCA_log,
                                     DCA_log,
                                     UDCA_log,
                                     Keto_DCA_log,
                                     alpha_MCA_log,
                                     beta_MCA_log,
                                     CA_log,
                                     Glyco_LCA_log,
                                     Glyco_CDCA_log,
                                     Glyco_DCA_log,
                                     Glyco_UDCA_log,
                                     Glyco_CA_log,
                                     Tauro_LCA_log,
                                     Tauro_CDCA_log,
                                     Tauro_DCA_log,
                                     Tauro_UDCA_log,
                                     Tauro_MCA_log,
                                     Tauro_CA_log))

colnames(meta_ba)[colnames(meta_ba) == "Iso_LCA_log"] <- "IsoLCA"
colnames(meta_ba)[colnames(meta_ba) == "Isoallo_LCA_log"] <- "IsoalloLCA"
colnames(meta_ba)[colnames(meta_ba) == "Leuco_CA_log"] <- "LeucoCA"
colnames(meta_ba)[colnames(meta_ba) == "Phenylalano_CA_log"] <- "PhenylalanoCA"
colnames(meta_ba)[colnames(meta_ba) == "Tyroso_CA_log"] <- "TyrosoCA"

colnames(meta_ba)[colnames(meta_ba) == "Dehydro_LCA_log"] <- "3-OxoLCA"
colnames(meta_ba)[colnames(meta_ba) == "LCA_log"] <- "LCA"
colnames(meta_ba)[colnames(meta_ba) == "CDCA_log"] <- "CDCA"
colnames(meta_ba)[colnames(meta_ba) == "DCA_log"] <- "DCA"
colnames(meta_ba)[colnames(meta_ba) == "UDCA_log"] <- "UDCA"

colnames(meta_ba)[colnames(meta_ba) == "Keto_DCA_log"] <- "7-KetoDCA"
colnames(meta_ba)[colnames(meta_ba) == "alpha_MCA_log"] <- "alpha-MCA"
colnames(meta_ba)[colnames(meta_ba) == "beta_MCA_log"] <- "beta-MCA"
colnames(meta_ba)[colnames(meta_ba) == "CA_log"] <- "CA"
colnames(meta_ba)[colnames(meta_ba) == "Glyco_LCA_log"] <- "Glyco-LCA"

colnames(meta_ba)[colnames(meta_ba) == "Glyco_CDCA_log"] <- "Glyco-CDCA"
colnames(meta_ba)[colnames(meta_ba) == "Glyco_DCA_log"] <- "Glyco-DCA"
colnames(meta_ba)[colnames(meta_ba) == "Glyco_UDCA_log"] <- "Glyco-UDCA"
colnames(meta_ba)[colnames(meta_ba) == "Glyco_CA_log"] <- "Glyco-CA"
colnames(meta_ba)[colnames(meta_ba) == "Tauro_LCA_log"] <- "Tauro-LCA"

colnames(meta_ba)[colnames(meta_ba) == "Tauro_CDCA_log"] <- "Tauro-CDCA"
colnames(meta_ba)[colnames(meta_ba) == "Tauro_DCA_log"] <- "Tauro-DCA"
colnames(meta_ba)[colnames(meta_ba) == "Tauro_UDCA_log"] <- "Tauro-UDCA"
colnames(meta_ba)[colnames(meta_ba) == "Tauro_MCA_log"] <- "Tauro-MCA"
colnames(meta_ba)[colnames(meta_ba) == "Tauro_CA_log"] <- "Tauro-CA"

meta_ba_id <- data.frame(id = rownames(meta_ba))
s_cols <- meta_ba_species[ , grepl("^s_", names(meta_ba_species))]
col_means <- colMeans(s_cols, na.rm = TRUE)
top_10 <- sort(col_means, decreasing = TRUE)[1:10]

meta_ba_meta <- subset (meta_ba_species, select=c(id,
                                                  age,
                                                  bmi,
                                                  smk,
                                                  act,
                                                  antib, 
                                                  prob,
                                                  brist,
                                                  s__Faecalibacterium_prausnitzii,
                                                  s__Blautia_wexlerae,
                                                  s__Bacteroides_uniformis,
                                                  s__Phocaeicola_vulgatus,
                                                  s__Bacteroides_stercoris,
                                                  s__Eubacterium_rectale,
                                                  s__Fusicatenibacter_saccharivorans,
                                                  s__Alistipes_putredinis,
                                                  s__Ruminococcus_bromii,
                                                  s__Akkermansia_muciniphila
                                                  ))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "age"]   <- "Age"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "bmi"]   <- "BMI"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "smk"]   <- "Smoking"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "act"]   <- "Physical activity"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "antib"] <- "Antibiotics"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "prob"]  <- "Probiotics"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "brist"] <- "Bristol stool scale"

colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Faecalibacterium_prausnitzii"]    <- "F. prausnitzii"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Blautia_wexlerae"]                <- "B. wexlerae"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Bacteroides_uniformis"]           <- "B. uniformis"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Phocaeicola_vulgatus"]            <- "P. vulgatus"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Bacteroides_stercoris"]           <- "B. stercoris"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Eubacterium_rectale"]             <- "E. rectale"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Fusicatenibacter_saccharivorans"] <- "F. saccharivorans"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Alistipes_putredinis"]            <- "A. putredinis"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Ruminococcus_bromii"]             <- "R. bromii"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "s__Akkermansia_muciniphila"]         <- "A. muciniphila"

meta_ba_meta$id <- as.character(meta_ba_meta$id)
meta_ba_meta <- left_join(meta_ba_id, meta_ba_meta, by=c("id"))

meta_ba_meta$Age[meta_ba_meta$Age > 50 & meta_ba_meta$Age <= 55] <- "50-54"
meta_ba_meta$Age[meta_ba_meta$Age > 55 & meta_ba_meta$Age <= 60] <- "55-59"
meta_ba_meta$Age[meta_ba_meta$Age > 60 & meta_ba_meta$Age <= 65] <- "60-64"
meta_ba_meta$Age[meta_ba_meta$Age > 65 & meta_ba_meta$Age <= 70] <- "65-69"
meta_ba_meta$Age[meta_ba_meta$Age > 70                         ] <- "70+"
meta_age = as.character(meta_ba_meta[,"Age"])
meta_age <- factor(meta_age, levels = c("70+", "65-69", "60-64", "55-59", "50-54"))
age_colors <- brewer.pal(length(levels(meta_age)), "YlGn")
age_color_mapping <- setNames(age_colors, levels(meta_age))

meta_ba_meta$BMI1[                         meta_ba_meta$BMI < 25] <- "Normal"
meta_ba_meta$BMI1[meta_ba_meta$BMI >= 25 & meta_ba_meta$BMI < 30] <- "Overweight"
meta_ba_meta$BMI1[meta_ba_meta$BMI >= 30                        ] <- "Obese"
meta_ba_meta <- subset(meta_ba_meta, select =-c(BMI))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "BMI1"] <- "BMI"
meta_bmi = as.character(meta_ba_meta[,"BMI"])
meta_bmi <- factor(meta_bmi, levels = c("Obese", "Overweight", "Normal"))
bmi_colors <- brewer.pal(length(levels(meta_bmi)), "YlOrRd")
bmi_color_mapping <- setNames(bmi_colors, levels(meta_bmi))

meta_ba_meta$Smoking[meta_ba_meta$Smoking == 1] <- "Never smoking"
meta_ba_meta$Smoking[meta_ba_meta$Smoking == 2] <- "Past smoker"
meta_ba_meta$Smoking[meta_ba_meta$Smoking == 3] <- "Current smoker"
meta_smk = as.character(meta_ba_meta[,"Smoking"])
meta_smk <- factor(meta_smk, levels = c("Current smoker", "Past smoker", "Never smoking"))
smk_colors <- brewer.pal(length(levels(meta_smk)), "YlGnBu")
smk_color_mapping <- setNames(smk_colors, levels(meta_smk))

meta_ba_meta$`Physical activity1`[meta_ba_meta$"Physical activity" < 9.86] <- "Quart1"
meta_ba_meta$`Physical activity1`[meta_ba_meta$"Physical activity" >= 9.86 & meta_ba_meta$"Physical activity" < 18.20] <- "Quart2"
meta_ba_meta$`Physical activity1`[meta_ba_meta$"Physical activity" >= 18.20 & meta_ba_meta$"Physical activity" < 28.02] <- "Quart3"
meta_ba_meta$`Physical activity1`[meta_ba_meta$"Physical activity" >= 28.02] <- "Quart4"
meta_ba_meta <- subset(meta_ba_meta, select =-c(`Physical activity`))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "Physical activity1"] <- "Physical activity"
meta_act = as.character(meta_ba_meta[,"Physical activity"])
meta_act <- factor(meta_act, levels = c("Quart4", "Quart3", "Quart2", "Quart1"))
act_colors <- brewer.pal(length(levels(meta_act)), "RdPu")
act_color_mapping <- setNames(act_colors, levels(meta_act))

meta_ba_meta$Antibiotics1[meta_ba_meta$Antibiotics == 0] <- "No"
meta_ba_meta$Antibiotics1[meta_ba_meta$Antibiotics == 1] <- "Yes"
meta_ba_meta <- subset(meta_ba_meta, select =-c(Antibiotics))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "Antibiotics1"] <- "Antibiotics"
meta_antib = as.character(meta_ba_meta[,"Antibiotics"])
meta_antib <- factor(meta_antib, levels = c("Yes", "No"))
antib_colors <- brewer.pal(3, "Set1")[1:2]
antib_color_mapping <- setNames(antib_colors, levels(meta_antib))

meta_ba_meta$Probiotics1[meta_ba_meta$Probiotics == 0] <- "No"
meta_ba_meta$Probiotics1[meta_ba_meta$Probiotics == 1] <- "Yes"
meta_ba_meta <- subset(meta_ba_meta, select =-c(Probiotics))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "Probiotics1"] <- "Probiotics"
meta_prob = as.character(meta_ba_meta[,"Probiotics"])
meta_prob <- factor(meta_prob, levels = c("Yes", "No"))
prob_colors <- brewer.pal(3, "Dark2")[1:2]
prob_color_mapping <- setNames(prob_colors, levels(meta_prob))

meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 1] <- "1"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 2] <- "2"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 3] <- "3"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 4] <- "4"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 5] <- "5"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 6] <- "6"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 7] <- "7"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 0] <- "4"
meta_ba_meta <- subset(meta_ba_meta, select =-c(`Bristol stool scale`))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "Bristol stool scale1"] <- "Bristol stool scale"
meta_bris = as.character(meta_ba_meta[,"Bristol stool scale"])
meta_bris <- factor(meta_bris, levels = c("7", "6", "5", "4", "3", "2", "1"))
bris_colors <- brewer.pal(length(levels(meta_bris)), "YlOrBr")
bris_color_mapping <- setNames(bris_colors, levels(meta_bris))

meta_praus = meta_ba_meta[,"F. prausnitzii"]
brewer_palette <- brewer.pal(9, "YlGn")
praus_colors <- colorRamp2(c(10,10,10,10, mean(meta_praus),mean(meta_praus),mean(meta_praus),1,1), brewer_palette)
praus_color_mapping <- setNames(praus_colors, levels(meta_praus))

col_ha = HeatmapAnnotation("Age" = meta_age, 
                           "BMI" = meta_bmi,
                           "Smoking" = meta_smk,
                           "Physical activity" = meta_act,
                           "Antibiotics" = meta_antib,
                           "Probiotics" = meta_prob,
                           "Bristol stool scale" = meta_bris,
                           "F. prausnitzii" = meta_praus,
                           col = list("Age" = age_color_mapping,
                                      "BMI" = bmi_color_mapping,
                                      "Smoking" = smk_color_mapping,
                                      "Physical activity" = act_color_mapping,
                                      "Antibiotics" = antib_color_mapping,
                                      "Probiotics" = prob_color_mapping,
                                      "Bristol stool scale" = bris_color_mapping,
                                      "F. prausnitzii" = praus_color_mapping))

meta_ba <- as.data.frame(t(meta_ba))
meta_ba_ba <- data.frame(ba = rownames(meta_ba))

ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"

ba_group <- left_join(meta_ba_ba, ba_group, by=c("ba"))
ba_group6c = as.character(ba_group[,"ba_group6c"])
ba_group2c = as.character(ba_group[,"ba_group2c"])

ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))
row_ha = rowAnnotation("BA category"=ba_group6c,
                   col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")))

meta_ba <- as.matrix(meta_ba)
brewer_palette <- brewer.pal(9, "YlGnBu")
col_fun <- colorRamp2(c(10,10,10,10, mean(meta_ba),mean(meta_ba),mean(meta_ba),1,1), brewer_palette)

pdf(file="./figure_generated/heatmap_25_ba_in_fecal_sample.pdf",width=12,height=7.5)
p <- Heatmap(meta_ba, 
             cluster_rows = TRUE,
             clustering_distance_rows = "spearman",
             clustering_method_rows = "complete",
             cluster_columns = TRUE,
             clustering_distance_columns = "spearman",
             clustering_method_columns = "complete",
             name = "Log10 scale",
             show_column_names = FALSE,
             col = col_fun,
             column_title_side = "bottom",
             row_names_side = "right",
             right_annotation=row_ha,
             top_annotation = col_ha,
             row_title = "BA metabolites in stool (N = 25)",
             show_row_dend = TRUE, 
             show_column_dend = TRUE,
             row_dend_side = "left",
             column_dend_side = "bottom"
)
draw(p)
dev.off()

meta_ba_species <- read.delim("./data_generated/meta_ba_blood_species_combined.tsv")
rownames(meta_ba_species) <- meta_ba_species$id

meta_ba <- subset (meta_ba_species, select=c(CA_log,
                                     Tauro_CA_log,
                                     Glyco_CA_log,
                                     Glyco_CDCA_log,
                                     CDCA_log,
                                     Tauro_CDCA_log,
                                     DCA_log,
                                     Glyco_DCA_log,
                                     Tauro_DCA_log,
                                     LCA_log,
                                     Glyco_LCA_log,
                                     Tauro_UDCA_log,
                                     Glyco_UDCA_log))

colnames(meta_ba)[colnames(meta_ba) == "CA_log"] <- "CA"
colnames(meta_ba)[colnames(meta_ba) == "Tauro_CA_log"] <- "Tauro-CA"
colnames(meta_ba)[colnames(meta_ba) == "Glyco_CA_log"] <- "Glyco-CA"
colnames(meta_ba)[colnames(meta_ba) == "Glyco_CDCA_log"] <- "Glyco-CDCA"
colnames(meta_ba)[colnames(meta_ba) == "CDCA_log"] <- "CDCA"

colnames(meta_ba)[colnames(meta_ba) == "Tauro_CDCA_log"] <- "Tauro-CDCA"
colnames(meta_ba)[colnames(meta_ba) == "DCA_log"] <- "DCA"
colnames(meta_ba)[colnames(meta_ba) == "Glyco_DCA_log"] <- "Glyco-DCA"
colnames(meta_ba)[colnames(meta_ba) == "Tauro_DCA_log"] <- "Tauro-DCA"
colnames(meta_ba)[colnames(meta_ba) == "LCA_log"] <- "LCA"

colnames(meta_ba)[colnames(meta_ba) == "Glyco_LCA_log"] <- "Glyco-LCA"
colnames(meta_ba)[colnames(meta_ba) == "Tauro_UDCA_log"] <- "Tauro-UDCA"
colnames(meta_ba)[colnames(meta_ba) == "Glyco_UDCA_log"] <- "Glyco-UDCA"

meta_ba_id <- data.frame(id = rownames(meta_ba))
meta_ba_meta <- subset (meta_ba_species, select=c(id,
                                                  age,
                                                  bmi,
                                                  smk,
                                                  act,
                                                  antib, 
                                                  prob,
                                                  brist1
))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "age"]        <- "Age"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "bmi"]        <- "BMI"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "smk"]        <- "Smoking"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "act"]       <- "Physical activity"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "antib"] <- "Antibiotics"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "prob"]   <- "Probiotics"
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "brist1"]   <- "Bristol stool scale"
meta_ba_meta$id <- as.character(meta_ba_meta$id)
meta_ba_meta <- left_join(meta_ba_id, meta_ba_meta, by=c("id"))

meta_ba_meta$Age[                        meta_ba_meta$Age <= 55] <- "50-54"
meta_ba_meta$Age[meta_ba_meta$Age > 55 & meta_ba_meta$Age <= 60] <- "55-59"
meta_ba_meta$Age[meta_ba_meta$Age > 60 & meta_ba_meta$Age <= 65] <- "60-64"
meta_ba_meta$Age[meta_ba_meta$Age > 65 & meta_ba_meta$Age <= 70] <- "65-69"
meta_ba_meta$Age[meta_ba_meta$Age > 70                         ] <- "70+"
meta_age = as.character(meta_ba_meta[,"Age"])
meta_age <- factor(meta_age, levels = c("70+", "65-69", "60-64", "55-59", "50-54"))
age_colors <- brewer.pal(length(levels(meta_age)), "YlGn")
age_color_mapping <- setNames(age_colors, levels(meta_age))

meta_ba_meta$BMI1[                         meta_ba_meta$BMI < 25] <- "Normal"
meta_ba_meta$BMI1[meta_ba_meta$BMI >= 25 & meta_ba_meta$BMI < 30] <- "Overweight"
meta_ba_meta$BMI1[meta_ba_meta$BMI >= 30                        ] <- "Obese"
meta_ba_meta <- subset(meta_ba_meta, select =-c(BMI))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "BMI1"] <- "BMI"
meta_bmi = as.character(meta_ba_meta[,"BMI"])
meta_bmi <- factor(meta_bmi, levels = c("Obese", "Overweight", "Normal"))
bmi_colors <- brewer.pal(length(levels(meta_bmi)), "YlOrRd")
bmi_color_mapping <- setNames(bmi_colors, levels(meta_bmi))

meta_ba_meta$Smoking[meta_ba_meta$Smoking == 1] <- "Never smoking"
meta_ba_meta$Smoking[meta_ba_meta$Smoking == 2] <- "Past smoker"
meta_ba_meta$Smoking[meta_ba_meta$Smoking == 3] <- "Current smoker"
meta_smk = as.character(meta_ba_meta[,"Smoking"])
meta_smk <- factor(meta_smk, levels = c("Current smoker", "Past smoker", "Never smoking"))
smk_colors <- brewer.pal(length(levels(meta_smk)), "YlGnBu")
smk_color_mapping <- setNames(smk_colors, levels(meta_smk))

meta_ba_meta$`Physical activity1`[meta_ba_meta$"Physical activity" < 11.67] <- "Quart1"
meta_ba_meta$`Physical activity1`[meta_ba_meta$"Physical activity" >= 11.67 & meta_ba_meta$"Physical activity" < 20.41] <- "Quart2"
meta_ba_meta$`Physical activity1`[meta_ba_meta$"Physical activity" >= 20.41 & meta_ba_meta$"Physical activity" < 34.77] <- "Quart3"
meta_ba_meta$`Physical activity1`[meta_ba_meta$"Physical activity" >= 34.77] <- "Quart4"
meta_ba_meta <- subset(meta_ba_meta, select =-c(`Physical activity`))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "Physical activity1"] <- "Physical activity"
meta_act = as.character(meta_ba_meta[,"Physical activity"])
meta_act <- factor(meta_act, levels = c("Quart4", "Quart3", "Quart2", "Quart1"))
act_colors <- brewer.pal(length(levels(meta_act)), "RdPu")
act_color_mapping <- setNames(act_colors, levels(meta_act))

meta_ba_meta$Antibiotics1[meta_ba_meta$Antibiotics == 0] <- "No"
meta_ba_meta$Antibiotics1[meta_ba_meta$Antibiotics == 1] <- "Yes"
meta_ba_meta <- subset(meta_ba_meta, select =-c(Antibiotics))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "Antibiotics1"] <- "Antibiotics"
meta_antib = as.character(meta_ba_meta[,"Antibiotics"])
meta_antib <- factor(meta_antib, levels = c("Yes", "No"))
antib_colors <- brewer.pal(3, "Set1")[1:2]
antib_color_mapping <- setNames(antib_colors, levels(meta_antib))

meta_ba_meta$Probiotics1[meta_ba_meta$Probiotics == 2] <- "No"
meta_ba_meta$Probiotics1[meta_ba_meta$Probiotics == 1] <- "Yes"
meta_ba_meta <- subset(meta_ba_meta, select =-c(Probiotics))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "Probiotics1"] <- "Probiotics"
meta_prob = as.character(meta_ba_meta[,"Probiotics"])
meta_prob <- factor(meta_prob, levels = c("Yes", "No"))
prob_colors <- brewer.pal(3, "Dark2")[1:2]
prob_color_mapping <- setNames(prob_colors, levels(meta_prob))

meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 1] <- "1"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 2] <- "2"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 3] <- "3"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 4] <- "4"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 5] <- "5"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 6] <- "6"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 7] <- "7"
meta_ba_meta$`Bristol stool scale1`[meta_ba_meta$"Bristol stool scale" == 8] <- "4"
meta_ba_meta <- subset(meta_ba_meta, select =-c(`Bristol stool scale`))
colnames(meta_ba_meta)[colnames(meta_ba_meta) == "Bristol stool scale1"] <- "Bristol stool scale"
meta_bris = as.character(meta_ba_meta[,"Bristol stool scale"])
meta_bris <- factor(meta_bris, levels = c("7", "6", "5", "4", "3", "2", "1"))
bris_colors <- brewer.pal(length(levels(meta_bris)), "YlOrBr")
bris_color_mapping <- setNames(bris_colors, levels(meta_bris))

col_ha = HeatmapAnnotation("Age" = meta_age, 
                           "BMI" = meta_bmi,
                           "Smoking" = meta_smk,
                           "Physical activity" = meta_act,
                           "Antibiotics" = meta_antib,
                           "Probiotics" = meta_prob,
                           "Bristol stool scale" = meta_bris,
                           col = list("Age" = age_color_mapping,
                                      "BMI" = bmi_color_mapping,
                                      "Smoking" = smk_color_mapping,
                                      "Physical activity" = act_color_mapping,
                                      "Antibiotics" = antib_color_mapping,
                                      "Probiotics" = prob_color_mapping,
                                      "Bristol stool scale" = bris_color_mapping))

meta_ba <- as.data.frame(t(meta_ba))
meta_ba_ba <- data.frame(ba = rownames(meta_ba))

ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"

ba_group <- left_join(meta_ba_ba, ba_group, by=c("ba"))
ba_group6c = as.character(ba_group[,"ba_group6c"])
ba_group2c = as.character(ba_group[,"ba_group2c"])

ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))
row_ha = rowAnnotation("BA category"=ba_group6c,
                   col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")))
meta_ba <- as.matrix(meta_ba)
brewer_palette <- brewer.pal(9, "YlGnBu")
col_fun <- colorRamp2(c(10,10,10,10, mean(meta_ba),mean(meta_ba),mean(meta_ba),1,1), brewer_palette)

pdf(file="./figure_generated/heatmap_13_ba_in_blood_sample.pdf",width=12,height=4.8)
p <- Heatmap(meta_ba, 
             cluster_rows = TRUE,
             clustering_distance_rows = "spearman",
             clustering_method_rows = "complete",
             cluster_columns = TRUE,
             clustering_distance_columns = "spearman",
             clustering_method_columns = "complete",
             name = "Log10 scale",
             show_column_names = FALSE,
             col = col_fun,
             column_title_side = "bottom",
             row_names_side = "right",
             right_annotation=row_ha,
             top_annotation = col_ha,
             row_title = "BA metabolites in blood (N = 13)",
             show_row_dend = TRUE, 
             show_column_dend = TRUE,
             row_dend_side = "left",
             column_dend_side = "bottom"
)
draw(p)
dev.off()
