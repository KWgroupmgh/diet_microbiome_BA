
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(dplyr)
library(caret)
library(ranger)
library(purrr)
library(MMUPHin)
library(magrittr)
library(tibble)
library(vegan, quietly = TRUE)
library(Maaslin2)
library(ggplot2)
library(grid)
library(ggpubr)
library(tidyverse)
library(gridExtra)
library(data.table)

meta_species_diverticulitis <- read.delim("./data_generated/meta_ba_species.tsv")
common_species_diverticulitis<- grep("^s__", names(meta_species_diverticulitis), value = TRUE)
rownames(meta_species_diverticulitis) <- meta_species_diverticulitis$id
meta_species_diverticulitis <- as.data.frame(t(meta_species_diverticulitis))
colnames(meta_species_diverticulitis) <- paste0("MicroN_diverticulitis_", colnames(meta_species_diverticulitis))
diverticulitis_abd <- meta_species_diverticulitis[grep("^s__", rownames(meta_species_diverticulitis)), ]
diverticulitis_meta <- meta_species_diverticulitis[!grepl("^s__", rownames(meta_species_diverticulitis)), ]
diverticulitis_meta <- as.data.frame(t(diverticulitis_meta))
diverticulitis_meta$StudyID <- "MicroN_diverticulitis"

meta_species_BtB <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
common_species_BtB<- grep("^s__", names(meta_species_BtB), value = TRUE)
rownames(meta_species_BtB) <- meta_species_BtB$id
meta_species_BtB <- as.data.frame(t(meta_species_BtB))
colnames(meta_species_BtB) <- paste0("MicroN_BtB_", colnames(meta_species_BtB))
BtB_abd <- meta_species_BtB[grep("^s__", rownames(meta_species_BtB)), ]
BtB_meta <- meta_species_BtB[!grepl("^s__", rownames(meta_species_BtB)), ]
BtB_meta <- as.data.frame(t(BtB_meta))
BtB_meta$StudyID <- "MicroN_BtB"

meta_species_prescient <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
common_species_prescient<- grep("^s__", names(meta_species_prescient), value = TRUE)
rownames(meta_species_prescient) <- meta_species_prescient$id
meta_species_prescient <- as.data.frame(t(meta_species_prescient))
colnames(meta_species_prescient) <- paste0("MicroN_prescient_", colnames(meta_species_prescient))
prescient_abd <- meta_species_prescient[grep("^s__", rownames(meta_species_prescient)), ]
prescient_meta <- meta_species_prescient[!grepl("^s__", rownames(meta_species_prescient)), ]
prescient_meta <- as.data.frame(t(prescient_meta))
prescient_meta$StudyID <- "MicroN_prescient"

MicroN_abd0 <- merge(diverticulitis_abd, BtB_abd, by = "row.names", all = TRUE)
MicroN_abd0 <- MicroN_abd0 %>% column_to_rownames("Row.names")
MicroN_abd  <- merge(MicroN_abd0, prescient_abd, by = "row.names", all = TRUE)
MicroN_abd <- MicroN_abd %>% column_to_rownames("Row.names")
MicroN_abd <- MicroN_abd %>% mutate_all(~replace(., is.na(.), 0))
MicroN_abd[] <- lapply(MicroN_abd, function(x) as.numeric(trimws(x))) 
MicroN_abd[] <- MicroN_abd / 100 
colnames(diverticulitis_meta)
colnames(BtB_meta)
colnames(prescient_meta)
all_cols <- union(union(colnames(diverticulitis_meta), colnames(BtB_meta)), colnames(prescient_meta))
missing_cols_diverticulitis <- setdiff(all_cols, colnames(diverticulitis_meta))
diverticulitis_meta[missing_cols_diverticulitis] <- NA
missing_cols_BtB <- setdiff(all_cols, colnames(BtB_meta))
BtB_meta[missing_cols_BtB] <- NA
missing_cols_prescient <- setdiff(all_cols, colnames(prescient_meta))
prescient_meta[missing_cols_prescient] <- NA
MicroN_meta <- rbind(diverticulitis_meta, BtB_meta, prescient_meta)
cols_to_convert <- grep("(_abs$|_log$|_logz$)", colnames(MicroN_meta), value = TRUE)
MicroN_meta[cols_to_convert] <- lapply(MicroN_meta[cols_to_convert], function(x) as.numeric(x))
MicroN_meta$StudyID <- as.factor(MicroN_meta$StudyID)
fit_adjust_batch <- adjust_batch(feature_abd = MicroN_abd,
                                 batch = "StudyID",
                                 data = MicroN_meta,
                                 control = list(verbose = FALSE))
MicroN_abd_adj <- fit_adjust_batch$feature_abd_adj
D_before <- vegdist(t(MicroN_abd))
D_after <- vegdist(t(MicroN_abd_adj))
set.seed(1)
fit_adonis_before <- adonis(D_before ~ StudyID, data = MicroN_meta)
fit_adonis_after <- adonis(D_after ~ StudyID, data = MicroN_meta)
print(fit_adonis_before$aov.tab)
print(fit_adonis_after$aov.tab)
ttax_rpk <- as.data.frame(MicroN_abd_adj)
sum(sapply(ttax_rpk, function(x) all(!is.na(x)))) 
sum(sapply(ttax_rpk, function(x) all(is.na(x))))  
meta_ba <- MicroN_meta

maaslin_diet<-function(dir, exp){
  fit_lm_meta <- lm_meta(feature_abd = ttax_rpk,
                         batch = "StudyID",
                         exposure = exp,
                         covariates = c("age", "bmi"),
                         covariates = NULL,
                         data = meta_ba,
                         control = list(transform="AST", verbose = FALSE))
  meta_fits <- fit_lm_meta$meta_fits
  write.table(meta_fits, file = dir, row.names = FALSE, sep = "\t")
}
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_CA_logz_taxonomy.tsv",  exp = "CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_CDCA_logz_taxonomy.tsv",  exp = "CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_alpha_MCA_logz_taxonomy.tsv",  exp = "alpha_MCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_CA_logz_taxonomy.tsv",  exp = "Tauro_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_CA_logz_taxonomy.tsv",  exp = "Glyco_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_CDCA_logz_taxonomy.tsv",  exp = "Tauro_CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_CDCA_logz_taxonomy.tsv",  exp = "Glyco_CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_MCA_logz_taxonomy.tsv",  exp = "Tauro_MCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Leuco_CA_logz_taxonomy.tsv",  exp = "Leuco_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Phenylalano_CA_logz_taxonomy.tsv",  exp = "Phenylalano_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tyroso_CA_logz_taxonomy.tsv",  exp = "Tyroso_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_DCA_logz_taxonomy.tsv",  exp = "DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_LCA_logz_taxonomy.tsv",  exp = "LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_UDCA_logz_taxonomy.tsv",  exp = "UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_DCA_logz_taxonomy.tsv",  exp = "Tauro_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_DCA_logz_taxonomy.tsv",  exp = "Glyco_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_LCA_logz_taxonomy.tsv",  exp = "Tauro_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_LCA_logz_taxonomy.tsv",  exp = "Glyco_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_UDCA_logz_taxonomy.tsv",  exp = "Tauro_UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_UDCA_logz_taxonomy.tsv",  exp = "Glyco_UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Keto_DCA_logz_taxonomy.tsv",  exp = "Keto_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Iso_LCA_logz_taxonomy.tsv",  exp = "Iso_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Isoallo_LCA_logz_taxonomy.tsv",  exp = "Isoallo_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Dehydro_LCA_logz_taxonomy.tsv",  exp = "Dehydro_LCA_logz")

MicroN_abd_adj_combine <- as.data.frame(t(MicroN_abd_adj))
meta_species_diverticulitis <- read.delim("./data_generated/meta_ba_species.tsv")
common_species_diverticulitis<- grep("^s__", names(meta_species_diverticulitis), value = TRUE)
MicroN_diverticulitis_rows <- grep("^MicroN_diverticulitis_", rownames(MicroN_abd_adj_combine), value = TRUE)
MicroN_abd_adj_diverticulitis <- MicroN_abd_adj_combine[MicroN_diverticulitis_rows, ]
MicroN_abd_adj_diverticulitis[] <- NA
MicroN_abd_adj_diverticulitis[, common_species_diverticulitis] <- MicroN_abd_adj_combine[MicroN_diverticulitis_rows, common_species_diverticulitis]
meta_species_BtB <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
common_species_BtB<- grep("^s__", names(meta_species_BtB), value = TRUE)
MicroN_BtB_rows <- grep("^MicroN_BtB_", rownames(MicroN_abd_adj_combine), value = TRUE)
MicroN_abd_adj_BtB <- MicroN_abd_adj_combine[MicroN_BtB_rows, ]
MicroN_abd_adj_BtB[] <- NA
MicroN_abd_adj_BtB[, common_species_BtB] <- MicroN_abd_adj_combine[MicroN_BtB_rows, common_species_BtB]
meta_species_prescient <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
common_species_prescient<- grep("^s__", names(meta_species_prescient), value = TRUE)
MicroN_prescient_rows <- grep("^MicroN_prescient_", rownames(MicroN_abd_adj_combine), value = TRUE)
MicroN_abd_adj_prescient <- MicroN_abd_adj_combine[MicroN_prescient_rows, ]
MicroN_abd_adj_prescient[] <- NA
MicroN_abd_adj_prescient[, common_species_prescient] <- MicroN_abd_adj_combine[MicroN_prescient_rows, common_species_prescient]
MicroN_abd_adj_new <- bind_rows(MicroN_abd_adj_diverticulitis, MicroN_abd_adj_BtB, MicroN_abd_adj_prescient)
write.table(MicroN_abd_adj_new, file = "./data_generated/MicroN_abd_adj_na_backto_na.tsv", row.names = TRUE, sep = "\t")
MicroN_abd_adj_new <- read.delim("./data_generated/MicroN_abd_adj_na_backto_na.tsv")

MicroN_abd_adj_sep <- as.data.frame(t(MicroN_abd_adj))
MicroN_abd_adj_sep <- MicroN_abd_adj_sep*100 
maaslin_diet<-function(dir, exposure){
  Maaslin2(ttax_rpk, 
           meta_ba, 
           dir,
           transform="AST",
           min_abundance=0.0001,
           min_abundance=0,
           min_prevalence=0.1,
           min_prevalence=0,
           random_effects=NULL,
           fixed_effects = c(exposure
                              ,"age19"
                             ,"bmi19"
                             ,"caco"
           ))
}
meta_species_diverticulitis <- read.delim("./data_generated/meta_ba_species.tsv")
MicroN_diverticulitis_species<- grep("^s__", names(meta_species_diverticulitis), value = TRUE)
MicroN_diverticulitis_rows <- grep("^MicroN_diverticulitis_", rownames(MicroN_abd_adj_sep), value = TRUE)
MicroN_abd_adj_diverticulitis <- MicroN_abd_adj_sep[MicroN_diverticulitis_rows, MicroN_diverticulitis_species]
diverticulitis_meta <- names(meta_species_diverticulitis)[!grepl("^s__", names(meta_species_diverticulitis))]
MicroN_meta_diverticulitis <- MicroN_meta[MicroN_diverticulitis_rows, diverticulitis_meta]
ttax_rpk <- MicroN_abd_adj_diverticulitis
meta_ba <- MicroN_meta_diverticulitis
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/CA_logz_taxonomy",  exposure = "CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/CDCA_logz_taxonomy",  exposure = "CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/alpha_MCA_logz_taxonomy",  exposure = "alpha_MCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_CA_logz_taxonomy",  exposure = "Tauro_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_CA_logz_taxonomy",  exposure = "Glyco_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_CDCA_logz_taxonomy",  exposure = "Tauro_CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_CDCA_logz_taxonomy",  exposure = "Glyco_CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_MCA_logz_taxonomy",  exposure = "Tauro_MCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Leuco_CA_logz_taxonomy",  exposure = "Leuco_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Phenylalano_CA_logz_taxonomy",  exposure = "Phenylalano_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tyroso_CA_logz_taxonomy",  exposure = "Tyroso_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/DCA_logz_taxonomy",  exposure = "DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/LCA_logz_taxonomy",  exposure = "LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/UDCA_logz_taxonomy",  exposure = "UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_DCA_logz_taxonomy",  exposure = "Tauro_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_DCA_logz_taxonomy",  exposure = "Glyco_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_LCA_logz_taxonomy",  exposure = "Tauro_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_LCA_logz_taxonomy",  exposure = "Glyco_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_UDCA_logz_taxonomy",  exposure = "Tauro_UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_UDCA_logz_taxonomy",  exposure = "Glyco_UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Keto_DCA_logz_taxonomy",  exposure = "Keto_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Iso_LCA_logz_taxonomy",  exposure = "Iso_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Isoallo_LCA_logz_taxonomy",  exposure = "Isoallo_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Dehydro_LCA_logz_taxonomy",  exposure = "Dehydro_LCA_logz")

meta_species_BtB <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
MicroN_BtB_species<- grep("^s__", names(meta_species_BtB), value = TRUE)
MicroN_BtB_rows <- grep("^MicroN_BtB_", rownames(MicroN_abd_adj_sep), value = TRUE)
MicroN_abd_adj_BtB <- MicroN_abd_adj_sep[MicroN_BtB_rows, MicroN_BtB_species]
BtB_meta <- names(meta_species_BtB)[!grepl("^s__", names(meta_species_BtB))]
MicroN_meta_BtB <- MicroN_meta[MicroN_BtB_rows, BtB_meta]
ttax_rpk <- MicroN_abd_adj_BtB
meta_ba <- MicroN_meta_BtB
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/CA_logz_taxonomy",  exposure = "CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/CDCA_logz_taxonomy",  exposure = "CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/alpha_MCA_logz_taxonomy",  exposure = "alpha_MCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/beta_MCA_logz_taxonomy",  exposure = "beta_MCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_CA_logz_taxonomy",  exposure = "Tauro_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_CA_logz_taxonomy",  exposure = "Glyco_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_CDCA_logz_taxonomy",  exposure = "Tauro_CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_CDCA_logz_taxonomy",  exposure = "Glyco_CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_MCA_logz_taxonomy",  exposure = "Tauro_MCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Leuco_CA_logz_taxonomy",  exposure = "Leuco_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Phenylalano_CA_logz_taxonomy",  exposure = "Phenylalano_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tyroso_CA_logz_taxonomy",  exposure = "Tyroso_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/DCA_logz_taxonomy",  exposure = "DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/LCA_logz_taxonomy",  exposure = "LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/UDCA_logz_taxonomy",  exposure = "UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_DCA_logz_taxonomy",  exposure = "Tauro_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_DCA_logz_taxonomy",  exposure = "Glyco_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_LCA_logz_taxonomy",  exposure = "Tauro_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_LCA_logz_taxonomy",  exposure = "Glyco_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_UDCA_logz_taxonomy",  exposure = "Tauro_UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_UDCA_logz_taxonomy",  exposure = "Glyco_UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Keto_DCA_logz_taxonomy",  exposure = "Keto_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Iso_LCA_logz_taxonomy",  exposure = "Iso_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Isoallo_LCA_logz_taxonomy",  exposure = "Isoallo_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Dehydro_LCA_logz_taxonomy",  exposure = "Dehydro_LCA_logz")

meta_species_prescient <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
MicroN_prescient_species<- grep("^s__", names(meta_species_prescient), value = TRUE)
MicroN_prescient_rows <- grep("^MicroN_prescient_", rownames(MicroN_abd_adj_sep), value = TRUE)
MicroN_abd_adj_prescient <- MicroN_abd_adj_sep[MicroN_prescient_rows, MicroN_prescient_species]
prescient_meta <- names(meta_species_prescient)[!grepl("^s__", names(meta_species_prescient))]
MicroN_meta_prescient <- MicroN_meta[MicroN_prescient_rows, prescient_meta]
ttax_rpk <- MicroN_abd_adj_prescient
meta_ba <- MicroN_meta_prescient
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Isoallo_LCA_logz_taxonomy",  exposure = "Isoallo_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Dehydro_LCA_logz_taxonomy",  exposure = "Dehydro_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/LCA_logz_taxonomy",  exposure = "LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_LCA_logz_taxonomy",  exposure = "Tauro_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/CDCA_logz_taxonomy",  exposure = "CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/DCA_logz_taxonomy",  exposure = "DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/UDCA_logz_taxonomy",  exposure = "UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Keto_DCA_logz_taxonomy",  exposure = "Keto_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/CA_logz_taxonomy",  exposure = "CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_LCA_logz_taxonomy",  exposure = "Glyco_LCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_CDCA_logz_taxonomy",  exposure = "Glyco_CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_DCA_logz_taxonomy",  exposure = "Glyco_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_UDCA_logz_taxonomy",  exposure = "Glyco_UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_CA_logz_taxonomy",  exposure = "Glyco_CA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_CDCA_logz_taxonomy",  exposure = "Tauro_CDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_DCA_logz_taxonomy",  exposure = "Tauro_DCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_UDCA_logz_taxonomy",  exposure = "Tauro_UDCA_logz")
maaslin_diet(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_CA_logz_taxonomy",  exposure = "Tauro_CA_logz")
