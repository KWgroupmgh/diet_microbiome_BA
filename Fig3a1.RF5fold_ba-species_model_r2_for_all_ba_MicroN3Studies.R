
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(dplyr)
library(caret)
library(ranger)
library(purrr)
library(MMUPHin)
library(magrittr)
library(tibble)
library(vegan, quietly = TRUE)
library(randomForest)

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

MicroN_abd_adj <- MicroN_abd_adj*100 
MicroN_abd_adj <- as.data.frame(t(MicroN_abd_adj))
MicroN_meta_species <- merge(MicroN_abd_adj, MicroN_meta, by = "row.names", all = TRUE)
MicroN_meta_species <- MicroN_meta_species %>% column_to_rownames("Row.names")

RFfold<- function(ba){
  set.seed(123)
  num_folds <- 5
  folds <- createFolds(meta_species[[ba]], k = num_folds, list = TRUE) 
  fold_data <- vector("list", length = num_folds)
  c.res <- tibble(actual_values = numeric(), predictions = numeric())
  
  for (i in 1:num_folds) {
    fold_indices <- folds[[i]]
    fold_data[[i]] <- meta_species[fold_indices, ]
  } 
  
  metric_rsquared <- function(actual, predicted) {
    ss_total <- sum((actual - mean(actual))^2)
    ss_residual <- sum((actual - predicted)^2)
    r_squared <- 1 - (ss_residual / ss_total)
    return(r_squared)
  }
  
  for (fold_idx in 1:num_folds) {
    train_data <- do.call(rbind, fold_data[-fold_idx])
    train_data <- train_data %>% select(ba, all_of(common_species))
    test_data <- fold_data[[fold_idx]]
    test_data <- test_data %>% select(ba, all_of(common_species))
    
    num_trees <- 150
    (rf_formula <- as.formula(paste0(ba,"~.")))
    rf_model <- randomForest(rf_formula,data = train_data,ntree=num_trees)
    predictions <- predict(rf_model, newdata = test_data)
    actual_values <- test_data[,ba]
    c.res <- bind_rows(c.res,tibble(
      actual_values = actual_values,
      predictions = predictions
    ))
  } 
  rho <- cor(c.res$actual_values,c.res$predictions,method = "spearman")
  rsq <- metric_rsquared(c.res$actual_values,c.res$predictions)
  num_bootstraps <- 1000
  boot_rsq <- numeric(num_bootstraps)
  set.seed(222)
  for (k in 1:num_bootstraps){
    dat_boot <- c.res[sample(x = nrow(c.res),size = nrow(c.res), replace = T),]
    boot_rsq[[k]] <- metric_rsquared(dat_boot$actual_values,dat_boot$predictions)
  }
  mean_r_squared <- mean(boot_rsq)
  sd_r_squared <- sd(boot_rsq)
  lower_ci <- mean_r_squared - qnorm(0.975) * (sd_r_squared / sqrt(num_bootstraps))  
  upper_ci <- mean_r_squared + qnorm(0.975) * (sd_r_squared / sqrt(num_bootstraps)) 
  
  ba_r2 <- data.frame(
    BA = ba, 
    R2 = rsq,
    Mean_R2 = mean_r_squared, 
    SD_R2 = sd_r_squared,
    Lower_CI = lower_ci, 
    Upper_CI = upper_ci
  )
  print(ba_r2) 
  return(ba_r2) 
}

meta_species <- MicroN_meta_species %>% filter(StudyID == "MicroN_diverticulitis")
diverticulitis_columns <- rownames(meta_species_diverticulitis)
columns_to_keep <- union(diverticulitis_columns, "StudyID")
meta_species <- meta_species[, columns_to_keep, drop = FALSE]
common_species<- grep("^s__", names(meta_species), value = TRUE)
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_logz")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_logz")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_logz") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_logz") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_logz") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_logz") 
LCA_r2 <- RFfold(ba = "LCA_logz") 
CDCA_r2 <- RFfold(ba = "CDCA_logz") 
DCA_r2 <- RFfold(ba = "DCA_logz") 
UDCA_r2 <- RFfold(ba = "UDCA_logz") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_logz") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_logz") 
CA_r2 <- RFfold(ba = "CA_logz") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_logz") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_logz") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_logz") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_logz") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_logz") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_logz") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_logz") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_logz") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_logz") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_logz") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_logz") 
r2_species_diverticulitis <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    
  CA_r2,              Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
r2_species_diverticulitis$StudyID <- "MicroN_diverticulitis"
r2_species_diverticulitis$BA <- gsub("_logz", "", r2_species_diverticulitis$BA)
r2_species_diverticulitis$BA[r2_species_diverticulitis$BA == "Keto_DCA"] <- "X7_Keto_DCA"
r2_species_diverticulitis$SampleSize <- 219
write.table(r2_species_diverticulitis, file = "./data_generated/RF_r2_of_ba_from_species_diverticulitis.tsv", row.names = FALSE, sep = "\t")
r2_species_diverticulitis <- read.delim("./data_generated/RF_r2_of_ba_from_species_diverticulitis.tsv")

meta_species <- MicroN_meta_species %>% filter(StudyID == "MicroN_BtB")
BtB_columns <- rownames(meta_species_BtB)
columns_to_keep <- union(BtB_columns, "StudyID")
meta_species <- meta_species[, columns_to_keep, drop = FALSE]
common_species<- grep("^s__", names(meta_species), value = TRUE)
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_logz")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_logz")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_logz") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_logz") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_logz") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_logz") 
LCA_r2 <- RFfold(ba = "LCA_logz") 
CDCA_r2 <- RFfold(ba = "CDCA_logz") 
DCA_r2 <- RFfold(ba = "DCA_logz") 
UDCA_r2 <- RFfold(ba = "UDCA_logz") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_logz") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_logz") 
CA_r2 <- RFfold(ba = "CA_logz") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_logz") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_logz") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_logz") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_logz") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_logz") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_logz") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_logz") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_logz") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_logz") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_logz") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_logz") 
r2_species_BtB <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    
  CA_r2,              Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
r2_species_BtB$StudyID <- "MicroN_BtB"
r2_species_BtB$BA <- gsub("_logz", "", r2_species_BtB$BA)
r2_species_BtB$BA[r2_species_BtB$BA == "Keto_DCA"] <- "X7_Keto_DCA"
r2_species_BtB$SampleSize <- 814
write.table(r2_species_BtB, file = "./data_generated/RF_r2_of_ba_from_species_BtB.tsv", row.names = FALSE, sep = "\t")
r2_species_BtB <- read.delim("./data_generated/RF_r2_of_ba_from_species_BtB.tsv")

meta_species <- MicroN_meta_species %>% filter(StudyID == "MicroN_prescient")
prescient_columns <- rownames(meta_species_prescient)
columns_to_keep <- union(prescient_columns, "StudyID")
meta_species <- meta_species[, columns_to_keep, drop = FALSE]
common_species<- grep("^s__", names(meta_species), value = TRUE)
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_logz")   
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_logz") 
LCA_r2 <- RFfold(ba = "LCA_logz") 
CDCA_r2 <- RFfold(ba = "CDCA_logz") 
DCA_r2 <- RFfold(ba = "DCA_logz") 
UDCA_r2 <- RFfold(ba = "UDCA_logz") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_logz") 
CA_r2 <- RFfold(ba = "CA_logz") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_logz") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_logz") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_logz") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_logz") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_logz") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_logz") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_logz") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_logz") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_logz") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_logz") 
r2_species_prescient <- rbind(  
  Isoallo_LCA_r2, Dehydro_LCA_r2, LCA_r2,      CDCA_r2,      DCA_r2,             
  UDCA_r2,        Keto_DCA_r2,    CA_r2,       Glyco_LCA_r2, Glyco_CDCA_r2,   
  Glyco_DCA_r2,   Glyco_UDCA_r2,  Glyco_CA_r2, Tauro_LCA_r2, Tauro_CDCA_r2,   
  Tauro_DCA_r2,   Tauro_UDCA_r2,  Tauro_CA_r2 )
r2_species_prescient$StudyID <- "MicroN_prescient"
r2_species_prescient$BA <- gsub("_logz", "", r2_species_prescient$BA)
r2_species_prescient$BA[r2_species_prescient$BA == "Keto_DCA"] <- "X7_Keto_DCA"
r2_species_prescient$SampleSize <- 400
write.table(r2_species_prescient, file = "./data_generated/RF_r2_of_ba_from_species_prescient.tsv", row.names = FALSE, sep = "\t")
r2_species_prescient <- read.delim("./data_generated/RF_r2_of_ba_from_species_prescient.tsv")

r2_all <- rbind(r2_species_diverticulitis, r2_species_BtB, r2_species_prescient)
write.table(r2_all, file = "./data_generated/RF_r2_of_ba_from_species_MicroN_3studies.tsv", row.names = FALSE, sep = "\t")
r2_all <- read.delim("./data_generated/RF_r2_of_ba_from_species_MicroN_3studies.tsv")
r2_all[r2_all$StudyID == "MicroN_diverticulitis", "BA"]
r2_all[r2_all$StudyID == "MicroN_BtB", "BA"]
r2_all[r2_all$StudyID == "MicroN_prescient", "BA"]

all_mets <- r2_all[r2_all$StudyID == "MicroN_diverticulitis", "BA"]
R2_meta <- c()
for(i in all_mets){
  r2_spe_tmp <- filter(r2_all,BA == i)
  meta_r2 <- metagen(TE=r2_spe_tmp$Mean_R2,seTE = r2_spe_tmp$SD_R2,
                     method.tau = "PM",fixed = TRUE)
  R2_meta <- rbind(R2_meta,
                       c(i,meta_r2$TE.fixed,
                           meta_r2$lower.fixed,
                           meta_r2$upper.fixed,
                           meta_r2$pval.fixed))
}
R2_meta <- as.data.frame(R2_meta)
colnames(R2_meta) <- c("BA","Mean_R2","Lower_CI","Upper_CI","R2_Pval")
R2_meta <- R2_meta %>% mutate_at(vars("Mean_R2","Lower_CI","Upper_CI","R2_Pval"), as.numeric)
R2_meta$Mean_R2  <- R2_meta$Mean_R2*100
R2_meta$Lower_CI <- R2_meta$Lower_CI*100
R2_meta$Upper_CI <- R2_meta$Upper_CI*100
write.table(R2_meta, file = "./data_generated/RF_r2_of_ba_from_species_MicroN_3studies.tsv", row.names = FALSE, sep = "\t")
