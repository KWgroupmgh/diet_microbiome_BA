
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(MMUPHin)
library(magrittr)
library(tibble)
library(vegan, quietly = TRUE)
library(dplyr)
library(caret)
library(ranger)
library(purrr)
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
  species_importance_list <- list()
  
  for (i in 1:num_folds) {
    fold_indices <- folds[[i]]
    fold_data[[i]] <- meta_species[fold_indices, ]
  } 
  
  for (fold_idx in 1:num_folds) {
    train_data <- do.call(rbind, fold_data[-fold_idx])
    train_data <- train_data %>% select(ba, all_of(common_species))
    test_data <- fold_data[[fold_idx]]
    test_data <- test_data %>% select(ba, all_of(common_species))
    
    num_trees <- 150
    rf_formula <- as.formula(paste0(ba,"~."))
    rf_model <- randomForest(rf_formula,data = train_data,ntree=num_trees)
    predictions <- predict(rf_model, newdata = test_data)
    actual_values <- test_data[,ba]
    c.res <- bind_rows(c.res,tibble(actual_values = actual_values, predictions = predictions))
    species_importance_list[[fold_idx]] <- data.frame(Variable = rownames(rf_model$importance), Importance = rf_model$importance)
  } 
  combined_ranks <- species_importance_list %>% reduce(full_join, by = "Variable") %>% column_to_rownames("Variable")
  colnames(combined_ranks) <- paste0("importance_fold", 1:num_folds)
  combined_ranks$importance_mean <- rowMeans(combined_ranks[, paste0("importance_fold", 1:num_folds)], na.rm = TRUE)
  combined_ranks$species <- rownames(combined_ranks)
  combined_ranks$BA <- ba
  species_importance <- as.data.frame(combined_ranks)
  return(species_importance) 
}

RFfold <- function(ba) {
  set.seed(123)
  num_folds <- 5
  folds <- createFolds(meta_species[[ba]], k = num_folds, list = TRUE)
  
  fold_data <- vector("list", length = num_folds)
  c.res <- tibble(actual_values = numeric(), predictions = numeric())
  species_importance_list <- list()
  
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
    rf_formula <- as.formula(paste0(ba, "~ ."))
    
    rf_model <- randomForest(rf_formula, data = train_data, ntree = num_trees)
    predictions <- predict(rf_model, newdata = test_data)
    actual_values <- test_data[, ba]
    
    c.res <- bind_rows(c.res, tibble(actual_values = actual_values, predictions = predictions))
    
    baseline_r2 <- metric_rsquared(actual_values, predictions)
    
    perm_importance <- numeric(length = length(common_species))
    names(perm_importance) <- common_species
    
    for (feature in common_species) {
      permuted_data <- test_data
      permuted_data[[feature]] <- sample(permuted_data[[feature]])
      perm_predictions <- predict(rf_model, newdata = permuted_data)
      perm_r2 <- metric_rsquared(actual_values, perm_predictions)
      perm_importance[feature] <- baseline_r2 - perm_r2
    }
    species_importance_list[[fold_idx]] <- data.frame(Variable = names(perm_importance), Importance = perm_importance)
  }
  combined_ranks <- species_importance_list %>%
    reduce(full_join, by = "Variable") %>%
    column_to_rownames("Variable")
  colnames(combined_ranks) <- paste0("importance_fold", 1:num_folds)
  combined_ranks$importance_mean <- rowMeans(combined_ranks[, paste0("importance_fold", 1:num_folds)], na.rm = TRUE)
  combined_ranks$species <- rownames(combined_ranks)
  combined_ranks$BA <- ba
  species_importance <- as.data.frame(combined_ranks)
  return(species_importance)
}
RFfold<- function(ba, formu){
  set.seed(123)
  num_folds <- 5
  folds <- createFolds(meta_species[[ba]], k = num_folds, list = TRUE) 
  fold_data <- vector("list", length = num_folds)
  for (i in 1:num_folds) {
    fold_indices <- folds[[i]]
    fold_data[[i]] <- meta_species[fold_indices, ]
  } 
  par(mfrow = c(4, 3))  
  par(mar = c(4, 4, 2, 1))
  hist(meta_species[[ba]], main = "Whole Dataset", xlab = ba) # Plot the histograms
  for (fold in 1:5) {
    hist(fold_data[[fold]][[ba]], main = paste("Fold", fold), xlab = ba)
  }
  
  par(mfrow = c(1, 1))
  rsquare_results_s <- numeric(num_folds)
  rmse_results_s <- numeric(5)
  var_importance_list_s <- list()
  test_data_ori_pre <- list()
  
  for (fold_idx in 1:num_folds) {
    test_data <- fold_data[[fold_idx]]
    train_data <- do.call(rbind, fold_data[-fold_idx])
    train_data <- train_data %>% select(ba, all_of(common_species))
    test_data <- test_data %>% select(ba, all_of(common_species))
    
    mtry_grid <- expand.grid(mtry = ((ncol(train_data) - 1) / 3),
                             splitrule = c("variance", "extratrees"),
                             min.node.size = c(20, 30))
    set.seed(42)
    fitControl <- trainControl(method = "repeatedcv", number = 5, repeats = 5)
    train_data<-train_data[complete.cases(train_data),]
    
    formu <- as.formula(paste0(ba,"~."))
    rfFit <- train(formu, data = train_data, method = "ranger",
                   trControl = fitControl, importance = "permutation",
                   tuneGrid = mtry_grid,
                   metric = "Rsquared" )
    print(rfFit)
    
    test_eval <- postResample(predict(rfFit, newdata = test_data), test_data[[ba]])
    rsquare_results_s[fold_idx] <- test_eval[2]
    
    var_imp <- varImp(rfFit)
    var_importance_list_s[[fold_idx]] <- data.frame(Variable = rownames(var_imp$importance), Importance = var_imp$importance)
  }
  
  test_list <- var_importance_list_s
  combined_ranks <- test_list %>% reduce(full_join, by = "Variable")
  rownames(combined_ranks) <- combined_ranks$Variable
  combined_ranks <- subset(combined_ranks,select=-c(Variable))
  colnames(combined_ranks)[colnames(combined_ranks) == "Overall"] <- "importance_fold1"
  colnames(combined_ranks)[colnames(combined_ranks) == "Overall.x"] <- "importance_fold2"
  colnames(combined_ranks)[colnames(combined_ranks) == "Overall.y"] <- "importance_fold3"
  colnames(combined_ranks)[colnames(combined_ranks) == "Overall.x.x"] <- "importance_fold4"
  colnames(combined_ranks)[colnames(combined_ranks) == "Overall.y.y"] <- "importance_fold5"
  combined_ranks$importance_mean <- rowMeans(combined_ranks[, paste0("importance_fold", 1:num_folds)], na.rm = TRUE)
  combined_ranks$species <- rownames(combined_ranks)
  combined_ranks$BA <- ba
  species_importance <- as.data.frame(combined_ranks)
  
  print(species_importance) 
  return(species_importance) 
}

meta_species <- MicroN_meta_species %>% filter(StudyID == "MicroN_diverticulitis")
diverticulitis_columns <- rownames(meta_species_diverticulitis)
columns_to_keep <- union(diverticulitis_columns, "StudyID")
meta_species <- meta_species[, columns_to_keep, drop = FALSE]
common_species<- grep("^s__", names(meta_species), value = TRUE)
Iso_LCA_imp <- RFfold(ba = "Iso_LCA_logz")
Isoallo_LCA_imp <- RFfold(ba = "Isoallo_LCA_logz")   
Leuco_CA_imp <- RFfold(ba = "Leuco_CA_logz") 
Phenylalano_CA_imp <- RFfold(ba = "Phenylalano_CA_logz") 
Tyroso_CA_imp <- RFfold(ba = "Tyroso_CA_logz") 
Dehydro_LCA_imp <- RFfold(ba = "Dehydro_LCA_logz") 
LCA_imp <- RFfold(ba = "LCA_logz") 
CDCA_imp <- RFfold(ba = "CDCA_logz") 
DCA_imp <- RFfold(ba = "DCA_logz") 
UDCA_imp <- RFfold(ba = "UDCA_logz") 
Keto_DCA_imp <- RFfold(ba = "Keto_DCA_logz") 
alpha_MCA_imp <- RFfold(ba = "alpha_MCA_logz") 
beta_MCA_imp <- RFfold(ba = "beta_MCA_logz") 
CA_imp <- RFfold(ba = "CA_logz") 
Glyco_LCA_imp <- RFfold(ba = "Glyco_LCA_logz") 
Glyco_CDCA_imp <- RFfold(ba = "Glyco_CDCA_logz") 
Glyco_DCA_imp <- RFfold(ba = "Glyco_DCA_logz") 
Glyco_UDCA_imp <- RFfold(ba = "Glyco_UDCA_logz") 
Glyco_CA_imp <- RFfold(ba = "Glyco_CA_logz") 
Tauro_LCA_imp <- RFfold(ba = "Tauro_LCA_logz") 
Tauro_CDCA_imp <- RFfold(ba = "Tauro_CDCA_logz") 
Tauro_DCA_imp <- RFfold(ba = "Tauro_DCA_logz") 
Tauro_UDCA_imp <- RFfold(ba = "Tauro_UDCA_logz") 
Tauro_MCA_imp <- RFfold(ba = "Tauro_MCA_logz") 
Tauro_CA_imp <- RFfold(ba = "Tauro_CA_logz") 
imp_species_diverticulitis <- rbind(  
  Iso_LCA_imp,      Isoallo_LCA_imp,  Leuco_CA_imp,    Phenylalano_CA_imp,  Tyroso_CA_imp, 
  Dehydro_LCA_imp,  LCA_imp,          CDCA_imp,        DCA_imp,             UDCA_imp, 
  Keto_DCA_imp,     alpha_MCA_imp,    
  beta_MCA_imp,    
  CA_imp,              Glyco_LCA_imp, 
  Glyco_CDCA_imp,   Glyco_DCA_imp,    Glyco_UDCA_imp,  Glyco_CA_imp,        Tauro_LCA_imp, 
  Tauro_CDCA_imp,   Tauro_DCA_imp,    Tauro_UDCA_imp,  Tauro_MCA_imp,       Tauro_CA_imp )
imp_species_diverticulitis$StudyID <- "MicroN_diverticulitis"
imp_species_diverticulitis$BA <- gsub("_logz", "", imp_species_diverticulitis$BA)
imp_species_diverticulitis$BA[imp_species_diverticulitis$BA == "Keto_DCA"] <- "7_Keto_DCA"
write.table(imp_species_diverticulitis, file = "./data_generated/RF_imp_for_ba_of_species_diverticulitis.tsv", row.names = FALSE, sep = "\t")
imp_species_diverticulitis <- read.delim("./data_generated/RF_imp_for_ba_of_species_diverticulitis.tsv")

meta_species <- MicroN_meta_species %>% filter(StudyID == "MicroN_BtB")
BtB_columns <- rownames(meta_species_BtB)
columns_to_keep <- union(BtB_columns, "StudyID")
meta_species <- meta_species[, columns_to_keep, drop = FALSE]
common_species<- grep("^s__", names(meta_species), value = TRUE)
Iso_LCA_imp <- RFfold(ba = "Iso_LCA_logz")
Isoallo_LCA_imp <- RFfold(ba = "Isoallo_LCA_logz")   
Leuco_CA_imp <- RFfold(ba = "Leuco_CA_logz") 
Phenylalano_CA_imp <- RFfold(ba = "Phenylalano_CA_logz") 
Tyroso_CA_imp <- RFfold(ba = "Tyroso_CA_logz") 
Dehydro_LCA_imp <- RFfold(ba = "Dehydro_LCA_logz") 
LCA_imp <- RFfold(ba = "LCA_logz") 
CDCA_imp <- RFfold(ba = "CDCA_logz") 
DCA_imp <- RFfold(ba = "DCA_logz") 
UDCA_imp <- RFfold(ba = "UDCA_logz") 
Keto_DCA_imp <- RFfold(ba = "Keto_DCA_logz") 
alpha_MCA_imp <- RFfold(ba = "alpha_MCA_logz") 
beta_MCA_imp <- RFfold(ba = "beta_MCA_logz") 
CA_imp <- RFfold(ba = "CA_logz") 
Glyco_LCA_imp <- RFfold(ba = "Glyco_LCA_logz") 
Glyco_CDCA_imp <- RFfold(ba = "Glyco_CDCA_logz") 
Glyco_DCA_imp <- RFfold(ba = "Glyco_DCA_logz") 
Glyco_UDCA_imp <- RFfold(ba = "Glyco_UDCA_logz") 
Glyco_CA_imp <- RFfold(ba = "Glyco_CA_logz") 
Tauro_LCA_imp <- RFfold(ba = "Tauro_LCA_logz") 
Tauro_CDCA_imp <- RFfold(ba = "Tauro_CDCA_logz") 
Tauro_DCA_imp <- RFfold(ba = "Tauro_DCA_logz") 
Tauro_UDCA_imp <- RFfold(ba = "Tauro_UDCA_logz") 
Tauro_MCA_imp <- RFfold(ba = "Tauro_MCA_logz") 
Tauro_CA_imp <- RFfold(ba = "Tauro_CA_logz") 
imp_species_BtB <- rbind(  
  Iso_LCA_imp,      Isoallo_LCA_imp,  Leuco_CA_imp,    Phenylalano_CA_imp,  Tyroso_CA_imp, 
  Dehydro_LCA_imp,  LCA_imp,          CDCA_imp,        DCA_imp,             UDCA_imp, 
  Keto_DCA_imp,     alpha_MCA_imp,    
  CA_imp,              Glyco_LCA_imp, 
  Glyco_CDCA_imp,   Glyco_DCA_imp,    Glyco_UDCA_imp,  Glyco_CA_imp,        Tauro_LCA_imp, 
  Tauro_CDCA_imp,   Tauro_DCA_imp,    Tauro_UDCA_imp,  Tauro_MCA_imp,       Tauro_CA_imp )
imp_species_BtB$StudyID <- "MicroN_BtB"
imp_species_BtB$BA <- gsub("_logz", "", imp_species_BtB$BA)
imp_species_BtB$BA[imp_species_BtB$BA == "Keto_DCA"] <- "7_Keto_DCA"
write.table(imp_species_BtB, file = "./data_generated/RF_imp_for_ba_of_species_BtB.tsv", row.names = TRUE, sep = "\t")
imp_species_BtB <- read.delim("./data_generated/RF_imp_for_ba_of_species_BtB.tsv")

meta_species <- MicroN_meta_species %>% filter(StudyID == "MicroN_prescient")
prescient_columns <- rownames(meta_species_prescient)
columns_to_keep <- union(prescient_columns, "StudyID")
meta_species <- meta_species[, columns_to_keep, drop = FALSE]
common_species<- grep("^s__", names(meta_species), value = TRUE)
Isoallo_LCA_imp <- RFfold(ba = "Isoallo_LCA_logz")   
Dehydro_LCA_imp <- RFfold(ba = "Dehydro_LCA_logz") 
LCA_imp <- RFfold(ba = "LCA_logz") 
CDCA_imp <- RFfold(ba = "CDCA_logz") 
DCA_imp <- RFfold(ba = "DCA_logz") 
UDCA_imp <- RFfold(ba = "UDCA_logz") 
Keto_DCA_imp <- RFfold(ba = "Keto_DCA_logz") 
CA_imp <- RFfold(ba = "CA_logz") 
Glyco_LCA_imp <- RFfold(ba = "Glyco_LCA_logz") 
Glyco_CDCA_imp <- RFfold(ba = "Glyco_CDCA_logz") 
Glyco_DCA_imp <- RFfold(ba = "Glyco_DCA_logz") 
Glyco_UDCA_imp <- RFfold(ba = "Glyco_UDCA_logz") 
Glyco_CA_imp <- RFfold(ba = "Glyco_CA_logz") 
Tauro_LCA_imp <- RFfold(ba = "Tauro_LCA_logz") 
Tauro_CDCA_imp <- RFfold(ba = "Tauro_CDCA_logz") 
Tauro_DCA_imp <- RFfold(ba = "Tauro_DCA_logz") 
Tauro_UDCA_imp <- RFfold(ba = "Tauro_UDCA_logz") 
Tauro_CA_imp <- RFfold(ba = "Tauro_CA_logz") 
imp_species_prescient <- rbind(  
  Isoallo_LCA_imp, Dehydro_LCA_imp, LCA_imp,      CDCA_imp,      DCA_imp,             
  UDCA_imp,        Keto_DCA_imp,    CA_imp,       Glyco_LCA_imp, Glyco_CDCA_imp,   
  Glyco_DCA_imp,   Glyco_UDCA_imp,  Glyco_CA_imp, Tauro_LCA_imp, Tauro_CDCA_imp,   
  Tauro_DCA_imp,   Tauro_UDCA_imp,  Tauro_CA_imp )
imp_species_prescient$StudyID <- "MicroN_prescient"
imp_species_prescient$BA <- gsub("_logz", "", imp_species_prescient$BA)
imp_species_prescient$BA[imp_species_prescient$BA == "Keto_DCA"] <- "7_Keto_DCA"
write.table(imp_species_prescient, file = "./data_generated/RF_imp_for_ba_of_species_prescient.tsv", row.names = TRUE, sep = "\t")
imp_species_prescient <- read.delim("./data_generated/RF_imp_for_ba_of_species_prescient.tsv")
