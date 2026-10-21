
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(dplyr)
library(caret)
library(ranger)
library(purrr)
library(magrittr)
library(tibble)
library(vegan, quietly = TRUE)
library(randomForest)

RFfold<- function(ba){
  set.seed(123)
  num_folds <- 5
  folds <- createFolds(meta_species[[ba]], k = num_folds, list = TRUE) 
  fold_data <- vector("list", length = num_folds)
  rsquare_results_s <- numeric(num_folds)
  rmse_results_s <- numeric(5)
  var_importance_list_s <- list()
  test_data_ori_pre <- list()
  
  for (i in 1:num_folds) {
    fold_indices <- folds[[i]]
    fold_data[[i]] <- meta_species[fold_indices, ]
  } 
  
  for (fold_idx in 1:num_folds) {
    train_data <- do.call(rbind, fold_data[-fold_idx])
    train_data <- train_data %>% select(ba, all_of(common_species))
    test_data <- fold_data[[fold_idx]]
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
  }
  
  mean_r2 <- mean(rsquare_results_s) 
  sd_r2 <- sd(rsquare_results_s) 
  n <- length(rsquare_results_s)
  se_r2 <- sd_r2 / sqrt(n)
  
  ba_r2 <- data.frame(
    "BA" = ba, 
    "R2_mean" = mean_r2, 
    "R2_se" = se_r2 
  ) 
  
  rownames(ba_r2) <- NULL 
  print(ba_r2) 
  return(ba_r2) 
}

########################
### 1 Diverticulitis ###
########################

meta_species_diverticulitis <- read.delim("./data_generated/meta_ba_species.tsv")
common_species <- subset(meta_species_diverticulitis, 
                                       select=c(promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                                marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                                coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                                legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                                sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                                sweets,   condim,   olv,      ooil,    garl,    onio))

common_species <- subset(meta_species_diverticulitis, 
                         select=c(promeat19c,
                                  redmeat19c,
                                  orgmeat19c,
                                  fish19c,
                                  poult19c,
                                  eggs19c,
                                  butter19c,
                                  marg19c,
                                  lowdai19c,
                                  highdai19c,
                                  wine19c,
                                  liquor19c,
                                  beer19c,
                                  tea19c,
                                  coffee19c,
                                  fruit19c,
                                  fruju19c,
                                  cruveg19c,
                                  yelveg19c,
                                  tomato19c,
                                  leafveg19c,
                                  legume19c,
                                  othveg19c,
                                  potato19c,
                                  french19c,
                                  wholeg19c,
                                  refing19c,
                                  pizza19c,
                                  sugdrk19c,
                                  lowdrk19c,
                                  snack19c,
                                  nuts19c,
                                  mayo19c,
                                  dress19c,
                                  crmsoup19c,
                                  sweets19c,
                                  condim19c,
                                  olv19c,
                                  ooil19c,
                                  garl19c,
                                  onio19c))
common_species <- colnames(common_species)

meta_pwy_diverticulitis <-  read.delim("./data_generated/meta_ba_pwy_unstra.tsv")
meta_pwy_diverticulitis <- subset(meta_pwy_diverticulitis, select=c(id, p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
diverticulitis_data <- inner_join(meta_species_diverticulitis, meta_pwy_diverticulitis, by="id")
diverticulitis_data$s__Methanobrevibacter_smithii_2c <- with(diverticulitis_data, ifelse(s__Methanobrevibacter_smithii> 0, 1, 0))
diverticulitis_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c <- with(diverticulitis_data, ifelse(p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2> 0, 1, 0))

###############################
### 1.0 Diverticulitis: Among all participants ###
###############################
meta_species <- diverticulitis_data
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log") 
r2_food_all <- rbind(  
                  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
                  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
                  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
                  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
                  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_all)[colnames(r2_food_all) == "R2_mean"] <- "R2_mean_all"
colnames(r2_food_all)[colnames(r2_food_all) == "R2_se"]   <- "R2_se_all"

######################################
### 1.1 Diverticulitis: Among carriers of M. smithii ###
######################################
meta_species_msmi_high <- diverticulitis_data[diverticulitis_data$s__Methanobrevibacter_smithii_2c == 1, ]
meta_species <- meta_species_msmi_high
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log") 
r2_food_msmi_high <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_msmi_high)[colnames(r2_food_msmi_high) == "R2_mean"] <- "R2_mean_msmi_high"
colnames(r2_food_msmi_high)[colnames(r2_food_msmi_high) == "R2_se"]   <- "R2_se_msmi_high"

##########################################
### 1.2 Diverticulitis: Among non-carriers of M. smithii ###
##########################################
meta_species_msmi_low <- diverticulitis_data[diverticulitis_data$s__Methanobrevibacter_smithii_2c == 0, ]
meta_species <- meta_species_msmi_low
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log") 
r2_food_msmi_low <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_msmi_low)[colnames(r2_food_msmi_low) == "R2_mean"] <- "R2_mean_msmi_low"
colnames(r2_food_msmi_low)[colnames(r2_food_msmi_low) == "R2_se"]   <- "R2_se_msmi_low"

##########################################
### 1.3 Diverticulitis: Among carriers of methanogenesis ###
##########################################
meta_species_metha_high <- diverticulitis_data[diverticulitis_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c == 1, ]
meta_species <- meta_species_metha_high
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log") 
r2_food_metha_high <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_metha_high)[colnames(r2_food_metha_high) == "R2_mean"] <- "R2_mean_metha_high"
colnames(r2_food_metha_high)[colnames(r2_food_metha_high) == "R2_se"]   <- "R2_se_metha_high"

##############################################
### 1.4 Diverticulitis: Among non-carriers of methanogenesis ###
##############################################
meta_species_metha_low <- diverticulitis_data[diverticulitis_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c == 0, ]
meta_species <- meta_species_metha_low
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log")  
r2_food_metha_low <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_metha_low)[colnames(r2_food_metha_low) == "R2_mean"] <- "R2_mean_metha_low"
colnames(r2_food_metha_low)[colnames(r2_food_metha_low) == "R2_se"]   <- "R2_se_metha_low"
data_list <- list(r2_food_all, r2_food_msmi_high, r2_food_msmi_low, r2_food_metha_high, r2_food_metha_low)
r2_food_diverticulitis <- Reduce(function(x, y) merge(x, y, by = "BA"), data_list)
r2_food_diverticulitis$StudyID <- "diverticulitis"
View(r2_food_diverticulitis)
write.table(r2_food_diverticulitis, file = "./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_diverticulitis.tsv", row.names = FALSE, sep = "\t")
r2_food_diverticulitis <- read.delim("./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_diverticulitis.tsv")
r2_food_diverticulitis$R2_mean_metha_change <- r2_food_diverticulitis$R2_mean_metha_high - r2_food_diverticulitis$R2_mean_metha_low

########################
### 2 BtB ###
########################
meta_species_BtB <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
meta_species_BtB <- subset(meta_species_BtB, caco == 0)
common_species <- subset(meta_species_BtB, 
                         select=c(promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                  marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                  coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                  legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                  sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                  sweets,   condim,   olv,      ooil,    garl,    onio))

common_species <- subset(meta_species_BtB, 
                         select=c(promeat19c,
                                  redmeat19c,
                                  orgmeat19c,
                                  fish19c,
                                  poult19c,
                                  eggs19c,
                                  butter19c,
                                  marg19c,
                                  lowdai19c,
                                  highdai19c,
                                  wine19c,
                                  liquor19c,
                                  beer19c,
                                  tea19c,
                                  coffee19c,
                                  fruit19c,
                                  fruju19c,
                                  cruveg19c,
                                  yelveg19c,
                                  tomato19c,
                                  leafveg19c,
                                  legume19c,
                                  othveg19c,
                                  potato19c,
                                  french19c,
                                  wholeg19c,
                                  refing19c,
                                  pizza19c,
                                  sugdrk19c,
                                  lowdrk19c,
                                  snack19c,
                                  nuts19c,
                                  mayo19c,
                                  dress19c,
                                  crmsoup19c,
                                  sweets19c,
                                  condim19c,
                                  olv19c,
                                  ooil19c,
                                  garl19c,
                                  onio19c))
common_species <- colnames(common_species)
meta_pwy_BtB <-  read.delim("./data_generated/meta_ba_pwy_unstra_BtB.tsv")
meta_pwy_BtB <- subset(meta_pwy_BtB, select=c(id, p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
BtB_data <- inner_join(meta_species_BtB, meta_pwy_BtB, by="id")
BtB_data$s__Methanobrevibacter_smithii_2c <- with(BtB_data, ifelse(s__Methanobrevibacter_smithii> 0, 1, 0))
BtB_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c <- with(BtB_data, ifelse(p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2> 0, 1, 0))

###############################
### 2.0 BtB: Among all participants ###
###############################
meta_species <- BtB_data
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log") 
r2_food_all <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_all)[colnames(r2_food_all) == "R2_mean"] <- "R2_mean_all"
colnames(r2_food_all)[colnames(r2_food_all) == "R2_se"]   <- "R2_se_all"

######################################
### 2.1 BtB: Among carriers of M. smithii ###
######################################
meta_species_msmi_high <- BtB_data[BtB_data$s__Methanobrevibacter_smithii_2c == 1, ]
meta_species <- meta_species_msmi_high
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log") 
r2_food_msmi_high <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_msmi_high)[colnames(r2_food_msmi_high) == "R2_mean"] <- "R2_mean_msmi_high"
colnames(r2_food_msmi_high)[colnames(r2_food_msmi_high) == "R2_se"]   <- "R2_se_msmi_high"

##########################################
### 2.2 BtB: Among non-carriers of M. smithii ###
##########################################
meta_species_msmi_low <- BtB_data[BtB_data$s__Methanobrevibacter_smithii_2c == 0, ]
meta_species <- meta_species_msmi_low
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log") 
r2_food_msmi_low <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_msmi_low)[colnames(r2_food_msmi_low) == "R2_mean"] <- "R2_mean_msmi_low"
colnames(r2_food_msmi_low)[colnames(r2_food_msmi_low) == "R2_se"]   <- "R2_se_msmi_low"

##########################################
### 2.3 BtB: Among carriers of methanogenesis ###
##########################################
meta_species_metha_high <- BtB_data[BtB_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c == 1, ]
meta_species <- meta_species_metha_high
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log") 
r2_food_metha_high <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_metha_high)[colnames(r2_food_metha_high) == "R2_mean"] <- "R2_mean_metha_high"
colnames(r2_food_metha_high)[colnames(r2_food_metha_high) == "R2_se"]   <- "R2_se_metha_high"

##############################################
### 2.4 BtB: Among non-carriers of methanogenesis ###
##############################################
meta_species_metha_low <- BtB_data[BtB_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c == 0, ]
meta_species <- meta_species_metha_low
Iso_LCA_r2 <- RFfold(ba = "Iso_LCA_log")
Isoallo_LCA_r2 <- RFfold(ba = "Isoallo_LCA_log")   
Leuco_CA_r2 <- RFfold(ba = "Leuco_CA_log") 
Phenylalano_CA_r2 <- RFfold(ba = "Phenylalano_CA_log") 
Tyroso_CA_r2 <- RFfold(ba = "Tyroso_CA_log") 
Dehydro_LCA_r2 <- RFfold(ba = "Dehydro_LCA_log") 
LCA_r2 <- RFfold(ba = "LCA_log") 
CDCA_r2 <- RFfold(ba = "CDCA_log") 
DCA_r2 <- RFfold(ba = "DCA_log") 
UDCA_r2 <- RFfold(ba = "UDCA_log") 
Keto_DCA_r2 <- RFfold(ba = "Keto_DCA_log") 
alpha_MCA_r2 <- RFfold(ba = "alpha_MCA_log") 
CA_r2 <- RFfold(ba = "CA_log") 
Glyco_LCA_r2 <- RFfold(ba = "Glyco_LCA_log") 
Glyco_CDCA_r2 <- RFfold(ba = "Glyco_CDCA_log") 
Glyco_DCA_r2 <- RFfold(ba = "Glyco_DCA_log") 
Glyco_UDCA_r2 <- RFfold(ba = "Glyco_UDCA_log") 
Glyco_CA_r2 <- RFfold(ba = "Glyco_CA_log") 
Tauro_LCA_r2 <- RFfold(ba = "Tauro_LCA_log") 
Tauro_CDCA_r2 <- RFfold(ba = "Tauro_CDCA_log") 
Tauro_DCA_r2 <- RFfold(ba = "Tauro_DCA_log") 
Tauro_UDCA_r2 <- RFfold(ba = "Tauro_UDCA_log") 
Tauro_MCA_r2 <- RFfold(ba = "Tauro_MCA_log") 
Tauro_CA_r2 <- RFfold(ba = "Tauro_CA_log")  
r2_food_metha_low <- rbind(  
  Iso_LCA_r2,      Isoallo_LCA_r2,  Leuco_CA_r2,    Phenylalano_CA_r2,  Tyroso_CA_r2, 
  Dehydro_LCA_r2,  LCA_r2,          CDCA_r2,        DCA_r2,             UDCA_r2, 
  Keto_DCA_r2,     alpha_MCA_r2,    CA_r2,          Glyco_LCA_r2, 
  Glyco_CDCA_r2,   Glyco_DCA_r2,    Glyco_UDCA_r2,  Glyco_CA_r2,        Tauro_LCA_r2, 
  Tauro_CDCA_r2,   Tauro_DCA_r2,    Tauro_UDCA_r2,  Tauro_MCA_r2,       Tauro_CA_r2 )
colnames(r2_food_metha_low)[colnames(r2_food_metha_low) == "R2_mean"] <- "R2_mean_metha_low"
colnames(r2_food_metha_low)[colnames(r2_food_metha_low) == "R2_se"]   <- "R2_se_metha_low"
data_list <- list(r2_food_all, r2_food_msmi_high, r2_food_msmi_low, r2_food_metha_high, r2_food_metha_low)
r2_food_BtB <- Reduce(function(x, y) merge(x, y, by = "BA"), data_list)
r2_food_BtB$StudyID <- "BtB"
write.table(r2_food_BtB, file = "./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_BtB_controls.tsv", row.names = FALSE, sep = "\t")
r2_food_BtB <- read.delim("./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_BtB_controls.tsv")
r2_food_BtB$R2_mean_metha_change <- r2_food_BtB$R2_mean_metha_high - r2_food_BtB$R2_mean_metha_low

########################
### 3 prescient ###
########################
meta_species_prescient <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
common_species <- subset(meta_species_prescient, 
                         select=c(promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                  marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                  coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                  legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                  sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                  sweets,   condim,   olv,      ooil,    garl,    onio))

common_species <- subset(meta_species_prescient, 
                         select=c(promeat19c,
                                  redmeat19c,
                                  orgmeat19c,
                                  fish19c,
                                  poult19c,
                                  eggs19c,
                                  butter19c,
                                  marg19c,
                                  lowdai19c,
                                  highdai19c,
                                  wine19c,
                                  liquor19c,
                                  beer19c,
                                  tea19c,
                                  coffee19c,
                                  fruit19c,
                                  fruju19c,
                                  cruveg19c,
                                  yelveg19c,
                                  tomato19c,
                                  leafveg19c,
                                  legume19c,
                                  othveg19c,
                                  potato19c,
                                  french19c,
                                  wholeg19c,
                                  refing19c,
                                  pizza19c,
                                  sugdrk19c,
                                  lowdrk19c,
                                  snack19c,
                                  nuts19c,
                                  mayo19c,
                                  dress19c,
                                  crmsoup19c,
                                  sweets19c,
                                  condim19c,
                                  olv19c,
                                  ooil19c,
                                  garl19c,
                                  onio19c))
common_species <- colnames(common_species)
meta_pwy_prescient <-  read.delim("./data_generated/prescient_meta_ba_pwy.tsv")
meta_pwy_prescient <- subset(meta_pwy_prescient, select=c(id, p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
prescient_data <- inner_join(meta_species_prescient, meta_pwy_prescient, by="id")
prescient_data$s__Methanobrevibacter_smithii_2c <- with(prescient_data, ifelse(s__Methanobrevibacter_smithii> 0, 1, 0))
prescient_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c <- with(prescient_data, ifelse(p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2> 0, 1, 0))

###############################
### 3.0 prescient: Among all participants ###
###############################
meta_species <- prescient_data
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
r2_food_all <- rbind(  
  Isoallo_LCA_r2, Dehydro_LCA_r2, LCA_r2,      CDCA_r2,      DCA_r2,             
  UDCA_r2,        Keto_DCA_r2,    CA_r2,       Glyco_LCA_r2, Glyco_CDCA_r2,   
  Glyco_DCA_r2,   Glyco_UDCA_r2,  Glyco_CA_r2, Tauro_LCA_r2, Tauro_CDCA_r2,   
  Tauro_DCA_r2,   Tauro_UDCA_r2,  Tauro_CA_r2 )
colnames(r2_food_all)[colnames(r2_food_all) == "R2_mean"] <- "R2_mean_all"
colnames(r2_food_all)[colnames(r2_food_all) == "R2_se"]   <- "R2_se_all"

######################################
### 3.1 prescient: Among carriers of M. smithii ###
######################################
meta_species_msmi_high <- prescient_data[prescient_data$s__Methanobrevibacter_smithii_2c == 1, ]
meta_species <- meta_species_msmi_high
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
r2_food_msmi_high <- rbind(  
  Isoallo_LCA_r2, Dehydro_LCA_r2, LCA_r2,      CDCA_r2,      DCA_r2,             
  UDCA_r2,        Keto_DCA_r2,    CA_r2,       Glyco_LCA_r2, Glyco_CDCA_r2,   
  Glyco_DCA_r2,   Glyco_UDCA_r2,  Glyco_CA_r2, Tauro_LCA_r2, Tauro_CDCA_r2,   
  Tauro_DCA_r2,   Tauro_UDCA_r2,  Tauro_CA_r2 )
colnames(r2_food_msmi_high)[colnames(r2_food_msmi_high) == "R2_mean"] <- "R2_mean_msmi_high"
colnames(r2_food_msmi_high)[colnames(r2_food_msmi_high) == "R2_se"]   <- "R2_se_msmi_high"

##########################################
### 3.2 prescient: Among non-carriers of M. smithii ###
##########################################
meta_species_msmi_low <- prescient_data[prescient_data$s__Methanobrevibacter_smithii_2c == 0, ]
meta_species <- meta_species_msmi_low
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
r2_food_msmi_low <- rbind(  
  Isoallo_LCA_r2, Dehydro_LCA_r2, LCA_r2,      CDCA_r2,      DCA_r2,             
  UDCA_r2,        Keto_DCA_r2,    CA_r2,       Glyco_LCA_r2, Glyco_CDCA_r2,   
  Glyco_DCA_r2,   Glyco_UDCA_r2,  Glyco_CA_r2, Tauro_LCA_r2, Tauro_CDCA_r2,   
  Tauro_DCA_r2,   Tauro_UDCA_r2,  Tauro_CA_r2 )
colnames(r2_food_msmi_low)[colnames(r2_food_msmi_low) == "R2_mean"] <- "R2_mean_msmi_low"
colnames(r2_food_msmi_low)[colnames(r2_food_msmi_low) == "R2_se"]   <- "R2_se_msmi_low"

##########################################
### 3.3 prescient: Among carriers of methanogenesis ###
##########################################
meta_species_metha_high <- prescient_data[prescient_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c == 1, ]
meta_species <- meta_species_metha_high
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
r2_food_metha_high <- rbind(  
  Isoallo_LCA_r2, Dehydro_LCA_r2, LCA_r2,      CDCA_r2,      DCA_r2,             
  UDCA_r2,        Keto_DCA_r2,    CA_r2,       Glyco_LCA_r2, Glyco_CDCA_r2,   
  Glyco_DCA_r2,   Glyco_UDCA_r2,  Glyco_CA_r2, Tauro_LCA_r2, Tauro_CDCA_r2,   
  Tauro_DCA_r2,   Tauro_UDCA_r2,  Tauro_CA_r2 )
colnames(r2_food_metha_high)[colnames(r2_food_metha_high) == "R2_mean"] <- "R2_mean_metha_high"
colnames(r2_food_metha_high)[colnames(r2_food_metha_high) == "R2_se"]   <- "R2_se_metha_high"

##############################################
### 3.4 prescient: Among non-carriers of methanogenesis ###
##############################################
meta_species_metha_low <- prescient_data[prescient_data$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2_2c == 0, ]
meta_species <- meta_species_metha_low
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
r2_food_metha_low <- rbind(  
  Isoallo_LCA_r2, Dehydro_LCA_r2, LCA_r2,      CDCA_r2,      DCA_r2,             
  UDCA_r2,        Keto_DCA_r2,    CA_r2,       Glyco_LCA_r2, Glyco_CDCA_r2,   
  Glyco_DCA_r2,   Glyco_UDCA_r2,  Glyco_CA_r2, Tauro_LCA_r2, Tauro_CDCA_r2,   
  Tauro_DCA_r2,   Tauro_UDCA_r2,  Tauro_CA_r2 )
colnames(r2_food_metha_low)[colnames(r2_food_metha_low) == "R2_mean"] <- "R2_mean_metha_low"
colnames(r2_food_metha_low)[colnames(r2_food_metha_low) == "R2_se"]   <- "R2_se_metha_low"
data_list <- list(r2_food_all, r2_food_msmi_high, r2_food_msmi_low, r2_food_metha_high, r2_food_metha_low)
r2_food_prescient <- Reduce(function(x, y) merge(x, y, by = "BA"), data_list)
r2_food_prescient$StudyID <- "prescient"
write.table(r2_food_prescient, file = "./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_prescient.tsv", row.names = FALSE, sep = "\t")
r2_food_prescient <- read.delim("./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_prescient.tsv")

#########################################
### meta-analysis R2 of the 3 studies ###
#########################################
r2_all <- rbind(r2_food_diverticulitis
                , r2_food_BtB
                , r2_food_prescient
                )
write.table(r2_all, file = "./data_generated/RF_r2_of_ba_from_food_MicroN_3studies.tsv", row.names = FALSE, sep = "\t")
r2_all <- read.delim("./data_generated/RF_r2_of_ba_from_food_MicroN_3studies.tsv")
r2_all[r2_all$StudyID == "diverticulitis", "BA"]
r2_all[r2_all$StudyID == "BtB", "BA"]
r2_all[r2_all$StudyID == "prescient", "BA"]
mets_24type <- r2_all[r2_all$StudyID == "diverticulitis", "BA"]

#########
## all ##
#########
R2_meta_all <- c()
for(i in mets_24type){
  r2_spe_tmp <- filter(r2_all,BA == i)
  meta_r2 <- metagen(TE=r2_spe_tmp$R2_mean_all,seTE = r2_spe_tmp$R2_se_all,
                     method.tau = "PM",fixed = TRUE)
  R2_meta_all <- rbind(R2_meta_all,
                   c(i,meta_r2$TE.fixed,
                     meta_r2$lower.fixed,
                     meta_r2$upper.fixed,
                     meta_r2$pval.fixed))
}
R2_meta_all <- as.data.frame(R2_meta_all)
head(R2_meta_all);dim(R2_meta_all) #24 5
colnames(R2_meta_all) <- c("BA","R2_mean_all","R2_lci_all","R2_uci_all","R2_pval_all")
R2_meta_all <- R2_meta_all %>% mutate_at(vars("R2_mean_all","R2_lci_all","R2_uci_all","R2_pval_all"), as.numeric)
R2_meta_all$R2_mean_all  <- R2_meta_all$R2_mean_all*100
R2_meta_all$R2_lci_all <- R2_meta_all$R2_lci_all*100
R2_meta_all$R2_uci_all <- R2_meta_all$R2_uci_all*100

#########
## msmi_high ##
#########
R2_meta_msmi_high <- c()
for(i in mets_24type){
  r2_spe_tmp <- filter(r2_all,BA == i)
  meta_r2 <- metagen(TE=r2_spe_tmp$R2_mean_msmi_high,seTE = r2_spe_tmp$R2_se_msmi_high,
                     method.tau = "PM",fixed = TRUE)
  R2_meta_msmi_high <- rbind(R2_meta_msmi_high,
                       c(i,meta_r2$TE.fixed,
                         meta_r2$lower.fixed,
                         meta_r2$upper.fixed,
                         meta_r2$pval.fixed))
}
R2_meta_msmi_high <- as.data.frame(R2_meta_msmi_high)
head(R2_meta_msmi_high);dim(R2_meta_msmi_high) #24 5
colnames(R2_meta_msmi_high) <- c("BA","R2_mean_msmi_high","R2_lci_msmi_high","R2_uci_msmi_high","R2_pval_msmi_high")
R2_meta_msmi_high <- R2_meta_msmi_high %>% mutate_at(vars("R2_mean_msmi_high","R2_lci_msmi_high","R2_uci_msmi_high","R2_pval_msmi_high"), as.numeric)
R2_meta_msmi_high$R2_mean_msmi_high  <- R2_meta_msmi_high$R2_mean_msmi_high*100
R2_meta_msmi_high$R2_lci_msmi_high <- R2_meta_msmi_high$R2_lci_msmi_high*100
R2_meta_msmi_high$R2_uci_msmi_high <- R2_meta_msmi_high$R2_uci_msmi_high*100

#########
## msmi_low ##
#########
R2_meta_msmi_low <- c()
for(i in mets_24type){
  r2_spe_tmp <- filter(r2_all,BA == i)
  meta_r2 <- metagen(TE=r2_spe_tmp$R2_mean_msmi_low,seTE = r2_spe_tmp$R2_se_msmi_low,
                     method.tau = "PM",fixed = TRUE)
  R2_meta_msmi_low <- rbind(R2_meta_msmi_low,
                             c(i,meta_r2$TE.fixed,
                               meta_r2$lower.fixed,
                               meta_r2$upper.fixed,
                               meta_r2$pval.fixed))
}
R2_meta_msmi_low <- as.data.frame(R2_meta_msmi_low)
head(R2_meta_msmi_low);dim(R2_meta_msmi_low) #24 5
colnames(R2_meta_msmi_low) <- c("BA","R2_mean_msmi_low","R2_lci_msmi_low","R2_uci_msmi_low","R2_pval_msmi_low")
R2_meta_msmi_low <- R2_meta_msmi_low %>% mutate_at(vars("R2_mean_msmi_low","R2_lci_msmi_low","R2_uci_msmi_low","R2_pval_msmi_low"), as.numeric)
R2_meta_msmi_low$R2_mean_msmi_low  <- R2_meta_msmi_low$R2_mean_msmi_low*100
R2_meta_msmi_low$R2_lci_msmi_low <- R2_meta_msmi_low$R2_lci_msmi_low*100
R2_meta_msmi_low$R2_uci_msmi_low <- R2_meta_msmi_low$R2_uci_msmi_low*100

#########
## metha_high ##
#########
R2_meta_metha_high <- c()
for(i in mets_24type){
  r2_spe_tmp <- filter(r2_all,BA == i)
  meta_r2 <- metagen(TE=r2_spe_tmp$R2_mean_metha_high,seTE = r2_spe_tmp$R2_se_metha_high,
                     method.tau = "PM",fixed = TRUE)
  R2_meta_metha_high <- rbind(R2_meta_metha_high,
                             c(i,meta_r2$TE.fixed,
                               meta_r2$lower.fixed,
                               meta_r2$upper.fixed,
                               meta_r2$pval.fixed))
}
R2_meta_metha_high <- as.data.frame(R2_meta_metha_high)
head(R2_meta_metha_high);dim(R2_meta_metha_high) #24 5
colnames(R2_meta_metha_high) <- c("BA","R2_mean_metha_high","R2_lci_metha_high","R2_uci_metha_high","R2_pval_metha_high")
R2_meta_metha_high <- R2_meta_metha_high %>% mutate_at(vars("R2_mean_metha_high","R2_lci_metha_high","R2_uci_metha_high","R2_pval_metha_high"), as.numeric)
R2_meta_metha_high$R2_mean_metha_high  <- R2_meta_metha_high$R2_mean_metha_high*100
R2_meta_metha_high$R2_lci_metha_high <- R2_meta_metha_high$R2_lci_metha_high*100
R2_meta_metha_high$R2_uci_metha_high <- R2_meta_metha_high$R2_uci_metha_high*100

#########
## metha_low ##
#########
R2_meta_metha_low <- c()
for(i in mets_24type){
  r2_spe_tmp <- filter(r2_all,BA == i)
  meta_r2 <- metagen(TE=r2_spe_tmp$R2_mean_metha_low,seTE = r2_spe_tmp$R2_se_metha_low,
                     method.tau = "PM",fixed = TRUE)
  R2_meta_metha_low <- rbind(R2_meta_metha_low,
                            c(i,meta_r2$TE.fixed,
                              meta_r2$lower.fixed,
                              meta_r2$upper.fixed,
                              meta_r2$pval.fixed))
}
R2_meta_metha_low <- as.data.frame(R2_meta_metha_low)
head(R2_meta_metha_low);dim(R2_meta_metha_low) #24 5
colnames(R2_meta_metha_low) <- c("BA","R2_mean_metha_low","R2_lci_metha_low","R2_uci_metha_low","R2_pval_metha_low")
R2_meta_metha_low <- R2_meta_metha_low %>% mutate_at(vars("R2_mean_metha_low","R2_lci_metha_low","R2_uci_metha_low","R2_pval_metha_low"), as.numeric)
R2_meta_metha_low$R2_mean_metha_low  <- R2_meta_metha_low$R2_mean_metha_low*100
R2_meta_metha_low$R2_lci_metha_low <- R2_meta_metha_low$R2_lci_metha_low*100
R2_meta_metha_low$R2_uci_metha_low <- R2_meta_metha_low$R2_uci_metha_low*100
df_list <- list(R2_meta_all, R2_meta_metha_high, R2_meta_metha_low, R2_meta_msmi_high, R2_meta_msmi_low)
R2_meta_merged <- Reduce(function(x, y) merge(x, y, by = "BA", all = TRUE), df_list)
write.table(R2_meta_merged, file = "./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_MicroN3studies.tsv", row.names = FALSE, sep = "\t")
R2_meta_merged <- read.delim("./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_MicroN3studies.tsv")
