
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(dplyr)
library(caret)
library(ranger)
library(purrr)
library(pROC)
library(ggplot2)

meta_species_microN <- read.delim("./data_generated/meta_ba_species.tsv")
meta_species_microN <- subset(meta_species_microN, select=c(id,
                                                            age,
                                                            bmi,
                                                            smk,
                                                            act,
                                                            antib, 
                                                            prob,
                                                            brist,
                                                            s__Methanobrevibacter_smithii,
                                                            promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                                            marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                                            coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                                            legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                                            sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                                            sweets,   condim,   olv,      ooil,    garl,    onio,
                                                            LCA_log,         Glyco_LCA_log, Tauro_LCA_log, 
                                                            Dehydro_LCA_log, Iso_LCA_log,   Isoallo_LCA_log))
meta_pwy_microN <-  read.delim("./data_generated/meta_ba_pwy_unstra.tsv")
meta_pwy_microN <- subset(meta_pwy_microN, select=c(id, 
                                                    p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
microN_data <- left_join(meta_species_microN, meta_pwy_microN, by="id")
microN_data$Sex <- 0
microN_data$Study <- "microN"

colnames(microN_data)[colnames(microN_data) == "id"]                                                    <- "c_id"
colnames(microN_data)[colnames(microN_data) == "age"]                                                   <- "age"
colnames(microN_data)[colnames(microN_data) == "bmi"]                                                   <- "bmi"
colnames(microN_data)[colnames(microN_data) == "smk"]                                                   <- "smk"
colnames(microN_data)[colnames(microN_data) == "act"]                                                   <- "act"
colnames(microN_data)[colnames(microN_data) == "antib"]                                                 <- "antib"
colnames(microN_data)[colnames(microN_data) == "prob"]                                                  <- "prob"
colnames(microN_data)[colnames(microN_data) == "brist"]                                                 <- "brist"
colnames(microN_data)[colnames(microN_data) == "s__Methanobrevibacter_smithii"]                         <- "smithii"
colnames(microN_data)[colnames(microN_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano" 
colnames(microN_data)[colnames(microN_data) == "LCA_log"]                                               <- "lca"
colnames(microN_data)[colnames(microN_data) == "Glyco_LCA_log"]                                         <- "glyco_lca"
colnames(microN_data)[colnames(microN_data) == "Tauro_LCA_log"]                                         <- "tauro_lca"
colnames(microN_data)[colnames(microN_data) == "Dehydro_LCA_log"]                                       <- "dehydro_lca"
colnames(microN_data)[colnames(microN_data) == "Iso_LCA_log"]                                           <- "iso_lca"
colnames(microN_data)[colnames(microN_data) == "Isoallo_LCA_log"]                                       <- "isoallo_lca"
microN_data$smithii2c <- with(microN_data, ifelse(smithii> 0, 1, 0))
microN_data$methano2c <- with(microN_data, ifelse(methano> 0, 1, 0))
microN_data$lca2c <- with(microN_data, ifelse(lca> 7.211, 1, 0))
microN_data$glyco_lca2c <- with(microN_data, ifelse(glyco_lca> 4.877, 1, 0))
microN_data$tauro_lca2c <- with(microN_data, ifelse(tauro_lca> 6.659, 1, 0))
microN_data$dehydro_lca2c <- with(microN_data, ifelse(dehydro_lca> 6.240, 1, 0))
microN_data$iso_lca2c <- with(microN_data, ifelse(iso_lca> 6.887, 1, 0))
microN_data$isoallo_lca2c <- with(microN_data, ifelse(isoallo_lca> 7.424, 1, 0))

meta_species_BtB <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
meta_species_BtB <- subset(meta_species_BtB, select=c(id,
                                                      age,
                                                      bmi,
                                                      smk,
                                                      act,
                                                      antib, 
                                                      prob,
                                                      brist,
                                                      s__Methanobrevibacter_smithii,
                                                      promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                                      marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                                      coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                                      legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                                      sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                                      sweets,   condim,   olv,      ooil,    garl,    onio,
                                                      alco,      calor,
                                                      prot,      aprot,       dprot,       vprot,    tfat, 
                                                      afat,      vfat,        dfat,        sat,      mon, 
                                                      poly,      trans,       pfn3,        pfn6,     n3fa,  dha, epa, dpa,     aofib, 
                                                      frtaf,     vegaf,       crcaf,       legaf,    ceraf, 
                                                      caff,      carbo,       pot_carb,    leg_carb, frtcb_njs, 
                                                      vegcb_npl, sumref_carb, sum_whgcarb, sucr,     fruct, 
                                                      lact,      st,          glu,         sugtot,   addsug, 
                                                      sucral,    calc,        calc_,       dcalc,    iron, 
                                                      iron_,     heme,        fol,         folic,    b12, 
                                                      b12_,      choline,     vitk,        vitk_,    vitd, 
                                                      vitd_,     dvitd,       zn,          vitc,
                                                      LCA_log,         Glyco_LCA_log, Tauro_LCA_log, 
                                                      Dehydro_LCA_log, Iso_LCA_log,   Isoallo_LCA_log))
meta_pwy_BtB <-  read.delim("./data_generated/meta_ba_pwy_unstra_BtB.tsv")
meta_pwy_BtB <- subset(meta_pwy_BtB, select=c(id, 
                                              p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
BtB_data <- left_join(meta_species_BtB, meta_pwy_BtB, by="id")
BtB_data$Sex <- 0
BtB_data$Study <- "BtB"
colnames(BtB_data)[colnames(BtB_data) == "id"]                                                    <- "c_id"
colnames(BtB_data)[colnames(BtB_data) == "age"]                                                   <- "age"
colnames(BtB_data)[colnames(BtB_data) == "bmi"]                                                   <- "bmi"
colnames(BtB_data)[colnames(BtB_data) == "smk"]                                                   <- "smk"
colnames(BtB_data)[colnames(BtB_data) == "act"]                                                   <- "act"
colnames(BtB_data)[colnames(BtB_data) == "antib"]                                                 <- "antib"
colnames(BtB_data)[colnames(BtB_data) == "prob"]                                                  <- "prob"
colnames(BtB_data)[colnames(BtB_data) == "brist"]                                                 <- "brist"
colnames(BtB_data)[colnames(BtB_data) == "s__Methanobrevibacter_smithii"]                         <- "smithii"
colnames(BtB_data)[colnames(BtB_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano" 
colnames(BtB_data)[colnames(BtB_data) == "LCA_log"]                                               <- "lca"
colnames(BtB_data)[colnames(BtB_data) == "Glyco_LCA_log"]                                         <- "glyco_lca"
colnames(BtB_data)[colnames(BtB_data) == "Tauro_LCA_log"]                                         <- "tauro_lca"
colnames(BtB_data)[colnames(BtB_data) == "Dehydro_LCA_log"]                                       <- "dehydro_lca"
colnames(BtB_data)[colnames(BtB_data) == "Iso_LCA_log"]                                           <- "iso_lca"
colnames(BtB_data)[colnames(BtB_data) == "Isoallo_LCA_log"]                                       <- "isoallo_lca"
BtB_data$smithii2c <- with(BtB_data, ifelse(smithii> 0, 1, 0))
BtB_data$methano2c <- with(BtB_data, ifelse(methano> 0, 1, 0))
BtB_data$lca2c <- with(BtB_data, ifelse(lca> 7.211, 1, 0))
BtB_data$glyco_lca2c <- with(BtB_data, ifelse(glyco_lca> 4.877, 1, 0))
BtB_data$tauro_lca2c <- with(BtB_data, ifelse(tauro_lca> 6.659, 1, 0))
BtB_data$dehydro_lca2c <- with(BtB_data, ifelse(dehydro_lca> 6.240, 1, 0))
BtB_data$iso_lca2c <- with(BtB_data, ifelse(iso_lca> 6.887, 1, 0))
BtB_data$isoallo_lca2c <- with(BtB_data, ifelse(isoallo_lca> 7.424, 1, 0))

meta_species_prescient <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
meta_species_prescient <- subset(meta_species_prescient, select=c(id,
                                                                  age,
                                                                  bmi,
                                                                  smk,
                                                                  act,
                                                                  antib, 
                                                                  prob,
                                                                  brist,
                                                                  s__Methanobrevibacter_smithii,
                                                                  promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                                                  marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                                                  coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                                                  legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                                                  sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                                                  sweets,   condim,   olv,      ooil,    garl,    onio,
                                                                  LCA_logz,         Glyco_LCA_logz,    Tauro_LCA_logz, 
                                                                  Dehydro_LCA_logz, Isoallo_LCA_logz))
meta_species_prescient$Iso_LCA_logz <- NA
meta_pwy_prescient <-  read.delim("./data_generated/prescient_meta_pwy.tsv")
meta_pwy_prescient <- subset(meta_pwy_prescient, select=c(id, 
                                                          p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
prescient_data <- left_join(meta_species_prescient, meta_pwy_prescient, by="id")
prescient_data$Sex <- 0
prescient_data$Study <- "prescient"
colnames(prescient_data)[colnames(prescient_data) == "id"]                                                    <- "c_id"
colnames(prescient_data)[colnames(prescient_data) == "age"]                                                   <- "age"
colnames(prescient_data)[colnames(prescient_data) == "bmi"]                                                   <- "bmi"
colnames(prescient_data)[colnames(prescient_data) == "smk"]                                                   <- "smk"
colnames(prescient_data)[colnames(prescient_data) == "act"]                                                   <- "act"
colnames(prescient_data)[colnames(prescient_data) == "antib"]                                                 <- "antib"
colnames(prescient_data)[colnames(prescient_data) == "prob"]                                                  <- "prob"
colnames(prescient_data)[colnames(prescient_data) == "brist"]                                                 <- "brist"
colnames(prescient_data)[colnames(prescient_data) == "s__Methanobrevibacter_smithii"]                         <- "smithii"
colnames(prescient_data)[colnames(prescient_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano"
colnames(prescient_data)[colnames(prescient_data) == "LCA_logz"]                                              <- "lca"
colnames(prescient_data)[colnames(prescient_data) == "Glyco_LCA_logz"]                                        <- "glyco_lca"
colnames(prescient_data)[colnames(prescient_data) == "Tauro_LCA_logz"]                                        <- "tauro_lca"
colnames(prescient_data)[colnames(prescient_data) == "Dehydro_LCA_logz"]                                      <- "dehydro_lca"
colnames(prescient_data)[colnames(prescient_data) == "Iso_LCA_logz"]                                          <- "iso_lca"
colnames(prescient_data)[colnames(prescient_data) == "Isoallo_LCA_logz"]                                      <- "isoallo_lca"
prescient_data$smithii2c <- with(prescient_data, ifelse(smithii> 0, 1, 0))
prescient_data$methano2c <- with(prescient_data, ifelse(methano> 0, 1, 0))
prescient_data$lca2c <- with(prescient_data, ifelse(lca> 0.43776, 1, 0))
prescient_data$glyco_lca2c <- with(prescient_data, ifelse(glyco_lca> 0.2393, 1, 0))
prescient_data$tauro_lca2c <- with(prescient_data, ifelse(tauro_lca> -0.3306, 1, 0))
prescient_data$dehydro_lca2c <- with(prescient_data, ifelse(dehydro_lca> 0.67813, 1, 0))
prescient_data$iso_lca2c <- NA
prescient_data$isoallo_lca2c <- with(prescient_data, ifelse(isoallo_lca> 0.45883, 1, 0))

combined_data <- rbind(microN_data, BtB_data, prescient_data)

combined_data$smithii2c     <- factor(combined_data$smithii2c, levels = c("0", "1"), labels = c("Negative", "Positive"))
combined_data$methano2c     <- factor(combined_data$methano2c, levels = c("0", "1"), labels = c("Negative", "Positive"))
combined_data$lca2c         <- factor(combined_data$lca2c, levels = c("0", "1"), labels = c("Negative", "Positive"))
combined_data$glyco_lca2c   <- factor(combined_data$glyco_lca2c, levels = c("0", "1"), labels = c("Negative", "Positive"))
combined_data$tauro_lca2c   <- factor(combined_data$tauro_lca2c, levels = c("0", "1"), labels = c("Negative", "Positive"))
combined_data$dehydro_lca2c <- factor(combined_data$dehydro_lca2c, levels = c("0", "1"), labels = c("Negative", "Positive"))
combined_data$iso_lca2c     <- factor(combined_data$iso_lca2c, levels = c("0", "1"), labels = c("Negative", "Positive"))
combined_data$isoallo_lca2c <- factor(combined_data$isoallo_lca2c, levels = c("0", "1"), labels = c("Negative", "Positive"))

RFfold <- function(ba, formu) {
  set.seed(123)
  num_folds <- 5
  folds <- createFolds(meta_species[[ba]], k = num_folds, list = TRUE)
  fold_data <- vector("list", length = num_folds)
  
  for (i in 1:num_folds) {
    fold_indices <- folds[[i]]
    fold_data[[i]] <- meta_species[fold_indices, ]
  }
  
  roc_list <- list()
  auc_values <- numeric(num_folds)
  all_roc_data <- data.frame()  # Empty dataframe for ggplot
  
  for (fold_idx in 1:num_folds) {
    test_data <- fold_data[[fold_idx]]
    train_data <- do.call(rbind, fold_data[-fold_idx])
    train_data <- train_data %>% select(ba, all_of(common_species))
    test_data <- test_data %>% select(ba, all_of(common_species))
    
    mtry_grid <- expand.grid(mtry = ((ncol(train_data) - 1) / 3),
                             splitrule = "gini",
                             min.node.size = c(20, 30))
    
    fitControl <- trainControl(method = "cv", number = 5, classProbs = TRUE,
                               summaryFunction = twoClassSummary,
                               savePredictions = "final")
    
    rfFit <- train(formu, data = train_data, method = "ranger",
                   trControl = fitControl, importance = "permutation",
                   tuneGrid = mtry_grid, metric = "ROC")
    
    test_probs <- predict(rfFit, newdata = test_data, type = "prob")[, "Positive"]
    
    response <- as.factor(test_data[[ba]])
    levels(response) <- levels(meta_species[[ba]])  # Align levels
    
    roc_curve <- roc(response = response, predictor = test_probs,
                     levels = c("Negative", "Positive"), direction = "<")
    auc_values[fold_idx] <- auc(roc_curve)
    roc_list[[fold_idx]] <- roc_curve
    
    roc_data <- data.frame(
      Specificity = rev(roc_curve$specificities),
      Sensitivity = rev(roc_curve$sensitivities),
      Fold = paste("Fold", fold_idx)
    )
    all_roc_data <- rbind(all_roc_data, roc_data)
  }
  
  mean_specificity <- seq(0, 1, length.out = 100)
  mean_sensitivity <- numeric(length(mean_specificity))
  
  for (i in seq_along(mean_specificity)) {
    sens <- sapply(roc_list, function(x) {
      approx(x$specificities, x$sensitivities, xout = mean_specificity[i], rule = 2)$y
    })
    mean_sensitivity[i] <- mean(sens, na.rm = TRUE)  # Average across folds
  }
  
  mean_roc_data <- data.frame(Specificity = mean_specificity, Sensitivity = mean_sensitivity)
  mean_auc <- mean(auc_values)
  mean_roc_data$Fold <- "Mean"
  all_roc_data <- rbind(all_roc_data, mean_roc_data)
  all_roc_data$mean_auc <- mean_auc
  return(all_roc_data)
}

common_species1 <- c("age"
                    , "bmi"
                    , "smk"
                    , "act"
                    , "antib"
                    , "prob"
)

common_species2 <- c("age"
                    , "bmi"
                    , "smk"
                    , "act"
                    , "antib"
                    , "prob" 
                    , "brist"
                    , "promeat"
                    , "redmeat"
                    , "orgmeat"
                    , "fish"
                    , "poult"
                    , "eggs"
                    , "butter"
                    , "marg"
                    , "lowdai"
                    , "highdai"
                    , "wine"
                    , "liquor"
                    , "beer"
                    , "tea"
                    , "coffee"
                    , "fruit"
                    , "fruju"
                    , "cruveg"
                    , "yelveg"
                    , "tomato"
                    , "leafveg"
                    , "legume"
                    , "othveg"
                    , "potato"
                    , "french"
                    , "wholeg"
                    , "refing"
                    , "pizza"
                    , "sugdrk"
                    , "lowdrk"
                    , "snack"
                    , "nuts"
                    , "mayo"
                    , "dress"
                    , "crmsoup"
                    , "sweets"
                    , "condim"
                    , "olv"
                    , "ooil"
                    , "garl"
                    , "onio"
)

common_species3 <- c("age"
                    , "bmi"
                    , "smk"
                    , "act"
                    , "antib"
                    , "prob" 
                    , "brist"
                    , "promeat"
                    , "redmeat"
                    , "orgmeat"
                    , "fish"
                    , "poult"
                    , "eggs"
                    , "butter"
                    , "marg"
                    , "lowdai"
                    , "highdai"
                    , "wine"
                    , "liquor"
                    , "beer"
                    , "tea"
                    , "coffee"
                    , "fruit"
                    , "fruju"
                    , "cruveg"
                    , "yelveg"
                    , "tomato"
                    , "leafveg"
                    , "legume"
                    , "othveg"
                    , "potato"
                    , "french"
                    , "wholeg"
                    , "refing"
                    , "pizza"
                    , "sugdrk"
                    , "lowdrk"
                    , "snack"
                    , "nuts"
                    , "mayo"
                    , "dress"
                    , "crmsoup"
                    , "sweets"
                    , "condim"
                    , "olv"
                    , "ooil"
                    , "garl"
                    , "onio"
                    , "smithii"
                    #, "methano"
)

################
##### 1 lca ######
################
meta_species <- combined_data
common_species <- common_species1
lca_roc_set1 <- RFfold(ba = "lca2c", formu= lca2c ~ .)
lca_roc_set1$Fold <- paste("Set1", lca_roc_set1$Fold)

common_species <- common_species2
lca_roc_set2 <- RFfold(ba = "lca2c", formu= lca2c ~ .)
lca_roc_set2$Fold <- paste("Set2", lca_roc_set2$Fold)

common_species <- common_species3
lca_roc_set3 <- RFfold(ba = "lca2c", formu= lca2c ~ .)
lca_roc_set3$Fold <- paste("Set3", lca_roc_set3$Fold)

lca_roc_all <- rbind(lca_roc_set1, lca_roc_set2, lca_roc_set3)

fold_colors <- c("pink", "pink", "pink", "pink", "pink", "darkred",
                 "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#E07000",
                 "lightblue", "lightblue", "lightblue", "lightblue", "lightblue", "darkblue")

roc_plot <- ggplot() + 
  geom_line(data = lca_roc_all[!grepl("Mean", lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 1.8, show.legend = FALSE) + 
  geom_abline(intercept = 0, slope = 1, color = "grey", size = 1.8) +
  geom_line(data = lca_roc_all[grepl("Mean", lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 2.5, show.legend = FALSE) +  
  ggtitle("Random Forest prediction of stool LCA level") + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid.major = element_line(size = 1.2),  
        panel.grid.minor = element_line(size = 0.8),
        legend.position = "bottom", 
        panel.border = element_rect(color = "black", fill = NA, size = 1.5),
        axis.text = element_text(size = 20),  
        axis.title = element_text(size = 20, face = "plain"),
        axis.ticks.length = unit(0.2, "cm"),  
        axis.ticks = element_line(color = "black")) + 
  xlab("1 - Specificity: False Positive Rate") + 
  ylab("Sensitivity: True Positive Rate") + 
  scale_color_manual(name = "Folds", values = fold_colors) +
  scale_x_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00), 
                     labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) + 
  scale_y_continuous(breaks = c(0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00), 
                     labels = c("0.00", "0.10", "0.25", "0.50", "0.75", "0.90", "1.00"))
print(roc_plot)
ggsave("./figure_generated/roc_lca.pdf", plot = roc_plot, width = 8, height = 6)

################
##### 2 glyco_lca ######
################
meta_species <- combined_data
common_species <- common_species1
glyco_lca_roc_set1 <- RFfold(ba = "glyco_lca2c", formu= glyco_lca2c ~ .)
glyco_lca_roc_set1$Fold <- paste("Set1", glyco_lca_roc_set1$Fold)

common_species <- common_species2
glyco_lca_roc_set2 <- RFfold(ba = "glyco_lca2c", formu= glyco_lca2c ~ .)
glyco_lca_roc_set2$Fold <- paste("Set2", glyco_lca_roc_set2$Fold)

common_species <- common_species3
glyco_lca_roc_set3 <- RFfold(ba = "glyco_lca2c", formu= glyco_lca2c ~ .)
glyco_lca_roc_set3$Fold <- paste("Set3", glyco_lca_roc_set3$Fold)

glyco_lca_roc_all <- rbind(glyco_lca_roc_set1, glyco_lca_roc_set2, glyco_lca_roc_set3)

fold_colors <- c("pink", "pink", "pink", "pink", "pink", "darkred",
                 "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#E07000",
                 "lightblue", "lightblue", "lightblue", "lightblue", "lightblue", "darkblue")

roc_plot <- ggplot() + 
  geom_line(data = glyco_lca_roc_all[!grepl("Mean", glyco_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 1.8, show.legend = FALSE) + 
  geom_abline(intercept = 0, slope = 1, color = "grey", size = 1.8) +
  geom_line(data = glyco_lca_roc_all[grepl("Mean", glyco_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 2.5, show.legend = FALSE) +  
  ggtitle("Random Forest prediction of stool Glyco-LCA level") + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid.major = element_line(size = 1.2),  
        panel.grid.minor = element_line(size = 0.8),
        legend.position = "bottom", 
        panel.border = element_rect(color = "black", fill = NA, size = 1.5),
        axis.text = element_text(size = 20),  
        axis.title = element_text(size = 20, face = "plain"),
        axis.ticks.length = unit(0.2, "cm"),  
        axis.ticks = element_line(color = "black")) + 
  xlab("1 - Specificity: False Positive Rate") + 
  ylab("Sensitivity: True Positive Rate") + 
  scale_color_manual(name = "Folds", values = fold_colors) +
  scale_x_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00), 
                     labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) + 
  scale_y_continuous(breaks = c(0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00), 
                     labels = c("0.00", "0.10", "0.25", "0.50", "0.75", "0.90", "1.00"))
print(roc_plot)
ggsave("./figure_generated/roc_glyco_lca.pdf", plot = roc_plot, width = 8, height = 6)

################
##### 3 tauro_lca ######
################
meta_species <- combined_data
common_species <- common_species1
tauro_lca_roc_set1 <- RFfold(ba = "tauro_lca2c", formu= tauro_lca2c ~ .)
tauro_lca_roc_set1$Fold <- paste("Set1", tauro_lca_roc_set1$Fold)

common_species <- common_species2
tauro_lca_roc_set2 <- RFfold(ba = "tauro_lca2c", formu= tauro_lca2c ~ .)
tauro_lca_roc_set2$Fold <- paste("Set2", tauro_lca_roc_set2$Fold)

common_species <- common_species3
tauro_lca_roc_set3 <- RFfold(ba = "tauro_lca2c", formu= tauro_lca2c ~ .)
tauro_lca_roc_set3$Fold <- paste("Set3", tauro_lca_roc_set3$Fold)

tauro_lca_roc_all <- rbind(tauro_lca_roc_set1, tauro_lca_roc_set2, tauro_lca_roc_set3)

fold_colors <- c("pink", "pink", "pink", "pink", "pink", "darkred",
                 "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#E07000",
                 "lightblue", "lightblue", "lightblue", "lightblue", "lightblue", "darkblue")

roc_plot <- ggplot() + 
  geom_line(data = tauro_lca_roc_all[!grepl("Mean", tauro_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 1.8, show.legend = FALSE) + 
  geom_abline(intercept = 0, slope = 1, color = "grey", size = 1.8) +
  geom_line(data = tauro_lca_roc_all[grepl("Mean", tauro_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 2.5, show.legend = FALSE) +  
  ggtitle("Random Forest prediction of stool Tauro-LCA level") + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid.major = element_line(size = 1.2),  
        panel.grid.minor = element_line(size = 0.8),
        legend.position = "bottom", 
        panel.border = element_rect(color = "black", fill = NA, size = 1.5),
        axis.text = element_text(size = 20),  
        axis.title = element_text(size = 20, face = "plain"),
        axis.ticks.length = unit(0.2, "cm"),  
        axis.ticks = element_line(color = "black")) + 
  xlab("1 - Specificity: False Positive Rate") + 
  ylab("Sensitivity: True Positive Rate") + 
  scale_color_manual(name = "Folds", values = fold_colors) +
  scale_x_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00), 
                     labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) + 
  scale_y_continuous(breaks = c(0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00), 
                     labels = c("0.00", "0.10", "0.25", "0.50", "0.75", "0.90", "1.00"))
print(roc_plot)
ggsave("./figure_generated/roc_tauro_lca.pdf", plot = roc_plot, width = 8, height = 6)

################
##### 4.0  smithii2c ######
################
meta_species <- combined_data
common_species <- common_species1
dehydro_lca_roc_set1 <- RFfold(ba = "methano2c", formu= methano2c ~ .)
dehydro_lca_roc_set1$Fold <- paste("Set1", dehydro_lca_roc_set1$Fold)

common_species <- common_species2
dehydro_lca_roc_set2 <- RFfold(ba = "methano2c", formu= methano2c ~ .)
dehydro_lca_roc_set2$Fold <- paste("Set2", dehydro_lca_roc_set2$Fold)

dehydro_lca_roc_all <- rbind(dehydro_lca_roc_set1, dehydro_lca_roc_set2)

fold_colors <- c("#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#E07000",
                 "pink", "pink", "pink", "pink", "pink", "darkred")

roc_plot <- ggplot() + 
  geom_line(data = dehydro_lca_roc_all[!grepl("Mean", dehydro_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 1.8, show.legend = FALSE) + 
  geom_abline(intercept = 0, slope = 1, color = "grey", size = 1.8) +
  geom_line(data = dehydro_lca_roc_all[grepl("Mean", dehydro_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 2.5, show.legend = FALSE) +  
  ggtitle("Random Forest prediction of methanogenesis presence")+ 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid.major = element_line(size = 1.2),  
        panel.grid.minor = element_line(size = 0.8),
        legend.position = "bottom", 
        panel.border = element_rect(color = "black", fill = NA, size = 1.5),
        axis.text = element_text(size = 20, color = "black"),  
        axis.title = element_text(size = 20, face = "plain"),
        axis.ticks.length = unit(0.2, "cm"),  
        axis.ticks = element_line(color = "black")) + 
  xlab("1 - Specificity: False Positive Rate") + 
  ylab("Sensitivity: True Positive Rate") + 
  scale_color_manual(name = "Folds", values = fold_colors) +
  scale_x_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00), 
                     labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) + 
  scale_y_continuous(breaks = c(0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00), 
                     labels = c("0.00", "0.10", "0.25", "0.50", "0.75", "0.90", "1.00"))
print(roc_plot)
ggsave("./figure_generated/roc_smithii2c.pdf", plot = roc_plot, width = 8, height = 6)

################
##### 4.1 dehydro_lca ######
################
meta_species <- combined_data
common_species <- common_species1
dehydro_lca_roc_set1 <- RFfold(ba = "dehydro_lca2c", formu= dehydro_lca2c ~ .)
dehydro_lca_roc_set1$Fold <- paste("Set1", dehydro_lca_roc_set1$Fold)

common_species <- common_species2
dehydro_lca_roc_set2 <- RFfold(ba = "dehydro_lca2c", formu= dehydro_lca2c ~ .)
dehydro_lca_roc_set2$Fold <- paste("Set2", dehydro_lca_roc_set2$Fold)

common_species <- common_species3
dehydro_lca_roc_set3 <- RFfold(ba = "dehydro_lca2c", formu= dehydro_lca2c ~ .)
dehydro_lca_roc_set3$Fold <- paste("Set3", dehydro_lca_roc_set3$Fold)

dehydro_lca_roc_all <- rbind(dehydro_lca_roc_set1, dehydro_lca_roc_set2, dehydro_lca_roc_set3)

fold_colors <- c(
                 "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#E07000",
                 "lightblue", "lightblue", "lightblue", "lightblue", "lightblue", "darkblue")

roc_plot <- ggplot() + 
  geom_line(data = dehydro_lca_roc_all[!grepl("Mean", dehydro_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 1.8, show.legend = FALSE) + 
  geom_abline(intercept = 0, slope = 1, color = "grey", size = 1.8) +
  geom_line(data = dehydro_lca_roc_all[grepl("Mean", dehydro_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 2.5, show.legend = FALSE) +  
    ggtitle("Prediction of high stool 3-oxoLCA") + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid.major = element_line(size = 1.2),  
        panel.grid.minor = element_line(size = 0.8),
        legend.position = "bottom", 
        panel.border = element_rect(color = "black", fill = NA, size = 1.5),
        axis.text = element_text(size = 20, color = "black"),  
        axis.title = element_text(size = 20, face = "plain"),
        axis.ticks.length = unit(0.2, "cm"),  
        axis.ticks = element_line(color = "black")) + 
  xlab("1 - Specificity: False Positive Rate") + 
  ylab("Sensitivity: True Positive Rate") + 
  scale_color_manual(name = "Folds", values = fold_colors) +
  scale_x_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00), 
                     labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) + 
  scale_y_continuous(breaks = c(0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00), 
                     labels = c("0.00", "0.10", "0.25", "0.50", "0.75", "0.90", "1.00"))
print(roc_plot)
ggsave("./figure_generated/roc_dehydro_lca.svg", plot = roc_plot, width = 7, height = 7)

################
##### 5 iso_lca ######
################
meta_species <- combined_data %>% filter(!is.na(iso_lca2c))
common_species <- common_species1
iso_lca_roc_set1 <- RFfold(ba = "iso_lca2c", formu= iso_lca2c ~ .)
iso_lca_roc_set1$Fold <- paste("Set1", iso_lca_roc_set1$Fold)

common_species <- common_species2
iso_lca_roc_set2 <- RFfold(ba = "iso_lca2c", formu= iso_lca2c ~ .)
iso_lca_roc_set2$Fold <- paste("Set2", iso_lca_roc_set2$Fold)

common_species <- common_species3
iso_lca_roc_set3 <- RFfold(ba = "iso_lca2c", formu= iso_lca2c ~ .)
iso_lca_roc_set3$Fold <- paste("Set3", iso_lca_roc_set3$Fold)

iso_lca_roc_all <- rbind(iso_lca_roc_set1, iso_lca_roc_set2, iso_lca_roc_set3)

fold_colors <- c("pink", "pink", "pink", "pink", "pink", "darkred",
                 "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#E07000",
                 "lightblue", "lightblue", "lightblue", "lightblue", "lightblue", "darkblue")

roc_plot <- ggplot() + 
  geom_line(data = iso_lca_roc_all[!grepl("Mean", iso_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 1.8, show.legend = FALSE) + 
  geom_abline(intercept = 0, slope = 1, color = "grey", size = 1.8) +
  geom_line(data = iso_lca_roc_all[grepl("Mean", iso_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 2.5, show.legend = FALSE) +  
  ggtitle("Random Forest prediction of stool Iso-LCA level") + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid.major = element_line(size = 1.2),  
        panel.grid.minor = element_line(size = 0.8),
        legend.position = "bottom", 
        panel.border = element_rect(color = "black", fill = NA, size = 1.5),
        axis.text = element_text(size = 20),  
        axis.title = element_text(size = 20, face = "plain"),
        axis.ticks.length = unit(0.2, "cm"),  
        axis.ticks = element_line(color = "black")) + 
  xlab("1 - Specificity: False Positive Rate") + 
  ylab("Sensitivity: True Positive Rate") + 
  scale_color_manual(name = "Folds", values = fold_colors) +
  scale_x_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00), 
                     labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) + 
  scale_y_continuous(breaks = c(0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00), 
                     labels = c("0.00", "0.10", "0.25", "0.50", "0.75", "0.90", "1.00"))
print(roc_plot)
ggsave("./figure_generated/roc_iso_lca.pdf", plot = roc_plot, width = 8, height = 6)

################
##### 6 isoallo_lca ######
################
meta_species <- combined_data
common_species <- common_species1
isoallo_lca_roc_set1 <- RFfold(ba = "isoallo_lca2c", formu= isoallo_lca2c ~ .)
isoallo_lca_roc_set1$Fold <- paste("Set1", isoallo_lca_roc_set1$Fold)

common_species <- common_species2
isoallo_lca_roc_set2 <- RFfold(ba = "isoallo_lca2c", formu= isoallo_lca2c ~ .)
isoallo_lca_roc_set2$Fold <- paste("Set2", isoallo_lca_roc_set2$Fold)

common_species <- common_species3
isoallo_lca_roc_set3 <- RFfold(ba = "isoallo_lca2c", formu= isoallo_lca2c ~ .)
isoallo_lca_roc_set3$Fold <- paste("Set3", isoallo_lca_roc_set3$Fold)

isoallo_lca_roc_all <- rbind(isoallo_lca_roc_set1, isoallo_lca_roc_set2, isoallo_lca_roc_set3)

fold_colors <- c("pink", "pink", "pink", "pink", "pink", "darkred",
                 "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#FFE6B2", "#E07000",
                 "lightblue", "lightblue", "lightblue", "lightblue", "lightblue", "darkblue")

roc_plot <- ggplot() + 
  geom_line(data = isoallo_lca_roc_all[!grepl("Mean", isoallo_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 1.8, show.legend = FALSE) + 
  geom_abline(intercept = 0, slope = 1, color = "grey", size = 1.8) +
  geom_line(data = isoallo_lca_roc_all[grepl("Mean", isoallo_lca_roc_all$Fold), ],
            aes(x = 1 - Specificity, y = Sensitivity, color = Fold), 
            size = 2.5, show.legend = FALSE) +  
  ggtitle("Random Forest prediction of stool Isoallo-LCA level") + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        panel.grid.major = element_line(size = 1.2),  
        panel.grid.minor = element_line(size = 0.8),
        legend.position = "bottom", 
        panel.border = element_rect(color = "black", fill = NA, size = 1.5),
        axis.text = element_text(size = 20),  
        axis.title = element_text(size = 20, face = "plain"),
        axis.ticks.length = unit(0.2, "cm"),  
        axis.ticks = element_line(color = "black")) + 
  xlab("1 - Specificity: False Positive Rate") + 
  ylab("Sensitivity: True Positive Rate") + 
  scale_color_manual(name = "Folds", values = fold_colors) +
  scale_x_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00), 
                     labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) + 
  scale_y_continuous(breaks = c(0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00), 
                     labels = c("0.00", "0.10", "0.25", "0.50", "0.75", "0.90", "1.00"))
print(roc_plot)
ggsave("./figure_generated/roc_isoallo_lca.pdf", plot = roc_plot, width = 8, height = 6)
