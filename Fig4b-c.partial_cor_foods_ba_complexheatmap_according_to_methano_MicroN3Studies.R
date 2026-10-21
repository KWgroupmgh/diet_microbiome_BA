
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(dplyr)
library(histogram)
library(ggplot2)
library(glmnet)
library(viridis)
library(grid)
library(tidyverse)
library(cowplot)
library(ppcor)
library(dplyr)
library(tidyselect)
library(tidyverse)
library(Maaslin2)
library(ggplot2)
library(grid)
library(ggpubr)
library(tidyverse)
library(gridExtra)
library(dplyr)
library(Macarron)
library(preprocessCore)
library(ape)
library(tidytable)
library(tidyverse)
library(palmerpenguins)
library(MASS) 
library(reshape2) 
library(reshape) 
library(Hmisc)
library(gdata)
library(ComplexHeatmap)
library(circlize)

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
                                                            alco,      calor,
                                                            prot,      aprot,       dprot,       vprot,    tfat, 
                                                            afat,      vfat,        dfat,        sat,      mon, 
                                                            poly,      trans,       pfn3,        pfn6,     n3fa,  dha, epa, dpa,   aofib, 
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
                                                                  LCA_logz,         Glyco_LCA_logz, Tauro_LCA_logz, 
                                                                  Dehydro_LCA_logz, Isoallo_LCA_logz))
meta_species_prescient$Iso_LCA_logz <- NA
meta_pwy_prescient <-  read.delim("./data_generated/prescient_meta_ba_pwy.tsv")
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

corr <- function(var, name) {
  food = c(
    "marg",   "pizza",   "beer",    "tea",     "mayo", 
    "dress",  "promeat", "redmeat", "orgmeat", "fish", 
    "poult",  "eggs",    "butter",  "lowdai",  "highdai", 
    "wine",   "liquor",  "coffee",  "fruit",   "fruju", 
    "cruveg", "yelveg",  "tomato",  "leafveg", "legume", 
    "othveg", "potato",  "french",  "wholeg",  "refing", 
    "sugdrk", "lowdrk",  "snack",   "nuts",    "crmsoup", 
    "sweets", "condim",  "ooil",   "garl",    "onio"
  )
  ctrl = c("age", "caco", "bmi")
  ba = c(var)
  meta_ba <- as.data.frame(meta_ba)
  meta_ba <- meta_ba[!is.na(meta_ba[,ba]), ]
  corr_result = do.call(rbind,lapply(food, function(i){
    data.frame(food=i, pcor.test(meta_ba[,ba], meta_ba[,i], meta_ba[,ctrl], method="spearman"))
  }))
  corr_result$q.value = p.adjust(corr_result$p.value,method="bonferroni")
  names(corr_result)[names(corr_result) == "estimate"] <- "corr"
  corr_result = subset(corr_result, select=-c(n,gp,Method,statistic))
  corr_result <- corr_result[order(corr_result$p.value),]
  names(corr_result)[names(corr_result) == "p.value"] <- "pval"
  names(corr_result)[names(corr_result) == "q.value"] <- "qval"
  corr_result$ba <- name
  corr_result <- corr_result %>% select(ba, everything())
  return(corr_result)
}

combined_data <- rbind(microN_data, BtB_data, prescient_data)

##### among M smithii carriers ######
meta_ba_high <- subset(combined_data, methano2c == 1)
meta_ba <- meta_ba_high

corr_LCA         <- corr(var="lca",         name="LCA")
corr_Glyco_LCA   <- corr(var="glyco_lca",   name="Glyco-LCA")
corr_Tauro_LCA   <- corr(var="tauro_lca",   name="Tauro-LCA")
corr_Dehydro_LCA <- corr(var="dehydro_lca", name="Dehydro-LCA")
corr_Iso_LCA     <- corr(var="iso_lca",     name="Iso-LCA")
corr_Isoallo_LCA <- corr(var="isoallo_lca", name="Isoallo-LCA")

corr_all <- rbind(
  corr_Iso_LCA,     
  corr_Isoallo_LCA, 
  corr_Dehydro_LCA, 
  corr_LCA,         
  corr_Glyco_LCA,
  corr_Tauro_LCA
  )

corr_all$var_initials <- gsub('19c', '', corr_all$food)
corr_all$var_initials <- gsub('15av', '', corr_all$var_initials)
corr_all$var_initials <- gsub(' ', '', corr_all$var_initials)
corr_all$var_initials <- gsub('19logadjc', '', corr_all$var_initials)
food_name <- read.delim("./data_generated/food_name.tsv")
corr_all <- left_join(corr_all, food_name, by="var_initials")
corr_all$ba[corr_all$ba == "Dehydro-LCA"] <- "3-oxoLCA"
corr_r <- subset(corr_all, select=c(ba, name, corr))
corr_r = cast(corr_r, ba~name, value = 'corr') 
corr_r <- as.matrix(corr_r)
corr_qval <- subset(corr_all, select=c(ba, name, pval))
corr_qval = cast(corr_qval, ba~name, value = 'pval') 
corr_qval <- as.matrix(corr_qval)
corr_ba <- subset(corr_all, select=c(name, ba, pval))
corr_ba = cast(corr_ba, ba~name, value = 'pval')
corr_ba <- subset(corr_ba, select=c(ba))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba[ba_group$ba == "Dehydro-LCA"] <- "3-oxoLCA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "PBA microbial conjugate"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "SBA microbial derivative"
ba_group <- left_join(corr_ba, ba_group, by=c("ba"))
ba_group <- as.matrix(ba_group)
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])
ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "PBA microbial conjugate",
                                            "Unconjugated SBA", "Host-conjugated SBA", "SBA microbial derivative"))
ha = columnAnnotation("BA category"=ba_group6c,
                      annotation_name_gp = gpar(fontsize = 12),
                      annotation_legend_param = list(
                        title_gp = gpar(fontsize = 12, fontface = "bold"),
                        labels_gp = gpar(fontsize = 12)),
                      col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "PBA microbial conjugate" = "#FF8903",
                                                   "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "SBA microbial derivative" = "#0DA5F2")),
                      annotation_name_side = "left",
                      show_legend = FALSE)

svg(file="./figure_generated/corr_ba_food4_msmithii_high_MicroN3studies.svg",width=4,height=9)
p <- Heatmap(t(corr_r), 
             name = "Spearman \ncorrelation",
             col = colorRamp2(c(-0.4, 0, 0.4), 
                              c("#1f65cc","white","#ff1818"),
                              space = "sRGB"),
             heatmap_legend_param = list(at = c(-0.4, 0, 0.4), 
                                         labels = c("-0.4", "0", "0.4")),
             row_title = "Food groups",
             row_title_side = "left",
             column_title = "BA metabolites",
             column_title_side = "bottom",
             column_title_gp = gpar(fontsize = 12),
             column_names_gp = gpar(fontsize = 12),
             row_names_side = "left",
             row_title_gp = gpar(fontsize = 12),
             row_names_gp = gpar(fontsize = 12),
             bottom_annotation=ha,
             show_heatmap_legend = FALSE,
             show_row_dend = FALSE, 
             show_column_dend = FALSE,
             cell_fun = function(j, i, x, y, w, h, fill) {
               gb_asterisk = textGrob("*", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_star = textGrob("✪", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_wstar = textGrob("★", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_w_asterisk = convertWidth(grobWidth(gb_asterisk), "mm")
               gb_h_asterisk = convertHeight(grobHeight(gb_asterisk), "mm")
               gb_w_star = convertWidth(grobWidth(gb_star), "mm")
               gb_h_star = convertHeight(grobHeight(gb_star), "mm")
               gb_w_wstar = convertWidth(grobWidth(gb_wstar), "mm")
               gb_h_wstar = convertHeight(grobHeight(gb_wstar), "mm")
               if(corr_qval[j, i] < 0.05) {
                 grid.text("✪", x, y - gb_w_star*0.45 + gb_h_star*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.05 & corr_qval[j, i] < 0.1) {
                 grid.text("★", x, y - gb_w_wstar*0.45 + gb_h_wstar*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.1 & corr_qval[j, i] < 0.25) {
                 grid.text("*", x, y - gb_w_asterisk * 0.75 + gb_h_asterisk*0.2,
                           gp = gpar(fontsize = 17, col = "black", fontfamily = "Arial Unicode MS"))
               }}
)
row_order_high <- row_order(p)  
column_order_high <- column_order(p)  
asterisk_legend <- Legend(labels = c("* FDR p < 0.2"), 
                          at = "*", 
                          legend_gp = gpar(fontsize = 12), 
                          labels_gp = gpar(fontsize = 12))
draw(p, heatmap_legend_list = NULL, annotation_legend_list = NULL)  # Legends are turned off in the heatmap
dev.off()

##### among M smithii non-carriers ######
meta_ba_low  <- subset(combined_data, methano2c == 0)
meta_ba <- meta_ba_low
corr_LCA         <- corr(var="lca",         name="LCA")
corr_Glyco_LCA   <- corr(var="glyco_lca",   name="Glyco-LCA")
corr_Tauro_LCA   <- corr(var="tauro_lca",   name="Tauro-LCA")
corr_Dehydro_LCA <- corr(var="dehydro_lca", name="Dehydro-LCA")
corr_Iso_LCA     <- corr(var="iso_lca",     name="Iso-LCA")
corr_Isoallo_LCA <- corr(var="isoallo_lca", name="Isoallo-LCA")
corr_all <- rbind(
  corr_Iso_LCA,     
  corr_Isoallo_LCA, 
  corr_Dehydro_LCA, 
  corr_LCA,         
  corr_Glyco_LCA,
  corr_Tauro_LCA
)
corr_all$var_initials <- gsub('19c', '', corr_all$food)
corr_all$var_initials <- gsub('15av', '', corr_all$var_initials)
corr_all$var_initials <- gsub(' ', '', corr_all$var_initials)
corr_all$var_initials <- gsub('19logadjc', '', corr_all$var_initials)
food_name <- read.delim("./data_generated/food_name.tsv")
corr_all <- left_join(corr_all, food_name, by="var_initials")
corr_all$ba[corr_all$ba == "Dehydro-LCA"] <- "3-oxoLCA"
corr_r <- subset(corr_all, select=c(ba, name, corr))
corr_r = cast(corr_r, ba~name, value = 'corr') 
corr_r <- as.matrix(corr_r)
corr_qval <- subset(corr_all, select=c(ba, name, pval))
corr_qval = cast(corr_qval, ba~name, value = 'pval') 
corr_qval <- as.matrix(corr_qval)
corr_ba <- subset(corr_all, select=c(name, ba, pval))
corr_ba = cast(corr_ba, ba~name, value = 'pval')
corr_ba <- subset(corr_ba, select=c(ba))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba[ba_group$ba == "Dehydro-LCA"] <- "3-oxoLCA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "PBA microbial conjugate"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "SBA microbial derivative"
ba_group <- left_join(corr_ba, ba_group, by=c("ba"))
ba_group <- as.matrix(ba_group)
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])
ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "PBA microbial conjugate",
                                            "Unconjugated SBA", "Host-conjugated SBA", "SBA microbial derivative"))
ha = columnAnnotation("BA category"=ba_group6c,
                   annotation_name_gp = gpar(fontsize = 12),
                   annotation_legend_param = list(
                     title_gp = gpar(fontsize = 12, fontface = "bold"),
                     labels_gp = gpar(fontsize = 12)),
                   col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "PBA microbial conjugate" = "#FF8903",
                                                "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "SBA microbial derivative" = "#0DA5F2")),
                   annotation_name_side = "left",
                   show_legend = FALSE)
svg(file="./figure_generated/corr_ba_food4_msmithii_low_MicroN3studies.svg",width=4,height=9)
p <- Heatmap(t(corr_r), 
             name = "Spearman \ncorrelation",
             col = colorRamp2(c(-0.4, 0, 0.4), 
                              c("#1f65cc","white","#ff1818"),
                              space = "sRGB"),
             heatmap_legend_param = list(at = c(-0.4, 0, 0.4), 
                                         labels = c("-0.4", "0", "0.4")),
             row_title = "Food groups",
             row_title_side = "left",
             column_title = "BA metabolites",
             column_title_side = "bottom",
             column_title_gp = gpar(fontsize = 12),
             column_names_gp = gpar(fontsize = 12),
             row_names_side = "left",
             row_title_gp = gpar(fontsize = 12),
             row_names_gp = gpar(fontsize = 12),
             bottom_annotation=ha,
             show_heatmap_legend = FALSE,
             row_order = row_order_high,     
             column_order = column_order_high,
             show_row_dend = FALSE, 
             show_column_dend = FALSE,
             cell_fun = function(j, i, x, y, w, h, fill) {
               # Create symbols to display
               gb_asterisk = textGrob("*", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_star = textGrob("✪", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_wstar = textGrob("★", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_w_asterisk = convertWidth(grobWidth(gb_asterisk), "mm")
               gb_h_asterisk = convertHeight(grobHeight(gb_asterisk), "mm")
               gb_w_star = convertWidth(grobWidth(gb_star), "mm")
               gb_h_star = convertHeight(grobHeight(gb_star), "mm")
               gb_w_wstar = convertWidth(grobWidth(gb_wstar), "mm")
               gb_h_wstar = convertHeight(grobHeight(gb_wstar), "mm")
               if(corr_qval[j, i] < 0.01) {
                 grid.text("✪", x, y - gb_w_star*0.45 + gb_h_star*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.01 & corr_qval[j, i] < 0.05) {
                 grid.text("★", x, y - gb_w_wstar*0.45 + gb_h_wstar*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.05 & corr_qval[j, i] < 0.1) {
                 grid.text("*", x, y - gb_w_asterisk * 0.75 + gb_h_asterisk*0.2,
                           gp = gpar(fontsize = 17, col = "black", fontfamily = "Arial Unicode MS"))
               }}
)
asterisk_legend <- Legend(labels = c("* FDR p < 0.2"), 
                          at = "*", 
                          legend_gp = gpar(fontsize = 12), 
                          labels_gp = gpar(fontsize = 12))
draw(p, heatmap_legend_list = NULL, annotation_legend_list = NULL)  # Legends are turned off in the heatmap
dev.off()

########################################################################################################
##### corr for 54 nutrients + alcohol + calory intake among all participants: full for supplement ######
########################################################################################################

corr <- function(var, name) {
  food = c(
    "alco", "calor",
    "prot",      "aprot",       "dprot",       "vprot",    "tfat", 
    "afat",      "vfat",        "dfat",        "sat",      "mon", 
    "poly",      "trans",       "pfn3",        "n3fa",     "aofib", 
    "frtaf",     "vegaf",       "crcaf",       "legaf",    "ceraf", 
    "caff",      "carbo",       "pot_carb",    "leg_carb", "frtcb_njs", 
    "vegcb_npl", "sumref_carb", "sum_whgcarb", "sucr",     "fruct", 
    "lact",      "st",          "glu",         "sugtot",   "addsug", 
    "sucral",    "calc",        "calc_",       "dcalc",    "iron", 
    "iron_",     "heme",        "fol",         "folic",    "b12", 
    "b12_",      "choline",     "vitk",        "vitk_",    "vitd", 
    "vitd_",     "dvitd",       "zn",          "vitc"
  )
  ctrl = c("age", "caco", "bmi")
  ba = c(var)
  meta_ba <- as.data.frame(meta_ba)
  meta_ba <- meta_ba[!is.na(meta_ba[, ba]), ]
  corr_result = do.call(rbind,lapply(food, function(i){
    data.frame(food=i, pcor.test(meta_ba[,ba], meta_ba[,i], meta_ba[,ctrl], method="spearman"))
  }))
  corr_result$q.value = p.adjust(corr_result$p.value,method="bonferroni")
  names(corr_result)[names(corr_result) == "estimate"] <- "corr"
  corr_result = subset(corr_result, select=-c(n,gp,Method,statistic))
  corr_result <- corr_result[order(corr_result$p.value),]
  names(corr_result)[names(corr_result) == "p.value"] <- "pval"
  names(corr_result)[names(corr_result) == "q.value"] <- "qval"
  corr_result$ba <- name
  corr_result <- corr_result %>% select(ba, everything())
  return(corr_result)
}
##### among M smithii carriers ######
meta_ba_high <- subset(combined_data, methano2c == 1)
meta_ba <- meta_ba_high
corr_LCA         <- corr(var="lca",         name="LCA")
corr_Glyco_LCA   <- corr(var="glyco_lca",   name="Glyco-LCA")
corr_Tauro_LCA   <- corr(var="tauro_lca",   name="Tauro-LCA")
corr_Dehydro_LCA <- corr(var="dehydro_lca", name="Dehydro-LCA")
corr_Iso_LCA     <- corr(var="iso_lca",     name="Iso-LCA")
corr_Isoallo_LCA <- corr(var="isoallo_lca", name="Isoallo-LCA")
corr_all <- rbind(
  corr_Iso_LCA,     
  corr_Isoallo_LCA, 
  corr_Dehydro_LCA, 
  corr_LCA,         
  corr_Glyco_LCA,
  corr_Tauro_LCA
)
corr_all$var_initials <- gsub('19c', '', corr_all$food)
corr_all$var_initials <- gsub('15av', '', corr_all$var_initials)
corr_all$var_initials <- gsub('15nv', '', corr_all$var_initials)
corr_all$var_initials <- gsub('19logadjc', '', corr_all$var_initials)
food_name <- read.delim("./data_generated/food_name.tsv")
corr_all <- left_join(corr_all, food_name, by="var_initials")
corr_all$ba[corr_all$ba == "Dehydro-LCA"] <- "3-oxoLCA"
corr_r <- subset(corr_all, select=c(ba, name, corr))
corr_r = cast(corr_r, ba~name, value = 'corr') 
corr_r <- as.matrix(corr_r)
corr_qval <- subset(corr_all, select=c(ba, name, pval))
corr_qval = cast(corr_qval, ba~name, value = 'pval') 
corr_qval <- as.matrix(corr_qval)
corr_ba <- subset(corr_all, select=c(name, ba, pval))
corr_ba = cast(corr_ba, ba~name, value = 'pval')
corr_ba <- subset(corr_ba, select=c(ba))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba[ba_group$ba == "Dehydro-LCA"] <- "3-oxoLCA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"
ba_group <- left_join(corr_ba, ba_group, by=c("ba"))
ba_group <- as.matrix(ba_group)
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])
ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))
ha = columnAnnotation("BA category"=ba_group6c,
                      annotation_name_gp = gpar(fontsize = 12),
                      annotation_legend_param = list(
                        title_gp = gpar(fontsize = 12, fontface = "bold"),
                        labels_gp = gpar(fontsize = 12)),
                      col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                   "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")),
                      annotation_name_side = "left",
                      show_legend = FALSE)
svg(file="./figure_generated/corr_ba_nutrient4_msmithii_high_MicroN3studies.svg",width=6.2,height=12)
p <- Heatmap(t(corr_r), 
             name = "Spearman \ncorrelation",
             col = colorRamp2(c(-0.5, 0, 0.3), 
                              c("#007B7D","white","#d5006d"),
                              space = "sRGB"),
             heatmap_legend_param = list(at = c(-0.5, 0, 0.3), 
                                         labels = c("-0.5", "0", "0.3")),
             row_title = "Nutrients",
             row_title_side = "left",
             column_title = "BA metabolites",
             column_title_side = "bottom",
             column_title_gp = gpar(fontsize = 12),
             column_names_gp = gpar(fontsize = 12),
             row_names_side = "left",
             row_title_gp = gpar(fontsize = 12),
             row_names_gp = gpar(fontsize = 12),
             bottom_annotation=ha,
             show_heatmap_legend = FALSE,
             show_row_dend = FALSE, 
             show_column_dend = FALSE,
             cell_fun = function(j, i, x, y, w, h, fill) {
               gb_asterisk = textGrob("*", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_star = textGrob("✪", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_wstar = textGrob("★", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_w_asterisk = convertWidth(grobWidth(gb_asterisk), "mm")
               gb_h_asterisk = convertHeight(grobHeight(gb_asterisk), "mm")
               gb_w_star = convertWidth(grobWidth(gb_star), "mm")
               gb_h_star = convertHeight(grobHeight(gb_star), "mm")
               gb_w_wstar = convertWidth(grobWidth(gb_wstar), "mm")
               gb_h_wstar = convertHeight(grobHeight(gb_wstar), "mm")
               if(corr_qval[j, i] < 0.01) {
                 grid.text("✪", x, y - gb_w_star*0.45 + gb_h_star*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.01 & corr_qval[j, i] < 0.05) {
                 grid.text("★", x, y - gb_w_wstar*0.45 + gb_h_wstar*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.05 & corr_qval[j, i] < 0.1) {
                 grid.text("*", x, y - gb_w_asterisk * 0.75 + gb_h_asterisk*0.2,
                           gp = gpar(fontsize = 17, col = "black", fontfamily = "Arial Unicode MS"))
               }}
)
row_order_high <- row_order(p)  
column_order_high <- column_order(p)  
asterisk_legend <- Legend(labels = c("* FDR p < 0.2"), 
                          at = "*", 
                          legend_gp = gpar(fontsize = 12), 
                          labels_gp = gpar(fontsize = 12))
draw(p, heatmap_legend_list = NULL, annotation_legend_list = NULL, 
     padding = unit(c(2, 58, 2, 2), "mm"))
dev.off()

##### among M smithii non-carriers ######
meta_ba_low  <- subset(combined_data, methano2c == 0)
meta_ba <- meta_ba_low
corr_LCA         <- corr(var="lca",         name="LCA")
corr_Glyco_LCA   <- corr(var="glyco_lca",   name="Glyco-LCA")
corr_Tauro_LCA   <- corr(var="tauro_lca",   name="Tauro-LCA")
corr_Dehydro_LCA <- corr(var="dehydro_lca", name="Dehydro-LCA")
corr_Iso_LCA     <- corr(var="iso_lca",     name="Iso-LCA")
corr_Isoallo_LCA <- corr(var="isoallo_lca", name="Isoallo-LCA")
corr_all <- rbind(
  corr_Iso_LCA,     
  corr_Isoallo_LCA, 
  corr_Dehydro_LCA, 
  corr_LCA,         
  corr_Glyco_LCA,
  corr_Tauro_LCA
)
corr_all$var_initials <- gsub('19c', '', corr_all$food)
corr_all$var_initials <- gsub('15av', '', corr_all$var_initials)
corr_all$var_initials <- gsub('15nv', '', corr_all$var_initials)
corr_all$var_initials <- gsub('19logadjc', '', corr_all$var_initials)
food_name <- read.delim("./data_generated/food_name.tsv")
corr_all <- left_join(corr_all, food_name, by="var_initials")
corr_all$ba[corr_all$ba == "Dehydro-LCA"] <- "3-oxoLCA"
corr_r <- subset(corr_all, select=c(ba, name, corr))
corr_r = cast(corr_r, ba~name, value = 'corr') 
corr_r <- as.matrix(corr_r)
corr_qval <- subset(corr_all, select=c(ba, name, pval))
corr_qval = cast(corr_qval, ba~name, value = 'pval') 
corr_qval <- as.matrix(corr_qval)
corr_ba <- subset(corr_all, select=c(name, ba, pval))
corr_ba = cast(corr_ba, ba~name, value = 'pval')
corr_ba <- subset(corr_ba, select=c(ba))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba[ba_group$ba == "Dehydro-LCA"] <- "3-oxoLCA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"
ba_group <- left_join(corr_ba, ba_group, by=c("ba"))
ba_group <- as.matrix(ba_group)
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])
ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))
ha = columnAnnotation("BA category"=ba_group6c,
                      annotation_name_gp = gpar(fontsize = 12),
                      annotation_legend_param = list(
                        title_gp = gpar(fontsize = 12, fontface = "bold"),
                        labels_gp = gpar(fontsize = 12)),
                      col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                   "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")),
                      annotation_name_side = "left",
                      show_legend = FALSE)
svg(file="./figure_generated/corr_ba_nutrient4_msmithii_low_MicroN3studies.svg",width=6.2,height=12)
p <- Heatmap(t(corr_r), 
             name = "Spearman \ncorrelation",
             col = colorRamp2(c(-0.5, 0, 0.3), 
                              c("#007B7D","white","#d5006d"),
                              space = "sRGB"),
             heatmap_legend_param = list(at = c(-0.5, 0, 0.3), 
                                         labels = c("-0.5", "0", "0.3")),
             row_title = "Nutrients",
             row_title_side = "left",
             column_title = "BA metabolites",
             column_title_side = "bottom",
             column_title_gp = gpar(fontsize = 12),
             column_names_gp = gpar(fontsize = 12),
             row_names_side = "left",
             row_title_gp = gpar(fontsize = 12),
             row_names_gp = gpar(fontsize = 12),
             bottom_annotation=ha,
             show_heatmap_legend = FALSE,
             row_order = row_order_high,     
             column_order = column_order_high,
             show_row_dend = FALSE, 
             show_column_dend = FALSE,
             cell_fun = function(j, i, x, y, w, h, fill) {
               gb_asterisk = textGrob("*", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_star = textGrob("✪", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_wstar = textGrob("★", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_w_asterisk = convertWidth(grobWidth(gb_asterisk), "mm")
               gb_h_asterisk = convertHeight(grobHeight(gb_asterisk), "mm")
               gb_w_star = convertWidth(grobWidth(gb_star), "mm")
               gb_h_star = convertHeight(grobHeight(gb_star), "mm")
               gb_w_wstar = convertWidth(grobWidth(gb_wstar), "mm")
               gb_h_wstar = convertHeight(grobHeight(gb_wstar), "mm")
               if(corr_qval[j, i] < 0.005) {
                 grid.text("✪", x, y - gb_w_star*0.45 + gb_h_star*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.005 & corr_qval[j, i] < 0.01) {
                 grid.text("★", x, y - gb_w_wstar*0.45 + gb_h_wstar*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.01 & corr_qval[j, i] < 0.05) {
                 grid.text("*", x, y - gb_w_asterisk * 0.75 + gb_h_asterisk*0.2,
                           gp = gpar(fontsize = 17, col = "black", fontfamily = "Arial Unicode MS"))
               }}
)
asterisk_legend <- Legend(labels = c("* FDR p < 0.2"), 
                          at = "*", 
                          legend_gp = gpar(fontsize = 12), 
                          labels_gp = gpar(fontsize = 12))
draw(p, heatmap_legend_list = NULL, annotation_legend_list = NULL, 
     padding = unit(c(2, 58, 2, 2), "mm"))  # Add more padding on the left side (last value)
dev.off()

###################################################################################################################
##### corr for 54 nutrients + alcohol + calory intake among all participants: only nutrients for main figure ######
###################################################################################################################

corr <- function(var, name) {
  food = c(
    "tfat",      "afat",        "vfat",        "sat",      "mon", 
    "poly",      "trans",       "pfn3",        "pfn6",     
    "dha",       "epa",         "dpa",         "dfat",
    "prot",      "aprot",       "vprot",       "carbo"
  )
  
  ctrl = c("age", "caco", "bmi")
  ba = c(var)
  meta_ba <- as.data.frame(meta_ba)
  meta_ba <- meta_ba[!is.na(meta_ba[, ba]), ]
  corr_result = do.call(rbind,lapply(food, function(i){
    data.frame(food=i, pcor.test(meta_ba[,ba], meta_ba[,i], meta_ba[,ctrl], method="spearman"))
  }))
  corr_result$q.value = p.adjust(corr_result$p.value,method="bonferroni")
  names(corr_result)[names(corr_result) == "estimate"] <- "corr"
  corr_result = subset(corr_result, select=-c(n,gp,Method,statistic))
  corr_result <- corr_result[order(corr_result$p.value),]
  names(corr_result)[names(corr_result) == "p.value"] <- "pval"
  names(corr_result)[names(corr_result) == "q.value"] <- "qval"
  corr_result$ba <- name
  corr_result <- corr_result %>% select(ba, everything())
  return(corr_result)
}

##### among M smithii carriers ######
meta_ba_high <- subset(combined_data, methano2c == 1)
meta_ba <- meta_ba_high

corr_LCA         <- corr(var="lca",         name="LCA")
corr_Glyco_LCA   <- corr(var="glyco_lca",   name="Glyco-LCA")
corr_Tauro_LCA   <- corr(var="tauro_lca",   name="Tauro-LCA")
corr_Dehydro_LCA <- corr(var="dehydro_lca", name="Dehydro-LCA")
corr_Iso_LCA     <- corr(var="iso_lca",     name="Iso-LCA")
corr_Isoallo_LCA <- corr(var="isoallo_lca", name="Isoallo-LCA")

corr_all <- rbind(
  corr_Iso_LCA,     
  corr_Isoallo_LCA, 
  corr_Dehydro_LCA, 
  corr_LCA,         
  corr_Glyco_LCA,
  corr_Tauro_LCA
)

corr_all$var_initials <- gsub('19c', '', corr_all$food)
corr_all$var_initials <- gsub('15av', '', corr_all$var_initials)
corr_all$var_initials <- gsub('15nv', '', corr_all$var_initials)
corr_all$var_initials <- gsub('19logadjc', '', corr_all$var_initials)
food_name <- read.delim("./data_generated/food_name.tsv")
corr_all <- left_join(corr_all, food_name, by="var_initials")
corr_all$ba[corr_all$ba == "Dehydro-LCA"] <- "3-oxoLCA"
corr_r <- subset(corr_all, select=c(ba, name, corr))
corr_r = cast(corr_r, ba~name, value = 'corr') 
corr_r <- as.matrix(corr_r)
corr_qval <- subset(corr_all, select=c(ba, name, pval))
corr_qval = cast(corr_qval, ba~name, value = 'pval') 
corr_qval <- as.matrix(corr_qval)
corr_ba <- subset(corr_all, select=c(name, ba, pval))
corr_ba = cast(corr_ba, ba~name, value = 'pval')
corr_ba <- subset(corr_ba, select=c(ba))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba[ba_group$ba == "Dehydro-LCA"] <- "3-oxoLCA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"
ba_group <- left_join(corr_ba, ba_group, by=c("ba"))
ba_group <- as.matrix(ba_group)
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])
ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))
ha = columnAnnotation("BA category"=ba_group6c,
                      annotation_name_gp = gpar(fontsize = 12),
                      annotation_legend_param = list(
                        title_gp = gpar(fontsize = 12, fontface = "bold"),
                        labels_gp = gpar(fontsize = 12)),
                      col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                   "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")),
                      annotation_name_side = "left",
                      show_legend = FALSE)
svg(file="./figure_generated/corr_ba_nutrient4_msmithii_high_MicroN3studies_selected.svg",width=3.8,height=4.8)
p <- Heatmap(t(corr_r), 
             name = "Spearman \ncorrelation",
             col = colorRamp2(c(-0.5, 0, 0.3), 
                              c("#007B7D","white","#d5006d"),
                              space = "sRGB"),
             heatmap_legend_param = list(at = c(-0.5, 0, 0.3), 
                                         labels = c("-0.5", "0", "0.3")),
             row_title = "Nutrients",
             row_title_side = "left",
             column_title = "BA metabolites",
             column_title_side = "bottom",
             column_title_gp = gpar(fontsize = 12),
             column_names_gp = gpar(fontsize = 12),
             row_names_side = "left",
             row_title_gp = gpar(fontsize = 12),
             row_names_gp = gpar(fontsize = 12),
             bottom_annotation=ha,
             show_heatmap_legend = FALSE,
             show_row_dend = FALSE, 
             show_column_dend = FALSE,
             cell_fun = function(j, i, x, y, w, h, fill) {
               # Create symbols to display
               gb_asterisk = textGrob("*", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_star = textGrob("✪", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_wstar = textGrob("★", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_w_asterisk = convertWidth(grobWidth(gb_asterisk), "mm")
               gb_h_asterisk = convertHeight(grobHeight(gb_asterisk), "mm")
               gb_w_star = convertWidth(grobWidth(gb_star), "mm")
               gb_h_star = convertHeight(grobHeight(gb_star), "mm")
               gb_w_wstar = convertWidth(grobWidth(gb_wstar), "mm")
               gb_h_wstar = convertHeight(grobHeight(gb_wstar), "mm")
               if(corr_qval[j, i] < 0.01) {
                 grid.text("✪", x, y - gb_w_star*0.45 + gb_h_star*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.01 & corr_qval[j, i] < 0.05) {
                 grid.text("★", x, y - gb_w_wstar*0.45 + gb_h_wstar*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.05 & corr_qval[j, i] < 0.1) {
                 grid.text("*", x, y - gb_w_asterisk * 0.75 + gb_h_asterisk*0.2,
                           gp = gpar(fontsize = 17, col = "black", fontfamily = "Arial Unicode MS"))
               }}
)
row_order_high <- row_order(p)  
column_order_high <- column_order(p)  
print(row_order_high)
print(column_order_high)
asterisk_legend <- Legend(labels = c("* FDR p < 0.2"), 
                          at = "*", 
                          legend_gp = gpar(fontsize = 12), 
                          labels_gp = gpar(fontsize = 12))
draw(p, heatmap_legend_list = NULL, annotation_legend_list = NULL, 
     padding = unit(c(2, 1, 2, 2), "mm"))  # Add more padding on the left side (2nd value)
dev.off()

##### among M smithii non-carriers ######
meta_ba_low  <- subset(combined_data, methano2c == 0)
meta_ba <- meta_ba_low
corr_LCA         <- corr(var="lca",         name="LCA")
corr_Glyco_LCA   <- corr(var="glyco_lca",   name="Glyco-LCA")
corr_Tauro_LCA   <- corr(var="tauro_lca",   name="Tauro-LCA")
corr_Dehydro_LCA <- corr(var="dehydro_lca", name="Dehydro-LCA")
corr_Iso_LCA     <- corr(var="iso_lca",     name="Iso-LCA")
corr_Isoallo_LCA <- corr(var="isoallo_lca", name="Isoallo-LCA")

corr_all <- rbind(
  corr_Iso_LCA,     
  corr_Isoallo_LCA, 
  corr_Dehydro_LCA, 
  corr_LCA,         
  corr_Glyco_LCA,
  corr_Tauro_LCA
)

corr_all$var_initials <- gsub('19c', '', corr_all$food)
corr_all$var_initials <- gsub('15av', '', corr_all$var_initials)
corr_all$var_initials <- gsub('15nv', '', corr_all$var_initials)
corr_all$var_initials <- gsub('19logadjc', '', corr_all$var_initials)
food_name <- read.delim("./data_generated/food_name.tsv")
corr_all <- left_join(corr_all, food_name, by="var_initials")
corr_all$ba[corr_all$ba == "Dehydro-LCA"] <- "3-oxoLCA"
corr_r <- subset(corr_all, select=c(ba, name, corr))
corr_r = cast(corr_r, ba~name, value = 'corr') 
corr_r <- as.matrix(corr_r)
corr_qval <- subset(corr_all, select=c(ba, name, pval))
corr_qval = cast(corr_qval, ba~name, value = 'pval') 
corr_qval <- as.matrix(corr_qval)
corr_ba <- subset(corr_all, select=c(name, ba, pval))
corr_ba = cast(corr_ba, ba~name, value = 'pval')
corr_ba <- subset(corr_ba, select=c(ba))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba[ba_group$ba == "Dehydro-LCA"] <- "3-oxoLCA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"
ba_group <- left_join(corr_ba, ba_group, by=c("ba"))
ba_group <- as.matrix(ba_group)
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])
ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))
ha = columnAnnotation("BA category"=ba_group6c,
                      annotation_name_gp = gpar(fontsize = 12),
                      annotation_legend_param = list(
                        title_gp = gpar(fontsize = 12, fontface = "bold"),
                        labels_gp = gpar(fontsize = 12)),
                      col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                   "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")),
                      annotation_name_side = "left",
                      show_legend = FALSE)
svg(file="./figure_generated/corr_ba_nutrient4_msmithii_low_MicroN3studies_selected.svg",width=3.8,height=4.8)
p <- Heatmap(t(corr_r), 
             name = "Spearman \ncorrelation",
             col = colorRamp2(c(-0.5, 0, 0.3), 
                              c("#007B7D","white","#d5006d"),
                              space = "sRGB"),
             heatmap_legend_param = list(at = c(-0.5, 0, 0.3), 
                                         labels = c("-0.5", "0", "0.3")),
             row_title = "Nutrients",
             row_title_side = "left",
             column_title = "BA metabolites",
             column_title_side = "bottom",
             column_title_gp = gpar(fontsize = 12),
             column_names_gp = gpar(fontsize = 12),
             row_names_side = "left",
             row_title_gp = gpar(fontsize = 12),
             row_names_gp = gpar(fontsize = 12),
             bottom_annotation=ha,
             #heatmap_legend_param = list(title = NULL, show = FALSE),
             show_heatmap_legend = FALSE,
             row_order = row_order_high,     
             column_order = column_order_high,
             show_row_dend = FALSE, 
             show_column_dend = FALSE,
             cell_fun = function(j, i, x, y, w, h, fill) {
               # Create symbols to display
               gb_asterisk = textGrob("*", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_star = textGrob("✪", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_wstar = textGrob("★", gp = gpar(fontsize = 30, col = "black", fontfamily = "Arial Unicode MS"))
               gb_w_asterisk = convertWidth(grobWidth(gb_asterisk), "mm")
               gb_h_asterisk = convertHeight(grobHeight(gb_asterisk), "mm")
               gb_w_star = convertWidth(grobWidth(gb_star), "mm")
               gb_h_star = convertHeight(grobHeight(gb_star), "mm")
               gb_w_wstar = convertWidth(grobWidth(gb_wstar), "mm")
               gb_h_wstar = convertHeight(grobHeight(gb_wstar), "mm")
               if(corr_qval[j, i] < 0.005) {
                 grid.text("✪", x, y - gb_w_star*0.45 + gb_h_star*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.005 & corr_qval[j, i] < 0.01) {
                 grid.text("★", x, y - gb_w_wstar*0.45 + gb_h_wstar*0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (corr_qval[j, i] >= 0.01 & corr_qval[j, i] < 0.05) {
                 grid.text("*", x, y - gb_w_asterisk * 0.75 + gb_h_asterisk*0.2,
                           gp = gpar(fontsize = 17, col = "black", fontfamily = "Arial Unicode MS"))
               }}
)
asterisk_legend <- Legend(labels = c("* FDR p < 0.2"), 
                          at = "*", 
                          legend_gp = gpar(fontsize = 12), 
                          labels_gp = gpar(fontsize = 12))
draw(p, heatmap_legend_list = NULL, annotation_legend_list = NULL, 
     padding = unit(c(2, 1, 2, 2), "mm"))  # Add more padding on the left side (last value)
dev.off()
