
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)

data <- read.csv(file="./mbs/data_generated/mdata_c18neg_mbs.csv")
metab_blood <- data
row.names(metab_blood) <- metab_blood$X
ba_data <- subset(metab_blood,select=c(
  HMDB0000619, HMDB0000036, HMDB0000138,           
  HMDB0000637, HMDB0000518, HMDB0000951,      
  HMDB0000626, HMDB0000631, HMDB0000896,     
  HMDB0000761, HMDB0000698,
  HMDB0000874, HMDB0000708))
ba_data <- ba_data %>% 
  rename("CA"         = "HMDB0000619",
         "Glyco_CA"   = "HMDB0000138",
         "Tauro_CA"   = "HMDB0000036",
         
         "CDCA"       = "HMDB0000518",
         "Glyco_CDCA" = "HMDB0000637",
         "Tauro_CDCA" = "HMDB0000951",
         
         "DCA"        = "HMDB0000626",
         "Glyco_DCA"  = "HMDB0000631",
         "Tauro_DCA"  = "HMDB0000896",
         
         "LCA"        = "HMDB0000761",
         "Glyco_LCA"  = "HMDB0000698",
         
         "Glyco_UDCA" = "HMDB0000708",
         "Tauro_UDCA" = "HMDB0000874")

colnames(ba_data)

ba_data <- ba_data %>% mutate_if(is.character, as.numeric)
colnames(ba_data)[colSums(is.na(ba_data)) > 0] 
ba_data <- ba_data %>% mutate_if(is.numeric, ~replace(., is.na(.), min(., na.rm = TRUE)/2)) 
colnames(ba_data)[colSums(is.na(ba_data)) > 0]
ba_data_log <- log10(ba_data) 
ba_data_logz <- sapply(ba_data_log, function(ba_data_log) (ba_data_log-mean(ba_data_log))/sd(ba_data_log))
colnames(ba_data) <- paste(colnames(ba_data),"abs",sep="_")
colnames(ba_data_log) <- paste(colnames(ba_data_log),"log",sep="_")
colnames(ba_data_logz) <- paste(colnames(ba_data_logz),"logz",sep="_")
ba_data <- cbind(ba_data, ba_data_log, ba_data_logz)

#### absolute level ####
ba_data$Unconjugated_PBA_abs <- ba_data$CA_abs        +ba_data$CDCA_abs           
ba_data$Conjugated_PBA_abs   <- ba_data$Glyco_CA_abs  +ba_data$Tauro_CA_abs       +ba_data$Glyco_CDCA_abs  +ba_data$Tauro_CDCA_abs 
ba_data$Unconjugated_SBA_abs <- ba_data$DCA_abs       +ba_data$LCA_abs            
ba_data$Conjugated_SBA_abs   <- ba_data$Glyco_DCA_abs +ba_data$Tauro_DCA_abs      +ba_data$Glyco_LCA_abs   +ba_data$Glyco_UDCA_abs +ba_data$Tauro_UDCA_abs

ba_data$PBA_all_abs          <- ba_data$Unconjugated_PBA_abs +ba_data$Conjugated_PBA_abs 
ba_data$SBA_all_abs          <- ba_data$Unconjugated_SBA_abs +ba_data$Conjugated_SBA_abs 
ba_data$BA_all_abs           <- ba_data$PBA_all_abs +ba_data$SBA_all_abs      

#### log transformed ####
ba_data$Unconjugated_PBA_log <- ba_data$CA_log        +ba_data$CDCA_log           
ba_data$Conjugated_PBA_log   <- ba_data$Glyco_CA_log  +ba_data$Tauro_CA_log       +ba_data$Glyco_CDCA_log  +ba_data$Tauro_CDCA_log 
ba_data$Unconjugated_SBA_log <- ba_data$DCA_log       +ba_data$LCA_log            
ba_data$Conjugated_SBA_log   <- ba_data$Glyco_DCA_log +ba_data$Tauro_DCA_log      +ba_data$Glyco_LCA_log   +ba_data$Glyco_UDCA_log +ba_data$Tauro_UDCA_log

ba_data$PBA_all_log          <- ba_data$Unconjugated_PBA_log +ba_data$Conjugated_PBA_log 
ba_data$SBA_all_log          <- ba_data$Unconjugated_SBA_log +ba_data$Conjugated_SBA_log
ba_data$BA_all_log           <- ba_data$PBA_all_log +ba_data$SBA_all_log

#### log and z score transformed ####
ba_data$Unconjugated_PBA_logz <- ba_data$CA_logz        +ba_data$CDCA_logz           
ba_data$Conjugated_PBA_logz   <- ba_data$Glyco_CA_logz  +ba_data$Tauro_CA_logz       +ba_data$Glyco_CDCA_logz  +ba_data$Tauro_CDCA_logz 
ba_data$Unconjugated_SBA_logz <- ba_data$DCA_logz       +ba_data$LCA_logz            
ba_data$Conjugated_SBA_logz   <- ba_data$Glyco_DCA_logz +ba_data$Tauro_DCA_logz      +ba_data$Glyco_LCA_logz   +ba_data$Glyco_UDCA_logz +ba_data$Tauro_UDCA_logz

ba_data$PBA_all_logz          <- ba_data$Unconjugated_PBA_logz +ba_data$Conjugated_PBA_logz 
ba_data$SBA_all_logz          <- ba_data$Unconjugated_SBA_logz +ba_data$Conjugated_SBA_logz
ba_data$BA_all_logz           <- ba_data$PBA_all_logz +ba_data$SBA_all_logz
ba_data <- tibble::rownames_to_column(ba_data, "id")
ba_data$id <- substr(ba_data$id, start = 1, stop = 6)
ba_data$id <- as.character(as.numeric(ba_data$id))
colnames(ba_data)
meta_nhs2<-read.csv(file="./data_generated/nhs2_main.csv")
meta_nhs2$id <- as.character(as.numeric(meta_nhs2$id))
meta_ba<-inner_join(ba_data, meta_nhs2, by="id")
colnames(meta_ba)
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
meta_ba$age13 <- as.numeric(meta_ba$age13)
meta_ba <- meta_ba %>% mutate(across(where(is.numeric), ~replace_na(., median(., na.rm=TRUE)))) #impute na with column median
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
#character(0)
n_occur <- data.frame(table(meta_ba$id))
n_occur[n_occur$Freq > 1,]
meta_ba <- distinct(meta_ba, id, .keep_all = TRUE) 
rownames(meta_ba)<-meta_ba$id

ttax_rpk <- subset(meta_ba, select=c(marg15c,
                                     pizza15c,
                                     beer15c,
                                     tea15c,
                                     mayo15c,
                                     dress15c,
                                     promeat15c,
                                     redmeat15c,
                                     orgmeat15c,
                                     fish15c,
                                     poult15c,
                                     eggs15c,
                                     butter15c,
                                     lowdai15c,
                                     highdai15c,
                                     wine15c,
                                     liquor15c,
                                     coffee15c,
                                     fruit15c,
                                     fruju15c,
                                     cruveg15c,
                                     yelveg15c,
                                     tomato15c,
                                     leafveg15c,
                                     legume15c,
                                     othveg15c,
                                     potato15c,
                                     french15c,
                                     wholeg15c,
                                     refing15c,
                                     sugdrk15c,
                                     lowdrk15c,
                                     snack15c,
                                     nuts15c,
                                     crmsoup15c,
                                     sweets15c,
                                     condim15c,
                                     olv15c,
                                     ooil15c,
                                     garl15c,
                                     onio15c))

ttax_rpk_rel_bc <- vegdist(ttax_rpk, "bray")
mod <- cmdscale(ttax_rpk_rel_bc, eig = T)
pcoap <- data.frame(mod$points)
colnames(pcoap)[colnames(pcoap) == "X1"] <- "X1_food"
colnames(pcoap)[colnames(pcoap) == "X2"] <- "X2_food"
pcoap$id<-rownames(pcoap)
mod$eig[1]/sum(mod$eig)
mod$eig[2]/sum(mod$eig)
meta_ba$id <- as.character(as.numeric(meta_ba$id))
pcoap$id <- as.character(as.numeric(pcoap$id))
meta_ba<-inner_join(meta_ba, pcoap, by="id")
meta_crp <- read.csv("./mbs/data_generated/mbs_meta_biomarker.csv", header = TRUE, sep = ",")
meta_crp <- meta_crp[meta_crp$samplenum == 2 & meta_crp$crp > 0, ]
meta_crp$id <- as.character(meta_crp$id)
meta_ba_crp <- inner_join(meta_ba, meta_crp, by="id")
rownames(meta_ba_crp)<-meta_ba_crp$id
write.table(meta_ba, file = "./data_generated/meta_ba_blood_mbs.tsv", row.names=FALSE, sep="\t")
