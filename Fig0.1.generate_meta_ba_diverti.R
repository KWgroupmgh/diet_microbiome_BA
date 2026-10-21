rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)

######################################
#### Diversticulitis data batch 1 ####
######################################

rawdata <- read_excel("./raw_data/Divert_batch1/22_0916_MICRO-N_diverticulitis_C18-neg.xlsx")
data <- rawdata
data <- data.frame(t(data))
row.names(data) <- data$X6
data <- data.frame(t(data))
data <- subset(data,select=-c(Method, Compound_ID, MZ, RT, HMDB_ID, HMDB_ID_specificity..1.match..2.representative., PREFA01, PREFB01))
data <- data.frame(t(data))
data <- subset(data,select=-c(X1,X2,X3,X4,X5,X6))
data <- data.frame(t(data))
data <- data[!is.na(data$Metablite),]
row.names(data) <- data$Metablite
data <- subset(data,select=-c(Metablite))
data <- data.frame(t(data))
data <- data[!grepl("PREF", row.names(data)),]

ba_data <- subset(data,select=c(
  Isolithocholic.acid,        Isoallolithocholic.acid, Leucocholic.acid,          Phenylalanocholic.acid, Tyrosocholic.acid, 
  Dehydrolithocholic.acid,    Lithocholic.acid,        Chenodeoxycholic.acid,     Deoxycholic.acid,       Hyodeoxycholic.acid, 
  X7.Ketodeoxycholic.acid,    alpha.Muricholic.acid,   beta.Muricholic.acid,      Cholic.acid,            Glycolithocholic.acid, 
  Glycochenodeoxycholic.acid, Glycodeoxycholic.acid,   Glycoursodeoxycholic.acid, Glycocholic.acid,       Taurolithocholic.acid,
  Taurochenodeoxycholic.acid, Taurodeoxycholic.acid,   Tauroursodeoxycholic.acid, Tauromuricholic.acid,   Taurocholic.acid))

ba_data <- ba_data %>% 
  rename("Iso_LCA"        = "Isolithocholic.acid"       , # HMDB0000717       
         "Isoallo_LCA"    = "Isoallolithocholic.acid"   , # HMDB0000713
         "Leuco_CA"       = "Leucocholic.acid"          ,          
         "Phenylalano_CA" = "Phenylalanocholic.acid"    , 
         "Tyroso_CA"      = "Tyrosocholic.acid"         , 
         "Dehydro_LCA"    = "Dehydrolithocholic.acid"   , # HMDB0001286   
         "LCA"            = "Lithocholic.acid"          ,        
         "CDCA"           = "Chenodeoxycholic.acid"     ,     
         "DCA"            = "Deoxycholic.acid"          ,       
         "UDCA"           = "Hyodeoxycholic.acid"       , 
         "Keto_DCA"       = "X7.Ketodeoxycholic.acid"   , # HMDB0000391   
         "alpha_MCA"      = "alpha.Muricholic.acid"     ,  
         "beta_MCA"       = "beta.Muricholic.acid"      ,      
         "CA"             = "Cholic.acid"               ,            
         "Glyco_LCA"      = "Glycolithocholic.acid"     , 
         "Glyco_CDCA"     = "Glycochenodeoxycholic.acid", 
         "Glyco_DCA"      = "Glycodeoxycholic.acid"     ,   
         "Glyco_UDCA"     = "Glycoursodeoxycholic.acid" , 
         "Glyco_CA"       = "Glycocholic.acid"          ,       
         "Tauro_LCA"      = "Taurolithocholic.acid"     ,
         "Tauro_CDCA"     = "Taurochenodeoxycholic.acid", 
         "Tauro_DCA"      = "Taurodeoxycholic.acid"     ,   
         "Tauro_UDCA"     = "Tauroursodeoxycholic.acid" , 
         "Tauro_MCA"      = "Tauromuricholic.acid"      ,   
         "Tauro_CA"       = "Taurocholic.acid"          )

colnames(ba_data)
ba_data <- ba_data %>% mutate_if(is.character, as.numeric)#transform all cols from character to numeric
colnames(ba_data)[colSums(is.na(ba_data)) > 0] #show column names with na
sum(is.na(ba_data$Leuco_CA)) #[1] 1
sum(is.na(ba_data$Phenylalano_CA)) #[1] 1
sum(is.na(ba_data$UDCA)) #[1] 1
sum(is.na(ba_data$beta_MCA)) #[1] 11
sum(is.na(ba_data$Tauro_LCA)) #[1] 3
sum(is.na(ba_data$Tauro_MCA)) #[1] 59
ba_data <- ba_data %>% mutate_if(is.numeric, ~replace(., is.na(.), min(., na.rm = TRUE)/2)) #impute na with minimum/2 in each column
colnames(ba_data)[colSums(is.na(ba_data)) > 0] 
ba_data_log <- log10(ba_data) 
ba_data_logz <- sapply(ba_data_log, function(ba_data_log) (ba_data_log-mean(ba_data_log))/sd(ba_data_log))

colnames(ba_data) <- paste(colnames(ba_data),"abs",sep="_")
colnames(ba_data_log) <- paste(colnames(ba_data_log),"log",sep="_")
colnames(ba_data_logz) <- paste(colnames(ba_data_logz),"logz",sep="_")
ba_data <- cbind(ba_data, ba_data_log, ba_data_logz)

#### absolute level ####
ba_data$Unconjugated_PBA_abs <- ba_data$CA_abs        +ba_data$CDCA_abs           +ba_data$alpha_MCA_abs   +ba_data$beta_MCA_abs
ba_data$Conjugated_PBA_abs   <- ba_data$Glyco_CA_abs  +ba_data$Tauro_CA_abs       +ba_data$Glyco_CDCA_abs  +ba_data$Tauro_CDCA_abs +ba_data$Tauro_MCA_abs
ba_data$Reconjugated_PBA_abs <- ba_data$Leuco_CA_abs  +ba_data$Phenylalano_CA_abs +ba_data$Tyroso_CA_abs
ba_data$Unconjugated_SBA_abs <- ba_data$DCA_abs       +ba_data$LCA_abs            +ba_data$UDCA_abs
ba_data$Conjugated_SBA_abs   <- ba_data$Glyco_DCA_abs +ba_data$Tauro_DCA_abs      +ba_data$Glyco_LCA_abs   +ba_data$Tauro_LCA_abs  +ba_data$Glyco_UDCA_abs +ba_data$Tauro_UDCA_abs
ba_data$SBA_derivatives_abs  <- ba_data$Keto_DCA_abs  +ba_data$Iso_LCA_abs        +ba_data$Isoallo_LCA_abs +ba_data$Dehydro_LCA_abs
ba_data$SBA_derivatives2_abs <- ba_data$Isoallo_LCA_abs    +ba_data$Dehydro_LCA_abs

ba_data$PBA_all_abs          <- ba_data$Unconjugated_PBA_abs +ba_data$Conjugated_PBA_abs +ba_data$Reconjugated_PBA_abs
ba_data$SBA_all_abs          <- ba_data$Unconjugated_SBA_abs +ba_data$Conjugated_SBA_abs +ba_data$SBA_derivatives_abs
ba_data$BA_all_abs           <- ba_data$PBA_all_abs +ba_data$SBA_all_abs      

#### log transformed ####
ba_data$Unconjugated_PBA_log <- ba_data$CA_log        +ba_data$CDCA_log           +ba_data$alpha_MCA_log   +ba_data$beta_MCA_log
ba_data$Conjugated_PBA_log   <- ba_data$Glyco_CA_log  +ba_data$Tauro_CA_log       +ba_data$Glyco_CDCA_log  +ba_data$Tauro_CDCA_log +ba_data$Tauro_MCA_log
ba_data$Reconjugated_PBA_log <- ba_data$Leuco_CA_log  +ba_data$Phenylalano_CA_log +ba_data$Tyroso_CA_log
ba_data$Unconjugated_SBA_log <- ba_data$DCA_log       +ba_data$LCA_log            +ba_data$UDCA_log
ba_data$Conjugated_SBA_log   <- ba_data$Glyco_DCA_log +ba_data$Tauro_DCA_log      +ba_data$Glyco_LCA_log   +ba_data$Tauro_LCA_log  +ba_data$Glyco_UDCA_log +ba_data$Tauro_UDCA_log
ba_data$SBA_derivatives_log  <- ba_data$Keto_DCA_log  +ba_data$Iso_LCA_log        +ba_data$Isoallo_LCA_log +ba_data$Dehydro_LCA_log
ba_data$SBA_derivatives2_log <- ba_data$Isoallo_LCA_log    +ba_data$Dehydro_LCA_log

ba_data$PBA_all_log          <- ba_data$Unconjugated_PBA_log +ba_data$Conjugated_PBA_log +ba_data$Reconjugated_PBA_log
ba_data$SBA_all_log          <- ba_data$Unconjugated_SBA_log +ba_data$Conjugated_SBA_log +ba_data$SBA_derivatives_log
ba_data$BA_all_log           <- ba_data$PBA_all_log +ba_data$SBA_all_log

#### log and z score transformed ####
ba_data$Unconjugated_PBA_logz <- ba_data$CA_logz        +ba_data$CDCA_logz           +ba_data$alpha_MCA_logz   +ba_data$beta_MCA_logz
ba_data$Conjugated_PBA_logz   <- ba_data$Glyco_CA_logz  +ba_data$Tauro_CA_logz       +ba_data$Glyco_CDCA_logz  +ba_data$Tauro_CDCA_logz +ba_data$Tauro_MCA_logz
ba_data$Reconjugated_PBA_logz <- ba_data$Leuco_CA_logz  +ba_data$Phenylalano_CA_logz +ba_data$Tyroso_CA_logz
ba_data$Unconjugated_SBA_logz <- ba_data$DCA_logz       +ba_data$LCA_logz            +ba_data$UDCA_logz
ba_data$Conjugated_SBA_logz   <- ba_data$Glyco_DCA_logz +ba_data$Tauro_DCA_logz      +ba_data$Glyco_LCA_logz   +ba_data$Tauro_LCA_logz  +ba_data$Glyco_UDCA_logz +ba_data$Tauro_UDCA_logz
ba_data$SBA_derivatives_logz  <- ba_data$Keto_DCA_logz  +ba_data$Iso_LCA_logz        +ba_data$Isoallo_LCA_logz +ba_data$Dehydro_LCA_logz
ba_data$SBA_derivatives2_logz <- ba_data$Isoallo_LCA_logz    +ba_data$Dehydro_LCA_logz

ba_data$PBA_all_logz          <- ba_data$Unconjugated_PBA_logz +ba_data$Conjugated_PBA_logz +ba_data$Reconjugated_PBA_logz
ba_data$SBA_all_logz          <- ba_data$Unconjugated_SBA_logz +ba_data$Conjugated_SBA_logz +ba_data$SBA_derivatives_logz
ba_data$BA_all_logz           <- ba_data$PBA_all_logz +ba_data$SBA_all_logz

colnames(ba_data)
ba_data$SAMPLEID <- row.names(ba_data)
idkey <- read.csv(file="./raw_data/Divert_batch1/idkey/id_sampleid_mbx.csv")
ba_data<-inner_join(ba_data, idkey, by="SAMPLEID")
caco <- read.csv(file="./raw_data/Divert_batch1/idkey/caco_matrix.csv")
caco$id <- substr(caco$id,1,6)
caco$id <- as.numeric(caco$id)
ba_data<-inner_join(ba_data, caco, by="id")

meta_nhs2<-read.csv(file="./data_generated/micron_meta.csv")
meta_ba<-inner_join(ba_data, meta_nhs2, by="id")

colnames(meta_ba)
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
sum(is.na(meta_ba$lastbm))#1
meta_ba$lastbm[is.na(meta_ba$lastbm)] <- median(meta_ba$lastbm, na.rm = TRUE)
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
#character(0)

n_occur <- data.frame(table(meta_ba$id))
n_occur[n_occur$Freq > 1,]
#Var1 Freq
#73  568046    2
#98  620785    2
#107 640855    2
#128 689113    2
#157 748749    2
# there are 5 pairs of duplicated id, average each pair
meta_ba <- distinct(meta_ba, id, .keep_all = TRUE) # Remove rows duplicated in id, because meta_ba includes several character columns that can't be averaged, so just remove duplicated id

rownames(meta_ba)<-meta_ba$id

ttax_rpk <- subset(meta_ba, select=c(marg,
                                     pizza,
                                     beer,
                                     tea,
                                     mayo,
                                     dress,
                                     promeat,
                                     redmeat,
                                     orgmeat,
                                     fish,
                                     poult,
                                     eggs,
                                     butter,
                                     lowdai,
                                     highdai,
                                     wine,
                                     liquor,
                                     coffee,
                                     fruit,
                                     fruju,
                                     cruveg,
                                     yelveg,
                                     tomato,
                                     leafveg,
                                     legume,
                                     othveg,
                                     potato,
                                     french,
                                     wholeg,
                                     refing,
                                     sugdrk,
                                     lowdrk,
                                     snack,
                                     nuts,
                                     crmsoup,
                                     sweets,
                                     condim,
                                     olv,
                                     ooil,
                                     garl,
                                     onio))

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

write.table(meta_ba, file = "./data_generated/meta_ba.tsv", row.names=FALSE, sep="\t")
