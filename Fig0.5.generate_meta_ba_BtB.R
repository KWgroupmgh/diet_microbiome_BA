
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)
library(xml2)

######################################
#### Diversticulitis data batch 1 ####
######################################

rawdata <- read.csv("./BtB/BtB_data/MBX/b2b_C18_neg_counts.csv")
data <- rawdata
anno <- read.csv("./BtB/BtB_data/MBX/b2b_C18_neg_annotation.csv")
anno <- subset(anno, select=c(Compound_ID, Metabolite))
data <- left_join(data, anno, by = "Compound_ID")
data <- data[data$Metabolite != "", ]
rownames(data) <- data$Metabolite
data <- subset(data, select=-c(Compound_ID, Metabolite))
data <- data.frame(t(data))
data <- data[!grepl("PREF", row.names(data)),]
data <- data[!grepl("ScalingSample", row.names(data)),]
colnames(data)

ba_data <- subset(data,select=c(
  Isolithocholic.acid,     Isoallolithocholic.acid,                            Leucocholic.acid,                                       Phenylalanocholic.acid, Tyrosocholic.acid,
  X3.Oxolithocholic.acid,  Lithocholic.acid,                                   Chenodeoxycholic.acid,                                  Deoxycholic.acid,       Hyodeoxycholic.acid.Ursodeoxycholic.acid,              
  X7.Ketodeoxycholic.acid, alpha.Muricholic.acid,                              Cholic.acid,                                            Glycolithocholic.acid,  Glycochenodeoxycholic.acid,                             
  Glycodeoxycholic.acid,   Glycoursodeoxycholic.acid,                          Glycocholic.acid,                                       Taurolithocholic.acid,  Taurochenodeoxycholic.acid,                             
  Taurodeoxycholic.acid,   Taurohyodeoxycholic.acid.Tauroursodeoxycholic.acid, Tauro.alpha.muricholic.acid.Tauro.beta.muricholic.acid, Taurocholic.acid))

ba_data <- ba_data %>% 
  rename("Iso_LCA"        = "Isolithocholic.acid"                                   , # HMDB0000717       
         "Isoallo_LCA"    = "Isoallolithocholic.acid"                               , # HMDB0000713
         "Leuco_CA"       = "Leucocholic.acid"                                      ,          
         "Phenylalano_CA" = "Phenylalanocholic.acid"                                , 
         "Tyroso_CA"      = "Tyrosocholic.acid"                                     , 
         "Dehydro_LCA"    = "X3.Oxolithocholic.acid"                                , # HMDB0001286   
         "LCA"            = "Lithocholic.acid"                                      ,        
         "CDCA"           = "Chenodeoxycholic.acid"                                 ,     
         "DCA"            = "Deoxycholic.acid"                                      ,       
         "UDCA"           = "Hyodeoxycholic.acid.Ursodeoxycholic.acid"              , 
         "Keto_DCA"       = "X7.Ketodeoxycholic.acid"                               , # HMDB0000391   
         "alpha_MCA"      = "alpha.Muricholic.acid"                                 ,  
         "CA"             = "Cholic.acid"                                           ,            
         "Glyco_LCA"      = "Glycolithocholic.acid"                                 , 
         "Glyco_CDCA"     = "Glycochenodeoxycholic.acid"                            , 
         "Glyco_DCA"      = "Glycodeoxycholic.acid"                                 ,   
         "Glyco_UDCA"     = "Glycoursodeoxycholic.acid"                             , 
         "Glyco_CA"       = "Glycocholic.acid"                                      ,       
         "Tauro_LCA"      = "Taurolithocholic.acid"                                 ,
         "Tauro_CDCA"     = "Taurochenodeoxycholic.acid"                            , 
         "Tauro_DCA"      = "Taurodeoxycholic.acid"                                 ,   
         "Tauro_UDCA"     = "Taurohyodeoxycholic.acid.Tauroursodeoxycholic.acid"    , 
         "Tauro_MCA"      = "Tauro.alpha.muricholic.acid.Tauro.beta.muricholic.acid",   
         "Tauro_CA"       = "Taurocholic.acid"                                       )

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
ba_data$Unconjugated_PBA_abs <- ba_data$CA_abs        +ba_data$CDCA_abs           +ba_data$alpha_MCA_abs   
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
ba_data$Unconjugated_PBA_log <- ba_data$CA_log        +ba_data$CDCA_log           +ba_data$alpha_MCA_log   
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
ba_data$Unconjugated_PBA_logz <- ba_data$CA_logz        +ba_data$CDCA_logz           +ba_data$alpha_MCA_logz   
ba_data$Conjugated_PBA_logz   <- ba_data$Glyco_CA_logz  +ba_data$Tauro_CA_logz       +ba_data$Glyco_CDCA_logz  +ba_data$Tauro_CDCA_logz +ba_data$Tauro_MCA_logz
ba_data$Reconjugated_PBA_logz <- ba_data$Leuco_CA_logz  +ba_data$Phenylalano_CA_logz +ba_data$Tyroso_CA_logz
ba_data$Unconjugated_SBA_logz <- ba_data$DCA_logz       +ba_data$LCA_logz            +ba_data$UDCA_logz
ba_data$Conjugated_SBA_logz   <- ba_data$Glyco_DCA_logz +ba_data$Tauro_DCA_logz      +ba_data$Glyco_LCA_logz   +ba_data$Tauro_LCA_logz  +ba_data$Glyco_UDCA_logz +ba_data$Tauro_UDCA_logz
ba_data$SBA_derivatives_logz  <- ba_data$Keto_DCA_logz  +ba_data$Iso_LCA_logz        +ba_data$Isoallo_LCA_logz +ba_data$Dehydro_LCA_logz
ba_data$SBA_derivatives2_logz <- ba_data$Isoallo_LCA_logz    +ba_data$Dehydro_LCA_logz

ba_data$PBA_all_logz          <- ba_data$Unconjugated_PBA_logz +ba_data$Conjugated_PBA_logz +ba_data$Reconjugated_PBA_logz
ba_data$SBA_all_logz          <- ba_data$Unconjugated_SBA_logz +ba_data$Conjugated_SBA_logz +ba_data$SBA_derivatives_logz
ba_data$BA_all_logz           <- ba_data$PBA_all_logz +ba_data$SBA_all_logz

ba_data$SAMPLEID <- row.names(ba_data)
idkey <- read.delim(file="./BtB/BtB_data/idkey/meta_df.tsv")
idkey$SAMPLEID <- idkey$barcode_metabolomics
idkey$disease <- idkey$cohort
idkey$caco <- idkey$case
table(idkey$disease)
table(idkey$caco)
idkey <- subset(idkey, select=c(SAMPLEID, alias_id, disease, caco))
ba_data<-inner_join(ba_data, idkey, by="SAMPLEID")
table(ba_data$disease)
idkey2 <- read.csv(file="./BtB/BtB_data/idkey/b2b_ids_keys.csv")
ba_data1<-inner_join(ba_data, idkey2, by="alias_id")
table(ba_data1$disease)

meta_nhs2<-read.csv(file="./data_generated/micron_meta.csv")
meta_ba<-inner_join(ba_data1, meta_nhs2, by="id")
table(meta_ba$disease)
colnames(meta_ba)
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
sum(is.na(meta_ba$disease)) #[1] 44
sum(is.na(meta_ba$alco)) #[1] 1
sum(is.na(meta_ba$calor)) #[1] 1
sum(is.na(meta_ba$prot)) #[1] 1
sum(is.na(meta_ba$aprot)) #[1] 1
sum(is.na(meta_ba$dprot)) #[1] 1
sum(is.na(meta_ba$vprot)) #[1] 1
sum(is.na(meta_ba$tfat)) #[1] 1
sum(is.na(meta_ba$afat)) #[1] 1
sum(is.na(meta_ba$vfat)) #[1] 1
sum(is.na(meta_ba$dfat)) #[1] 1
sum(is.na(meta_ba$sat)) #[1] 1

sum(is.na(meta_ba$mon)) #[1] 1
sum(is.na(meta_ba$poly)) #[1] 1
sum(is.na(meta_ba$trans)) #[1] 1
sum(is.na(meta_ba$pfn3)) #[1] 1
sum(is.na(meta_ba$pfn6)) #[1] 1
sum(is.na(meta_ba$n3fa)) #[1] 1
sum(is.na(meta_ba$epa)) #[1] 1
sum(is.na(meta_ba$dpa)) #[1] 1
sum(is.na(meta_ba$dha)) #[1] 1
sum(is.na(meta_ba$epa)) #[1] 1
sum(is.na(meta_ba$aofib)) #[1] 1
sum(is.na(meta_ba$frtaf)) #[1] 1
sum(is.na(meta_ba$vegaf)) #[1] 1
sum(is.na(meta_ba$crcaf)) #[1] 1
sum(is.na(meta_ba$legaf)) #[1] 1
sum(is.na(meta_ba$ceraf)) #[1] 1
sum(is.na(meta_ba$caff)) #[1] 1

sum(is.na(meta_ba$carbo)) #[1] 1
sum(is.na(meta_ba$pot_carb)) #[1] 1
sum(is.na(meta_ba$leg_carb)) #[1] 1
sum(is.na(meta_ba$frtcb_njs)) #[1] 1
sum(is.na(meta_ba$vegcb_npl)) #[1] 1
sum(is.na(meta_ba$sumref_carb)) #[1] 1
sum(is.na(meta_ba$sum_whgcarb)) #[1] 1
sum(is.na(meta_ba$sucr)) #[1] 1
sum(is.na(meta_ba$fruct)) #[1] 1
sum(is.na(meta_ba$lact)) #[1] 1
sum(is.na(meta_ba$st)) #[1] 1
sum(is.na(meta_ba$glu)) #[1] 1

sum(is.na(meta_ba$sugtot)) #[1] 1
sum(is.na(meta_ba$addsug)) #[1] 1
sum(is.na(meta_ba$sucral)) #[1] 1
sum(is.na(meta_ba$calc)) #[1] 1
sum(is.na(meta_ba$calc_)) #[1] 1
sum(is.na(meta_ba$dcalc)) #[1] 1
sum(is.na(meta_ba$iron)) #[1] 1
sum(is.na(meta_ba$iron_)) #[1] 1
sum(is.na(meta_ba$heme)) #[1] 1
sum(is.na(meta_ba$fol)) #[1] 1
sum(is.na(meta_ba$folic)) #[1] 1
sum(is.na(meta_ba$b12)) #[1] 1

sum(is.na(meta_ba$b12_)) #[1] 1
sum(is.na(meta_ba$choline)) #[1] 1
sum(is.na(meta_ba$vitk)) #[1] 1
sum(is.na(meta_ba$vitk_)) #[1] 1
sum(is.na(meta_ba$vitd)) #[1] 1
sum(is.na(meta_ba$vitd_)) #[1] 1
sum(is.na(meta_ba$dvitd)) #[1] 1
sum(is.na(meta_ba$zn)) #[1] 1
sum(is.na(meta_ba$vitc)) #[1] 1

meta_ba <- meta_ba %>% mutate_if(is.numeric, ~replace(., is.na(.), median(., na.rm = TRUE))) #impute na with median in each column
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0] #show column names with na
n_occur <- data.frame(table(meta_ba$id))
n_occur[n_occur$Freq > 1,]
#Var1 Freq
#3   401600    2
#79  450826    2
#121 485114    2
#421 708425    2
#450 721816    2
#472 731677    2
#495 739774    2
#552 763400    2
#562 770045    2
#641 820515    2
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
write.table(meta_ba, file = "./data_generated/meta_ba_BtB.tsv", row.names=FALSE, sep="\t")
