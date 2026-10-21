
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)
library(data.table)

rawdata <- read_excel("./PRESCIENT/prescient_data/metabolome/metabolon_data/HARV-0102-20PHML+DATA_TABLES.xlsx", sheet = "Log Transformed Data")
data <- rawdata
id_key <- read_excel("./PRESCIENT/prescient_data/metabolome/metabolon_data/HARV-0102-20PHML+DATA_TABLES.xlsx", sheet = "Sample Meta Data")
id_key <- subset(id_key, select=c(PARENT_SAMPLE_NAME, CLIENT_SAMPLE_ID))
id_key <- id_key %>% filter(grepl("^HARV", PARENT_SAMPLE_NAME))
data <- inner_join(data, id_key, by="PARENT_SAMPLE_NAME")
data <- as.data.frame(data)
rownames(data) <- data$CLIENT_SAMPLE_ID
data <- subset(data, select=-c(PARENT_SAMPLE_NAME, CLIENT_SAMPLE_ID))
data1 <- as.data.frame(t(data))
data1$CHEM_ID <- rownames(data1)

chem_id <- read_excel("./PRESCIENT/prescient_data/metabolome/metabolon_data/HARV-0102-20PHML+DATA_TABLES.xlsx", sheet = "Chemical Annotation")
chem_id <- chem_id %>% filter(grepl("Bile Acid", SUB_PATHWAY))
chem_id <- subset(chem_id, select=c(CHEM_ID, CHEMICAL_NAME))
chem_id$CHEM_ID <- as.character(chem_id$CHEM_ID)
data2 <- inner_join(data1, chem_id, by="CHEM_ID")
data2 <- as.data.frame(data2)
rownames(data2) <- data2$CHEMICAL_NAME
data2 <- subset(data2, select=-c(CHEM_ID, CHEMICAL_NAME))
ba_data <- as.data.frame(t(data2))
colnames(ba_data)

ba_data <- ba_data %>% 
  rename("CA_logz"                         = "cholate",
         "DCA_logz"                        = "deoxycholate",
         "Glyco_CA_logz"                   = "glycocholate"          ,
         "LCA_logz"                        = "lithocholate"          ,
         "CDCA_logz"                       = "chenodeoxycholate"     ,
         "UDCA_logz"                       = "ursodeoxycholate"       ,
         "Glyco_CDCA_logz"                 = "glycochenodeoxycholate",
         "Tauro_CDCA_logz"                 = "taurochenodeoxycholate",
         "Tauro_CA_logz"                   = "taurocholate"      ,
         "Tauro_DCA_logz"                  = "taurodeoxycholate"     ,
         "Glyco_DCA_logz"                  = "glycodeoxycholate"     ,
         "3_Dehydro_CA_logz"               = "3-dehydrocholate"     ,
         "Keto_DCA_logz"                   = "7-ketodeoxycholate"   ,
         "Glyco_LCA_logz"                  = "glycolithocholate"     ,
         "Tauro_LCA_logz"                  = "taurolithocholate"     ,
         "Dehydro_LCA_logz"                = "dehydrolithocholate"   ,
         "6_OxoLCA_logz"                   = "6-oxolithocholate"   ,
         "7_Keto_LCA_logz"                 = "7-ketolithocholate"   ,
         "7_12_diKeto-LCA_logz"            = "7,12-diketolithocholate"   ,
         "12_Dehydro-CA_logz"              = "12-dehydrocholate"   ,
         "gamma_MCA_logz"                  = "hyocholate (gamma-muricholate)"   ,
         "Glyco_LCA_sulfate_logz"          = "glycolithocholate sulfate*"   ,
         "Tauro_LCA_3_sulfate_logz"        = "taurolithocholate 3-sulfate"   ,
         "Glyco_cholenate_sulfate_logz"    = "glycocholenate sulfate*"   ,
         "Tauro_cholenate_sulfate_logz"    = "taurocholenate sulfate*"   ,
         "Iso_UDCA_logz"                   = "isoursodeoxycholate"       ,
         "Glyco_UDCA_logz"                 = "glycoursodeoxycholate" ,
         "Tauro_UDCA_logz"                 = "tauroursodeoxycholate" , 
         "UCA_logz"                        = "ursocholate"       ,
         "Tauro_HDCA_logz"                 = "taurohyodeoxycholic acid"       ,
         "Glyco_HCA_logz"                  = "glycohyocholate"       ,
         "Tauro_HCA_logz"                  = "taurohyocholate*"       ,
         "3beta_hydroxy_5_cholenoate_logz" = "3beta-hydroxy-5-cholenoate"       ,
         "CA_sulfate_logz"                 = "cholate sulfate"   ,
         "DCA_3_sulfate_logz"              = "deoxycholic acid 3-sulfate"   ,
         "Glyco_CA_sulfate_logz"           = "glycocholate sulfate"   ,
         "Glyco_CDCA_3_sulfate_logz"       = "glycochenodeoxycholate 3-sulfate"   ,
         "Glyco_DCA_3_sulfate_logz"        = "glycodeoxycholate 3-sulfate"   ,
         "Tauro_DCA_3_sulfate_logz"        = "taurodeoxycholic acid 3-sulfate"   ,
         "UDCA_sulfate_logz"               = "ursodeoxycholate sulfate (1)"   ,
         "Iso_HDCA_logz"                   = "isohyodeoxycholate"   ,
         "Glyco_beta_MCA_logz"             = "glyco-beta-muricholate**"      ,
         "DCA_glucuronide_logz"            = "deoxycholic acid glucuronide"      ,
         "Glyco_UDCA_sulfate_1_logz"       = "glycoursodeoxycholic acid sulfate (1)"   ,
         "LCA_sulfate_1_logz"              = "lithocholate sulfate (1)"   ,
         "LCA_sulfate_2_logz"              = "lithocholic acid sulfate (2)"   ,
         "Tauro_UDCA_sulfate_1_logz"       = "tauroursodeoxycholic acid sulfate (1)"   ,
         "Tauro_UDCA_sulfate_2_logz"       = "tauroursodeoxycholic acid sulfate (2)"   ,
         "12_Keto_LCA_logz"                = "12-ketolithocholate"   ,
         "3_Dehydro_DCA_logz"              = "3-dehydrodeoxycholate"   ,
         "Tauro_CDCA_3_sulfate_logz"       = "taurochenodeoxycholic acid 3-sulfate"   ,
         "Iso_UDCA_sulfate_logz"           = "isoursodeoxycholate sulfate (1)"   ,
         "CDCA_sulfate_1_logz"             = "chenodeoxycholic acid sulfate (1)"   ,
         "CDCA_sulfate_2_logz"             = "chenodeoxycholic acid sulfate (2)"   ,
         "DCA_12_sulfate_logz"             = "deoxycholic acid 12-sulfate*"   ,
         "Isoallo_LCA_logz"                = "isoallolithocholic acid"   )
sort(colnames(ba_data))

#### log and z score transformed ####
ba_data$Unconjugated_PBA_logz <- ba_data$CA_logz        +ba_data$CDCA_logz           +ba_data$gamma_MCA_logz   
ba_data$Conjugated_PBA_logz   <- ba_data$Glyco_CA_logz  +ba_data$Tauro_CA_logz       +ba_data$Glyco_CDCA_logz  +ba_data$Tauro_CDCA_logz +ba_data$Glyco_beta_MCA_logz
ba_data$Reconjugated_PBA_logz <- 0
ba_data$Unconjugated_SBA_logz <- ba_data$DCA_logz       +ba_data$LCA_logz            +ba_data$UDCA_logz
ba_data$Conjugated_SBA_logz   <- ba_data$Glyco_DCA_logz +ba_data$Tauro_DCA_logz      +ba_data$Glyco_LCA_logz   +ba_data$Tauro_LCA_logz  +ba_data$Glyco_UDCA_logz +ba_data$Tauro_UDCA_logz
ba_data$SBA_derivatives_logz  <- ba_data$Keto_DCA_logz  +ba_data$Isoallo_LCA_logz    +ba_data$Dehydro_LCA_logz
ba_data$SBA_derivatives2_logz <- ba_data$Isoallo_LCA_logz    +ba_data$Dehydro_LCA_logz

ba_data$PBA_all_logz          <- ba_data$Unconjugated_PBA_logz +ba_data$Conjugated_PBA_logz +ba_data$Reconjugated_PBA_logz
ba_data$SBA_all_logz          <- ba_data$Unconjugated_SBA_logz +ba_data$Conjugated_SBA_logz +ba_data$SBA_derivatives_logz
ba_data$BA_all_logz           <- ba_data$PBA_all_logz +ba_data$SBA_all_logz

colnames(ba_data)[colSums(is.na(ba_data)) > 0] #show column names with na
#character(0) #indicating no na any more
ba_data$Client.Sample.ID <- row.names(ba_data)
idkey <- read.csv(file="./PRESCIENT/prescient_data/metabolome/metabolon_data/metabolon_manifest_with_RD_batch_and_caco.csv")
idkey <- subset(idkey, select=c(Client.Sample.ID, ID, caco, matchid, type))
ba_data<-inner_join(ba_data, idkey, by="Client.Sample.ID")
ba_data <- ba_data %>% rename("id"="ID")
n_occur <- data.frame(table(ba_data$id))
n_occur[n_occur$Freq > 1,]
#Var1 Freq
#4   406269    2
#17  434104    2
#29  459999    2
#60  522710    2
#84  564165    2
#113 620556    2
#142 687992    2
#147 697202    2
#157 737341    2
#197 900380    2
# there are 10 pairs of duplicated id, average each pair
ba_data_id <- subset(ba_data, select=c(id, caco, matchid, type))
ba_data_id <- unique(ba_data_id)
ba_data <- subset(ba_data, select=-c(Client.Sample.ID, caco, matchid, type))
colnames(ba_data)[colnames(ba_data) == 'id'] <- 'subject_id' #for the next step of average duplicates because many var names include 'id'
keys <- colnames(ba_data)[grepl("subject_id",colnames(ba_data))]
X <- as.data.table(ba_data)
ba_data <- X[,lapply(.SD,mean),keys]
ba_data <- as.data.frame(ba_data)
colnames(ba_data)[colnames(ba_data) == 'subject_id'] <- 'id'
ba_data<-inner_join(ba_data, ba_data_id, by="id")

# to merge main cohort metadata
meta_nhs2<-read.csv(file="./data_generated/micron_meta.csv")
meta_ba<-inner_join(ba_data, meta_nhs2, by="id")
colnames(meta_ba)
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
sum(is.na(meta_ba$sucral)) #1
sum(is.na(meta_ba$bmi)) #1
meta_ba <- meta_ba %>% mutate(across(where(is.numeric), ~replace_na(., median(., na.rm=TRUE)))) #impute na with column median
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
#character(0)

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
write.table(meta_ba, file = "./data_generated/prescient_meta_ba.tsv", row.names=FALSE, sep="\t")
