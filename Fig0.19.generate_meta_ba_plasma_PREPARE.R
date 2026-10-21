
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)

rawdata_plasma <- read_excel("./PREPARE/data/plasma_metabolomics/25_0320_SON_PREPARE_plasma_C18-neg.xlsx")
data <- rawdata_plasma
data <- data.frame(data)
data <- data[-c(1:7), ]
colnames(data) <- data[1, ]
data <- data[-1, ]
data <- data[!is.na(data$Metabolite), ]
row.names(data) <- data$Metabolite
data <- data[, -(1:7)]
data <- data[, !grepl("^PREF", colnames(data))]
data <- data.frame(t(data))

ba_data <- subset(data,select=c(
  Cholic.acid,           Glycocholic.acid,      Chenodeoxycholic.acid,   Glycochenodeoxycholic.acid,                  Taurochenodeoxycholic.acid, 
  Deoxycholic.acid,      Glycodeoxycholic.acid, Taurodeoxycholic.acid,   X7.Ketodeoxycholic.acid,                     Lithocholic.acid,                            
  Glycolithocholic.acid, Isolithocholic.acid,   Dehydrolithocholic.acid, Hyodeoxycholic.acid.or.Ursodeoxycholic.acid, Glycoursodeoxycholic.acid,
  Taurohyodeoxycholic.acid.or.Tauroursodeoxycholic.acid))

ba_data <- ba_data %>% 
  rename(
    "CA"             = "Cholic.acid"                                ,
    "Glyco_CA"       = "Glycocholic.acid"                           ,
    "CDCA"           = "Chenodeoxycholic.acid"                      ,
    "Glyco_CDCA"     = "Glycochenodeoxycholic.acid"                 ,
    "Tauro_CDCA"     = "Taurochenodeoxycholic.acid"                 ,
    "DCA"            = "Deoxycholic.acid"                           ,
    "Glyco_DCA"      = "Glycodeoxycholic.acid"                      ,
    "Tauro_DCA"      = "Taurodeoxycholic.acid"                      ,
    "Keto_DCA"       = "X7.Ketodeoxycholic.acid"                    ,
    "LCA"            = "Lithocholic.acid"                           ,
    "Glyco_LCA"      = "Glycolithocholic.acid"                      ,
    "Iso_LCA"        = "Isolithocholic.acid"                        ,
    "Dehydro_LCA"    = "Dehydrolithocholic.acid"                    ,
    "UDCA"           = "Hyodeoxycholic.acid.or.Ursodeoxycholic.acid",
    "Glyco_UDCA"     = "Glycoursodeoxycholic.acid"                  ,
    "Tauro_UDCA"     = "Taurohyodeoxycholic.acid.or.Tauroursodeoxycholic.acid"                  
  )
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
colnames(ba_data)
ba_before <- ba_data[grepl("^A", rownames(ba_data)), ]
ba_after <- ba_data[grepl("^B", rownames(ba_data)), ]
ba_data <- ba_data %>% select(sample_id, everything())
write.table(ba_data, file = "./PREPARE/data_generated/ba_data_plasma_PREPARE.tsv", row.names=FALSE, sep="\t")

meta_pre <- read.csv("./PREPARE/data/questionnaire_and_nutritional/PREPARE_full data set_01-06-2023_FULLYdeidentified.csv", check.names = FALSE)
meta_pre <- subset(meta_pre, select=c(study_id, age, gender, bmi, cigarettes, antibiotic_date, probiotics_use))
meta_pre$study_id <- substr(meta_pre$study_id, 1, 3) 
sum(is.na(meta_pre$study_id) | meta_pre$study_id == "") 
meta_pre$study_id <- sprintf("%03d", as.numeric(meta_pre$study_id)) 
sum(is.na(meta_pre$age) | meta_pre$age == "") 
sum(is.na(meta_pre$gender) | meta_pre$gender == "") 
sum(is.na(meta_pre$bmi) | meta_pre$bmi == "") 
meta_pre$bmi[meta_pre$bmi == ""] <- NA
meta_pre$bmi <- as.numeric(meta_pre$bmi)
meta_pre$bmi[is.na(meta_pre$bmi)] <- median(meta_pre$bmi, na.rm = TRUE)
sum(is.na(meta_pre$bmi) | meta_pre$bmi == "") 
sum(is.na(meta_pre$cigarettes) | meta_pre$cigarettes == "") 
meta_pre$cigarettes[meta_pre$cigarettes == ""] <- NA
meta_pre$cigarettes <- as.numeric(meta_pre$cigarettes)
meta_pre$cigarettes[is.na(meta_pre$cigarettes)] <- 2
sum(is.na(meta_pre$cigarettes) | meta_pre$cigarettes == "") 
sum(is.na(meta_pre$antibiotic_date) | meta_pre$antibiotic_date == "") 
meta_pre$antibi_use <- ifelse(meta_pre$antibiotic_date != "" & !is.na(meta_pre$antibiotic_date), 1, 0)
meta_pre$antibi_use <- as.numeric(meta_pre$antibi_use)
sum(is.na(meta_pre$antibi_use) | meta_pre$antibi_use == "") 
sum(is.na(meta_pre$probiotics_use) | meta_pre$probiotics_use == "") 
meta_pre$probiotics_use[meta_pre$probiotics_use == ""] <- NA
meta_pre$probiotics_use <- as.numeric(meta_pre$probiotics_use)
meta_pre$probiotics_use[is.na(meta_pre$probiotics_use) | meta_pre$probiotics_use == 2] <- 0
sum(is.na(meta_pre$probiotics_use) | meta_pre$probiotics_use == "") 
meta_pre <- subset(meta_pre, select=c(study_id, age, gender, bmi, cigarettes, antibi_use, probiotics_use))
ba_data<- read.delim("./PREPARE/data_generated/ba_data_plasma_PREPARE.tsv")
ba_data$study_id <- sprintf("%03d", as.numeric(substr(ba_data$sample_id, 2, 4)))
meta_ba <- merge(meta_pre, ba_data, by = "study_id", all.x = TRUE)
meta_ba <- meta_ba[!is.na(meta_ba$sample_id), ]
write.table(meta_ba, file = "./PREPARE/data_generated/meta_ba_plasma_PREPARE.tsv", row.names=FALSE, sep="\t")
