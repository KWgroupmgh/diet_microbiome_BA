
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)

rawdata <- read_excel("./PREPARE/data/stool_metabolomics/23_0330_SON_PREPARE_C18-neg.xlsx")
data <- rawdata
data <- data.frame(data)
data <- data[-c(1:6), ]
colnames(data) <- data[1, ]
data <- data[-1, ]
data <- data[!is.na(data$Metabolite), ]
data <- data[, -c(1:6)]
data <- data %>%
  mutate(across(-Metabolite, ~ as.numeric(as.character(.))))
data <- as.data.frame(data)
row.names(data) <- data$Metabolite
data <- subset(data,select=-c(Metabolite, PREFA01, PREFB01, PREFA02, PREFB02, PREFA03, PREFB03, PREFA04, PREFB04, PREFA05, PREFB05, PREFA06, PREFB06, PREFA07, PREFB07, PREFA08, PREFB08))
data <- data.frame(t(data))

ba_data <- subset(data,select=c(
  Cholic.acid,                   Glycocholic.acid,           Leucocholic.acid,                            Phenylalanocholic.acid,   Tyrosocholic.acid,
  Chenodeoxycholic.acid,         Glycochenodeoxycholic.acid, Taurochenodeoxycholic.acid,                  Deoxycholic.acid,         Glycodeoxycholic.acid,
  Taurodeoxycholic.acid,         X7.Ketodeoxycholic.acid,    Lithocholic.acid,                            Glycolithocholic.acid,    Isolithocholic.acid,
  Isolithocholic.acid.1,         Dehydrolithocholic.acid,    Hyodeoxycholic.acid.or.Ursodeoxycholic.acid, Glycoursodeoxycholic.acid))
                       
ba_data <- ba_data %>% 
  rename("Iso_LCA"        = "Isolithocholic.acid"                        ,        
         "Leuco_CA"       = "Leucocholic.acid"                           ,          
         "Phenylalano_CA" = "Phenylalanocholic.acid"                     , 
         "Tyroso_CA"      = "Tyrosocholic.acid"                          , 
         "Dehydro_LCA"    = "Dehydrolithocholic.acid"                    ,    
         "LCA"            = "Lithocholic.acid"                           ,        
         "CDCA"           = "Chenodeoxycholic.acid"                      ,     
         "DCA"            = "Deoxycholic.acid"                           ,       
         "UDCA"           = "Hyodeoxycholic.acid.or.Ursodeoxycholic.acid", 
         "Keto_DCA"       = "X7.Ketodeoxycholic.acid"                    , 
         "CA"             = "Cholic.acid"                                ,            
         "Glyco_LCA"      = "Glycolithocholic.acid"                      , 
         "Glyco_CDCA"     = "Glycochenodeoxycholic.acid"                 , 
         "Glyco_DCA"      = "Glycodeoxycholic.acid"                      ,   
         "Glyco_UDCA"     = "Glycoursodeoxycholic.acid"                  , 
         "Glyco_CA"       = "Glycocholic.acid"                           ,       
         "Tauro_CDCA"     = "Taurochenodeoxycholic.acid"                 , 
         "Tauro_DCA"      = "Taurodeoxycholic.acid"                      )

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
ba_data$sample_id <- rownames(ba_data)
ba_data <- ba_data %>% select(sample_id, everything())
write.table(ba_data, file = "./PREPARE/data_generated/ba_data_PREPARE.tsv", row.names=FALSE, sep="\t")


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
sum(is.na(meta_pre$bmi) | meta_pre$bmi == "") # 0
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
ba_data<- read.delim("./PREPARE/data_generated/ba_data_PREPARE.tsv")
ba_data$study_id <- sprintf("%03d", as.numeric(substr(ba_data$sample_id, 2, 4)))
meta_ba <- merge(meta_pre, ba_data, by = "study_id", all.x = TRUE)
meta_ba <- meta_ba[!is.na(meta_ba$sample_id), ]
write.table(meta_ba, file = "./PREPARE/data_generated/meta_ba_PREPARE.tsv", row.names=FALSE, sep="\t")
