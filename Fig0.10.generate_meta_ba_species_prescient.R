
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(viridis)
library(ggplot2)
library(grid)
library(tidyverse)
library(cowplot)
library(data.table)

# read in taxonomy data
tax_rpk_name <-   read.table( "./PRESCIENT/prescient_data/microbiome/Prescient_metaphlanv4.0.2_taxonomic_profiles.tsv",
                              sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")
tax_rpk_name <- tax_rpk_name %>% rename("taxonomy"="# taxonomy")
tax_rpk_name<-tax_rpk_name %>%
  separate(taxonomy, c("kingdom",       "phylum",        "class" ,        "order",         "family",        "genus" ,        "species" ,      "strain"), 
           sep = '\\|', remove = TRUE)

tax_rpk_species <- subset(tax_rpk_name,!is.na(species) & is.na(strain))
rownames(tax_rpk_species)<-tax_rpk_species$species
tax_rpk_species<-tax_rpk_species[,-c(1:8)]

# generate list of species after abundance/prevalence filtering
# since this file is scaled to 100, i am keeping bugs with >10% prevalence and 0.01 abundance (i.e. .0001*100 when relab is scaled 0-1 and not 0-100)
dim(tax_rpk_species[apply(tax_rpk_species, 1, function(bug) sum(bug >= 0.01) >= 0.1*ncol(tax_rpk_species)), ])
tax_rpk_species <- tax_rpk_species[ apply(tax_rpk_species, 1, function(bug) sum(bug >= 0.01) >= 0.1*ncol(tax_rpk_species)), ]
species_list <- rownames(tax_rpk_species)
tax_rpk_species <- as.data.frame(t(tax_rpk_species))
rownames(tax_rpk_species) <- substr(rownames(tax_rpk_species), 1, 10)
tax_rpk_species$Client.Sample.ID <- rownames(tax_rpk_species)
idkey <- read.csv(file="./PRESCIENT/prescient_data/microbiome/prescient_keymap.csv")
colnames(idkey)[colnames(idkey) == "UniqueID"] <- "Client.Sample.ID"
colnames(idkey)[colnames(idkey) == "n2id"] <- "id"
tax_rpk_species<-inner_join(tax_rpk_species, idkey, by="Client.Sample.ID")
caco <- read.csv(file="./PRESCIENT/prescient_data/nhs2_4.csv")
caco <- subset(caco, select = c(cstatus, id))
caco <- caco[!duplicated(caco$id), ]
colnames(caco)[colnames(caco) == "id"] <- "Client.Sample.ID"
tax_rpk_species<-left_join(tax_rpk_species, caco, by="Client.Sample.ID")
n_occur <- data.frame(table(tax_rpk_species$id))
n_occur[n_occur$Freq > 1,]
#[1] Var1 Freq
#<0 rows> (or 0-length row.names)
# there are 10 pairs of duplicated id, average each pair
# to create meta_species in PRESCIENT
meta_nhs2<-read.csv(file="./data_generated/micron_meta.csv")
meta_species <- inner_join(tax_rpk_species, meta_nhs2, by="id")
colnames(meta_species)[colSums(is.na(meta_species)) > 0]#show column names with na
sum(is.na(meta_species$sucral)) #2
sum(is.na(meta_species$bmi)) #1
meta_species <- meta_species %>% mutate(across(where(is.numeric), ~replace_na(., median(., na.rm=TRUE)))) #impute na with column median
colnames(meta_species)[colSums(is.na(meta_species)) > 0]#show column names with na
#character(0)
meta_ba <- read.delim("./data_generated/prescient_meta_ba.tsv")
meta_ba_species <- inner_join(tax_rpk_species, meta_ba, by="id")
write.table(meta_species,    file = "./data_generated/prescient_meta_species.tsv", row.names=FALSE, sep="\t")
write.table(meta_ba_species, file = "./data_generated/prescient_meta_ba_species.tsv", row.names=FALSE, sep="\t")
