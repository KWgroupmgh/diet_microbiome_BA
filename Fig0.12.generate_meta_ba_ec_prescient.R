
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
tax_rpk_species <-   read.table( "./PRESCIENT/prescient_data/microbiome/ecs_relab_rename.tsv",
                                 sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")
rownames(tax_rpk_species) <- tax_rpk_species$"# Gene Family"
tax_rpk_species <- tax_rpk_species[, -1]
tax_rpk_unstra <- tax_rpk_species[!grepl("\\|", rownames(tax_rpk_species)),]
t_relab1<-as.data.frame(t(tax_rpk_unstra))
t_relab1<-t_relab1[, colSums(t_relab1)!=0]
tax_rpk_unstra <- t_relab1
colnames(tax_rpk_unstra) <- paste("ec", colnames(tax_rpk_unstra), sep = "__")
tax_rpk_species <- tax_rpk_unstra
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

# to create meta_ec in PRESCIENT
meta_nhs2<-read.csv(file="./data_generated/micron_meta.csv")
meta_pwy <- inner_join(tax_rpk_species, meta_nhs2, by="id")
colnames(meta_pwy)[colSums(is.na(meta_pwy)) > 0]#show column names with na
sum(is.na(meta_pwy$sucral)) #2
sum(is.na(meta_pwy$bmi)) #1
meta_pwy <- meta_pwy %>% mutate(across(where(is.numeric), ~replace_na(., median(., na.rm=TRUE)))) #impute na with column median
colnames(meta_pwy)[colSums(is.na(meta_pwy)) > 0]#show column names with na
#character(0)
meta_ba <- read.delim("./data_generated/prescient_meta_ba.tsv")
meta_ba_pwy <- inner_join(tax_rpk_species, meta_ba, by="id")
write.table(meta_pwy, file = "./data_generated/prescient_meta_ec.tsv", row.names=FALSE, sep="\t")
write.table(meta_ba_pwy, file = "./data_generated/prescient_meta_ba_ec.tsv", row.names=FALSE, sep="\t")