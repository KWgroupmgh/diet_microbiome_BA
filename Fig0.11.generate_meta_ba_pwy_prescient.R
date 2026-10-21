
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
tax_rpk_species <-   read.table( "./PRESCIENT/prescient_data/microbiome/pathabundance_relab.tsv",
                                 sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")

rownames(tax_rpk_species) <- tax_rpk_species$"# Pathway"
tax_rpk_species <- tax_rpk_species[, -1]
tax_rpk_unstra <- tax_rpk_species[!grepl("\\|", rownames(tax_rpk_species)),]
t_relab1<-as.data.frame(t(tax_rpk_unstra))
t_relab1<-t_relab1[, colSums(t_relab1)!=0]
t_relab1<-t_relab1[,order(-colSums(t_relab1))]

# QC DNA pathway data: orthoganal filtering
dna.pwy.qc <- t_relab1[,c(),drop=F]

for (i in seq_len(ncol(t_relab1)))
{
  good <- T
  for (j in seq_len(ncol(dna.pwy.qc)))
  {
    if (abs(cor.test(t_relab1 [, i], dna.pwy.qc[, j], na.rm=TRUE)$estimate) > 0.9)
    {
      good <- F
    }
  }
  if (good)
  {
    dna.pwy.qc <- cbind(dna.pwy.qc, t_relab1 [, i])
    colnames(dna.pwy.qc)[ncol(dna.pwy.qc)] <-
      colnames(t_relab1)[i]
  }
}
tax_rpk_unstra <- dna.pwy.qc
colnames(tax_rpk_unstra) <- paste("p", colnames(tax_rpk_unstra), sep = "__")

rownames(tax_rpk_unstra) <- substr(rownames(tax_rpk_unstra), 1, 10)
tax_rpk_unstra$Client.Sample.ID <- rownames(tax_rpk_unstra)
idkey <- read.csv(file="./PRESCIENT/prescient_data/microbiome/prescient_keymap.csv")
colnames(idkey)[colnames(idkey) == "UniqueID"] <- "Client.Sample.ID"
colnames(idkey)[colnames(idkey) == "n2id"] <- "id"
tax_rpk_unstra<-inner_join(tax_rpk_unstra, idkey, by="Client.Sample.ID")
caco <- read.csv(file="./PRESCIENT/prescient_data/nhs2_4.csv")
caco <- subset(caco, select = c(cstatus, id))
caco <- caco[!duplicated(caco$id), ]
colnames(caco)[colnames(caco) == "id"] <- "Client.Sample.ID"
tax_rpk_unstra<-left_join(tax_rpk_unstra, caco, by="Client.Sample.ID")
n_occur <- data.frame(table(tax_rpk_unstra$id))
n_occur[n_occur$Freq > 1,]
#[1] Var1 Freq
#<0 rows> (or 0-length row.names)

# to create meta_pwy in PRESCIENT
meta_nhs2<-read.csv(file="./data_generated/micron_meta.csv")
meta_pwy <- inner_join(tax_rpk_unstra, meta_nhs2, by="id")
colnames(meta_pwy)[colSums(is.na(meta_pwy)) > 0]#show column names with na
sum(is.na(meta_pwy$sucral)) #2
sum(is.na(meta_pwy$bmi)) #1
meta_pwy <- meta_pwy %>% mutate(across(where(is.numeric), ~replace_na(., median(., na.rm=TRUE)))) #impute na with column median
colnames(meta_pwy)[colSums(is.na(meta_pwy)) > 0]#show column names with na
#character(0)
meta_ba <- read.delim("./data_generated/prescient_meta_ba.tsv")
meta_ba_pwy <- inner_join(tax_rpk_unstra, meta_ba, by="id")
write.table(meta_pwy, file = "./data_generated/prescient_meta_pwy.tsv", row.names=FALSE, sep="\t")
write.table(meta_ba_pwy, file = "./data_generated/prescient_meta_ba_pwy.tsv", row.names=FALSE, sep="\t")
tax_rpk_species <- as.data.frame(t(tax_rpk_species))
tax_rpk_species$id <- rownames(tax_rpk_species)
meta_ba_species<-inner_join(tax_rpk_species, meta_ba, by="id")
rownames(meta_ba_species)<-meta_ba_species$id
write.table(meta_ba_species, file = "./data_generated/prescient_meta_ba_pwy_full.tsv", row.names=FALSE, sep="\t")
