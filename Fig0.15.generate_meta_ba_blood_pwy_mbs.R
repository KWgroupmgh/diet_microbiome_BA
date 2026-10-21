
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
tax_rpk_species <-   read.table( "./mbs/bb4_data/from_yujia/humann4_mbs_pathabundance.tsv",
                                 sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")
rownames(tax_rpk_species) <- tax_rpk_species$"# Pathway HUMAnN v4.0"
tax_rpk_species <- tax_rpk_species[, -1]
ttax_rpk <- as.data.frame(t(tax_rpk_species))
ttax_rpk$stool_id<-substr(rownames(ttax_rpk), 0, 10)
keys <- colnames(ttax_rpk)[grepl('stool_id',colnames(ttax_rpk))]
X <- as.data.table(ttax_rpk)
ttax_rpk <- X[,lapply(.SD,mean),keys]
ttax_rpk <- as.data.frame(ttax_rpk)
rownames(ttax_rpk)<-ttax_rpk$stool_id
ttax_rpk<-subset(ttax_rpk, select=-c(stool_id))
tax_rpk_species <- as.data.frame(t(ttax_rpk))
tax_rpk_unstra <- tax_rpk_species[!grepl("\\|", rownames(tax_rpk_species)),]
t_relab1<-as.data.frame(t(tax_rpk_unstra))
t_relab1<-t_relab1[, colSums(t_relab1)!=0]
tax_rpk_unstra <- t_relab1
colnames(tax_rpk_unstra) <- paste("p", colnames(tax_rpk_unstra), sep = "__")
tax_rpk_unstra$stool_id <- rownames(tax_rpk_unstra)
idkey<-read.csv(file= "./mbs/data_generated/NHS2MBSidkey.csv")
ttax_rpk<-inner_join(tax_rpk_unstra, idkey, by="stool_id")
meta_nhs2<-read.csv(file="./data_generated/nhs2_main.csv")
meta_ba<-left_join(ttax_rpk, meta_nhs2, by="id")
colnames(meta_ba)
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
meta_ba$age13 <- as.numeric(meta_ba$age13)
meta_ba <- meta_ba %>% mutate(across(where(is.numeric), ~replace_na(., median(., na.rm=TRUE)))) #impute na with column median
colnames(meta_ba)[colSums(is.na(meta_ba)) > 0]#show column names with na
meta_crp <- read.csv("./mbs/data_generated/mbs_meta_biomarker.csv", header = TRUE, sep = ",")
meta_diet_crp_pwy_unstra<-inner_join(meta_ba, meta_crp, by="stool_id")
dim(meta_diet_crp_pwy_unstra)##[1] 817 1260
rownames(meta_diet_crp_pwy_unstra)<-meta_diet_crp_pwy_unstra$stool_id
write.table(meta_diet_crp_pwy_unstra, file = "./mbs/data_generated/mbs_diet_ba_crp_pwy_unstra_bb4.tsv", row.names=FALSE, sep="\t")
