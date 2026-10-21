
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(viridis)
library(ggplot2)
library(grid)
library(tidyverse)
library(cowplot)

# read in taxonomy data
tax_rpk_species <-   read.table( "./mlvs/bb4_data/pathabundance_relab.tsv",
                                 sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")

rownames(tax_rpk_species) <- tax_rpk_species$"# Pathway"
tax_rpk_species <- tax_rpk_species[, -1]
ttax_rpk <- as.data.frame(t(tax_rpk_species))
rownames(ttax_rpk) <- substr(rownames(ttax_rpk), 1, 13)
tax_rpk_species <- as.data.frame(t(ttax_rpk))
tax_rpk_unstra <- tax_rpk_species[!grepl("\\|", rownames(tax_rpk_species)),]
t_relab1<-as.data.frame(t(tax_rpk_unstra))
t_relab1<-t_relab1[, colSums(t_relab1)!=0]
tax_rpk_unstra <- t_relab1
colnames(tax_rpk_unstra) <- paste("p", colnames(tax_rpk_unstra), sep = "__")
tax_rpk_unstra$mid <- rownames(tax_rpk_unstra)
meta_med<-read.csv(file= "./mlvs/data_generated/meta_ffq_8612_biomarker.csv")
meta_species<-inner_join(meta_med, tax_rpk_unstra, by="mid")
rownames(meta_species)<-meta_species$mid
meta_species_stool3 <- subset(meta_species, samplenum==7)
meta_species_stool4 <- subset(meta_species, samplenum==8)
write.csv(meta_species, file="./mlvs/data_generated/mlvs_meta_pwy.csv")
