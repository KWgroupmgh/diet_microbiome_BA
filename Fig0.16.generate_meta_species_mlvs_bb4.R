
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
tax_rpk_name <-   read.table( "./mlvs/bb4_data/metaphlan_taxonomic_profiles.tsv", sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"))
# remove guy with colectomy 
tax_rpk_name <- tax_rpk_name[ , !colnames(tax_rpk_name) %in% c(grep("15074981", colnames(tax_rpk_name), value = T))]
tax_rpk_name<-tax_rpk_name %>%
  separate(clade_name, c("kingdom",       "phylum",        "class" ,        "order",         "family",        "genus" ,        "species" ,      "strain"), 
           sep = '\\|', remove = TRUE)
tax_rpk_species <- subset(tax_rpk_name,!is.na(species) & is.na(strain))
rownames(tax_rpk_species)<-tax_rpk_species$species
tax_rpk_species<-tax_rpk_species[,-c(1:9)]
ttax_rpk <- as.data.frame(t(tax_rpk_species))
rownames(ttax_rpk) <- substr(rownames(ttax_rpk), 1, 13)
ttax_rpk <- as.data.frame(t(ttax_rpk))
# generate list of species after abundance/prevalence filtering
# since this file is scaled to 100, i am keeping bugs with >10% prevalence and 0.01 abundance (i.e. .0001*100 when relab is scaled 0-1 and not 0-100)
dim(ttax_rpk[apply(ttax_rpk, 1, function(bug) sum(bug >= 0.01) >= 0.1*ncol(ttax_rpk)), ])# [1] 333 924 
ttax_rpk <- ttax_rpk[ apply(ttax_rpk, 1, function(bug) sum(bug >= 0.01) >= 0.1*ncol(ttax_rpk)), ]
species_list <- rownames(ttax_rpk)
ttax_rpk <- as.data.frame(t(ttax_rpk))
ttax_rpk[is.na(ttax_rpk)] <- 0
ttax_rpk$mid <- rownames(ttax_rpk)
meta_med<-read.csv(file= "./mlvs/data_generated/meta_ffq_8612_biomarker.csv")
meta_species<-inner_join(meta_med, ttax_rpk, by="mid")
rownames(meta_species)<-meta_species$mid
meta_species_stool3 <- subset(meta_species, samplenum==7)
meta_species_stool4 <- subset(meta_species, samplenum==8)
write.csv(meta_species, file="./mlvs/data_generated/mlvs_meta_species.csv")
