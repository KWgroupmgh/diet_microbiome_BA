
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
tax_rpk_name <-   read.table( "./mbs/data_generated/metaphlan_taxonomic_profiles.tsv", sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"))
tax_rpk_name<-tax_rpk_name %>%
  separate(taxonomy, c("kingdom",       "phylum",        "class" ,        "order",         "family",        "genus" ,        "species" ,      "strain"), 
           sep = '\\|', remove = TRUE)
tax_rpk_species <- subset(tax_rpk_name,!is.na(species) & is.na(strain))
rownames(tax_rpk_species)<-tax_rpk_species$species
tax_rpk_species<-tax_rpk_species[,-c(1:8)]
ttax_rpk <- as.data.frame(t(tax_rpk_species))
ttax_rpk$stool_id<-substr(rownames(ttax_rpk), 0, 10)
# there are 12 pairs of duplicated stool_id, average each pair
keys <- colnames(ttax_rpk)[grepl('stool_id',colnames(ttax_rpk))]
X <- as.data.table(ttax_rpk)
ttax_rpk <- X[,lapply(.SD,mean),keys]
ttax_rpk <- as.data.frame(ttax_rpk)
rownames(ttax_rpk)<-ttax_rpk$stool_id
ttax_rpk<-subset(ttax_rpk, select=-c(stool_id))
ttax_rpk <- as.data.frame(t(ttax_rpk))
# generate list of species after abundance/prevalence filtering
# since this file is scaled to 100, i am keeping bugs with >10% prevalence and 0.01 abundance (i.e. .0001*100 when relab is scaled 0-1 and not 0-100)
dim(ttax_rpk[apply(ttax_rpk, 1, function(bug) sum(bug >= 0.01) >= 0.1*ncol(ttax_rpk)), ])
ttax_rpk <- ttax_rpk[ apply(ttax_rpk, 1, function(bug) sum(bug >= 0.01) >= 0.1*ncol(ttax_rpk)), ]
species_list <- rownames(ttax_rpk)
ttax_rpk <- as.data.frame(t(ttax_rpk))
ttax_rpk[is.na(ttax_rpk)] <- 0
ttax_rpk$stool_id <- rownames(ttax_rpk)
idkey<-read.csv(file= "./mbs/data_generated/NHS2MBSidkey.csv")
ttax_rpk<-inner_join(ttax_rpk, idkey, by="stool_id")
ttax_rpk <- subset(ttax_rpk, timepoint==2) #stool1

meta_ba <- read.delim("./data_generated/meta_ba_blood_mbs.tsv")
n_occur <- data.frame(table(meta_ba$id))
n_occur[n_occur$Freq > 1,]
#Var1 Freq
#73  568046    2
#98  620785    2
#107 640855    2
#128 689113    2
#157 748749    2
meta_ba <- distinct(meta_ba, id, .keep_all = TRUE) # Remove rows duplicated in id, because meta_ba includes several character columns that can't be averaged, so just remove duplicated id
meta_ba_species<-inner_join(ttax_rpk, meta_ba, by="id")
rownames(meta_ba_species)<-meta_ba_species$id
write.table(meta_ba_species, file = "./data_generated/meta_ba_blood_species.tsv", row.names=FALSE, sep="\t")
