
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
tax_rpk_name <-   read.table( "./BtB/BtB_data/MGX/metaphlan_taxonomic_profiles.tsv",
                              sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"))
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

ttax_rpk <- as.data.frame(t(tax_rpk_species))
ttax_rpk$barcode_metagenomics <- substr(rownames(ttax_rpk), 1, 10)
ttax_rpk$barcode_metagenomics
idkey <- read.delim(file="./BtB/BtB_data/idkey/meta_df.tsv")
idkey$barcode_metagenomics
idkey <- subset(idkey, select=c(barcode_metagenomics, alias_id))
ttax_rpk<-inner_join(ttax_rpk, idkey, by="barcode_metagenomics")

idkey2 <- read.csv(file="./BtB/BtB_data/idkey/b2b_ids_keys.csv")
ttax_rpk<-inner_join(ttax_rpk, idkey2, by="alias_id")

n_occur <- data.frame(table(ttax_rpk$id))
n_occur[n_occur$Freq > 1,]
#Var1 Freq
#3   401600    2
#78  450826    2
#120 485114    2
#438 708425    2
#467 721816    2
#489 731677    2
#513 739774    2
#571 763400    2
#581 770045    2
#660 820515    2
# there are 5 pairs of duplicated id, average each pair
ttax_rpk <- subset(ttax_rpk, select=-c(barcode_metagenomics, alias_id))
colnames(ttax_rpk)[colnames(ttax_rpk) == 'id'] <- 'subject_id' #for the next step of average duplicates because many var names include 'id'
keys <- colnames(ttax_rpk)[grepl("subject_id",colnames(ttax_rpk))]
X <- as.data.table(ttax_rpk)
ttax_rpk <- X[,lapply(.SD,mean),keys]
ttax_rpk <- as.data.frame(ttax_rpk)
colnames(ttax_rpk)[colnames(ttax_rpk) == 'subject_id'] <- 'id'

meta_ba <- read.delim("./data_generated/meta_ba_BtB.tsv")
n_occur <- data.frame(table(meta_ba$id))
n_occur[n_occur$Freq > 1,]
#[1] Var1 Freq
#<0 rows> (or 0-length row.names)
meta_ba_species<-inner_join(ttax_rpk, meta_ba, by="id")
rownames(meta_ba_species)<-meta_ba_species$id
write.table(meta_ba_species, file = "./data_generated/meta_ba_species_BtB.tsv", row.names=FALSE, sep="\t")
