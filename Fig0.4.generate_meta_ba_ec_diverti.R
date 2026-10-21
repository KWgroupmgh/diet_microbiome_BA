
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
tax_rpk_species <-   read.table( "./raw_data/Divert_batch1/Metaphlan4_Humaan3.6/ecs_relab.tsv",
                                 sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"))
rownames(tax_rpk_species) <- tax_rpk_species$Gene_Family
tax_rpk_species <- subset(tax_rpk_species, select=-c(Gene_Family))
ttax_rpk <- as.data.frame(t(tax_rpk_species))
ttax_rpk$UID <- substr(rownames(ttax_rpk), 2, 10)
ttax_rpk$UID <- as.numeric(ttax_rpk$UID)
idkey <- read.csv(file="./raw_data/Divert_batch1/idkey/id_UID.csv")
ttax_rpk<-inner_join(ttax_rpk, idkey, by="UID")
n_occur <- data.frame(table(ttax_rpk$id))
n_occur[n_occur$Freq > 1,]
#Var1 Freq
#37  486227    2
#55  530623    2
#186 789590    2
#197 818734    2
#215 849435    2
# there are 5 pairs of duplicated id, average each pair
ttax_rpk <- subset(ttax_rpk, select=-c(X,UID))
colnames(ttax_rpk)[colnames(ttax_rpk) == 'id'] <- 'subject_id' #for the next step of average duplicates because many var names include 'id'
keys <- colnames(ttax_rpk)[grepl("subject_id",colnames(ttax_rpk))]
X <- as.data.table(ttax_rpk)
ttax_rpk <- X[,lapply(.SD,mean),keys]
ttax_rpk <- as.data.frame(ttax_rpk)
colnames(ttax_rpk)[colnames(ttax_rpk) == 'subject_id'] <- 'id'
rownames(ttax_rpk)<-ttax_rpk$id
ttax_rpk <- subset(ttax_rpk, select=-c(id))
tax_rpk_species <- as.data.frame(t(ttax_rpk))

tax_rpk_unstra <- tax_rpk_species[!grepl("\\|", rownames(tax_rpk_species)),]
tax_rpk_unstra <- tibble::rownames_to_column(tax_rpk_unstra, "ec")
rownames(tax_rpk_unstra) <- tax_rpk_unstra$ec
tax_rpk_unstra <- subset(tax_rpk_unstra, select=-c(ec))
tax_rpk_unstra <- as.data.frame(t(tax_rpk_unstra))
tax_rpk_unstra<-tax_rpk_unstra[, colSums(tax_rpk_unstra)!=0]
t_relab1<-tax_rpk_unstra[,order(-colSums(tax_rpk_unstra))]
colnames(tax_rpk_unstra) <- paste("ec", colnames(tax_rpk_unstra), sep = "__")
tax_rpk_unstra$id <- rownames(tax_rpk_unstra)

meta_ba <- read.delim("./data_generated/meta_ba.tsv")
n_occur <- data.frame(table(meta_ba$id))
n_occur[n_occur$Freq > 1,]
#Var1 Freq
#73  568046    2
#98  620785    2
#107 640855    2
#128 689113    2
#157 748749    2
# there are 5 pairs of duplicated id, average each pair
meta_ba <- distinct(meta_ba, id, .keep_all = TRUE) # Remove rows duplicated in id, because meta_ba includes several character columns that can't be averaged, so just remove duplicated id
meta_ba$id<- as.character(meta_ba$id)

meta_ba_species<-inner_join(tax_rpk_unstra, meta_ba, by="id")
rownames(meta_ba_species)<-meta_ba_species$id
write.table(meta_ba_species, file = "./data_generated/meta_ba_ec.tsv", row.names=FALSE, sep="\t")
