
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
tax_rpk_species <-   read.table( "./raw_data/Divert_batch1/Metaphlan4_Humaan3.6/pathabundance_relab.tsv",
                              sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")

rownames(tax_rpk_species) <- tax_rpk_species$"# Pathway"
tax_rpk_species <- tax_rpk_species[, -1]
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
tax_rpk_unstra$id <- rownames(tax_rpk_unstra)

meta_ba <- read.delim("./data_generated/meta_ba.tsv")
n_occur <- data.frame(table(meta_ba$id))
n_occur[n_occur$Freq > 1,]
#[1] Var1 Freq
#<0 rows> (or 0-length row.names)
meta_ba$id<- as.character(meta_ba$id)
meta_ba_species<-inner_join(tax_rpk_unstra, meta_ba, by="id")
rownames(meta_ba_species)<-meta_ba_species$id
write.table(meta_ba_species, file = "./data_generated/meta_ba_pwy_unstra.tsv", row.names=FALSE, sep="\t")

tax_rpk_species <- as.data.frame(t(tax_rpk_species))
tax_rpk_species$id <- rownames(tax_rpk_species)
meta_ba_species<-inner_join(tax_rpk_species, meta_ba, by="id")
rownames(meta_ba_species)<-meta_ba_species$id
write.table(meta_ba_species, file = "./data_generated/meta_ba_pwy_full.tsv", row.names=FALSE, sep="\t")
