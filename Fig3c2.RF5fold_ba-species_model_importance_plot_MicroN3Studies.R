
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(ggpubr) 
library(dplyr)
library(ComplexHeatmap)
library(reshape)
library(tidyverse)
library(ggplot2)
library(readxl)
library(tidyr)
library(forcats)
library(grid)

###################################################
### make the dot plot of the species importance ###
###################################################

all_results <- function(dir, exposure, label){
  result<-read.table(file =dir, sep = '\t', header = TRUE, check.names=FALSE)
  all_result <- subset(result, metadata==exposure, select =-c(value, N))
  all_result$meta <- label
  
  all_result$coef_sign <- with(all_result, ifelse(coef > 0, 1, -1))
  colnames(all_result)[colnames(all_result) == 'feature'] <- 'species'
  all_result$BA <- exposure
  all_result$BA <- gsub("_logz", "", all_result$BA)
  all_result <- subset(all_result, select=c(BA, species, coef_sign, qval))
  return(all_result)
}

###########################
### Diverticulitis data ###
###########################

sigCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/CA_logz_taxonomy/all_results.tsv",     exposure = "CA_logz", label="CA")
sigCDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/CDCA_logz_taxonomy/all_results.tsv",     exposure = "CDCA_logz", label="CDCA")
sigalpha_MCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/alpha_MCA_logz_taxonomy/all_results.tsv",  exposure = "alpha_MCA_logz", label="alpha-MCA")

sigTauro_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_CA_logz_taxonomy/all_results.tsv",     exposure = "Tauro_CA_logz", label="Tauro-CA")
sigGlyco_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_CA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_CA_logz", label="Glyco-CA")
sigTauro_CDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_CDCA_logz_taxonomy/all_results.tsv",     exposure = "Tauro_CDCA_logz", label="Tauro-CDCA")
sigGlyco_CDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_CDCA_logz_taxonomy/all_results.tsv",  exposure = "Glyco_CDCA_logz", label="Glyco-CDCA")
sigTauro_MCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_MCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_MCA_logz", label="Tauro-MCA")

sigLeuco_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Leuco_CA_logz_taxonomy/all_results.tsv",  exposure = "Leuco_CA_logz", label="Leuco-CA")
sigPhenylalano_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Phenylalano_CA_logz_taxonomy/all_results.tsv",     exposure = "Phenylalano_CA_logz", label="Phenylalano-CA")
sigTyroso_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tyroso_CA_logz_taxonomy/all_results.tsv",  exposure = "Tyroso_CA_logz", label="Tyroso-CA")

sigDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/DCA_logz_taxonomy/all_results.tsv",  exposure = "DCA_logz", label="DCA")
sigLCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/LCA_logz_taxonomy/all_results.tsv",     exposure = "LCA_logz", label="LCA")
sigUDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/UDCA_logz_taxonomy/all_results.tsv",     exposure = "UDCA_logz", label="UDCA")

sigTauro_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_DCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_DCA_logz", label="Tauro-DCA")
sigGlyco_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_DCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_DCA_logz", label="Glyco-DCA")
sigTauro_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_LCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_LCA_logz", label="Tauro-LCA")
sigGlyco_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_LCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_LCA_logz", label="Glyco-LCA")
sigTauro_UDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Tauro_UDCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_UDCA_logz", label="Tauro-UDCA")
sigGlyco_UDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Glyco_UDCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_UDCA_logz", label="Glyco-UDCA")

sigKeto_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Keto_DCA_logz_taxonomy/all_results.tsv",     exposure = "Keto_DCA_logz", label="Keto-DCA")
sigIso_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Iso_LCA_logz_taxonomy/all_results.tsv",     exposure = "Iso_LCA_logz", label="Iso-LCA")
sigIsoallo_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Isoallo_LCA_logz_taxonomy/all_results.tsv",  exposure = "Isoallo_LCA_logz", label="Isoallo-LCA")
sigDehydro_LCA <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/diverticulitis/Dehydro_LCA_logz_taxonomy/all_results.tsv",     exposure = "Dehydro_LCA_logz", label="Dehydro-LCA")

sig_species_diverticulitis <- rbind(  
  sigIso_LCA ,      sigIsoallo_LCA ,  sigLeuco_CA ,    sigPhenylalano_CA ,  sigTyroso_CA , 
  sigDehydro_LCA ,  sigLCA ,          sigCDCA ,        sigDCA ,             sigUDCA , 
  sigKeto_DCA ,     sigalpha_MCA ,    sigCA ,          sigGlyco_LCA ,       sigGlyco_CDCA ,   
  sigGlyco_DCA ,    sigGlyco_UDCA ,  sigGlyco_CA ,        sigTauro_LCA ,    sigTauro_CDCA ,   
  sigTauro_DCA ,    sigTauro_UDCA ,  sigTauro_MCA ,       sigTauro_CA )
sig_species_diverticulitis <- sig_species_diverticulitis %>% mutate(BA = ifelse(BA == "Keto_DCA", "7_Keto_DCA", BA))
imp_species_diverticulitis <- read.delim("./data_generated/RF_imp_for_ba_of_species_diverticulitis.tsv")
imp_species_diverticulitis <- inner_join(imp_species_diverticulitis, sig_species_diverticulitis, by = c("species", "BA"))
imp_species_diverticulitis <- subset(imp_species_diverticulitis, select=-c(importance_fold1, importance_fold2, importance_fold3, importance_fold4, importance_fold5))
imp_species_diverticulitis$logqval <- -log10(imp_species_diverticulitis$qval)

################
### BtB data ###
################

sigCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/CA_logz_taxonomy/all_results.tsv",     exposure = "CA_logz", label="CA")
sigCDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/CDCA_logz_taxonomy/all_results.tsv",     exposure = "CDCA_logz", label="CDCA")
sigalpha_MCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/alpha_MCA_logz_taxonomy/all_results.tsv",  exposure = "alpha_MCA_logz", label="alpha-MCA")

sigTauro_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_CA_logz_taxonomy/all_results.tsv",     exposure = "Tauro_CA_logz", label="Tauro-CA")
sigGlyco_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_CA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_CA_logz", label="Glyco-CA")
sigTauro_CDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_CDCA_logz_taxonomy/all_results.tsv",     exposure = "Tauro_CDCA_logz", label="Tauro-CDCA")
sigGlyco_CDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_CDCA_logz_taxonomy/all_results.tsv",  exposure = "Glyco_CDCA_logz", label="Glyco-CDCA")
sigTauro_MCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_MCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_MCA_logz", label="Tauro-MCA")

sigLeuco_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Leuco_CA_logz_taxonomy/all_results.tsv",  exposure = "Leuco_CA_logz", label="Leuco-CA")
sigPhenylalano_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Phenylalano_CA_logz_taxonomy/all_results.tsv",     exposure = "Phenylalano_CA_logz", label="Phenylalano-CA")
sigTyroso_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tyroso_CA_logz_taxonomy/all_results.tsv",  exposure = "Tyroso_CA_logz", label="Tyroso-CA")

sigDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/DCA_logz_taxonomy/all_results.tsv",  exposure = "DCA_logz", label="DCA")
sigLCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/LCA_logz_taxonomy/all_results.tsv",     exposure = "LCA_logz", label="LCA")
sigUDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/UDCA_logz_taxonomy/all_results.tsv",     exposure = "UDCA_logz", label="UDCA")

sigTauro_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_DCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_DCA_logz", label="Tauro-DCA")
sigGlyco_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_DCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_DCA_logz", label="Glyco-DCA")
sigTauro_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_LCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_LCA_logz", label="Tauro-LCA")
sigGlyco_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_LCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_LCA_logz", label="Glyco-LCA")
sigTauro_UDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Tauro_UDCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_UDCA_logz", label="Tauro-UDCA")
sigGlyco_UDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Glyco_UDCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_UDCA_logz", label="Glyco-UDCA")

sigKeto_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Keto_DCA_logz_taxonomy/all_results.tsv",     exposure = "Keto_DCA_logz", label="Keto-DCA")
sigIso_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Iso_LCA_logz_taxonomy/all_results.tsv",     exposure = "Iso_LCA_logz", label="Iso-LCA")
sigIsoallo_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Isoallo_LCA_logz_taxonomy/all_results.tsv",  exposure = "Isoallo_LCA_logz", label="Isoallo-LCA")
sigDehydro_LCA <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/BtB/Dehydro_LCA_logz_taxonomy/all_results.tsv",     exposure = "Dehydro_LCA_logz", label="Dehydro-LCA")

sig_species_BtB <- rbind(  
  sigIso_LCA ,      sigIsoallo_LCA ,  sigLeuco_CA ,    sigPhenylalano_CA ,  sigTyroso_CA , 
  sigDehydro_LCA ,  sigLCA ,          sigCDCA ,        sigDCA ,             sigUDCA , 
  sigKeto_DCA ,     sigalpha_MCA ,    sigCA ,          sigGlyco_LCA ,       sigGlyco_CDCA ,   
  sigGlyco_DCA ,    sigGlyco_UDCA ,  sigGlyco_CA ,        sigTauro_LCA ,    sigTauro_CDCA ,   
  sigTauro_DCA ,    sigTauro_UDCA ,  sigTauro_MCA ,       sigTauro_CA )
sig_species_BtB <- sig_species_BtB %>% mutate(BA = ifelse(BA == "Keto_DCA", "7_Keto_DCA", BA))
imp_species_BtB <- read.delim("./data_generated/RF_imp_for_ba_of_species_BtB.tsv")
imp_species_BtB <- inner_join(imp_species_BtB, sig_species_BtB, by = c("species", "BA"))
imp_species_BtB <- subset(imp_species_BtB, select=-c(importance_fold1, importance_fold2, importance_fold3, importance_fold4, importance_fold5))
imp_species_BtB$logqval <- -log10(imp_species_BtB$qval)

######################
### prescient data ###
######################

sigIsoallo_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Isoallo_LCA_logz_taxonomy/all_results.tsv",  exposure = "Isoallo_LCA_logz", label="Isoallo-LCA")
sigDehydro_LCA <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Dehydro_LCA_logz_taxonomy/all_results.tsv",     exposure = "Dehydro_LCA_logz", label="Dehydro-LCA")
sigLCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/LCA_logz_taxonomy/all_results.tsv",     exposure = "LCA_logz", label="LCA")
sigCDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/CDCA_logz_taxonomy/all_results.tsv",     exposure = "CDCA_logz", label="CDCA")
sigDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/DCA_logz_taxonomy/all_results.tsv",  exposure = "DCA_logz", label="DCA")
sigUDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/UDCA_logz_taxonomy/all_results.tsv",     exposure = "UDCA_logz", label="UDCA")
sigKeto_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Keto_DCA_logz_taxonomy/all_results.tsv",     exposure = "Keto_DCA_logz", label="Keto-DCA")
sigCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/CA_logz_taxonomy/all_results.tsv",     exposure = "CA_logz", label="CA")
sigGlyco_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_LCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_LCA_logz", label="Glyco-LCA")
sigGlyco_CDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_CDCA_logz_taxonomy/all_results.tsv",  exposure = "Glyco_CDCA_logz", label="Glyco-CDCA")
sigGlyco_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_DCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_DCA_logz", label="Glyco-DCA")
sigGlyco_UDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_UDCA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_UDCA_logz", label="Glyco-UDCA")
sigGlyco_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Glyco_CA_logz_taxonomy/all_results.tsv",     exposure = "Glyco_CA_logz", label="Glyco-CA")
sigTauro_LCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_LCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_LCA_logz", label="Tauro-LCA")
sigTauro_CDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_CDCA_logz_taxonomy/all_results.tsv",     exposure = "Tauro_CDCA_logz", label="Tauro-CDCA")
sigTauro_DCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_DCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_DCA_logz", label="Tauro-DCA")
sigTauro_UDCA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_UDCA_logz_taxonomy/all_results.tsv",  exposure = "Tauro_UDCA_logz", label="Tauro-UDCA")
sigTauro_CA  <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/prescient/Tauro_CA_logz_taxonomy/all_results.tsv",     exposure = "Tauro_CA_logz", label="Tauro-CA")

sig_species_prescient <- rbind(  
  sigIsoallo_LCA, sigDehydro_LCA, sigLCA,      sigCDCA,      sigDCA,             
  sigUDCA,        sigKeto_DCA,    sigCA,       sigGlyco_LCA, sigGlyco_CDCA,   
  sigGlyco_DCA,   sigGlyco_UDCA,  sigGlyco_CA, sigTauro_LCA, sigTauro_CDCA,   
  sigTauro_DCA,   sigTauro_UDCA,  sigTauro_CA )

sig_species_prescient <- sig_species_prescient %>% mutate(BA = ifelse(BA == "Keto_DCA", "7_Keto_DCA", BA))
imp_species_prescient <- read.delim("./data_generated/RF_imp_for_ba_of_species_prescient.tsv")
imp_species_prescient <- inner_join(imp_species_prescient, sig_species_prescient, by = c("species", "BA"))
imp_species_prescient <- subset(imp_species_prescient, select=-c(importance_fold1, importance_fold2, importance_fold3, importance_fold4, importance_fold5))
imp_species_prescient$logqval <- -log10(imp_species_prescient$qval)

###########################
### merge the 3 studies ###
###########################

imp_3studies <- rbind(imp_species_BtB, imp_species_prescient, imp_species_diverticulitis)
imp_3studies <- imp_3studies[sample(nrow(imp_3studies)), ]
imp_3studies$species <- sub("s__", "", imp_3studies$species)
imp_3studies$species <- gsub("_", " ", imp_3studies$species)
imp_3studies$BA <- gsub("_", "-", imp_3studies$BA)
imp_3studies <- imp_3studies %>%
  mutate(StudyID = recode(StudyID, 
                          "MicroN_prescient" = "MicroN subcohort 3",
                          "MicroN_diverticulitis" = "MicroN subcohort 1", 
                          "MicroN_BtB" = "MicroN subcohort 2"
                          ))

imp_3studies$StudyID <- factor(imp_3studies$StudyID, levels = c("MicroN subcohort 1", "MicroN subcohort 2", "MicroN subcohort 3"))
imp_3studies <- imp_3studies %>% filter(!(StudyID == "MicroN subcohort 2" & importance_mean == 100 & logqval < 30))

StudyID1 <- c("#C75127", "#a3a500", "#01aa4d")
names(StudyID1) <- c("MicroN subcohort 3", "MicroN subcohort 2", "MicroN subcohort 1")

svg(file = "./figure_generated/importance_of_species_MicroN3Studies.svg", width = 10, height = 9)
ggplot(imp_3studies, aes(x = importance_mean, y = logqval)) +
  geom_point(size=5, aes(fill=StudyID), shape=21, alpha=1) +
  scale_fill_manual(values = StudyID1) +
  labs(title = "Associations between Microbial Species and BA Metabolites",
       x = "Species importance in Random Forest model", 
       y = "-log10(FDR p) in MaAsLin",
       fill = "Study") +           
  scale_y_continuous(limits = c(0, 40), breaks = seq(0, 40, by = 10), position = "right") +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 10), position = "top") +
  coord_flip() + 
  theme_minimal() +
  theme(plot.title = element_text(size = 20, color = "black", hjust = 0.5),
        axis.text.x = element_text(size = 20, color = "black"),
        axis.text.y = element_text(size = 20, color = "black", face = "italic"),
        axis.title.x = element_text(size = 20, color = "black"),
        axis.title.y = element_text(size = 20, color = "black"),
        axis.line.x = element_line(color = "black", linewidth = 1),
        axis.line.y = element_line(color = "black", linewidth = 1),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(0.2, "cm"),
        legend.position = c(0.82, 0.12),
        legend.title = element_text(size = 20, color = "black", face = "bold"),
        legend.text = element_text(size = 20, color = "black"),
        legend.key.size = unit(0.6, "cm"),
        legend.background = element_rect(fill = "white", color = "black"), # White background for the whole legend box
        legend.box.background = element_rect(fill = "white", color = "black"), 
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank())
dev.off()  
