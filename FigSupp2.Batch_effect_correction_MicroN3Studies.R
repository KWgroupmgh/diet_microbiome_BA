
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(dplyr)
library(caret)
library(ranger)
library(purrr)
library(MMUPHin)
library(magrittr)
library(tibble)
library(vegan, quietly = TRUE)
library(Maaslin2)
library(ggplot2)
library(grid)
library(ggpubr)
library(tidyverse)
library(gridExtra)
library(data.table)

meta_species_diverticulitis <- read.delim("./data_generated/meta_ba_species.tsv")
common_species_diverticulitis<- grep("^s__", names(meta_species_diverticulitis), value = TRUE)
rownames(meta_species_diverticulitis) <- meta_species_diverticulitis$id
meta_species_diverticulitis <- as.data.frame(t(meta_species_diverticulitis))
colnames(meta_species_diverticulitis) <- paste0("MicroN_diverticulitis_", colnames(meta_species_diverticulitis))
diverticulitis_abd <- meta_species_diverticulitis[grep("^s__", rownames(meta_species_diverticulitis)), ]
diverticulitis_meta <- meta_species_diverticulitis[!grepl("^s__", rownames(meta_species_diverticulitis)), ]
diverticulitis_meta <- as.data.frame(t(diverticulitis_meta))
diverticulitis_meta$StudyID <- "MicroN_diverticulitis"

meta_species_BtB <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
common_species_BtB<- grep("^s__", names(meta_species_BtB), value = TRUE)
rownames(meta_species_BtB) <- meta_species_BtB$id
meta_species_BtB <- as.data.frame(t(meta_species_BtB))
colnames(meta_species_BtB) <- paste0("MicroN_BtB_", colnames(meta_species_BtB))
BtB_abd <- meta_species_BtB[grep("^s__", rownames(meta_species_BtB)), ]
BtB_meta <- meta_species_BtB[!grepl("^s__", rownames(meta_species_BtB)), ]
BtB_meta <- as.data.frame(t(BtB_meta))
BtB_meta$StudyID <- "MicroN_BtB"

meta_species_prescient <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
common_species_prescient<- grep("^s__", names(meta_species_prescient), value = TRUE)
rownames(meta_species_prescient) <- meta_species_prescient$id
meta_species_prescient <- as.data.frame(t(meta_species_prescient))
colnames(meta_species_prescient) <- paste0("MicroN_prescient_", colnames(meta_species_prescient))
prescient_abd <- meta_species_prescient[grep("^s__", rownames(meta_species_prescient)), ]
prescient_meta <- meta_species_prescient[!grepl("^s__", rownames(meta_species_prescient)), ]
prescient_meta <- as.data.frame(t(prescient_meta))
prescient_meta$StudyID <- "MicroN_prescient"

MicroN_abd0 <- merge(diverticulitis_abd, BtB_abd, by = "row.names", all = TRUE)
MicroN_abd0 <- MicroN_abd0 %>% column_to_rownames("Row.names")
MicroN_abd  <- merge(MicroN_abd0, prescient_abd, by = "row.names", all = TRUE)
MicroN_abd <- MicroN_abd %>% column_to_rownames("Row.names")
MicroN_abd <- MicroN_abd %>% mutate_all(~replace(., is.na(.), 0))
MicroN_abd[] <- MicroN_abd / 100 

all_cols <- union(union(colnames(diverticulitis_meta), colnames(BtB_meta)), colnames(prescient_meta))
missing_cols_diverticulitis <- setdiff(all_cols, colnames(diverticulitis_meta))
diverticulitis_meta[missing_cols_diverticulitis] <- NA
missing_cols_BtB <- setdiff(all_cols, colnames(BtB_meta))
BtB_meta[missing_cols_BtB] <- NA
missing_cols_prescient <- setdiff(all_cols, colnames(prescient_meta))
prescient_meta[missing_cols_prescient] <- NA
MicroN_meta <- rbind(diverticulitis_meta, BtB_meta, prescient_meta)

cols_to_convert <- grep("(_abs$|_log$|_logz$)", colnames(MicroN_meta), value = TRUE)
MicroN_meta[cols_to_convert] <- lapply(MicroN_meta[cols_to_convert], function(x) as.numeric(x))
MicroN_meta$StudyID <- as.factor(MicroN_meta$StudyID)

fit_adjust_batch <- adjust_batch(feature_abd = MicroN_abd,
                                 batch = "StudyID",
                                 data = MicroN_meta,
                                 control = list(verbose = FALSE))

MicroN_abd_adj <- fit_adjust_batch$feature_abd_adj
D_before <- vegdist(t(MicroN_abd))
D_after <- vegdist(t(MicroN_abd_adj))
set.seed(1)
fit_adonis_before <- adonis(D_before ~ StudyID, data = MicroN_meta)
fit_adonis_after <- adonis(D_after ~ StudyID, data = MicroN_meta)
print(fit_adonis_before$aov.tab)
print(fit_adonis_after$aov.tab)

###########################################
### PCoA before batch effect correction  ###
###########################################
ttax_rpk <- as.data.frame(t(MicroN_abd))
ttax_rpk_rel_bc <- vegdist(ttax_rpk, "bray", na.rm = TRUE)
mod <- cmdscale(ttax_rpk_rel_bc, eig = T)
mod$eig[1]/sum(mod$eig) 
mod$eig[2]/sum(mod$eig)
pcoap <- data.frame(mod$points)
pcoap$StudyID_id<-rownames(pcoap)
MicroN_meta$StudyID_id<-rownames(MicroN_meta)
MicroN_meta_pcoap<-inner_join(MicroN_meta, pcoap, by="StudyID_id")
MicroN_meta_pcoap <- MicroN_meta_pcoap[sample(nrow(MicroN_meta_pcoap)), ]
MicroN_meta_pcoap <- MicroN_meta_pcoap %>%
  mutate(StudyID = recode(StudyID, 
                          "MicroN_prescient" = "MicroN polyp subcohort",
                          "MicroN_diverticulitis" = "MicroN diverticulitis subcohort", 
                          "MicroN_BtB" = "MicroN BtB subcohort"
  ))
MicroN_meta_pcoap$StudyID <- factor(
  MicroN_meta_pcoap$StudyID, 
  levels = c("MicroN polyp subcohort",
             "MicroN BtB subcohort",
             "MicroN diverticulitis subcohort")  
)
StudyID1 <- c("#C75127", "#a3a500", "#01aa4d")
names(StudyID1) <- c("MicroN polyp subcohort", 
                     "MicroN BtB subcohort", 
                     "MicroN diverticulitis subcohort")

svg(file = "./figure_generated/PCoA_before_batch_correction_MicroN3Studies.svg", width = 10, height = 9)
ggplot(MicroN_meta_pcoap, aes(x = X1, y = X2)) +
  geom_point(size=12, aes(fill=StudyID), shape=21, alpha=1) +
  scale_fill_manual(values = StudyID1) +
  labs(title = NULL,
       x = "PCo1 - 10.3%", 
       y = "PCo2 - 8.0%")
  theme_minimal() +
  theme(plot.title = element_text(size = 20, color = "black", hjust = 0.5),
        axis.text.x = element_text(size = 30, color = "black"),
        axis.text.y = element_text(size = 30, color = "black", face = "italic"),
        axis.title.x = element_text(size = 30, color = "black"),
        axis.title.y = element_text(size = 30, color = "black"),
        axis.line.x = element_line(color = "black", linewidth = 1),
        axis.line.y = element_line(color = "black", linewidth = 1),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(0.2, "cm"),
        legend.position = "none",   
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 2))
dev.off()  

###########################################
### PCoA after batch effect correction  ###
###########################################
ttax_rpk <- as.data.frame(t(MicroN_abd_adj))
ttax_rpk_rel_bc <- vegdist(ttax_rpk, "bray", na.rm = TRUE)
mod <- cmdscale(ttax_rpk_rel_bc, eig = T)
mod$eig[1]/sum(mod$eig) 
mod$eig[2]/sum(mod$eig) 
pcoap <- data.frame(mod$points)
pcoap$StudyID_id<-rownames(pcoap)
MicroN_meta$StudyID_id<-rownames(MicroN_meta)
MicroN_meta_pcoap<-inner_join(MicroN_meta, pcoap, by="StudyID_id")
MicroN_meta_pcoap <- MicroN_meta_pcoap[sample(nrow(MicroN_meta_pcoap)), ]
MicroN_meta_pcoap <- MicroN_meta_pcoap %>%
  mutate(StudyID = recode(StudyID, 
                          "MicroN_prescient" = "MicroN polyp subcohort",
                          "MicroN_diverticulitis" = "MicroN diverticulitis subcohort", 
                          "MicroN_BtB" = "MicroN BtB subcohort"
  ))
MicroN_meta_pcoap$StudyID <- factor(
  MicroN_meta_pcoap$StudyID, 
  levels = c("MicroN polyp subcohort",
             "MicroN BtB subcohort",
             "MicroN diverticulitis subcohort")  
)
StudyID1 <- c("#C75127", "#a3a500", "#01aa4d")
names(StudyID1) <- c("MicroN polyp subcohort", 
                     "MicroN BtB subcohort", 
                     "MicroN diverticulitis subcohort")

svg(file = "./figure_generated/PCoA_after_batch_correction_MicroN3Studies.svg", width = 10, height = 9)
ggplot(MicroN_meta_pcoap, aes(x = X1, y = X2)) +
  geom_point(size=12, aes(fill=StudyID), shape=21, alpha=1) +
  scale_fill_manual(values = StudyID1) +
  labs(title = NULL,
       x = "PCo1 - 9.8%", 
       y = "PCo2 - 7.8%") +           
  theme_minimal() +
  theme(plot.title = element_text(size = 20, color = "black", hjust = 0.5),
        axis.text.x = element_text(size = 30, color = "black"),
        axis.text.y = element_text(size = 30, color = "black", face = "italic"),
        axis.title.x = element_text(size = 30, color = "black"),
        axis.title.y = element_text(size = 30, color = "black"),
        axis.line.x = element_line(color = "black", linewidth = 1),
        axis.line.y = element_line(color = "black", linewidth = 1),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(0.2, "cm"),
        legend.position = "none", 
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 2))
dev.off() 

meta_species_mlvs <- read.csv(file="./mlvs/data_generated/mlvs_meta_species.csv", header = TRUE)
s_cols <- grep("^s__", colnames(meta_species_mlvs), value = TRUE)
meta_species_mlvs <- meta_species_mlvs[rowSums(meta_species_mlvs[, s_cols, drop = FALSE]) > 0, ]
common_species_mlvs<- grep("^s__", names(meta_species_mlvs), value = TRUE)
rownames(meta_species_mlvs) <- meta_species_mlvs$X
meta_species_mlvs <- as.data.frame(t(meta_species_mlvs))
colnames(meta_species_mlvs) <- paste0("MLVS_", colnames(meta_species_mlvs))
mlvs_abd <- meta_species_mlvs[grep("^s__", rownames(meta_species_mlvs)), ]
mlvs_meta <- meta_species_mlvs[!grepl("^s__", rownames(meta_species_mlvs)), ]
mlvs_meta <- as.data.frame(t(mlvs_meta))
mlvs_meta$StudyID <- "MLVS"

meta_species_mbs <- read.csv("./mbs/data_generated/meta_species_mbs.csv", header = TRUE)
s_cols <- grep("^s__", colnames(meta_species_mbs), value = TRUE)
meta_species_mbs <- meta_species_mbs[rowSums(meta_species_mbs[, s_cols, drop = FALSE]) > 0, ]
common_species_mbs<- grep("^s__", names(meta_species_mbs), value = TRUE)
rownames(meta_species_mbs) <- meta_species_mbs$X
meta_species_mbs <- as.data.frame(t(meta_species_mbs))
colnames(meta_species_mbs) <- paste0("MBS_", colnames(meta_species_mbs))
mbs_abd <- meta_species_mbs[grep("^s__", rownames(meta_species_mbs)), ]

mbs_meta <- meta_species_mbs[!grepl("^s__", rownames(meta_species_mbs)), ]
mbs_meta <- as.data.frame(t(mbs_meta))
mbs_meta$StudyID <- "MBS"

MicroN_abd <- merge(mlvs_abd, mbs_abd, by = "row.names", all = TRUE)
MicroN_abd <- MicroN_abd %>% column_to_rownames("Row.names")
MicroN_abd <- MicroN_abd %>% mutate_all(~replace(., is.na(.), 0))
MicroN_abd[] <- MicroN_abd / 100 

all_cols <- union(colnames(mlvs_meta), colnames(mbs_meta))
missing_cols_mlvs <- setdiff(all_cols, colnames(mlvs_meta))
mlvs_meta[missing_cols_mlvs] <- NA
missing_cols_mbs <- setdiff(all_cols, colnames(mbs_meta))
mbs_meta[missing_cols_mbs] <- NA
MicroN_meta <- rbind(mlvs_meta, mbs_meta)

cols_to_convert <- grep("(_abs$|_log$|_logz$)", colnames(MicroN_meta), value = TRUE)
MicroN_meta[cols_to_convert] <- lapply(MicroN_meta[cols_to_convert], function(x) as.numeric(x))
MicroN_meta$StudyID <- as.factor(MicroN_meta$StudyID)

fit_adjust_batch <- adjust_batch(feature_abd = MicroN_abd,
                                 batch = "StudyID",
                                 data = MicroN_meta,
                                 control = list(verbose = FALSE)
                                 )

MicroN_abd_adj <- fit_adjust_batch$feature_abd_adj

D_before <- vegdist(t(MicroN_abd))
D_after <- vegdist(t(MicroN_abd_adj))
                   
set.seed(1)
fit_adonis_before <- adonis(D_before ~ StudyID, data = MicroN_meta)
fit_adonis_after <- adonis(D_after ~ StudyID, data = MicroN_meta)
print(fit_adonis_before$aov.tab)
print(fit_adonis_after$aov.tab)

###########################################
### PCoA before batch effect correction  ###
###########################################
ttax_rpk <- as.data.frame(t(MicroN_abd))
ttax_rpk_rel_bc <- vegdist(ttax_rpk, "bray", na.rm = TRUE)
mod <- cmdscale(ttax_rpk_rel_bc, eig = T)
mod$eig[1]/sum(mod$eig) 
mod$eig[2]/sum(mod$eig) 
pcoap <- data.frame(mod$points)
pcoap$StudyID_id<-rownames(pcoap)
MicroN_meta$StudyID_id<-rownames(MicroN_meta)
MicroN_meta_pcoap<-inner_join(MicroN_meta, pcoap, by="StudyID_id")
MicroN_meta_pcoap <- MicroN_meta_pcoap[sample(nrow(MicroN_meta_pcoap)), ]

MicroN_meta_pcoap <- MicroN_meta_pcoap %>%
  mutate(StudyID = recode(StudyID, 
                          "MLVS" = "MLVS",
                          "MBS" = "MBS"
  ))
MicroN_meta_pcoap$StudyID <- factor(
  MicroN_meta_pcoap$StudyID, 
  levels = c("MLVS",
             "MBS"))

StudyID1 <- c("#0DA5F2", "#984ea3")
names(StudyID1) <- c("MLVS", 
                     "MBS")

svg(file = "./figure_generated/PCoA_before_batch_correction_mlvs_mbs.svg", width = 10, height = 9)
ggplot(MicroN_meta_pcoap, aes(x = X1, y = X2)) +
  geom_point(size=12, aes(fill=StudyID), shape=21, alpha=1) +
  scale_fill_manual(values = StudyID1) +
  labs(title = NULL,
       x = "PCo1 - 9.7%", 
       y = "PCo2 - 7.2%") +           
  theme_minimal() +
  theme(plot.title = element_text(size = 20, color = "black", hjust = 0.5),
        axis.text.x = element_text(size = 30, color = "black"),
        axis.text.y = element_text(size = 30, color = "black", face = "italic"),
        axis.title.x = element_text(size = 30, color = "black"),
        axis.title.y = element_text(size = 30, color = "black"),
        axis.line.x = element_line(color = "black", linewidth = 1),
        axis.line.y = element_line(color = "black", linewidth = 1),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(0.2, "cm"),
        legend.position = "none",   
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 2))
dev.off()  

###########################################
### PCoA after batch effect correction  ###
###########################################
ttax_rpk <- as.data.frame(t(MicroN_abd_adj))
ttax_rpk_rel_bc <- vegdist(ttax_rpk, "bray", na.rm = TRUE)
mod <- cmdscale(ttax_rpk_rel_bc, eig = T)
mod$eig[1]/sum(mod$eig) 
mod$eig[2]/sum(mod$eig) 
pcoap <- data.frame(mod$points)
pcoap$StudyID_id<-rownames(pcoap)
MicroN_meta$StudyID_id<-rownames(MicroN_meta)
MicroN_meta_pcoap<-inner_join(MicroN_meta, pcoap, by="StudyID_id")
MicroN_meta_pcoap <- MicroN_meta_pcoap[sample(nrow(MicroN_meta_pcoap)), ]

MicroN_meta_pcoap <- MicroN_meta_pcoap %>%
  mutate(StudyID = recode(StudyID, 
                          "MLVS" = "MLVS",
                          "MBS" = "MBS"
  ))
MicroN_meta_pcoap$StudyID <- factor(
  MicroN_meta_pcoap$StudyID, 
  levels = c("MLVS",
             "MBS"))

StudyID1 <- c("#0DA5F2", "#984ea3")
names(StudyID1) <- c("MLVS", 
                     "MBS")

svg(file = "./figure_generated/PCoA_after_batch_correction_mlvs_mbs.svg", width = 10, height = 9)
ggplot(MicroN_meta_pcoap, aes(x = X1, y = X2)) +
  geom_point(size=12, aes(fill=StudyID), shape=21, alpha=1) +
  scale_fill_manual(values = StudyID1) +
  labs(title = NULL,
       x = "PCo1 - 9.0%", 
       y = "PCo2 - 6.8%") +           
  theme_minimal() +
  theme(plot.title = element_text(size = 20, color = "black", hjust = 0.5),
        axis.text.x = element_text(size = 30, color = "black"),
        axis.text.y = element_text(size = 30, color = "black", face = "italic"),
        axis.title.x = element_text(size = 30, color = "black"),
        axis.title.y = element_text(size = 30, color = "black"),
        axis.line.x = element_line(color = "black", linewidth = 1),
        axis.line.y = element_line(color = "black", linewidth = 1),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(0.2, "cm"),
        legend.position = "none",   
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 2))
dev.off() 
