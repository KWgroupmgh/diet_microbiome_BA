
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(Hmisc)
library(reshape2)
library(ggplot2)
library(gridExtra)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)

meta_species <- read.delim("./data_generated/meta_ba.tsv")

cor_data_abs <- subset(meta_species, select=c(
  CA_abs, Glyco_CA_abs, Tauro_CA_abs, Leuco_CA_abs, Phenylalano_CA_abs, Tyroso_CA_abs,
  CDCA_abs, Glyco_CDCA_abs, Tauro_CDCA_abs,
  alpha_MCA_abs, beta_MCA_abs, Tauro_MCA_abs,
  DCA_abs, Glyco_DCA_abs, Tauro_DCA_abs, Keto_DCA_abs,
  LCA_abs, Glyco_LCA_abs, Tauro_LCA_abs, Iso_LCA_abs, Isoallo_LCA_abs, Dehydro_LCA_abs,
  UDCA_abs, Glyco_UDCA_abs, Tauro_UDCA_abs))

cor_data_log <- subset(meta_species, select=c(
  CA_log, Glyco_CA_log, Tauro_CA_log, Leuco_CA_log, Phenylalano_CA_log, Tyroso_CA_log,
  CDCA_log, Glyco_CDCA_log, Tauro_CDCA_log,
  alpha_MCA_log, beta_MCA_log, Tauro_MCA_log,
  DCA_log, Glyco_DCA_log, Tauro_DCA_log, Keto_DCA_log,
  LCA_log, Glyco_LCA_log, Tauro_LCA_log, Iso_LCA_log, Isoallo_LCA_log, Dehydro_LCA_log,
  UDCA_log, Glyco_UDCA_log, Tauro_UDCA_log))

cor_data_logz <- subset(meta_species, select=c(
  CA_logz, Glyco_CA_logz, Tauro_CA_logz, Leuco_CA_logz, Phenylalano_CA_logz, Tyroso_CA_logz,
  CDCA_logz, Glyco_CDCA_logz, Tauro_CDCA_logz,
  alpha_MCA_logz, beta_MCA_logz, Tauro_MCA_logz,
  DCA_logz, Glyco_DCA_logz, Tauro_DCA_logz, Keto_DCA_logz,
  LCA_logz, Glyco_LCA_logz, Tauro_LCA_logz, Iso_LCA_logz, Isoallo_LCA_logz, Dehydro_LCA_logz,
  UDCA_logz, Glyco_UDCA_logz, Tauro_UDCA_logz            ))

cormat <- rcorr(as.matrix(cor_data_log),type=c("spearman"))
cor_mat <- cormat$r
cor_mat
colnames(cor_mat)<-gsub("_log","",colnames(cor_mat))
rownames(cor_mat)<-gsub("_log","",rownames(cor_mat))
cor_p<- cormat$P
cor_p
colnames(cor_p)<-gsub("_log","",colnames(cor_p))
rownames(cor_p)<-gsub("_log","",rownames(cor_p))
cor_p[is.nan(cor_p)]<- 1
cor_p[is.na(cor_p)]<- 1
meta_ba_ba <- data.frame(ba1 = rownames(cor_mat))

ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"

ba_group <- left_join(meta_ba_ba, ba_group, by=c("ba1"))
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])

ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))
ha = rowAnnotation("BA category"=ba_group6c,
                   col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")))

col_fun<- circlize::colorRamp2(c(-0.4, 0, 1), c("#0077BE","white", "#DC143C"))

cell_fun <- function(j, i, x, y, w, h, fill){
  if (as.numeric(x) <= 1 - as.numeric(y) + 1e-6) {
    grid.rect(x, y, w, h, gp = gpar(fill = fill, col = NA))
    grid.rect(x, y, w, h, gp = gpar(col = "white", lwd = 1.5))
  }
}

hp<- ComplexHeatmap::Heatmap(cor_mat,
                             rect_gp = gpar(col = NA, type = "none"),
                             column_dend_side = "bottom",
                             column_title = "Fecal bile acid metabolites correlations",
                             name = "Spearman\ncorrelation", 
                             left_annotation=ha,
                             col = col_fun,
                             cell_fun = cell_fun,
                             cluster_rows = T, 
                             cluster_columns =T,
                             row_names_side = "left",
                             column_names_side = "top",
                             column_names_rot = 90,
                             show_row_dend = FALSE,  
                             show_column_dend = FALSE)

pdf(file="./figure_generated/ba_feces_cor_heatmap_full.pdf",width=7,height=6)
p <- draw(hp)
print(p)
dev.off()

hp<- ComplexHeatmap::Heatmap(cor_mat,
                             rect_gp = gpar(col = NA, type = "none"),
                             column_dend_side = "bottom",
                             column_title = NULL,
                             name = "Spearman\ncorrelation", 
                             left_annotation=ha,
                             col = col_fun,
                             cell_fun = cell_fun,
                             cluster_rows = T, 
                             cluster_columns =T,
                             row_names_side = "left",
                             column_names_side = "top",
                             column_names_rot = 90,
                             show_row_dend = FALSE,  
                             show_column_dend = FALSE,
                             show_row_names = FALSE,  # Hide row names
                             show_column_names = FALSE,
                             show_heatmap_legend = FALSE)

pdf(file="./figure_generated/ba_feces_cor_heatmap_only_heatmap.pdf",width=12,height=11)
p <- draw(hp)
print(p)
dev.off()

lgd = Legend(col_fun = col_fun, title = "Spearman\ncorrelation")
pdf(file="./figure_generated/ba_feces_cor_heatmap_only_legend.pdf",width=0.8,height=1.3)
p <- draw(lgd)
print(p)
dev.off()
