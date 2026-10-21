
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(Maaslin2)
library(ggplot2)
library(grid)
library(ggpubr)
library(tidyverse)
library(gridExtra)
library(lmerTest)
library(lme4)
library(lattice)
library(RColorBrewer)
library(circlize)
library(reshape2)
library(reshape) 
library(ComplexHeatmap)

sig_results<- function(dir, exposure){
  result<-read.table(file = dir, sep = '\t', header = TRUE, check.names=FALSE)
  sig_result <- subset(result, metadata==exposure, select =c(feature, metadata))
  return(sig_result)
}

sigCA_log <- sig_results(dir="./data_generated/maaslin_results/CA_log_pwy_dna/significant_results.tsv",  exposure = "CA_log")
sigCDCA_log <- sig_results(dir="./data_generated/maaslin_results/CDCA_log_pwy_dna/significant_results.tsv",  exposure = "CDCA_log")
sigalpha_MCA_log <- sig_results(dir="./data_generated/maaslin_results/alpha_MCA_log_pwy_dna/significant_results.tsv",  exposure = "alpha_MCA_log")
sigbeta_MCA_log <- sig_results(dir="./data_generated/maaslin_results/beta_MCA_log_pwy_dna/significant_results.tsv",  exposure = "beta_MCA_log")
sigDCA_log <- sig_results(dir="./data_generated/maaslin_results/DCA_log_pwy_dna/significant_results.tsv",  exposure = "DCA_log")

sigLCA_log <- sig_results(dir="./data_generated/maaslin_results/LCA_log_pwy_dna/significant_results.tsv",  exposure = "LCA_log")
sigUDCA_log <- sig_results(dir="./data_generated/maaslin_results/UDCA_log_pwy_dna/significant_results.tsv",  exposure = "UDCA_log")
sigLeuco_CA_log <- sig_results(dir="./data_generated/maaslin_results/Leuco_CA_log_pwy_dna/significant_results.tsv",  exposure = "Leuco_CA_log")
sigPhenylalano_CA_log <- sig_results(dir="./data_generated/maaslin_results/Phenylalano_CA_log_pwy_dna/significant_results.tsv",  exposure = "Phenylalano_CA_log")
sigTyroso_CA_log <- sig_results(dir="./data_generated/maaslin_results/Tyroso_CA_log_pwy_dna/significant_results.tsv",  exposure = "Tyroso_CA_log")

sigGlyco_CA_log <- sig_results(dir="./data_generated/maaslin_results/Glyco_CA_log_pwy_dna/significant_results.tsv",  exposure = "Glyco_CA_log")
sigTauro_CA_log <- sig_results(dir="./data_generated/maaslin_results/Tauro_CA_log_pwy_dna/significant_results.tsv",  exposure = "Tauro_CA_log")
sigGlyco_CDCA_log <- sig_results(dir="./data_generated/maaslin_results/Glyco_CDCA_log_pwy_dna/significant_results.tsv",  exposure = "Glyco_CDCA_log")
sigTauro_CDCA_log <- sig_results(dir="./data_generated/maaslin_results/Tauro_CDCA_log_pwy_dna/significant_results.tsv",  exposure = "Tauro_CDCA_log")
sigTauro_MCA_log <- sig_results(dir="./data_generated/maaslin_results/Tauro_MCA_log_pwy_dna/significant_results.tsv",  exposure = "Tauro_MCA_log")

sigKeto_DCA_log <- sig_results(dir="./data_generated/maaslin_results/Keto_DCA_log_pwy_dna/significant_results.tsv",  exposure = "Keto_DCA_log")
sigGlyco_DCA_log <- sig_results(dir="./data_generated/maaslin_results/Glyco_DCA_log_pwy_dna/significant_results.tsv",  exposure = "Glyco_DCA_log")
sigTauro_DCA_log <- sig_results(dir="./data_generated/maaslin_results/Tauro_DCA_log_pwy_dna/significant_results.tsv",  exposure = "Tauro_DCA_log")
sigIso_LCA_log <- sig_results(dir="./data_generated/maaslin_results/Iso_LCA_log_pwy_dna/significant_results.tsv",  exposure = "Iso_LCA_log")
sigIsoallo_LCA_log <- sig_results(dir="./data_generated/maaslin_results/Isoallo_LCA_log_pwy_dna/significant_results.tsv",  exposure = "Isoallo_LCA_log")

sigDehydro_LCA_log <- sig_results(dir="./data_generated/maaslin_results/Dehydro_LCA_log_pwy_dna/significant_results.tsv",  exposure = "Dehydro_LCA_log")
sigGlyco_LCA_log <- sig_results(dir="./data_generated/maaslin_results/Glyco_LCA_log_pwy_dna/significant_results.tsv",  exposure = "Glyco_LCA_log")
sigTauro_LCA_log <- sig_results(dir="./data_generated/maaslin_results/Tauro_LCA_log_pwy_dna/significant_results.tsv",  exposure = "Tauro_LCA_log")
sigGlyco_UDCA_log <- sig_results(dir="./data_generated/maaslin_results/Glyco_UDCA_log_pwy_dna/significant_results.tsv",  exposure = "Glyco_UDCA_log")
sigTauro_UDCA_log <- sig_results(dir="./data_generated/maaslin_results/Tauro_UDCA_log_pwy_dna/significant_results.tsv",  exposure = "Tauro_UDCA_log")


all_results <- function(dir, exposure, label){
  result<-read.table(file =dir, sep = '\t', header = TRUE, check.names=FALSE)
  all_result <- subset(result, metadata==exposure, select =-c(value, N))
  all_result$meta <- label
  return(all_result)
}

sigCA_logall <- all_results(dir="./data_generated/maaslin_results/CA_log_pwy_dna/all_results.tsv",     exposure = "CA_log", label="CA")
sigCDCA_logall <- all_results(dir="./data_generated/maaslin_results/CDCA_log_pwy_dna/all_results.tsv",     exposure = "CDCA_log", label="CDCA")
sigalpha_MCA_logall <- all_results(dir="./data_generated/maaslin_results/alpha_MCA_log_pwy_dna/all_results.tsv",  exposure = "alpha_MCA_log", label="alpha-MCA")
sigbeta_MCA_logall <- all_results(dir="./data_generated/maaslin_results/beta_MCA_log_pwy_dna/all_results.tsv",     exposure = "beta_MCA_log", label="beta-MCA")
sigDCA_logall <- all_results(dir="./data_generated/maaslin_results/DCA_log_pwy_dna/all_results.tsv",  exposure = "DCA_log", label="DCA")

sigLCA_logall <- all_results(dir="./data_generated/maaslin_results/LCA_log_pwy_dna/all_results.tsv",     exposure = "LCA_log", label="LCA")
sigUDCA_logall <- all_results(dir="./data_generated/maaslin_results/UDCA_log_pwy_dna/all_results.tsv",     exposure = "UDCA_log", label="UDCA")
sigLeuco_CA_logall <- all_results(dir="./data_generated/maaslin_results/Leuco_CA_log_pwy_dna/all_results.tsv",  exposure = "Leuco_CA_log", label="Leuco-CA")
sigPhenylalano_CA_logall <- all_results(dir="./data_generated/maaslin_results/Phenylalano_CA_log_pwy_dna/all_results.tsv",     exposure = "Phenylalano_CA_log", label="Phenylalano-CA")
sigTyroso_CA_logall <- all_results(dir="./data_generated/maaslin_results/Tyroso_CA_log_pwy_dna/all_results.tsv",  exposure = "Tyroso_CA_log", label="Tyroso-CA")

sigGlyco_CA_logall <- all_results(dir="./data_generated/maaslin_results/Glyco_CA_log_pwy_dna/all_results.tsv",     exposure = "Glyco_CA_log", label="Glyco-CA")
sigTauro_CA_logall <- all_results(dir="./data_generated/maaslin_results/Tauro_CA_log_pwy_dna/all_results.tsv",     exposure = "Tauro_CA_log", label="Tauro-CA")
sigGlyco_CDCA_logall <- all_results(dir="./data_generated/maaslin_results/Glyco_CDCA_log_pwy_dna/all_results.tsv",  exposure = "Glyco_CDCA_log", label="Glyco-CDCA")
sigTauro_CDCA_logall <- all_results(dir="./data_generated/maaslin_results/Tauro_CDCA_log_pwy_dna/all_results.tsv",     exposure = "Tauro_CDCA_log", label="Tauro-CDCA")
sigTauro_MCA_logall <- all_results(dir="./data_generated/maaslin_results/Tauro_MCA_log_pwy_dna/all_results.tsv",  exposure = "Tauro_MCA_log", label="Tauro-MCA")

sigKeto_DCA_logall <- all_results(dir="./data_generated/maaslin_results/Keto_DCA_log_pwy_dna/all_results.tsv",     exposure = "Keto_DCA_log", label="Keto-DCA")
sigGlyco_DCA_logall <- all_results(dir="./data_generated/maaslin_results/Glyco_DCA_log_pwy_dna/all_results.tsv",     exposure = "Glyco_DCA_log", label="Glyco-DCA")
sigTauro_DCA_logall <- all_results(dir="./data_generated/maaslin_results/Tauro_DCA_log_pwy_dna/all_results.tsv",  exposure = "Tauro_DCA_log", label="Tauro-DCA")
sigIso_LCA_logall <- all_results(dir="./data_generated/maaslin_results/Iso_LCA_log_pwy_dna/all_results.tsv",     exposure = "Iso_LCA_log", label="Iso-LCA")
sigIsoallo_LCA_logall <- all_results(dir="./data_generated/maaslin_results/Isoallo_LCA_log_pwy_dna/all_results.tsv",  exposure = "Isoallo_LCA_log", label="Isoallo-LCA")

sigDehydro_LCA_logall <- all_results(dir="./data_generated/maaslin_results/Dehydro_LCA_log_pwy_dna/all_results.tsv",     exposure = "Dehydro_LCA_log", label="Dehydro-LCA")
sigGlyco_LCA_logall <- all_results(dir="./data_generated/maaslin_results/Glyco_LCA_log_pwy_dna/all_results.tsv",     exposure = "Glyco_LCA_log", label="Glyco-LCA")
sigTauro_LCA_logall <- all_results(dir="./data_generated/maaslin_results/Tauro_LCA_log_pwy_dna/all_results.tsv",  exposure = "Tauro_LCA_log", label="Tauro-LCA")
sigGlyco_UDCA_logall <- all_results(dir="./data_generated/maaslin_results/Glyco_UDCA_log_pwy_dna/all_results.tsv",     exposure = "Glyco_UDCA_log", label="Glyco-UDCA")
sigTauro_UDCA_logall <- all_results(dir="./data_generated/maaslin_results/Tauro_UDCA_log_pwy_dna/all_results.tsv",  exposure = "Tauro_UDCA_log", label="Tauro-UDCA")

join1<-full_join(sigCA_log, sigCDCA_log, by="feature")
join2<-full_join(join1, sigalpha_MCA_log, by="feature")
join3<-full_join(join2, sigbeta_MCA_log, by="feature")

sigDCA_log <- data.frame(lapply(sigDCA_log, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)

join4<-full_join(join3, sigDCA_log, by="feature")

sigLCA_log <- data.frame(lapply(sigLCA_log, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)

join5<-full_join(join4, sigLCA_log, by="feature")
join6<-full_join(join5, sigUDCA_log, by="feature")
join7<-full_join(join6, sigLeuco_CA_log, by="feature")
join8<-full_join(join7, sigPhenylalano_CA_log, by="feature")
join9<-full_join(join8, sigTyroso_CA_log, by="feature")

join10<-full_join(join9, sigGlyco_CA_log, by="feature")
join11<-full_join(join10, sigTauro_CA_log, by="feature")
join12<-full_join(join11, sigGlyco_CDCA_log, by="feature")
join13<-full_join(join12, sigTauro_CDCA_log, by="feature")
join14<-full_join(join13, sigTauro_MCA_log, by="feature")

sigKeto_DCA_log <- data.frame(lapply(sigKeto_DCA_log, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)

join15<-full_join(join14, sigKeto_DCA_log, by="feature")

sigGlyco_DCA_log <- data.frame(lapply(sigGlyco_DCA_log, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)

join16<-full_join(join15, sigGlyco_DCA_log, by="feature")

sigTauro_DCA_log <- data.frame(lapply(sigTauro_DCA_log, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)

join17<-full_join(join16, sigTauro_DCA_log, by="feature")
join18<-full_join(join17, sigIso_LCA_log, by="feature")
join19<-full_join(join18, sigIsoallo_LCA_log, by="feature")

join20<-full_join(join19, sigDehydro_LCA_log, by="feature")

sigGlyco_LCA_log <- data.frame(lapply(sigGlyco_LCA_log, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)

join21<-full_join(join20, sigGlyco_LCA_log, by="feature")

sigTauro_LCA_log <- data.frame(lapply(sigTauro_LCA_log, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)

join22<-full_join(join21, sigTauro_LCA_log, by="feature")
join23<-full_join(join22, sigGlyco_UDCA_log, by="feature")

sigTauro_UDCA_log <- data.frame(lapply(sigTauro_UDCA_log, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)

join24<-full_join(join23, sigTauro_UDCA_log, by="feature")

sigfeature<-subset(join24, select=feature)
join1<-left_join(sigfeature, sigCA_logall, by="feature")
join2<-left_join(sigfeature, sigCDCA_logall, by="feature")
join3<-left_join(sigfeature, sigalpha_MCA_logall, by="feature")
join4<-left_join(sigfeature, sigbeta_MCA_logall, by="feature")
join5<-left_join(sigfeature, sigDCA_logall, by="feature")

join6<-left_join(sigfeature, sigLCA_logall, by="feature")
join7<-left_join(sigfeature, sigUDCA_logall, by="feature")
join8<-left_join(sigfeature, sigLeuco_CA_logall, by="feature")
join9<-left_join(sigfeature, sigPhenylalano_CA_logall, by="feature")
join10<-left_join(sigfeature, sigTyroso_CA_logall, by="feature")

join11<-left_join(sigfeature, sigGlyco_CA_logall, by="feature")
join12<-left_join(sigfeature, sigTauro_CA_logall, by="feature")
join13<-left_join(sigfeature, sigGlyco_CDCA_logall, by="feature")
join14<-left_join(sigfeature, sigTauro_CDCA_logall, by="feature")
join15<-left_join(sigfeature, sigTauro_MCA_logall, by="feature")

join16<-left_join(sigfeature, sigKeto_DCA_logall, by="feature")
join17<-left_join(sigfeature, sigGlyco_DCA_logall, by="feature")
join18<-left_join(sigfeature, sigTauro_DCA_logall, by="feature")
join19<-left_join(sigfeature, sigIso_LCA_logall, by="feature")
join20<-left_join(sigfeature, sigIsoallo_LCA_logall, by="feature")

join21<-left_join(sigfeature, sigDehydro_LCA_logall, by="feature")
join22<-left_join(sigfeature, sigGlyco_LCA_logall, by="feature")
join23<-left_join(sigfeature, sigTauro_LCA_logall, by="feature")
join24<-left_join(sigfeature, sigGlyco_UDCA_logall, by="feature")
join25<-left_join(sigfeature, sigTauro_UDCA_logall, by="feature")

bind9<-rbind(join1, join2, join3, join4, join5, 
             join6, join7, join8, join9, join10,
             join11, join12, join13, join14, join15,
             join16, join17, join18, join19, join20,
             join21, join22, join23, join24, join25)

bind9$name<-bind9$feature
rownames(bind9) <- 1:nrow(bind9)
View(bind9)
bug_names<-bind9[1:20, (ncol(bind9)-1):ncol(bind9)]

level_x_order <- factor(bind9$meta, level = c("DCA",
                                              "LCA",
                                              "UDCA",
                                              "Keto-DCA",
                                              "Glyco-DCA",
                                              "Tauro-DCA",
                                              "Iso-LCA",
                                              "Isoallo-LCA",
                                              "Dehydro-LCA",
                                              "Glyco-LCA",
                                              "Tauro-LCA",
                                              "Glyco-UDCA",
                                              "Tauro-UDCA",
                                              "CA",
                                              "CDCA",
                                              "alpha-MCA",
                                              "beta-MCA",
                                              "Leuco-CA",
                                              "Phenylalano-CA",
                                              "Tyroso-CA",
                                              "Glyco-CA",
                                              "Tauro-CA",
                                              "Glyco-CDCA",
                                              "Tauro-CDCA",
                                              "Tauro-MCA",
                                              "Unconjugated-SBA",
                                              "Conjugated-SBA",
                                              "SBA",
                                              "Unconjugated-PBA",
                                              "Conjugated-PBA",
                                              "PBA",
                                              "Unconjugated-BA",
                                              "Conjugated-BA"
                                              ))
level_y_order <- factor(bind9$name, levels = bug_names$name)
bind9 <- bind9 %>%
  mutate(qval_new = -log(qval) * sign(coef))
bind9$stars <- cut(bind9$qval, breaks=c(-Inf, 0.05, Inf), label=c("*", ""))
bind9_coef <- subset(bind9, select=c(name, meta, coef))
bind9_coef = cast(bind9_coef, name~meta, value = 'coef') 
bind9_coef <- as.matrix(bind9_coef)
bind9_qval <- subset(bind9, select=c(name, meta, qval))
bind9_qval = cast(bind9_qval, name~meta, value = 'qval') 
bind9_qval <- as.matrix(bind9_qval)
bind9_qval_new <- subset(bind9, select=c(name, meta, qval_new))
bind9_qval_new = cast(bind9_qval_new, name~meta, value = 'qval_new') 
bind9_qval_new <- as.matrix(bind9_qval_new)
bind9_ba <- subset(bind9, select=c(name, meta, qval_new))
bind9_ba = cast(bind9_ba, meta~name, value = 'qval_new')
bind9_ba <- subset(bind9_ba, select=c(meta))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"
colnames(ba_group)[colnames(ba_group) == "ba"] ="meta"
ba_group <- left_join(bind9_ba, ba_group, by=c("meta"))
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])
bind9_coef <- as.matrix(bind9_coef)
bind9_qval <- as.matrix(bind9_qval)
bind9_qval_new <- as.matrix(bind9_qval_new)
extended_palette <- colorRampPalette(brewer.pal(9, "RdYlBu"))(50)[-c(15:24,26:35)]  # Interpolate to get 50 colors
value_range <- seq(max(bind9_qval_new), min(bind9_qval_new), length.out = length(extended_palette))
col_fun <- colorRamp2(value_range, extended_palette)

ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))
ha = HeatmapAnnotation("BA category"=ba_group6c, 
                       col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                    "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")))

color_fun <- colorRamp2(c(-20, 0, 40), c("#0077BE", "white", "#DC143C"))
lgd = Legend(col_fun = color_fun, title = "Association\n(-log(qval)*sign(coeff))")

### full heatmap ###
pdf(file="./figure_generated/heatmap_maaslin_ba_pwy_full.pdf",width=16,height=7.5)
p <- Heatmap(bind9_qval_new, 
             name = "Association\n(-log(qval)*sign(coeff))",
             col = color_fun,
             column_title = "BA metabolites",
             column_title_side = "bottom",
             row_title = "Microbial MetaCyc pathways",
             show_heatmap_legend = F,
             row_names_gp = gpar(fontface = "italic"),
             bottom_annotation=ha,
             width = unit(4.5, "in"),   
             height = unit(4.5, "in"),
             cell_fun = function(j, i, x, y, w, h, fill) {
               gb = textGrob("*")
               gb_w = convertWidth(grobWidth(gb), "mm")
               gb_h = convertHeight(grobHeight(gb), "mm")
               if(bind9_qval[i, j] < 0.05) {
                 grid.text("*", x, y - gb_h*0.8 + gb_w*0.4,gp = gpar(fontsize = 30))
               }}
)
draw(p, annotation_legend_side="left")
draw(lgd, x = unit(10.25, "cm"), y = unit(15, "cm"))
grid.text("Microbial MetaCyc pathways associated with at least one BA metabolite with FDR p < 1E-05",
          x = unit(0.5, "npc"), y = unit(0.98, "npc"),
          gp = gpar(fontsize = 12))
dev.off()

### heatmap without dendrogram and annotation ###
pdf(file="./figure_generated/heatmap_maaslin_ba_pwy_simplified.pdf",width=13.8,height=6.8)
p <- Heatmap(bind9_qval_new, 
             name = "Association\n(-log(qval)*sign(coeff))",
             col = color_fun,
             column_title = "BA metabolites",
             column_title_side = "bottom",
             row_title = "Microbial MetaCyc pathways",
             show_heatmap_legend = F,
             show_row_dend = FALSE, 
             show_column_dend = FALSE,
             row_names_gp = gpar(fontface = "italic"),
             width = unit(4.5, "in"),   
             height = unit(4.5, "in"),
             cell_fun = function(j, i, x, y, w, h, fill) {
               gb = textGrob("*")
               gb_w = convertWidth(grobWidth(gb), "mm")
               gb_h = convertHeight(grobHeight(gb), "mm")
               if(bind9_qval[i, j] < 0.05) {
                 grid.text("*", x, y - gb_h*0.8 + gb_w*0.4,gp = gpar(fontsize = 30))
               }}
)
draw(p, annotation_legend_side="left")
draw(lgd, x = unit(6, "cm"), y = unit(11, "cm"))
grid.text("Microbial MetaCyc pathways associated with at least one BA metabolite with FDR p < 1E-05",
          x = unit(0.5, "npc"), y = unit(0.97, "npc"),
          gp = gpar(fontsize = 12))
dev.off()

# Subset the data to include only the specified columns
columns_of_interest <- c("Dehydro-LCA")
bind9_qval_new_subset <- bind9_qval_new[, columns_of_interest, drop = FALSE]
bind9_qval_subset <- bind9_qval[, columns_of_interest, drop = FALSE]
max(bind9_qval_new_subset)# 31
min(bind9_qval_new_subset)# -6

rownames(bind9_qval_new_subset) <- gsub("\\.\\.", ": ", rownames(bind9_qval_new_subset))
rownames(bind9_qval_new_subset) <- gsub("\\.", " ", rownames(bind9_qval_new_subset))
rownames(bind9_qval_new_subset) <- gsub(" PWY", "-PWY", rownames(bind9_qval_new_subset))
rownames(bind9_qval_new_subset) <- gsub("PWY ", "PWY-", rownames(bind9_qval_new_subset))
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "ARGININE SYN4-PWY: L ornithine biosynthesis II"] <- "ARGININE SYN4-PWY: L-ornithine biosynthesis II"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "ARGSYNBSUB-PWY: L arginine biosynthesis II: acetyl cycle "] <- "ARGSYNBSUB-PWY: L-arginine biosynthesis II (acetyl cycle)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "ASPASN-PWY: superpathway of L aspartate and L asparagine biosynthesis"] <- "ASPASN-PWY: superpathway of L-aspartate and L-asparagine biosynthesis"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "GLYCOGENSYNTH-PWY: glycogen biosynthesis I: from ADP D Glucose "] <- "GLYCOGENSYNTH-PWY: glycogen biosynthesis I (from ADP D Glucose)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "OANTIGEN-PWY: O antigen building blocks biosynthesis: E: coli "] <- "OANTIGEN-PWY: O-antigen building blocks biosynthesis (E. coli)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY-5497: purine nucleobases degradation II: anaerobic "] <- "PWY-5497: purine nucleobases degradation II (anaerobic)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY-6165: chorismate biosynthesis II: archaea "] <- "PWY-6165: chorismate biosynthesis II (archaea)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY-6700: queuosine biosynthesis I: de novo "] <- "PWY-6700: queuosine biosynthesis I (de novo)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY-7383: anaerobic energy metabolism: invertebrates: cytosol "] <- "PWY-7383: anaerobic energy metabolism (invertebrates, cytosol)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY-7456:  beta:  1 4: mannan degradation"] <- "PWY-7456: beta-(1,4)-mannan degradation"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY-7761: NAD salvage pathway II: PNC IV cycle "] <- "PWY-7761: NAD salvage pathway II (PNC IV cycle)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY0 1586: peptidoglycan maturation: meso diaminopimelate containing "] <- "PWY0 1586: peptidoglycan maturation (meso diaminopimelate containing)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY66 391: fatty acid: beta: oxidation VI: mammalian peroxisome "] <- "PWY66-391: fatty acid beta-oxidation VI (mammalian peroxisome)"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "PWY66 399: gluconeogenesis III"] <- "PWY66-399: gluconeogenesis III"
rownames(bind9_qval_new_subset)[rownames(bind9_qval_new_subset) == "THRESYN-PWY: superpathway of L threonine biosynthesis"] <- "THRESYN-PWY: superpathway of L-threonine biosynthesis"

color_fun <- colorRamp2(c(-10, 0, 40), 
                        c("#0077BE", "white", "#DC143C"),
                        space = "sRGB")

lgd = Legend(col_fun = color_fun, title = "Association\n(-log(qval)*sign(coeff))",
             title_gp = gpar(fontsize = 11, fontface = "bold"),
             labels_gp = gpar(fontsize = 11),
             title_gap = unit(0.4, "cm"),
             at = c(-10, -5, 0, 20, 40),  # Ticks at these values
             labels = c("-10", "-5", "0", "20", "40"))

svg(file="./figure_generated/heatmap_maaslin_ba_pwy_3oxoLCA_only.svg",width=11,height=6.6)
p <- Heatmap(bind9_qval_new_subset, 
             name = "Association\n(-log(qval)*sign(coeff))",
             col = color_fun,
             column_title_side = "bottom",
             row_title = "Microbial MetaCyc pathways",
             show_heatmap_legend = F,
             width = unit(0.2, "in"),   
             height = unit(4.5, "in"),
             cell_fun = function(j, i, x, y, w, h, fill) {
               gb_asterisk = textGrob("*", gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               gb_star = textGrob("✪", gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               gb_wstar = textGrob("★", gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               gb_w_asterisk = convertWidth(grobWidth(gb_asterisk), "mm")
               gb_h_asterisk = convertHeight(grobHeight(gb_asterisk), "mm")
               gb_w_star = convertWidth(grobWidth(gb_star), "mm")
               gb_h_star = convertHeight(grobHeight(gb_star), "mm")
               gb_w_wstar = convertWidth(grobWidth(gb_wstar), "mm")
               gb_h_wstar = convertHeight(grobHeight(gb_wstar), "mm")
               # Conditional check for the p-values
               if (bind9_qval_subset[i, j] < 1E-12) {
                 grid.text("✪", x, y - gb_h_star * 0.5 + gb_w_star * 0.5,
                           gp = gpar(fontsize = 15, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (bind9_qval_subset[i, j] >= 1E-12 & bind9_qval_subset[i, j] < 0.01) {
                 grid.text("★", x, y - gb_h_wstar * 0.5 + gb_w_wstar * (0.5),
                           gp = gpar(fontsize = 13, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (bind9_qval_subset[i, j] >= 0.01 & bind9_qval_subset[i, j] < 0.05) {
                 grid.text("*", x, y - gb_h_asterisk * 0.5 + gb_w_asterisk * (0.2),
                           gp = gpar(fontsize = 18, col = "black", fontfamily = "Arial Unicode MS"))
               }}
)
draw(p, annotation_legend_side = "right")
draw(lgd, x = unit(25.6, "cm"), y = unit(13.2, "cm"))
grid.text("MetaCyc pathways associated with at least one\nBA metabolite with FDR p < 1E-12",
          x = unit(0.58, "npc"), y = unit(0.97, "npc"),
          gp = gpar(fontsize = 12))
dev.off()
