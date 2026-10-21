
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(dplyr)
library(histogram)
library(ggplot2)
library(glmnet)
library(viridis)
library(grid)
library(tidyverse)
library(cowplot)
library(ppcor)
library(dplyr)
library(tidyselect)
library(tidyverse)
library(Maaslin2)
library(ggplot2)
library(grid)
library(ggpubr)
library(tidyverse)
library(gridExtra)
library(dplyr)
library(Macarron)
library(preprocessCore)
library(ape)
library(tidytable)
library(tidyverse)
library(palmerpenguins)
library(MASS) 
library(reshape2) 
library(reshape) 
library(Hmisc)
library(gdata)
library(ComplexHeatmap)
library(circlize)

meta_ba <- read.delim("./data_generated/meta_ba.tsv")
dim(meta_ba)
colnames(meta_ba)

corr <- function(var, name) {
  food = c(
    "marg",   "pizza",   "beer",    "tea",     "mayo", 
    "dress",  "promeat", "redmeat", "orgmeat", "fish", 
    "poult",  "eggs",    "butter",  "lowdai",  "highdai", 
    "wine",   "liquor",  "coffee",  "fruit",   "fruju", 
    "cruveg", "yelveg",  "tomato",  "leafveg", "legume", 
    "othveg", "potato",  "french",  "wholeg",  "refing", 
    "sugdrk", "lowdrk",  "snack",   "nuts",    "crmsoup", 
    "sweets", "condim",  "ooil",    "garl",    "onio"
    )
  
  ctrl = c("age", "caco", "bmi")
  ba = c(var)
corr_result = do.call(rbind,lapply(food, function(i){
  data.frame(food=i, pcor.test(meta_ba[,ba], meta_ba[,i], meta_ba[,ctrl], method="spearman"))
}))
corr_result$q.value = p.adjust(corr_result$p.value,method="bonferroni")
names(corr_result)[names(corr_result) == "estimate"] <- "corr"
corr_result = subset(corr_result, select=-c(n,gp,Method,statistic))
corr_result <- corr_result[order(corr_result$p.value),]
names(corr_result)[names(corr_result) == "p.value"] <- "pval"
names(corr_result)[names(corr_result) == "q.value"] <- "qval"
corr_result$ba <- name
corr_result <- corr_result %>% select(ba, everything())
return(corr_result)
}

corr_Iso_LCA<-corr(var="Iso_LCA_log", name="Iso-LCA")
corr_Isoallo_LCA<-corr(var="Isoallo_LCA_log", name="Isoallo-LCA")
corr_Leuco_CA<-corr(var="Leuco_CA_log", name="Leuco-CA")
corr_Phenylalano_CA<-corr(var="Phenylalano_CA_log", name="Phenylalano-CA")
corr_Tyroso_CA<-corr(var="Tyroso_CA_log", name="Tyroso-CA")

corr_Dehydro_LCA<-corr(var="Dehydro_LCA_log", name="Dehydro-LCA")
corr_LCA<-corr(var="LCA_log", name="LCA")
corr_CDCA<-corr(var="CDCA_log", name="CDCA")
corr_DCA<-corr(var="DCA_log", name="DCA")
corr_UDCA<-corr(var="UDCA_log", name="UDCA")

corr_Keto_DCA<-corr(var="Keto_DCA_log", name="Keto-DCA")
corr_alpha_MCA<-corr(var="alpha_MCA_log", name="alpha-MCA")
corr_beta_MCA<-corr(var="beta_MCA_log", name="beta-MCA")
corr_CA<-corr(var="CA_log", name="CA")
corr_Glyco_LCA<-corr(var="Glyco_LCA_log", name="Glyco-LCA")

corr_Glyco_CDCA<-corr(var="Glyco_CDCA_log", name="Glyco-CDCA")
corr_Glyco_DCA<-corr(var="Glyco_DCA_log", name="Glyco-DCA")
corr_Glyco_UDCA<-corr(var="Glyco_UDCA_log", name="Glyco-UDCA")
corr_Glyco_CA<-corr(var="Glyco_CA_log", name="Glyco-CA")
corr_Tauro_LCA<-corr(var="Tauro_LCA_log", name="Tauro-LCA")

corr_Tauro_CDCA<-corr(var="Tauro_CDCA_log", name="Tauro-CDCA")
corr_Tauro_DCA<-corr(var="Tauro_DCA_log", name="Tauro-DCA")
corr_Tauro_UDCA<-corr(var="Tauro_UDCA_log", name="Tauro-UDCA")
corr_Tauro_MCA<-corr(var="Tauro_MCA_log", name="Tauro-MCA")
corr_Tauro_CA<-corr(var="Tauro_CA_log", name="Tauro-CA")

corr_all <- rbind(
  corr_Iso_LCA,     corr_Isoallo_LCA, corr_Leuco_CA,   corr_Phenylalano_CA, corr_Tyroso_CA,
  corr_Dehydro_LCA, corr_LCA,         corr_CDCA,       corr_DCA,            corr_UDCA,
  corr_Keto_DCA,    corr_alpha_MCA,   corr_beta_MCA,   corr_CA,             corr_Glyco_LCA,
  corr_Glyco_CDCA,  corr_Glyco_DCA,   corr_Glyco_UDCA, corr_Glyco_CA,       corr_Tauro_LCA,
  corr_Tauro_CDCA,  corr_Tauro_DCA,   corr_Tauro_UDCA, corr_Tauro_MCA,      corr_Tauro_CA)

corr_all$var_initials <- gsub('19c', '', corr_all$food)
corr_all$var_initials <- gsub('15av', '', corr_all$var_initials)
corr_all$var_initials <- gsub('15nv', '', corr_all$var_initials)
corr_all$var_initials <- gsub('19logadjc', '', corr_all$var_initials)
food_name <- read.delim("./data_generated/food_name.tsv")
corr_all <- left_join(corr_all, food_name, by="var_initials")

corr_r <- subset(corr_all, select=c(ba, name, corr))
corr_r = cast(corr_r, ba~name, value = 'corr') 
corr_r <- as.matrix(t(corr_r))
corr_qval <- subset(corr_all, select=c(ba, name, pval))
corr_qval = cast(corr_qval, ba~name, value = 'pval') 
corr_qval <- as.matrix(corr_qval)

corr_ba <- subset(corr_all, select=c(name, ba, pval))
corr_ba = cast(corr_ba, ba~name, value = 'pval')
corr_ba <- subset(corr_ba, select=c(ba))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "Microbe-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "Microbe-conjugated SBA"
ba_group <- left_join(corr_ba, ba_group, by=c("ba"))
ba_group <- as.matrix(ba_group)
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])

ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "Microbe-conjugated PBA",
                                            "Unconjugated SBA", "Host-conjugated SBA", "Microbe-conjugated SBA"))

ha = columnAnnotation("BA category"=ba_group6c,
                      annotation_name_gp = gpar(col = NA),
                      annotation_legend_param = list(
                        title_gp = gpar(fontsize = 12, fontface = "bold"),
                        labels_gp = gpar(fontsize = 12)),
                      col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "Microbe-conjugated PBA" = "#FF8903",
                                                   "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "Microbe-conjugated SBA" = "#0DA5F2")),
                      annotation_name_side = "left",
                      show_legend = FALSE)

mean_values <- sapply(meta_ba[c("marg", "pizza", "beer", "tea", "mayo", "dress", "promeat", 
                                "redmeat", "orgmeat", "fish", "poult", "eggs", "butter", 
                                "lowdai", "highdai", "wine", "liquor", "coffee", "fruit", 
                                "fruju", "cruveg", "yelveg", "tomato", "leafveg", "legume", 
                                "othveg", "potato", "french", "wholeg", "refing", "sugdrk", 
                                "lowdrk", "snack", "nuts", "crmsoup", "sweets", "condim", 
                                "ooil", "garl", "onio")], mean, na.rm = TRUE)
mean_df <- data.frame(var_initials = names(mean_values), mean_value = mean_values)
food_name <- read.delim("./data_generated/food_name.tsv")
mean_df <- left_join(mean_df, food_name, by="var_initials")
mean_df <- mean_df[match(rownames(corr_r), mean_df$name), ]

row_annotation <- rowAnnotation(
  `Servings/d` = anno_barplot(mean_df$mean_value, 
                         border = TRUE, 
                         gp = gpar(fill = "steelblue", col = "black"), 
                         width = unit(2, "cm"),
                         axis = TRUE,
                         axis_param = list(gp = gpar(fontsize = 12))),
  annotation_height = unit(0.3, "cm"),  
  annotation_name_gp = gpar(fontsize = 12)
)

pdf(file="./figure_generated/corr_ba_food2.pdf",width=8.5,height=9.5)
p <- Heatmap(corr_r, 
             name = "Spearman's correlation",
             col = colorRamp2(c(-0.3, 0, 0.3), 
                              c("#1f65cc","white","#ff1818"),
                              space = "sRGB"),
             heatmap_legend_param = list(at = c(-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3), 
                                         labels = c("-0.3", "-0.2", "-0.1", "0", "0.1", "0.2", "0.3"),
                                         legend_direction = "horizontal",
                                         grid_width = unit(4, "cm"),
                                         title_position = "leftcenter",
                                         title_gp = gpar(fontface = "plain")),
             row_title = "Food groups",
             row_title_side = "left",
             column_title = "BA metabolites",
             column_title_side = "bottom",
             column_title_gp = gpar(fontsize = 12),
             column_names_gp = gpar(fontsize = 12),
             row_names_side = "left",
             row_title_gp = gpar(fontsize = 12),
             row_names_gp = gpar(fontsize = 12),
             bottom_annotation=ha,
             left_annotation = row_annotation,
             show_heatmap_legend = TRUE,
             show_row_dend = TRUE, 
             row_dend_side = "right",
             show_column_dend = FALSE,
             cell_fun = function(j, i, x, y, w, h, fill) {
               gb = textGrob("*")
               gb_w = convertWidth(grobWidth(gb), "mm")
               gb_h = convertHeight(grobHeight(gb), "mm")
               if(corr_qval[j, i] < 0.1) {
                 grid.text("*", x, y - gb_w*0.8 - gb_h*0.2,gp = gpar(fontsize = 30))
               }}
)
asterisk_legend <- Legend(labels = c("* FDR p < 0.2"), 
                          at = "*", 
                          legend_gp = gpar(fontsize = 12), 
                          labels_gp = gpar(fontsize = 12))
draw(p, heatmap_legend_list = NULL, annotation_legend_list = NULL, heatmap_legend_side = "top", merge_legend = TRUE)  
dev.off()
