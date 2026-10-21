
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
library(reshape2)
library(reshape) 
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(MASS) 
library(reshape2) 
library(reshape) 

sig_results<- function(dir, exp){
  result<-read.table(file = dir, sep = '\t', header = TRUE, check.names=FALSE)
  sig_result <- subset(result, exposure==exp & qval.fdr < 1e-15, select =c(feature, exposure))
  return(sig_result)
}
sigCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_CA_logz_taxonomy.tsv",  exp = "CA_logz")
sigCDCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_CDCA_logz_taxonomy.tsv",  exp = "CDCA_logz")
sigalpha_MCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_alpha_MCA_logz_taxonomy.tsv",  exp = "alpha_MCA_logz")
sigbeta_MCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_beta_MCA_logz_taxonomy.tsv",  exp = "beta_MCA_logz")
sigTauro_CA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_CA_logz_taxonomy.tsv",  exp = "Tauro_CA_logz")
sigGlyco_CA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_CA_logz_taxonomy.tsv",  exp = "Glyco_CA_logz")
sigTauro_CDCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_CDCA_logz_taxonomy.tsv",  exp = "Tauro_CDCA_logz")
sigGlyco_CDCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_CDCA_logz_taxonomy.tsv",  exp = "Glyco_CDCA_logz")
sigTauro_MCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_MCA_logz_taxonomy.tsv",  exp = "Tauro_MCA_logz")
sigLeuco_CA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Leuco_CA_logz_taxonomy.tsv",  exp = "Leuco_CA_logz")
sigPhenylalano_CA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Phenylalano_CA_logz_taxonomy.tsv",  exp = "Phenylalano_CA_logz")
sigTyroso_CA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tyroso_CA_logz_taxonomy.tsv",  exp = "Tyroso_CA_logz")
sigDCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_DCA_logz_taxonomy.tsv",  exp = "DCA_logz")
sigLCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_LCA_logz_taxonomy.tsv",  exp = "LCA_logz")
sigUDCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_UDCA_logz_taxonomy.tsv",  exp = "UDCA_logz")
sigTauro_DCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_DCA_logz_taxonomy.tsv",  exp = "Tauro_DCA_logz")
sigGlyco_DCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_DCA_logz_taxonomy.tsv",  exp = "Glyco_DCA_logz")
sigTauro_LCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_LCA_logz_taxonomy.tsv",  exp = "Tauro_LCA_logz")
sigGlyco_LCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_LCA_logz_taxonomy.tsv",  exp = "Glyco_LCA_logz")
sigTauro_UDCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_UDCA_logz_taxonomy.tsv",  exp = "Tauro_UDCA_logz")
sigGlyco_UDCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_UDCA_logz_taxonomy.tsv",  exp = "Glyco_UDCA_logz")
sigKeto_DCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Keto_DCA_logz_taxonomy.tsv",  exp = "Keto_DCA_logz")
sigIso_LCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Iso_LCA_logz_taxonomy.tsv",  exp = "Iso_LCA_logz")
sigIsoallo_LCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Isoallo_LCA_logz_taxonomy.tsv",  exp = "Isoallo_LCA_logz")
sigDehydro_LCA_logz <- sig_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Dehydro_LCA_logz_taxonomy.tsv",  exp = "Dehydro_LCA_logz")
all_results <- function(dir, exp, label){
  result<-read.table(file =dir, sep = '\t', header = TRUE, check.names=FALSE)
  all_result <- subset(result, exposure==exp, select =c(feature, exposure, coef, stderr, pval, qval.fdr))
  colnames(all_result)[colnames(all_result) == "qval.fdr"] <- "qval"
  all_result$meta <- label
  return(all_result)
}
sigCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_CA_logz_taxonomy.tsv",     exp = "CA_logz", label="CA")
sigCDCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_CDCA_logz_taxonomy.tsv",     exp = "CDCA_logz", label="CDCA")
sigalpha_MCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_alpha_MCA_logz_taxonomy.tsv",  exp = "alpha_MCA_logz", label="alpha-MCA")
sigbeta_MCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_beta_MCA_logz_taxonomy.tsv",     exp = "beta_MCA_logz", label="beta-MCA")
sigTauro_CA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_CA_logz_taxonomy.tsv",     exp = "Tauro_CA_logz", label="Tauro-CA")
sigGlyco_CA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_CA_logz_taxonomy.tsv",     exp = "Glyco_CA_logz", label="Glyco-CA")
sigTauro_CDCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_CDCA_logz_taxonomy.tsv",     exp = "Tauro_CDCA_logz", label="Tauro-CDCA")
sigGlyco_CDCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_CDCA_logz_taxonomy.tsv",  exp = "Glyco_CDCA_logz", label="Glyco-CDCA")
sigTauro_MCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_MCA_logz_taxonomy.tsv",  exp = "Tauro_MCA_logz", label="Tauro-MCA")
sigLeuco_CA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Leuco_CA_logz_taxonomy.tsv",  exp = "Leuco_CA_logz", label="Leuco-CA")
sigPhenylalano_CA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Phenylalano_CA_logz_taxonomy.tsv",     exp = "Phenylalano_CA_logz", label="Phenylalano-CA")
sigTyroso_CA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tyroso_CA_logz_taxonomy.tsv",  exp = "Tyroso_CA_logz", label="Tyroso-CA")
sigDCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_DCA_logz_taxonomy.tsv",  exp = "DCA_logz", label="DCA")
sigLCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_LCA_logz_taxonomy.tsv",     exp = "LCA_logz", label="LCA")
sigUDCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_UDCA_logz_taxonomy.tsv",     exp = "UDCA_logz", label="UDCA")
sigTauro_DCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_DCA_logz_taxonomy.tsv",  exp = "Tauro_DCA_logz", label="Tauro-DCA")
sigGlyco_DCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_DCA_logz_taxonomy.tsv",     exp = "Glyco_DCA_logz", label="Glyco-DCA")
sigTauro_LCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_LCA_logz_taxonomy.tsv",  exp = "Tauro_LCA_logz", label="Tauro-LCA")
sigGlyco_LCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_LCA_logz_taxonomy.tsv",     exp = "Glyco_LCA_logz", label="Glyco-LCA")
sigTauro_UDCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Tauro_UDCA_logz_taxonomy.tsv",  exp = "Tauro_UDCA_logz", label="Tauro-UDCA")
sigGlyco_UDCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Glyco_UDCA_logz_taxonomy.tsv",     exp = "Glyco_UDCA_logz", label="Glyco-UDCA")
sigKeto_DCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Keto_DCA_logz_taxonomy.tsv",     exp = "Keto_DCA_logz", label="Keto-DCA")
sigIso_LCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Iso_LCA_logz_taxonomy.tsv",     exp = "Iso_LCA_logz", label="Iso-LCA")
sigIsoallo_LCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Isoallo_LCA_logz_taxonomy.tsv",  exp = "Isoallo_LCA_logz", label="Isoallo-LCA")
sigDehydro_LCA_logzall <- all_results(dir="./data_generated/maaslin_results/After_batch_correction/all_results_Dehydro_LCA_logz_taxonomy.tsv",     exp = "Dehydro_LCA_logz", label="Dehydro-LCA")

sigCA_logz <- data.frame(lapply(sigCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
sigCDCA_logz <- data.frame(lapply(sigCDCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join1<-full_join(sigCA_logz, sigCDCA_logz, by="feature")
sigalpha_MCA_logz <- data.frame(lapply(sigalpha_MCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join2<-full_join(join1, sigalpha_MCA_logz, by="feature")
sigbeta_MCA_logz <- data.frame(lapply(sigbeta_MCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join3<-full_join(join2, sigbeta_MCA_logz, by="feature")
sigTauro_CA_logz <- data.frame(lapply(sigTauro_CA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join4<-full_join(join2, sigTauro_CA_logz, by="feature")
sigGlyco_CA_logz <- data.frame(lapply(sigGlyco_CA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join5<-full_join(join4, sigGlyco_CA_logz, by="feature")
sigTauro_CDCA_logz <- data.frame(lapply(sigTauro_CDCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join6<-full_join(join5, sigTauro_CDCA_logz, by="feature")
sigGlyco_CDCA_logz <- data.frame(lapply(sigGlyco_CDCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join7<-full_join(join6, sigGlyco_CDCA_logz, by="feature")
sigTauro_MCA_logz <- data.frame(lapply(sigTauro_MCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join8<-full_join(join7, sigTauro_MCA_logz, by="feature")
sigLeuco_CA_logz <- data.frame(lapply(sigLeuco_CA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join9<-full_join(join8, sigLeuco_CA_logz, by="feature")
sigPhenylalano_CA_logz <- data.frame(lapply(sigPhenylalano_CA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join10<-full_join(join9, sigPhenylalano_CA_logz, by="feature")
sigTyroso_CA_logz <- data.frame(lapply(sigTyroso_CA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join11<-full_join(join10, sigTyroso_CA_logz, by="feature")
sigDCA_logz <- data.frame(lapply(sigDCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join12<-full_join(join11, sigDCA_logz, by="feature")
sigLCA_logz <- data.frame(lapply(sigLCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join13<-full_join(join12, sigLCA_logz, by="feature")
join14<-full_join(join13, sigUDCA_logz, by="feature")
sigTauro_DCA_logz <- data.frame(lapply(sigTauro_DCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join15<-full_join(join14, sigTauro_DCA_logz, by="feature")
sigGlyco_DCA_logz <- data.frame(lapply(sigGlyco_DCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join16<-full_join(join15, sigGlyco_DCA_logz, by="feature")
sigTauro_LCA_logz <- data.frame(lapply(sigTauro_LCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join17<-full_join(join16, sigTauro_LCA_logz, by="feature")
sigGlyco_LCA_logz <- data.frame(lapply(sigGlyco_LCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join18<-full_join(join17, sigGlyco_LCA_logz, by="feature")
join19<-full_join(join18, sigTauro_UDCA_logz, by="feature")
join20<-full_join(join19, sigGlyco_UDCA_logz, by="feature")
sigKeto_DCA_logz <- data.frame(lapply(sigKeto_DCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join21<-full_join(join20, sigKeto_DCA_logz, by="feature")
sigIso_LCA_logz <- data.frame(lapply(sigIso_LCA_logz, function(x) if(is.logical(x)) { 
  return(as.character(x))
} else {  
  return(x) 
}
), stringsAsFactors=FALSE)
join22<-full_join(join21, sigIso_LCA_logz, by="feature")
join23<-full_join(join22, sigIsoallo_LCA_logz, by="feature")
join24<-full_join(join23, sigDehydro_LCA_logz, by="feature")
sigfeature<-subset(join24, select=feature)
join1<-left_join(sigfeature, sigCA_logzall, by="feature")
join2<-left_join(sigfeature, sigCDCA_logzall, by="feature")
join3<-left_join(sigfeature, sigalpha_MCA_logzall, by="feature")
join4<-left_join(sigfeature, sigbeta_MCA_logzall, by="feature")
join5<-left_join(sigfeature, sigTauro_CA_logzall, by="feature")
join6<-left_join(sigfeature, sigGlyco_CA_logzall, by="feature")
join7<-left_join(sigfeature, sigTauro_CDCA_logzall, by="feature")
join8<-left_join(sigfeature, sigGlyco_CDCA_logzall, by="feature")
join9<-left_join(sigfeature, sigTauro_MCA_logzall, by="feature")
join10<-left_join(sigfeature, sigLeuco_CA_logzall, by="feature")
join11<-left_join(sigfeature, sigPhenylalano_CA_logzall, by="feature")
join12<-left_join(sigfeature, sigTyroso_CA_logzall, by="feature")
join13<-left_join(sigfeature, sigDCA_logzall, by="feature")
join14<-left_join(sigfeature, sigLCA_logzall, by="feature")
join15<-left_join(sigfeature, sigUDCA_logzall, by="feature")
join16<-left_join(sigfeature, sigTauro_DCA_logzall, by="feature")
join17<-left_join(sigfeature, sigGlyco_DCA_logzall, by="feature")
join18<-left_join(sigfeature, sigTauro_LCA_logzall, by="feature")
join19<-left_join(sigfeature, sigGlyco_LCA_logzall, by="feature")
join20<-left_join(sigfeature, sigTauro_UDCA_logzall, by="feature")
join21<-left_join(sigfeature, sigGlyco_UDCA_logzall, by="feature")
join22<-left_join(sigfeature, sigKeto_DCA_logzall, by="feature")
join23<-left_join(sigfeature, sigIso_LCA_logzall, by="feature")
join24<-left_join(sigfeature, sigIsoallo_LCA_logzall, by="feature")
join25<-left_join(sigfeature, sigDehydro_LCA_logzall, by="feature")
bind9<-rbind(join1, join2, join3, join4, join5, 
             join6, join7, join8, join9, join10,
             join11, join12, join13, join14, join15,
             join16, join17, join18, join19, join20,
             join21, join22, join23, join24, join25)
bind9$feature <- substring(bind9$feature, 4)
bind9$meta <- sub("Dehydro-LCA", "3-Oxo-LCA", bind9$meta)
bind9$name<-gsub("[^[:alnum:][:blank:]+?&/\\-]", " ", bind9$feature)
rownames(bind9) <- 1:nrow(bind9)
bug_names<-bind9[1:44, (ncol(bind9)-1):ncol(bind9)]
level_x_order <- factor(bind9$meta, level = c("CA",
                                              "CDCA",
                                              "alpha-MCA",
                                              #"beta-MCA",
                                              "Tauro-CA",
                                              "Glyco-CA",
                                              "Tauro-CDCA",
                                              "Glyco-CDCA",
                                              "Tauro-MCA",
                                              "Leuco-CA",
                                              "Phenylalano-CA",
                                              "Tyroso-CA",
                                              "DCA",
                                              "LCA",
                                              "UDCA",
                                              "Tauro-DCA",
                                              "Glyco-DCA",
                                              "Tauro-LCA",
                                              "Glyco-LCA",
                                              "Tauro-UDCA",
                                              "Glyco-UDCA",
                                              "Keto-DCA",
                                              "Iso-LCA",
                                              "Isoallo-LCA",
                                              "3-Oxo-LCA"
                                              ))
level_y_order <- factor(bind9$name, levels = bug_names$name)
bind9 <- bind9 %>%
  mutate(qval_new = -log(qval) * sign(coef))
bind9$stars <- cut(bind9$qval, breaks=c(-Inf, 0.05, Inf), label=c("*", ""))
bind9$meta <- gsub("Keto-DCA", "7-KetoDCA", bind9$meta)
bind9$meta <- gsub("3-Oxo-LCA", "3-OxoLCA", bind9$meta)
bind9$meta <- gsub("Isoallo-LCA", "IsoalloLCA", bind9$meta)
bind9$meta <- gsub("Iso-LCA", "IsoLCA", bind9$meta)
bind9$meta <- gsub("Tyroso-CA", "TyrosoCA", bind9$meta)
bind9$meta <- gsub("Phenylalano-CA", "PhenylalanoCA", bind9$meta)
bind9$meta <- gsub("Leuco-CA", "LeucoCA", bind9$meta)
bind9_coef <- subset(bind9, select=c(name, meta, coef))
result_na_meta <- subset(bind9_coef, is.na(meta), select = name)
table(result_na_meta)
bind9_coef <- subset(bind9_coef, !name %in% result_na_meta$name)
subset(bind9_coef, is.na(meta), select = name)
bind9_coef = cast(bind9_coef, name~meta, value = 'coef', fun.aggregate = mean) 
bind9_coef <- as.matrix(bind9_coef)
bind9_qval <- subset(bind9, select=c(name, meta, qval))
result_na_meta <- subset(bind9_qval, is.na(meta), select = name)
table(result_na_meta)
bind9_qval <- subset(bind9_qval, !name %in% result_na_meta$name)
subset(bind9_qval, is.na(meta), select = name)
bind9_qval = cast(bind9_qval, name~meta, value = 'qval', fun.aggregate = mean) 
bind9_qval <- as.matrix(bind9_qval)
bind9_qval_new <- subset(bind9, select=c(name, meta, qval_new))
result_na_meta <- subset(bind9_qval_new, is.na(meta), select = name)
table(result_na_meta)
bind9_qval_new <- subset(bind9_qval_new, !name %in% result_na_meta$name)
subset(bind9_qval_new, is.na(meta), select = name)
bind9_qval_new = cast(bind9_qval_new, name~meta, value = 'qval_new', fun.aggregate = mean) 
bind9_ba <- subset(bind9, select=c(name, meta, qval_new))
bind9_ba = cast(bind9_ba, meta~name, value = 'qval_new', fun.aggregate = mean)
bind9_ba <- subset(bind9_ba, select=c(meta))
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "PBA microbial conjugate"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "SBA microbial derivative"
colnames(ba_group)[colnames(ba_group) == "ba"] ="meta"
ba_group <- left_join(bind9_ba, ba_group, by=c("meta"))
ba_group <- subset(ba_group, !is.na(meta))
ba_group6c = as.character(ba_group[,3])
ba_group2c = as.character(ba_group[,4])
extended_palette <- colorRampPalette(brewer.pal(9, "RdYlBu"))(50)[-c(15:24,26:35)]  # Interpolate to get 50 colors
value_range <- seq(max(bind9_qval_new), min(bind9_qval_new), length.out = length(extended_palette))
color_fun <- colorRamp2(value_range, extended_palette)
ba_group6c <- factor(ba_group6c, levels = c("Unconjugated PBA", "Host-conjugated PBA", "PBA microbial conjugate",
                                            "Unconjugated SBA", "Host-conjugated SBA", "SBA microbial derivative"))
ha = HeatmapAnnotation("BA category"=ba_group6c, 
                       annotation_name_gp = gpar(col = NA),
                       annotation_legend_param = list(
                         title_gp = gpar(fontsize = 12, fontface = "bold"),
                         labels_gp = gpar(fontsize = 12)),
                   col = list("BA category" = c("Unconjugated PBA" = "#F6D701", "Host-conjugated PBA" = "#D6237F", "PBA microbial conjugate" = "#FF8903",
                                                "Unconjugated SBA" = "#0739AB", "Host-conjugated SBA" = "#02A94C", "SBA microbial derivative" = "#0DA5F2")),
                   show_legend = TRUE)
MicroN_abd_adj_new <- read.delim("./data_generated/MicroN_abd_adj_na_backto_na.tsv")
tax_rpk_species <- as.data.frame(t(MicroN_abd_adj_new))
tax_rpk_species <- tax_rpk_species*100
prevalence <- apply(tax_rpk_species, 1, function(row) mean(row > 0, na.rm = TRUE))
row_means <- apply(tax_rpk_species, 1, function(row) mean(row[row > 0], na.rm = TRUE))
mean_df <- data.frame(
  Row = 1:nrow(tax_rpk_species),
  Prevalence = prevalence,
  Mean = row_means)
rownames(mean_df) <- gsub("s__", "", rownames(mean_df))
rownames(mean_df) <- gsub("_", " ", rownames(mean_df))
mean_df <- mean_df[match(bind9_qval_new$name, rownames(mean_df)), ]
bind9_qval_new <- as.matrix(bind9_qval_new)
row_annotation1 <- rowAnnotation(
  `Prevalence` = anno_barplot(mean_df$Prevalence, 
                              border = TRUE, 
                              gp = gpar(fill = "#6B8E23", col = "black"), 
                            width = unit(2, "cm"),
                              axis = TRUE,
                              axis_param = list(gp = gpar(fontsize = 12))),
  annotation_height = unit(0.3, "cm"),  # Adjust the height as needed
  annotation_name_gp = gpar(fontsize = 12)
)
row_annotation2 <- rowAnnotation(
  `Avg. relab.` = anno_barplot(mean_df$Mean, 
                              border = TRUE, 
                              gp = gpar(fill = "#DAA520", col = "black"), 
                              width = unit(2, "cm"),
                              axis = TRUE,
                              axis_param = list(gp = gpar(fontsize = 12))),
  annotation_height = unit(0.3, "cm"),  # Adjust the height as needed
  annotation_name_gp = gpar(fontsize = 12)
)
row_annotation <- row_annotation1 + row_annotation2
color_fun <- colorRamp2(c(-80, -20, 0, 20, 240), 
                        c("#1f65cc", "#a0bce6", "#f0f0f0", "#f5a3a3", "#ff1818"),
                        space = "sRGB")
lgd = Legend(col_fun = color_fun, title = "Association\n(-log(qval)*sign(coeff))",
             title_gp = gpar(fontsize = 12, fontface = "bold"),
             labels_gp = gpar(fontsize = 12),
             title_gap = unit(0.4, "cm"),
             at = c(-80, -50, 0, 100, 240),  # Ticks at these values
             labels = c("-80", "-50", "0", "100", "240"))
svg(file = "./figure_generated/heatmap_maaslin_ba_taxonomy_2type_star_new.svg", width = 13, height = 10)
p <- Heatmap(bind9_qval_new, 
             col = color_fun,
             column_title = "BA metabolites",
             column_title_side = "bottom",
             column_title_gp = gpar(fontsize = 12),
             column_names_gp = gpar(fontsize = 12),
             row_title = "Microbial species",
             row_title_gp = gpar(fontsize = 12),
             row_names_gp = gpar(fontface = "italic", fontsize = 12),
             left_annotation = row_annotation1,
             right_annotation = row_annotation2,
             bottom_annotation = ha,
             show_heatmap_legend = FALSE,
             width = unit(4.5, "in"), 
             height = unit(7, "in"),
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
               if (bind9_qval[i, j] < 1E-15) {
                 grid.text("✪", x, y - gb_h_star * 0.5 + gb_w_star * 0.5,
                           gp = gpar(fontsize = 12, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (bind9_qval[i, j] >= 1E-15 & bind9_qval[i, j] < 1E-5) {
                 grid.text("★", x, y - gb_h_wstar * 0.5 + gb_w_wstar * (0.5),
                           gp = gpar(fontsize = 10, col = "black", fontfamily = "Arial Unicode MS"))
               } else if (bind9_qval[i, j] >= 1E-5 & bind9_qval[i, j] < 0.05) {
                 grid.text("*", x, y - gb_h_asterisk * 0.5 + gb_w_asterisk * (0.2),
                           gp = gpar(fontsize = 15, col = "black", fontfamily = "Arial Unicode MS"))
               }
             })
draw(p, annotation_legend_side = "left")
draw(lgd, x = unit(4.5, "cm"), y = unit(19, "cm"))
grid.text("Microbial species associated with at least one BA metabolite with FDR p < 1E-15",
          x = unit(0.58, "npc"), y = unit(0.98, "npc"),
          gp = gpar(fontsize = 12))
dev.off()

# s__Methanobrevibacter_smithiiis - Dehydro_LCA
meta_ba <- read.delim("./data_generated/meta_ba_species.tsv")
rownames(meta_ba) <- meta_ba$id
meta_ba$Dehydro_LCA_log <- (meta_ba$Dehydro_LCA_log - mean(meta_ba$Dehydro_LCA_log, na.rm = TRUE)) / sd(meta_ba$Dehydro_LCA_log, na.rm = TRUE)
cor.test(asin(sqrt(meta_ba$s__Methanobrevibacter_smithii)), meta_ba$Dehydro_LCA_log, method = "spearman")
result <- cor.test(asin(sqrt(meta_ba$s__Methanobrevibacter_smithii)), meta_ba$Dehydro_LCA_log, method = "spearman")
result$p.value
format.pval(result$p.value, digits = 20)
svg(file="./figure_generated/Msmithii_dehydroLCA_scatter_diverticulitis.svg",width=10,height=10)
ggplot(meta_ba, aes(asin(sqrt(s__Methanobrevibacter_smithii)), Dehydro_LCA_log)) + 
  geom_point(size=12, colour ="#0da5f2") +
  scale_y_continuous(limits = c(-7, 3.5), breaks = seq(-6, 2, by = 2)) +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("FDR p = 8.15E-13")+
  ylab("Intensity (log10)")+
  xlab(expression(italic("M. smithii") ~ "relab. (asin-sqrt)"))+
  theme_classic()+
  theme(title = element_blank(),
        plot.title = element_blank(),
        legend.position="bottom",
        legend.text = element_blank(),
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y=element_text(color="black",size=60),
        axis.text.x=element_text(color="black",size=60),
        axis.line.x = element_line(color="black", size = 2),
        axis.line.y = element_line(color="black", size = 2),
        axis.ticks = element_line(color="black",size = 2),
        axis.ticks.length = unit(0.5, "cm"))
dev.off()

# methanogenesis - Dehydro_LCA
meta_ba <- read.delim("./data_generated/meta_ba_pwy_unstra.tsv")
rownames(meta_ba) <- meta_ba$id
meta_ba$Dehydro_LCA_log <- (meta_ba$Dehydro_LCA_log - mean(meta_ba$Dehydro_LCA_log, na.rm = TRUE)) / sd(meta_ba$Dehydro_LCA_log, na.rm = TRUE)
result <- cor.test(asin(sqrt(meta_ba$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2)), meta_ba$Dehydro_LCA_log, method = "spearman")
result$estimate 
result$p.value 
svg(file="./figure_generated/methano_3-oxoLCA_scatter_diverticulitis.svg",width=10,height=10)
ggplot(meta_ba, aes(asin(sqrt(p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2)), Dehydro_LCA_log)) + 
  geom_point(size=12, colour ="#0da5f2") +
  scale_y_continuous(limits = c(-7, 3.5), breaks = seq(-6, 2, by = 2)) +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("FDR p = 2.0E-17")+
  ylab("Intensity (log10)")+
  xlab(expression(italic("M. smithii") ~ "relab. (asin-sqrt)"))+
  theme_classic()+
  theme(title = element_blank(),
        plot.title = element_blank(),
        legend.position="bottom",
        legend.text = element_blank(),
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y=element_text(color="black",size=60),
        axis.text.x=element_text(color="black",size=60),
        axis.line.x = element_line(color="black", size = 2),
        axis.line.y = element_line(color="black", size = 2),
        axis.ticks = element_line(color="black",size = 2),
        axis.ticks.length = unit(0.5, "cm"))
dev.off()

# s__Methanobrevibacter_smithiiis - Dehydro_LCA
meta_ba <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
rownames(meta_ba) <- meta_ba$id
cor.test(asin(sqrt(meta_ba$s__Methanobrevibacter_smithii)), meta_ba$Dehydro_LCA_logz, method = "spearman")
result <- cor.test(asin(sqrt(meta_ba$s__Methanobrevibacter_smithii)), meta_ba$Dehydro_LCA_logz, method = "spearman")
result$p.value 
format.pval(result$p.value, digits = 20)
svg(file="./figure_generated/Msmithii_dehydroLCA_scatter_BtB.svg",width=10,height=10)
ggplot(meta_ba, aes(asin(sqrt(s__Methanobrevibacter_smithii)), Dehydro_LCA_logz)) + 
  geom_point(size=12, colour ="#0da5f2") +
  scale_x_continuous(limits = c(0, 1.52), breaks = seq(0, 1.52, by = 0.5)) +
  scale_y_continuous(limits = c(-7, 3.5), breaks = seq(-6, 2, by = 2)) +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("FDR p = 4.35E-51")+
  ylab("Intensity (log10)")+
  xlab(expression(italic("M. smithii") ~ "relab. (asin-sqrt)"))+
  theme_classic()+
  theme(title = element_blank(),
        plot.title = element_blank(),
        legend.position="bottom",
        legend.text = element_blank(),
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y=element_text(color="black",size=60),
        axis.text.x=element_text(color="black",size=60),
        axis.line.x = element_line(color="black", size = 2),
        axis.line.y = element_line(color="black", size = 2),
        axis.ticks = element_line(color="black",size = 2),
        axis.ticks.length = unit(0.5, "cm"))
dev.off()

# methanogenesis - Dehydro_LCA
meta_ba <- read.delim("./data_generated/meta_ba_pwy_unstra_BtB.tsv")
rownames(meta_ba) <- meta_ba$id
result <- cor.test(asin(sqrt(meta_ba$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2)), meta_ba$Dehydro_LCA_logz, method = "spearman")
result$estimate
result$p.value
svg(file="./figure_generated/methano_3-oxoLCA_scatter_BtB.svg",width=10,height=10)
ggplot(meta_ba, aes(asin(sqrt(p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2)), Dehydro_LCA_logz)) + 
  geom_point(size=12, colour ="#0da5f2") +
  scale_x_continuous(limits = c(0, 0.032), breaks = seq(0, 0.032, by = 0.01)) +
  scale_y_continuous(limits = c(-7, 3.5), breaks = seq(-6, 2, by = 2)) +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("FDR p = 1.78E-10")+
  ylab("Intensity (log10)")+
  xlab(expression(italic("M. smithii") ~ "relab. (asin-sqrt)"))+
  theme_classic()+
  theme(title = element_blank(),
        plot.title = element_blank(),
        legend.position="bottom",
        legend.text = element_blank(),
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y=element_text(color="black",size=60),
        axis.text.x=element_text(color="black",size=60),
        axis.line.x = element_line(color="black", size = 2),
        axis.line.y = element_line(color="black", size = 2),
        axis.ticks = element_line(color="black",size = 2),
        axis.ticks.length = unit(0.5, "cm"))
dev.off()

# s__Methanobrevibacter_smithiiis - Dehydro_LCA
meta_ba <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
rownames(meta_ba) <- meta_ba$id
cor.test(asin(sqrt(meta_ba$s__Methanobrevibacter_smithii)), meta_ba$Dehydro_LCA_logz, method = "spearman")
result <- cor.test(asin(sqrt(meta_ba$s__Methanobrevibacter_smithii)), meta_ba$Dehydro_LCA_logz, method = "spearman")
result$p.value
format.pval(result$p.value, digits = 20)
svg(file="./figure_generated/Msmithii_dehydroLCA_scatter_PRESCIENT.svg",width=10,height=10)
ggplot(meta_ba, aes(asin(sqrt(s__Methanobrevibacter_smithii)), Dehydro_LCA_logz)) + 
  geom_point(size=12, colour ="#0da5f2") +
  scale_y_continuous(limits = c(-7, 3.5), breaks = seq(-6, 2, by = 2)) +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("FDR p = 8.15E-13")+
  ylab("Intensity (log10)")+
  xlab(expression(italic("M. smithii") ~ "relab. (asin-sqrt)"))+
  theme_classic()+
  theme(title = element_blank(),
        plot.title = element_blank(),
        legend.position="bottom",
        legend.text = element_blank(),
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y=element_text(color="black",size=60),
        axis.text.x=element_text(color="black",size=60),
        axis.line.x = element_line(color="black", size = 2),
        axis.line.y = element_line(color="black", size = 2),
        axis.ticks = element_line(color="black",size = 2),
        axis.ticks.length = unit(0.5, "cm"))
dev.off()

# methanogenesis - Dehydro_LCA
meta_ba <- read.delim("./data_generated/prescient_meta_ba_pwy.tsv")
rownames(meta_ba) <- meta_ba$id
result <- cor.test(asin(sqrt(meta_ba$p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2)), meta_ba$Dehydro_LCA_logz, method = "spearman")
result$estimate  
result$p.value 
svg(file="./figure_generated/methano_3-oxoLCA_scatter_PRESCIENT.svg",width=10,height=10)
ggplot(meta_ba, aes(asin(sqrt(p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2)), Dehydro_LCA_logz)) + 
  geom_point(size=12, colour ="#0da5f2") +
  scale_x_continuous(limits = c(0, 0.022), breaks = seq(0, 0.022, by = 0.01)) +
  scale_y_continuous(limits = c(-7, 3.5), breaks = seq(-6, 2, by = 2)) +
  geom_smooth(method="lm", se=TRUE, size=4, color = "#0da5f2", fill = "grey") +
  ggtitle("FDR p = 1.78E-10")+
  ylab("Intensity (log10)")+
  xlab(expression(italic("M. smithii") ~ "relab. (asin-sqrt)"))+
  theme(title = element_blank(),
        plot.title = element_blank(),
        legend.position="bottom",
        legend.text = element_blank(),
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y=element_text(color="black",size=60),
        axis.text.x=element_text(color="black",size=60),
        axis.line.x = element_line(color="black", size = 2),
        axis.line.y = element_line(color="black", size = 2),
        axis.ticks = element_line(color="black",size = 2),
        axis.ticks.length = unit(0.5, "cm"),
        panel.background = element_blank(),  
        plot.background = element_blank(),   
        panel.grid = element_blank())
dev.off()
