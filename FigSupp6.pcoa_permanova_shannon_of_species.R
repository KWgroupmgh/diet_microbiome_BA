
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(tidyverse)
library(vegan)
library(RColorBrewer)
library(grid)
library(ggpubr)
library(viridis)
library(data.table)
library(MMUPHin)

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

colnames(diverticulitis_meta)
colnames(BtB_meta)
colnames(prescient_meta)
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
             "MicroN diverticulitis subcohort")  # green last → on top
)
StudyID1 <- c("#C75127", "#a3a500", "#01aa4d")
names(StudyID1) <- c("MicroN polyp subcohort", 
                     "MicroN BtB subcohort", 
                     "MicroN diverticulitis subcohort")

####################################
############ PERMANOVA #############
####################################

x <- adonis(formula = ttax_rpk_rel_bc ~ BA_all_logz, data =MicroN_meta_pcoap, permutations = 999) 
x
BA_all_log <- x$aov.tab[1,c("R2","Pr(>F)")]
BA_all_log

###############################
############ plot of pcoa and permanova #############
###############################

svg(file = "./figure_generated/PCoA_by_BA_all_log_after_batch_correction_MicroN3Studies.svg", width = 10, height = 12)
ggplot(MicroN_meta_pcoap, aes(X1, X2)) + geom_point(aes(color = BA_all_logz),size=10, alpha=0.9, position = position_jitter()) +
  scale_color_gradientn(colours = c("#440154FF","#440154FF","#440154FF","#482878FF","#3B528BFF","#21908CFF","#5DC963FF","#B4DD2CFF","#B4DD2CFF","#B4DD2CFF","#FDE725FF","#FDE725FF","#FDE725FF","#FDE725FF"), 
                        name="Total BA\n(log10 and z-trans)",
                        guide = guide_colorbar(ticks = TRUE,ticks.colour = "white", ticks.linewidth = 3))+
  ggtitle("Total BA\nPERMANOVA r2= 0.57%, p= 0.016") +
  ylab('PCo2 (7.8%)') + xlab('PCo1 (9.8%)') +
  theme_classic()+
  theme(plot.title = element_text(size = 37, color = "black"),
        axis.text.x = element_text(size = 37, color = "black"),
        axis.text.y = element_text(size = 37, color = "black"),
        axis.title.x = element_text(size = 37, color = "black"),
        axis.title.y = element_text(size = 37, color = "black"),
        axis.line.x = element_line(color = "black", linewidth = 1),
        axis.line.y = element_line(color = "black", linewidth = 1),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(0.2, "cm"),
        legend.title = element_text(size = 37,color = "black"),
        legend.text = element_text(size = 37,color = "black"),
        legend.position='bottom',
        legend.key.width = unit(3, "cm"),
        legend.key.height = unit(1, "cm"),
        legend.spacing.x = unit(0.5, 'cm'),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 2))
dev.off() 

#########################################
############ Shannan index #############
#########################################

MicroN_abd_adj_shan <- as.data.frame(t(MicroN_abd_adj))
MicroN_abd_adj_shan$shannon <- diversity(MicroN_abd_adj_shan, index="shannon")
MicroN_abd_adj_shan$StudyID_id<-rownames(MicroN_abd_adj_shan)
MicroN_meta_shan <- MicroN_meta
MicroN_meta_shan$StudyID_id<-rownames(MicroN_meta_shan)
MicroN_meta_shan<-inner_join(MicroN_meta_shan, MicroN_abd_adj_shan, by="StudyID_id")
meta_shan <- MicroN_meta_shan

a<-quantile(meta_shan$BA_all_logz, probs = seq(0, 1, 0.2))
a
meta_shan$BA_all_logq <- cut(meta_shan$BA_all_logz, breaks=c(-Inf, -15.2902022, -7.2918085, -0.6960353, 8.0218627, Inf), label=c("Q1", "Q2", "Q3", "Q4", "Q5"))
meta_shan$BA_all_logqmean[meta_shan$BA_all_logq=="Q1"]<-1
meta_shan$BA_all_logqmean[meta_shan$BA_all_logq=="Q2"]<-2
meta_shan$BA_all_logqmean[meta_shan$BA_all_logq=="Q3"]<-3
meta_shan$BA_all_logqmean[meta_shan$BA_all_logq=="Q4"]<-4
meta_shan$BA_all_logqmean[meta_shan$BA_all_logq=="Q5"]<-5

a <- glm( shannon ~ BA_all_logz , data=meta_shan)
summary(a)
cor <- cor.test(meta_shan$BA_all_logz, meta_shan$shannon, method="spearman")
cor$estimate
cor$p.value

png(file="./figure_generated/shannon_BA_all_log_box.png",width=950,height=1900, pointsize=70)
ggplot(meta_shan, aes(x = factor(BA_all_logq), y = shannon, fill=BA_all_logqmean, color=factor(BA_all_logqmean))) +
  geom_boxplot(colour = "black",lwd=6,fatten=2,outlier.shape = NA)+theme_bw() +scale_fill_gradientn(colours = c("#95c1dc", "#d5eed1", "#fed6b0", "#E4A0F7", "#eb8c8d"))+
  geom_jitter(shape=16,size=10,  position=position_jitter(0.2))+ 
  scale_color_manual(values=c("#00619E", "#5AB14C", "#D06500", "#B162DB", "#C50002"))+
  ggtitle("Total BA\nSpearmn r= -0.25\np= 4.9e-22") +
  xlab("Total BA intensity\n(quintile)")+
  ylab("Shannon diversity index")+
  theme(legend.position = "none",
        plot.title = element_text(color = "Black",size=90, margin = margin(b = 5)),
        axis.title.x=element_text(color = "Black",size=90),
        axis.title.y=element_text(color = "Black",size=90),
        axis.text.y=element_text(color = "Black",size=90),
        axis.text.x=element_text(color = "Black",size=90),
        axis.line.x = element_line(color="black", size = 3.5),
        axis.line.y = element_line(color="black", size = 3.5),
        axis.ticks = element_line(color="black", linewidth = 3.5),
        axis.ticks.length=unit(0.5, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank())
dev.off()
