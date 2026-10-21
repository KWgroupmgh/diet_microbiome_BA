
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(plyr)
library(RColorBrewer)
library(ggrepel)

ba_data_diver <- read.delim("./data_generated/meta_ba.tsv")
ba_data_diver <- ba_data_diver %>%
  select(id, matches("(_abs|_log|_logz)$"))
ba_data_BtB <- read.delim("./data_generated/meta_ba_BtB.tsv")
ba_data_BtB <- ba_data_BtB %>%
  select(id, matches("(_abs|_log|_logz)$"))
ba_data_PRESCIENT <- read.delim("./data_generated/prescient_meta_ba.tsv")
ba_data_PRESCIENT<- ba_data_PRESCIENT %>%
  select(id, matches("(_abs|_log|_logz)$"))
ba_data_PREPARE <- read.delim("./PREPARE/data_generated/ba_data_PREPARE.tsv")
colnames(ba_data_PREPARE)[colnames(ba_data_PREPARE) == "sample_id"] <- "id"
ba_data_PREPARE$id <- gsub("A", "111", ba_data_PREPARE$id)
ba_data_PREPARE$id <- gsub("B", "222", ba_data_PREPARE$id)
ba_data_PREPARE$id <- as.numeric(ba_data_PREPARE$id)
ba_data_PREPARE <- ba_data_PREPARE %>%
  select(id, matches("(_abs|_log|_logz)$"))
ref_cols <- colnames(ba_data_diver)
df_list_aligned <- lapply(list(ba_data_diver, ba_data_BtB, ba_data_PRESCIENT, ba_data_PREPARE), function(df) {
  missing_cols <- setdiff(ref_cols, colnames(df))
  df[missing_cols] <- NA                
  df <- df[, ref_cols, drop = FALSE]    
  return(df)
})
ba_data_all <- bind_rows(df_list_aligned)
ba_data_all <- ba_data_all[, !grepl("PBA|SBA|BA_all", names(ba_data_all))]
abs_cols <- grep("_abs$", names(ba_data_all), value = TRUE)
mean_df <- as.data.frame(t(colMeans(ba_data_all[, abs_cols], na.rm = TRUE)))
mean_df$Unconjugated_PBA_abs <- mean_df$CA_abs        +mean_df$CDCA_abs           +mean_df$alpha_MCA_abs   +mean_df$beta_MCA_abs
mean_df$Conjugated_PBA_abs   <- mean_df$Glyco_CA_abs  +mean_df$Tauro_CA_abs       +mean_df$Glyco_CDCA_abs  +mean_df$Tauro_CDCA_abs +mean_df$Tauro_MCA_abs
mean_df$Reconjugated_PBA_abs <- mean_df$Leuco_CA_abs  +mean_df$Phenylalano_CA_abs +mean_df$Tyroso_CA_abs
mean_df$Unconjugated_SBA_abs <- mean_df$DCA_abs       +mean_df$LCA_abs            +mean_df$UDCA_abs
mean_df$Conjugated_SBA_abs   <- mean_df$Glyco_DCA_abs +mean_df$Tauro_DCA_abs      +mean_df$Glyco_LCA_abs   +mean_df$Tauro_LCA_abs  +mean_df$Glyco_UDCA_abs +mean_df$Tauro_UDCA_abs
mean_df$SBA_derivatives_abs  <- mean_df$Keto_DCA_abs  +mean_df$Iso_LCA_abs        +mean_df$Isoallo_LCA_abs +mean_df$Dehydro_LCA_abs
donut_data <- as.data.frame(t(mean_df))
donut_data$category <- rownames(donut_data)
donut_data <- donut_data[, c("category", setdiff(names(donut_data), "category"))]
rownames(donut_data) <- NULL
names(donut_data)[names(donut_data) == "V1"] <- "count"

keep_categories <- c(
  "Unconjugated_PBA_abs",
  "Conjugated_PBA_abs",
  "Reconjugated_PBA_abs",
  "Unconjugated_SBA_abs",
  "Conjugated_SBA_abs",
  "SBA_derivatives_abs"
)
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    "Unconjugated_PBA_abs" = "Unconjugated PBA",
                                    "Conjugated_PBA_abs" = "Host-conjugated PBA",
                                    "Reconjugated_PBA_abs" = "PBA microbial conjugate",
                                    "Unconjugated_SBA_abs" = "Unconjugated SBA",
                                    "Conjugated_SBA_abs" = "Host-conjugated SBA",
                                    "SBA_derivatives_abs" = "SBA microbial derivative"
)
category_colors <- c(
  "Unconjugated PBA" = "#F6D701", 
  "Host-conjugated PBA" = "#D6237F", 
  "PBA microbial conjugate" = "#FF8903",
  "Unconjugated SBA" = "#0739AB", 
  "Host-conjugated SBA" = "#02A94C", 
  "SBA microbial derivative" = "#0DA5F2"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1.5, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c("CA_abs", 
                     "CDCA_abs", 
                     "alpha_MCA_abs", 
                     "beta_MCA_abs")
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    CA_abs = "CA",
                                    CDCA_abs = "CDCA",
                                    alpha_MCA_abs = "alpha-MCA",
                                    beta_MCA_abs = "beta-MCA"
)
category_colors <- c(
  "CA" = "#F6D701", 
  "CDCA" = "#F6D701", 
  "alpha-MCA" = "#F6D701",
  "beta-MCA" = "#F6D701"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_1Unconjugated_PBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c("Glyco_CA_abs", 
                     "Tauro_CA_abs", 
                     "Glyco_CDCA_abs", 
                     "Tauro_CDCA_abs", 
                     "Tauro_MCA_abs")
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    Glyco_CA_abs = "Glyco-CA",
                                    Tauro_CA_abs = "Tauro-CA",
                                    Glyco_CDCA_abs = "Glyco-CDCA",
                                    Tauro_CDCA_abs = "Tauro-CDCA",
                                    Tauro_MCA_abs = "Tauro-MCA"
)
category_colors <- c(
  "Glyco-CA" = "#D6237F", 
  "Tauro-CA" = "#D6237F", 
  "Glyco-CDCA" = "#D6237F",
  "Tauro-CDCA" = "#D6237F", 
  "Tauro-MCA" = "#D6237F"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_2Conjugated_PBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c("Leuco_CA_abs", 
                     "Phenylalano_CA_abs", 
                     "Tyroso_CA_abs")
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    Leuco_CA_abs = "LeucoCA",
                                    Phenylalano_CA_abs = "PhenylalanoCA",
                                    Tyroso_CA_abs = "TyrosoCA"
)
category_colors <- c(
  "LeucoCA" = "#FF8903", 
  "PhenylalanoCA" = "#FF8903", 
  "TyrosoCA" = "#FF8903"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_3Reconjugated_PBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c("DCA_abs", 
                     "LCA_abs", 
                     "UDCA_abs")
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    DCA_abs = "DCA",
                                    LCA_abs = "LCA",
                                    UDCA_abs = "UDCA"
)
category_colors <- c(
  "DCA" = "#0739AB", 
  "LCA" = "#0739AB", 
  "UDCA" = "#0739AB"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_4Unconjugated SBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c("Glyco_DCA_abs", 
                     "Tauro_DCA_abs", 
                     "Glyco_LCA_abs", 
                     "Tauro_LCA_abs", 
                     "Glyco_UDCA_abs", 
                     "Tauro_UDCA_abs")
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    Glyco_DCA_abs = "Glyco-DCA",
                                    Tauro_DCA_abs = "Tauro-DCA",
                                    Glyco_LCA_abs = "Glyco-LCA",
                                    Tauro_LCA_abs = "Tauro-LCA",
                                    Glyco_UDCA_abs = "Glyco-UDCA",
                                    Tauro_UDCA_abs = "Tauro-UDCA"
)
category_colors <- c(
  "Glyco-DCA" = "#02A94C", 
  "Tauro-DCA" = "#02A94C", 
  "Glyco-LCA" = "#02A94C",
  "Tauro-LCA" = "#02A94C", 
  "Glyco-UDCA" = "#02A94C", 
  "Tauro-UDCA" = "#02A94C"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_5Conjugated_SBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c("Keto_DCA_abs", 
                     "Iso_LCA_abs", 
                     "Isoallo_LCA_abs", 
                     "Dehydro_LCA_abs")
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    Keto_DCA_abs = "KetoDCA",
                                    Iso_LCA_abs = "IsoLCA",
                                    Isoallo_LCA_abs = "IsoalloLCA",
                                    Dehydro_LCA_abs = "DehydroLCA"
)
category_colors <- c(
  "KetoDCA" = "#0DA5F2", 
  "IsoLCA" = "#0DA5F2", 
  "IsoalloLCA" = "#0DA5F2",
  "DehydroLCA" = "#0DA5F2"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_6SBA_derivatives.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

# melt data to create density plots
melt_data <- function(metab, name) {
  ba_data_metab <- subset(ba_data_all, select=c(metab))
  colnames(ba_data_metab)[colnames(ba_data_metab)==metab] <- "abundance"
  ba_data_metab$abundance <- as.numeric(as.character(ba_data_metab$abundance))
  ba_data_metab$Metabolite <- name
  return(ba_data_metab)
}
ba_data_Iso_LCA<-melt_data(metab="Iso_LCA_log", name="Iso-LCA")
ba_data_Isoallo_LCA<-melt_data(metab="Isoallo_LCA_log", name="Isoallo-LCA")
ba_data_Leuco_CA<-melt_data(metab="Leuco_CA_log", name="Leuco-CA")
ba_data_Phenylalano_CA<-melt_data(metab="Phenylalano_CA_log", name="Phenylalano-CA")
ba_data_Tyroso_CA<-melt_data(metab="Tyroso_CA_log", name="Tyroso-CA")
ba_data_Dehydro_LCA<-melt_data(metab="Dehydro_LCA_log", name="Dehydro-LCA")
ba_data_LCA<-melt_data(metab="LCA_log", name="LCA")
ba_data_CDCA<-melt_data(metab="CDCA_log", name="CDCA")
ba_data_DCA<-melt_data(metab="DCA_log", name="DCA")
ba_data_UDCA<-melt_data(metab="UDCA_log", name="UDCA")
ba_data_Keto_DCA<-melt_data(metab="Keto_DCA_log", name="Keto-DCA")
ba_data_alpha_MCA<-melt_data(metab="alpha_MCA_log", name="alpha-MCA")
ba_data_beta_MCA<-melt_data(metab="beta_MCA_log", name="beta-MCA")
ba_data_CA<-melt_data(metab="CA_log", name="CA")
ba_data_Glyco_LCA<-melt_data(metab="Glyco_LCA_log", name="Glyco-LCA")
ba_data_Glyco_CDCA<-melt_data(metab="Glyco_CDCA_log", name="Glyco-CDCA")
ba_data_Glyco_DCA<-melt_data(metab="Glyco_DCA_log", name="Glyco-DCA")
ba_data_Glyco_UDCA<-melt_data(metab="Glyco_UDCA_log", name="Glyco-UDCA")
ba_data_Glyco_CA<-melt_data(metab="Glyco_CA_log", name="Glyco-CA")
ba_data_Tauro_LCA<-melt_data(metab="Tauro_LCA_log", name="Tauro-LCA")
ba_data_Tauro_CDCA<-melt_data(metab="Tauro_CDCA_log", name="Tauro-CDCA")
ba_data_Tauro_DCA<-melt_data(metab="Tauro_DCA_log", name="Tauro-DCA")
ba_data_Tauro_UDCA<-melt_data(metab="Tauro_UDCA_log", name="Tauro-UDCA")
ba_data_Tauro_MCA<-melt_data(metab="Tauro_MCA_log", name="Tauro-MCA")
ba_data_Tauro_CA<-melt_data(metab="Tauro_CA_log", name="Tauro-CA")
ba_data_uncon_pba <- rbind(ba_data_CA,ba_data_CDCA,ba_data_alpha_MCA,ba_data_beta_MCA)
ba_data_hcon_pba <- rbind(ba_data_Tauro_CA,ba_data_Glyco_CA,ba_data_Tauro_CDCA,ba_data_Glyco_CDCA,ba_data_Tauro_MCA)
ba_data_mcon_pba <- rbind(ba_data_Leuco_CA,ba_data_Phenylalano_CA,ba_data_Tyroso_CA)
ba_data_uncon_sba <- rbind(ba_data_DCA,ba_data_LCA,ba_data_UDCA)
ba_data_hcon_sba <- rbind(ba_data_Tauro_DCA,ba_data_Glyco_DCA,ba_data_Tauro_LCA,ba_data_Glyco_LCA,ba_data_Tauro_UDCA,ba_data_Glyco_UDCA)
ba_data_mcon_sba <- rbind(ba_data_Keto_DCA,ba_data_Iso_LCA,ba_data_Isoallo_LCA,ba_data_Dehydro_LCA)

ba_data_uncon_pba[ba_data_uncon_pba$Metabolite == "CA", "Metabolite"] <- "2CA"
ba_data_uncon_pba[ba_data_uncon_pba$Metabolite == "CDCA", "Metabolite"] <- "3CDCA"
ba_data_uncon_pba[ba_data_uncon_pba$Metabolite == "alpha-MCA", "Metabolite"] <- "4alpha-MCA"
ba_data_uncon_pba[ba_data_uncon_pba$Metabolite == "beta-MCA", "Metabolite"] <- "1beta-MCA"
mu <- ddply(ba_data_uncon_pba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_uncon_pba, aes(x=abundance, color = Metabolite, fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("4alpha-MCA" = "#A9A9A9", "3CDCA" = "#A9A9A9", "2CA" = "#A9A9A9", "1beta-MCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("4alpha-MCA" = "#fbe94d", "3CDCA" = "#f9e026", "2CA" = "#f7d700", "1beta-MCA" = "#b79c00")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.21, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_uncon_pba.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Tauro-CA", "Metabolite"] <- "4Tauro-CA"
ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Glyco-CA", "Metabolite"] <- "2Glyco-CA"
ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Tauro-CDCA", "Metabolite"] <- "3Tauro-CDCA"
ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Glyco-CDCA", "Metabolite"] <- "1Glyco-CDCA"
ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Tauro-MCA", "Metabolite"] <- "5Tauro-MCA"
mu <- ddply(ba_data_hcon_pba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_hcon_pba, aes(x=abundance,color = Metabolite, fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("5Tauro-MCA" = "#A9A9A9", "4Tauro-CA" = "#A9A9A9", "3Tauro-CDCA" = "#A9A9A9", "2Glyco-CA" = "#A9A9A9", "1Glyco-CDCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("5Tauro-MCA" = "#f27fb2", "4Tauro-CA" = "#e94c99", "3Tauro-CDCA" = "#d6227f", "2Glyco-CA" = "#a71a63", "1Glyco-CDCA" = "#750f44")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.17, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_hcon_pba.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_mcon_pba[ba_data_mcon_pba$Metabolite == "Leuco-CA", "Metabolite"] <- "3Leuco-CA"
ba_data_mcon_pba[ba_data_mcon_pba$Metabolite == "Phenylalano-CA", "Metabolite"] <- "2Phenylalano-CA"
ba_data_mcon_pba[ba_data_mcon_pba$Metabolite == "Tyroso-CA", "Metabolite"] <- "1Tyroso-CA"
mu <- ddply(ba_data_mcon_pba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_mcon_pba, aes(x=abundance, color = Metabolite,fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("3Leuco-CA" = "#A9A9A9", "2Phenylalano-CA" = "#A9A9A9", "1Tyroso-CA" = "#A9A9A9")) +
  scale_fill_manual( values = c("3Leuco-CA" = "#ffad47", "2Phenylalano-CA" = "#ff8902", "1Tyroso-CA" = "#cc6b02")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.8, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_mcon_pba.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_uncon_sba[ba_data_uncon_sba$Metabolite == "DCA", "Metabolite"] <- "2DCA"
ba_data_uncon_sba[ba_data_uncon_sba$Metabolite == "LCA", "Metabolite"] <- "1LCA"
ba_data_uncon_sba[ba_data_uncon_sba$Metabolite == "UDCA", "Metabolite"] <- "3UDCA"
mu <- ddply(ba_data_uncon_sba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_uncon_sba, aes(x=abundance, color = Metabolite,fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("3UDCA" = "#A9A9A9", "2DCA" = "#A9A9A9", "1LCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("3UDCA" = "#b2c1e7","2DCA" = "#7992d4", "1LCA" = "#0839aa")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.21, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_uncon_sba.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Tauro-DCA", "Metabolite"] <- "4Tauro-DCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Glyco-DCA", "Metabolite"] <- "3Glyco-DCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Tauro-LCA", "Metabolite"] <- "6Tauro-LCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Glyco-LCA", "Metabolite"] <- "1Glyco-LCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Tauro-UDCA", "Metabolite"] <- "2Tauro-UDCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Glyco-UDCA", "Metabolite"] <- "5Glyco-UDCA"
mu <- ddply(ba_data_hcon_sba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_hcon_sba, aes(x=abundance, color = Metabolite,fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("6Tauro-LCA" = "#A9A9A9", "5Glyco-UDCA" = "#A9A9A9", "4Tauro-DCA" = "#A9A9A9", "3Glyco-DCA" = "#A9A9A9", "2Tauro-UDCA" = "#A9A9A9", "1Glyco-LCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("6Tauro-LCA" = "#8cd3a3", "5Glyco-UDCA" = "#6bc98b", "4Tauro-DCA" = "#4abf73", "3Glyco-DCA" = "#12a74d", "2Tauro-UDCA" = "#0e8b40", "1Glyco-LCA" = "#0b7033")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.21, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_hcon_sba.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_mcon_sba[ba_data_mcon_sba$Metabolite == "Keto-DCA", "Metabolite"] <- "3Keto-DCA"
ba_data_mcon_sba[ba_data_mcon_sba$Metabolite == "Iso-LCA", "Metabolite"] <- "1Iso-LCA"
ba_data_mcon_sba[ba_data_mcon_sba$Metabolite == "Isoallo-LCA", "Metabolite"] <- "4Isoallo-LCA"
ba_data_mcon_sba[ba_data_mcon_sba$Metabolite == "Dehydro-LCA", "Metabolite"] <- "2Dehydro-LCA"
mu <- ddply(ba_data_mcon_sba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_mcon_sba, aes(x=abundance, color = Metabolite,fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("4Isoallo-LCA" = "#A9A9A9", "3Keto-DCA" = "#A9A9A9", "2Dehydro-LCA" = "#A9A9A9", "1Iso-LCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("4Isoallo-LCA" = "#7bcff8", "3Keto-DCA" = "#45b9f5", "2Dehydro-LCA" = "#1085c2", "1Iso-LCA" = "#0d69a0")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.21, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_mcon_sba.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_mbs <- read.delim("./mbs/data_generated/ba_blood_mbs.tsv")
ba_data_mbs <- ba_data_mbs %>%
  select(
    id,
    matches("^(?!.*(PBA|SBA|BA_all)).*(_abs|_log|_logz)$", perl = TRUE)
  )
ba_data_PREPARE <- read.delim("./PREPARE/data_generated/ba_data_plasma_PREPARE.tsv")
colnames(ba_data_PREPARE)[colnames(ba_data_PREPARE) == "sample_id"] <- "id"
ba_data_PREPARE$id <- gsub("A", "111", ba_data_PREPARE$id)
ba_data_PREPARE$id <- gsub("B", "222", ba_data_PREPARE$id)
ba_data_PREPARE$id <- as.numeric(ba_data_PREPARE$id)
ba_data_PREPARE <- ba_data_PREPARE %>%
  select(id, matches("(_abs|_log|_logz)$"))
all_cols <- union(colnames(ba_data_mbs), colnames(ba_data_PREPARE))
align_columns <- function(df, all_cols) {
  missing_cols <- setdiff(all_cols, names(df))
  df[missing_cols] <- NA
  df <- df[, all_cols, drop = FALSE]
  return(df)
}
ba_data_mbs_aligned <- align_columns(ba_data_mbs, all_cols)
ba_data_PREPARE_aligned <- align_columns(ba_data_PREPARE, all_cols)
ba_data_mbs_aligned$id <- as.character(ba_data_mbs_aligned$id)
ba_data_PREPARE_aligned$id <- as.character(ba_data_PREPARE_aligned$id)
ba_data_all <- bind_rows(ba_data_mbs_aligned, ba_data_PREPARE_aligned)
ba_data_all <- ba_data_all[, !grepl("PBA|SBA|BA_all", names(ba_data_all))]

abs_cols <- grep("_abs$", names(ba_data_all), value = TRUE)
mean_df <- as.data.frame(t(colMeans(ba_data_all[, abs_cols], na.rm = TRUE)))
mean_df$Unconjugated_PBA_abs <- mean_df$CA_abs        +mean_df$CDCA_abs           
mean_df$Conjugated_PBA_abs   <- mean_df$Glyco_CA_abs  +mean_df$Tauro_CA_abs  +mean_df$Glyco_CDCA_abs  +mean_df$Tauro_CDCA_abs 
mean_df$Unconjugated_SBA_abs <- mean_df$DCA_abs       +mean_df$LCA_abs       +mean_df$UDCA_abs
mean_df$Conjugated_SBA_abs   <- mean_df$Glyco_DCA_abs +mean_df$Tauro_DCA_abs +mean_df$Glyco_LCA_abs   +mean_df$Glyco_UDCA_abs +mean_df$Tauro_UDCA_abs
mean_df$SBA_derivatives_abs  <- mean_df$Keto_DCA_abs  +mean_df$Iso_LCA_abs   +mean_df$Dehydro_LCA_abs
donut_data <- as.data.frame(t(mean_df))
donut_data$category <- rownames(donut_data)
donut_data <- donut_data[, c("category", setdiff(names(donut_data), "category"))]
rownames(donut_data) <- NULL
names(donut_data)[names(donut_data) == "V1"] <- "count"

keep_categories <- c(
  "Unconjugated_PBA_abs",
  "Conjugated_PBA_abs",
  #"Reconjugated_PBA_abs",
  "Unconjugated_SBA_abs",
  "Conjugated_SBA_abs",
  "SBA_derivatives_abs"
)
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    "Unconjugated_PBA_abs" = "Unconjugated PBA",
                                    "Conjugated_PBA_abs" = "Host-conjugated PBA",
                                    #"Reconjugated_PBA_abs" = "PBA microbial conjugate",
                                    "Unconjugated_SBA_abs" = "Unconjugated SBA",
                                    "Conjugated_SBA_abs" = "Host-conjugated SBA",
                                    "SBA_derivatives_abs" = "SBA microbial derivative"
)
category_colors <- c(
  "Unconjugated PBA" = "#F6D701", 
  "Host-conjugated PBA" = "#D6237F", 
  #"PBA microbial conjugate" = "#FF8903",
  "Unconjugated SBA" = "#0739AB", 
  "Host-conjugated SBA" = "#02A94C", 
  "SBA microbial derivative" = "#0DA5F2"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_plasma.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c(
  "CA_abs", 
  "CDCA_abs"
)
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    CA_abs = "CA",
                                    CDCA_abs = "CDCA"
)
category_colors <- c(
  "CA" = "#F6D701", 
  "CDCA" = "#F6D701"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_plasma_1Unconjugated_PBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c(
  "Glyco_CA_abs", 
  "Tauro_CA_abs", 
  "Glyco_CDCA_abs", 
  "Tauro_CDCA_abs"
)
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    Glyco_CA_abs = "Glyco-CA",
                                    Tauro_CA_abs = "Tauro-CA",
                                    Glyco_CDCA_abs = "Glyco-CDCA",
                                    Tauro_CDCA_abs = "Tauro-CDCA"
)
category_colors <- c(
  "Glyco-CA" = "#D6237F", 
  "Tauro-CA" = "#D6237F", 
  "Glyco-CDCA" = "#D6237F",
  "Tauro-CDCA" = "#D6237F"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_plasma_2Conjugated_PBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c(
  "DCA_abs", 
  "LCA_abs",
  "UDCA_abs"
)
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    DCA_abs = "DCA",
                                    LCA_abs = "LCA",
                                    UDCA_abs = "UDCA"
)
category_colors <- c(
  "DCA" = "#0739AB", 
  "LCA" = "#0739AB", 
  "UDCA" = "#0739AB"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1.5, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_plasma_3Unconjugated_SBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c(
  "Glyco_DCA_abs", 
  "Tauro_DCA_abs", 
  "Glyco_LCA_abs", 
  "Glyco_UDCA_abs", 
  "Tauro_UDCA_abs"
)
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    Glyco_DCA_abs = "Glyco-DCA",
                                    Tauro_DCA_abs = "Tauro-DCA",
                                    Glyco_LCA_abs = "Glyco-LCA",
                                    Glyco_UDCA_abs = "Glyco-UDCA",
                                    Tauro_UDCA_abs = "Tauro-UDCA"
)
category_colors <- c(
  "Glyco-DCA" = "#02A94C", 
  "Tauro-DCA" = "#02A94C", 
  "Glyco-LCA" = "#02A94C", 
  "Glyco-UDCA" = "#02A94C", 
  "Tauro-UDCA" = "#02A94C"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1.5, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_plasma_4Conjugated_SBA.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

keep_categories <- c(
  "Keto_DCA_abs", 
  "Iso_LCA_abs", 
  "Dehydro_LCA_abs"
)
donut_6cat <- donut_data[donut_data$category %in% keep_categories, ]
donut_6cat$category_label <- recode(donut_6cat$category,
                                    Keto_DCA_abs = "KetoDCA",
                                    Iso_LCA_abs = "IsoLCA",
                                    Dehydro_LCA_abs = "DehydroLCA"
)
category_colors <- c(
  "KetoDCA" = "#0DA5F2", 
  "IsoLCA" = "#0DA5F2", 
  "DehydroLCA" = "#0DA5F2"
)
donut_6cat$fraction <- donut_6cat$count / sum(donut_6cat$count)
donut_6cat <- donut_6cat[order(-donut_6cat$fraction), ]
donut_6cat$ymax <- cumsum(donut_6cat$fraction)
donut_6cat$ymin <- c(0, head(donut_6cat$ymax, n=-1))
donut_6cat$labelPosition <- (donut_6cat$ymax + donut_6cat$ymin) / 2
donut_6cat$label <- paste0(donut_6cat$category_label, ": ", round(donut_6cat$fraction * 100, 1), "%")
donut_6cat$label <- paste0(round(donut_6cat$fraction * 100, 1), "%")
p <- ggplot(donut_6cat, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category_label)) +
  geom_rect() +
  scale_fill_manual(values = category_colors) +
  coord_polar(theta = "y") +
  xlim(c(1.5, 4)) +
  theme_void() +
  theme(legend.position = "none")
p
ggsave(plot=p,file="./figure_generated/donut_all6cat_plasma_5SBA_derivatives.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

melt_data <- function(metab, name) {
  ba_data_metab <- subset(ba_data_all, select=c(metab))
  colnames(ba_data_metab)[colnames(ba_data_metab)==metab] <- "abundance"
  ba_data_metab$abundance <- as.numeric(as.character(ba_data_metab$abundance))
  ba_data_metab$Metabolite <- name
  return(ba_data_metab)
}
ba_data_CA<-melt_data(metab="CA_log", name="CA")
ba_data_Glyco_CA<-melt_data(metab="Glyco_CA_log", name="Glyco-CA")
ba_data_Tauro_CA<-melt_data(metab="Tauro_CA_log", name="Tauro-CA")
ba_data_CDCA<-melt_data(metab="CDCA_log", name="CDCA")
ba_data_Glyco_CDCA<-melt_data(metab="Glyco_CDCA_log", name="Glyco-CDCA")
ba_data_Tauro_CDCA<-melt_data(metab="Tauro_CDCA_log", name="Tauro-CDCA")
ba_data_DCA<-melt_data(metab="DCA_log", name="DCA")
ba_data_Glyco_DCA<-melt_data(metab="Glyco_DCA_log", name="Glyco-DCA")
ba_data_Tauro_DCA<-melt_data(metab="Tauro_DCA_log", name="Tauro-DCA")
ba_data_Keto_DCA<-melt_data(metab="Keto_DCA_log", name="Keto-DCA")
ba_data_LCA<-melt_data(metab="LCA_log", name="LCA")
ba_data_Glyco_LCA<-melt_data(metab="Glyco_LCA_log", name="Glyco-LCA")
ba_data_Iso_LCA<-melt_data(metab="Iso_LCA_log", name="Iso-LCA")
ba_data_Dehydro_LCA<-melt_data(metab="Dehydro_LCA_log", name="Dehydro-LCA")
ba_data_UDCA<-melt_data(metab="UDCA_log", name="UDCA")
ba_data_Glyco_UDCA<-melt_data(metab="Glyco_UDCA_log", name="Glyco-UDCA")
ba_data_Tauro_UDCA<-melt_data(metab="Tauro_UDCA_log", name="Tauro-UDCA")
ba_data_uncon_pba <- rbind(ba_data_CA,ba_data_CDCA)
ba_data_hcon_pba <- rbind(ba_data_Tauro_CA,ba_data_Glyco_CA,ba_data_Tauro_CDCA,ba_data_Glyco_CDCA)
ba_data_uncon_sba <- rbind(ba_data_DCA,ba_data_LCA,ba_data_UDCA)
ba_data_hcon_sba <- rbind(ba_data_Tauro_DCA,ba_data_Glyco_DCA,ba_data_Glyco_LCA,ba_data_Tauro_UDCA,ba_data_Glyco_UDCA)
ba_data_sbad <- rbind(ba_data_Keto_DCA,ba_data_Iso_LCA,ba_data_Dehydro_LCA)

ba_data_uncon_pba[ba_data_uncon_pba$Metabolite == "CA", "Metabolite"] <- "2CA"
ba_data_uncon_pba[ba_data_uncon_pba$Metabolite == "CDCA", "Metabolite"] <- "3CDCA"
mu <- ddply(ba_data_uncon_pba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_uncon_pba, aes(x=abundance, color = Metabolite, fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("3CDCA" = "#A9A9A9", "2CA" = "#A9A9A9")) +
  scale_fill_manual( values = c("3CDCA" = "#f9e026", "2CA" = "#f7d700")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.21, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_uncon_pba_mbs.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Tauro-CA", "Metabolite"] <- "4Tauro-CA"
ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Glyco-CA", "Metabolite"] <- "2Glyco-CA"
ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Tauro-CDCA", "Metabolite"] <- "3Tauro-CDCA"
ba_data_hcon_pba[ba_data_hcon_pba$Metabolite == "Glyco-CDCA", "Metabolite"] <- "1Glyco-CDCA"
mu <- ddply(ba_data_hcon_pba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_hcon_pba, aes(x=abundance,color = Metabolite, fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("4Tauro-CA" = "#A9A9A9", "3Tauro-CDCA" = "#A9A9A9", "2Glyco-CA" = "#A9A9A9", "1Glyco-CDCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("4Tauro-CA" = "#e94c99", "3Tauro-CDCA" = "#d6227f", "2Glyco-CA" = "#a71a63", "1Glyco-CDCA" = "#750f44")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.21, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_hcon_pba_mbs.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_uncon_sba[ba_data_uncon_sba$Metabolite == "DCA", "Metabolite"] <- "3DCA"
ba_data_uncon_sba[ba_data_uncon_sba$Metabolite == "LCA", "Metabolite"] <- "2LCA"
ba_data_uncon_sba[ba_data_uncon_sba$Metabolite == "UDCA", "Metabolite"] <- "1UDCA"
mu <- ddply(ba_data_uncon_sba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_uncon_sba, aes(x=abundance, color = Metabolite,fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("1UDCA" = "#A9A9A9", "3DCA" = "#A9A9A9", "2LCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("1UDCA" = "#b2c1e7","3DCA" = "#7992d4", "2LCA" = "#0839aa")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.13, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_uncon_sba_mbs.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Tauro-DCA", "Metabolite"] <- "4Tauro-DCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Glyco-DCA", "Metabolite"] <- "3Glyco-DCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Glyco-LCA", "Metabolite"] <- "1Glyco-LCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Tauro-UDCA", "Metabolite"] <- "2Tauro-UDCA"
ba_data_hcon_sba[ba_data_hcon_sba$Metabolite == "Glyco-UDCA", "Metabolite"] <- "5Glyco-UDCA"
mu <- ddply(ba_data_hcon_sba, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_hcon_sba, aes(x=abundance, color = Metabolite,fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("5Glyco-UDCA" = "#A9A9A9", "4Tauro-DCA" = "#A9A9A9", "3Glyco-DCA" = "#A9A9A9", "2Tauro-UDCA" = "#A9A9A9", "1Glyco-LCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("5Glyco-UDCA" = "#6bc98b", "4Tauro-DCA" = "#4abf73", "3Glyco-DCA" = "#12a74d", "2Tauro-UDCA" = "#0e8b40", "1Glyco-LCA" = "#0b7033")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.9, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_hcon_sba_mbs.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)

ba_data_sbad[ba_data_sbad$Metabolite == "Keto-DCA", "Metabolite"] <- "3Keto-DCA"
ba_data_sbad[ba_data_sbad$Metabolite == "Iso-LCA", "Metabolite"] <- "1Iso-LCA"
ba_data_sbad[ba_data_sbad$Metabolite == "Isoallo-LCA", "Metabolite"] <- "4Isoallo-LCA"
ba_data_sbad[ba_data_sbad$Metabolite == "Dehydro-LCA", "Metabolite"] <- "2Dehydro-LCA"
mu <- ddply(ba_data_sbad, .(Metabolite), summarise, grp.mean=mean(abundance, na.rm = TRUE))
mu
p<-ggplot(ba_data_sbad, aes(x=abundance, color = Metabolite,fill=Metabolite)) +
  xlab(expression(log[10](abundance))) +
  ylab("Density") +
  scale_color_manual(values = c("4Isoallo-LCA" = "#A9A9A9", "3Keto-DCA" = "#A9A9A9", "2Dehydro-LCA" = "#A9A9A9", "1Iso-LCA" = "#A9A9A9")) +
  scale_fill_manual( values = c("4Isoallo-LCA" = "#7bcff8", "3Keto-DCA" = "#45b9f5", "2Dehydro-LCA" = "#1085c2", "1Iso-LCA" = "#0d69a0")) +
  geom_density(alpha=1)+
  theme(legend.position = c(0.7, 0.8), 
        legend.title = element_blank(),
        legend.text = element_text(color = "black",size=5),
        plot.title = element_text(color = "black",size=20),
        axis.title.x=element_text(color = "black",size=25),
        axis.title.y=element_text(color = "black",size=25),
        axis.text.y=element_blank(),
        axis.text.x=element_text(color = "black",size=25),
        axis.line.x = element_line(color="black", size = 1),
        axis.line.y = element_line(color="black", size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.3, "cm"),  # Increase tick length
        axis.ticks.x = element_line(color = "black", size = 1),
        axis.ticks.y = element_blank())
p
ggsave(plot=p,file="./figure_generated/ba_data_sbad_mbs.svg",device="svg",width=4,height=4, pointsize=10,limitsize = FALSE)
