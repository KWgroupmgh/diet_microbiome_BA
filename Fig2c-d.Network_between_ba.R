
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(igraph)
library(reshape2)
library(corrr)
library(dplyr)
library(extrafont)
library(cowplot)
library(gridExtra)
library(grid)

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
ba_data_all <- subset(
  ba_data_all,
  select = grep("_log$", names(ba_data_all), value = TRUE)[!grepl("BA", grep("_log$", names(ba_data_all), value = TRUE))]
)
colnames(ba_data_all) <- sub("_log$", "", colnames(ba_data_all))
ba_data_all <- ba_data_all[!apply(is.na(ba_data_all), 1, all), ]
ba_data_all[] <- lapply(ba_data_all, as.numeric)
cor_mat <- cor(ba_data_all, method = "spearman", use = "pairwise.complete.obs")
cor_mat[lower.tri(cor_mat, diag = TRUE)] <- NA
cor_df <- melt(cor_mat, na.rm = TRUE)
colnames(cor_df) <- c("from", "to", "weight")
threshold <- 0.46
cor_df <- subset(cor_df, abs(weight) > threshold)
g <- graph_from_data_frame(cor_df, directed = FALSE)
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "PBA microbial conjugate"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "SBA microbial derivative"
categories <- ba_group$ba_group6c
names(categories) <- ba_group$ba1
category_colors <- c(
  "Unconjugated PBA" = "#F6D701", 
  "Host-conjugated PBA" = "#D6237F", 
  "PBA microbial conjugate" = "#FF8903",
  "Unconjugated SBA" = "#0739AB", 
  "Host-conjugated SBA" = "#02A94C", 
  "SBA microbial derivative" = "#0DA5F2"
)
ba_colors <- c(
  "alpha_MCA" = "#fbe94d", 
  "CDCA" = "#f9e026", 
  "CA" = "#f7d700", 
  "beta_MCA" = "#b79c00",
  "Tauro_MCA" = "#f27fb2", 
  "Tauro_CA" = "#e94c99", 
  "Tauro_CDCA" = "#d6227f", 
  "Glyco_CA" = "#a71a63", 
  "Glyco_CDCA" = "#750f44",
  "Leuco_CA" = "#ffad47", 
  "Phenylalano_CA" = "#ff8902", 
  "Tyroso_CA" = "#cc6b02",
  "UDCA" = "#b2c1e7",
  "DCA" = "#7992d4", 
  "LCA" = "#0839aa",
  "Tauro_LCA" = "#8cd3a3", 
  "Glyco_UDCA" = "#6bc98b", 
  "Tauro_DCA" = "#4abf73", 
  "Glyco_DCA" = "#12a74d", 
  "Tauro_UDCA" = "#0e8b40", 
  "Glyco_LCA" = "#0b7033",
  "Isoallo_LCA" = "#7bcff8", 
  "Keto_DCA" = "#45b9f5", 
  "Dehydro_LCA" = "#1085c2", 
  "Iso_LCA" = "#0d69a0"
)
V(g)$color <- ba_colors[V(g)$name]
V(g)$size <- degree(g) * 1 + 5
V(g)$frame.color <- "gray20"
node_labels <- ba_group$ba
names(node_labels) <- ba_group$ba1
V(g)$label <- node_labels[V(g)$name]

E(g)$color <- ifelse(E(g)$weight > 0, "firebrick", "#0d69a0")
E(g)$width <- (abs(E(g)$weight) ^ 2) *2
E(g)$abs_weight <- abs(E(g)$weight)

layout <- layout_with_fr(g, weights = E(g)$abs_weight, niter = 2000)
layout <- layout * 2

svg(filename = "./figure_generated/network_ba_stool.svg", family = "Arial", width = 6, height = 6, pointsize = 10)
par(mar = c(0, 0, 0, 0))  
plot(g,
     layout = layout,
     vertex.label = NA,  
     vertex.label.family = "Arial",
     vertex.label.color = "black",
     vertex.label.cex = 0.7,
     vertex.size = V(g)$size,
     edge.width = E(g)$width,
     edge.color = E(g)$color,
     vertex.color = V(g)$color)
dev.off()

ba_data_mbs <- read.delim("./mbs/data_generated/ba_blood_mbs.tsv")
ba_data_mbs <- subset(
  ba_data_mbs,
  select = grep("_log$", names(ba_data_mbs), value = TRUE)[!grepl("BA", grep("_log$", names(ba_data_mbs), value = TRUE))]
)
ba_data_PREPARE <- read.delim("./PREPARE/data_generated/ba_data_plasma_PREPARE.tsv")
colnames(ba_data_PREPARE)[colnames(ba_data_PREPARE) == "sample_id"] <- "id"
ba_data_PREPARE$id <- gsub("A", "111", ba_data_PREPARE$id)
ba_data_PREPARE$id <- gsub("B", "222", ba_data_PREPARE$id)
ba_data_PREPARE$id <- as.numeric(ba_data_PREPARE$id)
ba_data_PREPARE <- subset(
  ba_data_PREPARE,
  select = grep("_log$", names(ba_data_PREPARE), value = TRUE)[!grepl("BA", grep("_log$", names(ba_data_PREPARE), value = TRUE))]
)
all_cols <- union(colnames(ba_data_mbs), colnames(ba_data_PREPARE))
align_columns <- function(df, all_cols) {
  missing_cols <- setdiff(all_cols, names(df))
  df[missing_cols] <- NA
  df <- df[, all_cols, drop = FALSE]
  return(df)
}
ba_data_mbs_aligned <- align_columns(ba_data_mbs, all_cols)
ba_data_PREPARE_aligned <- align_columns(ba_data_PREPARE, all_cols)
ba_data_all <- bind_rows(ba_data_mbs_aligned, ba_data_PREPARE_aligned)
colnames(ba_data_all) <- sub("_log$", "", colnames(ba_data_all))
ba_data_all <- ba_data_all[!apply(is.na(ba_data_all), 1, all), ]
ba_data_all[] <- lapply(ba_data_all, as.numeric)
cor_mat <- cor(ba_data_all, method = "spearman", use = "pairwise.complete.obs")
cor_mat[lower.tri(cor_mat, diag = TRUE)] <- NA  # Keep upper triangle only to avoid duplicates
cor_df <- melt(cor_mat, na.rm = TRUE)
colnames(cor_df) <- c("from", "to", "weight")
threshold <- 0.46
cor_df <- subset(cor_df, abs(weight) > threshold)
g <- graph_from_data_frame(cor_df, directed = FALSE)
ba_group <- read.delim("./data_generated/ba_group.tsv")
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_PBA"] <- "Unconjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_PBA"] <- "Host-conjugated PBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Reconjugated_PBA"] <- "PBA microbial conjugate"
ba_group$ba_group6c[ba_group$ba_group6c == "Unconjugated_SBA"] <- "Unconjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "Conjugated_SBA"] <- "Host-conjugated SBA"
ba_group$ba_group6c[ba_group$ba_group6c == "SBA_derivatives"] <- "SBA microbial derivative"
categories <- ba_group$ba_group6c
names(categories) <- ba_group$ba1
category_colors <- c(
  "Unconjugated PBA" = "#F6D701", 
  "Host-conjugated PBA" = "#D6237F", 
  "PBA microbial conjugate" = "#FF8903",
  "Unconjugated SBA" = "#0739AB", 
  "Host-conjugated SBA" = "#02A94C", 
  "SBA microbial derivative" = "#0DA5F2"
)
ba_colors <- c(
  "alpha_MCA" = "#fbe94d", 
  "CDCA" = "#f9e026", 
  "CA" = "#f7d700", 
  "beta_MCA" = "#b79c00",
  "Tauro_MCA" = "#f27fb2", 
  "Tauro_CA" = "#e94c99", 
  "Tauro_CDCA" = "#d6227f", 
  "Glyco_CA" = "#a71a63", 
  "Glyco_CDCA" = "#750f44",
  "Leuco_CA" = "#ffad47", 
  "Phenylalano_CA" = "#ff8902", 
  "Tyroso_CA" = "#cc6b02",
  "UDCA" = "#b2c1e7",
  "DCA" = "#7992d4", 
  "LCA" = "#0839aa",
  "Tauro_LCA" = "#8cd3a3", 
  "Glyco_UDCA" = "#6bc98b", 
  "Tauro_DCA" = "#4abf73", 
  "Glyco_DCA" = "#12a74d", 
  "Tauro_UDCA" = "#0e8b40", 
  "Glyco_LCA" = "#0b7033",
  "Isoallo_LCA" = "#7bcff8", 
  "Keto_DCA" = "#45b9f5", 
  "Dehydro_LCA" = "#1085c2", 
  "Iso_LCA" = "#0d69a0"
)
V(g)$color <- ba_colors[V(g)$name]
V(g)$size <- degree(g) * 1 + 5
V(g)$frame.color <- "gray20"
node_labels <- ba_group$ba
names(node_labels) <- ba_group$ba1
V(g)$label <- node_labels[V(g)$name]
E(g)$color <- ifelse(E(g)$weight > 0, "firebrick", "#0d69a0")
E(g)$width <- (abs(E(g)$weight) ^ 2) * 2
E(g)$abs_weight <- abs(E(g)$weight)
layout <- layout_with_fr(g, weights = E(g)$abs_weight, niter = 2000)
layout <- layout * 2
svg(filename = "./figure_generated/network_ba_plasma.svg", family = "Arial", width = 6, height = 6, pointsize = 10)
par(mar = c(0, 0, 0, 0))  
plot(g,
     layout = layout,
     vertex.label = NA,  
     vertex.label.family = "Arial",
     vertex.label.color = "black",
     vertex.label.cex = 0.9,
     vertex.size = V(g)$size,
     edge.width = E(g)$width,
     edge.color = E(g)$color,
     vertex.color = V(g)$color)
dev.off()

edge_color_df <- data.frame(
  correlation = factor(c("Positive", "Negative"), levels = rev(c("Positive", "Negative"))),
  color = rev(c("firebrick", "#0d69a0"))
)
edge_color_plot <- ggplot(edge_color_df, aes(x = 1, y = correlation)) +
  geom_segment(aes(xend = 1.4, yend = correlation, color = correlation), size = 4) +
  scale_color_manual(values = setNames(edge_color_df$color, levels(edge_color_df$correlation)), guide = "none") +
  theme_void() +
  geom_text(aes(x = 1.5, label = correlation), hjust = 0, size = 11, color = "black") +
  ggtitle("Spearman's correlation") +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    legend.position = "none",
    plot.title = element_text(
      hjust = 1,
      size = 32,
      face = "bold"
    )
  ) +
  coord_fixed(ratio = 0.3) 
edge_color_plot
ggsave("./figure_generated/network_common_legend_edge_color.svg", edge_color_plot, width = 7, height = 2)

edge_strength_df <- data.frame(
  correlation = c(0.4, 0.6, 0.8),
  width = (c(0.4, 0.6, 0.8)^2) * 2
)
edge_plot <- ggplot(edge_strength_df, aes(x = 1, y = correlation)) +
  geom_segment(aes(xend = 1.4, yend = correlation, size = width), color = "gray40") +
  scale_size_continuous(range = range(edge_strength_df$width), guide = "none") +
  theme_void() +
  geom_text(aes(x = 1.6, label = paste0("r = ", correlation)), hjust = 0, size = 11) +
  ggtitle("Correlation strength") +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.4,
      size = 32,
      face = "bold"
    ))+
edge_plot
ggsave("./figure_generated/network_common_legend_edge_plot.svg", edge_plot, width = 6, height = 2.5)

node_degree_df <- data.frame(
  degree = c(1, 3, 5, 7),
  size = c(1, 3, 5, 7) * 1 + 5
)
node_size_plot <- ggplot(node_degree_df, aes(x = 1, y = degree)) +
  geom_point(aes(size = size), color = "gray20", fill = "gray80", shape = 21) +
  scale_size_identity(guide = "none") +
  theme_void() +
  geom_text(aes(x = 1.2, label = paste0("", degree)), hjust = 0, size = 5) +
  ggtitle("Connectivity degree") +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.4,
      size = 15,
      face = "bold"
    ))
node_size_plot
ggsave("./figure_generated/network_common_legend_node_size.svg", node_size_plot, width = 3, height = 2)
