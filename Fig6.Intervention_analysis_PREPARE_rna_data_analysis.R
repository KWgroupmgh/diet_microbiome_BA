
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
library(reshape2)
library(readxl)
library(ggrepel)

ba_msmi_methano_lca <- read.delim("./PREPARE/data_generated/PREPARE_rna_all_data.tsv")
rna_names <- scan("./PREPARE/data_generated/merged_data_colnames_all.txt",what = character())
ba_names_clean <- colnames(ba_msmi_methano_lca) %>%stringr::str_remove("_(pre|post)$") %>% unique()
rna_intersect <- intersect(ba_names_clean, rna_names)
length(rna_intersect)
ba_vars <- c("LCA_log","Glyco_LCA_log","Iso_LCA_log","Dehydro_LCA_log")
ba_pre <- paste0(ba_vars, "_pre")
rna_pre <- paste0(rna_intersect, "_pre")
ba_pre <- intersect(ba_pre, colnames(ba_msmi_methano_lca))
rna_pre <- intersect(rna_pre, colnames(ba_msmi_methano_lca))
cor_results <- expand_grid(BA = ba_pre,RNA = rna_pre) %>%
  mutate(result = map2(BA, RNA, function(ba, rna) {x <- ba_msmi_methano_lca[[ba]]y <- ba_msmi_methano_lca[[rna]]
  keep <- complete.cases(x, y)
      test <- cor.test(x[keep],y[keep],method = "spearman",exact = FALSE)
      tibble(r = unname(test$estimate),p = test$p.value,n = sum(keep))})) %>%
  unnest(result) %>%
  mutate(BA = str_remove(BA, "_log_pre$"),RNA = str_remove(RNA, "_pre$"),neg_log10_p = -log10(p),FDR = p.adjust(p, method = "BH"))
rna_names <- scan("./PREPARE/data_generated/merged_data_colnames.txt",what = character())
rna_names <- rna_names %>% stringr::str_remove("_(pre|post)$") %>% unique()
cor_results <- cor_results %>%
  mutate(selected = RNA %in% rna_names,label = paste0(RNA, " (", BA, ")"))
table(cor_results$selected)
ggplot(cor_results, aes(x = r, y = neg_log10_p)) +
  geom_point(color = "grey70",alpha = 0.6,size = 2) +
  geom_point(data = cor_results %>% filter(selected),color = "red",alpha = 0.9,size = 2.5) +
  geom_text_repel(data = cor_results %>% filter(selected, p < 0.05),aes(label = label),size = 3,max.overlaps = Inf,box.padding = 0.4,point.padding = 0.3) +
  geom_hline(yintercept = -log10(0.05),linetype = "dashed") +
  geom_vline(xintercept = 0,linetype = "dashed") +
  theme_bw() + labs(x = "Spearman r",y = expression(-log[10](P))) +
  theme(panel.grid.minor = element_blank(),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10))

######## BA change vs RNA change #########
ba_msmi_methano_lca <- read.delim("./PREPARE/data_generated/PREPARE_rna_all_data.tsv")
rna_names_all <- scan("./PREPARE/data_generated/merged_data_colnames_all.txt",what = character())
rna_names_all <- rna_names_all %>% stringr::str_remove("_(pre|post)$") %>% unique()
data_names_clean <- colnames(ba_msmi_methano_lca) %>% stringr::str_remove("_(pre|post)$") %>% unique()
rna_intersect <- intersect(data_names_clean, rna_names_all)
length(rna_intersect)
ba_vars <- c("LCA_log","Glyco_LCA_log","Iso_LCA_log","Dehydro_LCA_log")
ba_vars <- ba_vars[paste0(ba_vars, "_pre") %in% colnames(ba_msmi_methano_lca) &paste0(ba_vars, "_post") %in% colnames(ba_msmi_methano_lca)]
ba_vars
rna_intersect <- rna_intersect[paste0(rna_intersect, "_pre") %in% colnames(ba_msmi_methano_lca) &paste0(rna_intersect, "_post") %in% colnames(ba_msmi_methano_lca)]
length(rna_intersect)
for (ba in ba_vars) {
  ba_msmi_methano_lca[[paste0(ba, "_change")]] <-
    ba_msmi_methano_lca[[paste0(ba, "_post")]] -
    ba_msmi_methano_lca[[paste0(ba, "_pre")]]}
for (rna in rna_intersect) {
  ba_msmi_methano_lca[[paste0(rna, "_change")]] <-
    ba_msmi_methano_lca[[paste0(rna, "_post")]] -
    ba_msmi_methano_lca[[paste0(rna, "_pre")]]}
cor_results_change <- expand_grid(BA = ba_vars,RNA = rna_intersect) %>%
  mutate(result = map2(BA, RNA, function(ba, rna) {
      x <- ba_msmi_methano_lca[[paste0(ba, "_change")]]
      y <- ba_msmi_methano_lca[[paste0(rna, "_change")]]
      keep <- complete.cases(x, y)
      if (sum(keep) < 3 || length(unique(x[keep])) < 2 || length(unique(y[keep])) < 2) {
        return(tibble(r = NA_real_,p = NA_real_,n = sum(keep)))}
      test <- cor.test(x[keep],y[keep],method = "spearman",exact = FALSE)
      tibble(r = unname(test$estimate),p = test$p.value,n = sum(keep))})) %>%
  unnest(result) %>%
  mutate(BA = str_remove(BA, "_log$"),neg_log10_p = -log10(p),FDR = p.adjust(p, method = "BH"))
rna_names_short <- scan("./PREPARE/data_generated/merged_data_colnames.txt",what = character())
rna_names_short <- rna_names_short %>% stringr::str_remove("_(pre|post)$") %>% unique()
cor_results_change <- cor_results_change %>%
  mutate(selected = RNA %in% rna_names_short,label = paste0(RNA, " (", BA, ")"))
table(cor_results_change$selected)
cor_results_change %>% filter(selected, p < 0.05) %>% arrange(p) %>% select(RNA, BA, r, p, FDR, n)
ggplot(cor_results_change, aes(x = r, y = neg_log10_p)) +
  geom_point(color = "grey70",alpha = 0.6,size = 2) +
  geom_point(data = cor_results_change %>% filter(selected),color = "red",alpha = 0.9,size = 2.5) +
  geom_text_repel(data = cor_results_change %>% filter(selected, p < 0.05), aes(label = label),size = 3,max.overlaps = Inf,box.padding = 0.4,point.padding = 0.3) +
  geom_hline(yintercept = -log10(0.05),linetype = "dashed") +
  geom_vline(xintercept = 0,linetype = "dashed") +
  theme_bw() +
  labs(x = expression("Spearman " * r ~ "(Delta RNA vs. Delta BA)"),y = expression(-log[10](P))) +
  theme(panel.grid.minor = element_blank(),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10))

ba_msmi_methano_lca <- read.delim("./PREPARE/data_generated/PREPARE_rna_data.tsv")

##################      PYY NPY2R carriers         ##############
summary(ba_msmi_methano_lca$NPY2R_pre)
ba_msmi_methano_lca_car <- ba_msmi_methano_lca[ba_msmi_methano_lca$NPY2R_pre > 4, ]

### 1.Dehydro_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Dehydro_LCA_log_pre, Dehydro_LCA_log_post)
t.test(msmi_pre_post$Dehydro_LCA_log_pre, msmi_pre_post$Dehydro_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p1 <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "3-OxoLCA (log10)") +
  scale_x_discrete(labels = c("Dehydro_LCA_log_pre" = "Before",
                              "Dehydro_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.1.3oxoLCA_in_PYYcarrier.svg", plot = p1, width = 3.5, height = 4.5)
dev.off()
print(p1)

### 2.LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, LCA_log_pre, LCA_log_post)
t.test(msmi_pre_post$LCA_log_pre, msmi_pre_post$LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "LCA (log10)") +
  scale_x_discrete(labels = c("LCA_log_pre" = "Before",
                              "LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.2.LCA_in_PYYcarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 3.Iso_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Iso_LCA_log_pre, Iso_LCA_log_post)
t.test(msmi_pre_post$Iso_LCA_log_pre, msmi_pre_post$Iso_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "Iso_LCA (log10)") +
  scale_x_discrete(labels = c("Iso_LCA_log_pre" = "Before",
                              "Iso_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.3.Iso_LCA_in_PYYcarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 4.Glyco_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Glyco_LCA_log_pre, Glyco_LCA_log_post)
t.test(msmi_pre_post$Glyco_LCA_log_pre, msmi_pre_post$Glyco_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "Glyco_LCA (log10)") +
  scale_x_discrete(labels = c("Glyco_LCA_log_pre" = "Before",
                              "Glyco_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.4.Glyco_LCA_in_PYYcarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

####################         PYY NPY2R  Non-carriers         ##################
ba_msmi_methano_lca_noncar <- ba_msmi_methano_lca[ba_msmi_methano_lca$NPY2R_pre <= 4, ]

### 1.Dehydro_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Dehydro_LCA_log_pre, Dehydro_LCA_log_post)
t.test(msmi_pre_post$Dehydro_LCA_log_pre, msmi_pre_post$Dehydro_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p2 <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "3-OxoLCA (log10)") +
  scale_x_discrete(labels = c("Dehydro_LCA_log_pre" = "Before",
                              "Dehydro_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.1.3oxoLCA_in_PYYnoncarrier.svg", plot = p2, width = 3.5, height = 4.5)
dev.off()
print(p2)

### 2.LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, LCA_log_pre, LCA_log_post)
t.test(msmi_pre_post$LCA_log_pre, msmi_pre_post$LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "LCA (log10)") +
  scale_x_discrete(labels = c("LCA_log_pre" = "Before",
                              "LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.2.LCA_in_PYYnoncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 3.Iso_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Iso_LCA_log_pre, Iso_LCA_log_post)
t.test(msmi_pre_post$Iso_LCA_log_pre, msmi_pre_post$Iso_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "Iso_LCA (log10)") +
  scale_x_discrete(labels = c("Iso_LCA_log_pre" = "Before",
                              "Iso_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.3.Iso_LCA_in_PYYnoncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 4.Glyco_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Glyco_LCA_log_pre, Glyco_LCA_log_post)
t.test(msmi_pre_post$Glyco_LCA_log_pre, msmi_pre_post$Glyco_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "Glyco_LCA (log10)") +
  scale_x_discrete(labels = c("Glyco_LCA_log_pre" = "Before",
                              "Glyco_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.4.Glyco_LCA_in_PYYnoncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

##################      GLP1R carriers         ##############
summary(ba_msmi_methano_lca$GLP1R_pre)
ba_msmi_methano_lca_car <- ba_msmi_methano_lca[ba_msmi_methano_lca$GLP1R_pre > 2, ]

### 1.Dehydro_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Dehydro_LCA_log_pre, Dehydro_LCA_log_post)
t.test(msmi_pre_post$Dehydro_LCA_log_pre, msmi_pre_post$Dehydro_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p1 <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "3-OxoLCA (log10)") +
  scale_x_discrete(labels = c("Dehydro_LCA_log_pre" = "Before",
                              "Dehydro_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.1.3oxoLCA_in_GLP1carrier.svg", plot = p1, width = 3.5, height = 4.5)
dev.off()
print(p1)

### 2.LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, LCA_log_pre, LCA_log_post)
t.test(msmi_pre_post$LCA_log_pre, msmi_pre_post$LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "LCA (log10)") +
  scale_x_discrete(labels = c("LCA_log_pre" = "Before",
                              "LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.2.LCA_in_GLP1carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 3.Iso_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Iso_LCA_log_pre, Iso_LCA_log_post)
t.test(msmi_pre_post$Iso_LCA_log_pre, msmi_pre_post$Iso_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "Iso_LCA (log10)") +
  scale_x_discrete(labels = c("Iso_LCA_log_pre" = "Before",
                              "Iso_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.3.Iso_LCA_in_GLP1carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 4.Glyco_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Glyco_LCA_log_pre, Glyco_LCA_log_post)
t.test(msmi_pre_post$Glyco_LCA_log_pre, msmi_pre_post$Glyco_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "Glyco_LCA (log10)") +
  scale_x_discrete(labels = c("Glyco_LCA_log_pre" = "Before",
                              "Glyco_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.4.Glyco_LCA_in_GLP1carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

####################         GLP1R  Non-carriers         ##################
ba_msmi_methano_lca_noncar <- ba_msmi_methano_lca[ba_msmi_methano_lca$GLP1R_pre <= 2, ]

### 1.Dehydro_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Dehydro_LCA_log_pre, Dehydro_LCA_log_post)
t.test(msmi_pre_post$Dehydro_LCA_log_pre, msmi_pre_post$Dehydro_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p2 <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "3-OxoLCA (log10)") +
  scale_x_discrete(labels = c("Dehydro_LCA_log_pre" = "Before",
                              "Dehydro_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.1.3oxoLCA_in_GLP1noncarrier.svg", plot = p2, width = 3.5, height = 4.5)
dev.off()
print(p2)

### 2.LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, LCA_log_pre, LCA_log_post)
t.test(msmi_pre_post$LCA_log_pre, msmi_pre_post$LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "LCA (log10)") +
  scale_x_discrete(labels = c("LCA_log_pre" = "Before",
                              "LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.2.LCA_in_GLP1noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 3.Iso_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Iso_LCA_log_pre, Iso_LCA_log_post)
t.test(msmi_pre_post$Iso_LCA_log_pre, msmi_pre_post$Iso_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "Iso_LCA (log10)") +
  scale_x_discrete(labels = c("Iso_LCA_log_pre" = "Before",
                              "Iso_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.3.Iso_LCA_in_GLP1noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 4.Glyco_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Glyco_LCA_log_pre, Glyco_LCA_log_post)
t.test(msmi_pre_post$Glyco_LCA_log_pre, msmi_pre_post$Glyco_LCA_log_post, paired = TRUE)
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "Glyco_LCA (log10)") +
  scale_x_discrete(labels = c("Glyco_LCA_log_pre" = "Before",
                              "Glyco_LCA_log_post" = "After")) +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(color = "black", size = 18, hjust = 0.5),
    axis.title.x = element_text(color = "black", size = 18),
    axis.title.y = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 18),
    axis.line.x = element_line(color = "black", size = 0.8),
    axis.line.y = element_line(color = "black", size = 0.8),
    axis.ticks.x = element_line(color = "black", size = 0.8),
    axis.ticks.y = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.2, "cm")
  )
ggsave("./figure_generated/Trial_intervention.vs.4.Glyco_LCA_in_GLP1noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

ba_msmi_methano_lca <- read.delim("./PREPARE/data_generated/PREPARE_rna_data.tsv")
ba_vars <- c(
  "LCA_log",
  "Glyco_LCA_log",
  "Iso_LCA_log",
  "Dehydro_LCA_log"
)
pre_vars <- grep("_pre$", colnames(ba_msmi_methano_lca), value = TRUE)
genes <- sub("_pre$", "", pre_vars)
genes <- setdiff(genes, ba_vars)
genes <- genes[paste0(genes, "_pre") %in% colnames(ba_msmi_methano_lca)]
run_ba_ttest <- function(data, ba, gene, group_label, gene_median) {
  pre_col  <- paste0(ba, "_pre")
  post_col <- paste0(ba, "_post")
  pre  <- data[[pre_col]]
  post <- data[[post_col]]
  complete <- complete.cases(pre, post)
  pre  <- pre[complete]
  post <- post[complete]
  if (length(pre) < 2) {return(NULL)}
  tt <- t.test(post, pre, paired = TRUE)
  data.frame(
    RNA = gene,
    RNA_Median = gene_median,
    RNA_Group = group_label,
    BA = ba,
    N = length(pre),
    Mean_Pre = mean(pre),
    Mean_Post = mean(post),
    Mean_Difference = mean(post - pre),
    t = unname(tt$statistic),
    df = unname(tt$parameter),
    p_value = tt$p.value
  )
}

all_results <- list()
for (gene in genes) {
  gene_pre <- ba_msmi_methano_lca[[paste0(gene, "_pre")]]
  gene_median <- median(gene_pre, na.rm = TRUE)
  high_index <- !is.na(gene_pre) & gene_pre > gene_median
  low_index  <- !is.na(gene_pre) & gene_pre <= gene_median
  high_data <- ba_msmi_methano_lca[high_index, , drop = FALSE]
  low_data  <- ba_msmi_methano_lca[low_index, , drop = FALSE]
  for (ba in ba_vars) {
    res_high <- run_ba_ttest(data = high_data, ba = ba, gene = gene, group_label = "High", gene_median = gene_median)
    if (!is.null(res_high)) {
      all_results[[length(all_results) + 1]] <- res_high
    }
    res_low <- run_ba_ttest(data = low_data,ba = ba,gene = gene,group_label = "Low",gene_median = gene_median)
    if (!is.null(res_low)) {
      all_results[[length(all_results) + 1]] <- res_low}}}

rna_median_stratified_results <- do.call(rbind, all_results)
rownames(rna_median_stratified_results) <- NULL
rna_median_stratified_results$FDR <- p.adjust(rna_median_stratified_results$p_value,method = "BH")
rna_median_stratified_results <-rna_median_stratified_results[order(rna_median_stratified_results$BA,rna_median_stratified_results$p_value),]
rna_median_stratified_results
priority_genes <- c("NPY2R", "GLP1R", "GPBAR1", "FFAR3")
rna_median_stratified_results$priority <- match(rna_median_stratified_results$RNA,priority_genes)
rna_median_stratified_results <- rna_median_stratified_results[
  order(is.na(rna_median_stratified_results$priority),rna_median_stratified_results$priority,rna_median_stratified_results$RNA,rna_median_stratified_results$BA,rna_median_stratified_results$RNA_Group),]
rna_median_stratified_results$priority <- NULL
rownames(rna_median_stratified_results) <- NULL
openxlsx::write.xlsx(rna_median_stratified_results, file = "./PREPARE/data_generated/PREPARE_RNA_stratified_BA_paired_ttest.xlsx", rowNames = FALSE)
t_difference_results <- rna_median_stratified_results %>% dplyr::select(RNA,BA,RNA_Group,N,Mean_Difference,t,p_value) %>%
  tidyr::pivot_wider(names_from = RNA_Group,values_from = c(N, Mean_Difference, t, p_value),names_sep = "_") %>%
  dplyr::mutate(t_difference = t_High - t_Low,abs_t_difference = abs(t_difference)) %>%dplyr::arrange(desc(abs_t_difference))

openxlsx::write.xlsx(t_difference_results,file = "./PREPARE/data_generated/PREPARE_RNA_t_difference.xlsx",rowNames = FALSE)

genes_of_interest <- c("NPY2R","GLP1R","GPBAR1","FFAR3")
ba_labels <- c("Dehydro_LCA_log" = "3-OxoLCA","LCA_log" = "LCA","Iso_LCA_log" = "IsoLCA","Glyco_LCA_log" = "GlycoLCA")
run_between_group_test <- function(data, gene, ba) {
  gene_pre <- data[[paste0(gene, "_pre")]]
  ba_pre <- data[[paste0(ba, "_pre")]]
  ba_post <- data[[paste0(ba, "_post")]]
  gene_median <- median(gene_pre, na.rm = TRUE)
  df <- data.frame(RNA_expression = gene_pre,BA_change = ba_post - ba_pre) %>%
    filter(complete.cases(.)) %>% mutate(RNA_Group = if_else(RNA_expression > gene_median,"High","Low"))
  high <- df$BA_change[df$RNA_Group == "High"]
  low <- df$BA_change[df$RNA_Group == "Low"]
  n_high <- length(high)
  n_low <- length(low)
  if (n_high < 2 || n_low < 2) {
    return(
      data.frame(
        RNA = gene,
        BA = ba,
        N_High = n_high,
        N_Low = n_low,
        Mean_Difference_High = NA_real_,
        Mean_Difference_Low = NA_real_,
        Difference_in_Change = NA_real_,
        p_between = NA_real_))}
  mean_high <- mean(high)
  mean_low <- mean(low)
  difference <- mean_high - mean_low
  p_between <- tryCatch(t.test(high, low, var.equal = FALSE)$p.value,error = function(e) NA_real_)
  data.frame(RNA = gene,BA = ba,N_High = n_high,N_Low = n_low,Mean_Difference_High = mean_high,Mean_Difference_Low = mean_low,Difference_in_Change = difference,p_between = p_between)}

all_between_results <- list()
for (gene in genes) {
  for (ba in ba_vars) {
    result <- run_between_group_test(
      data = ba_msmi_methano_lca,
      gene = gene,
      ba = ba)
    all_between_results[[length(all_between_results) + 1]] <- result}}
volcano_df <- bind_rows(all_between_results) %>%
  mutate(neg_log10_p = -log10(pmax(p_between, .Machine$double.xmin)),FDR_between = p.adjust(p_between,method = "BH"))
dir.create("./PREPARE/data_generated",recursive = TRUE,showWarnings = FALSE)
openxlsx::write.xlsx(volcano_df,file = paste0("./PREPARE/data_generated/","PREPARE_RNA_BA_between_group_results.xlsx"),rowNames = FALSE)

plot_df <- volcano_df %>%
  mutate(BA_name = recode(as.character(BA),!!!ba_labels),Gene_of_interest = RNA %in% genes_of_interest,
    Category = case_when(Gene_of_interest & p_between < 0.05 ~"Significant selected pair",Gene_of_interest ~"Nonsignificant selected pair",TRUE ~"Other pairs"),
    Label = if_else(Gene_of_interest,paste0(RNA, "–", BA_name),NA_character_)) %>%
  filter(is.finite(Difference_in_Change),is.finite(neg_log10_p))

p_combined <- ggplot(plot_df, aes(x = Difference_in_Change, y = neg_log10_p)) +
  geom_point(data = plot_df %>% filter(!Gene_of_interest), color = "grey75", size = 1.5, alpha = 0.40) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.6, color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey40") +
  geom_point(data = plot_df %>% filter(Gene_of_interest), aes(color = Category), size = 4, alpha = 1) +
  geom_text_repel(data = plot_df %>% filter(Gene_of_interest), aes(label = Label, color = Category), size = 4, fontface = "plain", box.padding = 1.2,
  point.padding = 0.8, force = 8, force_pull = 0.2, max.overlaps = Inf, max.iter = 30000, max.time = 10, min.segment.length = 0,
  segment.color = "grey50", segment.size = 0.4, seed = 123, show.legend = FALSE) +
  scale_color_manual(values = c("Significant selected pair" = "#E64B35", "Nonsignificant selected pair" = "black"),
  breaks = c("Significant selected pair","Nonsignificant selected pair"),
  labels = c("P < 0.05", "P >= 0.05") +
    labs(x = "Difference in BA change (High - Low RNA)", y = expression(-log[10](italic(P))), color = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.20, 0.20))) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.20))) +
    theme_classic(base_size = 16) +
    theme(axis.title = element_text(size = 16, color = "black"), axis.text = element_text(size = 13, color = "black"), legend.position = "top",
    legend.text = element_text(size = 13), plot.margin = margin(20, 35, 20, 35)))
print(p_combined)

dir.create("./figure_generated", recursive = TRUE, showWarnings = FALSE)
ggsave(filename = paste0("./figure_generated/", "RNA_BA_combined_volcano_selected.svg"),
  plot = p_combined, device = "svg", width = 11, height = 9, bg = "white")
