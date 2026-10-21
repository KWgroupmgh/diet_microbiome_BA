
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

ba_msmi_methano_lca <- read.delim("./PREPARE/data_generated/PREPARE_microbiome_data.tsv")
ba_msmi_methano_lca_car <- ba_msmi_methano_lca[ba_msmi_methano_lca$s__Msmithii_pre > 0, ]

### 0.1.s__Clostridium_scindens ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, s__Clostridium_scindens_pre, s__Clostridium_scindens_post)
ttest_scindens_smithii_car <- t.test(msmi_pre_post$s__Clostridium_scindens_pre, msmi_pre_post$s__Clostridium_scindens_post, paired = TRUE)
ttest_scindens_smithii_car
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "C. scindens (relab.)") +
  scale_x_discrete(labels = c("s__Clostridium_scindens_pre" = "Before",
                              "s__Clostridium_scindens_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Clostridium_scindens_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.2.s__Clostridium_leptum ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, s__Clostridium_leptum_pre, s__Clostridium_leptum_post)
ttest_leptum_smithii_car <- t.test(msmi_pre_post$s__Clostridium_leptum_pre, msmi_pre_post$s__Clostridium_leptum_post, paired = TRUE)
ttest_leptum_smithii_car
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "C. leptum (relab.)") +
  scale_x_discrete(labels = c("s__Clostridium_leptum_pre" = "Before",
                              "s__Clostridium_leptum_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Clostridium_leptum_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.3.s__Eggerthella_lenta ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, s__Eggerthella_lenta_pre, s__Eggerthella_lenta_post)

ttest_lenta_smithii_car <- t.test(msmi_pre_post$s__Eggerthella_lenta_pre, msmi_pre_post$s__Eggerthella_lenta_post, paired = TRUE)
ttest_lenta_smithii_car
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "E. lenta (relab.)") +
  scale_x_discrete(labels = c("s__Eggerthella_lenta_pre" = "Before",
                              "s__Eggerthella_lenta_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Eggerthella_lenta_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.4.s__Ruminococcus_gnavus ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, s__Ruminococcus_gnavus_pre, s__Ruminococcus_gnavus_post)
ttest_gnavus_smithii_car <- t.test(msmi_pre_post$s__Ruminococcus_gnavus_pre, msmi_pre_post$s__Ruminococcus_gnavus_post, paired = TRUE)
ttest_gnavus_smithii_car
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "R. gnavus (relab.)") +
  scale_x_discrete(labels = c("s__Ruminococcus_gnavus_pre" = "Before",
                              "s__Ruminococcus_gnavus_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Ruminococcus_gnavus_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.5.s__Blautia_producta ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, s__Blautia_producta_pre, s__Blautia_producta_post)
ttest_producta_smithii_car <- t.test(msmi_pre_post$s__Blautia_producta_pre, msmi_pre_post$s__Blautia_producta_post, paired = TRUE)
ttest_producta_smithii_car
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "B. producta (relab.)") +
  scale_x_discrete(labels = c("s__Blautia_producta_pre" = "Before",
                              "s__Blautia_producta_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Blautia_producta_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.6.s__Escherichia_coli ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, s__Escherichia_coli_pre, s__Escherichia_coli_post)
ttest_coli_smithii_car <- t.test(msmi_pre_post$s__Escherichia_coli_pre, msmi_pre_post$s__Escherichia_coli_post, paired = TRUE)
ttest_coli_smithii_car
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "E. coli (relab.)") +
  scale_x_discrete(labels = c("s__Escherichia_coli_pre" = "Before",
                              "s__Escherichia_coli_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Escherichia_coli_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 1.Dehydro_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Dehydro_LCA_log_pre, Dehydro_LCA_log_post)
ttest_3oxolca_smithii_car <- t.test(msmi_pre_post$Dehydro_LCA_log_pre, msmi_pre_post$Dehydro_LCA_log_post, paired = TRUE)
ttest_3oxolca_smithii_car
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
ggsave("./figure_generated/Trial_intervention.vs.1.3oxoLCA_in_carrier.svg", plot = p1, width = 3.5, height = 4.5)
dev.off()
print(p1)

### 2.LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, LCA_log_pre, LCA_log_post)
ttest_lca_smithii_car <- t.test(msmi_pre_post$LCA_log_pre, msmi_pre_post$LCA_log_post, paired = TRUE)
ttest_lca_smithii_car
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
ggsave("./figure_generated/Trial_intervention.vs.2.LCA_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 3.Iso_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Iso_LCA_log_pre, Iso_LCA_log_post)
ttest_isolca_smithii_car <- t.test(msmi_pre_post$Iso_LCA_log_pre, msmi_pre_post$Iso_LCA_log_post, paired = TRUE)
ttest_isolca_smithii_car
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
ggsave("./figure_generated/Trial_intervention.vs.3.Iso_LCA_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 4.Glyco_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_car %>%
  dplyr::select(subject, Glyco_LCA_log_pre, Glyco_LCA_log_post)
ttest_glycolca_smithii_car <- t.test(msmi_pre_post$Glyco_LCA_log_pre, msmi_pre_post$Glyco_LCA_log_post, paired = TRUE)
ttest_glycolca_smithii_car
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
ggsave("./figure_generated/Trial_intervention.vs.4.Glyco_LCA_in_carrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

ba_msmi_methano_lca_noncar <- ba_msmi_methano_lca[ba_msmi_methano_lca$s__Msmithii_pre <= 0, ]
### 0.1.s__Clostridium_scindens ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, s__Clostridium_scindens_pre, s__Clostridium_scindens_post)
ttest_scindens_smithii_noncar <- t.test(msmi_pre_post$s__Clostridium_scindens_pre, msmi_pre_post$s__Clostridium_scindens_post, paired = TRUE)
ttest_scindens_smithii_noncar
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "C. scindens (relab.)") +
  scale_x_discrete(labels = c("s__Clostridium_scindens_pre" = "Before",
                              "s__Clostridium_scindens_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Clostridium_scindens_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.2.s__Clostridium_leptum ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, s__Clostridium_leptum_pre, s__Clostridium_leptum_post)
ttest_leptum_smithii_noncar <- t.test(msmi_pre_post$s__Clostridium_leptum_pre, msmi_pre_post$s__Clostridium_leptum_post, paired = TRUE)
ttest_leptum_smithii_noncar
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "C. leptum (relab.)") +
  scale_x_discrete(labels = c("s__Clostridium_leptum_pre" = "Before",
                              "s__Clostridium_leptum_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Clostridium_leptum_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.3.s__Eggerthella_lenta ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, s__Eggerthella_lenta_pre, s__Eggerthella_lenta_post)
ttest_lenta_smithii_noncar <- t.test(msmi_pre_post$s__Eggerthella_lenta_pre, msmi_pre_post$s__Eggerthella_lenta_post, paired = TRUE)
ttest_lenta_smithii_noncar
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "E. lenta (relab.)") +
  scale_x_discrete(labels = c("s__Eggerthella_lenta_pre" = "Before",
                              "s__Eggerthella_lenta_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Eggerthella_lenta_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.4.s__Ruminococcus_gnavus ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, s__Ruminococcus_gnavus_pre, s__Ruminococcus_gnavus_post)
ttest_gnavus_smithii_noncar <- t.test(msmi_pre_post$s__Ruminococcus_gnavus_pre, msmi_pre_post$s__Ruminococcus_gnavus_post, paired = TRUE)
ttest_gnavus_smithii_noncar
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "R. gnavus (relab.)") +
  scale_x_discrete(labels = c("s__Ruminococcus_gnavus_pre" = "Before",
                              "s__Ruminococcus_gnavus_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Ruminococcus_gnavus_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.5.s__Blautia_producta ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, s__Blautia_producta_pre, s__Blautia_producta_post)
ttest_producta_smithii_noncar <- t.test(msmi_pre_post$s__Blautia_producta_pre, msmi_pre_post$s__Blautia_producta_post, paired = TRUE)
ttest_producta_smithii_noncar
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "B. producta (relab.)") +
  scale_x_discrete(labels = c("s__Blautia_producta_pre" = "Before",
                              "s__Blautia_producta_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Blautia_producta_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 0.6.s__Escherichia_coli ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, s__Escherichia_coli_pre, s__Escherichia_coli_post)
ttest_coli_smithii_noncar <- t.test(msmi_pre_post$s__Escherichia_coli_pre, msmi_pre_post$s__Escherichia_coli_post, paired = TRUE)
ttest_coli_smithii_noncar
msmi_long <- melt(msmi_pre_post, id.vars = "subject", 
                  variable.name = "Time", 
                  value.name = "Msmithii_value")
p <- ggplot(msmi_long, aes(x = Time, y = Msmithii_value)) +
  geom_violin(aes(fill = Time), trim = FALSE, size = 1.5, alpha = 0.6) +
  geom_point(position = position_jitter(width = 0.05), size = 3, color = "black") +
  geom_line(aes(group = subject), linetype = "solid", size = 0.4, color = "gray50") +
  theme_minimal() +
  labs(x = "EPA intervention", y = "E. coli (relab.)") +
  scale_x_discrete(labels = c("s__Escherichia_coli_pre" = "Before",
                              "s__Escherichia_coli_post" = "After")) +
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
ggsave("./figure_generated/Trial_intervention.vs.0.Escherichia_coli_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 1.Dehydro_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Dehydro_LCA_log_pre, Dehydro_LCA_log_post)
ttest_3oxolca_smithii_noncar <- t.test(msmi_pre_post$Dehydro_LCA_log_pre, msmi_pre_post$Dehydro_LCA_log_post, paired = TRUE)
ttest_3oxolca_smithii_noncar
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
ggsave("./figure_generated/Trial_intervention.vs.1.3oxoLCA_in_noncarrier.svg", plot = p2, width = 3.5, height = 4.5)
dev.off()
print(p2)

### 2.LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, LCA_log_pre, LCA_log_post)
ttest_lca_smithii_noncar <- t.test(msmi_pre_post$LCA_log_pre, msmi_pre_post$LCA_log_post, paired = TRUE)
ttest_lca_smithii_noncar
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
ggsave("./figure_generated/Trial_intervention.vs.2.LCA_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 3.Iso_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Iso_LCA_log_pre, Iso_LCA_log_post)
ttest_isolca_smithii_noncar <- t.test(msmi_pre_post$Iso_LCA_log_pre, msmi_pre_post$Iso_LCA_log_post, paired = TRUE)
ttest_isolca_smithii_noncar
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
ggsave("./figure_generated/Trial_intervention.vs.3.Iso_LCA_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

### 4.Glyco_LCA ###
msmi_pre_post <- ba_msmi_methano_lca_noncar %>%
  dplyr::select(subject, Glyco_LCA_log_pre, Glyco_LCA_log_post)
ttest_glycolca_smithii_noncar <- t.test(msmi_pre_post$Glyco_LCA_log_pre, msmi_pre_post$Glyco_LCA_log_post, paired = TRUE)
ttest_glycolca_smithii_noncar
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
ggsave("./figure_generated/Trial_intervention.vs.4.Glyco_LCA_in_noncarrier.svg", plot = p, width = 3.5, height = 4.5)
dev.off()
print(p)

extract_ttest <- function(ttest, data, var, group, label) {
  pre  <- data[[paste0(var, "_pre")]]
  post <- data[[paste0(var, "_post")]]
  data.frame(
    Group = group,
    Variable = label,
    Mean_Pre = mean(pre, na.rm = TRUE),
    Mean_Post = mean(post, na.rm = TRUE),
    Mean_Difference = mean(post - pre, na.rm = TRUE),
    t = unname(ttest$statistic),
    df = unname(ttest$parameter),
    p_value = ttest$p.value
  )
}
ttest_results <- rbind(
  extract_ttest(
    ttest_scindens_smithii_car,
    ba_msmi_methano_lca_car,
    "s__Clostridium_scindens",
    "M. smithii carrier",
    "C. scindens"
  ),
  extract_ttest(
    ttest_leptum_smithii_car,
    ba_msmi_methano_lca_car,
    "s__Clostridium_leptum",
    "M. smithii carrier",
    "C. leptum"
  ),
  extract_ttest(
    ttest_lenta_smithii_car,
    ba_msmi_methano_lca_car,
    "s__Eggerthella_lenta",
    "M. smithii carrier",
    "E. lenta"
  ),
  extract_ttest(
    ttest_gnavus_smithii_car,
    ba_msmi_methano_lca_car,
    "s__Ruminococcus_gnavus",
    "M. smithii carrier",
    "R. gnavus"
  ),
  extract_ttest(
    ttest_producta_smithii_car,
    ba_msmi_methano_lca_car,
    "s__Blautia_producta",
    "M. smithii carrier",
    "B. producta"
  ),
  extract_ttest(
    ttest_coli_smithii_car,
    ba_msmi_methano_lca_car,
    "s__Escherichia_coli",
    "M. smithii carrier",
    "E. coli"
  ),
  extract_ttest(
    ttest_3oxolca_smithii_car,
    ba_msmi_methano_lca_car,
    "Dehydro_LCA_log",
    "M. smithii carrier",
    "3-oxoLCA"
  ),
  extract_ttest(
    ttest_lca_smithii_car,
    ba_msmi_methano_lca_car,
    "LCA_log",
    "M. smithii carrier",
    "LCA"
  ),
  extract_ttest(
    ttest_isolca_smithii_car,
    ba_msmi_methano_lca_car,
    "Iso_LCA_log",
    "M. smithii carrier",
    "Iso-LCA"
  ),
  extract_ttest(
    ttest_glycolca_smithii_car,
    ba_msmi_methano_lca_car,
    "Glyco_LCA_log",
    "M. smithii carrier",
    "Glyco-LCA"
  ),
  
  extract_ttest(
    ttest_scindens_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "s__Clostridium_scindens",
    "M. smithii non-carrier",
    "C. scindens"
  ),
  extract_ttest(
    ttest_leptum_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "s__Clostridium_leptum",
    "M. smithii non-carrier",
    "C. leptum"
  ),
  extract_ttest(
    ttest_lenta_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "s__Eggerthella_lenta",
    "M. smithii non-carrier",
    "E. lenta"
  ),
  extract_ttest(
    ttest_gnavus_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "s__Ruminococcus_gnavus",
    "M. smithii non-carrier",
    "R. gnavus"
  ),
  extract_ttest(
    ttest_producta_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "s__Blautia_producta",
    "M. smithii non-carrier",
    "B. producta"
  ),
  extract_ttest(
    ttest_coli_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "s__Escherichia_coli",
    "M. smithii non-carrier",
    "E. coli"
  ),
  extract_ttest(
    ttest_3oxolca_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "Dehydro_LCA_log",
    "M. smithii non-carrier",
    "3-oxoLCA"
  ),
  extract_ttest(
    ttest_lca_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "LCA_log",
    "M. smithii non-carrier",
    "LCA"
  ),
  extract_ttest(
    ttest_isolca_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "Iso_LCA_log",
    "M. smithii non-carrier",
    "Iso-LCA"
  ),
  extract_ttest(
    ttest_glycolca_smithii_noncar,
    ba_msmi_methano_lca_noncar,
    "Glyco_LCA_log",
    "M. smithii non-carrier",
    "Glyco-LCA"
  )
)
openxlsx::write.xlsx(
  ttest_results,
  file = "./PREPARE/data_generated/PREPARE_paired_ttest_results.xlsx",
  rowNames = FALSE
)
