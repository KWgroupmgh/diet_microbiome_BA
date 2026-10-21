rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)
library(purrr)
library(stringr)
library(tidyverse)

rawdata_plasma <- read_excel("./PREPARE/data/plasma_metabolomics/25_0320_SON_PREPARE_plasma_C18-neg.xlsx")
data <- rawdata_plasma
data <- data.frame(data)
data <- data[-c(1:7), ]
colnames(data) <- data[1, ]
data <- data[-1, ]
data <- data[!is.na(data$Metabolite), ]
row.names(data) <- data$Metabolite
data <- data[, -(1:7)]
data <- data[, !grepl("^PREF", colnames(data))]
data <- data.frame(t(data))
ba_data <- subset(data,select=c(
  Cholic.acid,           Glycocholic.acid,      Chenodeoxycholic.acid,   Glycochenodeoxycholic.acid,                  Taurochenodeoxycholic.acid, 
  Deoxycholic.acid,      Glycodeoxycholic.acid, Taurodeoxycholic.acid,   X7.Ketodeoxycholic.acid,                     Lithocholic.acid,                            
  Glycolithocholic.acid, Isolithocholic.acid,   Dehydrolithocholic.acid, Hyodeoxycholic.acid.or.Ursodeoxycholic.acid, Glycoursodeoxycholic.acid,
  Taurohyodeoxycholic.acid.or.Tauroursodeoxycholic.acid))
ba_data <- ba_data %>% 
  rename(
    "CA"             = "Cholic.acid"                                ,
    "Glyco_CA"       = "Glycocholic.acid"                           ,
    "CDCA"           = "Chenodeoxycholic.acid"                      ,
    "Glyco_CDCA"     = "Glycochenodeoxycholic.acid"                 ,
    "Tauro_CDCA"     = "Taurochenodeoxycholic.acid"                 ,
    "DCA"            = "Deoxycholic.acid"                           ,
    "Glyco_DCA"      = "Glycodeoxycholic.acid"                      ,
    "Tauro_DCA"      = "Taurodeoxycholic.acid"                      ,
    "Keto_DCA"       = "X7.Ketodeoxycholic.acid"                    ,
    "LCA"            = "Lithocholic.acid"                           ,
    "Glyco_LCA"      = "Glycolithocholic.acid"                      ,
    "Iso_LCA"        = "Isolithocholic.acid"                        ,
    "Dehydro_LCA"    = "Dehydrolithocholic.acid"                    ,
    "UDCA"           = "Hyodeoxycholic.acid.or.Ursodeoxycholic.acid",
    "Glyco_UDCA"     = "Glycoursodeoxycholic.acid"                  ,
    "Tauro_UDCA"     = "Taurohyodeoxycholic.acid.or.Tauroursodeoxycholic.acid"                  
         )
ba_data <- ba_data %>% mutate_if(is.character, as.numeric)
colnames(ba_data)[colSums(is.na(ba_data)) > 0] 
ba_data <- ba_data %>% mutate_if(is.numeric, ~replace(., is.na(.), min(., na.rm = TRUE)/2)) 
colnames(ba_data)[colSums(is.na(ba_data)) > 0] 
ba_data_log <- log10(ba_data) 
ba_data_logz <- sapply(ba_data_log, function(ba_data_log) (ba_data_log-mean(ba_data_log))/sd(ba_data_log))
colnames(ba_data) <- paste(colnames(ba_data),"abs",sep="_")
colnames(ba_data_log) <- paste(colnames(ba_data_log),"log",sep="_")
colnames(ba_data_logz) <- paste(colnames(ba_data_logz),"logz",sep="_")
ba_data <- cbind(ba_data, ba_data_log, ba_data_logz)
colnames(ba_data)
ba_before <- ba_data[grepl("^A", rownames(ba_data)), ]
ba_after <- ba_data[grepl("^B", rownames(ba_data)), ]
ba_data$sample_id <- rownames(ba_data)
ba_data <- ba_data %>% select(sample_id, everything())
write.table(ba_data, file = "./PREPARE/data_generated/ba_data_plasma_PREPARE.tsv", row.names=FALSE, sep="\t")
ba_plasma <- read.delim("./PREPARE/data_generated/ba_data_plasma_PREPARE.tsv")
colnames(ba_plasma) <- ifelse(
  colnames(ba_plasma) == "sample_id",
  "sample_id",
  paste0(colnames(ba_plasma), "_plasma")
)
ba_stool <- read.delim("./PREPARE/data_generated/ba_data_PREPARE.tsv")
colnames(ba_stool) <- ifelse(
  colnames(ba_stool) == "sample_id",
  "sample_id",
  paste0(colnames(ba_stool), "_stool")
)
ba_all <- inner_join(ba_plasma, ba_stool, by = "sample_id")
ba_names <- c(
  "CA", "Glyco_CA", "CDCA", "Glyco_CDCA", "Tauro_CDCA",
  "DCA", "Glyco_DCA", "Tauro_DCA", "Keto_DCA", "LCA",
  "Glyco_LCA", "Iso_LCA", "Dehydro_LCA", "UDCA", "Glyco_UDCA"
)
cor_data <- map2_dfr(ba_names, paste0(ba_names), function(name, base) {
  stool_col <- paste0(base, "_logz_stool")
  plasma_col <- paste0(base, "_logz_plasma")
  
  if (stool_col %in% colnames(ba_all) && plasma_col %in% colnames(ba_all)) {
    df <- tibble(
      stool = ba_all[[stool_col]],
      plasma = ba_all[[plasma_col]],
      metabolite = name
    ) %>% drop_na()
    cor_test <- cor.test(df$stool, df$plasma, method = "spearman")
    rho <- round(cor_test$estimate, 2)
    pval <- format.pval(cor_test$p.value, digits = 2, eps = 1e-3)
    
    df %>%
      mutate(
        cor_label = paste0("R = ", rho, ", p = ", pval)
      )
  } else {
    NULL
  }
})

cor_data <- cor_data %>%
  mutate(
    label = recode(metabolite,
                   "CA" = "CA",
                   "Glyco_CA" = "Glyco-CA",
                   "CDCA" = "CDCA",
                   "Glyco_CDCA" = "Glyco-CDCA",
                   "Tauro_CDCA" = "Tauro-CDCA",
                   "DCA" = "DCA",
                   "Glyco_DCA" = "Glyco-DCA",
                   "Tauro_DCA" = "Tauro-DCA",
                   "Keto_DCA" = "7-KetoDCA",
                   "LCA" = "LCA",
                   "Glyco_LCA" = "Glyco-LCA",
                   "Iso_LCA" = "IsoLCA",
                   "Dehydro_LCA" = "3-OxoLCA",
                   "UDCA" = "UDCA",
                   "Glyco_UDCA" = "Glyco-UDCA"
    )
  )

p <- ggplot(cor_data, aes(x = stool, y = plasma)) +
  geom_point(alpha = 0.7) +
  geom_text(
    data = cor_data %>% group_by(label) %>% slice(1),
    aes(label = cor_label),
    x = -Inf, y = Inf, hjust = -0.1, vjust = 1.1,
    inherit.aes = FALSE,
    size = 3.5
  ) +
  facet_wrap(~ label, scales = "free") +
  labs(
    x = "Stool (logz)",
    y = "Plasma (logz)",
    title = "Stool vs. Plasma Logz abundances for 15 Bile Acids"
  ) +
  theme_minimal()
p
ggsave(plot=p,file="./figure_generated/Scatterplot_StoolVSPlasma_BA.svg",device="svg",width=9,height=9, pointsize=10,limitsize = FALSE)

ba_names <- c(
  "CA", "Glyco_CA", "CDCA", "Glyco_CDCA", "Tauro_CDCA",
  "DCA", "Glyco_DCA", "Tauro_DCA", "Keto_DCA", "LCA",
  "Glyco_LCA", "Iso_LCA", "Dehydro_LCA", "UDCA", "Glyco_UDCA"
)
cor_summary <- map_dfr(ba_names, function(ba) {
  stool_col <- paste0(ba, "_logz_stool")
  plasma_col <- paste0(ba, "_logz_plasma")
  
  if (stool_col %in% names(ba_all) & plasma_col %in% names(ba_all)) {
    tmp <- ba_all[, c(stool_col, plasma_col)] %>% drop_na()
    test <- cor.test(tmp[[1]], tmp[[2]], method = "spearman")
    tibble(
      Metabolite = ba,
      Correlation = test$estimate,
      pvalue = test$p.value
    )
  }
})
cor_summary <- cor_summary %>%
  mutate(
    abs_cor = abs(Correlation),
    p_text = ifelse(pvalue < 0.001, "<0.001",
                    ifelse(pvalue < 0.01, sprintf("%.3f", pvalue),
                           sprintf("%.2f", pvalue))),
    label = recode(Metabolite,
                   "CA" = "CA",
                   "Glyco_CA" = "Glyco-CA",
                   "CDCA" = "CDCA",
                   "Glyco_CDCA" = "Glyco-CDCA",
                   "Tauro_CDCA" = "Tauro-CDCA",
                   "DCA" = "DCA",
                   "Glyco_DCA" = "Glyco-DCA",
                   "Tauro_DCA" = "Tauro-DCA",
                   "Keto_DCA" = "7-KetoDCA",
                   "LCA" = "LCA",
                   "Glyco_LCA" = "Glyco-LCA",
                   "Iso_LCA" = "IsoLCA",
                   "Dehydro_LCA" = "3-OxoLCA",
                   "UDCA" = "UDCA",
                   "Glyco_UDCA" = "Glyco-UDCA")
  )

# Custom BA color palette
ba_colors <- c(
  "CDCA" = "#f9e026",
  "CA" = "#f7d700",
  
  "Tauro_CDCA" = "#d6227f",
  "Glyco_CA" = "#a71a63",
  "Glyco_CDCA" = "#750f44",
  
  "UDCA" = "#b2c1e7",
  "DCA" = "#7992d4",
  "LCA" = "#0839aa",
  
  "Glyco_UDCA" = "#6bc98b",
  "Tauro_DCA" = "#4abf73",
  "Glyco_DCA" = "#12a74d",
  "Glyco_LCA" = "#0b7033",
  
  "Keto_DCA" = "#45b9f5",
  "Dehydro_LCA" = "#1085c2",
  "Iso_LCA" = "#0d69a0"
)

cor_summary <- cor_summary %>%
  arrange(desc(-Correlation)) %>%
  mutate(
    label = factor(label, levels = label),
    stars = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.005 ~ "**",
      pvalue < 0.05  ~ "*",
      TRUE ~ ""
    ),
    stars_factor = factor(stars, levels = c("*", "**", "***"))  # for legend ordering
  )

x_min <- floor(min(cor_summary$Correlation) * 10) / 10
x_max <- ceiling(max(cor_summary$Correlation) * 10) / 10
vlines <- seq(x_min, x_max, by = 0.1)
x_limits <- c(x_min - 0.05, x_max + 0.05)

p <- ggplot(cor_summary, aes(x = Correlation, y = label)) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = Correlation, y = label, yend = label, color = Metabolite),
               linewidth = 4) +
  geom_point(aes(fill = Metabolite), shape = 21, color = "black", size = 8, stroke = 0.3) +
  geom_text(aes(label = stars),
            nudge_x = 0.055, vjust = 0.8, size = 6, color = "black") +
  scale_fill_manual(values = ba_colors, name = "Bile acid") +
  scale_color_manual(values = ba_colors, guide = "none") +  # color of horizontal lines
  scale_x_continuous(
    breaks = seq(-0.1, 0.4, by = 0.1)
  ) +
  labs(
    x = "Spearman Correlation",
    y = "BA metabolites",
    title = "Stool-Plasma Abundance Correlation"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.text.x = element_text(size = 14, color = "black"),      # x-axis tick labels
    axis.text.y = element_text(size = 14, color = "black"),      # y-axis tick labels
    axis.title.x = element_text(size = 14, color = "black"),     # x-axis title
    axis.title.y = element_text(size = 14, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length.x = unit(0.15, "cm"),
    axis.ticks.length.y = unit(0.15, "cm"),
    legend.position = "none",
    plot.title = element_text(size = 14, hjust = 0.5, color = "black")
  )
p
ggsave(plot = p, filename = "./figure_generated/Correlation_Stool_vs_Plasma_BA_customColors.svg", device = "svg", width = 5, height = 5)

ba_names <- c(
  "CA", "Glyco_CA", "CDCA", "Glyco_CDCA", "Tauro_CDCA",
  "DCA", "Glyco_DCA", "Tauro_DCA", "Keto_DCA", "LCA",
  "Glyco_LCA", "Iso_LCA", "Dehydro_LCA", "UDCA", "Glyco_UDCA"
)
ba_category <- c(
  "CA" = "Unconjugated PBA",
  "CDCA" = "Unconjugated PBA",
  "Glyco_CA" = "Host-conjugated PBA",
  "Tauro_CA" = "Host-conjugated PBA",
  "Glyco_CDCA" = "Host-conjugated PBA",
  "Tauro_CDCA" = "Host-conjugated PBA",
  
  "DCA" = "Unconjugated SBA",
  "LCA" = "Unconjugated SBA",
  "UDCA" = "Unconjugated SBA",
  
  "Glyco_DCA" = "Host-conjugated SBA",
  "Tauro_DCA" = "Host-conjugated SBA",
  "Glyco_LCA" = "Host-conjugated SBA",
  "Glyco_UDCA" = "Host-conjugated SBA",
  "Tauro_UDCA" = "Host-conjugated SBA",
  
  "Keto_DCA" = "SBA microbial derivative",
  "Iso_LCA" = "SBA microbial derivative",
  "Dehydro_LCA" = "SBA microbial derivative"
)
category_colors <- c(
  "Unconjugated PBA" = "#F6D701", 
  "Host-conjugated PBA" = "#D6237F", 
  "Unconjugated SBA" = "#0739AB", 
  "Host-conjugated SBA" = "#02A94C", 
  "SBA microbial derivative" = "#0DA5F2"
)
ba_colors <- c(
  
  "CDCA" = "#f9e026",
  "CA" = "#f7d700",
  
  "Tauro_CDCA" = "#d6227f",
  "Glyco_CA" = "#a71a63",
  "Glyco_CDCA" = "#750f44",
  
  "UDCA" = "#b2c1e7",
  "DCA" = "#7992d4",
  "LCA" = "#0839aa",
  
  "Glyco_UDCA" = "#6bc98b",
  "Tauro_DCA" = "#4abf73",
  "Glyco_DCA" = "#12a74d",
  "Glyco_LCA" = "#0b7033",
  
  "Keto_DCA" = "#45b9f5",
  "Dehydro_LCA" = "#1085c2",
  "Iso_LCA" = "#0d69a0"
)
mean_df <- tibble(
  metabolite = ba_names,
  mean_stool = map_dbl(ba_names, ~ mean(ba_all[[paste0(.x, "_log_stool")]], na.rm = TRUE)),
  mean_plasma = map_dbl(ba_names, ~ mean(ba_all[[paste0(.x, "_log_plasma")]], na.rm = TRUE)),
  category = ba_category[ba_names]
)
mean_df$label <- recode(mean_df$metabolite,
                        "CA" = "CA",
                        "Glyco_CA" = "Glyco-CA",
                        "CDCA" = "CDCA",
                        "Glyco_CDCA" = "Glyco-CDCA",
                        "Tauro_CDCA" = "Tauro-CDCA",
                        "DCA" = "DCA",
                        "Glyco_DCA" = "Glyco-DCA",
                        "Tauro_DCA" = "Tauro-DCA",
                        "Keto_DCA" = "7-KetoDCA",
                        "LCA" = "LCA",
                        "Glyco_LCA" = "Glyco-LCA",
                        "Iso_LCA" = "IsoLCA",
                        "Dehydro_LCA" = "3-OxoLCA",
                        "UDCA" = "UDCA",
                        "Glyco_UDCA" = "Glyco-UDCA"
)

p <- ggplot(mean_df, aes(x = mean_stool, y = mean_plasma, fill = metabolite, label = label)) +
  geom_point(shape = 21, size = 17, color = "black", stroke = 1.5) +  # Outline added
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray30", size = 1.5) +
  scale_fill_manual(values = ba_colors) +  # Use 'fill' instead of 'color'
  labs(
    x = "Stool abundance (mean log)",
    y = "Plasma abundance (mean log)",
    fill = "Bile Acid Category"  # Update legend title from 'color' to 'fill'
  ) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 2),
    axis.line = element_line(color = "black", size = 2),
    axis.ticks = element_line(color = "black", size = 2),
    axis.ticks.length = unit(0.3, "cm"),
    axis.text = element_text(size = 30),
    axis.title = element_text(size = 30),
    legend.position = "none"
  )
p
ggsave(plot=p,file="./figure_generated/Scatterplot_Stool_meanVSPlasma_mean_BA.svg",device="svg",width=8,height=8, pointsize=10,limitsize = FALSE)

meta_pre <- read.csv("./PREPARE/data/questionnaire_and_nutritional/PREPARE_full data set_01-06-2023_FULLYdeidentified.csv", check.names = FALSE)
meta_pre <- subset(meta_pre, select=c(study_id, age, gender, bmi, cigarettes, antibiotic_date, probiotics_use))
meta_pre$study_id <- substr(meta_pre$study_id, 1, 3) 
sum(is.na(meta_pre$study_id) | meta_pre$study_id == "") 
meta_pre$study_id <- sprintf("%03d", as.numeric(meta_pre$study_id)) 
sum(is.na(meta_pre$age) | meta_pre$age == "")
sum(is.na(meta_pre$gender) | meta_pre$gender == "") 
sum(is.na(meta_pre$bmi) | meta_pre$bmi == "") # 1
meta_pre$bmi[meta_pre$bmi == ""] <- NA
meta_pre$bmi <- as.numeric(meta_pre$bmi)
meta_pre$bmi[is.na(meta_pre$bmi)] <- median(meta_pre$bmi, na.rm = TRUE)
sum(is.na(meta_pre$bmi) | meta_pre$bmi == "") 
sum(is.na(meta_pre$cigarettes) | meta_pre$cigarettes == "") 
meta_pre$cigarettes[meta_pre$cigarettes == ""] <- NA
meta_pre$cigarettes <- as.numeric(meta_pre$cigarettes)
meta_pre$cigarettes[is.na(meta_pre$cigarettes)] <- 2
sum(is.na(meta_pre$cigarettes) | meta_pre$cigarettes == "") 
sum(is.na(meta_pre$antibiotic_date) | meta_pre$antibiotic_date == "") 
meta_pre$antibi_use <- ifelse(meta_pre$antibiotic_date != "" & !is.na(meta_pre$antibiotic_date), 1, 0)
meta_pre$antibi_use <- as.numeric(meta_pre$antibi_use)
sum(is.na(meta_pre$antibi_use) | meta_pre$antibi_use == "") 
sum(is.na(meta_pre$probiotics_use) | meta_pre$probiotics_use == "") 
meta_pre$probiotics_use[meta_pre$probiotics_use == ""] <- NA
meta_pre$probiotics_use <- as.numeric(meta_pre$probiotics_use)
meta_pre$probiotics_use[is.na(meta_pre$probiotics_use) | meta_pre$probiotics_use == 2] <- 0
sum(is.na(meta_pre$probiotics_use) | meta_pre$probiotics_use == "") # 0
meta_pre <- subset(meta_pre, select=c(study_id, age, gender, bmi, cigarettes, antibi_use, probiotics_use))
ba_data<- read.delim("./PREPARE/data_generated/ba_data_PREPARE.tsv")
ba_data$study_id <- sprintf("%03d", as.numeric(substr(ba_data$sample_id, 2, 4)))
meta_ba <- merge(meta_pre, ba_data, by = "study_id", all.x = TRUE)
meta_ba <- meta_ba[!is.na(meta_ba$sample_id), ]
write.table(meta_ba, file = "./PREPARE/data_generated/meta_ba_PREPARE.tsv", row.names=FALSE, sep="\t")