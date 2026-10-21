
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(ggplot2)
library(readxl)
library(dplyr)
library(tidyr)
library(forcats)

data <- read.delim("./data_generated/RF_r2_of_ba_from_food_in_all_and_msmithii_stratification_MicroN3studies.tsv")
df <- as.data.frame(data)
df$R2_upper_all <- (df$R2_mean_all + 1.96*df$R2_se_all)*100
df$R2_lower_all <- (df$R2_mean_all - 1.96*df$R2_se_all)*100
df$R2_upper_msmi_high <- (df$R2_mean_msmi_high + 1.96*df$R2_se_msmi_high)*100
df$R2_lower_msmi_high <- (df$R2_mean_msmi_high - 1.96*df$R2_se_msmi_high)*100
df$R2_upper_msmi_low <- (df$R2_mean_msmi_low + 1.96*df$R2_se_msmi_low)*100
df$R2_lower_msmi_low <- (df$R2_mean_msmi_low - 1.96*df$R2_se_msmi_low)*100
df$R2_upper_metha_high <- (df$R2_mean_metha_high + 1.96*df$R2_se_metha_high)*100
df$R2_lower_metha_high <- (df$R2_mean_metha_high - 1.96*df$R2_se_metha_high)*100
df$R2_upper_metha_low <- (df$R2_mean_metha_low + 1.96*df$R2_se_metha_low)*100
df$R2_lower_metha_low <- (df$R2_mean_metha_low - 1.96*df$R2_se_metha_low)*100
df$R2_mean_all <- df$R2_mean_all*100
df$R2_mean_msmi_high <- df$R2_mean_msmi_high*100
df$R2_mean_msmi_low <- df$R2_mean_msmi_low*100
df$R2_mean_metha_high <- df$R2_mean_metha_high*100
df$R2_mean_metha_low <- df$R2_mean_metha_low*100

df$BA <- sub("_log$", "", df$BA)
df$BA <- ifelse(df$BA == "Keto_DCA", "7_Keto_DCA", df$BA)
df$BA <- ifelse(df$BA == "Dehydro_LCA", "3_Oxo_LCA", df$BA)
df$BA <- gsub("_", "-", df$BA)

df <- df[, c("BA", 
             "R2_mean_all", "R2_lower_all", "R2_upper_all",
             "R2_mean_metha_high", "R2_lower_metha_high", "R2_upper_metha_high",
             "R2_mean_metha_low", "R2_lower_metha_low", "R2_upper_metha_low")]
rownames(df) <- df$BA
df <- df[order(df$R2_mean_metha_high, decreasing = FALSE), ]
x_max <- max(c(df$R2_upper_all, df$R2_upper_metha_high, df$R2_upper_metha_low)) + 5
x_ticks <- seq(0, x_max, by = 10)
df_matrix <- as.matrix(df[,c("R2_mean_all", "R2_mean_metha_high", "R2_mean_metha_low")])
df_matrix <- as.matrix(t(df_matrix))
n_clusters <- ncol(df_matrix)
n_categories <- nrow(df_matrix)
colors <- rep(c("#ecccac", "#8b4612", "#696969"), length.out = n_clusters * n_categories)

svg("./figure_generated/R2_in_ba_by_food_stool_by_Msmithii_methanogenesis.svg", width = 5, height = 10)
par(mfrow = c(1, 1), 
    mar = c(0, 9, 2, 0),  
    oma = c(0, 0, 1, 0.5),  
    mgp = c(8, 1.3, 0),    
    cex.main = 1.2,        
    cex.lab = 1.2,         
    cex.axis = 1.2)    
bp <- barplot(df_matrix,
              beside = TRUE,             
              col = colors,              
              horiz = TRUE,              
             xlim = c(0, x_max),  
             xlab = "", 
             ylab = "BA metabolites",
             las = 1,
             lwd = 0.1)  
for (i in 1:ncol(bp)) {
  arrows(df$R2_lower_all[i],        bp[1,i], df$R2_upper_all[i],        bp[1,i], angle = 90, length = 0.03, col = "black", code = 3, lwd = 1.5)
  arrows(df$R2_lower_metha_high[i], bp[2,i], df$R2_upper_metha_high[i], bp[2,i], angle = 90, length = 0.03, col = "black", code = 3, lwd = 1.5)
  arrows(df$R2_lower_metha_low[i],  bp[3,i], df$R2_upper_metha_low[i],  bp[3,i], angle = 90, length = 0.03, col = "black", code = 3, lwd = 1.5)
}
axis(side = 3, at = x_ticks, labels = x_ticks, tick = TRUE, line = -1.5, lwd = 2)
mtext("R2 (%) in Random Forest", side = 3, line = 1.2, cex = 1.2)
group_mids <- apply(bp, 2, mean)  # Calculate midpoints of each group
axis(side = 2, at = group_mids, labels = FALSE, tick = TRUE, tck = -0.08, lwd = 2)
dev.off()
