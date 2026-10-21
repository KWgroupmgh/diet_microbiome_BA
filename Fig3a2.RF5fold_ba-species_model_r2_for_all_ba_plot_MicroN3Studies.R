
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(ggplot2)
library(readxl)
library(dplyr)

stool_df <- read.delim("./data_generated/RF_r2_of_ba_from_species_MicroN_3studies.tsv")
stool_df$BA <- ifelse(stool_df$BA == "Iso_LCA", "IsoLCA", stool_df$BA)
stool_df$BA <- ifelse(stool_df$BA == "Isoallo_LCA", "IsoalloLCA", stool_df$BA)
stool_df$BA <- ifelse(stool_df$BA == "Leuco_CA", "LeucoCA", stool_df$BA)
stool_df$BA <- ifelse(stool_df$BA == "Phenylalano_CA", "PhenylalanoCA", stool_df$BA)
stool_df$BA <- ifelse(stool_df$BA == "Tyroso_CA", "TyrosoCA", stool_df$BA)
stool_df$BA <- ifelse(stool_df$BA == "Dehydro_LCA", "3-OxoLCA", stool_df$BA)
stool_df$BA <- ifelse(stool_df$BA == "X7_Keto_DCA", "7-KetoDCA", stool_df$BA)
stool_df$BA <- gsub("_", "-", stool_df$BA)
blood_df_mbs <- read.delim("./data_generated/RF_r2_of_ba_blood_from_species_mbs.tsv")
blood_df_prepare <- read.delim("./data_generated/RF_r2_of_ba_blood_from_species_prepare.tsv")
blood_df <- rbind(blood_df_mbs, blood_df_prepare)
blood_df$BA <- ifelse(blood_df$BA == "Iso_LCA", "IsoLCA", blood_df$BA)
blood_df$BA <- ifelse(blood_df$BA == "Dehydro_LCA", "3-OxoLCA", blood_df$BA)
blood_df$BA <- ifelse(blood_df$BA == "X7_Keto_DCA", "7-KetoDCA", blood_df$BA)
blood_df$BA <- gsub("_", "-", blood_df$BA)
stool_df <- stool_df[order(stool_df$Mean_R2, decreasing = FALSE), ]
blood_df <- blood_df[order(blood_df$Mean_R2, decreasing = FALSE), ]
x_max <- max(c(stool_df$Upper_CI+5, blood_df$Upper_CI+5))
x_ticks <- seq(0, x_max, by = 10)
svg("./figure_generated/R2_in_ba_by_taxonomy_stool.svg", width = 4, height = 6) 
par(mfrow = c(1, 1), 
    mar = c(0, 9, 2, 0),  
    oma = c(0, 0, 1, 0.5),  
    mgp = c(7.5, 1, 0))    
bp1 <- barplot(stool_df$Mean_R2,  
              names.arg = stool_df$BA, 
              horiz = TRUE, 
              col = "#CD853F", 
              xlim = c(0, x_max),  
              xlab = "", 
              ylab = "Stool BA metabolites", 
              las = 1, 
              xaxt = "n",  
              space = 0.3)
arrows(x0 = stool_df$Mean_R2,  
       y0 = bp1,  
       x1 = stool_df$Lower_CI,  
       code = 2,  
       angle = 90,  
       length = 0.03,  
       col = "black",  
       lwd = 2)  
arrows(x0 = stool_df$Mean_R2,  
       y0 = bp1,  
       x1 = stool_df$Upper_CI,  
       code = 2,  
       angle = 90,  
       length = 0.03,  
       col = "black",  
       lwd = 2)  
axis(side = 3, at = x_ticks, labels = x_ticks, tick = TRUE, line = -0.2, lwd = 2)
mtext("R2 (%) in Random Forest", side = 3, line = 2)
axis(side = 2, at = bp1, labels = FALSE, tick = TRUE, tck = -0.08, lwd = 2)
dev.off()
svg("./figure_generated/R2_in_ba_by_taxonomy_blood.svg", width = 4, height = 4) 
par(mfrow = c(1, 1), 
    mar = c(0, 9, 0, 0),  
    oma = c(0, 0, 0, 0.5),  
    mgp = c(7.5, 1, 0))    
bp2 <- barplot(blood_df$Mean_R2, 
               names.arg = blood_df$BA, 
               horiz = TRUE, 
               col = "#ff5652", 
               xlim = c(0, x_max),  
               xlab = "", 
               ylab = "Plasma BA metabolites", 
               las = 1, 
               xaxt = "n",     
               space = 0.3)
arrows(x0 = blood_df$Mean_R2,  
       y0 = bp2,  
       x1 = blood_df$Lower_CI,  
       code = 2,  
       angle = 90,  
       length = 0.03,  
       col = "black",  
       lwd = 2)  
arrows(x0 = blood_df$Mean_R2,  
       y0 = bp2,  
       x1 = blood_df$Upper_CI,  
       code = 2,  
       angle = 90,  
       length = 0.03,  
       col = "black",  
       lwd = 2)  
axis(side = 2, at = bp1, labels = FALSE, tick = TRUE, tck = -0.08, lwd = 2)
dev.off()
stool_data <- c(9.6,
                7.7,
                4.2,
                3.5,
                4.6,
                4.2,
                0.8,
                1.5,
                1.8,
                3.0,
                0.7,
                1.2,
                5.2,
                0.7,
                0.6,
                2.1,
                4.0,
                1.7,
                3.2,
                4.2,
                0.7,
                4.3,
                2.2,
                1.2,
                1.9)  
blood_data <- c(3.0,
                1.1,
                2.2,
                2.6,
                5.0,
                3.0,
                0.9,
                5.0,
                3.2,
                5.1,
                2.1,
                9.6,
                5.0)  
metabolites <- c("CA",
                 "CDCA",
                 "Tauro-CA",
                 "Glyco-CA",
                 "Tauro-CDCA",
                 "Glyco-CDCA",
                 "DCA",
                 "LCA",
                 "Tauro-DCA",
                 "Glyco-DCA",
                 "Glyco-LCA",
                 "Tauro-UDCA",
                 "Glyco-UDCA",
                 "alpha-MCA",
                 "beta-MCA",
                 "Tauro-MCA",
                 "Leuco-CA",
                 "Phenylalano-CA",
                 "Tyroso-CA",
                 "UDCA",
                 "Tauro-LCA",
                 "7-Keto-DCA",
                 "Iso-LCA",
                 "Isoallo-LCA",
                 "Dehydro-LCA") 
stool_df <- data.frame(Metabolite = metabolites, Level = stool_data)
blood_df <- data.frame(Metabolite = metabolites[1:length(blood_data)], Level = blood_data)
stool_df <- stool_df[order(stool_df$Level, decreasing = FALSE), ]
blood_df <- blood_df[order(blood_df$Level, decreasing = FALSE), ]
x_max <- max(c(stool_df$Level+2, blood_df$Level+2))
x_ticks <- seq(0, x_max, by = 2)
pdf("./figure_generated/R2_in_ba_by_food_stool.pdf", width = 4, height = 5) 
par(mfrow = c(1, 1), 
    mar = c(0, 9, 2, 0),  
    oma = c(0, 0, 1, 0),  
    mgp = c(7.5, 1, 0))    
bp1 <- barplot(stool_df$Level, 
               names.arg = stool_df$Metabolite, 
               horiz = TRUE, 
               col = "#8b4512", 
               xlim = c(0, x_max),  
               xlab = "", 
               ylab = "BA metabolites", 
               las = 1, 
               xaxt = "n",  
               space = 0.3)  
axis(side = 3, at = x_ticks, labels = x_ticks, tick = TRUE, line = -0.2, lwd = 2)
mtext("R2 (%) in Random Forest", side = 3, line = 2)
axis(side = 2, at = bp1, labels = FALSE, tick = TRUE, tck = -0.08, lwd = 2)
dev.off()
pdf("./figure_generated/R2_in_ba_by_food_blood.pdf", width = 4, height = 2.3) 
par(mfrow = c(1, 1), 
    mar = c(0, 9, 0, 0),  
    oma = c(0, 0, 0, 0),  
    mgp = c(7.5, 1, 0))    
bp2 <- barplot(blood_df$Level, 
               names.arg = blood_df$Metabolite, 
               horiz = TRUE, 
               col = "#c50602", 
               xlim = c(0, x_max),  
               xlab = "", 
               ylab = "Serum BA metabolites", 
               las = 1, 
               xaxt = "n",     
               space = 0.3)  
axis(side = 2, at = bp1, labels = FALSE, tick = TRUE, tck = -0.08, lwd = 2)
dev.off()
