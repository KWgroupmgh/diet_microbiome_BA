
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc/")
options(max.print=1000000)

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)
library(data.table)
library(randomForest)
library(caret)
library(pROC)
library(ranger)
library(purrr)
library(gmodels)
library(tidyr)

meta_species_diverti <- read.delim("./data_generated/meta_ba_species.tsv")
meta_species_diverti <- subset(meta_species_diverti, select=c(id,
                                                              age,
                                                              bmi,
                                                              smk,
                                                              act,
                                                              antib, 
                                                              prob,
                                                              brist,
                                                              s__Methanobrevibacter_smithii,
                                                              promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                                              marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                                              coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                                              legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                                              sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                                              sweets,   condim,   olv,      ooil,    garl,    onio,
                                                              LCA_logz,         Glyco_LCA_logz, Tauro_LCA_logz, 
                                                              Dehydro_LCA_logz, Iso_LCA_logz,   Isoallo_LCA_logz))
meta_pwy_diverti <-  read.delim("./data_generated/meta_ba_pwy_unstra.tsv")
meta_pwy_diverti <- subset(meta_pwy_diverti, select=c(id, p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
meta_ec_diverti <-  read.delim("./data_generated/meta_ba_ec.tsv")
meta_ec_diverti <- subset(meta_ec_diverti, select=c(id,ec__1.1.1.50, ec__1.17.99.5))
diverti_data <- left_join(meta_pwy_diverti, meta_ec_diverti, by="id")
diverti_data <- left_join(diverti_data, meta_species_diverti, by="id")
diverti_data$Study <- "diverti"
colnames(diverti_data)[colnames(diverti_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano"           
diverti_data$methano2c <- with(diverti_data, ifelse(methano> 0, 1, 0))
diverti_data <- diverti_data %>%
  mutate(ec__1.1.1.50_presence = ifelse(ec__1.1.1.50 > 0, 1, 0))
diverti_data <- diverti_data %>%
  mutate(ec__1.17.99.5_presence = ifelse(ec__1.17.99.5 > 0, 1, 0))
diverticulitis_data <- diverti_data

meta_species_diverti <- read.delim("./data_generated/meta_ba_species_BtB.tsv")
meta_species_diverti <- subset(meta_species_diverti, select=c(id,
                                                              age,
                                                              bmi,
                                                              smk,
                                                              act,
                                                              antib, 
                                                              prob,
                                                              brist,
                                                              s__Methanobrevibacter_smithii,
                                                              promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                                              marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                                              coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                                              legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                                              sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                                              sweets,   condim,   olv,      ooil,    garl,    onio,
                                                              LCA_logz,         Glyco_LCA_logz, Tauro_LCA_logz, 
                                                              Dehydro_LCA_logz, Iso_LCA_logz,   Isoallo_LCA_logz))
meta_pwy_diverti <-  read.delim("./data_generated/meta_ba_pwy_unstra_BtB.tsv")
meta_pwy_diverti <- subset(meta_pwy_diverti, select=c(id, p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
meta_ec_diverti <-  read.delim("./data_generated/meta_ba_ec_unstra_BtB.tsv")
meta_ec_diverti <- subset(meta_ec_diverti, select=c(id, ec__1.1.1.50, ec__1.17.99.5))
diverti_data <- inner_join(meta_pwy_diverti, meta_ec_diverti, by="id")
diverti_data <- inner_join(diverti_data, meta_species_diverti, by="id")
diverti_data$Study <- "BtB"
colnames(diverti_data)[colnames(diverti_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano"           
diverti_data$methano2c <- with(diverti_data, ifelse(methano> 0, 1, 0))
diverti_data <- diverti_data %>%
  mutate(ec__1.1.1.50_presence = ifelse(ec__1.1.1.50 > 0, 1, 0))
diverti_data <- diverti_data %>%
  mutate(ec__1.17.99.5_presence = ifelse(ec__1.17.99.5 > 0, 1, 0))
BtB_data <- diverti_data

meta_species_diverti <- read.delim("./data_generated/prescient_meta_ba_species.tsv")
meta_species_diverti <- subset(meta_species_diverti, select=c(id,
                                                              age,
                                                              bmi,
                                                              smk,
                                                              act,
                                                              antib, 
                                                              prob,
                                                              brist,
                                                              s__Methanobrevibacter_smithii,
                                                              promeat,  redmeat,  orgmeat,  fish,    poult,   eggs,    butter,  
                                                              marg,     lowdai,   highdai,  wine,    liquor,  beer,    tea,  
                                                              coffee,   fruit,    fruju,    cruveg,  yelveg,  tomato,  leafveg,  
                                                              legume,   othveg,   potato,   french,  wholeg,  refing,  pizza,  
                                                              sugdrk,   lowdrk,   snack,    nuts,    mayo,    dress,   crmsoup,  
                                                              sweets,   condim,   olv,      ooil,    garl,    onio,
                                                              LCA_logz,         Glyco_LCA_logz, Tauro_LCA_logz, 
                                                              Dehydro_LCA_logz, Isoallo_LCA_logz))
meta_species_diverti$Iso_LCA_logz <- NA
meta_pwy_diverti <-  read.delim("./data_generated/prescient_meta_pwy.tsv")
meta_pwy_diverti <- subset(meta_pwy_diverti, select=c(id, p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2))
meta_ec_diverti <-  read.delim("./data_generated/prescient_meta_ec.tsv")
meta_ec_diverti <- subset(meta_ec_diverti, select=c(id, ec__1.1.1.50..3.alpha.hydroxysteroid.3.dehydrogenase..Si.specific., ec__1.17.99.5..Transferred.entry..1.17.98.1))
diverti_data <- inner_join(meta_pwy_diverti, meta_ec_diverti, by="id")
diverti_data <- inner_join(diverti_data, meta_species_diverti, by="id")
diverti_data$Study <- "prescient"
colnames(diverti_data)[colnames(diverti_data) == "p__METHANOGENESIS.PWY..methanogenesis.from.H2.and.CO2"] <- "methano" 
colnames(diverti_data)[colnames(diverti_data) == "ec__1.1.1.50..3.alpha.hydroxysteroid.3.dehydrogenase..Si.specific."] <- "ec__1.1.1.50"
colnames(diverti_data)[colnames(diverti_data) == "ec__1.17.99.5..Transferred.entry..1.17.98.1"] <- "ec__1.17.99.5"
diverti_data$methano2c <- with(diverti_data, ifelse(methano> 0, 1, 0))
diverti_data <- diverti_data %>%
  mutate(ec__1.1.1.50_presence = ifelse(ec__1.1.1.50 > 0, 1, 0))
diverti_data <- diverti_data %>%
  mutate(ec__1.17.99.5_presence = ifelse(ec__1.17.99.5 > 0, 1, 0))
prescient_data <- diverti_data

combined_data <- rbind(diverticulitis_data, BtB_data, prescient_data)

#########################
##### ec__1.17.99.5 #####
#########################

#########################
# ec__1.17.99.5 prevalence #
#########################

diverti_data <- combined_data

a <- glm(ec__1.17.99.5_presence ~ methano2c, data = diverti_data, family = binomial)
summary(a)

prevalence <- diverti_data %>%
  group_by(methano2c) %>%
  summarise(prevalence_ec__1.17.99.5_1 = mean(ec__1.17.99.5_presence == 1, na.rm = TRUE))
print(prevalence)
pairwise_results <- list()
methano2c_groups <- unique(diverti_data$methano2c)
for (i in 1:(length(methano2c_groups)-1)) {
  for (j in (i+1):length(methano2c_groups)) {
    df_pair <- diverti_data %>% filter(methano2c %in% c(methano2c_groups[i], methano2c_groups[j]))
    table <- table(df_pair$methano2c, df_pair$ec__1.17.99.5_presence == 1)
    fisher_test <- fisher.test(table)
    pairwise_results[[paste(methano2c_groups[i], "vs", methano2c_groups[j])]] <- fisher_test$p.value
  }
}
pairwise_results

prevalence_data <- diverti_data %>%
  group_by(methano2c) %>%
  summarise(
    prevalence = mean(ec__1.17.99.5_presence == 1, na.rm = TRUE),
    n = n(),  # Number of observations in each group
    lower_ci = qnorm(0.025, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n)),
    upper_ci = qnorm(0.975, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n))
  )
prevalence_data$methano2c <- as.character(prevalence_data$methano2c)

svg(file = "./figure_generated/ec__1.17.99.5_prevalence_by_methano_all.svg", width = 8, height = 15)
ggplot(prevalence_data, aes(x = as.factor(methano2c), y = prevalence, fill = factor(methano2c))) +
  geom_bar(stat = "identity", color = "black", size = 3) +  
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, color = factor(methano2c)), width = 0.2, size = 6) +  
  scale_fill_manual(values = c("0" = "#d5eed1", "1" = "#eb8c8d")) +  
  scale_color_manual(values = c("0" = "#5AB14C", "1" = "#C50002")) +  
  ylab("EC 1.17.99.5 prevalence") + 
  scale_x_discrete(breaks = c("0", "1"), labels = c("No", "Yes")) +  
  theme_bw() +  
  theme(
    legend.position = "none",  
    plot.title = element_blank(),  
    axis.title.x = element_blank(),  
    axis.title.y = element_text(color = "Black", size = 60),  
    axis.text.y = element_text(color = "Black", size = 60),  
    axis.text.x = element_text(color = "Black", size = 60, angle = 45, hjust = 1),  
    axis.line.x = element_line(color = "black", size = 3),  
    axis.line.y = element_line(color = "black", size = 3),  
    axis.ticks = element_line(color = "black", size = 3),  
    axis.ticks.length = unit(0.5, "cm"),  
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    panel.background = element_blank()  
  )
dev.off()

################################
# ec__1.17.99.5 relab in carriers #
################################
diverti_data <- combined_data
mean_values <- tapply(diverti_data[diverti_data$ec__1.17.99.5_presence==1,]$ec__1.17.99.5, diverti_data[diverti_data$ec__1.17.99.5_presence==1,]$methano2c, mean)
a <- glm(ec__1.17.99.5 ~ methano2c, data = diverti_data)
summary(a)
a <- pairwise.t.test(log10(diverti_data[diverti_data$ec__1.17.99.5_presence==1,]$ec__1.17.99.5), 
                     diverti_data[diverti_data$ec__1.17.99.5_presence==1,]$methano2c, 
                     p.adjust.method = "bonferroni"
)

svg(file = "./figure_generated/ec__1.17.99.5_relab_by_methano_all.svg", width = 8, height = 15)
ggplot(diverti_data[diverti_data$ec__1.17.99.5_presence==1,], aes(x = factor(methano2c), y = log10(ec__1.17.99.5), fill=methano2c, color=factor(methano2c))) +
  geom_boxplot(colour = "black", lwd=3, fatten=1.5, outlier.shape = NA)+theme_bw()+
  scale_fill_gradientn(colours = c("#d5eed1","#eb8c8d"))+
  geom_jitter(shape=16,size=8,  position=position_jitter(0.2))+ 
  scale_color_manual(values=c("#5AB14C","#C50002"))+
  xlab("Methanogenesis carriage")+
  ylab("EC 1.17.99.5 relab. (asin-sqrt)") +
  scale_x_discrete(breaks = c("0", "1"), labels = c("No", "Yes"))+
  theme(legend.position = "none",
        plot.title = element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_text(color = "Black",size=60),
        axis.text.y=element_text(color = "Black",size=60),
        axis.text.x=element_text(color = "Black",size=60,angle = 45, hjust = 1),
        strip.text = element_text(color = "Black",size=35),
        axis.line.x = element_line(color="black", size = 3),
        axis.line.y = element_line(color="black", size = 3),
        axis.ticks = element_line(color="black", linewidth = 3),
        axis.ticks.length=unit(0.5, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank())
dev.off()

################################
# interaction panel #
################################
diverti_data <- combined_data
a <- glm(Dehydro_LCA_logz ~ ec__1.17.99.5*methano, data = diverti_data)
summary(a)
spearman_test <-cor.test(diverti_data$Dehydro_LCA_logz, asin(sqrt(diverti_data$ec__1.17.99.5)), method = "spearman")
spearman_test
plot(diverti_data$Dehydro_LCA_logz ~ asin(sqrt(diverti_data$ec__1.17.99.5)),
     pch = 19,
     col = "blue")
set.seed(123)  
bootstrap_samples <- 1000  
spearman_values <- replicate(
  bootstrap_samples, {
    sampled_data <- diverti_data[sample(1:nrow(diverti_data), replace = TRUE), ]
    tryCatch(
      cor(sampled_data$ec__1.17.99.5, sampled_data$Dehydro_LCA_logz, method = "spearman"),
      error = function(e) NA)})
spearman_values <- na.omit(spearman_values)
ci_lower <- quantile(spearman_values, 0.025, na.rm = TRUE)
ci_upper <- quantile(spearman_values, 0.975, na.rm = TRUE)
cor_all <- as.data.frame(
  list(
  cor = spearman_test$estimate,
  pval = spearman_test$p.value,
  ci_lower = ci_lower, 
  ci_upper = ci_upper
))

### in methano carriers ###
diverti_data <- combined_data[combined_data$methano2c == 1, ]
spearman_test <-cor.test(diverti_data$Dehydro_LCA_logz, asin(sqrt(diverti_data$ec__1.17.99.5)), method = "spearman")
spearman_test
plot(diverti_data$Dehydro_LCA_logz ~ asin(sqrt(diverti_data$ec__1.17.99.5)),
     pch = 19,  
     col = "blue")
set.seed(123)  
bootstrap_samples <- 1000  
spearman_values <- replicate(
  bootstrap_samples, {
    sampled_data <- diverti_data[sample(1:nrow(diverti_data), replace = TRUE), ]
    tryCatch(
      cor(sampled_data$ec__1.17.99.5, sampled_data$Dehydro_LCA_logz, method = "spearman"),
      error = function(e) NA )})
spearman_values <- na.omit(spearman_values)
ci_lower <- quantile(spearman_values, 0.025, na.rm = TRUE)
ci_upper <- quantile(spearman_values, 0.975, na.rm = TRUE)
cor_methano_high <- as.data.frame(
  list(
    cor = spearman_test$estimate,
    pval = spearman_test$p.value,
    ci_lower = ci_lower, 
    ci_upper = ci_upper
  ))

### in methano non-carriers ###
diverti_data <- combined_data[combined_data$methano2c == 0, ]
spearman_test <-cor.test(diverti_data$Dehydro_LCA_logz, asin(sqrt(diverti_data$ec__1.17.99.5)), method = "spearman")
spearman_test
plot(diverti_data$Dehydro_LCA_logz ~ asin(sqrt(diverti_data$ec__1.17.99.5)),
     pch = 19,  # Solid circle points
     col = "blue")
set.seed(123)  
bootstrap_samples <- 1000  
spearman_values <- replicate(
  bootstrap_samples, {
    sampled_data <- diverti_data[sample(1:nrow(diverti_data), replace = TRUE), ]
    tryCatch(
      cor(sampled_data$ec__1.17.99.5, sampled_data$Dehydro_LCA_logz, method = "spearman"),
      error = function(e) NA )})
spearman_values <- na.omit(spearman_values)
ci_lower <- quantile(spearman_values, 0.025, na.rm = TRUE)
ci_upper <- quantile(spearman_values, 0.975, na.rm = TRUE)
cor_methano_low <- as.data.frame(
  list(
    cor = spearman_test$estimate,
    pval = spearman_test$p.value,
    ci_lower = ci_lower, 
    ci_upper = ci_upper
  ))
cor_data <- bind_rows(cor_all, cor_methano_high, cor_methano_low)
cor_data$group <- factor(cor_data$group, levels = c("all", "methano_high", "methano_low"))

svg(file = "./figure_generated/ec__1.17.99.5_interaction_with_methano_for_3oxoLCA.svg", width = 9, height = 13)
ggplot(cor_data, aes(x = as.factor(group), y = cor, fill = factor(group))) +
  geom_bar(stat = "identity", color = "black", size = 3) +  
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper, color = factor(group)), width = 0.2, size = 6) +  
  scale_fill_manual(values = c(
    "all" = "grey", 
    "methano_low" = "#ecccac", 
    "methano_high" = "#8b4512")) +  
  scale_color_manual(values = c(
    "all" = "black", 
    "methano_low" = "black", 
    "methano_high" = "black")) +  
  xlab("Methanogenesis") + 
  ylab("Spearman correlation b/w\nEC 1.17.99.5 and 3-oxoLCA") + 
  scale_x_discrete(breaks = c(
    "all", 
    "methano_low", 
    "methano_high"), 
    labels = c(
      "All samples", 
      "No", 
      "Yes")) +  
  theme_bw() +  
  theme(
    legend.position = "none",  
    plot.title = element_blank(),  
    axis.title.x = element_blank(),  
    axis.title.y = element_text(color = "Black", size = 60),  
    axis.text.y = element_text(color = "Black", size = 60, angle = 90, hjust = 0.5),  
    axis.text.x = element_text(color = "Black", size = 60, angle = 90, hjust = 1, vjust = 0.5),  
    axis.line.x = element_line(color = "black", size = 3),  
    axis.line.y = element_line(color = "black", size = 3),  
    axis.ticks = element_line(color = "black", size = 3),  
    axis.ticks.length = unit(0.5, "cm"),  
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    panel.background = element_blank()  
  )
dev.off()

#########################
##### ec__1.1.1.50 #####
#########################

#########################
# ec__1.1.1.50 prevalence #
#########################
diverti_data <- combined_data
a <- glm(ec__1.1.1.50_presence ~ methano2c, data = diverti_data, family = binomial)
summary(a)
prevalence <- diverti_data %>%
  group_by(methano2c) %>%
  summarise(prevalence_ec__1.1.1.50_1 = mean(ec__1.1.1.50_presence == 1, na.rm = TRUE))
print(prevalence)
pairwise_results <- list()
methano2c_groups <- unique(diverti_data$methano2c)
for (i in 1:(length(methano2c_groups)-1)) {
  for (j in (i+1):length(methano2c_groups)) {
    df_pair <- diverti_data %>% filter(methano2c %in% c(methano2c_groups[i], methano2c_groups[j]))
    table <- table(df_pair$methano2c, df_pair$ec__1.1.1.50_presence == 1)
    fisher_test <- fisher.test(table)
    pairwise_results[[paste(methano2c_groups[i], "vs", methano2c_groups[j])]] <- fisher_test$p.value
  }
}
pairwise_results

prevalence_data <- diverti_data %>%
  group_by(methano2c) %>%
  summarise(
    prevalence = mean(ec__1.1.1.50_presence == 1, na.rm = TRUE),
    n = n(),  
    lower_ci = qnorm(0.025, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n)),
    upper_ci = qnorm(0.975, mean = prevalence, sd = sqrt((prevalence * (1 - prevalence)) / n))
  )
prevalence_data$methano2c <- as.character(prevalence_data$methano2c)

svg(file = "./figure_generated/ec__1.1.1.50_prevalence_by_methano_all.svg", width = 9, height = 15)
ggplot(prevalence_data, aes(x = as.factor(methano2c), y = prevalence, fill = factor(methano2c))) +
  geom_bar(stat = "identity", color = "black", size = 3) +  
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, color = factor(methano2c)), width = 0.2, size = 6) +  
  scale_fill_manual(values = c("0" = "#d5eed1", "1" = "#eb8c8d")) +  
  scale_color_manual(values = c("0" = "#5AB14C", "1" = "#C50002")) +  
  xlab("Methanogenesis carriage") + 
  ylab("EC 1.1.1.50 prevalence") + 
  scale_x_discrete(breaks = c("0", "1"), labels = c("No", "Yes")) +  
  theme_bw() +  
  theme(
    legend.position = "none",  
    plot.title = element_blank(),  
    axis.title.x = element_blank(),  
    axis.title.y = element_text(color = "Black", size = 60),  
    axis.text.y = element_text(color = "Black", size = 60),  
    axis.text.x = element_text(color = "Black", size = 60, angle = 45, hjust = 1),  
    axis.line.x = element_line(color = "black", size = 3),  
    axis.line.y = element_line(color = "black", size = 3),  
    axis.ticks = element_line(color = "black", size = 3),  
    axis.ticks.length = unit(0.5, "cm"),  
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    panel.background = element_blank()  
  )
dev.off()

################################
# ec__1.1.1.50 relab in carriers #
################################
diverti_data <- combined_data
mean_values <- tapply(diverti_data[diverti_data$ec__1.1.1.50_presence==1,]$ec__1.1.1.50, diverti_data[diverti_data$ec__1.1.1.50_presence==1,]$methano2c, mean)
print(mean_values)
a <- glm(ec__1.1.1.50 ~ methano2c, data = diverti_data[diverti_data$ec__1.1.1.50_presence==1,])
summary(a)
a <- pairwise.t.test(log10(diverti_data[diverti_data$ec__1.1.1.50_presence==1,]$ec__1.1.1.50), 
                     diverti_data[diverti_data$ec__1.1.1.50_presence==1,]$methano2c, 
                     p.adjust.method = "bonferroni"
)
print(a)

svg(file = "./figure_generated/ec__1.1.1.50_relab_by_methano_all.svg", width = 8, height = 15)
ggplot(diverti_data[diverti_data$ec__1.1.1.50_presence==1,], aes(x = factor(methano2c), y = log10(ec__1.1.1.50), fill=methano2c, color=factor(methano2c))) +
  geom_boxplot(colour = "black", lwd=3, fatten=1.5, outlier.shape = NA)+theme_bw()+
  scale_fill_gradientn(colours = c("#d5eed1","#eb8c8d"))+
  geom_jitter(shape=16,size=8,  position=position_jitter(0.2))+ 
  scale_color_manual(values=c("#5AB14C","#C50002"))+
  xlab("Methanogenesis carriage")+
  ylab("EC 1.1.1.50 relab. (asin-sqrt)") +
  scale_x_discrete(breaks = c("0", "1"), labels = c("No", "Yes"))+
  theme(legend.position = "none",
        plot.title = element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_text(color = "Black",size=60),
        axis.text.y=element_text(color = "Black",size=60),
        axis.text.x=element_text(color = "Black",size=60,angle = 45, hjust = 1),
        strip.text = element_text(color = "Black",size=35),
        axis.line.x = element_line(color="black", size = 3),
        axis.line.y = element_line(color="black", size = 3),
        axis.ticks = element_line(color="black", linewidth = 3),
        axis.ticks.length=unit(0.5, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank())
dev.off()

################################
# Interaction panel #
################################

### in all ###
diverti_data <- combined_data
a <- glm(Dehydro_LCA_logz ~ ec__1.1.1.50*methano, data = diverti_data)
summary(a)
spearman_test <-cor.test(diverti_data$Dehydro_LCA_logz, asin(sqrt(diverti_data$ec__1.1.1.50)), method = "spearman")
spearman_test
plot(diverti_data$Dehydro_LCA_logz ~ asin(sqrt(diverti_data$ec__1.1.1.50)),
     pch = 19,  
     col = "blue")
set.seed(123)  
bootstrap_samples <- 1000  
spearman_values <- replicate(
  bootstrap_samples, {
    sampled_data <- diverti_data[sample(1:nrow(diverti_data), replace = TRUE), ]
    tryCatch(
      cor(sampled_data$ec__1.1.1.50, sampled_data$Dehydro_LCA_logz, method = "spearman"),
      error = function(e) NA)})
spearman_values <- na.omit(spearman_values)
ci_lower <- quantile(spearman_values, 0.025, na.rm = TRUE)
ci_upper <- quantile(spearman_values, 0.975, na.rm = TRUE)
cor_all <- as.data.frame(
  list(
    cor = spearman_test$estimate,
    pval = spearman_test$p.value,
    ci_lower = ci_lower, 
    ci_upper = ci_upper
  ))

a <- glm(Dehydro_LCA_logz ~ ec__1.1.1.50*methano, data = diverti_data)
summary(a)

### in methano carriers ###
diverti_data <- combined_data[combined_data$methano2c == 1, ]
spearman_test <-cor.test(diverti_data$Dehydro_LCA_logz, asin(sqrt(diverti_data$ec__1.1.1.50)), method = "spearman")
spearman_test
plot(diverti_data$Dehydro_LCA_logz ~ asin(sqrt(diverti_data$ec__1.1.1.50)),
     pch = 19,  # Solid circle points
     col = "blue")
set.seed(123)  
bootstrap_samples <- 1000  
spearman_values <- replicate(
  bootstrap_samples, {
    sampled_data <- diverti_data[sample(1:nrow(diverti_data), replace = TRUE), ]
    tryCatch(
      cor(sampled_data$ec__1.1.1.50, sampled_data$Dehydro_LCA_logz, method = "spearman"),
      error = function(e) NA )})
spearman_values <- na.omit(spearman_values)
ci_lower <- quantile(spearman_values, 0.025, na.rm = TRUE)
ci_upper <- quantile(spearman_values, 0.975, na.rm = TRUE)
cor_methano_high <- as.data.frame(
  list(
    cor = spearman_test$estimate,
    pval = spearman_test$p.value,
    ci_lower = ci_lower, 
    ci_upper = ci_upper
  ))

### in methano non-carriers ###
diverti_data <- combined_data[combined_data$methano2c == 0, ]

spearman_test <-cor.test(diverti_data$Dehydro_LCA_logz, asin(sqrt(diverti_data$ec__1.1.1.50)), method = "spearman")
spearman_test
plot(diverti_data$Dehydro_LCA_logz ~ asin(sqrt(diverti_data$ec__1.1.1.50)),
     pch = 19,  
     col = "blue")
set.seed(123)  
bootstrap_samples <- 1000  
spearman_values <- replicate(
  bootstrap_samples, {
    sampled_data <- diverti_data[sample(1:nrow(diverti_data), replace = TRUE), ]
    tryCatch(
      cor(sampled_data$ec__1.1.1.50, sampled_data$Dehydro_LCA_logz, method = "spearman"),
      error = function(e) NA )})
spearman_values <- na.omit(spearman_values)
ci_lower <- quantile(spearman_values, 0.025, na.rm = TRUE)
ci_upper <- quantile(spearman_values, 0.975, na.rm = TRUE)
cor_methano_low <- as.data.frame(
  list(
    cor = spearman_test$estimate,
    pval = spearman_test$p.value,
    ci_lower = ci_lower, 
    ci_upper = ci_upper
  ))
cor_data <- bind_rows(
  cor_all, 
  cor_methano_high, 
  cor_methano_low)
cor_data$group <- factor(cor_data$group, levels = c(
  "all", 
  "methano_high", 
  "methano_low"))

svg(file = "./figure_generated/ec__1.1.1.50_interaction_with_methano_for_3oxoLCA.svg", width = 9, height = 13)
ggplot(cor_data, aes(x = as.factor(group), y = cor, fill = factor(group))) +
  geom_bar(stat = "identity", color = "black", size = 3) +  
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper, color = factor(group)), width = 0.2, size = 6) +  
  scale_fill_manual(values = c(
    "all" = "grey", 
    "methano_low" = "#ecccac", 
    "methano_high" = "#8b4512")) +  
  scale_color_manual(values = c(
    "all" = "black", 
    "methano_low" = "black", 
    "methano_high" = "black")) +  
  xlab("Methanogenesis") + 
  ylab("Spearman correlation b/w\nEC 1.1.1.50 and 3-oxoLCA") + 
  scale_x_discrete(breaks = c(
    "all", 
    "methano_low", 
    "methano_high"), 
    labels = c(
      "All samples", 
      "No", 
      "Yes")) +  
  theme_bw() +  
  theme(
    legend.position = "none",  
    plot.title = element_blank(),  
    axis.title.x = element_blank(),  
    axis.title.y = element_text(color = "Black", size = 60),  
    axis.text.y = element_text(color = "Black", size = 60, angle = 90, hjust = 0.5),  
    axis.text.x = element_text(color = "Black", size = 60, angle = 90, hjust = 1, vjust = 0.5),  
    axis.line.x = element_line(color = "black", size = 3),  
    axis.line.y = element_line(color = "black", size = 3),  
    axis.ticks = element_line(color = "black", size = 3),  
    axis.ticks.length = unit(0.5, "cm"),  
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    panel.background = element_blank()  
  )
dev.off()
