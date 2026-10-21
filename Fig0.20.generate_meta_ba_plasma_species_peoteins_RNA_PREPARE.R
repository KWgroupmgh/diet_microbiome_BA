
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

tax_rpk_name <-   read.table( "./PREPARE/data/stool_metagenome/metaphlan_taxonomic_profiles.tsv",
                              sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"))
tax_rpk_name<-tax_rpk_name %>%
  separate(taxonomy, c("kingdom",       "phylum",        "class" ,        "order",         "family",        "genus" ,        "species" ,      "strain"), 
           sep = '\\|', remove = TRUE)
tax_rpk_species <- subset(tax_rpk_name,!is.na(species) & is.na(strain))
rownames(tax_rpk_species)<-tax_rpk_species$species
tax_rpk_species<-tax_rpk_species[,-c(1:8)]
dim(tax_rpk_species)
# generate list of species after abundance/prevalence filtering
# since this file is scaled to 100, i am keeping bugs with >10% prevalence and 0.01 abundance (i.e. .0001*100 when relab is scaled 0-1 and not 0-100)
dim(tax_rpk_species[apply(tax_rpk_species, 1, function(bug) sum(bug >= 0.01) >= 0.1*ncol(tax_rpk_species)), ])
tax_rpk_species <- tax_rpk_species[ apply(tax_rpk_species, 1, function(bug) sum(bug >= 0.01) >= 0.1*ncol(tax_rpk_species)), ]
species_list <- rownames(tax_rpk_species)
ttax_rpk <- as.data.frame(t(tax_rpk_species))
ttax_rpk_msmithii <- ttax_rpk
rownames(ttax_rpk_msmithii) <- sub("_taxonomic_profile$", "", rownames(ttax_rpk_msmithii))
ttax_rpk_msmithii$sampleid <- rownames(ttax_rpk_msmithii)

tax_rpk_species <-   read.table( "./PREPARE/data/stool_metagenome/pathabundance_relab.tsv",
                                 sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")
rownames(tax_rpk_species) <- tax_rpk_species$"# Pathway"
tax_rpk_species <- tax_rpk_species[, -1]
tax_rpk_unstra <- tax_rpk_species[!grepl("\\|", rownames(tax_rpk_species)),]
t_relab1<-as.data.frame(t(tax_rpk_unstra))
t_relab1<-t_relab1[, colSums(t_relab1)!=0]
t_relab1<-t_relab1[,order(-colSums(t_relab1))]
tax_rpk_unstra <- t_relab1
colnames(tax_rpk_unstra) <- paste("p", colnames(tax_rpk_unstra), sep = "__")
ttax_rpk_methano <- subset(tax_rpk_unstra, select=c("p__METHANOGENESIS-PWY: methanogenesis from H2 and CO2"))
rownames(ttax_rpk_methano) <- sub("_Abundance$", "", rownames(ttax_rpk_methano))
ttax_rpk_methano$sampleid <- rownames(ttax_rpk_methano)
prepare_msmi_methano <- inner_join(ttax_rpk_msmithii, ttax_rpk_methano, by="sampleid")
names(prepare_msmi_methano)[names(prepare_msmi_methano) == "sampleid"] <- "CTEU_id"
idkey <- read_excel("./PREPARE/data/PREPARE_BroadIDs_corrected.xlsx")
names(idkey)[names(idkey) == "CTEU Aliquot Barcode"] <- "CTEU_id"
names(idkey)[names(idkey) == "Prepare Sample ID"] <- "sample_id"
idkey <- subset(idkey, select=c("CTEU_id", "sample_id"))
prepare_msmi_methano <- left_join(prepare_msmi_methano, idkey, by="CTEU_id")
prepare_msmi_methano <- prepare_msmi_methano %>% select(CTEU_id, sample_id, everything())

ba_data_PREPARE<- read.delim("./PREPARE/data_generated/meta_ba_plasma_PREPARE.tsv")
prepare_ba_msmi_methano <- inner_join(ba_data_PREPARE, prepare_msmi_methano, by="sample_id")
prepare_ba_msmi_methano <- prepare_ba_msmi_methano %>% select(CTEU_id, sample_id, study_id, s__Methanobrevibacter_smithii, "p__METHANOGENESIS-PWY: methanogenesis from H2 and CO2", everything())
names(prepare_ba_msmi_methano)[names(prepare_ba_msmi_methano) == "p__METHANOGENESIS-PWY: methanogenesis from H2 and CO2"] <- "p__METHANOGENESIS"

prot <- read.csv("./PREPARE/data/plasma_proteomics/Plasma_proteomics.csv", check.names = FALSE)
colnames(prot) <- gsub("-", "_", colnames(prot))
prot$sample_id <- paste0(ifelse(prot$Timepoint == "PRE", "A", "B"), sprintf("%03d", prot$Subject.ID))
prot <- subset(prot, select=-c(Study, Subject.ID, Timepoint, Material, Volume..uL., Notes))
prepare_ba_msmi_methano <- left_join(prepare_ba_msmi_methano, prot, by="sample_id")

objs <- load("./PREPARE/data/RNAseq/rdata_ens_human.RData")
rdata <- get(objs[1])
rdata <- as.data.frame(rdata)
results <- read.csv("./PREPARE/data/RNAseq/counts.csv", row.names = 1, check.names = FALSE)
results$gene_id <- rownames(results)
results <- merge(results, rdata[, c("gene_id", "gene_name")],
                 by = "gene_id", all.x = TRUE)
results <- results %>% select(-gene_id)
results <- results[results$gene_name != "", ]
results <- results[
  rowSums(is.na(results[, colnames(results) != "gene_name"])) < 
    (ncol(results) - 1),]
results_avg <- aggregate(. ~ gene_name, data = results, FUN = mean)
rownames(results_avg) <- results_avg$gene_name
results_avg <- results_avg %>% select(-gene_name)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("GSVA")
library(GSVA)
expr_matrix <- as.matrix(results_avg)
if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
library(msigdbr)
all_human_sets <- msigdbr(species = "Homo sapiens")
selected_sets <- all_human_sets[
  all_human_sets$gs_name %in% c("HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", 
                                "GOBP_CELLULAR_REDOX_HOMEOSTASIS", 
                                "GOBP_RESPONSE_TO_OXIDATIVE_STRESS"), 
]
your_gene_sets_list <- split(selected_sets$gene_symbol, selected_sets$gs_name)
redox_scores <- gsva(expr_matrix, your_gene_sets_list, method="ssgsea")
pathway_name <- "GOBP_RESPONSE_TO_OXIDATIVE_STRESS"
pathway_genes <- your_gene_sets_list[[pathway_name]]
used_genes <- intersect(pathway_genes, rownames(expr_matrix))
length(used_genes)
head(used_genes)
ros_score <- redox_scores["GOBP_RESPONSE_TO_OXIDATIVE_STRESS", ]
cors <- apply(expr_matrix[used_genes, ], 1, function(x) {
  cor(x, ros_score, use = "pairwise.complete.obs")
})
sort(cors, decreasing = TRUE)[1:20]
sort(cors)[1:20]
top20_pos <- names(sort(cors, decreasing = TRUE)[1:20])
top20_neg <- names(sort(cors, decreasing = FALSE)[1:20])
top20_pos
top20_neg

pathway_name2 <- "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY"
pathway_genes2 <- your_gene_sets_list[[pathway_name2]]
used_genes2 <- intersect(pathway_genes2, rownames(expr_matrix))
length(used_genes2)
head(used_genes2)
ros_score2 <- redox_scores["HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", ]
cors2 <- apply(expr_matrix[used_genes2, ], 1, function(x) {
  cor(x, ros_score2, use = "pairwise.complete.obs")
})
sort(cors2, decreasing = TRUE)[1:20]
sort(cors2)[1:20]
top20_pos2 <- names(sort(cors2, decreasing = TRUE)[1:20])
top20_neg2 <- names(sort(cors2, decreasing = FALSE)[1:20])
top20_pos2
top20_neg2

fixed_cols <- c(
   "FGF_19",
   "NR1H4",
  "SLC16A1",
  "HIF1A",
  "CA9",
  "HMGCS2",
  "PDK1",
  "LDHA",
  "SLC2A1",
  "FFAR2",
  "FFAR3",
  "HCAR2",
  "MUC2",
  "NR1H4",
  "NR0B2",
  "CYP7A1",
  "CYP8B1",
  "GPBAR1",
  "S1PR2",
  "FGF19",
  "SLC10A2",
  "ABCB11",
  "ABCC2",
  "PYY",
  "GCG",
  "PCSK1",
  "GLP1R",
  "NPY2R",
  "HTR4",
  "NOS1",
  "VIP",
  "TAC1")
redox_scores <- as.data.frame(t(redox_scores))
results_avg <- as.data.frame(t(results_avg))
selected_genes <- c(top20_pos, top20_neg, top20_pos2, top20_neg2, fixed_cols)
selected_genes_present <- intersect(selected_genes, colnames(results_avg))
results_selected <- results_avg
merged_data <- results_selected
rownames(merged_data) <- merged_data$Row.names
merged_data$Row.names <- NULL
write.table(colnames(merged_data), file = "./PREPARE/data_generated/merged_data_colnames.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(colnames(merged_data), file = "./PREPARE/data_generated/merged_data_colnames_all.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
merged_data$sample_id <- gsub("^(Before_|After_)", "", rownames(merged_data))
prepare_ba_msmi_methano <- left_join(prepare_ba_msmi_methano, merged_data, by="sample_id")
write.table(prepare_ba_msmi_methano, file = "./PREPARE/data_generated/meta_ba_species_protein_RNA_PREPARE.tsv", row.names=FALSE, sep="\t")
write.table(prepare_ba_msmi_methano, file = "./PREPARE/data_generated/meta_ba_species_protein_RNA_all_PREPARE.tsv", row.names=FALSE, sep="\t")
