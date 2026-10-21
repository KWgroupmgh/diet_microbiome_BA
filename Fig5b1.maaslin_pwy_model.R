
rm(list=ls())
getwd()
setwd("/Users/kaiwang/My Drive/google_drive2/analyses/12.bile_acid_dietary_score_microbiome_crc")
options(max.print=1000000)

library(Maaslin2)
library(ggplot2)
library(grid)
library(ggpubr)
library(tidyverse)
library(gridExtra)
library(data.table) 
library(MASS) 
library(reshape2) 
library(reshape) 

tax_rpk_species <-   read.table( "./raw_data/Metaphlan4_Humaan3.6/pathabundance_relab_combined.tsv",
                              sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")
rownames(tax_rpk_species) <- tax_rpk_species$"# Pathway"
tax_rpk_species <- tax_rpk_species[, -1]
ttax_rpk <- as.data.frame(t(tax_rpk_species))
ttax_rpk$UID <- substr(rownames(ttax_rpk), 2, 10)
ttax_rpk$UID <- as.numeric(ttax_rpk$UID)
idkey <- read.csv(file="./raw_data/idkey/id_UID.csv")
ttax_rpk<-inner_join(ttax_rpk, idkey, by="UID")
n_occur <- data.frame(table(ttax_rpk$id))
n_occur[n_occur$Freq > 1,]
ttax_rpk <- subset(ttax_rpk, select=-c(X,UID))
colnames(ttax_rpk)[colnames(ttax_rpk) == 'id'] <- 'subject_id' #for the next step of average duplicates because many var names include 'id'
keys <- colnames(ttax_rpk)[grepl("subject_id",colnames(ttax_rpk))]
X <- as.data.table(ttax_rpk)
ttax_rpk <- X[,lapply(.SD,mean),keys]
ttax_rpk <- as.data.frame(ttax_rpk)
colnames(ttax_rpk)[colnames(ttax_rpk) == 'subject_id'] <- 'id'
rownames(ttax_rpk)<-ttax_rpk$id
ttax_rpk <- subset(ttax_rpk, select=-c(id))
tax_rpk_species <- as.data.frame(t(ttax_rpk))
 tax_rpk_unstra <- tax_rpk_species[!grepl("\\|", rownames(tax_rpk_species)),]
 t_relab1<-as.data.frame(t(tax_rpk_unstra))
 t_relab1<-t_relab1[, colSums(t_relab1)!=0]
 t_relab1<-t_relab1[,order(-colSums(t_relab1))]

 dna.pwy.qc <- t_relab1[,c(),drop=F]
 for (i in seq_len(ncol(t_relab1)))
 {
   good <- T
   for (j in seq_len(ncol(dna.pwy.qc)))
   {
     if (abs(cor.test(t_relab1 [, i], dna.pwy.qc[, j], na.rm=TRUE)$estimate) > 0.9)
     {
       good <- F
     }
   }
   if (good)
   {
     dna.pwy.qc <- cbind(dna.pwy.qc, t_relab1 [, i])
     colnames(dna.pwy.qc)[ncol(dna.pwy.qc)] <-
       colnames(t_relab1)[i]
   }
 }
tax_rpk_unstra <- dna.pwy.qc

meta_ba <- read.delim("./data_generated/meta_ba_species.tsv")
rownames(meta_ba) <- meta_ba$id
meta_ba$sbad_dietscore <- with(meta_ba, 
                               french19c*(	0.343543)+
                                 pizza19c*(	0.280092)+
                                 beer19c*(	0.260086)+
                                 crmsoup19c*(	0.231374)+
                                 sugdrk19c*(	0.19238)+
                                 highdai19c*(	0.133326)+
                                 promeat19c*(	0.125087)+
                                 liquor19c*(	0.120646)+
                                 redmeat19c*(	0.112723)+
                                 garl19c*(	0.109773)+
                                 coffee19c*(	0.109528)+
                                 sweets19c*(	0.090176)+
                                 wine19c*(	0.070762)+
                                 lowdrk19c*(	0.042209)+
                                 fruju19c*(	0.037681)+
                                 tea19c*(	0.018684)+
                                 mayo19c*(	0.000192)+
                                 snack19c*(	-0.001642)+
                                 refing19c*(	-0.002286)+
                                 olv19c*(	-0.02366)+
                                 potato19c*(	-0.026359)+
                                 dress19c*(	-0.039706)+
                                 ooil19c*(	-0.043524)+
                                 lowdai19c*(	-0.053166)+
                                 marg19c*(	-0.053533)+
                                 eggs19c*(	-0.08)+
                                 condim19c*(	-0.101284)+
                                 onio19c*(	-0.103781)+
                                 orgmeat19c*(	-0.123524)+
                                 othveg19c*(	-0.135092)+
                                 yelveg19c*(	-0.144286)+
                                 butter19c*(	-0.156293)+
                                 wholeg19c*(	-0.157528)+
                                 tomato19c*(	-0.186336)+
                                 leafveg19c*(	-0.190692)+
                                 legume19c*(	-0.202156)+
                                 nuts19c*(	-0.218706)+
                                 poult19c*(	-0.233664)+
                                 fruit19c*(	-0.240406)+
                                 fish19c*(	-0.254144)+
                                 cruveg19c*(	-0.256372)
)

maaslin_diet<-function(dir, exposure){
  Maaslin2(tax_rpk_unstra, 
           meta_ba, 
           dir,
           transform="AST",
           min_abundance=0.0001,
           min_prevalence=0.1,
           max_significance = 0.00001, # to be consistent with taxonomy analysis
           random_effects=NULL,
           fixed_effects = c(exposure, "age19", "caco", "bmi19"))
}

maaslin_diet(dir="./data_generated/maaslin_results/Iso_LCA_log_pwy_dna",  exposure = "Iso_LCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Isoallo_LCA_log_pwy_dna",  exposure = "Isoallo_LCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Leuco_CA_log_pwy_dna",  exposure = "Leuco_CA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Phenylalano_CA_log_pwy_dna",  exposure = "Phenylalano_CA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Tyroso_CA_log_pwy_dna",  exposure = "Tyroso_CA_log")

maaslin_diet(dir="./data_generated/maaslin_results/Dehydro_LCA_log_pwy_dna",  exposure = "Dehydro_LCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/LCA_log_pwy_dna",  exposure = "LCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/CDCA_log_pwy_dna",  exposure = "CDCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/DCA_log_pwy_dna",  exposure = "DCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/UDCA_log_pwy_dna",  exposure = "UDCA_log")

maaslin_diet(dir="./data_generated/maaslin_results/Keto_DCA_log_pwy_dna",  exposure = "Keto_DCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/alpha_MCA_log_pwy_dna",  exposure = "alpha_MCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/beta_MCA_log_pwy_dna",  exposure = "beta_MCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/CA_log_pwy_dna",  exposure = "CA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Glyco_LCA_log_pwy_dna",  exposure = "Glyco_LCA_log")

maaslin_diet(dir="./data_generated/maaslin_results/Glyco_CDCA_log_pwy_dna",  exposure = "Glyco_CDCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Glyco_DCA_log_pwy_dna",  exposure = "Glyco_DCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Glyco_UDCA_log_pwy_dna",  exposure = "Glyco_UDCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Glyco_CA_log_pwy_dna",  exposure = "Glyco_CA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Tauro_LCA_log_pwy_dna",  exposure = "Tauro_LCA_log")

maaslin_diet(dir="./data_generated/maaslin_results/Tauro_CDCA_log_pwy_dna",  exposure = "Tauro_CDCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Tauro_DCA_log_pwy_dna",  exposure = "Tauro_DCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Tauro_UDCA_log_pwy_dna",  exposure = "Tauro_UDCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Tauro_MCA_log_pwy_dna",  exposure = "Tauro_MCA_log")
maaslin_diet(dir="./data_generated/maaslin_results/Tauro_CA_log_pwy_dna",  exposure = "Tauro_CA_log")

maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_pwy_dna",  exposure = "sbad_dietscore")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_french19logadjc_pwy_dna",  exposure = "french19")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_pizza19logadjc_pwy_dna",  exposure = "pizza19")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_beer19logadjc_pwy_dna",  exposure = "beer19")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_crmsoup19logadjc_pwy_dna",  exposure = "crmsoup19")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_sugdrk19logadjc_pwy_dna",  exposure = "sugdrk19c")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_highdai19logadjc_pwy_dna",  exposure = "highdai19c")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_promeat19logadjc_pwy_dna",  exposure = "promeat19c")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_liquor19logadjc_pwy_dna",  exposure = "liquor19c")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_redmeat19logadjc_pwy_dna",  exposure = "redmeat19c")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_cruveg19logadjc_pwy_dna",  exposure = "cruveg19")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_fish19logadjc_pwy_dna",  exposure = "fish19")
maaslin_diet(dir="./data_generated/maaslin_results/SBAD_dietscore_fruit19logadjc_pwy_dna",  exposure = "fruit19")
