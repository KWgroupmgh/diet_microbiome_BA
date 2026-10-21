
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
library(RColorBrewer)
library(MASS) 
library(reshape2) 
library(reshape) 

tax_rpk_species <-   read.table( "./raw_data/Divert_batch1/Metaphlan4_Humaan3.6/pathabundance_relab.tsv",
                              sep = '\t',    header = TRUE,    check.names = FALSE,    na.strings = c("", "NA"), quote = "", comment.char = "")
rownames(tax_rpk_species) <- tax_rpk_species$"# Pathway"
tax_rpk_species <- tax_rpk_species[, -1]
ttax_rpk <- as.data.frame(t(tax_rpk_species))
ttax_rpk$UID <- substr(rownames(ttax_rpk), 2, 10)
ttax_rpk$UID <- as.numeric(ttax_rpk$UID)
idkey <- read.csv(file="./raw_data/Divert_batch1/idkey/id_UID.csv")
ttax_rpk<-inner_join(ttax_rpk, idkey, by="UID")
n_occur <- data.frame(table(ttax_rpk$id))
n_occur[n_occur$Freq > 1,]
ttax_rpk <- subset(ttax_rpk, select=-c(X,UID))
colnames(ttax_rpk)[colnames(ttax_rpk) == 'id'] <- 'subject_id' 
keys <- colnames(ttax_rpk)[grepl("subject_id",colnames(ttax_rpk))]
X <- as.data.table(ttax_rpk)
ttax_rpk <- X[,lapply(.SD,mean),keys]
ttax_rpk <- as.data.frame(ttax_rpk)
colnames(ttax_rpk)[colnames(ttax_rpk) == 'subject_id'] <- 'id'
rownames(ttax_rpk)<-ttax_rpk$id
ttax_rpk <- subset(ttax_rpk, select=-c(id))
tax_rpk_species <- as.data.frame(t(ttax_rpk))

#####  s__Methanobrevibacter_smithii-stratified pwys #####
tax_rpk_smithii <- tax_rpk_species[grepl("s__Methanobrevibacter_smithii", rownames(tax_rpk_species)),]
tax_rpk_smithii <- tax_rpk_smithii[order(rowMeans(tax_rpk_smithii), decreasing = T), ]
tax_rpk_smithii <- as.data.frame(t(tax_rpk_smithii))
tax_rpk_smithii <- tax_rpk_smithii[rowSums(tax_rpk_smithii) > 0, ]
tax_rpk_smithii <- tax_rpk_smithii[order(tax_rpk_smithii$`METHANOGENESIS-PWY: methanogenesis from H2 and CO2|g__Methanobrevibacter.s__Methanobrevibacter_smithii`+
                                         tax_rpk_smithii$`VALSYN-PWY: L-valine biosynthesis|g__Methanobrevibacter.s__Methanobrevibacter_smithii`+
                                         tax_rpk_smithii$`ARGSYNBSUB-PWY: L-arginine biosynthesis II (acetyl cycle)|g__Methanobrevibacter.s__Methanobrevibacter_smithii`+
                                         tax_rpk_smithii$`PWY-6122: 5-aminoimidazole ribonucleotide biosynthesis II|g__Methanobrevibacter.s__Methanobrevibacter_smithii`, decreasing = T), ]
tax_rpk_smithii$id <- seq_len(nrow(tax_rpk_smithii))
tax_rpk_smithii_melt <- reshape2::melt(tax_rpk_smithii, id = c("id")) 
tax_rpk_smithii_melt$variable <- sub("\\|.*", "", tax_rpk_smithii_melt$variable)
colnames(tax_rpk_smithii_melt)[colnames(tax_rpk_smithii_melt) == "id"] <- "mid"
colnames(tax_rpk_smithii_melt)[colnames(tax_rpk_smithii_melt) == "variable"] <- "bugs"
tax_rpk_smithii_melt$cat <- "MetaCyc pathways by Methanobrevibacter smithii"
p1<-tax_rpk_smithii_melt
p111<-rbind(p1)
p111$value[p111$value=="NaN"]<-0
p111$cat_f<-factor(p111$cat, levels = c("MetaCyc pathways by Methanobrevibacter smithii"))
bugs<-unique(p111$bugs)
bugs
p111$bugs[p111$bugs == "METHANOGENESIS-PWY: methanogenesis from H2 and CO2"] <- "ze METHANOGENESIS-PWY: methanogenesis from H2 and CO2"
p111$bugs[p111$bugs == "VALSYN-PWY: L-valine biosynthesis"] <- "zd VALSYN-PWY: L-valine biosynthesis"
p111$bugs[p111$bugs == "ARGSYNBSUB-PWY: L-arginine biosynthesis II (acetyl cycle)"] <- "zc ARGSYNBSUB-PWY: L-arginine biosynthesis II (acetyl cycle)"
p111$bugs[p111$bugs == "PWY-6122: 5-aminoimidazole ribonucleotide biosynthesis II"] <- "zb PWY-6122: 5-aminoimidazole ribonucleotide biosynthesis II"
p111$bugs[p111$bugs == "PWY-6277: superpathway of 5-aminoimidazole ribonucleotide biosynthesis"] <- "za PWY-6277: superpathway of 5-aminoimidazole ribonucleotide biosynthesis"
p111$bugs[p111$bugs == "ILEUSYN-PWY: L-isoleucine biosynthesis I (from threonine)"] <- "z ILEUSYN-PWY: L-isoleucine biosynthesis I (from threonine)"
p111$bugs[p111$bugs == "PWY-5103: L-isoleucine biosynthesis III"] <- "y PWY-5103: L-isoleucine biosynthesis III"
p111$bugs[p111$bugs == "PWY-5097: L-lysine biosynthesis VI"] <- "x PWY-5097: L-lysine biosynthesis VI"
p111$bugs[p111$bugs == "ARGSYN-PWY: L-arginine biosynthesis I (via L-ornithine)"] <- "w ARGSYN-PWY: L-arginine biosynthesis I (via L-ornithine)"
p111$bugs[p111$bugs == "PWY-2942: L-lysine biosynthesis III"] <- "v PWY-2942: L-lysine biosynthesis III"
p111$bugs[p111$bugs == "PWY-6160: 3-dehydroquinate biosynthesis II (archaea)"] <- "u PWY-6160: 3-dehydroquinate biosynthesis II (archaea)"
p111$bugs[p111$bugs == "PWY-5209: methyl-coenzyme M oxidation to CO2"] <- "t PWY-5209: methyl-coenzyme M oxidation to CO2"
p111$bugs[p111$bugs == "PWY-6121: 5-aminoimidazole ribonucleotide biosynthesis I"] <- "s PWY-6121: 5-aminoimidazole ribonucleotide biosynthesis I"
p111$bugs[p111$bugs == "PWY-5198: factor 420 biosynthesis II (mycobacteria)"] <- "r PWY-5198: factor 420 biosynthesis II (mycobacteria)"
p111$bugs[p111$bugs == "PWY-7221: guanosine ribonucleotides de novo biosynthesis"] <- "q PWY-7221: guanosine ribonucleotides de novo biosynthesis"
p111$bugs[p111$bugs == "PWY-6349: CDP-archaeol biosynthesis"] <- "p PWY-6349: CDP-archaeol biosynthesis"
p111$bugs[p111$bugs == "PWY-8112: factor 420 biosynthesis I (archaea)"] <- "o PWY-8112: factor 420 biosynthesis I (archaea)"
p111$bugs[p111$bugs == "GLUTORN-PWY: L-ornithine biosynthesis I"] <- "n GLUTORN-PWY: L-ornithine biosynthesis I"
p111$bugs[p111$bugs == "PWY-7234: inosine-5'-phosphate biosynthesis III"] <- "m PWY-7234: inosine-5'-phosphate biosynthesis III"
p111$bugs[p111$bugs == "PWY-8113: 3PG-factor 420 biosynthesis"] <- "l PWY-8113: 3PG-factor 420 biosynthesis"
p111$bugs[p111$bugs == "PWY-6163: chorismate biosynthesis from 3-dehydroquinate"] <- "k PWY-6163: chorismate biosynthesis from 3-dehydroquinate"
p111$bugs[p111$bugs == "PWY-6165: chorismate biosynthesis II (archaea)"] <- "j PWY-6165: chorismate biosynthesis II (archaea)"
p111$bugs[p111$bugs == "PWY-6124: inosine-5'-phosphate biosynthesis II"] <- "i PWY-6124: inosine-5'-phosphate biosynthesis II"
p111$bugs[p111$bugs == "PWY-7197: pyrimidine deoxyribonucleotide phosphorylation"] <- "h PWY-7197: pyrimidine deoxyribonucleotide phosphorylation"
p111$bugs[p111$bugs == "PWY-5686: UMP biosynthesis I"] <- "g PWY-5686: UMP biosynthesis I"
p111$bugs[p111$bugs == "PWY-7790: UMP biosynthesis II"] <- "f PWY-7790: UMP biosynthesis II"
p111$bugs[p111$bugs == "PWY-7791: UMP biosynthesis III"] <- "e PWY-7791: UMP biosynthesis III"
p111$bugs[p111$bugs == "PWY-7111: pyruvate fermentation to isobutanol (engineered)"] <- "d PWY-7111: pyruvate fermentation to isobutanol (engineered)"
p111$bugs[p111$bugs == "PWY-6823: molybdopterin biosynthesis"] <- "c PWY-6823: molybdopterin biosynthesis"
p111$bugs[p111$bugs == "PWY-6350: archaetidylinositol biosynthesis"] <- "b PWY-6350: archaetidylinositol biosynthesis"
p111$bugs[p111$bugs == "HISTSYN-PWY: L-histidine biosynthesis"] <- "a HISTSYN-PWY: L-histidine biosynthesis"
bugs<-unique(p111$bugs)
bugs
color<-c('ze METHANOGENESIS-PWY: methanogenesis from H2 and CO2'='#C00000',
         'zd VALSYN-PWY: L-valine biosynthesis'='#C00000',
         'zc ARGSYNBSUB-PWY: L-arginine biosynthesis II (acetyl cycle)'='#C00000',
         'zb PWY-6122: 5-aminoimidazole ribonucleotide biosynthesis II'='#C00000',
         'za PWY-6277: superpathway of 5-aminoimidazole ribonucleotide biosynthesis'='darkgrey',
         'z ILEUSYN-PWY: L-isoleucine biosynthesis I (from threonine)'='grey',
         'y PWY-5103: L-isoleucine biosynthesis III'='darkgrey',
         'x PWY-5097: L-lysine biosynthesis VI'='grey',
         'w ARGSYN-PWY: L-arginine biosynthesis I (via L-ornithine)'='darkgrey',
         'v PWY-2942: L-lysine biosynthesis III'='grey',
         'u PWY-6160: 3-dehydroquinate biosynthesis II (archaea)'='darkgrey',
         't PWY-5209: methyl-coenzyme M oxidation to CO2'='grey',
         's PWY-6121: 5-aminoimidazole ribonucleotide biosynthesis I'='darkgrey',
         'r PWY-5198: factor 420 biosynthesis II (mycobacteria)'='grey',
         'q PWY-7221: guanosine ribonucleotides de novo biosynthesis'='darkgrey',
         'p PWY-6349: CDP-archaeol biosynthesis'='grey',
         'o PWY-8112: factor 420 biosynthesis I (archaea)'='darkgrey',
         'n GLUTORN-PWY: L-ornithine biosynthesis I'='grey',
         "m PWY-7234: inosine-5'-phosphate biosynthesis III"='darkgrey',
         'l PWY-8113: 3PG-factor 420 biosynthesis'='grey',
         'k PWY-6163: chorismate biosynthesis from 3-dehydroquinate'='darkgrey',
         'j PWY-6165: chorismate biosynthesis II (archaea)'='grey',
         "i PWY-6124: inosine-5'-phosphate biosynthesis II"='darkgrey',
         'h PWY-7197: pyrimidine deoxyribonucleotide phosphorylation'='grey',
         'g PWY-5686: UMP biosynthesis I'='darkgrey',
         'f PWY-7790: UMP biosynthesis II'='grey',
         'e PWY-7791: UMP biosynthesis III'='darkgrey',
         'd PWY-7111: pyruvate fermentation to isobutanol (engineered)'='grey',
         'c PWY-6823: molybdopterin biosynthesis'='darkgrey',
         'b PWY-6350: archaetidylinositol biosynthesis'='grey',
         'a HISTSYN-PWY: L-histidine biosynthesis'='darkgrey')
png(file="./figure_generated/stacked_pwys_by_Msmithii.png",width=600,height=1200, pointsize=50)
ggplot(p111, aes(x = mid, y = value, fill = bugs, group = bugs)) +
   geom_bar(stat = "identity") + 
   scale_fill_manual(values = color)+
   labs(title = expression(atop(plain("MetaCyc pathways"), paste(plain("by "), italic("M. smithii")))), 
            x = "Samples", y = "Relative abundance") +
   theme(plot.title = element_text(color="black", size=48),
         panel.background = element_blank(), 
         panel.grid.major = element_blank(), 
         panel.grid.minor = element_blank(), 
         plot.background = element_blank(),  
         axis.line = element_line(colour = "black"),
         strip.background = element_rect(fill="white"),
         strip.text = element_text(color="black", size=48),
         legend.title = element_blank(),
         legend.text = element_blank(),
         legend.position = "none",
         axis.title = element_text(color="black", size=48),
         axis.text.y = element_text(color="black", size=48),
         axis.text.x = element_blank(),
         axis.line.x = element_line(size = 2, colour = "black"),
         axis.line.y = element_line(size = 2, colour = "black"),
         axis.ticks.y = element_line(size = 2, colour = "black"),
         plot.margin = unit(c(0.1,0.1,0.1,0.1), "cm"),
         axis.ticks.x = element_blank(),
         axis.ticks.length.y = unit(0.3, "cm")
   )
dev.off()

###### the pathway of METHANOGENESIS-PWY #####
tax_rpk_methano <- tax_rpk_species[grepl("METHANOGENESIS-PWY", rownames(tax_rpk_species)),]
tax_rpk_methano <- as.data.frame(t(tax_rpk_methano))
tax_rpk_methano <- tax_rpk_methano[, grep("\\|", colnames(tax_rpk_methano), value = TRUE)]
tax_rpk_methano <- tax_rpk_methano[rowSums(tax_rpk_methano) > 0, ]
df <- as.data.frame(colMeans(tax_rpk_methano))
names(df) <- "Value"
df <- tibble::rownames_to_column(df, "Category")
df <- df %>% mutate(Percentage = Value / sum(Value) * 100)
df$Category <- factor(df$Category, levels = rev(levels(factor(df$Category))))

png(file="./figure_generated/stacked_pwys_of_Methano_single.png",width=400,height=1200, pointsize=50)
ggplot(df, aes(x = factor(1), y = Percentage, fill = Category)) +
   geom_bar(stat = "identity", width = 0.5) +
   scale_y_continuous(labels = scales::percent_format(scale = 1)) +
   labs(title = "METHANOGENESIS-PWY: methanogenesis from H2 and CO2", x = "", y = "Proportion") +
   theme_minimal() +
   theme(plot.title = element_blank(),
         panel.background = element_blank(), 
         panel.grid.major = element_blank(), 
         panel.grid.minor = element_blank(), 
         plot.background = element_blank(),  
         axis.line = element_line(colour = "black"),
         strip.background = element_rect(fill="white"),
         strip.text = element_text(color="black", size=55),
         legend.title = element_blank(),
         legend.text = element_blank(),
         legend.position = "none",
         axis.title = element_text(color="black", size=55),
         axis.text.y = element_text(color="black", size=55),
         axis.text.x = element_blank(),
         axis.line.x = element_line(size = 3, colour = "black"),
         axis.line.y = element_line(size = 3, colour = "black"),
         axis.ticks.y = element_line(size = 3, colour = "black"),
         plot.margin = unit(c(0.1,0.1,0.1,0.1), "cm"),
         axis.ticks.x = element_blank(),
         axis.ticks.length.y = unit(0.3, "cm")
)+
   scale_fill_manual(values = c("METHANOGENESIS-PWY: methanogenesis from H2 and CO2|g__Methanobrevibacter.s__Methanobrevibacter_smithii" = "#1e81b0", 
                                "METHANOGENESIS-PWY: methanogenesis from H2 and CO2|unclassified" = "#e28743"))
dev.off()
