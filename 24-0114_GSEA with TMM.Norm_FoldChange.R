

### Set working directory ###
setwd("S:/MSYS-STAMM/TSU22/Data/Sequencing Data/Order 24-0114/Analysis/GSEA")

### Load needed libraries ###
library(tidyverse)
library(dplyr)
library(readxl)

### Load the csv or xlsx files containing expression values for each condition ###

TMMNorm_Counts_xlsx <- read_excel(paste("TSUedit_24-0114_FoldChange_TMM.Norm.CPM.Genes", ".xlsx", sep = ""))


### Install package with molecular signature database from Broad institute (for reference annotated pathways) ###
if (!require("msigdbr", quietly = TRUE))
    install.packages("msigdbr")

library(msigdbr)

Hallmark_msigdb <- msigdbr(species = "Homo sapiens", category = "H")

Hallmark_gsym <- select(Hallmark_msigdb, gs_name, gene_symbol)

Hallmark_gsym_list <- Hallmark_gsym %>%
  select(gs_name, gene_symbol) %>%
  group_by(gs_name) %>% # This groups together all the gene symbols that belong to the same Hallmark
  summarise(all.genes = list(gene_symbol)) %>% 
  deframe()

### Call fgsea package ###
library(fgsea)

### Create Variables ###

GSEA_data <- TMMNorm_Counts_xlsx$'FoldChange_Wt_HuARLT_1_vs_IFNARko_C24_NT'
# GSEA_data <- TMMNorm_Counts_xlsx$'FoldChange_Wt_HuARLT_1_vs_Wt_Ruxolitinib'



names(GSEA_data) <- TMMNorm_Counts_xlsx$SYMBOL 

GSEA_Results <- fgseaSimple(pathways = Hallmark_gsym_list,
              stats = GSEA_data,
              nperm = 1000,
              scoreType = "std")



### barplots ###

png(paste("Rel_FoldChange_Wt_HuARLT_1_vs_IFNARko_C24_NT (Threshold p=0.05)", ".png", sep = ""), height = 500, width = 800)
GSEA_Results %>%
  filter(padj <= 0.05) %>%
  mutate(pathway = gsub("HALLMARK_", "", pathway),
         pathway = gsub("_", " ", pathway)) %>%
  ggplot(aes(x = reorder(pathway, NES),
             y = NES)) +
  geom_col() +
  theme_classic() +
  coord_flip() +
  labs(y = "Normalized enrichment score (NES)",
       x = "Gene Set",
       title = "Hallmark GSEA of HuARLT-1 vs HuARLT-1-IFNARko (Threshold p=0.05)")
dev.off()

# png(paste("FoldChange_Wt_HuARLT_1_vs_Wt-HuARLT-1+Ruxolitinib (Threshold p=0.05)", ".png", sep = ""), height = 500, width = 800)
# GSEA_Results %>%
#   filter(padj <= 0.05) %>%
#   mutate(pathway = gsub("HALLMARK_", "", pathway),
#          pathway = gsub("_", " ", pathway)) %>%
#   ggplot(aes(x = reorder(pathway, NES),
#              y = NES)) +
#   geom_col() +
#   theme_classic() +
#   coord_flip() +
#   labs(y = "Normalized enrichment score (NES)",
#        x = "Gene Set",
#        title = "Hallmark GSEA of HuARLT-1 vs HuARLT-1+Ruxolitinib (Threshold p=0.05)")
# dev.off()

# png(paste("FoldChange_Wt_HuARLT_1_vs_IFNARko_C24_NT (All Pathways)", ".png", sep = ""), height = 500, width = 800)
# GSEA_Results %>%
#   #  filter(padj <= 0.05) %>%
#   mutate(pathway = gsub("HALLMARK_", "", pathway),
#          pathway = gsub("_", " ", pathway)) %>%
#   ggplot(aes(x = reorder(pathway, NES),
#              y = NES)) +
#   geom_col() +
#   theme_classic() +
#   coord_flip() +
#   labs(y = "Normalized enrichment score (NES)",
#        x = "Gene Set",
#        title = "Hallmark GSEA of Wt-HuARLT-1 vs HuARLT-1-IFNARko (No Threshold)")
# dev.off()

png(paste("FoldChange_Wt_HuARLT_1_vs_Wt-HuARLT-1+Ruxolitinib (All Pathways)", ".png", sep = ""), height = 500, width = 800)
GSEA_Results %>%
  #  filter(padj <= 0.05) %>%
  mutate(pathway = gsub("HALLMARK_", "", pathway),
         pathway = gsub("_", " ", pathway)) %>%
  ggplot(aes(x = reorder(pathway, NES),
             y = NES)) +
  geom_col() +
  theme_classic() +
  coord_flip() +
  labs(y = "Normalized enrichment score (NES)",
       x = "Gene Set",
       title = "Hallmark GSEA of HuARLT-1 vs HuARLT-1+Ruxolitinib (No Threshold)")
dev.off()


####

