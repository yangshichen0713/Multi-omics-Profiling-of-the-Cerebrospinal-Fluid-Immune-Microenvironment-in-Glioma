library(ggplot2)
library(ggrepel)
library(dplyr)
library(readxl)
library(Seurat)

rm(list = ls())
gc()

set.seed(123)

pbmc <- readRDS("data/pbmc.rds")
pbmc

deg <- FindMarkers(pbmc, ident.1 = "GBM", ident.2 = "Control",group.by = 'stage',recorrect_umi = TRUE,logfc.threshold = 0 ,min.pct = 0.1)
sign_deg <- subset(deg, p_val_adj < 0.05 & abs(avg_log2FC) > 0.32)
deg$gene <- rownames(deg)
deg$change <- ifelse(deg$p_val_adj < 0.05 & abs(deg$avg_log2FC) > 0.32, ifelse(deg$avg_log2FC > 0.32, "Up", "Down"), "Stable")
write.csv(deg, "pbmc_DEGs.csv")


#各细胞类型差异基因分析
deg_list <- list()
for (ct in unique(pbmc$celltype_L2)) {
  sub <- subset(pbmc, subset = celltype_L2 == ct)
  sub$celltype_L2 <- droplevels(sub$celltype_L2)
  deg <- FindMarkers(sub, ident.1 = "GBM", ident.2 = "Control", group.by = "stage", logfc.threshold = 0, min.pct = 0.1)
  deg$gene <- rownames(deg)
  deg$change <- ifelse(deg$p_val_adj < 0.05 & abs(deg$avg_log2FC) > 0.32, ifelse(deg$avg_log2FC > 0.32, "Up", "Down"), "Stable")
  deg_list[[ct]] <- deg
  write.csv(deg, paste0( ct, "_DEGs.csv"))
}

