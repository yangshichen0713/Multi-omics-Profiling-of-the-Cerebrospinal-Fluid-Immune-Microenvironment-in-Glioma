library(hdWGCNA)
library(WGCNA)
library(Seurat)
library(ggrepel)
library(SeuratObject)
library(tidyverse)
library(patchwork)
library(UCell)
library(pheatmap)

rm(list = ls())
gc()
set.seed(123)

pbmc<-readRDS('data/Myeloid.rds')
pbmc

pbmc <- subset(pbmc, subset = celltype_L2 == "SPP1+ Macrophages") #Cell Selection
pbmc$celltype_L2 <- droplevels(pbmc$celltype_L2)
table(pbmc$celltype_L2)
table(pbmc$celltype_L2, pbmc$sample)
table(pbmc$stage, pbmc$sample)

pbmc <-SetupForWGCNA(pbmc, gene_select = "fraction", fraction = 0.05,  wgcna_name = "Myeloid") # Gene Selection
str(pbmc@misc[["Myeloid"]])

pbmc <- MetacellsByGroups(pbmc, 
                          group.by = c("celltype_L2", "stage",'sample'), 
                          k = 25, 
                          min_cells = 70,          # Neutrophils: k = 20, min_cells = 60
                          max_shared = 10,
                          reduction = "harmony",
                          ident.group = "stage",     
                          assay = "rawRNA",
                          slot = "counts") # Metacell Construction

pbmc <- NormalizeMetacells(pbmc) # Normalization
pbmc <- SetDatExpr(pbmc, 
                   group_name = "SPP1+ Macrophages",
                   assay = 'rawRNA', # using RNA assay
                   slot = 'data', # using normalized data
                   use_metacells = TRUE
) # Data Preparation

# Soft-Thresholding Power Selection
pbmc <- TestSoftPowers(pbmc, networkType = "signed")
plot_list <- PlotSoftPowers(pbmc)
wrap_plots(plot_list, ncol = 2)
ggsave("combined_plots.pdf", wrap_plots(plot_list, ncol = 2), width = 10, height = 10)

pbmc <- ConstructNetwork(pbmc,
                         setDatExpr=FALSE, 
                         tom_name  = "SPP1+ Macrophages",
                         networkType = 'signed',
                         soft_power = 6, # Neutrophils: soft_power = 5
                         overwrite_tom = TRUE ) # Co-expression Network Construction
PlotDendrogram(pbmc, main = "SPP1+ Macrophages hdWGCNA Dendrogram")
pdf("SPP1+ Macrophages_Dendrogram.pdf", width = 8, height = 6)
PlotDendrogram(pbmc, main = "SPP1+ Macrophages hdWGCNA Dendrogram")
dev.off()

modules <- GetModules(pbmc)
table(modules$module)
pbmc <- ModuleEigengenes(pbmc, group.by.vars="sample")

pbmc <- ModuleConnectivity(pbmc, group.by="celltype_L2", group_name = "SPP1+ Macrophages") # Calculate Intramodular Connectivity (Module Connectivity, kME)
pbmc <- ResetModuleNames(pbmc, new_name="M")
PlotKMEs(pbmc,ncol=5)
ggsave("SPP1+ Macrophages_KME.pdf", width = 12, height = 10)

MEs <- GetMEs(pbmc, harmonized = TRUE)
modules <- GetModules(pbmc)
mods <- levels(modules$module) 
mods <- mods[mods != 'grey']

pbmc@meta.data <- cbind(pbmc@meta.data, MEs)
modules_df <- GetModules(pbmc)
mod_names <- setdiff(unique(modules_df$module), "grey")

all_genes <- data.frame()
for (mod in mod_names) {
  kME_col <- paste0("kME_", mod)
  mod_genes <- modules_df[modules_df$module == mod, ]
  mod_genes_sorted <- mod_genes[order(mod_genes[[kME_col]], decreasing = TRUE), ]
  all_genes <- rbind(all_genes, data.frame(
    Module = mod,
    Rank = 1:nrow(mod_genes_sorted),
    Gene = mod_genes_sorted$gene_name,
    kME = round(mod_genes_sorted[[kME_col]], 5)
  ))
}
table(all_genes$Module)
write.csv(all_genes, "SPP1+ Macrophages_module_genes.csv", row.names = FALSE)

saveRDS(pbmc,'C:/Users/xiehongrui/Desktop/SPP1巨噬细胞/hdWGCNA/hd_SPP1+ Macrophages.rds')

# Differential Module Eigengene (DME) Analysis
group1 <- pbmc@meta.data %>% 
  subset(celltype_L2 == 'SPP1+ Macrophages' & stage == 'GBM') %>% 
  rownames
group2 <- pbmc@meta.data %>% 
  subset(celltype_L2 == 'SPP1+ Macrophages' & stage == 'Control') %>% 
  rownames

head(group1)
head(group2)

DMEs <- FindDMEs(
  pbmc,
  barcodes1 = group1,
  barcodes2 = group2,
  test.use = 'wilcox',
  wgcna_name = 'Myeloid'
)
head(DMEs)

p<-PlotDMEsLollipop(
  pbmc, 
  DMEs, 
  wgcna_name='Myeloid', 
  pvalue = "p_val_adj"
)
p
ggsave("SPP1+_Macrophages_DMEs_lollipop.pdf", p, width = 8, height = 8)

# Module–Trait Association Analysis
pbmc$stage <- factor(pbmc$stage, levels = c("Control", "GBM")) # Set Factor Levels
seurat_obj <- ModuleTraitCorrelation(
  pbmc,
  features = "hMEs",
  traits = 'stage',      # List of Associated Traits
  group.by = 'celltype_L2'    # Perform Calculations Separately for Each Cell Type
) # Calculate Correlations
mt_cor <- GetModuleTraitCorrelation(seurat_obj)
names(mt_cor)
cor_mat <- as.matrix(t(mt_cor$cor[["SPP1+ Macrophages"]]))
cor_mat
result <- data.frame(
  Module = names(mt_cor$cor[["SPP1+ Macrophages"]]),
  Correlation = as.numeric(mt_cor$cor[["SPP1+ Macrophages"]]),
  P_value = as.numeric(mt_cor$pval[["SPP1+ Macrophages"]]),
  FDR = as.numeric(mt_cor$fdr[["SPP1+ Macrophages"]][1, ])
)
result$Significance <- ifelse(result$FDR < 0.001, "***",
                              ifelse(result$FDR < 0.01, "**",
                                     ifelse(result$FDR < 0.05, "*", "")))

cor_mat <- as.matrix(t(result$Correlation)) # Extract the Correlation Matrix
colnames(cor_mat) <- result$Module
rownames(cor_mat) <- "SPP1+ Macrophages"
stars_mat <- matrix(result$Significance, nrow = 1, dimnames = list("stage", result$Module))

pheatmap(cor_mat,
         color = colorRampPalette(c("#78BBE2", "white", "#DEA1A5"))(100),
         scale = "none",
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Module-Disease Correlation",
         display_numbers = stars_mat,
         number_color = "black",
         fontsize_number = 12,
         cellwidth = 25,
         cellheight = 25,
         breaks = seq(-0.25, 0.25, length.out = 101),
         fontsize = 8,
         filename = "hd_SPP1+ Macrophages_module_disease.pdf",width = 12, height = 3
         )
dev.off()
write.csv(cor_mat, "hd_SPP1+ Macrophages_module_disease.csv")






