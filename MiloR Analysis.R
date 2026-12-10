rm(list = ls())
gc()

library(miloR)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(patchwork)
library(Seurat)
library(BiocParallel)
library(readxl)
library(ggbeeswarm)

pbmc <- readRDS("pbmc.rds")
pbmc
table(pbmc$seurat_annotations)

pbmc_sce <- as.SingleCellExperiment(pbmc)
pbmc_sce

pbmc_milo <- Milo(pbmc_sce)
pbmc_milo

k=30(NK and T cells: k = 50, Neutrophils: k = 19, Myeloid cells: k = 20)
d=20(NK and T cells: d = 20, Neutrophils: d = 10, Myeloid cells: d = 15)
design = ~batch+age + sex + stage

pbmc_milo <- buildGraph(pbmc_milo, k = k, d = d, reduced.dim = "HARMONY")

set.seed(123)
pbmc_milo <- makeNhoods(pbmc_milo, prop = 0.2, k = k, d=d, refined = TRUE, reduced_dims = "HARMONY", refinement_scheme = "graph")
plotNhoodSizeHist(pbmc_milo)

pbmc_milo <- countCells(pbmc_milo, meta.data = data.frame(colData(pbmc_milo)), samples="sample")
head(nhoodCounts(pbmc_milo))

pbmc_design <- unique(as.data.frame(colData(pbmc_milo))[, c("sample", "stage",'age','sex','batch')])
pbmc_design <- distinct(pbmc_design)
rownames(pbmc_design) <- pbmc_design$sample
pbmc_design
pbmc_design$stage <- factor(pbmc_design$stage, 
                              levels = c("Control", "GBM")) # Control as the Reference Group and GBM as the Comparison Group
design = ~batch+age + sex + stage
da_results <- testNhoods(pbmc_milo, 
                           design = design, 
                           design.df = pbmc_design, 
                           fdr.weighting="graph-overlap", 
                           norm.method="TMM", 
                           reduced.dim = "HARMONY"
  )

pbmc_milo <- buildNhoodGraph(pbmc_milo)
p <- plotNhoodGraphDA(pbmc_milo,da_results,layout = "UMAP",alpha = 0.1)
p

ggplot(da_results, aes(PValue)) + geom_histogram(bins=50)
ggplot(da_results, aes(logFC, -log10(SpatialFDR))) + geom_point() + geom_hline(yintercept = 1)
da_results <- annotateNhoods(pbmc_milo, da_results,  coldata_col = "seurat_annotations")
ggplot(da_results, aes(seurat_annotations_fraction)) + geom_histogram(bins=50)
da_results$celltype <- ifelse(da_results$seurat_annotations < 0.8, "Mixed", da_results$seurat_annotations)
da_results <- da_results[da_results$celltype != "Mixed", ]

my_order <- rev(c('CD4+ T','CD8+ T','Treg','Cycling T','NK','B','plasma','Neutrophils',
                  'Monocytes','Macrophages','pDC','cDC1','cDC2','Mast'))
da_results$celltype <- factor(da_results$seurat_annotations, levels = my_order)
plotDAbeeswarm(da_results, group.by = "celltype", alpha = 0.1)
