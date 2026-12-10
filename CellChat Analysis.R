rm(list = ls())
gc()

library(Seurat)
library(ggpubr)
library(dplyr)
library(patchwork)
library(ggplot2)
library(CellChat)
library(ggalluvial)
library(ComplexHeatmap)
library(grid)

packageVersion("CellChat")
packageVersion("Seurat")

set.seed(123)

pbmc <- readRDS("C:/Users/xiehongrui/Desktop/二级聚类/data/pbmc.rds")
pbmc

#===========================Control==================================================
Control.object = subset(pbmc,stage == "Control")
Control.object$stage <- droplevels(Control.object$stage)
Control.object$samples <- as.factor(Control.object$sample)

Control.cellchat <- createCellChat(object = Control.object, 
                                   group.by = "celltype_L2", 
                                   assay = "rawRNA")# CellChat Object Construction

my_order <- c(
  "CD4_Tcm-GPR183","CD4_Tem-CCR7neg","CD4_Th17-RORC","CD4_Treg-FOXP3","CD8_Tcm-GPR183","CD8_Trm-ITGAE",        
  'CD8_CTL-GZMK', "CD8_Tex-HAVCR2","NKT-NCR1","Cycling T", "NK_bright-CD160" ,"NK_bright-XCL1",
  "Plasma_B-MZB1" ,"B-MS4A1",  "Neutrophils-IFIT1" , "Neutrophils-HLA-DRA", "Neutrophils-S100A12",
  "Neutrophils-CXCL8", "FCN1+ Monocytes","APOC1+ Macrophages", "CD163+ Macrophages", 
  "SPP1+ Macrophages", "BATF3+ cDC1" , "ETV3+ cDC1" ,"CD1C+ cDC2" ,'LILRA4+ pDC',"CPA3+ Mast" 
)

Control.cellchat <- setIdent(Control.cellchat, ident.use = "celltype_L2")
Control.cellchat@idents <- factor(Control.cellchat@idents, levels = my_order)
levels(Control.cellchat@idents)
table(Control.cellchat@idents)

CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
dplyr::glimpse(CellChatDB$interaction)

CellChatDB.use <- subsetDB(CellChatDB,search = c("Secreted Signaling", "Cell-Cell Contact"))
Control.cellchat@DB <- CellChatDB.use

# Active Ligand-Receptor Pair Identification
Control.cellchat <- subsetData(Control.cellchat)
future::plan("multisession", workers = 1)
Control.cellchat <- identifyOverExpressedGenes(Control.cellchat)
Control.cellchat <- identifyOverExpressedInteractions(Control.cellchat)

Control.cellchat <- computeCommunProb(Control.cellchat, type = "triMean") # Communication Probability Calculation
Control.cellchat <- filterCommunication(Control.cellchat, min.cells = 10) # Filter Ligand-Receptor Pairs with Insufficient Cell Counts
Control.cellchat <- computeCommunProbPathway(Control.cellchat) # Aggregate Ligand-Receptor Communication Probabilities at Pathway Level
Control.cellchat <- aggregateNet(Control.cellchat) # Aggregate Overall Communication Strength Between Cell Types
Control.cellchat <- netAnalysis_computeCentrality(Control.cellchat, slot.name = "netP") # Calculate Signaling Pathway Network Centrality
saveRDS(Control.cellchat,'Control.cellchat.rds')

#=============================GBM=========================
GBM.object = subset(pbmc,stage == "GBM")
GBM.object$stage <- droplevels(GBM.object$stage)
GBM.object$samples <- as.factor(GBM.object$sample)

GBM.cellchat <- createCellChat(object = GBM.object, 
                               group.by = "celltype_L2", 
                               assay = "rawRNA") # CellChat Object Construction

my_order <- c(
  "CD4_Tcm-GPR183","CD4_Tem-CCR7neg","CD4_Th17-RORC","CD4_Treg-FOXP3","CD8_Tcm-GPR183","CD8_Trm-ITGAE",        
  'CD8_CTL-GZMK', "CD8_Tex-HAVCR2","NKT-NCR1","Cycling T", "NK_bright-CD160" ,"NK_bright-XCL1",
  "Plasma_B-MZB1" ,"B-MS4A1",  "Neutrophils-IFIT1" , "Neutrophils-HLA-DRA", "Neutrophils-S100A12",
  "Neutrophils-CXCL8", "FCN1+ Monocytes","APOC1+ Macrophages", "CD163+ Macrophages", 
  "SPP1+ Macrophages", "BATF3+ cDC1" , "ETV3+ cDC1" ,"CD1C+ cDC2" ,'LILRA4+ pDC',"CPA3+ Mast" 
)

GBM.cellchat <- setIdent(GBM.cellchat, ident.use = "celltype_L2")
GBM.cellchat@idents <- factor(GBM.cellchat@idents, levels = my_order)
levels(GBM.cellchat@idents)
table(GBM.cellchat@idents)

CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
dplyr::glimpse(CellChatDB$interaction)

CellChatDB.use <- subsetDB(CellChatDB,search = c("Secreted Signaling", "Cell-Cell Contact"))
GBM.cellchat@DB <- CellChatDB.use

# Active Ligand-Receptor Pair Identification
GBM.cellchat <- subsetData(GBM.cellchat)
future::plan("multisession", workers = 1)
GBM.cellchat <- identifyOverExpressedGenes(GBM.cellchat)
GBM.cellchat <- identifyOverExpressedInteractions(GBM.cellchat)

GBM.cellchat <- computeCommunProb(GBM.cellchat, type = "triMean") # Communication Probability Calculation
GBM.cellchat <- filterCommunication(GBM.cellchat, min.cells = 10) # Filter Ligand-Receptor Pairs with Insufficient Cell Counts
GBM.cellchat <- computeCommunProbPathway(GBM.cellchat) # Aggregate Ligand-Receptor Communication Probabilities at Pathway Level
GBM.cellchat <- aggregateNet(GBM.cellchat) # Aggregate Overall Communication Strength Between Cell Types
GBM.cellchat <- netAnalysis_computeCentrality(GBM.cellchat, slot.name = "netP") # Calculate Signaling Pathway Network Centrality
saveRDS(GBM.cellchat,'C:/Users/xiehongrui/Desktop/cellchat/GBM.cellchat.rds')

#=============================Comparative CellChat Analysis============
Control.cellchat <- readRDS('Control.cellchat.rds')
GBM.cellchat <- readRDS('GBM.cellchat.rds')

# Data Integration
object.list <- list(Control = Control.cellchat, GBM = GBM.cellchat)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
saveRDS(cellchat, "cellchat_merged.rds")

gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
pdf("comparison_interactions.pdf", width = 12, height = 6)
gg1 + gg2
dev.off()

gg1 <- netVisual_heatmap(cellchat)
gg2 <- netVisual_heatmap(cellchat, measure = "weight")
pdf("comparison_heatmap_count.pdf", width = 19, height = 9)
gg1 + gg2
dev.off()

#Compare Overall Information Flow Across Signaling Pathways or Ligand-Receptor Pairs
pdf("rankNet_comparison.pdf", width = 8, height = 10)
rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = TRUE, do.stat = TRUE)
dev.off()

#Signaling Sender-Receiver Scatter Plot
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}
pdf("signaling_role_scatter.pdf", width = 12, height = 6)
patchwork::wrap_plots(plots = gg)
dev.off()


i = 1
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, 
                                        title = names(object.list)[i], width = 10, height = 16)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing", signaling = pathway.union, 
                                        title = names(object.list)[i+1], width = 10, height = 16)
pdf("signaling_role_outgoing.pdf", width = 15, height = 15)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", signaling = pathway.union, 
                                        title = names(object.list)[i], width = 10, height = 16, 
                                        color.heatmap = "GnBu")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming", signaling = pathway.union, 
                                        title = names(object.list)[i+1], width = 10, height = 15, 
                                        color.heatmap = "GnBu")
pdf("signaling_role_incoming.pdf", width = 15, height = 15)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

# Ligand-Receptor Pairs Between Cell Types
levels(cellchat@idents$joint)
names_vec <- levels(cellchat@idents$joint)
for (i in seq_along(names_vec)) {
  p <- netVisual_bubble(
    cellchat,
    sources.use = i,
    targets.use = seq_along(names_vec),
    comparison = c(1, 2),
    angle.x = 45
  )
  ggsave(filename = paste0(names_vec[i], ".pdf"), p, width = 15, height = 15)
}

# Ligand-Receptor Interactions Between Different Cell Types and a Target Cell Type
levels(cellchat@idents$joint)
names <- levels(cellchat@idents$joint)
for (i in 1:27) {
  tryCatch({
    netVisual_bubble(cellchat, sources.use = 1:27, targets.use = i, 
                     comparison = c(1, 2), angle.x = 45)
    ggsave(paste0(, names[i], ".pdf"), 
           width = 15, height = 15)
  }, error = function(e) {
    cat("Error in", names[i], ":", e$message, "\n")
  })
}

# Differential Ligand-Receptor Interactions Across Cell Types
out_dir <- "Differential Ligand-Receptor Pairs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
names_vec <- levels(cellchat@idents$Control)
for (i in seq_along(names_vec)) {
  ct <- names_vec[i]
  cat(sprintf("[%d/%d] %s\n", i, length(names_vec), ct))
  gg1 <- netVisual_bubble(
    cellchat,
    sources.use = ct,
    targets.use = NULL,
    comparison = c(1, 2),
    max.dataset = 2,
    title.name = paste0("Increased signaling in GBM\n(from ", ct, ")"),
    angle.x = 45,
    remove.isolate = TRUE
  )
  gg2 <- netVisual_bubble(
    cellchat,
    sources.use = ct,
    targets.use = NULL,
    comparison = c(1, 2),
    max.dataset = 1,
    title.name = paste0("Decreased signaling in GBM\n(from ", ct, ")"),
    angle.x = 45,
    remove.isolate = TRUE
  )
  p <- gg1 + gg2
  fname <- paste0( sprintf("%02d_", i), gsub("[^A-Za-z0-9]", "_", ct), ".pdf" )
  ggsave(filename = file.path(out_dir, fname), p, width = 20, height = 15, limitsize = FALSE)
}
