library(ggplot2)
library(ggrepel)
library(Seurat)
library(pheatmap)
library(tidyr)
library(dplyr)
library(rstatix)
library(readxl)
library(ggpubr)

rm(list = ls())
gc()
set.seed(123)

pbmc<-readRDS('pbmc.rds')
pbmc

#=================Heatmap of Pathway Scores========================
lines <- readLines("data/KEGG_WNT_SIGNALING_PATHWAY.v2026.1.Hs.gmt")
parts <- strsplit(lines, "\t")[[1]]
genes <- parts[-c(1, 2)]
head(genes)
reg_genes <- intersect(genes, rownames(pbmc))
length(reg_genes)

# Score Calculation
pbmc <- AddModuleScore(pbmc, 
                       features = list(reg_genes), 
                       ctrl = 100, 
                       name = "moudle")

grep("moudle", colnames(pbmc@meta.data), value = TRUE)

my_order <- c('CD4+ T','CD8+ T','Treg','Cycling T','NK','B','plasma','Neutrophils',
              'Monocytes','Macrophages','pDC','cDC1','cDC2','Mast')


data_full <- pbmc@meta.data[, c("moudle1", "seurat_annotations")]
grouped_data <- data_full %>%
  group_by(seurat_annotations) %>%
  summarise(moudle1 = mean(moudle1, na.rm = TRUE), .groups = "drop")
  grouped_data
sort_data <- as.data.frame(grouped_data[order(grouped_data$seurat_annotations), ])
rownames(sort_data) <- sort_data$seurat_annotations
mat <- t(as.matrix(sort_data[, "moudle1", drop = FALSE]))

mat_ordered <- mat[, my_order, drop = FALSE]
pheatmap(mat_ordered,
         color = colorRampPalette(c("#78BBE2", "white", "#DEA1A5"))(100),
         breaks = seq(-0.15, 0.15, length.out = 100),
         scale = "row",
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "moudle1 Score",
         display_numbers = round(mat_ordered, 3),
         cellwidth = 25,
         cellheight = 25,
         width = 12,
         height = 3
)

overall_mean <- mean(data_full$moudle1, na.rm = TRUE)
overall_mean
p_val <- data_full %>%
  group_by(seurat_annotations) %>%
  summarise(
    mean_score = mean(moudle1),
    p = t.test(moudle1,mu = overall_mean,
               alternative = "two.sided")$p.value,
    .groups = "drop") %>%
  adjust_pvalue(p.col = "p",method = "BH") %>%
  add_significance(p.col = "p.adj",
                   cutpoints = c(0, 0.001, 0.01, 0.05, Inf),
                   symbols = c("***", "**", "*", ""))
p_val[, c("seurat_annotations","mean_score","p","p.adj","p.adj.signif")]

grouped_data <- data_full %>%
  group_by(seurat_annotations) %>%
  summarise(
    moudle1 = mean(moudle1, na.rm = TRUE),
    .groups = "drop"
  )
sort_data <- as.data.frame( grouped_data[order(grouped_data$seurat_annotations), ])
rownames(sort_data) <- sort_data$seurat_annotations
mat <- t(as.matrix(sort_data[, "moudle1", drop = FALSE]))
stars <- p_val$p.adj.signif
names(stars) <- p_val$seurat_annotations
stars <- stars[colnames(mat)]
stars_mat <- matrix(
  stars,
  nrow = 1,
  dimnames = list("moudle1", names(stars))
)

mat_ordered <- mat[, my_order, drop = FALSE]
stars_ordered <- stars_mat[, my_order, drop = FALSE]

pheatmap(
  mat_ordered,
  color = colorRampPalette(
    c("#78BBE2", "white", "#DEA1A5")
  )(100),
  breaks = seq(-0.15, 0.15, length.out = 101),
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Wnt signaling pathway",
  display_numbers = stars_ordered,
  fontsize_number = 15,
  number_color = "black",
  cellwidth = 25,
  cellheight = 25,
  width = 10,
  height = 3,
  filename = "/Wnt_(VS pbmc).pdf"
)
dev.off()

data <- pbmc@meta.data[, c("moudle1", "seurat_annotations", "stage")]
grouped_data <- data %>%
  group_by(seurat_annotations, stage) %>%
  summarise(moudle1 = mean(moudle1), .groups = "drop")

wide_data <- grouped_data %>%
  pivot_wider(names_from = stage, values_from = moudle1) %>%
  as.data.frame()
rownames(wide_data) <- wide_data$seurat_annotations
mat <- as.matrix(wide_data[, c("Control", "GBM")])
mat_ordered <- mat[my_order, ]

pheatmap(
  t(mat_ordered),
  color = colorRampPalette(c("#78BBE2", "white", "#DEA1A5"))(100),
  scale = "none",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "moudle1 Score",
  display_numbers = round(t(mat_ordered), 3),
  cellwidth = 25,
  cellheight = 30,
  width = 12,
  height = 4
)

p_val <- data %>%
  group_by(seurat_annotations) %>%
  summarise(
    diff = mean(moudle1[stage == "GBM"]) -
      mean(moudle1[stage == "Control"]),
    p = t.test(
      moudle1[stage == "GBM"],
      moudle1[stage == "Control"]
    )$p.value,
    .groups = "drop"
  )

p_val$p.adj <- p.adjust(p_val$p, method = "BH")
p_val$p.adj.signif <- ifelse(
  p_val$p.adj < 0.001, "***",
  ifelse(p_val$p.adj < 0.01, "**",
         ifelse(p_val$p.adj < 0.05, "*", ""))
)
diff_vec <- p_val$diff
names(diff_vec) <- p_val$seurat_annotations
diff_vec <- diff_vec[my_order]
mat_diff <- matrix( diff_vec,nrow = 1,dimnames = list("GBM - Control", my_order))
stars <- p_val$p.adj.signif
names(stars) <- p_val$seurat_annotations
stars <- stars[my_order]
stars_mat <- matrix(stars,nrow = 1,dimnames = list("GBM - Control", my_order))

pheatmap(
  mat_diff,
  color = colorRampPalette(c("#78BBE2", "white", "#DEA1A5"))(100),
  scale = "none",
  breaks = seq(-0.002, 0.002, length.out = 101),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Wnt signaling pathway",
  display_numbers = stars_mat,
  fontsize_number = 15,
  number_color = "black",
  cellwidth = 25,
  cellheight = 25,
  width = 10,
  height = 3,
  filename = "Wnt_(VS control).pdf"
)
dev.off()

#=========Pathway Scoring Across Cell Subtypes==============
sub <- subset(pbmc, subset = celltype_L2 == "SPP1+ Macrophages")
sub$celltype_L2 <- droplevels(sub$celltype_L2)

#Load Gene Sets
gmt_dir <- "Gene Sets"
files <- list.files( gmt_dir, pattern = "\\.gmt$", full.names = TRUE)
read_gmt <- function(f) {
  lines <- readLines(f, warn = FALSE)
  parts <- strsplit(
    lines[1],
    "\t",
    fixed = TRUE
  )[[1]]
  genes <- parts[-c(1, 2)]
  genes <- unique(trimws(genes))
  genes <- genes[nzchar(genes)]
  genes
}

gene_sets <- lapply(files, read_gmt)
names(gene_sets) <- tools::file_path_sans_ext( basename(files))
sapply(gene_sets, length)

#每个基因集分别进行评分
score_mapping <- data.frame(
  gene_set = names(gene_sets),
  score_col = NA_character_,
  n_original = lengths(gene_sets),
  n_matched = NA_integer_
)
for (i in seq_along(gene_sets)) {
  genes <- gene_sets[[i]]
  reg_genes <- intersect(genes, rownames(sub))
  score_mapping$n_matched[i] <- length(reg_genes)
  if (length(reg_genes) == 0L) {warning("No genes matched; skipping: ", names(gene_sets)[i]) next }
  gs_short <- gsub("\\.v[0-9].*$", "", names(gene_sets)[i])
  gs_short <- gsub("^GOBP_", "", gs_short)
  score_col <- paste0("Score_", gs_short)
  if (score_col %in% colnames(sub@meta.data)) {stop("The score column already exists; please check: ", score_col)}
  sub <- AddModuleScore(
    object = sub,
    features = list(reg_genes),
    ctrl = 100,
    name = "tmpScore",
    seed = 123
  )
  sub@meta.data[[score_col]] <- sub@meta.data$tmpScore1
  sub@meta.data$tmpScore1 <- NULL
  score_mapping$score_col[i] <- score_col
}

print(score_mapping)
score_cols <- na.omit(score_mapping$score_col)
head(sub@meta.data[, score_cols, drop = FALSE])
summary(sub@meta.data[, score_cols, drop = FALSE])

# Extract Information
df_score <- sub@meta.data %>%
  select(stage, sample, all_of(score_cols)) %>%
  pivot_longer(
    cols = all_of(score_cols),
    names_to = "gene_set",
    values_to = "score"
  ) %>%
  filter(
    !is.na(stage),
    !is.na(score)
  )
table(sub@meta.data$stage, useNA = "ifany")

stat_res <- df_score %>%
  group_by(gene_set) %>%
  wilcox_test(
    score ~ stage,
    exact = FALSE
  ) %>%
  add_significance("p")
print(stat_res)

out_dir <- "Pathway Score"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

df_long <- sub@meta.data %>%
  select(stage, all_of(score_cols)) %>%
  pivot_longer(
    cols = all_of(score_cols),
    names_to = "gene_set",
    values_to = "score"
  )

for (gs in unique(df_long$gene_set)) {
  df_sub <- df_long %>% filter(gene_set == gs)
  stat_sub <- stat_res %>% filter(gene_set == gs)
  p <- ggplot(df_sub, aes(stage, score, fill = stage)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6) +
    annotate("text", x = 1.5, y = max(df_sub$score, na.rm = TRUE) * 1.1,label = stat_sub$p.signif[1],size = 4) +
    labs(x = NULL, y = "Module score", title = gs) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none"
    )
  
  ggsave(file.path(out_dir, paste0(gs, ".pdf")), p, width = 4, height = 4 )
}