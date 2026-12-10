library(Seurat)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(dplyr)
library(tidyr)

rm(list = ls())
gc()
set.seed(123)

pbmc<-readRDS('data/pbmc.rds')
pbmc

data <- pbmc@meta.data %>%
  transmute(
    sample = as.character(sample),
    stage = factor(as.character(stage),
                   levels = c("Control", "GBM")),
    celltype = as.character(seurat_annotations)
)
all_celltypes <- unique(data$celltype)

# Calculate Cell Proportions for Each Patient
sce_cell <- data %>%
  count(sample, stage, celltype, name = "n") %>%
  group_by(sample, stage) %>%
  complete(celltype = all_celltypes, fill = list(n = 0)) %>%
  mutate(percentage = n / sum(n) * 100) %>%
  ungroup()

# Compare Cell Proportions Between the Two Groups
prop_test <- sce_cell %>%
  group_by(celltype) %>%
  summarise(
    Control = mean(percentage[stage == "Control"]),
    GBM = mean(percentage[stage == "GBM"]),
    diff = GBM - Control,
    p = wilcox.test(
      percentage[stage == "Control"],
      percentage[stage == "GBM"],
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

# Multiple Testing Correction
prop_test$p.adj <- p.adjust(prop_test$p, method = "BH")
prop_test$signif <- ifelse(
  prop_test$p.adj < 0.001, "***",
  ifelse(prop_test$p.adj < 0.01, "**",
         ifelse(prop_test$p.adj < 0.05, "*", "ns"))
)
prop_test

# Set Cell Type Order
my_order <- c('CD4+ T','CD8+ T','Treg','Cycling T','NK','B','plasma','Neutrophils',
              'Monocytes','Macrophages','pDC','cDC1','cDC2','Mast')

y_pos <- sce_cell %>%
  group_by(celltype) %>%
  summarise(y = max(percentage) * 1.15 + 0.5, .groups = "drop") # Set the Position of Significance Annotations

stat_data <- prop_test %>%
  left_join(y_pos, by = "celltype") %>%
  mutate(
    group1 = "Control",
    group2 = "GBM",
    p.adj.signif = signif
  )# Prepare Significance Data

# Data Visualization
p <- ggplot(
  sce_cell,
  aes(x = celltype, y = percentage, fill = stage)) +
  geom_boxplot(
    position = position_dodge(0.8),
    width = 0.65,
    alpha = 0.4,
    outlier.shape = NA,
    color = "grey35" ) +
  geom_point(
    aes(color = stage),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.8
    ),
    size = 1.8,
    alpha = 0.8
  ) +
  stat_pvalue_manual(
    stat_data,
    label = "p.adj.signif",
    xmin = "group1",
    xmax = "group2",
    y.position = "y",
    x = "celltype",
    tip.length = 0.01,
    hide.ns = FALSE,
    size = 4
  ) +
  scale_fill_manual(
    values = c("Control" = "#4DBBD5", "GBM" = "#E64B35")) +
  scale_color_manual(
    values = c("Control" = "#4DBBD5", "GBM" = "#E64B35")) +
  scale_x_discrete(limits = my_order) +
  labs(
    x = NULL,
    y = "Cell proportion (%)",
    title = "Cell type proportion"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = element_text(color = "black"),
    legend.title = element_blank(),
    legend.position = "top"
  )
p