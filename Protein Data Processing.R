rm(list = ls())

library(readxl)
library(writexl)
library(ggplot2)
library(ggrepel)
library(dplyr)

raw_data <- read_xlsx("1Proteome_raw_Data.xlsx")
raw_data_df <- as.data.frame(raw_data)
feature_cols <- 3:ncol(raw_data_df)

# Calculate Missingness Across Samples and Filter Proteins (Remove Proteins with >60% Missing Values)
all_protein_names <- names(raw_data_df)[feature_cols]
all_lods <- as.numeric(raw_data_df[14, feature_cols])
names(all_lods) <- all_protein_names
raw_sample_mat <- as.matrix(raw_data_df[1:13, feature_cols])
mode(raw_sample_mat) <- "numeric"

calc_missing_freq <- sapply(seq_along(all_protein_names), function(i) {
  lod <- all_lods[i]
  vec <- raw_sample_mat[, i]
  is_missing <- is.na(vec) | vec < lod
  return(mean(is_missing) * 100)
})

valid_protein_cols <- all_protein_names[calc_missing_freq <= 60]
protein_cols <- valid_protein_cols
lod_values <- all_lods[valid_protein_cols]
expr_mat <- raw_sample_mat[, valid_protein_cols]
sample_info <- raw_data_df[1:13, 1:2]

# Median Centering
expr_valid_only <- expr_mat
for (col_name in protein_cols) {
  current_lod <- lod_values[col_name]
  is_invalid <- expr_mat[, col_name] < current_lod | is.na(expr_mat[, col_name])
  expr_valid_only[is_invalid, col_name] <- NA
}
sample_medians <- apply(expr_valid_only, 1, median, na.rm = TRUE)
expr_centered_mat <- sweep(expr_mat, 1, sample_medians, FUN = "-")

# Missing Value Imputation
expr_clean_mat <- expr_centered_mat 
for (col_name in protein_cols) {
  current_lod <- lod_values[col_name]
  raw_vector  <- expr_mat[, col_name]
  centered_vector <- expr_centered_mat[, col_name]
  is_below_lod <- raw_vector < current_lod | is.na(raw_vector)
  valid_above_lod <- centered_vector[!is_below_lod]
  if (length(valid_above_lod) > 0) {
    impute_value <- min(valid_above_lod) - 1
  } else {
    impute_value <- min(centered_vector, na.rm = TRUE) - 1
  }
  expr_clean_mat[is_below_lod, col_name] <- impute_value
}
clean_data <- cbind(sample_info, as.data.frame(expr_clean_mat))
write_xlsx(clean_data, "2Proteome_Cleaned_Data.xlsx")

# 4. Differential Protein Analysis (GBM vs. Control)
ttest_results <- data.frame()
for (proto in protein_cols) {
  control_values <- clean_data[clean_data$Group == "Control", proto]
  gbm_values     <- clean_data[clean_data$Group == "GBM", proto]
  control_values_num <- as.numeric(control_values)
  control_values_num <- control_values_num[!is.na(control_values_num)]
  gbm_values_num     <- as.numeric(gbm_values)
  gbm_values_num     <- gbm_values_num[!is.na(gbm_values_num)]
  mean_control <- mean(control_values_num)
  mean_gbm     <- mean(gbm_values_num)
  delta_mean   <- mean_gbm - mean_control
  t_res <- t.test(
    gbm_values_num,
    control_values_num,
    var.equal = TRUE
  )
  p_val <- t_res$p.value
  current_res <- data.frame(
    Protein = proto,
    Mean_Control = mean_control,
    Mean_GBM = mean_gbm,
    Log2FC_Mean = delta_mean,
    P_Value = p_val,
    stringsAsFactors = FALSE
  )
  ttest_results <- rbind(ttest_results, current_res)
}

# Multiple Hypothesis Testing Correction
ttest_results$FDR <- p.adjust(ttest_results$P_Value, method = "BH")
ttest_results$Status <- "Ns"
ttest_results$Status[ttest_results$P_Value < 0.05 & ttest_results$Log2FC_Mean >= 0.5] <- "Up"
ttest_results$Status[ttest_results$P_Value < 0.05 & ttest_results$Log2FC_Mean <= -0.5] <- "Down"
ttest_results <- ttest_results[order(ttest_results$P_Value), ]
write_xlsx(ttest_results, "3Proteome_TTest_Results.xlsx")