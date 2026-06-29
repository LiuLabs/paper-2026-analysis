library(readxl)
library(GenomicRanges)
library(circlize)
library(ComplexHeatmap)
library(dplyr)
library(tidyr)

# 
setwd("/home/wcy/RNAseq-cut")
output_dir <- "H3K27me3_Figure1e_analysis"
dir.create(output_dir, showWarnings = FALSE)
dir.create(file.path(output_dir, "plots"), showWarnings = FALSE)
dir.create(file.path(output_dir, "data"), showWarnings = FALSE)

# 1.
h3k27me3_data <- read.csv("/home/wcy/IL27/cut tag/H3K27me3_TNFaIL1bVSH3K27me3_control.All.anno.csv")

# 2. 
log2FC_threshold <- 0.25
pvalue_threshold <- 0.05

# 
h3k27me3_data <- h3k27me3_data %>%
  mutate(
    diff_status = case_when(
      log2FoldChange > log2FC_threshold & pvalue < pvalue_threshold ~ "Up",
      log2FoldChange < -log2FC_threshold & pvalue < pvalue_threshold ~ "Down",
      TRUE ~ "NotSig"
    ),
    # 
    Control_avg = (H3K27me3_control_1_Normalized + H3K27me3_control_2_Normalized) / 2,
    TNFaIL1b_avg = (H3K27me3_TNFaIL1b_1_Normalized + H3K27me3_TNFaIL1b_2_Normalized) / 2,
    avg_signal = (Control_avg + TNFaIL1b_avg) / 2
  )

# 
diff_stats <- table(h3k27me3_data$diff_status)
cat(":\n")
print(diff_stats)

# 
diff_peaks <- h3k27me3_data %>%
  filter(diff_status %in% c("Up", "Down")) %>%
  arrange(desc(abs(log2FoldChange)))  # 



# 3. 
max_peaks_to_show <- 15000 # 
if(nrow(diff_peaks) > max_peaks_to_show) {
  cat("(", nrow(diff_peaks), ")", max_peaks_to_show, "n")
  
  # 
  diff_peaks <- diff_peaks %>%
    arrange(desc(abs(log2FoldChange))) %>%
    slice_head(n = max_peaks_to_show)
}

# 4. 

#
create_simulated_matrix <- function(peaks_df, signal_cols, n_bins = 40) {
  # 
  
  n_peaks <- nrow(peaks_df)
  
  # 
  signal_matrix <- matrix(0, nrow = n_peaks, ncol = n_bins)
  
  # 
  for (i in 1:n_peaks) {
    # 
    avg_signal <- mean(as.numeric(peaks_df[i, signal_cols]))
    
    # 
    x <- seq(-2, 2, length.out = n_bins)
    signal_profile <- dnorm(x) * avg_signal * 10  # 
    
    # 
    signal_profile <- pmax(signal_profile, 0)
    
    signal_matrix[i, ] <- signal_profile
  }
  
  set.seed(123)
  noise <- matrix(rnorm(n_peaks * n_bins, mean = 0, sd = 0.1 * mean(signal_matrix)), 
                  nrow = n_peaks, ncol = n_bins)
  signal_matrix <- signal_matrix + noise
  signal_matrix <- pmax(signal_matrix, 0)
  
  return(signal_matrix)
}

# 
control_cols <- c("H3K27me3_control_1_Normalized", "H3K27me3_control_2_Normalized")

# 
control_matrix <- create_simulated_matrix(
  as.data.frame(diff_peaks),  # 
  control_cols, 
  n_bins = 40
)

# 

treat_cols <- c("H3K27me3_TNFaIL1b_1_Normalized", "H3K27me3_TNFaIL1b_2_Normalized")
treat_matrix <- create_simulated_matrix(
  as.data.frame(diff_peaks),  # 确保是data.frame格式
  treat_cols, 
  n_bins = 40
)

# 5.

# 
sorted_idx <- order(-diff_peaks$log2FoldChange)  # 降序排列，上调在前

# 
control_matrix_sorted <- control_matrix[sorted_idx, ]
treat_matrix_sorted <- treat_matrix[sorted_idx, ]
diff_status_sorted <- diff_peaks$diff_status[sorted_idx]
log2fc_sorted <- diff_peaks$log2FoldChange[sorted_idx]
gene_names_sorted <- diff_peaks$geneName[sorted_idx]

# 

# 
all_vals <- c(control_matrix_sorted, treat_matrix_sorted)
max_val <- quantile(all_vals[all_vals > 0], 0.95, na.rm = TRUE)

# 
col_fun <- colorRamp2(
  breaks = c(0, max_val/10, max_val/2, max_val),  # 前两个break点更靠近0
  colors = c("#f2f0f7", "#cbc9e2", "#9e9ac8", "#756bb1")
)

# 
row_ha <- rowAnnotation(
  "log2FC" = anno_barplot(log2fc_sorted, 
                          gp = gpar(fill = ifelse(log2fc_sorted > 0, "#1f78b4", "#a6cee3"),
                                    col = NA),
                          bar_width = 0.8,
                          axis_param = list(gp = gpar(fontsize = 8))),
  "Regulation" = diff_status_sorted,
  col = list("Regulation" = c("Up" = "#1f78b4", "Down" = "#a6cee3")),
  annotation_name_gp = gpar(fontsize = 10),
  simple_anno_size = unit(0.4, "cm"),
  show_annotation_name = TRUE,
  annotation_legend_param = list(
    "Regulation" = list(
      title = "Regulation",
      title_gp = gpar(fontsize = 10),
      labels_gp = gpar(fontsize = 8)
    )
  )
)

# ）
col_ha <- HeatmapAnnotation(
  "Group" = rep(c("Control", "TNFα+IL-1β"), each = 40),
  col = list("Group" = c("Control" = "#4d4d4d", "TNFα+IL-1β" = "#e31a1c")),
  annotation_name_gp = gpar(fontsize = 10),
  simple_anno_size = unit(0.3, "cm"),
  show_annotation_name = FALSE
)

# 
combined_matrix <- cbind(control_matrix_sorted, treat_matrix_sorted)


# 
ht <- Heatmap(combined_matrix,
              name = "H3K27me3\nSignal",
              col = col_fun,
              column_title = "H3K27me3 Signal at Differential Regions",
              column_title_gp = gpar(fontsize = 14, fontface = "bold"),
              row_title = paste0(nrow(diff_peaks), " Differential Regions"),
              row_title_gp = gpar(fontsize = 12),
              show_row_names = FALSE,
              show_column_names = FALSE,
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              split = diff_status_sorted,  # 
              gap = unit(3, "mm"),
              left_annotation = row_ha,
              top_annotation = col_ha,
              use_raster = TRUE,  # 
              raster_quality = 2,  # 
              raster_resize_mat = TRUE,
              heatmap_legend_param = list(
                title = "H3K27me3\nSignal",
                title_gp = gpar(fontsize = 10),
                labels_gp = gpar(fontsize = 8),
                legend_height = unit(3, "cm"),
                grid_width = unit(0.5, "cm"),
                border = "black"
              ),
              border = TRUE,
              border_gp = gpar(col = "black", lwd = 0.5))

# 
pdf(file.path(output_dir, "plots", "H3K27me3_Figure1e_style_heatmap.pdf"), 
    width = 10, height = 8)

draw(ht,
     column_title = paste0("Control vs TNFα+IL-1β Treatment\n",
                           "Up: ", sum(diff_status_sorted == "Up"), 
                           " regions, Down: ", sum(diff_status_sorted == "Down"), " regions"),
     column_title_gp = gpar(fontsize = 12, fontface = "bold"),
     padding = unit(c(10, 10, 10, 10), "mm"))

# 
decorate_annotation("Group", {
  grid.text(c("Control", "TNFα+IL-1β"), 
            x = c(0.25, 0.75), y = unit(0.5, "npc") - unit(1, "mm"),
            gp = gpar(fontsize = 10, fontface = "bold", 
                      col = c("#4d4d4d", "#e31a1c")))
})

dev.off()


