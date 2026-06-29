# 
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(viridis)

# 1.
data <- read.csv("/home/wcy/IL27/exvivo/2026-1-26 exvivo IL27PD1 change.csv", row.names = 1)
group_info <- read.csv("/home/wcy/IL27/exvivo/2026-1-26 exvivo IL27PD1 17 sample name.csv")

# 
colnames(data) <- gsub(" ", "", colnames(data))
group_info$sample <- gsub(" ", "", group_info$sample)

#
group_info <- group_info %>% 
  arrange(factor(group, levels = c("R", "NR")))
data <- data[, group_info$sample]

# 2. 
annotation_col <- data.frame(
  Response = factor(group_info$group, levels = c("R", "NR")),
  row.names = group_info$sample
)

# 3. 
# 
my_colors <- colorRampPalette(c("#00688B", "#FFFFFF", "#CD3278"))(100)




# 4. 
p <- pheatmap(
  as.matrix(data),
  
  # 
  color = my_colors,
  breaks = seq(-50, 50, length.out = 101),  # 固定颜色范围
  
  # 
  cluster_rows = TRUE,          # 对指标聚类
  cluster_cols = FALSE,         # 不聚类样本（按分组排序）
  clustering_distance_rows = "euclidean",
  clustering_method = "complete",
  
  # 
  annotation_col = annotation_col,
  annotation_colors = list(
    Response = c(R = "#E69F00", NR = "#56B4E9")
  ),
  annotation_names_col = TRUE,
  
  # 
  show_colnames = TRUE,
  show_rownames = TRUE,
  display_numbers = FALSE,
  
  #
  fontsize_row = 11,
  fontsize_col = 10,
  fontsize = 12,  # 
  
 
  
  # 
  gaps_col = which(diff(as.numeric(annotation_col$Response)) != 0),
  border_color = "grey60",
  cellwidth = 18,
  cellheight = 15,
  
  # 
  legend = TRUE,
  legend_breaks = c(-40, -20, 0, 20, 40),
  legend_labels = c("-40", "-20", "0", "20", "40"),
  
  # 
  main = "Immune marker changes: IL27+αPD-1 vs αPD-1 alone",
  
  # 
  treeheight_row = 40,
  treeheight_col = 0,
  
  # 
  silent = FALSE
)
print(p)
