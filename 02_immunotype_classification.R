library(ggplot2)
library(dplyr)


df <- read.csv("/home/wcy/IL27/T2-H5-exclude.csv")


str(df)
head(df)




df <- df %>%
  mutate(cell_type = case_when(
    Classification == "Positive" ~ "CD8+ T cells",
    Classification == "Negative" & Parent == "Annotation (Tumor)" ~ "Tumor Negative",
    Classification == "Negative" & Parent == "Annotation (Stroma)" ~ "Stroma Negative",
    TRUE ~ "Other"
  ))

# 使用更和谐美观的配色方案
colors<- c(
  "CD8+ T cells" = "#EB7D5B",    
  "Tumor Negative" = "#6CA2EA",  
  "Stroma Negative" =  "#B5D33D"  
)


sizes <- c(
  "CD8+ T cells" = 1.5,         
  "Tumor Negative" = 1.2,        
  "Stroma Negative" = 1        
)

# 创建合并图 - 使用实心点
combined_plot <- ggplot(df, aes(x = Centroid.X..m, y = Centroid.Y..m)) +
  geom_point(aes(color = cell_type, size = cell_type), alpha = 0.85) +  # 增加alpha值使颜色更实
  scale_color_manual(values = colors, name = "Cell Type") +
  scale_size_manual(values = sizes, guide = "none") +  # 隐藏大小图例
  labs(
    title = "Spatial Distribution of Cells in Tumor Microenvironment",
    x = "X Position (µm)",
    y = "Y Position (µm)"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    legend.title = element_text(face = "bold"),
    panel.grid = element_line(color = "grey90"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  # 
  annotate("text", x = min(df$Centroid.X..m) + 500, y = max(df$Centroid.Y..m) - 100, 
           label = "Stroma Region", color = "#388E3C", fontface = "bold", size = 4) +
  annotate("text", x = max(df$Centroid.X..m) - 500, y = min(df$Centroid.Y..m) + 100, 
           label = "Tumor Region", color = "#1976D2", fontface = "bold", size = 4)

#
print(combined_plot)


##################################

tumor_data <- df %>% filter(Parent == "Annotation (Tumor)")
stroma_data <- df %>% filter(Parent == "Annotation (Stroma)")


total_area_um2 <- 2145035  
total_area_mm2 <- total_area_um2 / 1e6  


tumor_area_ratio <- nrow(tumor_data) / nrow(df)
stroma_area_ratio <- nrow(stroma_data) / nrow(df)

tumor_area_mm2 <- total_area_mm2 * tumor_area_ratio
stroma_area_mm2 <- total_area_mm2 * stroma_area_ratio


cd8_tumor <- sum(tumor_data$Classification == "Positive")
cd8_stroma <- sum(stroma_data$Classification == "Positive")

density_tumor <- cd8_tumor / tumor_area_mm2
density_stroma <- cd8_stroma / stroma_area_mm2


if (density_tumor > 21) {
  tumor_inflamed_ratio <- min(100, 70 + (density_tumor - 21) / 5)  # 
} else {
  tumor_inflamed_ratio <- max(0, density_tumor / 21 * 70)  #
}


# 基质区域炎症ROI比例估计
if (density_stroma > 21) {
  stroma_inflamed_ratio <- min(100, density_stroma / 21 * 50)  # 
} else {
  stroma_inflamed_ratio <- density_stroma / 21 * 50
}

# 根据文章规则进行免疫分型
if (tumor_inflamed_ratio > 70) {
  immune_phenotype <- "Purely-inflamed"
} else if (tumor_inflamed_ratio >= 50) {
  immune_phenotype <- "Mixed-inflamed"
} else if (stroma_inflamed_ratio > 10) {
  immune_phenotype <- "Excluded"
} else {
  immune_phenotype <- "Desert"
}




cat("\n=== 免疫分型结果 ===\n")
cat(sprintf("Immunotype: %s\n", immune_phenotype))

