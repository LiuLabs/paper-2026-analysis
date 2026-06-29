library(scDataviz)
library(slingshot)
library(Rtsne)

sce=readRDS('/home/wcy/IL27/R/2026-3-16 sp-sTreg flow-tsne.rds')
#
table(sce$louvain_clust)
# 
library(patchwork)
sce.con <- sce[,sce@metadata$group%in% c("con")]
sce.IL27<- sce[,sce@metadata$group%in% c("IL27")]
# 
p1 <- plotReducedDim(sce, "TSNE", colour_by = "hierarchical_clust") +
  ggtitle("Hierarchical Clustering") 

p2 <- plotReducedDim(sce, "TSNE", colour_by = "kmeans_clust") +
  ggtitle("K-means Clustering")

p3 <- plotReducedDim(sce, "TSNE", colour_by = "louvain_clust") +
  ggtitle("Louvain Clustering")  # 先移除图例




# 
combined_plot <- (p1 + p2 + p3) + 
  plot_layout(nrow = 1, widths = c(1, 1, 1)) +  # 三列等宽
  plot_annotation(title = "Clustering Comparison on t-SNE")



# 
print(combined_plot)


library(scater)
library(viridis)

# 
plot_markers <- c('PD1','IFNy','ICOS','NRP1','IL10','FOXP3','Ki67','CD25','CD4')

# 绘图
plotGroupedHeatmap(sce, 
                   features = plot_markers, 
                   group = "louvain_clust",      # 按 louvain 聚类分组
                   exprs_values = "scaled",      # 使用标准化后的数据
                   center = TRUE,                # 中心化
                   scale = TRUE,                 # Z-score 归一化，让不同 Marker 具有可比性
                   cluster_rows = TRUE,          # 对 Marker 进行聚类
                   cluster_cols = TRUE,          # 对 Cluster 进行聚类
                   color = colorRampPalette(c("blue", "white", "red"))(100))



library(ComplexHeatmap)
library(dplyr)
library(circlize)

# 1.
expr_mat <- t(assay(sce, "scaled"))
cluster_info <- colData(sce)$louvain_clust
library(tibble)
# 2. 
plot_data <- data.frame(expr_mat) %>%
  mutate(cluster = cluster_info) %>%
  group_by(cluster) %>%
  summarise_all(mean) %>%
  column_to_rownames("cluster") %>%
  as.matrix() %>%
  t() #

# 3.
plot_data_scaled <- t(apply(plot_data, 1, scale))
colnames(plot_data_scaled) <- colnames(plot_data)

# 
col_fun = colorRamp2(c(-2, 0, 2), c("#2166ac", "white", "#b2182b"))

# 
cluster_counts <- table(sce$louvain_clust)

# 
Heatmap(plot_data_scaled, 
        name = "Z-score\nExpression", 
        col = col_fun,
        
        # 
        column_title = "Marker Expression per Louvain Cluster",
        row_title = "Markers",
        
        # 
        cluster_rows = TRUE, 
        cluster_columns = TRUE,
        show_row_dend = TRUE,
        show_column_dend = TRUE,
        
        #
        rect_gp = gpar(col = "white", lwd = 1), 
        row_names_gp = gpar(fontsize = 12, fontface = "bold"),
        column_names_gp = gpar(fontsize = 12),
        
        # 
        top_annotation = HeatmapAnnotation(
          CellCount = anno_barplot(as.vector(cluster_counts), height = unit(2, "cm")),
          annotation_label = "Cell Count"
        )
)




