

library(SpatialExperiment)
library(zellkonverter)

library(Matrix)
library(Seurat)
library(ggplot2)

# path <- "/你的路径/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs" # 替换为你的实际路径
path <- "/home/wcy/wcy" # 假设解压在当前目录

xenium.obj <- LoadXenium(path, fov = "fov")
xenium.obj=readRDS('/home/wcy/IL27/R/xeniumobj.rds')

# 移除计数为0的细胞
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)

# 移除计数为0的细胞
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)


VlnPlot(xenium.obj, features = c("nFeature_Xenium", "nCount_Xenium"), ncol = 2, pt.size = 0,raster=FALSE)

ImageDimPlot(xenium.obj, fov = "fov", molecules = c("FOXP3", "CD68"), nmols = 20000)
ImageFeaturePlot(xenium.obj, features = c("FOXP3"),
                 max.cutoff = c(25, 35, 12, 10), size = 0.75, cols = c("white", "red"))
# 或者使用 'q90' 代表90分位数: max.cutoff = "q90"
# 增加全局变量大小限制（例如设置为8GB）
# 增加全局变量大小限制（例如设置为8GB）
options(future.globals.maxSize = 8 * 1024^3)

# 执行裁剪操作
cropped.coords <- Crop(xenium.obj[["fov"]], x = c(0, 5000), y = c(0, 7500), coords = "plot")

# 使用不同的键名添加裁剪后的坐标，避免键名冲突
xenium.obj[["cropped_fov"]] <- cropped.coords

# 或者如果您确实需要命名为"zoom"，可以使用以下方式
# 首先检查并移除可能存在的冲突键
if ("Xenium_" %in% names(xenium.obj)) {
  xenium.obj[["Xenium_"]] <- NULL
}
xenium.obj[["zoom"]] <- cropped.coords
DefaultBoundary(xenium.obj[["zoom"]]) <- "centroids"
ImageDimPlot(xenium.obj, fov = "zoom", axes = TRUE, border.color = "white",
             border.size = 0.1, cols = "polychrome", coord.fixed = FALSE,
             molecules = c("FOXP3", "CD68"), nmols = 10000)

xenium.obj <- SCTransform(xenium.obj, assay = "Xenium", verbose = FALSE)
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj), verbose = FALSE)
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30, verbose = FALSE)
xenium.obj <- FindNeighbors(xenium.obj, reduction = "pca", dims = 1:30, verbose = FALSE)
xenium.obj <- FindClusters(xenium.obj, resolution =0.5, verbose = FALSE)

library(spacexr)
# 为RCTD准备数据
query.counts <- GetAssayData(xenium.obj, assay = "Xenium", slot = "counts")[, Cells(xenium.obj[["zoom"]])]
coords <- GetTissueCoordinates(xenium.obj[["zoom"]], which = "centroids")
rownames(coords) <- coords$cell
coords$cell <- NULL # Seurat v5 GetTissueCoordinates 返回一个包含 cell 列的 data.frame

query <- SpatialRNA(coords, query.counts, colSums(query.counts))

# 下载并加载Allen皮层参考数据
allen.cortex.ref <- readRDS("/home/wcy/IL27/R/naturealldefined.rds")
allen.cortex.ref$updated_cluster_label <- ifelse(
  allen.cortex.ref$cluster_label == "CD4.T.reg",
  as.character(allen.cortex.ref$cell_type),
  as.character(allen.cortex.ref$cluster_label)
)

# 检查结果
table(allen.cortex.ref$updated_cluster_label)
allen.cortex.ref <- UpdateSeuratObject(allen.cortex.ref)
Idents(allen.cortex.ref) <- "updated_cluster_label"
# 准备参考数据
counts_ref <- GetAssayData(allen.cortex.ref, assay = "RNA", slot = "counts")
cluster_ref <- as.factor(allen.cortex.ref$updated_cluster_label)
names(cluster_ref) <- colnames(allen.cortex.ref)
nUMI_ref <- colSums(counts_ref)
levels(cluster_ref) <- gsub("/", "-", levels(cluster_ref))

reference <- Reference(counts_ref, cluster_ref, nUMI_ref)

# 准备查询数据 - 使用计数矩阵而不是Seurat对象
library("quadprog")

RCTD <- create.RCTD(query, reference, max_cores = 8)

RCTD <- run.RCTD(RCTD, doublet_mode = "doublet")



# 提取注释结果
annotations.df <- RCTD@results$results_df

# 将数字索引转换为实际的细胞类型名称
celltype_levels <- levels(cluster_ref)
annotations <- celltype_levels[annotations.df$first_type]
names(annotations) <- rownames(annotations.df)

# 将注释添加到Seurat对象
xenium.obj$predicted.celltype.cortex <- NA
common_cells <- intersect(Cells(xenium.obj[["cropped_fov"]]), names(annotations))
xenium.obj$predicted.celltype.cortex[common_cells] <- annotations[common_cells]
table(xenium.obj$predicted.celltype.cortex)

#ImageDimPlot：显示区域的分子和细胞分布
ImageDimPlot(sc, 
             fov = "zoom",
             group.by = "predicted.celltype.cortex",
             cols = "polychrome", 
             size = 0.75)





library(Seurat)
library(RANN)
library(fmsb)
library(dplyr)
library(tidyr)
sc=xenium.obj

seurat_cells <- colnames(sc)
print(paste("Seurat对象中的细胞数量:", length(seurat_cells)))


coords <- GetTissueCoordinates(sc)
print("坐标数据行名示例:")
print(head(rownames(coords)))


if(!all(rownames(coords) %in% seurat_cells)) {
  print("...")
  
  # 
  if(nrow(coords) == length(seurat_cells)) {
    print("right")
    rownames(coords) <- seurat_cells
  }
}

# 
metadata <- sc@meta.data

# 
common_cells <- intersect(rownames(coords), rownames(metadata))
print(paste("cellcount:", length(common_cells)))

if(length(common_cells) == 0) {
  # 
  common_cells <- seurat_cells
  # 
  if(nrow(coords) == length(common_cells)) {
    rownames(coords) <- common_cells
  }
  
  # 
  if(!all(common_cells %in% rownames(metadata))) {
    rownames(metadata) <- seurat_cells
  }
}

# 
coords <- coords[common_cells, ]
metadata <- metadata[common_cells, ]

print(paste(":", length(common_cells)))


# 
valid_cells <- complete.cases(coords) & 
  is.finite(coords$x) & 
  is.finite(coords$y)

coords <- coords[valid_cells, ]
metadata <- metadata[valid_cells, ]

print(paste(":", nrow(coords)))

# 
coords$x <- as.numeric(coords$x)
coords$y <- as.numeric(coords$y)



# 
treg_types <- c("fragile.Treg", "central.Treg", "effector.Treg")
macrophage_types <- c("M1.S100A8", "M2.COL1A1", "M2.SELENOP", "M2.CXCL10", "M2.MARCO")

# 
print("Treg:")
for(treg in treg_types) {
  count <- sum(metadata$predicted.celltype.cortex == treg, na.rm = TRUE)
  print(paste(treg, ":", count, "cell"))
}

print("Mac:")
for(macro in macrophage_types) {
  count <- sum(metadata$predicted.celltype.cortex == macro, na.rm = TRUE)
  print(paste(macro, ":", count, "cell"))
}

# 
calculate_spatial_proximity <- function(treg_types, macrophage_types, coords, metadata) {
  results <- data.frame()
  
  for(treg_type in treg_types) {
    # 
    treg_cells <- rownames(metadata)[metadata$predicted.celltype.cortex == treg_type]
    
    if(length(treg_cells) == 0) {
      print(paste("Warn", treg_type, "cell"))
      next
    }
    
    # 
    treg_cells <- intersect(treg_cells, rownames(coords))
    
    if(length(treg_cells) == 0) {
      print(paste("Warn:", treg_type, "nothing"))
      next
    }
    
    # 
    treg_coords <- coords[treg_cells, c("x", "y")]
    
    # 
    if(any(is.na(treg_coords)) || any(!is.finite(as.matrix(treg_coords)))) {
      print(paste("Warn:", treg_type, "NA"))
      next
    }
    
    for(macrophage_type in macrophage_types) {
      # 
      macro_cells <- rownames(metadata)[metadata$predicted.celltype.cortex == macrophage_type]
      
      if(length(macro_cells) == 0) {
        print(paste("Warn: ", macrophage_type, "cell"))
        next
      }
      
      # 
      macro_cells <- intersect(macro_cells, rownames(coords))
      
      if(length(macro_cells) == 0) {
        print(paste("Warn:", macrophage_type, "NA"))
        next
      }
      
      # 提取巨噬细胞坐标并验证
      macro_coords <- coords[macro_cells, c("x", "y")]
      
      # 再次验证坐标数据
      if(any(is.na(macro_coords)) || any(!is.finite(as.matrix(macro_coords)))) {
        print(paste("Warn:", macrophage_type, "NA过"))
        next
      }
      
      # 
      if(length(treg_cells) < 1 || length(macro_cells) < 1) {
        print(paste("Warn:", treg_type, "to", macrophage_type, "distance"))
        next
      }
      
      tryCatch({
        # 
        nn_result <- nn2(macro_coords, treg_coords, k = 1)
        distances <- nn_result$nn.dists[,1]
        
        # 
        results <- rbind(results, data.frame(
          Macrophage_type = macrophage_type,
          Treg_type = treg_type,
          Avg_distance = mean(distances),
          Min_distance = min(distances),
          Max_distance = max(distances),
          Median_distance = median(distances),
          Treg_count = length(treg_cells),
          Macrophage_count = length(macro_cells),
          Std_distance = sd(distances)
        ))
        
        print(paste(treg_type, "to", macrophage_type, "average distance:", round(mean(distances), 2)))
        
      }, error = function(e) {
        print(paste("caculate", treg_type, "to", macrophage_type, "false:", e$message))
      })
    }
  }
  
  return(results)
}

# 

spatial_results <- calculate_spatial_proximity(treg_types, macrophage_types, coords, metadata)

# 检查结果

print(spatial_results)

# Radar
if(nrow(spatial_results) > 0) {
  radar_data <- spatial_results %>%
    select(Treg_type, Macrophage_type, Avg_distance) %>%
    # 
    group_by(Macrophage_type) %>%
    mutate(Normalized_distance = 1 - (Avg_distance / max(Avg_distance))) %>%
    ungroup() %>%
    select(Treg_type, Macrophage_type, Normalized_distance) %>%
    pivot_wider(names_from = Macrophage_type, values_from = Normalized_distance)
  
  # 
  radar_df <- as.data.frame(radar_data)
  rownames(radar_df) <- radar_df$Treg_type
  radar_df <- radar_df[, -1]  # 移除Treg_type列
  
 
  print(radar_df)
  
  # 
  max_min <- data.frame(
    matrix(c(rep(1, ncol(radar_df)), rep(0, ncol(radar_df))), 
           nrow = 2, byrow = TRUE)
  )
  colnames(max_min) <- colnames(radar_df)
  rownames(max_min) <- c("max", "min")
  
  # 
  radar_data_final <- rbind(max_min, radar_df)

  print(radar_data_final)
  
  # 
  par(mar = c(2, 2, 4, 8))
  
  # 
  colors_border <- c("#E41A1C", "#377EB8", "#4DAF4A")[1:nrow(radar_df)]
  colors_in <- adjustcolor(colors_border, alpha.f = 0.3)
  
  # 
  radarchart(radar_data_final, 
             axistype = 1,
             pcol = colors_border, 
             pfcol = colors_in, 
             plwd = 2, 
             plty = 1,
             cglcol = "grey", 
             cglty = 1, 
             cglwd = 0.8,
             axislabcol = "grey",
             vlcex = 0.8,
             vlabels = colnames(radar_data_final),
             title = " ",
             caxislabels = c("0", "0.25", "0.5", "0.75", "1"))
  
  # 
  legend("right", 
         legend = rownames(radar_df),
         bty = "n", 
         pch = 20, 
         col = colors_border,
         text.col = "black",
         cex = 1.0, 
         pt.cex = 2,
         inset = c(-0.2, 0))
  
  # 
  legend("bottomright", 
         legend = c("distance"),
         bty = "n", 
         text.col = "darkblue",
         cex = 0.8)
  
  print("!")
} else {
  print("FALSE")
}






###################显著性###加载必要的包
library(dplyr)
library(tidyr)

# 函数：计算每个Treg细胞到指定巨噬细胞类型的距离
calculate_individual_distances <- function(treg_types, macrophage_types, coords, metadata) {
  all_distances <- data.frame()
  
  for(treg_type in treg_types) {
    # 获取当前Treg细胞
    treg_cells <- rownames(metadata)[metadata$predicted.celltype.cortex == treg_type]
    
    if(length(treg_cells) == 0) {
      print(paste("警告: 未找到", treg_type, "细胞"))
      next
    }
    
    # 确保Treg细胞存在于坐标数据中
    treg_cells <- intersect(treg_cells, rownames(coords))
    
    if(length(treg_cells) == 0) {
      print(paste("警告:", treg_type, "细胞在坐标数据中不存在"))
      next
    }
    
    # 提取Treg坐标
    treg_coords <- coords[treg_cells, c("x", "y")]
    
    for(macrophage_type in macrophage_types) {
      # 获取当前巨噬细胞
      macro_cells <- rownames(metadata)[metadata$predicted.celltype.cortex == macrophage_type]
      
      if(length(macro_cells) == 0) {
        print(paste("警告: 未找到", macrophage_type, "细胞"))
        next
      }
      
      # 确保巨噬细胞存在于坐标数据中
      macro_cells <- intersect(macro_cells, rownames(coords))
      
      if(length(macro_cells) == 0) {
        print(paste("警告:", macrophage_type, "细胞在坐标数据中不存在"))
        next
      }
      
      # 提取巨噬细胞坐标
      macro_coords <- coords[macro_cells, c("x", "y")]
      
      tryCatch({
        # 计算每个Treg到最近巨噬细胞的距离
        nn_result <- nn2(macro_coords, treg_coords, k = 1)
        distances <- nn_result$nn.dists[,1]
        
        # 存储每个细胞的距离
        cell_distances <- data.frame(
          Cell = treg_cells,
          Treg_type = treg_type,
          Macrophage_type = macrophage_type,
          Distance = distances
        )
        
        all_distances <- rbind(all_distances, cell_distances)
        
      }, error = function(e) {
        print(paste("计算", treg_type, "到", macrophage_type, "距离时出错:", e$message))
      })
    }
  }
  
  return(all_distances)
}

# 计算所有细胞级别的距离数据
print("开始计算细胞级别的距离数据...")
cell_distances <- calculate_individual_distances(treg_types, macrophage_types, coords, metadata)

# 检查结果
print("细胞级别距离数据预览:")
print(head(cell_distances))
print(paste("总距离记录数:", nrow(cell_distances)))

# 统计检验函数 - 比较fragile.Treg与其他Treg类型
perform_statistical_tests <- function(cell_distances) {
  results <- data.frame()
  
  # 获取所有巨噬细胞类型
  macro_types <- unique(cell_distances$Macrophage_type)
  
  for(macro_type in macro_types) {
    # 提取当前巨噬细胞类型的数据
    macro_data <- cell_distances[cell_distances$Macrophage_type == macro_type, ]
    
    # 提取各Treg类型的距离
    fragile_dist <- macro_data$Distance[macro_data$Treg_type == "fragile.Treg"]
    central_dist <- macro_data$Distance[macro_data$Treg_type == "central.Treg"]
    effector_dist <- macro_data$Distance[macro_data$Treg_type == "effector.Treg"]
    
    # 检查是否有足够的数据进行检验
    if(length(fragile_dist) >= 3) {
      # fragile.Treg vs central.Treg
      if(length(central_dist) >= 3) {
        # 正态性检验
        fragile_norm <- shapiro.test(fragile_dist)$p.value > 0.05
        central_norm <- shapiro.test(central_dist)$p.value > 0.05
        
        if(fragile_norm && central_norm) {
          # 如果两组数据都符合正态分布，使用t检验
          test_result <- t.test(fragile_dist, central_dist)
          test_type <- "t-test"
        } else {
          # 否则使用Wilcoxon秩和检验
          test_result <- wilcox.test(fragile_dist, central_dist)
          test_type <- "Wilcoxon"
        }
        
        results <- rbind(results, data.frame(
          Macrophage_type = macro_type,
          Comparison = "fragile.Treg vs central.Treg",
          P_value = test_result$p.value,
          Test_type = test_type,
          Fragile_count = length(fragile_dist),
          Other_count = length(central_dist),
          Fragile_mean = mean(fragile_dist),
          Other_mean = mean(central_dist),
          Mean_difference = mean(fragile_dist) - mean(central_dist)
        ))
      }
      
      # fragile.Treg vs effector.Treg
      if(length(effector_dist) >= 3) {
        # 正态性检验
        fragile_norm <- shapiro.test(fragile_dist)$p.value > 0.05
        effector_norm <- shapiro.test(effector_dist)$p.value > 0.05
        
        if(fragile_norm && effector_norm) {
          # 如果两组数据都符合正态分布，使用t检验
          test_result <- t.test(fragile_dist, effector_dist)
          test_type <- "t-test"
        } else {
          # 否则使用Wilcoxon秩和检验
          test_result <- wilcox.test(fragile_dist, effector_dist)
          test_type <- "Wilcoxon"
        }
        
        results <- rbind(results, data.frame(
          Macrophage_type = macro_type,
          Comparison = "fragile.Treg vs effector.Treg",
          P_value = test_result$p.value,
          Test_type = test_type,
          Fragile_count = length(fragile_dist),
          Other_count = length(effector_dist),
          Fragile_mean = mean(fragile_dist),
          Other_mean = mean(effector_dist),
          Mean_difference = mean(fragile_dist) - mean(effector_dist)
        ))
      }
    }
  }
  
  # 添加显著性标记
  results$Significance <- ifelse(results$P_value < 0.001, "***",
                                 ifelse(results$P_value < 0.01, "**",
                                        ifelse(results$P_value < 0.05, "*", "ns")))
  
  return(results)
}

# 执行统计检验
print("开始统计检验...")
stat_results <- perform_statistical_tests(cell_distances)

# 输出结果
print("统计检验结果:")
print(stat_results)

# 格式化输出更易读的结果
print("格式化统计检验结果:")
for(i in 1:nrow(stat_results)) {
  row <- stat_results[i, ]
  cat(paste0(
    row$Macrophage_type, " - ", row$Comparison, ":\n",
    "  P值 = ", format(row$P_value, scientific = TRUE, digits = 3), 
    " (", row$Significance, ")\n",
    "  检验方法: ", row$Test_type, "\n",
    "  细胞数量: fragile.Treg = ", row$Fragile_count, 
    ", 其他 = ", row$Other_count, "\n",
    "  平均距离: fragile.Treg = ", round(row$Fragile_mean, 2),
    ", 其他 = ", round(row$Other_mean, 2), "\n",
    "  距离差异: ", round(row$Mean_difference, 2), "\n\n"
  ))
}

# 创建热图展示P值
if(nrow(stat_results) > 0) {
  # 准备热图数据
  heatmap_data <- stat_results %>%
    select(Macrophage_type, Comparison, P_value) %>%
    mutate(LogP = -log10(P_value)) %>%
    select(Macrophage_type, Comparison, LogP) %>%
    pivot_wider(names_from = Comparison, values_from = LogP)
  
  heatmap_df <- as.data.frame(heatmap_data)
  rownames(heatmap_df) <- heatmap_df$Macrophage_type
  heatmap_df <- heatmap_df[, -1]
  
  print("P值热图数据:")
  print(heatmap_df)
  
  # 绘制P值热图
  if(ncol(heatmap_df) > 0 && nrow(heatmap_df) > 0) {
    # 转换为矩阵
    heatmap_matrix <- as.matrix(heatmap_df)
    
    # 设置颜色
    library(pheatmap)
    pheatmap(heatmap_matrix,
             main = "fragile.Treg与其他Treg类型的距离比较P值(-log10)",
             color = colorRampPalette(c("white", "red"))(100),
             display_numbers = TRUE,
             number_format = "%.2f",
             cluster_rows = FALSE,
             cluster_cols = FALSE,
             fontsize = 12,
             fontsize_row = 10,
             fontsize_col = 10)
  }
}

# 创建箱线图可视化距离分布
if(nrow(cell_distances) > 0) {
  library(ggplot2)
  
  # 筛选出fragile.Treg和其他Treg类型的数据
  comparison_data <- cell_distances[cell_distances$Treg_type %in% c("fragile.Treg", "central.Treg", "effector.Treg"), ]
  
  # 创建箱线图
  p <- ggplot(comparison_data, aes(x = Macrophage_type, y = Distance, fill = Treg_type)) +
    geom_boxplot(alpha = 0.7) +
    scale_fill_manual(values = c("fragile.Treg" = "#E41A1C", 
                                 "central.Treg" = "#377EB8", 
                                 "effector.Treg" = "#4DAF4A")) +
    labs(title = "Treg细胞到巨噬细胞亚群的距离分布",
         x = "巨噬细胞亚型",
         y = "距离",
         fill = "Treg类型") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  print(p)
  
  # 保存图表
  # ggsave("Treg_distance_comparison_boxplot.png", p, width = 10, height = 6, dpi = 300)
}

# 添加多重检验校正
if(nrow(stat_results) > 0) {
  # 对P值进行FDR校正
  stat_results$FDR <- p.adjust(stat_results$P_value, method = "fdr")
  stat_results$FDR_significance <- ifelse(stat_results$FDR < 0.001, "***",
                                          ifelse(stat_results$FDR < 0.01, "**",
                                                 ifelse(stat_results$FDR < 0.05, "*", "ns")))
  
  print("经过FDR校正的统计检验结果:")
  print(stat_results[, c("Macrophage_type", "Comparison", "P_value", "FDR", "Significance", "FDR_significance")])
  
  # 输出FDR校正后的结果
  cat("\n=== FDR校正后结果 ===\n")
  for(i in 1:nrow(stat_results)) {
    row <- stat_results[i, ]
    cat(paste0(
      row$Macrophage_type, " - ", row$Comparison, ":\n",
      "  原始P值 = ", format(row$P_value, scientific = TRUE, digits = 3), 
      " (", row$Significance, ")\n",
      "  FDR校正P值 = ", format(row$FDR, scientific = TRUE, digits = 3), 
      " (", row$FDR_significance, ")\n\n"
    ))
  }
}








