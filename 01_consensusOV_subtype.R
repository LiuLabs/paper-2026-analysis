library(consensusOV)

# 读取表达矩阵 (假设TCGA-OV.txt格式：行=基因，列=样本)
expr_data <- read.delim("/home/ymr/Figure4/TCGA-OV.txt", row.names=1)

# 转换表达矩阵为分类器输入格式
input_data <- as.matrix(expr_data)
library(org.Hs.eg.db)
gene_symbols <- rownames(expr_data)
entrez_ids <- mapIds(org.Hs.eg.db, 
                     keys = gene_symbols,
                     column = "ENTREZID",
                     keytype = "SYMBOL",
                     multiVals = "first")

# 检查并移除未映射的基因
missing_genes <- is.na(entrez_ids)
if (any(missing_genes)) {
  message("以下基因没有找到Entrez ID映射，将被移除:")
  print(gene_symbols[missing_genes])
  expr_data <- expr_data[!missing_genes, ]
  entrez_ids <- entrez_ids[!missing_genes]
}

# 使用共识分型函数
consensus_result <- get.consensus.subtypes(
  expression.matrix = expr_data,
  entrez.ids = as.character(entrez_ids),  # 确保是字符向量
  concordant.tumors.only = TRUE,
  remove.using.cutoff = FALSE
)
# 解决方案：直接从概率矩阵中提取亚型分类
if (!is.null(consensus_result$rf.probs)) {
  # 从概率矩阵中提取亚型分类（取概率最大的亚型）
  subtypes <- colnames(consensus_result$rf.probs)[apply(consensus_result$rf.probs, 1, which.max)]}

# 计算分类置信度（margin）
margins <- consensusOV::margin(consensus_result$rf.probs)

# 创建结果数据框
results <- data.frame(
  Sample = rownames(consensus_result$rf.probs),
  Consensus_Subtype = subtypes,
  Margin = margins,
  stringsAsFactors = FALSE
)

# 添加概率列
results <- cbind(results, as.data.frame(consensus_result$rf.probs))


# 打印结果
print("卵巢癌共识分型结果：")
print(results)

# 保存结果到CSV文件
write.csv(results, "/home/ymr/IL27/data/TCGA/TCGAsubtypes.csv", row.names = FALSE)

# 可视化结果
if (require(ggplot2)) {
  # 计算亚型分布
  subtype_counts <- as.data.frame(table(results$Consensus_Subtype))
  colnames(subtype_counts) <- c("Subtype", "Count")
  
  # 绘制分布图
  ggplot(subtype_counts, aes(x = Subtype, y = Count, fill = Subtype)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = Count), vjust = -0.3) +
    theme_minimal() +
    labs(title = "consensusOV",
         x = "subtype", y = "n") +
    theme(legend.position = "none")
  # 加载必要的包
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  
  # 读取数据
  data <- read.csv("/home/ymr/IL27/data/TCGA/2025-7-29subtype-IL27.csv")
  
 
  head(data)
  

  data$Consensus_Subtype <- factor(data$Consensus_Subtype,
                                   levels = c("Immunoreactive", "Differentiated", 
                                              "Mesenchymal", "Proliferative"))

  subtype_colors <- c("Immunoreactive" = "#4DAF4A",   # 绿色代表免疫激活
                      "Differentiated" = "#377EB8",   # 蓝色代表分化
                      "Mesenchymal" = "#E41A1C",      # 红色代表间质（预后差）
                      "Proliferative" = "#984EA3")    # 紫色代表增殖
  

  p <- ggplot(data, aes(x = Consensus_Subtype, y = IL27, fill = Consensus_Subtype)) +
    geom_violin(alpha = 0.8, trim = FALSE, scale = "width") +
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.7, outlier.shape = NA) +
    scale_fill_manual(values = subtype_colors) +

    stat_compare_means(
      comparisons = list(
        c("Immunoreactive", "Differentiated"),
        c("Immunoreactive", "Mesenchymal"),
        c("Immunoreactive", "Proliferative"),
        c("Differentiated", "Mesenchymal"),
        c("Differentiated", "Proliferative"),
        c("Mesenchymal", "Proliferative")
      ),
      method = "wilcox.test", 
      label = "p.signif",
      tip.length = 0.01,
      step.increase = 0.08
    ) +

    stat_compare_means(
      method = "kruskal.test", 
      label.y = max(data$IL27, na.rm = TRUE) * 1.15
    ) +
    

    theme_minimal(base_size = 14) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black"),
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    labs(
      title = "IL27 Expression Across HGSOC Molecular Subtypes",
      x = "Consensus Molecular Subtype",
      y = "IL27 Expression Level",
      caption = "Data from CCR 2018 consensus classifier\nStatistical test: Wilcoxon rank-sum test with BH correction"
    ) +
    scale_x_discrete(labels = c("Immunoreactive" = "IMR\n(n=91)", 
                                "Differentiated" = "DIF\n(n=90)",
                                "Mesenchymal" = "MES\n(n=75)",
                                "Proliferative" = "PRO\n(n=65)")) +
    ylim(0, max(data$IL27, na.rm = TRUE) * 1.2)

  print(p)
