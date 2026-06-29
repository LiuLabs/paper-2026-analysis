sc=readRDS('/home/wcy/IL27/R/2026-1-30 HM1sc.rds')
table(sc$cell_type_new)
table(sc$seurat_clusters)
#
library(RColorBrewer)
cell_type_cols <- c(brewer.pal(9, "Set3"), 
                    "#FF34B3","#BC8F8F","#20B2AA","#3299CC",
                    "#FF6A6A","#7FFFD4", "#AB82FF","#90EE90","#42426F","#008B8B",
                    "#6495ED","#FFC1C1","#CD5C5C","#8B008B","#8E2323", "#D8BFD8")

sc.Con=sc[,sc@meta.data$orig.ident%in% c("Control")]
sc.IL27=sc[,sc@meta.data$orig.ident%in% c("IL27")]

DimPlot(sc.IL27, reduction = "tsne",label = T, pt.size = 0.5,cols = cell_type_cols,group.by = "cell_type_new")+
  labs(x = "t_SNE1", y = "t_SNE2") +
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid"),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
# 1. 
library(dplyr)
library(tidyr)
library(ggplot2)

celltype_composition <- sc@meta.data %>%
  group_by(orig.ident, cell_type_new) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(
    total = sum(count),
    proportion = count / total * 100
  ) %>%
  ungroup()


print(celltype_composition)

# 2.4 差异百分比图
prop_diff <- celltype_composition %>%
  select(cell_type_new, orig.ident, proportion) %>%
  pivot_wider(names_from = orig.ident, values_from = proportion) %>%
  mutate(
    Change = IL27 - Control,
    Change_Percent = (IL27 - Control) / Control * 100,
    Direction = ifelse(Change > 0, "Increased", "Decreased")
  )

p_diff <- ggplot(prop_diff, 
                 aes(x = reorder(cell_type_new, Change), y = Change, fill = Direction)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = paste0(round(Change, 1), "%")), 
            vjust = ifelse(prop_diff$Change > 0, -0.3, 1.3), 
            size = 3.5, fontface = "bold") +
  scale_fill_manual(values = c("Increased" = "#D73027", "Decreased" = "#4575B4")) +
  labs(x = "Cell Type", y = "Percentage Point Change (IL27 - Control)", 
       title = "Cell Type Proportion Changes",
       subtitle = "Positive values indicate increase in IL27 group") +
  theme_minimal() +
  theme(
    panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top",
    legend.title = element_blank()
  ) +
  ylim(min(prop_diff$Change) * 1.2, max(prop_diff$Change) * 1.2)

print(p_diff)






