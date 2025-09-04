# 加载必要的库
library(Seurat)
library(tidyverse)
library(patchwork)
library(ComplexHeatmap)
library(circlize)
library(ggpubr)
library(ggplot2)
library(RColorBrewer)
library(cowplot)
library(scales)
# 精简加载包并按功能分组
suppressPackageStartupMessages({
  # 核心分析包
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(purrr)
  
  # 可视化包
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
  library(cowplot)
  library("igraph")
  
  
  # 注释工具包
  library(SingleR)
  library(clustree)
})

# 设置全局参数
options(stringsAsFactors = FALSE)
set.seed(123)
PlotColor <- c(  "#4E79A7", "#A0CBE8", "#F28E2B", "#FFBE7D", "#F1CE63", 
                          "#B383B9", "#8CD17D",  "#E15759", "#499894", "#B6992D", 
                          "#86BCB6", "#FF9D9A", "#79706E", "#BAB0AC", "#D37295",
                          "#FABFD2", "#B07AA1", "#D4A6C8", "#9D7660", "#D7B5A6"
)


# 加载数据
sce1 <- readRDS("sce1_with_singleR_annotation_without_48h_reunited.rds")
# 确保当前active.ident是singleR结果
Idents(sce1) <- "singleR"

neuron <- readRDS("/data/s01016/Neurons_sce_annotated.rds")
# 确保当前active.ident是cell_type结果
Idents(neuron) <- "cell_type"

# 设置工作目录
setwd("/data/s01016/Aug19/")

# 保留原始细胞类型标注
sce1$original_annotation <- Idents(sce1)
neuron$original_annotation <- Idents(neuron)

check_gene_presence <- function(genes, dataset1, dataset2) {
  results <- data.frame(
    Gene = genes,
    In_sce1 = genes %in% rownames(dataset1),
    In_neuron = genes %in% rownames(dataset2)
  )
  results$In_both <- results$In_sce1 & results$In_neuron
  return(results)
}

#检查基因的存在
# 定义要检查的基因列表
#0622
genes_to_check <- c(
  "Tlr2", "Ybx1", "Tlr4", "Hsp90ab1", "Dnajb1", "Hsf1", "Hspa5", "Bag1", "Gps1",
  "Hsp90aa1", "Myh9", "Flot1", "Hspa1l", "Dynll1", "Amotl1", "Cops3", "Cops6", "Grb2", "Atp5a1",
  "Cops5", "Stoml2", "Dock7", "Lat", "Nckipsd", "Cops8", "Tespa1", "Cops4", "Basp1", "Epb41l2",
  "Themis", "Wdr6", "BC048507", "Cops7b", "Dcaf1", "Cops2", "Cops7a", "Tmod1", "Cops9", "Plcg1",
  "Amot", "Myd88", "Hspa8", "Dnaja4", "Stip1", "Hspa9", "Hikeshi", "Prkn", "Dnaja2", "Dnaja1",
  "Hmg20a", "Hspa1b", "Phf21b", "Hspa4", "Hspa4l", "Grap", "Hspa12a", "Hspb1", "Calr3", "Hspa12b",
  "Hspa2", "Pabpc1", "Ywhaz", "Hspa13", "Eif4g1", "Hnrnpd", "Hspa14", "Fkbp4", "Sirt1", "Fkbp5",
  "Stub1", "Rcor3", "Pgam1", "Eno2", "Vdac2", "Dnajc2", "Hspd1", "Lrp1", "Rcor2", "Timp2", "Alb",
  "Flvcr1", "Cd163", "Hp", "Lrp1", "Egfr", "Erbb4", "Egf", "Erbb3", "Cd44", "Cd9", "Nrd1", "Ereg",
  "Erbb2", "Areg", "Gpnmb", "Tspan3", "Ap2a2", "Sh3gl1", "Ap2m1", "Rhoa", "Ptk6", "Ap2b1", "Ubb",
  "Spry2", "Diaph1", "Ptpn11", "Pik3r1", "Sh3gl2", "Arhgef7", "Cbl", "Gm11808", "Eps15", "Reps2",
  "Matk", "Memo1", "Sh3gl3", "Sh3kbp1", "Cdc42", "Epn2", "Spry1", "Lrrk2", "Ap2a1", "Epn1", "Rps27a",
  "Stam2", "Plcg1", "Eps15l1", "Cltc", "Stam", "Clta", "Gab1", "Hgs", "Ubc", "Pik3ca", "Ap2s1", "Btc",
  "Epgn", "Itgb1", "Grb2", "Nrg1", "Ptk2", "Sos1", "Nrg2", "Shc1", "Tgfa", "Nrg3", "Il1r1", "Il1r2",
  "Il1b", "Il1a", "Gnrhr", "Gpr101", "Gapdh", "Ret", "Gfra4", "Gfral"
)


gene_report <- check_gene_presence(genes_to_check, sce1, neuron)
print(gene_report)

# 只保留两组共有的基因（避免后续分析错误）
common_genes <- intersect(rownames(sce1), rownames(neuron))
sce1 <- sce1[common_genes, ]
neuron <- neuron[common_genes, ]

# 1. 合并数据集并保留原始注释
# ------------------------------------------------------------
# 为每个数据集添加批次标识
sce1$batch <- "dataset1"
neuron$batch <- "dataset2"


# 合并数据集
combined <- merge(sce1, neuron, add.cell.ids = c("ds1", "ds2"))

Idents(combined) <- combined$original_annotation  # 使用原始注释

# 2. 数据预处理和批次校正
# ------------------------------------------------------------
# 标准化数据
combined <- NormalizeData(combined)

# 寻找高变基因
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 2000)

# 缩放数据
combined <- ScaleData(combined, features = rownames(combined))

# 批次校正 - 使用Harmony方法
library(harmony)
combined <- RunPCA(combined, npcs = 30, verbose = FALSE)
combined <- RunHarmony(combined, group.by.vars = "batch", reduction.use = "pca", 
                       dims.use = 1:20, project.dim = FALSE)

# 降维和聚类
combined <- RunUMAP(combined, reduction = "harmony", dims = 1:20)
combined <- FindNeighbors(combined, reduction = "harmony", dims = 1:20)
combined <- FindClusters(combined, resolution = 0.5)

Idents(combined) <-"original_annotation"

# 3. 可视化批次校正效果
# ------------------------------------------------------------
# 按批次可视化
p1 <- DimPlot(combined, reduction = "umap", group.by = "batch", pt.size = 0.1) +
  ggtitle("Batch correction with Harmony")

# 按原始细胞类型可视化
p2 <- DimPlot(combined, reduction = "umap", group.by = "original_annotation", 
              pt.size = 0.1, label = TRUE, repel = TRUE) +
  ggtitle("Cell types after integration")

# 保存可视化结果
ggsave("batch_correction.png", plot = p1, width = 8, height = 6)
ggsave("cell_types_after_integration.png", plot = p2, width = 10, height = 8)

# 5. 保存整合后的数据集
#saveRDS(combined, file = "integrated_dataset_with_annotations.rds")

# 4. 绘制基因表达气泡图
#10 缺失的基因: BC048507, Dcaf1, Prkn, Alb, Flvcr1, Nrg2, Gpr101, Gfral 
genes_to_check <- c(
  "Tlr2", "Ybx1", "Tlr4", "Hsp90ab1", "Dnajb1", "Hsf1", "Hspa5", "Bag1", "Gps1",
  "Hsp90aa1", "Myh9", "Flot1", "Hspa1l", "Dynll1", "Amotl1", "Cops3", "Cops6", "Grb2", "Atp5a1",
  "Cops5", "Stoml2", "Dock7", "Lat", "Nckipsd", "Cops8", "Tespa1", "Cops4", "Basp1", "Epb41l2",
  "Themis", "Wdr6", "BC048507", "Cops7b", "Dcaf1", "Cops2", "Cops7a", "Tmod1", "Cops9", "Plcg1",
  "Amot", "Myd88", "Hspa8", "Dnaja4", "Stip1", "Hspa9", "Hikeshi", "Prkn", "Dnaja2", "Dnaja1",
  "Hmg20a", "Hspa1b", "Phf21b", "Hspa4", "Hspa4l", "Grap", "Hspa12a", "Hspb1", "Calr3", "Hspa12b",
  "Hspa2", "Pabpc1", "Ywhaz", "Hspa13", "Eif4g1", "Hnrnpd", "Hspa14", "Fkbp4", "Sirt1", "Fkbp5",
  "Stub1", "Rcor3", "Pgam1", "Eno2", "Vdac2", "Dnajc2", "Hspd1", "Lrp1", "Rcor2", "Timp2", "Alb",
  "Flvcr1", "Cd163", "Hp", "Lrp1", "Egfr", "Erbb4", "Egf", "Erbb3", "Cd44", "Cd9", "Nrd1", "Ereg",
  "Erbb2", "Areg", "Gpnmb", "Tspan3", "Ap2a2", "Sh3gl1", "Ap2m1", "Rhoa", "Ptk6", "Ap2b1", "Ubb",
  "Spry2", "Diaph1", "Ptpn11", "Pik3r1", "Sh3gl2", "Arhgef7", "Cbl", "Gm11808", "Eps15", "Reps2",
  "Matk", "Memo1", "Sh3gl3", "Sh3kbp1", "Cdc42", "Epn2", "Spry1", "Lrrk2", "Ap2a1", "Epn1", "Rps27a",
  "Stam2", "Plcg1", "Eps15l1", "Cltc", "Stam", "Clta", "Gab1", "Hgs", "Ubc", "Pik3ca", "Ap2s1", "Btc",
  "Epgn", "Itgb1", "Grb2", "Nrg1", "Ptk2", "Sos1", "Nrg2", "Shc1", "Tgfa", "Nrg3", "Il1r1", "Il1r2",
  "Il1b", "Il1a", "Gnrhr", "Gpr101", "Gapdh", "Ret", "Gfra4", "Gfral"
)

#去除重复基因
genes_to_check <- unique(genes_to_check)

# 检查基因是否存在
existing_genes <- genes_to_check[genes_to_check %in% rownames(combined)]
missing_genes <- genes_to_check[!genes_to_check %in% rownames(combined)]

cat("存在的基因:", paste(existing_genes, collapse = ", "), "\n")
cat("缺失的基因:", paste(missing_genes, collapse = ", "), "\n")

# 如果需要修正基因
genes_to_check[genes_to_check == "BC048507"] <- "Gm6767"  # 替换登录号为标准符号
genes_to_check <- genes_to_check[gene_to_check != "node2"]  # 移除无效符号

# 定义您想要的细胞类型顺序
desired_order_list <- unique(combined@active.ident)

desired_order_list

desired_order_combi <- c("Macrophages", "Monocytes", "Neutrophils", "Dendritic cells",
                         "Basophils", "Mast cells", "T cells", "B cells", 
                         "PEP1", "PEP2", "NP", "cLTMR1") 

desired_order_combi <- unique(combined@active.ident)


# 创建子集对象，移除Othercells分组
combi_subset <- subset(combined, idents = desired_order_combi)


# 设置细胞类型顺序（因子水平）
combi_subset@active.ident <- factor(combi_subset@active.ident, levels = desired_order_combi)


# 创建气泡图（保持基因指定顺序）
dot_plot <- DotPlot(combi_subset,
                    #features = existing_genes,  # 只使用存在的基因
                    features = expression_df$Gene,  # 使用排序后的基因顺序
                    #group.by = "combi_subset@active.ident",
                    cols = c("lightgrey", "#E64B35FF"),
                    dot.scale = 6,                 # 点的大小
                    scale = TRUE,                  # 按基因缩放表达值
                    cluster.idents = F) +   # 不聚类细胞类型，保持原始顺序
  theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12, face = "italic"),  # 基因名斜体
        legend.text = element_text(size = 12),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
  labs(title = "Gene Expression in Integrated Dataset",
       y = "Cell Types",
       x = "Genes") +
  coord_flip() 

# 保存气泡图
print(dot_plot)
ggsave("combined_gene_dotplot_0819.png", plot = dot_plot, width = 9, height = 35)
ggsave("combined_gene_dotplot_0819.pdf", plot = dot_plot, width = 9, height = 35)


# 按在巨噬细胞中的平均表达降序排序
macrophage_order <- genes_to_check[order(
  combi_subset@assays$RNA@meta.data["Macrophages", genes_to_check],
  decreasing = TRUE
)]

##################################  按照所有细胞表达排序高效计算方法（适合100+基因）
exp_data <- LayerData(combi_subset, layer = "data")
existing_genes <- intersect(genes_to_check, rownames(exp_data))

# 使用矩阵运算提高效率
gene_subset <- exp_data[existing_genes, ]
avg_exp <- Matrix::rowMeans(gene_subset)

# 创建排序后的数据框
expression_df <- data.frame(
  Gene = names(avg_exp),
  AvgExpression = as.vector(avg_exp)
) %>% 
  arrange(desc(AvgExpression)) %>%
  mutate(Rank = 1:n())

# 创建气泡图（保持基因指定顺序）
dot_plot <- DotPlot(combi_subset,
                    #features = existing_genes,  # 只使用存在的基因
                    features = expression_df$Gene,  # 使用排序后的基因顺序
                    #group.by = "combi_subset@active.ident",
                    cols = c("lightgrey", "#E64B35FF"),
                    dot.scale = 6,                 # 点的大小
                    scale = TRUE,                  # 按基因缩放表达值
                    cluster.idents = F) +   # 不聚类细胞类型，保持原始顺序
  theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12, face = "italic"),  # 基因名斜体
        legend.text = element_text(size = 12),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
  labs(title = "Gene Expression in Integrated Dataset",
       y = "Cell Types",
       x = "Genes") +
  coord_flip() 

# 保存气泡图
print(dot_plot)
ggsave("combined_gene_dotplot_0819_ExpressionOrder.png", plot = dot_plot, width = 9, height = 35)
ggsave("combined_gene_dotplot_0819_ExpressionOrder.pdf", plot = dot_plot, width = 9, height = 35)
  
             
# 加载必要的包
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)  # 用于热图聚类

# 提取基因表达矩阵（使用log-normalized数据）
exp_data <- LayerData(combi_subset, layer = "data")

# 确保只使用存在的基因
existing_genes <- intersect(genes_to_check, rownames(exp_data))

# 计算每个细胞类型的平均表达
avg_exp <- AverageExpression(
  combi_subset,
  assays = "RNA",
  layer = "data",
  features = existing_genes,
  group.by = "cell_type"
)$RNA

# 对表达矩阵进行Z-score标准化（按行）
scaled_avg <- t(scale(t(avg_exp)))

# 使用层次聚类对基因和细胞类型进行聚类
gene_cluster <- hclust(dist(scaled_avg), method = "complete")
cell_cluster <- hclust(dist(t(scaled_avg)), method = "complete")

# 获取聚类后的基因顺序
gene_order <- rownames(scaled_avg)[gene_cluster$order]

# 获取聚类后的细胞类型顺序
cell_order <- colnames(scaled_avg)[cell_cluster$order]

# 在Seurat对象中设置新的细胞类型顺序
combi_subset$celltype_clustered <- factor(
  as.character(combi_subset$cell_type),
  levels = cell_order
)

# 创建点图（使用聚类后的基因和细胞类型顺序）
dot_plot_clustered <- DotPlot(
  combi_subset,
  features = gene_order,  # 使用聚类后的基因顺序
  #group.by = "celltype_clustered",  # 使用聚类后的细胞类型
  cols = c("lightgrey", "#E64B35FF"),
  dot.scale = 6,
  scale = TRUE,
  cluster.idents = FALSE  # 禁止自动聚类
) + 
  theme(
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10, face = "italic"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  labs(
    title = "Clustered Gene Expression by Cell Type",
    y = "Cell Types",
    x = "Genes") +
  coord_flip() 

# 保存聚类点图
print(dot_plot_clustered)
ggsave("clustered_dotplot_0819.png", plot = dot_plot_clustered, width = 10, height = 35)

# 可选：创建热图展示聚类结果
heatmap_plot <- pheatmap(
  scaled_avg,
  cluster_rows = gene_cluster,
  cluster_cols = cell_cluster,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 10,
  treeheight_row = 20,
  treeheight_col = 20,
  main = "Gene Expression Clustering"
)

# 保存热图
ggsave("clustered_heatmap_1:4.png", plot = heatmap_plot, width = 4, height = 16)
ggsave("clustered_heatmap_1:4.pdf", plot = heatmap_plot, width = 4, height = 16)
ggsave("clustered_heatmap_1:3.png", plot = heatmap_plot, width = 5, height = 16)
ggsave("clustered_heatmap_1:3.pdf", plot = heatmap_plot, width = 5, height = 16)


# 可选：创建热图展示聚类结果
heatmap_plot <- pheatmap(
  scaled_avg,
  cluster_rows = cell_cluster,
  cluster_cols = gene_cluster,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  show_rownames = TRUE,
  show_colnames = F,
  fontsize_row = 8,
  fontsize_col = 10,
  treeheight_row = 20,
  treeheight_col = 20,
  main = "Gene Expression Clustering"
)

# 保存热图
ggsave("clustered_heatmap_1:4.png", plot = heatmap_plot, width = 4, height = 16)
ggsave("clustered_heatmap_1:4.pdf", plot = heatmap_plot, width = 4, height = 16)
ggsave("clustered_heatmap_1:3.png", plot = heatmap_plot, width = 5, height = 16)
ggsave("clustered_heatmap_1:3.pdf", plot = heatmap_plot, width = 5, height = 16)

# 保存聚类结果
# 基因聚类树
write.csv(data.frame(
  Gene = gene_order,
  ClusterOrder = 1:length(gene_order)
), "gene_cluster_order.csv", row.names = FALSE)

# 细胞类型聚类树
write.csv(data.frame(
  CellType = cell_order,
  ClusterOrder = 1:length(cell_order)
), "celltype_cluster_order.csv", row.names = FALSE)


# 转置表达矩阵（行=细胞类型，列=基因）
transposed_avg <- t(scaled_avg)

# 创建热图（横坐标=基因，纵坐标=细胞类型）
heatmap_plot <- pheatmap(
  transposed_avg,  # 使用转置后的矩阵
  cluster_rows = cell_cluster,  # 细胞类型聚类
  cluster_cols = gene_cluster,  # 基因聚类
  color = colorRampPalette(c("blue", "white", "red"))(100),
  show_rownames = T,
  show_colnames = F,
  fontsize_row = 7,   # 细胞类型标签大小
  fontsize_col = 7,    # 基因标签大小
  treeheight_row = 15, # 细胞类型聚类树高度
  treeheight_col = 20, # 基因聚类树高度
  main = "Gene Expression Clustering (Genes on X-axis)",
  angle_col = 90,      # 基因标签倾斜45度
  gaps_col = seq(10, ncol(transposed_avg), by = 10),  # 每10个基因添加间隔
  silent = FALSE
)

# 保存热图（多种尺寸）
ggsave("clustered_heatmap_genes_x.png", 
       plot = heatmap_plot, 
       width = 18,  # 增加宽度以适应基因
       height = 4)  # 减少高度

ggsave("clustered_heatmap_genes_x.pdf", 
       plot = heatmap_plot, 
       width = 18, 
       height = 4)

# 保存热图（多种尺寸）
ggsave("clustered_heatmap_genes_NoGeneName3.png", 
       plot = heatmap_plot, 
       width = 7,  # 增加宽度以适应基因
       height = 2)  # 减少高度

ggsave("clustered_heatmap_genes_NoGeneName3.pdf", 
       plot = heatmap_plot, 
       width = 7, 
       height = 2)




