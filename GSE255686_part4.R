#############################选择组别145,重新进行亚型清洗########################
###########################提取monocytes #################################

# 方法1：直接通过重命名后的Ident提取
monocytes_new <- subset(monocytes, 
                        idents = c("Monocytes_1", "Monocytes_2", "Fibroblasts"))

# 查看提取后的细胞类型分布
table(Idents(monocytes_new))
#Monocytes_1 Monocytes_2 Fibroblasts 
#11247        4094        3581 

# 可视化提取后的亚群
DimPlot(monocytes_new, 
        reduction = "umap", 
        label = TRUE, 
        pt.size = 0.5) + 
  NoLegend()

# 保存图片
ggsave("monocytes_extracted.png",
       width = 4,
       height = 4,
       dpi = 600)

rm(monocytes)
monocytes<-monocytes_new
rm(monocytes_new)
############################重新进行单细胞基础分析###############################

# 计算线粒体基因比例
monocytes[["percent.mt"]] <- PercentageFeatureSet(
  monocytes, 
  pattern = "^mt-")

head(monocytes@meta.data)

# 可视化QC指标
VlnPlot(monocytes, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# 过滤低质量细胞
monocytes <- subset(monocytes,
                    subset = 
                      nFeature_RNA > 200 & 
                      nFeature_RNA < 8000 & 
                      percent.mt < 50)

#数据标准化
monocytes <- NormalizeData(monocytes,
                           normalization.method = "LogNormalize",
                           scale.factor = 10000)

# 特征选择(高变基因)
monocytes <- FindVariableFeatures(
  monocytes,
  selection.method = "vst", 
  nfeatures = 2000,
  mean.cutoff = c(0.1, 8),
  dispersion.cutoff = c(1, Inf)
)

# 绘制高变基因标记图
top20 <- head(VariableFeatures(monocytes), 50)
print(top20)
plot <- VariableFeaturePlot(monocytes)
LabelPoints(plot = plot, points = top20, repel = TRUE)
ggsave("Variable_genes_subset2.png", width = 7, height = 5)

# 数据缩放（建议检查高变基因是否被正确缩放）
monocytes <- ScaleData(monocytes, vars.to.regress = "percent.mt")

# PCA降维（建议检查PC热图）
monocytes <- RunPCA(monocytes, npcs = 30, verbose = FALSE)
elbow<- ElbowPlot(monocytes, ndims = 30)  # 选择PC数
ggsave("ElbowPlot_monocytes_subset2.png", elbow)

# 检查PC热图（重要基因驱动因素）
DimHeatmap(monocytes, dims = 1:15, cells = 500, balanced = TRUE)
ggsave("heatmap_subset2.png",
       width = 8,
       height = 9,
       dpi = 600)

# 构建KNN图
monocytes <- FindNeighbors(
  monocytes, 
  dims = 1:15 # 根据ElbowPlot选择主成分数
)

# 聚类（分辨率控制分群数量）尝试不同分辨率（0.2-1.2）
monocytes <- FindClusters(
  monocytes, 
  resolution = 0.2
)

# 运行UMAP（建议使用与FindNeighbors相同的dims）
monocytes <- RunUMAP(monocytes, dims = 1:15)  # 保持与聚类时相同的PC数

#check 3positive cells
DimPlot(monocytes,
        group.by = "seurat_clusters",  # 按亚型分组
        split.by = "coexpressed", 
        pt.size = 0.5,
        reduction = "umap",
        label = T,
        ncol = 2) +
  ggtitle("Distribution of Triple+ Cells by Subtype")



ggsave("Monocytes_subtype_umap_subset2_15_0.2.png",
       width = 8,
       height = 4,
       dpi = 600)

# 将time_point转换为因子，并明确指定顺序
monocytes$time_point <- factor(
  monocytes$time_point,
  levels = c("0h", "4h", "24h")  # 自定义顺序
)

# 重新画图（分面顺序会自动按因子水平排列）
DimPlot(monocytes,
        group.by = "coexpressed",
        split.by = "time_point", 
        pt.size = 0.5,
        cols = c("Other" = "gray90","Co-expressed"= "red"),
        order = "Co-expressed") +
  ggtitle("Triple+ Cells in Monocytes Subtypes (Time Series)") +
  theme(plot.title = element_text(hjust = 0.5))

# 保存
ggsave("triple_cells_by_custom_time_order_15_0.2_subset2.png", 
       width = 10, 
       height = 4,
       dpi = 600)


# 运行t-SNE（使用相同的PCs）
monocytes <- RunTSNE(monocytes, dims = 1:15, perplexity = 30)  # perplexity 可调整
DimPlot(monocytes, split.by = "coexpressed",pt.size = 0.5, reduction = "tsne", label = TRUE)
+ ggtitle("t-SNE")

ggsave("Monocytes_subtype_tsne_15_0.2_subset2.png",
       width = 8,
       height = 4,
       dpi = 600)


#保存数据等待后续分析
saveRDS(monocytes, file = "MonoMacNeut_without_48h_subset2.rds")

# 查找簇标记基因
cluster_markers <- FindAllMarkers(
  monocytes,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox")  # 默认Wilcoxon检验


# 过滤标记基因（p值校正）
top_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC) %>%
  filter(p_val_adj < 0.01)

top_markers
write.csv(top_markers, file = "monocyte_cluster_markers_subset2.csv", row.names = FALSE)



# 热图展示（使用筛选后的标记基因）
DoHeatmap(monocytes, features = top_markers$gene) + NoLegend()
ggsave("heatmap—topgenes10_subset2.png",
       width = 10,
       height = 12,
       dpi = 600)


#参考已知的数据库及发表文献（CellMarker及PanglaoDB等）
gene_list <- c("Ly6c2", "Sell", "Mmp8", "Dusp16", "G0s2",
               "Atrnl1", "F13a1", "Cd83", "Slc12a2", "Fabp4",
               "Ikzf3", "Tgfbr3", "Kit", "CD177", "Cd36", "Eno3", 
               "Tgm2", "Vegfa", "Fn1", "Spn", "Ccr2", 
               "Treml4", "Cx3cr1", "Siglec1","Itgax","Itgam")

marker_genes = c("Sell",
                 "H2-Ab1",
                 "Ly6c2",
                 "Nos2")
VlnPlot(monocytes, features =marker_genes, pt.size= 0)
# plot raw counts as well
VlnPlot(monocytes, features =marker_genes, pt.size= 0, slot = "counts", log = TRUE)

FeaturePlot(monocytes, features = marker_genes )

top10 <- all_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
DoHeatmap(monocytes, features = top10$gene) + NoLegend()

RidgePlot(monocytes, features = marker_genes )

DotPlot(monocytes, features = marker_genes ) + theme(axis.text.x = element_text(angle = 45,hjust=1))



################识别细胞亚型,该方法可以作为参考############################
#GTPannotation
# https://github.com/EddieLv/GPTCelltypeSXY
# installed on 20250507
#install.packages("remotes")
#remotes::install_github("EddieLv/apiSXY", force=T)
#remotes::install_github("EddieLv/GPTCelltypeSXY", force=T)

# Load packages
library(GPTCelltypeSXY)
library(apiSXY)

# 'sk-XXXX'是令牌，可以找数信院客服付费领取(或淘宝搜索'数信院生信服务器'购买)
# check tokens from website: http://sxygptcloud.com:3000/token
Sys.setenv(OPENAI_API_KEY = 'sk-an8iBMrULgWH7Wj5504fF9Ec9c4048A49624094176C2A557')
# backup key:    

# markers是一个list, 也可以是Seurat FindAllMarkers()出来的data.frame
#markers <- list("C0" = c("Ager", "Hopx", "Pdpn")) # 这里的例子为了方便是一个自定义list
markers <- top_markers
# model表示使用哪个大语言模型(可以是gpt4, gpt4o, gpt-4-turbo)
# tissuename表示你需要注释的组织/器官等，比如肺癌单细胞测序(scRNA data of lung cancer)、癌症类器官(organoids of cancer)等
res_10 <- gptcelltype(cluster_markers,
                      tissuename = "monocytes in inflammated skin",
                      model = 'gpt-4',
                      topgenenumber = 10)
res_20 <- gptcelltype(cluster_markers,
                      tissuename = "monocytes in inflammated skin",
                      model = 'gpt-4',
                      topgenenumber = 20)
res_50 <- gptcelltype(cluster_markers,
                      tissuename = "monocytes in inflammated skin",
                      model = 'gpt-4',
                      topgenenumber = 50)
res_all <- gptcelltype(cluster_markers,
                       tissuename = "monocytes in inflammated skin",
                       model = 'gpt-4')

########整理格式#############
library(tibble)

# 转换所有 res_* 对象
res_10_df <- enframe(res_10, name = "Cluster", value = "Mo_10")
res_20_df <- enframe(res_20, name = "Cluster", value = "Mo_20")
res_50_df <- enframe(res_50, name = "Cluster", value = "Mo_50")
res_all_df <- enframe(res_all, name = "Cluster", value = "Mo_all")


# 按 Cluster 合并所有表格
final_table <- reduce(
  list(
    res_10_df, res_20_df, res_50_df, res_all_df
  ),
  full_join,
  by = "Cluster"
)

# 按 Cluster 排序
final_table <- final_table %>% arrange(Cluster)
print(final_table)

library(openxlsx)
write.xlsx(final_table, "celltype_comparison_cluster_cell_subset2.xlsx")

####################这个结果不符合需求,无法进行精准的定义################



# 定义聚类ID与细胞类型的对应关系
cluster_cell_1 <- c(
  "0" = "Neutrophils",        # Cluster 0
  "1" = "Monocytes_1",        # Cluster 1
  "2" = "Macrophages",        # Cluster 2
  "3" = "Dendritic cells",    # Cluster 3
  "4" = "Monocytes_2",        # Cluster 4
  "5" = "Fibroblasts",        # Cluster 5
  "6" = "Langerhans cells"    # Cluster 6
)
#
# # 重命名聚类ID
# monocytes <- RenameIdents(monocytes, cluster_cell_1)
#
# table(Idents(monocytes))
#
#
# #Neutrophils         Monocytes_1         Macrophages     Dendritic cells
# #11382               11247               10133                5251
# #Monocytes_2         Fibroblasts    Langerhans cells             T Cells
# #4094                3581                1975                1449
# #Endothelial Cells       Keratinocytes Proliferating Cells
# #1146                 690                 329
#
# # 可视化重命名后的UMAP
# DimPlot(monocytes,
#         reduction = "umap",
#         label = TRUE,
#         pt.size = 0.5) +
#   NoLegend()
#
# # 保存图片
# ggsave("cluster_cell_1.png",
#        width = 5,
#        height = 5,
#        dpi = 600)
#
#
# saveRDS(monocytes, file = "MonoMacNeut_without_48h.rds")





############################标志基因的表达##############################
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

# 示例数据假设：
# - monocytes: Seurat对象，包含time_point和seurat_clusters列
# - gene_list: 目标基因列表

gene_list <- c("Ly6c2", "Sell", "Mmp8", "Dusp16", "G0s2",
               "Atrnl1", "F13a1", "Cd83", "Slc12a2", "Fabp4",
               "Ikzf3", "Tgfbr3", "Kit", "CD177", "Cd36", "Eno3", 
               "Tgm2", "Vegfa", "Fn1", "Spn", "Ccr2", 
               "Treml4", "Cx3cr1", "Siglec1","Itgax","Itgam")

# 创建输出目录
dir.create("gene_plots", showWarnings = FALSE)
dir.create("gene_stats", showWarnings = FALSE)

############可视化函数 （每个基因的UMAP + VlnPlot）
plot_gene_expression <- function(gene) {
  # 检查基因是否存在
  if (!gene %in% rownames(monocytes)) {
    message(paste("Gene", gene, "not found in monocytes. Skipping..."))
    return(NULL)
  }
  
  # UMAP按时间点分面
  p_umap <- FeaturePlot(monocytes,
                        features = gene,
                        split.by = "time_point",
                        order = TRUE,
                        cols = c("lightgrey", "red"),
                        ncol = 4) + 
    ggtitle(paste(gene, "Expression (UMAP)"))
  
  # VlnPlot按亚型和时间点分组
  p_vln <- VlnPlot(monocytes,
                   features = gene,
                   split.by = "time_point",
                   group.by = "seurat_clusters",
                   pt.size = 0.1,
                   ncol = 1) +
    ggtitle(paste(gene, "Expression by Subtype and Time"))
  
  # 组合图形
  p_combined <- p_umap / p_vln + 
    plot_layout(heights = c(1, 2))
  
  # 保存
  ggsave(paste0("gene_plots/", gene, "_expression.png"),
         plot = p_combined,
         width = 10,
         height = 8,
         dpi = 300)
  
  return(p_combined)
}

# 为所有基因画图
lapply(gene_list, plot_gene_expression)


###########3统计函数(表达量和表达比例)
calculate_gene_stats <- function(gene) {
  # 检查基因是否存在
  if (!gene %in% rownames(monocytes)) {
    return(data.frame(Gene = gene, Error = "Not found"))
  }
  
  # 计算统计量
  stats <- monocytes@meta.data %>%
    mutate(expression = FetchData(monocytes, vars = gene)[, 1]) %>%
    group_by(seurat_clusters, time_point) %>%
    summarise(
      gene = gene,
      median_expression = median(expression),
      mean_expression = mean(expression),
      expr_cell_ratio = sum(expression > 0) / n(),
      .groups = "drop"
    )
  
  # 保存统计结果
  write.csv(stats, paste0("gene_stats/", gene, "_stats.csv"), row.names = FALSE)
  
  return(stats)
}

# 为所有基因计算统计量
all_stats <- lapply(gene_list, calculate_gene_stats) %>%
  bind_rows()

# 保存汇总统计表
write.csv(all_stats, "gene_stats/all_genes_summary.csv", row.names = FALSE)

########################### 未标准的基因表达分布###########################  
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

# 1. 准备基因列表（已去重）
gene_list <- unique(c("Ly6c2", "Sell", "Mmp8", "Dusp16", "G0s2",
                      "Atrnl1", "F13a1", "Cd83", "Slc12a2", "Fabp4",
                      "Ikzf3", "Tgfbr3", "Kit", "CD177", "Cd36", "Eno3", 
                      "Itgax", "Tgm2", "Vegfa", "Fn1", "Spn", "Ccr2", 
                      "Treml4", "Cx3cr1", "Siglec1", "Itgax", "Itgam"))

# 2. 检查基因是否存在
gene_list <- intersect(gene_list, rownames(monocytes))
if(length(gene_list) == 0) stop("没有找到任何目标基因！")

# 3. 提取表达数据（仅保留时间和基因表达信息）
expr_data <- FetchData(monocytes, vars = c(gene_list, "time_point"))

# 4. 计算统计量（按时间点分组）
time_stats <- expr_data %>%
  pivot_longer(cols = all_of(gene_list),
               names_to = "gene",
               values_to = "expression") %>%
  group_by(gene, time_point) %>%
  summarise(
    mean_exp = median(expm1(expression)), # 反转换log-normalized数据
    pct_exp = median (expression > 0) * 100,
    cells = n(),
    .groups = "drop"
  )

# 5. 绘制三种关键图形

## 5.1 平均表达量热图（基因×时间点）
heatmap_data <- time_stats %>%
  select(gene, time_point, mean_exp) %>%
  pivot_wider(names_from = time_point, values_from = mean_exp) %>%
  column_to_rownames("gene")

p_heatmap <- pheatmap::pheatmap(
  heatmap_data,
  scale = "row",  # 按基因标准化
  color = viridis::viridis(100),
  main = "Median Gene Expression Across Time Points",
  fontsize_row = 8,
  fontsize_col = 10,
  cluster_cols = FALSE  # 保持时间顺序
)

## 5.2 表达变化曲线图
p_curves <- ggplot(time_stats, aes(x = time_point, y = mean_exp, 
                                   group = gene, color = gene)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_y_continuous(trans = "log10") +  # 对数坐标
  labs(x = "Time Point", y = "Median Expression (log10)") +
  theme_minimal() +
  theme(legend.position = "none") +  # 隐藏图例
  ggrepel::geom_text_repel(
    data = filter(time_stats, time_point == last(time_point)),
    aes(label = gene), 
    direction = "y",
    hjust = 0,
    segment.size = 0.2
  )

## 5.3 表达频率气泡图
p_bubble <- ggplot(time_stats, aes(x = time_point, y = gene, 
                                   size = pct_exp, color = mean_exp)) +
  geom_point(alpha = 0.8) +
  scale_size(range = c(2, 10)) +
  scale_color_viridis_c(option = "plasma") +
  labs(x = "Time Point", y = "Gene",
       size = "% Cells Expressing", 
       color = "Median Expression") +
  theme_minimal() +
  theme(axis.text.y = element_text(face = "italic"))

# 6. 保存图形
ggsave("expression_heatmap_median.png", p_heatmap, width = 8, height = 10, dpi = 300)
ggsave("expression_curves_median.png", p_curves, width = 8, height = 6, dpi = 300)
ggsave("expression_bubble_median.png", p_bubble, width = 8, height = 10, dpi = 300)

#差异表达分析
Idents(monocytes) <- "time_point"
time_markers <- FindAllMarkers(
  monocytes,
  features = gene_list,
  logfc.threshold = 0.25,
  only.pos = TRUE
)

write.csv(time_stats, "gene_expression_time_stats.csv", row.names = FALSE)

########################### 针对每个时间点单独生成并保存相对表达变化的热图########################### 

# 2. 设置时间点顺序
time_levels <- sort(unique(monocytes$time_point))
monocytes$time_point <- factor(monocytes$time_point, levels = time_levels)

# 3. 计算相对于基线(第一个时间点)的变化倍数
expr_data <- FetchData(monocytes, vars = c(gene_list, "time_point"))
baseline <- expr_data[monocytes$time_point == time_levels[1], ]

# 创建输出目录
dir.create("timepoint_foldchange_plots", showWarnings = FALSE)

# 4. 为每个时间点生成单独的热图
for (tp in time_levels[-1]) { # 跳过基线时间点
  # 计算当前时间点相对于基线的变化倍数
  fc_data <- sapply(gene_list, function(gene) {
    mean(expr_data[expr_data$time_point == tp, gene]) / 
      mean(baseline[, gene])
  })
  
  # 转换为数据框
  plot_data <- data.frame(
    gene = factor(gene_list, levels = gene_list), # 保持原始顺序
    log2_fold_change = log2(fc_data)
  )
  
  # 绘制热图
  p <- ggplot(plot_data, aes(x = 1, y = gene, fill = log2_fold_change)) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_gradient2(
      low = "blue", 
      mid = "white", 
      high = "red",
      midpoint = 0,
      limits = c(-2, 2),
      na.value = "grey50",
      name = "Log2 Fold Change"
    ) +
    geom_text(aes(label = round(log2_fold_change, 2)), 
              color = "black", size = 3) +
    labs(
      title = paste("Expression Change:", time_levels[1], "vs", tp),
      x = NULL,
      y = "Gene"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  # 保存图像
  ggsave(
    filename = paste0("timepoint_foldchange_plots/foldchange_", tp, ".png"),
    plot = p,
    width = 6,
    height = max(6, length(gene_list) * 0.3), # 动态调整高度
    dpi = 300
  )
  
  # 打印进度
  message("已保存: ", tp, " 的变化倍数热图")
}

# 5. 额外保存一个汇总所有时间点的热图
all_fc <- sapply(time_levels[-1], function(tp) {
  sapply(gene_list, function(gene) {
    mean(expr_data[expr_data$time_point == tp, gene]) / 
      mean(baseline[, gene])
  })
})

all_plot_data <- as.data.frame(all_fc) %>%
  mutate(gene = gene_list) %>%
  pivot_longer(cols = -gene, names_to = "time_point", values_to = "fold_change") %>%
  mutate(log2_fc = log2(fold_change))

p_summary <- ggplot(all_plot_data, aes(x = time_point, y = gene, fill = log2_fc)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = 0, limits = c(-2, 2), name = "Log2 FC"
  ) +
  geom_text(aes(label = round(log2_fc, 1)), size = 3, color = "black") +
  labs(
    title = paste("All Time Points vs", time_levels[1]),
    x = "Time Point",
    y = "Gene"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  "timepoint_foldchange_plots/all_timepoints_summary.png",
  p_summary,
  width = 8,
  height = max(8, length(gene_list) * 0.3),
  dpi = 300
)

#################################################################
library(Seurat)
library(dplyr)

# 1. 计算每个基因在不同时间点的变异系数(CV)
expr_data <- AverageExpression(monocytes, 
                               assays = "RNA",
                               features = gene_list,
                               group.by = "time_point")$RNA

# 计算变异系数（标准差/均值）
cv_data <- apply(expr_data, 1, function(x) sd(x)/mean(x))

# 2. 筛选最稳定的基因（CV最小）
stable_genes <- names(sort(cv_data)[1:10])  # 取CV最小的前10个基因

################################################################

# 计算每个基因的Z-score（按细胞标准化）
#对每个基因的表达值进行标准化（均值为0，标准差为1），使所有基因在同一量级比较：
expr_data <- FetchData(monocytes, vars = gene_list)
zscore_data <- t(scale(t(expr_data)))  # 转置后按行（基因）标准化

# 添加时间信息
zscore_data <- cbind(zscore_data, time_point = monocytes$time_point)

# 整理数据
zscore_long <- zscore_data %>%
  as.data.frame() %>%
  pivot_longer(cols = all_of(gene_list),
               names_to = "gene",
               values_to = "zscore") %>%
  group_by(gene, time_point) %>%
  summarise(mean_zscore = mean(zscore), .groups = "drop")

# 绘制标准化后的曲线
ggplot(zscore_long, aes(x = time_point, y = mean_zscore, group = gene, color = gene)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(x = "Time Point", y = "Z-score Normalized Expression", 
       title = "Gene Expression Trends (Z-score Normalized)") +
  theme_minimal() +
  theme(legend.position = "right") +
  ggrepel::geom_text_repel(
    data = filter(zscore_long, time_point == last(time_point)),
    aes(label = gene), 
    direction = "y",
    hjust = 0
  )

########方法2 Min-Max标准化（0-1范围）
# Min-Max标准化函数
minmax_scale <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}

# 应用标准化
normalized_data <- t(apply(expr_data, 1, minmax_scale))

# 方法3：相对表达变化（以基线时间为参照）
#以第一个时间点为基准，计算相对变化倍数：

# 确保时间点已排序
time_levels <- sort(unique(monocytes$time_point))
monocytes$time_point <- factor(monocytes$time_point, levels = time_levels)

# 计算相对于0h的变化倍数
expr_data <- FetchData(monocytes, vars = gene_list)
baseline <- expr_data[monocytes$time_point == time_levels[1], ]
fold_change <- sapply(gene_list, function(gene) {
  sapply(time_levels, function(tp) {
    mean(expr_data[monocytes$time_point == tp, gene]) / 
      mean(baseline[, gene])
  })
})

# 转换为长格式绘图
fold_change_long <- as.data.frame(fold_change) %>%
  mutate(time_point = time_levels) %>%
  pivot_longer(cols = -time_point, names_to = "gene", values_to = "fold_change")

# 绘制变化倍数热图
ggplot(fold_change_long, aes(x = time_point, y = gene, fill = log2(fold_change))) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                       midpoint = 0, limits = c(-2, 2)) +
  labs(x = "Time Point", y = "Gene", fill = "Log2 Fold Change",
       title = "Expression Change Relative to Baseline Time") +
  theme_minimal()

# 计算每个时间点的平均表达（已log标准化）
time_stats <- FetchData(monocytes, vars = c(gene_list, "time_point")) %>%
  pivot_longer(cols = all_of(gene_list),
               names_to = "gene",
               values_to = "expression") %>%
  group_by(gene, time_point) %>%
  summarise(mean_exp = mean(expression), .groups = "drop")



# 分面绘制每个基因的时间趋势
ggplot(time_stats, aes(x = time_point, y = mean_exp)) +
  geom_line(aes(group = 1), color = "steelblue", linewidth = 1) +
  geom_point(color = "red", size = 3) +
  facet_wrap(~gene, scales = "free_y", ncol = 4) +  # 每个基因独立y轴
  labs(x = "Time Point", y = "Mean Expression (log-normalized)",
       title = "Individual Gene Expression Trends Over Time") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("Individual Gene Expression Trends Over Time.png")


#
#####################################时间稳定性##############################################

# 获取所有时间点的平均表达量（按细胞亚型分组）
expr_data <- AverageExpression(monocytes, 
                               assays = "RNA",
                               features = gene_list,
                               group.by = c("time_point"))$RNA

# 定义稳定性计算函数
calculate_stability <- function(expr_matrix) {
  apply(expr_matrix, 1, function(x) {
    cv <- sd(x) / mean(x)  # 变异系数
    return(1 - cv)         # 稳定性得分（值越大越稳定）
  })
}

# 计算总体稳定性
stability_all <- calculate_stability(expr_data)

# 转换为数据框
stability_df <- data.frame(
  Gene = names(stability_all),
  Stability = stability_all,
  stringsAsFactors = FALSE
) %>%
  arrange(desc(Stability))         # 按稳定性排序

# 查看最稳定的基因
head(stability_df)

library(ComplexHeatmap)

# 选择Top10稳定基因
top_genes <- head(stability_df$Gene, 25)

# 获取标准化后的表达矩阵
scaled_data <- t(scale(t(expr_data[top_genes, 25])))

# 优化热图参数
hh <- Heatmap(
  scaled_data,
  name = "Z-score",
  col = colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 10, fontface = "italic"), # 基因名斜体
  column_names_gp = gpar(fontsize = 12),
  column_title = "Stable Gene Expression Across Time",
  column_title_gp = gpar(fontsize = 14, fontface = "bold"),
  heatmap_legend_param = list(
    title_position = "leftcenter-rot",
    legend_height = unit(4, "cm")))

dev.off()
draw(hh)
ggsave("gene_stability_heatmap.png", width = 12, height = 8)


###############################################################
library(ComplexHeatmap)
library(circlize)

# --- 1. 按稳定性排序基因 ---
# 确保 stability_df 已按 Stability 降序排序
stability_df <- stability_df[order(-stability_df$Stability), ]

# 提取排序后的基因列表
gene_order <- stability_df$Gene


# 调整矩阵行顺序
scaled_data_ordered <- scaled_data[gene_order, ]

# --- 3. 设置时间点顺序（假设时间列名为时间点名称）---
time_order <- c("0h", "4h", "24h", "48h") # 按实际时间顺序调整
scaled_data_ordered <- scaled_data_ordered[, time_order]

# --- 4. 绘制热图 ---
ht <- Heatmap(
  scaled_data_ordered,
  name = "Z-score",
  col = colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
  
  # 行列设置
  cluster_rows = FALSE,  # 禁用行聚类
  cluster_columns = FALSE, # 禁用列聚类
  row_order = gene_order, # 明确指定行顺序
  column_order = time_order, # 明确指定列顺序
  
  # 行名/列名样式
  row_names_gp = gpar(fontsize = 10, fontface = "italic"), # 基因名斜体
  column_names_gp = gpar(fontsize = 12),
  
  # 标题和图例
  column_title = "Gene Expression by Time (Ordered by Stability)",
  column_title_gp = gpar(fontsize = 14, fontface = "bold"),
  heatmap_legend_param = list(
    title_position = "leftcenter-rot",
    legend_width = unit(6, "cm"))
)

# --- 5. 保存结果 ---
pdf("Stability_Ordered_Heatmap.pdf", 
    width = 8 + ncol(scaled_data)*0.3, 
    height = 6 + nrow(scaled_data)*0.4)
draw(ht)
dev.off()

png("Stability_Ordered_Heatmap.png", 
    width = 2000, 
    height = 1200 + nrow(scaled_data)*40,
    res = 300)
draw(ht)
dev.off()


#######################
library(Seurat)

# 检查基因是否一致
common_genes <- intersect(rownames(sce1_triple), rownames(monocytes))
if (length(common_genes) < 1000) {
  warning("基因重叠数量不足，需进行整合分析！")
}

# 检查元数据字段兼容性
meta_cols <- intersect(colnames(sce1_triple@meta.data),
                       colnames(monocytes@meta.data))

# 为每个对象添加来源标签
sce1_triple$source <- "sce1_triple"
monocytes$source <- "monocytes"
# 方法 1：直接合并（适合相同实验设计）
merged_seurat <- merge(
  x = sce1_triple,
  y = monocytes,
  add.cell.ids = c("Triple", "Mono"),  # 添加细胞前缀
  project = "Combined_Project"
)

saveRDS(merged_seurat, "merged_seurat_object.rds")
# 检查细胞数量
cat("合并后总细胞数:", ncol(merged_seurat), "\n")

# 可视化检查
DimPlot(merged_seurat, 
        reduction = "harmony",  # 使用Harmony后的降维
        group.by = "source") +
  ggtitle("Batch Effect Correction")



















