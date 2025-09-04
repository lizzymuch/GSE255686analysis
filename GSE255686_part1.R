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

# 设置工作目录
#setwd("/Users/liyi/Documents/01wenjie/Mar08/")

# 加载数据
#load("Subset_Cells_2group.Rdata")
sce1 <- readRDS("sce1_with_singleR_annotation_without_48h.rds")

#######################不重新降维分析,直接分析标记基因##########################
# 计算线粒体基因比例
sce1[["percent.mt"]] <- PercentageFeatureSet(
  sce1, 
  pattern = "^mt-")

head(sce1@meta.data)

# 可视化QC指标
VlnPlot(sce1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# 过滤低质量细胞
sce1 <- subset(sce1,
                     subset = 
                      nFeature_RNA > 200 & 
                      nFeature_RNA < 8000 & 
                      percent.mt < 50)

#数据标准化
sce1 <- NormalizeData(sce1,
                           normalization.method = "LogNormalize",
                           scale.factor = 10000)

# 特征选择(高变基因)
sce1 <- FindVariableFeatures(
  sce1,
  selection.method = "vst", 
  nfeatures = 2000,
  mean.cutoff = c(0.1, 8),
  dispersion.cutoff = c(1, Inf)
)

# 绘制高变基因标记图
top20 <- head(VariableFeatures(sce1), 20)
print(top20)
plot <- VariableFeaturePlot(sce1)
LabelPoints(plot = plot, points = top20, repel = TRUE)
ggsave("Variable_genes.png", width = 10, height = 4)

# 数据缩放（建议检查高变基因是否被正确缩放）
sce1 <- ScaleData(sce1, vars.to.regress = "percent.mt")

# PCA降维（建议检查PC热图）
sce1 <- RunPCA(sce1, npcs = 50, verbose = FALSE)
elbow<- ElbowPlot(sce1, ndims = 50)  # 选择PC数
ggsave("ElbowPlot_sce1.png", elbow)

# 检查PC热图（重要基因驱动因素）
DimHeatmap(sce1, dims = 1:17, cells = 500, balanced = TRUE)
ggsave("heatmap.png",
       width = 8,
       height = 8,
       dpi = 600)

# 构建KNN图
sce1 <- FindNeighbors(
  sce1, 
  dims = 1:17 # 根据ElbowPlot选择主成分数
)

# 聚类（分辨率控制分群数量）尝试不同分辨率（0.2-1.2）
sce1 <- FindClusters(
  sce1, 
  resolution = 0.2
)

# 运行UMAP（建议使用与FindNeighbors相同的dims）
sce1 <- RunUMAP(sce1, dims = 1:17)  # 保持与聚类时相同的PC数

#check 3positive cells
DimPlot(sce1,
        group.by = "seurat_clusters",  # 按亚型分组
        split.by = "coexpressed", 
        pt.size = 0.5,
        reduction = "umap",
        label = T,
        ncol = 2) +
  ggtitle("Distribution of Triple+ Cells by Subtype")

ggsave("sce1_subtype_umap_17_0.2.png",
       width = 8,
       height = 4,
       dpi = 600)

# 将time_point转换为因子，并明确指定顺序
sce1$time_point <- factor(
  sce1$time_point,
  levels = c("0h", "4h", "24h")  # 自定义顺序
)

# 重新画图（分面顺序会自动按因子水平排列）
DimPlot(sce1,
        group.by = "coexpressed",
        split.by = "time_point", 
        pt.size = 0.5,
        cols = c("Other" = "gray90","Co-expressed"= "red"),
        order = "Co-expressed") +
  ggtitle("Triple+ Cells in sce1 Subtypes (Time Series)") +
  theme(plot.title = element_text(hjust = 0.5))

# 保存
ggsave("triple_cells_by_custom_time_order_15_0.2.png", 
       width = 10, 
       height = 4,
       dpi = 600)


# 运行t-SNE（使用相同的PCs）
sce1 <- RunTSNE(sce1, 
                reduction = "pca",
                dims = 1:17)  # perplexity 可调整

DimPlot(sce1, 
        split.by = "coexpressed",
        pt.size = 0.5, 
        reduction = "tsne", 
        label = TRUE)
+ ggtitle("t-SNE")

ggsave("sce1_subtype_tsne_17_0.2.png",
       width = 8,
       height = 4,
      dpi = 600)




# 查找簇标记基因
cluster_markers <- FindAllMarkers(
  sce1,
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
write.csv(top_markers, file = "monocyte_top_markers.csv", row.names = FALSE)
write.csv(cluster_markers, file = "monocyte_cluster_markers.csv", row.names = FALSE)


# 热图展示（使用筛选后的标记基因）
p1 <- DoHeatmap(sce1, features = top_markers$gene) + NoLegend()
ggsave("heatmap—topgenes10.png",
       p1,
       width = 8,
       height = 15,
       dpi = 600)




################识别细胞亚型############################
#GTPannotation
# https://github.com/EddieLv/GPTCelltypeSXY
# installed on 20250507
install.packages("remotes")
remotes::install_github("EddieLv/apiSXY", force=T)
remotes::install_github("EddieLv/GPTCelltypeSXY", force=T)

# Load packages
library(GPTCelltypeSXY)
library(apiSXY)

# 'sk-XXXX'是令牌，可以找数信院客服付费领取(或淘宝搜索'数信院生信服务器'购买)
# check tokens from website: http://sxygptcloud.com:3000/token
Sys.setenv(OPENAI_API_KEY = 'sk-an8iBMrULgWH7Wj5504fF9Ec9c4048A49624094176C2A557')
# backup key:    sk-RTE5BVb7biqS7AtYEf61D2DfF420443f9bFe2e4f575d634b

# markers是一个list, 也可以是Seurat FindAllMarkers()出来的data.frame
#markers <- list("C0" = c("Ager", "Hopx", "Pdpn")) # 这里的例子为了方便是一个自定义list
markers_list <- cluster_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  arrange(p_val_adj) %>%
  slice_head(n = 10) %>%  # 取每个cluster前10个基因
  summarise(genes = list(gene)) %>%
  deframe()  
# 转换为命名列表
# model表示使用哪个大语言模型(可以是gpt4, gpt4o, gpt-4-turbo)
# tissuename表示你需要注释的组织/器官等，比如肺癌单细胞测序(scRNA data of lung cancer)、癌症类器官(organoids of cancer)等
res_10 <- gptcelltype(cluster_markers,
                      tissuename = "inflamted skin immune cells", 
                      model = 'gpt-4',
                      topgenenumber = 10) 

res_20 <- gptcelltype(cluster_markers, 
                      tissuename = "inflamted skin immune cells", 
                      model = 'gpt-4',
                      topgenenumber = 20) 

res_50 <- gptcelltype(cluster_markers, 
                      tissuename = "inflamted skin immune cells", 
                      model = 'gpt-4',
                      topgenenumber = 50) 

res_all <- gptcelltype(cluster_markers, 
                       tissuename = "inflamted skin immune cells", 
                       model = 'gpt-4') 

res_10_2 <- gptcelltype(cluster_markers, 
                            tissuename = "inflamted skin tissue", 
                            model = 'gpt-4',
                            topgenenumber = 10) 

res_20_2 <- gptcelltype(cluster_markers, 
                            tissuename = "inflamted skin tissue", 
                            model = 'gpt-4',
                            topgenenumber = 20) 

res_50_2 <- gptcelltype(cluster_markers, 
                            tissuename = "inflamted skin tissue", 
                            model = 'gpt-4',
                            topgenenumber = 50) 

res_all_2 <- gptcelltype(cluster_markers, 
                             tissuename = "inflamted skin tissue", 
                             model = 'gpt-4') 

########整理格式#############
library(tibble)

# 示例：转换 res_10
res_10_df <- enframe(res_10, name = "Cluster", value = "InfSkinImmuneCells_10")
res_20_df <- enframe(res_20, name = "Cluster", value = "InfSkinImmuneCells_20")
res_50_df <- enframe(res_50, name = "Cluster", value = "InfSkinImmuneCells_50")
res_all_df <- enframe(res_all, name = "Cluster", value = "InfSkinImmuneCells_all")

res_10_blood_df <- enframe(res_10_2, name = "Cluster", value = "InfSkin_10")
res_20_blood_df <- enframe(res_20_2, name = "Cluster", value = "InfSkin_20")
res_50_blood_df <- enframe(res_50_2, name = "Cluster", value = "InfSkin_50")
res_all_blood_df <- enframe(res_all_2, name = "Cluster", value = "InfSkin_all")

library(dplyr)

# 按 Cluster 合并所有表格
final_table <- reduce(
  list(
    res_10_df, res_20_df, res_50_df, res_all_df,
    res_10_blood_df, res_20_blood_df, res_50_blood_df, res_all_blood_df
  ),
  full_join,
  by = "Cluster"
)

# 按 Cluster 排序
final_table <- final_table %>% arrange(Cluster)
print(final_table)

library(openxlsx)
write.xlsx(final_table, "celltype_comparison_cluster_cell_1.xlsx")


# 可以跳过这一步直接用res定义聚类ID与细胞类型的对应关系
cluster_cell_1 <- c(
  "0" = "Neutrophils",        # Cluster 0
  "1" = "sce1_1",        # Cluster 1
  "2" = "Macrophages",        # Cluster 2
  "3" = "Dendritic cells",    # Cluster 3
  "4" = "sce1_2",        # Cluster 4
  "5" = "Fibroblasts",        # Cluster 5
  "6" = "Langerhans cells",   # Cluster 6
  "7" = "T Cells",            # Cluster 7
  "8" = "Endothelial Cells",  # Cluster 8
  "9" = "Keratinocytes",      # Cluster 9
  "10" = "Proliferating Cells" # Cluster 10
)

# 重命名聚类ID
#sce1 <- RenameIdents(sce1, cluster_cell_1)
sce1 <- RenameIdents(sce1, res_10)

# 将注释结果存入metadata（推荐）
sce1$Cluster_17_0.5_anno <- Idents(sce1)
sce1$seurat_clusters <- Idents(sce1)

num_tab <- table(Idents(sce1))

num_tab
# Macrophages       Neutrophils  Dendritic Cells         Mast Cells           T Cells 
# 28694             14415              7992              6445             11299 
# Langerhans Cells      Mitotic Cells   Epidermal Cells       Fibroblasts   Dendritic Cells 
# 2676               720               574               459               212 


freq_tab <- prop.table(x= num_tab)
freq_tab
# Macrophages       Neutrophils  Dendritic Cells         Mast Cells           T Cells 
# 0.390468933       0.196159813       0.108755409       0.087703780       0.153757178 
# Langerhans Cells      Mitotic Cells   Epidermal Cells       Fibroblasts   Dendritic Cells 
# 0.036415099       0.009797785       0.007811012       0.006246088       0.002884903 

bar1 <-barplot(height=freq_tab, width=1, xlim=c(0,5), col=c(1:10), legend= rownames(freq_tab), xlab="")
ggsave("barplot—subtype_freuqtab.png",
       bar1,
       width = 8,
       height = 15,
       dpi = 600)

#Neutrophils         sce1_1         Macrophages     Dendritic cells 
#11382               11247               10133                5251 
#sce1_2         Fibroblasts    Langerhans cells             T Cells 
#4094                3581                1975                1449 
#Endothelial Cells       Keratinocytes Proliferating Cells 
#1146                 690                 329 

# 重新画图（分面顺序会自动按因子水平排列）
DimPlot(sce1,
        split.by = "coexpressed",
        pt.size = 0.5,
        label = T,
        repel = T,
        order = "Co-expressed") +
  ggtitle("Triple+ Cells in sce1 Subtypes (Time Series)") +
  theme(plot.title = element_text(hjust = 0.5))

# 保存
ggsave("triple_cells_by_annotation_15_0.2.png", 
       width = 10, 
       height = 4,
       dpi = 600)


# 可视化重命名后的UMAP
DimPlot(sce1, 
        reduction = "tsne", 
        label = TRUE, 
        pt.size = 0.5) + 
  NoLegend()

# 保存图片
ggsave("cluster_cell_1_tsne.png",
       width = 5,
       height = 5,
       dpi = 600)


# 统计三阳性细胞数量
table(sce1@meta.data$coexpressed)
table(sce1@meta.data$time_point)

# 2. 统计三阳性细胞数量（修正版）
celltype_coexp_counts <- sce1@meta.data %>%
  filter(coexpressed == "Co-expressed") %>%
  group_by(seurat_clusters, time_point) %>%
  summarise(coexp_count = n(), .groups = 'drop') %>%
  complete(seurat_clusters, time_point, fill = list(coexp_count = 0))

# 创建更易读的宽表格格式
counts_wide <- celltype_coexp_counts %>%
  pivot_wider(
    names_from = time_point, 
    values_from = coexp_count,
    names_sort = TRUE  # 确保时间点按顺序排列
  )

# 打印并保存宽表格
print(counts_wide)


saveRDS(sce1, file = "MonoMacNeut_without_48h.rds")









############################细胞marker基因展示##################################################
feature1 <- c('CD79A','MS4A1','HLA-DQA1','HLA-DQB1','CD14','VCAN','CD3D','IL7R','CLEC10A','GP9')
# 堆叠小提琴图
VlnPlot(PRO, features= feature1, stack = TRUE, flip = T, fill.by='ident')

# 气泡图
DotPlot(object = PRO, features=feature1, cluster.idents=T) + theme(axis.text.x = element_text(angle = 45,hjust=1))

# 分类型气泡图
feature2 <- list(Bcell = c("CD19","CD79A","CD79B","MS4A1"),
                 Mono = c("CD14","VCAN","FCN1"),
                 Tcell = c("CD3D","CD3E","CD3G","IL7R","TRAC","TRGC2","TRDC", "CD8A", "CD8B", "CD4"),
                 DC = c("HLA-DQA1", "HLA-DQB1", "HLA-DRB3","CLEC10A","CLEC9A"),
                 platelet = c("GP9","PF4") )
DotPlot(object = PRO, features=feature2, cluster.idents=T) + theme(axis.text.x = element_text(angle = 45,hjust=1) )

#############################重新注释#############################################
# 计算线粒体基因比例
sce1[["percent.mt"]] <- PercentageFeatureSet(sce1, pattern = "^mt-")

# 可视化QC指标（过滤前）
VlnPlot(sce1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# 过滤低质量细胞
sce1 <- subset(sce1, 
               subset = nFeature_RNA > 200 & 
                 nFeature_RNA < 8000 & 
                 percent.mt < 50)

# 数据标准化
sce1 <- NormalizeData(sce1,
                      normalization.method = "LogNormalize",
                      scale.factor = 10000)

# 特征选择（2000高变基因）
sce1 <- FindVariableFeatures(
  sce1,
  selection.method = "vst", 
  nfeatures = 4000
)

# 绘制高变基因标记图
top20 <- head(VariableFeatures(sce1), 20)
plot <- VariableFeaturePlot(sce1)
LabelPoints(plot = plot, points = top20, repel = TRUE)
ggsave("Variable_genes.png", width = 8, height = 6)

# 数据缩放（回归线粒体基因影响）
sce1 <- ScaleData(sce1, vars.to.regress = "percent.mt")

# PCA降维（使用60个主成分）
sce1 <- RunPCA(sce1, 
               features = VariableFeatures(sce1), 
               npcs = 30, 
               verbose = FALSE)

# 主成分评估
ElbowPlot(sce1, ndims = 30) + 
  geom_vline(xintercept = 20, linetype = 2, color = "red")
ggsave("ElbowPlot.png")

# 使用60个PC进行后续分析
# 细胞聚类（分辨率设为1，使用Louvain算法）
sce1 <- FindNeighbors(sce1, dims = 1:20)
sce1 <- FindClusters(sce1, 
                     resolution = 0.2,  # 关键参数调整
                     algorithm = "Louvain")   # 明确指定Louvain算法

# UMAP可视化
sce1 <- RunUMAP(sce1, dims = 1:20)
DimPlot(sce1, label = TRUE) + 
  ggtitle("Cell clusters (resolution 2)")
ggsave("UMAP_clusters.png", width = 8, height = 6)

# 运行t-SNE（使用相同的PCs）
sce1 <- RunTSNE(sce1, dims = 1:20, perplexity = 30)  # perplexity 可调整
DimPlot(sce1, split.by = "coexpressed",pt.size = 0.5, reduction = "tsne", label = TRUE)
+ ggtitle("t-SNE")

ggsave("sce1_subtype_tsne_15_0.2_subset2.png",
       width = 8,
       height = 4,
       dpi = 600)






























#############################Data Process###############################

# 定义时间点映射规则 "48h" = c("31", "35", "39", "43", "47", "51")
time_mapping <- list(
  "0h"  = c("28", "32", "36", "40", "44", "48"),
  "4h"  = c("29", "33", "37", "41", "45", "49"),
  "24h" = c("30", "34", "38", "42", "46", "50")
)

# 在metadata中创建新列time_point
sce1@meta.data$time_mapping <- NA  # 初始化列

# 根据映射规则填充时间标签
for (time in names(time_mapping)) {
  sce1@meta.data$time_point[sce1@meta.data[["orig.ident"]] %in% time_mapping[[time]]] <- time
}

# 检查结果
table(sce1@meta.data$time_point, useNA = "ifany")

# 查看前6个样本的orig.ident和time_point
head(sce1@meta.data[c("orig.ident", "time_point")])

# 统计各时间点的细胞数
table(sce1@meta.data$time_point)

# 将time_point转换为有序因子
sce1@meta.data$time_point <- factor(
  sce1@meta.data$time_point,
  levels = c("0h", "4h", "24h")  # 强制指定顺序
)

# 验证因子水平
levels(sce1@meta.data$time_point)
# 正确应输出: [1] "0h"  "4h"  "24h"

##############去掉48h的数据 (内存不够) 筛选不同时间点操作
#sce1<- subset(sce1, subset = time_point != "48h")

############################检测并提取三阳细胞###########################
# 获取表达所有三个基因的细胞
expressed_cells <- colnames(sce1)[(
  GetAssayData(sce1, slot = "data")["Siglec1", ] > 0 &
    GetAssayData(sce1, slot = "data")["Itgax", ] > 0 &
    GetAssayData(sce1, slot = "data")["Itgam", ] > 1.5
)]

# 添加三阳性标记到元数据
sce1@meta.data$coexpressed <- ifelse(
  colnames(sce1) %in% expressed_cells,
  "Co-expressed",
  "Other"
)

# 统计三阳性细胞数量
table(sce1@meta.data$coexpressed)
table(sce1@meta.data$time_point)
sce1_triple <- subset(sce1, cells = expressed_cells)

# 2. 统计三阳性细胞数量（修正版）
celltype_coexp_counts <- sce1@meta.data %>%
  filter(coexpressed == "Co-expressed") %>%
  group_by(seurat_clusters, time_point) %>%
  summarise(coexp_count = n(), .groups = 'drop') %>%
  complete(seurat_clusters, time_point, fill = list(coexp_count = 0))

# 创建更易读的宽表格格式
counts_wide <- celltype_coexp_counts %>%
  pivot_wider(
    names_from = time_point, 
    values_from = coexp_count,
    names_sort = TRUE  # 确保时间点按顺序排列
  )

# 打印并保存宽表格
print(counts_wide)

# 假设：
# - sce1_triple: 三阳细胞的Seurat对象
# - sce1: 已分亚型的单核细胞Seurat对象（含4个亚型）

# 提取三阳细胞中属于sce1的细胞ID
triple_sce1_cells <- intersect(
  colnames(sce1_triple),
  colnames(sce1)
)

###########################Umap Plot for all time#####################################

# 获取所有细胞类型（排除可能的NA）
cell_types <- na.omit(unique(sce1@meta.data[["singleR"]]))
n_types <- length(cell_types)

# 全局配色方案（与单时间点图一致）
celltype_colors <- hue_pal(l = 70, c = 100)(n_types)  # 固定饱和度/亮度
names(celltype_colors) <- cell_types
background_color <- "#F0F0F0"  # 浅灰色背景
  

DimPlot(sce1,
                 group.by = "seurat_clusters", # group.by = "singleR"
                 cols = celltype_colors,  # 使用全局配色
                 pt.size = 0.5,
                 label = TRUE,
                 label.size = 5,
                 repel = TRUE) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10, color = "black", family = "Arial"),
    axis.title = element_text(size = 12, face = "bold", family = "Arial"),
    legend.text = element_text(size = 9, family = "Arial"),
    legend.title = element_blank(),
    legend.position = "right",
    legend.key.size = unit(0.4, "cm")
  )

# 保存
ggsave("Figure_UMAP_AllTime.pdf", 
       plot = p_all,
       width = 8, height = 6, 
       device = cairo_pdf)  # 矢量图


#保存数据等待后续分析
#saveRDS(sce1, file = "MonoMacNeut_without_48h_subset2.rds")
















