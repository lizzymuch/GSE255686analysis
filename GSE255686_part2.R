
###########################提取monocytes #################################
monocytes <- subset(sce1, subset = singleR == "Monocytes")

# 验证提取结果
table(monocytes@meta.data[["singleR"]])  # 应100%为monocytes
table(monocytes@meta.data[["time_point"]])  # 检查各时间点的细胞数
head(monocytes@meta.data[, c("orig.ident", "singleR")], 5)

rm(sce1)
table(Idents(monocytes))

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
top20 <- head(VariableFeatures(monocytes), 20)
print(top20)
plot <- VariableFeaturePlot(monocytes)
LabelPoints(plot = plot, points = top20, repel = TRUE)
ggsave("Variable_genes.png", width = 10, height = 4)

# 数据缩放（建议检查高变基因是否被正确缩放）
monocytes <- ScaleData(monocytes, vars.to.regress = "percent.mt")

# PCA降维（建议检查PC热图）
monocytes <- RunPCA(monocytes, npcs = 50, verbose = FALSE)
elbow<- ElbowPlot(monocytes, ndims = 20)  # 选择PC数
ggsave("ElbowPlot_monocytes.png", elbow)

# 检查PC热图（重要基因驱动因素）
DimHeatmap(monocytes, dims = 1:20, cells = 500, balanced = TRUE)
ggsave("heatmap.png",
       width = 8,
       height = 8,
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

ggsave("Monocytes_subtype_umap_15_0.2.png",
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
ggsave("triple_cells_by_custom_time_order_15_0.2.png", 
       width = 10, 
       height = 4,
       dpi = 600)


# 运行t-SNE（使用相同的PCs）
monocytes <- RunTSNE(monocytes, dims = 1:15, perplexity = 30)  # perplexity 可调整
DimPlot(monocytes, split.by = "coexpressed",pt.size = 0.5, reduction = "tsne", label = TRUE)
+ ggtitle("t-SNE")

ggsave("Monocytes_subtype_tsne_15_0.2.png",
       width = 8,
       height = 4,
       dpi = 600)


#保存数据等待后续分析
saveRDS(monocytes, file = "MonoMacNeut_without_48h.rds")
