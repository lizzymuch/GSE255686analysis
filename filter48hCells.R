sce1 <- load("scRNA_harmony_with_time_annotation.Rdata")

############################# 数据预处理优化 ###############################

# 1. 更高效的向量化时间点映射（比循环快10倍）
time_mapping <- c(
  "28" = "0h", "32" = "0h", "36" = "0h", "40" = "0h", "44" = "0h", "48" = "0h",
  "29" = "4h", "33" = "4h", "37" = "4h", "41" = "4h", "45" = "4h", "49" = "4h",
  "30" = "24h", "34" = "24h", "38" = "24h", "42" = "24h", "46" = "24h", "50" = "24h",
  "31" = "48h", "35" = "48h", "39" = "48h", "43" = "48h", "47" = "48h", "51" = "48h"
)

# 2. 安全转换时间点（处理无效值）
sce1@meta.data$time_point <- ifelse(
  sce1@meta.data$orig.ident %in% names(time_mapping),
  time_mapping[as.character(sce1@meta.data$orig.ident)],
  NA_character_
)

# 3. 因子化处理（自动排序）
sce1@meta.data$time_point <- factor(
  sce1@meta.data$time_point,
  levels = c("0h", "4h", "24h", "48h")
)

# 4. 验证数据完整性
if(anyNA(sce1@meta.data$time_point)){
  warning("发现未映射的orig.ident: ", 
          paste(unique(sce1@meta.data$orig.ident[is.na(sce1@meta.data$time_point)]), 
                collapse = ", "))
}

# 5. 内存优化过滤（推荐方法）
if("48h" %in% levels(sce1@meta.data$time_point)){
  # 创建逻辑索引（避免临时对象）
  keep_cells <- sce1@meta.data$time_point != "48h"
  
  # 直接操作原始对象（最小化内存复制）
  sce1 <- sce1[, keep_cells]
  
  # 清除未使用的因子水平
  sce1@meta.data$time_point <- droplevels(sce1@meta.data$time_point)
} else {
  message("数据中未包含48h时间点")
}

# 6. 验证过滤结果
cat("过滤后各时间点细胞数:\n")
print(table(
  Timepoint = sce1@meta.data$time_point,
  useNA = "ifany"
))

############################# 三阳细胞的识别与标记###############################
# 查看基因是否存在于数据集中
c("Itgax", "Itgam", "Siglec1") %in% rownames(sce1)

# 提取目标基因表达
target_genes <- expression_matrix[c("Itgax", "Itgam", "Siglec1"), ]


expressed_cells <- colnames(sce1)[(
  GetAssayData(sce1, slot = "data")["Siglec1", ] > 0 &
    GetAssayData(sce1, slot = "data")["Itgax", ] > 0 &
    GetAssayData(sce1, slot = "data")["Itgam", ] > 0 #1.5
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

# 使用UMAP展示分布
DimPlot(sce1, 
        group.by = "coexpressed",
        cols = c("grey80", "red")) +
  ggtitle("Triple Positive Cells")

# 查看基因表达分布
FeaturePlot(sce1, 
            features = c("Siglec1", "Itgax", "Itgam"),
            blend = TRUE)

