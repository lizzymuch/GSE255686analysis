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
  # options(
  #   repos = c(
  #     igraph = 'https://igraph.r-universe.dev',
  #     CRAN = 'https://cloud.r-project.org'
  #   )
  # )
  # install.packages('igraph')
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


PlotColor_2 <- c("#479D88", "#3C77AF", "#6CB8D2", "#415284", 
                        "#AECDE1", "#EE934E", "#9B5B33", "#E15759",
                        "#B383B9", "#8FA4AE", "#F5D2A8", "#C6307C",
                        "#59A14F", "#B6992D", "#D55640")
                        
#加载文件
setwd("/Users/liyi/Documents/01wenjie/Mar16/")

sce1 <- readRDS("sce1_with_singleR_annotation_without_48h_reunited.rds")
neuron <- readRDS("/Users/liyi/Documents/01wenjie/neuron/Neurons_sce_annotated.rds")
# 确保当前active.ident是singleR结果
Idents(neuron) <- "cell_type"


cluster_markers_jiajia <- read.csv("/Users/liyi/Documents/01wenjie/Mar08/dims17_without48h/all.markers.csv")

####################画一些标志性基因##################################
feature_plot <- FeaturePlot(
  sce1, 
  features = c("Siglec1", "Itgax", "Itgam"), 
  split.by = "time_point",
  ncol = 4,
  pt.size = 0.01,
  combine = TRUE
)

feature_plot

# 保存宽幅图片
ggsave("FeaturePlot_3Pgenes_allcelltype.png", feature_plot, 
       width = 8, height = 8, dpi = 300)
ggsave("FeaturePlot_3Pgenes_allcelltype.pdf", feature_plot, 
       width = 8, height = 8, dpi = 300)


#other genes
#" Egfr","Tgfbr2",
#检查基因的存在
# 定义要检查的基因列表
genes_to_check <- c("Tlr2", "Tlr4","Cd40","Cd36","Lrp1","Cd163",
                    "Egfr", "Il1r1","Il1r2","Gnrhr", "Tgfbr2") 

genes_to_check <- c("Tgfbr2", "Gnrhr", "Il1r2", "Il1r1", "Egfr", 
                    "Cd163", "Lrp1", "Cd36", "Cd40", "Tlr4", "Tlr2")
# 方法1：直接检查基因是否存在
existing_genes <- genes_to_check[genes_to_check %in% rownames(sce1)]
missing_genes <- genes_to_check[!genes_to_check %in% rownames(sce1)]

cat("存在的基因:", paste(existing_genes, collapse = ", "), "\n")
cat("缺失的基因:", paste(missing_genes, collapse = ", "), "\n")

#两个基因共表达
FeaturePlot(sce1, pt.size = 0.01, 
            features = c("Egfr", "Tgfbr2"),order = T, blend = TRUE)

#基因表达气泡图
DotPlot(sce1,
        features = genes_to_check,
        cols = c("lightgrey", "#E64B35FF"),  # 颜色梯度：灰→红
        cluster.idents = T) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.text = element_text(size = 9),
        plot.title = element_text(hjust = 0.5, face = "bold")) +
  labs(title = "Gene Expression") +
  coord_flip()  

ggsave("Multiple_gene_dotplot.png", width = 6, height = 5)
ggsave("Multiple_gene_dotplot.pdf", width = 6, height = 5)



# neuron 基因表达气泡图
# 方法1：直接检查基因是否存在
existing_genes <- genes_to_check[genes_to_check %in% rownames(neuron)]
missing_genes <- genes_to_check[!genes_to_check %in% rownames(neuron)]

cat("存在的基因:", paste(existing_genes, collapse = ", "), "\n")
cat("缺失的基因:", paste(missing_genes, collapse = ", "), "\n")

DotPlot(neuron,
        features = genes_to_check,
        #cols = c("lightgrey", "#E64B35FF"),  # 颜色梯度：灰→红
        cols = c("lightgrey","#C6307C"),
        cluster.idents = T) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.text = element_text(size = 9),
        plot.title = element_text(hjust = 0.5, face = "bold")) +
  labs(title = "Gene Expression") +
  coord_flip()  

ggsave("Multiple_gene_dotplot_neuron_2.png", width = 5.5, height = 5)
ggsave("Multiple_gene_dotplot_neuron_2.pdf", width = 5.5, height = 5)


#scCustomize 多基因联合密度图
# BiocManager::install("Nebulosa")
library(Nebulosa)
# 绘制一个基因PTPRC
p000 <- plot_density(sce1, features = "Egfr", joint = F, reduction = "umap",
                     adjust = 1,
                     size = 1,
                     shape = 16)
p000
ggsave("DensityPlot_allcelltype_gene_Egfr.png", p000, 
       width = 6.5, height = 6, dpi = 300)


# 循环处理每个基因
for (current_gene in genes_to_check) {
  # 绘制一个基因的PTPRC
  p_current <- plot_density(sce1, features = current_gene, joint = F, reduction = "umap",
                            adjust = 1,
                            size = 1,
                            shape = 16)
  
  # 保存图像
  ggsave(paste0("DensityPlot_allcelltype_gene_", current_gene, ".png"), p_current, 
         width = 6.5, height = 6, dpi = 300)
  
  # 提示当前处理的基因
  print(paste("已处理基因:", current_gene, "并生成图像"))
}


# 定义要检查的基因列表
genes_for_multiplot <- c("Egfr", "Tgfbr2", "Il1r1",
                    "Lrp1", "Cd36",  "Cd40", 
                    "Tlr2", "Tlr4", "Cd163", "Gnrhr")

# 同时绘制多个基因,每个基因单列图
# 美化密度图用于发表
p3 <- plot_density(sce1, genes_for_multiplot, 
                   combine = TRUE,
                   joint = F) +
  
  # 1. 使用简洁主题
  theme_classic(base_size = 12) +
  
  # 2. 增强坐标轴和标签
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),  # 居中加粗标题
    axis.title = element_text(face = "bold", size = 12),  # 坐标轴标题加粗
    axis.text = element_text(color = "black", size = 10),  # 坐标轴文本
    legend.title = element_text(face = "bold"),  # 图例标题加粗
  ) +
  
  # 4. 添加数据点扰动避免重叠
  geom_point(alpha = 0.2, size = 1, position = position_jitter(width = 0.05)) 

p3 

# 保存高分辨率图片 (可选)
ggsave("gene_density_plot.png", p3, 
       width = 16, height = 10, 
       dpi = 300, bg = "white")


ggsave("gene_density_plot.pdf", p3, 
       width = 16, height = 10, 
       dpi = 300, bg = "white")



#双基因
p111 <- plot_density(sce1, 
                     features = c("Egfr", "Tgfbr2","Il1r1","Lrp1", "Cd36",  "Cd40","Tlr2", "Tlr4", "Cd163"),
                     combine = T,
                     joint = T)

p111

# 保存图像
ggsave("DensityPlot_allcelltype_genes_9.png", p111, 
       width = 30, height = 25, dpi = 300)

ggsave("DensityPlot_allcelltype_genes_9.pdf", p111, 
       width = 30, height = 25, dpi = 300)


#多基因
p222 <- plot_density(sce1, 
                     features = genes_for_multiplot,
                     joint = T)
p222

ggsave("DensityPlot_allcelltype_genes_all.png", p222, 
       width = 30, height = 25, dpi = 300)

ggsave("DensityPlot_allcelltype_genes_all.pdf", p222, 
       width = 30, height = 25, dpi = 300)


# combine = FALSE 只保留两个基因都表达的区域,这里可以同时展示两个基因都表达的地方：
p4 <- plot_density(sce.all.int, c("Egfr", "Tgfbr2"), joint = TRUE,combine = FALSE) 
p4
p000 + p111 + p222



# 创建高质量的FeaturePlot
feature_plot <- FeaturePlot(
  sce1, 
  features = c("Gnrhr"), 
  pt.size = 0.01,  # 增大点大小提高可见性
  combine = TRUE,
  order = TRUE,   # 高表达点在上方
  cols = rev(brewer.pal(n = 5, name = "PuOr"))# 使用更专业的颜色方案
) +
  # 添加出版级格式设置
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    strip.text = element_text(size = 10, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    aspect.ratio = 1  # 保持正方形比例
  )

# 保存宽幅图片
ggsave("FeaturePlot_allcelltype_gene_Gnrhr.png", feature_plot, 
       width = 6, height = 6, dpi = 300)

ggsave("FeaturePlot_allcelltype_gene1.pdf", feature_plot, 
       width = 6, height = 6, dpi = 300)


# 方法2：详细查看每个基因的表达情况
for(gene in genes_to_check) {
  if(gene %in% rownames(sce1)) {
    # 计算表达该基因的细胞比例
    expr_percent <- mean(GetAssayData(sce1, assay = "RNA", slot = "counts")[gene, ] > 0) * 100
    avg_expr <- mean(GetAssayData(sce1, assay = "RNA", slot = "data")[gene, ])
    
    cat(sprintf("基因 %s 存在: %.1f%% 细胞表达，平均表达量: %.3f\n", 
                gene, expr_percent, avg_expr))
  } else {
    cat(sprintf("基因 %s 不存在\n", gene))
  }
}









# 提取每个cluster的前10个标记基因（按校正p值排序）
top_10_markers <- cluster_markers_jiajia %>%
  group_by(cluster) %>%  # 按cluster分组
  filter(p_val_adj < 0.05) %>%  # 筛选显著基因
  arrange(p_val_adj, .by_group = TRUE) %>%  # 按校正p值排序
  slice_head(n = 10) %>%  # 取前10个基因
  ungroup()

# 转换为命名列表格式（cluster为名称，基因向量为值）

markers_list <- top_10_markers %>%
  group_by(cluster) %>%
  summarise(genes = list(gene)) %>%
  deframe()

# 验证数据结构（正确示例）
str(markers_list)

# 五、注释流程增强 ----------------------------------------------------------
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

# 转换为命名列表
# model表示使用哪个大语言模型(可以是gpt4, gpt4o, gpt-4-turbo)
# tissuename表示你需要注释的组织/器官等，比如肺癌单细胞测序(scRNA data of lung cancer)、癌症类器官(organoids of cancer)等
res_10 <- gptcelltype(markers_list,
                      tissuename = "inflamted skin immune cells", 
                      model = 'gpt-4',
                      topgenenumber = 10) 

res_10

# B cells                 Basophils                        DC 
# "B cells  "             "Basophils  "       "Dendritic cells  " 
# Fibroblasts                       ILC               Macrophages 
# "Fibroblasts  "               "T cells  "           "Macrophages  " 
# Mast cells                 Monocytes               Neutrophils 
# "Mast cells  " "Monocytes/Macrophages  "           "Neutrophils  " 
# T cells                       Tgd 
# "T cells  "   "Proliferating cells  " 

res_10[[8]] <- "Monocytes"

# > res_10
# B cells               Basophils                      DC             Fibroblasts 
# "B cells  "           "Basophils  "     "Dendritic cells  "         "Fibroblasts  " 
# ILC             Macrophages              Mast cells               Monocytes 
# "T cells  "         "Macrophages  "          "Mast cells  "             "Monocytes" 
# Neutrophils                 T cells                     Tgd 
# "Neutrophils  "             "T cells  " "Proliferating cells  " 

# 确保当前active.ident是singleR结果
Idents(sce1) <- "singleR"

# 定义更规范的注释映射（包含空格和大小写处理）
cluster_cell <- c(
  "B cells"       = "B cells",
  "Basophils"     = "Basophils", 
  "DC"            = "Dendritic cells",
  "Fibroblasts"   = "Fibroblasts",
  "ILC"           = "T cells",  # ILC通常归类为T细胞亚群
  "Macrophages"   = "Macrophages",
  "Mast cells"    = "Mast cells",
  "Monocytes"     = "Monocytes",
  "Neutrophils"   = "Neutrophils",
  "T cells"       = "T cells",
  "Tgd"           = "Proliferating Cells"  # γδ T细胞通常归类为T细胞
)

# 安全重命名（检查未映射的cluster）
all_clusters <- levels(Idents(sce1))
unmapped <- setdiff(all_clusters, names(cluster_cell))

if(length(unmapped) > 0){
  warning("以下cluster未定义映射关系: ", paste(unmapped, collapse = ", "))
  cluster_cell[unmapped] <- paste0("Unclassified_", unmapped)  # 自动补充
}

# 执行重命名
sce1 <- RenameIdents(sce1, cluster_cell)

# 验证结果
celltype_counts <- table(Idents(sce1))
print("重命名后细胞类型统计:")
print(celltype_counts)

# B cells           Basophils     Dendritic cells         Fibroblasts 
# 208                 170                5691                 528 
# T cells         Macrophages          Mast cells           Monocytes 
# 10232               23095                6470               14405 
# Neutrophils Proliferating Cells 
# 12312                 375 


# 可视化检查
DimPlot(sce1, label = TRUE, repel = TRUE) + 
  ggtitle("Cell Type Annotations")

sce1@meta.data$cell_type <- as.factor(cluster_cell[as.character(Idents(sce1))])


# 创建高质量分面UMAP图
nature_umap <- DimPlot(
  sce1,
  # split.by = "coexpressed", 
  pt.size = 0.3,  # 适当放大点尺寸（矢量图缩放时保持清晰）
  alpha = 0.6,     # 增加透明度显示密度差异
  label = TRUE,
  label.size = 4,  # 标签字号（配合theme调整）
  repel = TRUE,
  ncol = 2,
  cols = PlotColor,  # 使用预定义色板
  raster = FALSE   # 禁用栅格化保持矢量特性
) +
  ggtitle("") +    # 移除默认标题
  theme_cowplot(font_size = 10) +  # 专业期刊常用主题
  labs(x = "umap 1", y = "umap 2") +  # 明确坐标轴含义
  theme(
    legend.position = "right",       # 右侧垂直图例
    legend.title = element_blank(),  # 隐藏图例标题
    legend.key.size = unit(5, "mm"), # 紧凑图例样式
    strip.background = element_blank(),  # 移除分面标题背景
    strip.text = element_text(size = 12, face = "bold"),  # 分面标签样式
    axis.line = element_line(linewidth = 0.5),  # 精细坐标轴线
    axis.ticks = element_line(linewidth = 0.5)   # 精细刻度线
  )

nature_umap

# 保存为矢量图（Nature推荐格式）
ggsave("Figure2_CellTypeDistribution.pdf",
       plot = nature_umap,
       width = 13,      # 单位：cm（Nature单栏宽度9cm, 双栏 18cm, 长度17cm）
       height = 10,
       units = "cm",
       device = cairo_pdf)  # 确保字体嵌入

# 保存为矢量图（Nature推荐格式）
ggsave("Figure2_CellTypeDistribution.png",
       plot = nature_umap,
       width = 13,      # 单位：cm（Nature单栏宽度18cm）
       height = 10,
       units = "cm")  # 确保字体嵌入



# 创建高质量分面UMAP图
nature_umap <- DimPlot(
  sce1,
  split.by = "coexpressed", 
  pt.size = 0.3,  # 适当放大点尺寸（矢量图缩放时保持清晰）
  alpha = 0.6,     # 增加透明度显示密度差异
  label = TRUE,
  label.size = 4,  # 标签字号（配合theme调整）
  repel = TRUE,
  ncol = 2,
  cols = PlotColor,  # 使用预定义色板
  raster = FALSE   # 禁用栅格化保持矢量特性
) +
  ggtitle("") +    # 移除默认标题
  theme_cowplot(font_size = 10) +  # 专业期刊常用主题
  labs(x = "umap 1", y = "umap 2") +  # 明确坐标轴含义
  theme(
    legend.position = "right",       # 右侧垂直图例
    legend.title = element_blank(),  # 隐藏图例标题
    legend.key.size = unit(3, "mm"), # 紧凑图例样式
    strip.background = element_blank(),  # 移除分面标题背景
    strip.text = element_text(size = 9, face = "bold"),  # 分面标签样式
    axis.line = element_line(linewidth = 0.5),  # 精细坐标轴线
    axis.ticks = element_line(linewidth = 0.5)   # 精细刻度线
  )

nature_umap

# 保存为矢量图（Nature推荐格式）
ggsave("Figure2_3P_CellTypeDistribution.pdf",
       plot = nature_umap,
       width = 20,      # 单位：cm（Nature单栏宽度9cm, 双栏 18cm, 长度17cm）
       height = 10,
       units = "cm",
       device = cairo_pdf)  # 确保字体嵌入

# 保存为矢量图（Nature推荐格式）
ggsave("Figure2_3P_CellTypeDistribution.png",
       plot = nature_umap,
       width = 20,      # 单位：cm（Nature单栏宽度18cm）
       height = 10,
       units = "cm")  # 确保字体嵌入

#################箱线图画出三阳基因的表达情况###############
library(ggplot2)
# 提取表达数据
data <- FetchData(sce1, vars = c("Siglec1", "Itgax", "Itgam", "cell_type"))

# 转换为长格式
library(tidyr)
data_long <- pivot_longer(data, cols = -cell_type, names_to = "gene")

# 绘制箱线图
ggplot(data_long, aes(x = cell_type, y = value, fill = cell_type)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~gene, ncol = 3) +
  scale_fill_manual(values = palette) +
  theme_minimal() +
  labs(x = "", y = "Expression Level")



ggplot(data_long, aes(x = cell_type, y = value, fill = cell_type)) +
  # 核心箱线图参数
  geom_boxplot(
    width = 0.6,                # 箱体宽度
    outlier.size = 1,           # 异常点大小
    outlier.color = "gray40",   # 异常点颜色
    color = "black",            # 箱线边框色
    lwd = 0.4                   # 边框粗细
  ) +
  # 分面显示基因（自动适应列数）
  facet_wrap(~gene, ncol = 3) + 
  # 颜色与主题设置
  scale_fill_manual(values = palette) +  # 使用预设配色
  labs(x = NULL, y = "Expression Level") + 
  theme_classic(base_size = 12) +        # 经典白底主题
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10), # X轴文字
    axis.title.y = element_text(face = "bold", size = 12),         # Y轴标题
    strip.text = element_text(face = "italic", size = 11),        # 基因名斜体
    legend.position = "none"              # 移除图例（通过X轴标签识别分组）
  )

ggsave("boxplot_alltypes_3Pgenes.png", width = 10, height = 5,dpi = 300)
ggsave("boxplot_alltypes_3Pgenes.pdf", width = 10, height = 5)


##################统计三阳细胞##################
# 1. 更高效的向量化时间点映射（比循环快10倍）
time_mapping <- c(
  "28" = "0h", "32" = "0h", "36" = "0h", "40" = "0h", "44" = "0h", "48" = "0h",
  "29" = "4h", "33" = "4h", "37" = "4h", "41" = "4h", "45" = "4h", "49" = "4h",
  "30" = "24h", "34" = "24h", "38" = "24h", "42" = "24h", "46" = "24h", "50" = "24h"
 # "31" = "48h", "35" = "48h", "39" = "48h", "43" = "48h", "47" = "48h", "51" = "48h"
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
  levels = c("0h", "4h", "24h")
)

# 4. 验证数据完整性
if(anyNA(sce1@meta.data$time_point)){
  warning("发现未映射的orig.ident: ", 
          paste(unique(sce1@meta.data$orig.ident[is.na(sce1@meta.data$time_point)]), 
                collapse = ", "))
}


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
table(sce1@meta.data$coexpressed, sce1@meta.data$time_point)

# 0h    4h   24h
# Co-expressed    4    18   75
# Other        21243 25917 26229

scRNA_triple <- subset(sce1, cells = expressed_cells)

# 2. 统计三阳性细胞数量（修正版）
celltype_coexp_counts <- sce1@meta.data %>%
  filter(coexpressed == "Co-expressed") %>%
  group_by(cell_type, time_point) %>%
  summarise(coexp_count = n(), .groups = 'drop') %>%
  complete(cell_type, time_point, fill = list(coexp_count = 0))

# 创建更易读的宽表格格式
counts_wide <- celltype_coexp_counts %>%
  pivot_wider(
    names_from = time_point, 
    values_from = coexp_count,
    names_sort = TRUE  # 确保时间点按顺序排列
  )

# 打印并保存宽表格
print(counts_wide)

# A tibble: 10 × 4
# cell_type            `0h`  `4h` `24h`
# <fct>               <int> <int> <int>
#   1 B cells               0     0     0
# 2 Basophils               0     0     0
# 3 Dendritic cells         0     0     0
# 4 Fibroblasts             0     0     0
# 5 T cells                 0     0     0
# 6 Macrophages             3     3    12
# 7 Mast cells              0     0     1
# 8 Monocytes               1    12    55
# 9 Neutrophils             0     3     7
# 10 Proliferating Cells     0     0     0


###########################三样细胞cytoTRACE分化轨迹#################################
# 提取三阳细胞子集
sce_coexp <- subset(sce1, subset = coexpressed == "Co-expressed")

# 获取表达矩阵（推荐使用原始counts）
count_matrix <- GetAssayData(sce_coexp, assay = "RNA", slot = "counts")

# 转换为数据框并设置基因名为首列
cyto_csv <- data.frame(
  Gene = rownames(count_matrix),  # 第一列必须命名为Gene
  as.matrix(count_matrix),        # 后续列为细胞表达值
  check.names = FALSE             # 保留特殊符号(如CD8+)
)

# 确保基因名唯一（重要！）
cyto_csv$Gene <- make.unique(cyto_csv$Gene)

# 保存为无压缩CSV
write.csv(cyto_csv, 
          file = "CytoTRACE_input.csv", 
          row.names = FALSE,   # 不保存行号
          quote = FALSE)       # 禁用引号（避免格式错误）

# 验证前3行（在R中直接查看）
cat("文件前3行预览:\n")
head(cyto_csv, 3)

# 转换为数据框（行=基因，列=细胞）
df_export <- as.data.frame(as.matrix(count_matrix))
df_export <- tibble::rownames_to_column(df_export, var = "Gene")

# 检查数据规模
message("细胞数: ", ncol(df_export)-1, "\n基因数: ", nrow(df_export))

# 导出为压缩TSV（节省空间）
output_file <- "CytoTRACE_input_coexpressed.tsv.gz"
data.table::fwrite(df_export, 
                   file = output_file,
                   sep = "\t",
                   row.names = FALSE,
                   quote = FALSE,
                   compress = "gzip")

# 验证文件大小
file_size <- file.info(output_file)$size / 1024^3  # 转换为GB
if (file_size < 2.5) {
  message("文件已生成: ", output_file, " (", round(file_size, 2), " GB)")
} else {
  message("文件超过2.5GB，需使用方案B")
}


#网页上传
###########################画三阳折线图#################################
library(ggplot2)
library(dplyr)
library(tidyr)


# 自定义颜色色板（按您提供的顺序）
palette <- c("#4E79A7", "#A0CBE8", "#F28E2B", "#FFBE7D", "#F1CE63",
                      "#B383B9","#8CD17D",  "#E15759", "#499894", "#B6992D")
                      
# 1. 首先获取所有存在的细胞类型（过滤前）
all_cell_types <- levels(factor(celltype_coexp_counts$cell_type))

# 2. 为所有细胞类型创建颜色映射（即使之后会被过滤）
color_mapping <- setNames(palette[1:length(all_cell_types)], all_cell_types)

# 3. 数据处理（保持原始过滤逻辑）
plot_data <- celltype_coexp_counts %>%
  mutate(
    time_point = factor(time_point, levels = c("0h", "4h", "24h")),
    cell_type = factor(cell_type, levels = all_cell_types) # 保持原始因子水平
  ) %>%
  filter(coexp_count > 0) %>% 
  # 计算比例
  mutate(percentage = round(coexp_count/as.numeric(table(sce1@meta.data$time_point)[time_point])*100, 2))

# 4. 绘图（确保颜色正确映射）
p <- ggplot(plot_data, 
            aes(x = time_point, y = coexp_count, 
                group = cell_type, color = cell_type)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  # 关键修改：使用预先建立的颜色映射
  scale_color_manual(
    name = "Cell Type",
    values = color_mapping,
    breaks = all_cell_types, # 显示所有类型（即使数据中被过滤）
    drop = FALSE # 防止ggplot丢弃未使用的因子水平
  ) +
  # 改进的标注（自动适应数据点）
  geom_text(
    aes(label = paste0(coexp_count)),#, "\n(", percentage, "%)")),
    vjust = -0.8,
    size = 3.5,
    show.legend = FALSE
  ) +
  labs(
    title = "Triple Positive Cells Over Time",
    x = "Time Point",
    y = "Cell Count"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  ) +
  coord_cartesian(ylim = c(0, max(plot_data$coexp_count) * 1.3)) # 为标注留空间

# 保存图形
ggsave("triple_positive_cells_color_corrected.pdf", p, width = 5, height = 5)
ggsave("triple_positive_cells_color_corrected.png", p, width = 5, height = 5, dpi = 300)

########################################
saveRDS(sce1, "sce1_with_singleR_annotation_without_48h_reunited.rds")

# 将time_point转换为因子，并明确指定顺序
sce1$time_point <- factor(
  sce1$time_point,
  levels = c("0h", "4h", "24h")  # 自定义顺序
)

library(Seurat)
library(ggplot2)
library(scales) # 用于科学计数法显示

# 设置Nature风格参数
nature_style <- function() {
  theme_classic(base_size = 7) + # Nature通常要求6-8pt字号
    theme(
      plot.title = element_text(hjust = 0.5, size = 8, face = "bold"),
      axis.line = element_line(linewidth = 0.25),
      axis.ticks = element_line(linewidth = 0.25),
      axis.text = element_text(size = 6),
      legend.title = element_text(size = 6),
      legend.text = element_text(size = 5),
      legend.key.size = unit(0.2, "cm"),
      strip.background = element_blank(),
      strip.text = element_text(size = 6, face = "bold")
    )
}

# 颜色设置（符合Nature色盲友好标准）
coexp_colors <- c(
  "Other" = "#F0F0F0",  # 浅灰色背景
  "Co-expressed" = "#E15759" 
)

# 重新画图（分面顺序会自动按因子水平排列）
p <- DimPlot(sce1,
        group.by = "coexpressed",
        split.by = "time_point",
        pt.size = 0.5,
        cols = coexp_colors,
        order = "Co-expressed") +
  theme_cowplot(font_size = 12) +  # 专业期刊常用主题
  labs(x = "umap 1", y = "umap 2") +  # 明确坐标轴含义
  ggtitle(expression(CD11b^"+"*CD11c^"+"*CD169^"+"*" cells distribution across time")) +
  theme_classic(base_size = 12) + # Nature通常要求6-8pt字号
  theme(
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.key.size = unit(0.2, "cm"),
    strip.background = element_blank(),
    strip.text = element_text(size = 12, face = "bold")
  )

p

# 保存符合Nature要求的图像
ggsave("Fig3_triple_positive_cells.png", 
       plot = p,
       width = 8,  # Nature单栏宽度 (cm)
       height = 3,  # 适当高度
       dpi = 300)   # Nature要求600-1200dpi 

# 同时保存PDF版本用于编辑
ggsave("Fig3_triple_positive_cells.pdf", 
       plot = p,
       width = 8, 
       height = 3,
       device = cairo_pdf) # 使用cairo保证字体嵌入

######################monocle3#####################################
library(Seurat)
library(slingshot)
library(ggplot2)
library(viridis)

# 1. 提取三阳细胞子集
coexp_cells <- colnames(sce1)[sce1$coexpressed == "Co-expressed"]
sce_sub <- subset(sce1, cells = coexp_cells)

# 2. 重新定义细胞类型分组（确保只有三类）
sce_sub$traj_group <- case_when(
  grepl("mono|monocyte", sce_sub$cell_type, ignore.case = TRUE) ~ "Monocytes",
  grepl("macro|mf", sce_sub$cell_type, ignore.case = TRUE) ~ "Macrophages",
  TRUE ~ "Others"
) %>% factor(levels = c("Monocytes", "Macrophages", "Others"))

# 检查细胞分组分布
table(sce_sub$traj_group)

#Monocytes Macrophages      Others 
#68          18          11 

saveRDS(sce_sub, "3Pcells.rds")
saveRDS(monocytes, "monocytes.rds")

###########################



















######################monocle3#####################################
library(monocle)
library(dplyr)
table(Idents(sce1))

head(scRNA@meta.data)

monocytes <- subset(sce1, subset = singleR == "Monocytes")

# 验证提取结果
table(monocytes@meta.data[["singleR"]])  # 应100%为monocytes

# Monocytes 
# 14405 

table(monocytes@meta.data[["time_point"]])  # 检查各时间点的细胞数

# 0h   4h  24h 
# 633 6075 7697 


> # 加载必要的库
  Warning message:
  R graphics engine version 16 is not supported by this version of RStudio. The Plots tab will be disabled until a newer version of RStudio is installed. 
> library(Seurat)
Loading required package: SeuratObject
Loading required package: sp
‘SeuratObject’ was built under R 4.4.1 but the current version is 4.4.2; it is
recomended that you reinstall ‘SeuratObject’ as the ABI for R may have changed

Attaching package: ‘SeuratObject’

The following objects are masked from ‘package:base’:
  
  intersect, t

> library(tidyverse)
── Attaching core tidyverse packages ──────────────────────────────────────── tidyverse 2.0.0 ──
✔ dplyr     1.1.4     ✔ readr     2.1.5
✔ forcats   1.0.0     ✔ stringr   1.5.1
✔ ggplot2   3.5.2     ✔ tibble    3.2.1
✔ lubridate 1.9.4     ✔ tidyr     1.3.1
✔ purrr     1.0.4     
── Conflicts ────────────────────────────────────────────────────────── tidyverse_conflicts() ──
✖ dplyr::filter() masks stats::filter()
✖ dplyr::lag()    masks stats::lag()
ℹ Use the conflicted package to force all conflicts to become errors
> library(patchwork)
> library(ComplexHeatmap)
Loading required package: grid
========================================
  ComplexHeatmap version 2.22.0
Bioconductor page: http://bioconductor.org/packages/ComplexHeatmap/
  Github page: https://github.com/jokergoo/ComplexHeatmap
Documentation: http://jokergoo.github.io/ComplexHeatmap-reference

If you use it in published research, please cite either one:
  - Gu, Z. Complex Heatmap Visualization. iMeta 2022.
- Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional 
genomic data. Bioinformatics 2016.


The new InteractiveComplexHeatmap package can directly export static 
complex heatmaps into an interactive Shiny app with zero effort. Have a try!
  
  This message can be suppressed by:
  suppressPackageStartupMessages(library(ComplexHeatmap))
========================================
  
  > library(circlize)
========================================
  circlize version 0.4.16
CRAN page: https://cran.r-project.org/package=circlize
Github page: https://github.com/jokergoo/circlize
Documentation: https://jokergoo.github.io/circlize_book/book/
  
  If you use it in published research, please cite:
  Gu, Z. circlize implements and enhances circular visualization
in R. Bioinformatics 2014.

This message can be suppressed by:
  suppressPackageStartupMessages(library(circlize))
========================================
  
  > library(ggpubr)
> library(ggplot2)
> library(RColorBrewer)
> library(cowplot)


> library(scales)


> #加载文件
  > setwd("/Users/liyi/Documents/01wenjie/Mar08/")
> sce1 <- readRDS("sce1_with_singleR_annotation_without_48h_reunited.rds")
> Idents(sce1) <- "singleR"
> View(sce1)
> # 定义聚类ID与细胞类型的对应关系
  > cluster_cell <- c(
    +   "B cells" = "B cells",        # Cluster 0
    +   "Basophils" = "Basophils",        # Cluster 1
    +   "DC" = "Dendritic cells",        # Cluster 2
    +  "Fibroblasts" =  "Fibroblasts",    # Cluster 3
    +  "ILC" =  "T cells",        # Cluster 4
    +   "Macrophages" =  "Macrophages",        # Cluster 5
    +  "Mast cells" =  "Mast cells",   # Cluster 6
    +   "Monocytes" = "Monocytes",            # Cluster 7
    +   "Neutrophils" = "Neutrophils",  # Cluster 8
    +  "T cells" =  "T cells",      # Cluster 9
    +  "Tgd" =  "Proliferating Cells" # Cluster 10
    + )
> # 重命名聚类ID
  > sce1<- RenameIdents(sce1, cluster_cell)
> unique(sce1@active.ident)
[1] Macrophages         Mast cells          Dendritic cells     Monocytes          
[5] T cells             Neutrophils         Proliferating Cells Fibroblasts        
[9] B cells             Basophils          
10 Levels: B cells Basophils Dendritic cells Fibroblasts T cells Macrophages ... Proliferating Cells
> # 确保当前active.ident是singleR结果
  > Idents(sce1) <- "singleR"
>   unique(sce1@active.ident)
[1] Macrophages Mast cells  DC          Monocytes   ILC         Neutrophils T cells    
[8] Tgd         Fibroblasts B cells     Basophils  
11 Levels: Macrophages Mast cells DC Monocytes ILC Neutrophils T cells Tgd ... Basophils
> # 定义更规范的注释映射（包含空格和大小写处理）
  > cluster_cell <- c(
    +   "B cells"       = "B cells",
    +   "Basophils"     = "Basophils", 
    +   "DC"            = "Dendritic cells",
    +   "Fibroblasts"   = "Fibroblasts",
    +   "ILC"           = "T cells",  # ILC通常归类为T细胞亚群
    +   "Macrophages"   = "Macrophages",
    +   "Mast cells"    = "Mast cells",
    +   "Monocytes"     = "Monocytes",
    +   "Neutrophils"   = "Neutrophils",
    +   "T cells"       = "T cells",
    +   "Tgd"           = "T cells",  # γδ T细胞通常归类为T细胞
    +   "Proliferating" = "Proliferating cells"  # 添加可能的其他情况
    + )
> # 安全重命名（检查未映射的cluster）
  > all_clusters <- levels(Idents(sce1))
> unmapped <- setdiff(all_clusters, names(cluster_cell))
> if(length(unmapped) > 0){
  +   warning("以下cluster未定义映射关系: ", paste(unmapped, collapse = ", "))
  +   cluster_cell[unmapped] <- paste0("Unclassified_", unmapped)  # 自动补充
  + }
> # 执行重命名
  > sce1 <- RenameIdents(sce1, cluster_cell)
Warning: Cannot find identity Proliferating
> # 验证结果
  > celltype_counts <- table(Idents(sce1))
> print("重命名后细胞类型统计:")
[1] "重命名后细胞类型统计:"
> print(celltype_counts)

B cells       Basophils Dendritic cells     Fibroblasts         T cells     Macrophages 
208             170            5691             528           10607           23095 
Mast cells       Monocytes     Neutrophils 
6470           14405           12312 
> # 可视化检查
  > DimPlot(sce1, label = TRUE, repel = TRUE) + 
  +   ggtitle("Cell Type Annotations")
> # 定义更规范的注释映射（包含空格和大小写处理）
  > cluster_cell <- c(
    +   "B cells"       = "B cells",
    +   "Basophils"     = "Basophils", 
    +   "DC"            = "Dendritic cells",
    +   "Fibroblasts"   = "Fibroblasts",
    +   "ILC"           = "T cells",  # ILC通常归类为T细胞亚群
    +   "Macrophages"   = "Macrophages",
    +   "Mast cells"    = "Mast cells",
    +   "Monocytes"     = "Monocytes",
    +   "Neutrophils"   = "Neutrophils",
    +   "T cells"       = "T cells",
    +   "Tgd"           = "Proliferating Cells"  # γδ T细胞通常归类为T细胞
    + )
> # 安全重命名（检查未映射的cluster）
  > all_clusters <- levels(Idents(sce1))
> # 确保当前active.ident是singleR结果
  > Idents(sce1) <- "singleR"
> # 定义更规范的注释映射（包含空格和大小写处理）
  > cluster_cell <- c(
    +   "B cells"       = "B cells",
    +   "Basophils"     = "Basophils", 
    +   "DC"            = "Dendritic cells",
    +   "Fibroblasts"   = "Fibroblasts",
    +   "ILC"           = "T cells",  # ILC通常归类为T细胞亚群
    +   "Macrophages"   = "Macrophages",
    +   "Mast cells"    = "Mast cells",
    +   "Monocytes"     = "Monocytes",
    +   "Neutrophils"   = "Neutrophils",
    +   "T cells"       = "T cells",
    +   "Tgd"           = "Proliferating Cells"  # γδ T细胞通常归类为T细胞
    + )
> # 安全重命名（检查未映射的cluster）
  > all_clusters <- levels(Idents(sce1))
> unmapped <- setdiff(all_clusters, names(cluster_cell))
> if(length(unmapped) > 0){
  +   warning("以下cluster未定义映射关系: ", paste(unmapped, collapse = ", "))
  +   cluster_cell[unmapped] <- paste0("Unclassified_", unmapped)  # 自动补充
  + }
> # 执行重命名
  > sce1 <- RenameIdents(sce1, cluster_cell)
> # 验证结果
  > celltype_counts <- table(Idents(sce1))
> print("重命名后细胞类型统计:")
[1] "重命名后细胞类型统计:"
> print(celltype_counts)

B cells           Basophils     Dendritic cells         Fibroblasts 
208                 170                5691                 528 
T cells         Macrophages          Mast cells           Monocytes 
10232               23095                6470               14405 
Neutrophils Proliferating Cells 
12312                 375 
> # 可视化检查
  > DimPlot(sce1, label = TRUE, repel = TRUE) + 
  +   ggtitle("Cell Type Annotations")
> DimPlot(sce1,
          +         #split.by = "coexpressed", 
            +         pt.size = 0.5,
          +         label = T,
          +         ncol = 2) +
  +   theme(legend.position = "none") +
  +   ggtitle("Distribution of Triple+ Cells by Subtype")
> # 可视化检查
  > DimPlot(sce1, label = TRUE, repel = TRUE) + 
  +   ggtitle("Cell Type Annotations")

> ##################统计三阳细胞##################
> # 1. 更高效的向量化时间点映射（比循环快10倍）
  > time_mapping <- c(
    +   "28" = "0h", "32" = "0h", "36" = "0h", "40" = "0h", "44" = "0h", "48" = "0h",
    +   "29" = "4h", "33" = "4h", "37" = "4h", "41" = "4h", "45" = "4h", "49" = "4h",
    +   "30" = "24h", "34" = "24h", "38" = "24h", "42" = "24h", "46" = "24h", "50" = "24h"
    +  # "31" = "48h", "35" = "48h", "39" = "48h", "43" = "48h", "47" = "48h", "51" = "48h"
      + )
> # 2. 安全转换时间点（处理无效值）
  > sce1@meta.data$time_point <- ifelse(
    +   sce1@meta.data$orig.ident %in% names(time_mapping),
    +   time_mapping[as.character(sce1@meta.data$orig.ident)],
    +   NA_character_
    + )
> # 3. 因子化处理（自动排序）
  > sce1@meta.data$time_point <- factor(
    +   sce1@meta.data$time_point,
    +   levels = c("0h", "4h", "24h")
    + )
> # 4. 验证数据完整性
  > if(anyNA(sce1@meta.data$time_point)){
    +   warning("发现未映射的orig.ident: ", 
                +           paste(unique(sce1@meta.data$orig.ident[is.na(sce1@meta.data$time_point)]), 
                                  +                 collapse = ", "))
    + }
> # 获取表达所有三个基因的细胞
  > expressed_cells <- colnames(sce1)[(
    +   GetAssayData(sce1, slot = "data")["Siglec1", ] > 0 &
      +     GetAssayData(sce1, slot = "data")["Itgax", ] > 0 &
      +     GetAssayData(sce1, slot = "data")["Itgam", ] > 0. #1.5
    + )]
> # 添加三阳性标记到元数据
  > sce1@meta.data$coexpressed <- ifelse(
    +   colnames(sce1) %in% expressed_cells,
    +   "Co-expressed",
    +   "Other"
    + )
> # 统计三阳性细胞数量
  > table(sce1@meta.data$coexpressed, sce1@meta.data$time_point)

0h    4h   24h
Co-expressed    15    31   102
Other        21232 25904 26202

> scRNA_triple <- subset(sce1, cells = expressed_cells)
> # 2. 统计三阳性细胞数量（修正版）
  > celltype_coexp_counts <- sce1@meta.data %>%
  +   filter(coexpressed == "Co-expressed") %>%
  +   group_by(singleR, time_point) %>%
  +   summarise(coexp_count = n(), .groups = 'drop') %>%
  +   complete(singleR, time_point, fill = list(coexp_count = 0))
> # 创建更易读的宽表格格式
  > counts_wide <- celltype_coexp_counts %>%
  +   pivot_wider(
    +     names_from = time_point,
    +     values_from = coexp_count,
    +     names_sort = TRUE  # 确保时间点按顺序排列
    +   )
> # 打印并保存宽表格
  > print(counts_wide)
# A tibble: 6 × 4
singleR      `0h`  `4h` `24h`
<chr>       <int> <int> <int>
  1 DC              0     1     2
2 ILC             1     0     0
3 Macrophages    13     9    18
4 Mast cells      0     0     1
5 Monocytes       1    17    70
6 Neutrophils     0     4    11
> sce1@meta.data$cell_type <- as.factor(cluster_cell[as.character(Idents(sce1))])
> # 2. 统计三阳性细胞数量（修正版）
  > celltype_coexp_counts <- sce1@meta.data %>%
  +   filter(coexpressed == "Co-expressed") %>%
  +   group_by(cell_type, time_point) %>%
  +   summarise(coexp_count = n(), .groups = 'drop') %>%
  +   complete(cell_type, time_point, fill = list(coexp_count = 0))
> # 创建更易读的宽表格格式
  > counts_wide <- celltype_coexp_counts %>%
  +   pivot_wider(
    +     names_from = time_point, 
    +     values_from = coexp_count,
    +     names_sort = TRUE  # 确保时间点按顺序排列
    +   )
> # 打印并保存宽表格
  > print(counts_wide)
# A tibble: 9 × 4
cell_type    `0h`  `4h` `24h`
<fct>       <int> <int> <int>
  1 B cells         0     0     0
2 Basophils       0     0     0
3 Fibroblasts     0     0     0
4 Macrophages    13     9    18
5 Mast cells      0     0     1
6 Monocytes       1    17    70
7 Neutrophils     0     4    11
8 T cells         1     0     0
9 NA              0     1     2
> sce1@meta.data$cell_type <- sce1@active.ident
> # 2. 统计三阳性细胞数量（修正版）
  > celltype_coexp_counts <- sce1@meta.data %>%
  +   filter(coexpressed == "Co-expressed") %>%
  +   group_by(sce1@active.ident, time_point) %>%
  +   summarise(coexp_count = n(), .groups = 'drop') %>%
  +   complete(sce1@active.ident, time_point, fill = list(coexp_count = 0))
Error in `group_by()`:
  ℹ In argument: `sce1@active.ident`.
Caused by error:
  ! `sce1@active.ident` must be size 148 or 1, not 73486.
Run `rlang::last_trace()` to see where the error occurred.
> # 创建更易读的宽表格格式
  > counts_wide <- celltype_coexp_counts %>%
  +   pivot_wider(
    +     names_from = time_point, 
    +     values_from = coexp_count,
    +     names_sort = TRUE  # 确保时间点按顺序排列
    +   )
> # 打印并保存宽表格
  > print(counts_wide)
# A tibble: 9 × 4
cell_type    `0h`  `4h` `24h`
<fct>       <int> <int> <int>
  1 B cells         0     0     0
2 Basophils       0     0     0
3 Fibroblasts     0     0     0
4 Macrophages    13     9    18
5 Mast cells      0     0     1
6 Monocytes       1    17    70
7 Neutrophils     0     4    11
8 T cells         1     0     0
9 NA              0     1     2
> unique(sce1@active.ident)
[1] Macrophages         Mast cells          Dendritic cells     Monocytes          
[5] T cells             Neutrophils         Proliferating Cells Fibroblasts        
[9] B cells             Basophils          
10 Levels: B cells Basophils Dendritic cells Fibroblasts T cells Macrophages ... Proliferating Cells
> # 获取表达所有三个基因的细胞
  > expressed_cells <- colnames(sce1)[(
    +   GetAssayData(sce1, slot = "data")["Siglec1", ] > 0 &
      +     GetAssayData(sce1, slot = "data")["Itgax", ] > 0 &
      +     GetAssayData(sce1, slot = "data")["Itgam", ] > 0 #1.5
    + )]
> # 添加三阳性标记到元数据
  > sce1@meta.data$coexpressed <- ifelse(
    +   colnames(sce1) %in% expressed_cells,
    +   "Co-expressed",
    +   "Other"
    + )
> # 统计三阳性细胞数量
  > table(sce1@meta.data$coexpressed, sce1@meta.data$time_point)

0h    4h   24h
Co-expressed    15    31   102
Other        21232 25904 26202
> scRNA_triple <- subset(sce1, cells = expressed_cells)
> # 2. 统计三阳性细胞数量（修正版）
  > celltype_coexp_counts <- sce1@meta.data %>%
  +   filter(coexpressed == "Co-expressed") %>%
  +   group_by(sce1@active.ident, time_point) %>%
  +   summarise(coexp_count = n(), .groups = 'drop') %>%
  +   complete(sce1@active.ident, time_point, fill = list(coexp_count = 0))
Error in `group_by()`:
  ℹ In argument: `sce1@active.ident`.
Caused by error:
  ! `sce1@active.ident` must be size 148 or 1, not 73486.
Run `rlang::last_trace()` to see where the error occurred.
> # 2. 统计三阳性细胞数量（修正版）
  > celltype_coexp_counts <- sce1@meta.data %>%
  +   filter(coexpressed == "Co-expressed") %>%
  +   group_by(sce1@cell_type, time_point) %>%
  +   summarise(coexp_count = n(), .groups = 'drop') %>%
  +   complete(sce1@cell_type, time_point, fill = list(coexp_count = 0))
Error in `group_by()`:
  ℹ In argument: `sce1@cell_type`.
Caused by error:
  ! no slot of name "cell_type" for this object of class "Seurat"
Run `rlang::last_trace()` to see where the error occurred.
> # 2. 统计三阳性细胞数量（修正版）
  > celltype_coexp_counts <- sce1@meta.data %>%
  +   filter(coexpressed == "Co-expressed") %>%
  +   group_by(cell_type, time_point) %>%
  +   summarise(coexp_count = n(), .groups = 'drop') %>%
  +   complete(cell_type, time_point, fill = list(coexp_count = 0))
> # 创建更易读的宽表格格式
  > counts_wide <- celltype_coexp_counts %>%
  +   pivot_wider(
    +     names_from = time_point, 
    +     values_from = coexp_count,
    +     names_sort = TRUE  # 确保时间点按顺序排列
    +   )
> # 打印并保存宽表格
  > print(counts_wide)
# A tibble: 10 × 4
cell_type            `0h`  `4h` `24h`
<fct>               <int> <int> <int>
  1 B cells                 0     0     0
2 Basophils               0     0     0
3 Dendritic cells         0     1     2
4 Fibroblasts             0     0     0
5 T cells                 1     0     0
6 Macrophages            13     9    18
7 Mast cells              0     0     1
8 Monocytes               1    17    70
9 Neutrophils             0     4    11
10 Proliferating Cells     0     0     0
> 
  > # A tibble: 10 × 4
  > cell_type            `0h`  `4h` `24h`
Error: unexpected symbol in "cell_type            `0h`"
> saveRDS(sce1, "sce1_with_singleR_annotation_without_48h_reunited.rds")
> ggsave("Distribution of Cells by Subtype.png",
         +        width = 10, height = 5)

# 方法二：使用Seurat的DimPlot函数
coexp_umap_seurat <- DimPlot(sce1, 
                             group.by = "coexpressed",
                             split.by = "time_point",
                             cols = c("Other" = "gray90", "Co-expressed" = "red"),
                             pt.size = 0.5,
                             order = "Co-expressed") +  # 将三阳性细胞绘制在最上层
  ggtitle("Triple-Positive Cells Across Time Points")

# 保存图片
ggsave("TriplePositive_UMAP_SeuratStyle.png", 
       coexp_umap_seurat, width = 12, height = 4, dpi = 300)

> ###########################提取monocytes #################################
> monocytes <- subset(sce1, subset = singleR == "Monocytes")
> # 验证提取结果
  > table(monocytes@meta.data[["singleR"]])  # 应100%为monocytes

Monocytes 
14405 
> table(monocytes@meta.data[["time_point"]])  # 检查各时间点的细胞数

# 0h   4h  24h 
# 633 6075 7697 

head(monocytes@meta.data[, c("orig.ident", "singleR")], 5)

rm(sce1)
table(Idents(monocytes))

########## 2024NC_part2.R


