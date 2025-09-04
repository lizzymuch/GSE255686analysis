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
setwd("/Users/liyi/Documents/01wenjie/Mar07/")

# 加载数据
monocytes <- readRDS("MonoMacNeut_without_48h.rds")
#monocytes <- readRDS("MonoMacNeut_without_48h_subset2.rds")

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
write.csv(top_markers, file = "monocyte_cluster_markers.csv", row.names = FALSE)



# 热图展示（使用筛选后的标记基因）
DoHeatmap(monocytes, features = top_markers$gene) + NoLegend()
ggsave("heatmap—topgenes10.png",
       width = 8,
       height = 15,
       dpi = 600)

################识别细胞亚型############################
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
# backup key:    sk-RTE5BVb7biqS7AtYEf61D2DfF420443f9bFe2e4f575d634b

# markers是一个list, 也可以是Seurat FindAllMarkers()出来的data.frame
#markers <- list("C0" = c("Ager", "Hopx", "Pdpn")) # 这里的例子为了方便是一个自定义list
markers <- top_markers
# model表示使用哪个大语言模型(可以是gpt4, gpt4o, gpt-4-turbo)
# tissuename表示你需要注释的组织/器官等，比如肺癌单细胞测序(scRNA data of lung cancer)、癌症类器官(organoids of cancer)等
res_10 <- gptcelltype(cluster_markers, 
                   tissuename = "monocytes in inflammated skin tissue", 
                   model = 'gpt-4',
                  topgenenumber = 10) 
res_20 <- gptcelltype(cluster_markers, 
                      tissuename = "monocytes in inflammated skin tissue", 
                      model = 'gpt-4',
                      topgenenumber = 20) 
res_50 <- gptcelltype(cluster_markers, 
                      tissuename = "monocytes in inflammated skin tissue", 
                      model = 'gpt-4',
                      topgenenumber = 50) 
res_all <- gptcelltype(cluster_markers, 
                      tissuename = "monocytes in inflammated skin tissue", 
                      model = 'gpt-4') 
res_10_1<- gptcelltype(cluster_markers, 
                      tissuename = "inflamted skin immune cells", 
                      model = 'gpt-4',
                      topgenenumber = 10) 
res_20_1 <- gptcelltype(cluster_markers, 
                      tissuename = "inflamted skin immune cells", 
                      model = 'gpt-4',
                      topgenenumber = 20) 
res_50_1 <- gptcelltype(cluster_markers, 
                      tissuename = "inflamted skin immune cells", 
                      model = 'gpt-4',
                      topgenenumber = 50) 
res_all_1<- gptcelltype(cluster_markers, 
                       tissuename = "inflamted skin immune cells", 
                       model = 'gpt-4') 

########整理格式#############
library(tibble)

# 示例：转换 res_10
res_10_df <- enframe(res_10, name = "Cluster", value = "Cskin_10")
res_20_df <- enframe(res_20, name = "Cluster", value = "_skin_20")
res_50_df <- enframe(res_50, name = "Cluster", value = "skin_50")
res_all_df <- enframe(res_all, name = "Cluster", value = "skin_all")

res_10_1_df <- enframe(res_10_1, name = "Cluster", value = "Cell_10")
res_20_1_df <- enframe(res_20_1, name = "Cluster", value = "Cell_20")
res_50_1_df <- enframe(res_50_1, name = "Cluster", value = "Cell_50")
res_all_1_df <- enframe(res_all_1, name = "Cluster", value = "Cell_all")

library(dplyr)

# 按 Cluster 合并所有表格
final_table <- reduce(
  list(
    res_10_df, res_20_df, res_50_df, res_all_df,
    res_10_1_df, res_20_1_df, res_50_1_df, res_all_1_df
  ),
  full_join,
  by = "Cluster"
)

# 按 Cluster 排序
final_table <- final_table %>% arrange(Cluster)
print(final_table)

library(openxlsx)
write.xlsx(final_table, "celltype_comparison_cluster_cell_1.xlsx")

# 定义聚类ID与细胞类型的对应关系
cluster_cell_1 <- c(
  "0" = "Neutrophils",        # Cluster 0
  "1" = "Monocytes_1",        # Cluster 1
  "2" = "Macrophages",        # Cluster 2
  "3" = "Dendritic cells",    # Cluster 3
  "4" = "Monocytes_2",        # Cluster 4
  "5" = "Fibroblasts",        # Cluster 5
  "6" = "Langerhans cells",   # Cluster 6
  "7" = "T Cells",            # Cluster 7
  "8" = "Endothelial Cells",  # Cluster 8
  "9" = "Keratinocytes",      # Cluster 9
  "10" = "Proliferating Cells" # Cluster 10
)

# 重命名聚类ID
monocytes <- RenameIdents(monocytes, cluster_cell_1)

table(Idents(monocytes))


#Neutrophils         Monocytes_1         Macrophages     Dendritic cells 
#11382               11247               10133                5251 
#Monocytes_2         Fibroblasts    Langerhans cells             T Cells 
#4094                3581                1975                1449 
#Endothelial Cells       Keratinocytes Proliferating Cells 
#1146                 690                 329 

# 可视化重命名后的UMAP
DimPlot(monocytes, 
        reduction = "umap", 
        label = TRUE, 
        pt.size = 0.5) + 
  NoLegend()

# 保存图片
ggsave("cluster_cell_1.png",
       width = 5,
       height = 5,
       dpi = 600)


saveRDS(monocytes, file = "MonoMacNeut_without_48h.rds")
