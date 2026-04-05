# GSE200997 单细胞RNA测序数据分析脚本
# 作者: Claude Code
# 日期: 2026-04-04
# 描述: 该脚本用于分析GEO数据库中的GSE200997数据集，进行降维分析和可视化

# ==================== 第一部分：安装和加载必要的R包 ====================

# 检查并安装CRAN镜像设置（如果需要）
# 设置CRAN镜像为中国镜像，加速下载
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))

# 检查并安装必要的R包
required_packages <- c("tidyverse", "Seurat", "Matrix", "ggplot2", "cowplot", "RColorBrewer")

# 安装尚未安装的包
install_if_missing <- function(pkg) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

# 加载所有需要的包
invisible(lapply(required_packages, install_if_missing))

# 检查Seurat版本，确保是最新的（Seurat v4或更高版本）
if (packageVersion("Seurat") < "4.0.0") {
  message("检测到旧版Seurat，建议更新到v4以上版本")
  # install.packages("Seurat")  # 如果需要更新，可以取消注释
}

# ==================== 第二部分：数据加载和预处理 ====================

# 设置工作目录（如果需要，请修改为您的实际路径）
# setwd("/Users/jiangyuanyuan")  # 取消注释并修改路径

# 定义数据文件路径
count_matrix_file <- "GSE200997/GSE200997_GEO_processed_CRC_10X_raw_UMI_count_matrix.csv.gz"
cell_annotation_file <- "GSE200997/GSE200997_GEO_processed_CRC_10X_cell_annotation.csv.gz"

# 检查文件是否存在
if (!file.exists(count_matrix_file)) {
  stop(paste("计数矩阵文件不存在:", count_matrix_file))
}
if (!file.exists(cell_annotation_file)) {
  stop(paste("细胞注释文件不存在:", cell_annotation_file))
}

message("开始加载数据...")

# 读取细胞注释信息
# 注意：注释文件的第一列是细胞ID，与计数矩阵的列名对应
cell_annotations <- read_csv(cell_annotation_file, show_col_types = FALSE)
message(paste("加载了", nrow(cell_annotations), "个细胞的注释信息"))

# 查看注释数据的结构
message("细胞注释数据的列名：")
print(colnames(cell_annotations))

message("细胞注释数据的前几行：")
print(head(cell_annotations))

# 读取计数矩阵
# 由于文件较大，我们使用data.table的fread函数以提高读取速度（如果可用）
if (requireNamespace("data.table", quietly = TRUE)) {
  library(data.table)
  count_matrix <- fread(count_matrix_file, header = TRUE)
  # 将第一列（基因名）设为行名
  gene_names <- count_matrix[[1]]
  count_matrix <- as.matrix(count_matrix[, -1])
  rownames(count_matrix) <- gene_names
} else {
  # 如果data.table不可用，使用read.csv（可能较慢）
  message("data.table包未安装，使用read.csv读取（可能较慢）")
  count_matrix <- read.csv(count_matrix_file, header = TRUE, row.names = 1, check.names = FALSE)
}

message(paste("计数矩阵维度：", nrow(count_matrix), "个基因 ×", ncol(count_matrix), "个细胞"))

# 确保计数矩阵是数值矩阵
if (!is.numeric(count_matrix[1, 1])) {
  count_matrix <- apply(count_matrix, 2, as.numeric)
  rownames(count_matrix) <- gene_names
}

# 检查注释文件中的细胞ID是否与计数矩阵的列名匹配
# 注意：计数矩阵的列名可能包含额外的引号或格式差异，需要清理
matrix_cell_ids <- colnames(count_matrix)
annotation_cell_ids <- cell_annotations[[1]]  # 假设第一列是细胞ID

# 找到匹配的细胞ID
matched_cells <- intersect(matrix_cell_ids, annotation_cell_ids)
message(paste("匹配的细胞数量：", length(matched_cells), "/", length(matrix_cell_ids)))

if (length(matched_cells) < 100) {
  warning("匹配的细胞数量较少，请检查细胞ID格式")
}

# 仅保留匹配的细胞
count_matrix <- count_matrix[, matched_cells]
cell_annotations <- cell_annotations %>%
  filter(!!sym(colnames(cell_annotations)[1]) %in% matched_cells) %>%
  column_to_rownames(var = colnames(cell_annotations)[1])

# ==================== 第三部分：创建Seurat对象 ====================

message("创建Seurat对象...")

# 创建Seurat对象
# 注意：CreateSeuratObject要求计数矩阵的行是基因，列是细胞
seurat_obj <- CreateSeuratObject(
  counts = count_matrix,
  project = "GSE200997",
  min.cells = 3,      # 至少在3个细胞中表达的基因
  min.features = 200, # 每个细胞至少检测到200个基因
  meta.data = cell_annotations
)

message(paste("创建的Seurat对象包含：", ncol(seurat_obj), "个细胞和", nrow(seurat_obj), "个基因"))

# 查看Seurat对象的元数据
message("Seurat对象的元数据列：")
print(colnames(seurat_obj@meta.data))

# ==================== 第四部分：数据质控和预处理 ====================

message("开始数据质控和预处理...")

# 计算线粒体基因比例（质控指标）
# 首先识别线粒体基因（人类基因以MT-开头，小鼠基因以mt-开头）
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-|^mt-")

# 可视化质控指标
qc_plot <- VlnPlot(seurat_obj,
                   features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                   ncol = 3,
                   pt.size = 0.1)
print(qc_plot)

# 保存质控图
ggsave("GSE200997_quality_control.pdf", qc_plot, width = 12, height = 6)

# 基于质控指标过滤细胞（可根据数据调整阈值）
# 这里使用示例阈值，实际分析中需要根据数据分布调整
seurat_obj <- subset(seurat_obj,
                     subset = nFeature_RNA > 200 &
                              nFeature_RNA < 6000 &
                              percent.mt < 20)

message(paste("过滤后剩余细胞数量：", ncol(seurat_obj)))

# 数据归一化
seurat_obj <- NormalizeData(seurat_obj,
                            normalization.method = "LogNormalize",
                            scale.factor = 10000)

# 识别高变基因（用于下游分析）
seurat_obj <- FindVariableFeatures(seurat_obj,
                                   selection.method = "vst",
                                   nfeatures = 2000)

# 提取前10个高变基因
top10_var_genes <- head(VariableFeatures(seurat_obj), 10)
message("前10个高变基因：")
print(top10_var_genes)

# 可视化高变基因
var_feat_plot <- VariableFeaturePlot(seurat_obj)
var_feat_plot <- LabelPoints(plot = var_feat_plot,
                             points = top10_var_genes,
                             repel = TRUE)
print(var_feat_plot)
ggsave("GSE200997_variable_features.pdf", var_feat_plot, width = 10, height = 6)

# 数据缩放（去除技术变异的影响）
all_genes <- rownames(seurat_obj)
seurat_obj <- ScaleData(seurat_obj, features = all_genes)

# ==================== 第五部分：降维分析 ====================

message("开始降维分析...")

# 1. 主成分分析（PCA）
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))

# 可视化PCA结果
# 查看PCA的主要成分
print(seurat_obj[["pca"]], dims = 1:5, nfeatures = 5)

# 绘制PCA图
pca_plot <- DimPlot(seurat_obj, reduction = "pca")
print(pca_plot)
ggsave("GSE200997_PCA.pdf", pca_plot, width = 8, height = 6)

# 绘制热图显示各主成分的主要基因
pca_heatmap <- DimHeatmap(seurat_obj, dims = 1:6, cells = 500, balanced = TRUE)
print(pca_heatmap)

# 确定使用的主成分数量（肘部法则）
elbow_plot <- ElbowPlot(seurat_obj, ndims = 50)
print(elbow_plot)
ggsave("GSE200997_elbow_plot.pdf", elbow_plot, width = 8, height = 6)

# 2. t-SNE降维（基于PCA结果）
# 首先确定使用的主成分数量，这里假设使用前20个主成分
pcs_to_use <- 1:20
seurat_obj <- RunTSNE(seurat_obj, dims = pcs_to_use)

# 绘制t-SNE图（按条件着色）
tsne_plot_condition <- DimPlot(seurat_obj,
                               reduction = "tsne",
                               group.by = "Condition",  # 使用注释中的Condition列
                               label = TRUE) +
  ggtitle("t-SNE colored by Condition")
print(tsne_plot_condition)
ggsave("GSE200997_TSNE_by_Condition.pdf", tsne_plot_condition, width = 10, height = 8)

# 按样本着色（如果样本信息存在）
if ("samples" %in% colnames(seurat_obj@meta.data)) {
  tsne_plot_sample <- DimPlot(seurat_obj,
                              reduction = "tsne",
                              group.by = "samples",
                              label = TRUE) +
    ggtitle("t-SNE colored by Sample")
  print(tsne_plot_sample)
  ggsave("GSE200997_TSNE_by_Sample.pdf", tsne_plot_sample, width = 12, height = 8)
}

# 3. UMAP降维（基于PCA结果）
seurat_obj <- RunUMAP(seurat_obj, dims = pcs_to_use)

# 绘制UMAP图（按条件着色）
umap_plot_condition <- DimPlot(seurat_obj,
                               reduction = "umap",
                               group.by = "Condition",
                               label = TRUE) +
  ggtitle("UMAP colored by Condition")
print(umap_plot_condition)
ggsave("GSE200997_UMAP_by_Condition.pdf", umap_plot_condition, width = 10, height = 8)

# 按样本着色
if ("samples" %in% colnames(seurat_obj@meta.data)) {
  umap_plot_sample <- DimPlot(seurat_obj,
                              reduction = "umap",
                              group.by = "samples",
                              label = TRUE) +
    ggtitle("UMAP colored by Sample")
  print(umap_plot_sample)
  ggsave("GSE200997_UMAP_by_Sample.pdf", umap_plot_sample, width = 12, height = 8)
}

# ==================== 第六部分：细胞聚类分析（可选） ====================

message("进行细胞聚类分析...")

# 基于PCA结果进行细胞聚类
seurat_obj <- FindNeighbors(seurat_obj, dims = pcs_to_use)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)  # 分辨率参数可调整

# 查看聚类结果
message(paste("识别到", length(unique(seurat_obj@meta.data$seurat_clusters)), "个细胞簇"))

# 在UMAP图上可视化聚类结果
umap_cluster_plot <- DimPlot(seurat_obj,
                             reduction = "umap",
                             group.by = "seurat_clusters",
                             label = TRUE) +
  ggtitle("UMAP colored by Seurat Clusters")
print(umap_cluster_plot)
ggsave("GSE200997_UMAP_clusters.pdf", umap_cluster_plot, width = 10, height = 8)

# 比较聚类结果与原始注释（如果可用）
if ("prediction" %in% colnames(seurat_obj@meta.data)) {
  # 创建聚类与预测的对比图
  comparison_plot <- DimPlot(seurat_obj,
                             reduction = "umap",
                             group.by = c("seurat_clusters", "prediction"),
                             label = TRUE)
  print(comparison_plot)
  ggsave("GSE200997_cluster_vs_prediction.pdf", comparison_plot, width = 16, height = 8)
}

# ==================== 第七部分：结果保存和导出 ====================

message("保存分析结果...")

# 保存Seurat对象（供后续分析使用）
saveRDS(seurat_obj, file = "GSE200997_seurat_object.rds")
message("Seurat对象已保存为 GSE200997_seurat_object.rds")

# 保存降维坐标和细胞元数据
cell_metadata <- seurat_obj@meta.data
pca_coords <- Embeddings(seurat_obj, reduction = "pca")[, 1:5]
tsne_coords <- Embeddings(seurat_obj, reduction = "tsne")
umap_coords <- Embeddings(seurat_obj, reduction = "umap")

# 合并所有信息
results_df <- data.frame(
  Cell_ID = rownames(cell_metadata),
  cell_metadata,
  PCA_1 = pca_coords[, 1],
  PCA_2 = pca_coords[, 2],
  tSNE_1 = tsne_coords[, 1],
  tSNE_2 = tsne_coords[, 2],
  UMAP_1 = umap_coords[, 1],
  UMAP_2 = umap_coords[, 2]
)

# 保存为CSV文件
write_csv(results_df, "GSE200997_dimensionality_reduction_results.csv")
message("降维分析结果已保存为 GSE200997_dimensionality_reduction_results.csv")

# ==================== 第八部分：生成分析报告摘要 ====================

message("生成分析报告摘要...")

# 创建简单的文本报告
report_text <- paste(
  "GSE200997 单细胞RNA测序数据分析报告",
  "========================================",
  paste("分析日期:", Sys.Date()),
  paste("分析细胞数量:", ncol(seurat_obj)),
  paste("分析基因数量:", nrow(seurat_obj)),
  paste("识别的高变基因数量:", length(VariableFeatures(seurat_obj))),
  paste("使用的PCA主成分数量:", length(pcs_to_use)),
  paste("识别的细胞簇数量:", length(unique(seurat_obj@meta.data$seurat_clusters))),
  "生成的文件:",
  "1. GSE200997_quality_control.pdf - 质控指标图",
  "2. GSE200997_variable_features.pdf - 高变基因图",
  "3. GSE200997_PCA.pdf - PCA降维图",
  "4. GSE200997_elbow_plot.pdf - PCA肘部法则图",
  "5. GSE200997_TSNE_by_Condition.pdf - t-SNE图（按条件着色）",
  "6. GSE200997_UMAP_by_Condition.pdf - UMAP图（按条件着色）",
  "7. GSE200997_UMAP_clusters.pdf - UMAP图（按聚类着色）",
  "8. GSE200997_seurat_object.rds - Seurat对象文件",
  "9. GSE200997_dimensionality_reduction_results.csv - 降维坐标和元数据",
  sep = "\n"
)

# 将报告保存为文本文件
writeLines(report_text, "GSE200997_analysis_report.txt")
message("分析报告已保存为 GSE200997_analysis_report.txt")

# 打印报告摘要到控制台
cat("\n", report_text, "\n")

message("分析完成！请检查生成的图表和文件。")
message("提示：如果遇到内存不足的问题，可以尝试减少分析的细胞数量或主成分数量。")
message("建议后续步骤：差异表达分析、通路富集分析、细胞类型注释等。")