library(tidyverse)
library(phyloseq)
library(compositions) # 用于处理成分数据
library(caret)
library(randomForest)

ps <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_ps_phyloseq_train.rds")
ps_genus <- tax_glom(ps, taxrank = "Genus")

## 构建 train数据


ps_genus_filt <- filter_taxa(ps_genus, function(x) sum(x > 0) > (0.005 * nsamples(ps_genus)), TRUE)
otu_raw <- as.matrix(otu_table(ps_genus_filt))
if (!taxa_are_rows(ps_genus_filt)) {
  otu_raw <- t(otu_raw)
}

otu_matrix <- t(otu_raw)
colnames(otu_matrix) <- taxa.pure[rownames(otu_raw), "Genus"]
genus_names <- colnames(otu_matrix)
train_genus_names <- genus_names
# saveRDS(train_genus_names, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_names.rds")
otu_matrix <- as.data.frame(otu_matrix) %>% as.matrix()
n_taxa <- ncol(otu_matrix)
n_features <- n_taxa * (n_taxa - 1) / 2
pair_matrix <- matrix(nrow = nrow(otu_matrix), ncol = n_features)
pair_names <- character(n_features)
pb <- txtProgressBar(min = 0, max = n_taxa - 1, style = 3)
k <- 1
message("正在生成两两比较特征谱 (约 23 万个特征)...")
for (i in 1:(n_taxa - 1)) {
  diffs <- otu_matrix[, i] - otu_matrix[, (i + 1):n_taxa, drop = FALSE]
  res <- ifelse(diffs > 0, 1, ifelse(diffs < 0, -1, 0))
  num_cols <- ncol(res)
  pair_matrix[, k:(k + num_cols - 1)] <- as.matrix(res)
  pair_names[k:(k + num_cols - 1)] <- paste0(genus_names[i], "_vs_", genus_names[(i + 1):n_taxa])
  k <- k + num_cols
  setTxtProgressBar(pb, i)
}
close(pb)
rownames(pair_matrix) <- rownames(otu_matrix)
colnames(pair_matrix) <- pair_names
# saveRDS(pair_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_pair_matrix.rds")


otu_rank <- apply(otu_raw, 2, function(x) rank(x, ties.method = "average"))
otu_rank_t <- t(otu_rank) # 转置回：样本为行，特征为列
colnames(otu_rank_t) <- taxa_names(ps_genus_filt)
colnames(otu_rank_t) <- taxa.pure[colnames(otu_rank_t), "Genus"]
# saveRDS(otu_rank_t, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_rank_matrix.rds")

saveRDS(otu_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_abundance_matrix.rds")


path_abun_file <- "/mnt/data1/mNGS/16s/result_mode/picrust2_out/pathways_out/path_abun_unstrat.tsv.gz"
path_data <- fread(path_abun_file, data.table = FALSE) %>%
  column_to_rownames("pathway")
common_samples <- intersect(rownames(otu_matrix), metadata$Run)
path_data_sub <- path_data[, common_samples]
pathway_matrix_t <- t(as.matrix(path_data_sub)) # 转置后 [472 samples x N pathways]
pathway_names <- colnames(pathway_matrix_t)
n_pathways <- ncol(pathway_matrix_t)
n_path_features <- n_pathways * (n_pathways - 1) / 2
pair_path_matrix <- matrix(nrow = nrow(pathway_matrix_t), ncol = n_path_features)
pair_path_names <- character(n_path_features)
pb_path <- txtProgressBar(min = 0, max = n_pathways - 1, style = 3)
k <- 1
message("正在生成通路两两比较特征谱 (共计 ", n_pathways, " 个通路)...")
for (i in 1:(n_pathways - 1)) {
  diffs_p <- pathway_matrix_t[, i] - pathway_matrix_t[, (i + 1):n_pathways, drop = FALSE]
  res_p <- ifelse(diffs_p > 0, 1, ifelse(diffs_p < 0, -1, 0))
  num_cols_p <- ncol(res_p)
  pair_path_matrix[, k:(k + num_cols_p - 1)] <- as.matrix(res_p)
  pair_path_names[k:(k + num_cols_p - 1)] <- paste0("Path_", pathway_names[i], "_vs_", pathway_names[(i + 1):n_pathways])
  k <- k + num_cols_p
  setTxtProgressBar(pb_path, i)
}
close(pb_path)
rownames(pair_path_matrix) <- rownames(pathway_matrix_t)
colnames(pair_path_matrix) <- pair_path_names
message("\n通路特征谱生成完毕！特征数：", ncol(pair_path_matrix)) # 220780
# saveRDS(pair_path_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_pair_matrix.rds")

saveRDS(pathway_matrix_t, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_score_matrix.rds")


## 构建测试集
metadata <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/sample_info_672_adiv.rds")
metadata_test <- subset(metadata, metadata$dataset == "Test")
target_samples <- as.character(metadata_test$Run)
ps_genus_allsample <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/ps_genus_allsample.rds")
ps_genus_test <- prune_samples(target_samples, ps_genus_allsample)
ps_genus_test <- prune_taxa(
  tax_table(ps_genus_test)[, "Genus"] %in% train_genus_names,
  ps_genus_test
)


otu_raw <- as.matrix(otu_table(ps_genus_test))
if (!taxa_are_rows(ps_genus_test)) {
  otu_raw <- t(otu_raw)
}

otu_matrix <- t(otu_raw)
colnames(otu_matrix) <- taxa.pure[rownames(otu_raw), "Genus"]
genus_names <- colnames(otu_matrix)
otu_matrix <- as.data.frame(otu_matrix) %>% as.matrix()
otu_matrix <- otu_matrix[, train_genus_names]
saveRDS(otu_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_genus_abundence_matrix.rds")

n_taxa <- ncol(otu_matrix)
n_features <- n_taxa * (n_taxa - 1) / 2
pair_matrix <- matrix(nrow = nrow(otu_matrix), ncol = n_features)
pair_names <- character(n_features)
pb <- txtProgressBar(min = 0, max = n_taxa - 1, style = 3)
k <- 1
message("正在生成两两比较特征谱 (约 23 万个特征)...")
for (i in 1:(n_taxa - 1)) {
  diffs <- otu_matrix[, i] - otu_matrix[, (i + 1):n_taxa, drop = FALSE]
  res <- ifelse(diffs > 0, 1, ifelse(diffs < 0, -1, 0))
  num_cols <- ncol(res)
  pair_matrix[, k:(k + num_cols - 1)] <- as.matrix(res)
  pair_names[k:(k + num_cols - 1)] <- paste0(genus_names[i], "_vs_", genus_names[(i + 1):n_taxa])
  k <- k + num_cols
  setTxtProgressBar(pb, i)
}
close(pb)
rownames(pair_matrix) <- rownames(otu_matrix)
colnames(pair_matrix) <- pair_names
# saveRDS(pair_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_genus_pair_matrix.rds")


otu_rank <- apply(otu_raw, 2, function(x) rank(x, ties.method = "average"))
otu_rank_t <- t(otu_rank) # 转置回：样本为行，特征为列
colnames(otu_rank_t) <- taxa_names(ps_genus_test)
colnames(otu_rank_t) <- taxa.pure[colnames(otu_rank_t), "Genus"]
# saveRDS(otu_rank_t, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_genus_rank_matrix.rds")


path_abun_file <- "/mnt/data1/mNGS/16s/result_mode/picrust2_out/pathways_out/path_abun_unstrat.tsv.gz"
path_data <- fread(path_abun_file, data.table = FALSE) %>%
  column_to_rownames("pathway")
common_samples <- intersect(colnames(path_data), metadata_test$Run)
path_data_sub <- path_data[, common_samples]
pathway_matrix_t <- t(as.matrix(path_data_sub)) # 转置后 [200 samples x N pathways]
pathway_names <- colnames(pathway_matrix_t)
# saveRDS(pathway_names, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_names.rds")
saveRDS(pathway_matrix_t, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_pathway_score_matrix.rds")

n_pathways <- ncol(pathway_matrix_t)
n_path_features <- n_pathways * (n_pathways - 1) / 2
pair_path_matrix <- matrix(nrow = nrow(pathway_matrix_t), ncol = n_path_features)
pair_path_names <- character(n_path_features)
pb_path <- txtProgressBar(min = 0, max = n_pathways - 1, style = 3)
k <- 1
message("正在生成通路两两比较特征谱 (共计 ", n_pathways, " 个通路)...")
for (i in 1:(n_pathways - 1)) {
  diffs_p <- pathway_matrix_t[, i] - pathway_matrix_t[, (i + 1):n_pathways, drop = FALSE]
  res_p <- ifelse(diffs_p > 0, 1, ifelse(diffs_p < 0, -1, 0))
  num_cols_p <- ncol(res_p)
  pair_path_matrix[, k:(k + num_cols_p - 1)] <- as.matrix(res_p)
  pair_path_names[k:(k + num_cols_p - 1)] <- paste0("Path_", pathway_names[i], "_vs_", pathway_names[(i + 1):n_pathways])
  k <- k + num_cols_p
  setTxtProgressBar(pb_path, i)
}
close(pb_path)
rownames(pair_path_matrix) <- rownames(pathway_matrix_t)
colnames(pair_path_matrix) <- pair_path_names
message("\n通路特征谱生成完毕！特征数：", ncol(pair_path_matrix)) # 220780
# saveRDS(pair_path_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_pathway_pair_matrix.rds")

pathway_rank <- apply(path_data_sub, 2, rank) %>% t()
colnames(pathway_rank) <- paste0("PWY_", colnames(pathway_rank))
# saveRDS(pathway_rank, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_pathway_rank_matrix.rds")



library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

metadata <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/sample_info_672_adiv.rds")
mat_abundance <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_abundance_matrix.rds")
mat_rank <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_rank_matrix.rds")
mat_pair <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_pair_matrix.rds")

common_samples <- intersect(rownames(mat_abundance), metadata$Run)
common_samples <- intersect(common_samples, rownames(mat_rank))
common_samples <- intersect(common_samples, rownames(mat_pair))
non_zero_samples <- common_samples[rowSums(mat_abundance[common_samples, ]) > 0]


sub_metadata <- metadata[match(non_zero_samples, metadata$Run), ]
mat_abundance <- mat_abundance[non_zero_samples, ]
mat_rank <- mat_rank[non_zero_samples, ]
mat_pair <- mat_pair[non_zero_samples, ]

sub_metadata$class <- factor(sub_metadata$class)
sub_metadata$BioProject <- factor(sub_metadata$BioProject)

my_colors <- c(
  "Healthy" = "#4DBBD5",
  "Pneumonia" = "#E64B35",
  "Tuberculosis" = "#00A087",
  "Fungal" = "#3C5488"
)


library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)


feature_types <- c("Abundance", "Ranking", "Pairwise_Relation")
matrix_evaluation_list <- list()

for (type in feature_types) {
  if (type == "Abundance") {
    valid_samples <- rownames(mat_abundance)[rowSums(mat_abundance) > 0]
    dist_mat <- vegdist(mat_abundance[valid_samples, ], method = "bray")
  } else if (type == "Ranking") {
    valid_samples <- rownames(mat_rank)[apply(mat_rank, 1, var) > 0]
    dist_mat <- dist(mat_rank[valid_samples, ], method = "euclidean")
  } else if (type == "Pairwise_Relation") {
    valid_samples <- rownames(mat_pair)[apply(mat_pair, 1, function(x) !all(x == 0))]
    dist_mat <- dist(mat_pair[valid_samples, ], method = "manhattan")
  }

  loop_metadata <- sub_metadata[sub_metadata$Run %in% valid_samples, ]
  disp_class <- betadisper(dist_mat, group = loop_metadata$class)
  matrix_evaluation_list[[type]] <- data.frame(
    Sample = names(disp_class$distances),
    DistToCentroid = disp_class$distances,
    Group = loop_metadata$class, # 4个疾病组
    BioProject = loop_metadata$BioProject, # 12个批次
    FeatureType = type
  )
}

df_matrix_plot <- bind_rows(matrix_evaluation_list) %>%
  mutate(
    FeatureType = factor(FeatureType, levels = feature_types),
    Group = factor(Group, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
  )


p_matrix_facet <- ggplot(df_matrix_plot, aes(x = BioProject, y = DistToCentroid, fill = Group)) +
  geom_boxplot(outlier.shape = 16, outlier.size = 0.6, width = 0.7, color = "black", linewidth = 0.3) +
  facet_grid(FeatureType ~ Group, scales = "free", space = "free_x") +
  scale_fill_manual(values = my_colors) +
  labs(
    title = "",
    x = "",
    y = "Distance to Clinical Group Centroid"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1, color = "black", size = 7.5),
    axis.text.y = element_text(color = "black", size = 9),
    legend.position = "none",
    strip.background = element_rect(fill = NA, color = NA),
    strip.text = element_text(color = "black", size = 10),
    panel.spacing = unit(0.3, "lines")
  )
print(p_matrix_facet)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/heterogeneity_distance_to_centrcid.pdf",
  p_matrix_facet,
  width = 7, height = 4
)

# Ranking（排名特征）：最稳健、最平滑。 跨队列的技术噪声被它过滤得最干净，数据的凝聚度最好。如果你想让模型在陌生队列上有极强的泛化能力、不容易过拟合，Ranking 是你最好的盾牌。
# Pairwise_Relation（关系特征）：最敏感、波动最大。 它把样本内部的细微差异给“提纯”并放大了。如果你后续的机器学习模型需要极高的灵敏度，或者想挖掘深层的协同演化信号，它是一把双刃剑（信息量巨大，但需要小心噪声）。

library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
feature_types <- c("Abundance", "Ranking", "Pairwise_Relation")
cv_by_class_list <- list()

for (type in feature_types) {
  # 依据特征空间选用对应距离矩阵
  if (type == "Abundance") {
    valid_samples <- rownames(mat_abundance)[rowSums(mat_abundance) > 0]
    dist_mat <- as.matrix(vegdist(mat_abundance[valid_samples, ], method = "bray"))
  } else if (type == "Ranking") {
    valid_samples <- rownames(mat_rank)[apply(mat_rank, 1, var) > 0]
    dist_mat <- as.matrix(dist(mat_rank[valid_samples, ], method = "euclidean"))
  } else if (type == "Pairwise_Relation") {
    valid_samples <- rownames(mat_pair)[apply(mat_pair, 1, function(x) !all(x == 0))]
    dist_mat <- as.matrix(dist(mat_pair[valid_samples, ], method = "manhattan"))
  }

  loop_metadata <- sub_metadata[sub_metadata$Run %in% valid_samples, ]

  # 核心改变：按 class 和 BioProject 同时分组，计算该疾病下各个 Project 内部样本两两距离的 CV
  cv_df <- loop_metadata %>%
    group_by(class, BioProject) %>%
    filter(n() > 1) %>% # 过滤样本数太少的 Project
    do({
      samples <- .$Run
      sub_dist <- dist_mat[samples, samples]
      upper_dists <- sub_dist[upper.tri(sub_dist)]

      data.frame(
        CV = sd(upper_dists) / mean(upper_dists)
      )
    }) %>%
    ungroup() %>%
    mutate(FeatureType = type)

  cv_by_class_list[[type]] <- cv_df
}

df_cv_by_class <- bind_rows(cv_by_class_list) %>%
  mutate(
    FeatureType = factor(FeatureType, levels = feature_types),
    class = factor(class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
  )

library(ggplot2)
library(dplyr)
df_cv_by_class <- df_cv_by_class %>%
  mutate(
    class = factor(class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")),
    FeatureType = factor(FeatureType, levels = c("Abundance", "Ranking", "Pairwise_Relation"))
  )

sci_colors <- my_colors

p_cv <- ggplot(df_cv_by_class, aes(x = BioProject, y = CV, color = class, group = class)) +
  geom_line(linewidth = 0.5, alpha = 0.7) +
  geom_point(size = 2, alpha = 0.9) +
  facet_wrap(~FeatureType, ncol = 1, scales = "free_y") +
  scale_color_manual(values = sci_colors) +
  labs(
    title = "",
    x = "",
    y = "Coefficient of Variation (CV)",
    color = "Class"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = NA, linewidth = 0.3),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, color = "black", size = 8),
    axis.text.y = element_text(color = "black", size = 9),
    strip.background = element_rect(fill = NA), # 分面灰色小帽子
    strip.text = element_text(color = "black", size = 10),
    legend.position = "top",
    legend.background = element_blank()
  ) +
  guides(color = guide_legend(nrow = 2))

print(p_cv)

ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/CV_Cohort_Stability.pdf",
  p_cv,
  width = 3.5, height = 6
)


library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

metadata <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/sample_info_672_adiv.rds")
mat_p_abun <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_score_matrix.rds")
mat_p_rank <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_rank_matrix.rds")
mat_p_pair <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_pair_matrix.rds")

common_p_samples <- intersect(rownames(mat_p_abun), metadata$Run)
common_p_samples <- intersect(common_p_samples, rownames(mat_p_rank))
common_p_samples <- intersect(common_p_samples, rownames(mat_p_pair))
non_zero_p_samples <- common_p_samples[rowSums(mat_p_abun[common_p_samples, ]) > 0]

sub_metadata_p <- metadata[match(non_zero_p_samples, metadata$Run), ]
mat_p_abun <- mat_p_abun[non_zero_p_samples, ]
mat_p_rank <- mat_p_rank[non_zero_p_samples, ]
mat_p_pair <- mat_p_pair[non_zero_p_samples, ]

sub_metadata_p$class <- factor(sub_metadata_p$class)
sub_metadata_p$BioProject <- factor(sub_metadata_p$BioProject)

# 镜像对齐物种的颜色配方
my_colors <- c(
  "Healthy"      = "#4DBBD5",
  "Pneumonia"    = "#E64B35",
  "Tuberculosis" = "#00A087",
  "Fungal"       = "#3C5488"
)

feature_types <- c("Abundance", "Ranking", "Pairwise_Relation")

pathway_evaluation_list <- list()

for (type in feature_types) {
  if (type == "Abundance") {
    valid_samples <- rownames(mat_p_abun)[rowSums(mat_p_abun) > 0]
    # 功能通路得分虽然不是绝对菌数，但由于是成分/相对定量数据，Bray-Curtis 同样完美适用
    dist_mat <- vegdist(mat_p_abun[valid_samples, ], method = "bray")
  } else if (type == "Ranking") {
    valid_samples <- rownames(mat_p_rank)[apply(mat_p_rank, 1, var) > 0]
    dist_mat <- dist(mat_p_rank[valid_samples, ], method = "euclidean")
  } else if (type == "Pairwise_Relation") {
    valid_samples <- rownames(mat_p_pair)[apply(mat_p_pair, 1, function(x) !all(x == 0))]
    dist_mat <- dist(mat_p_pair[valid_samples, ], method = "manhattan")
  }

  loop_metadata <- sub_metadata_p[sub_metadata_p$Run %in% valid_samples, ]
  disp_class <- betadisper(dist_mat, group = loop_metadata$class)

  pathway_evaluation_list[[type]] <- data.frame(
    Sample         = names(disp_class$distances),
    DistToCentroid = disp_class$distances,
    Group          = loop_metadata$class,
    BioProject     = loop_metadata$BioProject,
    FeatureType    = type
  )
}

df_pathway_matrix_plot <- bind_rows(pathway_evaluation_list) %>%
  mutate(
    FeatureType = factor(FeatureType, levels = feature_types),
    Group       = factor(Group, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
  )

# 绘制镜像 $3 \times 4$ 分面箱线图
p_pathway_matrix_facet <- ggplot(df_pathway_matrix_plot, aes(x = BioProject, y = DistToCentroid, fill = Group)) +
  geom_boxplot(outlier.shape = 16, outlier.size = 0.6, width = 0.7, color = "black", linewidth = 0.3) +
  facet_grid(FeatureType ~ Group, scales = "free", space = "free_x") +
  scale_fill_manual(values = my_colors) +
  labs(
    title = "",
    x = "",
    y = "Distance to Functional Pathway Centroid"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major    = element_blank(),
    panel.grid.minor    = element_blank(),
    axis.text.x         = element_text(angle = 30, vjust = 1, hjust = 1, color = "black", size = 7.5),
    axis.text.y         = element_text(color = "black", size = 9),
    legend.position     = "none",
    strip.background    = element_rect(fill = NA, color = NA),
    strip.text          = element_text(color = "black", size = 10),
    panel.spacing       = unit(0.3, "lines")
  )

print(p_pathway_matrix_facet)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/pathway_heterogeneity_distance_to_centroid.pdf",
  p_pathway_matrix_facet,
  width = 7, height = 4
)

p_cv_by_class_list <- list()

for (type in feature_types) {
  if (type == "Abundance") {
    valid_samples <- rownames(mat_p_abun)[rowSums(mat_p_abun) > 0]
    dist_mat <- as.matrix(vegdist(mat_p_abun[valid_samples, ], method = "bray"))
  } else if (type == "Ranking") {
    valid_samples <- rownames(mat_p_rank)[apply(mat_p_rank, 1, var) > 0]
    dist_mat <- as.matrix(dist(mat_p_rank[valid_samples, ], method = "euclidean"))
  } else if (type == "Pairwise_Relation") {
    valid_samples <- rownames(mat_p_pair)[apply(mat_p_pair, 1, function(x) !all(x == 0))]
    dist_mat <- as.matrix(dist(mat_p_pair[valid_samples, ], method = "manhattan"))
  }

  loop_metadata <- sub_metadata_p[sub_metadata_p$Run %in% valid_samples, ]

  cv_df <- loop_metadata %>%
    group_by(class, BioProject) %>%
    filter(n() > 1) %>%
    do({
      samples <- .$Run
      sub_dist <- dist_mat[samples, samples]
      upper_dists <- sub_dist[upper.tri(sub_dist)]

      data.frame(
        CV = sd(upper_dists) / mean(upper_dists)
      )
    }) %>%
    ungroup() %>%
    mutate(FeatureType = type)

  p_cv_by_class_list[[type]] <- cv_df
}

df_p_cv_by_class <- bind_rows(p_cv_by_class_list) %>%
  mutate(
    FeatureType = factor(FeatureType, levels = feature_types),
    class       = factor(class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
  )

p_pathway_cv <- ggplot(df_p_cv_by_class, aes(x = BioProject, y = CV, color = class, group = class)) +
  geom_line(linewidth = 0.5, alpha = 0.7) +
  geom_point(size = 2, alpha = 0.9) +
  facet_wrap(~FeatureType, ncol = 1, scales = "free_y") +
  scale_color_manual(values = my_colors) +
  labs(
    title = "",
    x = "",
    y = "Pathway Coefficient of Variation (CV)",
    color = "Class"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x  = element_blank(),
    panel.grid.minor    = element_blank(),
    panel.grid.major.y  = element_line(color = NA, linewidth = 0.3),
    axis.text.x         = element_text(angle = 45, vjust = 1, hjust = 1, color = "black", size = 8),
    axis.text.y         = element_text(color = "black", size = 9),
    strip.background    = element_rect(fill = NA),
    strip.text          = element_text(color = "black", size = 10),
    legend.position     = "top",
    legend.background   = element_blank()
  ) +
  guides(color = guide_legend(nrow = 2))

print(p_pathway_cv)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/CV_Pathway_Cohort_Stability.pdf",
  p_pathway_cv,
  width = 3.5, height = 6
)
