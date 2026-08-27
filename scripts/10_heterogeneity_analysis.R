# 10_heterogeneity_analysis.R
library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

metadata <- readRDS(file.path(out_dir, "sample_info_672_adiv.rds"))
mat_abundance <- readRDS(file.path(out_dir, "train_genus_abundance_matrix.rds"))
mat_rank <- readRDS(file.path(out_dir, "train_genus_rank_matrix.rds"))
mat_pair <- readRDS(file.path(out_dir, "train_genus_pair_matrix.rds"))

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
    Group = loop_metadata$class, # 4 disease groups
    BioProject = loop_metadata$BioProject, # 12 batches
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
ggsave(file.path(out_dir, "heterogeneity_distance_to_centrcid.pdf"),
  p_matrix_facet,
  width = 7, height = 4
)

library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
feature_types <- c("Abundance", "Ranking", "Pairwise_Relation")
cv_by_class_list <- list()

for (type in feature_types) {
  # Choose the distance matrix according to the feature space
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

  # CORE CHANGE: group by class and BioProject simultaneously and compute the CV of pairwise within-project distances per disease
  cv_df <- loop_metadata %>%
    group_by(class, BioProject) %>%
    filter(n() > 1) %>% # drop Projects with too few samples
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
    strip.background = element_rect(fill = NA), # strip header without gray fill
    strip.text = element_text(color = "black", size = 10),
    legend.position = "top",
    legend.background = element_blank()
  ) +
  guides(color = guide_legend(nrow = 2))

print(p_cv)

ggsave(file.path(out_dir, "CV_Cohort_Stability.pdf"),
  p_cv,
  width = 3.5, height = 6
)


library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

metadata <- readRDS(file.path(out_dir, "sample_info_672_adiv.rds"))
mat_p_abun <- readRDS(file.path(out_dir, "train_pathway_score_matrix.rds"))
mat_p_rank <- readRDS(file.path(out_dir, "train_pathway_rank_matrix.rds"))
mat_p_pair <- readRDS(file.path(out_dir, "train_pathway_pair_matrix.rds"))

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

# Color scheme mirrored from the taxonomy colors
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
    # Pathway scores are not absolute cell counts, but as compositional/relative data Bray-Curtis applies equally well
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

# Draw the mirrored 3 x 4 faceted boxplot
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
ggsave(file.path(out_dir, "pathway_heterogeneity_distance_to_centroid.pdf"),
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
ggsave(file.path(out_dir, "CV_Pathway_Cohort_Stability.pdf"),
  p_pathway_cv,
  width = 3.5, height = 6
)
