# 09_feature_engineering.R
ps_train <- readRDS(file.path(data_dir, "16S_ps_phyloseq_train.rds"))
ps_genus <- tax_glom(ps_train, taxrank = "Genus")
taxa.pure <- readRDS(file.path(data_dir, "taxa_final.rds"))
metadata <- readRDS(file.path(data_dir, "sample_info_672_adiv.rds"))
library(tidyverse)
library(phyloseq)
library(compositions)
library(caret)
library(randomForest)

ps_genus_filt <- filter_taxa(ps_genus, function(x) sum(x > 0) > (0.005 * nsamples(ps_genus)), TRUE)
otu_raw <- as.matrix(otu_table(ps_genus_filt))
if (!taxa_are_rows(ps_genus_filt)) {
  otu_raw <- t(otu_raw)
}

otu_matrix <- t(otu_raw)
colnames(otu_matrix) <- taxa.pure[rownames(otu_raw), "Genus"]
genus_names <- colnames(otu_matrix)
train_genus_names <- genus_names
saveRDS(train_genus_names, file.path(out_dir, "train_genus_names.rds"))
otu_matrix <- as.data.frame(otu_matrix) %>% as.matrix()
n_taxa <- ncol(otu_matrix)
n_features <- n_taxa * (n_taxa - 1) / 2
pair_matrix <- matrix(nrow = nrow(otu_matrix), ncol = n_features)
pair_names <- character(n_features)
pb <- txtProgressBar(min = 0, max = n_taxa - 1, style = 3)
k <- 1
message("Generating pairwise-comparison feature matrix (~230,000 features)...")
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
saveRDS(pair_matrix, file.path(out_dir, "train_genus_pair_matrix.rds"))


otu_rank <- apply(otu_raw, 2, function(x) rank(x, ties.method = "average"))
otu_rank_t <- t(otu_rank) # transpose back: samples as rows, features as columns
colnames(otu_rank_t) <- taxa_names(ps_genus_filt)
colnames(otu_rank_t) <- taxa.pure[colnames(otu_rank_t), "Genus"]
saveRDS(otu_rank_t, file.path(out_dir, "train_genus_rank_matrix.rds"))


path_abun_file <- picrust_path_abun
path_data <- fread(path_abun_file, data.table = FALSE) %>%
  column_to_rownames("pathway")
common_samples <- intersect(rownames(otu_matrix), metadata$Run)
path_data_sub <- path_data[, common_samples]
pathway_matrix_t <- t(as.matrix(path_data_sub)) # transposed: [472 samples x N pathways]
pathway_names <- colnames(pathway_matrix_t)
n_pathways <- ncol(pathway_matrix_t)
n_path_features <- n_pathways * (n_pathways - 1) / 2
pair_path_matrix <- matrix(nrow = nrow(pathway_matrix_t), ncol = n_path_features)
pair_path_names <- character(n_path_features)
pb_path <- txtProgressBar(min = 0, max = n_pathways - 1, style = 3)
k <- 1
message("Generating pathway pairwise-comparison feature matrix (", n_pathways, " pathways in total)...")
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
message("\nPathway feature matrix generated! Number of features: ", ncol(pair_path_matrix)) # 220780
saveRDS(pair_path_matrix, file.path(out_dir, "train_pathway_pair_matrix.rds"))

metadata <- readRDS(file.path(out_dir, "sample_info_672_adiv.rds"))
metadata_test <- subset(metadata, metadata$dataset == "Test")
target_samples <- as.character(metadata_test$Run)
ps_genus_allsample <- readRDS(file.path(out_dir, "ps_genus_allsample.rds"))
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
n_taxa <- ncol(otu_matrix)
n_features <- n_taxa * (n_taxa - 1) / 2
pair_matrix <- matrix(nrow = nrow(otu_matrix), ncol = n_features)
pair_names <- character(n_features)
pb <- txtProgressBar(min = 0, max = n_taxa - 1, style = 3)
k <- 1
message("Generating pairwise-comparison feature matrix (~230,000 features)...")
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
saveRDS(pair_matrix, file.path(out_dir, "test_genus_pair_matrix.rds"))


otu_rank <- apply(otu_raw, 2, function(x) rank(x, ties.method = "average"))
otu_rank_t <- t(otu_rank)
colnames(otu_rank_t) <- taxa_names(ps_genus_test)
colnames(otu_rank_t) <- taxa.pure[colnames(otu_rank_t), "Genus"]
saveRDS(otu_rank_t, file.path(out_dir, "test_genus_rank_matrix.rds"))


path_abun_file <- picrust_path_abun
path_data <- fread(path_abun_file, data.table = FALSE) %>%
  column_to_rownames("pathway")
common_samples <- intersect(colnames(path_data), metadata_test$Run)
path_data_sub <- path_data[, common_samples]
pathway_matrix_t <- t(as.matrix(path_data_sub))
pathway_names <- colnames(pathway_matrix_t)
saveRDS(pathway_names, file.path(out_dir, "test_pathway_names.rds"))
n_pathways <- ncol(pathway_matrix_t)
n_path_features <- n_pathways * (n_pathways - 1) / 2
pair_path_matrix <- matrix(nrow = nrow(pathway_matrix_t), ncol = n_path_features)
pair_path_names <- character(n_path_features)
pb_path <- txtProgressBar(min = 0, max = n_pathways - 1, style = 3)
k <- 1
message("Generating pathway pairwise-comparison feature matrix (", n_pathways, " pathways in total)...")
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
message("\nPathway feature matrix generated! Number of features: ", ncol(pair_path_matrix))
saveRDS(pair_path_matrix, file.path(out_dir, "test_pathway_pair_matrix.rds"))

pathway_rank <- apply(path_data_sub, 2, rank) %>% t()
colnames(pathway_rank) <- paste0("PWY_", colnames(pathway_rank))
saveRDS(pathway_rank, file.path(out_dir, "test_pathway_rank_matrix.rds"))
