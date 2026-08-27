suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(caret)
  library(pROC)
  library(future.apply)
  library(ggplot2)
  library(ggsci)
  library(glue)
  library(purrr)
  library(data.table)
  library(entropy)
  library(parallel)
  library(pbmcapply) # 进度条核心包
})

setwd("/mnt/data1/mNGS/16s/result_mode_rmbatch")
input_dir <- "/mnt/data1/mNGS/16s/result_mode_rmbatch"
outdir <- "16s_multiclass_mode_2026_spearman_addraw"
if (!dir.exists(outdir)) dir.create(outdir)

train_feature_list <- list(
  pathway_score = readRDS(file.path(input_dir, "train_pathway_score_matrix.rds")),
  pathway_pair = readRDS(file.path(input_dir, "train_pathway_pair_matrix.rds")),
  pathway_rank = readRDS(file.path(input_dir, "train_pathway_rank_matrix.rds")),
  genus_abundence = readRDS(file.path(input_dir, "train_genus_abundance_matrix.rds")),
  genus_pair = readRDS(file.path(input_dir, "train_genus_pair_matrix.rds")),
  genus_rank = readRDS(file.path(input_dir, "train_genus_rank_matrix.rds"))
)

test_feature_list <- list(
  pathway_score = readRDS(file.path(input_dir, "test_pathway_score_matrix.rds")),
  pathway_pair = readRDS(file.path(input_dir, "test_pathway_pair_matrix.rds")),
  pathway_rank = readRDS(file.path(input_dir, "test_pathway_rank_matrix.rds")),
  genus_abundence = readRDS(file.path(input_dir, "test_genus_abundance_matrix.rds")),
  genus_pair = readRDS(file.path(input_dir, "test_genus_pair_matrix.rds")),
  genus_rank = readRDS(file.path(input_dir, "test_genus_rank_matrix.rds"))
)

metadata <- readRDS(file.path(input_dir, "sample_info_672_adiv.rds"))
metadata$class <- make.names(as.character(metadata$class))
y_vec <- factor(metadata$class)
names(y_vec) <- rownames(metadata)

train_sample <- subset(metadata, dataset == "Train") %>% pull(Run)
test_sample <- subset(metadata, dataset == "Test") %>% pull(Run)
filter_high_entropy <- function(x, top_percentile = 0.5) {
  calc_ent <- function(vec) {
    if (all(vec == vec[1])) {
      return(0)
    }
    counts <- table(cut(vec, breaks = 10, include.lowest = TRUE))
    entropy.plugin(counts)
  }
  entropies <- apply(x, 2, calc_ent)
  med <- median(entropies)
  mad_val <- mad(entropies)
  keep_feats <- names(entropies[entropies > (med + mad_val)])
  min_keep <- max(2, floor(ncol(x) * top_percentile))
  if (length(keep_feats) < min_keep) {
    keep_feats <- names(sort(entropies, decreasing = TRUE)[1:min_keep])
  }
  message(sprintf("  Entropy filter: %d -> %d", ncol(x), length(keep_feats)))
  x[, keep_feats, drop = FALSE]
}

# 2.2 相关性初筛
size_filter_correlation <- function(x, y, upper_cap = 500) {
  cors <- apply(x, 2, function(f) abs(cor(as.numeric(y), f, method = "spearman")))
  thresh <- median(cors) + mad(cors)
  keep_feats <- names(cors[cors >= thresh])
  if (length(keep_feats) < 20) {
    keep_feats <- names(sort(cors, decreasing = TRUE)[1:min(upper_cap, ncol(x))])
  }
  if (length(keep_feats) > upper_cap) {
    keep_feats <- names(sort(cors, decreasing = TRUE)[1:upper_cap])
  }
  message(sprintf("  Correlation filter: %d -> %d", ncol(x), length(keep_feats)))
  x[, keep_feats, drop = FALSE]
}

# 2.3 冗余过滤
filter_redundant_features <- function(x, y, threshold = 0.90) {
  y_numeric <- as.numeric(factor(y))
  feat_y_cors <- apply(x, 2, function(f) abs(cor(y_numeric, f, method = "spearman")))
  cor_mat <- cor(x, method = "spearman") # spearman
  cor_mat[upper.tri(cor_mat, diag = TRUE)] <- 0
  high_cor_idx <- which(abs(cor_mat) > threshold, arr.ind = TRUE)
  if (nrow(high_cor_idx) == 0) {
    return(x)
  }
  drop_feats <- c()
  for (i in 1:nrow(high_cor_idx)) {
    f1 <- colnames(x)[high_cor_idx[i, 1]]
    f2 <- colnames(x)[high_cor_idx[i, 2]]
    if (f1 %in% drop_feats || f2 %in% drop_feats) next
    if (feat_y_cors[f1] < feat_y_cors[f2]) drop_feats <- c(drop_feats, f1) else drop_feats <- c(drop_feats, f2)
  }
  keep_feats <- setdiff(colnames(x), drop_feats)
  message(sprintf("  Redundancy filter: %d -> %d (dropped %d)", ncol(x), length(keep_feats), length(drop_feats)))
  x[, keep_feats, drop = FALSE]
}

# 2.4 均衡采样
undersample_data <- function(x, y) {
  y <- factor(y)
  tbl <- table(y)
  if (length(tbl) < 2 || min(tbl) < 2) {
    return(NULL)
  }
  n_min <- min(tbl)
  idx <- unlist(lapply(names(tbl), function(cl) sample(which(y == cl), n_min)))
  data.frame(y = y[idx], x[idx, , drop = FALSE])
}

# 2.5 多分类评估 (LDA OvR AUC)
eval_multiclass_auc <- function(x, y, feats) {
  df_tmp <- data.frame(y = y, x[, feats, drop = FALSE], check.names = TRUE)
  fit <- tryCatch(
    {
      MASS::lda(y ~ ., data = df_tmp)
    },
    error = function(e) {
      return(NULL)
    }
  )
  if (is.null(fit)) {
    return(0.5)
  }
  pred <- predict(fit, df_tmp)$posterior
  as.numeric(pROC::multiclass.roc(df_tmp$y, pred)$auc)
}

# 2.6 SFS 筛选
sfs_multiclass_auc <- function(x, y, max_features = 10) {
  selected <- character(0)
  remaining <- colnames(x)
  best_auc <- 0
  for (i in seq_len(min(max_features, ncol(x)))) {
    aucs <- sapply(remaining, function(f) {
      tryCatch(eval_multiclass_auc(x, y, c(selected, f)), error = function(e) NA)
    })
    if (all(is.na(aucs))) break
    best_feat <- names(which.max(aucs))
    if (is.na(aucs[best_feat]) || aucs[best_feat] <= best_auc) break
    best_auc <- aucs[best_feat]
    selected <- c(selected, best_feat)
    remaining <- setdiff(remaining, best_feat)
  }
  selected
}

RNGkind("L'Ecuyer-CMRG")
fs_results <- list()

for (mod_name in names(train_feature_list)[c(1, 4)]) {
  cat(glue("\n\n{strrep('=', 50)}\n"))
  cat(glue("[ {Sys.time()} ] 处理模态: {mod_name}\n"))
  cat(glue("{strrep('=', 50)}\n"))

  # 预处理
  x_mod <- train_feature_list[[mod_name]]
  y_mod <- y_vec[rownames(x_mod)]
  x_mod[is.na(x_mod)] <- 0
  col_vars <- apply(x_mod, 2, var)
  x_mod <- x_mod[, !is.na(col_vars) & col_vars > 1e-6, drop = FALSE]

  # 特征初筛
  x_mod <- filter_high_entropy(x_mod, top_percentile = 0.5)
  x_mod <- size_filter_correlation(x_mod, y_mod, upper_cap = 1000)
  x_mod <- filter_redundant_features(x_mod, y_mod, threshold = 0.95)

  # 并行 Bootstrap
  n_boot <- 1000
  cat(glue("🚀 并行迭代中 (8核)... 观察下方进度条:\n"))

  boot_list <- pbmclapply(1:n_boot, function(i) {
    idx <- sample(seq_len(nrow(x_mod)), replace = TRUE)
    df_bal <- undersample_data(x_mod[idx, , drop = FALSE], y_mod[idx])
    if (is.null(df_bal)) {
      return(NULL)
    }
    sfs_multiclass_auc(df_bal[, -1], df_bal$y, max_features = 10)
  }, mc.cores = 8, mc.set.seed = TRUE)

  # 统计结果
  valid_boots <- Filter(Negate(is.null), boot_list)
  if (length(unlist(valid_boots)) == 0) {
    feature_freq <- setNames(numeric(0), character(0))
  } else {
    feature_freq <- sort(table(unlist(valid_boots)), decreasing = TRUE)
  }

  fs_results[[mod_name]] <- list(feature_frequency = feature_freq, n_valid_iterations = length(valid_boots))
  saveRDS(fs_results, file = glue("{outdir}/fs_results_temp.rds"))
  cat(glue("\n✅ {mod_name} 完成!\n"))
}

fs_results_old <- readRDS(glue("/mnt/data1/mNGS/16s/result_mode_rmbatch/16s_multiclass_mode_2026_spearman/fs_results_multiclass.rds"))
fs_results <- c(fs_results_old, fs_results)
saveRDS(fs_results, file = glue("{outdir}/fs_results_multiclass.rds"))


selected_features <- lapply(fs_results, function(res) {
  n <- res$n_valid_iterations
  freqs <- as.numeric(res$feature_frequency)

  p_values <- sapply(freqs, function(x) {
    binom.test(x, n, p = 0.01, alternative = "greater")$p.value
  })
  adj_p <- p.adjust(p_values, method = "BH")
  significant_feats <- names(res$feature_frequency)[adj_p < 0.05]
  if (length(significant_feats) < 5) {
    significant_feats <- names(res$feature_frequency)[1:min(10, length(res$feature_frequency))]
  }
  return(significant_feats)
})
saveRDS(selected_features, file = glue("{outdir}/selected_features_list.rds"))
message("\n🎉 全部任务圆满完成！")

selected_features <- readRDS(glue("{outdir}/selected_features_list.rds"))
compare_type <- levels(y_vec)
is_multiclass <- length(compare_type) > 2
ctrl <- trainControl(
  method = "repeatedcv",
  number = 10,
  repeats = 5,
  classProbs = TRUE,
  summaryFunction = if (is_multiclass) multiClassSummary else twoClassSummary,
  savePredictions = "final",
  sampling = "down", # 类别不平衡时开启
  allowParallel = TRUE
)
all_models <- c("glmnet", "rf", "lda", "svmRadial", "knn")

run_modality_models_comprehensive <- function(mod_name, train_x, test_x, y_vec, selected_feats, train_ids, test_ids) {
  message(glue("\n🚀 正在处理模态: {mod_name} (特征数: {length(selected_feats)})"))

  # 1. 数据准备与列名规范化
  colnames(train_x) <- make.names(colnames(train_x))
  colnames(test_x) <- make.names(colnames(test_x))
  common_feats <- intersect(make.names(selected_feats), colnames(test_x))

  train_df <- as.data.frame(train_x[train_ids, common_feats, drop = FALSE])
  test_df <- as.data.frame(test_x[test_ids, common_feats, drop = FALSE])

  train_df$y <- y_vec[train_ids]
  test_df$y <- y_vec[test_ids]

  # 2. 逐个模型训练
  mod_results <- map_dfr(all_models, function(m_name) {
    cat(glue("  -> 正在训练模型: {m_name}... "))

    set.seed(2026)

    fit <- tryCatch(
      {
        train(y ~ .,
          data = train_df,
          method = m_name,
          metric = if (is_multiclass) "Accuracy" else "ROC",
          trControl = ctrl,
          preProcess = c("zv", "center", "scale")
        )
      },
      error = function(e) {
        return(NULL)
      }
    )

    if (is.null(fit)) {
      return(NULL)
    }

    # 3. 获取预测概率
    ts_prob <- predict(fit, test_df, type = "prob")
    tr_prob <- predict(fit, train_df, type = "prob")
    ts_pred <- predict(fit, test_df)

    # 4. 计算指标
    cm <- confusionMatrix(ts_pred, test_df$y)

    # --- 计算 AUC ---
    if (is_multiclass) {
      tr_auc <- as.numeric(pROC::multiclass.roc(train_df$y, tr_prob)$auc)
      ts_auc <- as.numeric(pROC::multiclass.roc(test_df$y, ts_prob)$auc)
    } else {
      tr_auc <- as.numeric(pROC::roc(train_df$y, tr_prob[, 2], quiet = T)$auc)
      ts_auc <- as.numeric(pROC::roc(test_df$y, ts_prob[, 2], quiet = T)$auc)
    }

    # --- 构造性能汇总行 ---
    overall_tbl <- tibble(
      modality      = mod_name,
      model         = m_name,
      train_AUC     = tr_auc,
      test_AUC      = ts_auc,
      test_Accuracy = cm$overall["Accuracy"],
      test_Kappa    = cm$overall["Kappa"]
    )

    # --- 核心修改：提取 By Class 指标 (增加 Balanced Accuracy) ---
    class_metrics_raw <- as.data.frame(cm$byClass)

    # 计算 Macro 平均
    macro_metrics <- class_metrics_raw %>%
      summarise(
        test_Macro_F1 = mean(F1, na.rm = TRUE),
        test_Macro_Recall = mean(Recall, na.rm = TRUE),
        test_Macro_Precision = mean(Precision, na.rm = TRUE)
      )

    # 展开每一类的具体指标
    class_metrics_flat <- class_metrics_raw %>%
      mutate(Class = gsub("Class: ", "", rownames(.))) %>%
      # 这里增加了 `Balanced Accuracy` 并处理列名中的空格
      pivot_longer(
        cols = c(Sensitivity, Specificity, Precision, Recall, F1, `Balanced Accuracy`),
        names_to = "Metric", values_to = "Val"
      ) %>%
      mutate(Metric = gsub(" ", "_", Metric)) %>% # 把空格换成下划线
      mutate(ColName = paste0("test_", Metric, "_", Class)) %>%
      select(ColName, Val) %>%
      pivot_wider(names_from = ColName, values_from = Val)

    # 5. 保存结果
    model_save_path <- file.path(outdir, glue("{mod_name}_{m_name}.rds"))
    saveRDS(fit, model_save_path)

    sample_probs <- cbind(SampleID = rownames(test_df), True = as.character(test_df$y), Pred = as.character(ts_pred), ts_prob)
    saveRDS(sample_probs, file.path(outdir, glue("{mod_name}_{m_name}_sample_probs.rds")))

    cat(glue("✅ 完成! Test AUC: {round(ts_auc, 4)}\n"))

    return(bind_cols(overall_tbl, macro_metrics, class_metrics_flat))
  })

  return(mod_results)
}
# 确保 compare_type 和 is_multiclass 已定义
compare_type <- levels(y_vec)
is_multiclass <- length(compare_type) > 2

# 运行循环
roc_results_list <- list()
for (mod in names(train_feature_list)) {
  roc_results_list[[mod]] <- run_modality_models_comprehensive(
    mod_name       = mod,
    train_x        = train_feature_list[[mod]],
    test_x         = test_feature_list[[mod]],
    y_vec          = y_vec,
    selected_feats = selected_features[[mod]],
    train_ids      = train_sample,
    test_ids       = test_sample
  )
}

# 最终性能大表
roc_results_df <- bind_rows(roc_results_list)
saveRDS(roc_results_df, glue("{outdir}/all_models_performance_comprehensive.rds"))
write.csv(roc_results_df, glue("{outdir}/all_models_performance_comprehensive.csv"), row.names = FALSE)
library(tidyverse)
roc_results_df <- readRDS(glue("{outdir}/all_models_performance_comprehensive.rds"))
optimized_selection <- roc_results_df %>%
  mutate(
    AUC_Gap = train_AUC - test_AUC,
    Robust_Score = (test_AUC * 0.4) +
      (test_Macro_F1 * 0.2) +
      ((1 - AUC_Gap) * 0.3) +
      (test_Kappa * 0.1)
  ) %>%
  group_by(modality) %>%
  slice_max(Robust_Score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(Robust_Score))

print("基于稳健性算法选出的最优模型：")
print(optimized_selection %>% select(modality, model, test_AUC, AUC_Gap, Robust_Score))

library(ggrepel)
library(ggsci)
my_colors <- c(
  "Healthy" = "#4DBBD5",
  "Pneumonia" = "#E64B35",
  "Tuberculosis" = "#00A087",
  "Fungal" = "#3C5488"
)
roc_results_df$modality <- factor(roc_results_df$modality, levels = c(
  "pathway_score", "pathway_pair", "pathway_rank",
  "genus_abundence", "genus_pair", "genus_rank"
))
p_quadrant <- ggplot(
  roc_results_df %>% mutate(AUC_Gap = train_AUC - test_AUC),
  aes(x = test_AUC, y = 1 - AUC_Gap, color = modality)
) +
  geom_point(aes(size = test_Macro_F1), alpha = 0.7) +
  geom_text_repel(aes(label = paste0(model)),
    size = 3, show.legend = F, force = 2,
    force_pull = 0.5, box.padding = 0.6,
    point.padding = 0.2, segment.size = 0.5, max.overlaps = Inf
  ) +
  geom_vline(xintercept = 0.85, linetype = "dashed", color = "gray60") +
  geom_hline(yintercept = 0.90, linetype = "dashed", color = "gray60") +
  scale_color_npg() +
  coord_fixed(ratio = 1) +
  labs(
    title = "",
    x = "Test AUC (Power)",
    y = "1 - AUC Gap (Generalization)",
    size = "Macro F1"
  ) +
  theme_bw() +
  theme(
    aspect.ratio = 1, # 强制绘图面板为正方形
    legend.background = element_rect(fill = alpha("white", 0.5)),
    plot.title = element_text(hjust = 0.5)
  )
ggsave(glue("{outdir}/Model_Selection_Quadrant.pdf"), p_quadrant, width = 6, height = 5.5)


best_of_all <- optimized_selection[1, ]
best_pred_path <- file.path(outdir, paste0(best_of_all$modality, "_", best_of_all$model, "_sample_probs.rds"))

if (file.exists(best_pred_path)) {
  res_data <- readRDS(best_pred_path)
  message("✅ 成功加载最优模型预测数据: ", best_of_all$modality, " + ", best_of_all$model)
} else {
  stop("❌ 未找到预测概率文件，请检查文件名规则是否为: ", best_pred_path)
}
target_classes <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
res_data$Pred <- colnames(res_data[, target_classes])[max.col(res_data[, target_classes], ties.method = "first")]
library(ggplot2)
library(pROC)
library(ggsci)
library(dplyr)

target_classes <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
roc_list <- list()
model_name_upper <- toupper(best_of_all$model) # 算法名大写
for (i in seq_along(target_classes)) {
  current_class <- target_classes[i]
  if (!current_class %in% colnames(res_data)) next

  y_true <- ifelse(res_data$True == current_class, 1, 0)
  y_prob <- as.numeric(res_data[[current_class]])
  roc_obj <- roc(y_true, y_prob, quiet = TRUE)
  display_label <- paste0(current_class, " | ", model_name_upper, " | AUC: ", round(roc_obj$auc, 3))

  roc_list[[i]] <- data.frame(
    FPR = 1 - roc_obj$specificities,
    TPR = roc_obj$sensitivities,
    Display_Label = display_label,
    raw_auc = as.numeric(roc_obj$auc)
  ) %>% arrange(FPR, TPR)
}

plot_roc_df <- bind_rows(roc_list)
plot_roc_df$Display_Label <- factor(plot_roc_df$Display_Label,
  levels = unique(plot_roc_df$Display_Label[order(-plot_roc_df$raw_auc)])
)
my_ROC_colors <- c("#4DBBD5", "#E64B35", "#3C5488", "#00A087")
names(my_ROC_colors) <- unique(plot_roc_df$Display_Label)


p_roc_km_style <- ggplot(plot_roc_df, aes(x = FPR, y = TPR, color = Display_Label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey70", size = 0.6) +
  geom_step(size = 1.1, direction = "hv", alpha = 0.9) +
  scale_color_manual(values = my_ROC_colors) +
  coord_fixed() +
  theme_bw() +
  labs(
    title = "Clinical Diagnostic Performance (Step-wise ROC)",
    x = "1 - Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)",
    color = "Classification | Model | AUC"
  ) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey95"),
    legend.position = c(0.62, 0.22),
    legend.background = element_rect(fill = alpha("white", 0.6), color = "grey80"),
    legend.text = element_text(size = 12),
    plot.title = element_text(size = 12)
  )

# 保存
ggsave(file.path(outdir, "Figure_Final_ROC_KM_Style.pdf"), p_roc_km_style, width = 5, height = 5)

## 增加置信区间

roc_list <- list()

for (i in seq_along(target_classes)) {
  current_class <- target_classes[i]
  if (!current_class %in% colnames(res_data)) next

  y_true <- ifelse(res_data$True == current_class, 1, 0)
  y_prob <- as.numeric(res_data[[current_class]])
  roc_obj <- roc(y_true, y_prob, quiet = TRUE)

  # 1. 计算 AUC 置信区间 (用于图例)
  auc_ci <- ci.auc(roc_obj)
  display_label <- paste0(
    current_class, " | AUC: ", round(auc_ci[2], 3),
    " (95% CI: ", round(auc_ci[1], 3), "-", round(auc_ci[3], 3), ")"
  )

  # 2. 计算 曲线 置信区间 (使用固定步长)
  # 设置 specificities 确保所有类别生成的行数一致 (51行)
  ciobj <- ci.se(roc_obj, specificities = seq(0, 1, 0.02), boot.n = 100)

  # 转换为矩阵再转 data.frame，确保能通过索引提取
  dat_ci <- as.data.frame(as.matrix(ciobj))

  roc_list[[i]] <- data.frame(
    FPR = 1 - as.numeric(rownames(dat_ci)),
    TPR = dat_ci[, 2], # 第2列通常是 Median (50%)
    Lower = dat_ci[, 1], # 第1列是 2.5%
    Upper = dat_ci[, 3], # 第3列是 97.5%
    Display_Label = display_label,
    raw_auc = as.numeric(roc_obj$auc)
  )
}

plot_roc_df <- bind_rows(roc_list)

plot_roc_df$Display_Label <- factor(plot_roc_df$Display_Label,
  levels = unique(plot_roc_df$Display_Label)[c(2, 3, 1, 4)]
)
my_ROC_colors <- c("#4DBBD5", "#E64B35", "#3C5488", "#00A087")
names(my_ROC_colors) <- unique(plot_roc_df$Display_Label)
p_roc_km_style <- ggplot(plot_roc_df, aes(x = FPR, y = TPR, color = Display_Label, fill = Display_Label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey70") +
  # 增加置信区间阴影层
  geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.15, color = NA) +
  # 绘制阶梯线
  geom_step(size = 1.1, direction = "hv") +
  scale_color_manual(values = my_ROC_colors) +
  scale_fill_manual(values = my_ROC_colors) + # 阴影颜色与线条一致
  coord_fixed() +
  theme_bw() +
  labs(
    title = "Clinical Diagnostic Performance with 95% CI",
    x = "1 - Specificity",
    y = "Sensitivity",
    color = "Classification | AUC (95% CI)",
    fill = "Classification | AUC (95% CI)"
  ) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey95"),
    legend.position = c(0.55, 0.22),
    legend.background = element_rect(fill = alpha("white", 0.6), color = "grey80"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 10)
  )
ggsave(file.path(outdir, "Figure_Final_ROC_KM_Style_add_ci.pdf"), p_roc_km_style, width = 5, height = 5)

## 校准曲线 (Calibration Curve)

library(plyr)
cal_data <- res_data %>%
  select(True, all_of(target_classes)) %>%
  mutate(True = factor(True, levels = target_classes))

cal_obj <- calibration(True ~ Healthy + Pneumonia + Fungal + Tuberculosis,
  data = cal_data,
  cuts = 10
) # 分10个区间

# 3. 绘图
p_cal <- ggplot(cal_obj) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = my_colors) + # 使用你定义的颜色
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, color = "black", size = 12),
    axis.text.y = element_text(color = "black", size = 12),
    axis.title.y = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.5),
    legend.position = "none",
    plot.title = element_text(size = 12, color = "black")
  ) +
  labs(
    title = "Multiclass Probability Calibration (Test Set)",
    x = "Predicted Probability",
    y = "Observed Proportion",
    color = "Category"
  ) +
  theme(aspect.ratio = 1, legend.position = "bottom")

ggsave(file.path(outdir, "Figure_Final_Calibration_Curve.pdf"), p_cal, width = 5, height = 5.5)

## Bootstrap AUC 稳健性评估
n_boot <- 1000
boot_aucs <- numeric(n_boot)
set.seed(123)
message("正在进行测试集 Bootstrap 验证...")
for (i in 1:n_boot) {
  boot_idx <- sample(1:nrow(res_data), replace = TRUE)
  boot_samp <- res_data[boot_idx, ]
  boot_prob_mat <- as.matrix(boot_samp[, target_classes])
  boot_aucs[i] <- as.numeric(multiclass.roc(boot_samp$True, boot_prob_mat)$auc)
}

boot_df <- data.frame(AUC = boot_aucs)
mean_auc <- mean(boot_aucs)
ci_lower <- quantile(boot_aucs, 0.025)
ci_upper <- quantile(boot_aucs, 0.975)

p_boot <- ggplot(boot_df, aes(x = AUC)) +
  geom_histogram(aes(y = ..density..), bins = 30, fill = "steelblue", color = "white", alpha = 0.7) +
  geom_density(color = "darkblue", size = 1) +
  geom_vline(
    xintercept = c(ci_lower, mean_auc, ci_upper),
    linetype = c("dashed", "solid", "dashed"),
    color = c("red", "black", "red"), size = 0.8
  ) +
  annotate("text",
    x = mean_auc, y = 5,
    label = glue("Mean: {round(mean_auc, 3)}\n95% CI: [{round(ci_lower,3)}-{round(ci_upper,3)}]"),
    vjust = -1, fontface = "bold"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, color = "black", size = 12),
    axis.text.y = element_text(color = "black", size = 12),
    axis.title.y = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.5),
    legend.position = "none",
    plot.title = element_text(size = 12, color = "black")
  ) +
  labs(
    title = "Model Robustness: Bootstrap AUC Distribution",
    subtitle = paste0("Model: ", best_of_all$modality, " + ", best_of_all$model),
    x = "Multiclass AUC (Resampled Test Set)",
    y = "Density"
  )

ggsave(file.path(outdir, "Figure_Final_Bootstrap_AUC.pdf"), p_boot, width = 4, height = 3.5)

library(pROC)
library(scales)
target_classes <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
threshold_data <- data.frame(Class = character(), Best_Thresh = numeric(), stringsAsFactors = FALSE)

for (cls in target_classes) {
  # 构建二分类向量
  y_true <- ifelse(res_data$True == cls, 1, 0)
  y_prob <- as.numeric(res_data[[cls]])

  # 计算ROC并获取约登指数最佳阈值
  roc_obj <- roc(y_true, y_prob, quiet = TRUE)
  best_t <- coords(roc_obj, "best", ret = "threshold", transpose = TRUE)[1]

  threshold_data <- rbind(threshold_data, data.frame(Class = cls, Best_Thresh = best_t))
}


# Class Best_Thresh
# Healthy   0.2377388
# Pneumonia   0.1888364
# Fungal   0.2478258
# Tuberculosis   0.3334288

# 2. 准备绘图长表
cal_df <- res_data %>%
  select(True, all_of(target_classes)) %>%
  pivot_longer(cols = all_of(target_classes), names_to = "Class", values_to = "Prob") %>%
  mutate(Actual = ifelse(True == Class, 1, 0))
cal_df$Class <- factor(cal_df$Class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
threshold_data$Class <- factor(threshold_data$Class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
p_cal_youden <- ggplot(cal_df, aes(x = Prob, y = Actual, color = Class)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_smooth(aes(fill = Class), method = "loess", se = TRUE, alpha = 0.15, size = 1.1) +
  geom_vline(
    data = threshold_data, aes(xintercept = Best_Thresh),
    linetype = "dotted", color = "darkred", size = 0.8
  ) +
  geom_text(
    data = threshold_data, aes(
      x = Best_Thresh, y = 0.75,
      label = paste0("Youden: ", round(Best_Thresh, 2))
    ),
    color = "darkred", angle = 90, vjust = -0.5, size = 3
  ) +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  scale_x_continuous(limits = c(0, 1), labels = label_percent()) +
  scale_y_continuous(limits = c(0, 1), labels = label_percent()) +
  facet_wrap(~Class, nrow = 2) +
  theme_bw() +
  labs(
    title = "Calibration Curves with Youden Optimal Thresholds",
    subtitle = "Dotted red lines indicate the optimal clinical decision threshold",
    x = "Predicted Probability",
    y = "Observed Proportion",
    caption = "Smoothed via Loess; Thresholds optimized by Youden Index"
  ) +
  theme(legend.position = "none", strip.background = element_rect(fill = NA), aspect.ratio = 1)

ggsave(file.path(outdir, "Figure_Final_Calibration_with_Youden.pdf"), p_cal_youden, width = 6.5, height = 6.5)


library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

cal_df <- res_data %>%
  select(True, all_of(target_classes)) %>%
  pivot_longer(cols = all_of(target_classes), names_to = "Class", values_to = "Prob") %>%
  mutate(Actual = ifelse(True == Class, 1, 0))

cal_df$Class <- factor(cal_df$Class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
threshold_data$Class <- factor(threshold_data$Class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))

set.seed(123)
B_res <- 1000

brier_ci_data <- data.frame(
  Class = levels(cal_df$Class),
  stringsAsFactors = FALSE
)

brier_ci_list <- lapply(levels(cal_df$Class), function(cl) {
  sub_df <- cal_df[cal_df$Class == cl, ]
  n <- nrow(sub_df)
  brier_point <- mean((sub_df$Prob - sub_df$Actual)^2)
  boot_scores <- replicate(B_res, {
    boot_idx <- sample(1:n, size = n, replace = TRUE)
    mean((sub_df$Prob[boot_idx] - sub_df$Actual[boot_idx])^2)
  })
  ci <- quantile(boot_scores, probs = c(0.025, 0.975))
  label_text <- sprintf(
    "Brier: %.3f\n(95%sCI: %.3f - %.3f)",
    brier_point, "% ", ci[1], ci[2]
  )

  return(data.frame(Class = cl, Brier = brier_point, Brier_Label = label_text))
})
brier_data <- do.call(rbind, brier_ci_list)
brier_data$Class <- factor(brier_data$Class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
annot_data <- threshold_data %>%
  left_join(brier_data, by = "Class")
p_cal_youden <- ggplot(cal_df, aes(x = Prob, y = Actual, color = Class)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_smooth(aes(fill = Class), method = "loess", se = TRUE, alpha = 0.15, size = 1.1) +
  geom_vline(
    data = annot_data, aes(xintercept = Best_Thresh),
    linetype = "dotted", color = "darkred", size = 0.8
  ) +
  geom_text(
    data = annot_data, aes(
      x = Best_Thresh, y = 0.15,
      label = paste0("Youden: ", round(Best_Thresh, 2))
    ),
    color = "darkred", angle = 90, vjust = -0.5, size = 3
  ) +
  geom_text(
    data = annot_data, aes(
      x = 0, y = 0.95,
      label = Brier_Label
    ),
    color = "black", hjust = 0, vjust = 1, size = 3.2, inherit.aes = FALSE
  ) +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  scale_x_continuous(limits = c(0, 1), labels = label_percent()) +
  scale_y_continuous(limits = c(0, 1), labels = label_percent()) +
  facet_wrap(~Class, nrow = 2) +
  theme_bw() +
  labs(
    x = "Predicted Probability",
    y = "Observed Proportion",
  ) +
  theme(
    legend.position = "none",
    axis.text = element_text(color = "black"),
    axis.line = element_line(color = "black"),
    strip.background = element_rect(fill = NA),
    aspect.ratio = 1,
    strip.text = element_text(size = 11)
  )
ggsave(file.path(outdir, "Figure_Final_Calibration_with_Youden_Brier_CI.pdf"), p_cal_youden, width = 5, height = 5)


calc_net_benefit <- function(y_true, y_prob, thresholds) {
  n <- length(y_true)

  sapply(thresholds, function(t) {
    pred <- ifelse(y_prob >= t, 1, 0)

    TP <- sum(pred == 1 & y_true == 1)
    FP <- sum(pred == 1 & y_true == 0)

    NB <- (TP / n) - (FP / n) * (t / (1 - t))
    return(NB)
  })
}
target_classes <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")

# thresholds <- seq(0.01, 0.99, by = 0.01)
#
# dca_list <- list()
#
# for (cls in target_classes) {
#   y_true <- ifelse(res_data$True == cls, 1, 0)
#   y_prob <- res_data[[cls]]
#
#   nb_model <- calc_net_benefit(y_true, y_prob, thresholds)
#
#   # Treat All
#   prevalence <- mean(y_true)
#   nb_all <- thresholds * prevalence - (1 - prevalence) * thresholds
#
#   # Treat None
#   nb_none <- rep(0, length(thresholds))
#
#   dca_df <- data.frame(
#     Threshold = thresholds,
#     Model = nb_model,
#     Treat_All = nb_all,
#     Treat_None = nb_none,
#     Class = cls
#   )
#
#   dca_list[[cls]] <- dca_df
# }
#
# dca_data <- dplyr::bind_rows(dca_list)
# library(ggplot2)
# library(ggsci)
# library(dplyr)
# library(tidyr)
#
# plot_df <- dca_data %>%
#   pivot_longer(
#     cols = c(Model, Treat_All, Treat_None),
#     names_to = "Strategy",
#     values_to = "Net_Benefit"
#   )
#
# # 自定义颜色（SCI常用）
# dca_colors <- c(
#   "Model" = "#E64B35",
#   "Treat_All" = "#4DBBD5",
#   "Treat_None" = "black"
# )
# plot_df$Class <- factor(plot_df$Class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
# p_dca <- ggplot(plot_df, aes(x = Threshold, y = Net_Benefit, color = Strategy)) +
#   geom_line(size = 1.2) +
#   facet_wrap(~Class, nrow = 2) +
#   scale_color_manual(values = dca_colors) +
#   theme_bw() +
#   labs(
#     title = "Decision Curve Analysis (Multiclass One-vs-Rest)",
#     subtitle = "Clinical Net Benefit across Threshold Probabilities",
#     x = "Threshold Probability",
#     y = "Net Benefit",
#     color = "Strategy"
#   ) +
#   theme(
#     strip.background = element_rect(fill = "grey95"),
#     strip.text = element_text(size = 12, face = "bold"),
#     legend.position = "bottom",
#     legend.background = element_rect(fill = alpha("white", 0.6)),
#     panel.grid.minor = element_blank(),
#     panel.grid.major = element_line(color = "grey90"),
#     plot.title = element_text(hjust = 0.5, size = 12),
#     plot.subtitle = element_text(hjust = 0.5, size = 10)
#   )
#
# ggsave(file.path(outdir, "Figure_DCA_Multiclass.pdf"), p_dca, width = 7, height = 6)
#

thresholds <- seq(0.01, 0.99, by = 0.01)
dca_list <- list()
dca_colors <- c(
  "Model" = "#E64B35",
  "Treat_All" = "#4DBBD5",
  "Treat_None" = "black"
)
for (cls in target_classes) {
  y_true <- ifelse(res_data$True == cls, 1, 0)
  y_prob <- res_data[[cls]]

  # 计算模型的 Net Benefit
  nb_model <- calc_net_benefit(y_true, y_prob, thresholds)

  # --- 修正后的 Treat All 公式 ---
  prevalence <- mean(y_true)
  nb_all <- prevalence - (1 - prevalence) * (thresholds / (1 - thresholds))

  # Treat None 始终为 0
  nb_none <- rep(0, length(thresholds))

  dca_df <- data.frame(
    Threshold = thresholds,
    Model = nb_model,
    Treat_All = nb_all,
    Treat_None = nb_none,
    Class = cls
  )
  dca_list[[cls]] <- dca_df
}

dca_data <- dplyr::bind_rows(dca_list)

# 绘图部分改进
plot_df <- dca_data %>%
  pivot_longer(
    cols = c(Model, Treat_All, Treat_None),
    names_to = "Strategy",
    values_to = "Net_Benefit"
  )
plot_df$Class <- factor(plot_df$Class, levels = target_classes)

best_thresholds <- sapply(target_classes, function(cls) {
  roc_obj <- roc(res_data$True == cls, res_data[[cls]], quiet = TRUE)
  as.numeric(coords(roc_obj, "best", ret = "threshold", transpose = TRUE)[1])
})
df_thresholds <- data.frame(
  Class = names(best_thresholds),
  Best_T = as.numeric(best_thresholds)
)
df_thresholds$Class <- factor(df_thresholds$Class, levels = levels(plot_df$Class))
p_dca <- ggplot(plot_df, aes(x = Threshold, y = Net_Benefit, color = Strategy)) +
  geom_line(size = 1.2) +
  geom_vline(
    data = df_thresholds, aes(xintercept = Best_T),
    linetype = "dotted", color = "grey30", size = 0.8
  ) +
  geom_text(
    data = df_thresholds,
    aes(x = Best_T, y = 0.5, label = paste0("Youden: ", round(Best_T, 2))),
    inherit.aes = FALSE,
    angle = 90, vjust = -0.5, size = 3.5, color = "red", alpha = 0.8
  ) +
  coord_cartesian(ylim = c(-0.5, max(plot_df$Net_Benefit[plot_df$Strategy == "Model"], na.rm = TRUE) * 1.2)) +
  facet_wrap(~Class, nrow = 2, scales = "free_y") + # 建议用 free_y，因为各类别患病率不同
  scale_color_manual(values = dca_colors) +
  theme_bw() +
  labs(
    title = "Decision Curve Analysis (Multiclass One-vs-Rest)",
    subtitle = "Clinical Net Benefit across Threshold Probabilities",
    x = "Threshold Probability",
    y = "Net Benefit",
    color = "Strategy"
  ) +
  theme(
    strip.background = element_rect(fill = NA),
    strip.text = element_text(size = 12),
    legend.position = "bottom",
    legend.background = element_rect(fill = alpha("white", 0.6)),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    plot.title = element_text(hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text = element_text(color = "black")
  )
ggsave(file.path(outdir, "Figure_DCA_Multiclass.pdf"), p_dca, width = 7, height = 6)


## 分组后模型
best_of_all <- optimized_selection[1, ]
best_model_data <- best_of_all
library(ggradar)
library(tidyr)
library(ggsci)

radar_long <- data.frame(
  group = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
) %>%
  mutate(
    group = paste0(group),
    Macro_F1 = c(
      best_model_data$test_F1_Healthy, best_model_data$test_F1_Pneumonia,
      best_model_data$test_F1_Fungal, best_model_data$test_F1_Tuberculosis
    ),
    Recall = c(
      best_model_data$test_Sensitivity_Healthy, best_model_data$test_Sensitivity_Pneumonia,
      best_model_data$test_Sensitivity_Fungal, best_model_data$test_Sensitivity_Tuberculosis
    ),
    Specificity = c(
      best_model_data$test_Specificity_Healthy, best_model_data$test_Specificity_Pneumonia,
      best_model_data$test_Specificity_Fungal, best_model_data$test_Specificity_Tuberculosis
    ),
    Precision = c(
      best_model_data$test_Precision_Healthy, best_model_data$test_Precision_Pneumonia,
      best_model_data$test_Precision_Fungal, best_model_data$test_Precision_Tuberculosis
    ),
    Balance_Accuracy = c(
      best_model_data$test_Balanced_Accuracy_Healthy, best_model_data$test_Balanced_Accuracy_Pneumonia,
      best_model_data$test_Balanced_Accuracy_Fungal, best_model_data$test_Balanced_Accuracy_Tuberculosis
    )
  )
radar_long$group <- factor(radar_long$group, levels = unique(radar_long$group))


p_radar_final <- ggradar(
  radar_long,
  values.radar = c("0", "0.5", "1.0"),
  grid.min = 0, grid.mid = 0.5, grid.max = 1,
  axis.label.size = 4.5,
  grid.label.size = 4,
  group.point.size = 3.5,
  group.line.width = 1.5,
  group.colours = my_colors, # 蓝、红、绿、紫
  background.circle.colour = "white",
  gridline.mid.colour = "grey90",
  legend.position = "bottom",
  legend.text.size = 11
) +
  labs(
    title = "Clinical Diagnostic Robustness",
    subtitle = paste0("Best Framework: ", best_of_all$modality, " + ", best_of_all$model)
  ) +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, color = "blue4"),
    legend.box.margin = margin(t = 15)
  ) +
  guides(color = guide_legend(nrow = 2))

ggsave(file.path(outdir, "Figure_Final_Radar_FullMetrics.pdf"), p_radar_final, width = 5, height = 5)


library(pROC)
library(dplyr)
library(scales)

# 1. 自动计算每一类的最优阈值 (Youden Index)
target_classes <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")

best_thresholds <- sapply(target_classes, function(cls) {
  # 针对当前类构建二分类 ROC
  roc_obj <- roc(res_data$True == cls, res_data[[cls]], quiet = TRUE)
  # 提取约登指数最高时的阈值
  # "best" 默认使用 youden
  as.numeric(coords(roc_obj, "best", ret = "threshold", transpose = TRUE)[1])
})

message("系统计算的最优阈值为：")
print(best_thresholds)
# Healthy    Pneumonia       Fungal Tuberculosis
# 0.2377388    0.1888364    0.2478258    0.3334288

# 2. 根据最优阈值重新判定类别 (校准判定法)
res_data_adj <- res_data %>%
  rowwise() %>%
  mutate(
    # 用概率除以该类的最优阈值
    adj_Healthy      = Healthy / best_thresholds["Healthy"],
    adj_Pneumonia    = Pneumonia / best_thresholds["Pneumonia"],
    adj_Fungal       = Fungal / best_thresholds["Fungal"],
    adj_Tuberculosis = Tuberculosis / best_thresholds["Tuberculosis"]
  ) %>%
  ungroup()

# 找到校准分最大的列
adj_cols <- paste0("adj_", target_classes)
res_data_adj$Pred <- target_classes[max.col(res_data_adj[, adj_cols], ties.method = "first")]

# 3. 重新统计混淆矩阵数据
conf_mat <- table(Actual = res_data_adj$True, Predicted = res_data_adj$Pred)
conf_df <- as.data.frame(conf_mat)

# 计算百分比（按行归一化）
conf_df <- conf_df %>%
  group_by(Actual) %>%
  mutate(Perc = Freq / sum(Freq)) %>%
  ungroup()
p_cm_adj <- ggplot(conf_df, aes(x = Predicted, y = Actual, fill = Perc)) +
  geom_tile(color = "white", size = 1) +
  geom_text(aes(label = paste0(Freq, "\n(", percent(Perc, accuracy = 0.1), ")")),
    size = 4, fontface = "bold",
    color = ifelse(conf_df$Perc > 0.5, "white", "black")
  ) +
  scale_fill_gradient(low = "#f1f7fd", high = "#d94801") +
  scale_x_discrete(position = "bottom") +
  coord_fixed() +
  theme_minimal() +
  labs(
    title = "Optimized Confusion Matrix (Youden Index)",
    subtitle = paste0("Model: ", best_of_all$modality, " | Thresholds: Based on pROC Best Coords"),
    x = "Predicted Category", y = "Actual Category", fill = "Proportion"
  ) +
  theme(
    axis.text = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 12, color = "black", angle = 45, vjust = 1, hjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "darkred"),
    aspect.ratio = 1
  )
ggsave(file.path(outdir, "Figure_Final_Confusion_Matrix_Optimized.pdf"), p_cm_adj, width = 5, height = 5)


raw_mat <- table(Actual = res_data_adj$True, Predicted = res_data_adj$Pred)
perc_mat <- prop.table(raw_mat, margin = 1)

p_cm_adj <- ggplot(perc_mat, aes(x = Predicted, y = Actual, fill = Perc)) +
  geom_tile(color = "white", size = 1) +
  # 核心修复 3：使用 aes(color = TextColor) 动态映射颜色，并用 scale_color_identity 确保它读出的是真正的颜色字符串
  geom_text(
    aes(
      label = paste0(Freq, "\n(", percent(Perc, accuracy = 0.1), ")"),
      color = TextColor
    ),
    size = 4, fontface = "bold"
  ) +
  scale_color_identity() + # 关键：告诉ggplot直接使用数据里的 "white" 和 "black"
  scale_fill_gradient(low = "#f1f7fd", high = "#d94801", limits = c(0, 1)) + # 限制填充范围为 0 到 1
  scale_x_discrete(position = "bottom") +
  coord_fixed() +
  theme_minimal() +
  labs(
    title = "Optimized Confusion Matrix (Youden Index)",
    subtitle = paste0("Model: ", best_of_all$modality, " | Thresholds: Based on pROC Best Coords"),
    x = "Predicted Category", y = "Actual Category", fill = "Proportion"
  ) +
  theme(
    axis.text = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 12, color = "black", angle = 45, vjust = 1, hjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "darkred"),
    aspect.ratio = 1
  )
ggsave(file.path(outdir, "Figure_Final_Confusion_Matrix_Optimized_new.pdf"), p_cm_adj, width = 5, height = 5)


library(caret)
library(dplyr)
library(ggplot2)
library(ggsci)
library(glue)

best_model_path <- file.path(outdir, glue("{best_of_all$modality}_{best_of_all$model}.rds"))

if (file.exists(best_model_path)) {
  fit <- readRDS(best_model_path)
} else {
  stop("找不到模型文件，请检查路径：", best_model_path)
}

importance_df <- varImp(fit)$importance
importance_df$Feature <- rownames(importance_df)
importance_df$Overall <- rowMeans(importance_df[, 1:(ncol(importance_df) - 1)])

top_features <- importance_df %>%
  arrange(desc(Overall)) %>%
  filter(Overall > 0) %>%
  slice_head(n = 20)
p_importance <- ggplot(top_features, aes(x = reorder(Feature, Overall), y = Overall)) +
  geom_bar(stat = "identity", aes(fill = Overall), width = 0.8) +
  geom_text(aes(label = round(Overall, 1)), hjust = -0.2, size = 3, color = "grey30") +
  scale_fill_material("deep-orange") +
  scale_y_continuous(expand = expansion(c(0, 0.1))) +
  coord_flip() +
  theme_bw() +
  labs(
    title = "Top 20 Discriminative Features",
    subtitle = glue("Model: {best_of_all$modality} + {toupper(best_of_all$model)}"),
    x = "Biomarkers / Clinical Features",
    y = "Importance Score (Mean Gini/Coefficients)",
    fill = "Score"
  ) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(face = "italic", size = 10),
    plot.title = element_text(size = 10, hjust = 0),
    legend.position = "right",
    plot.margin = margin(10, 30, 10, 10)
  )

ggsave(file.path(outdir, "Figure_Final_Feature_Importance.pdf"), p_importance, width = 5, height = 5)
library(fastshap)
library(shapviz)
library(dplyr)
library(ggplot2)

best_model_path <- file.path(outdir, glue("{best_of_all$modality}_{best_of_all$model}.rds"))
fit <- readRDS(best_model_path)
train_x <- train_feature_list[[best_of_all$modality]]
colnames(train_x) <- make.names(colnames(train_x))
feature_names <- all.vars(formula(fit))[-1]

X <- as.data.frame(
  train_x[train_sample, feature_names, drop = FALSE]
)
pred_wrapper <- function(object, newdata, cls) {
  predict(object, newdata, type = "prob")[, cls]
}
target_classes <- levels(y_vec)

shap_list <- lapply(target_classes, function(cls) {
  message("计算 SHAP for: ", cls)
  shap_values <- fastshap::explain(
    object = fit,
    X = X,
    pred_wrapper = function(object, newdata) {
      pred_wrapper(object, newdata, cls)
    },
    nsim = 100,
    adjust = TRUE
  )
  shap_values <- as.data.frame(shap_values)
  shap_values$Class <- cls
  shap_values
})

shap_df <- bind_rows(shap_list)

shap_long <- shap_df %>%
  pivot_longer(cols = -Class, names_to = "Feature", values_to = "SHAP")

non_feature_cols <- c("Class", "SampleID")
actual_non_features <- intersect(non_feature_cols, colnames(shap_df))
feature_names <- setdiff(colnames(shap_df), actual_non_features)

shap_imp <- data.frame(
  Feature = feature_names,
  SHAP_Importance = sapply(feature_names, function(f) {
    mean(abs(as.numeric(shap_df[[f]])), na.rm = TRUE)
  }),
  stringsAsFactors = FALSE
)


raw_importance <- caret::varImp(fit)$importance
importance_df <- raw_importance %>%
  mutate(Feature = rownames(.))
val_cols <- setdiff(names(importance_df), "Feature")
importance_df$Model_Importance <- rowMeans(importance_df[, val_cols, drop = FALSE], na.rm = TRUE)


merge_imp <- shap_imp %>%
  inner_join(importance_df %>% select(Feature, Model_Importance), by = "Feature")

top_feats <- merge_imp %>%
  arrange(desc(SHAP_Importance)) %>%
  slice_head(n = 20)

p_fusion <- ggplot(
  top_feats,
  aes(
    x = Model_Importance,
    y = SHAP_Importance
  )
) +
  geom_point(aes(size = SHAP_Importance, color = Model_Importance), alpha = 0.8) +
  geom_text_repel(aes(label = Feature), size = 3) +
  scale_color_viridis_c() +
  theme_bw() +
  labs(
    title = "Integrated Feature Importance (Model + SHAP)",
    x = "Model Importance",
    y = "Mean |SHAP|"
  )

ggsave(file.path(outdir, "SHAP_Fusion.pdf"), p_fusion, width = 5, height = 4)

my_colors <- c(
  "Healthy" = "#4DBBD5",
  "Pneumonia" = "#E64B35",
  "Tuberculosis" = "#00A087",
  "Fungal" = "#3C5488"
)

shap_class_imp <- shap_long %>%
  group_by(Class, Feature) %>%
  dplyr::summarise(mean_abs = mean(abs(SHAP))) %>%
  ungroup()

top_feats <- shap_class_imp %>%
  group_by(Feature) %>%
  dplyr::summarise(total = sum(mean_abs)) %>%
  arrange(desc(total)) %>%
  filter(total > 0) %>%
  slice_head(n = 15) %>%
  pull(Feature)

plot_df <- shap_class_imp %>%
  filter(Feature %in% top_feats)

feature_order <- shap_class_imp %>%
  group_by(Feature) %>%
  dplyr::summarise(total = sum(mean_abs)) %>%
  arrange(total) %>%
  pull(Feature)

plot_df$Feature <- factor(plot_df$Feature, levels = feature_order)
plot_df$Class <- factor(plot_df$Class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
p_multiclass <- ggplot(
  plot_df,
  aes(x = Feature, y = mean_abs, fill = Class)
) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = my_colors) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.y = element_text(face = "italic", color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black"),
    plot.title = element_text(size = 10)
  ) +
  labs(
    title = "Class-specific SHAP Contributions",
    x = "",
    y = "Mean |SHAP|"
  )

ggsave(file.path(outdir, "Multiclass_SHAP.pdf"), p_multiclass, width = 3.5, height = 3)


library(tidytext)

top_feats <- shap_long %>%
  group_by(Feature) %>%
  dplyr::summarise(mean_abs = mean(abs(SHAP))) %>%
  arrange(desc(mean_abs)) %>%
  slice_head(n = 10) %>%
  pull(Feature)

plot_df <- shap_long %>%
  filter(Feature %in% top_feats)

# 🔥 每个类别单独排序
plot_df <- plot_df %>%
  group_by(Class) %>%
  mutate(Feature = reorder_within(Feature, abs(SHAP), Class))
plot_df$Class <- factor(plot_df$Class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
p_beeswarm_facet <- ggplot(
  plot_df,
  aes(x = SHAP, y = Feature, color = Class)
) +
  geom_jitter(alpha = 0.6, size = 0.2) +
  facet_wrap(~Class, scales = "free_y") +
  scale_y_reordered() +
  scale_color_manual(values = my_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "Class-specific SHAP Distribution",
    x = "SHAP value",
    y = ""
  ) +
  theme(
    strip.text = element_text(size = 12),
    legend.position = "none",
    axis.text.y = element_text(face = "italic", color = "black"),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, color = "black")
  )
ggsave(file.path(outdir, "SHAP_Beeswarm_Facet.pdf"),
  p_beeswarm_facet,
  width = 5, height = 5
)
