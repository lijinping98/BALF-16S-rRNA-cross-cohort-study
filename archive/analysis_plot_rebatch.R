## 数据预处理
library(dada2)
packageVersion("dada2")
packageVersion("limma")

library(tidyverse)
sample_info <- readxl::read_xlsx("/mnt/data1/mNGS/16s/16S_sample_info.xlsx")
sample_name <- sample_info %>%
  subset(Library_Layout == "PAIRED") %>%
  pull(Run)

path <- "/mnt/data1/mNGS/16s/cleaned_fastq" # 修改为你的数据路径
sample.names <- list.files(path, "_R1.cleaned.fastq.gz") %>% gsub("_R1.cleaned.fastq.gz", "", .)
comm_sample <- intersect(sample_name, sample.names)

fnFs <- file.path(path, paste0(comm_sample, "_R1.cleaned.fastq.gz"))
fnRs <- file.path(path, paste0(comm_sample, "_R2.cleaned.fastq.gz"))

sample_info_real <- sample_info[which(sample_info$Run %in% comm_sample), ]
sample_info <- sample_info[which(sample_info$Run %in% comm_sample), ] # 750

filtFs <- file.path(path, "filtered", paste0(comm_sample, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(comm_sample, "_R_filt.fastq.gz"))
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
  truncLen = c(240, 220), # 增加 R2 的长度
  maxN = 0,
  maxEE = c(2, 8), # R2 质量通常较差，允许稍高的预期错误率
  truncQ = 2,
  rm.phix = TRUE,
  compress = TRUE,
  multithread = TRUE
)

errF <- learnErrors(filtFs, multithread = TRUE)
errR <- learnErrors(filtRs, multithread = TRUE)

pdf("/mnt/data1/mNGS/16s/result_mode_rmbatch/Error_Profile.pdf", width = 8, height = 7)
plotErrors(errF, nominalQ = TRUE)
dev.off()
existing_files <- file.exists(filtFs)

if (any(!existing_files)) {
  cat("以下样本由于过滤后 Reads 为 0，已被移除：\n")
  print(comm_sample[!existing_files])
}

filtFs_exists <- filtFs[existing_files]
filtRs_exists <- filtRs[existing_files]
comm_sample_exists <- comm_sample[existing_files] # 750  672
dadaFs <- dada(filtFs_exists, err = errF, multithread = TRUE)
dadaRs <- dada(filtRs_exists, err = errR, multithread = TRUE)

mergers <- mergePairs(dadaFs, filtFs_exists, dadaRs, filtRs_exists, minOverlap = 12, maxMismatch = 1, verbose = TRUE)
seqtab <- makeSequenceTable(mergers)
table(nchar(getSequences(seqtab)))

seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE, verbose = TRUE)
saveRDS(seqtab.nochim, file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/seqtab_nochim.rds")

taxa <- assignTaxonomy(seqtab.nochim, "/mnt/data2/reference/dada2/silva_nr99_v138.1_train_set.fa.gz", multithread = TRUE)
is.bacteria <- !is.na(taxa[, 1]) & (taxa[, 1] == "Bacteria")
is.mito <- !is.na(taxa[, 5]) & (taxa[, 5] == "Mitochondria")
is.chlor <- !is.na(taxa[, 4]) & (taxa[, 4] == "Chloroplast")
seqtab.pure <- seqtab.nochim[, is.bacteria & !is.mito & !is.chlor]
taxa.pure <- taxa[colnames(seqtab.pure), ]
saveRDS(seqtab.pure, "/mnt/data1/mNGS/16s/result/seqtab_final.rds")
saveRDS(taxa.pure, "/mnt/data1/mNGS/16s/result/taxa_final.rds")
seqtab.pure <- readRDS("/mnt/data1/mNGS/16s/result/seqtab_final.rds")
taxa.pure <- readRDS("/mnt/data1/mNGS/16s/result/taxa_final.rds")

write.csv(t(seqtab.pure), "/mnt/data1/mNGS/16s/result/ASV_abundance.csv")
write.csv(taxa.pure, "/mnt/data1/mNGS/16s/result/Taxonomy_info.csv")

library(phyloseq)

comm_sample_exists <- gsub("_F_filt.fastq.gz", "", rownames(seqtab.pure))

metadata <- readxl::read_excel("/mnt/data1/mNGS/16s/16S_sample_info.xlsx") %>% as.data.frame()
rownames(metadata) <- metadata$Run
metadata <- metadata[comm_sample_exists, ]
metadata <- metadata %>%
  mutate(class = case_when(
    Phenotype %in% c("health study participation") ~ "Healthy",
    Phenotype %in% c("Community-Acquired Pneumonia", "pneumonia", "ventilator-associated pneumonia") ~ "Pneumonia",
    Phenotype %in% c("pulmonary aspergillosis") ~ "Fungal",
    Phenotype %in% c("primary pulmonary tuberculosis", "tuberculosis") ~ "Tuberculosis",
    TRUE ~ "Other"
  )) %>%
  mutate(class = factor(class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))) %>%
  dplyr::select(-c(Shannon, Observed, Chao1))

library(tableone)
vars_to_show <- c("Country", "Location", "Platform", "Body_Site", "Phenotype", "Case_Or_Control", "Reads")
cat_vars <- c("Country", "Location", "Platform", "Body_Site", "Phenotype", "Case_Or_Control")
tab1 <- CreateTableOne(
  vars = vars_to_show,
  data = metadata,
  factorVars = cat_vars
)
print(tab1,
  showAllLevels = TRUE,
  formatOptions = list(big.mark = ",")
)


library(caret)
set.seed(123)
train_index <- createDataPartition(metadata$class, p = 0.7, list = FALSE)
metadata$dataset <- "Test"
metadata$dataset[train_index] <- "Train"
prop.table(table(metadata$class, metadata$dataset), margin = 1)
saveRDS(metadata, "/mnt/data1/mNGS/16s/result_mode_rmbatch/sample_info_672_adiv.rds")

metadata <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/sample_info_672_adiv.rds")
metadata$Age[metadata$Age < 0] <- NA
metadata_clean <- metadata[, colSums(is.na(metadata) | metadata == "NA", na.rm = TRUE) < nrow(metadata)]
write_xlsx(
  x = metadata_clean,
  path = "/mnt/data1/mNGS/16s/result_mode_rmbatch/metadata_clean.xlsx"
)


ps_allsample <- phyloseq(
  otu_table(seqtab.pure[metadata$Run, ], taxa_are_rows = FALSE),
  sample_data(metadata),
  tax_table(taxa.pure)
)
ps_genus <- tax_glom(ps_allsample, taxrank = "Genus")
saveRDS(ps_allsample, "/mnt/data1/mNGS/16s/result_mode_rmbatch/ps_allsample.rds")
saveRDS(ps_genus, "/mnt/data1/mNGS/16s/result_mode_rmbatch/ps_genus_allsample.rds")

metadata <- subset(metadata, dataset == "Train") # 472

rownames(seqtab.pure) <- gsub("_F_filt.fastq.gz", "", rownames(seqtab.pure))
ps <- phyloseq(
  otu_table(seqtab.pure[metadata$Run, ], taxa_are_rows = FALSE),
  sample_data(metadata),
  tax_table(taxa.pure)
)

## 多样性分析
library(ggpubr)
library(picante)
alpha_meas <- estimate_richness(ps, measures = c("Observed", "Chao1", "Shannon", "Simpson", "InvSimpson"))
colnames(alpha_meas)
alpha_meas$sample_id <- rownames(alpha_meas)
alpha_data <- merge(alpha_meas, as(sample_data(ps), "data.frame"), by.x = "sample_id", by.y = "row.names")
alpha_div_vl <- alpha_data %>%
  dplyr::select(sample_id, class,
    Observed = Observed,
    Chao1 = Chao1,
    Shannon = Shannon,
    Simpson = Simpson
  ) %>% # 确保这里对应的是计算出的 Simpson 列
  pivot_longer(cols = c(Observed, Chao1, Shannon, Simpson), names_to = "name", values_to = "value") %>%
  mutate(class = factor(class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))) %>%
  rename(Diagnosis = class)
alpha_div_vl$name <- factor(alpha_div_vl$name, levels = c("Observed", "Chao1", "Shannon", "Simpson"))
library(ggdist)
my_colors <- c(
  "Healthy" = "#4DBBD5",
  "Pneumonia" = "#E64B35",
  "Tuberculosis" = "#00A087",
  "Fungal" = "#3C5488"
)
comparisons <- list(
  c("Healthy", "Pneumonia"),
  c("Healthy", "Fungal"),
  c("Healthy", "Tuberculosis"),
  c("Pneumonia", "Fungal"),
  c("Pneumonia", "Tuberculosis"),
  c("Fungal", "Tuberculosis")
)
p <- ggplot(alpha_div_vl, aes(x = Diagnosis, y = value, fill = Diagnosis)) +
  stat_halfeye(
    adjust = 1.2, width = 0.4, justification = -0.1,
    point_interval = NULL, slab_color = NA, normalize = "groups"
  ) +
  geom_boxplot(
    width = 0.1, fill = "white", color = "black", outlier.shape = NA,
    position = position_nudge(x = 0.1), linewidth = 0.3, show.legend = FALSE
  ) +
  geom_point(
    aes(x = as.numeric(Diagnosis) - 0.08, y = value, fill = Diagnosis),
    shape = 21, color = "white", stroke = 0.01,
    size = 1, position = position_jitter(width = 0.05, height = 0),
    show.legend = FALSE
  ) +
  # 设置颜色和分面
  scale_fill_manual(values = my_colors) +
  facet_wrap(~name, scales = "free_y", ncol = 2) +
  # 统计检验
  stat_compare_means(
    comparisons = comparisons, method = "wilcox.test", label = "p.signif",
    hide.ns = TRUE, bracket.size = 0.2, vjust = 0.4,
    tip.length = 0.02, step.increase = 0.1
  ) +
  # 细节修饰
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  theme_bw(base_size = 14) +
  theme(
    axis.text = element_text(colour = "black", size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 12),
    legend.position = "none", # 因为 X 轴已有标签，通常不需要图例
    strip.background = element_rect(color = "black", fill = "white")
  ) +
  labs(title = "Alpha Diversity Comparison", x = "", y = "Index Value")

print(p)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Alpha_Diversity.pdf", p, width = 6, height = 6)

library(dplyr)
library(ggplot2)
library(ggdist)
library(ggpubr)

remove_outliers <- function(x) {
  q <- quantile(x, probs = c(.25, .75), na.rm = TRUE)
  iqr <- q[2] - q[1]
  up <- q[2] + 1.5 * iqr
  low <- q[1] - 1.5 * iqr
  x[x > up | x < low] <- NA
  return(x)
}

alpha_div_filtered <- alpha_div_vl %>%
  group_by(name, Diagnosis) %>%
  mutate(value = remove_outliers(value)) %>%
  ungroup() %>%
  filter(!is.na(value))

message("原始样本量: ", nrow(alpha_div_vl), " | 过滤离群点后样本量: ", nrow(alpha_div_filtered))
p_clean <- ggplot(alpha_div_filtered, aes(x = Diagnosis, y = value, fill = Diagnosis)) +
  stat_halfeye(
    adjust = 1.2, width = 0.4, justification = -0.1,
    point_interval = NULL, slab_color = NA, normalize = "groups"
  ) +
  geom_boxplot(
    width = 0.1, fill = "white", color = "black", outlier.shape = NA,
    position = position_nudge(x = 0.1), linewidth = 0.3, show.legend = FALSE
  ) +
  geom_point(
    aes(x = as.numeric(Diagnosis) - 0.08, y = value, fill = Diagnosis),
    shape = 21, color = "white", stroke = 0.01,
    size = 0.8, # 1100个样本，建议稍微调小一点点
    position = position_jitter(width = 0.05, height = 0),
    show.legend = FALSE
  ) +
  scale_fill_manual(values = my_colors) +
  facet_wrap(~name, scales = "free_y", ncol = 2) +
  stat_compare_means(
    comparisons = comparisons, method = "wilcox.test", label = "p.signif",
    hide.ns = TRUE, bracket.size = 0.2, vjust = 0.4,
    tip.length = 0.02, step.increase = 0.1
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  theme_bw(base_size = 14) +
  theme(
    axis.text = element_text(colour = "black", size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 12),
    legend.position = "none", strip.background = element_rect(color = "black", fill = "white")
  ) +
  labs(title = "Alpha Diversity Comparison (Outliers Removed)", x = "", y = "Index Value")

print(p_clean)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Alpha_Diversity_clean.pdf", p_clean, width = 6, height = 6)

ps_filtered_samples <- prune_samples(sample_sums(ps) >= 1000, ps)
ps_filtered_samples <- prune_taxa(taxa_sums(ps_filtered_samples) > 0, ps_filtered_samples)
cat("过滤后的样本数:", nsamples(ps_filtered_samples), "\n")
cat("现在的最低测序深度:", min(sample_sums(ps_filtered_samples)), "\n")
set.seed(123) # 设置随机种子确保结果可重复
ps_rarefied_a <- rarefy_even_depth(
  ps_filtered_samples,
  sample.size = min(sample_sums(ps_filtered_samples)),
  replace = FALSE,
  trimOTUs = TRUE
)
ps_genus_a <- tax_glom(ps_rarefied_a, taxrank = "Genus")
alpha_meas <- estimate_richness(ps_genus_a, measures = c("Observed", "Chao1", "Shannon", "Simpson", "InvSimpson"))
colnames(alpha_meas)
alpha_meas$sample_id <- rownames(alpha_meas)
alpha_data <- merge(alpha_meas, as(sample_data(ps), "data.frame"), by.x = "sample_id", by.y = "row.names")
alpha_div_vl <- alpha_data %>%
  dplyr::select(sample_id, class,
    Observed = Observed,
    Chao1 = Chao1,
    Shannon = Shannon,
    Simpson = Simpson
  ) %>% # 确保这里对应的是计算出的 Simpson 列
  pivot_longer(cols = c(Observed, Chao1, Shannon, Simpson), names_to = "name", values_to = "value") %>%
  mutate(class = factor(class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")))
alpha_div_vl$name <- factor(alpha_div_vl$name, levels = c("Observed", "Chao1", "Shannon", "Simpson"))
library(ggdist)
my_colors <- c(
  "Healthy" = "#4DBBD5",
  "Pneumonia" = "#E64B35",
  "Tuberculosis" = "#00A087",
  "Fungal" = "#3C5488"
)
comparisons <- list(
  c("Healthy", "Pneumonia"),
  c("Healthy", "Fungal"),
  c("Healthy", "Tuberculosis"),
  c("Pneumonia", "Fungal"),
  c("Pneumonia", "Tuberculosis"),
  c("Fungal", "Tuberculosis")
)
p <- ggplot(alpha_div_vl, aes(x = class, y = value, fill = class)) +
  stat_halfeye(
    adjust = 1.2, width = 0.4, justification = -0.1,
    point_interval = NULL, slab_color = NA, normalize = "groups"
  ) +
  geom_boxplot(
    width = 0.1, fill = "white", color = "black", outlier.shape = NA,
    position = position_nudge(x = 0.1), linewidth = 0.3, show.legend = FALSE
  ) +
  geom_point(
    aes(x = as.numeric(class) - 0.08, y = value, fill = class),
    shape = 21, color = "white", stroke = 0.01,
    size = 1, position = position_jitter(width = 0.05, height = 0),
    show.legend = FALSE
  ) +
  scale_fill_manual(values = my_colors) +
  facet_wrap(~name, scales = "free_y", ncol = 2) +
  # 统计检验
  stat_compare_means(
    comparisons = comparisons, method = "wilcox.test", label = "p.signif",
    hide.ns = TRUE, bracket.size = 0.2, vjust = 0.4,
    tip.length = 0.02, step.increase = 0.1
  ) +
  # 细节修饰
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  theme_bw(base_size = 14) +
  theme(
    axis.text = element_text(colour = "black", size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 12),
    legend.position = "none", # 因为 X 轴已有标签，通常不需要图例
    strip.background = element_rect(color = "black", fill = "white")
  ) +
  labs(title = "Alpha Diversity Comparison", x = "", y = "Index Value")

print(p)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Alpha_Diversity_rare.pdf", p, width = 6, height = 6)
saveRDS(ps_rarefied_a, file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/ps_rarefied_a.rds")
saveRDS(ps_genus_a, file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/ps_genus_a.rds")
library(vegan)
library(ggplot2)
library(ggpubr)
library(ggside)
library(MMUPHin) # 用不了
library(magrittr)
library(sva)
library(limma)
library(phyloseq)
ps_filtered <- prune_taxa(taxa_sums(ps) > 0, ps)
otu_raw <- as.matrix(otu_table(ps_filtered))
if (!taxa_are_rows(ps_filtered)) {
  otu_raw <- t(otu_raw)
}

otu_log <- log2(otu_raw + 1)

message("正在使用 limma 强制去除批次效应...")
batch_vec <- factor(sample_data(ps_filtered)$BioProject)
group_vec <- factor(sample_data(ps_filtered)$class)
design <- model.matrix(~group_vec)

otu_cleaned_log <- removeBatchEffect(otu_log, batch = batch_vec, design = design)

otu_final <- 2^otu_cleaned_log - 1
otu_final[otu_final < 0] <- 0 # 修正线性模型可能产生的微小负值

ps_adj <- ps_filtered
otu_table(ps_adj) <- otu_table(otu_final, taxa_are_rows = TRUE)

message("校正完成！当前数据维度为：", paste(dim(otu_table(ps_adj)), collapse = " x "))
ps_adj.rel <- transform_sample_counts(ps_adj, function(x) x / sum(x))
pcoa_adj <- ordinate(ps_adj.rel, method = "PCoA", distance = "bray")
pcoa_res <- ordinate(ps_adj.rel, method = "PCoA", distance = "bray")
plot_df <- plot_ordination(ps_adj.rel, pcoa_res, justDF = TRUE)

p_beta <- ggplot(plot_df, aes(x = Axis.1, y = Axis.2, color = class, fill = class)) +
  geom_point(alpha = 0.5, size = 1.8) +
  stat_ellipse(aes(color = class), linetype = 2, linewidth = 0.6) +
  geom_xsidedensity(alpha = 0.5, outline.type = "upper") +
  geom_ysidedensity(alpha = 0.5, outline.type = "upper") +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  scale_shape_manual(values = c(16, 17, 15, 18, 3, 4, 8)) + # 对应你的 7 个研究
  ggside(x.pos = "top", y.pos = "right") +
  theme_bw(base_size = 14) +
  theme(
    ggside.panel.scale.x = 0.2,
    ggside.panel.scale.y = 0.2,
    panel.grid = element_blank(),
    legend.position = "bottom",
    axis.text = element_text(color = "black")
  ) +
  labs(
    title = "Beta Diversity: PCoA (ComBat-seq Corrected)",
    x = paste0("PCoA1 (", round(pcoa_res$values$Relative_eig[1] * 100, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa_res$values$Relative_eig[2] * 100, 1), "%)")
  )

print(p_beta)
# 保存
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/PCoA_Marginal_Density.pdf", p_beta, width = 4, height = 5)

ps_genus <- tax_glom(ps, taxrank = "Genus")
ps_genus_filt <- prune_samples(sample_sums(ps_genus) >= 1000, ps_genus)
ps_genus_filt <- filter_taxa(ps_genus_filt, function(x) sum(x > 0) > (0.005 * nsamples(ps_genus_filt)), TRUE)
message("正在执行 limma 去批次处理...")
otu_raw <- as.matrix(otu_table(ps_genus_filt))
if (!taxa_are_rows(ps_genus_filt)) {
  otu_raw <- t(otu_raw)
}
otu_log <- log2(otu_raw + 1)
batch_vec <- factor(sample_data(ps_genus_filt)$BioProject)
group_vec <- factor(sample_data(ps_genus_filt)$class) # 你的 class 变量
design <- model.matrix(~group_vec) # 保留组间差异
otu_cleaned_log <- removeBatchEffect(otu_log, batch = batch_vec, design = design)
otu_final <- 2^otu_cleaned_log - 1
otu_final[otu_final < 0] <- 0
ps_adj <- ps_genus_filt
otu_table(ps_adj) <- otu_table(otu_final, taxa_are_rows = TRUE)
ps_g_rel <- transform_sample_counts(ps_adj, function(x) x / sum(x))
otu_g <- as(otu_table(ps_g_rel), "matrix")
otu_g[!is.finite(otu_g)] <- 0
otu_table(ps_g_rel) <- otu_table(otu_g, taxa_are_rows = T)

message("合并后的属数量：", ntaxa(ps_g_rel)) # 229
dist_g <- vegdist(as.matrix(otu_table(ps_g_rel)), method = "bray")
pcoa_g <- ordinate(ps_g_rel, method = "PCoA", distance = dist_g)
library(vegan)
ps_g_rel <- prune_samples(sample_sums(ps_g_rel) > 0, ps_g_rel)

metadata_g <- as(sample_data(ps_g_rel), "data.frame")

if (taxa_are_rows(ps_g_rel)) {
  otu_for_dist <- t(as.matrix(otu_table(ps_g_rel)))
} else {
  otu_for_dist <- as.matrix(otu_table(ps_g_rel))
}

dist_g <- vegdist(otu_for_dist, method = "bray")

message("距离矩阵样本数: ", nrow(as.matrix(dist_g))) # 400
message("元数据样本数: ", nrow(metadata_g))

# 如果样本量对齐了，运行 adonis2
adonis_g <- adonis2(dist_g ~ class + BioProject,
  data = metadata_g,
  by = "margin"
)
print(adonis_g)
adonis_res <- as.data.frame(adonis_g)
total_ss <- adonis_res["Total", "SumOfSqs"]
adonis_res$R2 <- adonis_res$SumOfSqs / total_ss
plot_df <- adonis_res[!rownames(adonis_res) %in% c("Total"), c("R2", "Pr(>F)")]
plot_df$Factor <- rownames(plot_df)

plot_df_g <- plot_ordination(ps_g_rel, pcoa_g, justDF = TRUE)

library(ggplot2)
library(ggpubr)
library(ggside) # 关键：用于实现边际云雨图风格
library(dplyr)

# 1. 提取 PCoA 绘图数据
plot_df <- plot_ordination(ps_g_rel, pcoa_g, justDF = TRUE) %>%
  rename(Diagnosis = class) # 统一名称以便绘图

# 2. 运行 PERMANOVA 拿到总的 P 值 (Adonis)
adonis_res <- adonis2(dist_g ~ Diagnosis + BioProject, data = plot_df)
p_adonis <- adonis_res$`Pr(>F)`[1]
r2_val <- round(adonis_res$R2[1], 3)

p_beta_raincloud <- ggplot(plot_df, aes(x = Axis.1, y = Axis.2, color = Diagnosis, fill = Diagnosis)) +
  geom_point(size = 1.2, shape = 16, show.legend = F) +
  stat_ellipse(aes(fill = Diagnosis), geom = "polygon", alpha = 0.1, color = NA) +
  geom_xsidedensity(aes(y = after_stat(density), fill = Diagnosis),
    alpha = 0.5, position = "stack", color = NA
  ) +
  geom_ysidedensity(aes(x = after_stat(density), fill = Diagnosis),
    alpha = 0.5, position = "stack", color = NA
  ) +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(colour = "black", size = 10),
    legend.position = "bottom",
    ggside.panel.scale.x = 0.2,
    ggside.panel.scale.y = 0.2,
    ggside.axis.text = element_blank(),
    ggside.axis.ticks = element_blank()
  ) +
  labs(
    subtitle = paste0("PERMANOVA P = ", p_adonis, " (R2 = ", r2_val, ")"),
    x = paste0("PCoA1 (", round(pcoa_g$values$Relative_eig[1] * 100, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa_g$values$Relative_eig[2] * 100, 1), "%)")
  )

print(p_beta_raincloud)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/PCoA_Marginal_Density_genus.pdf", p_beta_raincloud, width = 4, height = 5)

library(pbapply)
library(parallel)

set.seed(123)
n_perm <- 999
cl <- makeCluster(detectCores() - 1)

clusterExport(cl, c("metadata_g", "dist_g"))
clusterEvalQ(cl, {
  library(vegan)
})

perm_R2 <- pbsapply(1:n_perm, function(i) {
  rand_class <- sample(metadata_g$class)
  df <- metadata_g
  df$rand_class <- rand_class
  ad <- vegan::adonis2(
    dist_g ~ rand_class,
    data = df
    # by = "margin"
  )
  ad$R2[1]
}, cl = cl)

stopCluster(cl)
# adonis_real <- adonis2(dist_g ~ class, data = metadata_g)
adonis_real <- adonis2(dist_g ~ Diagnosis + BioProject, data = plot_df)
real_R2 <- adonis_real$R2[1] %>% round(3)
real_p <- adonis_real$`Pr(>F)`[1]
empirical_p <- mean(perm_R2 >= real_R2)

df_perm <- data.frame(R2 = perm_R2)
p_label <- ifelse(empirical_p < 1 / n_perm,
  paste0("P < ", signif(1 / n_perm, 2)),
  paste0("P = ", signif(empirical_p, 3))
)
r2_label <- paste0("Observed R² = ", round(real_R2, 4))
label_text <- paste(r2_label, p_label, sep = "\n")

x_pos <- 0.025
y_pos <- max(density(perm_R2)$y) * 0.9
p_perm <- ggplot(df_perm, aes(x = R2)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, fill = "#D9D9D9", color = "black", linewidth = 0.3) +
  geom_density(color = "#4DBBD5", linewidth = 0.8) +
  geom_vline(xintercept = real_R2, color = "#E64B35", linewidth = 0.8) +
  annotate("text", x = x_pos, y = y_pos, label = label_text, hjust = 0, size = 4.5) +
  theme_classic(base_size = 14) +
  labs(title = "Permutation test of beta-diversity", x = "R² under randomized labels", y = "Density") +
  theme(
    plot.title = element_text(size = 12),
    axis.text = element_text(color = "black"),
    axis.title = element_text(size = 12),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/permetation_test_b_diversity.pdf", p_perm, width = 3, height = 2.5)


library(ggplot2)

df_perm <- data.frame(R2 = perm_R2)

p_perm <- ggplot(df_perm, aes(x = R2)) +
  geom_histogram(bins = 30, fill = "grey70", color = "black") +
  geom_vline(xintercept = real_R2, color = "red", size = 1.2) +
  theme_classic() +
  labs(
    title = "Permutation test (random labels)",
    subtitle = paste0(
      "Real R² = ", round(real_R2, 4),
      " | empirical P = ", round(empirical_p, 4)
    ),
    x = "R² (randomized)",
    y = "Frequency"
  )

print(p_perm)

## 冗余分析 方差分解分析
library(vegan)
env <- as(sample_data(ps_genus_filt), "data.frame")
ps_genus <- tax_glom(ps, taxrank = "Genus")
ps_genus_filt <- prune_samples(sample_sums(ps_genus) >= 1000, ps_genus)
ps_genus_filt <- filter_taxa(ps_genus_filt, function(x) sum(x > 0) > (0.005 * nsamples(ps_genus_filt)), TRUE)
otu_raw <- as.matrix(otu_table(ps_genus_filt))
if (!taxa_are_rows(ps_genus_filt)) {
  otu_raw <- t(otu_raw)
}
otu_log <- log2(otu_raw + 1)
batch_vec <- factor(sample_data(ps_genus_filt)$BioProject)
group_vec <- factor(sample_data(ps_genus_filt)$class) # 你的 class 变量
design <- model.matrix(~group_vec) # 保留组间差异
otu_cleaned_log <- removeBatchEffect(otu_log, batch = batch_vec, design = design)
env <- env[colnames(otu_cleaned_log), ]

otu_raw_t <- t(otu_log) # 校正前
otu_cor_t <- t(otu_cleaned_log) # 校正后
env <- as(sample_data(ps_genus_filt), "data.frame")

# --- 2. 核心修正：使用偏 RDA (Partial RDA) ---
# 逻辑：我们在计算 BioProject 的贡献时，要把 Class 的影响作为“底色”扣除（Condition）
# 这样计算出来的才是“纯粹的批次效应”

# 校正前：纯批次解释了多少？
rda_raw_pure <- rda(otu_raw_t ~ BioProject + Condition(class), data = env)
r2_raw_pure <- RsquareAdj(rda_raw_pure)$r.squared

# 校正后：纯批次还剩多少？
# 注意：如果去批次成功，这里应该接近 0
rda_cor_pure <- rda(otu_cor_t ~ BioProject + Condition(class), data = env)
r2_cor_pure <- RsquareAdj(rda_cor_pure)$r.squared

message("校正前（扣除疾病后）纯批次解释度: ", round(r2_raw_pure * 100, 2), "%")
message("校正后（扣除疾病后）纯批次解释度: ", round(r2_cor_pure * 100, 2), "%")


vpa_res <- varpart(otu_cor_t, ~class, ~BioProject, data = env)
pdf("/mnt/data1/mNGS/16s/result_mode_rmbatch/VPA_Visualization.pdf", width = 8, height = 7)
plot(vpa_res,
  Xnames = c("Diagnosis", "BioProject"), # 设置标签
  bg = c("#4DBBD5", "#E64B35"), # 使用 SCI 常用配色
  alpha = 80, # 设置透明度，方便看重叠
  digits = 4, # 保留 4 位小数，因为 [b] 很小
  cex = 1.2
) # 字体大小
title(main = "Variance Partitioning of Microbiome Composition")
dev.off()

## 生态位宽度比较
library(spaa)
otu_genus <- t(as(otu_table(ps_genus), "matrix"))
nb <- niche.width(otu_genus, method = "levins") # Levins 生态位宽度
niche_df <- data.frame(Sample = names(nb), value = as.numeric(nb)) %>%
  left_join(metadata, by = c("Sample" = "Run")) %>%
  mutate(name = "Niche Breadth")

set.seed(123)
min_threshold <- 1000
ps_filtered <- prune_samples(sample_sums(ps_genus) >= min_threshold, ps_genus)
rarefy_depth <- min(sample_sums(ps_filtered))
message("最终确定的抽平深度为: ", rarefy_depth)

rarefy_depth <- min(sample_sums(ps_filtered))
ps_rare <- rarefy_even_depth(ps_filtered,
  sample.size = rarefy_depth,
  rngseed = 123,
  replace = FALSE,
  trimOTUs = TRUE
)
otu_genus_rare <- t(as(otu_table(ps_rare), "matrix"))
library(spaa)
nb <- niche.width(otu_genus_rare, method = "levins")
niche_df <- data.frame(Sample = names(nb), value = as.numeric(nb)) %>%
  left_join(metadata, by = c("Sample" = "Run")) %>%
  mutate(name = "Niche Breadth")


compare_means(value ~ class, data = niche_df, method = "wilcox.test")
niche_df$class <- factor(niche_df$class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
library(dplyr)
library(ggplot2)
library(ggpubr)
library(scales)
y_max <- 35
step_heights <- seq(y_max * 0.95, y_max * 1.3, length.out = length(comparisons))

p_niche_alt <- ggplot(niche_df, aes(x = class, y = value, fill = class)) +
  geom_boxplot(
    width = 0.45, outlier.shape = NA, color = "black", linewidth = 0.4, alpha = 0.85
  ) +
  geom_jitter(
    data = subset(niche_df, value <= y_max),
    width = 0.12, size = 1.1, alpha = 0.2, color = "grey25"
  ) +
  stat_summary(
    fun = median, geom = "point", shape = 23, size = 2.3,
    fill = "white", color = "black", stroke = 0.4
  ) +
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    bracket.size = 0.3,
    tip.length = 0.01,
    vjust = 0.3,
    size = 4,
    label.y = step_heights
  ) +
  coord_cartesian(ylim = c(0, y_max * 1.4)) +
  scale_fill_manual(values = my_colors) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, color = "black", size = 11),
    axis.text.y = element_text(color = "black", size = 11),
    axis.title.y = element_text(size = 13, color = "black"),
    axis.line = element_line(linewidth = 0.5),
    legend.position = "none"
  ) +
  labs(title = "", x = NULL, y = "Levins' Niche Breadth (B)")
print(p_niche_alt)

ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Levins_Niche_Breadth_genus.pdf", p_niche_alt, width = 3.5, height = 4)


library(dplyr)
library(tibble)
alpha_final <- estimate_richness(ps, measures = c("Observed", "Chao1", "Shannon", "Simpson")) %>%
  rownames_to_column("Run")
raw_vectors <- pcoa_g$vectors
pcoa_coords <- as.data.frame(raw_vectors[, 1:2])
colnames(pcoa_coords) <- c("PCoA1", "PCoA2")
pcoa_coords <- pcoa_coords %>%
  rownames_to_column("Run")
niche_width_final <- data.frame(Run = names(nb), Niche_Breadth = as.numeric(nb))
ps_g_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))

sample_info_final <- metadata %>%
  rownames_to_column("Run_ID") %>% # 备份一下 rownames
  left_join(alpha_final, by = c("Run" = "Run")) %>%
  left_join(pcoa_coords, by = c("Run" = "Run")) %>%
  left_join(niche_width_final, by = c("Run" = "Run"))


# 6. 保存结果
write.csv(sample_info_final, "/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_sample_info_with_metrics_train.csv", row.names = FALSE)
saveRDS(sample_info_final, "/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_sample_info_final_train.rds")

# library(ComplexHeatmap)
# library(circlize)
# library(tidyverse)
# metadata <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_sample_info_final_train.rds")
# rownames(metadata) <- metadata$Run_ID
# ps <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_ps_phyloseq_train.rds")
# ps_Genus <- tax_glom(ps, taxrank = "Genus")
# tax_map <- as.data.frame(as(tax_table(ps_genus), "matrix")) %>%
#   rownames_to_column("ASV_ID")
#
# ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))
# otu_mat <- as(otu_table(ps_rel), "matrix")
# if (!taxa_are_rows(ps_rel)) {
#   otu_mat <- t(otu_mat)
# }
# common_samples <- intersect(colnames(otu_mat), metadata$Run_ID)
# otu_tmp <- otu_mat[, common_samples]
# row_means_pre <- rowMeans(otu_tmp)
# top50_idx_pre <- order(row_means_pre, decreasing = TRUE)[1:min(50, nrow(otu_tmp))]
# sample_top50_sum <- colSums(otu_tmp[top50_idx_pre, ])
# valid_samples <- na.omit(names(sample_top50_sum[sample_top50_sum > 0]))
# otu_final_mat <- otu_tmp[, valid_samples]
# meta_final_df <- metadata[valid_samples, ]
#
# target_order <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
# meta_final_df$class <- factor(meta_final_df$class, levels = target_order)
# reorder_idx <- order(meta_final_df$class)
#
# row_means <- rowMeans(otu_final_mat)
# top50_idx <- order(row_means, decreasing = TRUE)[1:min(50, nrow(otu_final_mat))]
# otu_top50 <- otu_final_mat[top50_idx, ]
#
# # 标准化 (scale 是对列进行的，所以要转置)
# otu_scaled <- t(apply(otu_top50, 1, scale))
# colnames(otu_scaled) <- colnames(otu_top50)
#
# # 映射名字
# current_asv_ids <- rownames(otu_scaled)
# matched_genus <- tax_map$Genus[match(current_asv_ids, tax_map$ASV_ID)]
# rownames(otu_scaled) <- ifelse(is.na(matched_genus), current_asv_ids, matched_genus)
#
# # 盖帽
# otu_scaled[otu_scaled > 3] <- 3
# otu_scaled[otu_scaled < -3] <- -3
#
# col_fun <- colorRamp2(c(-3, 0, 3), c("#313695", "white", "#a50026"))
#
# pdf("/mnt/data1/mNGS/16s/result_mode_rmbatch/Heatmap_Final_ULTIMATE_NoZero.pdf", width = 10, height = 8.5)
# ht <- Heatmap(otu_scaled,
#               name = "Z-score",
#               col = col_fun,
#               column_title_rot = 45,
#               top_annotation = columnAnnotation(
#                 Group = meta_final_df$class,
#                 Shannon = anno_barplot(meta_final_df$Shannon, height = unit(1, "cm")),
#                 #                Simpson = anno_barplot(meta_final_df$Simpson, height = unit(1, "cm")),
#                 #                log2_Chao1 = anno_barplot(log2(meta_final_df$Chao1), height = unit(1, "cm")),
#                 col = list(Group = my_colors)
#               ),
#               column_split = meta_final_df$class,
#               cluster_columns = FALSE,
#               cluster_rows = TRUE,
#               clustering_distance_rows = "euclidean",
#               show_column_names = FALSE,
#               row_names_gp = gpar(fontface = "italic", fontsize = 8),
#               border = TRUE
# )
#
# draw(ht, padding = unit(c(10, 10, 20, 10), "mm"))
#
# dev.off()

library(ComplexHeatmap)
library(circlize)
library(tidyverse)
library(infotheo)

# --- 1. 数据读取与初步聚合 ---
metadata <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_sample_info_final_train.rds")
rownames(metadata) <- metadata$Run_ID
ps <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_ps_phyloseq_train.rds")
ps_genus <- tax_glom(ps, taxrank = "Genus")
tax_map <- as.data.frame(as(tax_table(ps_genus), "matrix")) %>%
  rownames_to_column("ASV_ID")
otu_raw <- as(otu_table(ps_genus), "matrix")
if (!taxa_are_rows(ps_genus)) {
  otu_raw <- t(otu_raw)
}
common_samples <- intersect(colnames(otu_raw), metadata$Run_ID)
otu_tmp <- otu_raw[, common_samples]
sample_sums <- colSums(otu_tmp)
valid_samples <- names(sample_sums[sample_sums > 0])
otu_tmp <- otu_tmp[, valid_samples]
meta_final_df <- metadata[valid_samples, ]
row_sums <- rowMeans(otu_tmp)
otu_tmp <- otu_tmp[row_sums > 0, ]
otu_rel <- apply(otu_tmp, 2, function(x) x / sum(x))
dat_discretized <- discretize(t(otu_rel), nbins = 10)
target_class <- meta_final_df$class
ig_values <- sapply(1:ncol(dat_discretized), function(i) {
  mutinformation(dat_discretized[, i], target_class)
})
names(ig_values) <- rownames(otu_rel)
top50_entropy_idx <- order(ig_values, decreasing = TRUE)[1:min(50, length(ig_values))]
otu_top50 <- otu_rel[top50_entropy_idx, ]
otu_scaled <- t(apply(otu_top50, 1, scale))
colnames(otu_scaled) <- colnames(otu_top50)
current_asv_ids <- rownames(otu_scaled)
matched_genus <- tax_map$Genus[match(current_asv_ids, tax_map$ASV_ID)]
rownames(otu_scaled) <- ifelse(is.na(matched_genus), current_asv_ids, matched_genus)
otu_scaled[otu_scaled > 3] <- 3
otu_scaled[otu_scaled < -3] <- -3
target_order <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
meta_final_df$class <- factor(meta_final_df$class, levels = target_order)
col_fun <- colorRamp2(c(-3, 0, 3), c("#313695", "white", "#a50026"))
pdf("/mnt/data1/mNGS/16s/result_mode_rmbatch/Heatmap_Entropy_Top50_Cleaned.pdf", width = 9, height = 7)
ht <- Heatmap(otu_scaled,
  name = "Z-score",
  col = col_fun,
  column_title_rot = 30,
  top_annotation = columnAnnotation(
    Group = meta_final_df$class,
    Shannon = anno_barplot(meta_final_df$Shannon,
      height = unit(1, "cm"),
      gp = gpar(fill = "#4575b4", col = NA)
    ),
    col = list(Group = my_colors),
    show_annotation_name = TRUE
  ),
  right_annotation = rowAnnotation(
    "Info Gain" = anno_points(ig_values[top50_entropy_idx],
      gp = gpar(col = "#d73027"), size = unit(2, "mm")
    ),
    width = unit(2, "cm")
  ),
  column_split = meta_final_df$class,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontface = "italic", fontsize = 8),
  column_title_gp = gpar(fontsize = 8),
  border = TRUE
)

draw(ht, padding = unit(c(5, 5, 5, 10), "mm"))

dev.off()

saveRDS(sample_info_final, "/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_sample_info_final_train.rds")
saveRDS(ps, "/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_ps_phyloseq_train.rds")
# 组间菌群组成（stack bar 或 top genus）
ps_genus <- tax_glom(ps, taxrank = "Genus")
ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))
tax_df <- psmelt(ps_rel)

top_n <- 10
tax_df_pure <- tax_df %>%
  filter(!is.na(Genus) &
    Genus != "" &
    !str_detect(Genus, "(?i)unclassified|Unknown|uncultured|Incertae_sedis|Group"))
real_top_genus <- tax_df_pure %>%
  filter(!is.na(Genus) & Genus != "" & Genus != "unclassified") %>%
  group_by(Genus) %>%
  summarise(mean_abundance = mean(Abundance, na.rm = TRUE)) %>%
  arrange(desc(mean_abundance)) %>%
  slice_head(n = top_n) %>%
  pull(Genus)

plot_summary <- tax_df_pure %>%
  mutate(Genus_Figure = as.character(Genus)) %>%
  mutate(Genus_Figure = ifelse(Genus_Figure %in% real_top_genus, Genus_Figure, "Others")) %>%
  mutate(Genus_Figure = ifelse(is.na(Genus_Figure) | Genus_Figure == "", "Others", Genus_Figure)) %>%
  group_by(class, Genus_Figure) %>%
  summarise(Mean_Abund = sum(Abundance, na.rm = TRUE), .groups = "drop") %>% # 改用 sum 汇总
  group_by(class) %>%
  mutate(Percent = Mean_Abund / sum(Mean_Abund)) %>%
  ungroup()
plot_summary$Genus_Figure <- factor(plot_summary$Genus_Figure,
  levels = c(real_top_genus, "Others")
)

p_composition <- ggplot(plot_summary, aes(x = class, y = Percent, fill = Genus_Figure)) +
  geom_bar(stat = "identity", position = "fill", width = 0.7, color = "white", linewidth = 0.1) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  scale_fill_manual(values = c(pal_npg("nrc")(10), "#D3D3D3")) +
  theme_classic() +
  labs(x = "", y = "Relative Abundance (%)", fill = "Genus") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(face = "italic", size = 8)
  )

print(p_composition)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/stack_bar_top10.pdf", p_composition, width = 4.5, height = 3.5)

## 构建微生物网络 协方差
ps <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/16S_ps_phyloseq_train.rds")
ps_nethwork <- tax_glom(ps, taxrank = "Genus")
ps_nethwork <- filter_taxa(ps_nethwork, function(x) sum(x > 0) > (0.05 * nsamples(ps_nethwork)), TRUE) # 472

library(phyloseq)
library(tidyverse)
library(SpiecEasi)
target_classes <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
otu_list <- list()

for (cls in target_classes) {
  tmp_ps <- subset_samples(ps_nethwork, class == cls)
  tmp_ps <- prune_taxa(taxa_sums(tmp_ps) > 0, tmp_ps)
  otu_list[[cls]] <- as.matrix(t(otu_table(tmp_ps)))
  message(paste0("组别: ", cls, " | 样本数: ", nrow(otu_list[[cls]]), " | 菌属数: ", ncol(otu_list[[cls]])))
}

library(SpiecEasi)
library(huge)
library(Matrix)
library(pulsar)

se_results <- list()

for (cls in names(otu_list)) {
  message("--- 正在处理组别: ", cls, " ---")

  data_to_run <- otu_list[[cls]]
  se_results[[cls]] <- tryCatch(
    {
      spiec.easi(data_to_run,
        method = "glasso", # glasso 比较稳健
        lambda.min.ratio = 1e-2,
        nlambda = 20,
        pulsar.params = list(rep.num = 50, ncores = 1, seed = 123)
      )
    },
    error = function(e) {
      message("组别 ", cls, " 计算出错: ", e$message)
      return(NULL)
    }
  )
}

names(se_results)

saveRDS(se_results, "/mnt/data1/mNGS/16s/result_mode_rmbatch/network_models_all_groups.rds")
se_results <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/network_models_all_groups.rds")
library(tidyverse)
library(SpiecEasi)
library(igraph)
ig_list <- list()

for (cls in names(se_results)) {
  message("--- 正在构建网络图对象: ", cls, " ---")
  ig <- adj2igraph(getRefit(se_results[[cls]]),
    vertex.attr = list(name = colnames(se_results[[cls]]$est$data))
  )
  curr_v_names <- igraph::V(ig)$name
  tax_df <- as.data.frame(taxa.pure)
  igraph::V(ig)$Phylum <- tax_df[curr_v_names, "Phylum"]
  igraph::V(ig)$Class <- tax_df[curr_v_names, "Class"]
  ig_list[[cls]] <- ig

  message(cls, " 成功匹配！实际节点数: ", igraph::vcount(ig), "，边数: ", igraph::ecount(ig))
}
ig_list <- lapply(ig_list, igraph::upgrade_graph)
network_stats <- data.frame()

for (cls in names(ig_list)) {
  ig <- ig_list[[cls]]
  stats <- data.frame(
    Group = cls,
    Nodes = igraph::vcount(ig),
    Edges = igraph::ecount(ig),
    Avg_Degree = mean(igraph::degree(ig)),
    Density = igraph::edge_density(ig),
    Transitivity = igraph::transitivity(ig, type = "global") # 聚类系数
  )
  network_stats <- rbind(network_stats, stats)
}

print("--- 最终网络拓扑对比表 ---")
print(network_stats)

write.csv(network_stats, "/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Final_Stats.csv", row.names = FALSE)

network_stats <- read_csv("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Final_Stats.csv")
library(ggradar)
library(dplyr)
library(ggplot2)
library(tidyr)
base_vector <- network_stats %>%
  filter(Group == "Healthy") %>%
  dplyr::select(-Group) %>%
  unlist()
rescale_df <- network_stats %>%
  pivot_longer(cols = -Group, names_to = "Metric", values_to = "Value") %>%
  group_by(Metric) %>%
  mutate(
    Base_Value = base_vector[Metric],
    ratio = Value / Base_Value,
    New_Value = ifelse(ratio > 1, 1.0, ratio)
  ) %>%
  ungroup() %>%
  dplyr::select(Group, Metric, New_Value) %>%
  pivot_wider(names_from = Metric, values_from = New_Value)
rescale_df[rescale_df$Group == "Healthy", -1] <- 1.0
p <- ggradar(
  rescale_df,
  values.radar = c("0%", "50%", "100% (Healthy)"), # 刻度标签完美对应
  grid.min = 0, grid.mid = 0.5, grid.max = 1,
  group.colours = my_colors, # 红色对应 Healthy
  background.circle.colour = "white",
  gridline.max.colour = "grey50", # 把最外圈基准线加深
  group.line.width = 1.2,
  group.point.size = 3,
  fill = TRUE,
  fill.alpha = 0.15,
  axis.label.size = 4,
  grid.label.size = 3,
  legend.text.size = 10
) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  labs(title = "Network Topology Fingerprints (Baseline: Healthy)")

print(p)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/network_compare_node.pdf", p, width = 5, height = 6)


library(tidyverse)
library(ggraph)
library(tidygraph)
library(patchwork)

# my_phylum_colors <- c(
#   "Acidobacteriota"   = "#E64B35", # 橙红色
#   "Actinobacteriota"  = "#4DBBD5", # 天蓝色
#   "Bdellovibrionota"  = "",
#   "Bacteroidota"      = "#00A087", # 深绿色
#   "Campylobacterota"  = "#3C5488", # 深蓝色
#   "Firmicutes"        = "#F39B7F", # 橙粉色
#   "Fusobacteriota"    = "#8491B4", # 灰紫色
#   "Patescibacteria"   = "#91D1C2", # 浅绿色
#   "Proteobacteria"    = "#DC0000", # 正红色
#   "Spirochaetota"     = "#7E6148", # 棕色
#   "Synergistota"      = "#B09C85", # 浅棕色
#   "others"            = "grey50"
# )
ig_list <- lapply(ig_list, function(ig) {
  if (!is.null(ig)) {
    return(igraph::upgrade_graph(ig))
  } else {
    return(NULL)
  }
})
all_phyla <- unique(unlist(lapply(ig_list, function(ig) igraph::V(ig)$Phylum)))
all_phyla
my_phylum_colors <- c(
  "Acidobacteriota"   = "#E64B35", # 橙红色
  "Actinobacteriota"  = "#4DBBD5", # 天蓝色
  "Bacteroidota"      = "#00A087", # 深绿色
  "Bdellovibrionota"  = "#00A1D5", # 浅蓝色
  "Campylobacterota"  = "#3C5488", # 深蓝色
  "Firmicutes"        = "#F39B7F", # 橙粉色
  "Fusobacteriota"    = "#8491B4", # 灰紫色
  "Patescibacteria"   = "#91D1C2", # 浅绿色
  "Proteobacteria"    = "#DC0000", # 正红色
  "Spirochaetota"     = "#7E6148", # 棕色
  "Synergistota"      = "#B09C85", # 浅棕色
  "Verrucomicrobiota" = "#6A3D9A", # 紫色
  "Chloroflexi"       = "#E1D739", # 橄榄黄 (Lancet 风格)
  "Deinococcota"      = "#7876B1", # 幽灵蓝 (JCO 风格)
  "Armatimonadota"    = "#BCBD22"
)
group_names <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
create_exploded_layout <- function(ig) {
  v_names <- igraph::V(ig)$name
  v_degree <- igraph::degree(ig)
  is_isolate <- v_degree == 0
  core_idx <- which(!is_isolate)
  iso_idx <- which(is_isolate)
  coords <- matrix(0, nrow = length(v_names), ncol = 2)

  if (length(core_idx) > 0) {
    core_sg <- igraph::subgraph(ig, core_idx)
    core_coords <- igraph::layout_with_kk(core_sg)
    if (nrow(core_coords) > 1) {
      core_coords <- apply(core_coords, 2, function(x) {
        (x - min(x)) / (max(x) - min(x)) * 16 - 8
      })
    } else {
      core_coords <- matrix(c(0, 0), nrow = 1)
    }
    coords[core_idx, ] <- core_coords
  }

  if (length(iso_idx) > 0) {
    theta <- seq(0, 2 * pi, length.out = length(iso_idx) + 1)[1:length(iso_idx)]
    iso_coords <- cbind(14 * cos(theta), 14 * sin(theta))
    coords[iso_idx, ] <- iso_coords
  }

  # =========================================================
  # 核心修改区：直接用原生的 igraph 写入属性，彻底绕开 tidygraph
  # =========================================================
  igraph::V(ig)$is_isolate <- is_isolate
  igraph::V(ig)$degree <- v_degree

  # ggraph 的 create_layout 是原生支持直接吃 igraph 对象的
  return(create_layout(ig, layout = "manual", x = coords[, 1], y = coords[, 2]))
}

plot_v56_enhanced <- function(ig, title_text) {
  if (igraph::vcount(ig) == 0) {
    return(NULL)
  }

  # 获取统计信息
  v_count <- igraph::vcount(ig)
  e_count <- igraph::ecount(ig)
  # 构建统计文本标签
  stats_label <- paste0("Nodes: ", v_count, "\nEdges: ", e_count)

  lay <- create_exploded_layout(ig)

  ggraph(lay) +
    # 1. 绘制边和点
    geom_edge_arc(color = "grey50", width = 0.3, strength = 0.1) +
    geom_node_point(aes(filter = !is_isolate, color = Phylum, size = degree), alpha = 0.85) +
    geom_node_point(aes(filter = is_isolate, color = Phylum), size = 0.6) +

    # 2. 在左上角添加文字标注 (annotate)
    # 坐标依据您的 create_exploded_layout 设置，孤立点在 14 的圆周上
    # 所以我们将文字放在 (-16, 16) 左右的位置比较安全
    annotate("text",
      x = -16, y = 16, label = stats_label,
      hjust = 0, vjust = 1, size = 4, fontface = "bold", color = "black"
    ) +

    # 3. 颜色与大小比例尺
    scale_color_manual(values = my_phylum_colors, na.value = "grey80", name = "Phylum") +
    scale_size_continuous(
      range = c(2.5, 9),
      limits = c(0, 15),
      breaks = c(1, 5, 10, 15),
      name = "Degree"
    ) +
    theme_graph() +
    labs(title = title_text) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position = "right"
    ) +
    # 确保坐标轴范围足够容纳左上角的文字
    coord_cartesian(clip = "off", xlim = c(-17, 17), ylim = c(-17, 17)) +
    guides(
      size = guide_legend(override.aes = list(alpha = 1))
    )
}

plot_list <- map(group_names, ~ plot_v56_enhanced(ig_list[[.x]], .x)) %>% set_names(group_names)
final_output <- (plot_list[["Healthy"]] + plot_list[["Pneumonia"]]) /
  (plot_list[["Tuberculosis"]] + plot_list[["Fungal"]]) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Expanded_Core_Phylum.pdf",
  final_output,
  width = 10, height = 9, device = cairo_pdf
)

all_class <- unique(unlist(lapply(ig_list, function(ig) igraph::V(ig)$Class)))
all_class
my_class_colors <- c(
  # --- Proteobacteria 红色系 ---
  "Alphaproteobacteria" = "#DC0000", # 继承门水平正红
  "Gammaproteobacteria" = "#BC3C29", # 砖红色
  "Bdellovibrionia"     = "#8B0000", # 深红色

  # --- Actinobacteriota 蓝色系 ---
  "Actinobacteria"      = "#4DBBD5", # 继承门水平天蓝
  "Coriobacteriia"      = "#0072B5", # 宝蓝色
  "Acidimicrobiia"      = "#79AF97", # 灰绿色（Actinobacteriota下的稀有纲）

  # --- Firmicutes 橙粉/深蓝系 ---
  "Bacilli"             = "#3C5488", # 继承门水平深蓝
  "Clostridia"          = "#F39B7F", # 继承门水平橙粉
  "Negativicutes"       = "#E18727", # 亮橙色

  # --- Chloroflexi 黄色系 (新加) ---
  "Chloroflexia"        = "#E1D739", # 继承门水平橄榄黄
  "Ktedonobacteria"     = "#C7B100", # 深金黄色

  # --- 其他门类 1:1 精准继承或新加 ---
  "Acidobacteriae"      = "#E64B35", # 匹配 Acidobacteriota
  "Bacteroidia"         = "#00A087", # 匹配 Bacteroidota (深绿)
  "Campylobacteria"     = "#8491B4", # 匹配 Campylobacterota (紫灰)
  "Fusobacteriia"       = "#7E6148", # 匹配 Fusobacteriota (棕色)
  "Saccharimonadia"     = "#91D1C2", # 匹配 Patescibacteria (浅绿)
  "Spirochaetia"        = "#B09C85", # 匹配 Spirochaetota (浅棕)
  "Synergistia"         = "#20854E", # 匹配 Synergistota (深绿)
  "Verrucomicrobiiae"   = "#6A3D9A", # 匹配 Verrucomicrobiota (紫色)
  "Deinococci"          = "#7876B1", # 匹配 Deinococcota (幽灵蓝)
  "Chthonomonadetes"    = "#BCBD22", # 匹配 Armatimonadota (黄绿色)

  "others"              = "grey50"
)

plot_v56_enhanced <- function(ig, title_text) {
  if (igraph::vcount(ig) == 0) {
    return(NULL)
  }

  # 获取统计信息
  v_count <- igraph::vcount(ig)
  e_count <- igraph::ecount(ig)
  # 构建统计文本标签
  stats_label <- paste0("Nodes: ", v_count, "\nEdges: ", e_count)

  lay <- create_exploded_layout(ig)

  ggraph(lay) +
    geom_edge_arc(color = "grey50", width = 0.3, strength = 0.1) +
    geom_node_point(aes(filter = !is_isolate, color = Class, size = degree), alpha = 0.85) +
    geom_node_point(aes(filter = is_isolate, color = Class), size = 0.6) +
    annotate("text",
      x = -16, y = 16, label = stats_label,
      hjust = 0, vjust = 1, size = 4, fontface = "bold", color = "black"
    ) +

    # 3. 颜色与大小比例尺
    scale_color_manual(values = my_class_colors, na.value = "grey80", name = "Phylum") +
    scale_size_continuous(
      range = c(2.5, 9),
      limits = c(0, 15),
      breaks = c(1, 5, 10, 15),
      name = "Degree"
    ) +
    theme_graph() +
    labs(title = title_text) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position = "right"
    ) +
    # 确保坐标轴范围足够容纳左上角的文字
    coord_cartesian(clip = "off", xlim = c(-17, 17), ylim = c(-17, 17)) +
    guides(
      size = guide_legend(override.aes = list(alpha = 1))
    )
}
group_names <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
plot_list <- map(group_names, ~ plot_v56_enhanced(ig_list[[.x]], .x)) %>% set_names(group_names)
final_output <- (plot_list[["Healthy"]] + plot_list[["Pneumonia"]]) /
  (plot_list[["Tuberculosis"]] + plot_list[["Fungal"]]) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Expanded_Core_Class.pdf",
  final_output,
  width = 10, height = 9, device = cairo_pdf
)

library(tidyverse)
library(tidytext)

all_group_hubs <- data.frame()

for (cls in names(ig_list)) {
  ig <- ig_list[[cls]]
  if (is.null(ig) || igraph::vcount(ig) == 0) next

  # 获取当前节点的序列名 (即 ASV 序列)
  curr_asv_seqs <- igraph::V(ig)$name
  tax_df <- as.data.frame(taxa.pure)

  # 提取属性并翻译名字
  node_info <- data.frame(
    ASV_Seq = curr_asv_seqs,
    # 关键修正：从 tax_df 查找 Genus，如果 Genus 为 NA 则显示 Family 或用 "Unclassified"
    Genus = tax_df[curr_asv_seqs, "Genus"],
    Degree = igraph::degree(ig),
    Phylum = tax_df[curr_asv_seqs, "Phylum"],
    Class = tax_df[curr_asv_seqs, "Class"],
    Order = tax_df[curr_asv_seqs, "Order"],
    Diagnosis = cls
  ) %>%
    mutate(Genus = ifelse(is.na(Genus), paste0("Uncl. ", Family), Genus)) %>%
    mutate(Genus = ifelse(is.na(Genus), "Unclassified", Genus))
  top5 <- node_info %>%
    arrange(desc(Degree)) %>%
    head(5)

  all_group_hubs <- rbind(all_group_hubs, top5)
}

all_group_hubs$Diagnosis <- factor(all_group_hubs$Diagnosis, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
p_hub_clean <- ggplot(
  all_group_hubs,
  aes(
    x = reorder_within(Genus, Degree, Diagnosis),
    y = Degree, fill = Phylum
  )
) +
  geom_col(color = "black", linewidth = 0.2, width = 0.7) +
  scale_x_reordered() + # 清除 reorder_within 产生的后缀
  scale_fill_manual(values = my_phylum_colors) +
  coord_flip() +
  facet_wrap(~Diagnosis, scales = "free", ncol = 2) +
  theme_bw(base_size = 12) +
  labs(
    title = "Top 5 Hub Genera",
    x = NULL, y = "Degree (Connections)"
  ) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(face = "italic", size = 10, colour = "black"), # 属名斜体
    strip.background = element_rect(fill = "white"),
    legend.position = "right"
  )
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Hub_Genera_Clean_Labels_Phylum.pdf", p_hub_clean, width = 8, height = 6)

p_hub_clean <- ggplot(
  all_group_hubs,
  aes(
    x = reorder_within(Genus, Degree, Diagnosis),
    y = Degree, fill = Class
  )
) +
  geom_col(color = "black", linewidth = 0.2, width = 0.7) +
  scale_x_reordered() + # 清除 reorder_within 产生的后缀
  scale_fill_manual(values = my_class_colors) +
  coord_flip() +
  facet_wrap(~Diagnosis, scales = "free", ncol = 2) +
  theme_bw(base_size = 12) +
  labs(
    title = "Top 5 Hub Genera",
    x = NULL, y = "Degree (Connections)"
  ) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(face = "italic", size = 10, colour = "black"), # 属名斜体
    strip.background = element_rect(fill = "white"),
    legend.position = "right"
  )

ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Hub_Genera_Clean_Labels_class.pdf", p_hub_clean, width = 8, height = 6)


create_exploded_layout <- function(ig) {
  v_names <- igraph::V(ig)$name
  v_degree <- igraph::degree(ig)
  is_isolate <- v_degree == 0
  core_idx <- which(!is_isolate)
  iso_idx <- which(is_isolate)
  coords <- matrix(0, nrow = length(v_names), ncol = 2)

  if (length(core_idx) > 0) {
    core_sg <- igraph::subgraph(ig, core_idx)
    core_coords <- igraph::layout_with_graphopt(core_sg, charge = 0.05, mass = 30)

    if (nrow(core_coords) > 1) {
      core_coords[, 1] <- core_coords[, 1] - mean(core_coords[, 1])
      core_coords[, 2] <- core_coords[, 2] - mean(core_coords[, 2])

      max_val <- max(abs(core_coords))
      if (max_val > 0) {
        core_coords <- (core_coords / max_val) * 20
      }
    } else {
      core_coords <- matrix(c(0, 0), nrow = 1)
    }
    coords[core_idx, ] <- core_coords
  }

  if (length(iso_idx) > 0) {
    theta <- seq(0, 2 * pi, length.out = length(iso_idx) + 1)[1:length(iso_idx)]
    iso_coords <- cbind(26 * cos(theta), 26 * sin(theta))
    coords[iso_idx, ] <- iso_coords
  }

  igraph::V(ig)$is_isolate <- is_isolate
  igraph::V(ig)$degree <- v_degree

  return(create_layout(ig, layout = "manual", x = coords[, 1], y = coords[, 2]))
}

global_max_degree <- max(sapply(ig_list, function(ig) {
  if (!is.null(ig) && igraph::vcount(ig) > 0) {
    return(max(igraph::degree(ig)))
  } else {
    return(0)
  }
}), na.rm = TRUE)

message("全局最大度数为: ", global_max_degree, "。已将四个图的大小尺度统一！")

plot_v56_enhanced <- function(ig, title_text, global_max) {
  if (is.null(ig) || igraph::vcount(ig) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = title_text, subtitle = "Empty Graph"))
  }

  v_count <- igraph::vcount(ig)
  e_count <- igraph::ecount(ig)
  stats_label <- paste0("Nodes: ", v_count, "\nEdges: ", e_count)

  lay <- create_exploded_layout(ig)

  ggraph(lay) +
    geom_edge_arc(color = "grey50", width = 0.2, strength = 0.1, alpha = 0.25) +

    geom_node_point(aes(filter = !is_isolate, fill = Phylum, size = degree),
      shape = 21, color = "white", stroke = 0.4, alpha = 0.95
    ) +
    geom_node_point(aes(filter = is_isolate, fill = Phylum),
      shape = 21, color = "white", stroke = 0.3, size = 1.5
    ) +

    annotate("text",
      x = -28, y = 28, label = stats_label,
      hjust = 0, vjust = 1, size = 3.5, fontface = "bold", color = "black"
    ) +

    scale_fill_manual(values = my_phylum_colors, na.value = "grey80", name = "Phylum") +

    # 【核心改动】：统一 limits，所有图共用一个度数映射标尺
    scale_size_continuous(
      range = c(1.5, 8),
      limits = c(0, global_max),
      breaks = scales::pretty_breaks(n = 4),
      name = "Degree"
    ) +
    theme_graph() +
    labs(title = title_text) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position = "right"
    ) +
    coord_cartesian(clip = "off", xlim = c(-30, 30), ylim = c(-30, 30)) +

    guides(
      fill = guide_legend(override.aes = list(shape = 21, size = 4, color = "white")),
      size = guide_legend(override.aes = list(shape = 21, fill = "grey50", color = "white"))
    )
}

plot_list <- map(group_names, function(gn) {
  if (!is.null(ig_list[[gn]])) {
    # 绘图时把计算好的全局最大值传进去
    plot_v56_enhanced(ig_list[[gn]], gn, global_max = global_max_degree)
  } else {
    ggplot() +
      theme_void() +
      labs(title = gn, subtitle = "No graph data")
  }
}) %>% set_names(group_names)

final_output <- (plot_list[["Healthy"]] + plot_list[["Pneumonia"]]) /
  (plot_list[["Tuberculosis"]] + plot_list[["Fungal"]]) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Expanded_Core_Phylum_new.pdf", final_output,
  width = 15, height = 14, device = cairo_pdf
)

plot_v56_enhanced <- function(ig, title_text, global_max) {
  if (is.null(ig) || igraph::vcount(ig) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = title_text, subtitle = "Empty Graph"))
  }

  v_count <- igraph::vcount(ig)
  e_count <- igraph::ecount(ig)
  stats_label <- paste0("Nodes: ", v_count, "\nEdges: ", e_count)

  lay <- create_exploded_layout(ig)

  ggraph(lay) +
    geom_edge_arc(color = "grey50", width = 0.2, strength = 0.1, alpha = 0.25) +

    geom_node_point(aes(filter = !is_isolate, fill = Class, size = degree),
      shape = 21, color = "white", stroke = 0.4, alpha = 0.95
    ) +
    geom_node_point(aes(filter = is_isolate, fill = Class),
      shape = 21, color = "white", stroke = 0.3, size = 1.5
    ) +

    annotate("text",
      x = -28, y = 28, label = stats_label,
      hjust = 0, vjust = 1, size = 3.5, fontface = "bold", color = "black"
    ) +

    scale_fill_manual(values = my_class_colors, na.value = "grey80", name = "Class") +

    scale_size_continuous(
      range = c(1.5, 8),
      limits = c(0, global_max),
      breaks = scales::pretty_breaks(n = 4),
      name = "Degree"
    ) +
    theme_graph() +
    labs(title = title_text) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position = "right"
    ) +
    coord_cartesian(clip = "off", xlim = c(-30, 30), ylim = c(-30, 30)) +

    guides(
      fill = guide_legend(override.aes = list(shape = 21, size = 4, color = "white")),
      size = guide_legend(override.aes = list(shape = 21, fill = "grey50", color = "white"))
    )
}

plot_list <- map(group_names, function(gn) {
  if (!is.null(ig_list[[gn]])) {
    # 绘图时把计算好的全局最大值传进去
    plot_v56_enhanced(ig_list[[gn]], gn, global_max = global_max_degree)
  } else {
    ggplot() +
      theme_void() +
      labs(title = gn, subtitle = "No graph data")
  }
}) %>% set_names(group_names)

final_output <- (plot_list[["Healthy"]] + plot_list[["Pneumonia"]]) /
  (plot_list[["Tuberculosis"]] + plot_list[["Fungal"]]) +
  theme(legend.position = "right")

ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Expanded_Core_Class_new.pdf", final_output,
  width = 17, height = 14.5, device = cairo_pdf
)


library(ggplot2)
library(ggraph)
library(patchwork)


plot_list_clean <- list()

for (gn in group_names) {
  if (!is.null(ig_list[[gn]])) {
    # 在强隔离的局部环境中计算当前分组的图
    # 这样可以确保每个网络的 lay 对象拥有独一无二的内存地址，绝不共享
    current_graph <- ig_list[[gn]]

    # 调用您之前的绘图函数
    p <- plot_v56_enhanced(current_graph, gn, global_max = global_max_degree)

    # 物理固化：强制解除 R 对上层环境的依赖
    plot_list_clean[[gn]] <- p
  } else {
    plot_list_clean[[gn]] <- ggplot() +
      theme_void() +
      labs(title = gn, subtitle = "No graph data")
  }
}


final_output_fixed <- patchwork::wrap_plots(
  plot_list_clean[["Healthy"]],
  plot_list_clean[["Pneumonia"]],
  plot_list_clean[["Tuberculosis"]],
  plot_list_clean[["Fungal"]],
  ncol = 2,
  byrow = TRUE
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

# ==============================================================================
# 3. 终极文件导出
# ==============================================================================
ggsave(
  filename = "/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Expanded_Core_Class_new.pdf",
  plot = final_grid_output,
  width = 9,
  height = 8
)


final_samples <- sample_names(ps_nethwork)

final_metadata <- sample_info_final %>%
  filter(Run %in% final_samples) %>%
  mutate(class = factor(class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")))
ps_final_rel <- transform_sample_counts(ps_nethwork, function(x) 100 * x / sum(x))
final_otu_table <- as.data.frame(t(otu_table(ps_final_rel)))
if (taxa_are_rows(ps_final_rel)) {} else {
  final_otu_table <- as.data.frame(otu_table(ps_final_rel))
}

# 将 ASV ID 转换为人类可读的属名（避免模型输入全是一串序列）
tax_lookup <- as.data.frame(tax_table(ps_final_rel))
colnames(final_otu_table) <- tax_lookup$Genus


final_otu_table <- final_otu_table %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("Genus") %>%
  group_by(Genus) %>%
  summarise(across(everything(), sum)) %>%
  column_to_rownames("Genus") %>%
  t() %>%
  as.data.frame()

final_taxonomy <- as.data.frame(tax_table(ps_nethwork))


write.csv(final_metadata, "/mnt/data1/mNGS/16s/result_mode_rmbatch/Final_Sample_Metadata_with_Metrics.csv", row.names = FALSE)
write.csv(final_otu_table, "/mnt/data1/mNGS/16s/result_mode_rmbatch/Final_Genus_Relative_Abundance.csv")
write.csv(final_taxonomy, "/mnt/data1/mNGS/16s/result_mode_rmbatch/Final_Taxonomy_Table.csv")
saveRDS(ig_list, "/mnt/data1/mNGS/16s/result_mode_rmbatch/network_four_group.rds")
save(ps_nethwork, final_metadata, final_otu_table, file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/Final_Analysis_Ready_Data.RData")
ig_list <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/network_four_group.rds")
message("--- 数据导出完成！---")
message("最终样本数: ", nrow(final_metadata)) # 472
message("最终属数量: ", ncol(final_otu_table)) # 206

# 网络拓扑性质比较
calc_net_stats <- function(ig) {
  data.frame(
    Nodes = igraph::vcount(ig),
    Edges = igraph::ecount(ig),
    Avg_Degree = mean(igraph::degree(ig)),
    Density = igraph::edge_density(ig),
    Transitivity = igraph::transitivity(ig, type = "global")
  )
}
real_stats <- lapply(ig_list, calc_net_stats) %>% bind_rows(.id = "Group")
set.seed(123)
n_perm <- 100
perm_results <- list()
for (i in 1:n_perm) {
  perm_class <- sample(sample_data(ps_nethwork)$class)
  perm_otu_list <- list()
  for (cls in target_classes) {
    tmp_ps <- subset_samples(ps_nethwork, perm_class == cls)
    tmp_ps <- prune_taxa(taxa_sums(tmp_ps) > 0, tmp_ps)
    perm_otu_list[[cls]] <- as.matrix(t(otu_table(tmp_ps)))
  }

  perm_ig_list <- list()
  for (cls in names(perm_otu_list)) {
    se <- spiec.easi(perm_otu_list[[cls]],
      method = "glasso",
      lambda.min.ratio = 1e-2, nlambda = 10,
      pulsar.params = list(rep.num = 50)
    )
    ig <- adj2igraph(getRefit(se),
      vertex.attr = list(name = colnames(se$est$data))
    )
    perm_ig_list[[cls]] <- ig
  }

  perm_stats <- lapply(perm_ig_list, calc_net_stats) %>%
    bind_rows(.id = "Group") %>%
    mutate(iter = i)

  perm_results[[i]] <- perm_stats
}
perm_df <- bind_rows(perm_results)
compare_stat <- function(stat_name) {
  sapply(unique(real_stats$Group), function(g) {
    real_val <- real_stats %>%
      filter(Group == g) %>%
      pull(stat_name)
    perm_vals <- perm_df %>%
      filter(Group == g) %>%
      pull(stat_name)

    mean(perm_vals >= real_val)
  })
}

stats_to_compare <- c("Nodes", "Edges", "Avg_Degree", "Density", "Transitivity")

p_values_list <- lapply(stats_to_compare, function(s) {
  res <- compare_stat(s)
  data.frame(Group = names(res), Metric = s, P_Value = as.numeric(res))
})

p_values_df <- bind_rows(p_values_list)

# 计算 Z-score (衡量真实值偏离随机背景多少个标准差)
# Z > 1.96 通常对应 P < 0.05
z_scores_df <- perm_df %>%
  group_by(Group) %>%
  summarise(across(all_of(stats_to_compare),
    list(mean_perm = mean, sd_perm = sd),
    .names = "{.col}_{.fn}"
  )) %>%
  left_join(real_stats, by = "Group")

final_comparison_table <- z_scores_df %>%
  pivot_longer(
    cols = all_of(stats_to_compare),
    names_to = "Metric", values_to = "Real_Value"
  ) %>%
  pivot_longer(
    cols = contains("_mean_perm"),
    names_to = "Metric_mean", values_to = "Mean_P"
  ) %>%
  pivot_longer(
    cols = contains("_sd_perm"),
    names_to = "Metric_sd", values_to = "SD_P"
  ) %>%
  filter(str_starts(Metric_mean, Metric), str_starts(Metric_sd, Metric)) %>%
  left_join(p_values_df, by = c("Group", "Metric")) %>%
  mutate(
    Z_score = (Real_Value - Mean_P) / SD_P,
    Significance = ifelse(P_Value < 0.05, "*", "ns")
  ) %>%
  select(Group, Metric, Real_Value, Mean_P, SD_P, P_Value, Z_score, Significance)

print(final_comparison_table)
perm_df$Group <- factor(perm_df$Group, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
plot_perm_test_sci <- function(df_perm, df_real, df_p_val, target_metric) {
  anno_df <- df_p_val %>%
    dplyr::filter(Metric == target_metric) %>%
    mutate(
      p_label = ifelse(P_Value == 0, "< 0.01", sprintf("= %.3f", P_Value)),
      z_label = ifelse(is.na(Z_score) | is.infinite(Z_score), "N/A", round(Z_score, 2)),
      label = paste0(
        "Observed: ", round(Real_Value, 4),
        "\nP ", p_label, " ", Significance,
        "\nZ = ", z_label, " "
      )
    )
  ggplot(df_perm, aes(x = .data[[target_metric]])) +
    geom_histogram(aes(y = ..density..),
      bins = 35,
      fill = "#999999", color = "white", alpha = 0.6
    ) +
    geom_density(color = "#000999", size = 0.8) +
    geom_vline(
      data = df_real, aes(xintercept = .data[[target_metric]]),
      color = "#D62728", linetype = "dashed", size = 1.1
    ) +
    geom_text(
      data = anno_df, aes(label = label),
      x = -Inf, y = Inf, hjust = -0.1, vjust = 1.2,
      size = 3.5, inherit.aes = FALSE
    ) +
    facet_wrap(~Group, scales = "free", ncol = 2) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "#EEEEEE", color = "black"),
      strip.text = element_text(size = 12, color = "black"),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, size = 12, color = "black"),
      panel.border = element_rect(size = 1, color = "black")
    ) +
    labs(
      title = paste("Network Significance Test:", target_metric),
      x = paste(target_metric, "Value"),
      y = "Frequency Density"
    )
}
p_density_sci <- plot_perm_test_sci(perm_df, real_stats, final_comparison_table, "Density")
p_transitivity_sci <- plot_perm_test_sci(perm_df, real_stats, final_comparison_table, "Transitivity")


write.csv(final_comparison_table,
  "/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Permutation_Pvalues.csv",
  row.names = FALSE
)

ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Permutation_p_density.pdf", p_density_sci, width = 5, height = 4)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Permutation_p_transitivity.pdf", p_transitivity_sci, width = 5, height = 4)

final_comparison_table <- read.csv("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Permutation_Pvalues.csv")

save(perm_df, real_stats, final_comparison_table,
  file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Significance_Full_Results.RData"
)

load("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Significance_Full_Results.RData")
compare_stat <- function(stat_name) {
  sapply(unique(real_stats$Group), function(g) {
    real_val <- real_stats %>%
      filter(Group == g) %>%
      pull(stat_name)
    perm_vals <- perm_df %>%
      filter(Group == g) %>%
      pull(stat_name)
    p_upper <- mean(perm_vals >= real_val)
    p_lower <- mean(perm_vals <= real_val)
    p_two_sided <- min(1, 2 * min(p_upper, p_lower))

    return(p_two_sided)
  })
}
p_values_list <- lapply(stats_to_compare, function(s) {
  res <- compare_stat(s)
  data.frame(Group = names(res), Metric = s, P_Value = as.numeric(res))
})
p_values_df <- bind_rows(p_values_list)
library(tidyr)
library(dplyr)
final_comparison_table <- perm_df %>%
  group_by(Group) %>%
  summarise(across(all_of(stats_to_compare),
    list(mean_perm = mean, sd_perm = sd),
    .names = "{.col}_{.fn}"
  )) %>%
  pivot_longer(
    cols = -Group,
    names_to = c("Metric", ".value"),
    names_pattern = "(.*)_(mean_perm|sd_perm)$"
  ) %>%
  left_join(
    real_stats %>% pivot_longer(-Group, names_to = "Metric", values_to = "Real_Value"),
    by = c("Group", "Metric")
  ) %>%
  left_join(p_values_df, by = c("Group", "Metric")) %>%
  mutate(
    Z_score = (Real_Value - mean_perm) / sd_perm,
    Significance = case_when(
      P_Value < 0.001 ~ "***",
      P_Value < 0.01 ~ "**",
      P_Value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  select(Group, Metric, Real_Value, mean_perm, sd_perm, P_Value, Z_score, Significance)
print(final_comparison_table)
p_density_sci <- plot_perm_test_sci(perm_df, real_stats, final_comparison_table, "Density")
p_transitivity_sci <- plot_perm_test_sci(perm_df, real_stats, final_comparison_table, "Transitivity")
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Permutation_p_density_twoside.pdf", p_density_sci, width = 5, height = 4)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Permutation_p_transitivity_twoside.pdf", p_transitivity_sci, width = 5, height = 4)

save(perm_df, real_stats, final_comparison_table,
  file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_Significance_Full_Results_TwoSided.RData"
)
message("--- 显著性分析完成并已导出！ ---")

# 鲁棒性 稳定性分析
# --- 定义稳健性模拟函数 ---
calc_robustness <- function(ig, mode = "random", iters = 10) {
  n_nodes <- vcount(ig)
  if (n_nodes < 10) {
    return(NULL)
  }
  remove_prop <- seq(0, 0.8, length.out = 20)
  results_all_iters <- lapply(1:iters, function(it) {
    connectivity <- sapply(remove_prop, function(p) {
      n_remove <- floor(p * n_nodes)
      tmp_ig <- ig
      if (n_remove > 0) {
        if (mode == "random") {
          nodes_to_remove <- sample(V(tmp_ig)$name, n_remove)
        } else {
          nodes_to_remove <- V(tmp_ig)$name[order(degree(tmp_ig), decreasing = TRUE)][1:n_remove]
        }
        tmp_ig <- delete_vertices(tmp_ig, nodes_to_remove)
      }
      if (vcount(tmp_ig) == 0) {
        return(0)
      }
      cl <- components(tmp_ig)
      max(cl$csize) / n_nodes
    })
    data.frame(Remove_Prop = remove_prop, Stability = connectivity, Iter = it)
  })
  bind_rows(results_all_iters) %>%
    group_by(Remove_Prop) %>%
    summarise(Mean_Stability = mean(Stability), SD_Stability = sd(Stability))
}

robustness_results <- lapply(ig_list, calc_robustness, mode = "random", iters = 20) %>%
  bind_rows(.id = "Group")
auc_stats <- robustness_results %>%
  group_by(Group) %>%
  summarise(AUC = sum(Mean_Stability) * (Remove_Prop[2] - Remove_Prop[1])) %>%
  mutate(Group = factor(Group, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")))
robustness_results$Group <- factor(robustness_results$Group,
  levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
)
p_curves <- ggplot(robustness_results, aes(x = Remove_Prop, y = Mean_Stability)) +
  geom_line(
    data = transform(robustness_results, Group = NULL),
    color = "grey90", size = 0.5, alpha = 0.5
  ) +
  geom_ribbon(
    aes(
      ymin = Mean_Stability - SD_Stability,
      ymax = Mean_Stability + SD_Stability,
      fill = Group
    ),
    alpha = 0.2, color = NA
  ) +
  geom_line(aes(color = Group), size = 1.2) +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "grey40") +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  facet_wrap(~Group, ncol = 2) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(color = "black"),
    legend.position = "none",
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "black")
  ) +
  labs(
    x = "Proportion of Nodes Removed",
    y = "Natural Connectivity",
    title = "Network Robustness Decay Profiles"
  )
p_auc <- ggplot(auc_stats, aes(x = Group, y = AUC, fill = Group)) +
  geom_col(width = 0.6, color = "black", size = 0.3) +
  geom_text(aes(label = round(AUC, 2)), vjust = -0.5, size = 4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  scale_fill_manual(values = my_colors) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = NULL, y = "Robustness Index (AUC)",
    title = "Robustness Score"
  )
final_robustness_plot <- p_curves + p_auc + plot_layout(widths = c(2, 1))

print(final_robustness_plot)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/network_robustness_plot.pdf", final_robustness_plot, width = 6, height = 4)
# zi-pi 分析识别核心微生物（Keystone Species）
#
# calc_zipi <- function(ig) {
#   if (vcount(ig) == 0) {
#     return(NULL)
#   }
#   # 1. 划分模块
#   set.seed(123)
#   cls <- cluster_fast_greedy(ig)
#   membership <- membership(cls)
#   nodes <- V(ig)$name
#   ki <- degree(ig)
#   # 2. 计算 Zi
#   zi_res <- sapply(nodes, function(x) {
#     mod_id <- membership[x]
#     mod_nodes <- names(membership[membership == mod_id])
#     sub_ig <- induced_subgraph(ig, mod_nodes)
#     kis <- degree(sub_ig, v = x)
#     all_kis <- degree(sub_ig)
#     if (length(all_kis) < 2 || is.na(sd(all_kis)) || sd(all_kis) == 0) {
#       return(0) # 如果模块太小或标准差为0，Zi 设为 0
#     }
#     (kis - mean(all_kis)) / sd(all_kis)
#   })
#   pi_res <- sapply(nodes, function(x) {
#     k_total <- ki[x]
#     if (is.na(k_total) || k_total == 0) {
#       return(0)
#     }
#     kis_mod <- sapply(unique(membership), function(m) {
#       m_nodes <- names(membership[membership == m])
#       length(intersect(neighbors(ig, x)$name, m_nodes))
#     })
#
#     res <- 1 - sum((kis_mod / k_total)^2)
#     return(ifelse(is.na(res), 0, res))
#   })
#   data.frame(
#     Genus = nodes,
#     Zi = as.numeric(zi_res),
#     Pi = as.numeric(pi_res),
#     Module = as.character(membership)
#   ) %>%
#     mutate(Role = case_when(
#       Zi > 2.5 & Pi > 0.62 ~ "Network Hubs",
#       Zi > 2.5 & Pi <= 0.62 ~ "Module Hubs",
#       Zi <= 2.5 & Pi > 0.62 ~ "Connectors",
#       TRUE ~ "Peripherals"
#     ))
# }
#
# zipi_results <- lapply(ig_list, calc_zipi) %>% bind_rows(.id = "Group")
# library(tidyverse)
# library(ggrepel)
# id_to_genus <- tax_df$Genus
# names(id_to_genus) <- rownames(tax_df) # 或者 rownames(tax_tab)
#
# zi_fixed <- 1.5
# pi_fixed <- 0.5
# zipi_results_final <- zipi_results %>%
#   mutate(
#     Genus_Real = ifelse(Genus %in% names(id_to_genus), id_to_genus[Genus], Genus),
#     Role = case_when(
#       Zi >= zi_fixed & Pi >= pi_fixed ~ "Network Hubs",
#       Zi >= zi_fixed & Pi < pi_fixed ~ "Module Hubs",
#       Zi < zi_fixed & Pi >= pi_fixed ~ "Connectors",
#       TRUE ~ "Peripherals"
#     ),
#     Label_Name = case_when(
#       Role == "Peripherals" ~ "",
#       is.na(Genus_Real) | Genus_Real == "unclassified" ~ "",
#       TRUE ~ Genus_Real
#     )
#   )
# print("各组关键菌统计：")
# print(table(zipi_results_final$Group, zipi_results_final$Role))
# zipi_results_final$Group <- factor(zipi_results_final$Group, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
#
# label_df <- zipi_results_final %>%
#   filter(Role != "Peripherals") %>% # 去掉外围节点
#   group_by(Group, Role) %>% # 每个角色分别选
#   slice_max(order_by = Zi * Pi, n = 2, with_ties = FALSE) %>%
#   ungroup()
# p_zipi_new <- ggplot(zipi_results_final, aes(x = Pi, y = Zi)) +
#   geom_hline(yintercept = zi_fixed, linetype = "dashed", color = "grey60") +
#   geom_vline(xintercept = pi_fixed, linetype = "dashed", color = "grey60") +
#   geom_jitter(aes(color = Role, alpha = Role), size = 2, width = 0.01, height = 0.02) +
#   scale_alpha_manual(values = c("Connectors" = 1, "Module Hubs" = 1, "Network Hubs" = 1, "Peripherals" = 0.2)) +
#   geom_text_repel(
#     data = label_df, # 🔥关键
#     aes(label = Label_Name, color = Role),
#     size = 3.2, min.segment.length = 0,
#     fontface = "italic", segment.color = "grey30",
#     force = 2,
#     force_pull = 0.5,
#     box.padding = 0.6,
#     point.padding = 0.2,
#     segment.size = 0.5,
#     max.overlaps = Inf,
#     show.legend = FALSE
#   ) +
#   scale_color_manual(values = c(
#     "Network Hubs" = "#E64B35",
#     "Module Hubs"  = "#4DBBD5",
#     "Connectors"   = "#00A087",
#     "Peripherals"  = "#D9D9D9"
#   )) +
#   facet_wrap(~Group, ncol = 2) +
#   theme_bw(base_size = 14) +
#   theme(
#     panel.grid = element_blank(),
#     strip.background = element_rect(fill = "white", color = "black"),
#     strip.text = element_text(face = "bold"),
#     legend.position = "right"
#   ) +
#   labs(
#     title = "Keystone Identification (Thresholds: Zi > 1.5, Pi > 0.5)",
#     x = "Participation Coefficient (Pi)",
#     y = "Within-module Degree Z-score (Zi)"
#   )
#
# print(p_zipi_new)
# ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_ZiPi_1.5_0.5.pdf", p_zipi_new, width = 8, height = 7, device = cairo_pdf)

library(tidyverse)
library(igraph)
library(ggrepel)

calc_zipi <- function(ig) {
  if (vcount(ig) == 0) {
    return(NULL)
  }
  set.seed(123)
  cls <- cluster_louvain(ig)
  membership <- membership(cls)
  nodes <- V(ig)$name
  ki <- degree(ig)
  zi_res <- sapply(nodes, function(x) {
    mod_id <- membership[x]
    mod_nodes <- names(membership[membership == mod_id])
    sub_ig <- induced_subgraph(ig, mod_nodes)
    kis <- degree(sub_ig, v = x)
    all_kis <- degree(sub_ig)

    if (length(all_kis) < 5 || sd(all_kis) == 0) {
      return(0)
    }
    (kis - mean(all_kis)) / sd(all_kis)
  })

  # 3. 计算 Pi
  pi_res <- sapply(nodes, function(x) {
    k_total <- ki[x]
    if (is.na(k_total) || k_total == 0) {
      return(0)
    }

    # 准确计算节点与各模块的连接数
    neighs <- neighbors(ig, x)$name
    if (length(neighs) == 0) {
      return(0)
    }

    neighbor_mods <- membership[neighs]
    # 计算分布
    mod_counts <- table(factor(neighbor_mods, levels = unique(membership)))
    res <- 1 - sum((as.numeric(mod_counts) / k_total)^2)
    return(ifelse(is.na(res), 0, res))
  })

  # 返回结果并初步分类
  data.frame(
    Genus = nodes,
    Zi = as.numeric(zi_res),
    Pi = as.numeric(pi_res),
    Module = as.character(membership)
  )
}

zipi_results <- lapply(ig_list, calc_zipi) %>% bind_rows(.id = "Group")
zi_fixed <- 2.5
pi_fixed <- 0.62

id_to_genus <- tax_df$Genus
names(id_to_genus) <- rownames(tax_df)

zipi_results_final <- zipi_results %>%
  mutate(
    Genus_Real = ifelse(Genus %in% names(id_to_genus), id_to_genus[Genus], Genus),
    Role = case_when(
      Zi >= zi_fixed & Pi >= pi_fixed ~ "Network Hubs",
      Zi >= zi_fixed & Pi < pi_fixed ~ "Module Hubs",
      Zi < zi_fixed & Pi >= pi_fixed ~ "Connectors",
      TRUE ~ "Peripherals"
    ),
    Label_Name = case_when(
      Role == "Peripherals" ~ "",
      is.na(Genus_Real) | Genus_Real == "unclassified" ~ "",
      TRUE ~ Genus_Real
    )
  )

print("各组关键菌统计（经典阈值 2.5 / 0.62）：")
print(table(zipi_results_final$Group, zipi_results_final$Role))

zipi_results_final$Group <- factor(zipi_results_final$Group,
  levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
)

label_df <- zipi_results_final %>%
  filter(Role != "Peripherals") %>%
  group_by(Group, Role) %>%
  slice_max(order_by = Zi, n = 3, with_ties = FALSE) %>% # 优先标出 Zi 最高的
  ungroup()

p_zipi_new <- ggplot(zipi_results_final, aes(x = Pi, y = Zi)) +
  geom_hline(yintercept = zi_fixed, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = pi_fixed, linetype = "dashed", color = "grey60") +
  geom_jitter(aes(color = Role, alpha = Role), size = 2.2, width = 0.01, height = 0.02) +
  scale_alpha_manual(values = c("Connectors" = 1, "Module Hubs" = 1, "Network Hubs" = 1, "Peripherals" = 0.15)) +
  geom_text_repel(
    data = label_df,
    aes(label = Label_Name, color = Role),
    size = 3.5, fontface = "italic", segment.color = "grey30",
    box.padding = 0.6, max.overlaps = 20
  ) +
  scale_color_manual(values = c(
    "Network Hubs" = "#E64B35",
    "Module Hubs"  = "#4DBBD5",
    "Connectors"   = "#00A087",
    "Peripherals"  = "#D9D9D9"
  )) +
  facet_wrap(~Group, ncol = 2) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold"),
    legend.position = "right"
  ) +
  labs(
    title = "Keystone Identification (Classic Thresholds: Zi > 2.5, Pi > 0.62)",
    x = "Participation Coefficient (Pi)",
    y = "Within-module Degree Z-score (Zi)"
  )

# 保存
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Network_ZiPi_2.5_0.62_Optimized.pdf",
  p_zipi_new,
  width = 8, height = 7, device = cairo_pdf
)
# lefse 无结果

# library(lefser)
# library(SummarizedExperiment)
# library(tidyverse)
# ps_lefse <- ps_nethwork
# sample_info_final <- read.csv("/mnt/data1/mNGS/16s/result_mode_rmbatch/Final_Sample_Metadata_with_Metrics.csv")
# group_summary <- sample_info_final %>%
#   group_by(class) %>%
#   summarise(
#     Sample_Count = n(),
#     Mean_Shannon = mean(Shannon, na.rm = TRUE),
#     Mean_Chao1 = mean(Chao1, na.rm = TRUE)
#   )
#
# print("各组样本最终统计分布：")
# print(group_summary)
# otu_mat <- as(otu_table(ps_lefse), "matrix")
# if (!taxa_are_rows(ps_lefse)) otu_mat <- t(otu_mat)
# otu_rel <- apply(otu_mat, 2, function(x) x / sum(x))
# run_one_vs_all_lefser <- function(target_group, full_otu, full_metadata) {
#   message("--- 正在分析特异性属: ", target_group, " ---")
#   temp_metadata <- full_metadata %>%
#     mutate(Comparison = ifelse(class == target_group, target_group, "Others")) %>%
#     mutate(Comparison = factor(Comparison, levels = c("Others", target_group))) # Others作为基准
#   se_tmp <- SummarizedExperiment(
#     assays = list(counts = full_otu),
#     colData = temp_metadata
#   )
#   res <- tryCatch({
#     lefser(se_tmp, groupCol = "Comparison", ldaThreshold = 2) # 降低到2以获取更多特征
#   }, error = function(e) return(NULL))
#
#   if (!is.null(res)) {
#     res$Group <- target_group
#     return(as.data.frame(res))
#   } else {
#     return(NULL)
#   }
# }
#
# target_groups <- levels(sample_data(ps_lefse)$class)
# all_lefser_results <- list()
#
# for (g in target_groups) {
#   all_lefser_results[[g]] <- run_one_vs_all_lefser(g, otu_rel, as.data.frame(as(sample_data(ps_lefse), "data.frame")))
# }
#
# # 合并结果
# final_lefse_table <- bind_rows(all_lefser_results) %>%
#   rename(Genus = Names, LDA_Score = Scores) %>%
#   filter(LDA_Score > 0) # 只保留在该组中显著富集的属
#
# # 4. 保存结果
# # ------------------------------------------------------------------------------
# write.csv(final_lefse_table, "/mnt/data1/mNGS/16s/result_mode_rmbatch/LEfSe_One_vs_All_Results.csv", row.names = FALSE)
#
# # 5. 可视化每一组最特异的 Top 5 属
# # ------------------------------------------------------------------------------
# p_top_markers <- final_lefse_table %>%
#   group_by(Group) %>%
#   slice_max(order_by = LDA_Score, n = 5) %>%
#   ggplot(aes(x = reorder_within(Genus, LDA_Score, Group), y = LDA_Score, fill = Group)) +
#   geom_col(show.legend = FALSE) +
#   scale_x_reordered() +
#   scale_fill_manual(values = my_colors) +
#   coord_flip() +
#   facet_wrap(~Group, scales = "free", ncol = 2) +
#   theme_bw() +
#   labs(title = "Specific Markers for Each Group (One-vs-All)", x = NULL)
#
# ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/LEfSe_Top_Specific_Markers.pdf", p_top_markers, width = 10, height = 8)

## 通路层面比较
library(phyloseq)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(rstatix)
library(Biostrings)


asv_seqs <- colnames(seqtab.pure)
asv_headers <- paste0("ASV", seq_len(ncol(seqtab.pure)))
asv_fasta <- DNAStringSet(asv_seqs)
names(asv_fasta) <- asv_headers
writeXStringSet(asv_fasta, "/mnt/data1/mNGS/16s/result_mode_rmbatch/asvs.fna")

otu_export <- t(seqtab.pure)
rownames(otu_export) <- asv_headers
write.table(otu_export, "/mnt/data1/mNGS/16s/result_mode_rmbatch/asv_table.tsv",
  sep = "\t", row.names = TRUE, quote = FALSE, col.names = NA
)

# linux 跑picrust2
# picrust2_pipeline.py \
# -s asvs.fna \
# -i asv_table.tsv \
# -o picrust2_out \
# -p 20 \
# --hsp_method pic \
# --max_nsti 2.0 \
# --verbose

library(tidyverse)
library(data.table)

path_abun_file <- "/mnt/data1/mNGS/16s/result_mode/picrust2_out/pathways_out/path_abun_unstrat.tsv.gz"
path_data <- fread(path_abun_file, data.table = FALSE) %>%
  column_to_rownames("pathway")


common_samples <- intersect(colnames(path_data), metadata$Run)
path_data_sub <- path_data[, common_samples]
metadata_sub <- metadata %>%
  filter(Run %in% common_samples) %>%
  arrange(match(Run, common_samples))

path_desc_url <- "/mnt/data2/reference/picrust2-2.6.3/picrust2/default_files/description_mapfiles/metacyc_pathways_info.txt.gz"
path_desc <- read_delim(path_desc_url, delim = "\t", col_names = c("pathway", "description"))
library(MicrobiomeStat)

path_data_clean <- as.matrix(path_data_sub)
path_data_clean[is.na(path_data_clean)] <- 0

metadata_clean <- metadata_sub %>%
  filter(!is.na(class)) %>%
  as.data.frame()

common_samples <- colnames(path_data_clean)[colSums(path_data_clean) != 0] # 450
path_data_clean <- path_data_clean[, common_samples]
metadata_clean <- metadata_clean[match(common_samples, metadata_clean$Run), ]
dim(path_data_clean)
dim(metadata_clean)
sum(colnames(path_data_clean) == rownames(metadata_clean))
metadata_clean$class <- factor(metadata_clean$class,
  levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis") # 第一组作为参考组
)
metadata_clean$BioProject <- as.factor(metadata_clean$BioProject)

linda_res <- linda(
  feature.dat = path_data_clean,
  meta.dat = metadata_clean,
  formula = "~ class + Model",
  feature.dat.type = "count",
  prev.filter = 0.1,
  is.winsor = TRUE,
  zero.handling = "pseudo-count",
  pseudo.cnt = 0.5,
  p.adj.method = "fdr",
  alpha = 0.05,
  n.cores = 20,
  verbose = TRUE
)

res_fungal <- linda_res$output$classFungal %>%
  rownames_to_column("pathway") %>%
  left_join(path_desc, by = "pathway") %>%
  filter(reject == TRUE) %>% # 筛选显著差异
  filter(abs(log2FoldChange) > 1) %>%
  arrange(desc(abs(log2FoldChange)))

res_pneumonia <- linda_res$output$classPneumonia %>%
  rownames_to_column("pathway") %>%
  left_join(path_desc, by = "pathway") %>%
  filter(reject == TRUE) %>%
  filter(abs(log2FoldChange) > 1) %>%
  arrange(desc(abs(log2FoldChange)))

res_Tuberculosis <- linda_res$output$classTuberculosis %>%
  rownames_to_column("pathway") %>%
  left_join(path_desc, by = "pathway") %>%
  filter(reject == TRUE) %>%
  filter(abs(log2FoldChange) > 1) %>%
  arrange(desc(abs(log2FoldChange)))

res_fungal$Group <- "Fungal"
res_pneumonia$Group <- "Pneumonia"
res_Tuberculosis$Group <- "Tuberculosis"

res_all <- bind_rows(res_fungal, res_pneumonia, res_Tuberculosis)
res_all <- res_all %>%
  mutate(
    logP = -log10(padj),
    Direction = ifelse(log2FoldChange > 0, "Enriched", "Depleted")
  )

res_all <- res_all %>%
  mutate(
    Category = case_when(
      str_detect(description, "degradation") ~ "Degradation",
      str_detect(description, "biosynthesis") ~ "Biosynthesis",
      str_detect(description, "metabolism") ~ "Metabolism",
      TRUE ~ "Other"
    )
  )
res_all <- na.omit(res_all)
saveRDS(res_all, "/mnt/data1/mNGS/16s/result_mode_rmbatch/picrust_pathway_enrich.rds")
res_all <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/picrust_pathway_enrich.rds")
split_list <- split(res_all, res_all$Group)
library(openxlsx)
wb <- createWorkbook()
for (nm in names(split_list)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, split_list[[nm]])
}
saveWorkbook(wb, "/mnt/data1/mNGS/16s/result_mode_rmbatch/pathway_by_group.xlsx", overwrite = TRUE)

fungal_peu <- setdiff(intersect(split_list$Fungal$pathway, split_list$Pneumonia$pathway), split_list$Tuberculosis$pathway)
pathway_over <- split_list$Fungal[split_list$Fungal$pathway %in% fungal_peu, ]

top_path_balanced <- res_all %>%
  group_by(Group, Direction) %>%
  arrange(desc(abs(log2FoldChange))) %>%
  slice_head(n = 5) %>%
  ungroup() %>%
  mutate(description = factor(description, levels = unique(description[order(log2FoldChange)])))

p_final <- ggplot(top_path_balanced, aes(x = log2FoldChange, y = description)) +
  geom_segment(aes(yend = description, xend = 0, color = Category), size = 0.5) +
  geom_point(aes(size = logP, fill = Category),
    shape = 21, stroke = 1.2, alpha = 0.9
  ) +
  facet_wrap(~Group, scales = "free", ncol = 1) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  scale_y_discrete(expand = expansion(add = c(0.8, 0.8))) +
  scale_fill_manual(values = c(
    "Degradation" = "#E64B35", "Biosynthesis" = "#4DBBD5",
    "Metabolism" = "#00A087", "Other" = "grey70"
  )) +
  scale_color_manual(values = c(
    "Degradation" = "#E64B35", "Biosynthesis" = "#4DBBD5",
    "Metabolism" = "#00A087", "Other" = "grey70"
  )) +
  scale_size(range = c(3, 10)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", size = 0.3) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(linetype = "dashed", color = "grey90"),
    strip.text = element_text(size = 12, hjust = 0, face = "bold"),
    strip.background = element_blank(),
    axis.text.y = element_text(size = 9, color = "black"),
    axis.line.x = element_line(color = "black"),
    legend.position = "right",
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(
    x = "Log2 Fold Change", y = NULL, size = "-log10(adj P)",
    fill = "Functional Category", color = "Functional Category",
    title = "Differential Pathways per Group"
  ) +
  annotate("text", x = 2.5, y = 0.8, label = "Enriched", color = "#800000", fontface = "italic", alpha = 0.5) +
  annotate("text", x = -2.5, y = 10, label = "Depleted", color = "#000080", fontface = "italic", alpha = 0.5)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/picrust2_cFunctional_Pathway_Bubble.pdf",
  p_final,
  width = 9, height = 10
)

library(UpSetR)

# 准备 UpSet 数据列表
upset_list <- list(
  Fungal = res_fungal$pathway,
  Pneumonia = res_pneumonia$pathway,
  Tuberculosis = res_Tuberculosis$pathway
)
aaa <- res_fungal[res_fungal$pathway %in% setdiff(intersect(res_fungal$pathway, res_pneumonia$pathway), res_Tuberculosis$pathway), ]

pdf("/mnt/data1/mNGS/16s/result_mode_rmbatch/picrust_pathway_upset.pdf", width = 5.5, height = 4)
upset(fromList(upset_list),
  order.by = "freq",
  main.bar.color = "#3C5488",
  sets.bar.color = "#E64B35",
  matrix.color = "#3C5488",
  text.scale = 1.5
)
dev.off()

## 中性网络

library(phyloseq)
library(tidyverse)
library(minpack.lm)
library(binom)
message("--- 正在聚合属水平并进行等深抽平 ---")
ps_genus <- tax_glom(ps, taxrank = "Genus")
ps_genus <- prune_taxa(taxa_sums(ps_genus) > 0, ps_genus)
ps_genus <- prune_samples(sample_sums(ps_genus) > 1000, ps_genus)

set.seed(123)
ps_rarefied <- rarefy_even_depth(ps_genus,
  sample.size = min(sample_sums(ps_genus)),
  rngseed = 123, replace = FALSE, trimOTUs = TRUE
)
saveRDS(ps_rarefied, file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/ps_rarefied.rds")
ps_rarefied <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/ps_rarefied.rds")
calc_ncm_optimized <- function(ps_sub, group_name) {
  otu <- as.matrix(otu_table(ps_sub))
  if (taxa_are_rows(ps_sub)) otu <- t(otu)
  N_val <- mean(rowSums(otu))
  n_sample <- nrow(otu)
  p_vec <- colMeans(otu / rowSums(otu))
  freq_vec <- colSums(otu > 0) / n_sample
  d <- data.frame(p = p_vec, freq = freq_vec) %>% filter(p > 1e-10)
  if (nrow(d) < 20) {
    return(NULL)
  }
  fit <- tryCatch(
    {
      nlsLM(freq ~ 1 - (1 - m * N_val * p / (m * (N_val - 1) + 1))^n_sample,
        data = d,
        start = list(m = 1e-3),
        lower = 1e-10,
        upper = 0.1,
        control = nls.lm.control(maxiter = 1000)
      )
    },
    error = function(e) {
      return(NULL)
    }
  )
  if (is.null(fit)) {
    return(NULL)
  }
  m_est <- coef(fit)["m"]
  pred <- predict(fit)
  R2 <- 1 - sum((d$freq - pred)^2) / sum((d$freq - mean(d$freq))^2)
  ci <- binom.confint(pred * n_sample, n_sample, method = "wilson")

  d <- d %>% mutate(
    freq_pred = pred, lower = ci$lower, upper = ci$upper,
    type = case_when(freq > upper ~ "Above", freq < lower ~ "Below", TRUE ~ "Neutral"),
    Group = group_name
  )

  stats <- data.frame(Group = group_name, R2 = R2, m = m_est, Nm = m_est * N_val, ASV_count = nrow(d))
  return(list(data = d, stats = stats))
}

groups <- unique(as.character(sample_data(ps_rarefied)$class))
ncm_all_data <- data.frame()
ncm_all_stats <- data.frame()

for (g in groups) {
  message("🚀 Processing: ", g)
  ps_tmp <- subset_samples(ps_rarefied, class == g)
  ps_tmp <- prune_taxa(taxa_sums(ps_tmp) > 0, ps_tmp)
  ps_filt <- filter_taxa(ps_tmp, function(x) sum(x > 0) > (0.01 * nsamples(ps_tmp)), TRUE)

  res <- calc_ncm_optimized(ps_filt, g)
  if (!is.null(res)) {
    ncm_all_data <- rbind(ncm_all_data, res$data)
    ncm_all_stats <- rbind(ncm_all_stats, res$stats)
  }
}
write.table(ncm_all_stats, file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/ncm_all_stat.txt")
print(ncm_all_stats)
library(ggplot2)
target_levels <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
ncm_all_data$Group <- factor(ncm_all_data$Group, levels = target_levels)
ncm_all_stats$Group <- factor(ncm_all_stats$Group, levels = target_levels)

p_ncm <- ggplot(ncm_all_data, aes(x = log10(p), y = freq)) +
  geom_point(aes(color = type), size = 1.2, alpha = 0.5) + # 稍微调大点点，属水平点少
  geom_line(aes(y = freq_pred), color = "black", linewidth = 1) +
  geom_line(aes(y = upper), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = lower), linetype = "dashed", linewidth = 0.5) +
  facet_wrap(~Group, scales = "free", ncol = 2) +
  scale_color_manual(values = c("Above" = "#E64B35", "Below" = "#3C5488", "Neutral" = "grey70")) +
  geom_text(data = ncm_all_stats, aes(
    x = -Inf, y = 0.95,
    label = paste0("R² = ", round(R2, 3))
  ), size = 4, hjust = -0.1) +
  geom_text(data = ncm_all_stats, aes(
    x = -Inf, y = 0.85,
    label = paste0("m = ", signif(m, 3))
  ), size = 4, hjust = -0.1) +
  geom_text(data = ncm_all_stats, aes(
    x = -Inf, y = 0.75,
    label = paste0("Nm = ", round(Nm, 1))
  ), size = 4, hjust = -0.1) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold"), # 加粗标题
    legend.position = "bottom",
    strip.background = element_rect(fill = "white")
  ) +
  labs(
    x = expression(log[10]("Mean Relative Abundance")),
    y = "Occurrence Frequency",
    color = "Partition Type"
  )

print(p_ncm)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/NCM_final_plot.pdf", p_ncm, width = 7, height = 6, device = cairo_pdf)

library(phyloseq)
library(tidyverse)
library(minpack.lm)
library(binom)
library(ggvenn)
library(patchwork)

calc_ncm_optimized <- function(ps_sub, group_name) {
  otu <- as.matrix(otu_table(ps_sub))
  if (taxa_are_rows(ps_sub)) otu <- t(otu)
  N_val <- mean(rowSums(otu))
  n_sample <- nrow(otu)
  p_vec <- colMeans(otu / rowSums(otu))
  freq_vec <- colSums(otu > 0) / n_sample
  d <- data.frame(Taxa_ID = names(p_vec), p = p_vec, freq = freq_vec) %>%
    filter(p > 1e-10)

  if (nrow(d) < 20) {
    return(NULL)
  }

  fit <- tryCatch(
    {
      nlsLM(freq ~ 1 - (1 - m * N_val * p / (m * (N_val - 1) + 1))^n_sample,
        data = d, start = list(m = 1e-3), lower = 1e-10, upper = 0.1
      )
    },
    error = function(e) {
      return(NULL)
    }
  )

  if (is.null(fit)) {
    return(NULL)
  }

  m_est <- coef(fit)["m"]
  pred <- predict(fit)
  ci <- binom.confint(pred * n_sample, n_sample, method = "wilson")

  d <- d %>% mutate(
    freq_pred = pred, lower = ci$lower, upper = ci$upper,
    type = case_when(freq > upper ~ "Above", freq < lower ~ "Below", TRUE ~ "Neutral"),
    Group = group_name
  )

  stats <- data.frame(
    Group = group_name, R2 = (1 - sum((d$freq - pred)^2) / sum((d$freq - mean(d$freq))^2)),
    m = m_est, Nm = m_est * N_val, ASV_count = nrow(d)
  )
  return(list(data = d, stats = stats))
}

groups <- unique(as.character(sample_data(ps_rarefied)$class))
ncm_full_results <- data.frame()
ncm_all_stats <- data.frame()

full_tax_table <- as.data.frame(tax_table(ps_rarefied))
full_tax_table$Taxa_ID <- rownames(full_tax_table)

for (g in groups) {
  message("🚀 Processing: ", g)
  ps_tmp <- subset_samples(ps_rarefied, class == g)
  ps_tmp <- prune_taxa(taxa_sums(ps_tmp) > 0, ps_tmp)
  ps_filt <- filter_taxa(ps_tmp, function(x) sum(x > 0) > (0.01 * nsamples(ps_tmp)), TRUE)
  res <- calc_ncm_optimized(ps_filt, g)
  if (!is.null(res)) {
    tmp_data <- res$data %>%
      left_join(full_tax_table, by = "Taxa_ID")

    ncm_full_results <- rbind(ncm_full_results, tmp_data)
    ncm_all_stats <- rbind(ncm_all_stats, res$stats)
  }
}
groups_order <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")

get_clean_genus_list <- function(data, target_group, target_type) {
  res_list <- data %>%
    filter(Group == target_group & type == target_type) %>%
    filter(!is.na(Genus) & Genus != "" & !grepl("unclassified|Unclassified", Genus)) %>%
    pull(Genus) %>%
    unique()
  return(res_list)
}

above_list <- lapply(groups_order, function(g) get_clean_genus_list(ncm_full_results, g, "Above"))
names(above_list) <- groups_order

below_list <- lapply(groups_order, function(g) get_clean_genus_list(ncm_full_results, g, "Below"))
names(below_list) <- groups_order
my_colors <- c("Healthy" = "#4DBBD5", "Pneumonia" = "#E64B35", "Tuberculosis" = "#00A087", "Fungal" = "#3C5488")

p_above_venn <- ggvenn(above_list,
  fill_color = as.character(my_colors[names(above_list)]),
  stroke_size = 0.5, set_name_size = 4, text_size = 3
) +
  labs(title = "Common/Unique Genera (Above NCM)")
p_below_venn <- ggvenn(below_list,
  fill_color = as.character(my_colors[names(below_list)]),
  stroke_size = 0.5, set_name_size = 4, text_size = 3
) +
  labs(title = "Common/Unique Genera (Below NCM)")
ggsave(p_above_venn / p_below_venn, file = "/mnt/data1/mNGS/16s/result_mode_rmbatch/ncm_above_below_venn.pdf", width = 4, height = 9)
saveRDS(above_list, "/mnt/data1/mNGS/16s/result_mode_rmbatch/ncm_above_list.rds")
saveRDS(below_list, "/mnt/data1/mNGS/16s/result_mode_rmbatch/ncm_below_list.rds")
library(openxlsx)
library(dplyr)
above_df <- bind_rows(
  lapply(names(above_list), function(g) {
    data.frame(
      Group = g,
      Genus = above_list[[g]],
      stringsAsFactors = FALSE
    )
  })
)

below_df <- bind_rows(
  lapply(names(below_list), function(g) {
    data.frame(
      Group = g,
      Genus = below_list[[g]],
      stringsAsFactors = FALSE
    )
  })
)
wb <- createWorkbook()

addWorksheet(wb, "Above")
writeData(wb, "Above", above_df)

addWorksheet(wb, "Below")
writeData(wb, "Below", below_df)

saveWorkbook(
  wb,
  "/mnt/data1/mNGS/16s/result_mode_rmbatch/NCM_above_below_genus.xlsx",
  overwrite = TRUE
)
setdiff(setdiff(intersect(above_list$Healthy, above_list$Tuberculosis), above_list$Pneumonia), above_list$Fungal)


# 网络节点与pathway 共线性分析
ig_list <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/network_four_group.rds")
all_node_stats <- data.frame()

for (cls in names(ig_list)) {
  ig <- ig_list[[cls]]
  if (is.null(ig) || igraph::vcount(ig) == 0) next
  curr_asv_seqs <- igraph::V(ig)$name
  tax_df <- as.data.frame(taxa.pure)
  node_info <- data.frame(
    ASV_Seq = curr_asv_seqs,
    Genus = tax_df[curr_asv_seqs, "Genus"],
    Degree = igraph::degree(ig),
    Betweenness = igraph::betweenness(ig, directed = FALSE, normalized = TRUE),
    Phylum = tax_df[curr_asv_seqs, "Phylum"],
    Class = tax_df[curr_asv_seqs, "Class"],
    Order = tax_df[curr_asv_seqs, "Order"],
    Family = tax_df[curr_asv_seqs, "Family"],
    Diagnosis = cls
  ) %>%
    mutate(Genus = ifelse(is.na(Genus), "Unclassified", Genus))
  all_node_stats <- rbind(all_node_stats, node_info)
}

top_10_hubs <- all_node_stats %>%
  group_by(Diagnosis) %>%
  filter(Degree > 1) %>%
  mutate(is_top_degree = Degree >= quantile(Degree, 0.5)) %>%
  mutate(is_top_betweenness = Betweenness >= quantile(Betweenness, 0.5)) %>%
  filter(is_top_degree & is_top_betweenness) %>%
  arrange(Diagnosis, desc(Degree), desc(Betweenness))
write.csv(all_node_stats, "/mnt/data1/mNGS/16s/result_mode_rmbatch/network_all_node_stats.csv", row.names = FALSE)
write.csv(top_10_hubs, "/mnt/data1/mNGS/16s/result_mode_rmbatch/Final_Hub_Nodes_Intersection.csv", row.names = FALSE)

above_list <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/ncm_above_list.rds")
above_df <- enframe(above_list, name = "Diagnosis", value = "Genus") %>%
  unnest(Genus)
final_hubs <- all_node_stats %>%
  group_by(Diagnosis) %>%
  mutate(
    degree_threshold = quantile(Degree, 0.9),
    betweenness_threshold = quantile(Betweenness, 0.9)
  ) %>%
  inner_join(top_10_hubs[, -1], by = c("Diagnosis", "Genus"), suffix = c("", "")) %>%
  replace_na(list(Is_Above = FALSE)) %>%
  select(Diagnosis, Genus, ASV_Seq, Degree, Betweenness, Phylum, Class, Order, Family) %>%
  arrange(Diagnosis, desc(Degree))
write.csv(final_hubs, "/mnt/data1/mNGS/16s/result_mode_rmbatch/Final_Key_Hub_Above_Nodes.csv", row.names = FALSE)
pathway_all <- readRDS("/mnt/data1/mNGS/16s/result_mode_rmbatch/picrust_pathway_enrich.rds")

hub_genera_names <- unique(final_hubs$Genus)
otu_raw <- as.matrix(otu_table(ps_genus))
if (!taxa_are_rows(ps_genus)) {
  otu_raw <- t(otu_raw)
}
otu_matrix <- t(otu_raw)
colnames(otu_matrix) <- taxa.pure[rownames(otu_raw), "Genus"]
hub_otu <- otu_matrix[, colnames(otu_matrix) %in% hub_genera_names]

path_abun_file <- "/mnt/data1/mNGS/16s/result_mode/picrust2_out/pathways_out/path_abun_unstrat.tsv.gz"
path_data <- fread(path_abun_file, data.table = FALSE) %>%
  column_to_rownames("pathway")
path_matrix <- as.matrix(path_data[, colnames(path_data) %in% rownames(hub_otu)]) %>% t()

group_info <- as.character(sample_data(ps_genus)$class)
library(Hmisc)
library(tidyverse)
library(reshape2)
unique_groups <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
all_cor_results <- list()

for (g in unique_groups) {
  target_samples <- rownames(sample_data(ps_genus)[sample_data(ps_genus)$class == g, ])
  common_samples <- intersect(target_samples, intersect(rownames(hub_otu), rownames(path_matrix)))
  if (length(common_samples) < 5) {
    message("Group ", g, " has too few samples, skipping...")
    next
  }
  sub_hub <- hub_otu[common_samples, , drop = FALSE]
  sub_path <- path_matrix[common_samples, , drop = FALSE]
  combined_mat <- cbind(sub_hub, sub_path)
  cor_obj <- rcorr(as.matrix(combined_mat), type = "spearman")
  k <- ncol(sub_hub)
  N <- ncol(combined_mat)
  r_matrix <- cor_obj$r[1:k, (k + 1):N, drop = FALSE]
  p_raw_matrix <- cor_obj$P[1:k, (k + 1):N, drop = FALSE]
  r_df <- melt(r_matrix)
  colnames(r_df) <- c("Genus", "Pathway", "Correlation")
  p_df <- melt(p_raw_matrix)
  colnames(p_df) <- c("Genus", "Pathway", "P_raw")
  group_res <- r_df %>%
    mutate(P_raw = p_df$P_raw, Group = g) %>%
    mutate(p_adj = p.adjust(P_raw, method = "fdr")) %>%
    filter(p_adj < 0.05)
  all_cor_results[[g]] <- group_res
}
final_cor_table <- bind_rows(all_cor_results)
final_cor_table_fil <- final_cor_table %>% filter(abs(Correlation) > 0.8)

library(tidygraph)
library(ggraph)
library(patchwork)
library(tidyverse)
draw_interaction_net_v3 <- function(cor_df, target_group) {
  plot_data <- cor_df %>% filter(Group == target_group)
  if (nrow(plot_data) == 0) {
    return(ggplot() +
      theme_void() +
      labs(title = paste(target_group, "(No significant correlation)")))
  }
  all_nodes <- data.frame(
    name = unique(c(as.character(plot_data$Genus), as.character(plot_data$Pathway)))
  ) %>%
    mutate(node_type = ifelse(name %in% plot_data$Genus, "Hub_Genus", "Pathway"))
  graph <- tbl_graph(nodes = all_nodes, edges = plot_data, directed = FALSE) %>%
    activate(nodes) %>%
    mutate(
      d = centrality_degree(),
      r = rank(-d, ties.method = "first"),
      label_flag = ifelse(r <= 10, TRUE, FALSE)
    )
  set.seed(123)
  p <- ggraph(graph, layout = "fr") +
    geom_edge_link(aes(
      edge_alpha = abs(Correlation),
      edge_width = abs(Correlation),
      color = Correlation > 0
    )) +
    geom_node_point(aes(color = node_type, shape = node_type), size = 3.5) +
    geom_node_text(
      aes(label = ifelse(label_flag, as.character(name), "")),
      repel = TRUE,
      size = 2.8,
      max.overlaps = Inf,
      force = 30, # 再次加大排斥力，确保完全弹开
      point.padding = unit(0.5, "lines"),
      box.padding = unit(0.6, "lines"),
      segment.color = "grey50",
      segment.size = 0.2
    ) +
    scale_edge_color_manual(
      values = c("TRUE" = "#E64B35", "FALSE" = "#3C5488"),
      limits = c("TRUE", "FALSE"), # 锁定正负
      labels = c("Positive", "Negative"),
      name = "Correlation"
    ) +
    scale_edge_width(limits = c(0.8, 1.0), range = c(0.4, 1.0), name = "|R|") +
    scale_edge_alpha(limits = c(0.8, 1.0), range = c(0.4, 1.0), name = "|R|") +
    scale_color_manual(
      values = c("Hub_Genus" = "#00A087", "Pathway" = "#3C5488"),
      limits = c("Hub_Genus", "Pathway"),
      name = "Node Type"
    ) +
    scale_shape_manual(
      values = c("Hub_Genus" = 16, "Pathway" = 16),
      limits = c("Hub_Genus", "Pathway"),
      name = "Node Type"
    ) +
    theme_graph() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12),
      legend.position = "right"
    ) +
    labs(title = target_group)
  return(p)
}

target_groups <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
plot_list <- lapply(target_groups, function(g) {
  draw_interaction_net_v3(final_cor_table_fil, g)
})
combined_net_plot <- wrap_plots(plot_list, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(
    theme = theme(plot.title = element_text(size = 14, hjust = 0.5))
  )

print(combined_net_plot)
ggsave("/mnt/data1/mNGS/16s/result_mode_rmbatch/Interaction_Network_Final.pdf",
  combined_net_plot,
  width = 11, height = 9, device = cairo_pdf
)
unique(final_cor_table_fil$Genus, final_cor_table_fil$Pathway)
saveRDS(final_cor_table, "/mnt/data1/mNGS/16s/result_mode_rmbatch/final_cor_table.rds")
saveRDS(final_cor_table_fil, "/mnt/data1/mNGS/16s/result_mode_rmbatch/final_cor_table_fil.rds")


## 构建 train数据
library(tidyverse)
library(phyloseq)
library(compositions) # 用于处理成分数据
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
saveRDS(train_genus_names, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_names.rds")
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
saveRDS(pair_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_pair_matrix.rds")


otu_rank <- apply(otu_raw, 2, function(x) rank(x, ties.method = "average"))
otu_rank_t <- t(otu_rank) # 转置回：样本为行，特征为列
colnames(otu_rank_t) <- taxa_names(ps_genus_filt)
colnames(otu_rank_t) <- taxa.pure[colnames(otu_rank_t), "Genus"]
saveRDS(otu_rank_t, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_genus_rank_matrix.rds")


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
saveRDS(pair_path_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_pair_matrix.rds")

# pathway_rank <- apply(pathway_matrix, 2, rank) %>% t()
# colnames(pathway_rank) <- paste0("PWY_", colnames(pathway_rank))
# saveRDS(pathway_rank, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_rank_matrix.rds")
#
# genus_cor_feature <- otu_matrix[, unique(final_cor_table_fil$Genus)]
# pathway_cor_feature <- pathway_matrix_t[, unique(final_cor_table_fil$Pathway)]
# common_samples <- intersect(rownames(genus_cor_feature),
#                             rownames(pathway_cor_feature))
# genus_cor_feature <- genus_cor_feature[common_samples, ]
# pathway_cor_feature <- pathway_cor_feature[common_samples, ]
# rank_transform <- function(x) {
#   rank(-x, ties.method = "average") / length(x)
# }
# genus_rank <- t(apply(genus_cor_feature, 1, rank_transform))
# pathway_rank <- t(apply(pathway_cor_feature, 1, rank_transform))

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
saveRDS(pair_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_genus_pair_matrix.rds")


otu_rank <- apply(otu_raw, 2, function(x) rank(x, ties.method = "average"))
otu_rank_t <- t(otu_rank) # 转置回：样本为行，特征为列
colnames(otu_rank_t) <- taxa_names(ps_genus_test)
colnames(otu_rank_t) <- taxa.pure[colnames(otu_rank_t), "Genus"]
saveRDS(otu_rank_t, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_genus_rank_matrix.rds")


path_abun_file <- "/mnt/data1/mNGS/16s/result_mode/picrust2_out/pathways_out/path_abun_unstrat.tsv.gz"
path_data <- fread(path_abun_file, data.table = FALSE) %>%
  column_to_rownames("pathway")
common_samples <- intersect(colnames(path_data), metadata_test$Run)
path_data_sub <- path_data[, common_samples]
pathway_matrix_t <- t(as.matrix(path_data_sub)) # 转置后 [200 samples x N pathways]
pathway_names <- colnames(pathway_matrix_t)
saveRDS(pathway_names, "/mnt/data1/mNGS/16s/result_mode_rmbatch/train_pathway_names.rds")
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
saveRDS(pair_path_matrix, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_pathway_pair_matrix.rds")

pathway_rank <- apply(path_data_sub, 2, rank) %>% t()
colnames(pathway_rank) <- paste0("PWY_", colnames(pathway_rank))
saveRDS(pathway_rank, "/mnt/data1/mNGS/16s/result_mode_rmbatch/test_pathway_rank_matrix.rds")
