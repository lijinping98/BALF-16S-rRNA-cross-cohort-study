library(dada2)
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

# 可视化误差模型，确保黑点在黑线上方分布（SCI 论文常把这个图放附录）
pdf("/mnt/data1/mNGS/16s/result/Error_Profile.pdf", width = 8, height = 7)
plotErrors(errF, nominalQ = TRUE)
dev.off()
existing_files <- file.exists(filtFs)

# 2. 如果有样本被剔除，打印出来看看是哪些
if (any(!existing_files)) {
  cat("以下样本由于过滤后 Reads 为 0，已被移除：\n")
  print(comm_sample[!existing_files])
}

# 3. 重新定义存活的样本路径
filtFs_exists <- filtFs[existing_files]
filtRs_exists <- filtRs[existing_files]
comm_sample_exists <- comm_sample[existing_files] # 410 459
dadaFs <- dada(filtFs_exists, err = errF, multithread = TRUE)
dadaRs <- dada(filtRs_exists, err = errR, multithread = TRUE)

mergers <- mergePairs(dadaFs, filtFs_exists, dadaRs, filtRs_exists, minOverlap = 12, maxMismatch = 1, verbose = TRUE)
seqtab <- makeSequenceTable(mergers)
table(nchar(getSequences(seqtab)))

seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE, verbose = TRUE)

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
    Phenotype %in% c("Community-Acquired Pneumonia", "pneumonia", "ventilator-associated pneumonia") ~ "Acute_Pneumonia",
    Phenotype %in% c("pulmonary aspergillosis") ~ "Special_Pathogen",
    Phenotype %in% c("primary pulmonary tuberculosis", "tuberculosis") ~ "Tuberculosis",
    TRUE ~ "Other" # 防止有漏掉的分类
  )) %>%
  # 转换为因子并指定顺序，Healthy 作为对照组
  mutate(class = factor(class, levels = c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen"))) %>%
  dplyr::select(-c(Shannon, Observed, Chao1))

rownames(seqtab.pure) <- gsub("_F_filt.fastq.gz", "", rownames(seqtab.pure))
ps <- phyloseq(
  otu_table(seqtab.pure, taxa_are_rows = FALSE),
  sample_data(metadata),
  tax_table(taxa.pure)
)
saveRDS(metadata, "/mnt/data1/mNGS/16s/result/sample_info_672_adiv.rds")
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
  mutate(class = factor(class, levels = c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen"))) %>%
  rename(Diagnosis = class)
alpha_div_vl$name <- factor(alpha_div_vl$name, levels = c("Observed", "Chao1", "Shannon", "Simpson"))
library(ggdist)
my_colors <- c(
  "Healthy" = "#4DBBD5",
  "Acute_Pneumonia" = "#E64B35",
  "Tuberculosis" = "#00A087",
  "Special_Pathogen" = "#3C5488"
)
comparisons <- list(
  c("Healthy", "Acute_Pneumonia"),
  c("Healthy", "Special_Pathogen"),
  c("Healthy", "Tuberculosis"),
  c("Acute_Pneumonia", "Special_Pathogen"),
  c("Acute_Pneumonia", "Tuberculosis"),
  c("Special_Pathogen", "Tuberculosis")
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

# 显示图像
print(p)
ggsave("/mnt/data1/mNGS/16s/result/Alpha_Diversity.pdf", p, width = 6, height = 6)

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

# 显示图像
print(p_clean)
ggsave("/mnt/data1/mNGS/16s/result/Alpha_Diversity_clean.pdf", p_clean, width = 6, height = 6)


library(vegan)
library(ggplot2)
library(ggpubr)
library(ggside)

ps.rel <- transform_sample_counts(ps, function(x) x / sum(x))
sample_sums(ps.rel) %>%
  sort() %>%
  head()
ps.rel <- prune_samples(sample_sums(ps.rel) > 0, ps.rel)
ps <- prune_samples(sample_sums(ps) > 0, ps)
message("剔除全零样本后，剩余样本量：", nsamples(ps.rel))
otu_table(ps.rel)[is.na(otu_table(ps.rel))] <- 0
bray_dist <- phyloseq::distance(ps.rel, method = "bray")
pcoa_res <- ordinate(ps.rel, method = "PCoA", distance = "bray")

plot_df <- plot_ordination(ps.rel, pcoa_res, justDF = TRUE)

p_beta <- ggplot(plot_df, aes(x = Axis.1, y = Axis.2, color = class, fill = class)) +
  geom_point(alpha = 0.4, size = 1.5, shape = 16) +
  stat_ellipse(aes(color = class), linetype = 2, linewidth = 0.6) +
  geom_xsidedensity(alpha = 0.5, outline.type = "upper") +
  geom_ysidedensity(alpha = 0.5, outline.type = "upper") +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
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
    title = "Beta Diversity: PCoA (Bray-Curtis)",
    x = paste0("PCoA1 (", round(pcoa_res$values$Relative_eig[1] * 100, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa_res$values$Relative_eig[2] * 100, 1), "%)")
  )
print(p_beta)

# 保存
ggsave("/mnt/data1/mNGS/16s/result/PCoA_Marginal_Density.pdf", p_beta, width = 4, height = 5)

ps_genus <- tax_glom(ps, taxrank = "Genus")
ps_genus_filt <- prune_samples(sample_sums(ps_genus) >= 1000, ps_genus)

ps_genus_filt <- filter_taxa(ps_genus_filt, function(x) sum(x > 0) > (0.05 * nsamples(ps_genus_filt)), TRUE)

ps_g_rel <- transform_sample_counts(ps_genus_filt, function(x) x / sum(x))

otu_g <- as(otu_table(ps_g_rel), "matrix")
otu_g[!is.finite(otu_g)] <- 0
otu_table(ps_g_rel) <- otu_table(otu_g, taxa_are_rows = FALSE)

message("合并后的属数量：", ntaxa(ps_g_rel))
# 计算 Bray-Curtis 距离
dist_g <- vegdist(as.matrix(otu_table(ps_g_rel)), method = "bray")

# 运行 PCoA
pcoa_g <- ordinate(ps_g_rel, method = "PCoA", distance = dist_g)

# 运行统计检验 (这步在论文里必须有)
library(vegan)
metadata_g <- as(sample_data(ps_g_rel), "data.frame")
adonis_g <- adonis2(dist_g ~ class, data = metadata_g)
print(adonis_g)

plot_df_g <- plot_ordination(ps_g_rel, pcoa_g, justDF = TRUE)

library(ggplot2)
library(ggpubr)
library(ggside) # 关键：用于实现边际云雨图风格
library(dplyr)

# 1. 提取 PCoA 绘图数据
plot_df <- plot_ordination(ps_g_rel, pcoa_g, justDF = TRUE) %>%
  rename(Diagnosis = class) # 统一名称以便绘图

# 2. 运行 PERMANOVA 拿到总的 P 值 (Adonis)
adonis_res <- adonis2(dist_g ~ Diagnosis, data = plot_df)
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
ggsave("/mnt/data1/mNGS/16s/result/PCoA_Marginal_Density_genus.pdf", p_beta_raincloud, width = 4, height = 5)

library(spaa)
otu_genus <- t(as(otu_table(ps_genus), "matrix"))
nb <- niche.width(otu_genus, method = "levins") # Levins 生态位宽度
niche_df <- data.frame(Sample = names(nb), value = as.numeric(nb)) %>%
  left_join(metadata, by = c("Sample" = "Run")) %>%
  mutate(name = "Niche Breadth")
compare_means(value ~ class, data = niche_df, method = "wilcox.test")
niche_df$class <- factor(niche_df$class, levels = c("Healthy", "Acute_Pneumonia", "Special_Pathogen", "Tuberculosis"))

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

ggsave("/mnt/data1/mNGS/16s/result/Levins_Niche_Breadth_genus.pdf", p_niche_alt, width = 4, height = 5)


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
write.csv(sample_info_final, "/mnt/data1/mNGS/16s/result/16S_sample_info_with_metrics.csv", row.names = FALSE)
saveRDS(sample_info_final, "/mnt/data1/mNGS/16s/result/16S_sample_info_final.rds")


# Bioinformatics Processing of 16S rRNA Gene Sequencing DataThe 16S rRNA gene sequencing data were processed using the DADA2 pipeline (v1.38.0) within the R environment (v4.5.1). Briefly, raw paired-end reads were quality-filtered and trimmed using the filterAndTrim function, with parameters set as truncLen = c(240, 220), maxEE = c(2, 8), and truncQ = 2. Following error rate learning and dereplication, the core DADA2 algorithm was employed to infer amplicon sequence variants (ASVs). Paired-end sequences were merged with a minimum overlap of 12 bp, and chimeras were removed via the removeBimeraDenovo function (consensus method). Taxonomic assignment was performed using the RDP classifier against the SILVA database (v138.1). Sequences identified as non-bacterial, mitochondria, or chloroplasts were excluded from subsequent analyses.Ecological and Statistical AnalysisThe ASV table and metadata were integrated using the phyloseq (v1.54.2) package. Alpha diversity (including Observed, Chao1, Shannon, and Simpson indices) was calculated using the estimate_richness function. Outliers were identified and removed based on 1.5 times the interquartile range (IQR). Beta diversity was evaluated at the genus level using Bray-Curtis distance and visualized through Principal Coordinate Analysis (PCoA). Community-level differences between clinical groups were statistically assessed using Permutational Multivariate Analysis of Variance (PERMANOVA, 999 permutations) via the vegan (v2.7-3) package. Community niche breadth was calculated based on Levins’ index ($B$) using the spaa (v0.2.5) package.Inter-group comparisons for continuous variables were conducted using the Wilcoxon rank-sum test provided by the ggpubr (v0.6.3) package. All visualizations, including PCoA with marginal density and raincloud-style boxplots, were generated using ggplot2 (v4.0.2), ggdist (v3.3.3), ggside (v0.4.1), and ggsci (v4.2.0) for color palettes. A p-value < 0.05 was considered statistically significant.
# 使用 R (v4.5.1) 环境下的 DADA2 软件包 (v1.38.0) 对原始测序数据进行生物信息学分析。首先，利用 filterAndTrim 函数对双端序列进行过滤与截断，关键参数设置为：truncLen = c(240, 220)，最大预期错误率 maxEE = c(2, 8)，质量截断值 truncQ = 2。在学习误差模型并进行去重复处理后，利用 DADA2 核心算法推断扩增子序列变体 (ASVs)。双端序列按至少 12 bp 的重叠度进行拼接，并使用 removeBimeraDenovo 函数（consensus 方法）剔除嵌合体。物种鉴定基于 SILVA 数据库 (v138.1)。在后续分析中，排除了所有非细菌、线粒体及叶绿体序列。生态学与统计分析利用 phyloseq (v1.54.2) 软件包整合 ASV 表与临床元数据。使用 estimate_richness 函数计算 Alpha 多样性指数（包括 Observed、Chao1、Shannon 和 Simpson 指数），并剔除了超过 1.5 倍四分位距 (IQR) 的离群值。在属水平上基于 Bray-Curtis 距离计算 Beta 多样性，并通过主坐标分析 (PCoA) 进行可视化。使用 vegan (v2.7-3) 软件包进行置换多元方差分析 (PERMANOVA, 999次随机置换)，评估不同组别间群落结构的统计学差异。利用 spaa (v0.2.5) 软件包计算基于 Levins 指数 ($B$) 的生态位宽度。多组间连续变量的差异比较采用 ggpubr (v0.6.3) 包中的 Wilcoxon 秩和检验。所有数据可视化（包括带边际密度的 PCoA 图、云雨图及定制化箱线图）均由 ggplot2 (v4.0.2)、ggdist (v3.3.3)、ggside (v0.4.1) 以及 ggsci (v4.2.0) 软件包完成。P < 0.05 被视为具有统计学显著性。

saveRDS(sample_info_final, "/mnt/data1/mNGS/16s/result/16S_sample_info_final.rds")

saveRDS(ps, "/mnt/data1/mNGS/16s/result/16S_ps_phyloseq.rds")


ps_nethwork <- tax_glom(ps, taxrank = "Genus")
ps_nethwork <- filter_taxa(ps_nethwork, function(x) sum(x > 0) > (0.10 * nsamples(ps_nethwork)), TRUE)

library(phyloseq)
library(tidyverse)
library(SpiecEasi)
target_classes <- c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen")
otu_list <- list()

for (cls in target_classes) {
  tmp_ps <- subset_samples(ps_nethwork, class == cls)
  # 剔除在该组中完全没出现的属（虽然在总集有，但在某一组可能全是0）
  tmp_ps <- prune_taxa(taxa_sums(tmp_ps) > 0, tmp_ps)
  otu_list[[cls]] <- as.matrix(t(otu_table(tmp_ps)))
  message(paste0("组别: ", cls, " | 样本数: ", nrow(otu_list[[cls]]), " | 菌属数: ", ncol(otu_list[[cls]])))
}

library(SpiecEasi)
library(huge)
library(Matrix)
library(pulsar)
library(SpiecEasi)
library(huge)

se_results <- list()

for (cls in names(otu_list)) {
  message("--- 正在处理组别: ", cls, " ---")

  data_to_run <- otu_list[[cls]]

  # 统一筛选前 150 个属，保证各组计算量可控且具有可比性
  if (ncol(data_to_run) > 150) {
    data_to_run <- data_to_run[, order(colMeans(data_to_run), decreasing = TRUE)[1:150]]
  }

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

saveRDS(se_results, "/mnt/data1/mNGS/16s/result/network_models_all_groups.rds")
se_results <- readRDS("/mnt/data1/mNGS/16s/result/network_models_all_groups.rds")
library(tidyverse)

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

write.csv(network_stats, "/mnt/data1/mNGS/16s/result/Network_Final_Stats.csv", row.names = FALSE)

library(tidyverse)
library(ggraph)
library(tidygraph)
library(patchwork)

my_phylum_colors <- c(
  "Acidobacteriota"   = "#E64B35", # 橙红色
  "Actinobacteriota"  = "#4DBBD5", # 天蓝色
  "Bacteroidota"      = "#00A087", # 深绿色
  "Campylobacterota"  = "#3C5488", # 深蓝色
  "Firmicutes"        = "#F39B7F", # 橙粉色
  "Fusobacteriota"    = "#8491B4", # 灰紫色
  "Patescibacteria"   = "#91D1C2", # 浅绿色
  "Proteobacteria"    = "#DC0000", # 正红色
  "Spirochaetota"     = "#7E6148", # 棕色
  "Synergistota"      = "#B09C85", # 浅棕色
  "others"            = "grey50"
)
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

  tg <- as_tbl_graph(ig) %>%
    activate(nodes) %>%
    mutate(
      is_isolate = igraph::degree(ig) == 0,
      degree = igraph::degree(ig)
    )

  return(create_layout(tg, layout = "manual", x = coords[, 1], y = coords[, 2]))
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
group_names <- c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen")
plot_list <- map(group_names, ~ plot_v56_enhanced(ig_list[[.x]], .x)) %>% set_names(group_names)
final_output <- (plot_list[["Healthy"]] + plot_list[["Acute_Pneumonia"]]) /
  (plot_list[["Tuberculosis"]] + plot_list[["Special_Pathogen"]]) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")
ggsave("/mnt/data1/mNGS/16s/result/Network_Expanded_Core_Phylum.pdf",
  final_output,
  width = 10, height = 9, device = cairo_pdf
)


my_class_colors <- c(
  # --- Proteobacteria 红色系 ---
  "Alphaproteobacteria" = "#DC0000", # 继承门水平正红
  "Gammaproteobacteria" = "#BC3C29", # 砖红色
  "Bdellovibrionia"     = "#8B0000", # 深红色

  # --- Actinobacteriota 蓝色系 ---
  "Actinobacteria"      = "#4DBBD5", # 继承门水平天蓝
  "Coriobacteriia"      = "#0072B5", # 宝蓝色

  # --- Firmicutes 橙粉/深蓝系 (根据你图例中的主导色调) ---
  "Bacilli"             = "#3C5488", # 继承门水平深蓝
  "Clostridia"          = "#F39B7F", # 继承门水平橙粉
  "Negativicutes"       = "#E18727", # 亮橙色

  # --- 其他门类 1:1 精准继承 ---
  "Acidobacteriae"      = "#E64B35", # 匹配 Acidobacteriota
  "Bacteroidia"         = "#00A087", # 匹配 Bacteroidota (深绿)
  "Campylobacteria"     = "#8491B4", # 匹配 Campylobacterota (紫灰)
  "Fusobacteriia"       = "#7E6148", # 匹配 Fusobacteriota (棕色)
  "Saccharimonadia"     = "#91D1C2", # 匹配 Patescibacteria (浅绿)
  "Spirochaetia"        = "#B09C85", # 匹配 Spirochaetota (浅棕)
  "Synergistia"         = "#20854E", # 匹配 Synergistota (深绿)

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
    # 1. 绘制边和点
    geom_edge_arc(color = "grey50", width = 0.3, strength = 0.1) +
    geom_node_point(aes(filter = !is_isolate, color = Class, size = degree), alpha = 0.85) +
    geom_node_point(aes(filter = is_isolate, color = Class), size = 0.6) +

    # 2. 在左上角添加文字标注 (annotate)
    # 坐标依据您的 create_exploded_layout 设置，孤立点在 14 的圆周上
    # 所以我们将文字放在 (-16, 16) 左右的位置比较安全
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
group_names <- c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen")
plot_list <- map(group_names, ~ plot_v56_enhanced(ig_list[[.x]], .x)) %>% set_names(group_names)
final_output <- (plot_list[["Healthy"]] + plot_list[["Acute_Pneumonia"]]) /
  (plot_list[["Tuberculosis"]] + plot_list[["Special_Pathogen"]]) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")
ggsave("/mnt/data1/mNGS/16s/result/Network_Expanded_Core_Class.pdf",
  final_output,
  width = 10, height = 9, device = cairo_pdf
)



library(tidyverse)
library(tidytext)

# ==============================================================================
# 1. 核心修正：在提取数据时，通过 taxa.pure 将序列翻译成属名
# ==============================================================================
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
    # 处理属名缺失的情况，避免 label 为空
    mutate(Genus = ifelse(is.na(Genus), paste0("Uncl. ", Family), Genus)) %>%
    mutate(Genus = ifelse(is.na(Genus), "Unclassified", Genus))

  # 筛选度最高的前 5 个属
  top5 <- node_info %>%
    arrange(desc(Degree)) %>%
    head(5)

  all_group_hubs <- rbind(all_group_hubs, top5)
}

all_group_hubs$Diagnosis <- factor(all_group_hubs$Diagnosis, levels = c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen"))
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

# 保存
ggsave("/mnt/data1/mNGS/16s/result/Hub_Genera_Clean_Labels_Phylum.pdf", p_hub_clean, width = 8, height = 6)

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

# 保存
ggsave("/mnt/data1/mNGS/16s/result/Hub_Genera_Clean_Labels_class.pdf", p_hub_clean, width = 8, height = 6)



final_samples <- sample_names(ps_nethwork)

final_metadata <- sample_info_final %>%
  filter(Run %in% final_samples) %>%
  mutate(class = factor(class, levels = c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen")))

# ==============================================================================
# 2. 提取并转换最终丰度表 (Genus Level Relative Abundance)
# ==============================================================================
# 将丰度转换为相对丰度 (%)
ps_final_rel <- transform_sample_counts(ps_nethwork, function(x) 100 * x / sum(x))

# 提取 OTU 表，并确保行名是样本 ID，列名是属名
final_otu_table <- as.data.frame(t(otu_table(ps_final_rel)))
if (taxa_are_rows(ps_final_rel)) {
  # 如果 taxa 是行，则直接转置
} else {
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


write.csv(final_metadata, "/mnt/data1/mNGS/16s/result/Final_Sample_Metadata_with_Metrics.csv", row.names = FALSE)
write.csv(final_otu_table, "/mnt/data1/mNGS/16s/result/Final_Genus_Relative_Abundance.csv")
write.csv(final_taxonomy, "/mnt/data1/mNGS/16s/result/Final_Taxonomy_Table.csv")

save(ps_nethwork, final_metadata, final_otu_table, file = "/mnt/data1/mNGS/16s/result/Final_Analysis_Ready_Data.RData")

message("--- 数据导出完成！---")
message("最终样本数: ", nrow(final_metadata)) # 667
message("最终属数量: ", ncol(final_otu_table)) # 102


# lefse 无结果

# library(lefser)
# library(SummarizedExperiment)
# library(tidyverse)
# ps_lefse <- ps_nethwork
#
#
# sample_info_final <- read.csv("/mnt/data1/mNGS/16s/result/Final_Sample_Metadata_with_Metrics.csv")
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
#
#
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
# write.csv(final_lefse_table, "/mnt/data1/mNGS/16s/result/LEfSe_One_vs_All_Results.csv", row.names = FALSE)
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
# ggsave("/mnt/data1/mNGS/16s/result/LEfSe_Top_Specific_Markers.pdf", p_top_markers, width = 10, height = 8)

library(ComplexHeatmap)
library(circlize)
library(tidyverse)

# 1. 规范化 Metadata
# ------------------------------------------------------------------------------
metadata_df <- read.csv("/mnt/data1/mNGS/16s/result/Final_Sample_Metadata_with_Metrics.csv", stringsAsFactors = FALSE)
metadata_df$SampleID <- as.character(metadata_df[[1]])
rownames(metadata_df) <- metadata_df$SampleID

# 2. 提取矩阵与名字 (使用最稳健的映射方式)
# ------------------------------------------------------------------------------
ps_genus <- tax_glom(ps_nethwork, taxrank = "Genus")
# 获取属名对照表
tax_map <- as.data.frame(as(tax_table(ps_genus), "matrix")) %>%
  rownames_to_column("ASV_ID")

ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))
otu_mat <- as(otu_table(ps_rel), "matrix")
if (!taxa_are_rows(ps_rel)) {
  otu_mat <- t(otu_mat)
}

# 3. 对齐样本
# ------------------------------------------------------------------------------
common_samples <- intersect(colnames(otu_mat), rownames(metadata_df))
otu_final_mat <- otu_mat[, common_samples]

meta_final_df <- metadata_df[common_samples, ]

# 定义你期望的顺序
target_order <- c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen")

# 将 class 转换为 Factor，并指定 levels
meta_final_df$class <- factor(meta_final_df$class, levels = target_order)

# 【关键点】：为了确保热图内的列不仅按组分块，组内也按这个顺序排列
# 我们根据 class 的 level 对矩阵和 metadata 进行重新物理排序
reorder_idx <- order(meta_final_df$class)
otu_scaled <- otu_scaled[, reorder_idx]
meta_final_df <- meta_final_df[reorder_idx, ]


# 4. 选取 Top 50 并标准化
# ------------------------------------------------------------------------------
row_means <- rowMeans(otu_final_mat)
top50_idx <- order(row_means, decreasing = TRUE)[1:min(50, nrow(otu_final_mat))]
otu_top50 <- otu_final_mat[top50_idx, ]

# 标准化
otu_scaled <- t(apply(otu_top50, 1, scale))
colnames(otu_scaled) <- colnames(otu_top50)
otu_scaled[is.na(otu_scaled)] <- 0

# 【核心修复】：用 match 逻辑安全映射属名，绝不下标出界
current_asv_ids <- rownames(otu_scaled)
matched_genus <- tax_map$Genus[match(current_asv_ids, tax_map$ASV_ID)]
# 如果没找到名字就保留 ID
rownames(otu_scaled) <- ifelse(is.na(matched_genus), current_asv_ids, matched_genus)

# 盖帽
otu_scaled[otu_scaled > 3] <- 3
otu_scaled[otu_scaled < -3] <- -3

col_fun <- colorRamp2(c(-3, 0, 3), c("#313695", "white", "#a50026"))

pdf("/mnt/data1/mNGS/16s/result/Heatmap_Final_ULTIMATE.pdf", width = 10, height = 8.5)

ht <- Heatmap(otu_scaled,
  name = "Z-score",
  col = col_fun,
  column_title_rot = 45,
  top_annotation = columnAnnotation(
    Group = meta_final_df$class,
    Shannon = anno_barplot(meta_final_df$Shannon, height = unit(1, "cm")),
    col = list(Group = my_colors)
  ),
  column_split = meta_final_df$class,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  clustering_distance_rows = "euclidean",
  show_column_names = FALSE,
  row_names_gp = gpar(fontface = "italic", fontsize = 8),
  border = TRUE
)

draw(ht, padding = unit(c(10, 10, 20, 10), "mm")) # 增加顶部边距确保 Annotation 出现

dev.off()



library(ComplexHeatmap)
library(circlize)
library(tidyverse)

# 1. 规范化 Metadata
# ------------------------------------------------------------------------------
metadata_df <- read.csv("/mnt/data1/mNGS/16s/result/Final_Sample_Metadata_with_Metrics.csv", stringsAsFactors = FALSE)
metadata_df$SampleID <- as.character(metadata_df[[1]])
rownames(metadata_df) <- metadata_df$SampleID

# 2. 提取矩阵与名字
# ------------------------------------------------------------------------------
ps_genus <- tax_glom(ps_nethwork, taxrank = "Genus")
tax_map <- as.data.frame(as(tax_table(ps_genus), "matrix")) %>%
  rownames_to_column("ASV_ID")

ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))
otu_mat <- as(otu_table(ps_rel), "matrix")
if (!taxa_are_rows(ps_rel)) {
  otu_mat <- t(otu_mat)
}

# 3. 对齐样本 并 剔除全零样本
# ------------------------------------------------------------------------------
common_samples <- intersect(colnames(otu_mat), rownames(metadata_df))
otu_tmp <- otu_mat[, common_samples]

# --- 新增：剔除在 Top 50 属中总丰度为 0 的样本 ---
# 先预选 Top 50 属的 ID (按全样本平均丰度排序)
row_means_pre <- rowMeans(otu_tmp)
top50_idx_pre <- order(row_means_pre, decreasing = TRUE)[1:min(50, nrow(otu_tmp))]

# 计算这 50 个属在每个样本里的总和
sample_top50_sum <- colSums(otu_tmp[top50_idx_pre, ])

# 只保留总和 > 0 的样本
valid_samples <- na.omit(names(sample_top50_sum[sample_top50_sum > 0]))

# 最终确定的矩阵和 Metadata
otu_final_mat <- otu_tmp[, valid_samples]
meta_final_df <- metadata_df[valid_samples, ]

target_order <- c("Healthy", "Acute_Pneumonia", "Tuberculosis", "Special_Pathogen")

# 将 class 转换为 Factor，并指定 levels
meta_final_df$class <- factor(meta_final_df$class, levels = target_order)

# 【关键点】：为了确保热图内的列不仅按组分块，组内也按这个顺序排列
# 我们根据 class 的 level 对矩阵和 metadata 进行重新物理排序
reorder_idx <- order(meta_final_df$class)
otu_scaled <- otu_scaled[, reorder_idx]
meta_final_df <- meta_final_df[reorder_idx, ]

message("原始匹配样本数: ", length(common_samples), " | 剔除零丰度后样本数: ", length(valid_samples))

# 4. 提取最终 Top 50 并标准化
# ------------------------------------------------------------------------------
row_means <- rowMeans(otu_final_mat)
top50_idx <- order(row_means, decreasing = TRUE)[1:min(50, nrow(otu_final_mat))]
otu_top50 <- otu_final_mat[top50_idx, ]

# 标准化 (scale 是对列进行的，所以要转置)
otu_scaled <- t(apply(otu_top50, 1, scale))
colnames(otu_scaled) <- colnames(otu_top50)

# 映射名字
current_asv_ids <- rownames(otu_scaled)
matched_genus <- tax_map$Genus[match(current_asv_ids, tax_map$ASV_ID)]
rownames(otu_scaled) <- ifelse(is.na(matched_genus), current_asv_ids, matched_genus)

# 盖帽
otu_scaled[otu_scaled > 3] <- 3
otu_scaled[otu_scaled < -3] <- -3

col_fun <- colorRamp2(c(-3, 0, 3), c("#313695", "white", "#a50026"))

pdf("/mnt/data1/mNGS/16s/result/Heatmap_Final_ULTIMATE_NoZero.pdf", width = 10, height = 8.5)

ht <- Heatmap(otu_scaled,
  name = "Z-score",
  col = col_fun,
  column_title_rot = 45,
  top_annotation = columnAnnotation(
    Group = meta_final_df$class,
    Shannon = anno_barplot(meta_final_df$Shannon, height = unit(1, "cm")),
    #                Simpson = anno_barplot(meta_final_df$Simpson, height = unit(1, "cm")),
    #                log2_Chao1 = anno_barplot(log2(meta_final_df$Chao1), height = unit(1, "cm")),
    col = list(Group = my_colors)
  ),
  column_split = meta_final_df$class,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  clustering_distance_rows = "euclidean",
  show_column_names = FALSE,
  row_names_gp = gpar(fontface = "italic", fontsize = 8),
  border = TRUE
)

draw(ht, padding = unit(c(10, 10, 20, 10), "mm"))

dev.off()
