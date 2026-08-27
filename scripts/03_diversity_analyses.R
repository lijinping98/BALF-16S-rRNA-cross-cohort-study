# 03_diversity_analyses.R
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
metadata <- readRDS(file.path(data_dir, "sample_info_672_adiv.rds"))
ps <- readRDS(file.path(data_dir, "16S_ps_phyloseq_train.rds"))
library(ggpubr)
library(picante)
ps_filtered_samples <- prune_samples(sample_sums(ps) >= 1000, ps)
ps_filtered_samples <- prune_taxa(taxa_sums(ps_filtered_samples) > 0, ps_filtered_samples)
cat("Samples after filtering:", nsamples(ps_filtered_samples), "\n")
cat("Current minimum sequencing depth:", min(sample_sums(ps_filtered_samples)), "\n")
set.seed(123) # set the random seed for reproducibility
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
  ) %>%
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
  stat_compare_means(
    comparisons = comparisons, method = "wilcox.test", label = "p.signif",
    hide.ns = TRUE, bracket.size = 0.2, vjust = 0.4,
    tip.length = 0.02, step.increase = 0.1
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  theme_bw(base_size = 14) +
  theme(
    axis.text = element_text(colour = "black", size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 12),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = "white")
  ) +
  labs(title = "Alpha Diversity Comparison", x = "", y = "Index Value")

print(p)
ggsave(file.path(out_dir, "Alpha_Diversity_rare.pdf"), p, width = 6, height = 6)
saveRDS(ps_rarefied_a, file = file.path(out_dir, "ps_rarefied_a.rds"))
saveRDS(ps_genus_a, file = file.path(out_dir, "ps_genus_a.rds"))
library(vegan)
library(ggplot2)
library(ggpubr)
library(ggside)
library(magrittr)
library(sva)
library(limma)
library(phyloseq)
ps_genus <- tax_glom(ps, taxrank = "Genus")
ps_genus_filt <- prune_samples(sample_sums(ps_genus) >= 1000, ps_genus)
ps_genus_filt <- filter_taxa(ps_genus_filt, function(x) sum(x > 0) > (0.005 * nsamples(ps_genus_filt)), TRUE)
message("Running limma batch correction...")
otu_raw <- as.matrix(otu_table(ps_genus_filt))
if (!taxa_are_rows(ps_genus_filt)) {
  otu_raw <- t(otu_raw)
}
otu_log <- log2(otu_raw + 1)
batch_vec <- factor(sample_data(ps_genus_filt)$BioProject)
group_vec <- factor(sample_data(ps_genus_filt)$class) # the class variable
design <- model.matrix(~group_vec) # keep between-group differences
otu_cleaned_log <- removeBatchEffect(otu_log, batch = batch_vec, design = design)
otu_final <- 2^otu_cleaned_log - 1
otu_final[otu_final < 0] <- 0
ps_adj <- ps_genus_filt
otu_table(ps_adj) <- otu_table(otu_final, taxa_are_rows = TRUE)
ps_g_rel <- transform_sample_counts(ps_adj, function(x) x / sum(x))
otu_g <- as(otu_table(ps_g_rel), "matrix")
otu_g[!is.finite(otu_g)] <- 0
otu_table(ps_g_rel) <- otu_table(otu_g, taxa_are_rows = T)

message("Number of genera after merging: ", ntaxa(ps_g_rel)) # 229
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

message("Number of samples in the distance matrix: ", nrow(as.matrix(dist_g))) # 400
message("Number of metadata samples: ", nrow(metadata_g))

# If sample sizes are aligned, run adonis2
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
library(ggside) # KEY: for marginal raincloud-style plots
library(dplyr)

# 1. Extract PCoA plotting data
plot_df <- plot_ordination(ps_g_rel, pcoa_g, justDF = TRUE) %>%
  rename(Diagnosis = class) # unify the name for plotting

# 2. Run PERMANOVA to obtain the overall P value (adonis)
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
ggsave(file.path(out_dir, "PCoA_Marginal_Density_genus.pdf"), p_beta_raincloud, width = 4, height = 5)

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

ggsave(file.path(out_dir, "permetation_test_b_diversity.pdf"), p_perm, width = 3, height = 2.5)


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
group_vec <- factor(sample_data(ps_genus_filt)$class) # the class variable
design <- model.matrix(~group_vec) # keep between-group differences
otu_cleaned_log <- removeBatchEffect(otu_log, batch = batch_vec, design = design)
env <- env[colnames(otu_cleaned_log), ]

otu_raw_t <- t(otu_log) # before correction
otu_cor_t <- t(otu_cleaned_log) # after correction
env <- as(sample_data(ps_genus_filt), "data.frame")

rda_raw_pure <- rda(otu_raw_t ~ BioProject + Condition(class), data = env)
r2_raw_pure <- RsquareAdj(rda_raw_pure)$r.squared

rda_cor_pure <- rda(otu_cor_t ~ BioProject + Condition(class), data = env)
r2_cor_pure <- RsquareAdj(rda_cor_pure)$r.squared

message("Before correction, pure batch effect explained (disease removed): ", round(r2_raw_pure * 100, 2), "%")
message("After correction, pure batch effect explained (disease removed): ", round(r2_cor_pure * 100, 2), "%")


vpa_res <- varpart(otu_cor_t, ~class, ~BioProject, data = env)
pdf(file.path(out_dir, "VPA_Visualization.pdf"), width = 8, height = 7)
plot(vpa_res,
  Xnames = c("Diagnosis", "BioProject"),
  bg = c("#4DBBD5", "#E64B35"),
  alpha = 80,
  digits = 4,
  cex = 1.2
) # font size
title(main = "Variance Partitioning of Microbiome Composition")
dev.off()

## Niche breadth comparison
library(spaa)
otu_genus <- t(as(otu_table(ps_genus), "matrix"))
nb <- niche.width(otu_genus, method = "levins") # Levins niche breadth
niche_df <- data.frame(Sample = names(nb), value = as.numeric(nb)) %>%
  left_join(metadata, by = c("Sample" = "Run")) %>%
  mutate(name = "Niche Breadth")

set.seed(123)
min_threshold <- 1000
ps_filtered <- prune_samples(sample_sums(ps_genus) >= min_threshold, ps_genus)
rarefy_depth <- min(sample_sums(ps_filtered))
message("Final rarefaction depth: ", rarefy_depth)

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

ggsave(file.path(out_dir, "Levins_Niche_Breadth_genus.pdf"), p_niche_alt, width = 3.5, height = 4)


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
  rownames_to_column("Run_ID") %>% # keep a backup of the rownames
  left_join(alpha_final, by = c("Run" = "Run")) %>%
  left_join(pcoa_coords, by = c("Run" = "Run")) %>%
  left_join(niche_width_final, by = c("Run" = "Run"))


# 6. Save results
write.csv(sample_info_final, file.path(out_dir, "16S_sample_info_with_metrics_train.csv"), row.names = FALSE)
saveRDS(sample_info_final, file.path(out_dir, "16S_sample_info_final_train.rds"))
saveRDS(sample_info_final, file.path(out_dir, "16S_sample_info_final_train.rds"))
saveRDS(ps, file.path(out_dir, "16S_ps_phyloseq_train.rds"))
