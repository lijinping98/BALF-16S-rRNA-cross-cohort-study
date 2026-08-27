# 04_composition_heatmap.R
library(ComplexHeatmap)
library(circlize)
library(tidyverse)
library(infotheo)
metadata <- readRDS(file.path(out_dir, "16S_sample_info_final_train.rds"))
rownames(metadata) <- metadata$Run_ID
ps <- readRDS(file.path(out_dir, "16S_ps_phyloseq_train.rds"))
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
pdf(file.path(out_dir, "Heatmap_Entropy_Top50_Cleaned.pdf"), width = 9, height = 7)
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

# Intergroup microbial composition (stack bar / top genus)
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
  summarise(Mean_Abund = sum(Abundance, na.rm = TRUE), .groups = "drop") %>% # use sum aggregation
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
ggsave(file.path(out_dir, "stack_bar_top10.pdf"), p_composition, width = 4.5, height = 3.5)
