# 07_functional_pathway.R
seqtab.pure <- readRDS(file.path(data_dir, "seqtab_final.rds"))
metadata <- readRDS(file.path(data_dir, "sample_info_672_adiv.rds"))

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
writeXStringSet(asv_fasta, file.path(out_dir, "asvs.fna"))

otu_export <- t(seqtab.pure)
rownames(otu_export) <- asv_headers
write.table(otu_export, file.path(out_dir, "asv_table.tsv"),
  sep = "\t", row.names = TRUE, quote = FALSE, col.names = NA
)

# run picrust2 on linux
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

path_abun_file <- picrust_path_abun
path_data <- fread(path_abun_file, data.table = FALSE) %>%
  column_to_rownames("pathway")


common_samples <- intersect(colnames(path_data), metadata$Run)
path_data_sub <- path_data[, common_samples]
metadata_sub <- metadata %>%
  filter(Run %in% common_samples) %>%
  arrange(match(Run, common_samples))

path_desc_url <- picrust_metacyc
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
  levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis") # first group serves as the reference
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
  filter(reject == TRUE) %>% # keep significant differences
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
saveRDS(res_all, file.path(out_dir, "picrust_pathway_enrich.rds"))
res_all <- readRDS(file.path(out_dir, "picrust_pathway_enrich.rds"))
split_list <- split(res_all, res_all$Group)
library(openxlsx)
wb <- createWorkbook()
for (nm in names(split_list)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, split_list[[nm]])
}
saveWorkbook(wb, file.path(out_dir, "pathway_by_group.xlsx"), overwrite = TRUE)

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
ggsave(file.path(out_dir, "picrust2_cFunctional_Pathway_Bubble.pdf"),
  p_final,
  width = 9, height = 10
)

library(UpSetR)

upset_list <- list(
  Fungal = res_fungal$pathway,
  Pneumonia = res_pneumonia$pathway,
  Tuberculosis = res_Tuberculosis$pathway
)
aaa <- res_fungal[res_fungal$pathway %in% setdiff(intersect(res_fungal$pathway, res_pneumonia$pathway), res_Tuberculosis$pathway), ]

pdf(file.path(out_dir, "picrust_pathway_upset.pdf"), width = 5.5, height = 4)
upset(fromList(upset_list),
  order.by = "freq",
  main.bar.color = "#3C5488",
  sets.bar.color = "#E64B35",
  matrix.color = "#3C5488",
  text.scale = 1.5
)
dev.off()
