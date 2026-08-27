# 08_ecological_assembly.R
ps <- readRDS(file.path(data_dir, "16S_ps_phyloseq_train.rds"))
library(phyloseq)
library(tidyverse)
library(minpack.lm)
library(binom)
message("--- Aggregating to genus level and rarefying to even depth ---")
ps_genus <- tax_glom(ps, taxrank = "Genus")
ps_genus <- prune_taxa(taxa_sums(ps_genus) > 0, ps_genus)
ps_genus <- prune_samples(sample_sums(ps_genus) > 1000, ps_genus)

set.seed(123)
ps_rarefied <- rarefy_even_depth(ps_genus,
  sample.size = min(sample_sums(ps_genus)),
  rngseed = 123, replace = FALSE, trimOTUs = TRUE
)
saveRDS(ps_rarefied, file = file.path(out_dir, "ps_rarefied.rds"))
ps_rarefied <- readRDS(file.path(out_dir, "ps_rarefied.rds"))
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
write.table(ncm_all_stats, file = file.path(out_dir, "ncm_all_stat.txt"))
print(ncm_all_stats)
library(ggplot2)
target_levels <- c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
ncm_all_data$Group <- factor(ncm_all_data$Group, levels = target_levels)
ncm_all_stats$Group <- factor(ncm_all_stats$Group, levels = target_levels)

p_ncm <- ggplot(ncm_all_data, aes(x = log10(p), y = freq)) +
  geom_point(aes(color = type), size = 1.2, alpha = 0.5) + # slightly larger points; genus level has few points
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
    strip.text = element_text(face = "bold"), # bold strip titles
    legend.position = "bottom",
    strip.background = element_rect(fill = "white")
  ) +
  labs(
    x = expression(log[10]("Mean Relative Abundance")),
    y = "Occurrence Frequency",
    color = "Partition Type"
  )

print(p_ncm)
ggsave(file.path(out_dir, "NCM_final_plot.pdf"), p_ncm, width = 7, height = 6, device = cairo_pdf)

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
ggsave(p_above_venn / p_below_venn, file = file.path(out_dir, "ncm_above_below_venn.pdf"), width = 4, height = 9)
saveRDS(above_list, file.path(out_dir, "ncm_above_list.rds"))
saveRDS(below_list, file.path(out_dir, "ncm_below_list.rds"))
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
  file.path(out_dir, "NCM_above_below_genus.xlsx"),
  overwrite = TRUE
)
setdiff(setdiff(intersect(above_list$Healthy, above_list$Tuberculosis), above_list$Pneumonia), above_list$Fungal)


# Network node - pathway correlation analysis
ig_list <- readRDS(file.path(out_dir, "network_four_group.rds"))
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
write.csv(all_node_stats, file.path(out_dir, "network_all_node_stats.csv"), row.names = FALSE)
write.csv(top_10_hubs, file.path(out_dir, "Final_Hub_Nodes_Intersection.csv"), row.names = FALSE)

above_list <- readRDS(file.path(out_dir, "ncm_above_list.rds"))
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
write.csv(final_hubs, file.path(out_dir, "Final_Key_Hub_Above_Nodes.csv"), row.names = FALSE)
pathway_all <- readRDS(file.path(out_dir, "picrust_pathway_enrich.rds"))

hub_genera_names <- unique(final_hubs$Genus)
otu_raw <- as.matrix(otu_table(ps_genus))
if (!taxa_are_rows(ps_genus)) {
  otu_raw <- t(otu_raw)
}
otu_matrix <- t(otu_raw)
colnames(otu_matrix) <- taxa.pure[rownames(otu_raw), "Genus"]
hub_otu <- otu_matrix[, colnames(otu_matrix) %in% hub_genera_names]

path_abun_file <- picrust_path_abun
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
      force = 30, # increase repulsion further so nodes spring fully apart
      point.padding = unit(0.5, "lines"),
      box.padding = unit(0.6, "lines"),
      segment.color = "grey50",
      segment.size = 0.2
    ) +
    scale_edge_color_manual(
      values = c("TRUE" = "#E64B35", "FALSE" = "#3C5488"),
      limits = c("TRUE", "FALSE"), # lock the positive/negative order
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
ggsave(file.path(out_dir, "Interaction_Network_Final.pdf"),
  combined_net_plot,
  width = 11, height = 9, device = cairo_pdf
)
unique(final_cor_table_fil$Genus, final_cor_table_fil$Pathway)
saveRDS(final_cor_table, file.path(out_dir, "final_cor_table.rds"))
saveRDS(final_cor_table_fil, file.path(out_dir, "final_cor_table_fil.rds"))
