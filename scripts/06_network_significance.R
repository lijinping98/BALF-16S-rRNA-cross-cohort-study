# 06_network_significance.R
ig_list <- readRDS(file.path(data_dir, "network_four_group.rds"))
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
  file.path(out_dir, "Network_Permutation_Pvalues.csv"),
  row.names = FALSE
)

ggsave(file.path(out_dir, "Network_Permutation_p_density.pdf"), p_density_sci, width = 5, height = 4)
ggsave(file.path(out_dir, "Network_Permutation_p_transitivity.pdf"), p_transitivity_sci, width = 5, height = 4)

final_comparison_table <- read.csv(file.path(out_dir, "Network_Permutation_Pvalues.csv"))

save(perm_df, real_stats, final_comparison_table,
  file = file.path(out_dir, "Network_Significance_Full_Results.RData")
)

load(file.path(out_dir, "Network_Significance_Full_Results.RData"))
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
ggsave(file.path(out_dir, "Network_Permutation_p_density_twoside.pdf"), p_density_sci, width = 5, height = 4)
ggsave(file.path(out_dir, "Network_Permutation_p_transitivity_twoside.pdf"), p_transitivity_sci, width = 5, height = 4)

save(perm_df, real_stats, final_comparison_table,
  file = file.path(out_dir, "Network_Significance_Full_Results_TwoSided.RData")
)

# Robustness / stability analysis
# --- Define the robustness simulation function ---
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
ggsave(file.path(out_dir, "network_robustness_plot.pdf"), final_robustness_plot, width = 6, height = 4)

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

  # 3. Compute Pi
  pi_res <- sapply(nodes, function(x) {
    k_total <- ki[x]
    if (is.na(k_total) || k_total == 0) {
      return(0)
    }

    # Accurately count each node's connections to every module
    neighs <- neighbors(ig, x)$name
    if (length(neighs) == 0) {
      return(0)
    }

    neighbor_mods <- membership[neighs]
    # Compute distribution
    mod_counts <- table(factor(neighbor_mods, levels = unique(membership)))
    res <- 1 - sum((as.numeric(mod_counts) / k_total)^2)
    return(ifelse(is.na(res), 0, res))
  })

  # Return results with initial classification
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

print("Keystone taxa per group (classic thresholds 2.5 / 0.62):")
print(table(zipi_results_final$Group, zipi_results_final$Role))

zipi_results_final$Group <- factor(zipi_results_final$Group,
  levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis")
)

label_df <- zipi_results_final %>%
  filter(Role != "Peripherals") %>%
  group_by(Group, Role) %>%
  slice_max(order_by = Zi, n = 3, with_ties = FALSE) %>% # prioritize labeling the highest Zi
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

# Save
ggsave(file.path(out_dir, "Network_ZiPi_2.5_0.62_Optimized.pdf"),
  p_zipi_new,
  width = 8, height = 7, device = cairo_pdf
)
