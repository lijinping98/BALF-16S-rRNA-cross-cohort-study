# ============================================================================
# 05_cooccurrence_network.R  |  SpiecEasi co-occurrence networks, topology, hub genera and final tables
taxa.pure <- readRDS(file.path(data_dir, "taxa_final.rds"))
sample_info_final <- readRDS(file.path(data_dir, "16S_sample_info_final_train.rds"))
ps <- readRDS(file.path(out_dir, "16S_ps_phyloseq_train.rds"))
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
  message(paste0("Group: ", cls, " | samples: ", nrow(otu_list[[cls]]), " | genera: ", ncol(otu_list[[cls]])))
}

library(SpiecEasi)
library(huge)
library(Matrix)
library(pulsar)

se_results <- list()

for (cls in names(otu_list)) {
  message("--- Processing group: ", cls, " ---")

  data_to_run <- otu_list[[cls]]
  se_results[[cls]] <- tryCatch(
    {
      spiec.easi(data_to_run,
        method = "glasso", # glasso is fairly robust
        lambda.min.ratio = 1e-2,
        nlambda = 20,
        pulsar.params = list(rep.num = 50, ncores = 1, seed = 123)
      )
    },
    error = function(e) {
      message("Error in group ", cls, ": ", e$message)
      return(NULL)
    }
  )
}

saveRDS(se_results, file.path(out_dir, "network_models_all_groups.rds"))
se_results <- readRDS(file.path(out_dir, "network_models_all_groups.rds"))
library(tidyverse)
library(SpiecEasi)
library(igraph)
ig_list <- list()

for (cls in names(se_results)) {
  message("--- Building network graph object: ", cls, " ---")
  ig <- adj2igraph(getRefit(se_results[[cls]]),
    vertex.attr = list(name = colnames(se_results[[cls]]$est$data))
  )
  curr_v_names <- igraph::V(ig)$name
  tax_df <- as.data.frame(taxa.pure)
  igraph::V(ig)$Phylum <- tax_df[curr_v_names, "Phylum"]
  igraph::V(ig)$Class <- tax_df[curr_v_names, "Class"]
  ig_list[[cls]] <- ig

  message(cls, " matched successfully! Actual nodes: ", igraph::vcount(ig), ", edges: ", igraph::ecount(ig))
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
    Transitivity = igraph::transitivity(ig, type = "global") # clustering coefficient
  )
  network_stats <- rbind(network_stats, stats)
}


write.csv(network_stats, file.path(out_dir, "Network_Final_Stats.csv"), row.names = FALSE)

network_stats <- read_csv(file.path(out_dir, "Network_Final_Stats.csv"))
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
  values.radar = c("0%", "50%", "100% (Healthy)"), # tick labels match perfectly
  grid.min = 0, grid.mid = 0.5, grid.max = 1,
  group.colours = my_colors, # red corresponds to Healthy
  background.circle.colour = "white",
  gridline.max.colour = "grey50", # darken the outermost reference gridline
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
ggsave(file.path(out_dir, "network_compare_node.pdf"), p, width = 5, height = 6)


library(tidyverse)
library(ggraph)
library(tidygraph)
library(patchwork)
my_class_colors <- c(
  # --- Proteobacteria red family ---
  "Alphaproteobacteria" = "#DC0000", # inherit phylum-level pure red
  "Gammaproteobacteria" = "#BC3C29", # brick red
  "Bdellovibrionia"     = "#8B0000", # dark red

  # --- Actinobacteriota blue family ---
  "Actinobacteria"      = "#4DBBD5", # inherit phylum-level sky blue
  "Coriobacteriia"      = "#0072B5", # royal blue
  "Acidimicrobiia"      = "#79AF97", # gray-green (rare class within Actinobacteriota)

  # --- Firmicutes orange-pink / deep-blue family ---
  "Bacilli"             = "#3C5488", # inherit phylum-level deep blue
  "Clostridia"          = "#F39B7F", # inherit phylum-level orange-pink
  "Negativicutes"       = "#E18727", # bright orange

  # --- Chloroflexi yellow family (newly added) ---
  "Chloroflexia"        = "#E1D739", # inherit phylum-level olive yellow
  "Ktedonobacteria"     = "#C7B100", # deep golden yellow

  # --- Remaining phyla: 1:1 inherit or add new ---
  "Acidobacteriae"      = "#E64B35", # match Acidobacteriota
  "Bacteroidia"         = "#00A087", # match Bacteroidota (deep green)
  "Campylobacteria"     = "#8491B4", # match Campylobacterota (purple-gray)
  "Fusobacteriia"       = "#7E6148", # match Fusobacteriota (brown)
  "Saccharimonadia"     = "#91D1C2", # match Patescibacteria (light green)
  "Spirochaetia"        = "#B09C85", # match Spirochaetota (light brown)
  "Synergistia"         = "#20854E", # match Synergistota (deep green)
  "Verrucomicrobiiae"   = "#6A3D9A", # match Verrucomicrobiota (purple)
  "Deinococci"          = "#7876B1", # match Deinococcota (ghost blue)
  "Chthonomonadetes"    = "#BCBD22", # match Armatimonadota (yellow-green)

  "others"              = "grey50"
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
    # Pass the precomputed global maximum into the plotting call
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

ggsave(file.path(out_dir, "Network_Expanded_Core_Class_new.pdf"), final_output,
  width = 17, height = 14.5, device = cairo_pdf
)


library(ggplot2)
library(ggraph)
library(patchwork)


plot_list_clean <- list()

for (gn in group_names) {
  if (!is.null(ig_list[[gn]])) {
    current_graph <- ig_list[[gn]]
    p <- plot_v56_enhanced(current_graph, gn, global_max = global_max_degree)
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

ggsave(
  filename = file.path(out_dir, "Network_Expanded_Core_Class_new.pdf"),
  plot = final_output_fixed,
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


write.csv(final_metadata, file.path(out_dir, "Final_Sample_Metadata_with_Metrics.csv"), row.names = FALSE)
write.csv(final_otu_table, file.path(out_dir, "Final_Genus_Relative_Abundance.csv"))
write.csv(final_taxonomy, file.path(out_dir, "Final_Taxonomy_Table.csv"))
saveRDS(ig_list, file.path(out_dir, "network_four_group.rds"))
save(ps_nethwork, final_metadata, final_otu_table, file = file.path(out_dir, "Final_Analysis_Ready_Data.RData"))
