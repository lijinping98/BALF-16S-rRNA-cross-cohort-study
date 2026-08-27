# 02_metadata_and_split.R
seqtab.pure <- readRDS(file.path(data_dir, "seqtab_final.rds"))
taxa.pure <- readRDS(file.path(data_dir, "taxa_final.rds"))
library(phyloseq)
comm_sample_exists <- gsub("_F_filt.fastq.gz", "", rownames(seqtab.pure))
if (file.exists(sample_info_xlsx)) {
  metadata <- readxl::read_excel(sample_info_xlsx) %>% as.data.frame()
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
} else {
  metadata <- readRDS(file.path(data_dir, "sample_info_672_adiv.rds"))
  metadata <- metadata[comm_sample_exists, , drop = FALSE]
  metadata$class <- factor(metadata$class, levels = c("Healthy", "Pneumonia", "Fungal", "Tuberculosis"))
}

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
saveRDS(metadata, file.path(out_dir, "sample_info_672_adiv.rds"))

metadata <- readRDS(file.path(out_dir, "sample_info_672_adiv.rds"))
metadata$Age[metadata$Age < 0] <- NA
metadata_clean <- metadata[, colSums(is.na(metadata) | metadata == "NA", na.rm = TRUE) < nrow(metadata)]
write_xlsx(
  x = metadata_clean,
  path = file.path(out_dir, "metadata_clean.xlsx")
)

ps_allsample <- phyloseq(
  otu_table(seqtab.pure[metadata$Run, ], taxa_are_rows = FALSE),
  sample_data(metadata),
  tax_table(taxa.pure)
)
ps_genus <- tax_glom(ps_allsample, taxrank = "Genus")
saveRDS(ps_allsample, file.path(out_dir, "ps_allsample.rds"))
saveRDS(ps_genus, file.path(out_dir, "ps_genus_allsample.rds"))

metadata <- subset(metadata, dataset == "Train")

rownames(seqtab.pure) <- gsub("_F_filt.fastq.gz", "", rownames(seqtab.pure))
ps <- phyloseq(
  otu_table(seqtab.pure[metadata$Run, ], taxa_are_rows = FALSE),
  sample_data(metadata),
  tax_table(taxa.pure)
)

saveRDS(ps, file.path(data_dir, "16S_ps_phyloseq_train.rds"))
