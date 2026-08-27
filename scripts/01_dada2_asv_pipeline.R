# 01_dada2_asv_pipeline.R

library(dada2)
library(tidyverse)
sample_info <- readxl::read_xlsx(sample_info_xlsx)
sample_name <- sample_info %>%
  subset(Library_Layout == "PAIRED") %>%
  pull(Run)

path <- raw_fastq_dir
sample.names <- list.files(path, "_R1.cleaned.fastq.gz") %>% gsub("_R1.cleaned.fastq.gz", "", .)
comm_sample <- intersect(sample_name, sample.names)

fnFs <- file.path(path, paste0(comm_sample, "_R1.cleaned.fastq.gz"))
fnRs <- file.path(path, paste0(comm_sample, "_R2.cleaned.fastq.gz"))

sample_info_real <- sample_info[which(sample_info$Run %in% comm_sample), ]
sample_info <- sample_info[which(sample_info$Run %in% comm_sample), ]

filtFs <- file.path(path, "filtered", paste0(comm_sample, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(comm_sample, "_R_filt.fastq.gz"))
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
  truncLen = c(240, 220),
  maxN = 0,
  maxEE = c(2, 8),
  truncQ = 2,
  rm.phix = TRUE,
  compress = TRUE,
  multithread = TRUE
)

errF <- learnErrors(filtFs, multithread = TRUE)
errR <- learnErrors(filtRs, multithread = TRUE)

pdf(file.path(out_dir, "Error_Profile.pdf"), width = 8, height = 7)
plotErrors(errF, nominalQ = TRUE)
dev.off()
existing_files <- file.exists(filtFs)

if (any(!existing_files)) {
  cat("The following samples were removed because no reads passed filtering:\n")
  print(comm_sample[!existing_files])
}

filtFs_exists <- filtFs[existing_files]
filtRs_exists <- filtRs[existing_files]
comm_sample_exists <- comm_sample[existing_files]
dadaFs <- dada(filtFs_exists, err = errF, multithread = TRUE)
dadaRs <- dada(filtRs_exists, err = errR, multithread = TRUE)

mergers <- mergePairs(dadaFs, filtFs_exists, dadaRs, filtRs_exists, minOverlap = 12, maxMismatch = 1, verbose = TRUE)
seqtab <- makeSequenceTable(mergers)
table(nchar(getSequences(seqtab)))

seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE, verbose = TRUE)
saveRDS(seqtab.nochim, file = file.path(out_dir, "seqtab_nochim.rds"))

taxa <- assignTaxonomy(seqtab.nochim, silva_db, multithread = TRUE)
is.bacteria <- !is.na(taxa[, 1]) & (taxa[, 1] == "Bacteria")
is.mito <- !is.na(taxa[, 5]) & (taxa[, 5] == "Mitochondria")
is.chlor <- !is.na(taxa[, 4]) & (taxa[, 4] == "Chloroplast")
seqtab.pure <- seqtab.nochim[, is.bacteria & !is.mito & !is.chlor]
taxa.pure <- taxa[colnames(seqtab.pure), ]
saveRDS(seqtab.pure, file.path(data_dir, "seqtab_final.rds"))
saveRDS(taxa.pure, file.path(data_dir, "taxa_final.rds"))
seqtab.pure <- readRDS(file.path(data_dir, "seqtab_final.rds"))
taxa.pure <- readRDS(file.path(data_dir, "taxa_final.rds"))

write.csv(t(seqtab.pure), file.path(data_dir, "ASV_abundance.csv"))
write.csv(taxa.pure, file.path(data_dir, "Taxonomy_info.csv"))
