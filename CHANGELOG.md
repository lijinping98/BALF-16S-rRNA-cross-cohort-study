# CHANGELOG — modifications made when re-organizing the code

The numbered scripts in `scripts/` were derived from the original monolithic
scripts (kept unmodified in `archive/`) by `tools/build_scripts.js`. The
analysis code itself is unchanged; `tools/verify_fidelity.js` proves this
line-by-line ("FIDELITY OK"). The only allowed transformations and the minimal
bug fixes are listed below.

## 1. Splitting

| New script | Source (archive/) | Source lines |
|---|---|---|
| 01_dada2_asv_pipeline.R | analysis_plot_rebatch.R | 1–73 |
| 02_metadata_and_split.R | analysis_plot_rebatch.R | 74–140 |
| 03_diversity_analyses.R | analysis_plot_rebatch.R | 141–741, 891–892 |
| 04_composition_heatmap.R | analysis_plot_rebatch.R | 743–890, 893–937 |
| 05_cooccurrence_network.R | analysis_plot_rebatch.R | 939–1664 |
| 06_network_significance.R | analysis_plot_rebatch.R | 1666–2298 |
| 07_functional_pathway.R | analysis_plot_rebatch.R | 2300–2504 |
| 08_ecological_assembly.R | analysis_plot_rebatch.R | 2506–2951 |
| 09_feature_engineering.R | analysis_plot_rebatch.R | 2954–3130 |
| 10_heterogeneity_analysis.R | make_raw_matrix.R | 179–535 |
| 11_ml_classification.R | make_select_feature.R | 1–1360 |
| 00_fastp_qc.sh | 00.fastp.sh | all |

`mode_rebuild.R` is a near-duplicate of `make_select_feature.R` (the only
differences are one extra confusion-matrix variant and commented Youden
constants); it is archived for provenance and `scripts/11` is based on
`make_select_feature.R`.

## 2. Comment translation

- All Chinese comments, `message()`/`cat()`/`print()`/`stop()` strings and
  `echo` text were translated to English using the exact-match dictionary
  `tools/zh_en_dict.tsv` (299 entries). No code was touched by the
  translation.
- `00_fastp_qc.sh` was translated by hand (commands unchanged).

## 3. Path parameterization

- `/mnt/data1/mNGS/16s/result_mode_rmbatch/...` → `file.path(out_dir, "...")`
- `/mnt/data1/mNGS/16s/result/...` → `file.path(legacy_dir, "...")`
  (in `scripts/01` these writes go to `data_dir` instead, so downstream
  scripts find them in `data/`)
- `/mnt/data1/mNGS/16s/16S_sample_info.xlsx` → `sample_info_xlsx`
- `/mnt/data2/reference/dada2/silva_nr99_v138.1_train_set.fa.gz` → `silva_db`
- `/mnt/data1/mNGS/16s/cleaned_fastq` → `raw_fastq_dir`
- PICRUSt2 path & MetaCyc description file → `picrust_path_abun`,
  `picrust_metacyc`
- `scripts/11`: `setwd("/mnt/...")` → `setwd(repo_root)`;
  `input_dir` → `data_dir`; `outdir` → `data/ml_results/`

All variables are defined in `config.R` and sourced by every script. Each
script also gained a header that locates the repository root automatically.

## 4. Dependency injections (required by the split)

Loading the objects that a downstream section previously received from earlier
sections of the monolithic script (marked with `# Load inputs produced by...`):

- 02: loads `seqtab_final.rds`/`taxa_final.rds`; persists the train phyloseq
  object as `data/16S_ps_phyloseq_train.rds` (was implicit in the monolith).
- 03: loads `sample_info_672_adiv.rds` + `16S_ps_phyloseq_train.rds`.
- 05: loads `taxa_final.rds` + `16S_sample_info_final_train.rds`.
- 06: loads `network_four_group.rds`.
- 07: loads `seqtab_final.rds` + `sample_info_672_adiv.rds`.
- 08: loads `16S_ps_phyloseq_train.rds`.
- 09: loads the train phyloseq, taxonomy and metadata (train `ps_genus` was an
  in-memory object in the monolith).

## 5. Bug fixes (marked `# FIX (reproducibility):` in the code)

1. **02 — sample sheet fallback.** The original read
   `16S_sample_info.xlsx`, which is not redistributed. The script now uses the
   shipped `data/sample_info_672_adiv.rds` when the xlsx is absent (identical
   class recoding applied).
2. **05 — undefined variable.** The network-plot export referenced
   `final_grid_output`, which was never defined (the assembled object is
   `final_output_fixed`); one token fixed so the section runs.
3. **09 — misnamed output.** `train_pathway_names.rds` actually stores the
   TEST-set pathway names; renamed to `test_pathway_names.rds` (nothing reads
   the old name).
4. **11 — missing sibling input.** The script merged feature-selection results
   from a sibling project directory (`16s_multiclass_mode_2026_spearman/`)
   that does not exist in a fresh checkout. It now falls back to the combined
   results shipped in `data/ml_results/` and continues gracefully when both
   are absent.
5. **03 — redundant re-saves** of `16S_sample_info_final_train.rds` /
   `16S_ps_phyloseq_train.rds` (original lines 891–892) were moved to the end
   of script 03 so that script 04 can read them (the original monolith read
   them before saving on a fresh run).
6. **Known latent bugs left as-is** (documented, do not affect the results
   shipped here): `unique(x, y)` misuse in script 08 (harmless), an unused
   `readRDS` in script 07, write-then-re-read round trips throughout (kept for
   fidelity).

## 6. Repository additions (not derived from the original scripts)

- `config.R`, `index.qmd` (built by `tools/build_qmd.js`), `README.md`,
  `CHANGELOG.md`, `LICENSE`, `.gitignore`, `tools/` (splitter, fidelity
  verifier, translation dictionary).
- `index.qmd` chunks marked *"reconstruction"*: Figure 6A (cross-cohort CV of
  balanced accuracy), rarefaction curves, LEfSe-like marker dot plot. The
  original producing code for these panels was not part of the synced code
  base; the chunks are new code written for this repository and computed from
  committed intermediate files.
