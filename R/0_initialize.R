## ---- initialize ----

# analysis parameters

chromosomes <- c(1:22, "X", "Y", "MT")

# Load NCBI gene annotations and UCSC chromosome information.
gene_database <- copy(BaconData::gene_database_ncbi_coding)
ucsc_cytobands <- copy(BaconData::ucsc_cytobands)
chr_sizes <- ucsc_cytobands[, .(chr_size = max(end, na.rm = TRUE)), by = chr]

chromosome_arms <- str_c(
  "chr",
  rep(chromosomes[1:24], each = 2),
  rep(c("p", "q"), 24)
)

cl_subsets <- list()
paralog_pairs <- list()

methods_whiten <- c("PCA", "Cholesky")
combat_methods <- c("lineage", "growthpattern", "chromosome", "chromosome_arm")

# filepaths

depmap_filepath <- file.path("D:", "Promotion_databases", "depmap", .dm)
cache <- file.path("D:", "Promotion_cache", "BaCoN")
large_cache <- file.path("G:", "Promotion_cache_large", "BaCoN")

reviewer_response_fpath <- file.path(large_cache, "reviewer_response")
dir.create(reviewer_response_fpath, FALSE, TRUE)

result_dir <- file.path(cache, paste0(.dm, "_results"))
dir.create(result_dir, FALSE, TRUE)
fig_directory <- "figures_new"
dir.create(fig_directory, FALSE, TRUE)

perturbseq_filepath <- file.path(
  "D:",
  "Promotion_databases",
  "perturbseq_datasets"
)
paralog_standards_filepath <- file.path(
  "D:",
  "Promotion_databases",
  "paralog_standards"
)

lm_instructions_fpath <- file.path(
  large_cache,
  str_c(.dm, "_linear_regression_cache_instructions")
)
dir.create(lm_instructions_fpath, FALSE, TRUE)

linreg_filepath <- file.path(large_cache, str_c(.dm, "_linear_regression"))
dir.create(linreg_filepath, FALSE, TRUE)

# Load paralog sets and add NCBI chromosome annotations.
paralog_pairs$ensembl <- copy(BaconData::ensembl_paralogs)
for (.n in c("ohnologs", "dekegel_val", "dekegel", "ito", "anvar",
             "anvar_standard", "thompson")) {
  paralog_pairs[[.n]] <- copy(BaconData::paralog_sets[[.n]])
  paralog_pairs[[.n]][, c("chr1", "chr2") := NULL]
}

paralog_pairs <- lapply(paralog_pairs, \(x) {
  x %>%
    merge(
      gene_database[, .(gene = symbol, chr1 = chromosome)],
      by.x = "gene1",
      by.y = "gene",
      all.x = TRUE
    ) %>%
    merge(
      gene_database[, .(gene = symbol, chr2 = chromosome)],
      by.x = "gene2",
      by.y = "gene",
      all.x = TRUE
    )
})

dir.create(file.path(cache, "important_gene_pairs"), FALSE, TRUE)
for (.n in names(paralog_pairs)) {
  saveRDS(
    paralog_pairs[[.n]],
    file.path(cache, "important_gene_pairs", str_c("paralog_pairs_", .n, ".rds"))
  )
}
