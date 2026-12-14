## ---- dynamic gene range ----

# Cache title: str_c(.dm, "_complete_CvE_PCC")
CvE_PCC_complete <- cor(
  gene_expression_complete[cl_subset_default, ],
  chronos_complete[cl_subset_default, ],
  use = pco
)

.pred <- FALSE
dynamic_bacon_results <- targets::tar_read(BaCoN_results_dm23Q2_dynamic_CvE)

ids_to_do <- dynamic_range_combinations[, .I]

for (.i in ids_to_do) {
  .id <- dynamic_range_combinations[.i, id]
  message(.id)
  exp_goi <- dynamic_range_combinations[.i, unlist(exp_genes)]
  chr_goi <- dynamic_range_combinations[.i, unlist(chr_genes)]
}

# dynamic gene range linreg

# The chunks for the entire ("complete") gene space are used to merge a large matrix,
# which is then subsetted along the different levels of chronos and expression
# gene set filtering.

if (TRUE) {
  lm_matrix_lineage_complete <- targets::tar_read(
    linear_regression_dm23Q2_complete_CvE_lineage
  )$scores

  for (.i in 1:dynamic_range_combinations[, .N]) {
    .id <- dynamic_range_combinations[.i, id]
    message(.id)
    exp_goi <- dynamic_range_combinations[.i, unlist(exp_genes)]
    chr_goi <- dynamic_range_combinations[.i, unlist(chr_genes)]

    if (.pred) {
      evaluation_routine(
        list(
          linreg_matrix = lm_matrix_lineage_complete[exp_goi, chr_goi],
          ref = CvE_PCC_complete[exp_goi, chr_goi]
        ),
        instructions = list(list(
          mat = "linreg_matrix",
          ref = "ref",
          pairs = 1500
        )) %>%
          setNames(str_c(
            .dm,
            .id,
            "CvE_linreg",
            "eff1_exp2.lineage",
            sep = "_"
          ))
      )
    }
  }
}
