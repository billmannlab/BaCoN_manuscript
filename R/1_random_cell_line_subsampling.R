random_bacon_results <- targets::tar_read(BaCoN_results_dm23Q2_random_CvE)
random_linreg_results <- targets::tar_read(
  linear_regression_dm23Q2_random_CvE_lineage
)

for (.ss in names(cl_subsets$random)) {
  message(.ss)
  .subset <- cl_subsets$random[[.ss]]

  ## ---- linear regression finalization random subsets ----

  # requires the linreg cache files with random subsets to be computed.
  # Cache title: str_c(.dm, "default_CvE_linreg_matrix", "eff1_exp2.lineage", .ss, sep = "_")
  linreg_array <- random_linreg_results[[.ss]]$scores

  if (.pred) {
    list(linreg_matrix = linreg_array, ref = CvE_PCC) %>%
      evaluation_routine(
        instructions = list(list(
          mat = "linreg_matrix",
          ref = "ref" #, add = "sample_scores"
        )) %>%
          setNames(str_c(
            .dm,
            .ss,
            "default_CvE_linreg",
            "eff1_exp2.lineage",
            sep = "_"
          ))
      )
  }
}
