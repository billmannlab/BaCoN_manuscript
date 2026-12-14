## ---- PCC and BaCoN ---

.bacon_results <- targets::tar_read(BaCoN_results_dm23Q2_default_CvE)
CvE_PCC <- CRISPRBaCoN::correlations(.bacon_results$default)
CvE_BaCoN <- CRISPRBaCoN::bacon_scores(.bacon_results$default)

## ---- initialize dynamic gene space parameters ----

dynamic_range_combinations <- targets::tar_read(dynamic_range_combinations)


## ---- random subsets ----

cl_subsets$random <- targets::tar_read(cl_subsets_random)


## ---- linear regression finalization ----

## Build matrices using expression term p-values and slopes:

linreg_results <- targets::tar_read(linear_regression_dm23Q2_default_CvE)
for (.tag in linreg_models[, tag]) {
  message(.tag)
  linreg_array <- linreg_results[[.tag]]$scores

  list(linreg_matrix = linreg_array, ref = CvE_PCC) %>%
    evaluation_routine(
      instructions = list(list(mat = "linreg_matrix", ref = "ref")) %>%
        setNames(str_c(.dm, "_default_CvE_linreg_", .tag))
    )
}


## ---- linear regression computation random subsets ----

linreg_models[, .(
  tag,
  cache_files = sapply(
    tag,
    \(.tag) {
      length(list.files(file.path(linreg_filepath, .tag)))
    }
  )
)]


##

# random_bacon_results <- targets::tar_read(BaCoN_results_dm23Q2_random_CvE)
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
