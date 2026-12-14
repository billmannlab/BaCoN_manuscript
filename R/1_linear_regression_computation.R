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
