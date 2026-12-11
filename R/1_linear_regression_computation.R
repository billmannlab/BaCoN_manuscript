## ---- linear regression computation ----

.pred <- FALSE

if (FALSE) {
  for (.tag in linreg_models[, tag]) {
    .fpath <- file.path(linreg_filepath, .tag)
    dir.create(.fpath, FALSE, TRUE)

    .shuffled_chunks <- chunk_definition[set == "default"][sample(1:.N)]

    if (.tag == "eff1_exp2.lineage") {
      # For Linear regression + lineage: Compute raw matrix for dynamic
      # gene space. Required for dynamic gene space heatmaps
      .shuffled_chunks <- chunk_definition[sample(1:.N)]
    }

    for (.cn in .shuffled_chunks[, name]) {
      message(.cn)
      instruction_file <- file.path(
        lm_instructions_fpath,
        .tag,
        str_c("lm_cache_instructions_", .tag, "_", .cn, ".rds")
      )

      target_file <- file.path(.fpath, str_c(.cn, ".rds"))

      if (!file.exists(target_file)) {
        work_on_cache_file(
          instruction_file = instruction_file,
          target_file = target_file
        )
      }
    }
  }
}


## ---- linear regression finalization ----

## Build matrices using expression term p-values and slopes:

if (.pred) {
  for (.tag in linreg_models[, tag]) {
    message(.tag)
    # Cache title: str_c(.dm, "_default_CvE_linreg_matrix_", .tag)
    linreg_array <- build_lm_matrix(
      rownames = expression_genes,
      colnames = chronos_genes,
      files_needed = chunk_definition[set == "default", name],
      filepath = file.path(linreg_filepath, .tag)
    )

    list(linreg_matrix = linreg_array, ref = CvE_PCC) %>%
      evaluation_routine(
        instructions = list(list(mat = "linreg_matrix", ref = "ref")) %>%
          setNames(str_c(.dm, "_default_CvE_linreg_", .tag))
      )
  }
}


## ---- linear regression computation random subsets ----

if (FALSE) {
  for (.ss in names(cl_subsets$random)) {
    message(.ss)
    .fpath <- file.path(
      linreg_filepath,
      str_c("random_cl_subsets_", "eff1_exp2.lineage"),
      .n
    )
    dir.create(.fpath, FALSE, TRUE)

    .shuffled_chunks <- chunk_definition[set == "default"][sample(1:.N)]
    for (.cn in .shuffled_chunks[, name]) {
      message(.cn)
      instruction_file <- file.path(
        lm_instructions_fpath,
        str_c("random_cl_subsets_", "eff1_exp2.lineage"),
        .ss,
        str_c(
          "lm_cache_instructions_",
          "eff1_exp2.lineage",
          "_",
          .ss,
          "_",
          .cn,
          ".rds"
        )
      )

      target_file <- file.path(.fpath, str_c(.cn, ".rds"))

      if (!file.exists(target_file)) {
        work_on_cache_file(
          instruction_file = instruction_file,
          target_file = target_file
        )
      }
    }
  }
}

linreg_models[, .(
  tag,
  cache_files = sapply(
    tag,
    \(.tag) {
      length(list.files(file.path(linreg_filepath, .tag)))
    }
  )
)]
