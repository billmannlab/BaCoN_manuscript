library(targets)

devtools::load_all("D:/Promotion_projects_github/BaCoN/CRISPRBaCoN")
devtools::load_all("D:/Promotion_projects_github/BaCoN/BaconData")

tar_option_set(packages = c("data.table", "purrr", "CRISPRBaCoN", "BaconData"))

source("R_targets/tar_functions.R")

depmap_filepath <- file.path("D:", "Promotion_databases", "depmap", "23Q2")

list(
  tar_target(
    chronos_file,
    file.path(depmap_filepath, paste0(.dm, "_CRISPRGeneEffect.csv")),
    format = "file"
  ),
  tar_target(
    expression_file,
    file.path(
      depmap_filepath,
      paste0(.dm, "_OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    ),
    format = "file"
  ),
  tar_target(
    model_file,
    file.path(depmap_filepath, paste0(.dm, "_Model.csv")),
    format = "file"
  ),
  tar_target(covariates, import_depmap_covariates(model_file)),
  tar_target(
    chronos_complete,
    import_depmap(chronos_file, impute = TRUE)
  ),
  tar_target(
    gene_expression_complete,
    import_depmap(expression_file)
  ),
  tar_target(
    dm23Q2_default_CvE,
    BufferingPrediction(
      gene_expression_complete,
      chronos_complete,
      cell_line_metadata = covariates,
      gene_metadata = gene_database_ncbi_coding,
      expression_threshold = 1
    )
  ),
  tar_target(
    BaCoN_results_dm23Q2_default_CvE,

    list(
      default = dm23Q2_default_CvE,
      whitening_PCA = whiten_input(
        dm23Q2_default_CvE,
        method = "PCA"
      ),
      whitening_Cholesky = whiten_input(
        dm23Q2_default_CvE,
        method = "Cholesky"
      ),
      ComBat_lineage = combat(
        dm23Q2_default_CvE,
        method = "lineage"
      ),
      ComBat_growthpattern = combat(
        dm23Q2_default_CvE,
        method = "growthpattern"
      ),
      ComBat_chromosome = combat(
        dm23Q2_default_CvE,
        method = "chromosome",
        axis = "genes"
      ),
      ComBat_chromosome_arm = combat(
        dm23Q2_default_CvE,
        method = "chromosome_arm",
        axis = "genes"
      )
    ) |>
      map(correlate) |>
      map(BaCoN)
  ),
  tar_target(
    dm23Q2_default_CvE_SCC,
    dm23Q2_default_CvE |>
      correlate(method = "spearman") |>
      BaCoN()
  ),
  tar_target(
    dm23Q2_default_CvE_correction_factors,
    c(0, 0.001, 0.005, 0.01, 0.025, 0.075, 0.1, 0.125, 0.15) |>
      setNames(as.character(c(
        0,
        0.001,
        0.005,
        0.01,
        0.025,
        0.075,
        0.1,
        0.125,
        0.15
      ))) |>
      map(\(cf) {
        BaCoN(
          BaCoN_results_dm23Q2_default_CvE$default,
          cf = cf
        )
      })
  )
)
