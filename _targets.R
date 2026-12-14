library(targets)

devtools::load_all("D:/Promotion_projects_github/BaCoN/CRISPRBaCoN")
devtools::load_all("D:/Promotion_projects_github/BaCoN/BaconData")

tar_option_set(packages = c("data.table", "purrr", "CRISPRBaCoN", "BaconData"))

source("R_targets/tar_functions.R")

depmap_filepath <- file.path("D:", "Promotion_databases", "depmap", "23Q2")

list(
  tar_target(
    chronos_file,
    file.path(depmap_filepath, "23Q2_CRISPRGeneEffect.csv"),
    format = "file"
  ),
  tar_target(
    expression_file,
    file.path(
      depmap_filepath,
      "23Q2_OmicsExpressionProteinCodingGenesTPMLogp1.csv"
    ),
    format = "file"
  ),
  tar_target(
    model_file,
    file.path(depmap_filepath, "23Q2_Model.csv"),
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
    dynamic_range_combinations,
    make_dynamic_gene_spaces(gene_expression_complete, chronos_complete)
  ),
  tar_target(
    BaCoN_results_dm23Q2_dynamic_CvE,
    map(seq_len(nrow(dynamic_range_combinations)), \(i) {
      prediction <- dynamic_buffering_prediction(
        gene_expression_complete,
        chronos_complete,
        dynamic_range_combinations$exp_genes[[i]],
        dynamic_range_combinations$chr_genes[[i]],
        covariates,
        gene_database_ncbi_coding
      )
      methods <- list(
        default = prediction,
        ComBat_lineage = combat(prediction, method = "lineage"),
        ComBat_chromosome = combat(
          prediction,
          method = "chromosome",
          axis = "genes"
        ),
        ComBat_chromosome_arm = combat(
          prediction,
          method = "chromosome_arm",
          axis = "genes"
        )
      )
      if (dynamic_range_combinations$chr_th[[i]] != 1.5) {
        methods$whitening_Cholesky <- whiten_input(
          prediction,
          method = "Cholesky"
        )
      }
      methods |>
        map(correlate) |>
        map(BaCoN)
    }) |>
      setNames(dynamic_range_combinations$id)
  ),
  tar_target(
    linear_regression_dm23Q2_complete_CvE_lineage,
    linear_regression(
      BufferingPrediction(
        gene_expression_complete,
        chronos_complete,
        cell_line_metadata = covariates,
        gene_metadata = gene_database_ncbi_coding,
        match_fitness_genes = FALSE
      ),
      covariate = "lineage"
    )
  ),
  tar_target(
    linear_regression_dm23Q2_dynamic_CvE_lineage,
    map(seq_len(nrow(dynamic_range_combinations)), \(i) {
      subset_regression_prediction(
        linear_regression_dm23Q2_complete_CvE_lineage,
        dynamic_range_combinations$exp_genes[[i]],
        dynamic_range_combinations$chr_genes[[i]]
      )
    }) |>
      setNames(dynamic_range_combinations$id)
  ),
  tar_target(
    evaluation_dm23Q2_dynamic_CvE,
    map(BaCoN_results_dm23Q2_dynamic_CvE, \(methods) {
      reference <- correlations(methods$default)
      map(methods, \(object) evaluate_buffering_prediction(
        object, reference, pairs = 1500,
        true_positive_pairs = evaluation_true_positive_pairs,
        proximity_pairs = evaluation_proximity_pairs
      ))
    })
  ),
  tar_target(
    evaluation_dm23Q2_dynamic_CvE_linreg_lineage,
    imap(linear_regression_dm23Q2_dynamic_CvE_lineage, \(object, space) {
      evaluate_buffering_prediction(
        object, reference = correlations(BaCoN_results_dm23Q2_dynamic_CvE[[space]]$default),
        pairs = 1500,
        true_positive_pairs = evaluation_true_positive_pairs,
        proximity_pairs = evaluation_proximity_pairs,
        scores = "regression"
      )$regression
    })
  ),
  tar_target(
    cl_subsets_random,
    random_cell_line_subsets(gene_expression_complete, chronos_complete)
  ),
  tar_target(
    dm23Q2_random_CvE,
    map(
      cl_subsets_random,
      \(cell_lines) {
        subset_buffering_prediction(
          gene_expression_complete,
          chronos_complete,
          cell_lines,
          covariates,
          gene_database_ncbi_coding
        )
      }
    )
  ),
  tar_target(
    linear_regression_dm23Q2_random_CvE_lineage,
    map(dm23Q2_random_CvE, \(prediction) {
      linear_regression(
        prediction,
        covariate = "lineage",
        pairs = linear_regression_pair_mask(prediction)
      )
    })
  ),
  tar_target(
    evaluation_dm23Q2_random_CvE_linreg_lineage,
    map(linear_regression_dm23Q2_random_CvE_lineage, \(object) {
      evaluate_buffering_prediction(
        object, reference = correlations(BaCoN_results_dm23Q2_default_CvE$default),
        true_positive_pairs = evaluation_true_positive_pairs,
        proximity_pairs = evaluation_proximity_pairs,
        scores = "regression"
      )$regression
    })
  ),
  tar_target(
    BaCoN_results_dm23Q2_random_CvE,
    dm23Q2_random_CvE |>
      map(\(prediction) {
        list(
          default = prediction,
          whitening_Cholesky = whiten_input(prediction, method = "Cholesky"),
          ComBat_lineage = combat(prediction, method = "lineage"),
          ComBat_growthpattern = combat(prediction, method = "growthpattern"),
          ComBat_chromosome = combat(
            prediction,
            method = "chromosome",
            axis = "genes"
          ),
          ComBat_chromosome_arm = combat(
            prediction,
            method = "chromosome_arm",
            axis = "genes"
          )
        ) |>
          map(correlate) |>
          map(BaCoN)
      })
  ),
  tar_target(
    evaluation_dm23Q2_random_CvE,
    map(BaCoN_results_dm23Q2_random_CvE, \(methods) {
      reference <- correlations(methods$default)
      map(methods, \(object) evaluate_buffering_prediction(
        object, reference,
        true_positive_pairs = evaluation_true_positive_pairs,
        proximity_pairs = evaluation_proximity_pairs
      ))
    })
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
    evaluation_true_positive_pairs,
    c(
      list(ensembl = ensembl_paralogs$sorted_pair),
      map(paralog_sets[c("ohnologs", "anvar", "anvar_standard", "ito", "thompson")],
          \(set) set$sorted_pair)
    )
  ),
  tar_target(
    evaluation_proximity_pairs,
    proximity_pairs_ncbi[distance <= 1e7, sorted_pair]
  ),
  tar_target(
    linear_regression_dm23Q2_default_CvE,
    list(
      eff1_exp2 = linear_regression(dm23Q2_default_CvE),
      eff1_exp2.lineage = linear_regression(
        dm23Q2_default_CvE, covariate = "lineage"
      ),
      eff1_exp2.growthpattern = linear_regression(
        dm23Q2_default_CvE, covariate = "growthpattern"
      )
    )
  ),
  tar_target(
    evaluation_dm23Q2_default_CvE_linreg,
    map(linear_regression_dm23Q2_default_CvE, \(object) {
      evaluate_buffering_prediction(
        object, reference = correlations(BaCoN_results_dm23Q2_default_CvE$default),
        true_positive_pairs = evaluation_true_positive_pairs,
        proximity_pairs = evaluation_proximity_pairs,
        scores = "regression"
      )$regression
    })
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
    evaluation_dm23Q2_default_CvE,
    {
      reference <- correlations(BaCoN_results_dm23Q2_default_CvE$default)
      map(BaCoN_results_dm23Q2_default_CvE, \(object) {
        evaluate_buffering_prediction(
          object, reference, pairs = 10000,
          true_positive_pairs = evaluation_true_positive_pairs,
          proximity_pairs = evaluation_proximity_pairs
        )
      })
    }
  ),
  tar_target(
    dm23Q2_default_CvE_SCC,
    dm23Q2_default_CvE |>
      correlate(method = "spearman") |>
      BaCoN()
  ),
  tar_target(
    evaluation_dm23Q2_default_CvE_SCC,
    evaluate_buffering_prediction(
      dm23Q2_default_CvE_SCC,
      correlations(BaCoN_results_dm23Q2_default_CvE$default),
      pairs = 10000,
      true_positive_pairs = evaluation_true_positive_pairs,
      proximity_pairs = evaluation_proximity_pairs
    )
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
  ),
  tar_target(
    evaluation_dm23Q2_default_CvE_correction_factors,
    {
      reference <- correlations(BaCoN_results_dm23Q2_default_CvE$default)
      map(dm23Q2_default_CvE_correction_factors, \(object) {
        evaluate_buffering_prediction(
          object, reference,
          true_positive_pairs = evaluation_true_positive_pairs,
          proximity_pairs = evaluation_proximity_pairs
        )
      })
    }
  ),
  tar_target(
    collected_evaluations_dm23Q2,
    collect_target_evaluations(
      evaluation_dm23Q2_default_CvE,
      evaluation_dm23Q2_random_CvE,
      evaluation_dm23Q2_dynamic_CvE,
      evaluation_dm23Q2_default_CvE_SCC,
      evaluation_dm23Q2_default_CvE_correction_factors,
      evaluation_dm23Q2_default_CvE_linreg,
      evaluation_dm23Q2_random_CvE_linreg_lineage,
      evaluation_dm23Q2_dynamic_CvE_linreg_lineage
    )
  )
)
