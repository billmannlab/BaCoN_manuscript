subset_regression_prediction <- function(object, expression_genes, fitness_genes) {
  object@expression <- object@expression[expression_genes, , drop = FALSE]
  object@fitness <- object@fitness[fitness_genes, , drop = FALSE]
  for (slot in c(
    "correlations", "bacon_scores", "regression_scores",
    "regression_p_values", "regression_slopes"
  )) {
    matrix <- methods::slot(object, slot)
    if (!is.null(matrix)) {
      methods::slot(object, slot) <- matrix[expression_genes, fitness_genes, drop = FALSE]
    }
  }
  methods::validObject(object)
  object
}

linear_regression_pair_mask <- function(object) {
  correlations <- cor(expression_matrix(object), fitness(object))
  correlations >= mean(correlations, na.rm = TRUE) + sd(correlations, na.rm = TRUE)
}

import_depmap_covariates <- function(path) {
  covariates <- fread(path)
  covariates <- covariates[, .(
    ccle_code = CCLEName,
    cell_line = ModelID,
    growthpattern = GrowthPattern,
    oncotreeprimarydisease = OncotreePrimaryDisease,
    oncotreelineage = OncotreeLineage
  )]

  covariates[,
    lineage := fcase(
      oncotreeprimarydisease == "Non-Small Cell Lung Cancer"              , "NSCLC" ,
      oncotreeprimarydisease == "Lung Neuroendocrine Tumor"               , "SCLC"  ,
      oncotreelineage %in% c("Lung", "Skin", "Peripheral Nervous System") ,
      oncotreeprimarydisease
    )
  ]
  covariates[is.na(lineage), lineage := oncotreelineage]

  cols <- c(
    "growthpattern",
    "oncotreeprimarydisease",
    "oncotreelineage",
    "lineage"
  )
  for (s in c("-", "/", " ")) {
    covariates[, (cols) := lapply(.SD, \(x) gsub(s, "_", x)), .SDcols = cols]
  }
  covariates
}

random_cell_line_subsets <- function(expression, fitness) {
  cell_lines <- intersect(rownames(expression), rownames(fitness))
  seeds <- list(
    `10` = c(
      76051,
      27686,
      60881,
      96010,
      21636,
      95722,
      52190,
      32418,
      78809,
      16460
    ),
    `20` = c(
      55832,
      33141,
      29411,
      47977,
      47556,
      42260,
      49859,
      56298,
      68241,
      26665
    ),
    `30` = c(
      39017,
      16539,
      23580,
      78021,
      98185,
      40101,
      16154,
      43546,
      35636,
      67284
    ),
    `50` = c(
      74730,
      37992,
      99880,
      60579,
      55543,
      71326,
      73079,
      58715,
      28121,
      25770
    ),
    `100` = c(
      26327,
      42079,
      87450,
      69377,
      15247,
      27114,
      76848,
      85076,
      91155,
      61657
    ),
    `200` = c(
      42790,
      53560,
      76948,
      99320,
      95753,
      74973,
      55784,
      51426,
      43000,
      34779
    ),
    `500` = c(
      24022,
      78870,
      31236,
      67505,
      39942,
      28989,
      54639,
      52702,
      33779,
      83893
    )
  )

  subsets <- imap(seeds, \(size_seeds, size) {
    imap(size_seeds, \(seed, i) {
      set.seed(seed)
      sample(cell_lines, as.integer(size))
    }) |>
      setNames(paste0("r", size, ".", seq_along(size_seeds), "_", size_seeds))
  })
  unlist(subsets, recursive = FALSE, use.names = FALSE) |>
    setNames(unlist(map(subsets, names), use.names = FALSE))
}

subset_buffering_prediction <- function(
  expression,
  fitness,
  cell_lines,
  cell_line_metadata,
  gene_metadata
) {
  genes <- names(which(colMeans(expression) > 1))
  BufferingPrediction(
    expression[cell_lines, genes, drop = FALSE],
    fitness[cell_lines, , drop = FALSE],
    cell_line_metadata = cell_line_metadata,
    gene_metadata = gene_metadata
  )
}

make_dynamic_gene_spaces <- function(expression, fitness) {
  expression_ths <- c(10, 30, 60, 100, 300, 600, 900, 1000)
  fitness_ths <- c(seq(0.2, 0.5, 0.05), 0.6, 0.8, 1, 1.2, 1.5)
  cell_lines <- intersect(rownames(expression), rownames(fitness))

  expression_sets <- data.table(
    exp_th = expression_ths,
    exp_genes = map(expression_ths, \(threshold) {
      names(which(
        colSums(expression[cell_lines, , drop = FALSE] >= 3, na.rm = TRUE) >=
          threshold
      ))
    })
  )
  fitness_sets <- data.table(
    chr_th = fitness_ths,
    chr_genes = map(fitness_ths, \(threshold) {
      names(which(colSums(abs(fitness) > threshold) >= 30))
    })
  )

  combinations <- data.table(expand.grid(
    exp_th = expression_ths,
    chr_th = fitness_ths
  ))
  combinations[,
    id := paste("dynamic", "exp_th", exp_th, "chr_th", chr_th, sep = "_")
  ]
  combinations <- merge(
    combinations,
    expression_sets,
    by = "exp_th",
    all.x = TRUE
  )
  combinations <- merge(combinations, fitness_sets, by = "chr_th", all.x = TRUE)
  combinations[, `:=`(
    n_exp_genes = lengths(exp_genes),
    n_chr_genes = lengths(chr_genes)
  )]
  combinations[, `:=`(
    n_exp_genes = factor(n_exp_genes, levels = sort(unique(n_exp_genes))),
    n_chr_genes = factor(n_chr_genes, levels = sort(unique(n_chr_genes)))
  )]
  combinations
}

dynamic_buffering_prediction <- function(
  expression,
  fitness,
  expression_genes,
  fitness_genes,
  cell_line_metadata,
  gene_metadata
) {
  BufferingPrediction(
    expression[, expression_genes, drop = FALSE],
    fitness[, fitness_genes, drop = FALSE],
    cell_line_metadata = cell_line_metadata,
    gene_metadata = gene_metadata,
    match_fitness_genes = FALSE
  )
}

evaluate_buffering_prediction <- function(
  object, reference = NULL, pairs = 5000, true_positive_pairs,
  proximity_pairs, protected_pairs = true_positive_pairs,
  scores = c("PCC", "BaCoN")
) {
  matrices <- list()
  if ("PCC" %in% scores) matrices$PCC <- correlations(object)
  if ("BaCoN" %in% scores) matrices$BaCoN <- bacon_scores(object)
  if ("regression" %in% scores) {
    matrices$regression <- regression_results(object)$scores
  }
  evaluate_matrix <- function(matrix, score) {
    predictions <- top_predictions(
      object, pairs = pairs, reference_correlations = reference, score = score
    ) |>
      annotate_predictions(
        object = object,
        true_positive_pairs = true_positive_pairs,
        proximity_pairs = proximity_pairs,
        protected_pairs = protected_pairs,
        coexpression_source = "original"
      ) |>
      as.data.table()
    predictions[, c("correlation", "rank") := NULL]
    if (is.null(reference)) {
      predictions[, reference_correlation := NULL]
    } else {
      setnames(predictions, "reference_correlation", "pcc_reference")
    }
    setcolorder(predictions, c(
      "score", if (!is.null(reference)) "pcc_reference",
      "expression_gene", "fitness_gene", "sorted_pair"
    ))
    stats <- list(
      nrow = nrow(matrix), ncol = ncol(matrix),
      matrix_na_perc = mean(is.na(matrix)),
      matrix_mean = mean(matrix, na.rm = TRUE),
      matrix_sd = sd(matrix, na.rm = TRUE)
    )
    if (!is.null(reference)) {
      stats <- c(stats, list(
        ref_nrow = nrow(reference), ref_ncol = ncol(reference),
        ref_na_perc = mean(is.na(reference)),
        ref_mean = mean(reference, na.rm = TRUE),
        ref_sd = sd(reference, na.rm = TRUE)
      ))
    }
    list(predictions = predictions, matrix_stats = stats)
  }
  imap(matrices, \(matrix, score) {
    evaluate_matrix(matrix, if (score == "PCC") "correlation" else score)
  })
}

collect_target_evaluations <- function(
  default, random, dynamic, spearman, correction_factors, linreg = list(),
  random_linreg = list(), dynamic_linreg = list()
) {
  evaluations <- list()
  add_methods <- function(methods, prefix, association = "PCC", dynamic_space = FALSE) {
    for (method in names(methods)) {
      suffix <- if (method == "default") {
        ""
      } else if (startsWith(method, "whitening_")) {
        paste0("_", method)
      } else if (dynamic_space) {
        paste0("_", method)
      } else {
        batch <- sub("^ComBat_", "", method)
        paste0("_ComBat_exp_", batch, "_chr_", batch)
      }
      for (score in c("PCC", "BaCoN")) {
        id <- paste0(
          prefix, "_", association,
          if (score == "BaCoN") "_BaCoN_0.05", suffix
        )
        evaluations[[id]] <<- methods[[method]][[score]]
      }
    }
  }

  add_methods(default, "23Q2_default_CvE")
  for (subset in names(random)) {
    add_methods(random[[subset]], paste0("23Q2_", subset, "_default_CvE"))
  }
  for (space in names(dynamic)) {
    add_methods(dynamic[[space]], paste0("23Q2_", space, "_CvE"), dynamic_space = TRUE)
  }
  add_methods(list(default = spearman), "23Q2_default_CvE", association = "SCC")
  for (factor in names(correction_factors)) {
    id <- paste0("23Q2_default_CvE_PCC_BaCoN_", factor)
    evaluations[[id]] <- correction_factors[[factor]]$BaCoN
  }
  for (model in names(linreg)) {
    evaluations[[paste0("23Q2_default_CvE_linreg_", model)]] <- linreg[[model]]
  }
  for (subset in names(random_linreg)) {
    id <- paste0("23Q2_", subset, "_default_CvE_linreg_eff1_exp2.lineage")
    evaluations[[id]] <- random_linreg[[subset]]
  }
  for (space in names(dynamic_linreg)) {
    id <- paste0("23Q2_", space, "_CvE_linreg_eff1_exp2.lineage")
    evaluations[[id]] <- dynamic_linreg[[space]]
  }

  list(
    predictions = rbindlist(imap(evaluations, \(x, id) {
      result <- copy(as.data.table(x$predictions))
      result[, `:=`(id = ..id, rank = seq_len(.N))]
      result
    }), use.names = TRUE, fill = TRUE),
    matrix_stats = rbindlist(imap(evaluations, \(x, id) {
      data.table(id = id, as.data.table(x$matrix_stats))
    }), use.names = TRUE, fill = TRUE)
  )
}
