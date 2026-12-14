linear_regression_pair_mask <- function(object) {
  correlations <- cor(expression_matrix(object), fitness(object))
  correlations >= mean(correlations, na.rm = TRUE) + sd(correlations, na.rm = TRUE)
}

linear_regression_matrices <- function(object, covariate = NULL, pairs = NULL) {
  expression <- expression_matrix(object)
  effect <- fitness(object)
  metadata <- object@cell_line_metadata
  cell_lines <- rownames(expression)
  model_data <- data.frame(
    g1_effect = numeric(length(cell_lines)),
    g2_expression = numeric(length(cell_lines))
  )
  if (!is.null(covariate)) {
    model_data[[covariate]] <- metadata[[covariate]][
      match(cell_lines, metadata$cell_line)
    ]
  }
  formula <- reformulate(c("g2_expression", covariate), response = "g1_effect")
  genes <- which(colSums(expression != 0, na.rm = TRUE) > 0)
  dimensions <- list(colnames(expression), colnames(effect))
  p_values <- matrix(NA_real_, ncol(expression), ncol(effect), dimnames = dimensions)
  slopes <- p_values

  walk(seq_len(ncol(effect)), \(i) {
    model_data$g1_effect <- effect[, i]
    selected_genes <- if (is.null(pairs)) genes else genes[which(pairs[genes, i])]
    coefficients <- map(selected_genes, \(j) {
      model_data$g2_expression <- expression[, j]
      summary(lm(formula, data = model_data))$coefficients[
        "g2_expression", c("Pr(>|t|)", "Estimate")
      ]
    })
    if (length(coefficients)) {
      coefficients <- do.call(rbind, coefficients)
      p_values[selected_genes, i] <<- coefficients[, 1]
      slopes[selected_genes, i] <<- coefficients[, 2]
    }
  })

  scores <- -log10(p_values)
  scores[which(slopes < 0)] <- -scores[which(slopes < 0)]
  list(p_values = p_values, slopes = slopes, scores = scores)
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

evaluate_buffering_prediction <- function(object, reference = NULL, pairs = 5000) {
  matrices <- list(
    PCC = correlations(object),
    BaCoN = bacon_scores(object)
  )
  evaluate_matrix <- function(matrix, predictions = NULL) {
    if (is.null(predictions)) {
      indices <- which(!is.na(matrix) & matrix > 0, arr.ind = TRUE)
      scores <- matrix[indices]
      if (length(scores) > pairs) {
        cutoff <- sort(scores, decreasing = TRUE)[pairs]
        indices <- indices[scores >= cutoff, , drop = FALSE]
      }
      predictions <- data.table(
        expression_gene = rownames(matrix)[indices[, 1]],
        effect_gene = colnames(matrix)[indices[, 2]],
        score = matrix[indices]
      )
    }
    predictions[, sorted_pair := sort_gene_pairs(expression_gene, effect_gene)]
    if (!is.null(reference)) {
      predictions[, pcc_reference := reference[cbind(
        match(expression_gene, rownames(reference)),
        match(effect_gene, colnames(reference))
      )]]
      setorder(predictions, -score, -pcc_reference, na.last = TRUE)
    } else {
      setorder(predictions, -score, na.last = TRUE)
    }
    setcolorder(predictions, c(
      "score", if (!is.null(reference)) "pcc_reference",
      "expression_gene", "effect_gene", "sorted_pair"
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
  bacon_predictions <- as.data.table(top_predictions(object, pairs = pairs))
  setnames(bacon_predictions, "fitness_gene", "effect_gene")
  bacon_predictions[, c("correlation", "rank") := NULL]
  list(
    PCC = evaluate_matrix(matrices$PCC),
    BaCoN = evaluate_matrix(matrices$BaCoN, bacon_predictions)
  )
}

collect_target_evaluations <- function(default, random, dynamic, spearman, correction_factors) {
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
