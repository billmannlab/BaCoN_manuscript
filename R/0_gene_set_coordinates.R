## ---- gene pair set coordinates ----

.fpath <- file.path(cache, str_c(.dm, "_gene_set_coordinates"))
dir.create(.fpath, FALSE, TRUE)


default_template <- array(FALSE, c(length(expression_genes), length(chronos_genes)),
                          list(expression_genes, chronos_genes))
complete_template <- array(FALSE, c(length(colnames(gene_expression_complete)), length(colnames(chronos_complete))),
                           list(colnames(gene_expression_complete), colnames(chronos_complete)))


# Default sets

for (.n in names(paralog_pairs)) {
  message(.n)
  .d <- {
    x <- default_template
    x[coords_of_pairs(x, paralog_pairs[[.n]]$sorted_pair)] <- TRUE
    x
  } %>%
    cacheR(
      str_c(
        "gene_set_coordinates_default_paralogs",
        .n,
        paralog_pairs[[.n]][, .N],
        "pairs",
        sep = "_"
      ),
      .fpath
    )
}


for (.n in names(important_pairs_default)) {
  message(.n)
  .d <- {
    x <- default_template
    x[coords_of_pairs(x, important_pairs_default[[.n]])] <- TRUE
    x
  } %>%
    cacheR(
      str_c(
        "gene_set_coordinates_default",
        .n,
        length(important_pairs_default[[.n]]),
        "pairs",
        sep = "_"
      ),
      .fpath
    )
}


# Complete sets

for (.n in names(paralog_pairs)) {
  message(.n)
  .d <- {
    x <- complete_template
    x[coords_of_pairs(x, paralog_pairs[[.n]]$sorted_pair)] <- TRUE
    x
  } %>%
    cacheR(
      str_c(
        "gene_set_coordinates_complete_paralogs",
        .n,
        paralog_pairs[[.n]][, .N],
        "pairs",
        sep = "_"
      ),
      .fpath
    )
}


for (.n in names(important_pairs_complete)) {
  message(.n)
  .d <- {
    x <- complete_template
    x[coords_of_pairs(x, important_pairs_complete[[.n]])] <- TRUE
    x
  } %>%
    cacheR(
      str_c(
        "gene_set_coordinates_complete",
        .n,
        length(important_pairs_complete[[.n]]),
        "pairs",
        sep = "_"
      ),
      .fpath
    )
}
