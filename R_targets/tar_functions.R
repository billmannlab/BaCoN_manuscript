import_depmap_covariates <- function(path) {
  covariates <- fread(path)
  covariates <- covariates[, .(
    ccle_code = CCLEName,
    cell_line = ModelID,
    growthpattern = GrowthPattern,
    oncotreeprimarydisease = OncotreePrimaryDisease,
    oncotreelineage = OncotreeLineage
  )]

  covariates[, lineage := fcase(
    oncotreeprimarydisease == "Non-Small Cell Lung Cancer", "NSCLC",
    oncotreeprimarydisease == "Lung Neuroendocrine Tumor", "SCLC",
    oncotreelineage %in% c("Lung", "Skin", "Peripheral Nervous System"),
    oncotreeprimarydisease
  )]
  covariates[is.na(lineage), lineage := oncotreelineage]

  cols <- c("growthpattern", "oncotreeprimarydisease", "oncotreelineage", "lineage")
  for (s in c("-", "/", " ")) {
    covariates[, (cols) := lapply(.SD, \(x) gsub(s, "_", x)), .SDcols = cols]
  }
  covariates
}
