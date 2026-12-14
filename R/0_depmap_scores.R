# The following files are required for the script to run.
# If they are not located in the depmap database directory,
# please manually download them from the depmap portal
# (https://depmap.org/portal/download/all/?releasename=DepMap+Public+23Q2)
# and rename them with the "23Q2_" prefix:

# Model data: "Model.csv" -> "23Q2_Model.csv"
# Chronos scores: "CRISPRGeneEffect.csv" -> "23Q2_CRISPRGeneEffect.csv"
# Gene expression: "OmicsExpressionProteinCodingGenesTPMLogp1.csv" ->
#  "23Q2_OmicsExpressionProteinCodingGenesTPMLogp1.csv"
# Copy Number Variation: "OmicsCNGene.csv" -> "23Q2_OmicsCNGene.csv"
# Assay Conditions: "ModelCondition.csv" -> "23Q2_ModelCondition.csv"

## ---- import DepMap ----

chronos_complete <- targets::tar_read(chronos_complete)
gene_expression_complete <- targets::tar_read(gene_expression_complete)

## ---- filter DepMap ----

# To correlate fitness effect with expression data,
# it is necessary to equalize cell lines
cl_subset_default <- intersect(
  rownames(gene_expression_complete),
  rownames(chronos_complete)
)

# To be able to buffer another gene, a gene needs to be expressed.
# A mean expression threshold is applied on the raw expression gene set.
expression_genes <- names(which(apply(gene_expression_complete, 2, mean) > 1))
gene_expression <- gene_expression_complete[cl_subset_default, expression_genes]

# We only keep effect genes that we have expression data for.
chronos_genes <- intersect(expression_genes, colnames(chronos_complete))
chronos <- chronos_complete[cl_subset_default, chronos_genes]
