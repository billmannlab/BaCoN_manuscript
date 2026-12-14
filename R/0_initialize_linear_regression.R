## ---- linear regression models ----

linreg_models <- list(
  data.table("eff1_exp2", "g1_effect ~ g2_expression", ""),
  data.table(
    "eff1_exp2.lineage",
    "g1_effect ~ g2_expression + lineage",
    " + Lineage"
  ),
  data.table(
    "eff1_exp2.growthpattern",
    "g1_effect ~ g2_expression + growthpattern",
    " + Growthpattern"
  )
) %>%
  rbindlist()
linreg_models <- linreg_models[, .(tag = V1, formula = V2, description = V3)]
