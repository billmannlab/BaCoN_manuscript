## ---- PCC and BaCoN ---

.bacon_results <- targets::tar_read(BaCoN_results_dm23Q2_default_CvE)
CvE_PCC <- CRISPRBaCoN::correlations(.bacon_results$default)
CvE_BaCoN <- CRISPRBaCoN::bacon_scores(.bacon_results$default)
