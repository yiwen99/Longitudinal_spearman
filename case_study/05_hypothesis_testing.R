# Wald tests for each metabolite (Sections 6.2 and 6.3), with Benjamini-Hochberg
# FDR adjustment across all metabolites. No significance threshold is applied:
# for each hypothesis the script reports the metabolite(s) with the smallest
# FDR-adjusted p-value, which are the ones shown in Figure 3.
#   T2 vs T3: H0: beta2 = beta3
#   race:     H0: race_all_have = 0

load('combined_results.RData')

m <- nrow(cov_beta_est_combined)
ok <- !is.na(cov_beta_est_combined[, 1]) & !sapply(cov_Sigma_list_combined, is.null)
cat("Metabolites with usable fits:", sum(ok), "of", m, "\n")

# n used by each fit (same n as in the reported SEs)
n_fit <- rep(NA_real_, m)
n_fit[ok] <- sapply(which(ok), function(i)
  cov_Sigma_list_combined[[i]][1, 1] / cov_sd_beta_est_combined[i, 1]^2)

result_df_HT <- data.frame(cov_rho_est_combined,
                           method = method[rownames(cov_rho_est_combined)],
                           n_fit = round(n_fit, 6))

wald <- function(i, idx, L = NULL) {
  if (!ok[i]) return(NA_real_)
  b <- cov_beta_est_combined[i, idx]
  V <- cov_Sigma_list_combined[[i]][idx, idx, drop = FALSE] / n_fit[i]
  if (!is.null(L)) { b <- drop(L %*% b); V <- L %*% V %*% t(L) }
  W <- tryCatch(drop(t(b) %*% solve(V, b)), error = function(e) NA_real_)
  pchisq(W, df = length(b), lower.tail = FALSE)
}

stopifnot(colnames(cov_beta_est_combined)[9] == "race_all_have")
result_df_HT$p_val_b2_b3    <- sapply(1:m, wald, idx = 2:3,
                                      L = matrix(c(1, -1), 1))   # H0: beta2 = beta3 (T2 vs T3)
result_df_HT$p_val_b_race_0 <- sapply(1:m, wald, idx = 9)        # H0: race_all_have = 0

# ---- FDR adjustment
hyps <- c(T2_vs_T3 = "p_val_b2_b3", race = "p_val_b_race_0")

for (h in names(hyps)) {
  p <- result_df_HT[[hyps[h]]]
  K <- sum(!is.na(p))
  q <- p.adjust(p, "BH")
  result_df_HT[[paste0(hyps[h], "_BH")]] <- q

  cat("\n=====", h, "=====\n")
  cat("BH (FDR) over all", K, "tests\n")

  # metabolite(s) with the smallest FDR-adjusted p-value; BH can give several
  # metabolites the same adjusted p-value, so all ties are listed
  best <- which(!is.na(q) & abs(q - min(q, na.rm = TRUE)) < 1e-12)
  best <- best[order(p[best])]
  cat("Smallest FDR-adjusted p-value:", signif(min(q, na.rm = TRUE), 3),
      "(", length(best), "metabolite(s) )\n")
  print(data.frame(p = signif(p[best], 3), BH_q = signif(q[best], 3),
                   method = result_df_HT$method[best], row.names = rownames(result_df_HT)[best]))

  cat("Top 10 by unadjusted p:\n")
  top <- order(p)[1:min(10, K)]
  print(data.frame(p = signif(p[top], 3), BH_q = signif(q[top], 3),
                   method = result_df_HT$method[top], row.names = rownames(result_df_HT)[top]))
}

save(result_df_HT, file = 'hypothesis_testing_results.RData')
