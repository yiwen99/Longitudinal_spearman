# Unadjusted fits (visit indicators only, all patients pooled) for Figure 1(a)
# and the right-hand panels of Figure 3. Each metabolite uses the same
# missing-data method as in the adjusted results (`method`):
#   "MAR" -> UWGEE,  "MCAR" / "MCAR_fallback" -> UGEE.
# Same analytic sample (complete covariates at visit 1), visits matched by SID.

source('functions_UGEE_MCAR.R')
source('functions_UWGEE_MAR.R')

data_long <- read.csv('raw_analysis_data.csv')
load('combined_results.RData')   # method

metabolites <- names(method)
cov_cols    <- c('CurrentlySmoking', 'CurrentETOH', 'Race', 'BMI')

# wide, SID-aligned data for one metabolite
make_list <- function(met) {
  d   <- data_long[data_long$Sample == met, ]
  d1  <- d[d$timepoint == 1, ]
  sid <- d1$SID[complete.cases(d1[, cov_cols])]
  out <- list()
  for (t in 1:4) {
    dt <- d[d$timepoint == t, ]
    out[[paste0("u", t)]]   <- dt$Value[match(sid, dt$SID)]
    out[[paste0("v", t)]]   <- dt$TotalAnxietyScore[match(sid, dt$SID)]
    out[[paste0("sid", t)]] <- sid
  }
  out
}

empty <- function() matrix(NA, length(metabolites), 4,
                           dimnames = list(metabolites, c('t1', 't2', 't3', 't4')))
rho_est_combined   <- empty()
rho_se_combined    <- empty()
rho_lower_combined <- empty()
rho_upper_combined <- empty()
spearman_unadj     <- empty()
method_unadj       <- setNames(rep(NA_character_, length(metabolites)), metabolites)
n_unadj            <- setNames(rep(NA_real_, length(metabolites)), metabolites)

# rho_t, delta-method SE and 95% CI (computed on the linear-predictor scale)
# from an unadjusted fit: eta_1 = beta1, eta_t = beta1 + beta_t (t = 2, 3, 4)
store_fit <- function(i, fit) {
  b     <- fit$para[1:4]
  Sigma <- fit$Sigma[1:4, 1:4]
  n     <- Sigma[1, 1] / fit$sd[1]^2                        # n used by this fit
  V     <- Sigma / n
  X     <- cbind(1, rbind(0, diag(3)))                      # rows = visits 1-4
  eta    <- drop(X %*% b)
  se_eta <- sqrt(diag(X %*% V %*% t(X)))
  rho    <- tanh(eta / 2)                                   # = (e^eta - 1)/(e^eta + 1)
  stopifnot(isTRUE(all.equal(unname(rho), unname(fit$rho))))
  rho_est_combined[i, ]   <<- rho
  rho_se_combined[i, ]    <<- (1 - rho^2) / 2 * se_eta
  rho_lower_combined[i, ] <<- tanh((eta - 1.96 * se_eta) / 2)
  rho_upper_combined[i, ] <<- tanh((eta + 1.96 * se_eta) / 2)
  n_unadj[i]              <<- n
}

for (i in seq_along(metabolites)) {
  met <- metabolites[i]
  if (i %% 100 == 0) cat(i, "/", length(metabolites), "\n")
  dl <- make_list(met)

  if (method[met] == "MAR") {
    fit <- newton_longitudinal_mar_reduced_hybrid(dl)
    if (fit$converged) {
      store_fit(i, fit); method_unadj[i] <- "MAR"
      next
    }
    cat("  unadjusted MAR fit failed for", met, "(", fit$fail_reason, ") -> MCAR\n")
  }
  fit <- newton_longitudinal_mcar_hybrid(dl)
  if (fit$converged) {
    store_fit(i, fit)
    spearman_unadj[i, ] <- fit$standard_spearman
    method_unadj[i]       <- if (method[met] == "MAR") "MCAR_mismatch" else unname(method[met])
  }
}

cat("\nMethod, adjusted vs unadjusted:\n")
print(table(adjusted = method, unadjusted = method_unadj, useNA = "ifany"))
cat("Max |FRM rho - sample Spearman| (MCAR fits):",
    round(max(abs(rho_est_combined - spearman_unadj), na.rm = TRUE), 4), "\n")

save(rho_est_combined, rho_se_combined, rho_lower_combined, rho_upper_combined,
     n_unadj, method_unadj, spearman_unadj, file = 'unadjusted_results.RData')
