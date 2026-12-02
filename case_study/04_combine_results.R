# Combine MAR results (metabolites flagged by the MCAR check) with MCAR results
# (all other metabolites). `method` records which model each result comes from.

# Flagged metabolites whose MAR fit did not converge:
#   TRUE  = use their MCAR estimates
#   FALSE = exclude them
fallback_to_MCAR <- TRUE

#### MAR results
load('MAR_results.RData')
MAR_attempted <- rownames(hybrid_rho_est_mar)
idx_converge  <- which(!is.na(hybrid_rho_est_mar[, 1]))
MAR_metabolites <- MAR_attempted[idx_converge]
MAR_failed      <- setdiff(MAR_attempted, MAR_metabolites)

cat("MAR: attempted", length(MAR_attempted), "| converged", length(MAR_metabolites),
    "| failed", length(MAR_failed), "\n")
if (exists("fail_reason_mar")) print(table(fail_reason_mar, useNA = "no"))
if (exists("row_counts_mar"))
  cat("MAR metabolites with unequal rows per visit:",
      sum(apply(row_counts_mar, 1, function(r) length(unique(r[!is.na(r)])) > 1)), "\n")

cov_rho_est_MAR      <- hybrid_rho_est_mar[idx_converge, , drop = FALSE]
cov_beta_est_MAR     <- hybrid_beta_est_mar[idx_converge, , drop = FALSE]
cov_sd_beta_est_MAR  <- hybrid_sd_beta_est_mar[idx_converge, , drop = FALSE]
cov_Sigma_list_MAR   <- hybrid_Sigma_list_mar[idx_converge]
cov_sample_sizes_MAR <- hybrid_sample_size_mar[idx_converge, , drop = FALSE]

save(cov_rho_est_MAR, cov_beta_est_MAR, cov_sd_beta_est_MAR, cov_Sigma_list_MAR,
     cov_sample_sizes_MAR, MAR_failed, file = 'MAR_metabolite_results.RData')

#### MCAR results
load('MCAR_results.RData')
all_metabolites <- rownames(hybrid_rho_est)
excluded <- if (fallback_to_MCAR) MAR_metabolites else MAR_attempted
MCAR_metabolites <- setdiff(all_metabolites, excluded)
idx_MCAR <- match(MCAR_metabolites, all_metabolites)

if (exists("row_counts"))
  cat("MCAR metabolites with unequal rows per visit:",
      sum(apply(row_counts, 1, function(r) length(unique(r[!is.na(r)])) > 1)), "\n")
cat("MCAR: non-converged fits (all metabolites):", sum(is.na(hybrid_rho_est[, 1])), "\n")
if (fallback_to_MCAR)
  cat("MAR fits that failed and fall back to MCAR:", length(MAR_failed), "\n")

cov_rho_est_MCAR      <- hybrid_rho_est[idx_MCAR, , drop = FALSE]
cov_beta_est_MCAR     <- hybrid_beta_est[idx_MCAR, , drop = FALSE]
cov_sd_beta_est_MCAR  <- hybrid_sd_beta_est[idx_MCAR, , drop = FALSE]
cov_Sigma_list_MCAR   <- hybrid_Sigma_list[idx_MCAR]
cov_sample_sizes_MCAR <- hybrid_sample_size[idx_MCAR, , drop = FALSE]

save(cov_rho_est_MCAR, cov_beta_est_MCAR, cov_sd_beta_est_MCAR, cov_Sigma_list_MCAR,
     cov_sample_sizes_MCAR, file = 'MCAR_metabolite_results.RData')

#### combine
cov_rho_est_combined     <- rbind(cov_rho_est_MAR, cov_rho_est_MCAR)
cov_beta_est_combined    <- rbind(cov_beta_est_MAR, cov_beta_est_MCAR)
cov_sd_beta_est_combined <- rbind(cov_sd_beta_est_MAR, cov_sd_beta_est_MCAR)
cov_Sigma_list_combined  <- c(cov_Sigma_list_MAR, cov_Sigma_list_MCAR)
cov_sample_size_combined <- rbind(cov_sample_sizes_MAR, cov_sample_sizes_MCAR)

method <- setNames(c(rep("MAR", length(MAR_metabolites)),
                     ifelse(MCAR_metabolites %in% MAR_failed, "MCAR_fallback", "MCAR")),
                   rownames(cov_rho_est_combined))
stopifnot(!any(duplicated(rownames(cov_rho_est_combined))))
cat("\nCombined results:\n"); print(table(method))

save(cov_rho_est_combined, cov_beta_est_combined, cov_sd_beta_est_combined,
     cov_Sigma_list_combined, cov_sample_size_combined, method,
     file = 'combined_results.RData')
