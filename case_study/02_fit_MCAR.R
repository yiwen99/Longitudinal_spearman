# Covariate-adjusted UGEE for every metabolite (MCAR), adjusting for smoking,
# alcohol use, race (triplet indicators) and BMI (triplet average).

source('functions_UGEE_MCAR.R')

# columns: Sample, SID, timepoint, Value, TotalAnxietyScore,
#          CurrentlySmoking, CurrentETOH, Race, BMI
data_long <- read.csv('raw_analysis_data.csv')

metabolite_measures <- unique(data_long$Sample)

# ---- results storage
# 4 time + 6 binary indicators + 1 continuous = 11 parameters
hybrid_beta_est <- matrix(NA, nrow = length(metabolite_measures), ncol = 11)
rownames(hybrid_beta_est) <- metabolite_measures
colnames(hybrid_beta_est) <- c('beta1', 'beta2', 'beta3', 'beta4',
                                'smoking_all_have', 'smoking_mixed',
                                'ETOH_all_have', 'ETOH_mixed',
                                'race_all_have', 'race_mixed',
                                'BMI_avg')

hybrid_sd_beta_est <- matrix(NA, nrow = length(metabolite_measures), ncol = 11)
rownames(hybrid_sd_beta_est) <- metabolite_measures
colnames(hybrid_sd_beta_est) <- colnames(hybrid_beta_est)

hybrid_Sigma_list <- vector("list", length = length(metabolite_measures))
names(hybrid_Sigma_list) <- metabolite_measures

hybrid_rho_est <- matrix(NA, nrow = length(metabolite_measures), ncol = 4)
rownames(hybrid_rho_est) <- metabolite_measures
colnames(hybrid_rho_est) <- c('t1', 't2', 't3', 't4')

hybrid_Spearman_corr <- matrix(NA, nrow = length(metabolite_measures), ncol = 4)
rownames(hybrid_Spearman_corr) <- metabolite_measures
colnames(hybrid_Spearman_corr) <- c('t1', 't2', 't3', 't4')

hybrid_sample_size <- matrix(NA, nrow = length(metabolite_measures), ncol = 4)
rownames(hybrid_sample_size) <- metabolite_measures
colnames(hybrid_sample_size) <- c('t1', 't2', 't3', 't4')

row_counts <- matrix(NA, nrow = length(metabolite_measures), ncol = 4,
                     dimnames = list(metabolite_measures, c('t1', 't2', 't3', 't4')))
converged_mcar <- setNames(rep(NA, length(metabolite_measures)), metabolite_measures)

# ---- fit each metabolite
for(i in 1:length(metabolite_measures)){
  print(i)
  print(metabolite_measures[i])

  data_long_used <- data_long[data_long$Sample == metabolite_measures[i], ]

  data_tp1 <- data_long_used[data_long_used$timepoint == 1, ]
  data_tp2 <- data_long_used[data_long_used$timepoint == 2, ]
  data_tp3 <- data_long_used[data_long_used$timepoint == 3, ]
  data_tp4 <- data_long_used[data_long_used$timepoint == 4, ]

  # covariates from visit 1
  binary_covariate_matrix <- data.frame(
    currently_smoking = as.numeric(as.factor(data_tp1$CurrentlySmoking)) - 1,  # 1=Yes, 0=No
    current_ETOH = as.numeric(as.factor(data_tp1$CurrentETOH)) - 1,            # 1=Yes, 0=No
    race = as.numeric(as.factor(data_tp1$Race)) - 1                            # 1=White, 0=Black
  )

  continuous_covariate_matrix <- data.frame(
    BMI = data_tp1$BMI
  )

  full_covariate_matrix <- cbind(
    SID = data_tp1$SID,
    binary_covariate_matrix,
    continuous_covariate_matrix
  )

  # drop subjects with missing covariates
  SID_cov_missing <- data_tp1$SID[which(!complete.cases(full_covariate_matrix))]

  data_tp1_cov <- data_tp1[!data_tp1$SID %in% SID_cov_missing, ]
  data_tp2_cov <- data_tp2[!data_tp2$SID %in% SID_cov_missing, ]
  data_tp3_cov <- data_tp3[!data_tp3$SID %in% SID_cov_missing, ]
  data_tp4_cov <- data_tp4[!data_tp4$SID %in% SID_cov_missing, ]

  u1_cov <- data_tp1_cov$Value
  v1_cov <- data_tp1_cov$TotalAnxietyScore

  u2_cov <- data_tp2_cov$Value
  v2_cov <- data_tp2_cov$TotalAnxietyScore

  u3_cov <- data_tp3_cov$Value
  v3_cov <- data_tp3_cov$TotalAnxietyScore

  u4_cov <- data_tp4_cov$Value
  v4_cov <- data_tp4_cov$TotalAnxietyScore

  # SIDs let the function align visits by subject
  df_used_cov <- list(u1 = u1_cov, v1 = v1_cov,
                      u2 = u2_cov, v2 = v2_cov,
                      u3 = u3_cov, v3 = v3_cov,
                      u4 = u4_cov, v4 = v4_cov,
                      sid1 = data_tp1_cov$SID, sid2 = data_tp2_cov$SID,
                      sid3 = data_tp3_cov$SID, sid4 = data_tp4_cov$SID)

  row_counts[i, ] <- c(nrow(data_tp1_cov), nrow(data_tp2_cov),
                       nrow(data_tp3_cov), nrow(data_tp4_cov))

  binary_cov_used <- binary_covariate_matrix[complete.cases(full_covariate_matrix), ]
  continuous_cov_used <- continuous_covariate_matrix[complete.cases(full_covariate_matrix), , drop = FALSE]

  continuous_cov_used$BMI <- scale(continuous_cov_used$BMI)

  res_hybrid <- newton_longitudinal_mcar_hybrid(
    data_list = df_used_cov,
    binary_covariates = binary_cov_used,
    continuous_covariates = continuous_cov_used
  )

  converged_mcar[i] <- res_hybrid$converged
  if(res_hybrid$converged){
    hybrid_beta_est[i, ] <- res_hybrid$para
    hybrid_sd_beta_est[i, ] <- res_hybrid$sd
    hybrid_Sigma_list[[i]] <- res_hybrid$Sigma
    hybrid_rho_est[i, ] <- res_hybrid$rho
    hybrid_Spearman_corr[i, ] <- res_hybrid$standard_spearman
    hybrid_sample_size[i, ] <- res_hybrid$sample_sizes

    cat("\n--- Results for", metabolite_measures[i], "---\n")
    cat("Converged in", res_hybrid$iter, "iterations\n")
    cat("\nParameter estimates:\n")
    print(round(res_hybrid$para, 4))
    cat("\nStandard errors:\n")
    print(round(res_hybrid$sd, 4))
    cat("\nRho estimates:\n")
    print(round(res_hybrid$rho, 4))
    cat("\n")
  } else {
    cat("\n!!! Model did not converge for", metabolite_measures[i], "!!!\n\n")
  }
}

save(hybrid_beta_est, hybrid_sd_beta_est, hybrid_Sigma_list,
     hybrid_rho_est, hybrid_Spearman_corr, hybrid_sample_size,
     row_counts, converged_mcar,
     file = 'MCAR_results.RData')

cat("\nMetabolites with unequal rows per visit:",
    sum(apply(row_counts, 1, function(r) length(unique(r[!is.na(r)])) > 1)), "\n")
cat("Non-converged fits:", sum(!converged_mcar, na.rm = TRUE), "\n")
