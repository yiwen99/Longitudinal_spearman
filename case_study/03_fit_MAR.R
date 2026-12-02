# Covariate-adjusted UWGEE (MAR, monotone missing pattern) for the metabolites
# flagged by the MCAR check, adjusting for smoking, alcohol use, race (triplet
# indicators) and BMI (triplet average).

source('functions_UWGEE_MAR.R')

data_long <- read.csv('raw_analysis_data.csv')

load('MCAR_check_results.RData')
metabolite_measures_MAR <- MCAR_check_failed_metabolites

data_long <- data_long[data_long$Sample %in% metabolite_measures_MAR,]

# ---- monotone missing pattern
# set observations after the first missing visit to NA
convert_to_monotone_pattern_na <- function(data_long) {

  cat("Converting data to monotone missing pattern (NA approach)...\n")

  subjects <- unique(data_long$SID)
  samples <- unique(data_long$Sample)

  total_observations <- nrow(data_long)
  observations_set_na <- 0
  subjects_affected <- 0

  data_long_monotone <- data_long

  for(sample_id in samples) {
    sample_data <- data_long[data_long$Sample == sample_id, ]

    sample_subjects <- unique(sample_data$SID)

    for(subj_id in sample_subjects) {
      subj_indices <- which(data_long_monotone$Sample == sample_id & data_long_monotone$SID == subj_id)
      subj_data <- data_long_monotone[subj_indices, ]

      if(nrow(subj_data) == 0) next

      order_idx <- order(subj_data$timepoint)
      subj_data <- subj_data[order_idx, ]
      subj_indices <- subj_indices[order_idx]

      has_complete_data <- !is.na(subj_data$Value) & !is.na(subj_data$TotalAnxietyScore)

      first_missing <- which(!has_complete_data)

      if(length(first_missing) > 0) {
        first_missing_tp <- min(subj_data$timepoint[first_missing])

        later_timepoints <- subj_data$timepoint > first_missing_tp

        if(any(later_timepoints)) {
          subjects_affected <- subjects_affected + 1

          later_indices <- subj_indices[later_timepoints]

          if(length(later_indices) > 0) {
            observations_set_na <- observations_set_na + length(later_indices)
            data_long_monotone$Value[later_indices] <- NA
            data_long_monotone$TotalAnxietyScore[later_indices] <- NA
          }
        }
      }
    }
  }

  cat("Monotone conversion completed (NA approach):\n")
  cat("  Total observations:", total_observations, "\n")
  cat("  Observations set to NA:", observations_set_na, "\n")
  cat("  Subjects affected:", subjects_affected, "\n")
  cat("  Proportion set to NA:", round(observations_set_na / total_observations, 3), "\n")

  return(data_long_monotone)
}

validate_monotone_pattern <- function(data_long) {

  cat("Validating monotone pattern...\n")

  subjects <- unique(data_long$SID)
  samples <- unique(data_long$Sample)

  violations <- 0
  total_subjects <- 0

  for(sample_id in samples) {
    sample_data <- data_long[data_long$Sample == sample_id, ]
    sample_subjects <- unique(sample_data$SID)

    for(subj_id in sample_subjects) {
      total_subjects <- total_subjects + 1
      subj_data <- sample_data[sample_data$SID == subj_id, ]

      if(nrow(subj_data) == 0) next

      subj_data <- subj_data[order(subj_data$timepoint), ]

      has_complete_data <- !is.na(subj_data$Value) & !is.na(subj_data$TotalAnxietyScore)

      first_missing <- which(!has_complete_data)
      if(length(first_missing) > 0) {
        first_missing_pos <- min(first_missing)
        if(first_missing_pos < length(has_complete_data)) {
          later_complete <- any(has_complete_data[(first_missing_pos + 1):length(has_complete_data)])
          if(later_complete) {
            violations <- violations + 1
          }
        }
      }
    }
  }

  cat("Monotone pattern validation:\n")
  cat("  Total subject-sample combinations:", total_subjects, "\n")
  cat("  Monotone violations:", violations, "\n")
  cat("  Proportion following monotone pattern:", round(1 - violations / total_subjects, 3), "\n")

  return(violations == 0)
}

cat("Analyzing original data pattern:\n")
is_monotone_original <- validate_monotone_pattern(data_long)

if(!is_monotone_original) {
  cat("\nConverting to monotone pattern...\n")
  data_long <- convert_to_monotone_pattern_na(data_long)
  is_monotone_after <- validate_monotone_pattern(data_long)

  if(is_monotone_after) {
    cat("\nData successfully converted to monotone pattern!\n")
  } else {
    cat("\nWARNING: Data still has monotone violations after conversion!\n")
  }
} else {
  cat("\nData already follows monotone pattern!\n")
}

# ---- results storage
# 4 time + 6 binary indicators + 1 continuous = 11 beta parameters, 5 gamma parameters
hybrid_beta_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 11)
rownames(hybrid_beta_est_mar) <- metabolite_measures_MAR
colnames(hybrid_beta_est_mar) <- c('beta1', 'beta2', 'beta3', 'beta4',
                                    'smoking_all_have', 'smoking_mixed',
                                    'ETOH_all_have', 'ETOH_mixed',
                                    'race_all_have', 'race_mixed',
                                    'BMI_avg')

hybrid_sd_beta_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 11)
rownames(hybrid_sd_beta_est_mar) <- metabolite_measures_MAR
colnames(hybrid_sd_beta_est_mar) <- colnames(hybrid_beta_est_mar)

hybrid_gamma_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 5)
rownames(hybrid_gamma_est_mar) <- metabolite_measures_MAR
colnames(hybrid_gamma_est_mar) <- c('alpha0_shared_intercept', 'alpha1_shared_u', 'alpha2_shared_v',
                                    'delta2_t2_intercept', 'delta3_t3_intercept')

hybrid_sd_gamma_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 5)
rownames(hybrid_sd_gamma_est_mar) <- metabolite_measures_MAR
colnames(hybrid_sd_gamma_est_mar) <- c('alpha0_shared_intercept', 'alpha1_shared_u', 'alpha2_shared_v',
                                       'delta2_t2_intercept', 'delta3_t3_intercept')

hybrid_Sigma_list_mar <- vector("list", length = length(metabolite_measures_MAR))
names(hybrid_Sigma_list_mar) <- metabolite_measures_MAR

hybrid_rho_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(hybrid_rho_est_mar) <- metabolite_measures_MAR
colnames(hybrid_rho_est_mar) <- c('t1', 't2', 't3', 't4')

hybrid_Spearman_corr_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(hybrid_Spearman_corr_mar) <- metabolite_measures_MAR
colnames(hybrid_Spearman_corr_mar) <- c('t1', 't2', 't3', 't4')

hybrid_missing_rates_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(hybrid_missing_rates_mar) <- metabolite_measures_MAR
colnames(hybrid_missing_rates_mar) <- c('t1', 't2', 't3', 't4')

hybrid_sample_size_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(hybrid_sample_size_mar) <- metabolite_measures_MAR
colnames(hybrid_sample_size_mar) <- c('t1', 't2', 't3', 't4')

row_counts_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4,
                         dimnames = list(metabolite_measures_MAR, c('t1', 't2', 't3', 't4')))
fail_reason_mar <- setNames(rep(NA_character_, length(metabolite_measures_MAR)),
                            metabolite_measures_MAR)

# ---- fit each metabolite
for(i in 1:length(metabolite_measures_MAR)){
  print(i)
  print(metabolite_measures_MAR[i])

  data_long_used <- data_long[data_long$Sample == metabolite_measures_MAR[i], ]

  data_tp1 <- data_long_used[data_long_used$timepoint == 1, ]
  data_tp2 <- data_long_used[data_long_used$timepoint == 2, ]
  data_tp3 <- data_long_used[data_long_used$timepoint == 3, ]
  data_tp4 <- data_long_used[data_long_used$timepoint == 4, ]

  if(nrow(data_tp1) < 10) {
    cat("Skipping metabolite", metabolite_measures_MAR[i], "- insufficient data\n")
    next
  }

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

  row_counts_mar[i, ] <- c(nrow(data_tp1_cov), nrow(data_tp2_cov),
                           nrow(data_tp3_cov), nrow(data_tp4_cov))

  binary_cov_used <- binary_covariate_matrix[complete.cases(full_covariate_matrix), ]
  continuous_cov_used <- continuous_covariate_matrix[complete.cases(full_covariate_matrix), , drop = FALSE]

  continuous_cov_used$BMI <- scale(continuous_cov_used$BMI)

  res_hybrid_mar <- newton_longitudinal_mar_reduced_hybrid(
    data_list = df_used_cov,
    binary_covariates = binary_cov_used,
    continuous_covariates = continuous_cov_used,
    use_full_sw = TRUE
  )

  if(res_hybrid_mar$converged){
    hybrid_sample_size_mar[i, ] <- res_hybrid_mar$sample_sizes

    n_beta_hybrid <- 11
    hybrid_beta_est_mar[i, ] <- res_hybrid_mar$para[1:n_beta_hybrid]
    if(!is.null(res_hybrid_mar$sd)) {
      hybrid_sd_beta_est_mar[i, ] <- res_hybrid_mar$sd[1:n_beta_hybrid]
    }

    print('HYBRID COVARIATES - MAR')
    print(hybrid_beta_est_mar[i, ])
    if(!is.null(res_hybrid_mar$sd)) {
      print(hybrid_sd_beta_est_mar[i, ])
    }

    hybrid_gamma_est_mar[i, ] <- res_hybrid_mar$para[(n_beta_hybrid+1):(n_beta_hybrid+5)]
    if(!is.null(res_hybrid_mar$sd)) {
      hybrid_sd_gamma_est_mar[i, ] <- res_hybrid_mar$sd[(n_beta_hybrid+1):(n_beta_hybrid+5)]
    }

    if(!is.null(res_hybrid_mar$Sigma)) {
      hybrid_Sigma_list_mar[[i]] <- res_hybrid_mar$Sigma
    }
    hybrid_rho_est_mar[i, ] <- res_hybrid_mar$rho
    if(!is.null(res_hybrid_mar$standard_spearman)) {
      hybrid_Spearman_corr_mar[i, ] <- res_hybrid_mar$standard_spearman
    }
    if(!is.null(res_hybrid_mar$missing_rates)) {
      hybrid_missing_rates_mar[i, ] <- res_hybrid_mar$missing_rates
    }
  } else {
    fail_reason_mar[i] <- res_hybrid_mar$fail_reason
    cat("\n!!! Model did not converge for", metabolite_measures_MAR[i],
        "(", res_hybrid_mar$fail_reason, ") !!!\n\n")
  }
}

save(hybrid_beta_est_mar, hybrid_sd_beta_est_mar, hybrid_gamma_est_mar, hybrid_sd_gamma_est_mar,
     hybrid_Sigma_list_mar, hybrid_rho_est_mar, hybrid_Spearman_corr_mar,
     hybrid_missing_rates_mar, hybrid_sample_size_mar,
     row_counts_mar, fail_reason_mar,
     file = 'MAR_results.RData')

cat("\nMetabolites with unequal rows per visit:",
    sum(apply(row_counts_mar, 1, function(r) length(unique(r[!is.na(r)])) > 1)), "\n")
cat("Failed fits by reason:\n"); print(table(fail_reason_mar, useNA = "no"))
