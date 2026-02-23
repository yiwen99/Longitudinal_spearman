# MAR Application with Hybrid Covariate Approach
# Categorical Indicators for Binary Covariates (smoking, ETOH, race)
# Averaging for Continuous Covariates (BMI)

source('MAR_Functions_indicator_new_reference.R')

data_long <- read.csv('raw_analysis_data.csv')

load('Anxiety_MCAR_check_failed_metabolites.RData')
metabolite_measures_MAR <- MCAR_check_failed_metabolites

data_long <- data_long[data_long$Sample %in% metabolite_measures_MAR,]


convert_to_monotone_pattern_new <- function(data_long) {
  
  # Get unique subjects and samples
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
      
      # Check for missing values in Value or TotalAnxietyScore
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
  
  
  return(data_long_monotone)
}


data_long <- convert_to_monotone_pattern_new(data_long)



beta_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(beta_est_mar) <- metabolite_measures_MAR
colnames(beta_est_mar) <- c('beta1', 'beta2', 'beta3', 'beta4')

sd_beta_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(sd_beta_est_mar) <- metabolite_measures_MAR
colnames(sd_beta_est_mar) <- c('beta1', 'beta2', 'beta3', 'beta4')

gamma_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 5)
rownames(gamma_est_mar) <- metabolite_measures_MAR
colnames(gamma_est_mar) <- c('alpha0_shared_intercept', 'alpha1_shared_u', 'alpha2_shared_v', 
                             'delta2_t2_intercept', 'delta3_t3_intercept')

sd_gamma_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 5)
rownames(sd_gamma_est_mar) <- metabolite_measures_MAR
colnames(sd_gamma_est_mar) <- c('alpha0_shared_intercept', 'alpha1_shared_u', 'alpha2_shared_v', 
                                'delta2_t2_intercept', 'delta3_t3_intercept')

Sigma_list_mar <- vector("list", length = length(metabolite_measures_MAR))
names(Sigma_list_mar) <- metabolite_measures_MAR

rho_est_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(rho_est_mar) <- metabolite_measures_MAR
colnames(rho_est_mar) <- c('t1', 't2', 't3', 't4')

Spearman_corr_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(Spearman_corr_mar) <- metabolite_measures_MAR
colnames(Spearman_corr_mar) <- c('t1', 't2', 't3', 't4')

missing_rates_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(missing_rates_mar) <- metabolite_measures_MAR
colnames(missing_rates_mar) <- c('t1', 't2', 't3', 't4')

sample_size_mar <- matrix(NA, nrow = length(metabolite_measures_MAR), ncol = 4)
rownames(sample_size_mar) <- metabolite_measures_MAR
colnames(sample_size_mar) <- c('t1', 't2', 't3', 't4')


# Beta estimates: 4 time + 6 binary indicators (3 covariates × 2 each) + 1 continuous = 11 parameters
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


for(i in 1:length(metabolite_measures_MAR)){
  print(i)
  print(metabolite_measures_MAR[i])
  
  data_long_used <- data_long[data_long$Sample == metabolite_measures_MAR[i], ]
  
  # Extract data by timepoint
  data_tp1 <- data_long_used[data_long_used$timepoint == 1, ]
  data_tp2 <- data_long_used[data_long_used$timepoint == 2, ]
  data_tp3 <- data_long_used[data_long_used$timepoint == 3, ]
  data_tp4 <- data_long_used[data_long_used$timepoint == 4, ]
  
  # Check if we have sufficient data for MAR analysis
  if(nrow(data_tp1) < 10) {
    cat("skip metabolite", metabolite_measures_MAR[i], "- insufficient data\n")
    next
  }
  
  ###################
  ## NO COVARIATES (MAR)
  ###################
  
  u1 <- data_tp1$Value
  v1 <- data_tp1$TotalAnxietyScore
  
  u2 <- data_tp2$Value
  v2 <- data_tp2$TotalAnxietyScore
  
  u3 <- data_tp3$Value
  v3 <- data_tp3$TotalAnxietyScore
  
  u4 <- data_tp4$Value
  v4 <- data_tp4$TotalAnxietyScore
  
  df_used_mar <- list(u1 = u1, v1 = v1,
                      u2 = u2, v2 = v2,
                      u3 = u3, v3 = v3,
                      u4 = u4, v4 = v4)
  
  
  ###################
  ## WITH COVARIATES
  ###################
  
  # BINARY covariates: smoking, ETOH, race
  # CONTINUOUS covariates: BMI
  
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
  
  df_used_cov <- list(u1 = u1_cov, v1 = v1_cov,
                      u2 = u2_cov, v2 = v2_cov,
                      u3 = u3_cov, v3 = v3_cov,
                      u4 = u4_cov, v4 = v4_cov)
  

  binary_cov_used <- binary_covariate_matrix[complete.cases(full_covariate_matrix), ]
  continuous_cov_used <- continuous_covariate_matrix[complete.cases(full_covariate_matrix), , drop = FALSE]
  
  # standardize continuous covariates
  continuous_cov_used$BMI <- scale(continuous_cov_used$BMI)
  
  
  res_hybrid_mar <- newton_longitudinal_mar_reduced_hybrid(
    data_list = df_used_cov,
    binary_covariates = binary_cov_used,
    continuous_covariates = continuous_cov_used,
    use_full_sw = TRUE
  )
  
  
  if(res_hybrid_mar$converged){
    hybrid_sample_size_mar[i, ] <- res_hybrid_mar$sample_sizes
    
    # Extract beta parameters (11 total: 4 time + 6 binary indicators + 1 continuous)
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
    
    # Extract gamma parameters (5 parameters)
    hybrid_gamma_est_mar[i, ] <- res_hybrid_mar$para[(n_beta_hybrid+1):(n_beta_hybrid+5)]
    if(!is.null(res_hybrid_mar$sd)) {
      hybrid_sd_gamma_est_mar[i, ] <- res_hybrid_mar$sd[(n_beta_hybrid+1):(n_beta_hybrid+5)]
    }
    
    # Print gamma interpretation for first metabolite
    if(i == 1 && !is.null(res_hybrid_mar$gamma_interpretation)) {
      cat("\nReduced Gamma Model Interpretation:\n")
      for(param_name in names(res_hybrid_mar$gamma_interpretation)) {
        cat("  ", param_name, ":", res_hybrid_mar$gamma_interpretation[[param_name]], "\n")
      }
      cat("\n")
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
    cat("\n!!! Model did not converge for", metabolite_measures_MAR[i], "!!!\n\n")
  }
}

# Save results
save(hybrid_beta_est_mar, hybrid_sd_beta_est_mar, hybrid_gamma_est_mar, hybrid_sd_gamma_est_mar,
     hybrid_Sigma_list_mar, hybrid_rho_est_mar, hybrid_Spearman_corr_mar, 
     hybrid_missing_rates_mar, hybrid_sample_size_mar,
     file = 'Anxiety_MAR_Hybrid_Results.RData')

