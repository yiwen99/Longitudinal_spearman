#Categorical Indicators for Binary, Averaging for Continuous - hybrid approach for different type of covariates
source('MCAR_Functions_indicator_new_reference.R')

#Load data
data_long <- read.csv('raw_analysis_data.csv')
metabolite_measures <- unique(data_long$Sample) 

#######################
## SUMMARY OF RESULTS 
#######################
# For binary covariates: 2 parameters each (all_have, mixed)
# For continuous covariates: 1 parameter each
# Reference level: all_lack

# Beta estimates matrix
# Time parameters: beta1, beta2, beta3, beta4 (4 cols)
# Binary parameters: smoking_all_have, smoking_mixed, ETOH_all_have, ETOH_mixed,
#                   race_all_have, race_mixed (6 cols)
# Continuous parameters: BMI (1 col)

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



for(i in 1:length(metabolite_measures)){
  print(i)
  print(metabolite_measures[i])
  
  data_long_used <- data_long[data_long$Sample == metabolite_measures[i], ]
  
  # Extract data by timepoint
  data_tp1 <- data_long_used[data_long_used$timepoint == 1, ]
  data_tp2 <- data_long_used[data_long_used$timepoint == 2, ]
  data_tp3 <- data_long_used[data_long_used$timepoint == 3, ]
  data_tp4 <- data_long_used[data_long_used$timepoint == 4, ]
  
  # Extract outcome variables
  u1 <- data_tp1$Value
  v1 <- data_tp1$TotalAnxietyScore
  
  u2 <- data_tp2$Value
  v2 <- data_tp2$TotalAnxietyScore
  
  u3 <- data_tp3$Value
  v3 <- data_tp3$TotalAnxietyScore
  
  u4 <- data_tp4$Value
  v4 <- data_tp4$TotalAnxietyScore
  
  df_used <- list(u1 = u1, v1 = v1,
                  u2 = u2, v2 = v2,
                  u3 = u3, v3 = v3,
                  u4 = u4, v4 = v4)
  
  ###################
  ## PREPARE COVARIATES 
  ###################
  
  # Extract covariates from tp1 data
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
  
  # Create full covariate matrix to check for missing values
  full_covariate_matrix <- cbind(
    SID = data_tp1$SID,
    binary_covariate_matrix,
    continuous_covariate_matrix
  )
  
  # Identify SIDs with missing covariate values
  SID_cov_missing <- data_tp1$SID[which(!complete.cases(full_covariate_matrix))]
  
  # Remove subjects with missing covariates
  data_tp1_cov <- data_tp1[!data_tp1$SID %in% SID_cov_missing, ]
  data_tp2_cov <- data_tp2[!data_tp2$SID %in% SID_cov_missing, ]
  data_tp3_cov <- data_tp3[!data_tp3$SID %in% SID_cov_missing, ]
  data_tp4_cov <- data_tp4[!data_tp4$SID %in% SID_cov_missing, ]
  
  # Extract outcome variables after removing missing covariates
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
  
  # Prepare final covariate matrices (complete cases only)
  binary_cov_used <- binary_covariate_matrix[complete.cases(full_covariate_matrix), ]
  continuous_cov_used <- continuous_covariate_matrix[complete.cases(full_covariate_matrix), , drop = FALSE]
  
  # Standardize continuous covariates (optional but recommended)
  continuous_cov_used$BMI <- scale(continuous_cov_used$BMI)
  
  ###################
  ## FIT MODEL
  ###################
  
  res_hybrid <- newton_longitudinal_mcar_hybrid(
    data_list = df_used_cov,
    binary_covariates = binary_cov_used,
    continuous_covariates = continuous_cov_used
  )
  
  ######################
  # GATHER RESULTS
  ######################
  if(res_hybrid$converged){
    hybrid_beta_est[i, ] <- res_hybrid$para
    hybrid_sd_beta_est[i, ] <- res_hybrid$sd
    hybrid_Sigma_list[[i]] <- res_hybrid$Sigma
    hybrid_rho_est[i, ] <- res_hybrid$rho
    hybrid_Spearman_corr[i, ] <- res_hybrid$standard_spearman
    hybrid_sample_size[i, ] <- res_hybrid$sample_sizes
    
    # Print results for this metabolite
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

# Save results
save(hybrid_beta_est, hybrid_sd_beta_est, hybrid_Sigma_list, 
     hybrid_rho_est, hybrid_Spearman_corr, hybrid_sample_size,
     file = 'Anxiety_MCAR_Hybrid_Results.RData')




