#combine the results of MAR and MCAR

#load MAR results (only ran for the ones violating MCAR in the check), removing the ones that failed to converge
load('Anxiety_MAR_Hybrid_Results.RData')

#get the idx for the ones that converge
idx_converge <- which(!is.na(hybrid_rho_est_mar[,1])) #length 85, 85 converged under MAR framework
cov_rho_est_MAR <- hybrid_rho_est_mar[idx_converge, ]
cov_beta_est_MAR <- hybrid_beta_est_mar[idx_converge, ]
cov_sd_beta_est_MAR <- hybrid_sd_beta_est_mar[idx_converge, ]
cov_Sigma_list_MAR <- hybrid_Sigma_list_mar[idx_converge]
cov_sample_sizes_MAR <- hybrid_sample_size_mar[idx_converge, ]

save(cov_rho_est_MAR, cov_beta_est_MAR, cov_sd_beta_est_MAR, cov_Sigma_list_MAR,cov_sample_sizes_MAR, file = 'MAR_metabolite_results.RData')

#Load MCAR results (ran for all metabolites)
load('Anxiety_MCAR_Hybrid_Results.RData')
MAR_metabolites <- rownames(cov_rho_est_MAR)
MCAR_metabolites <- rownames(hybrid_rho_est)[-which(rownames(hybrid_rho_est) %in% MAR_metabolites)]
idx_MCAR <- which(rownames(hybrid_rho_est) %in% MCAR_metabolites) #length 2310

cov_rho_est_MCAR <- hybrid_rho_est[idx_MCAR, ]
cov_beta_est_MCAR <- hybrid_beta_est[idx_MCAR, ]
cov_sd_beta_est_MCAR <- hybrid_sd_beta_est[idx_MCAR, ]
cov_Sigma_list_MCAR <- hybrid_Sigma_list[idx_MCAR]
cov_sample_sizes_MCAR <- hybrid_sample_size[idx_MCAR, ]

save(cov_rho_est_MCAR, cov_beta_est_MCAR, cov_sd_beta_est_MCAR, cov_Sigma_list_MCAR,cov_sample_sizes_MCAR, file = 'MCAR_metabolite_results.RData')

####COMBINE MCAR and MAR RESULTS

cov_rho_est_combined <- rbind(cov_rho_est_MAR, cov_rho_est_MCAR)
cov_beta_est_combined <- rbind(cov_beta_est_MAR, cov_beta_est_MCAR)
cov_sd_beta_est_combined <- rbind(cov_sd_beta_est_MAR, cov_sd_beta_est_MCAR)
cov_Sigma_list_combined <- c(cov_Sigma_list_MAR, cov_Sigma_list_MCAR)
cov_sample_size_combined <- rbind(cov_sample_sizes_MAR, cov_sample_sizes_MCAR)

save(cov_rho_est_combined, cov_beta_est_combined, cov_sd_beta_est_combined, cov_Sigma_list_combined, cov_sample_size_combined, file = 'combined_metabolite_results.RData')
