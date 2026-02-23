
load('combined_metabolite_results.RData')

result_df_HT <- data.frame(cov_rho_est_combined)
result_df_HT$p_val_b2_0 <- NA
result_df_HT$p_val_b2_b3 <- NA
result_df_HT$p_val_overall_trend <- NA
result_df_HT$p_val_b_race_0 <- NA


#######
#H0: beta_2 = 0
b2_est <- cov_beta_est_combined[,2]
b2_sd_est <- cov_sd_beta_est_combined[,2]
z_stat_b2 <- (b2_est)/ (b2_sd_est)
p_value_b2_0 <- 2 * (1 - pnorm(abs(z_stat_b2)))
summary(p_value_b2_0)
result_df_HT$p_val_b2_0 <- p_value_b2_0


#######
#H0: beta_race = 0
b_race_est <- cov_beta_est_combined[,9]
b_race_sd_est <- cov_sd_beta_est_combined[,9]
z_stat_b_race <- (b_race_est)/ (b_race_sd_est)
p_value_b_race_0 <- 2 * (1 - pnorm(abs(z_stat_b_race)))
result_df_HT$p_val_b_race_0 <- p_value_b_race_0
summary(p_value_b_race_0)



#### H0: b2 = 0
res_t2 <- result_df_HT[,c(1:5)]
res_t2_adj <- res_t2
res_t2_adj <- res_t2_adj[res_t2_adj$p_val_b2_0 < 0.2, ]
res_t2_adj$p_val_b2_0 <- res_t2_adj$p_val_b2_0 * nrow(res_t2_adj)
#728 metabolites had p_value less than 0.2
#after multiple testing adjustment, 1 metabolite is significant
rownames(res_t2_adj)[which((res_t2_adj$p_val_b2_0) < 0.05)]#[1] "_192.1021-1.72"
res_t2_adj[which((res_t2_adj$p_val_b2_0) < 0.05),] #p-value (adjusted): 0.0351


#### H0: b_race = 0
res_race <- result_df_HT[,c(1:4, 8)]
res_race_adj <- res_race
res_race_adj <- res_race_adj[res_race_adj$p_val_b_race_0 < 0.2, ] #742 of them had p_value less than 0.2
res_race_adj$p_val_b_race_0<- res_race_adj$p_val_b_race_0 * nrow(res_race_adj)
rownames(res_race_adj)[which((res_race_adj$p_val_b_race_0) < 0.05)] #[1] "_826.5561-6.02"
res_race_adj[which((res_race_adj$p_val_b_race_0) < 0.05),] #p-value (adjusted): 0.0496


