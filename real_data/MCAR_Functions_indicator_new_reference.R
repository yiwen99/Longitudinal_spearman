#Averaging for Continuous, Categorical Indicators for Binary
# Reference level: all_lack (instead of mixed) for easier later steps

library(MASS)
library(numDeriv)
library(Rcpp)

# Averaging for continuous covariates, categorical indicators for binary covariates
cppFunction('
List newton_loop_mcar_cpp(List u_data, List v_data, List obs_data,
                         NumericMatrix Z_binary, 
                         NumericMatrix Z_continuous,
                         NumericVector beta) {
  
  int n_timepoints = u_data.size();
  int n = as<NumericVector>(u_data[0]).size();
  int npara = beta.size();
  NumericVector U(npara);
  NumericMatrix Wr(npara, npara);
  
  // Initialize
  for(int p = 0; p < npara; p++) {
    U[p] = 0.0;
    for(int q = 0; q < npara; q++) {
      Wr(p, q) = 0.0;
    }
  }
  
  // Helper function for tie handling
  auto phi_with_ties = [](double ua, double ub, double va, double vb) -> double {
    if(ua < ub && va < vb) return 1.0;
    else if(ua > ub || va > vb) return 0.0;
    else return 0.5;
  };
  
  
  int n_theoretical_combinations = (n * (n-1) * (n-2)) / 6;
  
  // Calculate number of binary indicator parameters
  // For each binary covariate, we create 2 indicators (all_have, mixed)
  // Reference group is "all_lack"
  int n_binary_cols = Z_binary.ncol();
  int n_binary_params = n_binary_cols * 2;  // 2 indicators per binary variable
  int n_continuous_cols = Z_continuous.ncol();
  
  // Triple nested loop over all combinations
  for(int i = 0; i < n-2; i++) {
    for(int j = i+1; j < n-1; j++) {
      for(int k = j+1; k < n; k++) {
        
        // Count how many timepoints have complete data for this triplet
        int n_complete_times = 0;
        LogicalVector time_complete(n_timepoints);
        
        for(int t = 0; t < n_timepoints; t++) {
          NumericVector obs_t = as<NumericVector>(obs_data[t]);
          bool complete = obs_t[i] && obs_t[j] && obs_t[k];
          time_complete[t] = complete;
          if(complete) n_complete_times++;
        }
        
        // Skip this triplet if no complete timepoints
        if(n_complete_times == 0) continue;
        
        // Compute observed phi values for available timepoints
        NumericVector fi(n_timepoints);
        NumericVector hi(n_timepoints);
        NumericMatrix Di(n_timepoints, npara);
        NumericVector Vi_diag(n_timepoints);
        
        for(int t = 0; t < n_timepoints; t++) {
          if(!time_complete[t]) {
            fi[t] = 0.0;
            hi[t] = 0.0;
            Vi_diag[t] = 0.0;
            for(int p = 0; p < npara; p++) {
              Di(t, p) = 0.0;
            }
            continue;
          }
          
          NumericVector u_t = as<NumericVector>(u_data[t]);
          NumericVector v_t = as<NumericVector>(v_data[t]);
          
          // Compute phi values for this timepoint
          double f1 = phi_with_ties(u_t[j], u_t[i], v_t[k], v_t[i]);
          double f2 = phi_with_ties(u_t[k], u_t[i], v_t[j], v_t[i]);
          double f3 = phi_with_ties(u_t[i], u_t[j], v_t[k], v_t[j]);
          double f4 = phi_with_ties(u_t[k], u_t[j], v_t[i], v_t[j]);
          double f5 = phi_with_ties(u_t[i], u_t[k], v_t[j], v_t[k]);
          double f6 = phi_with_ties(u_t[j], u_t[k], v_t[i], v_t[k]);
          fi[t] = (f1 + f2 + f3 + f4 + f5 + f6) / 6.0;
          
          // beta1 + beta_t (for t > 0)
          double linear_pred = beta[0]; // Baseline beta1
          if(t > 0) {
              linear_pred += beta[t]; // Add deviation for timepoints 2,3,4
          }
          
          // Add binary covariate effects as categorical indicators
          int covar_start_idx = n_timepoints;
          if(n_binary_cols > 0) {
            for(int c = 0; c < n_binary_cols; c++) {
              
              bool all_have = (Z_binary(i, c) == 1) && (Z_binary(j, c) == 1) && (Z_binary(k, c) == 1);
              
              bool all_lack = (Z_binary(i, c) == 0) && (Z_binary(j, c) == 0) && (Z_binary(k, c) == 0);
              
              bool mixed = !all_have && !all_lack;
              
              // Reference group: all_lack (all_have = 0 and mixed = 0)
              // Add effect for all_have indicator
              if(all_have) {
                linear_pred += beta[covar_start_idx + c * 2];
              }
              // Add effect for mixed indicator
              if(mixed) {
                linear_pred += beta[covar_start_idx + c * 2 + 1];
              }
              // If all_lack: both indicators = 0 (reference)
            }
          }
          
          // Add continuous covariate effects using average
          int continuous_start_idx = covar_start_idx + n_binary_params;
          if(n_continuous_cols > 0) {
            for(int c = 0; c < n_continuous_cols; c++) {
              double covar_avg = (Z_continuous(i, c) + Z_continuous(j, c) + Z_continuous(k, c)) / 3.0;
              linear_pred += beta[continuous_start_idx + c] * covar_avg;
            }
          }
          
          // Expected value: formula from paper
          double exp_lp = exp(linear_pred);
          hi[t] = (2.0 * exp_lp + 1.0) / (6.0 * (exp_lp + 1.0));
          
          // Variance
          double variance = hi[t] * (1.0 - hi[t]);
          Vi_diag[t] = 1.0 / variance;
          
          // Derivatives
          double denom = 6.0 * (exp_lp + 1.0) * (exp_lp + 1.0);
          double base_deriv = exp_lp / denom;
          
          // Initialize derivatives
          for(int p = 0; p < npara; p++) {
            Di(t, p) = 0.0;
          }
          
          // Derivative w.r.t. beta1 (baseline)
          Di(t, 0) = base_deriv;
          
          // Derivative w.r.t. beta_t (deviation)
          if(t > 0) {
            Di(t, t) = base_deriv;
          }
          
          // Derivatives w.r.t. BINARY covariate indicators
          if(n_binary_cols > 0) {
            for(int c = 0; c < n_binary_cols; c++) {
              bool all_have = (Z_binary(i, c) == 1) && (Z_binary(j, c) == 1) && (Z_binary(k, c) == 1);
              bool all_lack = (Z_binary(i, c) == 0) && (Z_binary(j, c) == 0) && (Z_binary(k, c) == 0);
              bool mixed = !all_have && !all_lack;
              
              // Derivative w.r.t. all_have indicator
              if(all_have) {
                Di(t, covar_start_idx + c * 2) = base_deriv;
              }
              // Derivative w.r.t. mixed indicator
              if(mixed) {
                Di(t, covar_start_idx + c * 2 + 1) = base_deriv;
              }
            }
          }
          
          // Derivatives w.r.t. CONTINUOUS covariates
          if(n_continuous_cols > 0) {
            for(int c = 0; c < n_continuous_cols; c++) {
              double covar_avg = (Z_continuous(i, c) + Z_continuous(j, c) + Z_continuous(k, c)) / 3.0;
              Di(t, continuous_start_idx + c) = base_deriv * covar_avg;
            }
          }
        }
        
        
        for(int t = 0; t < n_timepoints; t++) {
          if(!time_complete[t]) continue;
          
          double diff = fi[t] - hi[t];
          for(int l = 0; l < npara; l++) {
            U[l] += Di(t, l) * Vi_diag[t] * diff;
            for(int m = 0; m < npara; m++) {
              Wr(l, m) += Di(t, l) * Vi_diag[t] * Di(t, m);
            }
          }
        }
      }
    }
  }
  
  List result;
  result["U"] = U;
  result["Wr"] = Wr;
  result["n_combinations"] = n_theoretical_combinations;
  return result;
}
')

# cpp function for SW estimator
cppFunction('
NumericMatrix compute_sw_mcar_cpp(List u_data, List v_data, List obs_data,
                                 NumericMatrix Z_binary,
                                 NumericMatrix Z_continuous,
                                 NumericVector beta) {
  
  int n_timepoints = u_data.size();
  int n = as<NumericVector>(u_data[0]).size();
  int npara = beta.size();
  NumericMatrix Sigma_U(npara, npara);
  
  // Initialize
  for(int p = 0; p < npara; p++) {
    for(int q = 0; q < npara; q++) {
      Sigma_U(p, q) = 0.0;
    }
  }
  
  auto phi_with_ties = [](double ua, double ub, double va, double vb) -> double {
    if(ua < ub && va < vb) return 1.0;
    else if(ua > ub || va > vb) return 0.0;
    else return 0.5;
  };
  
  int n_binary_cols = Z_binary.ncol();
  int n_binary_params = n_binary_cols * 2;
  int n_continuous_cols = Z_continuous.ncol();
  
  // Main loop for SW estimator
  for(int i = 0; i < n; i++) {
    
    NumericVector Ui(npara);
    for(int p = 0; p < npara; p++) {
      Ui[p] = 0.0;
    }
    
    // Loop over all pairs (j,k) where j != i, k != i, j < k
    for(int j = 0; j < n; j++) {
      if(j == i) continue;
      for(int k = j+1; k < n; k++) {
        if(k == i) continue;
        
        int n_complete_times = 0;
        LogicalVector time_complete(n_timepoints);
        
        for(int t = 0; t < n_timepoints; t++) {
          NumericVector obs_t = as<NumericVector>(obs_data[t]);
          bool complete = obs_t[i] && obs_t[j] && obs_t[k];
          time_complete[t] = complete;
          if(complete) n_complete_times++;
        }
        
        if(n_complete_times == 0) continue;
        
        // Compute contributions for available timepoints
        for(int t = 0; t < n_timepoints; t++) {
          if(!time_complete[t]) continue;
          
          NumericVector u_t = as<NumericVector>(u_data[t]);
          NumericVector v_t = as<NumericVector>(v_data[t]);
          
          double f1 = phi_with_ties(u_t[j], u_t[i], v_t[k], v_t[i]);
          double f2 = phi_with_ties(u_t[k], u_t[i], v_t[j], v_t[i]);
          double f3 = phi_with_ties(u_t[i], u_t[j], v_t[k], v_t[j]);
          double f4 = phi_with_ties(u_t[k], u_t[j], v_t[i], v_t[j]);
          double f5 = phi_with_ties(u_t[i], u_t[k], v_t[j], v_t[k]);
          double f6 = phi_with_ties(u_t[j], u_t[k], v_t[i], v_t[k]);
          double fi = (f1 + f2 + f3 + f4 + f5 + f6) / 6.0;
          
        
          double linear_pred = beta[0];
          if(t > 0) {
              linear_pred += beta[t];
          }
          
          // Binary covariates
          int covar_start_idx = n_timepoints;
          if(n_binary_cols > 0) {
            for(int c = 0; c < n_binary_cols; c++) {
              bool all_have = (Z_binary(i, c) == 1) && (Z_binary(j, c) == 1) && (Z_binary(k, c) == 1);
              bool all_lack = (Z_binary(i, c) == 0) && (Z_binary(j, c) == 0) && (Z_binary(k, c) == 0);
              bool mixed = !all_have && !all_lack;
              
              if(all_have) {
                linear_pred += beta[covar_start_idx + c * 2];
              }
              if(mixed) {
                linear_pred += beta[covar_start_idx + c * 2 + 1];
              }
            }
          }
          
          // Continuous covariates
          int continuous_start_idx = covar_start_idx + n_binary_params;
          if(n_continuous_cols > 0) {
            for(int c = 0; c < n_continuous_cols; c++) {
              double covar_avg = (Z_continuous(i, c) + Z_continuous(j, c) + Z_continuous(k, c)) / 3.0;
              linear_pred += beta[continuous_start_idx + c] * covar_avg;
            }
          }
          
          double exp_lp = exp(linear_pred);
          double hi = (2.0 * exp_lp + 1.0) / (6.0 * (exp_lp + 1.0));
          double Vi = 1.0 / (hi * (1.0 - hi));
          
          // Compute derivatives
          double denom = 6.0 * (exp_lp + 1.0) * (exp_lp + 1.0);
          double base_deriv = exp_lp / denom;
          NumericVector Di(npara);
          
          for(int p = 0; p < npara; p++) {
            Di[p] = 0.0;
          }
          
          Di[0] = base_deriv;
          if(t > 0) {
            Di[t] = base_deriv;
          }
          
          // Binary derivatives
          if(n_binary_cols > 0) {
            for(int c = 0; c < n_binary_cols; c++) {
              bool all_have = (Z_binary(i, c) == 1) && (Z_binary(j, c) == 1) && (Z_binary(k, c) == 1);
              bool all_lack = (Z_binary(i, c) == 0) && (Z_binary(j, c) == 0) && (Z_binary(k, c) == 0);
              bool mixed = !all_have && !all_lack;
              
              if(all_have) {
                Di[covar_start_idx + c * 2] = base_deriv;
              }
              if(mixed) {
                Di[covar_start_idx + c * 2 + 1] = base_deriv;
              }
            }
          }
          
          // Continuous derivatives
          if(n_continuous_cols > 0) {
            for(int c = 0; c < n_continuous_cols; c++) {
              double covar_avg = (Z_continuous(i, c) + Z_continuous(j, c) + Z_continuous(k, c)) / 3.0;
              Di[continuous_start_idx + c] = base_deriv * covar_avg;
            }
          }
          
          // Update Ui
          double diff = fi - hi;
          for(int l = 0; l < npara; l++) {
            Ui[l] += Di[l] * Vi * diff;
          }
        }
      }
    }
    
    // Normalize by theoretical C(n-1,2)
    double n_choose_2 = (n-1) * (n-2) / 2.0;
    for(int l = 0; l < npara; l++) {
      Ui[l] /= n_choose_2;
    }
    
    // Update Sigma_U
    for(int l = 0; l < npara; l++) {
      for(int m = 0; m < npara; m++) {
        Sigma_U(l, m) += Ui[l] * Ui[m] / (n - 1.0);
      }
    }
  }
  
  return Sigma_U;
}
')

# matrix inversion function
matrix_inverse <- function(A) {
  tryCatch({
    solve(A)
  }, error = function(e) {
    return(NULL)
  })
}


newton_longitudinal_mcar_hybrid <- function(data_list, 
                                            binary_covariates = NULL, 
                                            continuous_covariates = NULL, 
                                            eps = 1e-6, 
                                            max_iter = 50) {
  
  # Extract timepoint structure
  timepoint_names <- names(data_list)
  u_names <- timepoint_names[grepl("^u", timepoint_names)]
  v_names <- timepoint_names[grepl("^v", timepoint_names)]
  
  u_numbers <- as.numeric(gsub("u", "", u_names))
  v_numbers <- as.numeric(gsub("v", "", v_names))
  n_timepoints <- max(c(u_numbers, v_numbers))
  
  if(length(u_numbers) != length(v_numbers) || length(u_numbers) != n_timepoints) {
    stop("Mismatch in number of u and v timepoints or missing consecutive timepoints")
  }
  
  # Extract data
  u_data <- list()
  v_data <- list()
  obs_data <- list()
  
  n <- 0
  for(t in 1:n_timepoints) {
    u_t <- data_list[[paste0("u", t)]]
    v_t <- data_list[[paste0("v", t)]]
    n <- max(n, length(u_t), length(v_t))
  }
  
  pad_vector <- function(x, target_length) {
    if(length(x) < target_length) {
      c(x, rep(NA, target_length - length(x)))
    } else {
      x
    }
  }
  
  for(t in 1:n_timepoints) {
    u_t <- pad_vector(data_list[[paste0("u", t)]], n)
    v_t <- pad_vector(data_list[[paste0("v", t)]], n)
    
    obs_t <- !is.na(u_t) & !is.na(v_t)
    
    u_t[is.na(u_t)] <- 0
    v_t[is.na(v_t)] <- 0
    
    u_data[[t]] <- u_t
    v_data[[t]] <- v_t
    obs_data[[t]] <- obs_t
  }
  
  # Setup binary covariates
  if(is.null(binary_covariates)) {
    Z_binary <- matrix(0, nrow = n, ncol = 0)
    n_binary_cols <- 0
    binary_names <- NULL
  } else {
    Z_binary <- as.matrix(binary_covariates)
    if(nrow(Z_binary) != n) {
      stop("Binary covariate matrix must have same number of rows as maximum data length")
    }
    n_binary_cols <- ncol(Z_binary)
    binary_names <- colnames(Z_binary)
    if(is.null(binary_names)) {
      binary_names <- paste0("BinaryCovar", 1:n_binary_cols)
    }
  }
  
  # Setup continuous covariates
  if(is.null(continuous_covariates)) {
    Z_continuous <- matrix(0, nrow = n, ncol = 0)
    n_continuous_cols <- 0
    continuous_names <- NULL
  } else {
    Z_continuous <- as.matrix(continuous_covariates)
    if(nrow(Z_continuous) != n) {
      stop("Continuous covariate matrix must have same number of rows as maximum data length")
    }
    n_continuous_cols <- ncol(Z_continuous)
    continuous_names <- colnames(Z_continuous)
    if(is.null(continuous_names)) {
      continuous_names <- paste0("ContinuousCovar", 1:n_continuous_cols)
    }
  }
  
  # Calculate number of parameters
  # Time: m (beta1, beta2, ..., betam)
  # Binary: 2 indicators per binary variable (all_have, all_lack)
  # Continuous: 1 parameter per continuous variable
  n_binary_params <- n_binary_cols * 2
  npara <- n_timepoints + n_binary_params + n_continuous_cols
  para <- rep(0, npara)
  
  # Newton-Raphson iteration
  loop <- 1
  iter <- 0
  converge <- 0
  
  while(loop == 1) {
    result <- newton_loop_mcar_cpp(u_data, v_data, obs_data, 
                                   Z_binary, Z_continuous, para)
    U <- result$U
    Wr <- result$Wr
    n_combinations <- result$n_combinations
    
    det_Wr <- det(Wr)
    if (!is.na(Wr[1,1]) & (Wr[1,1] != Inf) & (abs(det_Wr) > 1e-5)) {
      
      Wr_inv <- matrix_inverse(Wr)
      if(is.null(Wr_inv)) {
        loop <- 0
        converge <- 0
        break
      }
      
      para_new <- para + Wr_inv %*% U
      if(sqrt(sum((para_new - para)^2)) < eps) {
        loop <- 0
        converge <- 1
      }
      para <- para_new
      iter <- iter + 1
      if(iter > max_iter) {
        cat("Not Converged!\n")
        loop <- 0
        converge <- 0
      }
      
    } else {
      loop <- 0
      converge <- 0
    }
  }
  
  # Compute standard errors if converged
  if(converge == 0) {
    return(list(para = rep(0, npara), sd = rep(0, npara), iter = 0, converged = FALSE))
  } else {
    B <- Wr / n_combinations
    
    Sigma_U <- compute_sw_mcar_cpp(u_data, v_data, obs_data, 
                                   Z_binary, Z_continuous, para)
    
    B_inv <- matrix_inverse(B)
    if(is.null(B_inv)) {
      return(list(para = rep(0, npara), sd = rep(0, npara), iter = 0, converged = FALSE))
    }
    
    Sigma_para <- 9 * B_inv %*% Sigma_U %*% t(B_inv)
    sd_para <- sqrt(diag(Sigma_para) / n)
    
    # Convert beta to rho for each timepoint
    rho_estimates <- numeric(n_timepoints)
    rho_estimates[1] <- (exp(para[1]) - 1) / (exp(para[1]) + 1)
    for(t in 2:n_timepoints) {
      combined_beta <- para[1] + para[t]
      rho_estimates[t] <- (exp(combined_beta) - 1) / (exp(combined_beta) + 1)
    }
    
    # Compute standard Spearman correlations for comparison
    standard_spearman <- numeric(n_timepoints)
    spearman_pvalues <- numeric(n_timepoints)
    spearman_n <- numeric(n_timepoints)
    
    for(t in 1:n_timepoints) {
      complete_cases <- obs_data[[t]]
      if(sum(complete_cases) >= 3) {
        u_complete <- u_data[[t]][complete_cases]
        v_complete <- v_data[[t]][complete_cases]
        
        cor_test <- cor.test(u_complete, v_complete, method = "spearman", exact = FALSE)
        standard_spearman[t] <- cor_test$estimate
        spearman_pvalues[t] <- cor_test$p.value
        spearman_n[t] <- sum(complete_cases)
      } else {
        standard_spearman[t] <- NA
        spearman_pvalues[t] <- NA
        spearman_n[t] <- sum(complete_cases)
      }
    }
    
    # Create parameter names
    para_names <- c("beta1_baseline", paste0("beta", 2:n_timepoints, "_deviation"))
    
    # Add binary covariate names (2 indicators per binary variable)
    if(n_binary_cols > 0) {
      for(b in 1:n_binary_cols) {
        para_names <- c(para_names, 
                       paste0("beta_", binary_names[b], "_all_have"),
                       paste0("beta_", binary_names[b], "_all_lack"))
      }
    }
    
    # Add continuous covariate names
    if(n_continuous_cols > 0) {
      para_names <- c(para_names, paste0("beta_", continuous_names))
    }
    
    names(para) <- para_names
    names(sd_para) <- para_names
    names(rho_estimates) <- paste0("rho_t", 1:n_timepoints)
    names(standard_spearman) <- paste0("spearman_t", 1:n_timepoints)
    names(spearman_pvalues) <- paste0("spearman_p_t", 1:n_timepoints)
    names(spearman_n) <- paste0("spearman_n_t", 1:n_timepoints)
    
    sample_sizes <- sapply(1:n_timepoints, function(t) sum(obs_data[[t]]))
    names(sample_sizes) <- paste0("n_t", 1:n_timepoints)
    
    return(list(
      para = para,
      sd = sd_para,
      iter = iter,
      converged = TRUE,
      rho = rho_estimates,
      standard_spearman = standard_spearman,
      spearman_pvalues = spearman_pvalues,
      spearman_n = spearman_n,
      Sigma = Sigma_para,
      timepoints = n_timepoints,
      n_binary_covariates = n_binary_cols,
      n_continuous_covariates = n_continuous_cols,
      binary_names = binary_names,
      continuous_names = continuous_names,
      total_combinations = n_combinations,
      sample_sizes = sample_sizes
    ))
  }
}
