library(MASS)
library(numDeriv)
library(Rcpp)

#Averaging for Continuous, Categorical Indicators for Binary
# Reference level: all_lack (instead of mixed) for easier later steps

cppFunction('
List newton_loop_mar_reduced_cpp(NumericVector u1, NumericVector v1, LogicalVector obs1,
                                NumericVector u2, NumericVector v2, LogicalVector obs2,
                                NumericVector u3, NumericVector v3, LogicalVector obs3,
                                NumericVector u4, NumericVector v4, LogicalVector obs4,
                                NumericMatrix Z_binary,
                                NumericMatrix Z_continuous,
                                NumericVector beta, NumericVector gamma) {
  
  int n = u1.size(); // Maximum sample size
  int npara_beta = beta.size();
  int npara_gamma = gamma.size(); // Should be 5 for reduced model
  int npara = npara_beta + npara_gamma;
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
  
  // Extract reduced gamma parameters
  double alpha0 = gamma[0];  // Shared intercept effect
  double alpha1 = gamma[1];  // Shared u coefficient
  double alpha2 = gamma[2];  // Shared v coefficient
  double delta2 = gamma[3];  // t=2 specific intercept adjustment
  double delta3 = gamma[4];  // t=3 specific intercept adjustment
  
  // Calculate covariate parameter structure
  int n_binary_cols = Z_binary.ncol();
  int n_binary_params = n_binary_cols * 2;  // 2 indicators per binary variable
  int n_continuous_cols = Z_continuous.ncol();
  
  // Triple nested loop over all combinations
  for(int i = 0; i < n-2; i++) {
    for(int j = i+1; j < n-1; j++) {
      for(int k = j+1; k < n; k++) {
        
        // Count how many timepoints have complete data for this triplet
        int n_complete_times = 0;
        LogicalVector time_complete(4);
        
        for(int t = 0; t < 4; t++) {
          bool complete = false;
          if(t == 0) complete = obs1[i] && obs1[j] && obs1[k];
          else if(t == 1) complete = obs2[i] && obs2[j] && obs2[k];
          else if(t == 2) complete = obs3[i] && obs3[j] && obs3[k];
          else if(t == 3) complete = obs4[i] && obs4[j] && obs4[k];
          
          time_complete[t] = complete;
          if(complete) n_complete_times++;
        }
        
        // Skip this triplet if no complete timepoints
        if(n_complete_times == 0) continue;
        
        // Compute observed phi values for available timepoints
        NumericVector fi(4 + 3); // 4 timepoints + 3 missing indicators
        NumericVector hi(4 + 3);
        NumericMatrix Di(npara, 4 + 3);
        NumericVector Vi_diag(4 + 3);
        NumericVector delta_diag(4 + 3);
        
        // Initialize
        for(int t = 0; t < 7; t++) {
          fi[t] = 0.0;
          hi[t] = 0.0;
          Vi_diag[t] = 0.0;
          delta_diag[t] = 0.0;
          for(int p = 0; p < npara; p++) {
            Di(p, t) = 0.0;
          }
        }
        
        for(int t = 0; t < 4; t++) {
          if(!time_complete[t]) {
            continue;
          }
          
          // Get the appropriate vectors for this timepoint
          NumericVector u_t, v_t;
          if(t == 0) { u_t = u1; v_t = v1; }
          else if(t == 1) { u_t = u2; v_t = v2; }
          else if(t == 2) { u_t = u3; v_t = v3; }
          else { u_t = u4; v_t = v4; }
          
          // Compute phi values for this timepoint
          double f1 = phi_with_ties(u_t[j], u_t[i], v_t[k], v_t[i]);
          double f2 = phi_with_ties(u_t[k], u_t[i], v_t[j], v_t[i]);
          double f3 = phi_with_ties(u_t[i], u_t[j], v_t[k], v_t[j]);
          double f4 = phi_with_ties(u_t[k], u_t[j], v_t[i], v_t[j]);
          double f5 = phi_with_ties(u_t[i], u_t[k], v_t[j], v_t[k]);
          double f6 = phi_with_ties(u_t[j], u_t[k], v_t[i], v_t[k]);
          fi[t] = (f1 + f2 + f3 + f4 + f5 + f6) / 6.0;
          
          //beta1 + beta_t (for t > 0)
          double linear_pred = beta[0]; // Baseline beta1
          if(t > 0) {
              linear_pred += beta[t]; // Add deviation for timepoints 2,3,4
          }
          
          // Add binary covariate effects as categorical indicators
          int covar_start_idx = 4;  // After time parameters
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
          
          // Add continuous covariate effects as average
          int continuous_start_idx = covar_start_idx + n_binary_params;
          if(n_continuous_cols > 0) {
            for(int c = 0; c < n_continuous_cols; c++) {
              double covar_avg = (Z_continuous(i, c) + Z_continuous(j, c) + Z_continuous(k, c)) / 3.0;
              linear_pred += beta[continuous_start_idx + c] * covar_avg;
            }
          }
          
          // Expected value
          double exp_lp = exp(linear_pred);
          hi[t] = (2.0 * exp_lp + 1.0) / (6.0 * (exp_lp + 1.0));
          
          // Variance
          double variance = hi[t] * (1.0 - hi[t]);
          Vi_diag[t] = 1.0 / variance;
          
          // Compute inverse probability weights with reduced parameterization
          double weight = 1.0;
          if(t > 0) {
            // For MAR, compute cumulative probability
            double cum_prob = 1.0;
            for(int s = 1; s <= t; s++) {
              // Reduced missing model for timepoint s
              double intercept_adj = 0.0;
              if(s == 1) intercept_adj = delta2;
              else if(s == 2) intercept_adj = delta3;
              // s == 3 has intercept_adj = 0 (delta4 = 0)
              
              double prob_i = 1.0, prob_j = 1.0, prob_k = 1.0;
              
              // Use previous timepoint data for MAR
              if(s == 1) {
                prob_i = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[i] + alpha2 * v1[i])));
                prob_j = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[j] + alpha2 * v1[j])));
                prob_k = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[k] + alpha2 * v1[k])));
              } else if(s == 2) {
                prob_i = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[i] + alpha2 * v2[i])));
                prob_j = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[j] + alpha2 * v2[j])));
                prob_k = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[k] + alpha2 * v2[k])));
              } else if(s == 3) {
                prob_i = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[i] + alpha2 * v3[i])));
                prob_j = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[j] + alpha2 * v3[j])));
                prob_k = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[k] + alpha2 * v3[k])));
              }
              
              cum_prob *= (prob_i * prob_j * prob_k);
            }
            weight = 1.0 / cum_prob;
          }
          
          delta_diag[t] = weight;
          
          // Derivatives 
          double denom = 6.0 * (exp_lp + 1.0) * (exp_lp + 1.0);
          double base_deriv = exp_lp / denom;
          
          // Derivative w.r.t. beta1 (baseline) - affects all timepoints
          Di(0, t) = base_deriv;
          
          // Derivative w.r.t. beta_t (deviation) - only affects timepoint t > 0
          if(t > 0) {
            Di(t, t) = base_deriv;
          }
          
          // Derivatives w.r.t. BINARY covariate indicators
          if(n_binary_cols > 0) {
            for(int c = 0; c < n_binary_cols; c++) {
              bool all_have = (Z_binary(i, c) == 1) && (Z_binary(j, c) == 1) && (Z_binary(k, c) == 1);
              bool all_lack = (Z_binary(i, c) == 0) && (Z_binary(j, c) == 0) && (Z_binary(k, c) == 0);
              bool mixed = !all_have && !all_lack;
              
              
              if(all_have) {
                Di(covar_start_idx + c * 2, t) = base_deriv;
              }
              
              if(mixed) {
                Di(covar_start_idx + c * 2 + 1, t) = base_deriv;
              }
            }
          }
          
          // Derivatives w.r.t. CONTINUOUS covariates
          if(n_continuous_cols > 0) {
            for(int c = 0; c < n_continuous_cols; c++) {
              double covar_avg = (Z_continuous(i, c) + Z_continuous(j, c) + Z_continuous(k, c)) / 3.0;
              Di(continuous_start_idx + c, t) = base_deriv * covar_avg;
            }
          }
        }
        
        // Missing indicators (timepoints 2, 3, 4) with reduced parameterization
        for(int t = 1; t < 4; t++) {
          int miss_idx = 4 + (t-1); // Index in extended vector
          
          // Observed missing count
          fi[miss_idx] = (obs2[i] ? 1.0 : 0.0) + (obs2[j] ? 1.0 : 0.0) + (obs2[k] ? 1.0 : 0.0);
          if(t == 2) {
            fi[miss_idx] = (obs3[i] ? 1.0 : 0.0) + (obs3[j] ? 1.0 : 0.0) + (obs3[k] ? 1.0 : 0.0);
          } else if(t == 3) {
            fi[miss_idx] = (obs4[i] ? 1.0 : 0.0) + (obs4[j] ? 1.0 : 0.0) + (obs4[k] ? 1.0 : 0.0);
          }
          
          
          double intercept_adj = 0.0;
          if(t == 1) intercept_adj = delta2;
          else if(t == 2) intercept_adj = delta3;
          // t == 3 has intercept_adj = 0
          
          // Use previous timepoint data
          double prob_i = 1.0, prob_j = 1.0, prob_k = 1.0;
          
          if(t == 1) {
            prob_i = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[i] + alpha2 * v1[i])));
            prob_j = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[j] + alpha2 * v1[j])));
            prob_k = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[k] + alpha2 * v1[k])));
          } else if(t == 2) {
            prob_i = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[i] + alpha2 * v2[i])));
            prob_j = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[j] + alpha2 * v2[j])));
            prob_k = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[k] + alpha2 * v2[k])));
          } else if(t == 3) {
            prob_i = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[i] + alpha2 * v3[i])));
            prob_j = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[j] + alpha2 * v3[j])));
            prob_k = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[k] + alpha2 * v3[k])));
          }
          
          hi[miss_idx] = prob_i + prob_j + prob_k;
          double var_miss = prob_i * (1.0 - prob_i) + prob_j * (1.0 - prob_j) + prob_k * (1.0 - prob_k);
          Vi_diag[miss_idx] = 1.0 / var_miss;
          delta_diag[miss_idx] = 1.0;
          
          // Derivatives for reduced model
          // For each individual, derivative of 1/(1+exp(-x)) is exp(-x)/(1+exp(-x))^2
          double exp_i, exp_j, exp_k;
          if(t == 1) {
            exp_i = exp(-(alpha0 + intercept_adj + alpha1 * u1[i] + alpha2 * v1[i]));
            exp_j = exp(-(alpha0 + intercept_adj + alpha1 * u1[j] + alpha2 * v1[j]));
            exp_k = exp(-(alpha0 + intercept_adj + alpha1 * u1[k] + alpha2 * v1[k]));
          } else if(t == 2) {
            exp_i = exp(-(alpha0 + intercept_adj + alpha1 * u2[i] + alpha2 * v2[i]));
            exp_j = exp(-(alpha0 + intercept_adj + alpha1 * u2[j] + alpha2 * v2[j]));
            exp_k = exp(-(alpha0 + intercept_adj + alpha1 * u2[k] + alpha2 * v2[k]));
          } else {
            exp_i = exp(-(alpha0 + alpha1 * u3[i] + alpha2 * v3[i]));
            exp_j = exp(-(alpha0 + alpha1 * u3[j] + alpha2 * v3[j]));
            exp_k = exp(-(alpha0 + alpha1 * u3[k] + alpha2 * v3[k]));
          }
          
          double deriv_i = exp_i / ((1.0 + exp_i) * (1.0 + exp_i));
          double deriv_j = exp_j / ((1.0 + exp_j) * (1.0 + exp_j));
          double deriv_k = exp_k / ((1.0 + exp_k) * (1.0 + exp_k));
          
          // Derivative w.r.t. alpha0 (shared intercept)
          int gamma_start = npara_beta;
          Di(gamma_start, miss_idx) = deriv_i + deriv_j + deriv_k;
          
          // Derivative w.r.t. alpha1 (shared u coefficient)
          if(t == 1) {
            Di(gamma_start + 1, miss_idx) = deriv_i * u1[i] + deriv_j * u1[j] + deriv_k * u1[k];
          } else if(t == 2) {
            Di(gamma_start + 1, miss_idx) = deriv_i * u2[i] + deriv_j * u2[j] + deriv_k * u2[k];
          } else {
            Di(gamma_start + 1, miss_idx) = deriv_i * u3[i] + deriv_j * u3[j] + deriv_k * u3[k];
          }
          
          // Derivative w.r.t. alpha2 (shared v coefficient)
          if(t == 1) {
            Di(gamma_start + 2, miss_idx) = deriv_i * v1[i] + deriv_j * v1[j] + deriv_k * v1[k];
          } else if(t == 2) {
            Di(gamma_start + 2, miss_idx) = deriv_i * v2[i] + deriv_j * v2[j] + deriv_k * v2[k];
          } else {
            Di(gamma_start + 2, miss_idx) = deriv_i * v3[i] + deriv_j * v3[j] + deriv_k * v3[k];
          }
          
          // Derivative w.r.t. delta2 (t=2 specific intercept)
          if(t == 1) {
            Di(gamma_start + 3, miss_idx) = deriv_i + deriv_j + deriv_k;
          }
          
          // Derivative w.r.t. delta3 (t=3 specific intercept)
          if(t == 2) {
            Di(gamma_start + 4, miss_idx) = deriv_i + deriv_j + deriv_k;
          }
        }
        
        // Update U and Wr
        for(int t = 0; t < 7; t++) {
          if(Vi_diag[t] == 0.0) continue;
          
          double diff = fi[t] - hi[t];
          for(int l = 0; l < npara; l++) {
            U[l] += Di(l, t) * Vi_diag[t] * delta_diag[t] * diff;
            for(int m = 0; m < npara; m++) {
              Wr(l, m) += Di(l, t) * Vi_diag[t] * delta_diag[t] * Di(m, t);
            }
          }
        }
      }
    }
  }
  
  List result;
  result["U"] = U;
  result["Wr"] = Wr;
  return result;
}
')

# cpp function for SW estimator
cppFunction('
NumericMatrix compute_sw_mar_reduced_cpp(NumericVector u1, NumericVector v1, LogicalVector obs1,
                                         NumericVector u2, NumericVector v2, LogicalVector obs2,
                                         NumericVector u3, NumericVector v3, LogicalVector obs3,
                                         NumericVector u4, NumericVector v4, LogicalVector obs4,
                                         NumericMatrix Z_binary,
                                         NumericMatrix Z_continuous,
                                         NumericVector beta, NumericVector gamma) {
  
  int n = u1.size();
  int npara_beta = beta.size();
  int npara_gamma = gamma.size();
  int npara = npara_beta + npara_gamma;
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
  
  // Extract gamma parameters
  double alpha0 = gamma[0];
  double alpha1 = gamma[1];
  double alpha2 = gamma[2];
  double delta2 = gamma[3];
  double delta3 = gamma[4];
  
  int n_binary_cols = Z_binary.ncol();
  int n_binary_params = n_binary_cols * 2;
  int n_continuous_cols = Z_continuous.ncol();
  
  // Main loop for SW estimator
  for(int i = 0; i < n; i++) {
    
    NumericVector Ui(npara);
    for(int p = 0; p < npara; p++) {
      Ui[p] = 0.0;
    }
    
    int n_pairs_involving_i = 0;
    
    for(int j = 0; j < n; j++) {
      if(j == i) continue;
      for(int k = j+1; k < n; k++) {
        if(k == i) continue;
        
        // Count complete timepoints
        int n_complete_times = 0;
        LogicalVector time_complete(4);
        
        for(int t = 0; t < 4; t++) {
          bool complete = false;
          if(t == 0) complete = obs1[i] && obs1[j] && obs1[k];
          else if(t == 1) complete = obs2[i] && obs2[j] && obs2[k];
          else if(t == 2) complete = obs3[i] && obs3[j] && obs3[k];
          else if(t == 3) complete = obs4[i] && obs4[j] && obs4[k];
          
          time_complete[t] = complete;
          if(complete) n_complete_times++;
        }
        
        if(n_complete_times == 0) continue;
        n_pairs_involving_i++;
        
        // Compute contributions for available timepoints
        NumericVector fi(4 + 3);
        NumericVector hi(4 + 3);
        NumericMatrix Di(npara, 4 + 3);
        NumericVector Vi_diag(4 + 3);
        NumericVector delta_diag(4 + 3);
        
        // Initialize
        for(int t = 0; t < 7; t++) {
          fi[t] = 0.0;
          hi[t] = 0.0;
          Vi_diag[t] = 0.0;
          delta_diag[t] = 0.0;
          for(int p = 0; p < npara; p++) {
            Di(p, t) = 0.0;
          }
        }
        
        for(int t = 0; t < 4; t++) {
          if(!time_complete[t]) continue;
          
          NumericVector u_t, v_t;
          if(t == 0) { u_t = u1; v_t = v1; }
          else if(t == 1) { u_t = u2; v_t = v2; }
          else if(t == 2) { u_t = u3; v_t = v3; }
          else { u_t = u4; v_t = v4; }
          
          double f1 = phi_with_ties(u_t[j], u_t[i], v_t[k], v_t[i]);
          double f2 = phi_with_ties(u_t[k], u_t[i], v_t[j], v_t[i]);
          double f3 = phi_with_ties(u_t[i], u_t[j], v_t[k], v_t[j]);
          double f4 = phi_with_ties(u_t[k], u_t[j], v_t[i], v_t[j]);
          double f5 = phi_with_ties(u_t[i], u_t[k], v_t[j], v_t[k]);
          double f6 = phi_with_ties(u_t[j], u_t[k], v_t[i], v_t[k]);
          fi[t] = (f1 + f2 + f3 + f4 + f5 + f6) / 6.0;
          
          double linear_pred = beta[0];
          if(t > 0) {
            linear_pred += beta[t];
          }
          
          // Binary covariates (hybrid approach)
          int covar_start_idx = 4;
          if(n_binary_cols > 0) {
            for(int c = 0; c < n_binary_cols; c++) {
              bool all_have = (Z_binary(i, c) == 1) && (Z_binary(j, c) == 1) && (Z_binary(k, c) == 1);
              bool all_lack = (Z_binary(i, c) == 0) && (Z_binary(j, c) == 0) && (Z_binary(k, c) == 0);
              
              if(all_have) {
                linear_pred += beta[covar_start_idx + c * 2];
              }
              if(all_lack) {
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
          hi[t] = (2.0 * exp_lp + 1.0) / (6.0 * (exp_lp + 1.0));
          double variance = hi[t] * (1.0 - hi[t]);
          Vi_diag[t] = 1.0 / variance;
          
          // Compute weights
          double weight = 1.0;
          if(t > 0) {
            double cum_prob = 1.0;
            for(int s = 1; s <= t; s++) {
              double intercept_adj = 0.0;
              if(s == 1) intercept_adj = delta2;
              else if(s == 2) intercept_adj = delta3;
              
              double prob_i = 1.0, prob_j = 1.0, prob_k = 1.0;
              
              if(s == 1) {
                prob_i = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[i] + alpha2 * v1[i])));
                prob_j = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[j] + alpha2 * v1[j])));
                prob_k = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[k] + alpha2 * v1[k])));
              } else if(s == 2) {
                prob_i = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[i] + alpha2 * v2[i])));
                prob_j = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[j] + alpha2 * v2[j])));
                prob_k = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[k] + alpha2 * v2[k])));
              } else if(s == 3) {
                prob_i = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[i] + alpha2 * v3[i])));
                prob_j = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[j] + alpha2 * v3[j])));
                prob_k = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[k] + alpha2 * v3[k])));
              }
              
              cum_prob *= (prob_i * prob_j * prob_k);
            }
            weight = 1.0 / cum_prob;
          }
          
          delta_diag[t] = weight;
          
          // Derivatives
          double denom = 6.0 * (exp_lp + 1.0) * (exp_lp + 1.0);
          double base_deriv = exp_lp / denom;
          
          Di(0, t) = base_deriv;
          if(t > 0) {
            Di(t, t) = base_deriv;
          }
          
          // Binary covariate derivatives
          if(n_binary_cols > 0) {
            for(int c = 0; c < n_binary_cols; c++) {
              bool all_have = (Z_binary(i, c) == 1) && (Z_binary(j, c) == 1) && (Z_binary(k, c) == 1);
              bool all_lack = (Z_binary(i, c) == 0) && (Z_binary(j, c) == 0) && (Z_binary(k, c) == 0);
              
              if(all_have) {
                Di(covar_start_idx + c * 2, t) = base_deriv;
              }
              if(all_lack) {
                Di(covar_start_idx + c * 2 + 1, t) = base_deriv;
              }
            }
          }
          
          // Continuous covariate derivatives
          if(n_continuous_cols > 0) {
            for(int c = 0; c < n_continuous_cols; c++) {
              double covar_avg = (Z_continuous(i, c) + Z_continuous(j, c) + Z_continuous(k, c)) / 3.0;
              Di(continuous_start_idx + c, t) = base_deriv * covar_avg;
            }
          }
        }
        
        // Missing indicators
        for(int t = 1; t < 4; t++) {
          int miss_idx = 4 + (t-1);
          
          fi[miss_idx] = (obs2[i] ? 1.0 : 0.0) + (obs2[j] ? 1.0 : 0.0) + (obs2[k] ? 1.0 : 0.0);
          if(t == 2) {
            fi[miss_idx] = (obs3[i] ? 1.0 : 0.0) + (obs3[j] ? 1.0 : 0.0) + (obs3[k] ? 1.0 : 0.0);
          } else if(t == 3) {
            fi[miss_idx] = (obs4[i] ? 1.0 : 0.0) + (obs4[j] ? 1.0 : 0.0) + (obs4[k] ? 1.0 : 0.0);
          }
          
          double intercept_adj = 0.0;
          if(t == 1) intercept_adj = delta2;
          else if(t == 2) intercept_adj = delta3;
          
          double prob_i = 1.0, prob_j = 1.0, prob_k = 1.0;
          
          if(t == 1) {
            prob_i = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[i] + alpha2 * v1[i])));
            prob_j = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[j] + alpha2 * v1[j])));
            prob_k = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u1[k] + alpha2 * v1[k])));
          } else if(t == 2) {
            prob_i = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[i] + alpha2 * v2[i])));
            prob_j = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[j] + alpha2 * v2[j])));
            prob_k = 1.0 / (1.0 + exp(-(alpha0 + intercept_adj + alpha1 * u2[k] + alpha2 * v2[k])));
          } else {
            prob_i = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[i] + alpha2 * v3[i])));
            prob_j = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[j] + alpha2 * v3[j])));
            prob_k = 1.0 / (1.0 + exp(-(alpha0 + alpha1 * u3[k] + alpha2 * v3[k])));
          }
          
          hi[miss_idx] = prob_i + prob_j + prob_k;
          double var_miss = prob_i * (1.0 - prob_i) + prob_j * (1.0 - prob_j) + prob_k * (1.0 - prob_k);
          Vi_diag[miss_idx] = 1.0 / var_miss;
          delta_diag[miss_idx] = 1.0;
          
          // Derivatives
          double exp_i, exp_j, exp_k;
          if(t == 1) {
            exp_i = exp(-(alpha0 + intercept_adj + alpha1 * u1[i] + alpha2 * v1[i]));
            exp_j = exp(-(alpha0 + intercept_adj + alpha1 * u1[j] + alpha2 * v1[j]));
            exp_k = exp(-(alpha0 + intercept_adj + alpha1 * u1[k] + alpha2 * v1[k]));
          } else if(t == 2) {
            exp_i = exp(-(alpha0 + intercept_adj + alpha1 * u2[i] + alpha2 * v2[i]));
            exp_j = exp(-(alpha0 + intercept_adj + alpha1 * u2[j] + alpha2 * v2[j]));
            exp_k = exp(-(alpha0 + intercept_adj + alpha1 * u2[k] + alpha2 * v2[k]));
          } else {
            exp_i = exp(-(alpha0 + alpha1 * u3[i] + alpha2 * v3[i]));
            exp_j = exp(-(alpha0 + alpha1 * u3[j] + alpha2 * v3[j]));
            exp_k = exp(-(alpha0 + alpha1 * u3[k] + alpha2 * v3[k]));
          }
          
          double deriv_i = exp_i / ((1.0 + exp_i) * (1.0 + exp_i));
          double deriv_j = exp_j / ((1.0 + exp_j) * (1.0 + exp_j));
          double deriv_k = exp_k / ((1.0 + exp_k) * (1.0 + exp_k));
          
          int gamma_start = npara_beta;
          Di(gamma_start, miss_idx) = deriv_i + deriv_j + deriv_k;
          
          if(t == 1) {
            Di(gamma_start + 1, miss_idx) = deriv_i * u1[i] + deriv_j * u1[j] + deriv_k * u1[k];
            Di(gamma_start + 2, miss_idx) = deriv_i * v1[i] + deriv_j * v1[j] + deriv_k * v1[k];
          } else if(t == 2) {
            Di(gamma_start + 1, miss_idx) = deriv_i * u2[i] + deriv_j * u2[j] + deriv_k * u2[k];
            Di(gamma_start + 2, miss_idx) = deriv_i * v2[i] + deriv_j * v2[j] + deriv_k * v2[k];
          } else {
            Di(gamma_start + 1, miss_idx) = deriv_i * u3[i] + deriv_j * u3[j] + deriv_k * u3[k];
            Di(gamma_start + 2, miss_idx) = deriv_i * v3[i] + deriv_j * v3[j] + deriv_k * v3[k];
          }
          
          if(t == 1) {
            Di(gamma_start + 3, miss_idx) = deriv_i + deriv_j + deriv_k;
          }
          if(t == 2) {
            Di(gamma_start + 4, miss_idx) = deriv_i + deriv_j + deriv_k;
          }
        }
        
        // Update Ui
        for(int t = 0; t < 7; t++) {
          if(Vi_diag[t] == 0.0) continue;
          
          double diff = fi[t] - hi[t];
          for(int l = 0; l < npara; l++) {
            Ui[l] += Di(l, t) * Vi_diag[t] * delta_diag[t] * diff;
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


newton_longitudinal_mar_reduced_hybrid <- function(data_list, 
                                                    binary_covariates = NULL,
                                                    continuous_covariates = NULL,
                                                    eps = 1e-6, 
                                                    max_iter = 50, 
                                                    use_full_sw = TRUE) {
  
  # Extract data
  u1 <- data_list$u1
  v1 <- data_list$v1
  u2 <- data_list$u2
  v2 <- data_list$v2
  u3 <- data_list$u3
  v3 <- data_list$v3
  u4 <- data_list$u4
  v4 <- data_list$v4
  
  # Ensure vectors are same length
  n <- max(length(u1), length(u2), length(u3), length(u4))
  
  pad_vector <- function(x, target_length) {
    if(length(x) < target_length) {
      c(x, rep(NA, target_length - length(x)))
    } else {
      x
    }
  }
  
  u1 <- pad_vector(u1, n)
  v1 <- pad_vector(v1, n)
  u2 <- pad_vector(u2, n)
  v2 <- pad_vector(v2, n)
  u3 <- pad_vector(u3, n)
  v3 <- pad_vector(v3, n)
  u4 <- pad_vector(u4, n)
  v4 <- pad_vector(v4, n)
  
  # Create observation indicators
  obs1 <- !is.na(u1) & !is.na(v1)
  obs2 <- !is.na(u2) & !is.na(v2)
  obs3 <- !is.na(u3) & !is.na(v3)
  obs4 <- !is.na(u4) & !is.na(v4)
  
  # Replace NAs with 0 for computation
  u1[is.na(u1)] <- 0
  v1[is.na(v1)] <- 0
  u2[is.na(u2)] <- 0
  v2[is.na(v2)] <- 0
  u3[is.na(u3)] <- 0
  v3[is.na(v3)] <- 0
  u4[is.na(u4)] <- 0
  v4[is.na(v4)] <- 0
  
  # Setup binary covariates
  if(is.null(binary_covariates)) {
    Z_binary <- matrix(0, nrow = n, ncol = 0)
    n_binary_cols <- 0
    binary_names <- NULL
  } else {
    Z_binary <- as.matrix(binary_covariates)
    if(nrow(Z_binary) != n) {
      stop("Binary covariate matrix must have same number of rows as data length")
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
      stop("Continuous covariate matrix must have same number of rows as data length")
    }
    n_continuous_cols <- ncol(Z_continuous)
    continuous_names <- colnames(Z_continuous)
    if(is.null(continuous_names)) {
      continuous_names <- paste0("ContinuousCovar", 1:n_continuous_cols)
    }
  }
  
  # Calculate number of parameters
  n_binary_params <- n_binary_cols * 2  # 2 indicators per binary variable
  n_beta <- 4 + n_binary_params + n_continuous_cols
  n_gamma <- 5  # Reduced parameterization
  npara <- n_beta + n_gamma
  
  # Initialize parameters
  para <- rep(0, npara)
  
  # Newton-Raphson iteration
  loop <- 1
  iter <- 0
  converge <- 0
  
  while(loop == 1) {
    beta <- para[1:n_beta]
    gamma <- para[(n_beta+1):npara]
    
    result <- newton_loop_mar_reduced_cpp(u1, v1, obs1, u2, v2, obs2, 
                                          u3, v3, obs3, u4, v4, obs4,
                                          Z_binary, Z_continuous, beta, gamma)
    U <- result$U
    Wr <- result$Wr
    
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
    # Theoretical normalization
    n_combinations <- n * (n-1) * (n-2) / 6
    B <- Wr / n_combinations
    
    beta <- para[1:n_beta]
    gamma <- para[(n_beta+1):npara]
    
    if(use_full_sw) {
      Sigma_U <- compute_sw_mar_reduced_cpp(u1, v1, obs1, u2, v2, obs2,
                                            u3, v3, obs3, u4, v4, obs4,
                                            Z_binary, Z_continuous, beta, gamma)
    } else {
      Sigma_U <- B
    }
    
    B_inv <- matrix_inverse(B)
    if(is.null(B_inv)) {
      return(list(para = rep(0, npara), sd = rep(0, npara), iter = 0, converged = FALSE))
    }
    
    Sigma_para <- 9 * B_inv %*% Sigma_U %*% t(B_inv)
    sd_para <- sqrt(diag(Sigma_para) / n)
    
    # Convert beta to rho for each timepoint
    rho_estimates <- numeric(4)
    rho_estimates[1] <- (exp(para[1]) - 1) / (exp(para[1]) + 1)
    for(t in 2:4) {
      combined_beta <- para[1] + para[t]
      rho_estimates[t] <- (exp(combined_beta) - 1) / (exp(combined_beta) + 1)
    }
    
    # Compute standard Spearman correlations
    standard_spearman <- numeric(4)
    spearman_pvalues <- numeric(4)
    sample_sizes <- c(sum(obs1), sum(obs2), sum(obs3), sum(obs4))
    
    obs_list <- list(obs1, obs2, obs3, obs4)
    u_list <- list(u1, v2, u3, u4)
    v_list <- list(v1, v2, v3, v4)
    
    for(t in 1:4) {
      if(sample_sizes[t] >= 3) {
        complete_cases <- obs_list[[t]]
        u_complete <- u_list[[t]][complete_cases]
        v_complete <- v_list[[t]][complete_cases]
        
        cor_test <- cor.test(u_complete, v_complete, method = "spearman", exact = FALSE)
        standard_spearman[t] <- cor_test$estimate
        spearman_pvalues[t] <- cor_test$p.value
      } else {
        standard_spearman[t] <- NA
        spearman_pvalues[t] <- NA
      }
    }
    
    # Calculate missing rates
    missing_rates <- 1 - sample_sizes / n
    
    # Create parameter names
    para_names <- c("beta1_baseline", paste0("beta", 2:4, "_deviation"))
    
    # Add binary covariate names
    if(n_binary_cols > 0) {
      for(b in 1:n_binary_cols) {
        para_names <- c(para_names,
                       paste0("beta_", binary_names[b], "_all_have"),
                       paste0("beta_", binary_names[b], "_mixed"))
      }
    }
    
    # Add continuous covariate names
    if(n_continuous_cols > 0) {
      para_names <- c(para_names, paste0("beta_", continuous_names))
    }
    
    # Add gamma parameter names
    para_names <- c(para_names, "alpha0_shared_intercept", "alpha1_shared_u", 
                   "alpha2_shared_v", "delta2_t2_intercept", "delta3_t3_intercept")
    
    names(para) <- para_names
    names(sd_para) <- para_names
    names(rho_estimates) <- paste0("rho_t", 1:4)
    names(standard_spearman) <- paste0("spearman_t", 1:4)
    names(spearman_pvalues) <- paste0("spearman_p_t", 1:4)
    names(sample_sizes) <- paste0("n_t", 1:4)
    names(missing_rates) <- paste0("missing_t", 1:4)
    
    return(list(
      para = para,
      sd = sd_para,
      iter = iter,
      converged = TRUE,
      rho = rho_estimates,
      standard_spearman = standard_spearman,
      spearman_pvalues = spearman_pvalues,
      Sigma = Sigma_para,
      sample_sizes = sample_sizes,
      missing_rates = missing_rates,
      total_combinations = n_combinations,
      n_binary_covariates = n_binary_cols,
      n_continuous_covariates = n_continuous_cols,
      binary_names = binary_names,
      continuous_names = continuous_names,
      use_full_sw = use_full_sw,
      corrected_normalization = TRUE,
      gamma_interpretation = list(
        alpha0 = "Shared intercept across all timepoints",
        alpha1 = "Shared effect of u (metabolite) on observation probability",
        alpha2 = "Shared effect of v (anxiety) on observation probability",
        delta2 = "Additional intercept adjustment for timepoint 2",
        delta3 = "Additional intercept adjustment for timepoint 3"
      )
    ))
  }
}
