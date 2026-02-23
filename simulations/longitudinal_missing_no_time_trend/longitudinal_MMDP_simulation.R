library(MASS)
library(sets)
library(numDeriv)
library(Rcpp)

#complete Newton loop in cpp to make computation faster
cppFunction('
List newton_loop_missing_cpp(int n, 
                            NumericVector u1, NumericVector v1,
                            NumericVector u2, NumericVector v2,
                            NumericVector u3, NumericVector v3,
                            IntegerVector ri2matrix, IntegerVector ri3matrix,
                            NumericMatrix z,
                            NumericVector beta, NumericVector gamma) {
  
  int npara = 9;  // 3 betas + 6 gammas
  NumericVector U(npara);
  NumericMatrix Wr(npara, npara);
  
  // Initialize
  for(int p = 0; p < npara; p++) {
    U[p] = 0.0;
    for(int q = 0; q < npara; q++) {
      Wr(p, q) = 0.0;
    }
  }
  
  
  for(int i = 1; i <= n-2; i++) {
    for(int j = i+1; j <= n-1; j++) {
      for(int k = j+1; k <= n; k++) {
        
        // Convert to 0-based indexing
        int ii = i-1, jj = j-1, kk = k-1;
        
        // Compute fi (5-dimensional vector)
        NumericVector fi(5);
        
        // Time point 1 - always observed
        double f11 = (u1[jj] < u1[ii] && v1[kk] < v1[ii]) ? 1.0 : 0.0;
        double f12 = (u1[kk] < u1[ii] && v1[jj] < v1[ii]) ? 1.0 : 0.0;
        double f13 = (u1[ii] < u1[jj] && v1[kk] < v1[jj]) ? 1.0 : 0.0;
        double f14 = (u1[kk] < u1[jj] && v1[ii] < v1[jj]) ? 1.0 : 0.0;
        double f15 = (u1[ii] < u1[kk] && v1[jj] < v1[kk]) ? 1.0 : 0.0;
        double f16 = (u1[jj] < u1[kk] && v1[ii] < v1[kk]) ? 1.0 : 0.0;
        fi[0] = (f11 + f12 + f13 + f14 + f15 + f16) / 6.0;
        
        // Time point 2 - check if observed
        fi[1] = 0.0;
        if(ri2matrix[ii] == 1 && ri2matrix[jj] == 1 && ri2matrix[kk] == 1) {
          double f21 = (u2[jj] < u2[ii] && v2[kk] < v2[ii]) ? 1.0 : 0.0;
          double f22 = (u2[kk] < u2[ii] && v2[jj] < v2[ii]) ? 1.0 : 0.0;
          double f23 = (u2[ii] < u2[jj] && v2[kk] < v2[jj]) ? 1.0 : 0.0;
          double f24 = (u2[kk] < u2[jj] && v2[ii] < v2[jj]) ? 1.0 : 0.0;
          double f25 = (u2[ii] < u2[kk] && v2[jj] < v2[kk]) ? 1.0 : 0.0;
          double f26 = (u2[jj] < u2[kk] && v2[ii] < v2[kk]) ? 1.0 : 0.0;
          fi[1] = (f21 + f22 + f23 + f24 + f25 + f26) / 6.0;
        }
        
        // Time point 3 - check if observed
        fi[2] = 0.0;
        if(ri3matrix[ii] == 1 && ri3matrix[jj] == 1 && ri3matrix[kk] == 1) {
          double f31 = (u3[jj] < u3[ii] && v3[kk] < v3[ii]) ? 1.0 : 0.0;
          double f32 = (u3[kk] < u3[ii] && v3[jj] < v3[ii]) ? 1.0 : 0.0;
          double f33 = (u3[ii] < u3[jj] && v3[kk] < v3[jj]) ? 1.0 : 0.0;
          double f34 = (u3[kk] < u3[jj] && v3[ii] < v3[jj]) ? 1.0 : 0.0;
          double f35 = (u3[ii] < u3[kk] && v3[jj] < v3[kk]) ? 1.0 : 0.0;
          double f36 = (u3[jj] < u3[kk] && v3[ii] < v3[kk]) ? 1.0 : 0.0;
          fi[2] = (f31 + f32 + f33 + f34 + f35 + f36) / 6.0;
        }
        
        // Missing indicators
        fi[3] = ri2matrix[ii] + ri2matrix[jj] + ri2matrix[kk];
        fi[4] = ri3matrix[ii] + ri3matrix[jj] + ri3matrix[kk];
        
        // Compute hi (expected values) 
        NumericVector hi(5);
        hi[0] = (2.0 * exp(beta[0]) + 1.0) / (6.0 * (exp(beta[0]) + 1.0));
        hi[1] = (2.0 * exp(beta[0] + beta[1]) + 1.0) / (6.0 * (exp(beta[0] + beta[1]) + 1.0));
        hi[2] = (2.0 * exp(beta[0] + beta[2]) + 1.0) / (6.0 * (exp(beta[0] + beta[2]) + 1.0));
        
        // Missing data expectations for t=2 
        double exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
        double exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
        double exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
        hi[3] = (exp1 / (1.0 + exp1)) + (exp2 / (1.0 + exp2)) + (exp3 / (1.0 + exp3));
        
        // Missing data expectations for t=3 
        exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
        exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
        exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
        hi[4] = (exp1 / (1.0 + exp1)) + (exp2 / (1.0 + exp2)) + (exp3 / (1.0 + exp3));
        
        // Compute Vi diagonal (variance matrix diagonal elements)
        NumericVector Vi_diag(5);
        double h1 = hi[0];
        double h2 = hi[1]; 
        double h3 = hi[2];
        
        Vi_diag[0] = 1.0 / (h1 * (1.0 - h1));
        Vi_diag[1] = 1.0 / (h2 * (1.0 - h2));
        Vi_diag[2] = 1.0 / (h3 * (1.0 - h3));
        
        // Variance for missing data t=2
        exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
        exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
        exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
        
        double p1 = exp1 / (1.0 + exp1);
        double p2 = exp2 / (1.0 + exp2);
        double p3 = exp3 / (1.0 + exp3);
        
        Vi_diag[3] = 1.0 / (p1 * (1.0 - p1) + p2 * (1.0 - p2) + p3 * (1.0 - p3));
        
        // Variance for missing data t=3
        exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
        exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
        exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
        
        p1 = exp1 / (1.0 + exp1);
        p2 = exp2 / (1.0 + exp2);
        p3 = exp3 / (1.0 + exp3);
        
        Vi_diag[4] = 1.0 / (p1 * (1.0 - p1) + p2 * (1.0 - p2) + p3 * (1.0 - p3));
        
        // Compute Delta weights diagonal 
        NumericVector delta_diag(5);
        delta_diag[0] = 1.0; // Time 1 always observed
        
        // Time 2 weighting 
        exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
        exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
        exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
        
        double w1 = ri2matrix[ii] / (exp1 / (1.0 + exp1));
        double w2 = ri2matrix[jj] / (exp2 / (1.0 + exp2));
        double w3 = ri2matrix[kk] / (exp3 / (1.0 + exp3));
        
        delta_diag[1] = w1 * w2 * w3;
        
        // Time 3 weighting 
        exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
        exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
        exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
        
        w1 = ri3matrix[ii] / (exp1 / (1.0 + exp1));
        w2 = ri3matrix[jj] / (exp2 / (1.0 + exp2));
        w3 = ri3matrix[kk] / (exp3 / (1.0 + exp3));
        
        delta_diag[2] = w1 * w2 * w3;
        
        delta_diag[3] = 1.0; // Missing indicator t=2
        delta_diag[4] = 1.0; // Missing indicator t=3
        
        // Compute analytical derivatives Di (9x5 matrix)
        NumericMatrix Di(npara, 5);
        
        // Initialize to zero
        for(int p = 0; p < npara; p++) {
          for(int q = 0; q < 5; q++) {
            Di(p, q) = 0.0;
          }
        }
        
        // Derivatives for h1 w.r.t. beta1 (beta[0])
        double exp_b1 = exp(beta[0]);
        double denom1 = 6.0 * (exp_b1 + 1.0) * (exp_b1 + 1.0);
        Di(0, 0) = exp_b1 / denom1;
        
        // Derivatives for h2 w.r.t. beta1 and beta2
        double exp_b12 = exp(beta[0] + beta[1]);
        double denom2 = 6.0 * (exp_b12 + 1.0) * (exp_b12 + 1.0);
        Di(0, 1) = exp_b12 / denom2;  // d/d_beta1
        Di(1, 1) = exp_b12 / denom2;  // d/d_beta2
        
        // Derivatives for h3 w.r.t. beta1 and beta3
        double exp_b13 = exp(beta[0] + beta[2]);
        double denom3 = 6.0 * (exp_b13 + 1.0) * (exp_b13 + 1.0);
        Di(0, 2) = exp_b13 / denom3;  // d/d_beta1
        Di(2, 2) = exp_b13 / denom3;  // d/d_beta3
        
        // Derivatives for missing data expectations t=2
        // d/d_gamma0, d/d_gamma1, d/d_gamma2
        exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
        exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
        exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
        
        double p1_deriv = exp1 / ((1.0 + exp1) * (1.0 + exp1));
        double p2_deriv = exp2 / ((1.0 + exp2) * (1.0 + exp2));
        double p3_deriv = exp3 / ((1.0 + exp3) * (1.0 + exp3));
        
        Di(3, 3) = p1_deriv + p2_deriv + p3_deriv; // d/d_gamma0
        Di(4, 3) = p1_deriv * z(ii, 0) + p2_deriv * z(jj, 0) + p3_deriv * z(kk, 0); // d/d_gamma1
        Di(5, 3) = p1_deriv * z(ii, 1) + p2_deriv * z(jj, 1) + p3_deriv * z(kk, 1); // d/d_gamma2
        
        // Derivatives for missing data expectations t=3
        // d/d_gamma3, d/d_gamma4, d/d_gamma5
        exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
        exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
        exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
        
        p1_deriv = exp1 / ((1.0 + exp1) * (1.0 + exp1));
        p2_deriv = exp2 / ((1.0 + exp2) * (1.0 + exp2));
        p3_deriv = exp3 / ((1.0 + exp3) * (1.0 + exp3));
        
        Di(6, 4) = p1_deriv + p2_deriv + p3_deriv; // d/d_gamma3
        Di(7, 4) = p1_deriv * z(ii, 2) + p2_deriv * z(jj, 2) + p3_deriv * z(kk, 2); // d/d_gamma4
        Di(8, 4) = p1_deriv * z(ii, 3) + p2_deriv * z(jj, 3) + p3_deriv * z(kk, 3); // d/d_gamma5
        
        // Compute fi - hi
        NumericVector diff(5);
        for(int l = 0; l < 5; l++) {
          diff[l] = fi[l] - hi[l];
        }
        
        // Update U: U = U + Di %*% Vi %*% Delta %*% (fi - hi)
        for(int l = 0; l < npara; l++) {
          double sum = 0.0;
          for(int m = 0; m < 5; m++) {
            sum += Di(l, m) * Vi_diag[m] * delta_diag[m] * diff[m];
          }
          U[l] += sum;
        }
        
        // Update Wr: Wr = Wr + Di %*% Delta %*% Vi %*% t(Di)
        for(int l = 0; l < npara; l++) {
          for(int m = 0; m < npara; m++) {
            double sum = 0.0;
            for(int p = 0; p < 5; p++) {
              sum += Di(l, p) * delta_diag[p] * Vi_diag[p] * Di(m, p);
            }
            Wr(l, m) += sum;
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

# Complete SW computation in cpp
cppFunction('
NumericMatrix compute_sw_estimator_cpp(int n, 
                                      NumericVector u1, NumericVector v1,
                                      NumericVector u2, NumericVector v2,
                                      NumericVector u3, NumericVector v3,
                                      IntegerVector ri2matrix, IntegerVector ri3matrix,
                                      NumericMatrix z,
                                      NumericVector para) {
  
  int npara = 9;
  NumericMatrix Sigma_U(npara, npara);
  
  // Initialize Sigma_U to zero
  for(int p = 0; p < npara; p++) {
    for(int q = 0; q < npara; q++) {
      Sigma_U(p, q) = 0.0;
    }
  }
  
  // Extract beta and gamma from para
  NumericVector beta(3);
  NumericVector gamma(6);
  for(int i = 0; i < 3; i++) {
    beta[i] = para[i];
  }
  for(int i = 0; i < 6; i++) {
    gamma[i] = para[i + 3];
  }
  
  // Main triple loop for SW estimator
  for(int i = 1; i <= n; i++) {
    
    NumericVector Ui(npara);
    // Initialize Ui to zero
    for(int p = 0; p < npara; p++) {
      Ui[p] = 0.0;
    }
    
    // j loop: exclude i and n
    for(int j = 1; j <= n; j++) {
      if(j == i || j == n) continue;
      
      // k loop: from j+1 to n, excluding i
      for(int k = j+1; k <= n; k++) {
        if(k == i) continue;
        
        // Convert to 0-based indexing for arrays
        int ii = i-1, jj = j-1, kk = k-1;
        
        // Compute fi (observed values)
        NumericVector fi(5);
        
        // Time point 1 - always observed
        double f11 = (u1[jj] < u1[ii] && v1[kk] < v1[ii]) ? 1.0 : 0.0;
        double f12 = (u1[kk] < u1[ii] && v1[jj] < v1[ii]) ? 1.0 : 0.0;
        double f13 = (u1[ii] < u1[jj] && v1[kk] < v1[jj]) ? 1.0 : 0.0;
        double f14 = (u1[kk] < u1[jj] && v1[ii] < v1[jj]) ? 1.0 : 0.0;
        double f15 = (u1[ii] < u1[kk] && v1[jj] < v1[kk]) ? 1.0 : 0.0;
        double f16 = (u1[jj] < u1[kk] && v1[ii] < v1[kk]) ? 1.0 : 0.0;
        fi[0] = (f11 + f12 + f13 + f14 + f15 + f16) / 6.0;
        
        // Time point 2 - check if observed
        fi[1] = 0.0;
        if(ri2matrix[ii] == 1 && ri2matrix[jj] == 1 && ri2matrix[kk] == 1) {
          double f21 = (u2[jj] < u2[ii] && v2[kk] < v2[ii]) ? 1.0 : 0.0;
          double f22 = (u2[kk] < u2[ii] && v2[jj] < v2[ii]) ? 1.0 : 0.0;
          double f23 = (u2[ii] < u2[jj] && v2[kk] < v2[jj]) ? 1.0 : 0.0;
          double f24 = (u2[kk] < u2[jj] && v2[ii] < v2[jj]) ? 1.0 : 0.0;
          double f25 = (u2[ii] < u2[kk] && v2[jj] < v2[kk]) ? 1.0 : 0.0;
          double f26 = (u2[jj] < u2[kk] && v2[ii] < v2[kk]) ? 1.0 : 0.0;
          fi[1] = (f21 + f22 + f23 + f24 + f25 + f26) / 6.0;
        }
        
        // Time point 3 - check if observed
        fi[2] = 0.0;
        if(ri3matrix[ii] == 1 && ri3matrix[jj] == 1 && ri3matrix[kk] == 1) {
          double f31 = (u3[jj] < u3[ii] && v3[kk] < v3[ii]) ? 1.0 : 0.0;
          double f32 = (u3[kk] < u3[ii] && v3[jj] < v3[ii]) ? 1.0 : 0.0;
          double f33 = (u3[ii] < u3[jj] && v3[kk] < v3[jj]) ? 1.0 : 0.0;
          double f34 = (u3[kk] < u3[jj] && v3[ii] < v3[jj]) ? 1.0 : 0.0;
          double f35 = (u3[ii] < u3[kk] && v3[jj] < v3[kk]) ? 1.0 : 0.0;
          double f36 = (u3[jj] < u3[kk] && v3[ii] < v3[kk]) ? 1.0 : 0.0;
          fi[2] = (f31 + f32 + f33 + f34 + f35 + f36) / 6.0;
        }
        
        // Missing indicators
        fi[3] = ri2matrix[ii] + ri2matrix[jj] + ri2matrix[kk];
        fi[4] = ri3matrix[ii] + ri3matrix[jj] + ri3matrix[kk];
        
        // Compute hi (expected values)
        NumericVector hi(5);
        hi[0] = (2.0 * exp(beta[0]) + 1.0) / (6.0 * (exp(beta[0]) + 1.0));
        hi[1] = (2.0 * exp(beta[0] + beta[1]) + 1.0) / (6.0 * (exp(beta[0] + beta[1]) + 1.0));
        hi[2] = (2.0 * exp(beta[0] + beta[2]) + 1.0) / (6.0 * (exp(beta[0] + beta[2]) + 1.0));
        
        // Missing data expectations for t=2
        double exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
        double exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
        double exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
        hi[3] = (exp1 / (1.0 + exp1)) + (exp2 / (1.0 + exp2)) + (exp3 / (1.0 + exp3));
        
        // Missing data expectations for t=3
        exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
        exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
        exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
        hi[4] = (exp1 / (1.0 + exp1)) + (exp2 / (1.0 + exp2)) + (exp3 / (1.0 + exp3));
        
        // Compute Vi diagonal (variance matrix diagonal elements)
        NumericVector Vi_diag(5);
        double h1 = hi[0];
        double h2 = hi[1]; 
        double h3 = hi[2];
        
        Vi_diag[0] = 1.0 / (h1 * (1.0 - h1));
        Vi_diag[1] = 1.0 / (h2 * (1.0 - h2));
        Vi_diag[2] = 1.0 / (h3 * (1.0 - h3));
        
        // Variance for missing data t=2
        exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
        exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
        exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
        
        double p1 = exp1 / (1.0 + exp1);
        double p2 = exp2 / (1.0 + exp2);
        double p3 = exp3 / (1.0 + exp3);
        
        Vi_diag[3] = 1.0 / (p1 * (1.0 - p1) + p2 * (1.0 - p2) + p3 * (1.0 - p3));
        
        // Variance for missing data t=3
        exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
        exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
        exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
        
        p1 = exp1 / (1.0 + exp1);
        p2 = exp2 / (1.0 + exp2);
        p3 = exp3 / (1.0 + exp3);
        
        Vi_diag[4] = 1.0 / (p1 * (1.0 - p1) + p2 * (1.0 - p2) + p3 * (1.0 - p3));
        
        // Compute Delta weights diagonal
        NumericVector delta_diag(5);
        delta_diag[0] = 1.0; // Time 1 always observed
        
        // Time 2 weighting
        exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
        exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
        exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
        
        double w1 = ri2matrix[ii] / (exp1 / (1.0 + exp1));
        double w2 = ri2matrix[jj] / (exp2 / (1.0 + exp2));
        double w3 = ri2matrix[kk] / (exp3 / (1.0 + exp3));
        
        delta_diag[1] = w1 * w2 * w3;
        
        // Time 3 weighting
        exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
        exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
        exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
        
        w1 = ri3matrix[ii] / (exp1 / (1.0 + exp1));
        w2 = ri3matrix[jj] / (exp2 / (1.0 + exp2));
        w3 = ri3matrix[kk] / (exp3 / (1.0 + exp3));
        
        delta_diag[2] = w1 * w2 * w3;
        
        delta_diag[3] = 1.0; // Missing indicator t=2
        delta_diag[4] = 1.0; // Missing indicator t=3
        
        // Compute analytical derivatives Di (9x5 matrix)
        NumericMatrix Di(npara, 5);
        
        // Initialize to zero
        for(int p = 0; p < npara; p++) {
          for(int q = 0; q < 5; q++) {
            Di(p, q) = 0.0;
          }
        }
        
        // Derivatives for h1 w.r.t. beta1 (beta[0])
        double exp_b1 = exp(beta[0]);
        double denom1 = 6.0 * (exp_b1 + 1.0) * (exp_b1 + 1.0);
        Di(0, 0) = exp_b1 / denom1;
        
        // Derivatives for h2 w.r.t. beta1 and beta2
        double exp_b12 = exp(beta[0] + beta[1]);
        double denom2 = 6.0 * (exp_b12 + 1.0) * (exp_b12 + 1.0);
        Di(0, 1) = exp_b12 / denom2;  // d/d_beta1
        Di(1, 1) = exp_b12 / denom2;  // d/d_beta2
        
        // Derivatives for h3 w.r.t. beta1 and beta3
        double exp_b13 = exp(beta[0] + beta[2]);
        double denom3 = 6.0 * (exp_b13 + 1.0) * (exp_b13 + 1.0);
        Di(0, 2) = exp_b13 / denom3;  // d/d_beta1
        Di(2, 2) = exp_b13 / denom3;  // d/d_beta3
        
        // Derivatives for missing data expectations t=2
        exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
        exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
        exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
        
        double p1_deriv = exp1 / ((1.0 + exp1) * (1.0 + exp1));
        double p2_deriv = exp2 / ((1.0 + exp2) * (1.0 + exp2));
        double p3_deriv = exp3 / ((1.0 + exp3) * (1.0 + exp3));
        
        Di(3, 3) = p1_deriv + p2_deriv + p3_deriv; // d/d_gamma0
        Di(4, 3) = p1_deriv * z(ii, 0) + p2_deriv * z(jj, 0) + p3_deriv * z(kk, 0); // d/d_gamma1
        Di(5, 3) = p1_deriv * z(ii, 1) + p2_deriv * z(jj, 1) + p3_deriv * z(kk, 1); // d/d_gamma2
        
        // Derivatives for missing data expectations t=3
        exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
        exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
        exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
        
        p1_deriv = exp1 / ((1.0 + exp1) * (1.0 + exp1));
        p2_deriv = exp2 / ((1.0 + exp2) * (1.0 + exp2));
        p3_deriv = exp3 / ((1.0 + exp3) * (1.0 + exp3));
        
        Di(6, 4) = p1_deriv + p2_deriv + p3_deriv; // d/d_gamma3
        Di(7, 4) = p1_deriv * z(ii, 2) + p2_deriv * z(jj, 2) + p3_deriv * z(kk, 2); // d/d_gamma4
        Di(8, 4) = p1_deriv * z(ii, 3) + p2_deriv * z(jj, 3) + p3_deriv * z(kk, 3); // d/d_gamma5
        
        // Compute fi - hi
        NumericVector diff(5);
        for(int l = 0; l < 5; l++) {
          diff[l] = fi[l] - hi[l];
        }
        
        // Update Ui: Ui = Ui + Di %*% Vi %*% Delta %*% (fi - hi) / choose(n-1, 2)
        double n_choose_2 = (n-1) * (n-2) / 2.0;
        for(int l = 0; l < npara; l++) {
          double sum = 0.0;
          for(int m = 0; m < 5; m++) {
            sum += Di(l, m) * Vi_diag[m] * delta_diag[m] * diff[m];
          }
          Ui[l] += sum / n_choose_2;
        }
      } // end k loop
    } // end j loop
    
    // Update Sigma_U: Sigma_U = Sigma_U + Ui %*% t(Ui) / (n-1)
    for(int l = 0; l < npara; l++) {
      for(int m = 0; m < npara; m++) {
        Sigma_U(l, m) += Ui[l] * Ui[m] / (n - 1.0);
      }
    }
  } // end i loop
  
  return Sigma_U;
}
')

# cpp function for analytical derivatives (much faster than numDeriv)
cppFunction('
NumericMatrix compute_derivatives_cpp(NumericVector beta, NumericVector gamma, 
                                     NumericMatrix z, int i, int j, int k) {
  
  int npara = 9;  // 3 betas + 6 gammas
  NumericMatrix Di(npara, 5);  // 9x5 derivative matrix
  
  // Convert to 0-based indexing
  int ii = i-1, jj = j-1, kk = k-1;
  
  // Initialize to zero
  for(int p = 0; p < npara; p++) {
    for(int q = 0; q < 5; q++) {
      Di(p, q) = 0.0;
    }
  }
  
  // Derivatives for h1 w.r.t. beta1 (beta[0])
  double exp_b1 = exp(beta[0]);
  double denom1 = 6.0 * (exp_b1 + 1.0) * (exp_b1 + 1.0);
  Di(0, 0) = exp_b1 / denom1;
  
  // Derivatives for h2 w.r.t. beta1 and beta2
  double exp_b12 = exp(beta[0] + beta[1]);
  double denom2 = 6.0 * (exp_b12 + 1.0) * (exp_b12 + 1.0);
  Di(0, 1) = exp_b12 / denom2;  // d/d_beta1
  Di(1, 1) = exp_b12 / denom2;  // d/d_beta2
  
  // Derivatives for h3 w.r.t. beta1 and beta3
  double exp_b13 = exp(beta[0] + beta[2]);
  double denom3 = 6.0 * (exp_b13 + 1.0) * (exp_b13 + 1.0);
  Di(0, 2) = exp_b13 / denom3;  // d/d_beta1
  Di(2, 2) = exp_b13 / denom3;  // d/d_beta3
  
  // Derivatives for missing data expectations t=2
  // d/d_gamma0, d/d_gamma1, d/d_gamma2
  double exp1 = exp(gamma[0] + gamma[1] * z(ii, 0) + gamma[2] * z(ii, 1));
  double exp2 = exp(gamma[0] + gamma[1] * z(jj, 0) + gamma[2] * z(jj, 1));
  double exp3 = exp(gamma[0] + gamma[1] * z(kk, 0) + gamma[2] * z(kk, 1));
  
  double p1_deriv = exp1 / ((1.0 + exp1) * (1.0 + exp1));
  double p2_deriv = exp2 / ((1.0 + exp2) * (1.0 + exp2));
  double p3_deriv = exp3 / ((1.0 + exp3) * (1.0 + exp3));
  
  Di(3, 3) = p1_deriv + p2_deriv + p3_deriv; // d/d_gamma0
  Di(4, 3) = p1_deriv * z(ii, 0) + p2_deriv * z(jj, 0) + p3_deriv * z(kk, 0); // d/d_gamma1
  Di(5, 3) = p1_deriv * z(ii, 1) + p2_deriv * z(jj, 1) + p3_deriv * z(kk, 1); // d/d_gamma2
  
  // Derivatives for missing data expectations t=3
  // d/d_gamma3, d/d_gamma4, d/d_gamma5
  exp1 = exp(gamma[3] + gamma[4] * z(ii, 2) + gamma[5] * z(ii, 3));
  exp2 = exp(gamma[3] + gamma[4] * z(jj, 2) + gamma[5] * z(jj, 3));
  exp3 = exp(gamma[3] + gamma[4] * z(kk, 2) + gamma[5] * z(kk, 3));
  
  p1_deriv = exp1 / ((1.0 + exp1) * (1.0 + exp1));
  p2_deriv = exp2 / ((1.0 + exp2) * (1.0 + exp2));
  p3_deriv = exp3 / ((1.0 + exp3) * (1.0 + exp3));
  
  Di(6, 4) = p1_deriv + p2_deriv + p3_deriv; // d/d_gamma3
  Di(7, 4) = p1_deriv * z(ii, 2) + p2_deriv * z(jj, 2) + p3_deriv * z(kk, 2); // d/d_gamma4
  Di(8, 4) = p1_deriv * z(ii, 3) + p2_deriv * z(jj, 3) + p3_deriv * z(kk, 3); // d/d_gamma5
  
  return Di;
}
')

# matrix inversion function
matrix_inverse_9x9 <- function(A) {
  tryCatch({
    solve(A)
  }, error = function(e) {
    return(NULL)
  })
}

###Generate Trivariate normal for 3 time points with Missing Data
load('initial_gamma10_gamma_20_n50000.RData') #initial gamma10 and gamma20 estimated from very large sample
num = 1000 ## Monte Carlo size = 1000
paraMatrix = matrix(0, 9, num)  # 3 betas + 6 gammas
sdbeta = matrix(0, 9, num)      
sample_size = 500 #sample size #50 #150 #500

ToT = 1
l = 1
ind = T
W_vec = rep(NA, num)



evalfi = function(n,i,j,k,u1,v1,u2,v2,u3,v3,ri2matrix,ri3matrix) {
  result = numeric(5)
  ii = i; jj = j; kk = k  # Keep 1-based indexing for R
  
  # Time point 1
  f11 = ifelse(u1[jj] < u1[ii] && v1[kk] < v1[ii], 1.0, 0.0)
  f12 = ifelse(u1[kk] < u1[ii] && v1[jj] < v1[ii], 1.0, 0.0)
  f13 = ifelse(u1[ii] < u1[jj] && v1[kk] < v1[jj], 1.0, 0.0)
  f14 = ifelse(u1[kk] < u1[jj] && v1[ii] < v1[jj], 1.0, 0.0)
  f15 = ifelse(u1[ii] < u1[kk] && v1[jj] < v1[kk], 1.0, 0.0)
  f16 = ifelse(u1[jj] < u1[kk] && v1[ii] < v1[kk], 1.0, 0.0)
  result[1] = (f11 + f12 + f13 + f14 + f15 + f16) / 6.0
  
  # Time point 2
  result[2] = 0.0
  if(ri2matrix[ii] == 1 && ri2matrix[jj] == 1 && ri2matrix[kk] == 1) {
    f21 = ifelse(u2[jj] < u2[ii] && v2[kk] < v2[ii], 1.0, 0.0)
    f22 = ifelse(u2[kk] < u2[ii] && v2[jj] < v2[ii], 1.0, 0.0)
    f23 = ifelse(u2[ii] < u2[jj] && v2[kk] < v2[jj], 1.0, 0.0)
    f24 = ifelse(u2[kk] < u2[jj] && v2[ii] < v2[jj], 1.0, 0.0)
    f25 = ifelse(u2[ii] < u2[kk] && v2[jj] < v2[kk], 1.0, 0.0)
    f26 = ifelse(u2[jj] < u2[kk] && v2[ii] < v2[kk], 1.0, 0.0)
    result[2] = (f21 + f22 + f23 + f24 + f25 + f26) / 6.0
  }
  
  # Time point 3
  result[3] = 0.0
  if(ri3matrix[ii] == 1 && ri3matrix[jj] == 1 && ri3matrix[kk] == 1) {
    f31 = ifelse(u3[jj] < u3[ii] && v3[kk] < v3[ii], 1.0, 0.0)
    f32 = ifelse(u3[kk] < u3[ii] && v3[jj] < v3[ii], 1.0, 0.0)
    f33 = ifelse(u3[ii] < u3[jj] && v3[kk] < v3[jj], 1.0, 0.0)
    f34 = ifelse(u3[kk] < u3[jj] && v3[ii] < v3[jj], 1.0, 0.0)
    f35 = ifelse(u3[ii] < u3[kk] && v3[jj] < v3[kk], 1.0, 0.0)
    f36 = ifelse(u3[jj] < u3[kk] && v3[ii] < v3[kk], 1.0, 0.0)
    result[3] = (f31 + f32 + f33 + f34 + f35 + f36) / 6.0
  }
  
  # Missing indicators
  result[4] = ri2matrix[ii] + ri2matrix[jj] + ri2matrix[kk]
  result[5] = ri3matrix[ii] + ri3matrix[jj] + ri3matrix[kk]
  
  return(result)
}

evalh = function(beta, gamma, z, i, j, k) {
  result = numeric(5)
  ii = i; jj = j; kk = k  
  
  result[1] = (2.0 * exp(beta[1]) + 1.0) / (6.0 * (exp(beta[1]) + 1.0))
  result[2] = (2.0 * exp(beta[1] + beta[2]) + 1.0) / (6.0 * (exp(beta[1] + beta[2]) + 1.0))
  result[3] = (2.0 * exp(beta[1] + beta[3]) + 1.0) / (6.0 * (exp(beta[1] + beta[3]) + 1.0))
  
  # Missing data expectations for t=2
  exp1 = exp(gamma[1] + gamma[2] * z[ii, 1] + gamma[3] * z[ii, 2])
  exp2 = exp(gamma[1] + gamma[2] * z[jj, 1] + gamma[3] * z[jj, 2])
  exp3 = exp(gamma[1] + gamma[2] * z[kk, 1] + gamma[3] * z[kk, 2])
  result[4] = (exp1 / (1.0 + exp1)) + (exp2 / (1.0 + exp2)) + (exp3 / (1.0 + exp3))
  
  # Missing data expectations for t=3
  exp1 = exp(gamma[4] + gamma[5] * z[ii, 3] + gamma[6] * z[ii, 4])
  exp2 = exp(gamma[4] + gamma[5] * z[jj, 3] + gamma[6] * z[jj, 4])
  exp3 = exp(gamma[4] + gamma[5] * z[kk, 3] + gamma[6] * z[kk, 4])
  result[5] = (exp1 / (1.0 + exp1)) + (exp2 / (1.0 + exp2)) + (exp3 / (1.0 + exp3))
  
  return(result)
}

evalv = function(beta, gamma, z, i, j, k) {
  hi = evalh(beta, gamma, z, i, j, k)
  h1 = hi[1]; h2 = hi[2]; h3 = hi[3]
  
  Vi_diag = numeric(5)
  Vi_diag[1] = 1.0 / (h1 * (1.0 - h1))
  Vi_diag[2] = 1.0 / (h2 * (1.0 - h2))
  Vi_diag[3] = 1.0 / (h3 * (1.0 - h3))
  
  ii = i; jj = j; kk = k
  
  # Variance for missing data t=2
  exp1 = exp(gamma[1] + gamma[2] * z[ii, 1] + gamma[3] * z[ii, 2])
  exp2 = exp(gamma[1] + gamma[2] * z[jj, 1] + gamma[3] * z[jj, 2])
  exp3 = exp(gamma[1] + gamma[2] * z[kk, 1] + gamma[3] * z[kk, 2])
  
  p1 = exp1 / (1.0 + exp1)
  p2 = exp2 / (1.0 + exp2)
  p3 = exp3 / (1.0 + exp3)
  
  Vi_diag[4] = 1.0 / (p1 * (1.0 - p1) + p2 * (1.0 - p2) + p3 * (1.0 - p3))
  
  # Variance for missing data t=3
  exp1 = exp(gamma[4] + gamma[5] * z[ii, 3] + gamma[6] * z[ii, 4])
  exp2 = exp(gamma[4] + gamma[5] * z[jj, 3] + gamma[6] * z[jj, 4])
  exp3 = exp(gamma[4] + gamma[5] * z[kk, 3] + gamma[6] * z[kk, 4])
  
  p1 = exp1 / (1.0 + exp1)
  p2 = exp2 / (1.0 + exp2)
  p3 = exp3 / (1.0 + exp3)
  
  Vi_diag[5] = 1.0 / (p1 * (1.0 - p1) + p2 * (1.0 - p2) + p3 * (1.0 - p3))
  
  return(diag(Vi_diag))
}

evaldelta = function(gamma, ri2matrix, ri3matrix, z, i, j, k) {
  delta_diag = numeric(5)
  ii = i; jj = j; kk = k
  
  delta_diag[1] = 1.0 # Time 1 always observed
  
  # Time 2 weighting 
  exp1 = exp(gamma[1] + gamma[2] * z[ii, 1] + gamma[3] * z[ii, 2])
  exp2 = exp(gamma[1] + gamma[2] * z[jj, 1] + gamma[3] * z[jj, 2])
  exp3 = exp(gamma[1] + gamma[2] * z[kk, 1] + gamma[3] * z[kk, 2])
  
  w1 = ri2matrix[ii] / (exp1 / (1.0 + exp1))
  w2 = ri2matrix[jj] / (exp2 / (1.0 + exp2))
  w3 = ri2matrix[kk] / (exp3 / (1.0 + exp3))
  
  delta_diag[2] = w1 * w2 * w3
  
  # Time 3 weighting 
  exp1 = exp(gamma[4] + gamma[5] * z[ii, 3] + gamma[6] * z[ii, 4])
  exp2 = exp(gamma[4] + gamma[5] * z[jj, 3] + gamma[6] * z[jj, 4])
  exp3 = exp(gamma[4] + gamma[5] * z[kk, 3] + gamma[6] * z[kk, 4])
  
  w1 = ri3matrix[ii] / (exp1 / (1.0 + exp1))
  w2 = ri3matrix[jj] / (exp2 / (1.0 + exp2))
  w3 = ri3matrix[kk] / (exp3 / (1.0 + exp3))
  
  delta_diag[3] = w1 * w2 * w3
  
  delta_diag[4] = 1.0 # Missing indicator t=2
  delta_diag[5] = 1.0 # Missing indicator t=3
  
  return(diag(delta_diag))
}

while(ind == T){
  cat("Num = ", l,"\n")
  con = 1
  ToT = ToT + 1
  
  ####simulating the data for 3 time points#####
  n = sample_size 
  mu = 1
  delta = 0.5
  phi = 0.25
  
  # 6-dimensional mean vector: (mu1, mu2, mu1, mu2, mu1, mu2)
  Mu = rep(mu, 6)
  
  # 6x6 covariance matrix for 3 time points
  Sigma = matrix(c(1,     delta, phi,   phi,   phi,   phi,
                   delta, 1,     phi,   phi,   phi,   phi,
                   phi,   phi,   1,     delta, phi,   phi,
                   phi,   phi,   delta, 1,     phi,   phi,
                   phi,   phi,   phi,   phi,   1,     delta,
                   phi,   phi,   phi,   phi,   delta, 1), 
                 nrow = 6, byrow = T)
  z = mvrnorm(n, Mu, Sigma)
  u1 = z[,1]  # u_i1
  v1 = z[,2]  # v_i1
  u2 = z[,3]  # u_i2
  v2 = z[,4]  # v_i2
  u3 = z[,5]  # u_i3
  v3 = z[,6]  # v_i3
  
  ####gamma10 and gamma20 already estimated using very large sample size (50000) beforehand
  
  # Generate t=2 missing indicators first 
  ri2matrix = matrix(0, nrow=n, ncol=1)  
  for(i in 1:n){
    prob_t2 = exp(gamma10 + z[i,1] + z[i,2])/(1 + exp(gamma10 + z[i,1] + z[i,2]))
    ri2matrix[i,] = rbinom(1, 1, prob_t2)
  }
  
  
  
  # Generate t=3 missing indicators (only if observed at t=2) 
  ri3matrix = matrix(0, nrow=n, ncol=1)  
  for(i in 1:n){
    if(ri2matrix[i,] == 1){
      prob_t3 = exp(gamma20 + z[i,3] + z[i,4])/(1 + exp(gamma20 + z[i,3] + z[i,4]))
      ri3matrix[i,] = rbinom(1, 1, prob_t3)
    } else {
      ri3matrix[i,] = 0  # Missing at t=3 if missing at t=2 (monotone pattern)
    }
  }
  
  # Check missing rates
  missing_rate_t2 = length(which(ri2matrix == 0))/n
  missing_rate_t3 = length(which(ri3matrix == 0))/n
  cat("Missing rate t=2:", missing_rate_t2, "\n")
  cat("Missing rate t=3:", missing_rate_t3, "\n")
  
  
  #############################################
  
  # optimized Newton function with cpp loop
  newton <- function(beta, gamma, eps) {
    n = sample_size
    n.combn <- choose(n,3)
    loop = 1
    iter = 0
    para = c(beta, gamma)  # 9-parameter vector
    
    # Convert ri matrices to vectors for C++ (but keep 1-based indexing consistency)
    ri2vec = as.integer(as.vector(ri2matrix))
    ri3vec = as.integer(as.vector(ri3matrix))
    
    while(loop == 1) {  
      # Use optimized C++ function for main computation
      result <- newton_loop_missing_cpp(n, u1, v1, u2, v2, u3, v3, 
                                        ri2vec, ri3vec, z, 
                                        para[1:3], para[4:9])
      U <- result$U
      Wr <- result$Wr
      
      # Check convergence conditions
      det_Wr <- det(Wr)
      if (!is.na(Wr[1,1]) & (Wr[1,1]!=Inf) & (abs(det_Wr)>1e-5) ) {
        
        Wr_inv <- matrix_inverse_9x9(Wr)
        if(is.null(Wr_inv)) {
          loop=0
          converge=0
          con <<- 0
          next
        }
        
        para.new <- para + Wr_inv %*% U
        if(sqrt(sum((para.new-para)^2)) < eps){
          loop <- 0
        }
        para <- para.new
        iter <- iter+1
        if(iter>50){
          cat("Not Converge!\n")
          loop <- 0
          converge=0
          con <<- 0
        } 
        else {converge=1}
        
      }else {
        loop=0
        converge=0
        con <<- 0
      }
    }
    
    ## SW estimator 
    if(con==0){
      return(list(para = rep(0,9), sd=rep(0,9), iter=0)) 
    }else{
      B <- Wr/n.combn
      
      # Use optimized C++ function for SW estimator computation
      Sigma.U <- compute_sw_estimator_cpp(n, u1, v1, u2, v2, u3, v3, 
                                          ri2vec, ri3vec, z, para)
      
      B_inv <- matrix_inverse_9x9(B)
      if(is.null(B_inv)) {
        return(list(para = rep(0,9), sd=rep(0,9), iter=0)) 
      }
      
      Sigma.para <-  9*B_inv%*%Sigma.U%*%t(B_inv)
      sd.para <- sqrt(diag(Sigma.para)/n)  
      
      return(list(para=para, sd=sd.para, iter=iter, conv=converge, Sigma = Sigma.para))
    } 
  }
  
  # Newton-Raphson with 9 parameters
  # Initial: beta=(0,0,0), gamma=(gamma10,1,1,gamma20,1,1)
  temp = newton(beta=c(0,0,0), gamma=c(gamma10,1,1,gamma20,1,1), 1e-6)
  
  temppara = temp$para
  tempSd = temp$sd
  tempSigma = temp$Sigma
  
  print(paste("Iteration", l, "Beta estimates:", paste(temppara[1:3], collapse=", ")))
  
  # Check convergence and valid results
  if((temppara[1]==0) & (tempSd[1]==0)) {
    next
  }
  
  if(!is.nan(tempSd[1]) & !any(is.nan(tempSd))){
    paraMatrix[,l] = temppara
    sdbeta[,l] = tempSd
    
    # Joint test computation
    if(!is.null(tempSigma) && nrow(tempSigma) >= 3) {
      cov_sub = tempSigma[2:3, 2:3]  # Covariance of beta2, beta3
      beta_sub = temppara[2:3]       # beta2, beta3
      tryCatch({
        W = n * t(beta_sub) %*% solve(cov_sub) %*% beta_sub 
        W_vec[l] <- W
        print(W)
      }, error = function(e) {
        W_vec[l] <- NA
      })
    }
    
    l = l + 1
    print(temppara)
    print(tempSd)
  }
  
  #########################################
  
  if(l == (num+1)){
    ind = F
  }
}

#summary statistics for beta parameters only (first 3 parameters)
meanPaRa = apply(paraMatrix[1:3,], MARGIN=1, FUN=mean)
sdPaRa = apply(paraMatrix[1:3,], MARGIN=1, FUN=sd)
sdMean = apply(sdbeta[1:3,], MARGIN=1, FUN=mean)

#hypothesis testing
# Individual tests
len = ncol(paraMatrix)
temp2 = temp3 = numeric(len)
for(i in 1:len){
  if(sdbeta[2,i] > 0 & sdbeta[3,i] > 0) {
    temp2[i] = paraMatrix[2,i]^2/sdbeta[2,i]^2
    temp3[i] = paraMatrix[3,i]^2/sdbeta[3,i]^2
  } else {
    temp2[i] = 0
    temp3[i] = 0
  }
}

qw = qchisq(0.95,1)
index2 = sum(temp2 > qw)
index3 = sum(temp3 > qw)
p_value_beta2 = index2/len
p_value_beta3 = index3/len

# Joint test for H0: beta2 = beta3 = 0
qw_joint = qchisq(0.95,2)
valid_W = W_vec[!is.na(W_vec)]
p_value_joint = mean(valid_W > qw_joint, na.rm=TRUE)

# Print results
cat("Mean estimates:\n")
cat("Beta1:", meanPaRa[1], "\n")
cat("Beta2:", meanPaRa[2], "\n") 
cat("Beta3:", meanPaRa[3], "\n")

cat("\nEmpirical standard errors:\n")
cat("Beta1:", sdPaRa[1], "\n")
cat("Beta2:", sdPaRa[2], "\n")
cat("Beta3:", sdPaRa[3], "\n")

cat("\nMean asymptotic standard errors:\n")
cat("Beta1:", sdMean[1], "\n")
cat("Beta2:", sdMean[2], "\n")
cat("Beta3:", sdMean[3], "\n")

cat("\nType I error rates:\n")
cat("Beta2 test:", p_value_beta2, "\n")
cat("Beta3 test:", p_value_beta3, "\n")
cat("Joint test:", p_value_joint, "\n")

# Print gamma parameter estimates for verification
cat("\nMean gamma estimates:\n")
meanGamma = apply(paraMatrix[4:9,], MARGIN=1, FUN=mean)
cat("Gamma1 (γ10):", meanGamma[1], "\n")
cat("Gamma2 (γ11):", meanGamma[2], "\n") 
cat("Gamma3 (γ12):", meanGamma[3], "\n")
cat("Gamma4 (γ20):", meanGamma[4], "\n")
cat("Gamma5 (γ21):", meanGamma[5], "\n") 
cat("Gamma6 (γ22):", meanGamma[6], "\n")

cat("\nTotal simulation attempts:", ToT-1, "\n")
cat("Successful convergences:", l-1, "\n")

rho_beta <- function(beta){
  return ((exp(beta)-1)/(exp(beta)+1))
}
rho_beta(meanPaRa[1])
rho_beta(meanPaRa[1] + meanPaRa[2])
rho_beta(meanPaRa[1] + meanPaRa[3])

