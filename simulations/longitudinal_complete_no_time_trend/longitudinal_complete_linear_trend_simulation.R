library(MASS)
library(sets)
library(numDeriv)
library(Rcpp)

# Rcpp functions for computational intensive parts
cppFunction('
NumericVector compute_fi_cpp(int n, int i, int j, int k, 
                            NumericVector u1, NumericVector v1,
                            NumericVector u2, NumericVector v2, 
                            NumericVector u3, NumericVector v3) {
  // Convert to 0-based indexing
  i--; j--; k--;
  
  // Time point 1
  double f11 = (u1[j] < u1[i] && v1[k] < v1[i]) ? 1.0 : 0.0;
  double f12 = (u1[k] < u1[i] && v1[j] < v1[i]) ? 1.0 : 0.0;
  double f13 = (u1[i] < u1[j] && v1[k] < v1[j]) ? 1.0 : 0.0;
  double f14 = (u1[k] < u1[j] && v1[i] < v1[j]) ? 1.0 : 0.0;
  double f15 = (u1[i] < u1[k] && v1[j] < v1[k]) ? 1.0 : 0.0;
  double f16 = (u1[j] < u1[k] && v1[i] < v1[k]) ? 1.0 : 0.0;
  double f1 = (f11 + f12 + f13 + f14 + f15 + f16) / 6.0;
  
  // Time point 2
  double f21 = (u2[j] < u2[i] && v2[k] < v2[i]) ? 1.0 : 0.0;
  double f22 = (u2[k] < u2[i] && v2[j] < v2[i]) ? 1.0 : 0.0;
  double f23 = (u2[i] < u2[j] && v2[k] < v2[j]) ? 1.0 : 0.0;
  double f24 = (u2[k] < u2[j] && v2[i] < v2[j]) ? 1.0 : 0.0;
  double f25 = (u2[i] < u2[k] && v2[j] < v2[k]) ? 1.0 : 0.0;
  double f26 = (u2[j] < u2[k] && v2[i] < v2[k]) ? 1.0 : 0.0;
  double f2 = (f21 + f22 + f23 + f24 + f25 + f26) / 6.0;
  
  // Time point 3
  double f31 = (u3[j] < u3[i] && v3[k] < v3[i]) ? 1.0 : 0.0;
  double f32 = (u3[k] < u3[i] && v3[j] < v3[i]) ? 1.0 : 0.0;
  double f33 = (u3[i] < u3[j] && v3[k] < v3[j]) ? 1.0 : 0.0;
  double f34 = (u3[k] < u3[j] && v3[i] < v3[j]) ? 1.0 : 0.0;
  double f35 = (u3[i] < u3[k] && v3[j] < v3[k]) ? 1.0 : 0.0;
  double f36 = (u3[j] < u3[k] && v3[i] < v3[k]) ? 1.0 : 0.0;
  double f3 = (f31 + f32 + f33 + f34 + f35 + f36) / 6.0;
  
  NumericVector result(3);
  result[0] = f1;
  result[1] = f2;
  result[2] = f3;
  return result;
}
')

cppFunction('
List newton_loop_cpp(int n, NumericVector u1, NumericVector v1,
                     NumericVector u2, NumericVector v2,
                     NumericVector u3, NumericVector v3,
                     NumericVector beta, NumericMatrix Di, 
                     NumericMatrix Vi, NumericVector hi) {
  
  NumericVector U(3);
  NumericMatrix Wr(3, 3);
  
  // Initialize
  for(int i = 0; i < 3; i++) {
    U[i] = 0.0;
    for(int j = 0; j < 3; j++) {
      Wr(i, j) = 0.0;
    }
  }
  
  // Triple nested loop
  for(int i = 1; i <= n-2; i++) {
    for(int j = i+1; j <= n-1; j++) {
      for(int k = j+1; k <= n; k++) {
        
        // Compute fi
        NumericVector fi(3);
        // Convert to 0-based indexing for C++
        int ii = i-1, jj = j-1, kk = k-1;
        
        // Time point 1
        double f11 = (u1[jj] < u1[ii] && v1[kk] < v1[ii]) ? 1.0 : 0.0;
        double f12 = (u1[kk] < u1[ii] && v1[jj] < v1[ii]) ? 1.0 : 0.0;
        double f13 = (u1[ii] < u1[jj] && v1[kk] < v1[jj]) ? 1.0 : 0.0;
        double f14 = (u1[kk] < u1[jj] && v1[ii] < v1[jj]) ? 1.0 : 0.0;
        double f15 = (u1[ii] < u1[kk] && v1[jj] < v1[kk]) ? 1.0 : 0.0;
        double f16 = (u1[jj] < u1[kk] && v1[ii] < v1[kk]) ? 1.0 : 0.0;
        fi[0] = (f11 + f12 + f13 + f14 + f15 + f16) / 6.0;
        
        // Time point 2
        double f21 = (u2[jj] < u2[ii] && v2[kk] < v2[ii]) ? 1.0 : 0.0;
        double f22 = (u2[kk] < u2[ii] && v2[jj] < v2[ii]) ? 1.0 : 0.0;
        double f23 = (u2[ii] < u2[jj] && v2[kk] < v2[jj]) ? 1.0 : 0.0;
        double f24 = (u2[kk] < u2[jj] && v2[ii] < v2[jj]) ? 1.0 : 0.0;
        double f25 = (u2[ii] < u2[kk] && v2[jj] < v2[kk]) ? 1.0 : 0.0;
        double f26 = (u2[jj] < u2[kk] && v2[ii] < v2[kk]) ? 1.0 : 0.0;
        fi[1] = (f21 + f22 + f23 + f24 + f25 + f26) / 6.0;
        
        // Time point 3
        double f31 = (u3[jj] < u3[ii] && v3[kk] < v3[ii]) ? 1.0 : 0.0;
        double f32 = (u3[kk] < u3[ii] && v3[jj] < v3[ii]) ? 1.0 : 0.0;
        double f33 = (u3[ii] < u3[jj] && v3[kk] < v3[jj]) ? 1.0 : 0.0;
        double f34 = (u3[kk] < u3[jj] && v3[ii] < v3[jj]) ? 1.0 : 0.0;
        double f35 = (u3[ii] < u3[kk] && v3[jj] < v3[kk]) ? 1.0 : 0.0;
        double f36 = (u3[jj] < u3[kk] && v3[ii] < v3[kk]) ? 1.0 : 0.0;
        fi[2] = (f31 + f32 + f33 + f34 + f35 + f36) / 6.0;
        
        // Compute fi - hi
        NumericVector diff(3);
        for(int l = 0; l < 3; l++) {
          diff[l] = fi[l] - hi[l];
        }
        
        // Update U: U = U + Di %*% Vi %*% (fi - hi)
        for(int l = 0; l < 3; l++) {
          double sum = 0.0;
          for(int m = 0; m < 3; m++) {
            double temp = 0.0;
            for(int n = 0; n < 3; n++) {
              temp += Vi(m, n) * diff[n];
            }
            sum += Di(l, m) * temp;
          }
          U[l] += sum;
        }
        
        // Update Wr: Wr = Wr + Di %*% Vi %*% t(Di)
        for(int l = 0; l < 3; l++) {
          for(int m = 0; m < 3; m++) {
            double sum = 0.0;
            for(int p = 0; p < 3; p++) {
              for(int q = 0; q < 3; q++) {
                sum += Di(l, p) * Vi(p, q) * Di(m, q);
              }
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

cppFunction('
NumericVector compute_ui_cpp(int n, int i, NumericVector u1, NumericVector v1,
                            NumericVector u2, NumericVector v2,
                            NumericVector u3, NumericVector v3,
                            NumericMatrix Di, NumericMatrix Vi, 
                            NumericVector hi) {
  
  NumericVector Ui(3);
  for(int l = 0; l < 3; l++) {
    Ui[l] = 0.0;
  }
  
  // Convert to 0-based indexing
  i--;
  
  int count = 0;
  for(int j = 0; j < n; j++) {
    if(j == i || j == n-1) continue;
    
    for(int k = j+1; k < n; k++) {
      if(k == i) continue;
      
      // Compute fi
      NumericVector fi(3);
      
      // Time point 1
      double f11 = (u1[j] < u1[i] && v1[k] < v1[i]) ? 1.0 : 0.0;
      double f12 = (u1[k] < u1[i] && v1[j] < v1[i]) ? 1.0 : 0.0;
      double f13 = (u1[i] < u1[j] && v1[k] < v1[j]) ? 1.0 : 0.0;
      double f14 = (u1[k] < u1[j] && v1[i] < v1[j]) ? 1.0 : 0.0;
      double f15 = (u1[i] < u1[k] && v1[j] < v1[k]) ? 1.0 : 0.0;
      double f16 = (u1[j] < u1[k] && v1[i] < v1[k]) ? 1.0 : 0.0;
      fi[0] = (f11 + f12 + f13 + f14 + f15 + f16) / 6.0;
      
      // Time point 2
      double f21 = (u2[j] < u2[i] && v2[k] < v2[i]) ? 1.0 : 0.0;
      double f22 = (u2[k] < u2[i] && v2[j] < v2[i]) ? 1.0 : 0.0;
      double f23 = (u2[i] < u2[j] && v2[k] < v2[j]) ? 1.0 : 0.0;
      double f24 = (u2[k] < u2[j] && v2[i] < v2[j]) ? 1.0 : 0.0;
      double f25 = (u2[i] < u2[k] && v2[j] < v2[k]) ? 1.0 : 0.0;
      double f26 = (u2[j] < u2[k] && v2[i] < v2[k]) ? 1.0 : 0.0;
      fi[1] = (f21 + f22 + f23 + f24 + f25 + f26) / 6.0;
      
      // Time point 3
      double f31 = (u3[j] < u3[i] && v3[k] < v3[i]) ? 1.0 : 0.0;
      double f32 = (u3[k] < u3[i] && v3[j] < v3[i]) ? 1.0 : 0.0;
      double f33 = (u3[i] < u3[j] && v3[k] < v3[j]) ? 1.0 : 0.0;
      double f34 = (u3[k] < u3[j] && v3[i] < v3[j]) ? 1.0 : 0.0;
      double f35 = (u3[i] < u3[k] && v3[j] < v3[k]) ? 1.0 : 0.0;
      double f36 = (u3[j] < u3[k] && v3[i] < v3[k]) ? 1.0 : 0.0;
      fi[2] = (f31 + f32 + f33 + f34 + f35 + f36) / 6.0;
      
      // Compute fi - hi
      NumericVector diff(3);
      for(int l = 0; l < 3; l++) {
        diff[l] = fi[l] - hi[l];
      }
      
      // Update Ui: Ui = Ui + Di %*% Vi %*% (fi - hi)
      for(int l = 0; l < 3; l++) {
        double sum = 0.0;
        for(int m = 0; m < 3; m++) {
          double temp = 0.0;
          for(int p = 0; p < 3; p++) {
            temp += Vi(m, p) * diff[p];
          }
          sum += Di(l, m) * temp;
        }
        Ui[l] += sum;
      }
      count++;
    }
  }
  
  // Divide by choose(n-1, 2)
  double n_choose_2 = (n-1) * (n-2) / 2.0;
  for(int l = 0; l < 3; l++) {
    Ui[l] /= n_choose_2;
  }
  
  return Ui;
}
')

# matrix inversion function 
matrix_inverse_3x3 <- function(A) {
  det_A <- A[1,1]*(A[2,2]*A[3,3] - A[2,3]*A[3,2]) - 
    A[1,2]*(A[2,1]*A[3,3] - A[2,3]*A[3,1]) + 
    A[1,3]*(A[2,1]*A[3,2] - A[2,2]*A[3,1])
  
  if(abs(det_A) < 1e-10) {
    return(NULL)
  }
  
  inv_A <- matrix(0, 3, 3)
  inv_A[1,1] <- (A[2,2]*A[3,3] - A[2,3]*A[3,2]) / det_A
  inv_A[1,2] <- -(A[1,2]*A[3,3] - A[1,3]*A[3,2]) / det_A
  inv_A[1,3] <- (A[1,2]*A[2,3] - A[1,3]*A[2,2]) / det_A
  inv_A[2,1] <- -(A[2,1]*A[3,3] - A[2,3]*A[3,1]) / det_A
  inv_A[2,2] <- (A[1,1]*A[3,3] - A[1,3]*A[3,1]) / det_A
  inv_A[2,3] <- -(A[1,1]*A[2,3] - A[1,3]*A[2,1]) / det_A
  inv_A[3,1] <- (A[2,1]*A[3,2] - A[2,2]*A[3,1]) / det_A
  inv_A[3,2] <- -(A[1,1]*A[3,2] - A[1,2]*A[3,1]) / det_A
  inv_A[3,3] <- (A[1,1]*A[2,2] - A[1,2]*A[2,1]) / det_A
  
  return(inv_A)
}

###Generate Trivariate normal for 3 time points

num = 1000 ## Monte Carlo size = 1000
betaMatrix = matrix(0, 3, num)  
sdbeta = matrix(0, 3, num)      
sample_size = 500 #sample size #50 #150 #500
Sigma_beta = vector(mode = "list", length = num)

ToT = 1
l = 1
ind = T

while(ind == T){
  cat("Num = ", l,"\n")
  con = 1
  ToT = ToT + 1
  
  ####simulating the data for 3 time points#####
  n = sample_size 
  mu = 1
  phi = 0.25
  
  # delta1 = 0.5 (same as constant setting)
  # rho1 = (6/pi)*arcsin(delta1/2) = 0.48258374 => beta1 = log((1+rho1)/(1-rho1)) = 1.05269392
  # Set beta2 = 0.2, beta3 = 0.4 (linear trend)
  # rho2 = (exp(beta1+0.2)-1)/(exp(beta1+0.2)+1) = 0.55553169
  # rho3 = (exp(beta1+0.4)-1)/(exp(beta1+0.4)+1) = 0.62082537
  # Back-calculate delta: delta_t = 2*sin(pi*rho_t/6)  
  delta1 = 0.5           # same as constant setting
  delta2 = 0.57358252    # for rho2 = 0.55553169
  delta3 = 0.63873774    # for rho3 = 0.62082537
  
  # 6-dimensional mean vector: (mu1, mu2, mu1, mu2, mu1, mu2)
  Mu = rep(mu, 6)
  
  # 6x6 covariance matrix for 3 time points (time-varying within-time correlations)
  Sigma = matrix(c(1,      delta1, phi,    phi,    phi,    phi,
                   delta1, 1,      phi,    phi,    phi,    phi,
                   phi,    phi,    1,      delta2, phi,    phi,
                   phi,    phi,    delta2, 1,      phi,    phi,
                   phi,    phi,    phi,    phi,    1,      delta3,
                   phi,    phi,    phi,    phi,    delta3, 1), 
                 nrow = 6, byrow = T)
  
  z = mvrnorm(n, Mu, Sigma)
  u1 = z[,1]  # u_i1
  v1 = z[,2]  # v_i1
  u2 = z[,3]  # u_i2
  v2 = z[,4]  # v_i2
  u3 = z[,5]  # u_i3
  v3 = z[,6]  # v_i3
  
  
  #####define the h1, h2, h3##########
  evalh = function(beta){
    h1=(2*exp(beta[1])+1)/(6*(exp(beta[1])+1))
    h2=(2*exp(beta[1]+beta[2])+1)/(6*(exp(beta[1]+beta[2])+1)) 
    h3=(2*exp(beta[1]+beta[3])+1)/(6*(exp(beta[1]+beta[3])+1)) 
    
    matrix(c(h1, h2, h3), ncol=1)
  }
  
  ####define the Ait=hit(1-hit), calculating V^-1###
  evalv = function(beta){
    h1=(2*exp(beta[1])+1)/(6*(exp(beta[1])+1))
    h2=(2*exp(beta[1]+beta[2])+1)/(6*(exp(beta[1]+beta[2])+1)) 
    h3=(2*exp(beta[1]+beta[3])+1)/(6*(exp(beta[1]+beta[3])+1)) 
    
    diag(c(1/(h1*(1-h1)), 1/(h2*(1-h2)), 1/(h3*(1-h3))))
  }
  
  ###Newton Algorithm#######
  
  newton <- function(beta, eps) {
    n = sample_size  # sample size
    n.combn <- choose(n,3)  # all 3-element combinations
    loop = 1
    iter = 0
    
    while(loop == 1) {  
      hi = as.vector(evalh(beta))
      Vi = evalv(beta)
      Di = t(jacobian(evalh, x=c(beta))) 
      
    
      result <- newton_loop_cpp(n, u1, v1, u2, v2, u3, v3, beta, Di, Vi, hi)
      U <- result$U
      Wr <- result$Wr
      
      # Check convergence conditions
      det_Wr <- det(Wr)
      if (!is.na(Wr[1,1]) & (Wr[1,1]!=Inf) & (abs(det_Wr)>1e-5)){
        
        Wr_inv <- matrix_inverse_3x3(Wr)
        if(is.null(Wr_inv)) {
          loop=0
          converge=0
          con <<- 0
          next
        }
        
        beta.new <- beta + Wr_inv %*% U
        if(sqrt(sum((beta.new-beta)^2)) < eps){
          loop <- 0
        }
        beta <- beta.new
        iter <- iter+1
        if(iter>19){
          cat("Not Converge!\n")
          loop <- 0
          converge=0
        } 
        else {converge=1}
        
      }else {
        loop=0
        converge=0
        con <<- 0
      }
    }
    
    ###estimating the variance of parameters beta######
    if(con==0){
      return(list(beta = c(0,0,0), sd=c(0,0,0), iter=0, nsigma = 0)) 
    }else{
      B <- Wr/n.combn #computing matrix B
      
      Sigma.U <- matrix(0, 3, 3) #computing sigma.U
      for (i in 1:n) {
        Ui <- compute_ui_cpp(n, i, u1, v1, u2, v2, u3, v3, Di, Vi, hi)
        Sigma.U <- Sigma.U + Ui %*% t(Ui)/(n-1)
      }     
      
      B_inv <- matrix_inverse_3x3(B)
      if(is.null(B_inv)) {
        return(list(beta = c(0,0,0), sd=c(0,0,0), iter=0, nsigma = 0)) 
      }
      
      Sigma.beta <- 9 * B_inv %*% Sigma.U %*% t(B_inv)
      
      sd.beta <- sqrt(diag(Sigma.beta)/n)  
      
      return(list(beta=beta, sd=sd.beta, iter=iter, conv=converge, Sigma = Sigma.beta))
    } 
  }
  
  #Newton-Raphson with 3 parameters
  temp = newton(c(0,0,0), 1e-6)  
  
  tempbeta = temp$beta
  tempSd = temp$sd
  
  print(tempbeta)
  print(tempSd)
  
  # Check if failed to converge
  if((tempbeta[1]==0) & (tempbeta[2]==0) & (tempbeta[3]==0) & 
     (tempSd[1]==0) & (tempSd[2]==0) & (tempSd[3]==0))
  {
    next
  }
  else{
    betaMatrix[,l] = tempbeta
    sdbeta[,l] = tempSd
    Sigma_beta[[l]] = temp$Sigma
    l = l + 1
  }
  
  
  if(l == (num+1)){
    ind = F
  }
}

#summary
meanBeTa = apply(betaMatrix, MARGIN=1, FUN=mean)
sdBeTa = apply(betaMatrix, MARGIN=1, FUN=sd)
sdMean = apply(sdbeta, MARGIN=1, FUN=mean)

# True parameter values under linear trend
beta2_true = 0.2
beta3_true = 0.4

# hypothesis testing
# Test beta2
index2 = c()
for (i in 1:num){
  temp = (betaMatrix[2,i] - beta2_true)^2/sdbeta[2,i]^2
  if (temp > qchisq(0.95,1)){
    index2[i] = 1
  }
  else{
    index2[i] = 0
  }
}
p_value_beta2 = sum(index2)/num

# Test beta3
index3 = c()
for (i in 1:num){
  temp = (betaMatrix[3,i] - beta3_true)^2/sdbeta[3,i]^2
  if (temp > qchisq(0.95,1)){
    index3[i] = 1
  }
  else{
    index3[i] = 0
  }
}
p_value_beta3 = sum(index3)/num

# Joint test for H0: beta2 = 0.2 and beta3 = 0.4
index_joint = c()
for (i in 1:num){
  beta_sub = betaMatrix[2:3,i] - c(beta2_true, beta3_true)
  
  var_sub = Sigma_beta[[i]][2:3, 2:3]/sample_size  
  
  var_sub_inv <- solve(var_sub)
  temp = t(beta_sub) %*% var_sub_inv %*% beta_sub
  
  if (temp > qchisq(0.95, 2)){
    index_joint[i] = 1
  }
  else{
    index_joint[i] = 0
  }
}
p_value_joint = sum(index_joint)/num

# Print results
cat("Mean estimates:\n")
cat("Beta1:", meanBeTa[1], "\n")
cat("Beta2:", meanBeTa[2], "\n") 
cat("Beta3:", meanBeTa[3], "\n")

cat("\nEmpirical standard errors:\n")
cat("Beta1:", sdBeTa[1], "\n")
cat("Beta2:", sdBeTa[2], "\n")
cat("Beta3:", sdBeTa[3], "\n")

cat("\nMean asymptotic standard errors:\n")
cat("Beta1:", sdMean[1], "\n")
cat("Beta2:", sdMean[2], "\n")
cat("Beta3:", sdMean[3], "\n")

cat("\nType I error rates (H0: beta2=0.2, beta3=0.4):\n")
cat("Beta2 test:", p_value_beta2, "\n")
cat("Beta3 test:", p_value_beta3, "\n")
cat("Joint test:", p_value_joint, "\n")

#rho estimates
rho_beta <- function(beta){
  return ((exp(beta)-1)/(exp(beta)+1))
}
rho_beta(meanBeTa[1])
rho_beta(meanBeTa[1] + meanBeTa[2])
rho_beta(meanBeTa[1] + meanBeTa[3])



