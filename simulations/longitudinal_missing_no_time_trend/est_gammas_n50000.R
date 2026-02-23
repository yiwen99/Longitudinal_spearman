# Code to solve for gamma10 and gamma20 

library(MASS)

set.seed(12345)


sample_size <- 50000  # Large sample size for stable estimates
mu1 <- mu2 <- 1
delta <- 0.5   # Within-time correlation
phi <- 0.25    # Between-time correlation

# Target observation rates
target_rate_t2 <- 0.85
target_rate_t3 <- 0.75

# Fixed slope parameters
gamma11 <- gamma12 <- gamma21 <- gamma22 <- 1


# Generate Multivariate Normal data with target observation rates

# Covariance matrix structure
Sigma <- matrix(c(
  1,     delta, phi,   phi,   phi,   phi,
  delta, 1,     phi,   phi,   phi,   phi,
  phi,   phi,   1,     delta, phi,   phi,
  phi,   phi,   delta, 1,     phi,   phi,
  phi,   phi,   phi,   phi,   1,     delta,
  phi,   phi,   phi,   phi,   delta, 1
), nrow=6, byrow=TRUE)

# Generate data
mu <- rep(c(mu1, mu2), 3)
z_full <- mvrnorm(sample_size, mu, Sigma)

# Extract time points
u1 <- z_full[,1]
v1 <- z_full[,2]
u2 <- z_full[,3]
v2 <- z_full[,4]
u3 <- z_full[,5]
v3 <- z_full[,6]

# Prepare z matrix for missing data model
z <- matrix(0, nrow=sample_size, ncol=4)
z[,1:2] <- cbind(u1, v1)  # For t=2 missing model
z[,3:4] <- cbind(u2, v2)  # For t=3 missing model


# Solve for gamma10 (Time point 2): Find gamma10 such that sum(pi2) = 0.85*n
target_n_t2 <- target_rate_t2 * sample_size

solve_gamma10 <- function(gamma10_candidate) {
  # Compute pi2 for all subjects
  linear_pred <- gamma10_candidate + gamma11 * z[,1] + gamma12 * z[,2]
  pi2 <- exp(linear_pred) / (1 + exp(linear_pred))
  
  # Return difference from target
  sum(pi2) - target_n_t2
}

# Use uniroot to solve
gamma10_solution <- uniroot(solve_gamma10, interval=c(-10, 10), tol=1e-8)
gamma10 <- gamma10_solution$root

# Verify
# linear_pred_t2 <- gamma10 + gamma11 * z[,1] + gamma12 * z[,2]
# pi2_values <- exp(linear_pred_t2) / (1 + exp(linear_pred_t2))
# actual_rate_t2 <- sum(pi2_values) / sample_size


# Solve for gamma20 (Time point 3): Find gamma20 such that sum(pi2 * pi3) = 0.75*n
target_n_t3 <- target_rate_t3 * sample_size

solve_gamma20 <- function(gamma20_candidate) {
  # Compute pi3 for all subjects
  linear_pred <- gamma20_candidate + gamma21 * z[,3] + gamma22 * z[,4]
  pi3 <- exp(linear_pred) / (1 + exp(linear_pred))
  
  # Cumulative probability: pi2 * pi3
  cumulative_prob <- pi2_values * pi3
  
  # Return difference from target
  sum(cumulative_prob) - target_n_t3
}

# Use uniroot to solve
gamma20_solution <- uniroot(solve_gamma20, interval=c(-10, 10), tol=1e-8)
gamma20 <- gamma20_solution$root

# Verify
# linear_pred_t3 <- gamma20 + gamma21 * z[,3] + gamma22 * z[,4]
# pi3_values <- exp(linear_pred_t3) / (1 + exp(linear_pred_t3))
# cumulative_prob_t3 <- pi2_values * pi3_values
# actual_rate_t3 <- sum(cumulative_prob_t3) / sample_size



#save(gamma10, gamma20, file = 'initial_gamma10_gamma_20_n50000.RData')
