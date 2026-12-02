# Intercepts of the MAR missingness model for the simulation, chosen so that the
# expected observation rates match the targets at t = 2 and t = 3.
#   logit p_i2 = g20 + s21*u_i1 + s22*v_i1
#   logit p_i3 = g30 + s31*u_i2 + s32*v_i2
#   pi_i2 = p_i2,  pi_i3 = p_i2 * p_i3
# Saves gamma_settings.RData, which sim_MAR.R loads.

library(MASS)

settings <- list(
  mu        = 1,       # common mean of all six outcomes
  delta     = 0.5,     # corr(u_t, v_t)
  phi       = 0.25,    # between-time correlation
  slope_t2  = c(1, 1), # (s21, s22)
  slope_t3  = c(1, 1), # (s31, s32)
  target_t2 = 0.85,    # target P(observed at t = 2)
  target_t3 = 0.75,    # target P(observed at t = 3)
  n_large   = 50000,   # Monte Carlo size for solving the intercepts
  seed      = 12345
)
out_file <- "gamma_settings.RData"

make_Sigma <- function(delta, phi) {
  S <- matrix(phi, 6, 6)
  diag(S) <- 1
  for (t in 0:2) S[2 * t + 1, 2 * t + 2] <- S[2 * t + 2, 2 * t + 1] <- delta
  S
}

set.seed(settings$seed)
z <- mvrnorm(settings$n_large, rep(settings$mu, 6),
             make_Sigma(settings$delta, settings$phi))
u1 <- z[, 1]; v1 <- z[, 2]; u2 <- z[, 3]; v2 <- z[, 4]

lin_t2 <- settings$slope_t2[1] * u1 + settings$slope_t2[2] * v1
lin_t3 <- settings$slope_t3[1] * u2 + settings$slope_t3[2] * v2

# g20: mean(p2) = target_t2
g20 <- uniroot(function(g) mean(plogis(g + lin_t2)) - settings$target_t2,
               interval = c(-20, 20), tol = 1e-10)$root
p2 <- plogis(g20 + lin_t2)

# g30: mean(p2 * p3) = target_t3
g30 <- uniroot(function(g) mean(p2 * plogis(g + lin_t3)) - settings$target_t3,
               interval = c(-20, 20), tol = 1e-10)$root
p3 <- plogis(g30 + lin_t3)

# check by simulating the monotone pattern
r2 <- rbinom(settings$n_large, 1, p2)
r3 <- ifelse(r2 == 1, rbinom(settings$n_large, 1, p3), 0)

cat("Solved intercepts:\n")
cat(sprintf("  g20 = %.6f   (t = 2)\n", g20))
cat(sprintf("  g30 = %.6f   (t = 3)\n", g30))
cat("Expected observation rates (cumulative):\n")
cat(sprintf("  t = 2: %.4f (target %.2f)\n", mean(p2), settings$target_t2))
cat(sprintf("  t = 3: %.4f (target %.2f)\n", mean(p2 * p3), settings$target_t3))
cat("Simulated observation rates:\n")
cat(sprintf("  t = 2: %.4f\n  t = 3: %.4f\n", mean(r2), mean(r3)))
cat(sprintf("Conditional rate P(r3 = 1 | r2 = 1): %.4f\n", mean(r3[r2 == 1])))

gamma_settings <- c(settings, list(g20 = g20, g30 = g30))
save(gamma_settings, file = out_file)
cat("Saved to", out_file, "\n")
