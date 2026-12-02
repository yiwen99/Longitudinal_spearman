# Simulation: longitudinal Spearman's rho with complete data (3 visits), UGEE.
# Set `sample_size` below, then source this script.

library(MASS)
library(Rcpp)

# ----------------------------- settings --------------------------------------
sample_size <- 500           # 50, 150 or 500
num_sim     <- 1000
base_seed   <- 1000
tol         <- 1e-6
max_iter    <- 50
mu          <- 1
delta       <- 0.5           # corr(u_t, v_t)
phi         <- 0.25          # between-time correlation
out_file    <- sprintf("sim_complete_n%d_seed%d.RData", sample_size, base_seed)

rho_true   <- 6 / pi * asin(delta / 2)
beta_true  <- c(log((1 + rho_true) / (1 - rho_true)), 0, 0)
para_names <- c("beta1", "beta2", "beta3")

# ----------------------------- C++ core --------------------------------------
sourceCpp(code = '
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// I(a < b) + 0.5 I(a == b)
static inline double kmid(double a, double b) {
  return a < b ? 1.0 : (a == b ? 0.5 : 0.0);
}

// symmetrized Spearman kernel over the 6 orderings of (i, j, k)
static inline double phi_c(const NumericVector& u, const NumericVector& v,
                           int i, int j, int k) {
  double s = kmid(u[j], u[i]) * kmid(v[k], v[i]) +
             kmid(u[k], u[i]) * kmid(v[j], v[i]) +
             kmid(u[i], u[j]) * kmid(v[k], v[j]) +
             kmid(u[k], u[j]) * kmid(v[i], v[j]) +
             kmid(u[i], u[k]) * kmid(v[j], v[k]) +
             kmid(u[j], u[k]) * kmid(v[i], v[k]);
  return s / 6.0;
}

// One pass over all triplets: score U, information W, per-subject Ui (optional)
// [[Rcpp::export]]
List triplet_sums_complete(NumericVector u1, NumericVector v1,
                           NumericVector u2, NumericVector v2,
                           NumericVector u3, NumericVector v3,
                           NumericVector beta, bool want_meat) {
  int n = u1.size();

  double eta[3] = {beta[0], beta[0] + beta[1], beta[0] + beta[2]};
  double h[3], dh[3], vinv[3];
  for (int t = 0; t < 3; t++) {
    double e = std::exp(eta[t]);
    h[t]    = (2.0 * e + 1.0) / (6.0 * (e + 1.0));
    dh[t]   = e / (6.0 * (e + 1.0) * (e + 1.0));
    vinv[t] = 1.0 / (h[t] * (1.0 - h[t]));
  }
  double Db[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
  Db[0][0] = dh[0];
  Db[1][0] = dh[1]; Db[1][1] = dh[1];
  Db[2][0] = dh[2]; Db[2][2] = dh[2];

  double C[3][3];
  for (int t = 0; t < 3; t++)
    for (int a = 0; a < 3; a++) C[t][a] = Db[t][a] * vinv[t];

  NumericVector U(3), sumF(3);
  NumericMatrix W(3, 3);
  NumericMatrix Ui(want_meat ? n : 1, 3);
  double ntrip = 0.0;

  for (int i = 0; i < n - 2; i++) {
    for (int j = i + 1; j < n - 1; j++) {
      for (int k = j + 1; k < n; k++) {
        double f[3] = {phi_c(u1, v1, i, j, k),
                       phi_c(u2, v2, i, j, k),
                       phi_c(u3, v3, i, j, k)};
        double ut[3] = {0, 0, 0};
        for (int t = 0; t < 3; t++) {
          double S = f[t] - h[t];
          for (int a = 0; a < 3; a++) ut[a] += C[t][a] * S;
          sumF[t] += f[t];
        }
        ntrip += 1.0;

        for (int a = 0; a < 3; a++) U[a] += ut[a];
        if (want_meat) {
          for (int a = 0; a < 3; a++) {
            Ui(i, a) += ut[a]; Ui(j, a) += ut[a]; Ui(k, a) += ut[a];
          }
        }
      }
    }
  }

  // no covariates: D V^{-1} D^T is the same for every triplet
  for (int t = 0; t < 3; t++)
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++)
        W(a, b) += ntrip * vinv[t] * Db[t][a] * Db[t][b];

  return List::create(_["U"] = U, _["W"] = W, _["Ui"] = Ui,
                      _["sumF"] = sumF, _["ntrip"] = ntrip);
}
')

# ----------------------------- helpers ---------------------------------------
make_Sigma <- function(delta, phi) {
  S <- matrix(phi, 6, 6)
  diag(S) <- 1
  for (t in 0:2) S[2 * t + 1, 2 * t + 2] <- S[2 * t + 2, 2 * t + 1] <- delta
  S
}
rho_of <- function(eta) (exp(eta) - 1) / (exp(eta) + 1)

gen_data <- function(n) {
  z <- mvrnorm(n, rep(mu, 6), make_Sigma(delta, phi))
  list(u1 = z[, 1], v1 = z[, 2], u2 = z[, 3], v2 = z[, 4],
       u3 = z[, 5], v3 = z[, 6])
}

call_sums <- function(d, beta, want_meat) {
  triplet_sums_complete(d$u1, d$v1, d$u2, d$v2, d$u3, d$v3, beta, want_meat)
}

fit_one <- function(d) {
  n <- length(d$u1)
  para <- c(0, 0, 0)

  converged <- FALSE
  for (iter in 1:max_iter) {
    s <- call_sums(d, para, FALSE)
    step <- tryCatch(solve(s$W, s$U), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step)))
      return(list(converged = FALSE, reason = "singular Jacobian"))
    para <- para + step
    if (max(abs(para)) > 20) return(list(converged = FALSE, reason = "divergence"))
    if (sqrt(sum(step^2)) < tol) { converged <- TRUE; break }
  }
  if (!converged) return(list(converged = FALSE, reason = "max_iter reached"))

  # sandwich variance
  s  <- call_sums(d, para, TRUE)
  N3 <- choose(n, 3); C2 <- choose(n - 1, 2)
  Ui <- s$Ui / C2
  meat <- crossprod(Ui) / (n - 1)
  Binv <- tryCatch(solve(s$W / N3), error = function(e) NULL)
  if (is.null(Binv)) return(list(converged = FALSE, reason = "singular B"))
  Sig <- 9 * Binv %*% meat %*% t(Binv)   # asymptotic var of sqrt(n)(beta_hat - beta)

  eta_hat <- c(para[1], para[1] + para[2], para[1] + para[3])
  rho_hat <- rho_of(eta_hat)
  rho_closed <- 12 * s$sumF / s$ntrip - 3

  list(converged = TRUE, iter = iter, para = para,
       Sigma = Sig, se = sqrt(diag(Sig) / n),
       rho = rho_hat, closed_diff = max(abs(rho_hat - rho_closed)))
}

# ----------------------------- main loop -------------------------------------
res <- vector("list", num_sim)
fail_reasons <- character(0)
attempts <- 0; l <- 0
t_start <- Sys.time()
while (l < num_sim) {
  attempts <- attempts + 1
  set.seed(base_seed + attempts)
  d <- gen_data(sample_size)
  tm <- system.time(fit <- fit_one(d))["elapsed"]
  if (!fit$converged) {
    fail_reasons <- c(fail_reasons, fit$reason)
    next
  }
  l <- l + 1
  fit$time <- tm
  res[[l]] <- fit
  if (l %% 50 == 0)
    cat(sprintf("n = %d: %d / %d replicates done (%d attempts)\n",
                sample_size, l, num_sim, attempts))
}
total_time <- difftime(Sys.time(), t_start, units = "mins")

# ----------------------------- summary ---------------------------------------
P     <- t(sapply(res, `[[`, "para")); colnames(P)  <- para_names
SE    <- t(sapply(res, `[[`, "se"));   colnames(SE) <- para_names
RHO   <- t(sapply(res, `[[`, "rho"))
cdiff <- sapply(res, `[[`, "closed_diff")
times <- sapply(res, `[[`, "time")
iters <- sapply(res, `[[`, "iter")

tab <- data.frame(
  true       = round(beta_true, 4),
  mean_est   = round(colMeans(P), 4),
  bias       = round(colMeans(P) - beta_true, 4),
  mc_se_bias = round(apply(P, 2, sd) / sqrt(num_sim), 4),
  emp_SE     = round(apply(P, 2, sd), 4),
  asy_SE     = round(colMeans(SE), 4),
  cover      = round(colMeans(abs(P - matrix(beta_true, num_sim, 3, byrow = TRUE)) < 1.96 * SE), 3),
  row.names  = para_names)

wald1 <- function(est, se) mean((est / se)^2 > qchisq(0.95, 1))
joint <- mean(sapply(res, function(r) {
  b <- r$para[2:3]; V <- r$Sigma[2:3, 2:3] / sample_size
  as.numeric(t(b) %*% solve(V) %*% b) > qchisq(0.95, 2)
}))
typeI <- c(beta2 = wald1(P[, 2], SE[, 2]), beta3 = wald1(P[, 3], SE[, 3]),
           joint = joint)

rho_tab <- rbind(true = rep(rho_true, 3), UGEE = colMeans(RHO))
colnames(rho_tab) <- c("t1", "t2", "t3")

cat("\n================ RESULTS: n =", sample_size, "(complete data) ================\n")
cat(sprintf("Successful replicates: %d of %d attempts (%.1f%% failed)\n",
            num_sim, attempts, 100 * (attempts - num_sim) / attempts))
if (length(fail_reasons)) print(table(fail_reasons))
cat("\nParameter estimates:\n"); print(tab)
cat("\nType-I error rates (nominal 0.05):\n"); print(round(typeI, 3))
cat("\nMean rho estimates:\n"); print(round(rho_tab, 4))
cat(sprintf("Newton iterations per fit: mean %.2f, max %d\n", mean(iters), max(iters)))
cat(sprintf("Runtime per fit: mean %.2f s, median %.2f s",
            mean(times), median(times)))

save(res, tab, typeI, rho_tab, P, SE, RHO, times, iters,
     attempts, fail_reasons, sample_size, base_seed, file = out_file)
cat("Saved to", out_file, "\n")
