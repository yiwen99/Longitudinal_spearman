# Simulation: longitudinal Spearman's rho under MAR with a monotone missing
# pattern (3 visits), UWGEE.
# Run sim_MAR_gamma_settings.R first. Set `sample_size` below, then source this script.

library(MASS)
library(Rcpp)

# ----------------------------- settings --------------------------------------
sample_size  <- 500          # 50, 150 or 500
num_sim      <- 1000
base_seed    <- 2025
gamma_file   <- "gamma_settings.RData"
tol          <- 1e-6
max_iter     <- 50
out_file     <- sprintf("sim_MAR_n%d_seed%d.RData", sample_size, base_seed)

load(gamma_file)
gs <- gamma_settings
rho_true   <- 6 / pi * asin(gs$delta / 2)
beta_true  <- c(log((1 + rho_true) / (1 - rho_true)), 0, 0)
gamma_true <- c(gs$g20, gs$slope_t2, gs$g30, gs$slope_t3)
para_names <- c("beta1", "beta2", "beta3",
                "g20", "g21", "g22", "g30", "g31", "g32")

# ----------------------------- C++ core --------------------------------------
sourceCpp(code = '
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

static inline double expit(double x) { return 1.0 / (1.0 + std::exp(-x)); }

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

// One pass over all triplets at theta = (beta, gamma):
// score U, block-diagonal information Wbd, beta-by-gamma block Wcross,
// per-subject Ui (optional), and sums used for diagnostics
// [[Rcpp::export]]
List triplet_sums(NumericVector u1, NumericVector v1,
                  NumericVector u2, NumericVector v2,
                  NumericVector u3, NumericVector v3,
                  IntegerVector r2, IntegerVector r3,
                  NumericVector beta, NumericVector gamma,
                  bool want_meat) {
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

  // one-step observation probabilities
  std::vector<double> p2(n), p3(n, 0.0);
  for (int l = 0; l < n; l++) {
    p2[l] = expit(gamma[0] + gamma[1] * u1[l] + gamma[2] * v1[l]);
    if (r2[l] == 1)
      p3[l] = expit(gamma[3] + gamma[4] * u2[l] + gamma[5] * v2[l]);
  }

  NumericVector U(9);
  NumericMatrix Wbd(9, 9), Wcross(3, 6);
  NumericMatrix Ui(want_meat ? n : 1, 9);
  NumericVector sumD(3), sumDf(3), sumF_cc(3), n_cc(3);

  for (int i = 0; i < n - 2; i++) {
    for (int j = i + 1; j < n - 1; j++) {
      for (int k = j + 1; k < n; k++) {
        int id[3] = {i, j, k};
        double ut[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};

        // t = 1 (always observed)
        double f0 = phi_c(u1, v1, i, j, k);
        double S0 = f0 - h[0];
        for (int a = 0; a < 3; a++) ut[a] += Db[0][a] * vinv[0] * S0;
        sumD[0] += 1.0; sumDf[0] += f0; sumF_cc[0] += f0; n_cc[0] += 1.0;

        // t = 2
        if (r2[i] == 1 && r2[j] == 1 && r2[k] == 1) {
          double D1 = 1.0 / (p2[i] * p2[j] * p2[k]);
          double f1 = phi_c(u2, v2, i, j, k);
          double S1 = f1 - h[1];
          for (int a = 0; a < 3; a++) ut[a] += Db[1][a] * vinv[1] * D1 * S1;
          sumD[1] += D1; sumDf[1] += D1 * f1; sumF_cc[1] += f1; n_cc[1] += 1.0;
          double G[3] = {0, 0, 0};
          for (int m = 0; m < 3; m++) {
            int l = id[m];
            double q = 1.0 - p2[l];
            G[0] += q; G[1] += q * u1[l]; G[2] += q * v1[l];
          }
          for (int a = 0; a < 3; a++)
            for (int c = 0; c < 3; c++)
              Wcross(a, c) += Db[1][a] * vinv[1] * S1 * D1 * G[c];
        }

        // t = 3, weight uses cumulative probability p2 * p3
        if (r3[i] == 1 && r3[j] == 1 && r3[k] == 1) {
          double D2 = 1.0 / (p2[i] * p3[i] * p2[j] * p3[j] * p2[k] * p3[k]);
          double f2 = phi_c(u3, v3, i, j, k);
          double S2 = f2 - h[2];
          for (int a = 0; a < 3; a++) ut[a] += Db[2][a] * vinv[2] * D2 * S2;
          sumD[2] += D2; sumDf[2] += D2 * f2; sumF_cc[2] += f2; n_cc[2] += 1.0;
          double G[6] = {0, 0, 0, 0, 0, 0};
          for (int m = 0; m < 3; m++) {
            int l = id[m];
            double q2 = 1.0 - p2[l], q3 = 1.0 - p3[l];
            G[0] += q2; G[1] += q2 * u1[l]; G[2] += q2 * v1[l];
            G[3] += q3; G[4] += q3 * u2[l]; G[5] += q3 * v2[l];
          }
          for (int a = 0; a < 3; a++)
            for (int c = 0; c < 6; c++)
              Wcross(a, c) += Db[2][a] * vinv[2] * S2 * D2 * G[c];
        }

        // missingness model, t = 2
        {
          double var2 = 0, res2 = 0, Dg[3] = {0, 0, 0};
          for (int m = 0; m < 3; m++) {
            int l = id[m];
            double w = p2[l] * (1.0 - p2[l]);
            var2 += w; res2 += r2[l] - p2[l];
            Dg[0] += w; Dg[1] += w * u1[l]; Dg[2] += w * v1[l];
          }
          for (int c = 0; c < 3; c++) ut[3 + c] += Dg[c] / var2 * res2;
          for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
              Wbd(3 + a, 3 + b) += Dg[a] * Dg[b] / var2;
        }

        // missingness model, t = 3 (only subjects observed at t = 2 are at risk)
        {
          double var3 = 0, res3 = 0, Dg[3] = {0, 0, 0};
          for (int m = 0; m < 3; m++) {
            int l = id[m];
            if (r2[l] != 1) continue;
            double w = p3[l] * (1.0 - p3[l]);
            var3 += w; res3 += r3[l] - p3[l];
            Dg[0] += w; Dg[1] += w * u2[l]; Dg[2] += w * v2[l];
          }
          if (var3 > 0) {
            for (int c = 0; c < 3; c++) ut[6 + c] += Dg[c] / var3 * res3;
            for (int a = 0; a < 3; a++)
              for (int b = 0; b < 3; b++)
                Wbd(6 + a, 6 + b) += Dg[a] * Dg[b] / var3;
          }
        }

        for (int c = 0; c < 9; c++) U[c] += ut[c];
        if (want_meat) {
          for (int m = 0; m < 3; m++)
            for (int c = 0; c < 9; c++) Ui(id[m], c) += ut[c];
        }
      }
    }
  }

  for (int t = 0; t < 3; t++)
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++)
        Wbd(a, b) += sumD[t] * vinv[t] * Db[t][a] * Db[t][b];

  return List::create(_["U"] = U, _["Wbd"] = Wbd, _["Wcross"] = Wcross,
                      _["Ui"] = Ui, _["sumD"] = sumD, _["sumDf"] = sumDf,
                      _["sumF_cc"] = sumF_cc, _["n_cc"] = n_cc);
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
  z  <- mvrnorm(n, rep(gs$mu, 6), make_Sigma(gs$delta, gs$phi))
  p2 <- plogis(gs$g20 + gs$slope_t2[1] * z[, 1] + gs$slope_t2[2] * z[, 2])
  r2 <- rbinom(n, 1, p2)
  p3 <- plogis(gs$g30 + gs$slope_t3[1] * z[, 3] + gs$slope_t3[2] * z[, 4])
  r3 <- ifelse(r2 == 1, rbinom(n, 1, p3), 0L)    # monotone pattern
  d <- list(u1 = z[, 1], v1 = z[, 2], u2 = z[, 3], v2 = z[, 4],
            u3 = z[, 5], v3 = z[, 6], r2 = as.integer(r2), r3 = as.integer(r3))
  d$u2[r2 == 0] <- NA; d$v2[r2 == 0] <- NA
  d$u3[r3 == 0] <- NA; d$v3[r3 == 0] <- NA
  d
}

call_sums <- function(d, para, want_meat) {
  triplet_sums(d$u1, d$v1, d$u2, d$v2, d$u3, d$v3, d$r2, d$r3,
               para[1:3], para[4:9], want_meat)
}

fit_one <- function(d) {
  n <- length(d$u1)
  # missingness model is not estimable without both dropout and retention
  if (sum(d$r2) %in% c(0, length(d$r2))) {
    return(list(converged = FALSE, reason = "no dropout (or no retention) between t=1 and t=2"))
  }
  if (sum(d$r3[d$r2 == 1]) %in% c(0, sum(d$r2))) {
    return(list(converged = FALSE, reason = "no dropout (or no retention) between t=2 and t=3"))
  }
  # starting values for gamma from logistic regressions
  g2 <- coef(glm(d$r2 ~ d$u1 + d$v1, family = binomial))
  ok <- d$r2 == 1
  g3 <- coef(glm(d$r3[ok] ~ d$u2[ok] + d$v2[ok], family = binomial))
  para <- c(0, 0, 0, g2, g3)
  if (any(!is.finite(para))) return(list(converged = FALSE, reason = "glm start failed"))

  converged <- FALSE
  for (iter in 1:max_iter) {
    s <- call_sums(d, para, FALSE)
    step <- tryCatch(solve(s$Wbd, s$U), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step)))
      return(list(converged = FALSE, reason = "singular Jacobian"))
    para <- para + step
    if (max(abs(para)) > 20) return(list(converged = FALSE, reason = "divergence"))
    if (sqrt(sum(step^2)) < tol) { converged <- TRUE; break }
  }
  if (!converged) return(list(converged = FALSE, reason = "max_iter reached"))

  # sandwich variance; full B includes the beta-by-gamma block
  s  <- call_sums(d, para, TRUE)
  N3 <- choose(n, 3); C2 <- choose(n - 1, 2)
  Ui <- s$Ui / C2
  meat <- crossprod(Ui) / (n - 1)
  Wfull <- s$Wbd
  Wfull[1:3, 4:9] <- s$Wcross
  sand <- function(W) {
    Binv <- tryCatch(solve(W / N3), error = function(e) NULL)
    if (is.null(Binv)) return(NULL)
    9 * Binv %*% meat %*% t(Binv)
  }
  Sig_full <- sand(Wfull); Sig_bd <- sand(s$Wbd)
  if (is.null(Sig_full) || is.null(Sig_bd))
    return(list(converged = FALSE, reason = "singular B"))

  eta_hat <- c(para[1], para[1] + para[2], para[1] + para[3])
  rho_hat <- rho_of(eta_hat)
  rho_hajek <- 12 * s$sumDf / s$sumD - 3
  rho_cc    <- 12 * s$sumF_cc / s$n_cc - 3          # complete-case comparator

  list(converged = TRUE, iter = iter, para = para,
       Sigma_full = Sig_full, Sigma_bd = Sig_bd,
       se_full = sqrt(diag(Sig_full) / n), se_bd = sqrt(diag(Sig_bd) / n),
       rho = rho_hat, rho_cc = rho_cc,
       hajek_diff = max(abs(rho_hat - rho_hajek)),
       miss = c(t2 = 1 - mean(d$r2), t3 = 1 - mean(d$r3)))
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
P      <- t(sapply(res, `[[`, "para"));     colnames(P) <- para_names
SEf    <- t(sapply(res, `[[`, "se_full"));  colnames(SEf) <- para_names
SEb    <- t(sapply(res, `[[`, "se_bd"));    colnames(SEb) <- para_names
RHO    <- t(sapply(res, `[[`, "rho"))
RHO_cc <- t(sapply(res, `[[`, "rho_cc"))
hajek  <- sapply(res, `[[`, "hajek_diff")
times  <- sapply(res, `[[`, "time")
MISS   <- t(sapply(res, `[[`, "miss"))

truth <- c(beta_true, gamma_true)
tab <- data.frame(
  true        = round(truth, 4),
  mean_est    = round(colMeans(P), 4),
  bias        = round(colMeans(P) - truth, 4),
  mc_se_bias  = round(apply(P, 2, sd) / sqrt(num_sim), 4),
  emp_SE      = round(apply(P, 2, sd), 4),
  asy_SE_full = round(colMeans(SEf), 4),
  asy_SE_bd   = round(colMeans(SEb), 4),
  cover_full  = round(colMeans(abs(P - matrix(truth, num_sim, 9, byrow = TRUE)) < 1.96 * SEf), 3),
  cover_bd    = round(colMeans(abs(P - matrix(truth, num_sim, 9, byrow = TRUE)) < 1.96 * SEb), 3),
  row.names = para_names)

wald1 <- function(est, se) mean((est / se)^2 > qchisq(0.95, 1))
joint <- function(which) mean(sapply(res, function(r) {
  b <- r$para[2:3]; V <- r[[which]][2:3, 2:3] / sample_size
  as.numeric(t(b) %*% solve(V) %*% b) > qchisq(0.95, 2)
}))
typeI <- rbind(
  full_B = c(beta2 = wald1(P[, 2], SEf[, 2]), beta3 = wald1(P[, 3], SEf[, 3]),
             joint = joint("Sigma_full")),
  block_diag_B = c(beta2 = wald1(P[, 2], SEb[, 2]), beta3 = wald1(P[, 3], SEb[, 3]),
                   joint = joint("Sigma_bd")))

rho_tab <- rbind(true = rep(rho_true, 3),
                 UWGEE = colMeans(RHO),
                 complete_case = colMeans(RHO_cc))
colnames(rho_tab) <- c("t1", "t2", "t3")

cat("\n================ RESULTS: n =", sample_size, "================\n")
cat(sprintf("Successful replicates: %d of %d attempts (%.1f%% failed)\n",
            num_sim, attempts, 100 * (attempts - num_sim) / attempts))
if (length(fail_reasons)) print(table(fail_reasons))
cat(sprintf("Average missing rate: t2 = %.3f, t3 = %.3f\n",
            mean(MISS[, 1]), mean(MISS[, 2])))
cat("\nParameter estimates (asy_SE_full includes the beta-gamma block; asy_SE_bd does not):\n")
print(tab)
cat("\nType-I error rates (nominal 0.05):\n"); print(round(typeI, 3))
cat("\nMean rho estimates:\n"); print(round(rho_tab, 4))
cat(sprintf("Runtime per fit: mean %.2f s, median %.2f s",
            mean(times), median(times)))

save(res, tab, typeI, rho_tab, P, SEf, SEb, RHO, RHO_cc, times,
     attempts, fail_reasons, gamma_settings, sample_size, file = out_file)
cat("Saved to", out_file, "\n")
