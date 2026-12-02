# UWGEE for longitudinal Spearman's rho under MAR with a monotone missing pattern.
# Binary covariates: triplet-level indicators (all_have, mixed; reference all_lack).
# Continuous covariates: triplet average. Working independence.

library(MASS)
library(Rcpp)

sourceCpp(code = '
// Parameters: beta = (b1, b2, b3, b4, [all_have, mixed] x nb, cont x nc)
//             gamma = (alpha0, alpha1, alpha2, delta2, delta3)
// Missingness model for visit t, among subjects observed at visit t-1:
//   logit p_lt = alpha0 + delta_t + alpha1*u_l,t-1 + alpha2*v_l,t-1  (delta_4 = 0)
// Matrices are column-major: U4[l + n*t], Zb[l + n*c].
#include <cmath>
#include <vector>

static inline double kmid(double a, double b) {        // I(a<b) + 0.5 I(a==b)
  return a < b ? 1.0 : (a == b ? 0.5 : 0.0);
}

static inline double phi_c(const double* u, const double* v, int i, int j, int k) {
  double s = kmid(u[j], u[i]) * kmid(v[k], v[i]) + kmid(u[k], u[i]) * kmid(v[j], v[i]) +
             kmid(u[i], u[j]) * kmid(v[k], v[j]) + kmid(u[k], u[j]) * kmid(v[i], v[j]) +
             kmid(u[i], u[k]) * kmid(v[j], v[k]) + kmid(u[j], u[k]) * kmid(v[i], v[k]);
  return s / 6.0;
}

// design vector of the missingness model for subject l at visit t (t = 1..3)
static inline void xmiss(int n, const double* U4, const double* V4, int l, int t, double* x) {
  x[0] = 1.0;
  x[1] = U4[l + n * (t - 1)];
  x[2] = V4[l + n * (t - 1)];
  x[3] = (t == 1) ? 1.0 : 0.0;
  x[4] = (t == 2) ? 1.0 : 0.0;
}

void frm_triplet_pass(int n, int nb, int nc,
                      const double* U4, const double* V4, const int* O4,
                      const double* Zb, const double* Zc,
                      const double* beta, const double* gamma, bool want_meat,
                      double* Uout, double* Wbd, double* Wcross, double* Ui,
                      double* nTrip) {
  const int nbeta = 4 + 2 * nb + nc, ng = 5, np = nbeta + ng;
  for (int a = 0; a < np; a++) Uout[a] = 0.0;
  for (int a = 0; a < np * np; a++) Wbd[a] = 0.0;
  for (int a = 0; a < nbeta * ng; a++) Wcross[a] = 0.0;
  if (want_meat) for (int a = 0; a < n * np; a++) Ui[a] = 0.0;
  for (int t = 0; t < 4; t++) nTrip[t] = 0.0;

  // one-step observation probabilities and at-risk flags
  std::vector<double> P(n * 4, 1.0);
  std::vector<int> risk(n * 4, 0);
  for (int l = 0; l < n; l++) {
    for (int t = 1; t < 4; t++) {
      if (O4[l + n * (t - 1)] != 1) continue;
      risk[l + n * t] = 1;
      double x[5]; xmiss(n, U4, V4, l, t, x);
      double lin = 0.0;
      for (int c = 0; c < ng; c++) lin += gamma[c] * x[c];
      P[l + n * t] = 1.0 / (1.0 + std::exp(-lin));
    }
  }

  std::vector<double> xb(nbeta), ut(np), G(ng);
  for (int i = 0; i < n - 2; i++)
  for (int j = i + 1; j < n - 1; j++)
  for (int k = j + 1; k < n; k++) {
    int id[3] = {i, j, k};
    for (int a = 0; a < np; a++) ut[a] = 0.0;

    // covariate part of the linear predictor
    double eta_cov = 0.0;
    std::vector<double> xcov(nbeta, 0.0);
    for (int c = 0; c < nb; c++) {
      double z0 = Zb[i + n * c], z1 = Zb[j + n * c], z2 = Zb[k + n * c];
      bool all_have = (z0 == 1.0 && z1 == 1.0 && z2 == 1.0);
      bool all_lack = (z0 == 0.0 && z1 == 0.0 && z2 == 0.0);
      int idx = 4 + 2 * c;
      if (all_have) { xcov[idx] = 1.0; eta_cov += beta[idx]; }
      else if (!all_lack) { xcov[idx + 1] = 1.0; eta_cov += beta[idx + 1]; }  // mixed
    }
    for (int c = 0; c < nc; c++) {
      int idx = 4 + 2 * nb + c;
      double avg = (Zc[i + n * c] + Zc[j + n * c] + Zc[k + n * c]) / 3.0;
      xcov[idx] = avg; eta_cov += beta[idx] * avg;
    }

    // correlation part, visits 1..4
    for (int t = 0; t < 4; t++) {
      if (!(O4[i + n * t] == 1 && O4[j + n * t] == 1 && O4[k + n * t] == 1)) continue;
      nTrip[t] += 1.0;
      const double* u = U4 + n * t; const double* v = V4 + n * t;
      double f = phi_c(u, v, i, j, k);
      double eta = beta[0] + (t > 0 ? beta[t] : 0.0) + eta_cov;
      double e = std::exp(eta);
      double h = (2.0 * e + 1.0) / (6.0 * (e + 1.0));
      double dh = e / (6.0 * (e + 1.0) * (e + 1.0));
      double vinv = 1.0 / (h * (1.0 - h));
      // IPW weight from cumulative observation probabilities; G = -d log w / d gamma
      double w = 1.0;
      for (int a = 0; a < ng; a++) G[a] = 0.0;
      for (int m = 0; m < 3; m++) {
        int l = id[m];
        for (int s = 1; s <= t; s++) {
          double p = P[l + n * s];
          w /= p;
          double x[5]; xmiss(n, U4, V4, l, s, x);
          for (int a = 0; a < ng; a++) G[a] += (1.0 - p) * x[a];
        }
      }
      for (int a = 0; a < nbeta; a++) xb[a] = xcov[a];
      xb[0] = 1.0; if (t > 0) xb[t] = 1.0;
      double S = f - h;
      double cU = dh * vinv * w * S;
      double cW = dh * dh * vinv * w;
      for (int a = 0; a < nbeta; a++) {
        if (xb[a] == 0.0) continue;
        ut[a] += cU * xb[a];
        for (int b = 0; b < nbeta; b++) Wbd[a + np * b] += cW * xb[a] * xb[b];
        if (t > 0) for (int c = 0; c < ng; c++) Wcross[a + nbeta * c] += cU * xb[a] * G[c];
      }
    }

    // missingness part, visits 2..4, subjects at risk only
    for (int t = 1; t < 4; t++) {
      double var = 0.0, res = 0.0, Dg[5] = {0, 0, 0, 0, 0};
      for (int m = 0; m < 3; m++) {
        int l = id[m];
        if (!risk[l + n * t]) continue;
        double p = P[l + n * t], q = p * (1.0 - p);
        double x[5]; xmiss(n, U4, V4, l, t, x);
        var += q; res += (O4[l + n * t] == 1 ? 1.0 : 0.0) - p;
        for (int a = 0; a < ng; a++) Dg[a] += q * x[a];
      }
      if (var <= 0.0) continue;
      for (int a = 0; a < ng; a++) {
        ut[nbeta + a] += Dg[a] * res / var;
        for (int b = 0; b < ng; b++) Wbd[(nbeta + a) + np * (nbeta + b)] += Dg[a] * Dg[b] / var;
      }
    }

    for (int a = 0; a < np; a++) Uout[a] += ut[a];
    if (want_meat)
      for (int m = 0; m < 3; m++)
        for (int a = 0; a < np; a++) Ui[id[m] + n * a] += ut[a];
  }
}

#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List frm_mar_pass_cpp(NumericMatrix U4, NumericMatrix V4, IntegerMatrix O4,
                      NumericMatrix Zb, NumericMatrix Zc,
                      NumericVector beta, NumericVector gamma, bool want_meat) {
  int n = U4.nrow(), nb = Zb.ncol(), nc = Zc.ncol();
  int nbeta = 4 + 2 * nb + nc, np = nbeta + 5;
  NumericVector Uout(np), nTrip(4);
  NumericMatrix Wbd(np, np), Wcross(nbeta, 5), Ui(want_meat ? n : 1, np);
  frm_triplet_pass(n, nb, nc, U4.begin(), V4.begin(), O4.begin(),
                   Zb.begin(), Zc.begin(), beta.begin(), gamma.begin(), want_meat,
                   Uout.begin(), Wbd.begin(), Wcross.begin(),
                   Ui.begin(), nTrip.begin());
  return List::create(_["U"] = Uout, _["Wbd"] = Wbd, _["Wcross"] = Wcross,
                      _["Ui"] = Ui, _["n_triplets"] = nTrip);
}
')

matrix_inverse <- function(A) {
  tryCatch(solve(A), error = function(e) NULL)
}

# logistic regression for starting values of gamma
.logit_start <- function(X, y) {
  fit <- tryCatch(suppressWarnings(glm.fit(X, y, family = binomial())),
                  error = function(e) NULL)
  if (is.null(fit) || any(!is.finite(fit$coefficients))) return(NULL)
  fit$coefficients
}

newton_longitudinal_mar_reduced_hybrid <- function(data_list,
                                                   binary_covariates = NULL,
                                                   continuous_covariates = NULL,
                                                   eps = 1e-6,
                                                   max_iter = 50,
                                                   use_full_sw = TRUE) {
  fail <- function(reason, npara, iter = 0) {
    cat("  MAR fit failed:", reason, "\n")
    list(para = rep(0, npara), sd = rep(0, npara), iter = iter,
         converged = FALSE, fail_reason = reason)
  }

  # ---- data
  u_raw <- list(data_list$u1, data_list$u2, data_list$u3, data_list$u4)
  v_raw <- list(data_list$v1, data_list$v2, data_list$v3, data_list$v4)
  sid   <- list(data_list$sid1, data_list$sid2, data_list$sid3, data_list$sid4)
  n <- length(u_raw[[1]])

  if (!any(sapply(sid, is.null))) {
    # align visits 2-4 to visit-1 subject order by SID
    for (t in 2:4) {
      m <- match(sid[[1]], sid[[t]])
      u_raw[[t]] <- u_raw[[t]][m]
      v_raw[[t]] <- v_raw[[t]][m]
    }
  } else {
    lens <- sapply(c(u_raw, v_raw), length)
    if (any(lens != n)) {
      stop("Visits have different numbers of rows. Rows cannot be matched to ",
           "subjects by position; pass sid1..sid4 in data_list so they can be ",
           "aligned by subject ID.")
    }
  }

  U4 <- sapply(u_raw, as.numeric)
  V4 <- sapply(v_raw, as.numeric)
  O4 <- (!is.na(U4)) & (!is.na(V4))

  # enforce monotone pattern
  n_monotone_fixed <- 0
  for (t in 2:4) {
    bad <- O4[, t] & !O4[, t - 1]
    n_monotone_fixed <- n_monotone_fixed + sum(bad)
    O4[bad, t] <- FALSE
  }
  if (n_monotone_fixed > 0)
    cat("  Note:", n_monotone_fixed,
        "observation(s) after a missing visit were set to missing (monotone pattern)\n")

  # standardize u and v (pooled over visits); ranks and rho are unchanged,
  # missingness slopes are per pooled SD
  center_u <- mean(U4[O4]); scale_u <- sd(U4[O4])
  center_v <- mean(V4[O4]); scale_v <- sd(V4[O4])
  if (!is.finite(scale_u) || scale_u == 0) scale_u <- 1
  if (!is.finite(scale_v) || scale_v == 0) scale_v <- 1
  U4s <- (U4 - center_u) / scale_u
  V4s <- (V4 - center_v) / scale_v
  U4s[!O4] <- 0; V4s[!O4] <- 0   # placeholders, never used

  # ---- covariates
  if (is.null(binary_covariates)) {
    Z_binary <- matrix(0, nrow = n, ncol = 0); binary_names <- NULL
  } else {
    Z_binary <- as.matrix(binary_covariates)
    if (nrow(Z_binary) != n) stop("Binary covariate matrix must have one row per subject")
    if (!all(Z_binary %in% c(0, 1)))
      stop("Binary covariates must be coded 0/1 only (check factor levels, e.g. Race)")
    binary_names <- colnames(Z_binary)
    if (is.null(binary_names)) binary_names <- paste0("BinaryCovar", seq_len(ncol(Z_binary)))
  }
  if (is.null(continuous_covariates)) {
    Z_continuous <- matrix(0, nrow = n, ncol = 0); continuous_names <- NULL
  } else {
    Z_continuous <- as.matrix(continuous_covariates)
    if (nrow(Z_continuous) != n) stop("Continuous covariate matrix must have one row per subject")
    continuous_names <- colnames(Z_continuous)
    if (is.null(continuous_names))
      continuous_names <- paste0("ContinuousCovar", seq_len(ncol(Z_continuous)))
  }
  storage.mode(Z_binary) <- "double"; storage.mode(Z_continuous) <- "double"
  n_binary_cols <- ncol(Z_binary); n_continuous_cols <- ncol(Z_continuous)

  n_beta  <- 4 + 2 * n_binary_cols + n_continuous_cols
  n_gamma <- 5
  npara   <- n_beta + n_gamma

  O4i <- matrix(as.integer(O4), n, 4)

  # ---- starting values for gamma: pooled logistic regression among subjects at risk
  X <- NULL; y <- NULL
  for (t in 2:4) {
    risk <- O4[, t - 1]
    if (!any(risk)) next
    X <- rbind(X, cbind(1, U4s[risk, t - 1], V4s[risk, t - 1],
                        as.numeric(t == 2), as.numeric(t == 3)))
    y <- c(y, as.numeric(O4[risk, t]))
  }
  if (is.null(y) || all(y == 1) || all(y == 0))
    return(fail("no dropout (or no retention) after baseline: missingness model not estimable", npara))
  gamma_start <- .logit_start(X, y)
  if (is.null(gamma_start))
    return(fail("logistic missingness model did not fit (separation?)", npara))

  # ---- Newton-Raphson
  para <- c(rep(0, n_beta), gamma_start)
  converge <- FALSE
  iter <- 0
  for (iter in 1:max_iter) {
    res <- frm_mar_pass_cpp(U4s, V4s, O4i, Z_binary, Z_continuous,
                            para[1:n_beta], para[(n_beta + 1):npara], FALSE)
    step <- tryCatch(solve(res$Wbd, res$U), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step)))
      return(fail("singular information matrix", npara, iter))
    para <- para + step
    if (max(abs(para)) > 30) return(fail("divergence", npara, iter))
    if (sqrt(sum(step^2)) < eps) { converge <- TRUE; break }
  }
  if (!converge) {
    cat("Not Converged!\n")
    return(fail("max_iter reached", npara, iter))
  }

  # ---- sandwich variance (full B includes the beta-by-gamma block)
  res <- frm_mar_pass_cpp(U4s, V4s, O4i, Z_binary, Z_continuous,
                          para[1:n_beta], para[(n_beta + 1):npara], TRUE)
  n_combinations <- choose(n, 3)
  Ui <- res$Ui / choose(n - 1, 2)
  Sigma_U <- crossprod(Ui) / (n - 1)

  W_full <- res$Wbd
  W_full[1:n_beta, (n_beta + 1):npara] <- res$Wcross
  B_full <- W_full / n_combinations
  B_bd   <- res$Wbd / n_combinations
  B_inv  <- matrix_inverse(if (use_full_sw) B_full else B_bd)
  B_inv_bd <- matrix_inverse(B_bd)
  if (is.null(B_inv) || is.null(B_inv_bd))
    return(fail("singular B matrix", npara, iter))

  Sigma_para    <- 9 * B_inv %*% Sigma_U %*% t(B_inv)
  Sigma_para_bd <- 9 * B_inv_bd %*% Sigma_U %*% t(B_inv_bd)
  sd_para    <- sqrt(diag(Sigma_para) / n)
  sd_para_bd <- sqrt(diag(Sigma_para_bd) / n)

  # ---- outputs
  rho_estimates <- numeric(4)
  rho_estimates[1] <- (exp(para[1]) - 1) / (exp(para[1]) + 1)
  for (t in 2:4) {
    cb <- para[1] + para[t]
    rho_estimates[t] <- (exp(cb) - 1) / (exp(cb) + 1)
  }

  # cross-sectional Spearman's rho at each visit, for comparison
  sample_sizes <- colSums(O4)
  standard_spearman <- spearman_pvalues <- rep(NA_real_, 4)
  for (t in 1:4) {
    if (sample_sizes[t] >= 3) {
      ct <- suppressWarnings(cor.test(U4[O4[, t], t], V4[O4[, t], t],
                                      method = "spearman", exact = FALSE))
      standard_spearman[t] <- ct$estimate
      spearman_pvalues[t]  <- ct$p.value
    }
  }
  missing_rates <- 1 - sample_sizes / n

  para_names <- c("beta1_baseline", paste0("beta", 2:4, "_deviation"))
  if (n_binary_cols > 0)
    for (b in 1:n_binary_cols)
      para_names <- c(para_names, paste0("beta_", binary_names[b], "_all_have"),
                      paste0("beta_", binary_names[b], "_mixed"))
  if (n_continuous_cols > 0) para_names <- c(para_names, paste0("beta_", continuous_names))
  para_names <- c(para_names, "alpha0_shared_intercept", "alpha1_shared_u",
                  "alpha2_shared_v", "delta2_t2_intercept", "delta3_t3_intercept")

  para <- as.numeric(para)
  names(para) <- names(sd_para) <- names(sd_para_bd) <- para_names
  dimnames(Sigma_para) <- dimnames(Sigma_para_bd) <- list(para_names, para_names)
  names(rho_estimates)     <- paste0("rho_t", 1:4)
  names(standard_spearman) <- paste0("spearman_t", 1:4)
  names(spearman_pvalues)  <- paste0("spearman_p_t", 1:4)
  names(sample_sizes)      <- paste0("n_t", 1:4)
  names(missing_rates)     <- paste0("missing_t", 1:4)

  list(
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
    Sigma_blockdiag = Sigma_para_bd,   # variance treating the IPW weights as known
    sd_blockdiag = sd_para_bd,
    n_triplets_per_visit = res$n_triplets,
    n_at_risk = colSums(O4[, 1:3, drop = FALSE]),
    n_monotone_fixed = n_monotone_fixed,
    missingness_scale = c(center_u = center_u, scale_u = scale_u,
                          center_v = center_v, scale_v = scale_v),
    gamma_interpretation = list(
      alpha0 = "Shared intercept (visit 4); visits 2 and 3 add delta2, delta3",
      alpha1 = "Effect of previous-visit metabolite (per pooled SD) on staying observed",
      alpha2 = "Effect of previous-visit anxiety (per pooled SD) on staying observed",
      delta2 = "Intercept adjustment for visit 2",
      delta3 = "Intercept adjustment for visit 3"
    )
  )
}
