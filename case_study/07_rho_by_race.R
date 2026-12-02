# Race-specific covariate-adjusted rho from the combined fits, for non-smoking,
# non-drinking patients at mean BMI.
#   rho_black: reference levels (equals cov_rho_est_combined)
#   rho_white: adds race_all_have (column 9)

load('combined_results.RData')

b <- cov_beta_est_combined
stopifnot(colnames(b)[9] == "race_all_have")
eta_black <- cbind(b[, 1], b[, 1] + b[, 2], b[, 1] + b[, 3], b[, 1] + b[, 4])
eta_white <- eta_black + b[, 9]

to_rho <- function(eta) {
  r <- tanh(eta / 2)                       # = (exp(eta) - 1) / (exp(eta) + 1)
  dimnames(r) <- list(rownames(b), paste0("rho_t", 1:4))
  as.data.frame(r)
}
rho_black <- to_rho(eta_black)
rho_white <- to_rho(eta_white)

stopifnot(isTRUE(all.equal(unname(as.matrix(rho_black)), unname(cov_rho_est_combined),
                           check.attributes = FALSE)))

save(rho_black, rho_white, method, file = 'rho_by_race.RData')
