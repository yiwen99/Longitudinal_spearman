# Figure 3: Spearman's rho with Total Anxiety Score over T1-T4 for
#   (a) _140.818-1.69:  smallest FDR-adjusted p-value for H0: beta2 = beta3 (T2 vs T3)
#   (b) _223.0369-1.7:  smallest FDR-adjusted p-value for the race effect
# (see 05_hypothesis_testing.R). Each row has three panels:
#   left, middle: covariate-adjusted rho for Black/African American and White
#                 patients, at non-smoking, no current alcohol use and mean BMI;
#   right:        unadjusted rho (visit-only model, all patients pooled).
# Points = rho_t; bars = 95% CI (computed on the linear-predictor scale).

library(ggplot2)
library(cowplot)

load('combined_results.RData')       # cov_beta_est_combined, cov_Sigma_list_combined, cov_sd_beta_est_combined

# unadjusted results in their own environment, so no object can be overwritten
ua <- new.env()
load('unadjusted_results.RData', envir = ua)   # rho_est_combined, rho_lower_combined, rho_upper_combined, ...

metabolites_to_plot <- c("_140.818-1.69", "_223.0369-1.7")
display_names <- setNames(metabolites_to_plot, metabolites_to_plot)   # replace with compound names if annotated

stopifnot(all(metabolites_to_plot %in% rownames(cov_beta_est_combined)),
          all(metabolites_to_plot %in% rownames(ua$rho_est_combined)))

y_lim <- c(-1, 1)

# 11 beta parameters:
#   1 beta1 | 2-4 visit 2-4 | 5-6 smoking all_have/mixed | 7-8 ETOH all_have/mixed |
#   9-10 race all_have(White)/mixed | 11 BMI (standardized; 0 = mean)
stopifnot(colnames(cov_beta_est_combined)[9] == "race_all_have")
profile <- function(t, white) {
  x <- numeric(11); x[1] <- 1
  if (t > 1) x[t] <- 1
  if (white) x[9] <- 1
  x
}

rho_adjusted <- function(met, white) {
  b     <- cov_beta_est_combined[met, ]
  Sigma <- cov_Sigma_list_combined[[met]][1:11, 1:11]
  n     <- Sigma[1, 1] / cov_sd_beta_est_combined[met, 1]^2     # n used by this fit
  V     <- Sigma / n
  do.call(rbind, lapply(1:4, function(t) {
    x      <- profile(t, white)
    eta    <- sum(x * b)
    se_eta <- sqrt(drop(t(x) %*% V %*% x))
    rho    <- tanh(eta / 2)                                     # = (e^eta - 1)/(e^eta + 1)
    se_rho <- (1 - rho^2) / 2 * se_eta                          # delta method
    lo <- tanh((eta - 1.96 * se_eta) / 2); hi <- tanh((eta + 1.96 * se_eta) / 2)
    data.frame(timepoint = t, rho = rho, se = se_rho, lower = lo, upper = hi)
  }))
}

# unadjusted rho, SE and 95% CI, computed in 06_fit_unadjusted.R in the same way
rho_unadjusted <- function(met) {
  r <- unname(ua$rho_est_combined[met, ])
  if (anyNA(r)) stop("Unadjusted fit for ", met, " has NA values (did not converge?)")
  data.frame(timepoint = 1:4, rho = r,
             se    = unname(ua$rho_se_combined[met, ]),
             lower = unname(ua$rho_lower_combined[met, ]),
             upper = unname(ua$rho_upper_combined[met, ]))
}

panel <- function(d, title, colour) {
  ggplot(d, aes(x = timepoint, y = rho)) +
    geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5, linewidth = 0.7) +
    geom_line(linewidth = 2, alpha = 0.8, colour = colour) +
    geom_point(size = 3, colour = colour) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.1, alpha = 0.7,
                  colour = colour, linewidth = 0.8) +
    scale_x_continuous(breaks = 1:4, labels = paste0("T", 1:4)) +
    coord_cartesian(ylim = y_lim) +
    labs(title = title, x = "Time Point", y = expression(rho)) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 14),
          axis.title = element_text(size = 13),
          axis.text  = element_text(size = 12),
          axis.ticks = element_line(linewidth = 0.7),
          axis.ticks.length = unit(0.25, "cm"),
          panel.grid.minor = element_blank())
}

rho_table <- list()
for (k in seq_along(metabolites_to_plot)) {
  met <- metabolites_to_plot[k]
  d_black <- rho_adjusted(met, white = FALSE)
  d_white <- rho_adjusted(met, white = TRUE)
  d_unadj <- rho_unadjusted(met)
  rho_table[[met]] <- rbind(cbind(metabolite = met, race = "Black",      d_black),
                            cbind(metabolite = met, race = "White",      d_white),
                            cbind(metabolite = met, race = "Unadjusted", d_unadj))

  header <- ggdraw() +
    draw_label(display_names[met], fontface = "bold", x = 0, hjust = 0, y = 0.7, size = 14) +
    theme(plot.margin = margin(0, 0, 0, 7))

  fig <- plot_grid(header,
                   plot_grid(panel(d_black, "Black/African American (adjusted)", "red3"),
                             panel(d_white, "White (adjusted)", "blue"),
                             panel(d_unadj, "Unadjusted (all patients)", "grey25"),
                             nrow = 1),
                   ncol = 1, rel_heights = c(0.15, 1))

  pdf(paste0("figure3", letters[k], met, ".pdf"), width = 12, height = 5)
  print(fig)
  dev.off()
}

rho_table <- do.call(rbind, rho_table)
print(rho_table, digits = 3, row.names = FALSE)
write.csv(rho_table, 'figure3_values.csv', row.names = FALSE)
