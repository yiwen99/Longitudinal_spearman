# Figure 2: covariate-adjusted rho over T1-T4 for the top 10 metabolites
# (first 10 of Table 3), for (a) Black/African American and (b) White patients,
# at non-smoking, no current alcohol use and mean BMI.

library(ggplot2)

load('rho_by_race.RData')     # rho_black, rho_white, method

n_top <- 10

# same ranking rule as 08_table3_top20.R
get_top_metabolites <- function(rho, n_top = 10) {
  rho <- as.matrix(rho)
  m <- apply(abs(rho), 1, mean, na.rm = TRUE)
  m <- m[is.finite(m)]
  top <- names(sort(m, decreasing = TRUE))[1:min(n_top, length(m))]
  data.frame(rank = seq_along(top), metabolite = top, mean_abs_rho = m[top],
             t1_rho = rho[top, 1], t2_rho = rho[top, 2],
             t3_rho = rho[top, 3], t4_rho = rho[top, 4], row.names = NULL)
}

to_long <- function(top_df) {
  long <- do.call(rbind, lapply(1:4, function(t)
    data.frame(metabolite = top_df$metabolite, timepoint = t,
               rho = top_df[[paste0("t", t, "_rho")]])))
  long$metabolite <- factor(long$metabolite, levels = top_df$metabolite)
  long
}

plot_spaghetti <- function(top_df, title, y_limits) {
  ggplot(to_long(top_df), aes(x = timepoint, y = rho, group = metabolite, colour = metabolite)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "gray50") +
    geom_line(linewidth = 1.5, alpha = 0.8) +
    geom_point(size = 2.5) +
    scale_x_continuous(breaks = 1:4, labels = paste0("T", 1:4)) +
    coord_cartesian(ylim = y_limits) +
    scale_colour_viridis_d(option = "turbo") +
    labs(title = title, x = "Time Point", y = expression(Spearman ~ rho), colour = "Metabolite") +
    theme_minimal() +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0),
          axis.text = element_text(size = 10),
          legend.text = element_text(size = 8),
          panel.grid.minor = element_blank())
}

top_black <- get_top_metabolites(rho_black, n_top)
top_white <- get_top_metabolites(rho_white, n_top)

# common y-axis: at least [-0.8, 0.8], widened if needed
r_max    <- max(abs(c(as.matrix(top_black[, 4:7]), as.matrix(top_white[, 4:7]))), na.rm = TRUE)
y_limits <- c(-1, 1) * max(0.8, ceiling(r_max * 10) / 10)

pdf('figure2a_black.pdf', width = 8, height = 6)
print(plot_spaghetti(top_black, "Black/African American Patients", y_limits))
dev.off()

pdf('figure2b_white.pdf', width = 8, height = 6)
print(plot_spaghetti(top_white, "White Patients", y_limits))
dev.off()

spaghetti_values <- rbind(cbind(race = "Black", top_black, method = method[top_black$metabolite]),
                          cbind(race = "White", top_white, method = method[top_white$metabolite]))
write.csv(spaghetti_values, 'figure2_values.csv', row.names = FALSE)
