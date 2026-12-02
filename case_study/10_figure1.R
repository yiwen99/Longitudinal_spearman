# Figure 1: |rho| of every metabolite with Total Anxiety Score, ordered by |rho|
# within each visit; one row of four panels (T1-T4) per group:
#   (a) unadjusted, (b) adjusted, Black/African American, (c) adjusted, White.
# In (b) and (c) the top 20 metabolites (Table 3) are highlighted in red.

library(ggplot2)
library(cowplot)

load('unadjusted_results.RData')   # rho_est_combined (unadjusted)
load('rho_by_race.RData')          # rho_black, rho_white

top_n <- 20

# common y-axis maximum: at least 0.75, widened if any |rho| is larger
all_abs <- abs(c(as.matrix(rho_est_combined), as.matrix(rho_black), as.matrix(rho_white)))
y_max   <- max(0.75, ceiling(max(all_abs, na.rm = TRUE) * 20) / 20)
cat("Largest |rho| in any panel:", round(max(all_abs, na.rm = TRUE), 3), "| y-axis max:", y_max, "\n")

# same ranking rule as 08_table3_top20.R
get_top_metabolites <- function(rho, n_top = 20) {
  m <- apply(abs(as.matrix(rho)), 1, mean, na.rm = TRUE)
  m <- m[is.finite(m)]
  names(sort(m, decreasing = TRUE))[1:min(n_top, length(m))]
}

prepare_plot_data <- function(rho, top_metabolites = NULL) {
  rho <- as.matrix(rho)
  do.call(rbind, lapply(1:4, function(tp) {
    r  <- rho[, tp]; ok <- !is.na(r)
    d  <- data.frame(metabolite = rownames(rho)[ok], abs_rho = abs(r[ok]),
                     timepoint = paste0("T", tp))
    d  <- d[order(-d$abs_rho), ]
    d$position <- seq_len(nrow(d))
    d$is_top   <- d$metabolite %in% top_metabolites
    d
  }))
}

# one row of four panels; y-axis text only on the first panel
row_panels <- function(plot_data, highlight) {
  lapply(1:4, function(i) {
    d <- plot_data[plot_data$timepoint == paste0("T", i), ]
    p <- ggplot(d, aes(x = position, y = abs_rho)) +
      geom_point(alpha = 0.6, size = 1.8, colour = "lightsteelblue3")
    if (highlight && any(d$is_top))
      p <- p + geom_point(data = d[d$is_top, ], colour = "red", size = 1.8, alpha = 0.8)
    p <- p +
      geom_hline(yintercept = 0.3, linetype = "dashed", colour = "gray50", alpha = 0.7) +
      coord_cartesian(ylim = c(0, y_max)) +
      scale_y_continuous(breaks = seq(0, y_max, 0.1)) +
      scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
      labs(title = paste0("T", i)) +
      theme_minimal() +
      theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
            axis.title = element_blank(),
            axis.text  = element_text(size = 9),
            axis.ticks = element_line(linewidth = 0.5),
            axis.ticks.length = unit(0.15, "cm"),
            plot.margin = margin(5, 15, 5, 5, "pt"),
            panel.grid.minor = element_blank())
    if (i > 1) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    p
  })
}

combine_row <- function(panels) plot_grid(plotlist = panels, nrow = 1, rel_widths = c(1.15, 1, 1, 1))

x_label <- function() ggdraw() + draw_label(expression("Metabolite Rank (by |" * rho * "|)"), size = 12)
y_label <- function() ggdraw() + draw_label(expression("|" * rho * "|"), size = 12, angle = 90)

single_row_figure <- function(rho, row_label, highlight) {
  top <- if (highlight) get_top_metabolites(rho, top_n) else NULL
  row <- combine_row(row_panels(prepare_plot_data(rho, top), highlight))
  plot_grid(ggdraw() + draw_label(row_label, size = 11, fontface = "bold", angle = 90),
            y_label(),
            plot_grid(row, x_label(), ncol = 1, rel_heights = c(1, 0.12)),
            nrow = 1, rel_widths = c(0.04, 0.03, 1)) +
    theme(plot.margin = margin(5, 15, 5, 5, "pt"))
}

rows <- list(
  list(rho = rho_est_combined, label = "Unadjusted",                         highlight = FALSE,
       file = "figure1a_unadjusted.pdf"),
  list(rho = rho_black,        label = "Black/African American \nAdjusted",  highlight = TRUE,
       file = "figure1b_black_adjusted.pdf"),
  list(rho = rho_white,        label = "White\nAdjusted",                    highlight = TRUE,
       file = "figure1c_white_adjusted.pdf")
)

for (r in rows) {
  pdf(r$file, width = 13, height = 3.5)
  print(single_row_figure(r$rho, r$label, r$highlight))
  dev.off()
}
