# Table 3: top 20 metabolites by mean |rho| across the four visits, separately
# for Black/African American and White patients (covariate-adjusted).

load('rho_by_race.RData')     # rho_black, rho_white, method

n_top <- 20

mean_abs_rho <- function(rho) apply(abs(as.matrix(rho)), 1, mean, na.rm = TRUE)

get_top_metabolites <- function(rho, n_top = 20) {
  rho <- as.matrix(rho)
  m <- mean_abs_rho(rho)
  m <- m[is.finite(m)]
  top <- names(sort(m, decreasing = TRUE))[1:min(n_top, length(m))]
  data.frame(rank = seq_along(top), metabolite = top,
             mean_abs_rho = m[top],
             t1_rho = rho[top, 1], t2_rho = rho[top, 2],
             t3_rho = rho[top, 3], t4_rho = rho[top, 4],
             row.names = top)
}

top_black <- get_top_metabolites(rho_black, n_top)
top_white <- get_top_metabolites(rho_white, n_top)
top_black$method <- method[top_black$metabolite]
top_white$method <- method[top_white$metabolite]

cat("Top", n_top, "in both race groups:\n")
print(intersect(top_black$metabolite, top_white$metabolite))

write.csv(top_black, 'table3_top20_black.csv', row.names = FALSE)
write.csv(top_white, 'table3_top20_white.csv', row.names = FALSE)
