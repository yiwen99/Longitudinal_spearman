# Analytic sample size and missing rates (Section 6 and the Missing Rate column
# of Table 3). A subject is observed at a visit if both the metabolite and the
# anxiety score are non-missing; the analytic sample has complete covariates at visit 1.

data_long <- read.csv('raw_analysis_data.csv')
cov_cols  <- c('CurrentlySmoking', 'CurrentETOH', 'Race', 'BMI')

# ---- data checks
dup <- duplicated(data_long[, c('Sample', 'SID', 'timepoint')])
cat("Duplicate (metabolite, SID, visit) rows:", sum(dup), "\n")

d1 <- data_long[data_long$timepoint == 1 & !duplicated(data_long[, c('SID', 'timepoint')]), ]
for (v in c('CurrentlySmoking', 'CurrentETOH', 'Race')) {
  cat("\n", v, ":\n"); print(table(d1[[v]], useNA = "ifany"))
}
cat("\nRace coding used in the model: 0 =", levels(as.factor(d1$Race))[1],
    ", 1 =", levels(as.factor(d1$Race))[2], "\n")

analytic_sid <- d1$SID[complete.cases(d1[, cov_cols])]
n_analytic   <- length(analytic_sid)
cat("Analytic sample (complete covariates at visit 1):", n_analytic, "\n")

# ---- missingness
missing_summary <- function(met) {
  d <- data_long[data_long$Sample == met, ]
  obs <- sapply(1:4, function(t) {
    dt <- d[d$timepoint == t, ]
    m  <- match(analytic_sid, dt$SID)
    !is.na(dt$Value[m]) & !is.na(dt$TotalAnxietyScore[m])
  })
  rows <- sapply(1:4, function(t) sum(d$timepoint == t))
  c(miss_t1 = sum(!obs[, 1]), miss_t2 = sum(!obs[, 2]),
    miss_t3 = sum(!obs[, 3]), miss_t4 = sum(!obs[, 4]),
    n_incomplete = sum(rowSums(obs) < 4),
    missing_rate = round(mean(rowSums(obs) < 4), 4),
    unequal_rows = as.integer(length(unique(rows)) > 1))
}

metabolites <- unique(data_long$Sample)
res_missing_all_metabolite <- data.frame(metabolite = metabolites,
                                         t(sapply(metabolites, missing_summary)),
                                         row.names = NULL)
cat("\nProportion of subjects with at least one missing visit, across metabolites:\n")
print(summary(res_missing_all_metabolite$missing_rate))
cat("Metabolites with unequal rows per visit:", sum(res_missing_all_metabolite$unequal_rows), "\n")

save(res_missing_all_metabolite, n_analytic, file = 'all_metabolite_missing_rate.RData')

# ---- missing rates of the top 20 metabolites (Table 3)
top_black <- read.csv('table3_top20_black.csv')
top_white <- read.csv('table3_top20_white.csv')

black_missing_rate <- res_missing_all_metabolite[match(top_black$metabolite,
                                                       res_missing_all_metabolite$metabolite), ]
white_missing_rate <- res_missing_all_metabolite[match(top_white$metabolite,
                                                       res_missing_all_metabolite$metabolite), ]

write.csv(black_missing_rate, 'table3_missing_rate_black.csv', row.names = FALSE)
write.csv(white_missing_rate, 'table3_missing_rate_white.csv', row.names = FALSE)
