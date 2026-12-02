# MCAR check for each metabolite. For visits t = 2, 3, 4, and separately for
# metabolite and anxiety missingness, fit
#   logit P(missing at t) ~ value_{t-1} + anxiety_{t-1}.
# A metabolite is flagged (analyzed under MAR) if, in any model, at least one
# Wald p < 0.05 and the 2-df LRT against the intercept-only model has p < 0.05.

alpha <- 0.05

data_long <- read.csv('raw_analysis_data.csv')
cov_cols  <- c('CurrentlySmoking', 'CurrentETOH', 'Race', 'BMI')

dup <- duplicated(data_long[, c('Sample', 'SID', 'timepoint')])
if (any(dup)) stop(sum(dup), " duplicated (metabolite, SID, visit) rows: fix the data first")

metabolites <- unique(data_long$Sample)

# wide data for one metabolite; analytic sample = complete covariates at visit 1
make_wide <- function(met) {
  d   <- data_long[data_long$Sample == met, ]
  d1  <- d[d$timepoint == 1, ]
  sid <- d1$SID[complete.cases(d1[, cov_cols])]
  W   <- data.frame(SID = sid)
  for (t in 1:4) {
    dt <- d[d$timepoint == t, ]
    m  <- match(sid, dt$SID)
    W[[paste0("Value_t", t)]]             <- dt$Value[m]
    W[[paste0("TotalAnxietyScore_t", t)]] <- dt$TotalAnxietyScore[m]
  }
  W
}

test_original <- function(W, miss_var, preds) {
  d <- W[complete.cases(W[, preds]), ]
  y <- d[[miss_var]]
  if (length(unique(y)) < 2) return(FALSE)
  fit  <- suppressWarnings(glm(reformulate(preds, miss_var), data = d, family = binomial()))
  cf   <- coef(summary(fit))
  pw   <- cf[intersect(rownames(cf), preds), 4]
  if (!any(pw < alpha, na.rm = TRUE)) return(FALSE)
  fit0 <- suppressWarnings(glm(reformulate("1", miss_var), data = d, family = binomial()))
  p    <- anova(fit0, fit, test = "Chisq")$`Pr(>Chi)`[2]
  isTRUE(p < alpha)
}

check_original <- function(W) {
  for (what in c("Value", "TotalAnxietyScore")) {
    for (t in 2:4) {
      W$miss <- as.numeric(is.na(W[[paste0(what, "_t", t)]]))
      preds  <- c(paste0("Value_t", t - 1), paste0("TotalAnxietyScore_t", t - 1))
      if (test_original(W, "miss", preds))
        return(paste0(ifelse(what == "Value", "metabolite", "anxiety"), " missingness at t", t))
    }
  }
  NA_character_
}

res <- data.frame(metabolite = metabolites, n_subjects = NA_integer_,
                  original_reason = NA_character_)
for (i in seq_along(metabolites)) {
  if (i %% 200 == 0) cat(i, "/", length(metabolites), "\n")
  W <- make_wide(metabolites[i])
  res$n_subjects[i]      <- nrow(W)
  res$original_reason[i] <- check_original(W)
}
res$fail_original <- !is.na(res$original_reason)

cat("\nAnalytic sample size(s):", unique(res$n_subjects), "\n")
cat("Flagged (MAR):", sum(res$fail_original),
    sprintf("(%.1f%%)\n", 100 * mean(res$fail_original)))
print(table(res$original_reason, useNA = "no"))

MCAR_check_failed_metabolites <- res$metabolite[res$fail_original]
MCAR_check_results <- res
save(MCAR_check_failed_metabolites, MCAR_check_results,
     file = 'MCAR_check_results.RData')
