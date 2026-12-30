# S5: odds ratios. S6 and S7: regression coefficients.
for (tab in c("S05", "S06", "S07")) {
  predictors <- switch(tab, S05 = exposures, S06 = primary, S07 = depression)
  outcomes <- if (tab == "S05") c(depression[1:2], "strict_score_group") else c(inflammation, metabolic)
  rows <- list()
  for (y in outcomes) {
    for (x in predictors) {
      for (m in names(secondary)) {
        form <- reformulate(c(x, secondary[[m]]), y)
        if (y == "strict_score_group") {
          fit <- MASS::polr(form, data = analysis_data, Hess = TRUE)
          cf <- coef(summary(fit))
          pval <- 2 * pnorm(-abs(cf[,3]))
        } else {
          if (tab == "S05") {
            fit <- glm(form, family = binomial(), data = analysis_data)
          } else {
            fit <- lm(form, data = analysis_data)
          }
          cf <- coef(summary(fit))
          pval <- cf[,4]
        }
        idx <- which(startsWith(rownames(cf), x))
        stopifnot(length(idx) > 0)
        beta <- cf[idx,1]
        se <- cf[idx,2]
        transform_est <- if (tab == "S05") exp else identity
        rows[[length(rows)+1]] <- data.frame(outcome = y, predictor = x, model = m,
          term = rownames(cf)[idx], N = nobs(fit),
          cases = if (y %in% depression[1:2]) sum(fit$y == 1) else NA,
          measure = if (tab == "S05") "OR" else "beta",
          estimate = transform_est(beta), lower = transform_est(beta - 1.96*se),
          upper = transform_est(beta + 1.96*se), p = pval[idx])
      }
    }
  }
  write.csv(bind_rows(rows), file.path(tables, paste0(tab, "_regression.csv")), row.names = FALSE)
}
