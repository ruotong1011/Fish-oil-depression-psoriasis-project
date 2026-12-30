# Table 1
library(tableone)
categorical <- c("event", "dep.combine", "Sex", "Ethnic.background",
                 "Smoking.status...Instance.0", "Alcohol.drinker.status...Instance.0",
                 "Cardiometabolic.disease", "Cancer")
continuous <- c("Age.at.recruitment", "Z.Combined.IMD",
                "Summed.MET.minutes.per.week.for.all.activity...Instance.0",
                "Standard.PRS.for.psoriasis..PSO.", "Diet_score", "BMI",
                "Glycoprotein.Acetyls...Instance.0",
                "Docosahexaenoic.Acid...Instance.0", "Linoleic.Acid...Instance.0")
stopifnot(all(c(categorical, continuous) %in% names(analysis_data)))
table.ffq <- CreateTableOne(vars = c(categorical, continuous), strata = "has_fishoil",
                            data = analysis_data, factorVars = categorical,
                            argsNormal = list(var.equal = FALSE))
baseline <- print(table.ffq, noSpaces = TRUE, showAllLevels = TRUE, printToggle = FALSE)
write.csv(baseline, file.path(tables, "T01_baseline.csv"))

# Incidence by exposure category
rates <- list()
for (x in c("has_fishoil", "DHA_Q", "LA_Q")) {
  rates[[x]] <- analysis_data %>%
    filter(!is.na(.data[[x]])) %>%
    group_by(category = as.character(.data[[x]])) %>%
    summarise(N = n(), cases = sum(event), person_years = sum(survival.time),
              rate_per_1000 = 1000 * cases / person_years, .groups = "drop")
}
write.csv(bind_rows(rates, .id = "exposure"), file.path(tables, "T02_rates.csv"), row.names = FALSE)

# Table 2 and Table S3. Use the fitted sample for counts and person-time.
cox_results <- ph <- interactions <- list()
centre <- "UK.Biobank.assessment.centre...Instance.0"
stopifnot(centre %in% names(analysis_data))
for (x in exposures) {
  for (m in names(models)) {
    form <- reformulate(c(x, models[[m]]), response = "Surv(survival.time, event)")
    for (method in c("standard", "clustered")) {
      if (method == "standard") {
        fit <- coxph(form, data = analysis_data)
        z <- cox.zph(fit)$table
        ph[[length(ph)+1]] <- data.frame(exposure = x, model = m, term = rownames(z), z)
      } else {
        fit <- coxph(form, data = analysis_data, cluster = UK.Biobank.assessment.centre...Instance.0)
      }
      est <- broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE)
      cox_results[[length(cox_results)+1]] <- est %>%
        filter(startsWith(term, x)) %>%
        transmute(exposure = x, model = m, method = method, term,
                  N = fit$n, cases = fit$nevent, person_years = sum(fit$y[,1]),
                  HR = estimate, lower = conf.low, upper = conf.high, p = p.value)
    }
  }
  # Joint likelihood ratio test for all exposure-by-depression terms.
  base_fit <- coxph(form, data = analysis_data)
  int_form <- reformulate(c(x, models$Model3, paste0(x, ":dep.combine")),
                          response = "Surv(survival.time, event)")
  int_fit <- coxph(int_form, data = analysis_data)
  stopifnot(base_fit$n == int_fit$n)
  lr <- 2 * (int_fit$loglik[2] - base_fit$loglik[2])
  df <- sum(!is.na(coef(int_fit))) - sum(!is.na(coef(base_fit)))
  interactions[[x]] <- data.frame(exposure = x, LR = lr, df = df,
                                 p = pchisq(lr, df, lower.tail = FALSE))
}
cox_results <- bind_rows(cox_results)
main <- filter(cox_results, method == "standard")
write.csv(main, file.path(tables, "T02_cox.csv"), row.names = FALSE)
write.csv(bind_rows(interactions), file.path(tables, "T02_interactions.csv"), row.names = FALSE)
write.csv(bind_rows(ph), file.path(tables, "T02_schoenfeld.csv"), row.names = FALSE)
write.csv(filter(cox_results, method == "clustered"), file.path(tables, "S03_cluster.csv"), row.names = FALSE)

# Centre-robust Wald tests for the interaction terms.
cluster_tests <- list()
for (x in exposures) {
  form <- reformulate(c(x, models$Model3, paste0(x, ":dep.combine")),
                      "Surv(survival.time, event)")
  fit <- coxph(form, data = analysis_data, cluster = UK.Biobank.assessment.centre...Instance.0)
  ix <- grep(":", names(coef(fit)))
  b <- coef(fit)[ix]
  V <- vcov(fit)[ix, ix, drop = FALSE]
  stat <- as.numeric(crossprod(b, solve(V, b)))
  cluster_tests[[x]] <- data.frame(exposure = x, Wald = stat, df = length(ix),
                                    p = pchisq(stat, length(ix), lower.tail = FALSE))
}
write.csv(bind_rows(cluster_tests), file.path(tables, "S03_interactions.csv"), row.names = FALSE)

# Draw the forest plot from fitted estimates.
forest <- filter(main, model == "Model3")
forest$label <- factor(forest$term, levels = rev(forest$term),
  labels = rev(c("Fish oil use", "DHA per SD", paste("DHA Q", 2:4, sep = ""),
                 "LA per SD", paste("LA Q", 2:4, sep = ""))))
library(ggplot2)
p <- ggplot(forest, aes(HR, label)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_segment(aes(x = lower, xend = upper, yend = label), colour = "#235374") +
  geom_point(size = 2.8, colour = "#14655f") + scale_x_log10() +
  labs(x = "Adjusted hazard ratio (95% CI)", y = NULL,
       caption = "Model 3. Reference groups are non-users and the lowest quartile.") +
  theme_classic(base_size = 12)
ggsave(file.path(figures, "T02_forest.pdf"), p, width = 7, height = 4.5)
