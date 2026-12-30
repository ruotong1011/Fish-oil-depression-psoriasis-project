# Product of coefficients and Sobel standard errors. Tables 3, 4 and S10.
get_lm_term_robust <- function(fit, term) {
  cf <- coef(summary(fit))
  rn <- rownames(cf)

  idx <- which(rn == term)
  if (length(idx) == 0) {
    idx <- grep(paste0("^", term), rn)
  }

  if (length(idx) == 0) {
    return(c(estimate = NA, se = NA, p = NA))
  }

  idx <- idx[1]
  c(
    estimate = unname(cf[idx, "Estimate"]),
    se       = unname(cf[idx, "Std. Error"]),
    p        = unname(cf[idx, ncol(cf)])
  )
}

get_glm_term_robust <- function(fit, term) {
  cf <- coef(summary(fit))
  rn <- rownames(cf)

  idx <- which(rn == term)
  if (length(idx) == 0) {
    idx <- grep(paste0("^", term), rn)
  }

  if (length(idx) == 0) {
    return(c(estimate = NA, se = NA, p = NA, OR = NA))
  }

  idx <- idx[1]
  est <- unname(cf[idx, "Estimate"])
  se  <- unname(cf[idx, "Std. Error"])
  p   <- unname(cf[idx, "Pr(>|z|)"])

  c(
    estimate = est,
    se       = se,
    p        = p,
    OR       = exp(est)
  )
}

get_cox_term_robust <- function(fit, term) {
  cf <- coef(summary(fit))
  rn <- rownames(cf)

  idx <- which(rn == term)
  if (length(idx) == 0) {
    idx <- grep(paste0("^", term), rn)
  }

  if (length(idx) == 0) {
    return(c(beta = NA, se = NA, HR = NA, p = NA))
  }

  idx <- idx[1]
  c(
    beta = unname(cf[idx, "coef"]),
    se   = unname(cf[idx, "se(coef)"]),
    HR   = unname(cf[idx, "exp(coef)"]),
    p    = unname(cf[idx, "Pr(>|z|)"])
  )
}

run_one_mediation <- function(analysis_data, expo_name, expo_var, med_var, covars,
                              binary_mediators = c("dep.combine", "Depressionwithbin")) {

  needed <- unique(c("survival.time", "event", expo_var, med_var, covars))
  dat <- analysis_data[, needed, drop = FALSE]
  dat <- dat[complete.cases(dat), , drop = FALSE]

  if (nrow(dat) < 100 || length(unique(dat$event)) < 2 || sum(dat$event == 1) < 10) {
    return(data.frame(
      exposure = expo_name,
      exposure_var = expo_var,
      mediator = med_var,
      mediator_type = ifelse(med_var %in% binary_mediators, "binary", "continuous"),
      N = nrow(dat),
      Events = sum(dat$event == 1, na.rm = TRUE),
      a = NA, a_se = NA, a_p = NA, a_OR = NA,
      b = NA, b_se = NA, b_HR = NA, b_p = NA,
      total_beta = NA, total_se = NA, total_HR = NA, total_p = NA,
      direct_beta = NA, direct_se = NA, direct_HR = NA, direct_p = NA,
      indirect_logHR = NA, indirect_se = NA, indirect_HR = NA,
      sobel_z = NA, sobel_p = NA,
      prop_mediated = NA,
      mediation_type = NA,
      row.names = NULL, stringsAsFactors = FALSE
    ))
  }

  mediator_type <- ifelse(med_var %in% binary_mediators, "binary", "continuous")

  # a path
  f_a <- as.formula(
    paste(med_var, "~", paste(c(expo_var, covars), collapse = " + "))
  )

  if (mediator_type == "binary") {
    fit_a <- tryCatch(glm(f_a, data = dat, family = binomial), error = function(e) NULL)
  } else {
    fit_a <- tryCatch(lm(f_a, data = dat), error = function(e) NULL)
  }

  # total effect
  f_total <- as.formula(
    paste("Surv(survival.time, event) ~", paste(c(expo_var, covars), collapse = " + "))
  )
  fit_total <- tryCatch(coxph(f_total, data = dat, method = "efron"), error = function(e) NULL)

  # direct + mediator
  f_med <- as.formula(
    paste("Surv(survival.time, event) ~", paste(c(expo_var, med_var, covars), collapse = " + "))
  )
  fit_med <- tryCatch(coxph(f_med, data = dat, method = "efron"), error = function(e) NULL)

  if (is.null(fit_a) || is.null(fit_total) || is.null(fit_med)) {
    return(data.frame(
      exposure = expo_name,
      exposure_var = expo_var,
      mediator = med_var,
      mediator_type = mediator_type,
      N = nrow(dat),
      Events = sum(dat$event == 1, na.rm = TRUE),
      a = NA, a_se = NA, a_p = NA, a_OR = NA,
      b = NA, b_se = NA, b_HR = NA, b_p = NA,
      total_beta = NA, total_se = NA, total_HR = NA, total_p = NA,
      direct_beta = NA, direct_se = NA, direct_HR = NA, direct_p = NA,
      indirect_logHR = NA, indirect_se = NA, indirect_HR = NA,
      sobel_z = NA, sobel_p = NA,
      prop_mediated = NA,
      mediation_type = "model_failed",
      row.names = NULL, stringsAsFactors = FALSE
    ))
  }

  if (mediator_type == "binary") {
    a <- get_glm_term_robust(fit_a, expo_var)
    a_or <- a["OR"]
  } else {
    a <- get_lm_term_robust(fit_a, expo_var)
    a_or <- NA
  }

  tot    <- get_cox_term_robust(fit_total, expo_var)
  direct <- get_cox_term_robust(fit_med, expo_var)
  b      <- get_cox_term_robust(fit_med, med_var)

  indirect_logHR <- a["estimate"] * b["beta"]

  indirect_se <- sqrt(
    (b["beta"]^2 * a["se"]^2) +
      (a["estimate"]^2 * b["se"]^2)
  )

  sobel_z <- ifelse(is.na(indirect_se) || indirect_se == 0, NA, indirect_logHR / indirect_se)
  sobel_p <- ifelse(is.na(sobel_z), NA, 2 * (1 - pnorm(abs(sobel_z))))

  indirect_HR <- exp(indirect_logHR)

  prop_med <- ifelse(is.na(tot["beta"]) || tot["beta"] == 0, NA, indirect_logHR / tot["beta"])

  mediation_type <- if (is.na(indirect_logHR) || is.na(tot["beta"])) {
    NA
  } else if (sign(indirect_logHR) == sign(tot["beta"])) {
    "consistent"
  } else {
    "inconsistent_suppression"
  }

  data.frame(
    exposure = expo_name,
    exposure_var = expo_var,
    mediator = med_var,
    mediator_type = mediator_type,
    N = nrow(dat),
    Events = sum(dat$event == 1, na.rm = TRUE),

    a = a["estimate"],
    a_se = a["se"],
    a_p = a["p"],
    a_OR = a_or,

    b = b["beta"],
    b_se = b["se"],
    b_HR = b["HR"],
    b_p = b["p"],

    total_beta = tot["beta"],
    total_se = tot["se"],
    total_HR = tot["HR"],
    total_p = tot["p"],

    direct_beta = direct["beta"],
    direct_se = direct["se"],
    direct_HR = direct["HR"],
    direct_p = direct["p"],

    indirect_logHR = indirect_logHR,
    indirect_se = indirect_se,
    indirect_HR = indirect_HR,
    sobel_z = sobel_z,
    sobel_p = sobel_p,
    prop_mediated = prop_med,
    mediation_type = mediation_type,

    row.names = NULL, stringsAsFactors = FALSE
  )
}

for (tab in names(groups)) {
  rows <- list()
  for (x in primary) {
    for (y in groups[[tab]]) {
      rows[[length(rows)+1]] <- run_one_mediation(analysis_data, x, x, y, covars)
    }
  }
  effects <- bind_rows(rows) %>%
    mutate(total_lower = exp(total_beta - 1.96*total_se),
           total_upper = exp(total_beta + 1.96*total_se),
           direct_lower = exp(direct_beta - 1.96*direct_se),
           direct_upper = exp(direct_beta + 1.96*direct_se),
           indirect_lower = exp(indirect_logHR - 1.96*indirect_se),
           indirect_upper = exp(indirect_logHR + 1.96*indirect_se))
  if (anyNA(effects$indirect_HR)) warning("Inspect missing mediation estimates in ", tab)
  write.csv(effects, file.path(tables, paste0(tab, "_mediation.csv")), row.names = FALSE)
}
