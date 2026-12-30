# S8, S9, S11. Use one random stream for independent bootstrap resamples.
set.seed(1234)
mediation_surv_rd <- function(data,
                              exposure,
                              mediator,
                              covars,
                              binary_mediators = c("dep.combine", "Depressionwithbin"),
                              time_var = "survival.time",
                              event_var = "event",
                              a = 1,
                              astar = 0,
                              t0 = 5) {

  mediator_type <- ifelse(mediator %in% binary_mediators, "binary", "continuous")

  # formulas
  med_formula <- as.formula(
    paste(mediator, "~", exposure, "+", paste(covars, collapse = " + "))
  )

  out_formula <- as.formula(
    paste0("Surv(", time_var, ", ", event_var, ") ~ ",
           exposure, " + ", mediator, " + ", paste(covars, collapse = " + "))
  )

  # fit mediator model
  if (mediator_type == "binary") {
    med_fit <- glm(med_formula, data = data, family = binomial)
  } else {
    med_fit <- lm(med_formula, data = data)
  }

  # fit outcome model
  out_fit <- coxph(out_formula, data = data, model = TRUE)

  # make copies
  dat_a <- data
  dat_astar <- data

  dat_a[[exposure]] <- a
  dat_astar[[exposure]] <- astar

  # simulate mediator under a and astar
  if (mediator_type == "binary") {
    p_a <- predict(med_fit, newdata = dat_a, type = "response")
    p_astar <- predict(med_fit, newdata = dat_astar, type = "response")

    # keep probabilities within [0,1]
    p_a <- pmin(pmax(p_a, 1e-8), 1 - 1e-8)
    p_astar <- pmin(pmax(p_astar, 1e-8), 1 - 1e-8)

    Ma <- rbinom(nrow(data), size = 1, prob = p_a)
    Mastar <- rbinom(nrow(data), size = 1, prob = p_astar)

  } else {
    mu_a <- predict(med_fit, newdata = dat_a, type = "response")
    mu_astar <- predict(med_fit, newdata = dat_astar, type = "response")

    sigma_m <- summary(med_fit)$sigma

    Ma <- rnorm(nrow(data), mean = mu_a, sd = sigma_m)
    Mastar <- rnorm(nrow(data), mean = mu_astar, sd = sigma_m)
  }

  # Counterfactual datasets
  # 1) Y(a, M(a))
  new_aa <- dat_a
  new_aa[[mediator]] <- Ma

  # 2) Y(a*, M(a*))
  new_a0a0 <- dat_astar
  new_a0a0[[mediator]] <- Mastar

  # 3) Y(a, M(a*))
  new_aa0 <- dat_a
  new_aa0[[mediator]] <- Mastar

  # helper: predict risk at t0 from cox
  pred_risk <- function(fit, newdata, t0) {
    basehaz_df <- basehaz(fit, centered = FALSE)
    H0_t <- approx(
      x = basehaz_df$time,
      y = basehaz_df$hazard,
      xout = t0,
      method = "linear",
      rule = 2
    )$y

    lp <- predict(fit, newdata = newdata, type = "lp", reference = "zero")
    S_t <- exp(-H0_t * exp(lp))
    risk_t <- 1 - S_t
    risk_t
  }

  R_aa   <- mean(pred_risk(out_fit, new_aa,   t0))
  R_a0a0 <- mean(pred_risk(out_fit, new_a0a0, t0))
  R_aa0  <- mean(pred_risk(out_fit, new_aa0,  t0))

  TE  <- R_aa - R_a0a0
  NDE <- R_aa0 - R_a0a0
  NIE <- R_aa - R_aa0
  PM  <- ifelse(TE == 0, NA, NIE / TE)

  data.frame(
    mediator_type = mediator_type,
    time = t0,
    risk_a_Ma = R_aa,
    risk_astar_Mastar = R_a0a0,
    risk_a_Mastar = R_aa0,
    TE = TE,
    NDE = NDE,
    NIE = NIE,
    PM = PM
  )
}

risk_groups <- list(S08 = depression, S09 = inflammation, S11 = metabolic)
for (tab in names(risk_groups)) {
  rows <- list()
  for (x in primary) {
    for (y in risk_groups[[tab]]) {
      needed <- c("survival.time", "event", x, y, covars)
      # The inflammatory analysis used a common complete sample.
      if (tab == "S09") needed <- unique(c(needed, primary, inflammation))
      dat <- analysis_data[complete.cases(analysis_data[, needed]), needed]
      for (tt in c(5, 10)) {
        message(tab, "  ", x, " -> ", y, "  ", tt, " years")
        point <- mediation_surv_rd(dat, x, y, covars, t0 = tt)
        metrics <- c("TE", "NDE", "NIE", "PM")
        draws <- replicate(100, {
          idx <- sample.int(nrow(dat), replace = TRUE)
          res <- mediation_surv_rd(dat[idx, ], x, y, covars, t0 = tt)
          unlist(res[metrics], use.names = FALSE)
        })
        ci <- apply(draws, 1, quantile, probs = c(.025, .975), na.rm = TRUE)
        rows[[length(rows)+1]] <- data.frame(exposure = x, mediator = y, years = tt,
          N = nrow(dat), effect = metrics, estimate = unlist(point[metrics], use.names = FALSE),
          lower = ci[1, ], upper = ci[2, ], valid_draws = rowSums(is.finite(draws)))
      }
    }
  }
  write.csv(bind_rows(rows), file.path(tables, paste0(tab, "_risk.csv")), row.names = FALSE)
}
