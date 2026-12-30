# S2. Impute covariates separately for each exposure family.
library(dplyr)
library(mice)
library(survival)

library(tibble)

set.seed(20260704)

# Variables required for the analyses

analysis_variables <- c(
  # Outcome
  "survival.time",
  "event",

  # Exposures
  "has_fishoil",
  "DHA_sd",
  "DHA_Q",
  "LA_sd",
  "LA_Q",

  # Depression used in Model 3
  "dep.combine",

  # Covariates
  "Sex",
  "Age.group",
  "Ethnic.background",
  "IMD.quartile",
  "PRS.tertile",
  "MET.Quintiles",
  "Smoking.status...Instance.0",
  "Alcohol.drinker.status...Instance.0",
  "Cardiometabolic.disease",
  "Cancer",
  "Diet_score_q",
  "BMI.Category"
)

mi_master <- analysis_data |>
  dplyr::select(all_of(analysis_variables))

# Convert all missing-category labels to actual NA
#    This is case-insensitive

missing_labels <- "missing"

mi_master <- mi_master |>
  mutate(
    across(
      where(\(x) is.factor(x) || is.character(x)),
      \(x) {
        x_char <- trimws(as.character(x))

        x_char[
          tolower(x_char) %in% missing_labels
        ] <- NA_character_

        x_char
      }
    )
  )

# Set variable formats

# Categorical covariates
factor_variables <- c(
  "Sex",
  "Age.group",
  "Ethnic.background",
  "IMD.quartile",
  "PRS.tertile",
  "MET.Quintiles",
  "Smoking.status...Instance.0",
  "Alcohol.drinker.status...Instance.0",
  "Diet_score_q",
  "BMI.Category"
)

mi_master[factor_variables] <- lapply(
  mi_master[factor_variables],
  factor
)

# Set Q1 as the reference category
mi_master$DHA_Q <- relevel(
  factor(mi_master$DHA_Q),
  ref = "Q1"
)

mi_master$LA_Q <- relevel(
  factor(mi_master$LA_Q),
  ref = "Q1"
)

table(mi_master$has_fishoil, useNA = "ifany")
table(mi_master$DHA_Q, useNA = "ifany")
table(mi_master$LA_Q, useNA = "ifany")
table(mi_master$dep.combine, useNA = "ifany")

print(colSums(is.na(mi_master)))

# Create separate datasets for each exposure analysis
#
# Exposure values are not imputed.
# Participants missing the relevant exposure are excluded before MI.

# Fish oil dataset
fish_data <- mi_master |>
  filter(!is.na(has_fishoil)) |>
  dplyr::select(
    survival.time,
    event,
    has_fishoil,
    dep.combine,
    all_of(factor_variables),
    Cardiometabolic.disease,
    Cancer
  )

# DHA dataset
dha_data <- mi_master |>
  filter(
    !is.na(DHA_sd),
    !is.na(DHA_Q)
  ) |>
  dplyr::select(
    survival.time,
    event,
    DHA_sd,
    DHA_Q,
    dep.combine,
    all_of(factor_variables),
    Cardiometabolic.disease,
    Cancer
  )

# LA dataset
la_data <- mi_master |>
  filter(
    !is.na(LA_sd),
    !is.na(LA_Q)
  ) |>
  dplyr::select(
    survival.time,
    event,
    LA_sd,
    LA_Q,
    dep.combine,
    all_of(factor_variables),
    Cardiometabolic.disease,
    Cancer
  )

cat("Fish oil sample:", nrow(fish_data), "\n")
cat("DHA sample:", nrow(dha_data), "\n")
cat("LA sample:", nrow(la_data), "\n")

# Function to perform multiple imputation

run_imputation <- function(data, fixed_variables,
                           m = 20,
                           maxit = 10,
                           seed = 20260704) {

  initial <- mice(
    data,
    maxit = 0,
    printFlag = FALSE
  )

  method <- initial$method
  predictor_matrix <- initial$predictorMatrix

  # Begin with no variables selected for imputation
  method[] <- ""

  # Assign an appropriate method to each variable with missing data
  for (variable in names(data)) {

    # Do not impute fixed variables
    if (variable %in% fixed_variables) {
      method[variable] <- ""
      next
    }

    # Do not impute variables without missing data
    if (!any(is.na(data[[variable]]))) {
      method[variable] <- ""
      next
    }

    x <- data[[variable]]
    n_unique <- length(unique(na.omit(x)))

    if (is.numeric(x) && n_unique > 2) {

      # Continuous variable
      method[variable] <- "pmm"

    } else if (n_unique == 2) {

      # Binary variable
      method[variable] <- "logreg"

    } else {

      # Multicategory variable
      method[variable] <- "polyreg"
    }
  }

  # A variable cannot predict itself
  diag(predictor_matrix) <- 0

  # Variables not being imputed should have empty target rows
  predictor_matrix[
    fixed_variables,
    ] <- 0

  cat("\nImputation methods:\n")
  print(method)

  imputed_object <- mice(
    data = data,
    m = m,
    maxit = maxit,
    method = method,
    predictorMatrix = predictor_matrix,
    seed = seed,
    printFlag = FALSE
  )

  return(imputed_object)
}

# Run separate imputations

# Do not impute outcome, follow-up, exposure, or depression
imp_fish <- run_imputation(
  data = fish_data,
  fixed_variables = c(
    "survival.time",
    "event",
    "has_fishoil",
    "dep.combine"
  )
)

imp_dha <- run_imputation(
  data = dha_data,
  fixed_variables = c(
    "survival.time",
    "event",
    "DHA_sd",
    "DHA_Q",
    "dep.combine"
  )
)

imp_la <- run_imputation(
  data = la_data,
  fixed_variables = c(
    "survival.time",
    "event",
    "LA_sd",
    "LA_Q",
    "dep.combine"
  )
)
for (imp in list(imp_fish, imp_dha, imp_la)) print(imp$loggedEvents)
model_covariates <- models
run_pooled_cox <- function(imp_object,
                           exposure,
                           exposure_label,
                           categorical = FALSE) {

  all_results <- list()

  for (model_name in names(model_covariates)) {

    covariates <- model_covariates[[model_name]]

    model_formula <- as.formula(
      paste(
        "Surv(survival.time, event) ~",
        paste(
          c(exposure, covariates),
          collapse = " + "
        )
      )
    )

    # Fit the Cox model separately in every imputed dataset
    fit_list <- lapply(
      seq_len(imp_object$m),
      function(i) {

        completed_data <- complete(
          imp_object,
          action = i
        )

        coxph(
          formula = model_formula,
          data = completed_data
        )
      }
    )

    # Convert list to mira object and pool with Rubin's rules
    pooled_model <- pool(
      as.mira(fit_list)
    )

    pooled_results <- summary(
      pooled_model,
      conf.int = TRUE,
      exponentiate = TRUE
    )

    if (categorical) {

      # Extract Q2, Q3 and Q4
      exposure_results <- pooled_results |>
        filter(grepl(paste0("^", exposure), term)) |>
        mutate(
          Category = sub(
            paste0("^", exposure),
            "",
            term
          )
        )

      # Add Q1 as reference
      reference_row <- tibble(
        term = paste0(exposure, "Q1"),
        estimate = 1,
        `2.5 %` = 1,
        `97.5 %` = 1,
        p.value = NA_real_,
        Category = "Q1"
      )

      exposure_results <- bind_rows(
        reference_row,
        exposure_results
      )

    } else {

      # Extract continuous or binary exposure
      exposure_results <- pooled_results |>
        filter(term == exposure) |>
        mutate(Category = NA_character_)
    }

    exposure_results <- exposure_results |>
      transmute(
        Exposure = exposure_label,
        Category = Category,
        Model = model_name,
        HR = estimate,
        Lower_CI = `2.5 %`,
        Upper_CI = `97.5 %`,
        P_value = p.value
      )

    all_results[[model_name]] <- exposure_results
  }

  bind_rows(all_results)
}

# Run all exposure analyses

# Fish oil: binary
result_fish <- run_pooled_cox(
  imp_object = imp_fish,
  exposure = "has_fishoil",
  exposure_label = "Habitual fish oil use",
  categorical = FALSE
)

# DHA: per 1-SD increase
result_dha_sd <- run_pooled_cox(
  imp_object = imp_dha,
  exposure = "DHA_sd",
  exposure_label = "DHA per 1-SD increase",
  categorical = FALSE
)

# DHA: quartiles
result_dha_q <- run_pooled_cox(
  imp_object = imp_dha,
  exposure = "DHA_Q",
  exposure_label = "DHA quartiles",
  categorical = TRUE
)

# LA: per 1-SD increase
result_la_sd <- run_pooled_cox(
  imp_object = imp_la,
  exposure = "LA_sd",
  exposure_label = "LA per 1-SD increase",
  categorical = FALSE
)

# LA: quartiles
result_la_q <- run_pooled_cox(
  imp_object = imp_la,
  exposure = "LA_Q",
  exposure_label = "LA quartiles",
  categorical = TRUE
)

# Combine all results

mi_results_all <- bind_rows(
  result_fish,
  result_dha_sd,
  result_dha_q,
  result_la_sd,
  result_la_q
)
write.csv(mi_results_all, file.path(tables, "S02_imputed.csv"), row.names = FALSE)
# Pool the individual exposure-by-depression coefficients across imputations.
mi_interactions <- list()
for (x in exposures) {
  imp <- switch(x, has_fishoil = imp_fish, DHA_sd = imp_dha, DHA_Q = imp_dha,
                LA_sd = imp_la, LA_Q = imp_la)
  form <- reformulate(c(x, models$Model3, paste0(x, ":dep.combine")),
                      "Surv(survival.time, event)")
  fits <- lapply(seq_len(imp$m), function(i) {
    coxph(form, data = mice::complete(imp, i))
  })
  pooled <- summary(pool(as.mira(fits)), conf.int = TRUE, exponentiate = TRUE)
  mi_interactions[[x]] <- pooled[grepl(":", pooled$term), ]
}
write.csv(bind_rows(mi_interactions, .id = "exposure"),
          file.path(tables, "S02_interactions.csv"), row.names = FALSE)
rm(fits)

rm(imp_fish, imp_dha, imp_la, imp, mi_master, fish_data, dha_data, la_data)
