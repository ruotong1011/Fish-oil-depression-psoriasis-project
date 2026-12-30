# Fish oil use, depression and incident psoriasis
library(dplyr)
library(stringr)
library(survival)

tables <- "results/tables"
figures <- "results/figures"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
dir.create(figures, recursive = TRUE, showWarnings = FALSE)

model1 <- c("Sex", "Age.group", "Ethnic.background", "IMD.quartile", "PRS.tertile")
model2 <- c(model1, "MET.Quintiles", "Smoking.status...Instance.0",
            "Alcohol.drinker.status...Instance.0", "Cardiometabolic.disease",
            "Cancer", "Diet_score_q")
covars <- c(model2, "BMI.Category")
models <- list(Model1 = model1, Model2 = model2, Model3 = c(covars, "dep.combine"))
secondary <- list(Model1 = model1, Model2 = model2, Model3 = covars)
exposures <- c("has_fishoil", "DHA_sd", "DHA_Q", "LA_sd", "LA_Q")
primary <- c("has_fishoil", "LA_sd", "DHA_sd")
depression <- c("dep.combine", "Depressionwithbin", "strict.score")
inflammation <- c("log_CRP", "log_GlycA", "INFLA_score")
metabolic <- c("log_BCAA", "log_HbA1c", "log_Glucose")
groups <- list(T03 = depression, T04 = inflammation, S10 = metabolic)
