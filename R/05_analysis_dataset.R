# Cohort and baseline biomarkers
biomarkers1 <- read.csv("data/raw/biomarkers1.csv")
biomarkers2 <- read.csv("data/raw/biomarkers2.csv")
biomarker <- merge(biomarkers1, biomarkers2, by = "Participant.ID")
supplement <- read.csv("data/raw/supplements.csv")
inputs <- list(follow_up, depression_data, covariates, supplement, biomarkers1, biomarkers2, diet_data)
for (d in inputs) {
  stopifnot("Participant.ID" %in% names(d), !anyNA(d$Participant.ID),
            !anyDuplicated(d$Participant.ID))
}
cohort_mh <- merge(follow_up, depression_data, by = "Participant.ID")
cohort_covariates <- merge(cohort_mh, covariates, by = "Participant.ID")
cohort_supplements <- merge(cohort_covariates, supplement, by = "Participant.ID")

cohort_supplements$has_fishoil <- as.integer(cohort_supplements$has_fishoil)
baseline_biomarkers <- biomarker %>%
  dplyr::select(
    Participant.ID,
    Glycoprotein.Acetyls...Instance.0,
    Omega.3.Fatty.Acids...Instance.0,
    Omega.3.Fatty.Acids.to.Total.Fatty.Acids.percentage...Instance.0,
    Docosahexaenoic.Acid...Instance.0,
    Omega.6.Fatty.Acids.to.Omega.3.Fatty.Acids.ratio...Instance.0,
    Linoleic.Acid...Instance.0,
  C.reactive.protein...Instance.0,
  White.blood.cell..leukocyte..count...Instance.0,
  Neutrophill.count...Instance.0,
  Lymphocyte.count...Instance.0,
  Monocyte.count...Instance.0,
  Glycated.haemoglobin..HbA1c....Instance.0,
  Platelet.count...Instance.0,
  Glucose...Instance.0.x,
  Total.Concentration.of.Branched.Chain.Amino.Acids..Leucine...Isoleucine...Valine....Instance.0
  )

cohort_biomarkers <- merge(cohort_supplements, baseline_biomarkers, by = "Participant.ID")
# INFLA score
infla_scores_vec <- c(-4, -3, -2, -1, 0, 0, 1, 2, 3, 4)

score_infla_component <- function(x) {

  dec <- ntile(x, 10)

  score <- infla_scores_vec[dec]

  score[is.na(x)] <- NA_real_
  return(score)
}

cohort_biomarkers <- cohort_biomarkers %>%
  mutate(
    INFLA_CRP = score_infla_component(C.reactive.protein...Instance.0),
    INFLA_WBC = score_infla_component(White.blood.cell..leukocyte..count...Instance.0),
    INFLA_PLT = score_infla_component(Platelet.count...Instance.0),
    INFLA_neutrophils = score_infla_component(Neutrophill.count...Instance.0),

    INFLA_score = INFLA_CRP + INFLA_WBC + INFLA_PLT + INFLA_neutrophils
  )
analysis_data <- merge(cohort_biomarkers, diet_data, by = "Participant.ID")
stopifnot(all(analysis_data$event %in% 0:1), all(analysis_data$survival.time > 0),
          all(analysis_data$has_fishoil %in% 0:1), all(na.omit(analysis_data$dep.combine) %in% 0:1),
          all(na.omit(analysis_data$Depressionwithbin) %in% 0:1))
write.csv(data.frame(stage = c("Survival file", "Mental health", "Covariates",
  "Supplements", "Biomarkers", "FFQ"), N = c(nrow(follow_up), nrow(cohort_mh), nrow(cohort_covariates),
  nrow(cohort_supplements), nrow(cohort_biomarkers), nrow(analysis_data))), file.path(tables, "cohort_counts.csv"),
  row.names = FALSE)
rm(inputs, d, follow_up, depression_data, covariates, supplement, cohort_mh, cohort_covariates, cohort_supplements, cohort_biomarkers,
   biomarkers1, biomarkers2, biomarker, baseline_biomarkers, ffq.inc, ffq_num, diet_data)

analysis_data <- analysis_data %>%
  mutate(
    log_CRP   = log(C.reactive.protein...Instance.0 + 0.01),
    log_GlycA = log(Glycoprotein.Acetyls...Instance.0),
    log_Glucose = log(Glucose...Instance.0.x),
    log_BCAA = log(Total.Concentration.of.Branched.Chain.Amino.Acids..Leucine...Isoleucine...Valine....Instance.0),
    log_HbA1c = log(Glycated.haemoglobin..HbA1c....Instance.0),
    LA_sd     = as.numeric(scale(Linoleic.Acid...Instance.0)),
    DHA_sd    = as.numeric(scale(Docosahexaenoic.Acid...Instance.0))
  )
# DHA quartiles
analysis_data$DHA_Q <- cut(
  analysis_data$Docosahexaenoic.Acid...Instance.0,
  breaks = quantile(analysis_data$Docosahexaenoic.Acid...Instance.0, probs = seq(0, 1, 0.25), na.rm = TRUE),
  include.lowest = TRUE,
  labels = c("Q1", "Q2", "Q3", "Q4")
)

# LA quartiles
analysis_data$LA_Q <- cut(
  analysis_data$Linoleic.Acid...Instance.0,
  breaks = quantile(analysis_data$Linoleic.Acid...Instance.0, probs = seq(0, 1, 0.25), na.rm = TRUE),
  include.lowest = TRUE,
  labels = c("Q1", "Q2", "Q3", "Q4")
)
analysis_data$strict_score_group <- dplyr::case_when(
  is.na(analysis_data$strict.score) ~ NA_character_,
  analysis_data$strict.score == 0 ~ "0",
  analysis_data$strict.score %in% c(1, 2) ~ "1-2",
  analysis_data$strict.score >= 3 ~ "3-6"
)

analysis_data$strict_score_group <- factor(
  analysis_data$strict_score_group,
  levels = c("0", "1-2", "3-6"),
  ordered = TRUE
)
for (v in setdiff(covars, c("Cancer", "Cardiometabolic.disease"))) {
  z <- as.character(analysis_data[[v]])
  z[is.na(z) | z == ""] <- "Missing"
  analysis_data[[v]] <- factor(z)
}
