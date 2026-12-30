# Demographic and lifestyle covariates
demographics <- read.csv("data/raw/demographics.csv") %>%
  select(Participant.ID, Sex, Age.at.recruitment, Ethnic.background...Instance.0)
white <- c("White", "British", "Irish", "Any other white background")
non.white <- c("White and Black Caribbean", "White and Black African", "White and Asian", "Mixed", "Any other mixed background", "Indian", "Pakistani", "Bangladeshi", "Asian or Asian British", "Any other Asian background", "Chinese", "Caribbean", "African", "Black or Black British", "Any other Black background", "Other ethnic group")

demographics <- demographics %>%
  mutate(
    Ethnic.background = case_when(
      demographics$Ethnic.background...Instance.0 %in% white ~ "White",
      demographics$Ethnic.background...Instance.0 %in% non.white ~ "non.white",
      TRUE ~ "Missing"
  ))
deprivation <- read.csv("data/raw/IMD.csv") %>%
  select(Participant.ID, Z.Combined.IMD)
lifestyle <- read.csv("data/raw/healthandlifestyle.csv")
names(lifestyle)[names(lifestyle) == "Body.mass.index..BMI....Instance.0.participant...p21001_i0."] <- "BMI"
lifestyle <- lifestyle %>%
  select(Participant.ID, BMI, Smoking.status...Instance.0, Alcohol.drinker.status...Instance.0,
         Summed.MET.minutes.per.week.for.all.activity...Instance.0)
conditions <- read.csv("data/raw/comorbidity.number.csv") %>%
  select(Participant.ID, Cardiometabolic.disease, Cancer)
genetic_risk <- read.csv("data/raw/PRS.csv") %>%
  select(Participant.ID, Standard.PRS.for.psoriasis..PSO.)
centres <- read.csv("data/raw/assessment_centres.csv") %>%
  select(Participant.ID, UK.Biobank.assessment.centre...Instance.0)

covariates <- merge(demographics, deprivation, by = "Participant.ID")
covariates <- merge(covariates, lifestyle, by = "Participant.ID")
covariates <- merge(covariates, conditions, by = "Participant.ID")
covariates <- merge(covariates, genetic_risk, by = "Participant.ID")
covariates <- merge(covariates, centres, by = "Participant.ID")
rm(demographics, deprivation, lifestyle, conditions, genetic_risk, centres)

covariates$Smoking.status...Instance.0[
  covariates$Smoking.status...Instance.0 %in% c("", "Prefer not to answer")
] <- "Missing"

covariates$Smoking.status...Instance.0 <- factor(
  covariates$Smoking.status...Instance.0,
  levels = c("Never", "Previous", "Current", "Missing")
)

covariates$Alcohol.drinker.status...Instance.0[
  covariates$Alcohol.drinker.status...Instance.0 %in% c("", "Prefer not to answer")
] <- "Missing"

covariates$Alcohol.drinker.status...Instance.0 <- factor(
  covariates$Alcohol.drinker.status...Instance.0,
  levels = c("Never", "Previous", "Current", "Missing")
)

covariates$BMI.Category <- cut(
  covariates$BMI,
  breaks = c(-Inf, 24.9, 29.9, Inf),
  labels = c("0-24.9", "25.0-29.9", ">=30"),
  include.lowest = TRUE
)

covariates$BMI.Category <- as.character(covariates$BMI.Category)

covariates$BMI.Category[is.na(covariates$BMI.Category)] <- "Missing"

covariates$BMI.Category <- factor(
  covariates$BMI.Category,
  levels = c("0-24.9", "25.0-29.9", ">=30", "Missing")
)

prs_cut <- cut(
  covariates$Standard.PRS.for.psoriasis..PSO.,
  breaks = quantile(covariates$Standard.PRS.for.psoriasis..PSO., probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
  include.lowest = TRUE,
  labels = c("Low", "Medium", "High")
)

prs_cut <- as.character(prs_cut)
prs_cut[is.na(prs_cut)] <- "Missing"

covariates$PRS.tertile <- factor(prs_cut, levels = c("Low", "Medium", "High", "Missing"))

age_cut <- cut(
  covariates$Age.at.recruitment,
  breaks = c(37, 50, 60, 74),
  include.lowest = TRUE,
  right = FALSE,
  labels = c(
    "37-49",
    "50-59",
    "60-73"
  )
)

age_cut <- as.character(age_cut)
age_cut[is.na(age_cut)] <- "Missing"

covariates$Age.group <- factor(age_cut, levels = c("37-49", "50-59", "60-73", "Missing"))
# Convert MET minutes
covariates$Summed.MET.minutes.per.week.for.all.activity...Instance.0 <-
  as.numeric(covariates$Summed.MET.minutes.per.week.for.all.activity...Instance.0)

valid_MET <- covariates$Summed.MET.minutes.per.week.for.all.activity...Instance.0
quantile_breaks <- unique(quantile(valid_MET, probs = seq(0, 1, 0.2), na.rm = TRUE))

MET_quintiles <- cut(
  valid_MET,
  breaks = quantile_breaks,
  include.lowest = TRUE,
  labels = paste0("Q", 1:5)
)

MET_quintiles <- as.character(MET_quintiles)
MET_quintiles[is.na(MET_quintiles)] <- "Missing"
covariates$MET.Quintiles <- factor(MET_quintiles, levels = c(paste0("Q", 1:5), "Missing"))

imd_cut <- cut(
  as.numeric(covariates$Z.Combined.IMD),
  breaks = quantile(covariates$Z.Combined.IMD, probs = seq(0, 1, 0.25), na.rm = TRUE),
  include.lowest = TRUE,
  labels = c("Q1", "Q2", "Q3", "Q4")
)

imd_cut <- as.character(imd_cut)
imd_cut[is.na(imd_cut)] <- "Missing"

covariates$IMD.quartile <- factor(imd_cut, levels = c("Q1", "Q2", "Q3", "Q4","Missing"))
