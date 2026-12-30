# Baseline depression and antidepressant use (Table S1)
baseline.mh <- read.csv("data/raw/mentalhealthbaseline.csv", header = TRUE)
baseline.mh$other_medical_condition_bin <- ifelse(
  baseline.mh$Other.serious.medical.condition.disability.diagnosed.by.doctor...Instance.0 ==
    "Yes - you will be asked about this later by an interviewer",
  1, 0
)
baseline.mh$prescription_medications_bin <- ifelse(
  baseline.mh$Taking.other.prescription.medications...Instance.0 ==
    "Yes - you will be asked about this later by an interviewer",
  1, 0
)
# Self-reported depression
mh_cols <- baseline.mh[, 2:35]
dep_keywords <- "depression"

# Depression indicator
baseline.mh$depression <- apply(mh_cols, 1, function(x){
  any(grepl(dep_keywords, x, ignore.case = TRUE))
}) * 1

baseline.mh$dep.combine <- ifelse(
  baseline.mh$other_medical_condition_bin == 1 &
  baseline.mh$depression == 1,
  1, 0
)
mh_vars <- c(
  "Frequency.of.depressed.mood.in.last.2.weeks...Instance.0",
  "Frequency.of.unenthusiasm...disinterest.in.last.2.weeks...Instance.0",
  "Frequency.of.tenseness...restlessness.in.last.2.weeks...Instance.0",
  "Frequency.of.tiredness...lethargy.in.last.2.weeks...Instance.0"
)

# Recent depressive symptoms
baseline.mh[mh_vars] <- lapply(baseline.mh[mh_vars], function(x) {
  out <- rep(NA_real_, length(x))
  out[x == "Not at all"] <- 0
  out[x == "Several days"] <- 1
  out[x == "More than half the days"] <- 2
  out[x == "Nearly every day"] <- 3
  out
})
baseline.mh$strict.score <- rowSums(baseline.mh[, mh_vars[1:2]], na.rm = FALSE)
med <- read.csv("data/raw/medications.csv")
med <- med[, c(1:49)]
dep_drugs <- c(
  # TCAs
  "Dosulepin", "Dothiepin", "Prothiaden",
  "Doxepin", "Sinequan",
  "Amitriptyline", "Tryptizol",
  "Imipramine", "Nortriptyline", "Allegron",
  "Clomipramine", "Anafranil",
  "Trimipramine", "Surmontil",
  "Lofepramine",
  "Mianserin", "Ludiomil",

  # SSRIs
  "Citalopram", "Cipramil",
  "Escitalopram", "Cipralex",
  "Fluoxetine", "Prozac",
  "Fluvoxamine", "Faverin",
  "Paroxetine", "Seroxat",
  "Sertraline", "Lustral",

  # SNRIs / others
  "Venlafaxine",
  "Duloxetine", "Cymbalta", "Yentreve",
  "Reboxetine", "Edronax",
  "Mirtazapine", "Zispin",
  "Trazodone",
  "Nefazodone",

  # MAOIs
  "Phenelzine", "Nardil",
  "Tranylcypromine",
  "Isocarboxazid",
  "Moclobemide", "Manerix",

  # Combination products
  "Triptafen"
)

med_cols <- grep(
  "^Treatment\\.medication\\.code.*Array",
  names(med),
  value = TRUE
)
stopifnot(length(med_cols) > 0)
dep_pattern <- paste(dep_drugs, collapse = "|")

med$dep.med <- apply(
  med[, med_cols, drop = FALSE],
  1,
  function(x) {
    any(
      grepl(dep_pattern, x, ignore.case = TRUE),
      na.rm = TRUE
    )
  }
)
depression_data <- merge(baseline.mh[, c("Participant.ID", "dep.combine", "strict.score",
  "prescription_medications_bin", "depression")], med[, c("Participant.ID", "dep.med")],
  by = "Participant.ID")
depression_data$dep.med <- ifelse(depression_data$dep.med, 1, 0)

table(depression_data$dep.med, useNA = "ifany")

depression_data$med.combine <- ifelse(
  depression_data$prescription_medications_bin == 1 &
  depression_data$dep.med == 1,
  1, 0
)

depression_data$Depressionwithbin <- ifelse(depression_data$dep.combine == 1 | depression_data$med.combine == 1, 1, 0)
rm(baseline.mh, med, mh_cols)
