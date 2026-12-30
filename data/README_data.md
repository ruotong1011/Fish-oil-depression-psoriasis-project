# Input data

Place the CSV files directly in `data/raw/`. Keep one record per Participant.ID in each participant file. Use labelled values and R-compatible column names. The FFQ title file is a lookup.

## Follow-up

Script 01 reads `survival.time.2023.10.12.csv` with Participant.ID, survival.time in years and event (1 for incident psoriasis, 0 for censoring).

If that file is absent, script 01 uses `eligible_dates.csv` with Participant.ID, baseline, psoriasis, death and lost. Supply the screened cohort with dates in YYYY-MM-DD format and blank cells for unavailable dates. The script excludes psoriasis at or before baseline and ends follow-up at the earliest of diagnosis, death, loss to follow-up or 12 October 2023.

## Baseline files

| File | Required data |
|---|---|
| mentalhealthbaseline.csv | Condition arrays in columns 2–35, doctor diagnosis and prescription indicators, and symptom fields named in script 02 |
| medications.csv | ID and 48 medication fields with treatment names |
| demographics.csv | Sex, Age.at.recruitment and Ethnic.background...Instance.0 |
| IMD.csv | Z.Combined.IMD |
| healthandlifestyle.csv | BMI, smoking status, alcohol status and summed MET minutes per week |
| comorbidity.number.csv | Cardiometabolic.disease and Cancer coded 0/1 |
| PRS.csv | Standard.PRS.for.psoriasis..PSO. |
| assessment_centres.csv | Participant.ID and UK.Biobank.assessment.centre...Instance.0 |
| FFQ.csv | ID followed by 29 dietary fields in the order used by script 04 |
| FFQ_variable_titles.csv | One column named ffq.names with 29 dietary field labels |
| supplements.csv | has_fishoil coded 0/1 |
| biomarkers1.csv and biomarkers2.csv | Biomarker fields selected in script 05. Glucose...Instance.0.x is the first glucose field after merging the two exports. |

The analysis creates follow_up, depression_data, covariates and diet_data in memory and links them to produce analysis_data. Review the record counts at each join in `results/tables/cohort_counts.csv`. Keep individual records and generated outputs within the approved research environment.
