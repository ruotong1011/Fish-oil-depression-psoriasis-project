# Follow-up for incident psoriasis
if (file.exists("data/raw/survival.time.2023.10.12.csv")) {
  follow_up <- read.csv("data/raw/survival.time.2023.10.12.csv")
} else {
  library(lubridate)
  dates <- read.csv("data/raw/eligible_dates.csv")
  for (v in c("baseline", "psoriasis", "death", "lost")) dates[[v]] <- as.Date(dates[[v]])
  stopifnot(!anyNA(dates$baseline), !anyDuplicated(dates$Participant.ID))
  dates <- subset(dates, is.na(psoriasis) | psoriasis > baseline)
  dates$end_time <- with(dates, pmin(psoriasis, death, lost, as.Date("2023-10-12"), na.rm = TRUE))
  dates$event <- with(dates, as.integer(!is.na(psoriasis) & psoriasis == end_time))
  dates$survival.time <- with(dates, interval(baseline, end_time) / years(1))
  follow_up <- subset(dates, survival.time > 0, select = c(Participant.ID, survival.time, event))
  rm(dates)
}
