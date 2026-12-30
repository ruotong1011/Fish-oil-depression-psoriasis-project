# Table S4. Fish intake
fish <- analysis_data
fish$low_oily_fish <- with(fish, ifelse(!is.na(oily_fish_day) & oily_fish_day < 2/7, 1, 0))
fish$meet_fish_guideline <- with(fish, ifelse(
  !is.na(fish_total_day) & !is.na(oily_fish_day) &
    fish_total_day >= 2/7 & oily_fish_day >= 1/7, 1, 0))

adjustments <- list(oily = "oily_fish_day", total = "fish_total_day",
                    both = c("oily_fish_day", "nonoily_fish_day"))
fish_covars <- setdiff(models$Model3, "PRS.tertile")
strata_vars <- c("low_oily_fish", "meet_fish_guideline")
fish_models <- list()
for (v in names(adjustments)) {
  form <- reformulate(c("has_fishoil", fish_covars, adjustments[[v]]),
                      "Surv(survival.time, event)")
  fish_models[[v]] <- coxph(form, data = fish)
}
for (v in strata_vars) {
  form <- reformulate(c("has_fishoil", fish_covars), "Surv(survival.time, event)")
  for (level in 0:1) {
    subdata <- fish[which(fish[[v]] == level), ]
    fish_models[[paste(v, level)]] <- coxph(form, data = subdata)
  }
  form <- reformulate(c(paste0("has_fishoil * ", v), fish_covars),
                      "Surv(survival.time, event)")
  fish_models[[paste(v, "interaction")]] <- coxph(form, data = fish)
}
s4 <- lapply(fish_models, function(fit) {
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(startsWith(term, "has_fishoil")) %>%
    mutate(N = fit$n, cases = fit$nevent, person_years = sum(fit$y[,1]))
})
write.csv(bind_rows(s4, .id = "analysis"), file.path(tables, "S04_fish_intake.csv"), row.names = FALSE)
rm(subdata, fish_models)
rm(fish)
