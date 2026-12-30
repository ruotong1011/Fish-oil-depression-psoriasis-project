# Baseline FFQ and diet quality score
ffq.inc <- read.csv("data/raw/FFQ.csv", header = T)
ffq.inc <- ffq.inc[, c(1:30)]
ffq.names <- read.csv("data/raw/FFQ_variable_titles.csv", header = T)
stopifnot(length(ffq.names$ffq.names) == 29)
colnames(ffq.inc)[2:30]<- ffq.names$ffq.names

recode_ffq <- function(x) {

  x[x %in% c("Prefer not to answer", "Do not know", "", "NA")] <- NA

  x <- as.character(x)
  x_num <- suppressWarnings(as.numeric(x))

  # Recode text categories -> numeric
  x_rec <- recode(
    x,
    "Never" = 0,
    "Less than one" = 0.5,
    "Less than once a week" = 0.5/7,
    "Once a week" = 1/7,
    "2-4 times a week" = 3/7,
    "5-6 times a week" = 5.5/7,
    "Once or more daily" = 1,
    .default = NA_real_
  )

  # Retain numeric quantities when no label matches.
  out <- ifelse(is.na(x_rec), x_num, x_rec)

  as.numeric(out)
}

cols_to_convert <- c(2:12, 15, 19, 21, 24, 25, 28)
ffq.inc[cols_to_convert] <- lapply(ffq.inc[cols_to_convert], recode_ffq)

colSums(is.na(ffq.inc[cols_to_convert]))

# Safe z-score
z_safe <- function(x) {
  x <- as.numeric(x)
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

ffq_num <- ffq.inc %>%
  transmute(
    Participant.ID,

    cooked_veg_day   = `Cooked vegetable intake`,
    raw_veg_day      = `Salad / raw vegetable intake`,
    fresh_fruit_day  = `Fresh fruit intake`,
    dried_fruit_day  = `Dried fruit intake`,
    oily_fish_day    = `Oily fish intake`,
    nonoily_fish_day = `Non-oily fish intake`,
    processed_meat_day = `Processed meat intake`,
    poultry_day      = `Poultry intake`,
    beef_day         = `Beef intake`,
    lamb_day         = `Lamb/mutton intake`,
    pork_day         = `Pork intake`,
    cheese_day       = `Cheese intake`,

    tea_day    = `Tea intake`,
    coffee_day = `Coffee intake`,

    bread_day  = `Bread intake`,
    cereal_day = `Cereal intake`,

    # keep as character
    bread_type    = `Bread type`,
    cereal_type   = `Cereal type`,
    salt_added    = `Salt added to food`,
    diet_change_5y= `Major dietary changes in the last 5 years`,
    diet_var      = `Variation in diet`
  ) %>%
  mutate(
    veg_total_day   = cooked_veg_day + raw_veg_day,
    fruit_total_day = fresh_fruit_day + dried_fruit_day,
    fish_total_day  = oily_fish_day + nonoily_fish_day,
    red_meat_day    = beef_day + lamb_day + pork_day,

    # wholegrain indicators from text
    wholegrain_bread  = as.integer(str_detect(str_to_lower(bread_type), "whole|wholemeal|brown|granary")),
    wholegrain_cereal = as.integer(str_detect(str_to_lower(cereal_type), "oat|porridge|muesli|bran|whole")),

    # high salt indicator
    salt_high = as.integer(str_detect(str_to_lower(salt_added), "usually|always"))
  )

# A priori diet score
ffq_num <- ffq_num %>%
  mutate(
    z_veg      = z_safe(veg_total_day),
    z_fruit    = z_safe(fruit_total_day),
    z_fish     = z_safe(fish_total_day),
    z_procmeat = z_safe(processed_meat_day),
    z_redmeat  = z_safe(red_meat_day),

    Diet_score = (z_veg + z_fruit + z_fish) -
      (z_procmeat + z_redmeat) +
      wholegrain_bread + wholegrain_cereal - salt_high,

    Diet_score_q = ntile(Diet_score, 5)
  )
diet_data <- ffq_num %>%
  mutate(Diet_score_q = coalesce(as.character(Diet_score_q), "Missing")) %>%
  select(Participant.ID, Diet_score, Diet_score_q, oily_fish_day,
         nonoily_fish_day, fish_total_day)
