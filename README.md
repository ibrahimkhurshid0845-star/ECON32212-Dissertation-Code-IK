# ============================================================
# DISSERTATION ANALYSIS - FULL PIPELINE
# Differential Impact of Credit Rating Agencies on Bond Spreads
# ============================================================
# Inputs : wrds-bond-data.csv (raw WRDS export)
# Outputs: data_cleaned.csv, regression_dataset.csv,
#          results_model{1..6}_controls.csv, summary tables
# ============================================================

# ---------- 0. PACKAGES ----------
pkgs <- c("tidyverse", "fixest", "quantmod", "lubridate", "sandwich", "lmtest")
new  <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(new)) install.packages(new)
invisible(lapply(pkgs, library, character.only = TRUE))


# ============================================================
# 1. LOAD AND CLEAN RAW DATA
# ============================================================

df <- read.csv("wrds-bond-data.csv", stringsAsFactors = FALSE)
colnames(df) <- tolower(colnames(df))

# Type conversions
df$date  <- as.Date(df$date, format = "%d/%m/%Y")
df$yield <- as.numeric(gsub("%", "", df$yield))
df$yield <- ifelse(df$yield < -2 | df$yield > 100, NA_real_, df$yield)

num_cols <- c("n_sp", "n_mr", "n_fr", "rating_num", "coupon", "tmt",
              "offering_price", "coupamt", "coupacc", "remcoups",
              "conv", "ncoups")
df[num_cols] <- lapply(df[num_cols], as.numeric)

# Tracking log
log <- data.frame(step = character(), rows = integer(),
                  removed = integer(), pct_of_raw = numeric())
add_log <- function(name, n) {
  prev <- if (nrow(log) == 0) n else log$rows[nrow(log)]
  raw  <- if (nrow(log) == 0) n else log$rows[1]
  log[nrow(log) + 1, ] <<- list(name, n, prev - n, round(n / raw * 100, 2))
}
add_log("Raw data loaded", nrow(df))

# Cleaning steps
df <- df %>% arrange(issue_id, date) %>% distinct(issue_id, date, .keep_all = TRUE)
add_log("Remove duplicates", nrow(df))

df <- df %>% filter(is.na(conv) | conv == 0)
add_log("Exclude convertibles", nrow(df))

df <- df %>% filter(is.na(defaulted) | defaulted == "N")
add_log("Exclude defaulted bonds", nrow(df))

# Yield winsorisation
yp01 <- quantile(df$yield, 0.01, na.rm = TRUE)
yp99 <- quantile(df$yield, 0.99, na.rm = TRUE)
df   <- df %>% mutate(yield = pmin(pmax(yield, yp01), yp99))
add_log("Yield winsorised", nrow(df))

# Range-based NA setting
df <- df %>%
  mutate(
    coupon         = ifelse(coupon < 0  | coupon > 20,  NA_real_, coupon),
    tmt            = ifelse(tmt    <= 0 | tmt    > 100, NA_real_, tmt),
    offering_price = ifelse(offering_price < 50 | offering_price > 150,
                            NA_real_, offering_price),
    n_sp = ifelse(n_sp < 1 | n_sp > 21, NA_real_, n_sp),
    n_mr = ifelse(n_mr < 1 | n_mr > 21, NA_real_, n_mr),
    n_fr = ifelse(n_fr < 1 | n_fr > 21, NA_real_, n_fr)
  )
add_log("Ranges cleaned", nrow(df))

# Minimum 6 observations per bond
sufficient_bonds <- df %>%
  count(issue_id) %>%
  filter(n >= 6) %>%
  pull(issue_id)
df <- df %>% filter(issue_id %in% sufficient_bonds)
add_log("Min 6 obs filter", nrow(df))

cat("\n=== CLEANING LOG ===\n"); print(log, row.names = FALSE)
write.csv(df,  "data_cleaned.csv", row.names = FALSE)
write.csv(log, "cleaning_log.csv", row.names = FALSE)


# ============================================================
# 2. PULL TREASURY YIELDS AND VIX FROM FRED
# ============================================================

getSymbols(c("DGS1","DGS2","DGS3","DGS5","DGS7","DGS10","DGS20","DGS30"),
           src = "FRED", from = "2002-01-01", to = "2025-12-31")
getSymbols("VIXCLS", src = "FRED", from = "2002-01-01", to = "2025-12-31")

to_monthly <- function(x, label = NULL) {
  d <- as.data.frame(x)
  d$date <- as.Date(rownames(d))
  colnames(d)[1] <- "value"
  d$value <- as.numeric(d$value)
  out <- d %>%
    mutate(year_month = format(date, "%Y-%m")) %>%
    group_by(year_month) %>%
    slice_tail(n = 1) %>%
    ungroup() %>%
    mutate(date = as.Date(paste0(year_month, "-01")) + months(1) - 1)
  if (!is.null(label)) {
    out <- out %>% mutate(tmt_bucket = label) %>%
      select(date, treasury_yield = value, tmt_bucket)
  } else {
    out <- out %>% select(date, vix = value)
  }
  out
}

treasury_merge <- bind_rows(
  to_monthly(DGS1,  "1YR"),  to_monthly(DGS2,  "2YR"),
  to_monthly(DGS3,  "3YR"),  to_monthly(DGS5,  "5YR"),
  to_monthly(DGS7,  "7YR"),  to_monthly(DGS10, "10YR"),
  to_monthly(DGS20, "20YR"), to_monthly(DGS30, "30YR")
)
vix_monthly <- to_monthly(VIXCLS)


# ============================================================
# 3. COMPUTE SPREAD
# ============================================================

df$tmt_bucket <- case_when(
  df$tmt <= 1.5                  ~ "1YR",
  df$tmt > 1.5  & df$tmt <= 2.5  ~ "2YR",
  df$tmt > 2.5  & df$tmt <= 4.0  ~ "3YR",
  df$tmt > 4.0  & df$tmt <= 6.0  ~ "5YR",
  df$tmt > 6.0  & df$tmt <= 8.5  ~ "7YR",
  df$tmt > 8.5  & df$tmt <= 15.0 ~ "10YR",
  df$tmt > 15.0 & df$tmt <= 25.0 ~ "20YR",
  df$tmt > 25.0                  ~ "30YR",
  TRUE                           ~ NA_character_
)

df <- df %>%
  left_join(treasury_merge, by = c("date", "tmt_bucket")) %>%
  left_join(vix_monthly,    by = "date") %>%
  mutate(
    spread = yield - as.numeric(treasury_yield),
    spread = ifelse(spread < -10 | spread > 50, NA_real_, spread)
  )
cat("Non-NA spread:", sum(!is.na(df$spread)), "\n")


# ============================================================
# 4. RATING CHANGES AND SPLIT RATINGS
# ============================================================

rating_changes <- df %>%
  arrange(issue_id, date) %>%
  group_by(issue_id) %>%
  mutate(
    change_sp = n_sp - lag(n_sp),
    change_mr = n_mr - lag(n_mr),
    change_fr = n_fr - lag(n_fr),
    any_rating_change = (!is.na(change_sp) & change_sp != 0) |
      (!is.na(change_mr) & change_mr != 0) |
      (!is.na(change_fr) & change_fr != 0),
    direction_sp = case_when(is.na(change_sp) | change_sp == 0 ~ "No Change",
                             change_sp < 0 ~ "Upgrade", TRUE ~ "Downgrade"),
    direction_mr = case_when(is.na(change_mr) | change_mr == 0 ~ "No Change",
                             change_mr < 0 ~ "Upgrade", TRUE ~ "Downgrade"),
    direction_fr = case_when(is.na(change_fr) | change_fr == 0 ~ "No Change",
                             change_fr < 0 ~ "Upgrade", TRUE ~ "Downgrade")
  ) %>%
  ungroup()

bonds_with_changes     <- rating_changes %>% filter(any_rating_change)
issue_ids_with_changes <- unique(bonds_with_changes$issue_id)
bonds_ever_changed     <- rating_changes %>% filter(issue_id %in% issue_ids_with_changes)

# Split ratings
bonds_split_ratings <- df %>%
  mutate(
    n_agencies = (!is.na(n_sp)) + (!is.na(n_mr)) + (!is.na(n_fr)),
    rating_min = pmin(n_sp, n_mr, n_fr, na.rm = TRUE),
    rating_max = pmax(n_sp, n_mr, n_fr, na.rm = TRUE),
    is_split   = n_agencies > 1 & rating_max != rating_min,
    split_magnitude = ifelse(n_agencies > 1, rating_max - rating_min, NA_real_),
    ig_hy_split = n_agencies > 1 & rating_min <= 10 & rating_max > 10
  ) %>%
  filter(is_split)

cat("Bonds ever changed:",  length(issue_ids_with_changes), "\n")
cat("Split observations:",  nrow(bonds_split_ratings),     "\n")


# ============================================================
# 5. EVENT STUDY: ABNORMAL SPREAD CHANGES
# ============================================================

events <- bonds_ever_changed %>%
  filter(any_rating_change) %>%
  select(issue_id, date, change_sp, change_mr, change_fr,
         direction_sp, direction_mr, direction_fr) %>%
  rename(event_date = date)

event_study_data <- events %>%
  left_join(
    bonds_ever_changed %>% select(issue_id, date, spread, tmt, coupon),
    by = "issue_id", relationship = "many-to-many"
  ) %>%
  mutate(
    months_rel = as.integer(round(
      as.numeric(difftime(date, event_date, units = "days")) / 30.44
    )),
    window = case_when(
      months_rel >= -9 & months_rel <= -4 ~ "estimation",
      months_rel >= -3 & months_rel <= -1 ~ "pre",
      months_rel >=  1 & months_rel <=  3 ~ "post",
      TRUE                                ~ NA_character_
    )
  ) %>%
  filter(!is.na(window))

estimation_stats <- event_study_data %>%
  filter(window == "estimation") %>%
  group_by(issue_id, event_date) %>%
  summarise(est_mean_spread = mean(spread, na.rm = TRUE),
            est_sd_spread   = sd(spread,   na.rm = TRUE),
            .groups = "drop")

window_avgs <- event_study_data %>%
  filter(window %in% c("pre", "post")) %>%
  group_by(issue_id, event_date, window) %>%
  summarise(avg_spread = mean(spread, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = window, values_from = avg_spread,
              names_prefix = "avg_spread_")

abnormal_spreads <- window_avgs %>%
  left_join(estimation_stats, by = c("issue_id", "event_date")) %>%
  mutate(
    raw_spread_change     = avg_spread_post - avg_spread_pre,
    trend_adjusted_change = raw_spread_change - est_mean_spread,
    std_abnormal_spread   = ifelse(
      !is.na(est_sd_spread) & est_sd_spread > 0,
      trend_adjusted_change / est_sd_spread,
      raw_spread_change
    )
  ) %>%
  filter(!is.na(raw_spread_change))

p01 <- quantile(abnormal_spreads$std_abnormal_spread, 0.01, na.rm = TRUE)
p99 <- quantile(abnormal_spreads$std_abnormal_spread, 0.99, na.rm = TRUE)
abnormal_spreads <- abnormal_spreads %>%
  mutate(std_abnormal_spread = pmin(pmax(std_abnormal_spread, p01), p99))

cat("Usable events after event study:", nrow(abnormal_spreads), "\n")


# ============================================================
# 6. BUILD REGRESSION DATASET
# ============================================================

# Lookup for rating_num at event date (rating_class is constructed below)
rating_lookup <- bonds_ever_changed %>%
  select(issue_id, date, rating_num) %>%
  rename(event_date = date) %>%
  distinct(issue_id, event_date, .keep_all = TRUE)

reg_data <- abnormal_spreads %>%
  left_join(events, by = c("issue_id", "event_date")) %>%
  left_join(
    bonds_ever_changed %>%
      select(issue_id, date, tmt, coupon, spread) %>%
      rename(event_date = date),
    by = c("issue_id", "event_date")
  ) %>%
  left_join(vix_monthly, by = c("event_date" = "date")) %>%
  mutate(
    delta_spread = std_abnormal_spread,
    # Sign flip: positive = upgrade, negative = downgrade
    moody_change = -change_mr,
    sp_change    = -change_sp,
    fitch_change = -change_fr,
    moody_upgrade   = ifelse(moody_change > 0, moody_change, 0),
    moody_downgrade = ifelse(moody_change < 0, moody_change, 0),
    sp_upgrade      = ifelse(sp_change    > 0, sp_change,    0),
    sp_downgrade    = ifelse(sp_change    < 0, sp_change,    0),
    fitch_upgrade   = ifelse(fitch_change > 0, fitch_change, 0),
    fitch_downgrade = ifelse(fitch_change < 0, fitch_change, 0),
    post2008 = as.integer(event_date >= as.Date("2008-09-01")),
    post2011 = as.integer(event_date >= as.Date("2011-01-01")),
    gfc      = as.integer(event_date >= as.Date("2007-07-01") &
                            event_date <= as.Date("2009-06-30")),
    covid    = as.integer(event_date >= as.Date("2020-01-01") &
                            event_date <= as.Date("2020-12-31")),
    moody_x_post2008 = abs(moody_change) * post2008,
    sp_x_post2008    = abs(sp_change)    * post2008,
    fitch_x_post2008 = abs(fitch_change) * post2008,
    moody_x_post2011 = abs(moody_change) * post2011,
    sp_x_post2011    = abs(sp_change)    * post2011,
    fitch_x_post2011 = abs(fitch_change) * post2011,
    time_fe   = format(event_date, "%Y-%m"),
    tmt_sq    = tmt^2,
    coupon_sq = coupon^2
  ) %>%
  filter(!is.na(delta_spread))

# Merge in rating_num via match (avoids left_join conflicts)
key_reg <- paste(reg_data$issue_id, reg_data$event_date)
key_lkp <- paste(rating_lookup$issue_id, rating_lookup$event_date)
reg_data$rating_num <- rating_lookup$rating_num[match(key_reg, key_lkp)]

# Construct rating_class directly from rating_num
# Investment grade = rating_num <= 10 (BBB- and above)
# High yield       = rating_num >  10 (BB+ and below)
reg_data <- reg_data %>%
  mutate(
    rating_class = case_when(
      is.na(rating_num) ~ NA_character_,
      rating_num <= 10  ~ "0.IG",
      rating_num >  10  ~ "1.HY"
    )
  )

# Lag variables for sequential model
reg_data <- reg_data %>%
  arrange(issue_id, event_date) %>%
  group_by(issue_id) %>%
  mutate(
    moody_lag1 = lag(moody_change, 1), sp_lag1 = lag(sp_change, 1), fitch_lag1 = lag(fitch_change, 1),
    moody_lag2 = lag(moody_change, 2), sp_lag2 = lag(sp_change, 2), fitch_lag2 = lag(fitch_change, 2)
  ) %>%
  ungroup()

cat("Regression sample:", nrow(reg_data), "\n")
cat("Rating class distribution:\n")
print(table(reg_data$rating_class, useNA = "always"))
cat("IG observations:", sum(reg_data$rating_class == "0.IG", na.rm = TRUE), "\n")
cat("HY observations:", sum(reg_data$rating_class == "1.HY", na.rm = TRUE), "\n")
write.csv(reg_data, "regression_dataset.csv", row.names = FALSE)


# ============================================================
# 7. REGRESSION MODELS
# ============================================================

# Common control set
ctrls <- "tmt + tmt_sq + coupon + coupon_sq + rating_num"

# Helper to fit a feols model from a formula string
fit <- function(formula_str, data = reg_data, cluster = TRUE) {
  vc <- if (cluster) ~issue_id + time_fe else "hetero"
  feols(as.formula(formula_str), data = data, vcov = vc)
}

agency_main <- "moody_upgrade + moody_downgrade + sp_upgrade + sp_downgrade +
                fitch_upgrade + fitch_downgrade"

# Model 1: Main specification
model1 <- fit(paste0("delta_spread ~ ", agency_main, " + ", ctrls, " | time_fe"))

# Model 2: Post-2008 interactions
model2 <- fit(paste0("delta_spread ~ ", agency_main,
                     " + moody_x_post2008 + sp_x_post2008 + fitch_x_post2008 + ",
                     ctrls, " | time_fe"))

# Model 3: IG and HY subsamples (with post-2008 interactions)
model3_ig <- fit(paste0("delta_spread ~ ", agency_main,
                        " + moody_x_post2008 + sp_x_post2008 + fitch_x_post2008 + ",
                        ctrls, " | time_fe"),
                 data = reg_data %>% filter(rating_class == "0.IG"))
model3_hy <- fit(paste0("delta_spread ~ ", agency_main,
                        " + moody_x_post2008 + sp_x_post2008 + fitch_x_post2008 + ",
                        ctrls, " | time_fe"),
                 data = reg_data %>% filter(rating_class == "1.HY"))

# Model 4: Pre/Post 2011 + pooled Chow
model4_pre  <- fit(paste0("delta_spread ~ ", agency_main, " + ", ctrls, " | time_fe"),
                   data = reg_data %>% filter(post2011 == 0))
model4_post <- fit(paste0("delta_spread ~ ", agency_main, " + ", ctrls, " | time_fe"),
                   data = reg_data %>% filter(post2011 == 1))
model4_chow <- fit(paste0("delta_spread ~ ", agency_main,
                          " + moody_x_post2011 + sp_x_post2011 + fitch_x_post2011 + ",
                          ctrls, " | time_fe"))

# Model 5: Sequential rating changes with lags
model5 <- fit(paste0("delta_spread ~ moody_change + sp_change + fitch_change +",
                     " moody_lag1 + sp_lag1 + fitch_lag1 +",
                     " moody_lag2 + sp_lag2 + fitch_lag2 + ", ctrls, " | time_fe"))

# Model 6: Crisis robustness
model6_no_crisis <- fit(paste0("delta_spread ~ ", agency_main,
                               " + moody_x_post2008 + sp_x_post2008 + fitch_x_post2008 + ",
                               ctrls, " | time_fe"),
                        data = reg_data %>% filter(gfc == 0, covid == 0))
model6_gfc   <- fit(paste0("delta_spread ~ ", agency_main, " + ", ctrls, " | time_fe"),
                    data = reg_data %>% filter(gfc == 1), cluster = FALSE)
model6_covid <- fit(paste0("delta_spread ~ ", agency_main, " + ", ctrls, " | time_fe"),
                    data = reg_data %>% filter(covid == 1), cluster = FALSE)

# Print summaries
cat("\n=== MODEL 1: Main ===\n");                summary(model1)
cat("\n=== MODEL 2: Post-2008 Interactions ===\n"); summary(model2)
cat("\n=== MODEL 3 IG ===\n");                   summary(model3_ig)
cat("\n=== MODEL 3 HY ===\n");                   summary(model3_hy)
cat("\n=== MODEL 4 Pre-2011 ===\n");             summary(model4_pre)
cat("\n=== MODEL 4 Post-2011 ===\n");            summary(model4_post)
cat("\n=== MODEL 4 Chow ===\n");                 summary(model4_chow)
print(wald(model4_chow, c("moody_x_post2011 = 0",
                          "sp_x_post2011 = 0",
                          "fitch_x_post2011 = 0")))
cat("\n=== MODEL 5: Sequential ===\n");          summary(model5)
print(wald(model5, c("moody_lag1 = 0", "sp_lag1 = 0", "fitch_lag1 = 0")))
cat("\n=== MODEL 6 No Crisis ===\n");            summary(model6_no_crisis)
cat("\n=== MODEL 6 GFC ===\n");                  summary(model6_gfc)
cat("\n=== MODEL 6 COVID ===\n");                summary(model6_covid)


# ============================================================
# 8. EXPORT REGRESSION RESULTS
# ============================================================

models <- list(
  model1_controls           = model1,
  model2_controls           = model2,
  model3_ig_controls        = model3_ig,
  model3_hy_controls        = model3_hy,
  model4_chow_controls      = model4_chow,
  model5_controls           = model5,
  model6_no_crisis_controls = model6_no_crisis
)
for (nm in names(models)) {
  write.csv(as.data.frame(models[[nm]]$coeftable),
            paste0("results_", nm, ".csv"))
}


# ============================================================
# 9. DESCRIPTIVE STATISTICS
# ============================================================

stat_funs <- list(
  n      = ~sum(!is.na(.)),
  mean   = ~mean(., na.rm = TRUE),
  sd     = ~sd(., na.rm = TRUE),
  min    = ~min(., na.rm = TRUE),
  p25    = ~quantile(., 0.25, na.rm = TRUE),
  median = ~quantile(., 0.50, na.rm = TRUE),
  p75    = ~quantile(., 0.75, na.rm = TRUE),
  max    = ~max(., na.rm = TRUE)
)

summarise_vars <- function(data, vars) {
  data %>%
    select(all_of(vars)) %>%
    summarise(across(everything(), stat_funs)) %>%
    pivot_longer(everything(),
                 names_to  = c("variable", "stat"),
                 names_sep = "_(?=[^_]+$)") %>%
    pivot_wider(names_from = stat, values_from = value)
}

full_sample_stats <- summarise_vars(df,
                                    c("yield", "coupon", "tmt", "n_sp", "n_mr", "n_fr", "rating_num"))
reg_sample_stats <- summarise_vars(reg_data,
                                   c("delta_spread", "raw_spread_change", "moody_change", "sp_change",
                                     "tmt", "coupon", "vix", "post2011"))

# Rating change breakdown
change_summary <- bind_rows(
  bonds_with_changes %>% filter(!is.na(change_sp), change_sp != 0) %>%
    transmute(agency = "S&P",     direction = direction_sp, notches = abs(change_sp)),
  bonds_with_changes %>% filter(!is.na(change_mr), change_mr != 0) %>%
    transmute(agency = "Moody's", direction = direction_mr, notches = abs(change_mr)),
  bonds_with_changes %>% filter(!is.na(change_fr), change_fr != 0) %>%
    transmute(agency = "Fitch",   direction = direction_fr, notches = abs(change_fr))
) %>%
  group_by(agency, direction) %>%
  summarise(count = n(), avg_notches = round(mean(notches), 3), .groups = "drop") %>%
  arrange(agency, direction)

print(full_sample_stats)
print(reg_sample_stats)
print(change_summary)

write.csv(full_sample_stats, "summary_full_sample.csv",       row.names = FALSE)
write.csv(reg_sample_stats,  "summary_regression_sample.csv", row.names = FALSE)
write.csv(change_summary,    "summary_rating_changes.csv",    row.names = FALSE)

cat("\n=== ALL ANALYSIS COMPLETE ===\n")








# ============================================================
# ROBUSTNESS CHECKS
# Run after main analysis - requires reg_data, bonds_ever_changed,
# events, df, and rating_lookup objects in memory
# ============================================================




# ============================================================
# ROBUSTNESS 1: ALTERNATIVE EVENT WINDOWS
# Re-run event study with alternative window specifications
# ============================================================

run_event_study <- function(est_min, est_max, pre_min, pre_max,
                            post_min, post_max, label) {
  
  esd <- events %>%
    left_join(
      bonds_ever_changed %>% select(issue_id, date, spread, tmt, coupon),
      by = "issue_id", relationship = "many-to-many"
    ) %>%
    mutate(
      months_rel = as.integer(round(
        as.numeric(difftime(date, event_date, units = "days")) / 30.44
      )),
      window = case_when(
        months_rel >= est_min  & months_rel <= est_max  ~ "estimation",
        months_rel >= pre_min  & months_rel <= pre_max  ~ "pre",
        months_rel >= post_min & months_rel <= post_max ~ "post",
        TRUE                                            ~ NA_character_
      )
    ) %>%
    filter(!is.na(window))
  
  est_stats <- esd %>%
    filter(window == "estimation") %>%
    group_by(issue_id, event_date) %>%
    summarise(est_mean_spread = mean(spread, na.rm = TRUE),
              est_sd_spread   = sd(spread,   na.rm = TRUE),
              .groups = "drop")
  
  win_avgs <- esd %>%
    filter(window %in% c("pre", "post")) %>%
    group_by(issue_id, event_date, window) %>%
    summarise(avg_spread = mean(spread, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = window, values_from = avg_spread,
                names_prefix = "avg_spread_")
  
  abn <- win_avgs %>%
    left_join(est_stats, by = c("issue_id", "event_date")) %>%
    mutate(
      raw_spread_change = avg_spread_post - avg_spread_pre,
      std_abnormal_spread = ifelse(
        !is.na(est_sd_spread) & est_sd_spread > 0,
        (raw_spread_change - est_mean_spread) / est_sd_spread,
        raw_spread_change
      )
    ) %>%
    filter(!is.na(raw_spread_change))
  
  p01 <- quantile(abn$std_abnormal_spread, 0.01, na.rm = TRUE)
  p99 <- quantile(abn$std_abnormal_spread, 0.99, na.rm = TRUE)
  abn$std_abnormal_spread <- pmin(pmax(abn$std_abnormal_spread, p01), p99)
  
  rd <- abn %>%
    left_join(events, by = c("issue_id", "event_date")) %>%
    left_join(
      bonds_ever_changed %>% select(issue_id, date, tmt, coupon) %>%
        rename(event_date = date),
      by = c("issue_id", "event_date")
    ) %>%
    mutate(
      delta_spread = std_abnormal_spread,
      moody_change = -change_mr, sp_change = -change_sp, fitch_change = -change_fr,
      moody_upgrade   = ifelse(moody_change > 0, moody_change, 0),
      moody_downgrade = ifelse(moody_change < 0, moody_change, 0),
      sp_upgrade      = ifelse(sp_change    > 0, sp_change,    0),
      sp_downgrade    = ifelse(sp_change    < 0, sp_change,    0),
      fitch_upgrade   = ifelse(fitch_change > 0, fitch_change, 0),
      fitch_downgrade = ifelse(fitch_change < 0, fitch_change, 0),
      time_fe   = format(event_date, "%Y-%m"),
      tmt_sq    = tmt^2,
      coupon_sq = coupon^2
    ) %>%
    filter(!is.na(delta_spread))
  
  key_rd  <- paste(rd$issue_id, rd$event_date)
  key_lkp <- paste(rating_lookup$issue_id, rating_lookup$event_date)
  rd$rating_num <- rating_lookup$rating_num[match(key_rd, key_lkp)]
  
  m <- feols(
    delta_spread ~ moody_upgrade + moody_downgrade +
      sp_upgrade + sp_downgrade + fitch_upgrade + fitch_downgrade +
      tmt + tmt_sq + coupon + coupon_sq + rating_num | time_fe,
    data = rd, vcov = ~issue_id + time_fe
  )
  
  cat("\n=== Window Spec:", label, "===\n")
  cat("Observations:", m$nobs, "\n")
  print(summary(m))
  
  data.frame(
    spec = label,
    n    = m$nobs,
    moody_up   = coef(m)["moody_upgrade"],
    moody_down = coef(m)["moody_downgrade"],
    sp_up      = coef(m)["sp_upgrade"],
    sp_down    = coef(m)["sp_downgrade"],
    fitch_up   = coef(m)["fitch_upgrade"],
    fitch_down = coef(m)["fitch_downgrade"]
  )
}

window_results <- bind_rows(
  run_event_study(-9, -4, -3, -1, 1, 3,  "Baseline [-9,-4]/[-3,-1]/[+1,+3]"),
  run_event_study(-12, -6, -5, -1, 1, 5, "Wider [-12,-6]/[-5,-1]/[+1,+5]"),
  run_event_study(-6, -3, -2, -1, 1, 2,  "Narrow [-6,-3]/[-2,-1]/[+1,+2]"),
  run_event_study(-9, -4, -3, -1, 1, 6,  "Asymmetric [-9,-4]/[-3,-1]/[+1,+6]")
)

write.csv(window_results, "robustness_event_windows.csv", row.names = FALSE)
cat("\nEvent window robustness exported\n")




# ============================================================
# ROBUSTNESS 2: ALTERNATIVE DODD-FRANK BREAK DATES
# Test sensitivity to the January 2011 break date
# ============================================================

run_chow <- function(break_date, label) {
  rd <- reg_data %>%
    mutate(
      post_break = as.integer(event_date >= as.Date(break_date)),
      moody_x_break = abs(moody_change) * post_break,
      sp_x_break    = abs(sp_change)    * post_break,
      fitch_x_break = abs(fitch_change) * post_break
    )
  
  m <- feols(
    delta_spread ~ moody_upgrade + moody_downgrade +
      sp_upgrade + sp_downgrade + fitch_upgrade + fitch_downgrade +
      moody_x_break + sp_x_break + fitch_x_break +
      tmt + tmt_sq + coupon + coupon_sq + rating_num | time_fe,
    data = rd, vcov = ~issue_id + time_fe
  )
  
  cat("\n=== Break Date:", label, "===\n")
  print(summary(m))
  
  data.frame(
    break_date  = label,
    n           = m$nobs,
    moody_x     = coef(m)["moody_x_break"],
    moody_x_se  = se(m)["moody_x_break"],
    sp_x        = coef(m)["sp_x_break"],
    sp_x_se     = se(m)["sp_x_break"],
    fitch_x     = coef(m)["fitch_x_break"],
    fitch_x_se  = se(m)["fitch_x_break"]
  )
}

break_results <- bind_rows(
  run_chow("2010-07-01", "Dodd-Frank signed (Jul 2010)"),
  run_chow("2011-01-01", "Baseline (Jan 2011)"),
  run_chow("2012-01-01", "Implementation (Jan 2012)"),
  run_chow("2014-01-01", "Full implementation (Jan 2014)")
)

write.csv(break_results, "robustness_break_dates.csv", row.names = FALSE)
cat("\nBreak date robustness exported\n")




# ============================================================
# ROBUSTNESS 3: EXCLUDING SEQUENTIAL RATING CLUSTERS
# Drop events where another agency changed within ±30 days
# ============================================================

# Identify all rating change events with their agency
all_events <- bind_rows(
  bonds_with_changes %>% filter(!is.na(change_mr), change_mr != 0) %>%
    transmute(issue_id, event_date = date, agency = "Moody's"),
  bonds_with_changes %>% filter(!is.na(change_sp), change_sp != 0) %>%
    transmute(issue_id, event_date = date, agency = "S&P"),
  bonds_with_changes %>% filter(!is.na(change_fr), change_fr != 0) %>%
    transmute(issue_id, event_date = date, agency = "Fitch")
)

# For each event in reg_data, check if a different agency acted within 30 days
isolated_flag <- reg_data %>%
  select(issue_id, event_date) %>%
  rowwise() %>%
  mutate(
    other_agency_nearby = any(
      all_events$issue_id == issue_id &
        abs(as.numeric(all_events$event_date - event_date)) <= 30 &
        all_events$event_date != event_date
    )
  ) %>%
  ungroup()

reg_data_isolated <- reg_data %>%
  left_join(isolated_flag, by = c("issue_id", "event_date")) %>%
  filter(!other_agency_nearby)

cat("Original obs:", nrow(reg_data), "\n")
cat("Isolated obs:", nrow(reg_data_isolated), "\n")

model_isolated <- feols(
  delta_spread ~ moody_upgrade + moody_downgrade +
    sp_upgrade + sp_downgrade + fitch_upgrade + fitch_downgrade +
    tmt + tmt_sq + coupon + coupon_sq + rating_num | time_fe,
  data = reg_data_isolated, vcov = ~issue_id + time_fe
)

cat("\n=== Isolated events only ===\n")
summary(model_isolated)
write.csv(as.data.frame(model_isolated$coeftable),
          "robustness_isolated_events.csv")




# ============================================================
# ROBUSTNESS 4: ALTERNATIVE SPREAD CLEANING THRESHOLDS
# Test sensitivity to the [-10, 50] spread cap
# ============================================================

run_spread_threshold <- function(lower, upper, label) {
  
  # Re-clean spread on the cleaned df with new bounds
  df_alt <- df %>%
    mutate(spread_alt = ifelse(spread < lower | spread > upper, NA_real_, spread))
  
  bec_alt <- df_alt %>%
    arrange(issue_id, date) %>%
    group_by(issue_id) %>%
    mutate(
      change_sp = n_sp - lag(n_sp),
      change_mr = n_mr - lag(n_mr),
      change_fr = n_fr - lag(n_fr),
      any_rating_change = (!is.na(change_sp) & change_sp != 0) |
        (!is.na(change_mr) & change_mr != 0) |
        (!is.na(change_fr) & change_fr != 0)
    ) %>%
    ungroup()
  
  ids_alt <- bec_alt %>% filter(any_rating_change) %>% pull(issue_id) %>% unique()
  bec_alt <- bec_alt %>% filter(issue_id %in% ids_alt)
  
  events_alt <- bec_alt %>%
    filter(any_rating_change) %>%
    select(issue_id, date, change_sp, change_mr, change_fr) %>%
    rename(event_date = date)
  
  esd <- events_alt %>%
    left_join(
      bec_alt %>% select(issue_id, date, spread_alt, tmt, coupon),
      by = "issue_id", relationship = "many-to-many"
    ) %>%
    mutate(
      months_rel = as.integer(round(
        as.numeric(difftime(date, event_date, units = "days")) / 30.44
      )),
      window = case_when(
        months_rel >= -9 & months_rel <= -4 ~ "estimation",
        months_rel >= -3 & months_rel <= -1 ~ "pre",
        months_rel >=  1 & months_rel <=  3 ~ "post",
        TRUE                                ~ NA_character_
      )
    ) %>%
    filter(!is.na(window))
  
  est_stats <- esd %>%
    filter(window == "estimation") %>%
    group_by(issue_id, event_date) %>%
    summarise(est_mean_spread = mean(spread_alt, na.rm = TRUE),
              est_sd_spread   = sd(spread_alt,   na.rm = TRUE),
              .groups = "drop")
  
  win_avgs <- esd %>%
    filter(window %in% c("pre", "post")) %>%
    group_by(issue_id, event_date, window) %>%
    summarise(avg_spread = mean(spread_alt, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = window, values_from = avg_spread,
                names_prefix = "avg_spread_")
  
  abn <- win_avgs %>%
    left_join(est_stats, by = c("issue_id", "event_date")) %>%
    mutate(
      raw_spread_change = avg_spread_post - avg_spread_pre,
      std_abnormal_spread = ifelse(
        !is.na(est_sd_spread) & est_sd_spread > 0,
        (raw_spread_change - est_mean_spread) / est_sd_spread,
        raw_spread_change
      )
    ) %>%
    filter(!is.na(raw_spread_change))
  
  p01 <- quantile(abn$std_abnormal_spread, 0.01, na.rm = TRUE)
  p99 <- quantile(abn$std_abnormal_spread, 0.99, na.rm = TRUE)
  abn$std_abnormal_spread <- pmin(pmax(abn$std_abnormal_spread, p01), p99)
  
  rd <- abn %>%
    left_join(events_alt, by = c("issue_id", "event_date")) %>%
    left_join(
      bec_alt %>% select(issue_id, date, tmt, coupon) %>% rename(event_date = date),
      by = c("issue_id", "event_date")
    ) %>%
    mutate(
      delta_spread = std_abnormal_spread,
      moody_change = -change_mr, sp_change = -change_sp, fitch_change = -change_fr,
      moody_upgrade   = ifelse(moody_change > 0, moody_change, 0),
      moody_downgrade = ifelse(moody_change < 0, moody_change, 0),
      sp_upgrade      = ifelse(sp_change    > 0, sp_change,    0),
      sp_downgrade    = ifelse(sp_change    < 0, sp_change,    0),
      fitch_upgrade   = ifelse(fitch_change > 0, fitch_change, 0),
      fitch_downgrade = ifelse(fitch_change < 0, fitch_change, 0),
      time_fe   = format(event_date, "%Y-%m"),
      tmt_sq    = tmt^2,
      coupon_sq = coupon^2
    ) %>%
    filter(!is.na(delta_spread))
  
  key_rd  <- paste(rd$issue_id, rd$event_date)
  key_lkp <- paste(rating_lookup$issue_id, rating_lookup$event_date)
  rd$rating_num <- rating_lookup$rating_num[match(key_rd, key_lkp)]
  
  m <- feols(
    delta_spread ~ moody_upgrade + moody_downgrade +
      sp_upgrade + sp_downgrade + fitch_upgrade + fitch_downgrade +
      tmt + tmt_sq + coupon + coupon_sq + rating_num | time_fe,
    data = rd, vcov = ~issue_id + time_fe
  )
  
  cat("\n=== Spread bounds:", label, "===\n")
  cat("Observations:", m$nobs, "\n")
  print(summary(m))
  
  data.frame(
    spec = label,
    n    = m$nobs,
    moody_up   = coef(m)["moody_upgrade"],
    moody_down = coef(m)["moody_downgrade"],
    sp_up      = coef(m)["sp_upgrade"],
    sp_down    = coef(m)["sp_downgrade"],
    fitch_up   = coef(m)["fitch_upgrade"],
    fitch_down = coef(m)["fitch_downgrade"]
  )
}

spread_results <- bind_rows(
  run_spread_threshold(-10, 50,  "Baseline [-10, 50]"),
  run_spread_threshold(-5,  30,  "Tighter [-5, 30]"),
  run_spread_threshold(-15, 75,  "Wider [-15, 75]"),
  run_spread_threshold(-20, 100, "Very wide [-20, 100]")
)

write.csv(spread_results, "robustness_spread_thresholds.csv", row.names = FALSE)
cat("\nSpread threshold robustness exported\n")




# ============================================================
# ROBUSTNESS 5: ALTERNATIVE CLUSTERING SCHEMES
# Test SE sensitivity to clustering choice
# ============================================================

base_formula <- delta_spread ~ moody_upgrade + moody_downgrade +
  sp_upgrade + sp_downgrade + fitch_upgrade + fitch_downgrade +
  tmt + tmt_sq + coupon + coupon_sq + rating_num | time_fe

m_twoway <- feols(base_formula, data = reg_data, vcov = ~issue_id + time_fe)
m_bond   <- feols(base_formula, data = reg_data, vcov = ~issue_id)
m_time   <- feols(base_formula, data = reg_data, vcov = ~time_fe)
m_robust <- feols(base_formula, data = reg_data, vcov = "hetero")

extract_ses <- function(m, label) {
  data.frame(
    cluster_type  = label,
    moody_up_se   = round(se(m)["moody_upgrade"],   4),
    moody_down_se = round(se(m)["moody_downgrade"], 4),
    sp_up_se      = round(se(m)["sp_upgrade"],      4),
    sp_down_se    = round(se(m)["sp_downgrade"],    4),
    fitch_up_se   = round(se(m)["fitch_upgrade"],   4),
    fitch_down_se = round(se(m)["fitch_downgrade"], 4)
  )
}

cluster_results <- bind_rows(
  extract_ses(m_twoway, "Two-way (issue_id + time_fe) [Baseline]"),
  extract_ses(m_bond,   "One-way (issue_id only)"),
  extract_ses(m_time,   "One-way (time_fe only)"),
  extract_ses(m_robust, "Heteroskedasticity-robust")
)

print(cluster_results)
write.csv(cluster_results, "robustness_clustering.csv", row.names = FALSE)
cat("\nClustering robustness exported\n")
