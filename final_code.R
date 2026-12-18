library(readr)
library(dplyr)
library(purrr)
library(tidyr)
library(epiprocess)
library(epipredict)
library(epidatr)

# ------------------
#       DATA 
# ------------------
archived_url = paste0(
  "https://delphi.cmu.edu/epidata/v5/archive/?",
  "source=nhsn&signal=confirmed_admissions_flu_ew&geo_type=state",
  "&columns=geo_value,reference_time,report_time,value&limit=-1"
)
finalized_url = paste0(
  "https://delphi.cmu.edu/epidata/v5/snapshot/?",
  "source=nhsn&signal=confirmed_admissions_flu_ew&geo_type=state",
  "&columns=geo_value,geo_type,fill_method,reference_time,report_time,value"
)

archive_data = read_csv(archived_url) %>%
  transmute(
    geo_value,
    time_value = as.Date(reference_time),
    version = as.Date(report_time),
    flu_admissions = value
  ) %>%
  as_epi_archive()

final_data = read_csv(finalized_url) %>%
  transmute(
    geo_value,
    time_value = as.Date(reference_time),
    flu_admissions = value
  ) %>%
  as_epi_df(as_of = Sys.Date())

# True values (as of now)
truth = final_data %>%
  as_tibble() %>%
  select(geo_value, target_date = time_value, actual = flu_admissions)

# ------------------
#     SETTINGS
# ------------------
# used_locations = c("ca", "ny", "tx")
used_locations = sort(unique(as_tibble(final_data)$geo_value))
weeks_ahead_set = (1:4) # forecast horizon, 1-4 week(s) ahead
qlevels = c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95) # default level in arx_forecaster
smooth_degree = 1L # for smoothqr
lags_set = (0:2) * 7 # lags used (in days)
train_window_set = 10L

# listing all forecast dates for backtesting
# all_versions = sort(unique(archive_data$DT$version))
# versions = seq(
#     min(all_versions),
#     max(all_versions) - max(weeks_ahead_set * 7), # 
#     by = "week"
# )

all_versions = sort(unique(archive_data$DT %>% as_tibble() %>% 
                             .$version)) # 2024-11-19 - today
last_date = as.Date("2026-07-31")
versions = seq(min(all_versions), last_date, 7)

# ------------------
#    FORECASTERS
# ------------------
##### BASELINE #####
baseline_fc = function(x, fc.date, issue_date = fc.date) {
  # Takes epi_df snapshot x and quantile levels qlevels. Predict using cdc_baseline_forecaster.
  # Returns a tibble with geo_value, forecast_date, target_date, weeks_ahead, .pred_distn.
  fc = cdc_baseline_forecaster(
    x,
    outcome = "flu_admissions",
    args_list = cdc_baseline_args_list(
      aheads = weeks_ahead_set,
      data_frequency = "1 week",
      quantile_levels = qlevels
    )
  )
  res = fc$predictions %>%
    as_tibble() %>%
    group_by(geo_value) %>%
    arrange(target_date, .by_group = TRUE) %>%
    mutate(weeks_ahead = row_number()) %>% # 1-4 for each location 
    ungroup()
  
  res %>% transmute(
    geo_value,
    forecast_date = issue_date,
    target_date = fc.date + weeks_ahead * 7,
    weeks_ahead,
    .pred_distn
  )
}

##### DIRECT #####
arx_fc = function(x, fc.date, issue_date = fc.date) {
  # Takes epi_df snapshot x and quantile levels qlevels. Maps arx_forecaster to each forecast horizon.
  # Returns (bound) tibble with geo_value, forecast_date, target_date, weeks_ahead, .pred_distn.
  res = map(weeks_ahead_set, \(w) {
    pred = arx_forecaster(
      x,
      outcome = "flu_admissions",
      predictors = "flu_admissions",
      args_list = arx_args_list(
        lags = lags_set,
        ahead = 7 * w,
        quantile_levels = qlevels,
        n_training = train_window_set
      )
    )$predictions
    
    pred %>% as_tibble() %>%
      transmute(
        geo_value,
        forecast_date = issue_date,
        target_date = fc.date + 7 * w,
        weeks_ahead = w,
        .pred_distn
      )
  })
  res %>% list_rbind()
}


##### SMOOTH #####
smooth_recipe = epi_recipe(final_data) %>%
  step_epi_lag(flu_admissions, lag = c(0, 7, 14)) %>%
  step_epi_ahead(flu_admissions, ahead = weeks_ahead_set * 7) %>%
  step_epi_naomit() %>%
  step_training_window(n_recent = train_window_set)

smooth_frosting = frosting() %>%
  layer_predict() %>%
  layer_unnest(.pred) %>%
  layer_naomit(distn) %>%
  layer_threshold()

smooth_workflow = epi_workflow(
  # Define smooth workflow based on recipe and frosting above
  smooth_recipe,
  smooth_quantile_reg(quantile_levels = qlevels, degree = smooth_degree),
  smooth_frosting
)

smooth_fc = function(x, fc.date, issue_date = fc.date) {
  # Takes epi_df snapshot x and quantile levels qlevels. Predict using smooth_workflow.
  # Returns a tibble with geo_value, forecast_date, target_date, weeks_ahead, .pred_distn.
  res = smooth_workflow %>%
    fit(x) %>%
    forecast() %>%
    as_tibble()
  res %>% transmute(
    geo_value,
    forecast_date = issue_date,
    target_date = fc.date + 7 * ahead,  
    weeks_ahead = ahead,
    .pred_distn = distn
  )   
}

# ------------------
#     WRAPPERS
# ------------------
# Pooled vs Regional model
# Pooled : fits one model using all data from used_locations
# Regional : fits one model for each location, using only data from that location

eligible_locs = function(x, fc.date) {
  # Takes epi_df snapshot x. Returns eligible locations.
  # A location is eligible if it has non-missing values at
  res = x %>%
    as_tibble() %>%
    filter(geo_value %in% used_locations) %>%
    group_by(geo_value) %>%
    summarize(
      lags_ok = sum(!is.na(flu_admissions[time_value %in% (fc.date - lags_set)])) == length(lags_set)
    ) %>%
    filter(lags_ok)
  res %>% pull(geo_value)
}

empty_fc_tbl = function(issue_date) {
  tibble(
    geo_value = character(),
    forecast_date = as.Date(character(), origin = "1970-01-01"),
    target_date = as.Date(character(), origin = "1970-01-01"),
    weeks_ahead = integer(),
    .pred_distn = list()
  )
}

###### POOLED #####
pooled = function(fc) {
  # Returns a function that filter eligible locations and
  # pass epi_df x to forecaster fc.
  function(x, fc.date, issue_date = fc.date) {
    locs = eligible_locs(x, fc.date)
    if (length(locs) == 0) return(empty_fc_tbl(issue_date))
    fc(x %>% filter(geo_value %in% locs), fc.date, issue_date = issue_date)
  }
}

##### REGIONAL #####
regional = function(fc) {
  # Returns a function that maps forecaster fc to filtered data
  # for each eligible locations and bind all the results.
  function(x, fc.date, issue_date = fc.date) {
    locs = eligible_locs(x, fc.date)
    if (length(locs) == 0) return(empty_fc_tbl(issue_date))
    map(locs, \(loc) fc(x %>% filter(geo_value == loc), fc.date, issue_date = issue_date)) %>%
      list_rbind()
  }
}

# ------------------
#     BACKTEST
# ------------------
run_backtest = function(fc, label, data = archive_data) {
  # Takes forecaster fc, data(archived), and label. Run forecaster using epix_slide 
  # on data. Return all forecast results with label 
  res = data %>%
    epix_slide(
      \(x, g, v) { # .f requirement in epix_slide
        if (nrow(x) == 0) return(empty_fc_tbl(v))
        snap_date = max(x$time_value, na.rm = TRUE)
        message(v, " (snap: ", snap_date, "): ", nrow(x), " rows")
        fc(x, fc.date = snap_date, issue_date = v)
      },
      .versions = versions 
    )
  
  res %>% 
    as_tibble() %>%
    mutate(method = label)
}

# ------------------
#    NON-BACKTEST
# ------------------
start_date = final_data %>%
  as_tibble() %>%
  filter(time_value <= min(all_versions)) %>%
  summarize(d = max(time_value)) %>%
  pull(d)

forecast_dates_final = final_data %>%
  as_tibble() %>%
  distinct(time_value) %>%
  filter(time_value >= start_date) %>%
  arrange(time_value) %>%
  pull(time_value)

run_finalized <- function(fc, label, data = final_data, dates = forecast_dates_final) {
  res = map(dates, \(fc.date) {
    x = final_data %>% filter(time_value <= fc.date)
    if (nrow(x) == 0) return(NULL)
    snap_date = max(x$time_value, na.rm = TRUE)
    if (length(eligible_locs(x, snap_date)) == 0) return(NULL)
    message(fc.date)
    fc(x, fc.date = snap_date, issue_date = fc.date)
  })
  res %>% list_rbind() %>%
    mutate(method = label)
}

# ------------------
#   RUN FORECASTS
# ------------------
backtest_forecasts = bind_rows(
  run_backtest(pooled(baseline_fc),   "baseline_pooled"),
#   run_backtest(regional(baseline_fc), "baseline_regional"),
  run_backtest(pooled(arx_fc),        "arx_pooled"),
  run_backtest(regional(arx_fc),      "arx_regional"),
  run_backtest(pooled(smooth_fc),     "smooth_pooled"),
#   run_backtest(regional(smooth_fc),   "smooth_regional") # error
)

latest_forecasts = bind_rows(
  run_finalized(pooled(baseline_fc),      "baseline_pooled"),
#   run_finalized(regional(baseline_fc),    "baseline_regional"),
  run_finalized(pooled(arx_fc),           "arx_pooled"),
  run_finalized(regional(arx_fc),         "arx_regional"),
  run_finalized(pooled(smooth_fc),        "smooth_pooled"),
#   run_finalized(regional(smooth_fc),      "smooth_regional") # error
)

# ------------------
#   SAVE FORECASTS
# ------------------
saveRDS(backtest_forecasts, "backtest_forecasts.rds")
saveRDS(latest_forecasts, "non_backtest_forecasts.rds")
saveRDS(truth, "truth.rds")