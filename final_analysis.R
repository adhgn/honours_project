library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)

backtest_forecasts = readRDS("backtest_forecasts.rds")
non.backtest_forecasts = readRDS("non_backtest_forecasts.rds")
truth = readRDS("truth.rds")
# # ------------------
# #      SCORING
# # ------------------
score = function(x) {
  # Calculate WIS for each row in x 
  x %>%
    inner_join(truth, by = c("geo_value", "target_date")) |>
    mutate(
      wis = weighted_interval_score(.pred_distn, actual)
    )
}

scored_backtest = score(backtest_forecasts)
summ_backtest = scored_backtest %>%
  group_by(method, weeks_ahead) %>%
  summarize(mean_wis = mean(wis, na.rm = TRUE))

ggplot(summ_backtest, aes(x = weeks_ahead, y = mean_wis, colour = method)) +
  geom_line() +
  labs(
    x = "Forecast Horizon(weeks ahead)",
    y = "Mean WIS",
    title = "Mean WIS across Forecast Horizon",
    colour = "Method"
  )

summ_backtest = summ_backtest %>%
  group_by(weeks_ahead) %>%
  mutate(rel_wis = mean_wis / mean_wis[method == "baseline_pooled"])

ggplot(summ_backtest, aes(x = weeks_ahead, y = rel_wis, colour = method)) +
  geom_line() +
  labs(
    x = "Forecast Horizon(weeks ahead)",
    y = "Mean WIS",
    title = "Relative Mean WIS",
    colour = "Method"
  )


scored_nonbacktest = score(non.backtest_forecasts) %>%
  select(geo_value, forecast_date, weeks_ahead, method, nbt_wis = wis) %>%
  filter(nbt_wis != 0)

scored_backtest = scored_backtest %>% mutate(forecast_date = forecast_date - 3) %>%
  mutate(target_date = forecast_date + weeks_ahead * 7) %>%
  select(geo_value, forecast_date, weeks_ahead, method, actual, bt_wis = wis) %>%
  filter(bt_wis != 0)

joined = inner_join(scored_backtest, scored_nonbacktest, 
                    by = c("geo_value", "forecast_date", "weeks_ahead", "method"))

summ_joined = joined %>% mutate(rel_nbt.bt = nbt_wis / bt_wis) %>%
  group_by(method, weeks_ahead) %>%
  summarize(mean_rel = round(mean(rel_nbt.bt, na.rm = TRUE), 2))

ggplot(summ_joined %>% filter(weeks_ahead != 1), aes(x = weeks_ahead, y = mean_rel, colour = method)) +
  geom_line() +
  labs(
    x = "Forecast Horizon(weeks ahead)",
    y = "Mean WIS",
    title = "Mean WIS Relative (Finalized to Archived Data)",
    colour = "Method"
  )
