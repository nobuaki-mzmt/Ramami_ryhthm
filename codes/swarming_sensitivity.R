# Run from the repository root: source("codes/swarming_sensitivity.R")
# Compare event definitions; Fig. 2 uses all subgroups independently of this threshold.
library(dplyr)
library(tidyr)
library(lme4)
library(car)

swarming_sensitivity <- function(df_day, threshold) {
  event_hours <- df_day |>
    filter(day_prop > threshold) |>
    group_by(day, case, colony) |>
    filter(total == max(total)) |>
    ungroup()

  sex_peaks <- df_day |>
    filter(day_prop > threshold) |>
    pivot_longer(c(male, female), names_to = "sex", values_to = "count") |>
    group_by(day, case, colony, sex) |>
    summarise(
      sex_total = sum(count),
      time = if (sum(count) > 0) mean(time[count == max(count)]) else NA_real_,
      .groups = "drop") |>
    filter(colony != 13, sex_total > 0)

  fit <- lmer(time ~ sex + (1 | colony/case), data = sex_peaks)
  colony_removed <- isSingular(fit)
  if (colony_removed) {
    # Cases have unique IDs across colonies; retain subgroup identity.
    fit <- lmer(time ~ sex + (1 | case), data = sex_peaks)
  }
  sex_test <- as.data.frame(car::Anova(fit))
  convergence_messages <- fit@optinfo$conv$lme4$messages

  tibble(
    threshold = threshold,
    events = nrow(distinct(event_hours, case, day)),
    peak_hours = nrow(event_hours),
    subgroups = n_distinct(event_hours$case),
    colonies = n_distinct(event_hours$colony),
    modal_peak_after_light = as.numeric(names(which.max(table(event_hours$time)))) - 7,
    mean_peak_after_light = mean(event_hours$time) - 7,
    sd_peak = sd(event_hours$time),
    percent_peaks_3_to_6_h = 100 * mean(between(event_hours$time - 7, 3, 6)),
    n_sex_peaks = nrow(sex_peaks),
    sex_subgroups = n_distinct(sex_peaks$case),
    sex_colonies = n_distinct(sex_peaks$colony),
    sex_chisq = sex_test["sex", "Chisq"],
    sex_df = sex_test["sex", "Df"],
    sex_p = sex_test["sex", "Pr(>Chisq)"],
    colony_removed = colony_removed,
    singular = isSingular(fit),
    convergence_messages = if (is.null(convergence_messages)) "" else
      paste(convergence_messages, collapse = "; "))
}

swarming_sensitivity_data <- read.csv("data_raw/swarming.csv") |>
  group_by(case, colony, day) |>
  mutate(day_total = sum(total)) |>
  ungroup() |>
  group_by(case, colony) |>
  mutate(day_prop = day_total / sum(total)) |>
  ungroup()

# One function ensures the same definitions and model at every threshold.
thresholds <- c(0.3, 0.4, 0.5)
swarming_sensitivity_runs <- vector("list", length(thresholds))
for (i in seq_along(thresholds)) {
  swarming_sensitivity_runs[[i]] <- swarming_sensitivity(
    swarming_sensitivity_data, thresholds[i])
}
swarming_sensitivity_results <- bind_rows(swarming_sensitivity_runs)
print(swarming_sensitivity_results, width = Inf)

for (i in seq_len(nrow(swarming_sensitivity_results))) {
  result <- swarming_sensitivity_results[i, ]
  cat(sprintf(
    paste0("Threshold > %.0f%%: %d events from %d subgroups in %d colonies; ",
           "modal peak %.0f h, mean +/- SD %.2f +/- %.2f h after light-on; ",
           "%.1f%% of peak hours at 3-6 h; sex chi-square(%d) = %.4f, P = %.4f.\n"),
    100 * result$threshold, result$events, result$subgroups, result$colonies,
    result$modal_peak_after_light, result$mean_peak_after_light, result$sd_peak,
    result$percent_peaks_3_to_6_h, result$sex_df, result$sex_chisq, result$sex_p))
}
