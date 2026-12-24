source("codes/source.R")

df_video <- read.csv("data_raw/video_search.csv") |>
  mutate(id = paste(id, treatment, sep = "_"), seconds = pmin(search, 3600), h = (time - 7) %% 24) |>
  group_by(id) |>
  mutate(relative = hour - hour[day == 2 & time == 7]) |>
  ungroup()

df_ld <- df_video |> filter(treatment == "LD", relative > 0)
df_hour <- df_ld |> group_by(id, h) |> summarise(seconds = mean(seconds), .groups = "drop") |>
  group_by(h) |> summarise(n = n(), mean_s = mean(seconds), se_s = sd(seconds) / sqrt(n), .groups = "drop")
df_peak <- df_ld |> group_by(id, time) |> summarise(seconds = sum(seconds), .groups = "drop") |>
  group_by(id) |> slice_max(seconds, n = 1, with_ties = FALSE) |> ungroup() |> mutate(peak_h = (time - 7) %% 24)
df_events <- read.csv("data_raw/swarming.csv") |> group_by(case) |> mutate(size = sum(total)) |>
  group_by(case, day) |> filter(sum(total) > 0.4 * size, total == max(total)) |> ungroup() |> count(h = (time - 7) %% 24)
stopifnot(nrow(df_peak) == 20, all(df_hour$n == 20), sum(df_events$n) == 29)
dir.create("output", showWarnings = FALSE)
write.csv(df_peak, "output/Fig1B_individual_peaks.csv", row.names = FALSE)
write.csv(df_hour, "output/Fig1B_search_time.csv", row.names = FALSE)
p <- ggplot() +
  annotate("rect", xmin = c(-1.5, 11.5), xmax = c(-0.5, 23.5), ymin = 0, ymax = 11, fill = "grey92") +
  geom_col(data = df_events, aes(h, n), width = 1, fill = "#94CAFA", colour = "black", linewidth = 0.25) +
  geom_linerange(data = df_hour, aes(h, ymin = (mean_s - se_s) / 80, ymax = (mean_s + se_s) / 80), colour = "#A12C26") +
  geom_line(data = df_hour, aes(h, mean_s / 80), colour = "#A12C26") +
  geom_point(data = df_hour, aes(h, mean_s / 80), colour = "#A12C26", size = 1.3) +
  scale_y_continuous("Swarming events", breaks = 0:5 * 2, sec.axis = sec_axis(~ . * 80, name = "Search time (s)", breaks = 0:4 * 200)) +
  scale_x_continuous("Hours after lights-on", breaks = 0:4 * 6) +
  coord_cartesian(xlim = c(-1.5, 24), ylim = c(0, 11), expand = FALSE) +
  theme_classic(base_size = 10) + theme(axis.title.y.right = element_text(colour = "#A12C26"))
ggsave_pdf_svg(file_name = "Fig1B_swarming_search", plot = p, f_width = 4.5, f_height = 3.5)

df_fits <- read.csv("output/rhythmicity.csv")
df_traces <- df_video |> semi_join(df_fits, by = "id") |>
  arrange(colony, desc(sex), rep) |>
  mutate(label = paste(treatment, as.roman(colony), paste0(sex, rep)), label = factor(label, levels = unique(label)))
stopifnot(n_distinct(df_traces$id) == 23)
plot_traces <- function(df_panel, columns) {
  df_dark <- df_panel |> filter(LD == "D")
  ggplot(df_panel, aes(relative, seconds)) +
    geom_rect(data = df_dark, aes(xmin = relative - 0.5, xmax = relative + 0.5, ymin = 0, ymax = 3600), inherit.aes = FALSE, fill = "grey86") +
    geom_col(width = 0.9) +
    geom_vline(xintercept = 0, colour = "#BB2929", linetype = 2) +
    facet_wrap(~label, ncol = columns) +
    scale_x_continuous("Hours from 07:00 on day 2", breaks = seq(0, 120, 12), expand = expansion(add = 1)) +
    scale_y_continuous("Search time (s)", breaks = 0:3 * 1200, limits = c(0, 3600), expand = expansion(mult = c(0, 0.03))) +
    theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(hjust = 0))
}
df_examples <- df_traces |> filter(id %in% c("4_9_M_1_LD", "5_11_F_1_DD"))
stopifnot(n_distinct(df_examples$id) == 2)
ggsave_pdf_svg(file_name = "Fig3_examples", plot = plot_traces(df_examples, 1), f_width = 5, f_height = 3.5)
ggsave_pdf_svg(file_name = "FigS2_LD", plot = plot_traces(filter(df_traces, treatment == "LD"), 2), f_width = 8, f_height = 10)
ggsave_pdf_svg(file_name = "FigS3_DD", plot = plot_traces(filter(df_traces, treatment == "DD"), 2), f_width = 8, f_height = 7.5)

df_shift <- read.csv("data_raw/shift_search.csv") |> arrange(colony, sex, rep, hours) |> mutate(row = match(ind, unique(ind)))
stopifnot(n_distinct(df_shift$row) == 96, n_distinct(df_shift$hours) == 76, !anyDuplicated(df_shift[c("row", "hours")]))
df_missing <- df_shift |> filter(is.na(search))
p <- ggplot(df_shift) +
  geom_tile(aes(hours, row, fill = ifelse(search == 1 & !is.na(search), "Search", LD)), width = 4, height = 1, colour = "grey55", linewidth = 0.08) +
  geom_segment(data = df_missing, aes(x = hours - 2, xend = hours + 2, y = row - 0.5, yend = row + 0.5), linewidth = 0.2) +
  geom_hline(yintercept = 1:5 * 16 + 0.5, linewidth = 0.4) +
  scale_fill_manual(values = c(D = "grey78", L = "white", Search = "black"), labels = c("Dark", "Light", "Searching"), name = NULL) +
  scale_y_continuous("Individuals", breaks = 0:5 * 16 + 8.5, labels = c("AF", "AM", "BF", "BM", "CF", "CM"), expand = c(0, 0)) +
  scale_x_continuous("Elapsed time (h)", breaks = seq(0, 300, 12), expand = c(0, 0)) +
  labs(caption = "Slashes indicate censored observations.") +
  theme_classic(base_size = 10) + theme(legend.position = "top")
ggsave_pdf_svg(file_name = "FigS4_shift", plot = p, f_width = 10, f_height = 7)

