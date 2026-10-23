# analysis.R

source("codes/source.R")

# shifting experiments ----
{
  # Retain the original observations; apply exclusions separately within each period.
  d <- read.csv("data_raw/shift_search.csv", header = TRUE)
  
  # overview of time sequence
  {
    df_plot <- d |>
      group_by(hours, sex) |>
      summarise(searching_rate = mean(search, na.rm = TRUE), .groups = "drop")
    
    ld_regions <- data.frame(
      xmin = c( seq( 2,  98, 24), 102, seq(126, 197, 24), 198),
      xmax = c( seq(14, 102, 24), 102, 114, seq(138, 198, 24), 302),
      treatment = c(rep("Normal", 5), rep("Shifted", 4), rep("Constant", 1))
    )
    ld_regions$treatment <- factor(ld_regions$treatment, 
                                   levels = c("Normal", "Shifted", "Constant"))
    label_data <- df_plot |>
      group_by(sex) |> filter(hours == max(hours)) |> ungroup()
    
    seg_h <- 1.05
    tex_h <- 1.09
    ggplot() + 
      geom_rect(data = ld_regions, 
                aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill = treatment),
                alpha = 0.22, show.legend = FALSE) +
      scale_fill_manual(values = c( "Normal"  = "grey20", "Shifted" = "#1A3A5A",
                                    "Constant" = "#4A2C40")) +
      geom_text_repel( data = label_data,
                       aes(x = hours, y = searching_rate, label = sex, color = sex),
                       direction  = "y", nudge_x  = 5, segment.size = 0.3,
                       size = 3.5, show.legend  = FALSE) + 
      annotate("segment", x = 2,  xend = 97, y = seg_h, yend = seg_h,
               linewidth = 0.4, color = "grey20") +
      annotate("segment", x = 98,  xend = 102, y = seg_h, yend = seg_h,
               linewidth = 0.4, color = "grey50") +
      annotate("segment", x = 103, xend = 102+24*4-2, y = seg_h, yend = seg_h, 
               linewidth = 0.4, color = "#1A3A5A") +
      annotate("segment", x = 200, xend = 302, y = seg_h, yend = seg_h,
               linewidth = 0.4, color = "#4A2C40") +
      annotate("text", x = 49, y = tex_h, label = "Normal LD",  size = 3, color = "grey40") +
      annotate("text", x = 100, y = tex_h, label = "Lag",  size = 3, color = "grey40") +
      annotate("text", x = 150, y = tex_h, label = "Shifted",  size = 3, color = "grey40") +
      annotate("text", x = 250, y = tex_h, label = "Constant dark", size = 3, color = "grey40") +
      geom_line(data = df_plot,  aes(x = hours, y = searching_rate, color = sex),  linewidth = 1) +
      scale_x_continuous(breaks = seq(0, 300, 24)) +
      scale_y_continuous(breaks = seq(0, 1, 0.5), labels = c(0, 0.5, 1)) +
      scale_color_manual(values = c("M" = "#185FA5", "F" = "#D4537E")) +
      labs(x = "Spend Time (h)", y = "Searching Rate", fill = "Dark Period Type:", color = "Sex:") +
      theme_classic() +
      theme(
       panel.grid = element_blank(),
       legend.position = "none",
       aspect.ratio = 1/2)
    }
  
  # within each period
  {
    df <- d |> mutate(
      hour_after_light = case_when(
        period == "LD" ~ time - 6,
        period == "shift" ~ time - 10,
        period == "DD" ~ time - 10
      )) |>
      mutate(hour_after_light = case_when(
        hour_after_light < 0 ~ hour_after_light + 24,
        .default = hour_after_light))  |>
      mutate(time = factor(time)) 
    
    df_LD <- df |> filter(period == "LD")
    df_shift <- df |> filter(period == "shift")
    df_DD <- df |> filter(period == "DD")

    # One selection per treatment period, shared by Fig. 4B and its GLMMs.
    # sum() deliberately omits the whole individual-period if any value is NA.
    df_LD_stat <- df_LD |> group_by(ind) |> filter(sum(search) > 0) |> ungroup()
    df_shift_stat <- df_shift |> group_by(ind) |> filter(sum(search) > 0) |> ungroup()
    df_DD_stat <- df_DD |> group_by(ind) |> filter(sum(search) > 0) |> ungroup()
  }

  # stat
  {
    phase_posthoc <- list()
    # Descriptive peak bins at four-hour resolution; retain all tied maxima.
    df_shift_peak_bins <- bind_rows(
      LD = df_LD_stat, Shifted = df_shift_stat, .id = "condition") |>
      group_by(condition, ind, hour_after_light) |>
      summarise(search_rate = mean(search), .groups = "drop") |>
      group_by(condition, ind) |>
      filter(search_rate == max(search_rate)) |>
      ungroup()

    shift_peak_summary <- df_shift_peak_bins |>
      group_by(condition) |>
      summarise(
        individuals = n_distinct(ind),
        peak_at_6_h = n_distinct(ind[hour_after_light == 6]),
        .groups = "drop") |>
      mutate(percent_at_6_h = 100 * peak_at_6_h / individuals)

    for (i in seq_len(nrow(shift_peak_summary))) {
      cat(sprintf(
        paste0("%s: maximum mean searching activity included 6 h after light-on ",
               "in %d/%d individuals (%.1f%%), including tied maxima.\n"),
        shift_peak_summary$condition[i], shift_peak_summary$peak_at_6_h[i],
        shift_peak_summary$individuals[i], shift_peak_summary$percent_at_6_h[i]))
    }
    
    # compare searching rates across different time points (used for plots)
    df_LD_stat <- df_LD_stat |> mutate(hour_after_light = as.factor(hour_after_light))
    r <- glmer(search ~ hour_after_light + sex + (1|colony/ind),
               family="binomial", data = df_LD_stat)
    Anova(r)
    performance::check_overdispersion(r)
    multicomparison <- glht(r,linfct=mcp(hour_after_light="Tukey"))
    summary(multicomparison)
    phase_posthoc$LD <- multicomparison

    df_shift_stat <- df_shift_stat |> mutate(hour_after_light = as.factor(hour_after_light))
    # Colony variance was estimated as zero; retain the individual intercept.
    r <- glmer(search ~ hour_after_light + sex + (1|ind),
               family = "binomial", data = df_shift_stat,
               control = glmerControl(optimizer = "bobyqa"))
    print(Anova(r))
    performance::check_overdispersion(r)
    multicomparison <- glht(r,linfct=mcp(hour_after_light="Tukey"))
    print(summary(multicomparison))
    phase_posthoc$Shifted <- multicomparison

    # Colony variance was estimated as zero (singular fit); retain individual identity.
    r <- glmer(search ~ time + sex + (1|ind),
               family = "binomial", data = df_DD_stat,
               control = glmerControl(optimizer = "bobyqa"))
    Anova(r)
    multicomparison <- glht(r,linfct=mcp(time="Tukey"))
    summary(multicomparison)
    phase_posthoc$DD <- multicomparison

    # shift timing
    df_focus <- df %>%
      filter(hours %in% c(116, 120)) %>%
      mutate(period = ifelse(hours == 116, "pre", "post"))
    # Omit the zero-variance colony term and use adaptive quadrature for the
    # sparse paired observations; bobyqa handles numerical optimization.
    r <- glmer(search ~ period + (1|ind), family = "binomial", data = df_focus,
               nAGQ = 15,
               control = glmerControl(optimizer = "bobyqa"))
    performance::check_overdispersion(r)
    print(Anova(r))
  }

  # Fig. 4B: the same individuals and observations as the period GLMMs.
  {
    phase_plot_individuals <- lapply(
      list(LD = df_LD_stat, Shifted = df_shift_stat, DD = df_DD_stat),
      function(period_data) period_data |>
        mutate(hour_after_light = as.numeric(as.character(hour_after_light)))) |>
      bind_rows(.id = "condition") |>
      mutate(
        clock_time = as.numeric(as.character(time)),
        light_time = as.numeric(as.character(hour_after_light)),
        display_time = if_else(condition == "DD", clock_time, light_time)) |>
      group_by(condition, ind, display_time) |>
      summarise(search_rate = mean(search), .groups = "drop")

    # Error bars describe variation between individual mean searching rates.
    phase_plot_summary <- phase_plot_individuals |>
      group_by(condition, display_time) |>
      summarise(
        individuals = n(),
        mean_rate = mean(search_rate),
        se_rate = sd(search_rate) / sqrt(n()),
        .groups = "drop")

    # Use the fitted models' adjusted comparisons, not manually assigned letters.
    set.seed(20261023)
    phase_letters <- lapply(phase_posthoc, function(test) {
      multcomp::cld(test)$mcletters$Letters
    })
    phase_plot_summary$letters <- mapply(function(condition, time) {
      unname(phase_letters[[condition]][as.character(time)])
    }, phase_plot_summary$condition, phase_plot_summary$display_time)

    plot_separate <- function(condition_name) {
      panel <- phase_plot_summary |> filter(condition == condition_name)
      # Maintain the manuscript's DD order, using actual clock-time labels.
      time_order <- if (condition_name == "DD") c(12, 16, 20, 0, 4, 8) else
        c(2, 6, 10, 14, 18, 22)
      panel <- panel |> mutate(display_bin = factor(display_time, levels = time_order))
      ggplot(panel, aes(x = display_bin, y = mean_rate)) +
        annotate("rect", xmin = if (condition_name == "DD") 0.5 else 3.5,
                 xmax = 6.5, ymin = -Inf, ymax = Inf,
                 fill = "grey20", alpha = 0.22) +
        geom_pointrange(aes(ymin = mean_rate - se_rate, ymax = mean_rate + se_rate),
                        linewidth = 0.6) +
        geom_text(aes(y = mean_rate + se_rate + 0.025, label = letters), size = 3.5) +
        scale_y_continuous(breaks = c(0, 0.25, 0.5)) +
        coord_cartesian(ylim = c(0, 0.5)) +
        labs(title = condition_name,
             x = if (condition_name == "DD") "Time of day (h)" else
               "Time after light-on (h)",
             y = "Searching rate") +
        theme_classic(base_size = 10) +
        theme(aspect.ratio = 1)
    }

    p <- plot_separate("LD") + plot_separate("Shifted") + plot_separate("DD")
    ggsave_pdf_svg(file_name = "phase_comparison", plot = p,
                   f_width = 7, f_height = 3)
    print(phase_plot_summary)
  }
}

# swarming ----
{
  # data load
  df <- read.csv("data_raw/swarming.csv", header=T)
    
  # data check
  {
    length(unique(df$colony))
    # 11 colonies
    length(unique(df$case))
    # 25 subgroups
    
    df |> group_by(case) |>
      summarise(total = sum(total)) |>
      arrange(total)
    # Retain all 25 subgroups for swarming descriptions and Fig. 2.
    df <- df |>
      dplyr::select(-date, -Ldtime) |>
      group_by(case, colony, rep) |>
      complete(day = 1:max(day), 
               time = 0:23, 
               fill = list(male = 0, female = 0, total = 0)) |>
      ungroup() |>
      mutate(lapsed_time = (day - 1) * 24 + time)
    
    ld_regions <- data.frame(
      xmin = c( 19+(1:6-1)*24),
      xmax = c( 19+(1:6-1)*24)+12)
  }
  
  # all data plot
  {
    # new version of plot
    ggplot() + 
      geom_rect( data = ld_regions,
                 aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Inf),
                 alpha = 0.22, show.legend = FALSE, fill = "grey20")+
      geom_point(data = df, aes(x = lapsed_time, y = total)) + 
      geom_line(data = df, aes(x = lapsed_time, y = total))+
      facet_wrap(~case, scales = "free_y") +
      theme_classic() +
      theme(aspect.ratio = 1/3,
            panel.grid = element_blank(),
            strip.background = element_blank())
    ggsave_pdf_svg(file_name = "search_pattern_video_all", f_width = 16, f_height = 10)
    
  }
  
  # stats
  {
    swarming_threshold <- 0.4 # test 0.3 and 0.5 as well
  
    # basic stat
    df_day <- df %>%
      group_by(case, colony, day) %>%
      mutate(day_total = sum(total))  |> ungroup() |>
      group_by(case, colony) %>%
      mutate(all_total = sum(total),
             day_prop = day_total/sum(total),
             prop = total/sum(total))  |> ungroup() 
    
    # define swarming happened on that day when > 40% swarmed on that day
    # also peak is the maximum time on the swarmed date
    df_swarm <- df_day |> filter(day_prop > swarming_threshold) |>
      group_by(day, case, colony) |> 
      filter(prop == max(prop)) |> ungroup()
    # Four subgroups contribute events on two days in the full dataset.
    
    # basic stat
    swarming_summary <- df_swarm |> summarise(
      events = n(),
      subgroups = n_distinct(case),
      colonies = n_distinct(colony),
      modal_peak_after_light = as.numeric(names(which.max(table(time)))) - 7,
      mean_peak_after_light = mean(time) - 7,
      sd_peak = sd(time),
      proportion_peaks_3_to_6_h = mean(time - 7 >= 3 & time - 7 <= 6),
      subgroups_with_two_events = sum(table(case) == 2))
    cat(sprintf(
      paste0("We observed %d swarming events from %d subgroups in %d colonies, ",
             "with a modal peak at %.0f h after light-on ",
             "(mean +/- SD = %.1f +/- %.2f h).\n"),
      swarming_summary$events, swarming_summary$subgroups, swarming_summary$colonies,
      swarming_summary$modal_peak_after_light, swarming_summary$mean_peak_after_light,
      swarming_summary$sd_peak))
    cat(sprintf("%.1f%% of events peaked between 3 and 6 h after light-on.\n",
                100 * swarming_summary$proportion_peaks_3_to_6_h))
    cat(sprintf("%d subgroups contributed swarming events on two days.\n\n",
                swarming_summary$subgroups_with_two_events))

    # Sex comparison: omit colony XIII, which has no female dispersers.
    # Keep its events in the descriptive dataset and Fig. 2.
    # A sex with no dispersers has no peak; average tied positive peak hours.
    df_swarm_sex_checks <- df_day |> filter(day_prop > swarming_threshold) |>
      pivot_longer(c(male, female), names_to = "sex", values_to = "count")|>
      group_by(day, case, colony, sex) |> 
      summarise(
        sex_total = sum(count),
        peak_count = max(count),
        n_peak_hours = if (sum(count) > 0) sum(count == max(count)) else 0L,
        time = if (sum(count) > 0) mean(time[count == max(count)]) else NA_real_,
        .groups = "drop") |>
      mutate(
        included = colony != 13 & sex_total > 0,
        exclusion_reason = case_when(
          colony == 13 ~ "Colony XIII excluded from sex comparison",
          sex_total == 0 ~ "No dispersers of this sex",
          .default = ""))
    df_swarm_sex <- df_swarm_sex_checks |> filter(included)
    swarm_sex_model <- lmer(time ~ sex + (1|colony/case), data = df_swarm_sex)
    swarm_sex_test <- as.data.frame(Anova(swarm_sex_model))
    sex_p <- swarm_sex_test["sex", "Pr(>Chisq)"]
    sex_p_text <- if (sex_p < 0.001) "< 0.001" else sprintf("= %.3f", sex_p)
    sex_result <- if (sex_p < 0.05) "Peak timing differed between sexes" else
      "We detected no clear sex difference in peak timing"
    cat(sprintf("%s (LMM; chi-square(%d) = %.2f, P %s).\n",
                sex_result, swarm_sex_test["sex", "Df"],
                swarm_sex_test["sex", "Chisq"], sex_p_text))
    cat(sprintf(
      paste0("The sex comparison used %d sex-specific peaks from %d subgroups ",
             "in %d colonies, excluding colony XIII.\n"),
      nrow(df_swarm_sex), n_distinct(df_swarm_sex$case),
      n_distinct(df_swarm_sex$colony)))
    # Optional model diagnostics; run separately when checking assumptions.
    # qqnorm(resid(swarm_sex_model)); qqline(resid(swarm_sex_model))
    # VarCorr(swarm_sex_model)
    
    # group size vs synchronization
    # Keep all subgroups for dispersal size and synchronization analyses (Fig. 2).
    df <- read.csv("data_raw/swarming.csv", header=T)
    
    df_stat <- df |> group_by(case) |>
      summarise(
        total_alate = sum(total),
        sync_alate = max(total),
        non_sync = sum(total) - max(total),
        sync = max(total/sum(total)),
        colony = first(colony),
        max_time = time[which.max(total)],
        .groups = "drop")
    r <- glmer(cbind(sync_alate, non_sync) ~ total_alate + (1|case),
               data = df_stat, family = "binomial")
    
    Anova(r)
    performance::check_overdispersion(r)   # No overdispersion detected.
    
    newdat <- data.frame(total_alate = seq(min(df_stat$total_alate),
                                           max(df_stat$total_alate),
                                           length.out = 100))
    
    newdat$pred_sync <- predict(r, newdata = newdat,
                                type = "response", re.form = NA)
    
    library(viridis)
    p1 <- ggplot(df_stat, aes(x = total_alate, y = sync)) +
      geom_point() +
      scale_color_viridis(option = "A", end = 0.75) +
      scale_y_continuous(limits = c(0,1), breaks = c(0,0.5,1), labels = c(0,0.5,1)) +
      geom_line(data = newdat, aes(y = pred_sync), linewidth = 1, alpha = 0.8, col = "gray50")+
      labs(x = "Total alates in the nest", y = "Synchronization strength") +
      theme_classic(base_size = 9) +
      theme(aspect.ratio = 1)
    
    
    r <- lm(max_time ~ total_alate, data = df_stat)
    Anova(r)
    
    p2 <- ggplot(df_stat, aes(x = total_alate, y = max_time - 7) )+
      geom_point() +
        scale_color_viridis(option = "D", end = 0.75) +
      geom_smooth(method = "lm", se = F, alpha = 0.8, col = "gray50")+
      scale_y_continuous(limits = c(0,12), breaks = c(0,4,8,12)) +
      labs(x = "Total alates in the nest", y = "Dispersal peak (hours after light on)") +
      theme_classic(base_size = 9) +
      theme(aspect.ratio = 1)
    
    ggsave_pdf_svg(file_name = "colony_size_sync", plot = p1 + p2,
                   f_width = 6, f_height = 4)
   
    
  }
  
  # plot swarming time distributions
  {
    df_swarm <- df_swarm |> group_by(case) |>
      mutate(time = as.numeric(time),
             time_after_light = case_when(
               time < 7 ~ time + (24-7),
               .default = time - 7
             ))
    
    
    ld_regions <- data.frame(
      xmin = c(-.5, 12),
      xmax = c(0, 24))
    
    ggplot() +
      geom_rect( data = ld_regions,
                 aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Inf),
                 alpha = 0.22, show.legend = FALSE, fill = "grey20")+
      geom_histogram(data = df_swarm, aes(x = time_after_light), binwidth = 1,
                     fill = "#86c0fa") +
      scale_x_continuous(limits = c(-.5, 24.5), breaks = c(0:24)) +
      theme_classic() +
      labs(x = "Time from light (hours)", 
           y = "Frequency of swarmming flight occurrence") +
      theme(aspect.ratio = 1)
  }
  
}

# with video analysis data ----
{
  # data load
  {
    df <- read.csv("data_raw/video_search.csv", header = T)
    
    df <- df |> mutate(
      id = paste(id, treatment, sep = "_"),
      search_sec = pmin(search, 3600),
      search_prop = search_sec / 3600) |>
      dplyr::select(-search, -funcday, -set, -rep)
    
    df_offset <- df |> filter(day == 2, time == 7) |> 
      dplyr::select(id, off_set = hour)
    
    df <- df |> left_join(df_offset, by = "id") |>
      mutate(real_hour = hour - off_set) |>
      dplyr::select(-hour, -off_set)
    
    df_LD = df|>filter(treatment == "LD")
    df_DD = df|>filter(treatment == "DD")
  }
  
  # plot
  {
    # visualize all
    {
      ld_regions <- data.frame(
        xmin = seq(-12, 120, 24),
        xmax = seq(0, 120, 24))
      
      ggplot(df_LD) +
        geom_rect( data = ld_regions,
                   aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Inf),
                   alpha = 0.22, show.legend = FALSE, fill = "grey20")+
        geom_line(aes(x = real_hour, y = search_prop)) +
        facet_wrap(~id)
    }
    
    # average
    {
      df |> filter(real_hour >= 0) |>
        mutate(time_after_light = case_when(
          time < 7 ~ time + 24 - 7,
          .default = time - 7
        )) |>
        group_by(id, time_after_light) |>
        summarise(search = mean(search_sec)/3600,
                  treat = first(treatment)) |>
        ggplot(aes(x = time_after_light, y = search))+
        stat_summary(
          fun = mean,
          fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),  # -SE
          fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),  # +SE
          geom = "pointrange",
          size = 0.5,
          linewidth = 0.7)  +
        facet_wrap(~treat) +
        theme_classic()
    }
  }    
  
  # stat
  # LD peak analysis
  {
    df_peak_next_day <- df_LD %>% 
      filter(real_hour > 0, real_hour < 25) |>
      group_by(id, sex, colony) |>
      summarise(
        peak_time = time[which.max(search_sec)],
        total_search = sum(search_sec), .groups = "drop"
      )  |> filter(total_search > 0)
    
    df_peak_across_day <- df_LD %>% 
      filter(real_hour > 0) |>
      group_by(id, colony, sex, time) %>%
      summarise(
        search_sec = sum(search_sec), .groups = "drop") |>
      group_by(id, sex, colony) |>
      summarise(
        peak_time = time[which.max(search_sec)],
        total_search = sum(search_sec), .groups = "drop"
      )
    
    # basic stat
    df_peak_next_day |> summarise(freq = names(which.max(table(peak_time))),
                          median = median(peak_time),
                          mean = mean(peak_time), 
                          sd = sd(peak_time))
    quantile(df_peak_next_day$peak_time, c(0.1, 0.9))
    
    df_peak_across_day |> summarise(freq = names(which.max(table(peak_time))),
                                  median = median(peak_time),
                                  mean = mean(peak_time), 
                                  sd = sd(peak_time))
    quantile(df_peak_across_day$peak_time, c(0.1, 0.9))
    
    # colony effect
    r <- lmer(peak_time ~ 1 + (1|colony), data = df_peak_across_day) 
    # singular fit in anyway (0 colony variation)
    qqnorm(resid(r)); qqline(resid(r))
    # remove colony effect from the below analysis
    
    # sex effect
    r <- lm(peak_time ~ sex , data = df_peak_across_day)
    Anova(r)
    qqnorm(resid(r)); qqline(resid(r))
    
    # total alate changes the time?
    r <- lm(peak_time ~ total_search, data = df_peak_across_day)
    Anova(r)
    qqnorm(resid(r)); qqline(resid(r))
  }
  
  # test rhythm at individual level
  period = 24
  
  df_fitting <- df |> filter(real_hour > 0) |>
    mutate(
      cos24 = cos(2 * pi * real_hour / period),
      sin24 = sin(2 * pi * real_hour / period)
    )
  
  low_active <- df_fitting |> group_by(id) |>
    summarise(
      n_active   = sum(search_prop > 0)
    ) |> filter(n_active < 5) |> pull(id)
  
  df_fitting <- df_fitting |> filter(!(id %in% low_active))
  
  rhythm_fitting <- function(df_fitting, id_i, clock_start = 7) {
    d <- df_fitting |> filter(id == id_i)
    
    d <- d |> mutate(search_prop = logit(search_prop, adjust = 0.001)) 
    fit_full  <- lm(search_prop ~ real_hour + cos24 + sin24, data = d)
    fit_trend <- lm(search_prop ~ real_hour, data = d)
    fit_null  <- lm(search_prop ~ 1, data = d)
    
    qqnorm(resid(fit_full)); qqline(resid(fit_full))
    
    lrt_rhythm <- anova(fit_trend, fit_full,  test = "Chisq")
    lrt_trend  <- anova(fit_null,  fit_trend, test = "Chisq")
    
    b_cos   <- coef(fit_full)["cos24"]
    b_sin   <- coef(fit_full)["sin24"]
    b_trend <- coef(fit_full)["real_hour"]
    phase   <- atan2(b_sin, b_cos) * period / (2 * pi)
    
    tibble(
      p_rhythm   = lrt_rhythm$`Pr(>Chi)`[2],
      rhythmic   = p_rhythm < 0.05,
      phase      = phase,
      peak       = (phase + clock_start) %% 24,
      amp        = sqrt(b_cos^2 + b_sin^2),
      p_trend    = lrt_trend$`Pr(>Chi)`[2],
      trend      = b_trend,
      n_total    = nrow(d),
      flag       = "ok"
    )
  }
  
  id_list <- unique(df_fitting$id)
  results <- vector("list", length(id_list))
  
  for (i in seq_along(id_list)) {
    cat("Processing", i, "/", length(id_list), ":", id_list[i], "\n")
    results[[i]] <- rhythm_fitting(df_fitting, id_list[i]) |>
      mutate(id = id_list[i])
  }
  
  results_df <- bind_rows(results) |>
    left_join(distinct(df, id, colony, sex, treatment), by = "id") |>
    relocate(id, colony, sex, treatment)
  write.csv(results_df, file = "output/rhythmicity.csv")
  
  results_df |> filter(treatment == "LD") |>
    summarise(
      rhythmic = sum(rhythmic),
      total = n())
  
  results_df |> filter(treatment == "LD", rhythmic) |>
    summarise(
      mean_phase = mean(phase),
      sd = sd(phase),
      total = n())
  
  results_df |> filter(treatment == "DD") |>
    summarise(
      rhythmic = sum(rhythmic),
      total = n())
  
  plot_df <- results_df %>%
    count(treatment, rhythmic)
  
  ggplot(plot_df, aes(x = treatment, y = n, fill = rhythmic)) +
    geom_bar(stat = "identity", position = "fill", width = 0.4) +
    geom_text(
      aes(label = n),
      position = position_fill(vjust = 0.5),
      size = 5
    ) +
    coord_flip()+
    scale_fill_viridis_d()+
    scale_y_continuous(labels = scales::percent, breaks = c(0,0.5,1)) +
    labs(x = "", y = "Proportion", fill = "Rhythmic") +
    theme_classic(base_size = 11) +
    theme(aspect.ratio = 4/3, 
          legend.position = "top")
  
  ggsave_pdf_svg(file_name = "rhythmic_prop", f_width = 3, f_height = 4)
  
  # group level
  df_fitting <- df_fitting |> mutate(search_prop = logit(search_prop, adjust = 0.001))
  # LD
  fit_full <- lmer(search_prop ~ real_hour + cos24 + sin24 + (1|id),
                    data = df_fitting %>% filter(treatment=="LD"))
                
  fit_trend <- lmer(search_prop ~ real_hour + (1|id),
                     data = df_fitting %>% filter(treatment=="LD"))
  
  fit_null <- lmer(search_prop ~ 1 + (1|id),
                     data = df_fitting %>% filter(treatment=="LD"))
  
  lrt_rhythm <- anova(fit_trend, fit_full,  test = "Chisq")
  lrt_trend  <- anova(fit_null,  fit_trend, test = "Chisq")
  
  b_cos   <- coef(summary(fit_full))["cos24", "Estimate"]
  b_sin   <- coef(summary(fit_full))["sin24", "Estimate"]
  b_trend <- coef(summary(fit_full))["real_hour", "Estimate"]
  phase   <- atan2(b_sin, b_cos) * period / (2 * pi)
  
  # DD
  fit_full <- lmer(search_prop ~ real_hour + cos24 + sin24 + (1|id),
                   data = df_fitting %>% filter(treatment=="DD"))
  
  fit_trend <- lmer(search_prop ~ real_hour + (1|id),
                    data = df_fitting %>% filter(treatment=="DD"))
  
  fit_null <- lmer(search_prop ~ 1 + (1|id),
                   data = df_fitting %>% filter(treatment=="DD"))
  
  lrt_rhythm <- anova(fit_trend, fit_full,  test = "Chisq")
  lrt_trend  <- anova(fit_null,  fit_trend, test = "Chisq")
  
  b_cos   <- coef(summary(fit_full))["cos24", "Estimate"]
  b_sin   <- coef(summary(fit_full))["sin24", "Estimate"]
  b_trend <- coef(summary(fit_full))["real_hour", "Estimate"]
  phase   <- atan2(b_sin, b_cos) * period / (2 * pi)
  
  # overall searching activity (LD vs DD)
  df_comp <- df |> filter(real_hour > 0) |>
    mutate(search_prop = logit(search_prop, adjust = 0.001))
  r <- lmer(search_prop ~ treatment + (1|id), data = df_comp)
  Anova(r)
  
  # in LD treatment, Light is higher than dark?
  df_LD_comp <- df_comp |> filter(treatment == "LD")
  r <- lmer(search_prop ~ LD + (1|id), data = df_LD_comp)
  Anova(r)
  
  r <- lmer(search_prop ~ as.factor(time) + (1|id), data = df_LD_comp)
  Anova(r)
  
  df_DD_comp <- df_comp |> filter(treatment == "DD")
  r <- lmer(search_prop ~ as.factor(time) + (1|id), data = df_DD_comp)
  Anova(r)
  
}

# sex ratio ----
{
  df <- read.csv("data_raw/sex_ratio.csv", header = T)
  df <- df |> mutate(logit_ratio = log(maleratio / (1 - maleratio)))
  
  normality_results <- shapiro.test(df$logit_ratio) |> 
    broom::tidy() |> 
    mutate(test = "Shapiro-Wilk")
  
  t_test_results <- t.test(df$logit_ratio, mu = 0) |> 
    broom::tidy() |> 
    mutate(test = "One-Sample t-test")
  
  final_results <- bind_rows(normality_results, t_test_results) |> 
    dplyr::select(test, estimate, statistic, p.value, everything())
  
  print(final_results)
}
