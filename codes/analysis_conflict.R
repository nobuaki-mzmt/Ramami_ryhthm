# ============================================================
# analysis.R
# Input:  
# Output: 
# Notes:  
# ============================================================

# packages ----
{
  library(dplyr)
  library(tidyr)
  library(tidyverse)
  library(broom)
  
  
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  
  library(ggplot2)
  library(ggrepel)
  
  library(car)
  library(lme4)
  library(multcomp)
}

# shifting experiments ----
{
  # data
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
      group_by(sex) |>
      filter(hours == max(hours)) |>
      ungroup()
    
    seg_h <- 1.05
    tex_h <- 1.09
    ggplot() +
      geom_rect( data = ld_regions,
        aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill  = treatment),
        alpha = 0.22, show.legend = FALSE) +
      scale_fill_manual(values = c( "Normal"   = "grey20", "Shifted"  = "#1A3A5A",
                                    "Constant" = "#4A2C40")) +
      geom_text_repel( data = label_data,
        aes(x = hours, y = searching_rate, label = sex, color = sex),
        direction     = "y",
        nudge_x       = 5,
        segment.size  = 0.3,
        size          = 3.5,
        show.legend   = FALSE
      ) +
      annotate("segment", x = 2,   xend = 97,  y = seg_h, yend = seg_h, linewidth = 0.4, color = "grey20") +
      annotate("segment", x = 98,   xend = 102,  y = seg_h, yend = seg_h, linewidth = 0.4, color = "grey50") +
      annotate("segment", x = 103, xend = 102+24*4-2, y = seg_h, yend = seg_h, linewidth = 0.4, color = "#1A3A5A") +
      annotate("segment", x = 200, xend = 302, y = seg_h, yend = seg_h, linewidth = 0.4, color = "#4A2C40") +
      annotate("text",    x = 49,  y = tex_h, label = "Normal LD",   size = 3, color = "grey40") +
      annotate("text",    x = 100,  y = tex_h, label = "Lag",   size = 3, color = "grey40") +
      annotate("text",    x = 150, y = tex_h, label = "Shifted",     size = 3, color = "grey40") +
      annotate("text",    x = 250, y = tex_h, label = "Constant dark", size = 3, color = "grey40") +
      scale_color_manual(values = c("M" = "#185FA5", "F" = "#D4537E")) +
      geom_line(data = df_plot, 
                aes(x = hours, y = searching_rate, color = sex), 
                linewidth = 1) +
      scale_x_continuous(breaks = seq(0, 300, 24)) +
      scale_y_continuous(breaks = seq(0, 1, 0.5), labels = c(0, 0.5, 1)) +
      scale_color_manual(values = c("M" = "#185FA5", "F" = "#D4537E")) +
      
      labs(
        x = "Spend Time (h)", 
        y = "Searching Rate",
        fill = "Dark Period Type:",
        color = "Sex:"
      ) +
      theme_classic() +
      theme(
        panel.grid = element_blank(),
        legend.position = "none",
        aspect.ratio = 1/2
      )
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
    df_LD_sum <- df_LD |> 
      group_by(ind, hour_after_light) |>
      summarise(search_rate = mean(search, na.rm = T), .groups = "drop") 
    
    plot_separate <- function(df_plot, period = "regular"){
      p <- ggplot(df_plot, aes(x = as.factor(hour_after_light), y = search_rate))
      if(period == "DD"){
        p <- p + annotate("rect", xmin = 0.5, xmax = 6.5, ymin = 0, ymax = 0.5,
                          fill = "grey20", alpha = 0.3) +
          labs(x = "Hours after light on (h)", y = "Searching rate")
      } else{
        p <- p + annotate("rect", xmin = 3.5, xmax = 6.5,
                          ymin = -0, ymax = 0.5, fill = "grey20", alpha = 0.3) +
          annotate("rect", xmin = 0.5, xmax = 0.5, ymin = -0, ymax = 0.5,
                   fill = "grey20", alpha = 0.3)
      }
      p <- p +stat_summary(
          fun = mean,
          fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),  # -SE
          fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),  # +SE
          geom = "pointrange",
          size = 0.5,
          linewidth = 0.7) +
        scale_y_continuous(breaks = c(0, 0.5), labels = c(0,0.5)) +
        theme_classic() +
        theme(aspect.ratio = 1)
    }
    
    p1 <- plot_separate(df_LD_sum)
    
    
    df_shift <- df |> filter(period == "shift") 
    df_shift_sum <- df_shift |> 
      group_by(ind, hour_after_light) |>
      summarise(search_rate = mean(search, na.rm = T), .groups = "drop") 
    p2 <- plot_separate(df_shift_sum)
    
    
    df_DD <- df |> filter(period == "DD") 
    df_DD_sum <- df_DD |> 
      group_by(ind, hour_after_light) |>
      summarise(search_rate = mean(search, na.rm = T), .groups = "drop")
    p3 <- plot_separate(df_DD_sum, "DD")
    
    p <- p1+p2+p3
    
    ggsave(plot = p, filename = "output/phase_comparison.pdf", 
           device = cairo_pdf, family = "Arial", width = 6, height = 3)
  }
  
  # stat
  {
    # remove no searching individuals
    df_LD_stat    <- df_LD    |> group_by(ind) |> filter(sum(search) > 0) |> ungroup()
    df_shift_stat <- df_shift |> group_by(ind) |> filter(sum(search) > 0) |> ungroup()
    df_DD_stat    <- df_DD    |> group_by(ind) |> filter(sum(search) > 0) |> ungroup()
    
    # peak shift
    df_peak_LD <- df_LD_stat %>%
      group_by(ind) %>%
      summarize(peak_LD = hour_after_light[which.max(search)])
    
    df_peak_shift <- df_shift_stat %>%
      group_by(ind) %>%
      summarize(peak_shift = hour_after_light[which.max(search)])
    
    df_peak_LD |> summarise(freq = names(which.max(table(peak_LD))),
                                    median = median(peak_LD),
                                    mean = mean(peak_LD), 
                                    sd = sd(peak_LD))
    
    df_peak_shift |> summarise(freq = names(which.max(table(peak_shift))),
                            median = median(peak_shift),
                            mean = mean(peak_shift), 
                            sd = sd(peak_shift))
    
    df_peak <- left_join(df_peak_LD, df_peak_shift, by="ind") %>%
      mutate(shift_diff = peak_shift - peak_LD)
    
    t.test(df_peak$shift_diff, mu = 0)
    
    # compare searching rates across different time points (used for plots)
    df_LD_stat <- df_LD_stat |> mutate(hour_after_light = as.factor(hour_after_light))
    r <- glmer(search ~ hour_after_light + sex + (1|colony/ind),
               family="binomial", data = df_LD_stat)
    Anova(r)
    performance::check_overdispersion(r)
    multicomparison <- glht(r,linfct=mcp(hour_after_light="Tukey"))
    summary(multicomparison)
    
    df_shift_stat <- df_shift_stat |> mutate(hour_after_light = as.factor(hour_after_light))
    r <- glmer(search ~ hour_after_light + sex + (1|colony/ind), family="binomial", data = df_shift_stat)
    Anova(r)
    performance::check_overdispersion(r)
    multicomparison <- glht(r,linfct=mcp(hour_after_light="Tukey"))
    summary(multicomparison)
    
    r <- glmer(search ~ time + sex + (1|colony/ind), family="binomial", data=df_DD)
    Anova(r)
    multicomparison <- glht(r,linfct=mcp(time="Tukey"))
    summary(multicomparison)
    
    # shift timing
    df_focus <- df %>%
      filter(hours %in% c(116, 120)) %>%
      mutate(period = ifelse(hours == 116, "pre", "post"))
    r <- glmer(search ~ period + (1|colony/ind), family="binomial", data=df_focus)
    performance::check_overdispersion(r)
    Anova(r)
    
=======
# data
d <- read.csv("data_raw/shift_search.csv", header = TRUE)

df_plot <- d %>%
  group_by(hours, sex) %>%
  summarise(searching_rate = mean(search, na.rm = TRUE), .groups = "drop")

ld_regions <- data.frame(
  xmin = c( seq( 2,  98, 24), 102, seq(126, 197, 24), 198),
  xmax = c( seq(14, 102, 24), 102, 114, seq(138, 198, 24), 302),
  treatment = c(rep("Normal", 5), rep("Shifted", 4), rep("Constant", 1))
)
ld_regions$treatment <- factor(ld_regions$treatment, 
                               levels = c("Normal", "Shifted", "Constant"))
label_data <- df_plot %>%
  group_by(sex) %>%
  filter(hours == max(hours)) %>%
  ungroup()

seg_h <- 1.05
tex_h <- 1.09
ggplot() +
  geom_rect(
    data = ld_regions,
    aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill  = treatment),
    alpha = 0.22, show.legend = FALSE
  ) +
  scale_fill_manual(values = c( "Normal"   = "grey20", "Shifted"  = "#1A3A5A",
                                "Constant" = "#4A2C40")) +
  geom_text_repel( data = label_data,
    aes(x = hours, y = searching_rate, label = sex, color = sex),
    direction     = "y",
    nudge_x       = 5,
    segment.size  = 0.3,
    size          = 3.5,
    show.legend   = FALSE
  ) +
  annotate("segment", x = 2,   xend = 97,  y = seg_h, yend = seg_h, linewidth = 0.4, color = "grey20") +
  annotate("segment", x = 98,   xend = 102,  y = seg_h, yend = seg_h, linewidth = 0.4, color = "grey50") +
  annotate("segment", x = 103, xend = 102+24*4-2, y = seg_h, yend = seg_h, linewidth = 0.4, color = "#1A3A5A") +
  annotate("segment", x = 200, xend = 302, y = seg_h, yend = seg_h, linewidth = 0.4, color = "#4A2C40") +
  annotate("text",    x = 49,  y = tex_h, label = "Normal LD",   size = 3, color = "grey40") +
  annotate("text",    x = 100,  y = tex_h, label = "Lag",   size = 3, color = "grey40") +
  annotate("text",    x = 150, y = tex_h, label = "Shifted",     size = 3, color = "grey40") +
  annotate("text",    x = 250, y = tex_h, label = "Constant dark", size = 3, color = "grey40") +
  scale_color_manual(values = c("M" = "#185FA5", "F" = "#D4537E")) +
  geom_line(data = df_plot, 
            aes(x = hours, y = searching_rate, color = sex), 
            linewidth = 1) +
  scale_x_continuous(breaks = seq(0, 300, 24)) +
  scale_y_continuous(breaks = seq(0, 1, 0.5), labels = c(0, 0.5, 1)) +
  scale_color_manual(values = c("M" = "#185FA5", "F" = "#D4537E")) +
  
  labs(
    x = "Spend Time (h)", 
    y = "Searching Rate",
    fill = "Dark Period Type:",
    color = "Sex:"
  ) +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    aspect.ratio = 1/2
  )


## analysis
d <- d %>% mutate(
  hour_after_light = case_when(
    period == "LD" ~ time - 6,
    period == "shift" ~ time - 10,
    period == "DD" ~ time - 10
  )) %>%
  mutate(hour_after_light = factor(hour_after_light)) 

df_LD <- d %>% filter(period == "LD") 
df_LD_sum <- df_LD %>% 
  group_by(ind, time) %>%
  summarise(search_rate = mean(search, na.rm = T), .groups = "drop") 

plot_separate <- function(df_plot, period = "regular"){
  p <- ggplot(df_plot, aes(x = as.factor(time), y = search_rate))
  if(period == "DD"){
    p <- p + annotate("rect", xmin = 0.5, xmax = 6.5,
                      ymin = 0, ymax = 0.5,
                      fill = "grey20", alpha = 0.3)
  } else{
    p <- p + annotate("rect",
                     xmin = 3.5, xmax = 6.5,   # factor positions for 20 and 0
                     ymin = -0, ymax = 0.5,
                     fill = "grey20", alpha = 0.3) +
      annotate("rect",
               xmin = 0.5, xmax = 0.5,   # wraps around: position 1 = "8" is still light
               ymin = -0, ymax = 0.5,
               fill = "grey20", alpha = 0.3)
>>>>>>> Stashed changes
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
    # remove small groups
    # 13_1      2
    #  7_1      18
    
    df <- df |>
      filter(case != "13_1", case != "7_1") |>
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
    ggsave("output/search_pattern_video_all.pdf", width = 16, height = 10)
    
    # old version of plot
    # created and figured manually 
    {
      roundUp <- function(x) ceiling(x/10)*10
      
      colony <- 12
      dcol <- df[df$colony==colony,]
      TotalMax <- tapply(dcol$total, dcol$rep, max)
      dRep <- unique(dcol$rep)
      par(mfrow=c(4,1), pin=c(8,1)/2)
      for(i in dRep){
        Range <- roundUp(TotalMax[i]+10)
        data <- dcol[dcol$rep==i,]
        hour <- data$time + (data$day-2)*24
        plot(0,  type="n", axes=F, ann=F, ylim=c(0,Range), xlim=c(4,142), xaxs="i")
        polygon(c(5,5,7,7),c(Range,0,0,Range), density=30, angle=45, col="grey")
        for(h in 1:5){
          unit <- (19+(h-1)*24)
          polygon(c(unit,unit,unit+12,unit+12),c(Range,0,0,Range), density=30, angle=45, col="grey")
        }
        polygon(c(139,139,141,141),c(Range,0,0,Range), density=30, angle=45, col="grey")
        par(new=T)
        plot(hour, data$total, type="o", pch=19, axes=F, xaxs="i",
             ylim=c(0,Range), xlim=c(4,142),
             ylab="Num of individuals", xlab="Time until light (hour)", main=paste("colony",colony,"rep",i))
        axis(1, at = seq(1,140,6), label=rep(c(18,0,6,12),6))
        if(TotalMax[i]<20){ axis(2, at = seq(0, Range, 10))} else {
          axis(2, at = seq(0, Range, 20))}
        box()
      }
    }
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
    # most case gets only 1 value, while 3 have 2 values (2 different swarming dates)
    # so, case will be removed from random factor
    
    dim(df_swarm)
    
    # basic stat
    df_swarm |> summarise(freq = names(which.max(table(time))),
                          median = median(time),
                          mean = mean(time), 
                          sd = sd(time))
    quantile(df_swarm$time, 0.8)
    
    # colony effect
    r <- lmer(time ~ 1 + (1|colony), data = df_swarm) 
    # singular fit in anyway (0 colony variation)
    qqnorm(resid(r)); qqline(resid(r))
    # remove colony effect from the below analysis
    
    # sex effect
    df_swarm_sex <- df_day |> filter(day_prop > swarming_threshold) |>
      pivot_longer(c(male, female), names_to = "sex", values_to = "count")|>
      group_by(day, case, colony, sex) |> 
      filter(count == max(count)) |> ungroup()
    r <- lmer(time ~ sex + (1|case), data = df_swarm_sex)
    Anova(r)
    ggplot(df_swarm_sex, aes(x=sex, y =time)) + geom_boxplot()
    qqnorm(resid(r)); qqline(resid(r))
    
    # total alate changes the time?
    r <- lm(time ~ total, data = df_swarm)
    Anova(r)
    qqnorm(resid(r)); qqline(resid(r))
    
    # group size vs synchronization
    # reread data not to remove the small groups
    df <- read.csv("data_raw/swarming.csv", header=T)
    
    df_stat <- df |> group_by(case) |>
      summarise(
        total_alate = sum(total),
        sync_alate = max(total),
        non_sync = sum(total) - max(total),
        sync = max(total/sum(total)),
        colony = first(colony)) 
    r <- glmer(cbind(sync_alate,non_sync) ~ total_alate  + (1|case),
               data =df_stat, family = "binomial")
    Anova(r)
    performance::check_overdispersion(r)
    # No overdispersion detected.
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
      scale_x_continuous(limits = c(-.5, 24.5), breaks = c(0,12,24)) +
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
    r <- lmer(peak_time ~ 1 + (1|colony), data = df_peak) 
    # singular fit in anyway (0 colony variation)
    qqnorm(resid(r)); qqline(resid(r))
    # remove colony effect from the below analysis
    
    # sex effect
    r <- lm(peak_time ~ sex , data = df_peak)
    Anova(r)
    qqnorm(resid(r)); qqline(resid(r))
    
    # total alate changes the time?
    r <- lm(peak_time ~ total_search, data = df_peak)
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
      phi        = summary(fit_full)$dispersion,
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
  
  df_comp |> filter(treatment == "LD") |>
    group_by(colony, sex, id, day) |>
    summarise(search_sec = sum(search_sec)) |>
    filter(search_sec > 0) |>
    ggplot(aes(x = search_sec/60)) +
    geom_histogram(binwidth = 10)
}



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
