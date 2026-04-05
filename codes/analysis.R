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
  
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  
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
    df <- d %>% mutate(
      hour_after_light = case_when(
        period == "LD" ~ time - 6,
        period == "shift" ~ time - 10,
        period == "DD" ~ time - 10
      )) %>%
      mutate(hour_after_light = case_when(
        hour_after_light < 0 ~ hour_after_light + 24,
        .default = hour_after_light))  %>%
      mutate(time = factor(time)) 
    
    df_LD <- df %>% filter(period == "LD") 
    df_LD_sum <- df_LD %>% 
      group_by(ind, hour_after_light) %>%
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
    
    
    df_shift <- df %>% filter(period == "shift") 
    df_shift_sum <- df_shift %>% 
      group_by(ind, hour_after_light) %>%
      summarise(search_rate = mean(search, na.rm = T), .groups = "drop") 
    p2 <- plot_separate(df_shift_sum)
    
    
    df_DD <- df %>% filter(period == "DD") 
    df_DD_sum <- df_DD %>% 
      group_by(ind, hour_after_light) %>%
      summarise(search_rate = mean(search, na.rm = T), .groups = "drop")
    p3 <- plot_separate(df_DD_sum, "DD")
    
    p <- p1+p2+p3
    
    ggsave(plot = p, filename = "output/phase_comparison.pdf", 
           device = cairo_pdf, family = "Arial", width = 6, height = 3)
    
    r <- glmer(search ~ time + sex + (1|ind), family="binomial", data=df_LD)
    Anova(r)
    multicomparison <- glht(r,linfct=mcp(time="Tukey"))
    summary(multicomparison)
    
    r <- glmer(search ~ time + sex + (1|ind), family="binomial", data=df_shift)
    Anova(r)
    multicomparison <- glht(r,linfct=mcp(time="Tukey"))
    summary(multicomparison)
    
    r <- glmer(search ~ time + sex + (1|ind), family="binomial", data=df_DD)
    Anova(r)
    multicomparison <- glht(r,linfct=mcp(time="Tukey"))
    summary(multicomparison)
    
    # shift timing
    x <- rbind( table(d[d$hours==116,]$search), table(d[d$hours==120,]$search) )
    chisq.test(x)
    # X-squared = 6.4079, df = 1, p-value = 0.01136
  }
}

# swarming ----
# data
df <- read.csv("data_raw/swarming.csv", header=T)

df <- df %>%
  dplyr::select(-date, -Ldtime) %>%
  group_by(case, colony, rep) %>%
  complete(day = 1:max(day), 
           time = 0:23, 
           fill = list(male = 0, female = 0, total = 0)) %>%
  ungroup() %>%
  mutate(lapsed_time = (day - 1) * 24 + time)

ld_regions <- data.frame(
  xmin = c( 19+(1:6-1)*24),
  xmax = c( 19+(1:6-1)*24)+12)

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

df_swarm <- df %>% group_by(case) %>%
  mutate(total_prop = total/sum(total)) %>%
  filter(total_prop > 0.3) %>%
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
       y = "Frequency of swarmming flight occurrence")


# group size vs synchronization
df_stat <- df %>% group_by(case) %>%
  summarise(
    total_alate = sum(total),
    sync_alate = max(total),
    non_sync = sum(total) - max(total),
    sync = max(total/sum(total)),
    colony = first(colony)) 


ggplot(aes(x = total_alate, y = sync)) +
  geom_point()

r <- glmer(cbind(sync_alate,non_sync) ~ total_alate + (1|colony/case), data =df_stat, family = "binomial")
Anova(r)


# with video analysis data ----
df <- read.csv("data_raw/video_search.csv", header = T)

df <- df %>% mutate(
  id = paste(id, treatment, sep = "_"),
  search_sec = pmin(search, 3600),
  search_prop = search / 3600) %>%
  dplyr::select(-search, -funcday, -set, -rep)

df_offset <- df %>% filter(day == 2, time == 7) %>% 
  dplyr::select(id, off_set = hour)

df <- df %>% left_join(df_offset, by = "id") %>%
  mutate(real_hour = hour - off_set) %>%
  dplyr::select(-hour, -off_set)

ld_regions <- data.frame(
  xmin = seq(-12, 120, 24),
  xmax = seq(0, 120, 24))

df_LD = df%>%filter(treatment == "LD")
df_DD = df%>%filter(treatment == "DD")

ggplot(df_LD) +
  geom_rect( data = ld_regions,
             aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Inf),
             alpha = 0.22, show.legend = FALSE, fill = "grey20")+
  geom_line(aes(x = real_hour, y = search_prop)) +
  facet_wrap(~id)

library(spectr)


df_sum <- df %>% filter(real_hour >= 0) %>%
  group_by(id) %>%
  summarise(total_time = n() * 3600,
            search_time = sum(search_sec),
            search_prop = search_time/total_time,
            colony = first(colony),
            sex = first(sex),
            treatment = first(treatment),
            lsp = list(lomb::lsp(search_sec, times = real_hour)))

ggplot(df_sum, aes(x = treatment, y = search_prop, color = sex)) +
  geom_point()

df %>% filter(real_hour >= 0) |>
  mutate(time_after_light = case_when(
    time < 7 ~ time + 24 - 7,
    .default = time - 7
  )) |>
  group_by(id, time_after_light) %>%
  summarise(search = mean(search_sec)/3600,
            treat = first(treatment)) %>%
  ggplot(aes(x = time_after_light, y = search))+
  stat_summary(
    fun = mean,
    fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),  # -SE
    fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),  # +SE
    geom = "pointrange",
    size = 0.5,
    linewidth = 0.7)  +
  facet_wrap(~treat)

id_list <- unique(df_anal$id)

i = 16
{
  df_temp <- df_anal %>% filter(id == id_list[i])
  print(id_list[i])
  y = df_temp$search_prop
  x = df_temp$real_hour
  plot(x,y,type="l")
  
  sd(y, na.rm = TRUE)
  
  res <- lomb::lsp(y, from = 10, to = 40,
                   ofac = 10, plot = T, type = "period")
}        


tibble(
  peak_period   = res$peak.at[1],   # period (h) at max power
  peak_power    = res$peak,          # normalized power at peak
  p_value       = res$p.value,       # analytic p-value
  sig_level     = res$sig.level,     # power threshold at p < 0.05
  rhythmic      = res$peak > res$sig.level,  # significant rhythm?
  scanned_from  = 10,
  scanned_to    = 40
)


install.packages("betareg")
library(betareg)



# two_part_cosinor_v2.R
# Input:  df, one individual (columns: real_hour, search_prop)
# Output: tibble with timing + intensity rhythmicity tests
# Note:   Part 1 uses fractional logit (handles 0/1 jointly)
#         Part 2 uses beta regression on active hours only (conditional intensity)
#         Both include additive linear trend for day-level drift

library(betareg)
library(lmtest)
library(tidyverse)

two_part_cosinor_v2 <- function(df, period = 24) {
  d <- df |>
    arrange(real_hour) |>
    mutate(
      cos24  = cos(2 * pi * real_hour / period),
      sin24  = sin(2 * pi * real_hour / period),
      active = as.integer(search_prop > 0),
      # Nudge exact 1s for betareg; zeros handled by Part 1
      y_adj  = case_when(
        search_prop == 0 ~ NA_real_,
        search_prop >= 1 ~ 1 - 1e-4,
        TRUE             ~ search_prop
      )
    )
  
  # ── Part 1: P(active) across all hours ──────────────────────────────────────
  # Fractional logit: handles 0/1 boundary, additive trend + rhythm
  # real_hour captures multi-day linear drift (e.g., habituation)
  
  fit_full <- glm(active ~ real_hour + cos24 + sin24,
                  data = d, family = quasibinomial(link = "logit"))
  fit_trend <- glm(active ~ real_hour,
                   data = d, family = quasibinomial(link = "logit"))
  fit_null  <- glm(active ~ 1,
                   data = d, family = quasibinomial(link = "logit"))
  
  # LRT rhythm (controlling for trend)
  lrt_rhythm <- anova(fit_trend, fit_full, test = "F")  # F-test for quasibinomial
  # LRT trend (controlling for rhythm) — optional diagnostic
  lrt_trend  <- anova(fit_null, fit_trend, test = "F")
  
  b_cos <- coef(fit_full)["cos24"]
  b_sin <- coef(fit_full)["sin24"]
  
  # ── Part 2: intensity on active hours only ───────────────────────────────────
  # Conditional: given active, does intensity vary rhythmically?
  
  d_active <- filter(d, active == 1)
  
  if (nrow(d_active) >= 10) {
    fit_bet_full  <- betareg(y_adj ~ real_hour + cos24 + sin24, data = d_active)
    fit_bet_trend <- betareg(y_adj ~ real_hour,                 data = d_active)
    lrt_bet       <- lrtest(fit_bet_trend, fit_bet_full)
    p_intensity   <- lrt_bet$`Pr(>Chisq)`[2]
    
    b_cos_int <- coef(fit_bet_full)["cos24"]
    b_sin_int <- coef(fit_bet_full)["sin24"]
    phase_int <- atan2(b_sin_int, b_cos_int) * period / (2 * pi)
    amp_int   <- sqrt(b_cos_int^2 + b_sin_int^2)
  } else {
    p_intensity <- NA_real_
    phase_int   <- NA_real_
    amp_int     <- NA_real_
  }
  
  tibble(
    # Timing
    p_timing          = lrt_rhythm[2, "Pr(>F)"],
    rhythmic_timing   = p_timing < 0.05,
    phase_timing      = atan2(b_sin, b_cos) * period / (2 * pi),
    amp_timing        = sqrt(b_cos^2 + b_sin^2),
    p_trend           = lrt_trend[2, "Pr(>F)"],   # was trend significant?
    # Intensity
    p_intensity       = p_intensity,
    rhythmic_intensity = p_intensity < 0.05,
    phase_intensity   = phase_int,
    amp_intensity     = amp_int,
    # Sample info
    n_total           = nrow(d),
    n_active          = nrow(d_active),
    pct_active        = nrow(d_active) / nrow(d)
  )
}

# ── Apply across individuals ─────────────────────────────────────────────────

results_v2 <- df_anal |>
  group_by(id, colony, sex, treatment) |>
  nest() |>
  mutate(res = map(data, function(d) {
    tryCatch(two_part_cosinor_v2(d),
             error = function(e) tibble(error = conditionMessage(e)))
  })) |>
  unnest(res)

View(twopart_results)


