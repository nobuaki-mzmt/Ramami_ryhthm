# model.R
# mathematical model

source("codes/source.R")

dir.create("data_fmt", recursive = TRUE, showWarnings = FALSE)

# Fig 5
figure_parameters <- list(
  A0 = 0.5, k1 = 1, k2 = 1, n = 6,
  Fig5A = list(P = 0.25, Qsurvival = 1, search_duration = 3),
  Fig5C = list(P = 0.5, Qsurvival = 0.5)
)

# Analysis ----
{
  # function of A (alate density)
  A_t_fun <- function(t, A0, P, k1 = 1, k2 = 1) {
    if (P > 0) {
      num <- A0 * k2 * P
      denom <- (0.5 * A0 * k1 + k2 * P) * exp(k2 * P * t) - 0.5 * A0 * k1
      return(num / denom)
    } else {
      return(2 * A0 / (2 + A0 * k1 * t))
    }
  }
  
  # Search / Encounter / Death
  init <- c(S = 1, E = 0, D = 0)
  SED_ode <- function(t, state, params) {
    with(as.list(c(state, params)), {
      A_t <- A_t_fun(t, A0, P, k1, k2)
      mate_rate <- 0.5 * k1 * A_t
      dS <- -(mate_rate + k2 * P) * S
      dE <- mate_rate * S
      dD <-  (k2 * P) * S
      list(c(dS, dE, dD))
    })
  }
  solve_SED <- function(T, A0, P, k1 = 1, k2 = 1) {
    times <- seq(0, T, by = 0.01)
    out <- ode(
      y = init,
      times = times,
      func = SED_ode,
      rtol = 1e-12, atol = 1e-14,
      parms = list(A0 = A0, P = P, k1 = k1, k2 = k2)
    )
    as.data.frame(out)
  }
  
  # obtain total performance
  calc_SE <- function(S, E, n, Qsurvival) {
    S_eff <- S * Qsurvival
    E * (1 - S_eff^n) / (1 - S_eff)
  }

  compare_T <- function(A0, P, n = 2, Qsurvival = 1, k1 = 1, k2 = 1) {
    T_vals <- seq(0.5, 24, by = 0.5)
    df_path <- solve_SED(24, A0, P, k1, k2)
    idx <- round(T_vals * 100) + 1L
    data.frame(T_vals, SE = calc_SE(df_path$S[idx], df_path$E[idx], n, Qsurvival))
  }

  # Check the optimum for the parameter combination used in Fig. 5C.
  example_performance <- compare_T(
    A0 = figure_parameters$A0, P = figure_parameters$Fig5C$P,
    n = figure_parameters$n, Qsurvival = figure_parameters$Fig5C$Qsurvival,
    k1 = figure_parameters$k1, k2 = figure_parameters$k2)
  example_optimum <- example_performance$T_vals[which.max(example_performance$SE)]
  cat(sprintf("Fig. 5C example: A0 = %.1f, P = %.2f, Q = %.2f, n = %d; optimal T = %.1f h.\n",
              figure_parameters$A0, figure_parameters$Fig5C$P,
              figure_parameters$Fig5C$Qsurvival, figure_parameters$n, example_optimum))
  cat(sprintf("Fig. 5A illustrative search duration: T = %.1f h (not an optimum claim).\n",
              figure_parameters$Fig5A$search_duration))
  
  # computations
  {
    P_vals <- seq(0, 1, by = 0.01)
    Q_vals <- seq(0, 1, by = 0.01)
    
    res <- expand.grid(P = P_vals, Qsurvival = Q_vals)
    
    out <- pblapply(P_vals, function(P) {
      df_path <- solve_SED(24, figure_parameters$A0, P, figure_parameters$k1, figure_parameters$k2)
      df_path <- df_path[seq(51, nrow(df_path), by = 50), ]
      scores <- vapply(Q_vals, function(Q) calc_SE(df_path$S, df_path$E, figure_parameters$n, Q), numeric(nrow(df_path)))
      idx <- apply(scores, 2, which.max)
      idx[Q_vals == 0] <- nrow(df_path)
      data.frame(P, Qsurvival = Q_vals, best_T = df_path$time[idx], best_SE = scores[cbind(idx, seq_along(Q_vals))])
    })
    res <- bind_rows(out) |> arrange(Qsurvival, P)

    save(res, figure_parameters, file = "data_fmt/model_res.rda")
  }
  
  # plot
  {
    load("data_fmt/model_res.rda")
    
    ggplot(res, aes(x = P, y = Qsurvival)) +
      geom_raster(aes(fill = best_T)) +
      geom_contour(aes(z = best_T), breaks = 23.5,
        color = "white", linewidth = 1.5) +
      scale_fill_scico(palette = "batlow", name = "Optimal T (h)", breaks = c(0.5, 6, 12, 18, 24)) +
      coord_cartesian(xlim=c(0, 1), ylim=c(0, 1))+
      scale_x_continuous(breaks = seq(0, 1, 0.5), labels = c("0", "0.5", "1"))+
      scale_y_continuous(breaks = seq(0, 1, 0.5), labels = c("0", "0.5", "1"))+
      theme_classic(base_size = 11) +
      labs(x = "Predator density (P)", y = "Shelter survival probability (Q)") +
      theme(aspect.ratio = 1)
    
    ggsave_pdf_svg(file_name = "Fig5B_optimal_search_duration", f_width = 4, f_height = 4)
  }
}

# evolutionary analysis ----
{
  build_PIP <- function(A0 = 0.5, P = 0.25, n = 6, Qsurvival = 1, k1 = 1, k2 = 1) {
    T_vals <- seq(0.5, 24, by = 0.5)
    df_path <- solve_SED(24, A0, P, k1, k2)
    df_grid <- expand.grid(TR = T_vals, TI = T_vals)
    idx_R <- round(df_grid$TR * 100) + 1L
    idx_I <- round(pmin(df_grid$TR, df_grid$TI) * 100) + 1L
    S_I <- df_path$S[idx_I] * exp(-k2 * P * pmax(df_grid$TI - df_grid$TR, 0))
    df_grid$resident_fit <- calc_SE(df_path$S[idx_R], df_path$E[idx_R], n, Qsurvival)
    df_grid$mutant_fit <- calc_SE(S_I, df_path$E[idx_I], n, Qsurvival)
    df_grid$invasion <- df_grid$mutant_fit > df_grid$resident_fit
    df_grid$P <- P
    df_grid$Qsurvival <- Qsurvival
    df_grid
  }

  param_grid <- expand.grid(P = c(0.25, 0.5, 1), Qsurvival = c(0.25, 0.5, 1))
  
  pip_list <- pblapply(
    seq_len(nrow(param_grid)),
    function(i) {
      
      cat("\nRunning:", "P =", param_grid$P[i], "| Q =", param_grid$Qsurvival[i], "\n")
      
      build_PIP(A0 = figure_parameters$A0, P = param_grid$P[i],
                n = figure_parameters$n, Qsurvival = param_grid$Qsurvival[i],
                k1 = figure_parameters$k1, k2 = figure_parameters$k2
      )
    }
  )
  
  pip_all <- bind_rows(pip_list)
  
  ggplot(pip_all |> 
           mutate(P_lab = paste0("P = ", P),
                  Q_lab = paste0("Q = ", Qsurvival)), 
         aes(TR, TI)) +
    geom_raster(aes(fill = invasion)) +
    scale_fill_manual(values = c("black", "white")) +
    coord_equal() +
    scale_x_continuous(breaks = c(0, 12, 24)) +
    scale_y_continuous(breaks = c(0, 12, 24)) +
    facet_grid(Q_lab ~ P_lab) +
    theme_classic(base_size = 11) +
    labs(x = "Resident search duration", y = "Mutant search duration") +
    theme(
      aspect.ratio = 1,
      legend.position = "none"
    )
  
  ggsave_pdf_svg(file_name = "FigS5_invasion_grid", f_width = 6, f_height = 6)
}

{
  df_example <- pip_all |> filter(P == figure_parameters$Fig5C$P, Qsurvival == figure_parameters$Fig5C$Qsurvival)
  p_pip <- ggplot(df_example, aes(TR, TI, fill = invasion)) +
    geom_raster() +
    annotate("text", x = 7, y = 17, label = "-", colour = "white", size = 8) +
    annotate("text", x = 17, y = 7, label = "+", size = 7) +
    scale_fill_manual(values = c("black", "white")) +
    coord_equal(expand = FALSE) +
    scale_x_continuous(breaks = c(0.5, 12, 24)) +
    scale_y_continuous(breaks = c(0.5, 12, 24)) +
    labs(x = "Resident search duration (h)", y = "Mutant search duration (h)") +
    theme_classic(base_size = 11) +
    theme(legend.position = "none")
  ggsave_pdf_svg(file_name = "Fig5C_invasion", f_width = 4, f_height = 4, plot = p_pip)

  df_curves <- bind_rows(lapply(c(figure_parameters$Fig5A$search_duration, 24), function(T) {
    P <- figure_parameters$Fig5A$P
    Q <- figure_parameters$Fig5A$Qsurvival
    df_path <- solve_SED(24, figure_parameters$A0, P, figure_parameters$k1, figure_parameters$k2)
    idx <- pmin(seq_len(nrow(df_path)), round(T * 100) + 1L)
    S <- df_path$S[idx]
    E <- df_path$E[idx]
    carry <- Q * last(S)
    df_day <- data.frame(time = df_path$time, S, E, duration = factor(T, levels = c(figure_parameters$Fig5A$search_duration, 24)))
    bind_rows(df_day, mutate(df_day, time = time + 24, S = carry * S, E = last(E) + carry * E))
  }))
  df_density <- data.frame(time = rep(seq(0, 24, by = 0.01), 2), day = rep(0:1, each = 2401)) |>
    mutate(A = A_t_fun(time, figure_parameters$A0, figure_parameters$Fig5A$P, figure_parameters$k1, figure_parameters$k2), time = time + 24 * day)
  p_density <- ggplot(df_density, aes(time, A, group = day)) + geom_line() + labs(x = NULL, y = "Density A(t)")
  p_search <- ggplot(df_curves, aes(time, S, colour = duration)) + geom_line() + labs(x = NULL, y = "Unpaired and alive S(t)", colour = "Search duration (h)")
  p_encounter <- ggplot(df_curves, aes(time, E, colour = duration)) + geom_line() + labs(x = "Time (h)", y = "Paired E(t)", colour = "Search duration (h)")
  p_curves <- (p_density / p_search / p_encounter) + plot_layout(guides = "collect") &
    scale_x_continuous(breaks = seq(0, 48, 6)) &
    scale_colour_manual(values = c("#164B75", "#BB5086")) &
    theme_classic(base_size = 11) & theme(legend.position = "bottom")
  ggsave_pdf_svg(file_name = "Fig5A_dynamics", f_width = 5, f_height = 6, plot = p_curves)
}
