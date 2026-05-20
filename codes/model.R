# library ----

library(deSolve)
library(pbapply)
library(tidyverse)
library(ggplot2)
library(scico)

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
      dS <- -(k1 * A_t + k2 * P) * S
      dE <-  (k1 * A_t) * S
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
      parms = list(A0 = A0, P = P, k1 = k1, k2 = k2)
    )
    as.data.frame(out)
  }
  
  # obtain total performance
  calc_SE <- function(df, T_end, n = 2, Qsurvival) {
    S_T_end <- df[df$time == T_end,]$S
    E_T_ebd <- df[df$time == T_end,]$E
    
    S_eff <- S_T_end * Qsurvival
    
    SE <- E_T_ebd * (1 - S_eff^n) / (1 - S_eff)
    return(SE)
  }
  
  compare_T <- function(A0, P, n = 2, Qsurvival =1) {
    T_vals <- seq(0.5, 24, by = 0.5)
    df <- solve_SED(24, A0, P)
    SE_vals <- sapply(T_vals, function(T) {
      calc_SE(df, T, n = n, Qsurvival = Qsurvival)
    })
    data.frame(T_vals = T_vals, SE = SE_vals)
  }
  
  # computations
  {
    P_vals <- seq(0, 1, by = 0.01)
    Q_vals <- seq(0, 1, by = 0.01)
    
    res <- expand.grid(P = P_vals, Qsurvival = Q_vals)
    
    out <- pblapply(seq_len(nrow(res)), function(i) {
      
      df <- compare_T(
        A0 = 0.5,
        P = res$P[i],
        n = 6,
        Qsurvival = res$Qsurvival[i]
      )
      
      idx <- which.max(df$SE)
      
      c(
        best_T = df$T[idx],
        best_SE = df$SE[idx]
      )
    })
    
    out <- do.call(rbind, out)
    res$best_T  <- out[, "best_T"]
    res$best_SE <- out[, "best_SE"]
    
    save(res, file = "data_fmt/model_res.rda")
  }
  
  # plot
  {
    load("data_fmt/model_res.rda")
    
    ggplot(res, aes(x = P, y = Qsurvival)) +
      geom_raster(aes(fill = best_T)) +
      geom_contour(aes(z = best_T), breaks = 23.5,
        color = "white", linewidth = 1.5) +
      scale_fill_scico(palette = "batlow") +
      coord_cartesian(xlim=c(0, 1), ylim=c(0, 1))+
      scale_x_continuous(breaks = seq(0, 1, 0.5), labels = c("0", "0.5", "1"))+
      scale_y_continuous(breaks = seq(0, 1, 0.5), labels = c("0", "0.5", "1"))+
      theme_classic(base_size = 11) +
      labs(x = "P", y = "Q") +
      theme(aspect.ratio = 1)
    
    ggsave(filename = "output/model_results.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 4, height = 4)
  }
}

# evolutionary analysis ---- 

mutant_ode <- function(t, state, params) {
  with(as.list(c(state, params)), {
    A_t <- A_t_fun(t, A0, P, k1, k2)
    mate_rate <- ifelse(t <= TR, k1 * A_t, 0)
    pred_rate <- k2 * P
    
    dS <- -(mate_rate + pred_rate) * S
    dE <- mate_rate * S
    dD <- pred_rate * S
    
    list(c(dS, dE, dD))
  })
}

solve_mutant <- function(TI, TR, A0, P, k1 = 1, k2 = 1) {
  out <- ode(
    y = c(S = 1, E = 0, D = 0),
    times = seq(0, TI, by = 0.01),
    func = mutant_ode,
    parms = list(TR = TR, A0 = A0, P = P, k1 = k1, k2 = k2)
  )
  
  as.data.frame(out)
}

calc_SE <- function(df, TI, n = 2, Qsurvival = 1) {
  idx <- which.min(abs(df$time - TI))
  ST <- df$S[idx]
  ET <- df$E[idx]
  S_eff <- ST * Qsurvival
  return(ET * (1 - S_eff^n) / (1 - S_eff))
}

calc_fitness <- function(TI, TR, A0, P, n = 2, Qsurvival = 1) {
  calc_SE(
    df = solve_mutant(TI = TI, TR = TR, A0 = A0, P = P),
    TI = TI, n = n,
    Qsurvival = Qsurvival
  )
}

build_PIP <- function(A0 = 0.5, P = 0.25, n = 6, Qsurvival = 1) {
  
  T_vals <- seq(0.5, 24, by = 0.5)
  
  resident_fit <- pbsapply(
    T_vals,
    function(TR) {
      calc_fitness( TI = TR, TR = TR, A0 = A0, P = P, n = n, Qsurvival = Qsurvival )
    }
  )
  
  resident_df <- data.frame(TR = T_vals, resident_fit = resident_fit)
  
  grid <- expand.grid(TR = T_vals, TI = T_vals) |>
    left_join(resident_df, by = "TR")
  
  grid$mutant_fit <- pbmapply(
    function(TR, TI) {
      calc_fitness( TI = TI, TR = TR, A0 = A0, P = P, n = n, Qsurvival = Qsurvival )
    },
    grid$TR,
    grid$TI
  )
  
  grid$invasion <- grid$mutant_fit > grid$resident_fit
  
  grid$P <- P
  grid$Qsurvival <- Qsurvival
  
  grid
}

param_grid <- expand.grid(
  P = c(0.25, 0.5, 1),
  Qsurvival = c(0.25, 0.5, 1)
)

pip_list <- pblapply(
  seq_len(nrow(param_grid)),
  function(i) {
    
    cat(
      "\nRunning:",
      "P =", param_grid$P[i],
      "| Q =", param_grid$Qsurvival[i], "\n"
    )
    
    build_PIP(A0 = 0.5, P = param_grid$P[i], n = 6, Qsurvival = param_grid$Qsurvival[i]
    )
  }
)

pip_all <- bind_rows(pip_list)

ggplot(
  pip_all |> 
    mutate(
      P_lab = paste0("P = ", P),
      Q_lab = paste0("Q = ", Qsurvival)
    ),
  aes(TR, TI)
) +
  geom_raster(aes(fill = invasion)) +
  scale_fill_manual(values = c("black", "white")) +
  coord_equal() +
  scale_x_continuous(breaks = c(0, 12, 24)) +
  scale_y_continuous(breaks = c(0, 12, 24)) +
  facet_grid(Q_lab ~ P_lab) +
  theme_classic(base_size = 11) +
  labs(
    x = "Resident search duration",
    y = "Mutant search duration"
  ) +
  theme(
    aspect.ratio = 1,
    legend.position = "none"
  )

ggsave(
  "output/PIP_all.pdf",
  device = cairo_pdf,
  family = "Arial",
  width = 6, height = 6
)


ggsave(
  "output/PIP_all.svg",
  width = 6, height = 6
)
