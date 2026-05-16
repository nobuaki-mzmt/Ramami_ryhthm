library(deSolve)
library(ggplot2)


# function of A
A_t_fun <- function(t, A0, P, k1 = 1, k2 = 1) {
  if (P > 0) {
    num <- A0 * k2 * P
    denom <- (0.5 * A0 * k1 + k2 * P) * exp(k2 * P * t) - 0.5 * A0 * k1
    return(num / denom)
  } else {
    return(2 * A0 / (2 + A0 * k1 * t))
  }
}

SED_ode <- function(t, state, params) {
  with(as.list(c(state, params)), {
    
    A_t <- A_t_fun(t, A0, P, k1, k2)
    
    dS <- -(k1 * A_t + k2 * P) * S
    dE <-  (k1 * A_t) * S
    dD <-  (k2 * P) * S
    
    list(c(dS, dE, dD))
  })
}

init <- c(S = 1, E = 0, D = 0)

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

library(pbapply)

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

library(scico)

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

