# packages ----
{
  library(dplyr)
  library(tidyr)
  library(tidyverse)
  library(broom)
  
  library(svglite)
  library(viridis)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scico)
  
  library(car)
  library(lme4)
  library(multcomp)
  
  library(deSolve)
  library(pbapply)
}

# helper functions ----
ggsave_pdf_svg <- function(outdir = "output", file_name,
                           f_width = 3, f_height = 3,
                           plot = ggplot2::last_plot()) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(outdir, paste0(file_name, ".pdf")),
                 plot = plot, device = grDevices::cairo_pdf, family = "Arial",
                 width = f_width, height = f_height)
  ggplot2::ggsave(file.path(outdir, paste0(file_name, ".svg")),
                 plot = plot, device = svglite::svglite, fix_text_size = FALSE,
                 width = f_width, height = f_height, bg = "transparent")
}
