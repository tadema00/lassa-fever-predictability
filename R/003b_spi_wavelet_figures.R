# ============================================================================
# R/003b_spi_wavelet_figures.R
# Wavelet coherence and annual-band phase plots (strictly pre-2024 training)
# ============================================================================

if (file.exists("R/000_setup.R")) {
  source("R/000_setup.R")
} else if (file.exists("000_setup.R")) {
  source("000_setup.R")
} else {
  source(here::here("R", "000_setup.R"))
}

prepped <- readRDS(file.path(OUT_DIR, "prepared_data.rds"))

weekly <- prepped$weekly_spi %>%
  dplyr::transmute(
    State           = state,
    Year            = as.integer(epi_year),
    Epi_Week        = as.integer(epi_week),
    week_start_date = as.Date(week_start_date),
    Cases           = as.numeric(cases),
    SPI_4           = as.numeric(SPI4w_SPI)
  ) %>%
  dplyr::group_by(State) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::mutate(week_idx = dplyr::row_number()) %>%
  dplyr::ungroup() %>%
  dplyr::filter(Year < 2024)

ANNUAL_BAND      <- c(48, 56)
PERIOD_TICKS     <- c(2, 4, 8, 16, 32, 52, 104)
SPI_SCALE        <- 4
clim_col         <- paste0("SPI_", SPI_SCALE)
N_SURROGATES     <- 1000
COHERENCE_THRESH <- 0.50

MAX_CCF_LAG <- 40
MAX_AIC_LAG <- 40
MIN_LAG_OBS <- 30
.source_local <- function(f) {
  if (file.exists(file.path("R", f))) source(file.path("R", f))
  else if (file.exists(f)) source(f)
  else source(here::here("R", f))
}
.source_local("003_lag_helpers.R")

wtc_for_state <- function(state) {
  df_state <- weekly %>%
    dplyr::filter(State == state) %>%
    dplyr::arrange(week_start_date)
  
  st_seed <- SEED_RESAMPLING + match(state, FOCAL_STATES)
  wtc_obj <- run_wtc(df_state$week_idx, df_state[[clim_col]], df_state$Cases,
                     nrands = N_SURROGATES, seed = st_seed)
  wtc_obj$state_name <- state
  wtc_obj
}

extract_annual_phase <- function(wtc_obj, band = ANNUAL_BAND) {
  band_idx <- which(
    wtc_obj$period >= band[1] &
      wtc_obj$period <= band[2]
  )
  
  if (length(band_idx) == 0) {
    band_idx <- which.min(abs(wtc_obj$period - 52))
  }
  
  period <- wtc_obj$period[band_idx]
  
  valid <- outer(
    period,
    wtc_obj$coi,
    FUN = function(p, c) p <= c
  )
  
  phase_sub <- wtc_obj$phase[band_idx, , drop = FALSE]
  rsq_sub   <- wtc_obj$rsq[band_idx, , drop = FALSE]
  
  phase_by_time <- vapply(seq_len(ncol(phase_sub)), function(j) {
    w  <- rsq_sub[, j]
    ph <- phase_sub[, j]
    ok <- valid[, j] & is.finite(w) & is.finite(ph) & w > 0
    
    if (!any(ok)) return(NA_real_)
    
    atan2(
      sum(w[ok] * sin(ph[ok])),
      sum(w[ok] * cos(ph[ok]))
    )
  }, numeric(1))
  
  coherence_by_time <- vapply(seq_len(ncol(rsq_sub)), function(j) {
    ok <- valid[, j] & is.finite(rsq_sub[, j])
    if (!any(ok)) return(NA_real_)
    mean(rsq_sub[ok, j])
  }, numeric(1))
  
  data.frame(
    week_idx        = wtc_obj$t,
    State           = wtc_obj$state_name,
    phase_rad       = phase_by_time,
    phase_deg       = phase_by_time * 180 / pi,
    lead_time_weeks = phase_by_time / (2 * pi) * 52,
    coherence_rsq   = coherence_by_time
  )
}

add_period_axis <- function() {
  axis(2, at = log2(PERIOD_TICKS), labels = PERIOD_TICKS, las = 1)
}

plot_cluster_coherence_panel <- function(states, panel_letters, filename, band = ANNUAL_BAND) {
  tiff(file.path(FIG_DIR, filename), width = 12, height = 9, units = "in",
       res = 600, compression = "lzw")
  on.exit(dev.off(), add = TRUE)
  
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE))
  par(mar = c(4, 4, 2.5, 1))
  
  wtc_list <- lapply(states, wtc_for_state)
  
  for (i in seq_along(states)) {
    wtc_obj <- wtc_list[[i]]
    plot(wtc_obj,
         plot.phase = TRUE,
         plot.coi   = TRUE, lwd.coi = 2, col.coi = "black",
         lwd.sig    = 2,
         plot.cb    = FALSE,
         yaxt       = "n",
         main       = sprintf("(%s) %s Wavelet Coherence (SPI-4 vs. Cases)", panel_letters[i], states[i]),
         xlab       = "Training Week Index (2018-2023)", ylab = "Period (weeks)")
    
    add_period_axis()
    abline(h = log2(band), lty = 2, col = "red", lwd = 2)
  }
  wtc_list
}

plot_cluster_phase_panel <- function(wtc_list, filename, band = ANNUAL_BAND) {
  phase_dfs   <- lapply(wtc_list, extract_annual_phase, band = band)
  combined_df <- dplyr::bind_rows(phase_dfs)
  
  high_lbl <- sprintf("High Coherence (R² ≥ %.1f)", COHERENCE_THRESH)
  low_lbl  <- sprintf("Low Coherence (R² < %.1f)", COHERENCE_THRESH)
  
  combined_df <- combined_df %>%
    dplyr::group_by(State) %>%
    dplyr::mutate(
      diff_prev       = c(0, abs(diff(lead_time_weeks))),
      jump            = is.na(diff_prev) | diff_prev > 20,
      lead_time_clean = dplyr::if_else(jump, NA_real_, lead_time_weeks),
      sig_label       = dplyr::if_else(!is.na(coherence_rsq) & coherence_rsq >= COHERENCE_THRESH, high_lbl, low_lbl)
    ) %>%
    dplyr::ungroup()
  
  p1 <- ggplot2::ggplot(combined_df, ggplot2::aes(x = week_idx, color = State, group = State)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.6) +
    ggplot2::geom_line(ggplot2::aes(y = lead_time_clean), alpha = 0.85, linewidth = 0.9, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(y = lead_time_weeks, shape = sig_label, alpha = coherence_rsq),
                        size = 1.5, na.rm = TRUE) +
    ggplot2::scale_shape_manual(values = setNames(c(16, 1), c(high_lbl, low_lbl))) +
    ggplot2::scale_alpha_continuous(range = c(0.2, 0.95), guide = "none") +
    ggplot2::scale_y_continuous(breaks = seq(-24, 24, 6)) +
    ggplot2::coord_cartesian(ylim = c(-27, 27)) +
    ggplot2::labs(x = "Training Week Index (2018-2023)",
                  y = "Signed Phase Lead (+) / Lag (-) [Weeks]",
                  shape = "Coherence Level", color = "State") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
  
  density_df <- combined_df %>%
    dplyr::filter(!is.na(coherence_rsq), coherence_rsq >= COHERENCE_THRESH, !is.na(phase_deg)) %>%
    dplyr::group_by(State) %>%
    dplyr::filter(dplyr::n() >= 2) %>%
    dplyr::ungroup()
  
  if (nrow(density_df) > 0) {
    p2 <- ggplot2::ggplot(density_df, ggplot2::aes(x = phase_deg, fill = State)) +
      ggplot2::geom_density(alpha = 0.45) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.6) +
      ggplot2::scale_x_continuous(limits = c(-180, 180), breaks = seq(-180, 180, 45)) +
      ggplot2::labs(x = "Phase Angle (Degrees)", y = "Density", fill = "State") +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::theme(legend.position = "bottom")
  } else {
    p2 <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0.5,
                        label = sprintf("No time points outside COI with R² ≥ %.2f in annual band", COHERENCE_THRESH)) +
      ggplot2::xlim(-180, 180) + ggplot2::ylim(0, 1) +
      ggplot2::labs(x = "Phase Angle (Degrees)", y = "Density") +
      ggplot2::theme_bw(base_size = 12)
  }
  
  combined_plot <- gridExtra::grid.arrange(p1, p2, ncol = 1, heights = c(1.2, 1))
  
  ggplot2::ggsave(file.path(FIG_DIR, filename), plot = combined_plot,
                  width = 11, height = 8, dpi = 600, compression = "lzw")
}

cat("Generating Southern Forest Cluster Wavelet Coherence & Phase (2018-2023)...\n")
wtc_south <- plot_cluster_coherence_panel(
  c("Ondo", "Ebonyi", "Edo"), c("A", "B", "C"),
  "fig3_spi_wavelet_coherence_southern.tiff"
)
plot_cluster_phase_panel(wtc_south, "fig5_spi_wavelet_phase_southern.tiff")

cat("Generating Northern Savannah Cluster Wavelet Coherence & Phase (2018-2023)...\n")
wtc_north <- plot_cluster_coherence_panel(
  c("Bauchi", "Taraba", "Plateau"), c("A", "B", "C"),
  "fig4_spi_wavelet_coherence_northern.tiff"
)
plot_cluster_phase_panel(wtc_north, "fig6_spi_wavelet_phase_northern.tiff")
cat("SPI wavelet coherence and phase figures complete.\n")
