# ============================================================================
# R/003_lag_helpers.R
# Shared estimators for 003a (lag triangulation) and 003d (SPI scale comparison).
# Callers must define before sourcing: ANNUAL_BAND, MAX_CCF_LAG, MAX_AIC_LAG, MIN_LAG_OBS.
# ============================================================================

CYCLE_WEEKS <- 52

make_fourier <- function(epi_week) {
  angle <- 2 * pi * epi_week / CYCLE_WEEKS
  tibble::tibble(
    sin1 = sin(angle), cos1 = cos(angle),
    sin2 = sin(2 * angle), cos2 = cos(2 * angle)
  )
}

run_wtc <- function(week_idx, clim_var, cases, nrands, seed = SEED_RESAMPLING) {
  x <- cbind(week_idx, clim_var)
  y <- cbind(week_idx, scale(log1p(cases))[, 1])
  
  set.seed(seed)
  tryCatch(
    biwavelet::wtc(x, y, nrands = nrands, quiet = TRUE),
    error = function(e) {
      warning("biwavelet::wtc failed with nrands=", nrands, "; falling back to nrands=0 (no MC significance).")
      set.seed(seed)
      tryCatch(biwavelet::wtc(x, y, nrands = 0, quiet = TRUE), error = function(e2) NULL)
    }
  )
}

summarize_band <- function(wtc_res) {
  period     <- wtc_res$period
  band_idx   <- which(period >= ANNUAL_BAND[1] & period <= ANNUAL_BAND[2])
  valid_mask <- outer(period, wtc_res$coi, FUN = function(p, c) p <= c)
  
  band_rsq   <- wtc_res$rsq[band_idx, , drop = FALSE]
  band_phase <- wtc_res$phase[band_idx, , drop = FALSE]
  valid      <- valid_mask[band_idx, , drop = FALSE]
  
  valid_values <- band_rsq[valid]
  valid_values <- valid_values[is.finite(valid_values)]
  
  mean_rsq <- if (length(valid_values) > 0) {
    mean(valid_values)
  } else {
    NA_real_
  }
  
  # Coherence-weighted circular mean phase
  w  <- band_rsq[valid]
  ph <- band_phase[valid]
  ok <- is.finite(w) & is.finite(ph) & w > 0
  
  mean_phase <- if (any(ok)) {
    atan2(
      sum(w[ok] * sin(ph[ok])),
      sum(w[ok] * cos(ph[ok]))
    )
  } else {
    NA_real_
  }
  
  lag_weeks <- if (is.finite(mean_phase)) {
    as.integer(round((mean_phase / (2 * pi)) * CYCLE_WEEKS))
  } else {
    NA_integer_
  }
  
  lag_wrapped_pos <- if (is.na(lag_weeks)) {
    NA_integer_
  } else if (lag_weeks < 0L) {
    lag_weeks + CYCLE_WEEKS
  } else {
    lag_weeks
  }
  
  near_antiphase <- if (is.na(lag_weeks)) {
    NA
  } else {
    abs(lag_weeks) >= (CYCLE_WEEKS / 2 - 3)
  }
  
  list(
    mean_rsq        = mean_rsq,
    lag_weeks       = lag_weeks,
    lag_wrapped_pos = lag_wrapped_pos,
    near_antiphase  = near_antiphase,
    valid           = valid,
    band_idx        = band_idx
  )
}

prop_sig_annual_band <- function(wtc_res, band_summary) {
  if (!any(band_summary$valid)) return(NA_real_)
  signif_band <- wtc_res$signif[band_summary$band_idx, , drop = FALSE]
  band_rsq    <- wtc_res$rsq[band_summary$band_idx, , drop = FALSE]
  mean((band_rsq[band_summary$valid] / signif_band[band_summary$valid]) >= 1, na.rm = TRUE)
}

# ---- LEGACY CCF (Fourier-deseasonalised only; NOT pre-whitened; max positive r) ----------
ccf_lag_deseason <- function(spi_vec, cases_vec, epi_week, max_lag = MAX_CCF_LAG) {
  f_mat <- make_fourier(epi_week)
  res_y <- resid(lm(log1p(cases_vec) ~ sin1 + cos1 + sin2 + cos2, data = f_mat))
  res_x <- resid(lm(spi_vec ~ sin1 + cos1 + sin2 + cos2, data = f_mat))
  cc    <- ccf(res_x, res_y, lag.max = max_lag, plot = FALSE)
  lead_lags <- -cc$lag[, 1, 1]
  vals      <- cc$acf[, 1, 1]
  nonneg    <- lead_lags >= 0
  lead_lags[nonneg][which.max(vals[nonneg])]
}

# ---- PRE-WHITENED CCF ---------------------------------------------------------------------
ccf_lag_prewhitened <- function(spi_vec, cases_vec, epi_week, max_lag = MAX_CCF_LAG, ar_max = 12) {
  f_mat <- make_fourier(epi_week)
  res_y <- as.numeric(resid(lm(log1p(cases_vec) ~ sin1 + cos1 + sin2 + cos2, data = f_mat)))
  res_x <- as.numeric(resid(lm(spi_vec ~ sin1 + cos1 + sin2 + cos2, data = f_mat)))
  
  ar_fit <- ar(res_x, aic = TRUE, order.max = ar_max, method = "yule-walker")
  phi    <- ar_fit$ar
  filt   <- function(z) {
    if (length(phi) == 0) return(z)
    as.numeric(stats::filter(z, c(1, -phi), method = "convolution", sides = 1))
  }
  wx <- filt(res_x); wy <- filt(res_y)
  ok <- is.finite(wx) & is.finite(wy)
  wx <- wx[ok]; wy <- wy[ok]
  
  cc        <- ccf(wx, wy, lag.max = max_lag, plot = FALSE)
  lead_lags <- -cc$lag[, 1, 1]
  vals      <- cc$acf[, 1, 1]
  nonneg    <- lead_lags >= 0
  ll <- lead_lags[nonneg]; vv <- vals[nonneg]
  best <- which.max(abs(vv))
  ci   <- 1.96 / sqrt(length(wx))
  
  list(
    lag         = ll[best],
    r           = vv[best],
    ci          = ci,
    significant = abs(vv[best]) > ci,
    ar_order    = length(phi),
    n           = length(wx)
  )
}

ccf_lag_raw <- function(spi_vec, cases_vec, max_lag = MAX_CCF_LAG) {
  cc        <- ccf(spi_vec, cases_vec, lag.max = max_lag, plot = FALSE)
  lead_lags <- -cc$lag[, 1, 1]
  vals      <- cc$acf[, 1, 1]
  nonneg    <- lead_lags >= 0
  lead_lags[nonneg][which.max(vals[nonneg])]
}

# ---- AIC lag on a COMMON estimation sample ------------------------------------------------
aic_lag_seasonal <- function(spi_vec, cases_vec, epi_week, max_lag = MAX_AIC_LAG,
                             family = c("nb", "poisson")) {
  family <- match.arg(family)
  f_mat  <- make_fourier(epi_week)
  n      <- length(cases_vec)
  idx    <- seq.int(max_lag + 1L, n)
  if (length(idx) < MIN_LAG_OBS) {
    return(list(
      best_lag = NA_integer_, best_aic = NA_real_, boundary_hit = NA,
      n_common = length(idx), aic_by_lag = rep(NA_real_, max_lag + 1L)
    ))
  }
  base <- tibble::tibble(y = round(cases_vec[idx])) %>% dplyr::bind_cols(f_mat[idx, ])
  
  aics <- vapply(0:max_lag, function(l) {
    d <- base
    d$x <- dplyr::lag(spi_vec, l)[idx]
    fit <- tryCatch(
      {
        if (family == "nb") {
          suppressWarnings(MASS::glm.nb(y ~ x + sin1 + cos1 + sin2 + cos2, data = d))
        } else {
          glm(y ~ x + sin1 + cos1 + sin2 + cos2, data = d, family = poisson())
        }
      },
      error = function(e) NULL
    )
    if (is.null(fit)) Inf else AIC(fit)
  }, numeric(1))
  
  if (!any(is.finite(aics))) {
    return(list(
      best_lag = NA_integer_, best_aic = NA_real_, boundary_hit = NA,
      n_common = length(idx), aic_by_lag = aics
    ))
  }
  
  best_l <- (0:max_lag)[which.min(aics)]
  list(
    best_lag     = best_l,
    best_aic     = min(aics),
    boundary_hit = (best_l == max_lag),
    n_common     = length(idx),
    aic_by_lag   = aics
  )
}

# ============================================================================
# R/003a_spi_wavelet_lag_analysis.R
# Wavelet coherence + AR(1) MC surrogate test (pre-2024 training data only)
# + Pre-whitened CCF and common-sample NB GLM AIC lag triangulation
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
    SPI_1           = as.numeric(SPI1w_SPI),
    SPI_4           = as.numeric(SPI4w_SPI),
    SPI_8           = as.numeric(SPI8w_SPI)
  ) %>%
  dplyr::group_by(State) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::mutate(week_idx = dplyr::row_number()) %>%
  dplyr::ungroup()

# Enforce regular 7-day spacing and complete values in training window
train_check <- weekly %>%
  dplyr::filter(Year < 2024) %>%
  dplyr::group_by(State) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(
    n_weeks   = dplyr::n(),
    non7_gaps = sum(as.integer(diff(week_start_date)) != 7L, na.rm = TRUE),
    na_cases  = sum(is.na(Cases)),
    na_spi4   = sum(is.na(SPI_4)),
    .groups   = "drop"
  )

if (any(train_check$non7_gaps > 0 | train_check$na_cases > 0 | train_check$na_spi4 > 0)) {
  print(train_check)
  stop("Training series (2018-2023) must have regular 7-day spacing and no missing Cases/SPI_4.")
}

ANNUAL_BAND       <- c(48, 56)
N_SURROGATES      <- 1000
MAX_CCF_LAG       <- 40
MAX_AIC_LAG       <- 40
MIN_LAG_OBS       <- 30
SPI_SCALE         <- 4
clim_col          <- paste0("SPI_", SPI_SCALE)
CCF_FOR_CONSENSUS <- "prewhitened"   # or "legacy"

.source_local <- function(f) {
  if (file.exists(file.path("R", f))) source(file.path("R", f))
  else if (file.exists(f)) source(f)
  else source(here::here("R", f))
}
.source_local("003_lag_helpers.R")

# ---------------------------------------------------------------------------
# Training-only (Year < 2024) lag triangulation
# ---------------------------------------------------------------------------
weekly_train <- weekly %>% dplyr::filter(Year < 2024)

table1_results <- purrr::map_dfr(FOCAL_STATES, function(st) {
  df_state <- weekly_train %>%
    dplyr::filter(State == st) %>%
    dplyr::arrange(week_start_date)
  
  st_seed <- SEED_RESAMPLING + match(st, FOCAL_STATES)
  wtc_res <- run_wtc(df_state$week_idx, df_state[[clim_col]], df_state$Cases,
                     nrands = N_SURROGATES, seed = st_seed)
  if (is.null(wtc_res)) {
    return(tibble::tibble(State = st, Consensus_lag_wk = NA_real_))
  }
  
  band_summary <- summarize_band(wtc_res)
  prop_sig     <- prop_sig_annual_band(wtc_res, band_summary)
  
  ccf_legacy <- ccf_lag_deseason(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week)
  ccf_pw     <- ccf_lag_prewhitened(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week)
  ccf_raw    <- ccf_lag_raw(df_state[[clim_col]], df_state$Cases)
  aic_res    <- aic_lag_seasonal(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week,
                                 family = "nb")
  ccf_deseas <- if (CCF_FOR_CONSENSUS == "prewhitened") ccf_pw$lag else ccf_legacy
  
  lag_candidates <- c(band_summary$lag_weeks, ccf_deseas, aic_res$best_lag)
  lag_candidates <- lag_candidates[is.finite(lag_candidates)]
  consensus_lag  <- if (length(lag_candidates) > 0) {
    max(0, round(median(lag_candidates)))
  } else {
    NA_real_
  }
  
  tibble::tibble(
    State                  = st,
    Wavelet_lag_wk         = band_summary$lag_weeks,
    Wavelet_lead_wrapped   = band_summary$lag_wrapped_pos,
    Wavelet_near_antiphase = band_summary$near_antiphase,
    CCF_deseason_lag_wk    = ccf_legacy,
    CCF_prewhitened_lag_wk = ccf_pw$lag,
    CCF_prewhitened_r      = round(ccf_pw$r, 3),
    CCF_prewhitened_sig    = ccf_pw$significant,
    CCF_raw_lag_wk         = ccf_raw,
    AIC_seasonal_lag_wk    = aic_res$best_lag,
    AIC_at_max_bound       = aic_res$boundary_hit,
    AIC_common_sample_n    = aic_res$n_common,
    Consensus_lag_wk       = consensus_lag,
    Mean_WTC_Rsq           = round(band_summary$mean_rsq, 3),
    Prop_Sig_Annual_Band   = round(prop_sig, 3)
  )
}) %>%
  dplyr::arrange(State)

print(table1_results, width = Inf)
readr::write_csv(table1_results, file.path(TAB_DIR, "spi_table1_lag_triangulation.csv"))

# Keep backward-compatible structure for downstream stage 004
saveRDS(
  list(
    lag_table = table1_results,
    interp    = list(lag_table = table1_results)
  ),
  file.path(OUT_DIR, "lag_tables_sensitivity.rds")
)
cat("\nSPI wavelet lag triangulation complete (1991-2020 Gamma SPI, pre-2024 training data).\n")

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

# ============================================================================
# R/003c_peak_month_rayleigh_test.R
# Table 2: Peak-timing consistency (Rayleigh test)
# Includes July-June epidemiological-season sensitivity check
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
  dplyr::ungroup()

SPI_SCALE          <- 4
clim_col           <- paste0("SPI_", SPI_SCALE)
MIN_WEEKS_FOR_YEAR <- 40

# Circular 3-week moving average peak; ties resolved to the MIDDLE tied week
peak_idx_robust <- function(x) {
  n <- length(x)
  if (n < 3 || all(is.na(x))) {
    return(if (all(is.na(x))) NA_integer_ else which.max(x))
  }
  
  x_extended <- c(tail(x, 1), x, head(x, 1))
  sm <- as.numeric(zoo::rollmean(x_extended, k = 3, align = "center"))
  sm <- sm[2:(n + 1)]
  
  if (all(is.na(sm))) return(which.max(x))
  
  m <- max(sm, na.rm = TRUE)
  tied <- which(sm == m)
  tied[ceiling(length(tied) / 2)]
}

peak_week_rayleigh <- function(peak_weeks, n_period = 52) {
  peak_weeks <- peak_weeks[!is.na(peak_weeks)]
  peak_weeks <- pmin(peak_weeks, n_period)   # map epi-week 53 to end of 52-week cycle
  n <- length(peak_weeks)
  if (n < 2) {
    return(tibble::tibble(
      n_years = n, mean_peak_week = NA_real_, mean_resultant_length = NA_real_,
      rayleigh_stat = NA_real_, rayleigh_p = NA_real_
    ))
  }
  
  angles_deg <- (peak_weeks - 1) / n_period * 360
  circ <- circular::circular(angles_deg, units = "degrees", template = "none",
                             modulo = "2pi", zero = 0, rotation = "counter")
  
  rt <- circular::rayleigh.test(circ)
  r  <- circular::rho.circular(circ)
  mean_dir_deg   <- as.numeric(circular::mean.circular(circ)) %% 360
  mean_peak_week <- (mean_dir_deg / 360) * n_period + 1
  
  tibble::tibble(
    n_years               = n,
    mean_peak_week        = round(mean_peak_week, 1),
    mean_resultant_length = round(as.numeric(r), 4),
    rayleigh_stat         = round(as.numeric(rt$statistic), 4),
    rayleigh_p            = signif(as.numeric(rt$p.value), 4)
  )
}

# ---------------------------------------------------------------------------
# 1. Calendar-year Rayleigh test (primary Table 2)
# ---------------------------------------------------------------------------
year_summary_cases <- weekly %>%
  dplyr::group_by(State, Year) %>%
  dplyr::summarise(n_weeks = dplyr::n(), total_cases = sum(Cases, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(
    excluded_incomplete_year = n_weeks < MIN_WEEKS_FOR_YEAR,
    excluded_zero_cases      = !excluded_incomplete_year & total_cases == 0
  )

case_peaks <- weekly %>%
  dplyr::semi_join(year_summary_cases %>% dplyr::filter(!excluded_incomplete_year, !excluded_zero_cases),
                   by = c("State", "Year")) %>%
  dplyr::group_by(State, Year) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(
    peak_idx      = peak_idx_robust(Cases),
    peak_epi_week = if (is.na(peak_idx)) NA_integer_ else Epi_Week[peak_idx],
    .groups       = "drop"
  )

table2_cases <- case_peaks %>%
  dplyr::group_by(State) %>%
  dplyr::group_modify(~ peak_week_rayleigh(.x$peak_epi_week)) %>%
  dplyr::ungroup()

exclusion_counts <- year_summary_cases %>%
  dplyr::group_by(State) %>%
  dplyr::summarise(
    n_years_total               = dplyr::n(),
    n_years_excluded_incomplete = sum(excluded_incomplete_year),
    n_years_excluded_zero_cases = sum(excluded_zero_cases),
    .groups = "drop"
  )

table2_cases <- table2_cases %>%
  dplyr::left_join(exclusion_counts, by = "State") %>%
  dplyr::select(State, n_years_total, n_years_excluded_incomplete, n_years_excluded_zero_cases,
                n_years, mean_peak_week, mean_resultant_length, rayleigh_stat, rayleigh_p) %>%
  dplyr::arrange(State)

print(table2_cases, n = Inf)
readr::write_csv(table2_cases, file.path(TAB_DIR, "spi_table2_peak_timing_rayleigh_cases.csv"))

# ---------------------------------------------------------------------------
# 2. Sensitivity check: July-June Epidemiological Season
# ---------------------------------------------------------------------------
weekly_episeason <- weekly %>%
  dplyr::mutate(Epi_Season = dplyr::if_else(Epi_Week >= 27,
                                            sprintf("%d/%d", Year, Year + 1),
                                            sprintf("%d/%d", Year - 1, Year)))

episeason_summary <- weekly_episeason %>%
  dplyr::group_by(State, Epi_Season) %>%
  dplyr::summarise(n_weeks = dplyr::n(), total_cases = sum(Cases, na.rm = TRUE), .groups = "drop") %>%
  dplyr::filter(n_weeks >= MIN_WEEKS_FOR_YEAR, total_cases > 0)

episeason_peaks <- weekly_episeason %>%
  dplyr::semi_join(episeason_summary, by = c("State", "Epi_Season")) %>%
  dplyr::group_by(State, Epi_Season) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(
    peak_idx      = peak_idx_robust(Cases),
    peak_epi_week = if (is.na(peak_idx)) NA_integer_ else Epi_Week[peak_idx],
    .groups       = "drop"
  )

table2_episeason <- episeason_peaks %>%
  dplyr::group_by(State) %>%
  dplyr::group_modify(~ peak_week_rayleigh(.x$peak_epi_week)) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(State)

print(table2_episeason, n = Inf)
readr::write_csv(table2_episeason, file.path(TAB_DIR, "spi_table2_peak_timing_rayleigh_episeason.csv"))

# ---------------------------------------------------------------------------
# 3. Companion SPI-4 driest week Rayleigh test (Table 2b)
# ---------------------------------------------------------------------------
spi_peaks <- weekly %>%
  dplyr::filter(!is.na(.data[[clim_col]])) %>%
  dplyr::semi_join(year_summary_cases %>% dplyr::filter(!excluded_incomplete_year), by = c("State", "Year")) %>%
  dplyr::group_by(State, Year) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(trough_epi_week = Epi_Week[which.min(.data[[clim_col]])], .groups = "drop")

table2b_spi <- spi_peaks %>%
  dplyr::group_by(State) %>%
  dplyr::group_modify(~ peak_week_rayleigh(.x$trough_epi_week)) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(State)

readr::write_csv(table2b_spi, file.path(TAB_DIR, "spi_table2b_peak_timing_rayleigh_spi4.csv"))

# ---------------------------------------------------------------------------
# 4. Calendar Month display table (Table 2, using actual week_start_date)
# ---------------------------------------------------------------------------
case_peaks_all_years <- weekly %>%
  dplyr::group_by(State, Year) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(
    total_cases = sum(Cases, na.rm = TRUE),
    peak_idx    = peak_idx_robust(Cases),
    peak_date   = if (is.na(peak_idx)) as.Date(NA) else week_start_date[peak_idx],
    .groups     = "drop"
  ) %>%
  dplyr::mutate(
    peak_month = dplyr::if_else(
      total_cases > 0,
      format(peak_date, "%b"),
      NA_character_
    )
  )

year_cols_sorted <- sort(unique(case_peaks_all_years$Year))
table2_calendar <- case_peaks_all_years %>%
  dplyr::select(State, Year, peak_month) %>%
  tidyr::pivot_wider(names_from = Year, values_from = peak_month) %>%
  dplyr::arrange(State) %>%
  dplyr::select(State, dplyr::all_of(as.character(year_cols_sorted)))

print(table2_calendar, n = Inf, width = Inf)
readr::write_csv(table2_calendar, file.path(TAB_DIR, "spi_table2_calendar_month_by_state_year.csv"))

# ---------------------------------------------------------------------------
# 5. Supplementary rose diagrams
# ---------------------------------------------------------------------------
png(file.path(FIG_DIR, "supp_peak_week_rose_diagrams.png"),
    width = 10, height = 7, units = "in", res = 300)
par(mfrow = c(2, 3), mar = c(1, 1, 2.5, 1))

for (st in FOCAL_STATES) {
  yrs <- case_peaks %>% dplyr::filter(State == st) %>% dplyr::pull(peak_epi_week)
  yrs <- pmin(yrs[!is.na(yrs)], 52)
  if (length(yrs) < 2) next
  
  angles_deg <- (yrs - 1) / 52 * 360
  circ <- circular::circular(angles_deg, units = "degrees", template = "none",
                             modulo = "2pi", zero = 0, rotation = "counter")
  
  circular::plot.circular(circ, stack = TRUE, bins = 52, shrink = 1.3,
                          main = st, sep = 0.05, col = "#2874A6", cex = 1.1)
  circular::arrows.circular(circular::mean.circular(circ),
                            y = circular::rho.circular(circ),
                            col = "#C0392B", lwd = 2, length = 0.12)
}
dev.off()
cat("Table 2 & sensitivity analysis complete.\n")

# ============================================================================
# R/003d_spi_scale_comparison.R
# Supplementary scale comparison (SPI-1 vs SPI-4 vs SPI-8) on pre-2024 data
# Uses identical circular phase & seasonally adjusted lag estimators as 003a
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
    SPI_1           = as.numeric(SPI1w_SPI),
    SPI_4           = as.numeric(SPI4w_SPI),
    SPI_8           = as.numeric(SPI8w_SPI)
  ) %>%
  dplyr::group_by(State) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::mutate(week_idx = dplyr::row_number()) %>%
  dplyr::ungroup() %>%
  dplyr::filter(Year < 2024)

train_check <- weekly %>%
  dplyr::group_by(State) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(
    non7_gaps = sum(as.integer(diff(week_start_date)) != 7L, na.rm = TRUE),
    na_cases  = sum(is.na(Cases)),
    na_spi1   = sum(is.na(SPI_1)),
    na_spi4   = sum(is.na(SPI_4)),
    na_spi8   = sum(is.na(SPI_8)),
    .groups   = "drop"
  )

if (any(train_check$non7_gaps > 0 | train_check$na_cases > 0 |
        train_check$na_spi1 > 0 | train_check$na_spi4 > 0 | train_check$na_spi8 > 0)) {
  print(train_check)
  stop("Training series (2018-2023) must have regular 7-day spacing and no missing Cases/SPI.")
}

ANNUAL_BAND  <- c(48, 56)
N_SURROGATES <- 1000
MAX_LAG      <- 40
MIN_LAG_OBS  <- 30
SPI_SCALES   <- c(1, 4, 8)

MAX_CCF_LAG <- MAX_LAG
MAX_AIC_LAG <- MAX_LAG
.source_local <- function(f) {
  if (file.exists(file.path("R", f))) source(file.path("R", f))
  else if (file.exists(f)) source(f)
  else source(here::here("R", f))
}
.source_local("003_lag_helpers.R")

run_analysis_for_scale <- function(weekly_df, spi_scale) {
  clim_col <- paste0("SPI_", spi_scale)
  
  purrr::map_dfr(FOCAL_STATES, function(st) {
    df_state <- weekly_df %>%
      dplyr::filter(State == st) %>%
      dplyr::arrange(week_start_date)
    
    st_seed <- SEED_RESAMPLING + match(st, FOCAL_STATES)
    wtc_res <- run_wtc(df_state$week_idx, df_state[[clim_col]], df_state$Cases,
                       nrands = N_SURROGATES, seed = st_seed)
    if (is.null(wtc_res)) {
      return(tibble::tibble(
        SPI_Scale = spi_scale, State = st,
        Consensus_lag_wk = NA_real_, Annual_Rsq = NA_real_, Prop_Sig_Annual_Band = NA_real_
      ))
    }
    
    band_summary <- summarize_band(wtc_res)
    prop_sig     <- prop_sig_annual_band(wtc_res, band_summary)
    ccf_l        <- ccf_lag_prewhitened(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week)$lag
    aic_l        <- aic_lag_seasonal(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week,
                                     family = "nb")
    
    lag_candidates <- c(band_summary$lag_weeks, ccf_l, aic_l$best_lag)
    lag_candidates <- lag_candidates[is.finite(lag_candidates)]
    consensus <- if (length(lag_candidates) > 0) {
      max(0, round(median(lag_candidates)))
    } else {
      NA_real_
    }
    
    tibble::tibble(
      SPI_Scale            = spi_scale,
      State                = st,
      Consensus_lag_wk     = consensus,
      Annual_Rsq           = round(band_summary$mean_rsq, 3),
      Prop_Sig_Annual_Band = round(prop_sig, 3)
    )
  })
}

scale_comparison <- purrr::map_dfr(SPI_SCALES, function(sc) run_analysis_for_scale(weekly, sc)) %>%
  dplyr::arrange(State, SPI_Scale)

print(scale_comparison, n = Inf)
readr::write_csv(scale_comparison, file.path(TAB_DIR, "spi_table1b_scale_comparison.csv"))

plot_df <- scale_comparison %>%
  dplyr::mutate(SPI_Scale_lab = factor(paste0("SPI-", SPI_Scale), levels = c("SPI-1", "SPI-4", "SPI-8")))

p_rsq <- ggplot2::ggplot(plot_df, ggplot2::aes(x = SPI_Scale_lab, y = Annual_Rsq, fill = SPI_Scale_lab)) +
  ggplot2::geom_col(width = 0.65, show.legend = FALSE) +
  ggplot2::facet_wrap(~ State, nrow = 1) +
  ggplot2::scale_fill_viridis_d(option = "D") +
  ggplot2::labs(x = NULL, y = "Mean wavelet coherence\n(annual band)",
                title = "Coupling strength by SPI scale (2018-2023)") +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))

p_lag <- ggplot2::ggplot(plot_df, ggplot2::aes(x = SPI_Scale_lab, y = Consensus_lag_wk, fill = SPI_Scale_lab)) +
  ggplot2::geom_col(width = 0.65, show.legend = FALSE) +
  ggplot2::facet_wrap(~ State, nrow = 1) +
  ggplot2::scale_fill_viridis_d(option = "D") +
  ggplot2::labs(x = NULL, y = "Consensus lag (weeks)",
                title = "Rainfall-to-incidence lag by SPI scale (2018-2023)") +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))

combined <- (p_rsq / p_lag) +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 14))

ggplot2::ggsave(file.path(FIG_DIR, "supp_spi_scale_comparison.png"), combined,
                width = 11, height = 7, dpi = 300, bg = "white")
cat("Scale comparison complete.\n")
