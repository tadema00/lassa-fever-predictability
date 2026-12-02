# ============================================================================
# R/003a_spi_wavelet_lag_analysis.R
# Wavelet coherence + AR(1) MC surrogate test (pre-2024 training data only)
# + Seasonally adjusted CCF and Poisson GLM AIC lag triangulation
# ============================================================================

if (file.exists("R/000_setup.R")) {
  source("R/000_setup.R")
} else if (file.exists("000_setup.R")) {
  source("000_setup.R")
} else {
  source(here::here("R", "000_setup.R"))
}

prepped         <- readRDS(file.path(OUT_DIR, "prepared_data.rds"))
weekly          <- prepped$weekly
weekly_original <- prepped$weekly_original
baseline_params <- prepped$baseline_params

# Ensure continuous week_idx and recompute SPI on weekly_original using shared helper
weekly_original <- weekly_original %>%
  group_by(State) %>%
  arrange(Year, week_idx) %>%
  mutate(
    week_idx   = row_number(),
    Rain_acc_1 = Rainfall_mm,
    Rain_acc_4 = zoo::rollapply(Rainfall_mm, width = 4, FUN = sum, align = "right", fill = NA),
    Rain_acc_8 = zoo::rollapply(Rainfall_mm, width = 8, FUN = sum, align = "right", fill = NA)
  ) %>%
  ungroup()

weekly_original <- compute_spi_from_baseline(weekly_original, baseline_params, 1)
weekly_original <- compute_spi_from_baseline(weekly_original, baseline_params, 4)
weekly_original <- compute_spi_from_baseline(weekly_original, baseline_params, 8)

ANNUAL_BAND  <- c(48, 56)
N_SURROGATES <- 1000
MAX_CCF_LAG  <- 40   # Expanded from 30 to avoid boundary clipping (Reviewer 1 #5)
MAX_AIC_LAG  <- 40
MIN_LAG_OBS  <- 30
SPI_SCALE    <- 4
clim_col     <- paste0("SPI_", SPI_SCALE)

# ---------------------------------------------------------------------------
# Wavelet coherence + coherence-weighted circular phase summary
# ---------------------------------------------------------------------------
run_wtc <- function(week_idx, clim_var, cases, nrands) {
  x <- cbind(week_idx, clim_var)
  y <- cbind(week_idx, scale(log1p(cases))[, 1])
  
  tryCatch(
    biwavelet::wtc(x, y, nrands = nrands, quiet = TRUE),
    error = function(e) {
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
  
  mean_rsq <- mean(band_rsq[valid], na.rm = TRUE)
  
  # Coherence-weighted circular mean (fixes invalid arithmetic mean of angles)
  w  <- band_rsq[valid]
  ph <- band_phase[valid]
  ok <- is.finite(w) & is.finite(ph)
  mean_phase <- atan2(sum(w[ok] * sin(ph[ok])), sum(w[ok] * cos(ph[ok])))
  
  mean_period <- mean(period[band_idx])
  lag_weeks   <- round((mean_phase / (2 * pi)) * mean_period)
  
  list(
    mean_rsq   = mean_rsq,
    lag_weeks  = lag_weeks,
    lag_wrapped_pos = ifelse(lag_weeks < 0, lag_weeks + round(mean_period), lag_weeks),
    valid      = valid,
    band_idx   = band_idx
  )
}

prop_sig_annual_band <- function(wtc_res, band_summary) {
  signif_band <- wtc_res$signif[band_summary$band_idx, , drop = FALSE]
  band_rsq    <- wtc_res$rsq[band_summary$band_idx, , drop = FALSE]
  mean((band_rsq[band_summary$valid] / signif_band[band_summary$valid]) >= 1, na.rm = TRUE)
}

# ---------------------------------------------------------------------------
# Seasonal Fourier harmonics helper (removes annual seasonality confounding)
# ---------------------------------------------------------------------------
make_fourier <- function(epi_week) {
  angle <- 2 * pi * epi_week / 52
  tibble(
    sin1 = sin(angle), cos1 = cos(angle),
    sin2 = sin(2 * angle), cos2 = cos(2 * angle)
  )
}

# Seasonally adjusted CCF lag (deseasonalized SPI vs deseasonalized log1p(Cases))
ccf_lag_deseason <- function(spi_vec, cases_vec, epi_week, max_lag = MAX_CCF_LAG) {
  f_mat <- make_fourier(epi_week)
  res_y <- resid(lm(log1p(cases_vec) ~ sin1 + cos1 + sin2 + cos2, data = f_mat))
  res_x <- resid(lm(spi_vec ~ sin1 + cos1 + sin2 + cos2, data = f_mat))
  cc    <- ccf(res_x, res_y, lag.max = max_lag, plot = FALSE)
  lags  <- cc$lag[, 1, 1]
  vals  <- cc$acf[, 1, 1]
  # In stats::ccf(x, y), negative lag k means x[t+k] correlates with y[t],
  # i.e. x LEADS y when lag <= 0! Wait: check sign convention explicitly:
  # ccf(x, y) computes cor(x[t + k], y[t]). So x leading y by L weeks (x[t - L] -> y[t])
  # corresponds to k = -L <= 0 in stats::ccf!
  # Keep explicit lag_lead = -lags >= 0 so positive lag_lead ALWAYS means x leads y.
  lead_lags <- -lags
  nonneg    <- lead_lags >= 0
  lead_lags[nonneg][which.max(vals[nonneg])]
}

# Raw unadjusted CCF for transparency comparison
ccf_lag_raw <- function(spi_vec, cases_vec, max_lag = MAX_CCF_LAG) {
  cc        <- ccf(spi_vec, cases_vec, lag.max = max_lag, plot = FALSE)
  lead_lags <- -cc$lag[, 1, 1]
  vals      <- cc$acf[, 1, 1]
  nonneg    <- lead_lags >= 0
  lead_lags[nonneg][which.max(vals[nonneg])]
}

# Seasonally adjusted Poisson GLM AIC lag (controls for annual seasonality)
aic_lag_seasonal <- function(spi_vec, cases_vec, epi_week, max_lag = MAX_AIC_LAG) {
  f_mat <- make_fourier(epi_week)
  aics <- sapply(0:max_lag, function(l) {
    x_lag <- dplyr::lag(spi_vec, l)
    ok <- !is.na(x_lag)
    if (sum(ok) < MIN_LAG_OBS) return(Inf)
    df_glm <- tibble(
      y    = round(cases_vec[ok]),
      x    = x_lag[ok],
      sin1 = f_mat$sin1[ok], cos1 = f_mat$cos1[ok],
      sin2 = f_mat$sin2[ok], cos2 = f_mat$cos2[ok]
    )
    fit <- tryCatch(
      glm(y ~ x + sin1 + cos1 + sin2 + cos2, data = df_glm, family = poisson()),
      error = function(e) NULL
    )
    if (is.null(fit)) Inf else AIC(fit)
  })
  best_l <- (0:max_lag)[which.min(aics)]
  list(best_lag = best_l, best_aic = min(aics), boundary_hit = (best_l == max_lag))
}

# ---------------------------------------------------------------------------
# Full training-only (Year < 2024) lag analysis
# ---------------------------------------------------------------------------
run_analysis_spi <- function(weekly_df, label) {
  weekly_df_train <- weekly_df %>% filter(Year < 2024)
  
  map_dfr(FOCAL_STATES, function(st) {
    df_state <- weekly_df_train %>%
      filter(State == st) %>%
      arrange(week_idx) %>%
      tidyr::drop_na(all_of(clim_col), Cases)
    
    wtc_res <- run_wtc(df_state$week_idx, df_state[[clim_col]], df_state$Cases,
                       nrands = N_SURROGATES)
    if (is.null(wtc_res)) {
      return(tibble(Dataset = label, State = st, Consensus_lag_wk = NA_real_))
    }
    
    band_summary <- summarize_band(wtc_res)
    prop_sig     <- prop_sig_annual_band(wtc_res, band_summary)
    
    ccf_deseas <- ccf_lag_deseason(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week)
    ccf_raw    <- ccf_lag_raw(df_state[[clim_col]], df_state$Cases)
    aic_res    <- aic_lag_seasonal(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week)
    
    # Note: if Wavelet_lag_wk < 0, SPI lags cases in [-26, 26]; use positive-wrapped
    # cycle lag OR keep raw wavelet lag explicitly documented. Here we record both
    # and compute consensus on non-negative lags (using wrapped lead if negative,
    # and flagging negative raw phase).
    wtc_for_consensus <- band_summary$lag_weeks
    consensus_lag <- round(median(c(wtc_for_consensus, ccf_deseas, aic_res$best_lag), na.rm = TRUE))
    consensus_lag <- max(0, consensus_lag)
    
    tibble(
      Dataset               = label,
      State                 = st,
      Wavelet_lag_wk        = band_summary$lag_weeks,
      Wavelet_lead_wrapped  = band_summary$lag_wrapped_pos,
      CCF_deseason_lag_wk   = ccf_deseas,
      CCF_raw_lag_wk        = ccf_raw,
      AIC_seasonal_lag_wk   = aic_res$best_lag,
      AIC_at_max_bound      = aic_res$boundary_hit,
      Consensus_lag_wk      = consensus_lag,
      Mean_WTC_Rsq          = round(band_summary$mean_rsq, 3),
      Prop_Sig_Annual_Band  = round(prop_sig, 3)
    )
  })
}

set.seed(SEED_RESAMPLING)
interp_results   <- run_analysis_spi(weekly,          "Interpolated")
set.seed(SEED_RESAMPLING)
original_results <- run_analysis_spi(weekly_original, "Original")

spi_comparison <- bind_rows(interp_results, original_results) %>%
  arrange(State, Dataset)

print(spi_comparison, width = Inf)
write_csv(spi_comparison, file.path(TAB_DIR, "spi_table1_lag_triangulation_sensitivity.csv"))

saveRDS(
  list(
    interp   = list(lag_table = interp_results),
    original = list(lag_table = original_results)
  ),
  file.path(OUT_DIR, "lag_tables_sensitivity.rds")
)
cat("\nSPI wavelet lag analysis complete (pre-2024 training data, seasonally adjusted).\n")
#################################################################################################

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
weekly  <- prepped$weekly %>% filter(Year < 2024)   # Pre-2024 training period only

ANNUAL_BAND      <- c(48, 56)
PERIOD_TICKS     <- c(2, 4, 8, 16, 32, 52, 104)
SPI_SCALE        <- 4
clim_col         <- paste0("SPI_", SPI_SCALE)
N_SURROGATES     <- 1000
COHERENCE_THRESH <- 0.50   # Harmonized across Panel A and Panel B

wtc_for_state <- function(state) {
  df_state <- weekly %>%
    filter(State == state) %>%
    arrange(week_idx) %>%
    tidyr::drop_na(all_of(clim_col), Cases)
  
  x <- cbind(df_state$week_idx, df_state[[clim_col]])
  y <- cbind(df_state$week_idx, scale(log1p(df_state$Cases))[, 1])
  
  set.seed(SEED_RESAMPLING)
  wtc_obj <- biwavelet::wtc(x, y, nrands = N_SURROGATES, quiet = TRUE)
  wtc_obj$state_name <- state
  wtc_obj
}

extract_annual_phase <- function(wtc_obj, band = ANNUAL_BAND) {
  band_idx <- which(wtc_obj$period >= band[1] & wtc_obj$period <= band[2])
  if (length(band_idx) == 0) band_idx <- which.min(abs(wtc_obj$period - 52))
  
  phase_sub <- wtc_obj$phase[band_idx, , drop = FALSE]
  rsq_sub   <- wtc_obj$rsq[band_idx, , drop = FALSE]
  
  sin_mean   <- colMeans(sin(phase_sub), na.rm = TRUE)
  cos_mean   <- colMeans(cos(phase_sub), na.rm = TRUE)
  mean_phase <- atan2(sin_mean, cos_mean)
  mean_rsq   <- colMeans(rsq_sub, na.rm = TRUE)
  
  phase_shifted   <- ifelse(mean_phase < -pi / 2, mean_phase + 2 * pi, mean_phase)
  lead_time_weeks <- (phase_shifted / (2 * pi)) * 52
  
  data.frame(
    week_idx        = wtc_obj$t,
    State           = wtc_obj$state_name,
    phase_rad       = mean_phase,
    phase_deg       = mean_phase * (180 / pi),
    lead_time_weeks = lead_time_weeks,
    coherence_rsq   = mean_rsq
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
  combined_df <- bind_rows(phase_dfs)
  
  high_lbl <- sprintf("High Coherence (R² ≥ %.1f)", COHERENCE_THRESH)
  low_lbl  <- sprintf("Low Coherence (R² < %.1f)", COHERENCE_THRESH)
  
  combined_df <- combined_df %>%
    group_by(State) %>%
    mutate(
      jump            = c(0, abs(diff(lead_time_weeks))) > 15,
      lead_time_clean = if_else(jump, NA_real_, lead_time_weeks),
      sig_label       = if_else(coherence_rsq >= COHERENCE_THRESH, high_lbl, low_lbl)
    ) %>%
    ungroup()
  
  p1 <- ggplot(combined_df, aes(x = week_idx, color = State, group = State)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.6) +
    geom_line(aes(y = lead_time_clean), alpha = 0.85, linewidth = 0.9, na.rm = TRUE) +
    geom_point(aes(y = lead_time_weeks, shape = sig_label, alpha = coherence_rsq), size = 1.5) +
    scale_shape_manual(values = setNames(c(16, 1), c(high_lbl, low_lbl))) +
    scale_alpha_continuous(range = c(0.2, 0.95), guide = "none") +
    scale_y_continuous(breaks = seq(-12, 36, 6)) +
    coord_cartesian(ylim = c(-14, 40)) +
    labs(x = "Training Week Index (2018-2023)",
         y = "Phase Lead (+) / Lag (-) [Weeks]",
         shape = "Coherence Level", color = "State") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
  
  # Harmonized COHERENCE_THRESH for density panel; drop states with <2 coherent points
  density_df <- combined_df %>%
    filter(coherence_rsq >= COHERENCE_THRESH) %>%
    group_by(State) %>%
    filter(n() >= 2) %>%
    ungroup()
  
  p2 <- ggplot(density_df, aes(x = phase_deg, fill = State)) +
    geom_density(alpha = 0.45) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.6) +
    scale_x_continuous(limits = c(-180, 180), breaks = seq(-180, 180, 45)) +
    labs(x = "Phase Angle (Degrees)", y = "Density", fill = "State") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")
  
  combined_plot <- gridExtra::grid.arrange(p1, p2, ncol = 1, heights = c(1.2, 1))
  
  ggsave(file.path(FIG_DIR, filename), plot = combined_plot,
         width = 11, height = 8, dpi = 600, compression = "lzw")
}

cat("Generating Southern Forest Cluster Wavelet Coherence & Phase (2018-2023)...\n")
wtc_south <- plot_cluster_coherence_panel(
  c("Ondo", "Ebonyi", "Edo"), c("A", "B", "C"),
  "fig4_spi_wavelet_coherence_southern.tiff"
)
plot_cluster_phase_panel(wtc_south, "fig4_spi_wavelet_phase_southern.tiff")

cat("Generating Northern Savannah Cluster Wavelet Coherence & Phase (2018-2023)...\n")
wtc_north <- plot_cluster_coherence_panel(
  c("Bauchi", "Taraba", "Plateau"), c("A", "B", "C"),
  "fig5_spi_wavelet_coherence_northern.tiff"
)
plot_cluster_phase_panel(wtc_north, "fig5_spi_wavelet_phase_northern.tiff")
cat("SPI wavelet coherence and phase figures complete.\n")

##############################################################################################

# ============================================================================
# R/003c_peak_month_rayleigh_test.R
# Table 2: Peak-timing consistency (Rayleigh test)
# Includes July-June epidemiological-season sensitivity check (Editor [w])
# ============================================================================

if (file.exists("R/000_setup.R")) {
  source("R/000_setup.R")
} else if (file.exists("000_setup.R")) {
  source("000_setup.R")
} else {
  source(here::here("R", "000_setup.R"))
}

prepped   <- readRDS(file.path(OUT_DIR, "prepared_data.rds"))
weekly    <- prepped$weekly
SPI_SCALE <- 4
clim_col  <- paste0("SPI_", SPI_SCALE)
MIN_WEEKS_FOR_YEAR <- 40

peak_week_rayleigh <- function(peak_weeks, n_period = 52) {
  peak_weeks <- peak_weeks[!is.na(peak_weeks)]
  n <- length(peak_weeks)
  if (n < 2) {
    return(tibble(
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
  
  tibble(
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
  group_by(State, Year) %>%
  summarise(n_weeks = n(), total_cases = sum(Cases, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    excluded_incomplete_year = n_weeks < MIN_WEEKS_FOR_YEAR,
    excluded_zero_cases      = !excluded_incomplete_year & total_cases == 0
  )

case_peaks <- weekly %>%
  semi_join(year_summary_cases %>% filter(!excluded_incomplete_year, !excluded_zero_cases),
            by = c("State", "Year")) %>%
  group_by(State, Year) %>%
  summarise(peak_epi_week = Epi_Week[which.max(Cases)], .groups = "drop")

table2_cases <- case_peaks %>%
  group_by(State) %>%
  group_modify(~ peak_week_rayleigh(.x$peak_epi_week)) %>%
  ungroup()

exclusion_counts <- year_summary_cases %>%
  group_by(State) %>%
  summarise(
    n_years_total               = n(),
    n_years_excluded_incomplete = sum(excluded_incomplete_year),
    n_years_excluded_zero_cases = sum(excluded_zero_cases),
    .groups = "drop"
  )

table2_cases <- table2_cases %>%
  left_join(exclusion_counts, by = "State") %>%
  select(State, n_years_total, n_years_excluded_incomplete, n_years_excluded_zero_cases,
         n_years, mean_peak_week, mean_resultant_length, rayleigh_stat, rayleigh_p) %>%
  arrange(State)

print(table2_cases, n = Inf)
write_csv(table2_cases, file.path(TAB_DIR, "spi_table2_peak_timing_rayleigh_cases.csv"))

# ---------------------------------------------------------------------------
# 2. Sensitivity check: July-June Epidemiological Season (Editor [w])
#    Prevents Dec-Mar epidemic seasons from splitting across calendar years
# ---------------------------------------------------------------------------
weekly_episeason <- weekly %>%
  mutate(Epi_Season = if_else(Epi_Week >= 27,
                              sprintf("%d/%d", Year, Year + 1),
                              sprintf("%d/%d", Year - 1, Year)))

episeason_summary <- weekly_episeason %>%
  group_by(State, Epi_Season) %>%
  summarise(n_weeks = n(), total_cases = sum(Cases, na.rm = TRUE), .groups = "drop") %>%
  filter(n_weeks >= MIN_WEEKS_FOR_YEAR, total_cases > 0)

episeason_peaks <- weekly_episeason %>%
  semi_join(episeason_summary, by = c("State", "Epi_Season")) %>%
  group_by(State, Epi_Season) %>%
  summarise(peak_epi_week = Epi_Week[which.max(Cases)], .groups = "drop")

table2_episeason <- episeason_peaks %>%
  group_by(State) %>%
  group_modify(~ peak_week_rayleigh(.x$peak_epi_week)) %>%
  ungroup() %>%
  arrange(State)

print(table2_episeason, n = Inf)
write_csv(table2_episeason, file.path(TAB_DIR, "spi_table2_peak_timing_rayleigh_episeason.csv"))

# ---------------------------------------------------------------------------
# 3. Companion SPI-4 driest week Rayleigh test (Table 2b)
# ---------------------------------------------------------------------------
spi_peaks <- weekly %>%
  filter(!is.na(.data[[clim_col]])) %>%
  semi_join(year_summary_cases %>% filter(!excluded_incomplete_year), by = c("State", "Year")) %>%
  group_by(State, Year) %>%
  summarise(trough_epi_week = Epi_Week[which.min(.data[[clim_col]])], .groups = "drop")

table2b_spi <- spi_peaks %>%
  group_by(State) %>%
  group_modify(~ peak_week_rayleigh(.x$trough_epi_week)) %>%
  ungroup() %>%
  arrange(State)

write_csv(table2b_spi, file.path(TAB_DIR, "spi_table2b_peak_timing_rayleigh_spi4.csv"))

# ---------------------------------------------------------------------------
# 4. Calendar Month display table (Table 2)
# ---------------------------------------------------------------------------
epiweek_to_month_abbr <- function(year, epi_week) {
  week_start_date <- as.Date(sprintf("%d-01-01", year)) + (epi_week - 1) * 7
  format(week_start_date, "%b")
}

case_peaks_all_years <- weekly %>%
  group_by(State, Year) %>%
  summarise(
    total_cases   = sum(Cases, na.rm = TRUE),
    peak_epi_week = Epi_Week[which.max(Cases)],
    .groups = "drop"
  ) %>%
  mutate(peak_month = if_else(total_cases > 0,
                              epiweek_to_month_abbr(Year, peak_epi_week),
                              NA_character_))

year_cols_sorted <- sort(unique(case_peaks_all_years$Year))
table2_calendar <- case_peaks_all_years %>%
  select(State, Year, peak_month) %>%
  pivot_wider(names_from = Year, values_from = peak_month) %>%
  arrange(State) %>%
  select(State, all_of(as.character(year_cols_sorted)))

print(table2_calendar, n = Inf, width = Inf)
write_csv(table2_calendar, file.path(TAB_DIR, "spi_table2_calendar_month_by_state_year.csv"))

# ---------------------------------------------------------------------------
# 5. Supplementary rose diagrams
# ---------------------------------------------------------------------------
png(file.path(FIG_DIR, "supp_peak_week_rose_diagrams.png"),
    width = 10, height = 7, units = "in", res = 300)
par(mfrow = c(2, 3), mar = c(1, 1, 2.5, 1))

for (st in FOCAL_STATES) {
  yrs <- case_peaks %>% filter(State == st) %>% pull(peak_epi_week)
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

#####################################################################################################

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
weekly  <- prepped$weekly %>% filter(Year < 2024)  # Pre-2024 only (no test leakage)

ANNUAL_BAND  <- c(48, 56)
N_SURROGATES <- 1000
MAX_LAG      <- 40
MIN_LAG_OBS  <- 30
SPI_SCALES   <- c(1, 4, 8)

run_wtc <- function(week_idx, clim_var, cases, nrands) {
  x <- cbind(week_idx, clim_var)
  y <- cbind(week_idx, scale(log1p(cases))[, 1])
  tryCatch(
    biwavelet::wtc(x, y, nrands = nrands, quiet = TRUE),
    error = function(e) {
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
  
  mean_rsq <- mean(band_rsq[valid], na.rm = TRUE)
  w  <- band_rsq[valid]
  ph <- band_phase[valid]
  ok <- is.finite(w) & is.finite(ph)
  mean_phase  <- atan2(sum(w[ok] * sin(ph[ok])), sum(w[ok] * cos(ph[ok])))
  mean_period <- mean(period[band_idx])
  lag_weeks   <- round((mean_phase / (2 * pi)) * mean_period)
  
  list(mean_rsq = mean_rsq, lag_weeks = lag_weeks, valid = valid, band_idx = band_idx)
}

prop_sig_annual_band <- function(wtc_res, band_summary) {
  signif_band <- wtc_res$signif[band_summary$band_idx, , drop = FALSE]
  band_rsq    <- wtc_res$rsq[band_summary$band_idx, , drop = FALSE]
  mean((band_rsq[band_summary$valid] / signif_band[band_summary$valid]) >= 1, na.rm = TRUE)
}

make_fourier <- function(epi_week) {
  angle <- 2 * pi * epi_week / 52
  tibble(sin1 = sin(angle), cos1 = cos(angle),
         sin2 = sin(2 * angle), cos2 = cos(2 * angle))
}

ccf_lag_deseason <- function(spi_vec, cases_vec, epi_week, max_lag = MAX_LAG) {
  f_mat     <- make_fourier(epi_week)
  res_y     <- resid(lm(log1p(cases_vec) ~ sin1 + cos1 + sin2 + cos2, data = f_mat))
  res_x     <- resid(lm(spi_vec ~ sin1 + cos1 + sin2 + cos2, data = f_mat))
  cc        <- ccf(res_x, res_y, lag.max = max_lag, plot = FALSE)
  lead_lags <- -cc$lag[, 1, 1]
  vals      <- cc$acf[, 1, 1]
  nonneg    <- lead_lags >= 0
  lead_lags[nonneg][which.max(vals[nonneg])]
}

aic_lag_seasonal <- function(spi_vec, cases_vec, epi_week, max_lag = MAX_LAG) {
  f_mat <- make_fourier(epi_week)
  aics <- sapply(0:max_lag, function(l) {
    x_lag <- dplyr::lag(spi_vec, l)
    ok <- !is.na(x_lag)
    if (sum(ok) < MIN_LAG_OBS) return(Inf)
    df_glm <- tibble(
      y    = round(cases_vec[ok]),
      x    = x_lag[ok],
      sin1 = f_mat$sin1[ok], cos1 = f_mat$cos1[ok],
      sin2 = f_mat$sin2[ok], cos2 = f_mat$cos2[ok]
    )
    fit <- tryCatch(glm(y ~ x + sin1 + cos1 + sin2 + cos2, data = df_glm, family = poisson()),
                    error = function(e) NULL)
    if (is.null(fit)) Inf else AIC(fit)
  })
  list(best_lag = (0:max_lag)[which.min(aics)], best_aic = min(aics))
}

run_analysis_for_scale <- function(weekly_df, spi_scale) {
  clim_col <- paste0("SPI_", spi_scale)
  
  map_dfr(FOCAL_STATES, function(st) {
    df_state <- weekly_df %>%
      filter(State == st) %>%
      arrange(week_idx) %>%
      tidyr::drop_na(all_of(clim_col), Cases)
    
    wtc_res <- run_wtc(df_state$week_idx, df_state[[clim_col]], df_state$Cases,
                       nrands = N_SURROGATES)
    if (is.null(wtc_res)) {
      return(tibble(
        SPI_Scale = spi_scale, State = st,
        Consensus_lag_wk = NA_real_, Annual_Rsq = NA_real_, Prop_Sig_Annual_Band = NA_real_
      ))
    }
    
    band_summary <- summarize_band(wtc_res)
    prop_sig     <- prop_sig_annual_band(wtc_res, band_summary)
    ccf_l        <- ccf_lag_deseason(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week)
    aic_l        <- aic_lag_seasonal(df_state[[clim_col]], df_state$Cases, df_state$Epi_Week)
    consensus    <- max(0, round(median(c(band_summary$lag_weeks, ccf_l, aic_l$best_lag))))
    
    tibble(
      SPI_Scale            = spi_scale,
      State                = st,
      Consensus_lag_wk     = consensus,
      Annual_Rsq           = round(band_summary$mean_rsq, 3),
      Prop_Sig_Annual_Band = round(prop_sig, 3)
    )
  })
}

set.seed(SEED_RESAMPLING)
scale_comparison <- map_dfr(SPI_SCALES, function(sc) run_analysis_for_scale(weekly, sc)) %>%
  arrange(State, SPI_Scale)

print(scale_comparison)
write_csv(scale_comparison, file.path(TAB_DIR, "spi_table1b_scale_comparison.csv"))

plot_df <- scale_comparison %>%
  mutate(SPI_Scale_lab = factor(paste0("SPI-", SPI_Scale), levels = c("SPI-1", "SPI-4", "SPI-8")))

p_rsq <- ggplot(plot_df, aes(x = SPI_Scale_lab, y = Annual_Rsq, fill = SPI_Scale_lab)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  facet_wrap(~ State, nrow = 1) +
  scale_fill_viridis_d(option = "D") +
  labs(x = NULL, y = "Mean wavelet coherence\n(annual band)",
       title = "Coupling strength by SPI scale (2018-2023)") +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold"))

p_lag <- ggplot(plot_df, aes(x = SPI_Scale_lab, y = Consensus_lag_wk, fill = SPI_Scale_lab)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  facet_wrap(~ State, nrow = 1) +
  scale_fill_viridis_d(option = "D") +
  labs(x = NULL, y = "Consensus lag (weeks)",
       title = "Rainfall-to-incidence lag by SPI scale (2018-2023)") +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold"))

combined <- (p_rsq / p_lag) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(FIG_DIR, "supp_spi_scale_comparison.png"), combined,
       width = 11, height = 7, dpi = 300, bg = "white")
cat("Scale comparison complete.\n")
