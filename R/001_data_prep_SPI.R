# ============================================================================
# R/001_data_prep_SPI.R
# Self-contained data preparation, 1991-2020 seasonal zero-adjusted Gamma
# calibration & diagnostics, SPI generation (SPI1w, SPI4w, SPI8w) for
# 2018-2025, surveillance join, and annual concordance export.
# ============================================================================

if (file.exists("R/000_setup.R")) {
  source("R/000_setup.R")
} else if (file.exists("000_setup.R")) {
  source("000_setup.R")
} else {
  source(here::here("R", "000_setup.R"))
}

GAMMA_FIG_DIR <- file.path(FIG_DIR, "supp_gamma")
dir.create(GAMMA_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Read CHIRPS weekly rainfall (1991-2025) & Lassa surveillance (2018-2025)
# ---------------------------------------------------------------------------
chirps_raw <- readr::read_csv(CHIRPS, show_col_types = FALSE) %>%
  dplyr::mutate(
    state      = stringr::str_trim(state),
    week_start = as.Date(week_start),
    week_end   = as.Date(week_end)
  ) %>%
  dplyr::filter(state %in% FOCAL_STATES) %>%
  dplyr::arrange(state, week_start, week_index)

lassa_raw <- readr::read_csv(Lassa, show_col_types = FALSE) %>%
  dplyr::mutate(
    state           = stringr::str_trim(state),
    epi_year        = as.integer(epi_year),
    epi_week        = as.integer(epi_week),
    week_start_date = as.Date(week_start_date)
  ) %>%
  dplyr::filter(state %in% FOCAL_STATES) %>%
  dplyr::arrange(state, week_start_date, epi_year, epi_week)

# Verify focal states
missing_chirps_states <- setdiff(FOCAL_STATES, unique(chirps_raw$state))
if (length(missing_chirps_states) > 0) {
  stop("Focal states missing from CHIRPS data: ", paste(missing_chirps_states, collapse = ", "))
}
missing_lassa_states <- setdiff(FOCAL_STATES, unique(lassa_raw$state))
if (length(missing_lassa_states) > 0) {
  stop("Focal states missing from Lassa data: ", paste(missing_lassa_states, collapse = ", "))
}

# Verify uniqueness, non-negativity, 7-day spacing, and Monday alignment
if (anyDuplicated(chirps_raw[c("state", "week_start")]) > 0) {
  stop("Duplicate (state, week_start) rows detected in CHIRPS_data.")
}
if (anyDuplicated(lassa_raw[c("state", "week_start_date")]) > 0) {
  stop("Duplicate (state, week_start_date) rows detected in Lassa_data.")
}
if (any(chirps_raw$weekly_rainfall_mm < 0, na.rm = TRUE)) {
  stop("Negative weekly_rainfall_mm detected in CHIRPS_data.")
}

chirps_audit <- chirps_raw %>%
  dplyr::group_by(state) %>%
  dplyr::arrange(week_start) %>%
  dplyr::summarise(
    records           = dplyr::n(),
    distinct_weeks    = dplyr::n_distinct(week_start),
    missing_rainfall  = sum(is.na(weekly_rainfall_mm)),
    negative_rainfall = sum(weekly_rainfall_mm < 0, na.rm = TRUE),
    incomplete_weeks  = sum(n_daily_images != 7),
    non_7day_steps    = sum(as.integer(diff(week_start)) != 7L, na.rm = TRUE),
    non_monday_starts = sum(lubridate::wday(week_start, week_start = 1) != 1),
    .groups = "drop"
  )
print(chirps_audit)
readr::write_csv(chirps_audit, file.path(TAB_DIR, "chirps_input_audit_1991_2025.csv"))

if (any(chirps_audit$non_7day_steps > 0)) {
  warning("Non-7-day gaps detected between consecutive CHIRPS week_start dates.")
}

# ---------------------------------------------------------------------------
# 2. Compute 1-, 4-, and 8-week rainfall accumulations (1991-2025)
#    and 365-day seasonal calendar index
# ---------------------------------------------------------------------------
chirps_acc <- chirps_raw %>%
  dplyr::group_by(state) %>%
  dplyr::arrange(week_start, week_index) %>%
  dplyr::mutate(
    SPI1w_rain = weekly_rainfall_mm,
    SPI4w_rain = zoo::rollapply(weekly_rainfall_mm, width = 4L, FUN = sum, align = "right", fill = NA_real_),
    SPI8w_rain = zoo::rollapply(weekly_rainfall_mm, width = 8L, FUN = sum, align = "right", fill = NA_real_),
    calendar_day = lubridate::yday(week_start) -
      dplyr::if_else(
        lubridate::leap_year(week_start) & lubridate::month(week_start) > 2,
        1L,
        0L
      )
  ) %>%
  dplyr::ungroup()

# ---------------------------------------------------------------------------
# 3. Seasonal Zero-Adjusted Gamma Calibration (1991-2020, 49-day window)
# ---------------------------------------------------------------------------
chirps_reference <- chirps_acc %>%
  dplyr::filter(
    week_start >= as.Date("1991-01-01"),
    week_start <= as.Date("2020-12-31")
  )

reference_long <- chirps_reference %>%
  dplyr::select(state, calendar_day, SPI1w_rain, SPI4w_rain, SPI8w_rain) %>%
  tidyr::pivot_longer(
    cols      = c(SPI1w_rain, SPI4w_rain, SPI8w_rain),
    names_to  = "scale",
    values_to = "rainfall"
  ) %>%
  dplyr::mutate(scale = stringr::str_remove(scale, "_rain")) %>%  # -> "SPI1w", "SPI4w", "SPI8w"
  dplyr::filter(!is.na(rainfall))

seasonal_samples <- reference_long %>%
  dplyr::inner_join(
    tidyr::expand_grid(
      state      = unique(reference_long$state),
      scale      = unique(reference_long$scale),
      target_day = 1:365
    ),
    by = c("state", "scale"),
    relationship = "many-to-many"
  ) %>%
  dplyr::mutate(
    calendar_distance = pmin(
      abs(calendar_day - target_day),
      365 - abs(calendar_day - target_day)
    )
  ) %>%
  dplyr::filter(calendar_distance <= 24)

estimate_gamma <- function(x) {
  x <- x[is.finite(x)]
  x_positive <- x[x > 0]
  
  n_total    <- length(x)
  n_zero     <- sum(x == 0)
  n_positive <- length(x_positive)
  q_zero     <- n_zero / n_total
  
  if (n_positive < 2) {
    return(tibble::tibble(
      n_total = n_total, n_zero = n_zero, n_positive = n_positive,
      q_zero = q_zero, shape = NA_real_, rate = NA_real_,
      fit_status = "Insufficient positive observations"
    ))
  }
  
  mean_positive <- mean(x_positive)
  s <- log(mean_positive) - mean(log(x_positive))
  
  if (!is.finite(s) || s <= 0) {
    return(tibble::tibble(
      n_total = n_total, n_zero = n_zero, n_positive = n_positive,
      q_zero = q_zero, shape = NA_real_, rate = NA_real_,
      fit_status = "Invalid Gamma estimation statistic"
    ))
  }
  
  f <- function(k) log(k) - digamma(k) - s
  
  shape_hat <- tryCatch(
    uniroot(f, interval = c(1e-6, 1e7))$root,
    error = function(e) NA_real_
  )
  
  if (!is.finite(shape_hat)) {
    return(tibble::tibble(
      n_total = n_total, n_zero = n_zero, n_positive = n_positive,
      q_zero = q_zero, shape = NA_real_, rate = NA_real_,
      fit_status = "Estimation failed"
    ))
  }
  
  tibble::tibble(
    n_total    = n_total,
    n_zero     = n_zero,
    n_positive = n_positive,
    q_zero     = q_zero,
    shape      = shape_hat,
    rate       = shape_hat / mean_positive,
    fit_status = "Converged"
  )
}

cat("\nFitting 1991-2020 seasonal zero-adjusted Gamma models (49-day circular window)...\n")
gamma_fits <- seasonal_samples %>%
  dplyr::group_by(state, scale, target_day) %>%
  dplyr::group_modify(~ estimate_gamma(.x$rainfall)) %>%
  dplyr::ungroup()

# Verify complete state-scale-calendar-day calibration coverage and convergence
expected_keys <- tidyr::expand_grid(
  state      = FOCAL_STATES,
  scale      = c("SPI1w", "SPI4w", "SPI8w"),
  target_day = 1:365
)

missing_gamma_keys <- expected_keys %>%
  dplyr::anti_join(
    gamma_fits %>% dplyr::distinct(state, scale, target_day),
    by = c("state", "scale", "target_day")
  )

if (nrow(missing_gamma_keys) > 0) {
  print(missing_gamma_keys)
  stop("Incomplete Gamma calibration coverage.")
}
if (anyDuplicated(gamma_fits[c("state", "scale", "target_day")]) > 0) {
  stop("Duplicate Gamma calibration parameter combinations detected.")
}
if (any(gamma_fits$fit_status != "Converged")) {
  warning("Non-converged Gamma fits detected; inspect gamma_fits.")
}

saveRDS(gamma_fits, file.path(OUT_DIR, "gamma_fits_1991_2020.rds"))
readr::write_csv(gamma_fits, file.path(TAB_DIR, "gamma_fits_1991_2020.csv"))

# ---------------------------------------------------------------------------
# 4. Gamma Calibration Diagnostics (Support, Zero Bounds, Empirical KS, Plots)
# ---------------------------------------------------------------------------
gamma_sample_summary <- gamma_fits %>%
  dplyr::group_by(state, scale) %>%
  dplyr::summarise(
    total_windows             = dplyr::n(),
    converged                 = sum(fit_status == "Converged"),
    minimum_total_n           = min(n_total),
    minimum_positive_n        = min(n_positive),
    median_positive_n         = median(n_positive),
    maximum_positive_n        = max(n_positive),
    minimum_positive_fraction = round(min(n_positive / n_total), 4),
    minimum_shape             = round(min(shape, na.rm = TRUE), 4),
    maximum_shape             = round(max(shape, na.rm = TRUE), 4),
    minimum_rate              = round(min(rate, na.rm = TRUE), 5),
    maximum_rate              = round(max(rate, na.rm = TRUE), 4),
    .groups = "drop"
  )
readr::write_csv(gamma_sample_summary, file.path(TAB_DIR, "gamma_calibration_sample_summary.csv"))

zero_spi_summary <- gamma_fits %>%
  dplyr::mutate(
    zero_SPI = dplyr::if_else(q_zero > 0, stats::qnorm(q_zero / 2), NA_real_)
  ) %>%
  dplyr::group_by(state, scale) %>%
  dplyr::summarise(
    maximum_zero_probability = round(max(q_zero), 4),
    minimum_zero_SPI = if (all(is.na(zero_SPI))) NA_real_ else round(min(zero_SPI, na.rm = TRUE), 3),
    maximum_zero_SPI = if (all(is.na(zero_SPI))) NA_real_ else round(max(zero_SPI, na.rm = TRUE), 3),
    .groups = "drop"
  )
readr::write_csv(zero_spi_summary, file.path(TAB_DIR, "gamma_zero_probability_spi_bounds.csv"))

calculate_ks_distance <- function(x, shape, rate) {
  x <- x[is.finite(x) & x > 0]
  x_unique <- sort(unique(x))
  if (length(x) < 2 || length(x_unique) < 2 || is.na(shape) || is.na(rate)) {
    return(NA_real_)
  }
  empirical_right <- vapply(x_unique, function(v) mean(x <= v), numeric(1))
  empirical_left  <- vapply(x_unique, function(v) mean(x < v), numeric(1))
  theoretical     <- stats::pgamma(x_unique, shape = shape, rate = rate)
  max(abs(empirical_right - theoretical), abs(empirical_left - theoretical))
}

gamma_diagnostics <- seasonal_samples %>%
  dplyr::inner_join(gamma_fits, by = c("state", "scale", "target_day")) %>%
  dplyr::group_by(state, scale, target_day) %>%
  dplyr::summarise(
    n_positive   = sum(rainfall > 0),
    ks_statistic = calculate_ks_distance(rainfall, dplyr::first(shape), dplyr::first(rate)),
    .groups      = "drop"
  )

gamma_ks_overview <- gamma_diagnostics %>%
  dplyr::group_by(state, scale) %>%
  dplyr::summarise(
    mean_KS       = round(mean(ks_statistic, na.rm = TRUE), 4),
    median_KS     = round(median(ks_statistic, na.rm = TRUE), 4),
    upper_90th_KS = round(stats::quantile(ks_statistic, 0.90, na.rm = TRUE), 4),
    maximum_KS    = round(max(ks_statistic, na.rm = TRUE), 4),
    minimum_KS    = round(min(ks_statistic, na.rm = TRUE), 4),
    .groups       = "drop"
  ) %>%
  dplyr::arrange(scale, dplyr::desc(median_KS))
print(gamma_ks_overview, n = Inf)
readr::write_csv(gamma_ks_overview, file.path(TAB_DIR, "gamma_ks_diagnostic_summary.csv"))

weakest_gamma_fits <- gamma_diagnostics %>%
  dplyr::arrange(dplyr::desc(ks_statistic)) %>%
  dplyr::slice_head(n = 15)
readr::write_csv(weakest_gamma_fits, file.path(TAB_DIR, "gamma_weakest_ks_windows.csv"))

# Quantile comparison for the weakest wet/dry diagnostic windows
selected_windows <- tibble::tibble(
  state      = c("Bauchi", "Taraba", "Plateau"),
  scale      = c("SPI8w", "SPI1w", "SPI8w"),
  target_day = c(365L, 287L, 2L)
)

quantile_comparison <- purrr::pmap_dfr(
  selected_windows[1:2, ],
  function(state, scale, target_day) {
    x <- seasonal_samples %>%
      dplyr::filter(
        .data$state == .env$state,
        .data$scale == .env$scale,
        .data$target_day == .env$target_day,
        .data$rainfall > 0
      ) %>%
      dplyr::pull(rainfall)
    
    fit <- gamma_fits %>%
      dplyr::filter(
        .data$state == .env$state,
        .data$scale == .env$scale,
        .data$target_day == .env$target_day
      )
    
    probs <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
    obs_q <- stats::quantile(x, probs = probs, names = FALSE)
    gam_q <- stats::qgamma(probs, shape = fit$shape, rate = fit$rate)
    
    tibble::tibble(
      state = state, scale = scale, target_day = target_day,
      probability = probs, observed_quantile = obs_q,
      gamma_quantile = gam_q, difference = obs_q - gam_q
    )
  }
)
readr::write_csv(quantile_comparison, file.path(TAB_DIR, "gamma_quantile_comparison_weakest.csv"))

# Diagnostic plots
p_ks_seasonal <- ggplot2::ggplot(gamma_diagnostics, ggplot2::aes(x = target_day, y = ks_statistic)) +
  ggplot2::geom_line(linewidth = 0.55, colour = "steelblue4") +
  ggplot2::facet_grid(scale ~ state, scales = "free_y") +
  ggplot2::scale_x_continuous(
    breaks = c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335),
    labels = month.abb
  ) +
  ggplot2::labs(
    title = "Seasonal Variation in Gamma Distribution Fit (1991-2020)",
    x = "Calendar month", y = "Empirical KS distance"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 7),
                 strip.text = ggplot2::element_text(size = 8),
                 plot.title = ggplot2::element_text(hjust = 0.5))

ggplot2::ggsave(file.path(GAMMA_FIG_DIR, "gamma_seasonal_ks_variation.png"),
                p_ks_seasonal, width = 12, height = 6.5, dpi = 300)

p_zero_heat <- ggplot2::ggplot(gamma_fits, ggplot2::aes(x = target_day, y = state, fill = q_zero)) +
  ggplot2::geom_tile() +
  ggplot2::facet_wrap(~ scale, ncol = 1) +
  ggplot2::scale_fill_gradient(low = "white", high = "darkblue", limits = c(0, 1)) +
  ggplot2::scale_x_continuous(breaks = seq(1, 365, by = 30)) +
  ggplot2::labs(
    title = "Seasonal Probability of Zero Rainfall (1991-2020)",
    x = "Calendar day", y = "State", fill = "Zero probability"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

ggplot2::ggsave(file.path(GAMMA_FIG_DIR, "gamma_zero_probability_heatmap.png"),
                p_zero_heat, width = 10, height = 7, dpi = 300)

qq_plots <- purrr::pmap(selected_windows, function(state, scale, target_day) {
  x <- seasonal_samples %>%
    dplyr::filter(.data$state == .env$state, .data$scale == .env$scale,
                  .data$target_day == .env$target_day, .data$rainfall > 0) %>%
    dplyr::pull(rainfall) %>%
    sort()
  fit <- gamma_fits %>%
    dplyr::filter(.data$state == .env$state, .data$scale == .env$scale,
                  .data$target_day == .env$target_day)
  qq_df <- tibble::tibble(
    theoretical = stats::qgamma(stats::ppoints(length(x)), shape = fit$shape, rate = fit$rate),
    observed    = x
  )
  ggplot2::ggplot(qq_df, ggplot2::aes(x = theoretical, y = observed)) +
    ggplot2::geom_point(alpha = 0.65) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    ggplot2::labs(
      title = paste(state, scale, "Day", target_day),
      x = "Theoretical Gamma quantiles", y = "Observed positive rainfall (mm)"
    ) +
    ggplot2::theme_minimal()
})

p_qq_combined <- patchwork::wrap_plots(qq_plots, ncol = 3)
ggplot2::ggsave(file.path(GAMMA_FIG_DIR, "gamma_qq_weakest_windows.png"),
                p_qq_combined, width = 12, height = 4.2, dpi = 300)

# ---------------------------------------------------------------------------
# 5. Compute SPI1w, SPI4w, SPI8w using compute_spi_from_gamma()
# ---------------------------------------------------------------------------
chirps_spi_full <- compute_spi_from_gamma(
  df         = chirps_acc,
  gamma_fits = gamma_fits,
  scales     = c("SPI1w", "SPI4w", "SPI8w")
)

# ---------------------------------------------------------------------------
# 6. Restrict SPI series to 2018-2025 & join to primary Lassa surveillance
# ---------------------------------------------------------------------------
chirps_spi_2018_2025 <- chirps_spi_full %>%
  dplyr::filter(week_start >= as.Date("2018-01-01") & week_start <= as.Date("2025-12-31")) %>%
  dplyr::select(
    state,
    week_start,
    week_end,
    week_index,
    calendar_day,
    chirps_weekly_rainfall_mm = weekly_rainfall_mm,
    SPI1w_rain,
    SPI4w_rain,
    SPI8w_rain,
    SPI1w_SPI,
    SPI4w_SPI,
    SPI8w_SPI
  )

unmatched_surveillance <- lassa_raw %>%
  dplyr::anti_join(
    chirps_spi_2018_2025,
    by = c("state", "week_start_date" = "week_start")
  )

if (nrow(unmatched_surveillance) > 0) {
  message("Sample unmatched surveillance dates:")
  print(head(unmatched_surveillance %>% dplyr::select(state, epi_year, epi_week, week_start_date), 10))
  stop(nrow(unmatched_surveillance),
       " rows in Lassa_data did not match CHIRPS week_start dates. Check weekday alignment.")
}

weekly_spi <- lassa_raw %>%
  dplyr::left_join(
    chirps_spi_2018_2025,
    by = c("state", "week_start_date" = "week_start")
  ) %>%
  dplyr::arrange(state, week_start_date, epi_year, epi_week)

if (nrow(weekly_spi) != nrow(lassa_raw)) {
  stop("Unexpected change in record count after joining SPI to surveillance data.")
}
if (anyDuplicated(weekly_spi[c("state", "week_start_date")]) > 0) {
  stop("Duplicate state-week records detected after SPI join.")
}
if (any(is.na(weekly_spi$SPI1w_SPI))) warning("Missing SPI1w values detected after joining.")
if (any(is.na(weekly_spi$SPI4w_SPI))) warning("Missing SPI4w values detected after joining.")
if (any(is.na(weekly_spi$SPI8w_SPI))) warning("Missing SPI8w values detected after joining.")

# ---------------------------------------------------------------------------
# 7. Coverage, missingness, and SPI descriptive summaries (2018-2025)
# ---------------------------------------------------------------------------
coverage_summary <- weekly_spi %>%
  dplyr::group_by(state) %>%
  dplyr::summarise(
    n_weeks           = dplyr::n(),
    first_week        = min(week_start_date),
    last_week         = max(week_start_date),
    n_missing_cases   = sum(is.na(cases)),
    pct_missing_cases = round(100 * n_missing_cases / n_weeks, 2),
    n_missing_rain    = sum(is.na(chirps_weekly_rainfall_mm)),
    n_missing_SPI1w   = sum(is.na(SPI1w_SPI)),
    n_missing_SPI4w   = sum(is.na(SPI4w_SPI)),
    n_missing_SPI8w   = sum(is.na(SPI8w_SPI)),
    .groups = "drop"
  )

print(coverage_summary)
readr::write_csv(coverage_summary, file.path(TAB_DIR, "data_coverage_spi_summary.csv"))

spi_descriptive_summary <- weekly_spi %>%
  dplyr::select(state, SPI1w_SPI, SPI4w_SPI, SPI8w_SPI) %>%
  tidyr::pivot_longer(cols = c(SPI1w_SPI, SPI4w_SPI, SPI8w_SPI),
                      names_to = "scale", values_to = "spi") %>%
  dplyr::group_by(state, scale) %>%
  dplyr::summarise(
    n        = sum(!is.na(spi)),
    mean     = round(mean(spi, na.rm = TRUE), 3),
    sd       = round(sd(spi, na.rm = TRUE), 3),
    min      = round(min(spi, na.rm = TRUE), 3),
    median   = round(median(spi, na.rm = TRUE), 3),
    max      = round(max(spi, na.rm = TRUE), 3),
    skewness = round(e1071::skewness(spi, na.rm = TRUE), 3),
    .groups  = "drop"
  )

print(spi_descriptive_summary, n = Inf)
readr::write_csv(spi_descriptive_summary, file.path(TAB_DIR, "spi_descriptive_summary_2018_2025.csv"))

# ---------------------------------------------------------------------------
# 8. Annual panel, national integrity, & 2018-2025 focal state concordance
# ---------------------------------------------------------------------------
annual_raw <- readxl::read_excel(ANNUAL_XLSX) %>% dplyr::rename_with(stringr::str_trim)

annual <- annual_raw %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ tidyr::replace_na(.x, 0))) %>%
  dplyr::filter(State != "Total", State != "Jos") %>%
  dplyr::mutate(State = dplyr::if_else(State == "Fct", "Federal Capital Territory", State))

year_cols <- stringr::str_subset(names(annual), "^Cumulative Confirmed_")

annual_long <- annual %>%
  dplyr::select(State, dplyr::all_of(year_cols)) %>%
  tidyr::pivot_longer(-State, names_to = "Year", values_to = "Cases") %>%
  dplyr::mutate(
    Year  = as.integer(stringr::str_extract(Year, "\\d{4}")),
    Cases = tidyr::replace_na(Cases, 0)
  )

annual_cumulative <- annual %>% dplyr::select(State, Total)
total_row <- annual_raw %>% dplyr::filter(`S/N` == "Total") %>% dplyr::slice(1)

integrity_check <- annual_long %>%
  dplyr::group_by(Year) %>%
  dplyr::summarise(computed_total = sum(Cases), .groups = "drop") %>%
  dplyr::mutate(
    reported_total = sapply(Year, function(y) {
      col <- paste0("Cumulative Confirmed_", y)
      if (col %in% names(total_row)) total_row[[col]] else NA_real_
    }),
    discrepancy = computed_total - reported_total
  )

readr::write_csv(integrity_check, file.path(TAB_DIR, "national_total_integrity_check.csv"))
print(integrity_check)

weekly_annual_sums <- weekly_spi %>%
  dplyr::group_by(State = state, Year = epi_year) %>%
  dplyr::summarise(Weekly_Sum = sum(cases, na.rm = TRUE), .groups = "drop")

focal_concordance <- annual_long %>%
  dplyr::filter(State %in% FOCAL_STATES) %>%
  dplyr::rename(NCDC_Annual = Cases) %>%
  dplyr::full_join(weekly_annual_sums, by = c("State", "Year")) %>%
  dplyr::mutate(
    Difference = Weekly_Sum - NCDC_Annual,
    Pct_Diff   = dplyr::if_else(NCDC_Annual > 0, round(100 * Difference / NCDC_Annual, 2), NA_real_)
  ) %>%
  dplyr::arrange(Year, State)

print(focal_concordance, n = Inf)
readr::write_csv(focal_concordance, file.path(TAB_DIR, "focal_states_annual_concordance_2018_2025.csv"))

# ---------------------------------------------------------------------------
# 9. Export prepared datasets
# ---------------------------------------------------------------------------
readr::write_csv(weekly_spi, file.path(TAB_DIR, "lassa_spi_weekly_2018_2025.csv"))

saveRDS(
  list(
    weekly_spi        = weekly_spi,
    chirps_spi_full   = chirps_spi_full,
    gamma_fits        = gamma_fits,
    gamma_diagnostics = gamma_diagnostics,
    annual_long       = annual_long,
    annual_cumulative = annual_cumulative,
    baseline_source   = list(source = "CHIRPS v2.0 1991-2020 seasonal zero-adjusted Gamma (49-day window)", start = 1991L, end = 2020L)
  ),
  file.path(OUT_DIR, "prepared_data.rds")
)

cat("\nGamma calibration, diagnostics, and 2018-2025 SPI preparation completed.\n")
