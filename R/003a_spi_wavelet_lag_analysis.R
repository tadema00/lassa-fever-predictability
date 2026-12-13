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
saveRDS(list(    lag_table = table1_results,interp    = list(lag_table = table1_results)
  ), file.path(OUT_DIR, "lag_tables_sensitivity.rds"))
cat("\nSPI wavelet lag triangulation complete (1991-2020 Gamma SPI, pre-2024 training data).\n")
