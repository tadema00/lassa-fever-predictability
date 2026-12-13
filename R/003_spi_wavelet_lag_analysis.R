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
