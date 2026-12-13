# ============================================================================
# R/000_setup.R
# Lassa fever Early Warning System pipeline
# Packages, global constants, file paths, and shared helper functions used
# by every other script in the pipeline. Source this file at the top of
# every stage script; do not run it standalone.
# ============================================================================

# ---------------------------------------------------------------------------
# Use 'here' to locate files relative to project root
# ---------------------------------------------------------------------------
if (!requireNamespace("here", quietly = TRUE)) {
  install.packages("here", repos = "https://cloud.r-project.org")
}
library(here)

pkgs <- c(
  "tidyverse",   # dplyr, tidyr, ggplot2, purrr, readr, stringr
  "readxl",      # read .xlsx surveillance/climate data
  "sf",          # spatial vector data (GADM shapefile)
  "biwavelet",   # continuous wavelet transform + wavelet coherence + AR(1) MC surrogate test
  "forecast",    # SARIMA/SARIMAX (Arima with xreg), dm.test(), MASE-style accuracy()
  "MASS",        # fitdistr (Gamma MLE), glm.nb
  "pscl",        # zeroinfl (Zero-Inflated Negative Binomial)
  "lmtest",      # lrtest, waldtest for ZINB vs NB nesting
  "zoo",         # na.approx (linear interpolation) + na.locf (LOCF/NOCB fill) for rainfall gaps
  "circular",    # circular statistics: Rayleigh test for peak-month consistency
  "tseries",     # adf.test()/kpss.test() - stationarity checks before SARIMAX fitting (stage 04)
  "viridis",     # perceptually uniform palettes for choropleths
  "patchwork",   # combine ggplot panels
  "gridExtra",   # grid.arrange() for multi-panel phase plots (stage 03b)
  "cowplot",     # cowplot::get_legend() for the shared choropleth legend (stage 02)
  "e1071",       # skewness()/kurtosis() for the SPI diagnostic summary (stage 01a)
  "goftest"      # Anderson-Darling goodness-of-fit test for the Gamma fit (stage 01a)
)

# Install missing packages if any
new_pkgs <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) {
  message("Installing missing packages: ", paste(new_pkgs, collapse = ", "))
  install.packages(new_pkgs, repos = "https://cloud.r-project.org")
}
invisible(lapply(pkgs, library, character.only = TRUE))

filter <- dplyr::filter
select <- dplyr::select
lag    <- dplyr::lag   # MASS/stats also both define lag(); same guard

# ---------------------------------------------------------------------------
# Random seeds
# ---------------------------------------------------------------------------
SEED_GLOBAL     <- 42
SEED_RESAMPLING <- 2026

set.seed(SEED_GLOBAL)

# ---------------------------------------------------------------------------
# File paths – all relative to project root via here::here()
# ---------------------------------------------------------------------------
DATA_DIR <- here("data")
OUT_DIR  <- here("outputs")
FIG_DIR  <- file.path(OUT_DIR, "figures")
TAB_DIR  <- file.path(OUT_DIR, "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

SHAPEFILE   <- file.path(DATA_DIR, "gadm41_NGA_1.shp")
ANNUAL_XLSX <- file.path(DATA_DIR, "annual_data.xlsx")
CHIRPS      <- file.path(DATA_DIR, "CHIRPS_v2_Weekly_Rainfall_Six_States_1991_2025.csv")
Lassa       <- file.path(DATA_DIR, "Lassa_Climate_Cases_Primary_2018_2025.csv")

# ---------------------------------------------------------------------------
# Check that required input data files exist
# ---------------------------------------------------------------------------
required_files <- c(SHAPEFILE, ANNUAL_XLSX, CHIRPS, Lassa)
missing <- required_files[!file.exists(required_files)]
if (length(missing) > 0) {
  stop(
    "The following required data files are missing:\n",
    paste("  -", missing, collapse = "\n"),
    "\nPlease place them in the 'data/' folder."
  )
}

# ---------------------------------------------------------------------------
# Focal states and clustering
# ---------------------------------------------------------------------------
FOCAL_STATES     <- c("Ondo", "Edo", "Ebonyi", "Bauchi", "Taraba", "Plateau")
SOUTHERN_CLUSTER <- c("Ondo", "Edo", "Ebonyi")       # Southern Forest Cluster
NORTHERN_CLUSTER <- c("Bauchi", "Taraba", "Plateau") # Northern Savannah Cluster

cluster_of <- function(state) {
  dplyr::case_when(
    state %in% SOUTHERN_CLUSTER ~ "Southern Forest",
    state %in% NORTHERN_CLUSTER ~ "Northern Savannah",
    TRUE ~ "Other (not in study)"
  )
}

# ---------------------------------------------------------------------------
# Choropleth binning
# ---------------------------------------------------------------------------
CASE_BREAKS <- c(-0.1, 0, 10, 50, 100, 300, Inf)
CASE_LABELS <- c("0", "1 - 10", "11 - 50", "51 - 100", "101 - 300", "> 300")
CASE_COLORS <- c("#F2F2F2", "#F9E79F", "#F3C57A", "#E67E22", "#C0392B", "#641E16")

DATA_NOTE <- paste(
  "National totals reported by NCDC exceed the summed state values in some",
  "years because several low-incidence states contained missing or",
  "suppressed counts in the compiled dataset."
)

# ---------------------------------------------------------------------------
# Shared helper: seasonal, zero-adjusted Gamma SPI
# Calibration: 1991-2020 CHIRPS reference period
# Seasonal window: 49-day circular window
# ---------------------------------------------------------------------------
compute_spi_from_gamma <- function(
    df,
    gamma_fits,
    scales = c("SPI1w", "SPI4w", "SPI8w")
) {
  
  required_data <- c("state", "week_start", "calendar_day")
  required_fits <- c(
    "state", "scale", "target_day",
    "q_zero", "shape", "rate"
  )
  
  if (!all(required_data %in% names(df))) {
    stop("Required columns are missing from the rainfall data.")
  }
  
  if (!all(required_fits %in% names(gamma_fits))) {
    stop("Required columns are missing from gamma_fits.")
  }
  
  if (anyDuplicated(
    gamma_fits[c("state", "scale", "target_day")]
  ) > 0) {
    stop("Duplicate state-scale-target_day combinations in gamma_fits.")
  }
  
  result <- df
  
  for (sc in scales) {
    
    rain_col <- paste0(sc, "_rain")
    spi_col  <- paste0(sc, "_SPI")
    
    if (!rain_col %in% names(result)) {
      stop("Missing rainfall accumulation column: ", rain_col)
    }
    
    if (any(result[[rain_col]] < 0, na.rm = TRUE)) {
      stop("Negative rainfall accumulation detected in ", rain_col)
    }
    
    parameters <- gamma_fits %>%
      dplyr::filter(scale == sc) %>%
      dplyr::select(
        state,
        target_day,
        q_zero,
        shape,
        rate
      )
    
    result <- result %>%
      dplyr::left_join(
        parameters,
        by = c(
          "state" = "state",
          "calendar_day" = "target_day"
        )
      )
    
    rainfall <- result[[rain_col]]
    
    probability <- rep(NA_real_, nrow(result))
    
    valid <- is.finite(rainfall) &
      !is.na(result$q_zero) &
      !is.na(result$shape) &
      !is.na(result$rate)
    
    zero     <- valid & rainfall == 0
    positive <- valid & rainfall > 0
    
    unexpected_zero <- zero & result$q_zero == 0
    
    if (any(unexpected_zero, na.rm = TRUE)) {
      warning(
        sum(unexpected_zero, na.rm = TRUE),
        " zero-rainfall observations occurred where reference q_zero = 0."
      )
    }
    
    probability[zero] <- result$q_zero[zero] / 2
    
    probability[positive] <-
      result$q_zero[positive] +
      (1 - result$q_zero[positive]) *
      stats::pgamma(
        rainfall[positive],
        shape = result$shape[positive],
        rate  = result$rate[positive]
      )
    
    probability <- pmin(
      pmax(probability, 1e-10),
      1 - 1e-10
    )
    
    result[[spi_col]] <- stats::qnorm(probability)
    
    result <- result %>%
      dplyr::select(-q_zero, -shape, -rate)
  }
  
  result
}

# Standard MASE against a seasonal-naive benchmark (Hyndman & Koehler 2006)
mase <- function(actual, predicted, train_actual, season = 52) {
  naive_errors <- abs(diff(train_actual, lag = season))
  scale <- mean(naive_errors, na.rm = TRUE)
  mean(abs(actual - predicted), na.rm = TRUE) / scale
}

cat("Setup complete. Packages loaded, constants defined, data files verified.\n")

