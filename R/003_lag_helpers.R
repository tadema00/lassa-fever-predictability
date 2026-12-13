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