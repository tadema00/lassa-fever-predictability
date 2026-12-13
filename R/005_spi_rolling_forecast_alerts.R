# ============================================================================
# R/005_spi_rolling_forecast_alerts.R
# Rolling-origin out-of-sample evaluation (2024-2025, 104 weeks) comparing
# SPI-4-informed SARIMAX vs. Climate-Naive SARIMA (+ 52-week Seasonal Naive &
# Persistence) at horizons h = 1, 2, 4, 8 weeks, with Diebold-Mariano tests,
# episode detection benchmarks (SARIMA, Seasonal Naive, Persistence, Random-
# Alert Null, Circular-Shift Null, 1-wk gap merge), threshold-free AUC, and
# Clopper-Pearson + circular block-bootstrap CIs.
# ============================================================================

if (file.exists("R/000_setup.R")) {
  source("R/000_setup.R")
} else if (file.exists("000_setup.R")) {
  source("000_setup.R")
} else {
  source(here::here("R", "000_setup.R"))
}

suppressPackageStartupMessages({
  library(forecast)
  library(patchwork)
})

# ----------------------------------------------------------------------------
# 1. LOAD DATA AND TRAINING-STAGE DECISIONS (FROM 004)
# ----------------------------------------------------------------------------
prepped <- readRDS(file.path(OUT_DIR, "prepared_data.rds"))

weekly <- prepped$weekly_spi %>%
  dplyr::transmute(
    State           = state,
    Year            = as.integer(epi_year),
    Epi_Week        = as.integer(epi_week),
    week_start_date = as.Date(week_start_date),
    Cases           = as.numeric(cases),
    SPI1w_SPI       = as.numeric(SPI1w_SPI),
    SPI4w_SPI       = as.numeric(SPI4w_SPI),
    SPI8w_SPI       = as.numeric(SPI8w_SPI)
  ) %>%
  dplyr::group_by(State) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::mutate(week_idx = dplyr::row_number()) %>%
  dplyr::ungroup()

train_results <- readRDS(file.path(OUT_DIR, "spi_training_models_results.rds"))

SPI_SCALE       <- 4
CLIM_COL        <- paste0("SPI", SPI_SCALE, "w_SPI")
SEASONAL_PERIOD <- 52
EVAL_YEAR       <- 2024
HORIZONS        <- c(1L, 2L, 4L, 8L)
MAX_LEAD        <- 4L
OUTBREAK_PCTILE <- 0.95
BOOT_R          <- 2000L
RAND_PERM_R     <- 2000L
MIN_VALID_OBS   <- 104L

required_cols <- c(
  "State", "Year", "Epi_Week", "week_start_date", "week_idx",
  "Cases", CLIM_COL
)
missing_cols <- setdiff(required_cols, names(weekly))
if (length(missing_cols) > 0) {
  stop("Missing columns in prepared weekly data: ", paste(missing_cols, collapse = ", "))
}

if (nrow(train_results) != length(FOCAL_STATES) ||
    !setequal(train_results$State, FOCAL_STATES)) {
  stop("train_results must contain exactly one row per focal state.")
}

ROUND_FORECASTS           <- TRUE
EXCLUDE_CENSORED_EPISODES <- TRUE
alert_fc <- function(p) if (ROUND_FORECASTS) round(p) else p

# ----------------------------------------------------------------------------
# 2. HELPER FUNCTIONS
# ----------------------------------------------------------------------------
.source_local <- function(f) {
  if (file.exists(file.path("R", f))) source(file.path("R", f))
  else if (file.exists(f)) source(f)
  else source(here::here("R", f))
}
.source_local("005_helpers.R")

# Mutually exclusive upper-closed quantile bins:
# Green: <= 50%, Yellow: (50%, 75%], Orange: (75%, 95%], Red: > 95%
classify_alert <- function(predicted, thresholds) {
  out <- rep(NA_character_, length(predicted))
  ok  <- is.finite(predicted)
  out[ok & predicted <= thresholds[["50%"]]] <- "Green"
  out[ok & predicted > thresholds[["50%"]] & predicted <= thresholds[["75%"]]] <- "Yellow"
  out[ok & predicted > thresholds[["75%"]] & predicted <= thresholds[["95%"]]] <- "Orange"
  out[ok & predicted > thresholds[["95%"]]] <- "Red"
  out
}

binary_metrics <- function(actual_red, predicted_red) {
  ok <- !is.na(actual_red) & !is.na(predicted_red)
  actual_red    <- actual_red[ok]
  predicted_red <- predicted_red[ok]
  TP <- sum(actual_red & predicted_red)
  FP <- sum(!actual_red & predicted_red)
  FN <- sum(actual_red & !predicted_red)
  TN <- sum(!actual_red & !predicted_red)
  
  tibble::tibble(
    TP = TP, FP = FP, FN = FN, TN = TN,
    sensitivity = if ((TP + FN) > 0) TP / (TP + FN) else NA_real_,
    specificity = if ((TN + FP) > 0) TN / (TN + FP) else NA_real_,
    ppv         = if ((TP + FP) > 0) TP / (TP + FP) else NA_real_
  )
}

exact_binom_ci <- function(k, n) {
  if (is.na(n) || n <= 0) return(c(NA_real_, NA_real_))
  as.numeric(stats::binom.test(k, n)$conf.int)
}

# Circular block bootstrap (preserving original weekly sequence) + exact Clopper-Pearson CIs
alert_metrics_with_cis <- function(actual, predicted, red_threshold,
                                   R = BOOT_R, block_length = 8L) {
  if (length(actual) != length(predicted)) {
    stop("actual and predicted must have equal lengths.")
  }
  n <- length(actual)
  if (n == 0 || !any(is.finite(actual) & is.finite(predicted))) {
    return(tibble::tibble(
      sensitivity = NA_real_, sens_cp_lo = NA_real_, sens_cp_hi = NA_real_,
      sens_bb_lo = NA_real_, sens_bb_hi = NA_real_,
      ppv = NA_real_, ppv_cp_lo = NA_real_, ppv_cp_hi = NA_real_,
      ppv_bb_lo = NA_real_, ppv_bb_hi = NA_real_,
      specificity = NA_real_, spec_cp_lo = NA_real_, spec_cp_hi = NA_real_,
      spec_bb_lo = NA_real_, spec_bb_hi = NA_real_,
      n_actual_red = 0L, n_predicted_red = 0L, status = "No valid forecasts"
    ))
  }
  
  actual_red    <- ifelse(is.finite(actual), actual > red_threshold, NA)
  predicted_red <- ifelse(is.finite(predicted), predicted > red_threshold, NA)
  pt            <- binary_metrics(actual_red, predicted_red)
  n_actual_red  <- pt$TP + pt$FN
  n_pred_red    <- pt$TP + pt$FP
  
  status <- dplyr::case_when(
    n_actual_red < 5 ~ sprintf("Low event count (n=%d Red weeks); classify with caution", n_actual_red),
    n_pred_red == 0  ~ "No predicted Red alerts; PPV undefined",
    TRUE ~ "Estimable"
  )
  
  sens_cp <- exact_binom_ci(pt$TP, pt$TP + pt$FN)
  ppv_cp  <- exact_binom_ci(pt$TP, pt$TP + pt$FP)
  spec_cp <- exact_binom_ci(pt$TN, pt$TN + pt$FP)
  
  # Circular block bootstrap on full 1:n weekly index (preserves weekly spacing)
  block_length <- max(1L, min(as.integer(block_length), n))
  n_blocks     <- ceiling(n / block_length)
  boot_mat     <- matrix(NA_real_, nrow = R, ncol = 3)
  colnames(boot_mat) <- c("sensitivity", "ppv", "specificity")
  
  set.seed(SEED_RESAMPLING)
  for (r in seq_len(R)) {
    starts  <- sample.int(n, size = n_blocks, replace = TRUE)
    indices <- unlist(lapply(starts, function(s) ((s + 0:(block_length - 1) - 1) %% n) + 1L))
    indices <- indices[seq_len(n)]
    m <- binary_metrics(actual_red[indices], predicted_red[indices])
    boot_mat[r, ] <- c(m$sensitivity, m$ppv, m$specificity)
  }
  
  safe_q <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 20) return(c(NA_real_, NA_real_))
    as.numeric(stats::quantile(x, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE, type = 6))
  }
  sens_bb <- safe_q(boot_mat[, "sensitivity"])
  ppv_bb  <- safe_q(boot_mat[, "ppv"])
  spec_bb <- safe_q(boot_mat[, "specificity"])
  
  tibble::tibble(
    sensitivity = pt$sensitivity,
    sens_cp_lo  = sens_cp[1], sens_cp_hi = sens_cp[2],
    sens_bb_lo  = sens_bb[1], sens_bb_hi = sens_bb[2],
    ppv         = pt$ppv,
    ppv_cp_lo   = ppv_cp[1],  ppv_cp_hi  = ppv_cp[2],
    ppv_bb_lo   = ppv_bb[1],  ppv_bb_hi  = ppv_bb[2],
    specificity = pt$specificity,
    spec_cp_lo  = spec_cp[1], spec_cp_hi = spec_cp[2],
    spec_bb_lo  = spec_bb[1], spec_bb_hi = spec_bb[2],
    n_actual_red    = n_actual_red,
    n_predicted_red = n_pred_red,
    status          = status
  )
}

identify_episodes <- function(x, threshold, merge_gap = 0L) {
  exceed <- is.finite(x) & x > threshold
  if (!any(exceed)) {
    return(tibble::tibble(episode = integer(), start = integer(), end = integer(), duration = integer()))
  }
  if (merge_gap > 0L) {
    r <- rle(exceed)
    idx_end   <- cumsum(r$lengths)
    idx_start <- idx_end - r$lengths + 1L
    for (i in seq_along(r$lengths)) {
      if (!r$values[i] && r$lengths[i] <= merge_gap && i > 1L && i < length(r$lengths)) {
        exceed[idx_start[i]:idx_end[i]] <- TRUE
      }
    }
  }
  starts <- which(exceed & !dplyr::lag(exceed, default = FALSE))
  ends   <- which(exceed & !dplyr::lead(exceed, default = FALSE))
  tibble::tibble(episode = seq_along(starts), start = starts, end = ends, duration = ends - starts + 1L)
}

count_detections <- function(pred_red, episodes, max_lead = MAX_LEAD) {
  d <- 0L
  for (j in seq_len(nrow(episodes))) {
    onset <- episodes$start[j]
    if (onset <= 1L) next
    sw <- max(1L, onset - max_lead)
    ew <- onset - 1L
    if (any(pred_red[sw:ew])) d <- d + 1L
  }
  d
}

evaluate_episode_detection <- function(actual_vec, pred_vec, threshold,
                                       max_lead = MAX_LEAD, merge_gap = 0L,
                                       exclude_censored = EXCLUDE_CENSORED_EPISODES) {
  if (length(actual_vec) != length(pred_vec)) {
    stop("Actual and predicted vectors must have equal lengths.")
  }
  if (any(!is.finite(actual_vec))) {
    stop("Actual weekly vector contains non-finite values; regular weekly grid required.")
  }
  
  a        <- actual_vec
  pred_red <- is.finite(pred_vec) & pred_vec > threshold
  
  episodes_all <- identify_episodes(a, threshold, merge_gap = merge_gap)
  censored     <- episodes_all$start <= max_lead
  episodes     <- if (exclude_censored) episodes_all[!censored, ] else episodes_all
  n_ep         <- nrow(episodes)
  detected     <- logical(n_ep)
  lead_first   <- numeric(0)
  lead_near    <- numeric(0)
  
  for (j in seq_len(n_ep)) {
    onset <- episodes$start[j]
    if (onset <= 1L) next
    sw <- max(1L, onset - max_lead)
    ew <- onset - 1L
    w_alerts <- which(pred_red[sw:ew]) + sw - 1L
    if (length(w_alerts) > 0) {
      detected[j] <- TRUE
      lead_first  <- c(lead_first, onset - min(w_alerts))
      lead_near   <- c(lead_near,  onset - max(w_alerts))
    }
  }
  
  n_det <- sum(detected)
  qf <- function(x, p) if (length(x) > 0) as.numeric(stats::quantile(x, p)) else NA_real_
  list(
    n_episodes          = n_ep,
    n_censored          = if (exclude_censored) sum(censored) else 0L,
    n_detected          = n_det,
    detection_rate      = if (n_ep > 0) n_det / n_ep else NA_real_,
    median_lead         = if (length(lead_first) > 0) median(lead_first) else NA_real_,
    q1_lead             = qf(lead_first, 0.25),
    q3_lead             = qf(lead_first, 0.75),
    median_lead_nearest = if (length(lead_near) > 0) median(lead_near) else NA_real_,
    q1_lead_nearest     = qf(lead_near, 0.25),
    q3_lead_nearest     = qf(lead_near, 0.75),
    n_pred_red          = sum(pred_red),
    episodes            = episodes
  )
}

random_alert_episode_null <- function(actual_vec, n_alerts, threshold,
                                      max_lead = MAX_LEAD, merge_gap = 0L, R = RAND_PERM_R,
                                      exclude_censored = EXCLUDE_CENSORED_EPISODES) {
  if (any(!is.finite(actual_vec))) {
    stop("Actual weekly vector contains non-finite values; regular weekly grid required.")
  }
  a <- actual_vec
  n <- length(a)
  episodes <- identify_episodes(a, threshold, merge_gap = merge_gap)
  if (exclude_censored) episodes <- episodes[episodes$start > max_lead, ]
  n_ep <- nrow(episodes)
  if (n_ep == 0 || n_alerts == 0) {
    return(list(exp_det = 0, exp_rate = if (n_ep > 0) 0 else NA_real_, rand_det_counts = rep(0L, R)))
  }
  
  set.seed(SEED_RESAMPLING)
  det_counts <- integer(R)
  for (r in seq_len(R)) {
    rand_red <- logical(n)
    rand_red[sample.int(n, size = min(n_alerts, n), replace = FALSE)] <- TRUE
    det_counts[r] <- count_detections(rand_red, episodes, max_lead)
  }
  list(exp_det = mean(det_counts), exp_rate = mean(det_counts) / n_ep, rand_det_counts = det_counts)
}

shift_alert_episode_null <- function(actual_vec, pred_vec, threshold,
                                     max_lead = MAX_LEAD, merge_gap = 0L,
                                     exclude_censored = EXCLUDE_CENSORED_EPISODES) {
  if (length(actual_vec) != length(pred_vec)) {
    stop("Actual and predicted vectors must have equal lengths.")
  }
  if (any(!is.finite(actual_vec))) {
    stop("Actual weekly vector contains non-finite values; regular weekly grid required.")
  }
  a  <- actual_vec
  pr <- is.finite(pred_vec) & pred_vec > threshold
  n  <- length(a)
  episodes <- identify_episodes(a, threshold, merge_gap = merge_gap)
  if (exclude_censored) episodes <- episodes[episodes$start > max_lead, ]
  if (nrow(episodes) == 0 || sum(pr) == 0 || n < 3) {
    return(list(det_counts = integer(0), exp_det = NA_real_))
  }
  det_counts <- vapply(seq_len(n - 1L), function(k) {
    shifted <- pr[((seq_len(n) - k - 1L) %% n) + 1L]
    count_detections(shifted, episodes, max_lead)
  }, integer(1))
  list(det_counts = det_counts, exp_det = mean(det_counts))
}

auc_fn <- function(score, y) {
  ok <- is.finite(score) & !is.na(y)
  s <- score[ok]; y <- y[ok]
  n1 <- sum(y); n0 <- sum(!y)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(s)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# ----------------------------------------------------------------------------
# 3. ROLLING-ORIGIN EVALUATION (h = 1, 2, 4, 8; COMMON 104-WEEK TARGET BLOCK)
# ----------------------------------------------------------------------------
rolling_origin_multistep <- function(df_state, st_name, training_info) {
  df_state <- df_state %>% dplyr::arrange(week_start_date)
  
  if (any(diff(df_state$week_idx) != 1L) ||
      any(as.integer(diff(df_state$week_start_date)) != 7L)) {
    stop(sprintf("Non-consecutive weekly observations in %s.", st_name))
  }
  if (any(!is.finite(df_state$Cases)) ||
      any(!is.finite(df_state[[CLIM_COL]]))) {
    stop(sprintf("Missing or non-finite Cases/SPI in %s.", st_name))
  }
  
  eval_candidates <- which(
    df_state$Year == EVAL_YEAR &
      df_state$Epi_Week == 1L
  )
  if (length(eval_candidates) != 1L) {
    stop(sprintf(
      "Expected exactly one 2024 epidemiological week 1 for %s; found %d.",
      st_name, length(eval_candidates)
    ))
  }
  eval_start_idx <- eval_candidates
  
  eval_rows <- which(df_state$Year %in% 2024:2025)
  if (length(eval_rows) != 104L) {
    stop(sprintf(
      "Expected 104 evaluation weeks for %s; found %d.",
      st_name, length(eval_rows)
    ))
  }
  if (!identical(eval_rows, seq.int(eval_start_idx, nrow(df_state)))) {
    stop(sprintf(
      "The 2024-2025 evaluation period is not a continuous terminal block for %s.",
      st_name
    ))
  }
  
  st_train <- training_info %>% dplyr::filter(State == st_name)
  if (nrow(st_train) != 1L) stop(sprintf("Expected 1 training row for %s", st_name))
  
  use_log1p <- identical(st_train$Transform, "log1p")
  cons_lag  <- st_train$Consensus_lag_wk
  if (length(cons_lag) != 1L || !is.finite(cons_lag) || cons_lag < 0 || cons_lag != round(cons_lag)) {
    stop(sprintf("Invalid consensus lag for %s.", st_name))
  }
  cons_lag <- as.integer(cons_lag)
  
  ord_clim  <- parse_order(st_train$SARIMAX_order)
  ord_naive <- parse_order(st_train$Naive_order)
  
  hist_cases     <- df_state$Cases[1:(eval_start_idx - 1L)]
  hist_threshold <- as.numeric(stats::quantile(hist_cases, probs = OUTBREAK_PCTILE, na.rm = TRUE, names = FALSE))
  
  x_lag <- dplyr::lag(df_state[[CLIM_COL]], n = cons_lag)
  N     <- nrow(df_state)
  max_h <- max(HORIZONS)
  
  if (eval_start_idx <= max_h) {
    stop("Insufficient pre-evaluation observations for the maximum forecast horizon.")
  }
  
  # Common target period: origins begin max_h weeks before eval_start_idx so h=1..8 all cover 2024-2025
  origins <- seq.int(eval_start_idx - max_h, N - 1L)
  n_orig  <- length(origins)
  
  thr_cont <- floor(hist_threshold) + 0.5
  
  mk <- function() matrix(NA_real_, nrow = n_orig, ncol = length(HORIZONS))
  mat_sarimax     <- mk(); mat_sarima     <- mk(); mat_snaive <- mk(); mat_actual <- mk()
  mat_persist     <- mk()
  mat_sarimax_bc  <- mk(); mat_sarima_bc  <- mk()
  mat_sarimax_pex <- mk(); mat_sarima_pex <- mk()
  
  for (i in seq_along(origins)) {
    t0 <- origins[i]
    for (hi in seq_along(HORIZONS)) {
      target_t <- t0 + HORIZONS[hi]
      if (target_t >= eval_start_idx && target_t <= N) {
        mat_actual[i, hi]  <- df_state$Cases[target_t]
        mat_persist[i, hi] <- df_state$Cases[t0]
        if (target_t - SEASONAL_PERIOD >= 1L) {
          mat_snaive[i, hi] <- df_state$Cases[target_t - SEASONAL_PERIOD]
        }
      }
    }
  }
  
  fc_summary <- function(fc, h) {
    mu  <- as.numeric(fc$mean[h])
    sdv <- as.numeric(fc$upper[h, 1] - fc$mean[h])
    if (!is.finite(sdv) || sdv <= 0) sdv <- NA_real_
    if (use_log1p) {
      med <- max(0, expm1(mu))
      bc  <- if (is.finite(sdv)) max(0, expm1(mu + 0.5 * sdv^2)) else NA_real_
      pex <- if (is.finite(sdv)) 1 - stats::pnorm((log1p(thr_cont) - mu) / sdv) else NA_real_
    } else {
      med <- max(0, mu)
      bc  <- med
      pex <- if (is.finite(sdv)) 1 - stats::pnorm((thr_cont - mu) / sdv) else NA_real_
    }
    c(med = med, bc = bc, pex = pex)
  }
  
  fit_start <- cons_lag + 1L
  
  for (i in seq_along(origins)) {
    t0 <- origins[i]
    if (t0 < fit_start) next
    
    fit_idx <- seq.int(fit_start, t0)
    if (length(fit_idx) < MIN_VALID_OBS) next
    
    train_y_raw <- df_state$Cases[fit_idx]
    train_x     <- x_lag[fit_idx]
    
    if (any(!is.finite(train_y_raw)) ||
        any(!is.finite(train_x)) ||
        any(diff(df_state$week_idx[fit_idx]) != 1L)) {
      stop(sprintf("Non-contiguous or missing observations inside training window at origin %d for %s.", t0, st_name))
    }
    
    y_vec <- if (use_log1p) log1p(train_y_raw) else train_y_raw
    y_ts  <- ts(y_vec, frequency = SEASONAL_PERIOD)
    x_mat <- matrix(train_x, ncol = 1, dimnames = list(NULL, "SPI_lag"))
    
    # Future xreg for t0+1 .. t0+max_h:
    # Use observed SPI ONLY when spi_source_idx <= t0; beyond t0 substitute 0 (climatological normal).
    # If an already-occurred spi_source_idx (<= t0) is unavailable/invalid, withhold SARIMAX forecast.
    xreg_fut <- numeric(max_h)
    missing_observed_spi <- FALSE
    for (j in seq_len(max_h)) {
      spi_source_idx <- t0 + j - cons_lag
      if (spi_source_idx <= t0) {
        if (spi_source_idx < 1L || !is.finite(df_state[[CLIM_COL]][spi_source_idx])) {
          missing_observed_spi <- TRUE
          break
        }
        xreg_fut[j] <- df_state[[CLIM_COL]][spi_source_idx]
      } else {
        xreg_fut[j] <- 0.0
      }
    }
    
    fit_clim  <- if (!missing_observed_spi) safe_arima(y_ts, ord_clim, xreg = x_mat) else NULL
    fit_naive <- safe_arima(y_ts, ord_naive, xreg = NULL)
    
    xreg_fut_mat <- matrix(xreg_fut, ncol = 1, dimnames = list(NULL, "SPI_lag"))
    fc_clim  <- if (!is.null(fit_clim))  tryCatch(forecast::forecast(fit_clim,  h = max_h, xreg = xreg_fut_mat, level = 68.27), error = function(e) NULL) else NULL
    fc_naive <- if (!is.null(fit_naive)) tryCatch(forecast::forecast(fit_naive, h = max_h, level = 68.27), error = function(e) NULL) else NULL
    
    for (hi in seq_along(HORIZONS)) {
      h <- HORIZONS[hi]
      target_t <- t0 + h
      if (target_t >= eval_start_idx && target_t <= N) {
        if (!is.null(fc_clim)) {
          fs <- fc_summary(fc_clim, h)
          mat_sarimax[i, hi]     <- fs[["med"]]
          mat_sarimax_bc[i, hi]  <- fs[["bc"]]
          mat_sarimax_pex[i, hi] <- fs[["pex"]]
        }
        if (!is.null(fc_naive)) {
          fs <- fc_summary(fc_naive, h)
          mat_sarima[i, hi]      <- fs[["med"]]
          mat_sarima_bc[i, hi]   <- fs[["bc"]]
          mat_sarima_pex[i, hi]  <- fs[["pex"]]
        }
      }
    }
  }
  
  list(
    State           = st_name,
    cons_lag        = cons_lag,
    origins         = origins,
    eval_start_idx  = eval_start_idx,
    N               = N,
    hist_cases      = hist_cases,
    hist_threshold  = hist_threshold,
    mat_actual      = mat_actual,
    mat_sarimax     = mat_sarimax,
    mat_sarima      = mat_sarima,
    mat_snaive      = mat_snaive,
    mat_persist     = mat_persist,
    mat_sarimax_bc  = mat_sarimax_bc,
    mat_sarima_bc   = mat_sarima_bc,
    mat_sarimax_pex = mat_sarimax_pex,
    mat_sarima_pex  = mat_sarima_pex
  )
}

# ----------------------------------------------------------------------------
# 4. RUN ACROSS ALL STATES
# ----------------------------------------------------------------------------
eval_results   <- list()
multistep_rows <- list()

for (st in FOCAL_STATES) {
  message("Running rolling-origin evaluation (SARIMAX vs Climate-Naive SARIMA, h=1,2,4,8): ", st)
  df_state <- weekly %>% dplyr::filter(State == st) %>% dplyr::arrange(week_start_date)
  res <- rolling_origin_multistep(df_state, st, train_results)
  eval_results[[st]] <- res
  
  for (hi in seq_along(HORIZONS)) {
    h <- HORIZONS[hi]
    a   <- res$mat_actual[, hi]
    px  <- res$mat_sarimax[, hi]
    pn  <- res$mat_sarima[, hi]
    ps  <- res$mat_snaive[, hi]
    pp  <- res$mat_persist[, hi]
    pxb <- res$mat_sarimax_bc[, hi]
    
    mae_p    <- calc_mae(a, pp); rmse_p <- calc_rmse(a, pp)
    dm_mse_p <- safe_dm_test(a, pp, px, h = h, power = 2)
    mae_x    <- calc_mae(a, px); mae_n <- calc_mae(a, pn); mae_s <- calc_mae(a, ps)
    rmse_x   <- calc_rmse(a, px); rmse_n <- calc_rmse(a, pn); rmse_s <- calc_rmse(a, ps)
    mase_x   <- calc_mase(a, px, res$hist_cases)
    mase_n   <- calc_mase(a, pn, res$hist_cases)
    mase_s   <- calc_mase(a, ps, res$hist_cases)
    
    dm_mse <- safe_dm_test(a, pn, px, h = h, power = 2)
    dm_mae <- safe_dm_test(a, pn, px, h = h, power = 1)
    
    multistep_rows[[paste0(st, "_h", h)]] <- tibble::tibble(
      State                  = st,
      Horizon_wk             = h,
      Consensus_lag_wk       = res$cons_lag,
      SPI_fully_observed     = (h <= res$cons_lag),
      N_eval                 = sum(is.finite(a) & is.finite(px)),
      MAE_SARIMAX            = round(mae_x, 2),
      MAE_SARIMA_naive       = round(mae_n, 2),
      MAE_SNaive             = round(mae_s, 2),
      MAE_skill_vs_SARIMA    = round(100 * (mae_n - mae_x) / mae_n, 1),
      MAE_skill_vs_SNaive    = round(100 * (mae_s - mae_x) / mae_s, 1),
      RMSE_SARIMAX           = round(rmse_x, 2),
      RMSE_SARIMA_naive      = round(rmse_n, 2),
      RMSE_SNaive            = round(rmse_s, 2),
      RMSE_skill_vs_SARIMA   = round(100 * (rmse_n - rmse_x) / rmse_n, 1),
      RMSE_skill_vs_SNaive   = round(100 * (rmse_s - rmse_x) / rmse_s, 1),
      MASE_SARIMAX           = round(mase_x, 3),
      MASE_SARIMA_naive      = round(mase_n, 3),
      MASE_SNaive            = round(mase_s, 3),
      DM_MSE_stat            = round(dm_mse$stat, 3),
      DM_MSE_p               = signif(dm_mse$p, 4),
      DM_MAE_stat            = round(dm_mae$stat, 3),
      DM_MAE_p               = signif(dm_mae$p, 4),
      MAE_Persist            = round(mae_p, 2),
      RMSE_Persist           = round(rmse_p, 2),
      MAE_skill_vs_Persist   = round(100 * (mae_p - mae_x) / mae_p, 1),
      RMSE_skill_vs_Persist  = round(100 * (rmse_p - rmse_x) / rmse_p, 1),
      DM_MSE_p_vs_Persist    = signif(dm_mse_p$p, 4),
      MAE_SARIMAX_biascorr   = round(calc_mae(a, pxb), 2),
      RMSE_SARIMAX_biascorr  = round(calc_rmse(a, pxb), 2)
    )
  }
}

multistep_df <- dplyr::bind_rows(multistep_rows)
print(multistep_df, n = Inf, width = Inf)
readr::write_csv(multistep_df, file.path(TAB_DIR, "spi_table_s_multistep_horizons.csv"))

# ----------------------------------------------------------------------------
# 5. TABLE 4 (h = 1 PRIMARY FORECAST ACCURACY + EPISODE BENCHMARKS)
# ----------------------------------------------------------------------------
episode_bench_rows <- list()

table4 <- purrr::map_dfr(FOCAL_STATES, function(st) {
  res <- eval_results[[st]]
  target_idx_h1 <- res$origins + 1L
  eval_mask_h1  <- target_idx_h1 >= res$eval_start_idx & target_idx_h1 <= res$N
  
  a   <- res$mat_actual[eval_mask_h1, 1]
  px  <- alert_fc(res$mat_sarimax[eval_mask_h1, 1])
  pn  <- alert_fc(res$mat_sarima[eval_mask_h1, 1])
  ps  <- res$mat_snaive[eval_mask_h1, 1]
  pp  <- res$mat_persist[eval_mask_h1, 1]
  thr <- res$hist_threshold
  
  ep_x <- evaluate_episode_detection(a, px, thr, merge_gap = 0L)
  ep_n <- evaluate_episode_detection(a, pn, thr, merge_gap = 0L)
  ep_s <- evaluate_episode_detection(a, ps, thr, merge_gap = 0L)
  ep_p <- evaluate_episode_detection(a, pp, thr, merge_gap = 0L)
  ep_r <- random_alert_episode_null(a, ep_x$n_pred_red, thr, merge_gap = 0L)
  rand_p <- if (ep_x$n_episodes > 0) {
    (1 + sum(ep_r$rand_det_counts >= ep_x$n_detected)) / (1 + length(ep_r$rand_det_counts))
  } else NA_real_
  
  ep_sh <- shift_alert_episode_null(a, px, thr, merge_gap = 0L)
  shift_p <- if (length(ep_sh$det_counts) > 0) {
    (1 + sum(ep_sh$det_counts >= ep_x$n_detected)) / (1 + length(ep_sh$det_counts))
  } else NA_real_
  
  # 1-week gap merge sensitivity
  ep_x_m1 <- evaluate_episode_detection(a, px, thr, merge_gap = 1L)
  ep_n_m1 <- evaluate_episode_detection(a, pn, thr, merge_gap = 1L)
  ep_p_m1 <- evaluate_episode_detection(a, pp, thr, merge_gap = 1L)
  ep_r_m1 <- random_alert_episode_null(a, ep_x_m1$n_pred_red, thr, merge_gap = 1L)
  rand_p_m1 <- if (ep_x_m1$n_episodes > 0) {
    (1 + sum(ep_r_m1$rand_det_counts >= ep_x_m1$n_detected)) / (1 + length(ep_r_m1$rand_det_counts))
  } else NA_real_
  
  ep_sh_m1 <- shift_alert_episode_null(a, px, thr, merge_gap = 1L)
  shift_p_m1 <- if (length(ep_sh_m1$det_counts) > 0) {
    (1 + sum(ep_sh_m1$det_counts >= ep_x_m1$n_detected)) / (1 + length(ep_sh_m1$det_counts))
  } else NA_real_
  
  fmt_det <- function(e) if (e$n_episodes > 0) sprintf("%d/%d (%.1f%%)", e$n_detected, e$n_episodes, 100 * e$detection_rate) else "0/0"
  cp_txt  <- function(e) if (e$n_episodes > 0) { ci <- exact_binom_ci(e$n_detected, e$n_episodes); sprintf("%.3f-%.3f", ci[1], ci[2]) } else "\u2014"
  
  episode_bench_rows[[st]] <<- tibble::tibble(
    State                           = st,
    Episodes_strict                 = ep_x$n_episodes,
    Episodes_left_censored_excluded = ep_x$n_censored,
    SARIMAX_det_strict              = fmt_det(ep_x),
    SARIMAX_det_strict_CP           = cp_txt(ep_x),
    SARIMA_det_strict               = fmt_det(ep_n),
    SNaive_det_strict               = fmt_det(ep_s),
    Persistence_det_strict          = fmt_det(ep_p),
    Random_exp_strict               = sprintf("%.2f/%d (%.1f%%)", ep_r$exp_det, ep_x$n_episodes, 100 * ep_r$exp_rate),
    Random_p_strict                 = signif(rand_p, 4),
    Shift_null_exp_strict           = if (is.finite(ep_sh$exp_det)) sprintf("%.2f/%d", ep_sh$exp_det, ep_x$n_episodes) else "\u2014",
    Shift_null_p_strict             = signif(shift_p, 4),
    Episodes_merged1wk              = ep_x_m1$n_episodes,
    SARIMAX_det_m1wk                = fmt_det(ep_x_m1),
    SARIMAX_det_m1wk_CP             = cp_txt(ep_x_m1),
    SARIMA_det_m1wk                 = fmt_det(ep_n_m1),
    Persistence_det_m1wk            = fmt_det(ep_p_m1),
    Random_exp_m1wk                 = sprintf("%.2f/%d (%.1f%%)", ep_r_m1$exp_det, ep_x_m1$n_episodes, 100 * ep_r_m1$exp_rate),
    Random_p_m1wk                   = signif(rand_p_m1, 4),
    Shift_null_p_m1wk               = signif(shift_p_m1, 4)
  )
  
  h1_row <- multistep_df %>% dplyr::filter(State == st, Horizon_wk == 1L)
  lead_text <- if (is.na(ep_x$median_lead)) "\u2014" else sprintf("%.1f (%.1f\u2013%.1f)", ep_x$median_lead, ep_x$q1_lead, ep_x$q3_lead)
  lead_near_text <- if (is.na(ep_x$median_lead_nearest)) "\u2014" else
    sprintf("%.1f (%.1f\u2013%.1f)", ep_x$median_lead_nearest, ep_x$q1_lead_nearest, ep_x$q3_lead_nearest)
  
  tibble::tibble(
    State                    = st,
    MAE_SARIMAX              = h1_row$MAE_SARIMAX,
    MAE_SARIMA_naive         = h1_row$MAE_SARIMA_naive,
    MAE_SNaive               = h1_row$MAE_SNaive,
    MAE_Persist              = h1_row$MAE_Persist,
    MAE_skill_vs_SARIMA      = h1_row$MAE_skill_vs_SARIMA,
    MAE_skill_vs_Persist     = h1_row$MAE_skill_vs_Persist,
    RMSE_SARIMAX             = h1_row$RMSE_SARIMAX,
    RMSE_SARIMA_naive        = h1_row$RMSE_SARIMA_naive,
    RMSE_SNaive              = h1_row$RMSE_SNaive,
    RMSE_Persist             = h1_row$RMSE_Persist,
    RMSE_skill_vs_SARIMA     = h1_row$RMSE_skill_vs_SARIMA,
    RMSE_skill_vs_Persist    = h1_row$RMSE_skill_vs_Persist,
    MASE_SARIMAX             = h1_row$MASE_SARIMAX,
    MASE_SARIMA_naive        = h1_row$MASE_SARIMA_naive,
    DM_MSE_p                 = h1_row$DM_MSE_p,
    Episodes_det             = sprintf("%d/%d", ep_x$n_detected, ep_x$n_episodes),
    Detection_pct            = ifelse(is.na(ep_x$detection_rate), "\u2014", sprintf("%.1f%%", 100 * ep_x$detection_rate)),
    Lead_earliest_median_IQR = lead_text,
    Lead_nearest_median_IQR  = lead_near_text
  )
})

episode_bench_df <- dplyr::bind_rows(episode_bench_rows)
print(table4, width = Inf)
print(episode_bench_df, width = Inf)
readr::write_csv(table4, file.path(TAB_DIR, "spi_table4_forecast_evaluation.csv"))
readr::write_csv(episode_bench_df, file.path(TAB_DIR, "spi_table_s_episode_benchmarks.csv"))

# ----------------------------------------------------------------------------
# 6. FORECAST PANEL FIGURES (Observed, SARIMAX, Climate-Naive SARIMA, SNaive)
# ----------------------------------------------------------------------------
plot_forecast_panel <- function(states, panel_letters, filename) {
  panels <- lapply(seq_along(states), function(i) {
    st  <- states[i]
    res <- eval_results[[st]]
    target_idx <- res$origins + 1L
    keep <- target_idx >= res$eval_start_idx & target_idx <= res$N
    
    df <- tibble::tibble(
      week           = target_idx[keep],
      Observed       = res$mat_actual[keep, 1],
      SARIMAX_SPI4   = res$mat_sarimax[keep, 1],
      SARIMA_naive   = res$mat_sarima[keep, 1],
      Seasonal_naive = res$mat_snaive[keep, 1]
    ) %>% tidyr::pivot_longer(-week, names_to = "series", values_to = "value")
    
    ggplot2::ggplot(df, ggplot2::aes(x = week, y = value, color = series, linetype = series)) +
      ggplot2::geom_line(linewidth = 0.55, na.rm = TRUE) +
      ggplot2::labs(title = sprintf("(%s) %s", panel_letters[i], st),
                    x = "Evaluation week", y = "Weekly cases", color = NULL, linetype = NULL) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(legend.position = if (i == length(states)) "right" else "none")
  })
  
  combined <- patchwork::wrap_plots(panels, ncol = length(states))
  ggplot2::ggsave(file.path(FIG_DIR, filename), combined, width = 14, height = 3.5, dpi = 300, bg = "white")
  cat("Saved figure panel to:", file.path(FIG_DIR, filename), "\n")
}

plot_forecast_panel(c("Ondo", "Ebonyi", "Edo"), c("A", "B", "C"), "fig7_spi_rolling_forecast_southern.png")
plot_forecast_panel(c("Bauchi", "Taraba", "Plateau"), c("A", "B", "C"), "fig8_spi_rolling_forecast_northern.png")

# ----------------------------------------------------------------------------
# 7. TABLE 5: ALERT VALIDATION (EXACT CLOPPER-PEARSON + CIRCULAR BLOCK BOOT)
# ----------------------------------------------------------------------------
bb_txt <- function(lo, hi) {
  ifelse(is.na(lo) | is.na(hi) | (lo == hi), "n/a (degenerate)", sprintf("%.3f-%.3f", lo, hi))
}

auc_rows <- list()

table5_spi <- purrr::map_dfr(FOCAL_STATES, function(st) {
  res <- eval_results[[st]]
  target_idx_h1 <- res$origins + 1L
  eval_mask_h1  <- target_idx_h1 >= res$eval_start_idx & target_idx_h1 <= res$N
  
  a       <- res$mat_actual[eval_mask_h1, 1]
  px_cont <- res$mat_sarimax[eval_mask_h1, 1]
  px      <- alert_fc(px_cont)
  pp      <- res$mat_persist[eval_mask_h1, 1]
  
  hist_thresholds <- stats::quantile(res$hist_cases, probs = c(0.50, 0.75, 0.95), na.rm = TRUE, names = FALSE)
  names(hist_thresholds) <- c("50%", "75%", "95%")
  
  alert_class <- classify_alert(px, hist_thresholds)
  bt  <- alert_metrics_with_cis(a, px, red_threshold = hist_thresholds[["95%"]], R = BOOT_R)
  btp <- alert_metrics_with_cis(a, pp, red_threshold = hist_thresholds[["95%"]], R = 200L)
  ep  <- evaluate_episode_detection(a, px, res$hist_threshold, merge_gap = 0L)
  
  y_red <- a > hist_thresholds[["95%"]]
  auc_rows[[st]] <<- tibble::tibble(
    State               = st,
    n_red               = sum(y_red, na.rm = TRUE),
    AUC_SARIMAX         = auc_fn(px_cont, y_red),
    AUC_SARIMA          = auc_fn(res$mat_sarima[eval_mask_h1, 1], y_red),
    AUC_SNaive          = auc_fn(res$mat_snaive[eval_mask_h1, 1], y_red),
    AUC_Persist         = auc_fn(pp, y_red),
    AUC_SARIMAX_pexceed = auc_fn(res$mat_sarimax_pex[eval_mask_h1, 1], y_red),
    AUC_SARIMA_pexceed  = auc_fn(res$mat_sarima_pex[eval_mask_h1, 1], y_red)
  )
  
  lead_text <- if (is.na(ep$median_lead)) "\u2014" else sprintf("%.1f (%.1f\u2013%.1f)", ep$median_lead, ep$q1_lead, ep$q3_lead)
  tier_note <- if (hist_thresholds[["50%"]] == hist_thresholds[["75%"]]) "Yellow collapsed (q50=q75)" else "4 tiers active"
  
  tibble::tibble(
    State               = st,
    threshold_50        = hist_thresholds[["50%"]],
    threshold_75        = hist_thresholds[["75%"]],
    threshold_95        = hist_thresholds[["95%"]],
    sensitivity         = round(bt$sensitivity, 3),
    sens_CP_CI          = sprintf("%.3f-%.3f", bt$sens_cp_lo, bt$sens_cp_hi),
    sens_BB_CI          = bb_txt(bt$sens_bb_lo, bt$sens_bb_hi),
    ppv                 = round(bt$ppv, 3),
    ppv_CP_CI           = ifelse(is.na(bt$ppv_cp_lo), "\u2014", sprintf("%.3f-%.3f", bt$ppv_cp_lo, bt$ppv_cp_hi)),
    ppv_BB_CI           = ifelse(is.na(bt$ppv_bb_lo), "\u2014", bb_txt(bt$ppv_bb_lo, bt$ppv_bb_hi)),
    specificity         = round(bt$specificity, 3),
    spec_CP_CI          = sprintf("%.3f-%.3f", bt$spec_cp_lo, bt$spec_cp_hi),
    spec_BB_CI          = bb_txt(bt$spec_bb_lo, bt$spec_bb_hi),
    n_actual_red        = bt$n_actual_red,
    n_predicted_red     = bt$n_predicted_red,
    persist_sensitivity = round(btp$sensitivity, 3),
    persist_ppv         = round(btp$ppv, 3),
    persist_specificity = round(btp$specificity, 3),
    Lead_median_IQR     = lead_text,
    green_n             = sum(alert_class == "Green", na.rm = TRUE),
    yellow_n            = sum(alert_class == "Yellow", na.rm = TRUE),
    orange_n            = sum(alert_class == "Orange", na.rm = TRUE),
    red_n               = sum(alert_class == "Red", na.rm = TRUE),
    tier_note           = tier_note,
    alert_status        = bt$status,
    ci_note             = "CP intervals treat weeks as independent (Red weeks cluster in episodes): conditional/optimistic"
  )
})

auc_df <- dplyr::bind_rows(auc_rows)
print(auc_df, width = Inf)
readr::write_csv(auc_df, file.path(TAB_DIR, "spi_table_s_alert_auc.csv"))

print(table5_spi, width = Inf)
readr::write_csv(table5_spi, file.path(TAB_DIR, "spi_table5_alert_validation.csv"))

saveRDS(
  list(table4 = table4, table5_spi = table5_spi, multistep = multistep_df,
       episode_bench = episode_bench_df, auc = auc_df, eval_results = eval_results),
  file.path(OUT_DIR, "spi_complete_forecast_alert_analysis.rds")
)

cat("\nStage 005 complete: multi-horizon SARIMAX vs Naive SARIMA + DM tests, episode benchmarks, and exact/bootstrap CIs saved.\n")

