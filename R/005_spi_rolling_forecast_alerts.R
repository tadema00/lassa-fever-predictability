# ============================================================================
# R/005_spi_rolling_forecast_alerts.R
# Rolling-origin out-of-sample evaluation (2024-2025, 104 weeks) comparing
# SPI-4-informed SARIMAX vs. Climate-Naive SARIMA (+ 52-week Seasonal Naive)
# at horizons h = 1, 2, 4, 8 weeks, with Diebold-Mariano tests, episode
# detection benchmarks (SARIMA, Seasonal Naive, Random-Alert Null, 1-wk gap
# merge sensitivity), and Clopper-Pearson + circular block-bootstrap CIs.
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
  library(boot)
  library(patchwork)
})

HAS_SURVEILLANCE <- requireNamespace("surveillance", quietly = TRUE)

# ----------------------------------------------------------------------------
# 1. LOAD DATA AND TRAINING-STAGE DECISIONS (FROM 004)
# ----------------------------------------------------------------------------
prepped       <- readRDS(file.path(OUT_DIR, "prepared_data.rds"))
weekly        <- prepped$weekly
train_results <- readRDS(file.path(OUT_DIR, "spi_training_models_results.rds"))

SPI_SCALE       <- 4
CLIM_COL        <- paste0("SPI_", SPI_SCALE)
SEASONAL_PERIOD <- 52
EVAL_YEAR       <- 2024
HORIZONS        <- c(1L, 2L, 4L, 8L)
MAX_LEAD        <- 4L
OUTBREAK_PCTILE <- 0.95
BOOT_R          <- 2000L
RAND_PERM_R     <- 2000L
MIN_VALID_OBS   <- 104L

# ----------------------------------------------------------------------------
# 2. HELPER FUNCTIONS
# ----------------------------------------------------------------------------
parse_order <- function(order_str) {
  if (is.na(order_str) || !is.character(order_str)) {
    return(list(order = c(1, 0, 1), seasonal = c(1, 0, 1)))
  }
  nums <- as.numeric(unlist(regmatches(order_str, gregexpr("[0-9]+", order_str))))
  if (length(nums) < 6) stop(sprintf("Failed to parse order string: '%s'", order_str))
  list(order = c(nums[1], nums[2], nums[3]), seasonal = c(nums[4], nums[5], nums[6]))
}

safe_arima <- function(y_ts, ord_list, xreg = NULL) {
  fit <- tryCatch(
    withCallingHandlers(
      forecast::Arima(
        y = y_ts,
        order = ord_list$order,
        seasonal = list(order = ord_list$seasonal, period = SEASONAL_PERIOD),
        xreg = xreg,
        include.drift = FALSE,
        method = "ML"
      ),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    fit <- tryCatch(
      withCallingHandlers(
        forecast::Arima(
          y = y_ts,
          order = ord_list$order,
          seasonal = list(order = ord_list$seasonal, period = SEASONAL_PERIOD),
          xreg = xreg,
          include.drift = FALSE,
          method = "CSS-ML"
        ),
        warning = function(w) invokeRestart("muffleWarning")
      ),
      error = function(e) NULL
    )
  }
  fit
}

calc_mae  <- function(a, p) { ok <- is.finite(a) & is.finite(p); if (!any(ok)) NA_real_ else mean(abs(a[ok] - p[ok])) }
calc_rmse <- function(a, p) { ok <- is.finite(a) & is.finite(p); if (!any(ok)) NA_real_ else sqrt(mean((a[ok] - p[ok])^2)) }

calc_mase <- function(a, p, train_y, season = 52) {
  ok <- is.finite(a) & is.finite(p)
  if (!any(ok) || length(train_y) <= season) return(NA_real_)
  scale <- mean(abs(diff(train_y, lag = season)), na.rm = TRUE)
  if (is.na(scale) || scale == 0) return(NA_real_)
  mean(abs(a[ok] - p[ok])) / scale
}

safe_dm_test <- function(actual, pred_ref, pred_alt, h = 1L, power = 2) {
  ok <- is.finite(actual) & is.finite(pred_ref) & is.finite(pred_alt)
  if (sum(ok) < 20) return(list(stat = NA_real_, p = NA_real_))
  e_ref <- actual[ok] - pred_ref[ok]
  e_alt <- actual[ok] - pred_alt[ok]
  if (sd(abs(e_ref)^power - abs(e_alt)^power) < 1e-12) {
    return(list(stat = 0, p = 1.0))
  }
  res <- tryCatch(
    withCallingHandlers(
      forecast::dm.test(e_ref, e_alt, alternative = "two.sided", h = h, power = power),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) NULL
  )
  if (is.null(res)) list(stat = NA_real_, p = NA_real_)
  else list(stat = as.numeric(res$statistic), p = as.numeric(res$p.value))
}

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
  actual_red <- actual_red[ok]; predicted_red <- predicted_red[ok]
  TP <- sum(actual_red & predicted_red)
  FP <- sum(!actual_red & predicted_red)
  FN <- sum(actual_red & !predicted_red)
  TN <- sum(!actual_red & !predicted_red)
  
  tibble(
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

# Circular block bootstrap + exact Clopper-Pearson binomial 95% CIs
alert_metrics_with_cis <- function(actual, predicted, red_threshold,
                                   R = BOOT_R, block_length = 8L) {
  ok <- is.finite(actual) & is.finite(predicted)
  actual <- actual[ok]; predicted <- predicted[ok]
  n <- length(actual)
  if (n == 0) {
    return(tibble(
      sensitivity = NA_real_, sens_cp_lo = NA_real_, sens_cp_hi = NA_real_,
      sens_bb_lo = NA_real_, sens_bb_hi = NA_real_,
      ppv = NA_real_, ppv_cp_lo = NA_real_, ppv_cp_hi = NA_real_,
      ppv_bb_lo = NA_real_, ppv_bb_hi = NA_real_,
      specificity = NA_real_, spec_cp_lo = NA_real_, spec_cp_hi = NA_real_,
      spec_bb_lo = NA_real_, spec_bb_hi = NA_real_,
      n_actual_red = 0L, n_predicted_red = 0L, status = "No valid forecasts"
    ))
  }
  
  actual_red    <- actual > red_threshold
  predicted_red <- predicted > red_threshold
  pt            <- binary_metrics(actual_red, predicted_red)
  n_actual_red  <- pt$TP + pt$FN
  n_pred_red    <- pt$TP + pt$FP
  
  status <- dplyr::case_when(
    n_actual_red < 5 ~ sprintf("Low event count (n=%d Red weeks); classify with caution", n_actual_red),
    n_pred_red == 0  ~ "No predicted Red alerts; PPV undefined",
    TRUE ~ "Estimable"
  )
  
  # Exact Clopper-Pearson binomial CIs
  sens_cp <- exact_binom_ci(pt$TP, pt$TP + pt$FN)
  ppv_cp  <- exact_binom_ci(pt$TP, pt$TP + pt$FP)
  spec_cp <- exact_binom_ci(pt$TN, pt$TN + pt$FP)
  
  # Circular block bootstrap (eliminates boundary underweighting)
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
    as.numeric(quantile(x, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE, type = 6))
  }
  sens_bb <- safe_q(boot_mat[, "sensitivity"])
  ppv_bb  <- safe_q(boot_mat[, "ppv"])
  spec_bb <- safe_q(boot_mat[, "specificity"])
  
  tibble(
    sensitivity = pt$sensitivity,
    sens_cp_lo = sens_cp[1], sens_cp_hi = sens_cp[2],
    sens_bb_lo = sens_bb[1], sens_bb_hi = sens_bb[2],
    ppv = pt$ppv,
    ppv_cp_lo = ppv_cp[1], ppv_cp_hi = ppv_cp[2],
    ppv_bb_lo = ppv_bb[1], ppv_bb_hi = ppv_bb[2],
    specificity = pt$specificity,
    spec_cp_lo = spec_cp[1], spec_cp_hi = spec_cp[2],
    spec_bb_lo = spec_bb[1], spec_bb_hi = spec_bb[2],
    n_actual_red = n_actual_red,
    n_predicted_red = n_pred_red,
    status = status
  )
}

# Episode identification with optional gap-merging (merge_gap = 0 strict, 1 merges 1-wk dips)
identify_episodes <- function(x, threshold, merge_gap = 0L) {
  exceed <- is.finite(x) & x > threshold
  if (!any(exceed)) {
    return(tibble(episode = integer(), start = integer(), end = integer(), duration = integer()))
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
  tibble(episode = seq_along(starts), start = starts, end = ends, duration = ends - starts + 1L)
}

# Episode-level detection (first qualifying alert in 4-week pre-onset window)
evaluate_episode_detection <- function(actual_vec, pred_vec, threshold,
                                       max_lead = MAX_LEAD, merge_gap = 0L) {
  ok <- is.finite(actual_vec) & is.finite(pred_vec)
  a  <- actual_vec[ok]
  p  <- pred_vec[ok]
  pred_red <- p > threshold
  episodes <- identify_episodes(a, threshold, merge_gap = merge_gap)
  n_ep     <- nrow(episodes)
  detected <- logical(n_ep)
  lead_first <- numeric(0)
  
  if (n_ep > 0) {
    for (j in seq_len(n_ep)) {
      onset <- episodes$start[j]
      if (onset <= 1) { detected[j] <- FALSE; next }
      sw <- max(1L, onset - max_lead)
      ew <- onset - 1L
      w_alerts <- which(pred_red[sw:ew]) + sw - 1L
      if (length(w_alerts) > 0) {
        detected[j] <- TRUE
        # First qualifying alert in 4-week window (matches Table 4 footnote)
        lead_first  <- c(lead_first, onset - min(w_alerts))
      } else {
        detected[j] <- FALSE
      }
    }
  }
  
  n_det <- sum(detected)
  list(
    n_episodes     = n_ep,
    n_detected     = n_det,
    detection_rate = if (n_ep > 0) n_det / n_ep else NA_real_,
    median_lead    = if (length(lead_first) > 0) median(lead_first) else NA_real_,
    q1_lead        = if (length(lead_first) > 0) as.numeric(quantile(lead_first, 0.25)) else NA_real_,
    q3_lead        = if (length(lead_first) > 0) as.numeric(quantile(lead_first, 0.75)) else NA_real_,
    n_pred_red     = sum(pred_red),
    episodes       = episodes
  )
}

# Random-alert null benchmark matched to observed Red-alert count (Reviewer 1 #3)
random_alert_episode_null <- function(actual_vec, n_alerts, threshold,
                                      max_lead = MAX_LEAD, merge_gap = 0L, R = RAND_PERM_R) {
  ok <- is.finite(actual_vec)
  a  <- actual_vec[ok]
  n  <- length(a)
  episodes <- identify_episodes(a, threshold, merge_gap = merge_gap)
  n_ep <- nrow(episodes)
  if (n_ep == 0 || n_alerts == 0) {
    return(list(exp_det = 0, exp_rate = if (n_ep > 0) 0 else NA_real_, rand_det_counts = rep(0L, R)))
  }
  
  set.seed(SEED_RESAMPLING)
  det_counts <- integer(R)
  for (r in seq_len(R)) {
    rand_red <- logical(n)
    rand_red[sample.int(n, size = min(n_alerts, n), replace = FALSE)] <- TRUE
    d <- 0L
    for (j in seq_len(n_ep)) {
      onset <- episodes$start[j]
      if (onset <= 1) next
      sw <- max(1L, onset - max_lead)
      ew <- onset - 1L
      if (any(rand_red[sw:ew])) d <- d + 1L
    }
    det_counts[r] <- d
  }
  list(
    exp_det  = mean(det_counts),
    exp_rate = mean(det_counts) / n_ep,
    rand_det_counts = det_counts
  )
}

# ----------------------------------------------------------------------------
# 3. ROLLING-ORIGIN EVALUATION (h = 1, 2, 4, 8; SARIMAX vs Naive SARIMA vs SNaive)
# ----------------------------------------------------------------------------
rolling_origin_multistep <- function(df_state, st_name, training_info) {
  df_state <- df_state %>% arrange(week_idx)
  eval_candidates <- which(df_state$Year == EVAL_YEAR & df_state$Epi_Week == 1)
  eval_start_idx  <- if (length(eval_candidates) > 0) eval_candidates[1] else max(1L, nrow(df_state) - 103L)
  
  st_train <- training_info %>% filter(State == st_name)
  if (nrow(st_train) != 1) stop(sprintf("Expected 1 training row for %s", st_name))
  
  use_log1p  <- identical(st_train$Transform, "log1p")
  cons_lag   <- as.integer(st_train$Consensus_lag_wk)
  ord_clim   <- parse_order(st_train$SARIMAX_order)
  ord_naive  <- parse_order(st_train$Naive_order)
  
  hist_cases     <- df_state$Cases[1:(eval_start_idx - 1)]
  hist_threshold <- as.numeric(quantile(hist_cases, probs = OUTBREAK_PCTILE, na.rm = TRUE, names = FALSE))
  
  x_lag <- dplyr::lag(df_state[[CLIM_COL]], n = cons_lag)
  N     <- nrow(df_state)
  
  # Origins: from (eval_start_idx - 1) through (N - 1) so origin t0 forecasts t0 + h
  max_h      <- max(HORIZONS)
  origins    <- seq(eval_start_idx - 1L, N - 1L)
  n_orig     <- length(origins)
  
  # Store forecast matrices [origin_idx, horizon_idx]
  mat_sarimax <- matrix(NA_real_, nrow = n_orig, ncol = length(HORIZONS))
  mat_sarima  <- matrix(NA_real_, nrow = n_orig, ncol = length(HORIZONS))
  mat_snaive  <- matrix(NA_real_, nrow = n_orig, ncol = length(HORIZONS))
  mat_actual  <- matrix(NA_real_, nrow = n_orig, ncol = length(HORIZONS))
  
  for (i in seq_along(origins)) {
    t0 <- origins[i]
    
    train_y_raw <- df_state$Cases[1:t0]
    train_x     <- x_lag[1:t0]
    valid       <- is.finite(train_y_raw) & is.finite(train_x)
    
    if (sum(valid) >= MIN_VALID_OBS) {
      y_vec <- if (use_log1p) log1p(train_y_raw[valid]) else train_y_raw[valid]
      y_ts  <- ts(y_vec, frequency = SEASONAL_PERIOD)
      x_mat <- matrix(train_x[valid], ncol = 1, dimnames = list(NULL, "SPI_lag"))
      
      fit_clim  <- safe_arima(y_ts, ord_clim,  xreg = x_mat)
      fit_naive <- safe_arima(y_ts, ord_naive, xreg = NULL)
      
      # Future xreg vector for steps t0+1 .. t0+max_h:
      # Use observed SPI_4 at (t0 + j - cons_lag) ONLY when (t0 + j - cons_lag) <= t0 (no leakage).
      # Beyond cons_lag steps ahead (if any), substitute climatological normal SPI = 0.
      xreg_fut <- numeric(max_h)
      for (j in seq_len(max_h)) {
        spi_source_idx <- t0 + j - cons_lag
        if (spi_source_idx >= 1L && spi_source_idx <= t0 && is.finite(df_state[[CLIM_COL]][spi_source_idx])) {
          xreg_fut[j] <- df_state[[CLIM_COL]][spi_source_idx]
        } else {
          xreg_fut[j] <- 0.0
        }
      }
      xreg_fut_mat <- matrix(xreg_fut, ncol = 1, dimnames = list(NULL, "SPI_lag"))
      
      fc_clim  <- if (!is.null(fit_clim))  tryCatch(forecast::forecast(fit_clim,  h = max_h, xreg = xreg_fut_mat), error = function(e) NULL) else NULL
      fc_naive <- if (!is.null(fit_naive)) tryCatch(forecast::forecast(fit_naive, h = max_h), error = function(e) NULL) else NULL
      
      for (hi in seq_along(HORIZONS)) {
        h <- HORIZONS[hi]
        target_t <- t0 + h
        if (target_t <= N) {
          mat_actual[i, hi] <- df_state$Cases[target_t]
          if (!is.null(fc_clim)) {
            raw_m <- as.numeric(fc_clim$mean[h])
            mat_sarimax[i, hi] <- if (use_log1p) max(0, expm1(raw_m)) else max(0, raw_m)
          }
          if (!is.null(fc_naive)) {
            raw_n <- as.numeric(fc_naive$mean[h])
            mat_sarima[i, hi]  <- if (use_log1p) max(0, expm1(raw_n)) else max(0, raw_n)
          }
          if (target_t - SEASONAL_PERIOD >= 1L) {
            mat_snaive[i, hi] <- df_state$Cases[target_t - SEASONAL_PERIOD]
          }
        }
      }
    }
  }
  
  list(
    State          = st_name,
    cons_lag       = cons_lag,
    eval_idx       = seq(eval_start_idx, N),
    hist_cases     = hist_cases,
    hist_threshold = hist_threshold,
    mat_actual     = mat_actual,
    mat_sarimax    = mat_sarimax,
    mat_sarima     = mat_sarima,
    mat_snaive     = mat_snaive
  )
}

# ----------------------------------------------------------------------------
# 4. RUN ACROSS ALL STATES
# ----------------------------------------------------------------------------
eval_results <- list()
multistep_rows <- list()

for (st in FOCAL_STATES) {
  message("Running rolling-origin evaluation (SARIMAX vs Climate-Naive SARIMA, h=1,2,4,8): ", st)
  df_state <- weekly %>% filter(State == st) %>% arrange(week_idx)
  res <- rolling_origin_multistep(df_state, st, train_results)
  eval_results[[st]] <- res
  
  for (hi in seq_along(HORIZONS)) {
    h <- HORIZONS[hi]
    a  <- res$mat_actual[, hi]
    px <- res$mat_sarimax[, hi]
    pn <- res$mat_sarima[, hi]
    ps <- res$mat_snaive[, hi]
    
    mae_x <- calc_mae(a, px); mae_n <- calc_mae(a, pn); mae_s <- calc_mae(a, ps)
    rmse_x <- calc_rmse(a, px); rmse_n <- calc_rmse(a, pn); rmse_s <- calc_rmse(a, ps)
    mase_x <- calc_mase(a, px, res$hist_cases); mase_n <- calc_mase(a, pn, res$hist_cases); mase_s <- calc_mase(a, ps, res$hist_cases)
    
    dm_mse <- safe_dm_test(a, pn, px, h = h, power = 2)
    dm_mae <- safe_dm_test(a, pn, px, h = h, power = 1)
    
    multistep_rows[[paste0(st, "_h", h)]] <- tibble(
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
      DM_MAE_p               = signif(dm_mae$p, 4)
    )
  }
}

multistep_df <- bind_rows(multistep_rows)
print(multistep_df, n = Inf, width = Inf)
write_csv(multistep_df, file.path(TAB_DIR, "spi_table_s_multistep_horizons.csv"))

# ----------------------------------------------------------------------------
# 5. TABLE 4 (h = 1 PRIMARY FORECAST ACCURACY + EPISODE BENCHMARKS)
# ----------------------------------------------------------------------------
episode_bench_rows <- list()

table4 <- map_dfr(FOCAL_STATES, function(st) {
  res <- eval_results[[st]]
  a  <- res$mat_actual[, 1]
  px <- res$mat_sarimax[, 1]
  pn <- res$mat_sarima[, 1]
  ps <- res$mat_snaive[, 1]
  
  ep_x <- evaluate_episode_detection(a, px, res$hist_threshold, merge_gap = 0L)
  ep_n <- evaluate_episode_detection(a, pn, res$hist_threshold, merge_gap = 0L)
  ep_s <- evaluate_episode_detection(a, ps, res$hist_threshold, merge_gap = 0L)
  ep_r <- random_alert_episode_null(a, ep_x$n_pred_red, res$hist_threshold, merge_gap = 0L)
  rand_p <- if (ep_x$n_episodes > 0) mean(ep_r$rand_det_counts >= ep_x$n_detected) else NA_real_
  
  # 1-week gap merge sensitivity (Reviewer 1 #3)
  ep_x_m1 <- evaluate_episode_detection(a, px, res$hist_threshold, merge_gap = 1L)
  ep_n_m1 <- evaluate_episode_detection(a, pn, res$hist_threshold, merge_gap = 1L)
  ep_r_m1 <- random_alert_episode_null(a, ep_x_m1$n_pred_red, res$hist_threshold, merge_gap = 1L)
  
  episode_bench_rows[[st]] <<- tibble(
    State = st,
    Episodes_strict = ep_x$n_episodes,
    SARIMAX_det_strict = sprintf("%d/%d (%.1f%%)", ep_x$n_detected, ep_x$n_episodes, 100 * ep_x$detection_rate),
    SARIMA_det_strict  = sprintf("%d/%d (%.1f%%)", ep_n$n_detected, ep_n$n_episodes, 100 * ep_n$detection_rate),
    SNaive_det_strict  = sprintf("%d/%d (%.1f%%)", ep_s$n_detected, ep_s$n_episodes, 100 * ep_s$detection_rate),
    Random_exp_strict  = sprintf("%.2f/%d (%.1f%%)", ep_r$exp_det, ep_x$n_episodes, 100 * ep_r$exp_rate),
    Random_p_strict    = signif(rand_p, 4),
    Episodes_merged1wk = ep_x_m1$n_episodes,
    SARIMAX_det_m1wk   = sprintf("%d/%d (%.1f%%)", ep_x_m1$n_detected, ep_x_m1$n_episodes, 100 * ep_x_m1$detection_rate),
    SARIMA_det_m1wk    = sprintf("%d/%d (%.1f%%)", ep_n_m1$n_detected, ep_n_m1$n_episodes, 100 * ep_n_m1$detection_rate),
    Random_exp_m1wk    = sprintf("%.2f/%d (%.1f%%)", ep_r_m1$exp_det, ep_x_m1$n_episodes, 100 * ep_r_m1$exp_rate)
  )
  
  h1_row <- multistep_df %>% filter(State == st, Horizon_wk == 1L)
  lead_text <- if (is.na(ep_x$median_lead)) "\u2014" else sprintf("%.1f (%.1f\u2013%.1f)", ep_x$median_lead, ep_x$q1_lead, ep_x$q3_lead)
  
  tibble(
    State                = st,
    MAE_SARIMAX          = h1_row$MAE_SARIMAX,
    MAE_SARIMA_naive     = h1_row$MAE_SARIMA_naive,
    MAE_SNaive           = h1_row$MAE_SNaive,
    MAE_skill_vs_SARIMA  = h1_row$MAE_skill_vs_SARIMA,
    RMSE_SARIMAX         = h1_row$RMSE_SARIMAX,
    RMSE_SARIMA_naive    = h1_row$RMSE_SARIMA_naive,
    RMSE_SNaive          = h1_row$RMSE_SNaive,
    RMSE_skill_vs_SARIMA = h1_row$RMSE_skill_vs_SARIMA,
    MASE_SARIMAX         = h1_row$MASE_SARIMAX,
    MASE_SARIMA_naive    = h1_row$MASE_SARIMA_naive,
    DM_MSE_p             = h1_row$DM_MSE_p,
    Episodes_det         = sprintf("%d/%d", ep_x$n_detected, ep_x$n_episodes),
    Detection_pct        = ifelse(is.na(ep_x$detection_rate), "\u2014", sprintf("%.1f%%", 100 * ep_x$detection_rate)),
    Lead_median_IQR      = lead_text
  )
})

episode_bench_df <- bind_rows(episode_bench_rows)
print(table4, width = Inf)
print(episode_bench_df, width = Inf)
write_csv(table4, file.path(TAB_DIR, "spi_table4_forecast_evaluation.csv"))
write_csv(episode_bench_df, file.path(TAB_DIR, "spi_table_s_episode_benchmarks.csv"))

# ----------------------------------------------------------------------------
# 6. FORECAST PANEL FIGURES (Observed, SARIMAX, Climate-Naive SARIMA, SNaive)
# ----------------------------------------------------------------------------
plot_forecast_panel <- function(states, panel_letters, filename) {
  panels <- lapply(seq_along(states), function(i) {
    st  <- states[i]
    res <- eval_results[[st]]
    df  <- tibble(
      week          = res$eval_idx,
      Observed      = res$mat_actual[, 1],
      SARIMAX_SPI4  = res$mat_sarimax[, 1],
      SARIMA_naive  = res$mat_sarima[, 1],
      Seasonal_naive = res$mat_snaive[, 1]
    ) %>% pivot_longer(-week, names_to = "series", values_to = "value")
    
    ggplot(df, aes(x = week, y = value, color = series, linetype = series)) +
      geom_line(linewidth = 0.55, na.rm = TRUE) +
      labs(title = sprintf("(%s) %s", panel_letters[i], st),
           x = "Evaluation week", y = "Weekly cases", color = NULL, linetype = NULL) +
      theme_minimal(base_size = 10) +
      theme(legend.position = if (i == length(states)) "right" else "none")
  })
  
  combined <- patchwork::wrap_plots(panels, ncol = length(states))
  ggsave(file.path(FIG_DIR, filename), combined, width = 14, height = 3.5, dpi = 300, bg = "white")
  cat("Saved figure panel to:", file.path(FIG_DIR, filename), "\n")
}

plot_forecast_panel(c("Ondo", "Ebonyi", "Edo"), c("A", "B", "C"), "fig6_spi_rolling_forecast_southern.png")
plot_forecast_panel(c("Bauchi", "Taraba", "Plateau"), c("A", "B", "C"), "fig7_spi_rolling_forecast_northern.png")

# ----------------------------------------------------------------------------
# 7. TABLE 5: ALERT VALIDATION (EXACT CLOPPER-PEARSON + CIRCULAR BLOCK BOOT)
# ----------------------------------------------------------------------------
table5_spi <- map_dfr(FOCAL_STATES, function(st) {
  res <- eval_results[[st]]
  a   <- res$mat_actual[, 1]
  px  <- res$mat_sarimax[, 1]
  
  hist_thresholds <- quantile(res$hist_cases, probs = c(0.50, 0.75, 0.95), na.rm = TRUE, names = FALSE)
  names(hist_thresholds) <- c("50%", "75%", "95%")
  
  alert_class <- classify_alert(px, hist_thresholds)
  bt <- alert_metrics_with_cis(a, px, red_threshold = hist_thresholds[["95%"]], R = BOOT_R)
  ep <- evaluate_episode_detection(a, px, res$hist_threshold, merge_gap = 0L)
  
  lead_text <- if (is.na(ep$median_lead)) "\u2014" else sprintf("%.1f (%.1f\u2013%.1f)", ep$median_lead, ep$q1_lead, ep$q3_lead)
  tier_note <- if (hist_thresholds[["50%"]] == hist_thresholds[["75%"]]) "Yellow collapsed (q50=q75)" else "4 tiers active"
  
  tibble(
    State            = st,
    threshold_50     = hist_thresholds[["50%"]],
    threshold_75     = hist_thresholds[["75%"]],
    threshold_95     = hist_thresholds[["95%"]],
    sensitivity      = round(bt$sensitivity, 3),
    sens_CP_CI       = sprintf("%.3f-%.3f", bt$sens_cp_lo, bt$sens_cp_hi),
    sens_BB_CI       = sprintf("%.3f-%.3f", bt$sens_bb_lo, bt$sens_bb_hi),
    ppv              = round(bt$ppv, 3),
    ppv_CP_CI        = ifelse(is.na(bt$ppv_cp_lo), "\u2014", sprintf("%.3f-%.3f", bt$ppv_cp_lo, bt$ppv_cp_hi)),
    ppv_BB_CI        = ifelse(is.na(bt$ppv_bb_lo), "\u2014", sprintf("%.3f-%.3f", bt$ppv_bb_lo, bt$ppv_bb_hi)),
    specificity      = round(bt$specificity, 3),
    spec_CP_CI       = sprintf("%.3f-%.3f", bt$spec_cp_lo, bt$spec_cp_hi),
    spec_BB_CI       = sprintf("%.3f-%.3f", bt$spec_bb_lo, bt$spec_bb_hi),
    n_actual_red     = bt$n_actual_red,
    n_predicted_red  = bt$n_predicted_red,
    Lead_median_IQR  = lead_text,
    green_n          = sum(alert_class == "Green", na.rm = TRUE),
    yellow_n         = sum(alert_class == "Yellow", na.rm = TRUE),
    orange_n         = sum(alert_class == "Orange", na.rm = TRUE),
    red_n            = sum(alert_class == "Red", na.rm = TRUE),
    tier_note        = tier_note,
    alert_status     = bt$status
  )
})

print(table5_spi, width = Inf)
write_csv(table5_spi, file.path(TAB_DIR, "spi_table5_alert_validation.csv"))

saveRDS(
  list(table4 = table4, table5_spi = table5_spi, multistep = multistep_df,
       episode_bench = episode_bench_df, eval_results = eval_results),
  file.path(OUT_DIR, "spi_complete_forecast_alert_analysis.rds")
)

cat("\nStage 005 complete: multi-horizon SARIMAX vs Naive SARIMA + DM tests, episode benchmarks, and exact/bootstrap CIs saved.\n")
