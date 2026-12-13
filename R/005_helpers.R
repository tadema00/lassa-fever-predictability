# ============================================================================
# R/005_helpers.R
# Shared forecasting helpers for 005 (primary rolling-origin evaluation) and
# 006 (additional analyses). Callers must define SEASONAL_PERIOD first.
# ============================================================================

parse_order <- function(order_str) {
  if (length(order_str) != 1 ||
      is.na(order_str) ||
      !is.character(order_str)) {
    stop("Missing or invalid SARIMA order string.")
  }
  
  nums <- as.numeric(
    unlist(
      regmatches(
        order_str,
        gregexpr("[0-9]+", order_str)
      )
    )
  )
  
  if (length(nums) < 6 || any(!is.finite(nums[1:6]))) {
    stop(sprintf("Failed to parse SARIMA order: '%s'", order_str))
  }
  
  list(
    order    = as.integer(nums[1:3]),
    seasonal = as.integer(nums[4:6])
  )
}

safe_arima <- function(y_ts, ord_list, xreg = NULL) {
  fit <- tryCatch(
    withCallingHandlers(
      forecast::Arima(
        y             = y_ts,
        order         = ord_list$order,
        seasonal      = list(order = ord_list$seasonal, period = SEASONAL_PERIOD),
        xreg          = xreg,
        include.drift = FALSE,
        method        = "ML"
      ),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    fit <- tryCatch(
      withCallingHandlers(
        forecast::Arima(
          y             = y_ts,
          order         = ord_list$order,
          seasonal      = list(order = ord_list$seasonal, period = SEASONAL_PERIOD),
          xreg          = xreg,
          include.drift = FALSE,
          method        = "CSS-ML"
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

