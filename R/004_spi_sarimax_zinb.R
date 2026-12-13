# ============================================================================
# R/004_spi_sarimax_zinb_models.R
# Training-period (2018-2023) stationarity checks, SARIMAX & climate-naive
# SARIMA grid selection (log1p primary + raw-count Gaussian ARIMA sensitivity),
# residual diagnostics (Q12, Q24), and covariate-adjusted ZINB sensitivity models.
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
    SPI1w_SPI       = as.numeric(SPI1w_SPI),
    SPI4w_SPI       = as.numeric(SPI4w_SPI),
    SPI8w_SPI       = as.numeric(SPI8w_SPI)
  ) %>%
  dplyr::group_by(State) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::mutate(week_idx = dplyr::row_number()) %>%
  dplyr::ungroup()

lag_results <- readRDS(file.path(OUT_DIR, "lag_tables_sensitivity.rds"))
lag_table   <- if (!is.null(lag_results$lag_table)) lag_results$lag_table else lag_results$interp$lag_table

SPI_SCALE             <- 4
clim_col              <- paste0("SPI", SPI_SCALE, "w_SPI")
VALIDATION_START_YEAR <- 2024
SEASONAL_PERIOD       <- 52

required_cols <- c(
  "State", "Year", "Epi_Week", "week_start_date", "week_idx",
  "Cases", clim_col
)
missing_cols <- setdiff(required_cols, names(weekly))
if (length(missing_cols) > 0) {
  stop(
    "Missing required columns in prepared weekly data: ",
    paste(missing_cols, collapse = ", ")
  )
}

ORDER_GRID <- expand.grid(
  p = 0:2, d = 0:1, q = 0:2,
  P = 0:1, D = 0:1, Q = 0:1
)
cat("SARIMAX candidate models in grid:", nrow(ORDER_GRID), "\n")

# ---------------------------------------------------------------------------
# 1. SARIMA/SARIMAX Grid Search with Convergence & Warning Tracking
# ---------------------------------------------------------------------------
fit_best_sarimax <- function(y, xreg = NULL, period = 52, model_name = "SARIMAX") {
  best <- list(
    aicc = Inf, aic = Inf, bic = Inf, fit = NULL,
    order = NULL, seasonal = NULL, model_name = model_name,
    optim_code = NA_integer_, warnings = character(0)
  )
  successful_models <- list()
  
  for (i in seq_len(nrow(ORDER_GRID))) {
    o <- ORDER_GRID[i, ]
    cand_warns <- character(0)
    
    fit <- tryCatch(
      withCallingHandlers(
        forecast::Arima(
          y,
          order         = c(o$p, o$d, o$q),
          seasonal      = list(order = c(o$P, o$D, o$Q), period = period),
          xreg          = xreg,
          include.drift = FALSE,
          method        = "ML"
        ),
        warning = function(w) {
          cand_warns <<- c(cand_warns, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) next
    
    opt_code  <- if (!is.null(fit$code)) as.integer(fit$code) else 0L
    converged <- isTRUE(opt_code == 0L)
    
    aic_val  <- tryCatch(AIC(fit), error = function(e) Inf)
    aicc_val <- tryCatch(fit$aicc, error = function(e) Inf)
    bic_val  <- tryCatch(BIC(fit), error = function(e) Inf)
    
    if (!is.finite(aic_val) || !is.finite(aicc_val) || !is.finite(bic_val)) next
    
    successful_models[[length(successful_models) + 1]] <- tibble::tibble(
      model      = sprintf("(%d,%d,%d)x(%d,%d,%d)[%d]", o$p, o$d, o$q, o$P, o$D, o$Q, period),
      p = o$p, d = o$d, q = o$q, P = o$P, D = o$D, Q = o$Q,
      AIC        = aic_val,
      AICc       = aicc_val,
      BIC        = bic_val,
      optim_code = opt_code,
      converged  = converged,
      n_warnings = length(cand_warns),
      warnings   = paste(unique(cand_warns), collapse = " | ")
    )
    
    if (converged && aicc_val < best$aicc) {
      best <- list(
        aicc       = aicc_val,
        aic        = aic_val,
        bic        = bic_val,
        fit        = fit,
        order      = c(o$p, o$d, o$q),
        seasonal   = c(o$P, o$D, o$Q),
        model_name = model_name,
        optim_code = opt_code,
        warnings   = unique(cand_warns)
      )
    }
  }
  
  if (length(best$warnings) > 0) {
    warning(sprintf("[%s] Selected best model had warnings: %s",
                    model_name, paste(best$warnings, collapse = " | ")))
  }
  
  best$candidate_table <- if (length(successful_models) > 0) {
    dplyr::bind_rows(successful_models) %>% dplyr::arrange(dplyr::desc(converged), AICc)
  } else {
    tibble::tibble()
  }
  best
}

# Helper: Ljung-Box diagnostics using exact ARMA df = p + q + P + Q
get_diag <- function(fit_obj, order_vec, seasonal_vec) {
  empty_result <- list(
    res_mean = NA_real_,
    res_sd   = NA_real_,
    lb12     = NA_real_,
    lb24     = NA_real_
  )
  
  if (is.null(fit_obj) ||
      is.null(order_vec) ||
      is.null(seasonal_vec)) {
    return(empty_result)
  }
  
  resids <- residuals(fit_obj)
  resids <- resids[is.finite(resids)]
  
  if (length(resids) < 30) {
    return(empty_result)
  }
  
  arma_df <- sum(
    order_vec[c(1, 3)],
    seasonal_vec[c(1, 3)]
  )
  
  lb_test <- function(lag_value) {
    if (length(resids) <= lag_value || arma_df >= lag_value) {
      return(NA_real_)
    }
    
    tryCatch(
      Box.test(
        resids,
        lag    = lag_value,
        type   = "Ljung-Box",
        fitdf  = arma_df
      )$p.value,
      error = function(e) NA_real_
    )
  }
  
  list(
    res_mean = mean(resids),
    res_sd   = sd(resids),
    lb12     = lb_test(12),
    lb24     = lb_test(24)
  )
}

# Helper: ADF and KPSS stationarity tests
run_stationarity_tests <- function(x, state, series_label) {
  x <- x[is.finite(x)]
  adf_res <- tryCatch(
    withCallingHandlers(tseries::adf.test(x), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) NULL
  )
  kpss_res <- tryCatch(
    withCallingHandlers(tseries::kpss.test(x, null = "Level"), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) NULL
  )
  tibble::tibble(
    State     = state,
    Series    = series_label,
    N         = length(x),
    ADF_stat  = if (!is.null(adf_res))  round(unname(adf_res$statistic), 3)  else NA_real_,
    ADF_p     = if (!is.null(adf_res))  signif(adf_res$p.value, 4)           else NA_real_,
    KPSS_stat = if (!is.null(kpss_res)) round(unname(kpss_res$statistic), 3) else NA_real_,
    KPSS_p    = if (!is.null(kpss_res)) signif(kpss_res$p.value, 4)          else NA_real_
  )
}

# Helper: extract SPI regression coefficient and Wald p-value
extract_spi_coef <- function(fit_obj) {
  if (is.null(fit_obj)) return(list(beta = NA_real_, se = NA_real_, p = NA_real_))
  coef_tab <- fit_obj$coef
  if (!"SPI_lag" %in% names(coef_tab)) return(list(beta = NA_real_, se = NA_real_, p = NA_real_))
  beta <- unname(coef_tab["SPI_lag"])
  var_diag <- tryCatch(diag(fit_obj$var.coef), error = function(e) NULL)
  if (is.null(var_diag) || !"SPI_lag" %in% names(var_diag) ||
      !is.finite(var_diag["SPI_lag"]) || var_diag["SPI_lag"] <= 0) {
    return(list(beta = beta, se = NA_real_, p = NA_real_))
  }
  se <- unname(sqrt(var_diag["SPI_lag"]))
  p  <- 2 * stats::pnorm(-abs(beta / se))
  list(beta = beta, se = se, p = p)
}

# ---------------------------------------------------------------------------
# 2. Fit All States (Training Period: 2018-2023 Only)
# ---------------------------------------------------------------------------
stationarity_list <- list()
results_log_list  <- list()
results_raw_list  <- list()
zinb_full_list    <- list()
candidate_results <- list()

for (st in FOCAL_STATES) {
  cat("\n============================================\nProcessing state:", st, "\n============================================\n")
  
  df_state_train <- weekly %>%
    dplyr::filter(State == st, Year < VALIDATION_START_YEAR) %>%
    dplyr::arrange(week_start_date) %>%
    dplyr::mutate(
      log_cases     = log1p(Cases),
      lag_log_cases = dplyr::lag(log1p(Cases), 1),
      sin1 = sin(2 * pi * Epi_Week / 52),
      cos1 = cos(2 * pi * Epi_Week / 52),
      sin2 = sin(4 * pi * Epi_Week / 52),
      cos2 = cos(4 * pi * Epi_Week / 52)
    )
  
  if (any(diff(df_state_train$week_idx) != 1) ||
      any(as.integer(diff(df_state_train$week_start_date)) != 7L)) {
    stop(sprintf("Non-consecutive weekly observations in %s.", st))
  }
  
  if (any(!is.finite(df_state_train$Cases)) ||
      any(!is.finite(df_state_train[[clim_col]]))) {
    stop(sprintf("Missing or invalid case/SPI counts in %s.", st))
  }
  
  # Stationarity tests on continuous weekly sequence
  stationarity_list[[paste0(st, "_raw")]]    <- run_stationarity_tests(df_state_train$Cases, st, "Raw Cases")
  stationarity_list[[paste0(st, "_log1p")]]  <- run_stationarity_tests(df_state_train$log_cases, st, "log(1 + Cases)")
  stationarity_list[[paste0(st, "_diff52")]] <- run_stationarity_tests(diff(df_state_train$log_cases, lag = 52), st, "Seasonally Differenced log(1 + Cases)")
  stationarity_list[[paste0(st, "_spi4")]]   <- run_stationarity_tests(df_state_train[[clim_col]], st, "SPI-4")
  
  cons_lag <- lag_table %>%
    dplyr::filter(State == st) %>%
    dplyr::pull(Consensus_lag_wk)
  
  if (length(cons_lag) != 1 ||
      !is.finite(cons_lag) ||
      cons_lag < 0 ||
      cons_lag != round(cons_lag)) {
    stop(sprintf("Invalid or missing consensus lag for %s.", st))
  }
  cons_lag <- as.integer(cons_lag)
  
  df_state_train <- df_state_train %>%
    dplyr::mutate(x_lag = dplyr::lag(.data[[clim_col]], cons_lag))
  
  valid_idx <- is.finite(df_state_train$x_lag) &
    is.finite(df_state_train$Cases) &
    is.finite(df_state_train$lag_log_cases)
  
  df_fit <- df_state_train[valid_idx, ]
  
  if (nrow(df_fit) < 100) {
    stop(sprintf("Insufficient modelling observations for %s: %d", st, nrow(df_fit)))
  }
  
  if (any(diff(df_fit$week_idx) != 1) ||
      any(as.integer(diff(df_fit$week_start_date)) != 7L)) {
    stop(sprintf("Internal missing weeks detected in the modelling sample for %s.", st))
  }
  
  y_log_ts <- ts(df_fit$log_cases, frequency = SEASONAL_PERIOD)
  y_raw_ts <- ts(df_fit$Cases,     frequency = SEASONAL_PERIOD)
  x_mat    <- matrix(df_fit$x_lag, ncol = 1, dimnames = list(NULL, "SPI_lag"))
  
  cat("  Consensus lag (training):", cons_lag, "weeks | N_train:", nrow(df_fit), "\n")
  
  # --- A. PRIMARY: log1p(Cases) SARIMAX & Climate-Naive SARIMA ---
  inf_log   <- fit_best_sarimax(y_log_ts, xreg = x_mat, period = SEASONAL_PERIOD,
                                model_name = paste(st, "SARIMAX (log1p)"))
  naive_log <- fit_best_sarimax(y_log_ts, xreg = NULL,  period = SEASONAL_PERIOD,
                                model_name = paste(st, "Naive SARIMA (log1p)"))
  
  coef_log       <- extract_spi_coef(inf_log$fit)
  diag_inf_log   <- get_diag(inf_log$fit, inf_log$order, inf_log$seasonal)
  diag_naive_log <- get_diag(naive_log$fit, naive_log$order, naive_log$seasonal)
  
  ord_inf_log   <- if (!is.null(inf_log$fit))   sprintf("(%s)x(%s)%d", paste(inf_log$order, collapse = ","), paste(inf_log$seasonal, collapse = ","), SEASONAL_PERIOD) else NA_character_
  ord_naive_log <- if (!is.null(naive_log$fit)) sprintf("(%s)x(%s)%d", paste(naive_log$order, collapse = ","), paste(naive_log$seasonal, collapse = ","), SEASONAL_PERIOD) else NA_character_
  
  # --- B. SENSITIVITY: Raw-Count Gaussian ARIMA & SARIMAX ---
  inf_raw   <- fit_best_sarimax(y_raw_ts, xreg = x_mat, period = SEASONAL_PERIOD,
                                model_name = paste(st, "SARIMAX (raw)"))
  naive_raw <- fit_best_sarimax(y_raw_ts, xreg = NULL,  period = SEASONAL_PERIOD,
                                model_name = paste(st, "Naive SARIMA (raw)"))
  
  coef_raw       <- extract_spi_coef(inf_raw$fit)
  diag_inf_raw   <- get_diag(inf_raw$fit, inf_raw$order, inf_raw$seasonal)
  diag_naive_raw <- get_diag(naive_raw$fit, naive_raw$order, naive_raw$seasonal)
  
  ord_inf_raw   <- if (!is.null(inf_raw$fit))   sprintf("(%s)x(%s)%d", paste(inf_raw$order, collapse = ","), paste(inf_raw$seasonal, collapse = ","), SEASONAL_PERIOD) else NA_character_
  ord_naive_raw <- if (!is.null(naive_raw$fit)) sprintf("(%s)x(%s)%d", paste(naive_raw$order, collapse = ","), paste(naive_raw$seasonal, collapse = ","), SEASONAL_PERIOD) else NA_character_
  
  # --- C. ZINB Sensitivity: Covariate-Adjusted (Fourier + lag_y) + Unadjusted ---
  zinb_df <- tibble::tibble(
    cases         = round(df_fit$Cases),
    spi           = df_fit$x_lag,
    lag_log_cases = df_fit$lag_log_cases,
    sin1 = df_fit$sin1, cos1 = df_fit$cos1,
    sin2 = df_fit$sin2, cos2 = df_fit$cos2
  )
  
  zinb_adj_full <- tryCatch(
    withCallingHandlers(
      pscl::zeroinfl(cases ~ spi + lag_log_cases + sin1 + cos1 + sin2 + cos2 | 1,
                     data = zinb_df, dist = "negbin"),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) NULL
  )
  zinb_adj_null <- tryCatch(
    withCallingHandlers(
      pscl::zeroinfl(cases ~ lag_log_cases + sin1 + cos1 + sin2 + cos2 | 1,
                     data = zinb_df, dist = "negbin"),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) NULL
  )
  
  zinb_unadj_full <- tryCatch(
    withCallingHandlers(pscl::zeroinfl(cases ~ spi | 1, data = zinb_df, dist = "negbin"),
                        warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) NULL
  )
  zinb_unadj_null <- tryCatch(
    withCallingHandlers(pscl::zeroinfl(cases ~ 1 | 1, data = zinb_df, dist = "negbin"),
                        warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) NULL
  )
  
  extract_zinb <- function(full_m, null_m, label) {
    lr_stat <- lr_p <- b_est <- b_se <- b_p <- zi_int <- zi_p <- aic_m <- NA_real_
    if (!is.null(full_m) && !is.null(null_m)) {
      lr <- tryCatch(lmtest::lrtest(null_m, full_m), error = function(e) NULL)
      if (!is.null(lr)) {
        lr_stat <- lr$Chisq[2]
        lr_p    <- lr$`Pr(>Chisq)`[2]
      }
      ct <- tryCatch(summary(full_m)$coefficients$count, error = function(e) NULL)
      if (!is.null(ct) && "spi" %in% rownames(ct)) {
        b_est <- ct["spi", "Estimate"]
        b_se  <- ct["spi", "Std. Error"]
        b_p   <- ct["spi", "Pr(>|z|)"]
      }
      zt <- tryCatch(summary(full_m)$coefficients$zero, error = function(e) NULL)
      if (!is.null(zt) && "(Intercept)" %in% rownames(zt)) {
        zi_int <- zt["(Intercept)", "Estimate"]
        zi_p   <- zt["(Intercept)", "Pr(>|z|)"]
      }
      aic_m <- tryCatch(AIC(full_m), error = function(e) NA_real_)
    }
    tibble::tibble(
      State = st, ZINB_Spec = label,
      LR_stat = round(lr_stat, 3), LR_p = signif(lr_p, 4),
      SPI_beta = round(b_est, 4), SPI_SE = round(b_se, 4), SPI_p = signif(b_p, 4),
      Zero_Intercept = round(zi_int, 3), Zero_p = signif(zi_p, 4),
      AIC = round(aic_m, 2)
    )
  }
  
  z_adj   <- extract_zinb(zinb_adj_full,   zinb_adj_null,   "Adjusted (Fourier + lag_y)")
  z_unadj <- extract_zinb(zinb_unadj_full, zinb_unadj_null, "Unadjusted")
  zinb_full_list[[st]] <- dplyr::bind_rows(z_adj, z_unadj)
  
  # --- D. Consolidate Primary (log1p) Results ---
  results_log_list[[st]] <- tibble::tibble(
    State                  = st,
    Transform              = "log1p",
    Consensus_lag_wk       = cons_lag,
    N_train                = nrow(df_fit),
    SPI_beta_SARIMAX_train = round(coef_log$beta, 4),
    SPI_SE_train           = round(coef_log$se, 4),
    SPI_p_train            = signif(coef_log$p, 4),
    SARIMAX_order          = ord_inf_log,
    Naive_order            = ord_naive_log,
    SARIMAX_AICc_train     = round(inf_log$aicc, 2),
    Naive_AICc_train       = round(naive_log$aicc, 2),
    Delta_AICc_train       = round(naive_log$aicc - inf_log$aicc, 2),
    Residual_mean_train    = round(diag_inf_log$res_mean, 4),
    Residual_SD_train      = round(diag_inf_log$res_sd, 4),
    LjungBox_p_lag12_train = round(diag_inf_log$lb12, 4),
    LjungBox_p_lag24_train = round(diag_inf_log$lb24, 4),
    Naive_LB_p_lag12_train = round(diag_naive_log$lb12, 4),
    Naive_LB_p_lag24_train = round(diag_naive_log$lb24, 4),
    ZINB_adj_LR            = z_adj$LR_stat,
    ZINB_adj_LR_p          = z_adj$LR_p,
    ZINB_adj_beta          = z_adj$SPI_beta,
    ZINB_adj_beta_p        = z_adj$SPI_p
  )
  
  # --- E. Consolidate Raw-Count Sensitivity Results ---
  results_raw_list[[st]] <- tibble::tibble(
    State                  = st,
    Transform              = "raw",
    Consensus_lag_wk       = cons_lag,
    N_train                = nrow(df_fit),
    SPI_beta_SARIMAX_train = round(coef_raw$beta, 4),
    SPI_SE_train           = round(coef_raw$se, 4),
    SPI_p_train            = signif(coef_raw$p, 4),
    SARIMAX_order          = ord_inf_raw,
    Naive_order            = ord_naive_raw,
    SARIMAX_AICc_train     = round(inf_raw$aicc, 2),
    Naive_AICc_train       = round(naive_raw$aicc, 2),
    Delta_AICc_train       = round(naive_raw$aicc - inf_raw$aicc, 2),
    Residual_mean_train    = round(diag_inf_raw$res_mean, 4),
    Residual_SD_train      = round(diag_inf_raw$res_sd, 4),
    LjungBox_p_lag12_train = round(diag_inf_raw$lb12, 4),
    LjungBox_p_lag24_train = round(diag_inf_raw$lb24, 4)
  )
  
  candidate_results[[st]] <- list(
    log1p_informed = inf_log$candidate_table,
    log1p_naive    = naive_log$candidate_table,
    raw_informed   = inf_raw$candidate_table,
    raw_naive      = naive_raw$candidate_table
  )
  
  cat(sprintf("  [log1p] SARIMAX: %s (AICc=%.2f, LB12=%.4f, LB24=%.4f) | Naive: %s (AICc=%.2f)\n",
              ord_inf_log, inf_log$aicc, diag_inf_log$lb12, diag_inf_log$lb24,
              ord_naive_log, naive_log$aicc))
  cat(sprintf("  [raw]   SARIMAX: %s (AICc=%.2f, LB12=%.4f, LB24=%.4f)\n",
              ord_inf_raw, inf_raw$aicc, diag_inf_raw$lb12, diag_inf_raw$lb24))
}

# ---------------------------------------------------------------------------
# 3. Export Tables & RDS Objects
# ---------------------------------------------------------------------------
stationarity_df <- dplyr::bind_rows(stationarity_list)
results_log     <- dplyr::bind_rows(results_log_list)
results_raw     <- dplyr::bind_rows(results_raw_list)
zinb_full_df    <- dplyr::bind_rows(zinb_full_list)

print(stationarity_df, n = Inf)
print(results_log, width = Inf)
print(zinb_full_df, n = Inf, width = Inf)

readr::write_csv(stationarity_df, file.path(TAB_DIR, "spi_table_s_stationarity_tests.csv"))
readr::write_csv(results_log,     file.path(TAB_DIR, "spi_table3_training_models_diagnostics.csv"))
readr::write_csv(results_raw,     file.path(TAB_DIR, "spi_table3_raw_count_sensitivity.csv"))
readr::write_csv(zinb_full_df,    file.path(TAB_DIR, "spi_supp_zinb_full_results.csv"))

saveRDS(results_log,       file.path(OUT_DIR, "spi_training_models_results.rds"))
saveRDS(results_raw,       file.path(OUT_DIR, "spi_training_models_raw_results.rds"))
saveRDS(candidate_results, file.path(OUT_DIR, "spi_training_candidate_models.rds"))

cat("\nStage 004 complete: stationarity tests, log1p primary + raw sensitivity SARIMAX/SARIMA, and ZINB tables saved.\n")
