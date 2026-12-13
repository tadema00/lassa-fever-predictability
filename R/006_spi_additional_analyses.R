# ============================================================================
# R/006_spi_additional_analyses.R
# Additional analyses requested to close the reviewers' comments (run AFTER 003-005):
#   A. Publication-delay simulation (Reviewer 1 #2): refit with the most recent `delay` weeks of
#      CASES withheld (while climate data remain observed through t0) and forecast h + delay steps.
#   B. Lag-sensitivity grid: out-of-sample SARIMAX vs SARIMA skill across fixed SPI-4 lags.
#   C. Long horizons (h = 12, 16, 24 wk) matching multi-month SPI lags.
#   D. Alternative SPI scales (SPI-1, SPI-8) at their own 2018-2023 consensus lags and
#      independently training-selected (2018-2023) SARIMAX/SARIMA orders using the same
#      outcome transformation selected in Stage 004 (needs 003d output).
# All analyses are evaluated on common complete-case 2024-2025 target weeks against both
# climate-naive SARIMA and persistence (last reported observation) benchmarks, with DM tests
# restricted to complete, consecutive 104-week evaluation sequences.
#
# Runtime note: A refits every origin (like 005). B, C, and D re-estimate parameters every
# REFIT_EVERY origins and re-apply them (forecast::Arima(model = fit)) in between; this
# periodic-refit approximation is documented in the output table.
# ============================================================================

if (file.exists("R/000_setup.R")) {
  source("R/000_setup.R")
} else if (file.exists("000_setup.R")) {
  source("000_setup.R")
} else {
  source(here::here("R", "000_setup.R"))
}
suppressPackageStartupMessages(library(forecast))

SEASONAL_PERIOD <- 52L
EVAL_YEAR       <- 2024L
MIN_VALID_OBS   <- 104L

.source_local <- function(f) {
  if (file.exists(file.path("R", f))) source(file.path("R", f))
  else if (file.exists(f)) source(f)
  else source(here::here("R", f))
}
.source_local("005_helpers.R")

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

SPI_COLS <- c(
  SPI1 = "SPI1w_SPI",
  SPI4 = "SPI4w_SPI",
  SPI8 = "SPI8w_SPI"
)

required_cols <- c("State", "Year", "Epi_Week", "week_start_date", "week_idx", "Cases", unname(SPI_COLS))
missing_cols <- setdiff(required_cols, names(weekly))
if (length(missing_cols) > 0) {
  stop("Missing required columns in prepared weekly data: ", paste(missing_cols, collapse = ", "))
}

if (nrow(train_results) != length(FOCAL_STATES) ||
    !setequal(train_results$State, FOCAL_STATES)) {
  stop("train_results must contain exactly one row per focal state.")
}

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
DELAYS            <- 0:2
HORIZONS_DELAY    <- c(1L, 2L, 4L, 8L)
REFIT_EVERY_DELAY <- 1L
LAG_GRID          <- c(8L, 12L, 16L, 20L, 24L, 28L, 32L, 36L, 40L)
HORIZONS_LAGGRID  <- c(1L, 4L, 8L)
HORIZONS_LONG     <- c(12L, 16L, 24L)
REFIT_EVERY_GRID  <- 13L
RUN_A <- TRUE; RUN_B <- TRUE; RUN_C <- TRUE; RUN_D <- TRUE

# ---------------------------------------------------------------------------
# Training-only (2018-2023) order selection helper for alternative scales (D)
# ---------------------------------------------------------------------------
ORDER_GRID <- expand.grid(
  p = 0:2, d = 0:1, q = 0:2,
  P = 0:1, D = 0:1, Q = 0:1
)

fit_best_aicc <- function(y_ts, xreg = NULL, period = SEASONAL_PERIOD) {
  best_aicc <- Inf
  best_ord  <- NULL
  for (i in seq_len(nrow(ORDER_GRID))) {
    o <- ORDER_GRID[i, ]
    fit <- tryCatch(
      withCallingHandlers(
        forecast::Arima(
          y_ts,
          order         = c(o$p, o$d, o$q),
          seasonal      = list(order = c(o$P, o$D, o$Q), period = period),
          xreg          = xreg,
          include.drift = FALSE,
          method        = "ML"
        ),
        warning = function(w) invokeRestart("muffleWarning")
      ),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    opt_code <- if (!is.null(fit$code)) as.integer(fit$code) else 0L
    if (!isTRUE(opt_code == 0L)) next
    if (is.finite(fit$aicc) && fit$aicc < best_aicc) {
      best_aicc <- fit$aicc
      best_ord  <- sprintf("(%d,%d,%d)x(%d,%d,%d)%d", o$p, o$d, o$q, o$P, o$D, o$Q, period)
    }
  }
  if (is.null(best_ord)) stop("No converged SARIMA/SARIMAX candidate found during order selection.")
  best_ord
}

select_training_orders <- function(df_state, cons_lag, clim_col, use_log1p = TRUE) {
  df_tr <- df_state %>%
    dplyr::filter(Year < EVAL_YEAR) %>%
    dplyr::arrange(week_start_date) %>%
    dplyr::mutate(x_lag = dplyr::lag(.data[[clim_col]], cons_lag))
  
  valid_pos <- which(is.finite(df_tr$Cases) & is.finite(df_tr$x_lag))
  if (length(valid_pos) < 100L) stop("Insufficient training observations for order selection.")
  first_valid <- max(2L, valid_pos[1])
  train_idx   <- seq.int(first_valid, nrow(df_tr))
  if (!all(is.finite(df_tr$Cases[train_idx]) & is.finite(df_tr$x_lag[train_idx]))) {
    stop("Internal missing values in training data during alternative-scale order selection.")
  }
  
  y_vec <- if (use_log1p) log1p(df_tr$Cases[train_idx]) else df_tr$Cases[train_idx]
  y_ts  <- ts(y_vec, frequency = SEASONAL_PERIOD)
  x_mat <- matrix(df_tr$x_lag[train_idx], ncol = 1, dimnames = list(NULL, "SPI_lag"))
  
  list(
    SARIMAX_order = fit_best_aicc(y_ts, xreg = x_mat),
    Naive_order   = fit_best_aicc(y_ts, xreg = NULL)
  )
}

# ---------------------------------------------------------------------------
# Generic rolling-origin engine
# ---------------------------------------------------------------------------
apply_or_fit <- function(y_ts, ord, xreg, prev_fit, refit) {
  if (refit || is.null(prev_fit)) return(safe_arima(y_ts, ord, xreg = xreg))
  out <- tryCatch(suppressWarnings(forecast::Arima(y_ts, model = prev_fit, xreg = xreg)),
                  error = function(e) NULL)
  if (is.null(out)) safe_arima(y_ts, ord, xreg = xreg) else out
}

rolling_generic <- function(df_state, st_name, ord_clim_str, ord_naive_str, use_log1p,
                            cons_lag, clim_col, horizons, delay = 0L, refit_every = 1L) {
  df_state <- df_state %>% dplyr::arrange(week_start_date)
  
  if (any(diff(df_state$week_idx) != 1L) ||
      any(as.integer(diff(df_state$week_start_date)) != 7L)) {
    stop(sprintf("Non-consecutive weekly observations in %s.", st_name))
  }
  if (any(!is.finite(df_state$Cases)) ||
      any(!is.finite(df_state[[clim_col]]))) {
    stop(sprintf("Missing or non-finite Cases/%s in %s.", clim_col, st_name))
  }
  
  N     <- nrow(df_state)
  cases <- df_state$Cases
  
  eval_candidates <- which(
    df_state$Year == EVAL_YEAR & df_state$Epi_Week == 1L
  )
  if (length(eval_candidates) != 1L) {
    stop(sprintf("Expected exactly one evaluation start at 2024 epi-week 1 for %s; found %d.",
                 st_name, length(eval_candidates)))
  }
  eval_idx <- eval_candidates
  
  eval_rows <- which(df_state$Year %in% 2024:2025)
  if (length(eval_rows) != 104L ||
      !identical(eval_rows, seq.int(eval_idx, N))) {
    stop(sprintf("The 2024-2025 evaluation period is not a complete, consecutive 104-week series for %s.", st_name))
  }
  
  ord_clim  <- parse_order(ord_clim_str)
  ord_naive <- parse_order(ord_naive_str)
  back      <- function(z) if (use_log1p) max(0, expm1(z)) else max(0, z)
  
  x_all <- df_state[[clim_col]]
  x_lag <- dplyr::lag(x_all, n = cons_lag)
  
  max_h <- max(horizons)
  if (eval_idx <= max_h + delay) {
    stop("Insufficient pre-evaluation observations for the requested horizons and delay.")
  }
  
  origins <- seq.int(eval_idx - max_h, N - 1L)
  nH      <- length(horizons)
  steps   <- max_h + delay
  mk      <- function() matrix(NA_real_, nrow = length(origins), ncol = nH)
  A <- mk(); X <- mk(); S <- mk(); P <- mk()
  fit_x <- NULL; fit_n <- NULL
  
  for (i in seq_along(origins)) {
    t0    <- origins[i]
    t_obs <- t0 - delay
    
    for (hi in seq_len(nH)) {
      tt <- t0 + horizons[hi]
      if (tt >= eval_idx && tt <= N && t_obs >= 1L && t_obs <= N) {
        A[i, hi] <- cases[tt]
        P[i, hi] <- cases[t_obs]
      }
    }
    
    if (t_obs < 1L) next
    y_raw     <- cases[1:t_obs]
    x_tr      <- x_lag[1:t_obs]
    valid     <- is.finite(y_raw) & is.finite(x_tr)
    valid_pos <- which(valid)
    
    if (length(valid_pos) < MIN_VALID_OBS) next
    
    # Allow only leading NAs caused by SPI lag; require continuous training window
    first_valid <- max(2L, valid_pos[1])
    if (first_valid > t_obs) next
    train_idx <- seq.int(first_valid, t_obs)
    if (!all(valid[train_idx])) next
    
    y_vec <- if (use_log1p) log1p(y_raw[train_idx]) else y_raw[train_idx]
    y_ts  <- ts(y_vec, frequency = SEASONAL_PERIOD)
    x_mat <- matrix(x_tr[train_idx], ncol = 1, dimnames = list(NULL, "SPI_lag"))
    
    refit <- ((i - 1L) %% refit_every == 0L) || is.null(fit_x) || is.null(fit_n)
    fit_x <- apply_or_fit(y_ts, ord_clim,  x_mat, fit_x, refit)
    fit_n <- apply_or_fit(y_ts, ord_naive, NULL,  fit_n, refit)
    
    # Historical SPI must be finite; only future (src > t0) uses climatological normal 0
    xf <- rep(NA_real_, steps)
    for (j in seq_len(steps)) {
      src <- t_obs + j - cons_lag
      if (src >= 1L && src <= t0) {
        xf[j] <- x_all[src]
      } else if (src > t0) {
        xf[j] <- 0
      }
    }
    if (any(!is.finite(xf))) next
    
    xf_mat <- matrix(xf, ncol = 1, dimnames = list(NULL, "SPI_lag"))
    fc_x <- if (!is.null(fit_x)) tryCatch(forecast::forecast(fit_x, h = steps, xreg = xf_mat), error = function(e) NULL) else NULL
    fc_n <- if (!is.null(fit_n)) tryCatch(forecast::forecast(fit_n, h = steps), error = function(e) NULL) else NULL
    
    for (hi in seq_len(nH)) {
      h   <- horizons[hi]
      tt  <- t0 + h
      stp <- h + delay
      if (tt >= eval_idx && tt <= N) {
        if (!is.null(fc_x)) X[i, hi] <- back(as.numeric(fc_x$mean[stp]))
        if (!is.null(fc_n)) S[i, hi] <- back(as.numeric(fc_n$mean[stp]))
      }
    }
  }
  
  list(State = st_name, cons_lag = cons_lag, delay = delay, horizons = horizons,
       A = A, X = X, S = S, P = P, hist = cases[1:(eval_idx - 1L)])
}

safe_skill <- function(reference, model) {
  if (!is.finite(reference) || reference <= 0 || !is.finite(model)) {
    return(NA_real_)
  }
  100 * (reference - model) / reference
}

summarise_cfg <- function(res, analysis, config, refit_every) {
  purrr::map_dfr(seq_along(res$horizons), function(hi) {
    h  <- res$horizons[hi]
    a  <- res$A[, hi]
    px <- res$X[, hi]
    pn <- res$S[, hi]
    pp <- res$P[, hi]
    
    ok <- is.finite(a) & is.finite(px) & is.finite(pn) & is.finite(pp)
    eval_positions <- which(ok)
    
    a  <- a[ok]
    px <- px[ok]
    pn <- pn[ok]
    pp <- pp[ok]
    
    h_eff <- h + res$delay
    
    # DM tests require consecutive weekly forecast errors over the full 104-week sequence
    dm_eligible <- length(eval_positions) == 104L &&
      all(diff(eval_positions) == 1L)
    
    if (dm_eligible) {
      dm_n <- safe_dm_test(a, pn, px, h = h_eff, power = 2)
      dm_p <- safe_dm_test(a, pp, px, h = h_eff, power = 2)
    } else {
      dm_n <- list(p = NA_real_)
      dm_p <- list(p = NA_real_)
    }
    
    mx <- calc_mae(a, px);  mn <- calc_mae(a, pn);  mp <- calc_mae(a, pp)
    rx <- calc_rmse(a, px); rn <- calc_rmse(a, pn); rp <- calc_rmse(a, pp)
    
    tibble::tibble(
      Analysis              = analysis,
      Config                = config,
      State                 = res$State,
      Horizon_wk            = h,
      Delay_wk              = res$delay,
      Lag_wk                = res$cons_lag,
      SPI_fully_observed    = (h <= res$cons_lag),
      Refit_every           = refit_every,
      N_eval                = length(a),
      MAE_SARIMAX           = round(mx, 2),
      MAE_SARIMA            = round(mn, 2),
      MAE_Persist           = round(mp, 2),
      RMSE_SARIMAX          = round(rx, 2),
      RMSE_SARIMA           = round(rn, 2),
      RMSE_Persist          = round(rp, 2),
      MAE_skill_vs_SARIMA   = round(safe_skill(mn, mx), 1),
      RMSE_skill_vs_SARIMA  = round(safe_skill(rn, rx), 1),
      MAE_skill_vs_Persist  = round(safe_skill(mp, mx), 1),
      RMSE_skill_vs_Persist = round(safe_skill(rp, rx), 1),
      DM_MSE_p_vs_SARIMA    = signif(dm_n$p, 4),
      DM_MSE_p_vs_Persist   = signif(dm_p$p, 4)
    )
  })
}

state_data <- function(st) weekly %>% dplyr::filter(State == st) %>% dplyr::arrange(week_start_date)

cons_lag_of <- function(st) {
  val <- train_results %>%
    dplyr::filter(State == st) %>%
    dplyr::pull(Consensus_lag_wk)
  if (length(val) != 1L || !is.finite(val) || val < 0 || val != round(val)) {
    stop(sprintf("Invalid or missing consensus lag for %s in train_results.", st))
  }
  as.integer(val)
}

all_rows <- list()
run_cfg <- function(st, analysis, config, cons_lag, clim_col, horizons, delay, refit_every,
                    ord_clim_str = NULL, ord_naive_str = NULL, use_log1p = NULL) {
  st_train <- train_results %>% dplyr::filter(State == st)
  if (is.null(ord_clim_str))  ord_clim_str  <- st_train$SARIMAX_order
  if (is.null(ord_naive_str)) ord_naive_str <- st_train$Naive_order
  if (is.null(use_log1p))     use_log1p     <- identical(st_train$Transform, "log1p")
  
  message(sprintf("[%s] %s | %s", st, analysis, config))
  res <- rolling_generic(
    df_state      = state_data(st),
    st_name       = st,
    ord_clim_str  = ord_clim_str,
    ord_naive_str = ord_naive_str,
    use_log1p     = use_log1p,
    cons_lag      = cons_lag,
    clim_col      = clim_col,
    horizons      = horizons,
    delay         = delay,
    refit_every   = refit_every
  )
  all_rows[[length(all_rows) + 1L]] <<- summarise_cfg(res, analysis, config, refit_every)
}

# ---- A. Publication delay -------------------------------------------------
if (RUN_A) for (st in FOCAL_STATES) for (d in DELAYS) {
  run_cfg(st, "A_publication_delay", sprintf("delay=%d wk", d),
          cons_lag_of(st), SPI_COLS[["SPI4"]],
          HORIZONS_DELAY, d, REFIT_EVERY_DELAY)
}

# ---- B. Lag-sensitivity grid ----------------------------------------------
if (RUN_B) for (st in FOCAL_STATES) for (l in LAG_GRID) {
  run_cfg(st, "B_lag_grid", sprintf("lag=%d wk", l),
          l, SPI_COLS[["SPI4"]],
          HORIZONS_LAGGRID, 0L, REFIT_EVERY_GRID)
}

# ---- C. Long horizons -----------------------------------------------------
if (RUN_C) for (st in FOCAL_STATES) {
  run_cfg(st, "C_long_horizon", "consensus lag",
          cons_lag_of(st), SPI_COLS[["SPI4"]],
          HORIZONS_LONG, 0L, 4L)
}

# ---- D. Alternative SPI scales (independently optimized training orders) --
scale_file <- file.path(TAB_DIR, "spi_table1b_scale_comparison.csv")
if (RUN_D) {
  if (!file.exists(scale_file)) {
    stop("Required alternative-scale lag table not found: ", scale_file, " (run 003d first).")
  }
  scale_tab <- readr::read_csv(scale_file, show_col_types = FALSE)
  
  expected_alt <- tidyr::expand_grid(State = FOCAL_STATES, SPI_Scale = c(1L, 8L))
  alt_check <- expected_alt %>%
    dplyr::left_join(scale_tab, by = c("State", "SPI_Scale"))
  
  if (any(is.na(alt_check$Consensus_lag_wk)) ||
      any(!is.finite(alt_check$Consensus_lag_wk)) ||
      any(alt_check$Consensus_lag_wk < 0) ||
      any(alt_check$Consensus_lag_wk != round(alt_check$Consensus_lag_wk)) ||
      nrow(alt_check) != nrow(expected_alt)) {
    print(alt_check)
    stop("Missing, duplicate, or invalid consensus lags in spi_table1b_scale_comparison.csv for SPI-1/SPI-8.")
  }
  
  alt_orders_list <- list()
  for (st in FOCAL_STATES) {
    state_transform <- train_results %>%
      dplyr::filter(State == st) %>%
      dplyr::pull(Transform)
    
    if (length(state_transform) != 1L ||
        is.na(state_transform) ||
        !state_transform %in% c("log1p", "raw")) {
      stop("Invalid outcome transformation for ", st)
    }
    
    use_log1p <- identical(state_transform, "log1p")
    
    for (sc in c(1L, 8L)) {
      l <- alt_check %>%
        dplyr::filter(State == st, SPI_Scale == sc) %>%
        dplyr::pull(Consensus_lag_wk) %>%
        as.integer()
      
      clim_c <- SPI_COLS[[paste0("SPI", sc)]]
      message(sprintf("[%s] Selecting 2018-2023 training orders for SPI-%d (lag=%d, transform=%s)...",
                      st, sc, l, state_transform))
      ords <- select_training_orders(state_data(st), l, clim_c, use_log1p = use_log1p)
      alt_orders_list[[paste0(st, "_SPI", sc)]] <- tibble::tibble(
        State = st, SPI_Scale = sc, Transform = state_transform, Lag_wk = l,
        SARIMAX_order = ords$SARIMAX_order, Naive_order = ords$Naive_order
      )
      
      run_cfg(
        st            = st,
        analysis      = "D_alt_SPI_scale",
        config        = sprintf("SPI-%d lag=%d (opt)", sc, l),
        cons_lag      = l,
        clim_col      = clim_c,
        horizons      = HORIZONS_LAGGRID,
        delay         = 0L,
        refit_every   = 4L,
        ord_clim_str  = ords$SARIMAX_order,
        ord_naive_str = ords$Naive_order,
        use_log1p     = use_log1p
      )
    }
  }
  alt_orders_df <- dplyr::bind_rows(alt_orders_list)
  readr::write_csv(alt_orders_df, file.path(TAB_DIR, "spi_table_s_alt_scale_orders.csv"))
}

extra_df <- dplyr::bind_rows(all_rows)
print(extra_df, n = 30, width = Inf)
readr::write_csv(extra_df, file.path(TAB_DIR, "spi_table_s_additional_analyses.csv"))

# ---- Figure: skill vs lag (B) ---------------------------------------------
if (RUN_B && any(extra_df$Analysis == "B_lag_grid")) {
  grid_df <- extra_df %>%
    dplyr::filter(Analysis == "B_lag_grid") %>%
    dplyr::mutate(Horizon = factor(paste0("h = ", Horizon_wk, " wk"),
                                   levels = paste0("h = ", sort(unique(Horizon_wk)), " wk")))
  cons_df <- tibble::tibble(State = FOCAL_STATES, Lag_wk = vapply(FOCAL_STATES, cons_lag_of, integer(1)))
  
  p <- ggplot2::ggplot(grid_df, ggplot2::aes(Lag_wk, RMSE_skill_vs_SARIMA, colour = Horizon, group = Horizon)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    ggplot2::geom_vline(data = cons_df, ggplot2::aes(xintercept = Lag_wk), linetype = 3, colour = "firebrick") +
    ggplot2::geom_line(na.rm = TRUE) +
    ggplot2::geom_point(size = 1.4, na.rm = TRUE) +
    ggplot2::facet_wrap(~ State, nrow = 2) +
    ggplot2::labs(x = "SPI-4 lag (weeks)", y = "RMSE skill vs climate-naive SARIMA (%)", colour = NULL,
                  title = "") +
    ggplot2::theme_minimal(base_size = 11)
  ggplot2::ggsave(file.path(FIG_DIR, "supp_lag_sensitivity_skill2.png"), p,
                  width = 10, height = 6, dpi = 300, bg = "white")
}
cat("\nStage 006 complete: additional analyses written to spi_table_s_additional_analyses.csv\n")

