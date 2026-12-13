# ============================================================================
# R/003c_peak_month_rayleigh_test.R
# Table 2: Peak-timing consistency (Rayleigh test)
# Includes July-June epidemiological-season sensitivity check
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
    SPI_4           = as.numeric(SPI4w_SPI)
  ) %>%
  dplyr::group_by(State) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::mutate(week_idx = dplyr::row_number()) %>%
  dplyr::ungroup()

SPI_SCALE          <- 4
clim_col           <- paste0("SPI_", SPI_SCALE)
MIN_WEEKS_FOR_YEAR <- 40

# Circular 3-week moving average peak; ties resolved to the MIDDLE tied week
peak_idx_robust <- function(x) {
  n <- length(x)
  if (n < 3 || all(is.na(x))) {
    return(if (all(is.na(x))) NA_integer_ else which.max(x))
  }
  
  x_extended <- c(tail(x, 1), x, head(x, 1))
  sm <- as.numeric(zoo::rollmean(x_extended, k = 3, align = "center"))
  sm <- sm[2:(n + 1)]
  
  if (all(is.na(sm))) return(which.max(x))
  
  m <- max(sm, na.rm = TRUE)
  tied <- which(sm == m)
  tied[ceiling(length(tied) / 2)]
}

peak_week_rayleigh <- function(peak_weeks, n_period = 52) {
  peak_weeks <- peak_weeks[!is.na(peak_weeks)]
  peak_weeks <- pmin(peak_weeks, n_period)   # map epi-week 53 to end of 52-week cycle
  n <- length(peak_weeks)
  if (n < 2) {
    return(tibble::tibble(
      n_years = n, mean_peak_week = NA_real_, mean_resultant_length = NA_real_,
      rayleigh_stat = NA_real_, rayleigh_p = NA_real_
    ))
  }
  
  angles_deg <- (peak_weeks - 1) / n_period * 360
  circ <- circular::circular(angles_deg, units = "degrees", template = "none",
                             modulo = "2pi", zero = 0, rotation = "counter")
  
  rt <- circular::rayleigh.test(circ)
  r  <- circular::rho.circular(circ)
  mean_dir_deg   <- as.numeric(circular::mean.circular(circ)) %% 360
  mean_peak_week <- (mean_dir_deg / 360) * n_period + 1
  
  tibble::tibble(
    n_years               = n,
    mean_peak_week        = round(mean_peak_week, 1),
    mean_resultant_length = round(as.numeric(r), 4),
    rayleigh_stat         = round(as.numeric(rt$statistic), 4),
    rayleigh_p            = signif(as.numeric(rt$p.value), 4)
  )
}

# ---------------------------------------------------------------------------
# 1. Calendar-year Rayleigh test (primary Table 2)
# ---------------------------------------------------------------------------
year_summary_cases <- weekly %>%
  dplyr::group_by(State, Year) %>%
  dplyr::summarise(n_weeks = dplyr::n(), total_cases = sum(Cases, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(
    excluded_incomplete_year = n_weeks < MIN_WEEKS_FOR_YEAR,
    excluded_zero_cases      = !excluded_incomplete_year & total_cases == 0
  )

case_peaks <- weekly %>%
  dplyr::semi_join(year_summary_cases %>% dplyr::filter(!excluded_incomplete_year, !excluded_zero_cases),
                   by = c("State", "Year")) %>%
  dplyr::group_by(State, Year) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(
    peak_idx      = peak_idx_robust(Cases),
    peak_epi_week = if (is.na(peak_idx)) NA_integer_ else Epi_Week[peak_idx],
    .groups       = "drop"
  )

table2_cases <- case_peaks %>%
  dplyr::group_by(State) %>%
  dplyr::group_modify(~ peak_week_rayleigh(.x$peak_epi_week)) %>%
  dplyr::ungroup()

exclusion_counts <- year_summary_cases %>%
  dplyr::group_by(State) %>%
  dplyr::summarise(
    n_years_total               = dplyr::n(),
    n_years_excluded_incomplete = sum(excluded_incomplete_year),
    n_years_excluded_zero_cases = sum(excluded_zero_cases),
    .groups = "drop"
  )

table2_cases <- table2_cases %>%
  dplyr::left_join(exclusion_counts, by = "State") %>%
  dplyr::select(State, n_years_total, n_years_excluded_incomplete, n_years_excluded_zero_cases,
                n_years, mean_peak_week, mean_resultant_length, rayleigh_stat, rayleigh_p) %>%
  dplyr::arrange(State)

print(table2_cases, n = Inf)
readr::write_csv(table2_cases, file.path(TAB_DIR, "spi_table2_peak_timing_rayleigh_cases.csv"))

# ---------------------------------------------------------------------------
# 2. Sensitivity check: July-June Epidemiological Season
# ---------------------------------------------------------------------------
weekly_episeason <- weekly %>%
  dplyr::mutate(Epi_Season = dplyr::if_else(Epi_Week >= 27,
                                            sprintf("%d/%d", Year, Year + 1),
                                            sprintf("%d/%d", Year - 1, Year)))

episeason_summary <- weekly_episeason %>%
  dplyr::group_by(State, Epi_Season) %>%
  dplyr::summarise(n_weeks = dplyr::n(), total_cases = sum(Cases, na.rm = TRUE), .groups = "drop") %>%
  dplyr::filter(n_weeks >= MIN_WEEKS_FOR_YEAR, total_cases > 0)

episeason_peaks <- weekly_episeason %>%
  dplyr::semi_join(episeason_summary, by = c("State", "Epi_Season")) %>%
  dplyr::group_by(State, Epi_Season) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(
    peak_idx      = peak_idx_robust(Cases),
    peak_epi_week = if (is.na(peak_idx)) NA_integer_ else Epi_Week[peak_idx],
    .groups       = "drop"
  )

table2_episeason <- episeason_peaks %>%
  dplyr::group_by(State) %>%
  dplyr::group_modify(~ peak_week_rayleigh(.x$peak_epi_week)) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(State)

print(table2_episeason, n = Inf)
readr::write_csv(table2_episeason, file.path(TAB_DIR, "spi_table2_peak_timing_rayleigh_episeason.csv"))

# ---------------------------------------------------------------------------
# 3. Companion SPI-4 driest week Rayleigh test (Table 2b)
# ---------------------------------------------------------------------------
spi_peaks <- weekly %>%
  dplyr::filter(!is.na(.data[[clim_col]])) %>%
  dplyr::semi_join(year_summary_cases %>% dplyr::filter(!excluded_incomplete_year), by = c("State", "Year")) %>%
  dplyr::group_by(State, Year) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(trough_epi_week = Epi_Week[which.min(.data[[clim_col]])], .groups = "drop")

table2b_spi <- spi_peaks %>%
  dplyr::group_by(State) %>%
  dplyr::group_modify(~ peak_week_rayleigh(.x$trough_epi_week)) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(State)

readr::write_csv(table2b_spi, file.path(TAB_DIR, "spi_table2b_peak_timing_rayleigh_spi4.csv"))

# ---------------------------------------------------------------------------
# 4. Calendar Month display table (Table 2, using actual week_start_date)
# ---------------------------------------------------------------------------
case_peaks_all_years <- weekly %>%
  dplyr::group_by(State, Year) %>%
  dplyr::arrange(week_start_date, .by_group = TRUE) %>%
  dplyr::summarise(
    total_cases = sum(Cases, na.rm = TRUE),
    peak_idx    = peak_idx_robust(Cases),
    peak_date   = if (is.na(peak_idx)) as.Date(NA) else week_start_date[peak_idx],
    .groups     = "drop"
  ) %>%
  dplyr::mutate(
    peak_month = dplyr::if_else(
      total_cases > 0,
      format(peak_date, "%b"),
      NA_character_
    )
  )

year_cols_sorted <- sort(unique(case_peaks_all_years$Year))
table2_calendar <- case_peaks_all_years %>%
  dplyr::select(State, Year, peak_month) %>%
  tidyr::pivot_wider(names_from = Year, values_from = peak_month) %>%
  dplyr::arrange(State) %>%
  dplyr::select(State, dplyr::all_of(as.character(year_cols_sorted)))

print(table2_calendar, n = Inf, width = Inf)
readr::write_csv(table2_calendar, file.path(TAB_DIR, "spi_table2_calendar_month_by_state_year.csv"))

# ---------------------------------------------------------------------------
# 5. Supplementary rose diagrams
# ---------------------------------------------------------------------------
png(file.path(FIG_DIR, "supp_peak_week_rose_diagrams.png"),
    width = 10, height = 7, units = "in", res = 300)
par(mfrow = c(2, 3), mar = c(1, 1, 2.5, 1))

for (st in FOCAL_STATES) {
  yrs <- case_peaks %>% dplyr::filter(State == st) %>% dplyr::pull(peak_epi_week)
  yrs <- pmin(yrs[!is.na(yrs)], 52)
  if (length(yrs) < 2) next
  
  angles_deg <- (yrs - 1) / 52 * 360
  circ <- circular::circular(angles_deg, units = "degrees", template = "none",
                             modulo = "2pi", zero = 0, rotation = "counter")
  
  circular::plot.circular(circ, stack = TRUE, bins = 52, shrink = 1.3,
                          main = st, sep = 0.05, col = "#2874A6", cex = 1.1)
  circular::arrows.circular(circular::mean.circular(circ),
                            y = circular::rho.circular(circ),
                            col = "#C0392B", lwd = 2, length = 0.12)
}
dev.off()
cat("Table 2 & sensitivity analysis complete.\n")
