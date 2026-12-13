# Lassa Fever SPI Early Warning Pipeline

R analysis pipeline supporting *"Evaluating the Standardized Precipitation Index for Predicting Lassa Fever Outbreak Timing in Nigeria"* The pipeline estimates climate-disease lags using wavelet phase, cross-correlation, and AIC-guided triangulation;tests wavelet coherence between the Standardized Precipitation Index (SPI-4)
and Lassa fever incidence; fits SARIMAX and Zero-Inflated Negative Binomial (ZINB) models; and evaluates a four-tier operational alert system via
rolling-origin forecast validation.

## Requirements

- R >= 4.4.0
- Packages (installed automatically on first run if missing):
  `tidyverse`, `readxl`, `openxlsx`, `lubridate`, `sf`, `spdep`, `biwavelet`,
  `forecast`, `MASS`, `pscl`, `lmtest`, `signal`, `zoo`, `geosphere`,
  `circular`, `boot`, `tseries`, `viridis`, `patchwork`, `scico`, `cowplot`,
  `e1071`, `goftest`

## Run the code

1. Place the required data files in `data/` (see `data/README.md` for the
   exact filenames expected).
2. From the project root:

```r
source("run_all.R")
```

or, from the command line:

```bash
Rscript run_all.R
```

All tables are written to `outputs/tables/` and all figures to
`outputs/figures/`. Intermediate `.rds` objects (e.g. `prepared_data.rds`,
`lag_tables_sensitivity.rds`) are written to `outputs/` and read back in by
downstream scripts, so each stage can also be run independently after the
stages it depends on have been run once.

## Pipeline stages

Scripts are numbered in the order they should run. Each stage sources
`00_setup.R` itself and is independently runnable, provided its listed
dependencies have already been produced.

| Script | Purpose | Depends on | Key outputs |
|---|---|---|---|
| `000_setup.R` | Packages, global constants, file paths (`CHIRPS`, `Lassa`, `ANNUAL_XLSX`, `SHAPEFILE`), focal states/clusters, choropleth bins, and shared helpers (`compute_spi_from_gamma()`, `mase()`). Sourced by every stage script. | — | — |
| `001_data_prep_SPI.R` | Audits 1991–2025 CHIRPS v2.0 rainfall and 2018–2025 Lassa surveillance data (417 weeks/state; 0% missingness, no interpolation); computes 1-, 4-, and 8-week accumulations and 365-day calendar index; calibrates 1991–2020 seasonal (49-day circular window) zero-adjusted Gamma MLE parameters; exports KS/zero-probability/Q-Q diagnostics; generates SPI-1/4/8 and joins to surveillance data; runs national integrity and 2018–2025 annual concordance checks. | `000_setup.R` | `prepared_data.rds`, `gamma_fits_1991_2020.rds` (`.csv`), `lassa_spi_weekly_2018_2025.csv`, `data_coverage_spi_summary.csv`, `spi_descriptive_summary_2018_2025.csv`, `gamma_ks_diagnostic_summary.csv`, `gamma_calibration_sample_summary.csv`, `gamma_zero_probability_spi_bounds.csv`, `national_total_integrity_check.csv`, `focal_states_annual_concordance_2018_2025.csv`, `supp_gamma/` plots |
| `002_spatial_choropleth.R` | Generates Nigeria admin-1 choropleth maps (study-defined ecological clusters, cumulative 2018–2025 burden, and annual 2018–2025 panels; Figs 2, S2, S3) with shapefile matching and duplicate checks. | `000_setup.R`, `001_data_prep_SPI.R` | `study_area_ecological_clusters.png`, `national_cumulative_choropleth.png`, `national_annual_choropleth.png` |
| `003_lag_helpers.R` | Shared time–frequency and lag estimators (`make_fourier()`, per-state seeded `run_wtc()`, 52-week `summarize_band()`, `prop_sig_annual_band()`, `ccf_lag_deseason()`, Box–Jenkins `ccf_lag_prewhitened()`, and common-sample NB GLM `aic_lag_seasonal()`). Sourced by `003a`, `003b`, and `003d`. | `000_setup.R` | — |
| `003a_spi_wavelet_lag_analysis.R` | Pre-2024 training-period wavelet coherence with AR(1) Monte Carlo surrogate test ($N = 1{,}000$) and three-way lag triangulation (coherence-weighted circular wavelet phase, Box–Jenkins pre-whitened CCF, and common-sample NB GLM AIC) $\to$ consensus SPI-4 lag (Table 1). | `000_setup.R`, `001_data_prep_SPI.R`, `003_lag_helpers.R` | `spi_table1_lag_triangulation.csv`, `lag_tables_sensitivity.rds` |
| `003b_spi_wavelet_figures.R` | Generates wavelet coherence spectra (Figs 3–4) and COI-masked, coherence-weighted signed annual-band phase trajectories and angle density plots (Figs 5–6) for the Southern Forest and Northern Savannah clusters (2018–2023). | `000_setup.R`, `001_data_prep_SPI.R`, `003_lag_helpers.R` | `fig3_spi_wavelet_coherence_southern.tiff`, `fig4_spi_wavelet_coherence_northern.tiff`, `fig5_spi_wavelet_phase_southern.tiff`, `fig6_spi_wavelet_phase_northern.tiff` |
| `003c_peak_month_rayleigh_test.R` | Evaluates interannual peak-timing consistency via circular 3-week moving-average peak detection and Rayleigh uniformity tests across calendar years (Table 2, Fig S4) and July–June epidemiological seasons (Table S4). | `000_setup.R`, `001_data_prep_SPI.R` | `spi_table2_peak_timing_rayleigh_cases.csv`, `spi_table2_peak_timing_rayleigh_episeason.csv`, `spi_table2b_peak_timing_rayleigh_spi4.csv`, `spi_table2_calendar_month_by_state_year.csv`, `supp_peak_week_rose_diagrams.png` |
| `003d_spi_scale_comparison.R` | Pre-2024 sensitivity comparison across SPI accumulation timescales (SPI-1, SPI-4, SPI-8) using identical seeded wavelet coherence and lag estimators as `003a` (Table S3 Panel B, Fig S1). | `000_setup.R`, `001_data_prep_SPI.R`, `003_lag_helpers.R` | `spi_table1b_scale_comparison.csv`, `supp_spi_scale_comparison.png` |
| `004_spi_sarimax_zinb_models.R` | Training-period (2018–2023) ADF/KPSS stationarity checks (Table S5); exhaustive 144-model grid search for $\log(1+y_t)$ SARIMAX vs. climate-naïve SARIMA with convergence tracking and exact-df Ljung–Box $Q_{12}/Q_{24}$ diagnostics (Table 3); raw-count Gaussian ARIMA sensitivity (Table S6); and covariate-adjusted/unadjusted ZINB sensitivity models (Table S7). | `000_setup.R`, `001_data_prep_SPI.R`, `003a_spi_wavelet_lag_analysis.R` | `spi_table_s_stationarity_tests.csv`, `spi_table3_training_models_diagnostics.csv`, `spi_table3_raw_count_sensitivity.csv`, `spi_supp_zinb_full_results.csv`, `spi_training_models_results.rds`, `spi_training_models_raw_results.rds`, `spi_training_candidate_models.rds` |
| `005_helpers.R` | Shared forecasting helpers (`parse_order()`, `safe_arima()`, `calc_mae()`, `calc_rmse()`, `calc_mase()`, `safe_dm_test()`). Sourced by `005` and `006`. | `000_setup.R` | — |
| `005_spi_rolling_forecast_alerts.R` | Prospective rolling-origin evaluation over the 104-week 2024–2025 target window across $h \in \{1, 2, 4, 8\}$ weeks comparing SPI-4 SARIMAX vs. climate-naïve SARIMA, 52-week seasonal-naïve, and persistence with Diebold–Mariano tests (Table 4, Table S8, Figs 7–8); rounded four-tier alert validation with exact Clopper–Pearson and circular block-bootstrap CIs (Table 5); threshold-free AUC (Table S10); and episode detection vs. comparators, random-alert/circular-shift nulls, and 1-week gap merging (Table S9). | `000_setup.R`, `001_data_prep_SPI.R`, `004_spi_sarimax_zinb_models.R`, `005_helpers.R` | `spi_table4_forecast_evaluation.csv`, `spi_table5_alert_validation.csv`, `spi_table_s_multistep_horizons.csv`, `spi_table_s_episode_benchmarks.csv`, `spi_table_s_alert_auc.csv`, `fig7_spi_rolling_forecast_southern.png`, `fig8_spi_rolling_forecast_northern.png`, `spi_complete_forecast_alert_analysis.rds` |
| `006_spi_additional_analyses.R` | Supplementary rolling-origin sensitivity analyses: (A) 0–2 week surveillance reporting-delay simulation (Table S11); (B) fixed 8–40 week SPI-4 lag sensitivity grid (Fig S5); (C) extended 12–24 week horizons (Table S12); and (D) SPI-1 and SPI-8 evaluation with independently selected 2018–2023 training orders (Tables S13–S14). | `000_setup.R`, `001_data_prep_SPI.R`, `003d_spi_scale_comparison.R`, `004_spi_sarimax_zinb_models.R`, `005_helpers.R` | `spi_table_s_additional_analyses.csv`, `spi_table_s_alt_scale_orders.csv`, `supp_lag_sensitivity_skill.png` |
| `Framework.R` | Generates the study analytical workflow diagram (Fig 1) populated dynamically from saved result tables. | `000_setup.R`, `001`–`006` | `fig1_analytical_workflow.png` |

## Reproducibility notes

- **Random seeds.** Two named seeds are used, defined once in `00_setup.R`:
  `SEED_GLOBAL` (42) for general reproducibility, and `SEED_RESAMPLING`
  (2026) for Monte Carlo / bootstrap procedures specifically (the AR(1)
  wavelet-coherence surrogate test, the bivariate-synchrony surrogate test,
  and the alert-sensitivity bootstrap CIs). The manuscript's current
  Methods text ("a fixed seed (42) ensured reproducibility") should be
  updated to describe both seeds explicitly.
- **R version and session info.** Analyses were run under R 4.5.3. Run
  `sessionInfo()` after `source("run_all.R")` and save the output alongside
  any archived release (e.g. to Zenodo) so package versions are recorded.
- **Namespace conflicts.** `signal::filter()` and `MASS::select()` both mask
  `dplyr::filter()`/`dplyr::select()` when loaded after `tidyverse`.
  `000_setup.R` pins `filter`, `select`, and `lag` to their `dplyr` versions
  explicitly so stage scripts behave the same regardless of package load
  order.

## Known limitations (see manuscript Discussion / Limitations)


## License

Add a license file appropriate for your intended use (e.g. MIT for code;
consider CC-BY for any accompanying processed data you choose to release).
