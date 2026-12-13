# ============================================================================
# R/002_spatial_choropleth.R
# National choropleth maps (Figures 2, S2, S3)
# ============================================================================

if (file.exists("R/000_setup.R")) {
  source("R/000_setup.R")
} else if (file.exists("000_setup.R")) {
  source("000_setup.R")
} else {
  source(here::here("R", "000_setup.R"))
}

if (!file.exists(SHAPEFILE)) {
  stop(
    "Shapefile not found at '", SHAPEFILE, "'. Download the Nigeria admin-1 ",
    "boundaries (GADM v4.1, NGA, level 1) and place gadm41_NGA_1.shp plus its ",
    ".dbf/.shx/.prj companions in the data/ folder before running this script."
  )
}

prepped           <- readRDS(file.path(OUT_DIR, "prepared_data.rds"))
annual_long       <- prepped$annual_long
annual_cumulative <- prepped$annual_cumulative

gdf <- sf::st_read(SHAPEFILE, quiet = TRUE)

# Check state-name matching
unmatched_annual_states <- annual_long %>%
  dplyr::distinct(State) %>%
  dplyr::anti_join(
    gdf %>% sf::st_drop_geometry() %>% dplyr::distinct(NAME_1),
    by = c("State" = "NAME_1")
  )

if (nrow(unmatched_annual_states) > 0) {
  print(unmatched_annual_states)
  stop("Some annual-data state names do not match the shapefile.")
}

# Check duplicate state-year records
duplicate_annual <- annual_long %>%
  dplyr::count(State, Year) %>%
  dplyr::filter(n > 1)

if (nrow(duplicate_annual) > 0) {
  print(duplicate_annual)
  stop("Duplicate state-year records found in annual_long.")
}

# Check cumulative state records and totals
if (!all(c("State", "Total") %in% names(annual_cumulative))) {
  stop("annual_cumulative must contain State and Total columns.")
}

duplicate_cumulative <- annual_cumulative %>%
  dplyr::count(State) %>%
  dplyr::filter(n > 1)

if (nrow(duplicate_cumulative) > 0) {
  print(duplicate_cumulative)
  stop("Duplicate state records found in annual_cumulative.")
}

if (anyNA(annual_cumulative$Total) ||
    any(annual_cumulative$Total < 0)) {
  stop("Invalid cumulative case totals detected.")
}

add_category <- function(df, case_col = "Cases") {
  df %>%
    dplyr::mutate(
      Category = cut(
        .data[[case_col]],
        breaks = CASE_BREAKS,
        labels = CASE_LABELS,
        right = TRUE,
        include.lowest = TRUE
      )
    )
}

# ---------------------------------------------------------------------------
# Annual national choropleths, 2018-2025, focal states outlined + shared legend
# ---------------------------------------------------------------------------
plot_annual_panels <- function(gdf, annual_long) {
  years <- sort(unique(annual_long$Year))
  
  panels <- lapply(years, function(yr) {
    yr_data <- annual_long %>% dplyr::filter(Year == yr)
    merged <- gdf %>%
      dplyr::left_join(yr_data, by = c("NAME_1" = "State")) %>%
      dplyr::mutate(Cases = tidyr::replace_na(Cases, 0)) %>%
      add_category()
    
    ggplot(merged) +
      geom_sf(aes(fill = Category), color = "#BDC3C7", linewidth = 0.15) +
      geom_sf(data = merged %>% dplyr::filter(NAME_1 %in% FOCAL_STATES),
              fill = NA, color = "black", linewidth = 0.6) +
      scale_fill_manual(values = setNames(CASE_COLORS, CASE_LABELS),
                        drop = FALSE, na.value = "white") +
      labs(title = as.character(yr)) +
      theme_void() +
      theme(legend.position = "none",
            plot.title = element_text(hjust = 0.5, face = "bold", size = 12,
                                      color = "#2C3E50"))
  })
  
  legend_plot <- ggplot(gdf %>% dplyr::mutate(Category = factor(CASE_LABELS[1], levels = CASE_LABELS))) +
    geom_sf(aes(fill = Category)) +
    scale_fill_manual(values = setNames(CASE_COLORS, CASE_LABELS),
                      name = "Confirmed Cases", drop = FALSE) +
    theme_void() +
    theme(legend.position = "right",
          legend.title = element_text(face = "bold", size = 11),
          legend.text  = element_text(size = 10))
  legend <- cowplot::get_legend(legend_plot)
  
  grid_panels <- patchwork::wrap_plots(panels, ncol = 4)
  combined <- cowplot::plot_grid(grid_panels, legend, ncol = 2, rel_widths = c(1, 0.13))
  
  ggsave(file.path(FIG_DIR, "national_annual_choropleth.png"), combined,
         width = 19, height = 10.5, dpi = 220, bg = "white")
  cat("Saved", file.path(FIG_DIR, "national_annual_choropleth.png"), "\n")
}

# ---------------------------------------------------------------------------
# National cumulative choropleth, focal states labeled
# ---------------------------------------------------------------------------
plot_cumulative <- function(gdf, annual_cumulative) {
  merged <- gdf %>%
    dplyr::left_join(annual_cumulative, by = c("NAME_1" = "State")) %>%
    dplyr::mutate(Total = tidyr::replace_na(Total, 0)) %>%
    add_category(case_col = "Total")
  
  centroids <- merged %>%
    dplyr::filter(NAME_1 %in% FOCAL_STATES) %>%
    sf::st_point_on_surface() %>%
    dplyr::mutate(lon = sf::st_coordinates(.)[, 1], lat = sf::st_coordinates(.)[, 2])
  
  p <- ggplot(merged) +
    geom_sf(aes(fill = Category), color = "#BDC3C7", linewidth = 0.15) +
    geom_sf(data = merged %>% dplyr::filter(NAME_1 %in% FOCAL_STATES),
            fill = NA, color = "black", linewidth = 0.6) +
    geom_text(data = centroids, aes(x = lon, y = lat, label = NAME_1),
              fontface = "bold", size = 2.8) +
    scale_fill_manual(values = setNames(CASE_COLORS, CASE_LABELS),
                      name = "Cumulative Cases", drop = FALSE) +
    theme_void() +
    theme(legend.position = "right")
  
  ggsave(file.path(FIG_DIR, "national_cumulative_choropleth.png"), p,
         width = 8, height = 9.5, dpi = 200, bg = "white")
  cat("Saved", file.path(FIG_DIR, "national_cumulative_choropleth.png"), "\n")
}

# ---------------------------------------------------------------------------
# Study area / study-defined ecological clusters
# ---------------------------------------------------------------------------
plot_cluster_highlight <- function(gdf) {
  gdf2 <- gdf %>%
    dplyr::mutate(Cluster = dplyr::case_when(
      NAME_1 %in% SOUTHERN_CLUSTER ~ "Southern Forest Cluster",
      NAME_1 %in% NORTHERN_CLUSTER ~ "Northern Savannah Cluster",
      TRUE ~ "Other states (not in study)"
    ))
  
  colors <- c("Southern Forest Cluster" = "#2E7D32",
              "Northern Savannah Cluster" = "#C0392B",
              "Other states (not in study)" = "#EAECEE")
  
  centroids <- gdf2 %>%
    dplyr::filter(NAME_1 %in% FOCAL_STATES) %>%
    sf::st_point_on_surface() %>%
    dplyr::mutate(lon = sf::st_coordinates(.)[, 1], lat = sf::st_coordinates(.)[, 2])
  
  p <- ggplot(gdf2) +
    geom_sf(aes(fill = Cluster), color = "#7F8C8D", linewidth = 0.2) +
    geom_text(data = centroids, aes(x = lon, y = lat, label = NAME_1),
              color = "white", fontface = "bold", size = 3) +
    scale_fill_manual(values = colors, name = NULL) +
    theme_void() +
    theme(legend.position = c(0.15, 0.1))
  
  ggsave(file.path(FIG_DIR, "study_area_ecological_clusters.png"), p,
         width = 8, height = 9, dpi = 200, bg = "white")
  cat("Saved", file.path(FIG_DIR, "study_area_ecological_clusters.png"), "\n")
}

plot_cluster_highlight(gdf)
plot_cumulative(gdf, annual_cumulative)
plot_annual_panels(gdf, annual_long)
cat("Spatial figures complete.\n")
