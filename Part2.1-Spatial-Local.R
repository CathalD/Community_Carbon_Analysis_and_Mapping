# Part 2.1 | Map sediment carbon with local cores
# Run from the workshop folder after Part 1.
# install.packages(c("sf", "terra", "gstat", "dplyr", "readr", "ggplot2"))

mapping_file <- "outputs/script1/mapping_data.csv"
boundary_file <- "data/boundary/aoi.geojson"
output_folder <- "outputs/script2_local"
analysis_crs <- 32610      # WGS 84 / UTM zone 10N. Distances are in metres.
cell_size_m <- 100

# These teaching settings came from earlier comparisons on the bundled example.
idw_settings <- list(power = 2, neighbours = 4)
matern_settings <- list(scale_m = 1000, smoothness = 1.5)
nugget_fraction <- 0.05
run_optional <- FALSE    # At the end: rank parameters and summarize by zone.

library(sf)
library(terra)
library(gstat)
library(dplyr)
library(readr)
library(ggplot2)

# 2.1.1 Read the cores and build one prediction grid ----
records <- read_csv(mapping_file,
                    col_types = cols(`Core ID` = col_character(), `Plot ID` = col_character()))
depth_cm <- unique(records$reporting_depth_cm)
if (length(depth_cm) != 1L) stop("Part 1 must export one common reporting depth.")
# Kriging uses log stocks, so use the same positive-stock cores for all three methods.
records <- records |> filter(is.finite(stock_kg_m2), stock_kg_m2 > 0)
if (n_distinct(records$`Plot ID`) < 3L) stop("Use at least three plots with positive stocks.")
cores <- st_as_sf(records, coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs) |>
  mutate(log_stock = log(stock_kg_m2))

boundary <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid()
aoi <- st_union(st_geometry(boundary))

# Round outward so the original raster grid covers the whole study area.
bounds <- st_bbox(aoi)
lower <- floor(bounds[c("xmin", "ymin")] / cell_size_m) * cell_size_m
upper <- ceiling(bounds[c("xmax", "ymax")] / cell_size_m) * cell_size_m
grid_size <- as.integer(round((upper - lower) / cell_size_m))
template <- rast(ncols = grid_size[1], nrows = grid_size[2],
                 xmin = lower[1], xmax = upper[1], ymin = lower[2], ymax = upper[2],
                 crs = st_crs(aoi)$wkt)

squares <- st_make_grid(aoi, cellsize = cell_size_m, offset = unname(lower), n = grid_size)
cells <- st_sf(cell_id = cellFromXY(template, st_coordinates(st_centroid(squares))),
               geometry = squares, agr = "constant") |>
  st_intersection(aoi) |>
  mutate(area_m2 = as.numeric(st_area(geometry))) |>
  filter(area_m2 > 0) |>
  arrange(cell_id)

# Predict at one point inside each clipped cell, including the edge cells.
prediction_points <- st_sf(cell_id = cells$cell_id,
                            geometry = st_point_on_surface(st_geometry(cells)))
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
st_write(cells, file.path(output_folder, "prediction_grid.gpkg"),
         delete_layer = TRUE, quiet = TRUE)

# 2.1.2 Make three predictions in carbon units ----
methods <- c("Pooled area mean", "IDW", "Matérn kriging")

predict_stock <- function(method, training, target, settings = NULL) {
  if (method == "Pooled area mean") {
    # Average replicate cores within each plot before giving plots equal weight.
    plot_means <- tapply(training$stock_kg_m2, training$`Plot ID`, mean)
    return(tibble(stock = rep(mean(plot_means), nrow(target)), sd = NA_real_,
                  log_mean = NA_real_, log_variance = NA_real_))
  }
  if (method == "IDW") {
    # Average stocks in carbon units, with closer measurements weighted more.
    fit <- idw(stock_kg_m2 ~ 1, training, target, idp = settings$power,
               nmax = settings$neighbours, debug.level = 0)
    return(tibble(stock = fit$var1.pred, sd = NA_real_,
                  log_mean = NA_real_, log_variance = NA_real_))
  }

  sill <- var(training$log_stock)
  model <- vgm(sill * (1 - nugget_fraction), "Mat", settings$scale_m,
               nugget = sill * nugget_fraction, kappa = settings$smoothness)
  fit <- krige(log_stock ~ 1, training, target, model = model, debug.level = 0)
  # The lognormal mean includes half the log variance. Use it in maps and scores.
  log_variance <- pmax(fit$var1.var, 0)
  stock_mean <- exp(fit$var1.pred + log_variance / 2)
  tibble(stock = stock_mean, sd = stock_mean * sqrt(expm1(log_variance)),
         log_mean = fit$var1.pred, log_variance = log_variance)
}

model_settings <- setNames(list(NULL, idw_settings, matern_settings), methods)

# 2.1.3 Compare the same whole held-out plots ----
held_out <- function(method, settings) {
  bind_rows(lapply(unique(cores$`Plot ID`), function(plot_id) {
    test <- cores$`Plot ID` == plot_id
    prediction <- predict_stock(method, cores[!test, ], cores[test, ], settings)
    tibble(method = method, core_id = cores$`Core ID`[test], plot_id = plot_id,
           observed = cores$stock_kg_m2[test], predicted = prediction$stock,
           log_mean = prediction$log_mean, log_variance = prediction$log_variance)
  }))
}

validation <- bind_rows(lapply(methods, function(method) {
  held_out(method, model_settings[[method]])
})) |>
  mutate(depth_cm = depth_cm, error = predicted - observed,
         log_error = log(predicted) - log(observed),
         covered_90 = abs(log(observed) - log_mean) <= qnorm(0.95) * sqrt(log_variance))

validation_summary <- validation |>
  group_by(method, depth_cm) |>
  summarise(held_out_plots = n_distinct(plot_id), rmse_log = sqrt(mean(log_error^2)),
            rmse_kg_m2 = sqrt(mean(error^2)), mae_kg_m2 = mean(abs(error)),
            bias_kg_m2 = mean(error), coverage_90 = if (all(is.na(covered_90))) NA_real_
              else mean(covered_90, na.rm = TRUE), .groups = "drop")
print(validation_summary, width = Inf)
write_csv(validation, file.path(output_folder, "held_out_predictions.csv"))
write_csv(validation_summary, file.path(output_folder, "validation_summary.csv"))

selected_models <- bind_rows(
  tibble(method = "IDW", power = idw_settings$power, neighbours = idw_settings$neighbours),
  tibble(method = "Matérn kriging", scale_m = matern_settings$scale_m,
         smoothness = matern_settings$smoothness, nugget_fraction = nugget_fraction)
) |>
  left_join(select(validation_summary, method, depth_cm, rmse_log), by = "method") |>
  select(power, neighbours, rmse_log, method, scale_m, smoothness, nugget_fraction, depth_cm)
write_csv(selected_models, file.path(output_folder, "selected_models.csv"))

validation_plot <- ggplot(validation, aes(observed, predicted)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2) + facet_wrap(~ method) + coord_equal() + theme_bw() +
  labs(title = "Leave-one-plot-out comparison",
       x = "Observed stock (kg C/m²)", y = "Predicted mean stock (kg C/m²)",
       caption = "The example informed the teaching settings, so these scores are exploratory.")
print(validation_plot)
ggsave(file.path(output_folder, "held_out_comparison.png"),
       validation_plot, width = 9, height = 4, dpi = 180)

# 2.1.4 Map the full-data fits and kriging uncertainty ----
estimates <- setNames(lapply(methods, function(method) {
  predict_stock(method, cores, prediction_points, model_settings[[method]])
}), methods)
file_prefix <- c("area_based", "idw", "matern")
for (i in seq_along(methods)) {
  prediction <- estimates[[i]]
  bands <- data.frame(mean_kg_c_m2 = prediction$stock)
  if (methods[i] == "Matérn kriging") {
    bands$sd_kg_c_m2 <- prediction$sd
    bands$log_mean <- prediction$log_mean
    bands$log_variance <- prediction$log_variance
  }
  raster <- rast(template, nlyrs = ncol(bands))
  pixels <- matrix(NA_real_, nrow = ncell(raster), ncol = ncol(bands))
  pixels[cells$cell_id, ] <- as.matrix(bands)
  values(raster) <- pixels
  names(raster) <- names(bands)
  writeRaster(raster, file.path(output_folder, paste0(file_prefix[i], "_", depth_cm, "cm.tif")),
              overwrite = TRUE)
}

# For each method, multiply by the area inside the boundary before summing.
map_totals <- bind_rows(lapply(methods, function(method) {
  carbon_kg <- sum(estimates[[method]]$stock * cells$area_m2)
  tibble(method = method, depth_cm = depth_cm, area_m2 = sum(cells$area_m2),
         mean_kg_m2 = carbon_kg / sum(cells$area_m2), total_mg_c = carbon_kg / 1000)
}))
print(map_totals)
write_csv(map_totals, file.path(output_folder, "map_totals.csv"))

panels <- bind_rows(lapply(methods, function(method) {
  st_sf(method = method, stock = estimates[[method]]$stock, geometry = st_geometry(cells))
}))
panels$method <- factor(panels$method, levels = methods)
stock_map <- ggplot(panels) +
  geom_sf(aes(fill = stock), colour = NA) +
  geom_sf(data = aoi, fill = NA, colour = "grey45", linewidth = 0.2) +
  geom_sf(data = cores, shape = 21, fill = "white", size = 1.5) +
  facet_wrap(~ method, nrow = 1) + scale_fill_viridis_c(name = "kg C/m²") +
  labs(title = paste0("Local sediment carbon stocks, 0–", depth_cm, " cm"),
       subtitle = paste(unique(records$data_source), collapse = ", ")) +
  theme_minimal() + theme(legend.position = "bottom")
print(stock_map)
ggsave(file.path(output_folder, paste0("local_comparison_", depth_cm, "cm.png")),
       stock_map, width = 11, height = 5, dpi = 180)

# This SD is pointwise uncertainty conditional on the fitted variogram.
cells$kriging_sd <- estimates[["Matérn kriging"]]$sd
uncertainty_map <- ggplot(cells) +
  geom_sf(aes(fill = kriging_sd), colour = NA) +
  geom_sf(data = aoi, fill = NA, colour = "grey45", linewidth = 0.2) +
  geom_sf(data = cores, shape = 21, fill = "white", size = 1.5) +
  scale_fill_viridis_c(name = "SD (kg C/m²)") + theme_minimal() +
  labs(title = paste0("Matérn prediction uncertainty, 0–", depth_cm, " cm"))
print(uncertainty_map)
ggsave(file.path(output_folder, paste0("matern_uncertainty_", depth_cm, "cm.png")),
       uncertainty_map, width = 7, height = 6, dpi = 180)

# 2.1.5 Optional parameter rankings and zone summaries ----
if (run_optional) {
  # These folds can rank settings. Scores for winners are still exploratory.
  rank_settings <- function(method, candidates) {
    candidates$rmse_log <- vapply(seq_len(nrow(candidates)), function(i) {
      result <- held_out(method, candidates[i, ])
      sqrt(mean((log(result$predicted) - log(result$observed))^2))
    }, numeric(1))
    arrange(candidates, rmse_log)
  }
  idw_ranking <- rank_settings("IDW", expand.grid(power = c(1, 2, 4), neighbours = c(4, Inf)))
  matern_ranking <- rank_settings("Matérn kriging", expand.grid(
    scale_m = c(1000, 5000, 20000), smoothness = c(0.5, 1.5)
  ))
  print(idw_ranking)
  print(matern_ranking)
  write_csv(idw_ranking, file.path(output_folder, "idw_rankings.csv"))
  write_csv(matern_ranking, file.path(output_folder, "matern_rankings.csv"))

  plot_stocks <- records |>
    group_by(`Plot ID`, zone) |>
    summarise(stock = mean(stock_kg_m2), .groups = "drop")
  zone_stats <- plot_stocks |>
    group_by(zone) |>
    summarise(plots = n(), mean_kg_m2 = mean(stock), se_kg_m2 = sd(stock) / sqrt(n()),
              .groups = "drop")
  zones <- boundary |>
    filter(feature_type == "zone") |>
    select(zone) |>
    group_by(zone) |>
    summarise() |>
    mutate(area_m2 = as.numeric(st_area(geometry))) |>
    left_join(zone_stats, by = "zone")
  pooled <- plot_stocks |>
    summarise(group = "Pooled area mean", plots = n(), mean_kg_m2 = mean(stock),
              se_kg_m2 = sd(stock) / sqrt(n()), area_m2 = as.numeric(st_area(aoi)))
  zone_rows <- st_drop_geometry(zones) |> rename(group = zone)
  area_summary <- bind_rows(pooled, zone_rows) |>
    mutate(depth_cm = depth_cm, total_mg_c = mean_kg_m2 * area_m2 / 1000,
           total_se_mg_c = se_kg_m2 * area_m2 / 1000)
  # Add the zone totals when zones have measurements and cover the study area.
  if (nrow(zones) && isTRUE(all.equal(sum(zones$area_m2), as.numeric(st_area(aoi))))) {
    stratified <- area_summary |>
      filter(group != "Pooled area mean") |>
      summarise(group = "Stratified estimate", depth_cm = first(depth_cm), plots = sum(plots),
                area_m2 = sum(area_m2), total_mg_c = sum(total_mg_c),
                mean_kg_m2 = 1000 * total_mg_c / area_m2,
                total_se_mg_c = sqrt(sum(total_se_mg_c^2)),
                se_kg_m2 = 1000 * total_se_mg_c / area_m2)
    area_summary <- bind_rows(area_summary, stratified)
  }
  print(area_summary)
  write_csv(area_summary, file.path(output_folder, "area_summary.csv"))
  st_write(zones, file.path(output_folder, "area_by_zone.gpkg"), delete_layer = TRUE, quiet = TRUE)
}
