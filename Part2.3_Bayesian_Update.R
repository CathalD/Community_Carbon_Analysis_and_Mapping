# Part 2.3 | Update local kriging with one external layer
# Run from the workshop folder after Parts 1 and 2.1.
# Zhang, Erten & Deutsch (2020): https://geostatisticslessons.com/lessons/bayesianupdating
# install.packages(c("sf", "terra", "gstat", "dplyr", "ggplot2"))

mapping_file <- "outputs/script1/mapping_data.csv"
part2_folder <- "outputs/script2_local"
external_file <- NULL   # NULL uses the rebuilt or bundled AlphaEarth reference for this depth.
external_band <- "reference_stock_kg_m2"  # Use 1 for another aligned, single-band map.
output_folder <- "outputs/script2_bayesian"
matern_scale_m <- 1000
matern_smoothness <- 1.5
nugget_fraction <- 0.05
backtransform_draws <- 500

library(sf)
library(terra)
library(gstat)
library(dplyr)
library(ggplot2)

# 2.3.1 Put the local and external data on the same grid ----
records <- read.csv(mapping_file, check.names = FALSE,
                    colClasses = c("Core ID" = "character", "Plot ID" = "character"))
depth_cm <- unique(records$reporting_depth_cm)
if (length(depth_cm) != 1L || !is.finite(depth_cm)) stop("Part 1 must export one reporting depth.")
cells <- st_read(file.path(part2_folder, "prediction_grid.gpkg"), quiet = TRUE)
template <- rast(file.path(part2_folder, paste0("area_based_", depth_cm, "cm.tif")))
grid_points <- st_sf(cell_id = cells$cell_id,
                     geometry = st_point_on_surface(st_geometry(cells)))
cores <- records |>
  filter(is.finite(stock_kg_m2), stock_kg_m2 >= 0) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(st_crs(cells))

if (is.null(external_file)) {
  rebuilt <- file.path("outputs/script3_alphaearth", paste0(depth_cm, "cm"), "alphaearth_reference.tif")
  bundled <- file.path("data/reference", paste0("alphaearth_reference_", depth_cm, "cm.tif"))
  external_file <- if (file.exists(rebuilt)) rebuilt else bundled
}
if (!file.exists(external_file)) {
  stop("Run Part2.3_AlphaEarth_Transfer.R for this depth, or set external_file to an independent map.")
}
external_raster <- rast(external_file)[[external_band]]
extract_external <- function(points) {
  xy <- st_coordinates(st_transform(points, st_crs(crs(external_raster))))
  x <- terra::extract(external_raster, xy)[[1]]
  x[!is.finite(x) | x == -9999] <- NA_real_
  x
}
cores$external <- extract_external(cores)
grid_points$external <- extract_external(grid_points)
# Comparing both models on the same sampled plots makes the effect of the update visible.
cores <- cores[is.finite(cores$external), ]
plot_ids <- unique(cores$`Plot ID`)
if (length(plot_ids) < 5L || n_distinct(cores$stock_kg_m2) < 3L ||
    n_distinct(grid_points$external, na.rm = TRUE) < 3L) {
  stop("The comparison needs at least five matched plots and a varying external layer on the grid.")
}
message("External layer: ", external_file)

# 2.3.2 Transform both variables to normal scores ----
# Give tied values the same midpoint rank. Use a bounded empirical back-transform.
score_lookup <- function(x) {
  values <- sort(x[is.finite(x)])
  scores <- qnorm((rank(values, ties.method = "average") - 0.5) / length(values))
  keep <- !duplicated(values)
  list(forward = approxfun(values[keep], scores[keep], rule = 2),
       back = approxfun(scores[keep], values[keep], rule = 2))
}
# The external transform depends only on the independent grid, never on local stocks.
external_lookup <- score_lookup(grid_points$external)
grid_points$external_score <- external_lookup$forward(grid_points$external)
cores$external_score <- external_lookup$forward(cores$external)

# Simple kriging uses the standard-normal mean 0 and a unit total sill.
variogram_model <- vgm(1 - nugget_fraction, "Mat", matern_scale_m,
                       nugget = nugget_fraction, kappa = matern_smoothness)
normal_draws <- qnorm((seq_len(backtransform_draws) - 0.5) / backtransform_draws)

# Back-transform the Gaussian distribution before taking stock means and SDs.
# With a small sample the empirical lookup stops at the observed stock range.
stock_summary <- function(score_mean, score_variance, back) {
  n <- length(score_mean)
  result <- tibble(mean = rep(NA_real_, n), sd = rep(NA_real_, n),
                   lower_90 = rep(NA_real_, n), upper_90 = rep(NA_real_, n))
  valid <- is.finite(score_mean) & is.finite(score_variance)
  if (!any(valid)) return(result)
  mu <- score_mean[valid]
  sigma <- sqrt(pmax(0, score_variance[valid]))
  score_draws <- mu + outer(sigma, normal_draws)
  stocks <- matrix(back(as.vector(score_draws)), nrow = length(mu))
  result$mean[valid] <- rowMeans(stocks)
  result$sd[valid] <- sqrt(pmax(0, rowMeans(stocks^2) - result$mean[valid]^2))
  result$lower_90[valid] <- back(mu + qnorm(0.05) * sigma)
  result$upper_90[valid] <- back(mu + qnorm(0.95) * sigma)
  result
}

# 2.3.3 Combine the two Gaussian conditionals ----
predict_update <- function(training, target) {
  # When holding out a plot, learn the carbon transform and correlation on training plots.
  carbon_lookup <- score_lookup(training$stock_kg_m2)
  training$carbon_score <- carbon_lookup$forward(training$stock_kg_m2)
  local_fit <- krige(carbon_score ~ 1, training, target, model = variogram_model,
                     beta = 0, debug.level = 0)
  local_mean <- local_fit$var1.pred
  local_var <- pmin(1, pmax(0, local_fit$var1.var))

  rho <- cor(training$carbon_score, training$external_score)
  rho <- pmin(0.999, pmax(-0.999, rho))
  # With one standardized external predictor, E[Y|X] = rho * X and Var[Y|X] = 1 - rho^2.
  external_mean <- rho * target$external_score
  external_var <- 1 - rho^2
  # The lesson assumes the external and local data are conditionally independent
  # given the true carbon normal score at the prediction point.
  # Zhang et al. Step 3 divides out the shared N(0,1) marginal.
  denominator <- local_var + external_var - local_var * external_var
  updated_mean <- (local_var * external_mean + external_var * local_mean) / denominator
  updated_var <- local_var * external_var / denominator
  updated_var[!is.finite(target$external_score)] <- NA_real_

  list(local = stock_summary(local_mean, local_var, carbon_lookup$back),
       updated = stock_summary(updated_mean, updated_var, carbon_lookup$back),
       rho = rho)
}

# 2.3.4 Compare held-out plots and draw the maps in carbon units ----
held_out <- bind_rows(lapply(plot_ids, function(plot_id) {
  hold <- cores$`Plot ID` == plot_id
  test <- cores[hold, ]
  predictions <- predict_update(cores[!hold, ], test)
  bind_rows(predictions[c("local", "updated")], .id = "model") |>
    mutate(plot_id = plot_id, core_id = rep(test$`Core ID`, 2),
           observed = rep(test$stock_kg_m2, 2), rho = predictions$rho, error = mean - observed,
           covered_90 = between(observed, lower_90, upper_90))
}))
validation <- held_out |>
  group_by(model) |>
  summarise(plots = n_distinct(plot_id), rmse_kg_m2 = sqrt(mean(error^2)),
            mae_kg_m2 = mean(abs(error)), bias_kg_m2 = mean(error),
            coverage_90 = mean(covered_90), .groups = "drop")
print(validation)

predictions <- predict_update(cores, grid_points)
cat("Normal-score correlation at matched cores:", round(predictions$rho, 3), "\n")
out <- file.path(output_folder, paste0(depth_cm, "cm"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(held_out, file.path(out, "held_out_predictions.csv"), row.names = FALSE)
write.csv(validation, file.path(out, "validation_summary.csv"), row.names = FALSE)

bands <- cbind(predictions$local, predictions$updated)
names(bands) <- paste0(rep(c("local", "updated"), each = 4), "_",
                       rep(c("mean_kg_m2", "sd_kg_m2", "lower_90_kg_m2", "upper_90_kg_m2"), 2))
raster <- rast(template, nlyrs = ncol(bands))
pixels <- matrix(NA_real_, nrow = ncell(template), ncol = ncol(bands))
pixels[grid_points$cell_id, ] <- as.matrix(bands)
values(raster) <- pixels
names(raster) <- names(bands)
writeRaster(raster, file.path(out, "bayesian_update.tif"), overwrite = TRUE)

map_panels <- bind_rows(
  st_sf(model = "Local simple kriging", stock = predictions$local$mean,
        sd = predictions$local$sd, geometry = st_geometry(cells)),
  st_sf(model = "Updated with external layer", stock = predictions$updated$mean,
        sd = predictions$updated$sd, geometry = st_geometry(cells))
)
outline <- st_union(st_geometry(cells))
compare_maps <- function(value, legend, title, caption = NULL) {
  ggplot(map_panels) +
    geom_sf(aes(fill = .data[[value]]), colour = NA) +
    geom_sf(data = outline, fill = NA, colour = "grey45", linewidth = 0.2) +
    geom_sf(data = cores, shape = 21, fill = "white", size = 1.4) +
    facet_wrap(~ model) + scale_fill_viridis_c(name = legend) +
    coord_sf(datum = NA) + theme_minimal() + theme(legend.position = "bottom") +
    labs(title = title, caption = caption)
}
stock_map <- compare_maps("stock", "kg C/m²", paste0("Bayesian update of carbon stocks, 0-", depth_cm, " cm"))
uncertainty_map <- compare_maps("sd", "SD (kg C/m²)", "Pointwise conditional stock uncertainty",
  "Cell-level SD with covariance, correlation and score transform fixed. It does not give an area-total interval.")
print(stock_map)
print(uncertainty_map)
ggsave(file.path(out, "bayesian_comparison.png"), stock_map, width = 10, height = 5)
ggsave(file.path(out, "bayesian_uncertainty.png"), uncertainty_map, width = 10, height = 5)
