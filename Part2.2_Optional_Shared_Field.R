# Optional Part 2.2 | Compare a shared spatial field with a fixed predictor
# Run from the Version 1 workshop folder after Parts 1 and 2.1.
# Uses the supplied elevation and Sentinel-1 VH exports.
# Requires sf, terra, dplyr, tidyr, ggplot2, fmesher, INLA and inlabru.

mapping_file <- "outputs/script1/mapping_data.csv"
grid_file <- "outputs/script2_local/prediction_grid.gpkg"
part2_folder <- "outputs/script2_local"
covariate_folder <- "data/covariates"
output_folder <- "outputs/script2_shared_field"

layers_to_test <- c("elevation_m", "sentinel1_vh_db")
shared_layers <- layers_to_test  # Run the shared-field model for each eligible layer.
auxiliary_spacing_m <- 600  # One auxiliary observation per roughly 600 m square.
loo_draws <- 100
map_draws <- 200

library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(fmesher)
library(inlabru)

# 2.2.1 Read the same stocks and prediction locations as Part 2.1 ----
records <- read.csv(mapping_file, check.names = FALSE,
                    colClasses = c("Core ID" = "character", "Plot ID" = "character"))
depth_cm <- unique(records$reporting_depth_cm)
if (length(depth_cm) != 1L || !is.finite(depth_cm)) {
  stop("Run Part 1 to export one common reporting depth.")
}
depth_label <- paste0("0-", depth_cm, " cm")
cells <- st_read(grid_file, quiet = TRUE)
# The Part 2.1 raster preserves the original extent, resolution and cell order.
template <- rast(file.path(part2_folder, paste0("area_based_", depth_cm, "cm.tif")))
grid_points <- st_sf(cell_id = cells$cell_id,
                     geometry = st_point_on_surface(st_geometry(cells)))
cores <- records |>
  filter(is.finite(stock_kg_m2), stock_kg_m2 > 0) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(st_crs(cells)) |>
  mutate(log_stock = log(stock_kg_m2))

# 2.2.2 Extract each layer at the cores and on the shared grid ----
layer_files <- setNames(file.path(covariate_folder, paste0(layers_to_test, ".tif")),
                        layers_to_test)
available <- names(layer_files)[file.exists(layer_files)]
if (!length(available)) stop("Save the coastal GeoTIFFs from Earth Engine in ", covariate_folder, ".")
if (length(setdiff(layers_to_test, available))) {
  message("Waiting for GeoTIFFs: ", paste(setdiff(layers_to_test, available), collapse = ", "))
}

extract_layer <- function(image, points) {
  xy <- st_coordinates(st_transform(points, st_crs(crs(image))))
  z <- terra::extract(image, xy)[[1]]
  z[!is.finite(z) | z == -9999] <- NA_real_
  z
}
for (layer in available) {
  image <- rast(layer_files[[layer]])[[1]]
  cores[[layer]] <- extract_layer(image, cores)
  grid_points[[layer]] <- extract_layer(image, grid_points)
}

coverage <- bind_rows(lapply(available, function(layer) {
  covered_cores <- is.finite(cores[[layer]])
  grid_values <- grid_points[[layer]][is.finite(grid_points[[layer]])]
  plots <- n_distinct(cores$`Plot ID`[covered_cores])
  core_values <- n_distinct(cores[[layer]][covered_cores])
  model_status <- case_when(
    plots < 5L ~ "Skipped: fewer than five plots have values",
    core_values == 1L ~ "Skipped: all sampled cores have the same value",
    core_values < 3L ~ "Skipped: fewer than three distinct core values",
    n_distinct(grid_values) < 2L ~ "Skipped: no variation across grid cells",
    TRUE ~ "Ready"
  )
  tibble(layer = layer, cores_with_values = sum(covered_cores), plots = plots,
         distinct_core_values = core_values, grid_cells = length(grid_values),
         total_grid_cells = nrow(grid_points), model_status = model_status)
}))
print(coverage, width = Inf)

# Each eligible predictor is compared with a local baseline on the same plots.
out <- file.path(output_folder, paste0(depth_cm, "cm"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(coverage, file.path(out, "covariate_coverage.csv"), row.names = FALSE)
write.csv(st_drop_geometry(cores), file.path(out, "core_covariates.csv"), row.names = FALSE)

relationships <- st_drop_geometry(cores) |>
  select(stock_kg_m2, zone, all_of(available)) |>
  tidyr::pivot_longer(all_of(available), names_to = "layer", values_to = "value") |>
  filter(is.finite(value)) |>
  mutate(label = recode(layer, elevation_m = "Elevation (m)",
                         sentinel1_vh_db = "Sentinel-1 VH backscatter (dB)"))
if (nrow(relationships)) {
  relationship_plot <- ggplot(relationships, aes(value, stock_kg_m2, colour = zone)) +
    geom_point(size = 2) + facet_wrap(~ label, scales = "free_x") +
    labs(x = NULL, y = "Carbon stock (kg C/m²)", title = paste("Core stocks at", depth_label),
         subtitle = paste(unique(records$data_source), collapse = ", ")) +
    theme_bw()
  print(relationship_plot)
  ggsave(file.path(out, "stock_vs_covariates.png"), relationship_plot, width = 9, height = 5)
}

# 2.2.3 Set up the local, fixed predictor and shared field models ----
# Take one grid point per coarse square. These points also span the mesh domain.
coarse_sample <- function(points) {
  square <- floor(st_coordinates(points) / auxiliary_spacing_m)
  points[!duplicated(square), ]
}
mesh_xy <- rbind(st_coordinates(coarse_sample(grid_points)), st_coordinates(cores))
mesh <- fm_mesh_2d(loc = mesh_xy, crs = st_crs(cells), max.edge = c(1200, 2500),
                   offset = c(1000, 3000), cutoff = 250)
# Prior: 5% chance of a correlation range shorter than 1 km.
carbon_spde <- INLA::inla.spde2.pcmatern(mesh, constr = TRUE,
                                       prior.range = c(1000, 0.05), prior.sigma = c(0.5, 0.05))
auxiliary_spde <- INLA::inla.spde2.pcmatern(mesh, constr = TRUE,
                                          prior.range = c(1000, 0.05), prior.sigma = c(1, 0.05))

local_components <- ~ carbon_mean(1) + carbon_field(geometry, model = carbon_spde)
fixed_components <- ~ carbon_mean(1) + carbon_field(geometry, model = carbon_spde) +
  layer_effect(layer_z, model = "linear")
joint_components <- ~ carbon_mean(1) + auxiliary_mean(1) +
  auxiliary_field(geometry, model = auxiliary_spde) +
  carbon_share(geometry, copy = "auxiliary_field", fixed = FALSE,
               hyper = list(beta = list(prior = "normal", param = c(0, 1))))

fit_stock <- function(method, training, target, draws, auxiliary_obs = NULL) {
  fit_options <- list(num.threads = "1:1")
  if (method == "Local mean + Matérn field") {
    obs <- bru_obs(log_stock ~ carbon_mean + carbon_field, family = "gaussian", data = training)
    fit <- bru(local_components, obs, options = fit_options)
    stock <- ~ exp(carbon_mean + carbon_field)
  } else if (method == "Fixed predictor") {
    obs <- bru_obs(log_stock ~ carbon_mean + carbon_field + layer_effect,
                   family = "gaussian", data = training)
    fit <- bru(fixed_components, obs, options = fit_options)
    stock <- ~ exp(carbon_mean + carbon_field + layer_effect)
  } else {
    # The external observations estimate the shared field. Carbon learns its loading.
    obs <- bru_obs(log_stock ~ carbon_mean + carbon_share, family = "gaussian", data = training)
    fit <- bru(joint_components, auxiliary_obs, obs, options = fit_options)
    stock <- ~ exp(carbon_mean + carbon_share)
  }
  # Posterior mean and SD of the latent stock surface, in kg C/m².
  prediction <- predict(fit, target, stock, n.samples = draws)
  tibble(mean = prediction$mean, sd = prediction$sd)
}

# 2.2.4 Compare held-out plots and map the fitted models ----
set.seed(32)
validation_rows <- list()

for (layer in available) {
  status <- coverage$model_status[coverage$layer == layer]
  if (status != "Ready") {
    message(layer, " | ", status)
    next
  }

  observed <- cores[is.finite(cores[[layer]]), ]
  target <- grid_points[is.finite(grid_points[[layer]]), ]
  plot_ids <- unique(observed$`Plot ID`)

  # Scale from the available raster, independent of carbon and the held-out folds.
  center <- mean(target[[layer]])
  spread <- sd(target[[layer]])
  observed$layer_z <- (observed[[layer]] - center) / spread
  target$layer_z <- (target[[layer]] - center) / spread
  auxiliary <- coarse_sample(target)
  methods <- c("Local mean + Matérn field", "Fixed predictor")
  external_obs <- NULL
  if (layer %in% shared_layers && nrow(auxiliary) >= 5L) {
    methods <- c(methods, "Shared field")
    external_obs <- bru_obs(layer_z ~ auxiliary_mean + auxiliary_field,
                            family = "gaussian", data = auxiliary)
  }

  # Withhold every core at the same plot. Raster values remain available during prediction.
  validation <- bind_rows(lapply(plot_ids, function(plot_id) {
    message(layer, ": holding out ", plot_id)
    is_test <- observed$`Plot ID` == plot_id
    test <- observed[is_test, ]
    bind_rows(lapply(methods, function(method) {
      prediction <- fit_stock(method, observed[!is_test, ], test, loo_draws, external_obs)
      tibble(layer = layer, method = method, plot_id = plot_id, core_id = test$`Core ID`,
             observed = test$stock_kg_m2, predicted = prediction$mean)
    }))
  })) |>
    mutate(error = predicted - observed)
  validation_rows[[layer]] <- validation

  # Compare maps on the same domain. Leave cells outside the sampled predictor range blank.
  observed_range <- range(observed[[layer]])
  target <- target[between(target[[layer]], observed_range[1], observed_range[2]), ]
  message(layer, ": mapping ", nrow(target), " of ", nrow(grid_points), " grid cells.")
  if (!nrow(target)) next
  mapped <- lapply(methods, fit_stock, training = observed, target = target,
                   draws = map_draws, auxiliary_obs = external_obs)
  means <- do.call(cbind, lapply(mapped, function(x) x$mean))
  sds <- do.call(cbind, lapply(mapped, function(x) x$sd))
  bands <- c("local", "fixed", if (length(methods) == 3L) "shared")
  estimates <- cbind(means, sds)
  raster <- rast(template, nlyrs = ncol(estimates))
  pixels <- matrix(NA_real_, nrow = ncell(raster), ncol = ncol(estimates))
  pixels[target$cell_id, ] <- estimates
  values(raster) <- pixels
  names(raster) <- c(paste0(bands, "_mean_kg_m2"), paste0(bands, "_sd_kg_m2"))
  writeRaster(raster, file.path(out, paste0(layer, "_stock.tif")), overwrite = TRUE)

  panels <- bind_rows(lapply(seq_along(methods), function(i) {
    st_sf(method = methods[i], stock = means[, i],
          geometry = st_geometry(cells)[match(target$cell_id, cells$cell_id)])
  }))
  panels$method <- factor(panels$method, levels = methods)
  comparison <- ggplot(panels) +
    geom_sf(aes(fill = stock), colour = NA) +
    geom_sf(data = cores, size = 1.2, shape = 21, fill = "white") +
    facet_wrap(~ method) + scale_fill_viridis_c(name = "kg C/m²") +
    labs(title = paste("Carbon stock", depth_label, "using", layer),
         subtitle = paste(nrow(target), "cells within the predictor range sampled by cores")) +
    theme_minimal() + theme(legend.position = "bottom")
  print(comparison)
  ggsave(file.path(out, paste0(layer, "_comparison.png")), comparison, width = 11, height = 5)
}

if (length(validation_rows)) {
  held_out <- bind_rows(validation_rows)
  scores <- held_out |>
    group_by(layer, method) |>
    summarise(plots = n_distinct(plot_id), rmse_kg_m2 = sqrt(mean(error^2)),
              mae_kg_m2 = mean(abs(error)), bias_kg_m2 = mean(error), .groups = "drop") |>
    group_by(layer) |>
    mutate(change_in_rmse = rmse_kg_m2 - rmse_kg_m2[method == "Local mean + Matérn field"]) |>
    ungroup()
  print(scores, width = Inf)
  write.csv(held_out, file.path(out, "held_out_predictions.csv"), row.names = FALSE)
  write.csv(scores, file.path(out, "validation_summary.csv"), row.names = FALSE)
}
