# Part 2.2 | Does one environmental layer help predict carbon?
# Run from the workshop folder after Parts 1 and 2.1.
# install.packages(c("sf", "terra", "gstat", "dplyr", "ggplot2"))

mapping_file <- "outputs/script1/mapping_data.csv"
part2_folder <- "outputs/script2_local"
predictor_name <- "sentinel1_vh_db"  # Change to "elevation_m" to inspect elevation.
predictor_files <- c(sentinel1_vh_db = "data/covariates/sentinel1_vh_db.tif",
                     elevation_m = "data/covariates/elevation_m.tif")
predictor_labels <- c(sentinel1_vh_db = "Sentinel-1 VH backscatter (dB)",
                      elevation_m = "Elevation (m)")
predictor_file <- predictor_files[[predictor_name]]
predictor_label <- predictor_labels[[predictor_name]]
output_folder <- "outputs/script2_covariates"

# The bundled VH export covers the full example grid. In this exercise,
# the backscatter is observed and the core stocks are simulated.
matern_scale_m <- 1000
matern_smoothness <- 1.5
nugget_fraction <- 0.05

library(sf)
library(terra)
library(gstat)
library(dplyr)
library(ggplot2)

# 2.2.1 Extract the same predictor at cores and grid points ----
records <- read.csv(mapping_file, check.names = FALSE,
                    colClasses = c("Core ID" = "character", "Plot ID" = "character"))
depth_cm <- unique(records$reporting_depth_cm)
if (length(depth_cm) != 1L) stop("Part 1 must export one common reporting depth.")
depth_label <- paste0("0–", depth_cm, " cm")

cells <- st_read(file.path(part2_folder, "prediction_grid.gpkg"), quiet = TRUE)
template <- rast(file.path(part2_folder, paste0("area_based_", depth_cm, "cm.tif")))
grid_points <- st_sf(cell_id = cells$cell_id,
                     geometry = st_point_on_surface(st_geometry(cells)))
cores <- records |>
  filter(is.finite(stock_kg_m2), stock_kg_m2 > 0) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(st_crs(cells)) |>
  mutate(log_stock = log(stock_kg_m2))

predictor <- rast(predictor_file)[[1]]
extract_at <- function(points) {
  xy <- st_coordinates(st_transform(points, st_crs(crs(predictor))))
  z <- terra::extract(predictor, xy)[[1]]
  z[!is.finite(z) | z == -9999] <- NA_real_
  z
}
cores$predictor_value <- extract_at(cores)
grid_points$predictor_value <- extract_at(grid_points)

out <- file.path(output_folder, paste0(depth_cm, "cm"), predictor_name)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(st_drop_geometry(cores), file.path(out, "core_covariates.csv"), row.names = FALSE)

# 2.2.2 Look at the relationship at the cores ----
matched <- cores |> filter(is.finite(predictor_value))
plot_ids <- unique(matched$`Plot ID`)
core_values <- n_distinct(matched$predictor_value)
grid_covered <- is.finite(grid_points$predictor_value)

# Compare maps where the predictor is within the range seen at local cores.
inside <- rep(FALSE, nrow(grid_points))
if (nrow(matched)) {
  predictor_range <- range(matched$predictor_value)
  inside <- grid_covered & between(grid_points$predictor_value, predictor_range[1], predictor_range[2])
}
model_status <- case_when(
  length(plot_ids) < 4L ~ "Skipped: fewer than four plots have values",
  core_values == 1L ~ "Skipped: all sampled cores have the same value",
  core_values < 3L ~ "Skipped: fewer than three distinct core values",
  !any(inside) ~ "Skipped: no grid cells are within the sampled predictor range",
  TRUE ~ "Ready"
)
coverage <- tibble(layer = predictor_name, cores_with_values = nrow(matched),
                   plots = length(plot_ids), distinct_core_values = core_values,
                   grid_cells = sum(grid_covered), total_grid_cells = nrow(grid_points),
                   comparison_cells = if (model_status == "Ready") sum(inside) else 0L,
                   model_status = model_status)
print(coverage, width = Inf)
write.csv(coverage, file.path(out, "covariate_coverage.csv"), row.names = FALSE)

relationship <- ggplot(matched, aes(predictor_value, stock_kg_m2)) +
  geom_point(aes(colour = zone), size = 2.5) + theme_bw() +
  labs(title = paste("Measured core stocks,", depth_label), x = predictor_label,
       y = "Stock (kg C/m²)", colour = "Zone",
       subtitle = paste(unique(records$data_source), collapse = ", "))
print(relationship)
ggsave(file.path(out, "stock_vs_covariates.png"), relationship, width = 7, height = 5)

# 2.2.3 Compare local kriging with and without a predictor ----
if (model_status != "Ready") {
  message(predictor_label, ": ", model_status, ".")
} else {
  models <- list("Local Matérn" = log_stock ~ 1,
                 "Matérn + predictor" = log_stock ~ predictor_value)
  predict_stock <- function(formula, training, target) {
    # Estimate residual variability from training cores; hold the shape settings fixed.
    trend <- lm(formula, data = st_drop_geometry(training))
    sill <- max(summary(trend)$sigma^2, 1e-8)
    model <- vgm(sill * (1 - nugget_fraction), "Mat", matern_scale_m,
                 nugget = sill * nugget_fraction, kappa = matern_smoothness)
    fit <- krige(formula, training, target, model = model, debug.level = 0)
    log_variance <- pmax(fit$var1.var, 0)
    stock_mean <- exp(fit$var1.pred + log_variance / 2)
    tibble(stock = stock_mean, sd = stock_mean * sqrt(expm1(log_variance)))
  }

  # Fit both models again after withholding every core in one plot.
  held_out <- bind_rows(lapply(plot_ids, function(plot_id) {
    test <- matched$`Plot ID` == plot_id
    bind_rows(lapply(names(models), function(method) {
      prediction <- predict_stock(models[[method]], matched[!test, ], matched[test, ])
      tibble(layer = predictor_name, method = method, plot_id = plot_id,
             core_id = matched$`Core ID`[test], observed = matched$stock_kg_m2[test],
             predicted = prediction$stock)
    }))
  })) |>
    mutate(error = predicted - observed)
  scores <- held_out |>
    group_by(layer, method) |>
    summarise(plots = n_distinct(plot_id), rmse_kg_m2 = sqrt(mean(error^2)),
              mae_kg_m2 = mean(abs(error)), bias_kg_m2 = mean(error), .groups = "drop") |>
    mutate(change_in_rmse = rmse_kg_m2 - rmse_kg_m2[method == "Local Matérn"])
  print(scores, width = Inf)
  write.csv(held_out, file.path(out, "held_out_predictions.csv"), row.names = FALSE)
  write.csv(scores, file.path(out, "validation_summary.csv"), row.names = FALSE)
}

# 2.2.4 Map both models on the same part of the grid ----
if (model_status == "Ready") {
  target <- grid_points[inside, ]
  local <- predict_stock(models[[1]], matched, target)
  environmental <- predict_stock(models[[2]], matched, target)
  columns <- c("local_mean_kg_m2", "fixed_mean_kg_m2", "local_sd_kg_m2", "fixed_sd_kg_m2")
  pixels <- matrix(NA_real_, nrow = ncell(template), ncol = length(columns))
  pixels[target$cell_id, ] <- cbind(local$stock, environmental$stock, local$sd, environmental$sd)
  raster <- rast(template, nlyrs = length(columns))
  values(raster) <- pixels
  names(raster) <- columns
  writeRaster(raster, file.path(out, paste0(predictor_name, "_stock.tif")), overwrite = TRUE)

  panels <- bind_rows(
    st_sf(method = names(models)[1], stock = local$stock, geometry = st_geometry(cells)[inside]),
    st_sf(method = names(models)[2], stock = environmental$stock, geometry = st_geometry(cells)[inside])
  )
  panels$method <- factor(panels$method, levels = names(models))
  outline <- st_union(st_geometry(cells))
  comparison <- ggplot(panels) +
    geom_sf(aes(fill = stock), colour = NA) +
    geom_sf(data = outline, fill = NA, colour = "grey45", linewidth = 0.2) +
    geom_sf(data = matched, shape = 21, fill = "white", size = 1.5) +
    facet_wrap(~ method) + scale_fill_viridis_c(name = "kg C/m²") +
    theme_minimal() + theme(legend.position = "bottom", panel.spacing.x = grid::unit(0.3, "in")) +
    labs(title = paste("Environmental comparison,", depth_label),
         subtitle = paste(predictor_label, "·", sum(inside), "cells within the sampled range"))
  print(comparison)
  ggsave(file.path(out, paste0(predictor_name, "_comparison.png")),
         comparison, width = 10, height = 5, dpi = 180)
}
