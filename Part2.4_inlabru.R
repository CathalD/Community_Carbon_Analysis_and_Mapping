# Part 2.4 | Estimate the stock surface and study-area total with inlabru
# Run from the Version 1 workshop folder after Parts 1 and 2.1.
# Install sf, terra, fmesher, inlabru and ggplot2 from CRAN, and INLA from
# https://www.r-inla.org/download-install.

mapping_file <- "outputs/script1/mapping_data.csv"
part2_folder <- "outputs/script2_local"
output_folder <- "outputs/script2_inlabru"

# Mesh distances are in metres. Priors describe the field on the log stock scale.
mesh_spacing_m <- 600
mesh_max_edge_m <- c(1200, 2500)
mesh_buffer_m <- c(1000, 3000)
mesh_cutoff_m <- 250
prior_range <- c(1000, 0.05)   # P(range < 1000 m) = 0.05.
prior_sigma <- c(0.5, 0.05)    # P(field SD > 0.5 log units) = 0.05.
posterior_draws <- 500
random_seed <- 32L

# Set to c("environment", "reference") to compare both predictors below.
comparison_predictors <- character()
environment_file <- "data/covariates/sentinel1_vh_db.tif"
# To test elevation as the environmental input, use "data/covariates/elevation_m.tif".
reference_file <- NULL  # NULL uses the independent AlphaEarth reference for this depth.

library(sf)
library(terra)
library(fmesher)
library(inlabru)
library(ggplot2)

# 2.4.1 Read the measured stocks and shared prediction grid ----
records <- read.csv(mapping_file, check.names = FALSE,
                    colClasses = c("Core ID" = "character", "Plot ID" = "character"))
depth_cm <- unique(records$reporting_depth_cm)
if (length(depth_cm) != 1L || !is.finite(depth_cm)) {
  stop("Run Part 1 with one common reporting depth.")
}
depth_label <- paste0("0-", depth_cm, " cm")

cells <- st_read(file.path(part2_folder, "prediction_grid.gpkg"), quiet = TRUE)
template <- rast(file.path(part2_folder, paste0("area_based_", depth_cm, "cm.tif")))
# These are the original Part 1 cores eligible for a log-stock model.
positive <- is.finite(records$stock_kg_m2) & records$stock_kg_m2 > 0
cores <- st_as_sf(records[positive, ], coords = c("Longitude", "Latitude"), crs = 4326)
cores <- st_transform(cores, st_crs(cells))
cores$log_stock <- log(cores$stock_kg_m2)

# Use the same within-cell point as Part 2.1 and retain each clipped area.
grid_points <- st_sf(cell_id = cells$cell_id, area_m2 = cells$area_m2,
                     geometry = st_point_on_surface(st_geometry(cells)))
if (!identical(as.numeric(grid_points$cell_id),
               as.numeric(cellFromXY(template, st_coordinates(grid_points))))) {
  stop("The grid and raster template do not match. Rerun Part 2.1.")
}

# 2.4.2 Fit a local mean and a spatial field ----
# Include the core locations and one grid point per coarse square in the mesh.
xy <- st_coordinates(grid_points)
mesh_points <- xy[!duplicated(floor(xy / mesh_spacing_m)), , drop = FALSE]
mesh <- fm_mesh_2d(loc = rbind(mesh_points, st_coordinates(cores)),
                   crs = st_crs(cells), max.edge = mesh_max_edge_m,
                   offset = mesh_buffer_m, cutoff = mesh_cutoff_m)
carbon_spde <- INLA::inla.spde2.pcmatern(mesh, constr = TRUE,
                                       prior.range = prior_range, prior.sigma = prior_sigma)

# Observed log stock = mean + Matérn field + independent observation error.
components <- ~ carbon_mean(1) + carbon_field(geometry, model = carbon_spde)
observations <- bru_obs(log_stock ~ carbon_mean + carbon_field,
                        family = "gaussian", data = cores)
fit <- bru(components, observations,
           options = list(num.threads = "1:1", control.compute = list(config = TRUE)))

# 2.4.3 Draw whole stock maps and add up each map ----
# Rows are grid cells and columns are joint posterior draws. Each draw preserves
# the spatial dependence across cells. Observation error stays out of the surface.
set.seed(random_seed)
stock_draws <- as.matrix(inlabru::generate(
  fit, newdata = grid_points, formula = ~ exp(carbon_mean + carbon_field),
  n.samples = posterior_draws, seed = random_seed
))

# Back-transform each draw before summarizing in kg C/m².
cells$mean_kg_m2 <- rowMeans(stock_draws)
cells$posterior_sd_kg_m2 <- apply(stock_draws, 1, sd)
# Each prediction point represents its clipped cell. kg C/m² × m² = kg C.
# Sum each draw over cells and convert to Mg C.
total_mg_c <- colSums(stock_draws * grid_points$area_m2) / 1000
# Equal-tail 95% posterior credible interval for the total.
interval <- quantile(total_mg_c, c(0.025, 0.975), names = FALSE)

total_summary <- data.frame(
  depth_cm = depth_cm, n_cores = nrow(cores), n_cells = nrow(cells),
  area_m2 = sum(grid_points$area_m2), n_draws = length(total_mg_c),
  mean_total_mg_c = mean(total_mg_c), median_total_mg_c = median(total_mg_c),
  lower_95_mg_c = interval[1], upper_95_mg_c = interval[2]
)
print(total_summary)

# 2.4.4 Save the stock and uncertainty maps and the total ----
out <- file.path(output_folder, paste0(depth_cm, "cm"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(total_summary, file.path(out, "study_area_total.csv"), row.names = FALSE)
write.csv(data.frame(draw = seq_along(total_mg_c), total_mg_c = total_mg_c),
          file.path(out, "study_area_total_draws.csv"), row.names = FALSE)

stock_raster <- rast(template, nlyrs = 2)
pixels <- matrix(NA_real_, nrow = ncell(template), ncol = 2)
pixels[cells$cell_id, ] <- cbind(cells$mean_kg_m2, cells$posterior_sd_kg_m2)
values(stock_raster) <- pixels
names(stock_raster) <- c("mean_kg_m2", "posterior_sd_kg_m2")
writeRaster(stock_raster, file.path(out, "stock_and_uncertainty.tif"), overwrite = TRUE)

stock_plot <- ggplot(cells) +
  geom_sf(aes(fill = mean_kg_m2), colour = NA) +
  geom_sf(data = cores, shape = 21, fill = "white", size = 1.6) +
  scale_fill_viridis_c(name = "kg C/m²") +
  coord_sf(datum = NA) + theme_minimal() +
  labs(title = paste("Posterior mean carbon stock at", depth_label),
       subtitle = paste(unique(cores$data_source), collapse = ", "))

uncertainty_plot <- ggplot(cells) +
  geom_sf(aes(fill = posterior_sd_kg_m2), colour = NA) +
  geom_sf(data = cores, shape = 21, fill = "white", size = 1.6) +
  scale_fill_viridis_c(name = "SD (kg C/m²)") +
  coord_sf(datum = NA) + theme_minimal() +
  labs(title = paste("Stock uncertainty at", depth_label),
       subtitle = "Posterior standard deviation of the latent stock at each cell")

print(stock_plot)
print(uncertainty_plot)
ggsave(file.path(out, "stock_map.png"), stock_plot, width = 8, height = 5)
ggsave(file.path(out, "uncertainty_map.png"), uncertainty_plot, width = 8, height = 5)

# Optional | Compare added information using held-out plots ----
if (length(comparison_predictors) > 0L) {
  # Use an observed environmental layer and/or an independent reference.
  # A surface fitted to the local carbon cores would leak held-out stocks.
  if (is.null(reference_file)) {
    rebuilt <- file.path("outputs/script3_alphaearth", paste0(depth_cm, "cm"),
                         "alphaearth_reference.tif")
    bundled <- file.path("data/reference", paste0("alphaearth_reference_", depth_cm, "cm.tif"))
    reference_file <- if (file.exists(rebuilt)) rebuilt else bundled
  }
  predictor_files <- c(environment = environment_file, reference = reference_file)
  for (predictor in comparison_predictors) {
    predictor_raster <- rast(predictor_files[[predictor]])[[1]]
    points <- st_transform(cores, st_crs(crs(predictor_raster)))
    values <- terra::extract(predictor_raster, st_coordinates(points))[[1]]
    values[!is.finite(values) | values == -9999] <- NA_real_
    cores[[predictor]] <- values
  }

  # Use the same sampled plots in every model. Always retain the full local map above.
  matched <- cores[complete.cases(st_drop_geometry(cores)[comparison_predictors]), ]
  plot_ids <- unique(matched$`Plot ID`)
  if (length(plot_ids) < 5L) stop("Use predictors with values on at least five common plots.")
  candidate_terms <- c(environment = "environment_effect", reference = "reference_effect")
  model_predictors <- c(list(Local = character()),
                        setNames(as.list(comparison_predictors), comparison_predictors))
  if (length(comparison_predictors) == 2L) {
    model_predictors[["environment + reference"]] <- comparison_predictors
  }

  # Add linear slopes to the same mean and Matérn field.
  predictor_components <- c(
    environment = "environment_effect(environment, model = 'linear', prec.linear = 1)",
    reference = "reference_effect(reference, model = 'linear', prec.linear = 1)"
  )
  fold_predictions <- lapply(plot_ids, function(plot_id) {
    hold <- matched$`Plot ID` == plot_id
    training <- matched[!hold, ]
    testing <- matched[hold, ]
    for (predictor in comparison_predictors) {
      center <- mean(training[[predictor]])
      spread <- sd(training[[predictor]])
      if (spread == 0) stop("Each predictor must vary within every training set.")
      training[[predictor]] <- (training[[predictor]] - center) / spread
      testing[[predictor]] <- (testing[[predictor]] - center) / spread
    }
    do.call(rbind, lapply(names(model_predictors), function(method) {
      active_predictors <- model_predictors[[method]]
      candidate <- reformulate(c(attr(terms(components), "term.labels"),
                                 predictor_components[active_predictors]))
      model_terms <- c("carbon_mean", "carbon_field", unname(candidate_terms[active_predictors]))
      observed <- bru_obs(reformulate(model_terms, response = "log_stock"),
                          family = "gaussian", data = training)
      fold_fit <- bru(candidate, observed,
                      options = list(num.threads = "1:1", control.compute = list(config = TRUE)))
      prediction <- as.formula(paste("~ exp(", paste(model_terms, collapse = " + "), ")"))
      draws <- inlabru::generate(fold_fit, newdata = testing, formula = prediction,
                                 n.samples = 200, seed = random_seed)
      data.frame(method = method, plot_id = plot_id, core_id = testing$`Core ID`,
                 observed_kg_m2 = testing$stock_kg_m2, predicted_kg_m2 = rowMeans(as.matrix(draws)))
    }))
  })
  held_out <- do.call(rbind, fold_predictions)
  held_out$error_kg_m2 <- held_out$predicted_kg_m2 - held_out$observed_kg_m2
  comparison <- data.frame(
    method = names(model_predictors), held_out_plots = length(plot_ids),
    rmse_kg_m2 = vapply(names(model_predictors), function(method) {
      sqrt(mean(held_out$error_kg_m2[held_out$method == method]^2))
    }, numeric(1))
  )
  print(comparison, row.names = FALSE)
  write.csv(held_out, file.path(out, "held_out_predictions.csv"), row.names = FALSE)
  write.csv(comparison, file.path(out, "validation_summary.csv"), row.names = FALSE)
}
