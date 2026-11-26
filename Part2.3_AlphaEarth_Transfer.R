# Part 2.3 optional | Build an external AlphaEarth reference surface
# Run from the Version 1 workshop folder after Parts 1 and 2.1.
# install.packages(c("sf", "terra", "dplyr", "ggplot2"))

mapping_file <- "outputs/script1/mapping_data.csv"
part2_folder <- "outputs/script2_local"
embedding_folder <- "data/covariate_transfer"
reference_metadata_file <- "data/reference/janousek_core_locations.csv.gz"
output_folder <- "outputs/script3_alphaearth"

embedding_year <- 2024
bandwidth <- 0.10            # Smaller values favour the most similar donors.
reference_states <- c("AK", "BC", "WA", "OR")
reference_habitats <- c("EM", "SG", "FL", "TS")  # Pooled regional example.
exclude_studies <- character()  # For new field data, exclude any overlapping donor studies.
library(sf)
library(terra)
library(dplyr)
library(ggplot2)

# 2.3.1 Read the local stocks, prediction grid and reference cores ----
records <- read.csv(mapping_file, check.names = FALSE,
                    colClasses = c("Core ID" = "character", "Plot ID" = "character"))
depth_cm <- unique(records$reporting_depth_cm)
if (length(depth_cm) != 1L || !depth_cm %in% c(30, 50, 100)) {
  stop("Part 1 must use a reference depth of 30, 50 or 100 cm for this lesson.")
}
cells <- st_read(file.path(part2_folder, "prediction_grid.gpkg"), quiet = TRUE)
# Read the Part 2.1 raster for its extent, cell size and cell numbering.
template <- rast(file.path(part2_folder, paste0("area_based_", depth_cm, "cm.tif")))
grid_points <- st_sf(cell_id = cells$cell_id,
                     geometry = st_point_on_surface(st_geometry(cells)))
# Local cores are shown on the plot for orientation only.
cores <- st_as_sf(records, coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(st_crs(cells))

embedding_columns <- paste0("var", 1:64)
stock_column <- paste0("0-", depth_cm)
reference_file <- file.path(embedding_folder, paste0("alphaearth_", embedding_year, "_janousek_cores.csv"))
reference <- read.csv(reference_file, check.names = FALSE, na.strings = c("NA", "", "-9999"),
                      colClasses = c("Core ID" = "character"))
metadata <- read.csv(reference_metadata_file, colClasses = "character") |>
  transmute(`Core ID` = paste(study_id, core_id, sep = "/"), study_id, state, ecosystem,
            sampled_cm = suppressWarnings(as.numeric(sub("^[>~]\\s*", "", core_depth))))
# Core IDs include study IDs. The exported stock values are already in kg C/m².
donors <- reference |>
  transmute(`Core ID`, stock = .data[[stock_column]], embedding_year, across(all_of(embedding_columns))) |>
  inner_join(metadata, by = "Core ID") |>
  filter(embedding_year == .env$embedding_year, state %in% reference_states,
         ecosystem %in% reference_habitats, !study_id %in% exclude_studies,
         sampled_cm >= depth_cm, is.finite(stock), stock > 0)

# 2.3.2 Weight reference cores by cosine similarity ----
# Use the same 10 m mosaic at field coordinates and at Part 2.1 prediction points.
file_pattern <- paste0("^alphaearth_", embedding_year, "_aoi(-[[:alnum:]-]+)?\\.tif$")
embedding_files <- list.files(embedding_folder, pattern = file_pattern, full.names = TRUE)
if (!length(embedding_files)) stop("Save the same-year AlphaEarth AOI GeoTIFF or tiles in ", embedding_folder, ".")
single_raster <- file.path(embedding_folder, paste0("alphaearth_", embedding_year, "_aoi.tif"))
if (single_raster %in% embedding_files && length(embedding_files) > 1L) {
  stop("Keep either the single AlphaEarth AOI GeoTIFF or its tiles for this year.")
}
embeddings <- if (length(embedding_files) == 1L) rast(embedding_files) else vrt(embedding_files)
if (nlyr(embeddings) != length(embedding_columns)) stop("The AOI export should have 64 bands in order.")

unit_vectors <- function(values) {
  x <- as.matrix(values)
  x[!is.finite(x) | x == -9999] <- NA_real_
  lengths <- sqrt(rowSums(x^2))
  lengths[lengths == 0] <- NA_real_
  x / lengths
}
extract_vectors <- function(points) {
  xy <- st_coordinates(st_transform(points, st_crs(crs(embeddings))))
  unit_vectors(terra::extract(embeddings, xy))
}

donor_vectors <- unit_vectors(donors[, embedding_columns])
complete_donors <- complete.cases(donor_vectors)
donors <- donors[complete_donors, ]
donor_vectors <- donor_vectors[complete_donors, , drop = FALSE]
if (nrow(donors) < 2L) stop("No usable pool of reference cores at this depth and habitat filter.")
print(count(donors, state, ecosystem, name = "donors"))

if (!is.finite(bandwidth) || bandwidth <= 0) stop("Use a positive cosine bandwidth.")

reference_estimate <- function(vectors) {
  result <- data.frame(reference_stock = rep(NA_real_, nrow(vectors)),
                       effective_donors = NA_real_, max_similarity = NA_real_)
  valid <- complete.cases(vectors)
  if (!any(valid)) return(result)
  # The dot product of two unit vectors is their cosine similarity.
  similarity <- tcrossprod(vectors[valid, , drop = FALSE], donor_vectors)
  best_match <- apply(similarity, 1, max)
  weights <- exp((similarity - best_match) / bandwidth)
  weights <- weights / rowSums(weights)
  result$reference_stock[valid] <- drop(weights %*% donors$stock)
  result$effective_donors[valid] <- 1 / rowSums(weights^2)
  result$max_similarity[valid] <- best_match
  result
}
cores <- bind_cols(cores, reference_estimate(extract_vectors(cores)))
grid_points <- bind_cols(grid_points, reference_estimate(extract_vectors(grid_points)))

# 2.3.3 Save the independent reference estimate ----
# Local stocks have not been used to build or calibrate this surface.
# The effective donor count measures weight concentration, not uncertainty.
values_on_grid <- st_drop_geometry(grid_points)[,
  c("reference_stock", "effective_donors", "max_similarity")]
pixels <- matrix(NA_real_, nrow = ncell(template), ncol = 3L)
pixels[grid_points$cell_id, ] <- as.matrix(values_on_grid)
reference_map <- rast(template, nlyrs = 3)
values(reference_map) <- pixels
names(reference_map) <- c("reference_stock_kg_m2", "effective_donors", "max_similarity")

out <- file.path(output_folder, paste0(depth_cm, "cm"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
writeRaster(reference_map, file.path(out, "alphaearth_reference.tif"), overwrite = TRUE)
write.csv(st_drop_geometry(cores), file.path(out, "core_reference.csv"), row.names = FALSE)
covered <- is.finite(grid_points$reference_stock)
coverage <- tibble(depth_cm = depth_cm, embedding_year = embedding_year, donors = nrow(donors),
                   grid_cells = nrow(grid_points), covered_cells = sum(covered),
                   covered_area_m2 = sum(cells$area_m2[covered]))
print(coverage)
write.csv(coverage, file.path(out, "donor_coverage.csv"), row.names = FALSE)

cells$reference_stock <- grid_points$reference_stock
reference_plot <- ggplot() +
  geom_sf(data = cells[covered, ], aes(fill = reference_stock), colour = NA) +
  geom_sf(data = cores, size = 1.2, shape = 21, fill = "white") +
  scale_fill_viridis_c(name = "kg C/m²") +
  labs(title = paste0("AlphaEarth reference stock, 0-", depth_cm, " cm"),
       subtitle = paste(nrow(donors), "published cores weighted by landscape similarity")) +
  theme_minimal()
print(reference_plot)
ggsave(file.path(out, "alphaearth_reference.png"), reference_plot, width = 8, height = 6)
