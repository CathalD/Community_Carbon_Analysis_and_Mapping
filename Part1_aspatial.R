# Blue Carbon Analysis and Mapping Workshop, Version 1 — Part 1
# In RStudio, set the working directory to the workshop folder, then run line by line.
# Install once if needed:
# install.packages(c("readxl", "dplyr", "readr", "tidyr", "ggplot2", "BlueCarbon"))

workbook <- "data/field/blue_carbon_field_cores.xlsm"
# For new field data, fill data/field/blue_carbon_field_cores_blank.xlsx and edit
# workbook and data_label.
reference_file <- "data/reference/janousek_core_locations.csv.gz"
reporting_depth_cm <- 100
output_folder <- "outputs/script1"  # Keep this path for the existing Script 2.
data_label <- "Simulated cores"       # Change this label when using your own field data.

library(readxl)
library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)

# 1.1 Read and organize the core data ----
# Ingest the excel file of the your field and lab data:
settings <- read_excel(workbook, sheet = "7. Settings", skip = 3, col_types = "text")
default_diameter_cm <- as.numeric(settings$Value[settings$Parameter == "CORER_DIAMETER_CM"]) # The size of the core opening
# Both the values are used to convert the lab measurment for "LOI" to carbon
loi_intercept <- as.numeric(settings$Value[settings$Parameter == "LOI_OC_INTERCEPT"])
loi_slope <- as.numeric(settings$Value[settings$Parameter == "LOI_OC_SLOPE"])

plots <- read_excel(workbook, sheet = "1. Plot & Site Log", skip = 3, col_types = "text") |>
  filter(!is.na(`Plot ID`)) |>
  transmute(`Plot ID`, plot_latitude = as.numeric(Latitude),
            plot_longitude = as.numeric(Longitude), plot_zone = Location,
            habitat_record = coalesce(`Observed habitat`, `Wetland type`))

# Both field data and comparison data will have a "habitat label", here we will make sure they align
habitat_codes <- c(
  em = "EM", "salt marsh" = "EM", saltmarsh = "EM", "tidal marsh" = "EM",
  "emergent marsh" = "EM", sg = "SG", seagrass = "SG", eelgrass = "SG",
  "seagrass meadow" = "SG", "eelgrass meadow" = "SG",
  fl = "FL", tideflat = "FL", "tidal flat" = "FL", mudflat = "FL", "mud flat" = "FL",
  ts = "TS", "tidal swamp" = "TS", "tidal forest" = "TS", "tidal forested wetland" = "TS"
)
habitat_names <- c(EM = "Salt marsh", SG = "Seagrass", FL = "Tideflat", TS = "Tidal swamp")

# Ingest the datasheet containing "Core-level information from the datashet
cores <- read_excel(workbook, sheet = "2. Core Log", skip = 3, col_types = "text") |>
  filter(!is.na(`Core ID`)) |>
  transmute(
    `Core ID`, `Plot ID`, Latitude = as.numeric(Latitude), Longitude = as.numeric(Longitude),
    zone = `Sampling zone`, inserted_cm = as.numeric(`Inserted length (cm)`),
    recovered_cm = as.numeric(`Recovered length (cm)`),
    compaction_assumption = `Compaction assumption`,
    diameter_cm = coalesce(as.numeric(`Internal diameter override (cm)`), default_diameter_cm)
  ) |>
  left_join(plots, by = "Plot ID") |>
  mutate(
    Latitude = coalesce(Latitude, plot_latitude), Longitude = coalesce(Longitude, plot_longitude),
    zone = coalesce(zone, plot_zone, "Unspecified"),
    ecosystem = unname(habitat_codes[tolower(trimws(habitat_record))]),
    habitat = coalesce(unname(habitat_names[ecosystem]), "Unclassified"),
    compaction_pct = case_when(
      inserted_cm >= recovered_cm & recovered_cm > 0 ~ 100 * (1 - recovered_cm / inserted_cm),
      is.na(inserted_cm) & is.na(recovered_cm) &
        tolower(compaction_assumption) == "assume none" ~ 0
    )
  ) |>
  select(-plot_latitude, -plot_longitude, -plot_zone)

sections <- read_excel(workbook, sheet = "3. Sediment Data", skip = 3, col_types = "text") |>
  filter(!is.na(`Core ID`)) |>
  transmute(
    `Core ID`, `Plot ID`, `Section ID`,
    recovered_top_cm = as.numeric(`Recovered top (cm)`),
    recovered_bottom_cm = as.numeric(`Recovered bottom (cm)`),
    dry_mass_g = as.numeric(`Whole-slice dry mass (g)`),
    direct_oc_pct = as.numeric(`Organic carbon (%)`),
    total_carbon_pct = as.numeric(`Total carbon (%)`),
    inorganic_carbon_pct = as.numeric(`Inorganic carbon (%)`),
    loi_pct = as.numeric(`LOI₅₅₀ (%)`)
  ) |>
  left_join(cores, by = c("Core ID", "Plot ID")) |>
  mutate(
    # Prefer direct OC. Use TC minus IC only when both were measured.
    # LOI needs the local calibration entered in the workbook Settings sheet.
    organic_carbon_pct = case_when(
      !is.na(direct_oc_pct) ~ direct_oc_pct,
      between(total_carbon_pct, 0, 100) & between(inorganic_carbon_pct, 0, 100) &
        total_carbon_pct >= inorganic_carbon_pct ~
        total_carbon_pct - inorganic_carbon_pct,
      is.na(total_carbon_pct) & is.na(inorganic_carbon_pct) & between(loi_pct, 0, 100) ~
        loi_intercept + loi_slope * loi_pct
    ),
    recovered_thickness_cm = recovered_bottom_cm - recovered_top_cm,
    recovered_dbd_g_cm3 = dry_mass_g / (pi * (diameter_cm / 2)^2 * recovered_thickness_cm)
  )

# 1.2 Calculate carbon stocks ----
# Use only placed slices with known compaction and physical dimensions.
# Missing compaction is not assumed to be zero; record "assume none" in the log
# only when justified. The correction assumes uniform compression and full recovery.
corrected_sections <- sections |>
  filter(is.finite(compaction_pct), compaction_pct >= 0, compaction_pct < 100,
         recovered_top_cm >= 0, recovered_thickness_cm > 0,
         is.na(recovered_cm) | recovered_bottom_cm <= recovered_cm + 1e-6,
         is.finite(diameter_cm), diameter_cm > 0, is.finite(dry_mass_g), dry_mass_g > 0) |>
  BlueCarbon::decompact(core = "Core ID", compaction = "compaction_pct",
                       mind = "recovered_top_cm", maxd = "recovered_bottom_cm",
                       dbd = "recovered_dbd_g_cm3") |>
  rename(top_cm = mind_corrected, bottom_cm = maxd_corrected,
         dry_bulk_density_g_cm3 = dbd_corrected) |>
  mutate(thickness_cm = bottom_cm - top_cm, midpoint_cm = (top_cm + bottom_cm) / 2)

# BlueCarbon corrects both depths and dry bulk density above
measured_sections <- corrected_sections |>
  filter(is.finite(organic_carbon_pct), between(organic_carbon_pct, 0, 100),
         is.finite(dry_bulk_density_g_cm3), dry_bulk_density_g_cm3 > 0) |>
  arrange(`Core ID`, top_cm, bottom_cm) |>
  group_by(`Core ID`) |>
  # Exclude overlapping slices so the same depth is never counted twice.
  filter(top_cm >= lag(cummax(bottom_cm), default = 0) - 1e-6,
         bottom_cm <= lead(top_cm, default = Inf) + 1e-6) |>
  mutate(
    # g dry sediment/cm³ × g C/g sediment × cm × 10 = kg C/m².
    section_stock_kg_m2 = dry_bulk_density_g_cm3 * (organic_carbon_pct / 100) * thickness_cm * 10,
    # A partial slice uses its measured mean carbon density, without filling gaps.
    reporting_thickness_cm = pmax(0, pmin(bottom_cm, reporting_depth_cm) - top_cm),
    reporting_stock_kg_m2 = section_stock_kg_m2 * reporting_thickness_cm / thickness_cm,
    continuous_from_surface = cumall(abs(top_cm - lag(bottom_cm, default = 0)) < 1e-6),
    cumulative_stock_kg_m2 = if_else(continuous_from_surface, cumsum(section_stock_kg_m2), NA_real_)
  ) |>
  ungroup()

# All measured sections contribute to sampled stock, including those below a gap.
# For an incomplete profile this is a measured-section sum, not a full-profile estimate.
# A mapping stock needs continuous measured coverage from 0 to the reporting depth.
stock_summary <- measured_sections |>
  group_by(`Core ID`, `Plot ID`) |>
  summarise(
    sampled_depth_cm = max(bottom_cm), measured_thickness_cm = sum(thickness_cm),
    sampled_stock_kg_m2 = sum(section_stock_kg_m2),
    sampled_profile_complete = all(continuous_from_surface),
    stock_coverage_cm = max(c(0, bottom_cm[continuous_from_surface])),
    stock_kg_m2 = if (stock_coverage_cm >= reporting_depth_cm - 1e-6)
      sum(reporting_stock_kg_m2) else NA_real_,
    .groups = "drop"
  )

core_summary <- cores |>
  select(`Core ID`, `Plot ID`, Latitude, Longitude, zone, habitat, ecosystem,
         inserted_cm, recovered_cm, compaction_pct) |>
  left_join(stock_summary, by = c("Core ID", "Plot ID")) |>
  mutate(reporting_depth_cm = reporting_depth_cm, data_source = data_label)

# 1.3 Visualize and summarize the measured stocks ----
profiles <- corrected_sections |>
  select(`Core ID`, zone, midpoint_cm, organic_carbon_pct, dry_bulk_density_g_cm3) |>
  pivot_longer(c(organic_carbon_pct, dry_bulk_density_g_cm3), names_to = "property", values_to = "value") |>
  mutate(property = recode(property, organic_carbon_pct = "Organic carbon (%)",
                           dry_bulk_density_g_cm3 = "Dry bulk density (g/cm³)")) |>
  filter(is.finite(value), value >= 0,
         property != "Organic carbon (%)" | value <= 100)

profiles <- profiles |>
  arrange(`Core ID`, property, midpoint_cm)

profile_plot <- ggplot(
  profiles,
  aes(value, midpoint_cm, colour = zone, group = `Core ID`)
) +
  geom_path(alpha = 0.6) +
  geom_point(alpha = 0.8) +
  scale_y_reverse() +
  facet_wrap(~ property, scales = "free_x") +
  labs(
    title = "Sediment properties by depth",
    subtitle = data_label,
    x = NULL,
    y = "In-situ depth (cm)",
    colour = "Zone"
  ) +
  theme_bw()
print(profile_plot)

# Stop each cumulative curve at the first unmeasured interval.
cumulative_data <- bind_rows(
  measured_sections |> distinct(`Core ID`, zone) |> mutate(bottom_cm = 0, cumulative_stock_kg_m2 = 0),
  measured_sections |> filter(continuous_from_surface) |>
    select(`Core ID`, zone, bottom_cm, cumulative_stock_kg_m2)
)
cumulative_plot <- ggplot(cumulative_data,
                          aes(cumulative_stock_kg_m2, bottom_cm, group = `Core ID`, colour = zone)) +
  geom_path() + geom_point(size = 1.5) +
  geom_hline(yintercept = reporting_depth_cm, linetype = "dashed", colour = "grey50") +
  labs(title = "Cumulative measured carbon stock", subtitle = data_label,
       x = "Carbon stock (kg C/m²)", y = "In-situ depth (cm)", colour = "Zone",
       caption = "Each curve is one core. Curves stop at the first break in measured coverage.") +
  theme_bw()
print(cumulative_plot)

# Inspect the core-level table in R; do not average stocks from different depths.
print(core_summary |> select(`Core ID`, zone, sampled_depth_cm, measured_thickness_cm,
                            sampled_stock_kg_m2, sampled_profile_complete,
                            reporting_depth_cm, stock_kg_m2), n = Inf)
print(core_summary |>
        filter(is.finite(stock_kg_m2)) |>
        group_by(zone) |>
        summarise(cores = n(), mean_kg_m2 = mean(stock_kg_m2), sd_kg_m2 = sd(stock_kg_m2),
                  .groups = "drop"))

mapping_data <- core_summary |>
  filter(is.finite(stock_kg_m2), !is.na(`Plot ID`),
         is.finite(Latitude), abs(Latitude) <= 90, is.finite(Longitude), abs(Longitude) <= 180) |>
  select(`Core ID`, `Plot ID`, Latitude, Longitude, zone, habitat, data_source,
         reporting_depth_cm, stock_kg_m2, `Stock coverage (cm)` = stock_coverage_cm)
# Keep the depth-specific stock column for compatibility with earlier mapping scripts.
mapping_data[[paste0("C Stock 0-", reporting_depth_cm, "cm")]] <- mapping_data$stock_kg_m2

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
write_csv(core_summary, file.path(output_folder, "core_summary.csv"))
write_csv(mapping_data, file.path(output_folder, "mapping_data.csv"))
ggsave(file.path(output_folder, "sediment_profiles.png"), profile_plot, width = 9, height = 5, dpi = 200)
ggsave(file.path(output_folder, "cumulative_carbon_stock.png"), cumulative_plot, width = 8, height = 6, dpi = 200)

# 1.4 Put the measured stocks in regional context ----
# Janousek et al. (2025), doi:10.1029/2024GB008239.
# Compare only published stocks from cores sampled to the same reporting depth.
local_context <- core_summary |>
  filter(is.finite(stock_kg_m2)) |>
  mutate(group = if_else(is.na(ecosystem), "Regional context", habitat))

if (!reporting_depth_cm %in% c(30, 50, 100)) {
  message("Janousek context is available at exactly 30, 50 or 100 cm.")
} else if (!nrow(local_context)) {
  message("No local cores reach the reporting depth for the Janousek comparison.")
} else {
  stock_column <- paste0("carbon_stock_", reporting_depth_cm, "cm")
  janousek <- read_csv(reference_file, col_types = cols(.default = col_character())) |>
    filter(state %in% c("AK", "BC", "WA", "OR"), ecosystem %in% names(habitat_names)) |>
    transmute(
      group = unname(habitat_names[ecosystem]),
      sampled_cm = as.numeric(sub("^[>~]", "", core_depth)),
      stock_kg_m2 = as.numeric(.data[[stock_column]]) / 10  # Mg C/ha to kg C/m².
    ) |>
    filter(sampled_cm >= reporting_depth_cm, is.finite(stock_kg_m2), stock_kg_m2 >= 0)

  reference_context <- filter(janousek, group %in% local_context$group)
  context_note <- "Published cores are grouped by the recorded habitat."
  if (any(local_context$group == "Regional context")) {
    reference_context <- bind_rows(reference_context, mutate(janousek, group = "Regional context"))
    context_note <- "Regional context pools reference habitats for local cores without a habitat label."
  }

  context_counts <- count(local_context, group, name = "local_n") |>
    left_join(count(reference_context, group, name = "reference_n"), by = "group") |>
    mutate(reference_n = coalesce(reference_n, 0L),
           axis_label = paste0(group, "\n", local_n, " local / ", reference_n, " reference"))
  print(select(context_counts, group, local_n, reference_n))

  context_plot <- ggplot() +
    geom_boxplot(data = reference_context, aes(group, stock_kg_m2),
                 fill = "grey90", colour = "grey40", outlier.alpha = 0.25) +
    geom_point(data = local_context, aes(group, stock_kg_m2, colour = zone), size = 2,
               position = position_jitter(width = 0.12, height = 0, seed = 42)) +
    scale_x_discrete(labels = setNames(context_counts$axis_label, context_counts$group)) +
    labs(title = paste0("Carbon stock at 0–", reporting_depth_cm, " cm"), subtitle = data_label,
         x = NULL, y = "Carbon stock (kg C/m²)", colour = "Local zone",
         caption = paste("Boxes show Janousek Pacific Northwest cores. Points show local cores.",
                         context_note, sep = "\n")) +
    theme_bw()
  print(context_plot)
  ggsave(file.path(output_folder, "janousek_comparison.png"), context_plot,
         width = 9, height = 5, dpi = 200)
}

# For the detailed comparisons, run Part1_Optional_Janousek.R in this R session.
