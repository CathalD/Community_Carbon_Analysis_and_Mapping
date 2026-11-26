# Optional | Explore Janousek regional and depth comparisons
# Run Part1_aspatial.R first in this R session. This uses its measured core sections.

janousek_optional_folder <- file.path(output_folder, "janousek_optional")
dir.create(janousek_optional_folder, recursive = TRUE, showWarnings = FALSE)

# A. Compare published stocks at several depths ----
# Janousek et al. (2025), doi:10.1029/2024GB008239.
# These optional comparisons use the three published depths.
reference_depths_cm <- c(30, 50, 100)
reference_layers_file <- file.path(dirname(reference_file), "janousek_layers_v1.csv.gz")

reference_locations <- read_csv(reference_file, col_types = cols(.default = col_character())) |>
  filter(state %in% c("AK", "BC", "WA", "OR"), ecosystem %in% names(habitat_names)) |>
  mutate(sampled_depth_cm = as.numeric(sub("^[>~]", "", core_depth)))

# Keep only reference cores sampled through the comparison depth. Mg C/ha ÷ 10 = kg C/m².
reference_stocks <- reference_locations |>
  select(core_id, state, ecosystem, estuary_id, sampled_depth_cm, starts_with("carbon_stock_")) |>
  pivot_longer(starts_with("carbon_stock_"), names_to = "depth_cm",
               names_pattern = "carbon_stock_(\\d+)cm", values_to = "published_stock") |>
  mutate(depth_cm = as.numeric(depth_cm), stock_kg_m2 = as.numeric(published_stock) / 10,
         habitat = unname(habitat_names[ecosystem])) |>
  filter(depth_cm %in% reference_depths_cm, sampled_depth_cm >= depth_cm,
         is.finite(stock_kg_m2), stock_kg_m2 >= 0)

# Reuse the measured section stocks. Include only the portion above each depth.
local_stocks_by_depth <- measured_sections |>
  filter(continuous_from_surface) |>
  cross_join(tibble(depth_cm = reference_depths_cm)) |>
  mutate(fraction_in_window = pmax(0, pmin(bottom_cm, depth_cm) - top_cm) / thickness_cm) |>
  group_by(`Core ID`, `Plot ID`, depth_cm) |>
  summarise(stock_kg_m2 = if (max(bottom_cm) >= first(depth_cm) - 1e-6)
              sum(section_stock_kg_m2 * fraction_in_window) else NA_real_,
            .groups = "drop")

local_stocks <- core_summary |>
  select(`Core ID`, `Plot ID`, zone, ecosystem, habitat, stock_coverage_cm, data_source) |>
  cross_join(tibble(depth_cm = reference_depths_cm)) |>
  left_join(local_stocks_by_depth, by = c("Core ID", "Plot ID", "depth_cm"))

reference_summary <- reference_stocks |>
  group_by(ecosystem, habitat, depth_cm) |>
  summarise(ref_cores = n(), ref_estuaries = n_distinct(estuary_id, na.rm = TRUE),
            ref_q25 = quantile(stock_kg_m2, 0.25), ref_median = median(stock_kg_m2),
            ref_q75 = quantile(stock_kg_m2, 0.75), reference_values = list(stock_kg_m2),
            .groups = "drop")

# The percentile is the share of reference cores at or below the local stock.
comparison <- local_stocks |>
  left_join(select(reference_summary, -habitat), by = c("ecosystem", "depth_cm")) |>
  rowwise() |>
  mutate(
    percentile = if (is.finite(stock_kg_m2) && length(reference_values) > 0)
      100 * mean(reference_values <= stock_kg_m2) else NA_real_,
    comparison = case_when(
      !is.finite(stock_kg_m2) ~ "Incomplete field coverage",
      is.na(ecosystem) ~ "Habitat unclassified",
      is.na(ref_cores) ~ "No Janousek cores with matching habitat and depth",
      TRUE ~ "Matched by habitat and depth"
    )
  ) |>
  ungroup() |>
  select(-reference_values)
reference_summary <- select(reference_summary, -reference_values)

# B. Show regional stock context ----
# Regional stock context. Zone lines pool local habitats for visual context.
# Use the comparison table above for habitat-matched results.
zone_stocks <- local_stocks |>
  filter(is.finite(stock_kg_m2)) |>
  group_by(zone, depth_cm) |>
  summarise(mean_kg_m2 = mean(stock_kg_m2), sd_kg_m2 = sd(stock_kg_m2), .groups = "drop")
zone_sd <- zone_stocks |>
  filter(is.finite(sd_kg_m2)) |>
  mutate(lower = mean_kg_m2 - sd_kg_m2, upper = mean_kg_m2 + sd_kg_m2) |>
  pivot_longer(c(lower, upper), values_to = "bound")

depth_panel <- labeller(depth_cm = function(depth) paste0("0–", depth, " cm"))

# Reuse the same plot for habitats and for the salt marsh regions below.
stock_context_plot <- function(reference, title, group_label) {
  counts <- count(reference, depth_cm, reference_group)
  ggplot(reference, aes(stock_kg_m2, reference_group)) +
    geom_boxplot(fill = "grey93", outlier.shape = NA, width = 0.58) +
    geom_point(position = position_jitter(width = 0, height = 0.12, seed = 42),
               colour = "grey35", alpha = 0.35, size = 0.9) +
    geom_blank(data = zone_sd, aes(x = bound), inherit.aes = FALSE) +
    geom_vline(data = zone_sd, aes(xintercept = bound, colour = zone),
               linetype = "dashed", alpha = 0.5, show.legend = FALSE) +
    geom_vline(data = zone_stocks, aes(xintercept = mean_kg_m2, colour = zone), linewidth = 0.8) +
    geom_text(data = counts, aes(x = Inf, label = n), hjust = 1.25, size = 3) +
    facet_wrap(~ depth_cm, scales = "free_x", labeller = depth_panel) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.17))) +
    labs(title = title, subtitle = data_label,
         caption = paste("Grey points are Janousek cores. Numbers show the reference core counts.",
                         "Solid lines show local zone means. Dashed lines show ±1 standard deviation.",
                         "Local lines pool habitats for visual context.", sep = "\n"),
         x = "Carbon stock (kg C/m²)", y = group_label, colour = "Local zone") +
    theme_bw() +
    theme(legend.position = "bottom")
}

stock_plot <- stock_context_plot(
  mutate(reference_stocks, reference_group = habitat),
  "Pacific Northwest carbon stocks by ecosystem", "Ecosystem"
)
print(stock_plot)

# BC estuaries are nested within the BC and Pacific Northwest salt marsh groups.
marsh_stocks <- filter(reference_stocks, ecosystem == "EM")
bc_marsh <- filter(marsh_stocks, state == "BC")
bc_estuaries <- bc_marsh |>
  filter(!is.na(estuary_id)) |>
  mutate(reference_group = paste("BC estuary", estuary_id))
marsh_groups <- c(sort(unique(bc_estuaries$reference_group)), "British Columbia", "Pacific Northwest")
marsh_reference <- bind_rows(
  bc_estuaries,
  mutate(bc_marsh, reference_group = "British Columbia"),
  mutate(marsh_stocks, reference_group = "Pacific Northwest")
) |>
  mutate(reference_group = factor(reference_group, levels = rev(marsh_groups)))

marsh_summary <- marsh_reference |>
  group_by(reference_group, depth_cm) |>
  summarise(ref_cores = n(), ref_median = median(stock_kg_m2),
            ref_q25 = quantile(stock_kg_m2, 0.25), ref_q75 = quantile(stock_kg_m2, 0.75),
            .groups = "drop")
marsh_plot <- stock_context_plot(marsh_reference, "Salt marsh carbon stocks by estuary and region",
                                 "Estuary or region")
print(marsh_plot)

# C. Compare regional sediment profiles ----
# Compare organic carbon, dry bulk density and carbon density through 100 cm.
# Give each core one value per 10 cm bin so finely sliced cores carry equal weight.
profile_metrics <- c(organic_carbon_pct = "Organic carbon (%)",
                     dry_bulk_density_g_cm3 = "Dry bulk density (g/cm³)",
                     carbon_density = "Carbon density (mg C/cm³)")
bin_midpoint <- function(depth) 10 * floor(depth / 10) + 5

zone_profiles <- corrected_sections |>
  arrange(`Core ID`, top_cm, bottom_cm) |>
  group_by(`Core ID`) |>
  filter(top_cm >= lag(cummax(bottom_cm), default = 0) - 1e-6,
         bottom_cm <= lead(top_cm, default = Inf) + 1e-6,
         !duplicated(`Section ID`), !duplicated(`Section ID`, fromLast = TRUE)) |>
  ungroup() |>
  filter(midpoint_cm < max(reference_depths_cm)) |>
  mutate(bin_cm = bin_midpoint(midpoint_cm),
         organic_carbon_pct = if_else(between(organic_carbon_pct, 0, 100), organic_carbon_pct, NA_real_),
         carbon_density = 10 * dry_bulk_density_g_cm3 * organic_carbon_pct) |>
  select(`Core ID`, zone, bin_cm, all_of(names(profile_metrics))) |>
  pivot_longer(all_of(names(profile_metrics)), names_to = "metric", values_to = "value") |>
  filter(is.finite(value)) |>
  group_by(zone, metric, bin_cm, `Core ID`) |>
  summarise(value = mean(value), .groups = "drop_last") |>
  summarise(value = mean(value), .groups = "drop_last") |>
  arrange(bin_cm, .by_group = TRUE) |>
  mutate(profile_run = cumsum(bin_cm - lag(bin_cm, default = first(bin_cm)) > 10)) |>
  ungroup() |>
  mutate(metric = factor(metric, levels = names(profile_metrics), labels = profile_metrics))

reference_layers <- read_csv(
  reference_layers_file,
  col_types = cols_only(profile_id = col_character(), upper_depth = col_double(),
                        lower_depth = col_double(), BDOD = col_double(), OrgC_pct = col_double(),
                        source_interval_reused = col_integer())
) |>
  inner_join(select(reference_locations, core_id, state, ecosystem, sampled_depth_cm),
             by = c("profile_id" = "core_id"), relationship = "many-to-one") |>
  mutate(midpoint_cm = (upper_depth + lower_depth) / 2) |>
  # Ignore reused intervals and layers outside recorded sampling depth.
  filter(source_interval_reused == 0, upper_depth >= 0, lower_depth > upper_depth,
         lower_depth <= sampled_depth_cm, midpoint_cm < max(reference_depths_cm)) |>
  transmute(
    profile_id, state, ecosystem, bin_cm = bin_midpoint(midpoint_cm),
    organic_carbon_pct = if_else(between(OrgC_pct, 0, 100), OrgC_pct, NA_real_),
    dry_bulk_density_g_cm3 = if_else(is.finite(BDOD) & BDOD > 0, BDOD, NA_real_),
    carbon_density = 10 * dry_bulk_density_g_cm3 * organic_carbon_pct
  ) |>
  pivot_longer(all_of(names(profile_metrics)), names_to = "metric", values_to = "value") |>
  filter(is.finite(value)) |>
  group_by(profile_id, state, ecosystem, bin_cm, metric) |>
  summarise(value = median(value), .groups = "drop")

reference_profiles <- bind_rows(
  mutate(reference_layers, reference_group = "Pacific Northwest"),
  reference_layers |> filter(state == "BC", ecosystem == "EM") |>
    mutate(reference_group = "BC salt marsh")
) |>
  group_by(reference_group, metric, bin_cm) |>
  summarise(cores = n(), q10 = quantile(value, 0.10), q25 = quantile(value, 0.25),
            median = median(value), q75 = quantile(value, 0.75), q90 = quantile(value, 0.90),
            .groups = "drop_last") |>
  filter(cores >= 10) |>
  arrange(bin_cm, .by_group = TRUE) |>
  mutate(profile_run = cumsum(bin_cm - lag(bin_cm, default = first(bin_cm)) > 10)) |>
  ungroup() |>
  mutate(metric = factor(metric, levels = names(profile_metrics), labels = profile_metrics),
         reference_group = factor(reference_group, levels = c("Pacific Northwest", "BC salt marsh")))

reference_plot <- ggplot(reference_profiles, aes(median, bin_cm, group = profile_run)) +
  geom_ribbon(aes(xmin = q10, xmax = q90), orientation = "y", fill = "grey89") +
  geom_ribbon(aes(xmin = q25, xmax = q75), orientation = "y", fill = "grey72") +
  geom_path(colour = "grey35", linewidth = 0.65) +
  geom_point(colour = "grey35", size = 0.85) +
  geom_path(data = zone_profiles, aes(value, bin_cm, colour = zone,
                                     group = interaction(zone, profile_run)), linewidth = 0.65) +
  geom_point(data = zone_profiles, aes(value, bin_cm, colour = zone), size = 1.5) +
  scale_y_reverse() +
  facet_grid(reference_group ~ metric, scales = "free_x") +
  labs(title = "Sediment profiles compared with Janousek cores",
       subtitle = paste(data_label, "averaged by zone in 10 cm bins"),
       caption = paste("The grey line shows the Janousek median. Shading shows the middle 50% and 80%.",
                       "Each range uses at least 10 cores. Local curves pool habitats for visual context.",
                       sep = "\n"),
       x = NULL, y = "Depth (cm)", colour = "Local zone") +
  theme_bw() +
  theme(legend.position = "bottom")
print(reference_plot)

print(reference_summary, n = Inf)
print(count(comparison, depth_cm, comparison), n = Inf)
write_csv(comparison, file.path(janousek_optional_folder, "janousek_comparison.csv"))
write_csv(reference_summary, file.path(janousek_optional_folder, "janousek_reference_summary.csv"))
write_csv(marsh_summary, file.path(janousek_optional_folder, "janousek_bc_marsh_summary.csv"))
ggsave(file.path(janousek_optional_folder, "carbon_stock_context.png"), stock_plot, width = 11, height = 5, dpi = 200)
ggsave(file.path(janousek_optional_folder, "janousek_bc_marsh_stocks.png"), marsh_plot, width = 11, height = 6, dpi = 200)
ggsave(file.path(janousek_optional_folder, "janousek_profiles.png"), reference_plot, width = 11, height = 7, dpi = 200)
