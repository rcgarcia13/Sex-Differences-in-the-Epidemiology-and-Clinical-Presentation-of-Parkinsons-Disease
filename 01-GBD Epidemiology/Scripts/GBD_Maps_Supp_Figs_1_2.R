packages <- c("ggplot2", "sf", "dplyr", "ggrepel", "scales", "ragg")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
invisible(lapply(packages, library, character.only = TRUE))

sf::sf_use_s2(FALSE)

ratio_limit <- 2
out <- "Figures_revised"
dir.create(out, showWarnings = FALSE)
dir.create("Map_data", showWarnings = FALSE)

rates <- read.csv("ASPR_ASIR_by_country.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8")
stopifnot(
  nrow(rates) == 204L,
  !anyDuplicated(rates$iso3),
  !anyDuplicated(rates$location_id),
  all(is.finite(rates$male_ASIR) & rates$male_ASIR > 0),
  all(is.finite(rates$female_ASIR) & rates$female_ASIR > 0),
  all(is.finite(rates$male_ASPR) & rates$male_ASPR > 0),
  all(is.finite(rates$female_ASPR) & rates$female_ASPR > 0)
)

rates <- rates |>
  mutate(
    ASIR_ratio = male_ASIR / female_ASIR,
    ASPR_ratio = male_ASPR / female_ASPR
  )

shape_zip <- "Map_data/ne_10m_admin_0_map_units.zip"
shape_file <- "Map_data/ne_10m_admin_0_map_units.shp"
if (!file.exists(shape_file)) {
  if (!file.exists(shape_zip)) {
    download.file(
      "https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_0_map_units.zip",
      shape_zip,
      mode = "wb"
    )
  }
  unzip(shape_zip, exdir = "Map_data")
}

world <- st_read(shape_file, quiet = TRUE)
names(world) <- tolower(names(world))
world <- world[world$continent != "Antarctica", ]

world$iso3 <- NA_character_
for (field in intersect(c("gu_a3", "iso_a3", "iso_a3_eh"), names(world))) {
  candidate <- as.character(world[[field]])
  take <- is.na(world$iso3) & candidate %in% rates$iso3
  world$iso3[take] <- candidate[take]
}

world <- world |>
  left_join(rates, by = "iso3", na_matches = "never")

crs_map <- "+proj=eqearth +datum=WGS84 +units=m +no_defs"
world <- world |>
  st_make_valid() |>
  sf::st_wrap_dateline(options = c("WRAPDATELINE=YES", "DATELINEOFFSET=10"), quiet = TRUE) |>
  st_transform(crs_map)

matched <- world |> filter(!is.na(iso3))
matched$map_area <- as.numeric(st_area(matched))

poly_parts <- matched |>
  select(iso3, continent, map_area) |>
  st_cast("MULTIPOLYGON", warn = FALSE) |>
  st_cast("POLYGON", warn = FALSE)
poly_parts$part_area <- as.numeric(st_area(poly_parts))
anchor_parts <- poly_parts |>
  group_by(iso3) |>
  slice_max(part_area, n = 1, with_ties = FALSE) |>
  ungroup()
anchor_points <- suppressWarnings(st_point_on_surface(anchor_parts))
anchor_xy <- st_coordinates(anchor_points)
labels <- cbind(st_drop_geometry(anchor_parts), X = anchor_xy[, 1], Y = anchor_xy[, 2])

manual_lonlat <- data.frame(
  iso3 = c("RUS", "CAN", "USA", "CHL", "ARG", "NOR", "JPN", "KAZ", "GRL", "AUS", "BRA"),
  lon = c(105, -102, -98, -71, -64, 12, 138, 68, -42, 134, -53),
  lat = c(62, 62, 39, -35, -38, 66, 37, 48, 74, -25, -10),
  stringsAsFactors = FALSE
)
manual_sf <- st_as_sf(manual_lonlat, coords = c("lon", "lat"), crs = 4326) |>
  st_transform(crs_map)
manual_xy <- st_coordinates(manual_sf)
manual_positions <- data.frame(iso3 = manual_lonlat$iso3, X = manual_xy[, 1], Y = manual_xy[, 2])
labels <- labels |>
  select(iso3, continent, map_area, X, Y) |>
  left_join(manual_positions, by = "iso3", suffix = c("", "_manual")) |>
  mutate(
    X = ifelse(is.na(X_manual), X, X_manual),
    Y = ifelse(is.na(Y_manual), Y, Y_manual)
  ) |>
  select(iso3, continent, map_area, X, Y)

unit_name <- intersect(c("geounit", "name_long", "name"), names(matched))[1]
unit_key <- data.frame(iso3 = matched$iso3, map_unit = as.character(matched[[unit_name]])) |>
  distinct()
write.csv(unit_key, file.path(out, "Map_unit_join_audit.csv"), row.names = FALSE)

audit <- rates |>
  mutate(
    mapped = iso3 %in% labels$iso3,
    ASIR_saturated = ASIR_ratio > ratio_limit | ASIR_ratio < 1 / ratio_limit,
    ASPR_saturated = ASPR_ratio > ratio_limit | ASPR_ratio < 1 / ratio_limit
  )
write.csv(audit, file.path(out, "Country_code_key_and_ratio_audit.csv"), row.names = FALSE)
if (any(!audit$mapped)) {
  warning("Unmatched GBD locations: ", paste(audit$location_name[!audit$mapped], collapse = "; "))
}
message(sum(audit$mapped), " of 204 GBD locations matched to map units.")

break_ratios <- c(0.5, 2 / 3, 1, 1.5, 2)
break_labels <- c("<=0.5", "0.67", "1.0", "1.5", ">=2.0")

central_america <- c("BLZ", "GTM", "HND", "SLV", "NIC", "CRI", "PAN")
caribbean <- c("CUB", "HTI", "DOM", "JAM", "PRI", "BHS", "TTO", "BRB",
               "ATG", "DMA", "GRD", "KNA", "LCA", "VCT", "VIR", "BMU",
               "ABW", "CUW", "SXM", "TCA", "CYM", "VGB", "AIA", "MSR", "MAF", "BLM", "GLP", "MTQ")
africa_coast <- c("MAR", "DZA", "TUN", "LBY", "EGY", "MRT", "SEN", "GMB", "GNB", "GIN", "SLE", "LBR",
                  "CIV", "GHA", "TGO", "BEN", "NGA", "CMR", "GAB", "COG", "COD", "AGO", "NAM", "ZAF",
                  "MOZ", "TZA", "KEN", "SOM", "DJI", "ERI", "SDN", "ETH", "MDG", "COM", "MUS", "SYC", "CPV", "STP")
middle_east_small <- c("LBN", "ISR", "PSE", "KWT", "QAT", "BHR", "ARE", "OMN", "ARM", "AZE", "GEO", "ALB", "MNE", "BIH", "HRV", "SVN", "MKD")
pacific_small <- c("FJI", "VUT", "SLB", "FSM", "MHL", "PLW", "NRU", "WSM", "TON", "TUV", "KIR")
fixed_codes <- manual_lonlat$iso3
labels <- labels |>
  mutate(crowded = (continent == "Europe" |
                    iso3 %in% c(central_america, caribbean, africa_coast, middle_east_small, pacific_small)) &
                    !iso3 %in% fixed_codes,
         global_label = map_area >= 6e10 | iso3 %in% fixed_codes |
                        (continent == "Europe" & map_area >= 5e9) |
                        iso3 %in% central_america |
                        iso3 %in% africa_coast |
                        iso3 %in% middle_east_small |
                        (iso3 %in% pacific_small & map_area >= 5e8) |
                        (iso3 %in% caribbean & map_area >= 1e9))

map_plot <- function(metric, region = NULL, all_labels = FALSE) {
  ratio_col <- paste0(metric, "_ratio")
  metric_name <- if (metric == "ASIR") "Age-standardized incidence" else "Age-standardized prevalence"
  w <- world
  l <- labels
  if (!is.null(region)) {
    w <- w |> filter(continent == region)
    l <- l[l$continent == region, , drop = FALSE]
  }
  if (is.null(region) && !all_labels) {
    l <- l[l$global_label, , drop = FALSE]
  }
  w$log_ratio <- log2(w[[ratio_col]])
  title <- paste(metric_name, "of Parkinson's disease")
  subtitle <- if (is.null(region)) "GBD 2023 | Male-to-female rate ratios" else paste("GBD 2023 |", region)
  note <- paste0(
    "Red: higher female rate; white: equal rates; blue: higher male rate. Gray: no matched GBD estimate.\n",
    "Base-2 logarithmic color scale centered at M:F = 1.0; colors saturate at M:F ratios <=0.5 and >=2.0.\n",
    if (is.null(region)) "ISO alpha-3 codes; leader lines connect displaced labels in crowded regions, including Europe, coastal Africa, Central America, the Caribbean, and selected smaller regions. See regional maps and country key for smaller locations.\n" else "ISO alpha-3 labels identify mapped GBD locations; see country key for exact ratios.\n",
    "Source: Global Burden of Disease Study 2023. Boundaries: Natural Earth."
  )

  base <- ggplot(w) +
    geom_sf(aes(fill = log_ratio), color = "grey90", linewidth = 0.10, linejoin = "mitre") +
    scale_fill_gradient2(
      low = "#C83227",
      mid = "#FFFFFF",
      high = "#3126BB",
      midpoint = 0,
      limits = c(-1, 1),
      breaks = log2(break_ratios),
      labels = break_labels,
      trans = "identity",
      oob = scales::squish,
      na.value = "grey65",
      name = "Male:female rate ratio\n(log2 color scale)",
      guide = guide_colorbar(
        barheight = grid::unit(65, "mm"),
        barwidth = grid::unit(5, "mm"),
        display = "rectangles"
      )
    ) +
    coord_sf(crs = crs_map, datum = NA, clip = "off", expand = FALSE) +
    labs(title = title, subtitle = subtitle, caption = note) +
    theme_void(base_size = 12, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = 17, hjust = 0, margin = margin(b = 7)),
      plot.subtitle = element_text(size = 13, margin = margin(b = 10)),
      plot.caption = element_text(size = 9, hjust = 0, lineheight = 1.1, margin = margin(t = 10)),
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10),
      legend.position = "right",
      plot.margin = margin(12, 20, 12, 20),
      plot.background = element_rect(fill = "white", color = NA)
    )

  if (is.null(region) && !all_labels) {
    l$move_label <- l$crowded
  } else {
    l$move_label <- !l$iso3 %in% fixed_codes
  }
  fixed <- l[!l$move_label, , drop = FALSE]
  l$repel_label <- ifelse(l$move_label, l$iso3, "")

  base <- base + geom_text(
    data = fixed,
    aes(x = X, y = Y, label = iso3),
    inherit.aes = FALSE,
    size = 2.7,
    color = "black"
  )

  if (any(l$move_label)) {
    base <- base + geom_text_repel(
      data = l,
      aes(x = X, y = Y, label = repel_label),
      inherit.aes = FALSE,
      seed = 2023,
      size = 2.7,
      color = "black",
      segment.color = "grey35",
      segment.size = 0.25,
      min.segment.length = 0,
      box.padding = 0.40,
      point.padding = 0.15,
      force = 2,
      force_pull = 0.8,
      max.overlaps = Inf,
      max.iter = 50000,
      max.time = 15
    )
  }
  base
}

pdf_device <- function(filename, width, height, ...) {
  grDevices::pdf(file = filename, width = width, height = height,
                 useDingbats = FALSE, ...)
}

tiff_device <- function(filename, width, height, bg = "white", ...) {
  ragg::agg_tiff(filename, width = width, height = height, units = "in", res = 600, compression = "lzw", background = bg)
}

png_device <- function(filename, width, height, bg = "white", ...) {
  ragg::agg_png(filename, width = width, height = height, units = "in", res = 600, background = bg)
}

regions <- sort(unique(labels$continent))
for (metric in c("ASIR", "ASPR")) {
  fig <- if (metric == "ASIR") "Supplementary_Figure_2_ASIR" else "Supplementary_Figure_3_ASPR"
  p <- map_plot(metric)
  ggsave(file.path(out, paste0(fig, ".pdf")), p, device = pdf_device, width = 14, height = 9, units = "in", bg = "white")
  ggsave(file.path(out, paste0(fig, ".png")), p, device = png_device, width = 14, height = 9, units = "in", dpi = 600, bg = "white")
  ggsave(file.path(out, paste0(fig, ".tiff")), p, device = tiff_device, width = 14, height = 9, units = "in", dpi = 600, bg = "white")
  pdf_device(file.path(out, paste0(fig, "_Country_labels.pdf")), 18, 12)
  print(map_plot(metric, all_labels = TRUE))
  for (region in regions) print(map_plot(metric, region, all_labels = TRUE))
  grDevices::dev.off()
}

writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
message("Finished. Review label placement in Figures_revised/ and make any final manual tweaks if needed.")
