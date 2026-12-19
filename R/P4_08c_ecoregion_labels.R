# =============================================================================
# P4_08c_ecoregion_labels.R
# Paper 4, design v3 (19 Dec 2026): Fig 3 and Fig 6 of the manuscript with the
# marine ecoregion boundaries (shared edges, dashed) and names drawn on the
# national maps (panels a), as in Fig 2a. Fig 3 and Fig 6 in the article are
# the "_eco" files written here.
#
# Standalone: it repeats only the parts of P4_08_figures.R that Fig 3 and Fig 6
# need and writes them with the suffix "_eco", next to the P4_08 versions
# without names:
#   <out_dir>/P4_figures_v3/P4_Fig3_agcmap_eco.png / .tif
#   <out_dir>/P4_figures_v3/P4_Fig6_sampling_eco.png / .tif
#   <out_dir>/P4_figures_v3/P4_eco_label_positions.csv  (label positions used)
#
# Reads (out_dir): P4_samples.csv (via read_samples), P4_metrics_summary.csv,
#   P4_ecoregion_summary.csv, P4_distance_coverage_eco.csv, gee_upload/P4_meow_indo.shp
# Reads (CFG$gee_dir): P4_grid500m_agcmean.csv, P4_grid500m_dist.csv,
#   P4_zoom_<site>_layers.tif and _s2rgb.tif (Fig 3 b-e)
#
# Label positions: ECO_LAB below gives one point (lon, lat) per ecoregion of the
# extent, placed in water next to its shelf and clear of the zoom-window boxes of
# Fig 3a. Move a label by editing its lon/lat; set show = FALSE to hide one.
# Ecoregions of the shapefile that are not in ECO_LAB (outside Indonesia) are not
# named unless FIG$eco_label_unlisted = TRUE.
# =============================================================================

source("R/P4_00_config_functions.R")
cat("P4_08c_ecoregion_labels.R | version 2026-12-19b (Fig 3a and 6a with ecoregion names; Fig 6a legend keys)\n")

for (p in c("terra", "patchwork", "maps", "sf")) {
  if (!requireNamespace(p, quietly = TRUE)) stop(sprintf("Package '%s' is needed: install.packages('%s')", p, p))
}
suppressPackageStartupMessages({ library(terra); library(patchwork) })

# -----------------------------------------------------------------------------
# CONFIG -- edit here only (values as in P4_08_figures.R)
# -----------------------------------------------------------------------------
FIG <- list(
  dir        = out_file("P4_figures_v3"),
  gee_dir    = if (!is.null(CFG$gee_dir)) CFG$gee_dir else out_file("gee"),
  meow_shp   = out_file("gee_upload/P4_meow_indo.shp"),
  grid_m     = 500,
  nat_cell   = 0.1,
  nat_xlim   = c(94.5, 141.5),
  nat_ylim   = c(-11.5, 6.5),
  agc_lim    = c(15, 40),
  s2_fact    = 2,
  windows = tibble::tribble(
    ~stem,      ~label,
    "Rote2",    "Rote",
    "Derawan2", "Derawan",
    "Seribu",   "Seribu Islands",
    "Selayar",  "Selayar"),
  base_size  = 9,
  suffix     = "_eco",                 # added to the file names of this script
  # ecoregion layer
  eco_lines      = "shared",           # "shared": only where two ecoregions meet; "all": every
                                       # boundary, as in Fig 2a; "none": names only
  eco_line_col   = "grey35",
  eco_line_width = 0.25,
  eco_line_type  = 2,                  # dashed, as in Fig 2a
  eco_text_col   = "grey15",
  eco_text_size  = 2.5,                # mm, about 7 pt at the 190 mm print width
  eco_text_bg    = 0.65,               # opacity of the white box behind each name (0 = no box)
  eco_label_unlisted = FALSE           # TRUE: also name ecoregions of the shapefile not in ECO_LAB
)
# One label per ecoregion. "label" may hold a line break (\n).
ECO_LAB <- tibble::tribble(
  ~ecoregion,                      ~label,                              ~lon,   ~lat,  ~show,
  "Malacca Strait",                "Malacca\nStrait",                   100.6,   3.4,  TRUE,
  "Western Sumatra",               "Western\nSumatra",                   96.6,  -2.8,  TRUE,
  "Southern Java",                 "Southern Java",                     109.0,  -9.1,  TRUE,
  "Sunda Shelf/Java Sea",          "Sunda Shelf/\nJava Sea",            110.8,  -4.2,  TRUE,
  "Palawan/North Borneo",          "Palawan/\nNorth Borneo",            120.4,   5.6,  TRUE,
  "Sulawesi Sea/Makassar Strait",  "Sulawesi Sea/\nMakassar Strait",    122.3,   3.6,  TRUE,
  "Northeast Sulawesi",            "Northeast\nSulawesi",               124.4,  -0.2,  TRUE,
  "Halmahera",                     "Halmahera",                         129.9,   3.1,  TRUE,
  "Banda Sea",                     "Banda Sea",                         127.3,  -5.6,  TRUE,
  "Lesser Sunda",                  "Lesser Sunda",                      116.8, -10.3,  TRUE,
  "Papua",                         "Papua",                             138.5,  -0.7,  TRUE,
  "Arafura Sea",                   "Arafura Sea",                       137.3,  -9.2,  TRUE
)

DESIGN_LEVELS <- c("pixel", "b100", "b1000", "cluster", "ecoregion")
DESIGN_LABEL  <- c(pixel = "Pixel (<= 10 m)", b100 = "100 m block (10-100 m)",
                   b1000 = "1 km block (100 m-1 km)", cluster = "Meadow cluster (1-20 km)",
                   ecoregion = "Ecoregion (> 20 km)")
DESIGN_COL    <- c(pixel = "#1a9850", b100 = "#91cf60", b1000 = "#d9ef8b",
                   cluster = "#fc8d59", ecoregion = "#d73027")
DIST_DESIGN   <- c("pixel", "b100", "b100", "b1000", "b1000", "b1000",
                   "cluster", "cluster", "cluster", "ecoregion", "ecoregion")   # classes 0-10
AGC_PAL       <- c("#440154", "#472D7B", "#3B528B", "#2C728E", "#21908C", "#27AD81", "#5DC863", "#AADC32", "#FDE725")
KM2 <- "km²"

# -----------------------------------------------------------------------------
# Helpers (as in P4_08_figures.R)
# -----------------------------------------------------------------------------
agc_scale <- function(...) {
  b <- pretty(FIG$agc_lim); b <- b[b >= FIG$agc_lim[1] & b <= FIG$agc_lim[2]]
  lab <- as.character(b)
  lab[b == FIG$agc_lim[1]] <- paste0("<= ", FIG$agc_lim[1])
  lab[b == FIG$agc_lim[2]] <- paste0(">= ", FIG$agc_lim[2])
  scale_fill_gradientn(colours = AGC_PAL, limits = FIG$agc_lim, oob = scales::squish,
                       breaks = b, labels = lab, ...)
}
theme_p4 <- function() theme_bw(base_size = FIG$base_size) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        legend.key.size = unit(3.5, "mm"))
theme_map <- function() theme_p4() + theme(axis.title = element_blank(), panel.grid = element_blank())

gfile <- function(n) file.path(FIG$gee_dir, n)
ofile <- function(n) out_file(n)
rd    <- function(p) readr::read_csv(p, show_col_types = FALSE, guess_max = 100000)
need  <- function(...) {
  f <- c(...); ok <- file.exists(f)
  if (!all(ok)) cat("  -> skipped, missing:", paste(basename(f[!ok]), collapse = ", "), "\n")
  all(ok)
}
dir.create(FIG$dir, showWarnings = FALSE, recursive = TRUE)
fig_out <- function(n) file.path(FIG$dir, n)
save_map <- function(stem, p, w, h, dpi_png = 400) {
  ggsave(fig_out(paste0(stem, ".png")), p, width = w, height = h, units = "mm", dpi = dpi_png)
  ggsave(fig_out(paste0(stem, ".tif")), p, width = w, height = h, units = "mm", dpi = 600,
         device = "tiff", compression = "lzw")                                   # RSE submission (map)
}
grid_file <- function(what) gfile(sprintf("P4_grid%dm_%s.csv", FIG$grid_m, what))
zoom_file <- function(stem, what) gfile(sprintf("P4_zoom_%s_%s.tif", stem, what))

agg_cells <- function(d, cell, cols) {
  d |>
    dplyr::mutate(gx = floor(lon / cell) * cell + cell / 2, gy = floor(lat / cell) * cell + cell / 2) |>
    dplyr::group_by(gx, gy) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(cols), sum), .groups = "drop")
}

world <- ggplot2::map_data("world")
land  <- function() geom_polygon(data = world, aes(long, lat, group = group), inherit.aes = FALSE,
                                 fill = "grey85", colour = "grey55", linewidth = 0.1)
lon_lab <- function(x) ifelse(x == 0, "0°", paste0(abs(x), "°", ifelse(x < 0, "W", "E")))
lat_lab <- function(y) ifelse(y == 0, "0°", paste0(abs(y), "°", ifelse(y < 0, "S", "N")))
nat_axes  <- function() list(scale_x_continuous(labels = lon_lab), scale_y_continuous(labels = lat_lab))
nat_coord <- function() c(list(coord_quickmap(xlim = FIG$nat_xlim, ylim = FIG$nat_ylim, expand = FALSE)), nat_axes())
pct_lab   <- function(p) ifelse(p < 0.05, "< 0.1%", sprintf("%.1f%%", p))

scalebar <- function(x0, y0, km, h, col = "black", size = 2.4) {
  dx <- km / (111.32 * cos(y0 * pi / 180))
  list(annotate("rect", xmin = x0, xmax = x0 + dx, ymin = y0, ymax = y0 + h, fill = col),
       annotate("text", x = x0 + dx / 2, y = y0 + 1.8 * h, label = paste(km, "km"), size = size, colour = col,
                vjust = 0))
}
s2_layer <- function(stem) {
  r <- terra::rast(zoom_file(stem, "s2rgb"))
  if (FIG$s2_fact > 1) r <- terra::aggregate(r, FIG$s2_fact, mean, na.rm = TRUE)
  v <- terra::values(r)
  st <- function(x) { q <- stats::quantile(x, c(0.02, 0.98), na.rm = TRUE); pmin(pmax((x - q[1]) / (q[2] - q[1]), 0), 1) }
  col <- grDevices::rgb(st(v[, 1]), st(v[, 2]), st(v[, 3]))
  col[is.na(v[, 1])] <- "#000000"
  e <- as.vector(terra::ext(r))
  annotation_raster(matrix(col, nrow = terra::nrow(r), ncol = terra::ncol(r), byrow = TRUE),
                    xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4], interpolate = FALSE)
}
rast_df <- function(file, band) {
  r <- terra::rast(file)[[band]]
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE); names(d)[3] <- "value"; d
}
zoom_ext <- function(stem) as.vector(terra::ext(terra::rast(zoom_file(stem, "s2rgb"))))
zoom_coord <- function(stem) {
  e <- zoom_ext(stem)
  coord_fixed(ratio = 1 / cos(mean(e[3:4]) * pi / 180), xlim = e[1:2], ylim = e[3:4], expand = FALSE)
}
zoom_theme <- function() theme_map() + theme(axis.text = element_blank(), axis.ticks = element_blank(),
                                             plot.title = element_text(size = FIG$base_size))
zoom_bar <- function(stem) {
  e <- zoom_ext(stem); w <- e[2] - e[1]; h <- e[4] - e[3]
  scalebar(e[1] + 0.05 * w, e[3] + 0.05 * h, 2, 0.012 * h, col = "white")
}

# -----------------------------------------------------------------------------
# Ecoregion layer: dashed boundaries (drawn before the land, so only the parts
# at sea show, as in Fig 2a) and one name per ecoregion (drawn last)
# -----------------------------------------------------------------------------
eco <- NULL
if (need(FIG$meow_shp)) {
  sf::sf_use_s2(FALSE)
  meow <- sf::st_read(FIG$meow_shp, quiet = TRUE)
  name_col <- intersect(c("ECOREGION", "ecoregion", "Ecoregion"), names(meow))[1]
  if (is.na(name_col)) stop("P4_meow_indo.shp has no ECOREGION column")
  meow$ecoregion <- as.character(meow[[name_col]])
  meow <- meow[!is.na(meow$ecoregion), ]
  # boundaries as paths (works with coord_quickmap, unlike geom_sf)
  bnd <- sf::st_boundary(sf::st_cast(sf::st_geometry(meow), "MULTIPOLYGON"))
  if (FIG$eco_lines == "shared") {             # only the lines that two ecoregions share
    pairs <- which(sf::st_intersects(sf::st_geometry(meow), sparse = FALSE), arr.ind = TRUE)
    pairs <- pairs[pairs[, 1] < pairs[, 2], , drop = FALSE]
    seg <- lapply(seq_len(nrow(pairs)), function(k) {
      g <- suppressWarnings(sf::st_intersection(bnd[pairs[k, 1]], bnd[pairs[k, 2]]))
      if (length(g) == 0) return(NULL)
      gt <- as.character(sf::st_geometry_type(g))
      g <- if (any(gt == "GEOMETRYCOLLECTION")) suppressWarnings(sf::st_collection_extract(g, "LINESTRING")) else
        g[gt %in% c("LINESTRING", "MULTILINESTRING")]          # points only: no shared line
      if (length(g) == 0) NULL else g
    })
    seg <- seg[!vapply(seg, is.null, logical(1))]
    bnd <- if (length(seg) > 0) sf::st_cast(do.call(c, seg), "MULTILINESTRING") else bnd[0]
  }
  co <- if (FIG$eco_lines == "none" || length(bnd) == 0) NULL else {
    x <- as.data.frame(sf::st_coordinates(sf::st_cast(bnd, "MULTILINESTRING")))
    x$grp <- interaction(x[grep("^L[0-9]$", names(x), value = TRUE)], drop = TRUE); x
  }
  # labels: ECO_LAB, and on request a point inside the polygon for the others
  miss <- if (isTRUE(FIG$eco_label_unlisted)) setdiff(unique(meow$ecoregion), ECO_LAB$ecoregion) else character(0)
  auto <- if (length(miss) > 0) {
    pt <- suppressWarnings(sf::st_point_on_surface(meow[meow$ecoregion %in% miss, ]))
    xy <- sf::st_coordinates(pt)
    tibble::tibble(ecoregion = pt$ecoregion, label = pt$ecoregion, lon = xy[, 1], lat = xy[, 2], show = TRUE)
  } else NULL
  if (length(miss) > 0) cat("Labelled at a point inside the polygon (not in ECO_LAB):", paste(miss, collapse = ", "), "\n")
  unused <- setdiff(ECO_LAB$ecoregion, meow$ecoregion)
  if (length(unused) > 0) cat("In ECO_LAB but not in the shapefile (check spelling):", paste(unused, collapse = ", "), "\n")
  lab <- dplyr::bind_rows(ECO_LAB |> dplyr::filter(ecoregion %in% meow$ecoregion), auto) |>
    dplyr::filter(show, dplyr::between(lon, FIG$nat_xlim[1], FIG$nat_xlim[2]),
                  dplyr::between(lat, FIG$nat_ylim[1], FIG$nat_ylim[2]))
  readr::write_csv(lab, fig_out("P4_eco_label_positions.csv"))
  # names in a pale box, so they stay legible over the data cells
  lab_args <- list(data = lab, mapping = aes(lon, lat, label = label), inherit.aes = FALSE,
                   colour = FIG$eco_text_col, size = FIG$eco_text_size, fontface = "italic",
                   lineheight = 0.85, fill = scales::alpha("white", FIG$eco_text_bg),
                   label.padding = unit(0.4, "mm"), label.r = unit(0.4, "mm"))
  if (utils::packageVersion("ggplot2") >= "4.0.0") lab_args$linewidth <- 0 else lab_args$label.size <- 0
  eco <- list(
    lines  = if (is.null(co)) NULL else
      geom_path(data = co, aes(X, Y, group = grp), inherit.aes = FALSE,
                colour = FIG$eco_line_col, linewidth = FIG$eco_line_width, linetype = FIG$eco_line_type),
    labels = if (FIG$eco_text_bg > 0) do.call(geom_label, lab_args) else
      geom_text(data = lab, aes(lon, lat, label = label), inherit.aes = FALSE,
                colour = FIG$eco_text_col, size = FIG$eco_text_size, fontface = "italic", lineheight = 0.85)
  )
}
eco_lines  <- function() if (is.null(eco)) NULL else eco$lines
eco_labels <- function() if (is.null(eco)) NULL else eco$labels

# ---- Inputs used by both figures ----------------------------------------------
samples <- read_samples()
agc_s   <- samples |> dplyr::filter(is_agc)
win <- FIG$windows |>
  dplyr::mutate(have = file.exists(zoom_file(stem, "s2rgb")) & file.exists(zoom_file(stem, "layers")),
                tag = letters[seq_len(dplyr::n()) + 1])
if (any(!win$have)) cat("Zoom windows without files:", paste(win$stem[!win$have], collapse = ", "), "\n")
win <- win |> dplyr::filter(have)
win_box <- purrr::map_dfr(seq_len(nrow(win)), function(i) {
  e <- zoom_ext(win$stem[i])
  tibble::tibble(stem = win$stem[i], label = win$label[i], tag = win$tag[i],
                 xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4])
})
ms <- if (file.exists(ofile("P4_metrics_summary.csv"))) rd(ofile("P4_metrics_summary.csv")) else NULL
if (!is.null(ms) && !"sample_set" %in% names(ms)) ms$sample_set <- "all"
mec_px <- if (!is.null(ms)) {
  m <- ms |> dplyr::filter(sample_set == "all", method == "Pixel-based GSE"); setNames(m$MEC_mean, m$design)
} else NULL
design_lab_mec <- function(d) if (is.null(mec_px) || length(mec_px) == 0) DESIGN_LABEL[d] else
  sprintf("%s: MEC %.2f", DESIGN_LABEL[d], mec_px[d])

# =============================================================================
# FIGURE 3 with ecoregions: mean AGC 2017-2024, national grid + zoom windows
# =============================================================================
cat("\n==== Figure 3 with ecoregion names ====\n")
if (need(grid_file("agcmean"))) {
  ga <- rd(grid_file("agcmean"))
  nat <- agg_cells(ga, FIG$nat_cell, c("area_m2", "agc_mean_g")) |> dplyr::mutate(agc = agc_mean_g / area_m2)
  p3a <- ggplot() + eco_lines() + land() +
    geom_tile(data = nat, aes(gx, gy, fill = agc), width = FIG$nat_cell, height = FIG$nat_cell) +
    agc_scale(name = expression("AGC (gC m"^-2*")")) +
    nat_coord() + scalebar(96, -10.8, 500, 0.15) +
    labs(title = sprintf("a  Mean AGC 2017-2024 from GSE, area-weighted per %.1f° cell", FIG$nat_cell)) +
    theme_map()
  if (nrow(win_box) > 0) p3a <- p3a +
    geom_rect(data = win_box, aes(xmin = xmin - 0.25, xmax = xmax + 0.25, ymin = ymin - 0.25, ymax = ymax + 0.25),
              fill = NA, colour = "black", linewidth = 0.4, inherit.aes = FALSE) +
    geom_text(data = win_box, aes(x = xmax + 0.45, y = ymax + 0.35, label = tag), size = 3, fontface = "bold",
              inherit.aes = FALSE)
  p3a <- p3a + eco_labels()
  zp <- purrr::map(seq_len(nrow(win)), function(i) {
    st <- win$stem[i]; e <- zoom_ext(st)
    d <- rast_df(zoom_file(st, "layers"), "AGC_mean")
    sp <- agc_s |> dplyr::filter(dplyr::between(xcoord, e[1], e[2]), dplyr::between(ycoord, e[3], e[4])) |>
      dplyr::distinct(xcoord, ycoord)
    fm <- agc_s |> dplyr::filter(dplyr::between(xcoord, e[1], e[2]), dplyr::between(ycoord, e[3], e[4]))
    ttl <- if (nrow(fm) > 0) sprintf("%s  %s (n = %d)", win$tag[i], win$label[i], nrow(fm)) else
      sprintf("%s  %s", win$tag[i], win$label[i])
    sub <- if (nrow(fm) > 0) sprintf("field %.1f | map %.1f", mean(fm$AGC_pred), mean(d$value)) else
      sprintf("no field data | map %.1f", mean(d$value))
    ggplot() + s2_layer(st) +
      geom_raster(data = d, aes(x, y, fill = value)) +
      geom_point(data = sp, aes(xcoord, ycoord), shape = 16, size = 0.25, colour = "red", alpha = 0.6) +
      agc_scale(guide = "none") +
      zoom_coord(st) + zoom_bar(st) +
      labs(title = ttl, subtitle = sub) +
      zoom_theme() + theme(plot.subtitle = element_text(size = FIG$base_size - 2))
  })
  fig3 <- if (length(zp) > 0) {
    p3a / wrap_plots(zp, nrow = 1) + plot_layout(heights = c(1.3, 1)) +
      plot_annotation(caption = paste0("b-e: 10 m pixels over Sentinel-2 (median 2020-2024); red dots: AGC field samples; n: field samples in the window.\n",
                                       "field | map: mean AGC (gC m-2) of the field samples | of the mapped pixels in the window."),
                      theme = theme(plot.caption = element_text(size = FIG$base_size - 2)))
  } else p3a
  print(fig3)
  save_map(paste0("P4_Fig3_agcmap", FIG$suffix), fig3, 190, if (length(zp) > 0) 135 else 80)
}

# =============================================================================
# FIGURE 6 with ecoregions: distance to samples (map) and extent by distance
# =============================================================================
cat("\n==== Figure 6 with ecoregion names ====\n")
p6 <- list()
if (need(grid_file("dist"))) {
  gd <- rd(grid_file("dist"))
  dcols <- sprintf("area_d%02d", 0:10)
  cells <- agg_cells(gd, FIG$nat_cell, dcols)
  by_des <- sapply(DESIGN_LEVELS, function(d) rowSums(as.matrix(cells[, dcols[DIST_DESIGN == d], drop = FALSE])))
  cells$design <- factor(DESIGN_LEVELS[max.col(by_des, ties.method = "first")], levels = DESIGN_LEVELS)
  share <- 100 * colSums(by_des) / sum(by_des)
  labs_des <- setNames(sprintf("%s; %s of extent", design_lab_mec(DESIGN_LEVELS), pct_lab(share)), DESIGN_LEVELS)
  p6$a <- ggplot() + eco_lines() + land() +
    geom_tile(data = cells, aes(gx, gy, fill = design), width = FIG$nat_cell, height = FIG$nat_cell,
              show.legend = TRUE) +          # keeps the colour keys of classes with no cell (ggplot2 >= 3.5)
    eco_labels() +
    scale_fill_manual(values = DESIGN_COL, labels = labs_des, drop = FALSE,
                      name = "Distance to the nearest AGC sample (validation design):\nsample-level MEC of GSE; share of extent") +
    guides(fill = guide_legend(ncol = 2, title.position = "top")) +
    nat_coord() + scalebar(96, -10.8, 500, 0.15) +
    labs(title = sprintf("a  Distance class of the largest share of extent per %.1f° cell", FIG$nat_cell)) +
    theme_map() + theme(legend.position = "bottom")
}
if (need(ofile("P4_distance_coverage_eco.csv"), ofile("P4_ecoregion_summary.csv"))) {
  dce <- rd(ofile("P4_distance_coverage_eco.csv")) |> dplyr::filter(eco_id > 0)
  es6 <- rd(ofile("P4_ecoregion_summary.csv")) |>
    dplyr::select(ecoregion, n_agc, t2_stratum, share_area_pct, share_samples_pct)
  pr <- dce |> dplyr::left_join(es6, by = "ecoregion") |>
    dplyr::mutate(n_agc = as.integer(dplyr::coalesce(n_agc, 0)),
                  `Within 1 km` = within_1km_pct,
                  `1-5 km` = 100 - within_1km_pct - beyond_5km_pct,
                  `5-50 km` = beyond_5km_pct - beyond_50km_pct,
                  `> 50 km` = beyond_50km_pct,
                  beyond5_km2 = area_km2 * beyond_5km_pct / 100) |>
    dplyr::arrange(dplyr::desc(beyond5_km2))
  lab6 <- setNames(sprintf("%s (%.0f %s; n = %d%s)", pr$ecoregion, pr$area_km2, KM2, pr$n_agc,
                           ifelse(pr$t2_stratum %in% TRUE, "", ", no stratum")), pr$ecoregion)
  dl <- pr |> tidyr::pivot_longer(c(`Within 1 km`, `1-5 km`, `5-50 km`, `> 50 km`), names_to = "dist", values_to = "pct") |>
    dplyr::mutate(km2 = area_km2 * pct / 100,
                  dist = factor(dist, levels = c("> 50 km", "5-50 km", "1-5 km", "Within 1 km")),
                  ecoregion = factor(ecoregion, levels = rev(pr$ecoregion)))
  p6$b <- ggplot(dl, aes(km2, ecoregion, fill = dist)) +
    geom_col(width = 0.7) +
    scale_y_discrete(labels = lab6) +
    scale_fill_manual(values = c("Within 1 km" = "#1a9850", "1-5 km" = "#d9ef8b", "5-50 km" = "#fc8d59",
                                 "> 50 km" = "#d73027"), name = "Distance to the nearest AGC sample",
                      guide = guide_legend(reverse = TRUE)) +
    labs(title = "b  Extent of each ecoregion by distance to AGC samples (ordered by area beyond 5 km)",
         x = expression("Extent area (km"^2*")"), y = NULL) +
    theme_p4() + theme(legend.position = "bottom", plot.title.position = "plot")
}
if (length(p6) > 0) {
  fig6 <- if (length(p6) == 2) p6$a / wrap_elements(full = p6$b) + plot_layout(heights = c(1.05, 1)) else p6[[1]]
  fig6 <- fig6 + plot_annotation(caption = paste0(
    "n: AGC field samples; no stratum: fewer than ", CFG$min_n_eco, " samples, so Tier 2 uses the national mean."),
    theme = theme(plot.caption = element_text(size = FIG$base_size - 2, hjust = 0)))
  print(fig6)
  save_map(paste0("P4_Fig6_sampling", FIG$suffix), fig6, 190, if (!is.null(p6$b)) 185 else 100)
}

cat("\nWritten to", FIG$dir, ":", paste0("P4_Fig3_agcmap", FIG$suffix, ".*,"),
    paste0("P4_Fig6_sampling", FIG$suffix, ".*"), "and P4_eco_label_positions.csv\n")
cat("P4_08c_ecoregion_labels.R COMPLETE\n")
