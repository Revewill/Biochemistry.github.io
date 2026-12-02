# ============================================================
# Fig. 3 | SDS-PAGE analysis (Panels a, b, c; no b2)
# Run: source("~/data/CK/D/script/scr3.R")
# ============================================================

main <- function() {

  required <- c("ggplot2", "tiff")
  missing <- required[
    !vapply(required, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop("Missing packages: ", paste(missing, collapse = ", "))
  }

  library(ggplot2)

  ROOT <- path.expand("~/data/CK/D")
  RAW <- file.path(ROOT, "raw")
  DATA <- file.path(ROOT, "data")
  OUT <- file.path(ROOT, "output")

  dir.create(DATA, recursive = TRUE, showWarnings = FALSE)
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

  PAL <- c(
    burgundy = "#713E50", rose = "#A56778",
    pale_rose = "#E9D5DB", slate = "#526879",
    blue = "#8FA4B3", pale_blue = "#C4CFD6",
    sand = "#D5B78C"
  )

  group_colours <- c(
    "Peak 1" = PAL[["burgundy"]],
    "Peak 2" = PAL[["slate"]]
  )

  lane_order <- c("T8", "T9", "T10", "T14", "T15", "T16")
  FONT <- "sans"

  theme_fig <- function() {
    theme_classic(base_size = 11, base_family = FONT) +
      theme(
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "#333333"),
        axis.line = element_line(linewidth = 0.6),
        axis.ticks = element_line(linewidth = 0.5),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0),
        legend.title = element_blank(),
        plot.title = element_text(size = 11, face = "bold"),
        plot.tag = element_text(size = 14, face = "bold"),
        plot.margin = margin(8, 10, 8, 8)
      )
  }

  # -------------------- 1. Read ImageJ rectangular ROIs ------

  read_roi_zip <- function(path) {
    if (!file.exists(path)) stop("Missing ROI ZIP: ", path)

    members <- unzip(path, list = TRUE)$Name
    members <- members[grepl("\\.roi$", members, ignore.case = TRUE)]

    if (!length(members)) stop("No ROI files in: ", path)

    do.call(rbind, lapply(members, function(member) {
      con <- unz(path, member, open = "rb")
      bytes <- readBin(con, what = "raw", n = 65536)
      close(con)

      if (rawToChar(bytes[1:4]) != "Iout") {
        stop("Invalid ImageJ ROI: ", member)
      }
      if (as.integer(bytes[7]) != 1L) {
        stop("Expected rectangular ROI: ", member)
      }

      u16 <- function(offset) {
        sum(as.integer(bytes[offset + c(1, 2)]) * c(256, 1))
      }

      data.frame(
        id = sub("\\.roi$", "", basename(member), ignore.case = TRUE),
        top = u16(8),
        left = u16(10),
        bottom = u16(12),
        right = u16(14)
      )
    }))
  }

  lane_roi <- read_roi_zip(
    file.path(RAW, "profiles", "SDS-lane-ROIs.zip")
  )
  band_roi <- read_roi_zip(
    file.path(RAW, "bands", "SDS-band-ROIs.zip")
  )

  # Read centroid CSV.
  # The original CSV contains an additional unnamed index column.
  # Keep only the three columns required for the analysis.

  bands_raw <- read.csv(
    file.path(RAW, "bands", "SDS-band-centroid.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  required_cols <- c("Label", "X", "Y")
  missing_cols <- setdiff(required_cols, names(bands_raw))

  if (length(missing_cols)) {
    stop(
      "Missing required columns in SDS-band-centroid.csv: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  bands <- bands_raw[, required_cols, drop = FALSE]

  bands$Label <- as.character(bands$Label)
  bands$X <- as.numeric(as.character(bands$X))
  bands$Y <- as.numeric(as.character(bands$Y))

  if (
    anyNA(bands$Label) ||
    any(!is.finite(bands$X)) ||
    any(!is.finite(bands$Y))
  ) {
    stop("Invalid or missing centroid Label/X/Y values.")
  }

  bands$id <- sub("^.*:", "", bands$Label)
  bands$lane <- sub("_.*$", "", bands$id)

  # -------------------- 2. Marker calibration ---------------

  marker <- bands[grepl("^M_", bands$id), ]
  marker$MW_kDa <- as.numeric(sub("^M_", "", marker$id))
  marker <- marker[order(marker$Y), ]

  stopifnot(
    nrow(marker) == 10L,
    all(is.finite(marker$MW_kDa)),
    all(diff(marker$Y) > 0)
  )

  calibration <- lm(log10(MW_kDa) ~ Y, data = marker)
  r_squared <- summary(calibration)$r.squared

  targets <- bands[!grepl("^M_", bands$id), ]

  targets$MW_global_kDa <- 10^predict(
    calibration, newdata = targets
  )

  # Local interpolation between neighbouring marker bands.
  targets$MW_local_kDa <- 10^approx(
    marker$Y,
    log10(marker$MW_kDa),
    xout = targets$Y,
    rule = 1
  )$y

  if (anyNA(targets$MW_local_kDa)) {
    stop("A target lies outside the marker calibration range.")
  }

  targets$group <- ifelse(
    targets$lane %in% c("T8", "T9", "T10"), "Peak 1",
    ifelse(targets$lane %in% c("T14", "T15", "T16"),
           "Peak 2", "F3")
  )

  fit_grid <- data.frame(
    Y = seq(min(marker$Y), max(marker$Y), length.out = 300)
  )
  fit_grid$MW_kDa <- 10^predict(calibration, newdata = fit_grid)

  # -------------------- 3. Read profiles and integrate -------

  trapz <- function(x, y) {
    sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
  }

  profile_list <- list()
  result_list <- list()

  for (lane in lane_order) {

    roi <- lane_roi[lane_roi$id == lane, ]
    br <- band_roi[band_roi$id == paste0(lane, "_main"), ]

    if (nrow(roi) != 1L || nrow(br) != 1L) {
      stop("Missing or ambiguous ROI for ", lane)
    }

    d <- read.csv(
      file.path(RAW, "profiles", paste0(lane, "_profile.csv")),
      check.names = FALSE
    )

    stopifnot(
      all(c("Distance_(pixels)", "Gray_Value") %in% names(d))
    )

    d <- data.frame(
      distance_px = d[["Distance_(pixels)"]],
      gray = d[["Gray_Value"]]
    )
    d <- d[order(d$distance_px), ]

    if (
      any(!is.finite(as.matrix(d))) ||
      any(diff(d$distance_px) <= 0) ||
      nrow(d) != roi$bottom - roi$top
    ) {
      stop("Profile dimensions or values do not match ROI: ", lane)
    }

    d$gel_y <- roi$top + d$distance_px

    # Dark bands on a light background.
    # Estimate residual background from the bright portion of each lane.
    background <- unname(quantile(d$gray, 0.95, type = 7))
    d$signal <- pmax(background - d$gray, 0)

    # ImageJ bottom coordinate is exclusive.
    band_lo <- br$top
    band_hi <- br$bottom - 1

    if (band_lo < min(d$gel_y) || band_hi > max(d$gel_y)) {
      stop("Band ROI falls outside profile: ", lane)
    }

    in_band <- d$gel_y >= band_lo & d$gel_y <= band_hi

    total_area <- trapz(d$gel_y, d$signal)
    band_area <- trapz(d$gel_y[in_band], d$signal[in_band])

    if (total_area <= 0) stop("No positive lane signal: ", lane)

    d$lane <- lane
    d$group <- if (lane %in% c("T8", "T9", "T10")) {
      "Peak 1"
    } else {
      "Peak 2"
    }
    d$in_band <- in_band

    # Normalization affects the profile display only.
    d$relative_signal <- d$signal / max(d$signal)
    profile_list[[lane]] <- d

    result_list[[lane]] <- data.frame(
      lane = lane,
      group = d$group[1],
      profile_top_px = roi$top,
      profile_bottom_px = roi$bottom - 1,
      band_top_px = band_lo,
      band_bottom_px = band_hi,
      background_gray = background,
      band_area = band_area,
      lane_area = total_area,
      band_fraction_percent = 100 * band_area / total_area
    )
  }

  profiles <- do.call(rbind, profile_list)
  results <- do.call(rbind, result_list)
  rownames(profiles) <- rownames(results) <- NULL

  results$lane <- factor(results$lane, levels = lane_order)

  # Facet order: the first peak in the left column, second in the right.
  facet_order <- c("T8", "T14", "T9", "T15", "T10", "T16")
  profiles$lane <- factor(profiles$lane, levels = facet_order)

  # -------------------- 4. Panel a: annotated gel ------------

  gel <- tiff::readTIFF(
    file.path(RAW, "SDS-PAGE.tif"),
    native = FALSE
  )

  if (length(dim(gel)) != 2L) {
    stop("Expected a single grayscale TIFF image.")
  }

  H <- nrow(gel)
  W <- ncol(gel)

  lane_labels <- data.frame(
    lane = c("Marker", "F1", "F2", "F3", lane_order),
    x = c(
      65, 180, 285, 385,
      vapply(lane_order, function(z) {
        r <- lane_roi[lane_roi$id == z, ]
        (r$left + r$right) / 2
      }, numeric(1))
    )
  )

  marker$label_y <- marker$Y
  marker$label_y[1:3] <- c(0, 30, 60)

  gel_targets <- targets
  gel_targets$label <- sprintf("%.1f", gel_targets$MW_local_kDa)

  # Compact densitometry strip placed in the unused lower gel area.
  # Bars are aligned to sample-lane centers and show band area /
  # total lane signal area (%), using the same group colours as Panel c.
  sample_centers <- vapply(lane_order, function(z) {
    r <- lane_roi[lane_roi$id == z, ]
    (r$left + r$right) / 2
  }, numeric(1))

  signal_strip <- results
  signal_strip$lane <- as.character(signal_strip$lane)
  signal_strip$x <- unname(sample_centers[signal_strip$lane])
  signal_strip$group <- as.character(signal_strip$group)

  signal_baseline <- -H + 25
  signal_max_height <- 38
  signal_strip$bar_top <- signal_baseline +
    signal_strip$band_fraction_percent /
    max(signal_strip$band_fraction_percent) * signal_max_height

  panel_a <- ggplot() +
    annotation_raster(
      as.raster(gel),
      xmin = 0, xmax = W,
      ymin = -H, ymax = 0,
      interpolate = FALSE
    ) +
    geom_text(
      data = lane_labels,
      aes(x = x, y = 32, label = lane),
      size = 3.3, fontface = "bold", family = FONT,
      colour = "black"
    ) +
    geom_segment(
      data = marker,
      aes(x = -24, xend = 10, y = -label_y, yend = -Y),
      colour = "#777777", linewidth = 0.35
    ) +
    geom_text(
      data = marker,
      aes(x = -31, y = -label_y, label = MW_kDa),
      hjust = 1, size = 2.8, family = FONT,
      colour = "black"
    ) +
    annotate(
      "text", x = -31, y = 32, label = "kDa",
      hjust = 1, size = 3.1, fontface = "bold",
      colour = "black"
    ) +
    geom_text(
      data = gel_targets,
      aes(x = X, y = -Y - 27, label = label),
      colour = "black",
      size = 2.8, fontface = "bold", family = FONT
    ) +
    geom_segment(
      data = signal_strip,
      aes(
        x = x - 23, xend = x + 23,
        y = signal_baseline, yend = signal_baseline
      ),
      inherit.aes = FALSE,
      colour = "#333333",
      linewidth = 0.35
    ) +
    geom_rect(
      data = signal_strip,
      aes(
        xmin = x - 17, xmax = x + 17,
        ymin = signal_baseline, ymax = bar_top,
        fill = group
      ),
      inherit.aes = FALSE,
      alpha = 0.88,
      colour = NA
    ) +
    geom_text(
      data = signal_strip,
      aes(
        x = x, y = bar_top + 7,
        label = sprintf("%.1f", band_fraction_percent)
      ),
      inherit.aes = FALSE,
      colour = "black",
      size = 2.35,
      fontface = "bold"
    ) +
    annotate(
      "text",
      x = 425,
      y = signal_baseline + 20,
      label = "Band signal\n(% lane total)",
      hjust = 1,
      size = 2.35,
      fontface = "bold",
      colour = "black",
      lineheight = 0.9
    ) +
    scale_fill_manual(values = group_colours) +
    coord_fixed(
      xlim = c(-100, W + 10),
      ylim = c(-H, 64),
      expand = FALSE,
      clip = "off"
    ) +
    theme_void(base_family = FONT) +
    theme(
      plot.margin = margin(12, 10, 8, 10),
      plot.tag = element_text(size = 14, face = "bold")
    ) +
    labs(tag = "a")

# -------------------- 5. Panel b: calibration --------------

legend_df <- data.frame(
  x = c(500, 500),
  y = c(125, 105),
  label = c("Marker", "Lanes"),
  type = c("marker", "lane"),
  stringsAsFactors = FALSE
)

panel_b <- ggplot(marker, aes(Y, MW_kDa)) +
  geom_line(
    data = fit_grid,
    colour = "#999999", linetype = 2, linewidth = 0.65
  ) +
  geom_line(
    colour = PAL[["slate"]], linewidth = 0.65
  ) +
  geom_point(
    colour = PAL[["slate"]], size = 2.1
  ) +
  geom_point(
    data = targets,
    aes(x = Y, y = MW_local_kDa),
    inherit.aes = FALSE,
    shape = 23, fill = PAL[["sand"]],
    colour = PAL[["burgundy"]], size = 2.5
  ) +

  # minimalist in-plot legend
  geom_point(
    data = legend_df[legend_df$type == "marker", ],
    aes(x = x, y = y),
    inherit.aes = FALSE,
    shape = 16,
    colour = PAL[["slate"]],
    size = 2.3
  ) +
  geom_point(
    data = legend_df[legend_df$type == "lane", ],
    aes(x = x, y = y),
    inherit.aes = FALSE,
    shape = 23,
    fill = PAL[["sand"]],
    colour = PAL[["burgundy"]],
    size = 2.8,
    stroke = 0.55
  ) +
  geom_text(
    data = legend_df,
    aes(x = x + 24, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0.5,
    size = 3.0,
    colour = "black",
    family = FONT
  ) +

  scale_y_log10(
    breaks = c(10, 25, 50, 100, 180),
    labels = c("10", "25", "50", "100", "180")
  ) +
  labs(
    x = "Vertical position (px)",
    y = "Molecular mass (kDa)",
    title = sprintf("Marker calibration (R² = %.3f)", r_squared),
    tag = "b"
  ) +
  theme_fig()

  # -------------------- 6. Panel c: lane profiles ------------

  # Keep the cropped profile view that was approved.
  # The main yellow regions use the ImageJ ROIs.
  # T14-T16 also receive a second visual-only highlight around
  # the lower-molecular-weight band position represented by T8-T10.
  # These secondary highlights do not change the integration.

  primary_highlights <- data.frame(
    lane = as.character(results$lane),
    xmin = results$band_top_px,
    xmax = results$band_bottom_px
  )

  secondary_source <- c(
    T14 = "T8_main",
    T15 = "T9_main",
    T16 = "T10_main"
  )

  secondary_highlights <- data.frame(
    lane = names(secondary_source),
    xmin = vapply(secondary_source, function(id) {
      z <- band_roi[band_roi$id == id, ]
      if (nrow(z) != 1L) stop("Missing secondary highlight ROI: ", id)
      z$top
    }, numeric(1)),
    xmax = vapply(secondary_source, function(id) {
      z <- band_roi[band_roi$id == id, ]
      if (nrow(z) != 1L) stop("Missing secondary highlight ROI: ", id)
      z$bottom - 1
    }, numeric(1))
  )

  highlight_regions <- rbind(
    primary_highlights,
    secondary_highlights
  )
  highlight_regions$lane <- factor(
    highlight_regions$lane,
    levels = facet_order
  )

  panel_c <- ggplot(
    profiles,
    aes(x = gel_y, y = relative_signal)
  ) +
    geom_rect(
      data = highlight_regions,
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = 0,
        ymax = 1.04
      ),
      inherit.aes = FALSE,
      fill = PAL[["sand"]],
      alpha = 0.30
    ) +
    geom_line(
      aes(colour = group),
      linewidth = 0.65
    ) +
    facet_wrap(~lane, ncol = 2) +
    scale_colour_manual(values = group_colours) +
    scale_x_continuous(
      breaks = c(100, 150, 200, 250),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      breaks = c(0, 0.5, 1),
      limits = c(0, 1.04),
      expand = expansion(mult = 0)
    ) +
    coord_cartesian(
      xlim = c(80, 265),
      ylim = c(0, 1.04),
      expand = FALSE
    ) +
    labs(
      x = "Vertical position (px)",
      y = "Normalized band signal",
      tag = "c"
    ) +
    theme_fig() +
    theme(
      legend.position = "none",
      panel.spacing = grid::unit(3, "mm")
    )

  # -------------------- 7. Export calculations --------------

  write_table <- function(x, name) {
    write.csv(
      x, file.path(DATA, name),
      row.names = FALSE, na = ""
    )
  }

  write_table(targets, "fig3_band_molecular_weights.csv")
  write_table(marker, "fig3_marker_calibration.csv")
  write_table(results, "fig3_band_signal_fractions.csv")
  write_table(profiles, "fig3_profiles_processed.csv")
  write_table(lane_roi, "fig3_lane_roi_bounds.csv")
  write_table(band_roi, "fig3_band_roi_bounds.csv")

  write_table(
    data.frame(
      intercept = unname(coef(calibration)[1]),
      slope_per_pixel = unname(coef(calibration)[2]),
      R_squared = r_squared,
      response = "log10(MW_kDa)",
      predictor = "gel Y coordinate in pixels",
      displayed_MW_method = "Adjacent-marker log-linear interpolation",
      background_method = "95th percentile of lane gray values",
      integration = "Trapezoidal; supplied band ROI vertical bounds",
      displayed_signal_metric = "Selected band area / total lane signal area (%)",
      signal_metric_caveat = "Relative lane-signal fraction; not loading-control-normalized absolute abundance"
    ),
    "fig3_analysis_settings.csv"
  )

  # -------------------- 8. Export figures -------------------

  svg_device <- if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite
  } else if (capabilities("cairo")) {
    grDevices::svg
  } else {
    stop("SVG export requires svglite or Cairo support.")
  }

  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  export_plot <- function(plot, name, width, height) {
    devices <- list(
      png = "png",
      svg = svg_device,
      pdf = pdf_device
    )

    for (ext in names(devices)) {
      path <- file.path(OUT, paste0(name, ".", ext))
      ggsave(
        path,
        plot = plot,
        device = devices[[ext]],
        width = width, height = height,
        units = "in", dpi = 600, bg = "white"
      )
      if (!file.exists(path) || file.info(path)$size <= 0) {
        stop("Export failed: ", path)
      }
    }
  }

  export_plot(panel_a, "Fig3a_annotated_gel", 7.2, 5.0)

  # Panel b is the molecular-weight calibration plot only.
  export_plot(panel_b, "Fig3b_calibration", 4.4, 3.4)

  export_plot(panel_c, "Fig3c_lane_profiles", 6.8, 4.8)

  # Intentionally do not generate a full a/b/c composite:
  # the previous composite cropped and distorted the standalone panels.
  if (interactive()) print(panel_c)

  message(
    "\nFig. 3 panels exported.",
    "\nPanel a: annotated gel + integrated band-signal strip",
    "\nPanel b: molecular-weight calibration",
    "\nPanel c: lane profiles",
    "\nFigures: ", OUT,
    "\nCalculation tables: ", DATA,
    "\nNo full composite figure was generated."
  )

  print(
    targets[, c("id", "MW_local_kDa", "MW_global_kDa")],
    row.names = FALSE
  )

  print(
    results[, c("lane", "band_fraction_percent")],
    row.names = FALSE
  )

  invisible(list(
    panel_a = panel_a,
    panel_b = panel_b,
    panel_c = panel_c,
    molecular_weights = targets,
    band_fractions = results
  ))
}

main()
