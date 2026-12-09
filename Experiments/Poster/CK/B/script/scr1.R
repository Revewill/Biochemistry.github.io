# ============================================================
# Fig. 1 | Full-run ion-exchange chromatography
#
# Run:
# source("~/data/CK/B/script/scr1.R")
# ============================================================

main <- function() {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }
  library(ggplot2)

  # -------------------- Settings -----------------------------

  PROJECT_ROOT <- path.expand("~/data/CK")

  source_files <- vapply(
    sys.frames(),
    function(f) {
      if (is.null(f$ofile)) "" else as.character(f$ofile)[1]
    },
    character(1)
  )
  source_files <- source_files[nzchar(source_files)]

  if (length(source_files)) {
    script_path <- normalizePath(
      tail(source_files, 1), mustWork = TRUE
    )
    if (basename(dirname(script_path)) == "script") {
      PROJECT_ROOT <- dirname(dirname(dirname(script_path)))
    }
  } else if (file.exists(file.path("raw", "Data-04.11.26.csv"))) {
    PROJECT_ROOT <- dirname(normalizePath(getwd()))
  }

  INPUT_FILE <- file.path(
    PROJECT_ROOT, "B", "raw", "Data-04.11.26.csv"
  )
  DATA_DIR <- file.path(PROJECT_ROOT, "B", "data")
  OUTPUT_DIR <- file.path(PROJECT_ROOT, "B", "output")

  FIG_WIDTH <- 4.8
  FIG_HEIGHT <- 3.8
  PNG_DPI <- 600
  FONT_FAMILY <- "sans"

  SMOOTH_POINTS <- 21L

  # Positive = shift conductivity upwards.
  # Fraction of the UV signal range; raw conductivity is unchanged.
  COND_SHIFT <- 0.08

  COL_UV <- "#713E50"
  COL_COND <- "#8FA4B3"
  COL_COND_TITLE <- "#526879"
  COL_FRACTION <- "#D5B78C"
  COL_AXIS <- "#333333"
  COL_AXIS_TEXT <- "#292929"

  COL_BUFFER <- c(
    "#F1F4F6", "#C4CFD6", "#8FA4B3", "#526879"
  )

  PEAK_LABEL_SIZE <- 2.15
  FRACTION_LABEL_SIZE <- 2.20

  groups <- list(
    "Peak 1" = c("T8", "T9", "T10"),
    "Peak 2" = c("T14", "T15", "T16")
  )

  if (!file.exists(INPUT_FILE)) {
    stop("Input file not found: ", INPUT_FILE)
  }

  stopifnot(
    SMOOTH_POINTS >= 1L,
    SMOOTH_POINTS %% 2L == 1L,
    is.finite(COND_SHIFT)
  )

  dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

  # -------------------- Read channels ------------------------

  raw <- read.csv(
    INPUT_FILE,
    skip = 3,
    header = FALSE,
    colClasses = "character",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = c("", "NA"),
    fill = TRUE
  )

  if (ncol(raw) < 14L) {
    stop("Unexpected CSV structure: at least 14 columns required.")
  }

  as_number <- function(x) {
    suppressWarnings(as.numeric(trimws(x)))
  }

  read_channel <- function(volume_col, value_col, value_name) {
    d <- data.frame(
      volume_original_ml = as_number(raw[[volume_col]]),
      value = as_number(raw[[value_col]])
    )

    d <- d[
      is.finite(d$volume_original_ml) & is.finite(d$value),
      , drop = FALSE
    ]
    d <- d[order(d$volume_original_ml), , drop = FALSE]

    names(d)[2] <- value_name
    rownames(d) <- NULL

    if (nrow(d) < 2L) {
      stop("Insufficient observations: ", value_name)
    }
    d
  }

  interpolate <- function(x, y, xout, rule = 1) {
    approx(
      x = x, y = y,
      xout = xout,
      ties = mean,
      rule = rule
    )$y
  }

  uv <- read_channel(1, 2, "uv_raw_mAU")
  conductivity <- read_channel(3, 4, "conductivity_mS_cm")
  gradient <- read_channel(5, 6, "buffer_B_percent")

  run_log <- data.frame(
    volume_original_ml = as_number(raw[[13]]),
    event = trimws(raw[[14]])
  )

  run_log <- run_log[
    is.finite(run_log$volume_original_ml) &
      !is.na(run_log$event) &
      nzchar(run_log$event),
    , drop = FALSE
  ]

  origin_hit <- which(grepl(
    "Phase Elution and Fractionation",
    run_log$event,
    fixed = TRUE
  ))

  if (length(origin_hit) != 1L) {
    stop("Cannot identify a unique elution start.")
  }

  ELUTION_START <- run_log$volume_original_ml[origin_hit]

  all_volumes <- unlist(
    lapply(seq(1L, 13L, by = 2L), function(j) {
      as_number(raw[[j]])
    }),
    use.names = FALSE
  )
  all_volumes <- all_volumes[is.finite(all_volumes)]

  X_LIMITS <- c(0, max(all_volumes))

  if (
    !is.finite(X_LIMITS[2]) ||
    X_LIMITS[2] <= 0 ||
    min(uv$volume_original_ml) < 0
  ) {
    stop("Invalid cumulative-volume range.")
  }

  # -------------------- Complete UV trace --------------------

  uv$uv_analysis_mAU <- uv$uv_raw_mAU

  if (nrow(uv) < SMOOTH_POINTS) {
    stop("UV series is shorter than the smoothing window.")
  }

  uv$uv_display_mAU <- if (SMOOTH_POINTS == 1L) {
    uv$uv_analysis_mAU
  } else {
    as.numeric(stats::filter(
      uv$uv_analysis_mAU,
      filter = rep(1 / SMOOTH_POINTS, SMOOTH_POINTS),
      sides = 2
    ))
  }

  edge <- !is.finite(uv$uv_display_mAU)
  uv$uv_display_mAU[edge] <- uv$uv_analysis_mAU[edge]

  uv$volume_from_elution_start_ml <-
    uv$volume_original_ml - ELUTION_START

  uv$buffer_B_percent <- interpolate(
    gradient$volume_original_ml,
    gradient$buffer_B_percent,
    uv$volume_original_ml
  )

  uv$conductivity_mS_cm <- interpolate(
    conductivity$volume_original_ml,
    conductivity$conductivity_mS_cm,
    uv$volume_original_ml
  )

  # All valid UV readings are retained.
  plot_data <- uv

  # -------------------- Fraction intervals -------------------

  fraction_events <- data.frame(
    volume_original_ml = as_number(raw[[11]]),
    fraction = trimws(raw[[12]])
  )

  fraction_events <- fraction_events[
    is.finite(fraction_events$volume_original_ml) &
      !is.na(fraction_events$fraction) &
      nzchar(fraction_events$fraction),
    , drop = FALSE
  ]

  fraction_events <- fraction_events[
    order(fraction_events$volume_original_ml),
    , drop = FALSE
  ]

  fraction_events$end_original_ml <- c(
    tail(fraction_events$volume_original_ml, -1),
    NA_real_
  )

  requested <- unlist(groups, use.names = FALSE)

  selected <- fraction_events[
    fraction_events$fraction %in% requested,
    , drop = FALSE
  ]

  if (
    nrow(selected) != length(requested) ||
    !setequal(selected$fraction, requested) ||
    anyDuplicated(selected$fraction) > 0L ||
    any(!is.finite(selected$end_original_ml)) ||
    any(selected$end_original_ml <= selected$volume_original_ml)
  ) {
    stop("Could not resolve all six selected fractions.")
  }

  selected$start_ml <-
    selected$volume_original_ml - ELUTION_START
  selected$end_ml <-
    selected$end_original_ml - ELUTION_START

  selected$group <- NA_character_

  for (g in names(groups)) {
    selected$group[selected$fraction %in% groups[[g]]] <- g
  }

  regions <- do.call(
    rbind,
    lapply(names(groups), function(g) {
      d <- selected[selected$group == g, , drop = FALSE]

      data.frame(
        group = g,
        xmin = min(d$volume_original_ml),
        xmax = max(d$end_original_ml),
        fraction_label = paste(
          head(groups[[g]], 1),
          tail(groups[[g]], 1),
          sep = "\u2013"
        )
      )
    })
  )
  rownames(regions) <- NULL
  regions$centre <- (regions$xmin + regions$xmax) / 2

  # -------------------- Peak measurements --------------------

  peaks <- do.call(
    rbind,
    lapply(seq_len(nrow(regions)), function(i) {
      region <- regions[i, ]

      d <- uv[
        uv$volume_original_ml >= region$xmin &
          uv$volume_original_ml < region$xmax,
        , drop = FALSE
      ]

      if (!nrow(d)) {
        stop("No UV readings within ", region$group)
      }

      height <- max(d$uv_analysis_mAU)
      volume <- mean(
        d$volume_original_ml[d$uv_analysis_mAU == height]
      )

      data.frame(
        peak = region$group,
        volume_original_ml = volume,
        volume_from_elution_start_ml = volume - ELUTION_START,
        uv_raw_mAU = height,
        uv_analysis_mAU = height,
        uv_display_mAU = interpolate(
          uv$volume_original_ml,
          uv$uv_display_mAU,
          volume
        ),
        programmed_buffer_B_percent = interpolate(
          gradient$volume_original_ml,
          gradient$buffer_B_percent,
          volume
        ),
        conductivity_mS_cm = interpolate(
          conductivity$volume_original_ml,
          conductivity$conductivity_mS_cm,
          volume
        )
      )
    })
  )
  rownames(peaks) <- NULL

  # -------------------- Conductivity mapping -----------------

  signal_min <- min(
    0, uv$uv_analysis_mAU, uv$uv_display_mAU
  )
  signal_max <- max(
    uv$uv_analysis_mAU, uv$uv_display_mAU
  )
  signal_span <- signal_max - signal_min

  if (!is.finite(signal_span) || signal_span <= 0) {
    stop("Invalid UV range.")
  }

  cond_range <- range(c(0, conductivity$conductivity_mS_cm))
  cond_ticks <- pretty(cond_range, n = 4)

  cond_low <- min(cond_ticks)
  cond_high <- max(cond_ticks)

  if (cond_high <= cond_low) {
    cond_high <- cond_low + 1
    cond_ticks <- c(cond_low, cond_high)
  }

  cond_scale <- signal_span / (cond_high - cond_low)

  # Shift the drawing coordinates upwards.
  # The secondary axis uses the exact inverse transformation.
  cond_offset <- signal_min -
    cond_low * cond_scale +
    COND_SHIFT * signal_span

  conductivity$plot_y <-
    cond_offset +
    cond_scale * conductivity$conductivity_mS_cm

  # -------------------- Layout -------------------------------

  header_y <- signal_max + 0.145 * signal_span

  # Ensure the complete conductivity trace and its ticks remain visible.
  cond_tick_positions <- cond_offset + cond_scale * cond_ticks

  plot_top <- max(
    signal_max + 0.235 * signal_span,
    max(conductivity$plot_y) + 0.04 * signal_span,
    max(cond_tick_positions) + 0.04 * signal_span
  )

  fraction_y <- signal_min - 0.075 * signal_span
  fraction_rule_y <- signal_min - 0.010 * signal_span

  strip_top <- signal_min - 0.180 * signal_span
  strip_bottom <- signal_min - 0.215 * signal_span

  plot_bottom <- min(
    signal_min - 0.245 * signal_span,
    min(conductivity$plot_y) - 0.02 * signal_span,
    min(cond_tick_positions) - 0.02 * signal_span
  )

  annotations <- regions
  peak_index <- match(annotations$group, peaks$peak)

  if (anyNA(peak_index)) {
    stop("Peak and fraction-group labels do not match.")
  }

  annotations$heading <- sprintf(
    "%s\n%.2f mL",
    peaks$peak[peak_index],
    peaks$volume_original_ml[peak_index]
  )
  annotations$header_y <- header_y
  annotations$fraction_y <- fraction_y
  annotations$rule_y <- fraction_rule_y

  shade_layers <- 160L

  shading <- do.call(
    rbind,
    lapply(seq_len(nrow(regions)), function(i) {
      edges <- seq(
        signal_min,
        signal_max + 0.060 * signal_span,
        length.out = shade_layers + 1L
      )

      midpoint <- (head(edges, -1) + tail(edges, -1)) / 2

      fade <- pmin(
        1,
        pmax(0, (midpoint - signal_min) / (0.23 * signal_span))
      )

      blend <- grDevices::colorRamp(c("white", COL_FRACTION))
      rgb_values <- blend(0.20 * fade)

      data.frame(
        xmin = regions$xmin[i],
        xmax = regions$xmax[i],
        ymin = head(edges, -1),
        ymax = tail(edges, -1),
        shade = grDevices::rgb(
          rgb_values[, 1],
          rgb_values[, 2],
          rgb_values[, 3],
          maxColorValue = 255
        )
      )
    })
  )

  heat_edges <- seq(
    X_LIMITS[1], X_LIMITS[2],
    length.out = 1001L
  )

  heat_centres <- (
    head(heat_edges, -1) + tail(heat_edges, -1)
  ) / 2

  heat_data <- data.frame(
    xmin = head(heat_edges, -1),
    xmax = tail(heat_edges, -1),
    ymin = strip_bottom,
    ymax = strip_top,
    buffer_B_percent = interpolate(
      gradient$volume_original_ml,
      gradient$buffer_B_percent,
      heat_centres,
      rule = 2
    )
  )

  heat_data$xmax <- pmin(
    X_LIMITS[2],
    heat_data$xmax + diff(X_LIMITS) * 0.00002
  )

  if (
    any(!is.finite(heat_data$buffer_B_percent)) ||
    any(heat_data$buffer_B_percent < -0.01) ||
    any(heat_data$buffer_B_percent > 100.01)
  ) {
    stop("Invalid Buffer B values.")
  }

  heat_data$buffer_B_percent <- pmin(
    100, pmax(0, heat_data$buffer_B_percent)
  )

  y_breaks <- pretty(c(signal_min, signal_max), n = 5)
  y_breaks <- y_breaks[
    y_breaks >= signal_min & y_breaks <= signal_max
  ]

  if (signal_min < 0 && !any(y_breaks < 0)) {
    y_breaks <- sort(unique(c(
      signif(signal_min, 1),
      y_breaks
    )))
  }

  # -------------------- Plot ---------------------------------

  p <- ggplot() +

    geom_rect(
      data = shading,
      aes(
        xmin = xmin, xmax = xmax,
        ymin = ymin, ymax = ymax
      ),
      fill = shading$shade,
      colour = NA
    ) +

    geom_line(
      data = conductivity,
      aes(x = volume_original_ml, y = plot_y),
      colour = COL_COND,
      linewidth = 0.55,
      linetype = "22",
      alpha = 0.90,
      lineend = "round"
    ) +

    geom_line(
      data = plot_data,
      aes(x = volume_original_ml, y = uv_display_mAU),
      colour = COL_UV,
      linewidth = 0.95,
      lineend = "round",
      linejoin = "round"
    ) +

    geom_point(
      data = peaks,
      aes(x = volume_original_ml, y = uv_display_mAU),
      colour = COL_UV,
      size = 1.7
    ) +

    geom_text(
      data = annotations,
      aes(x = centre, y = header_y, label = heading),
      family = FONT_FAMILY,
      fontface = "bold",
      colour = COL_AXIS,
      size = PEAK_LABEL_SIZE,
      lineheight = 0.95,
      hjust = 0.5,
      vjust = 0.5
    ) +

    geom_text(
      data = annotations,
      aes(x = centre, y = fraction_y, label = fraction_label),
      family = FONT_FAMILY,
      fontface = "bold",
      colour = COL_FRACTION,
      size = FRACTION_LABEL_SIZE,
      hjust = 0.5,
      vjust = 0.5
    ) +

    geom_segment(
      data = annotations,
      aes(x = xmin, xend = xmax, y = rule_y, yend = rule_y),
      colour = COL_FRACTION,
      linewidth = 0.55,
      lineend = "butt"
    ) +

    geom_rect(
      data = heat_data,
      aes(
        xmin = xmin, xmax = xmax,
        ymin = ymin, ymax = ymax,
        fill = buffer_B_percent
      ),
      colour = NA
    ) +

    scale_fill_gradientn(
      colours = COL_BUFFER,
      limits = c(0, 100),
      breaks = c(0, 50, 100),
      name = "Buffer B (%)",
      guide = guide_colourbar(
        direction = "horizontal",
        title.position = "left",
        title.hjust = 1,
        title.vjust = 1,
        label.position = "bottom",
        barwidth = grid::unit(28, "mm"),
        barheight = grid::unit(2.5, "mm"),
        ticks = FALSE,
        frame.colour = NA
      )
    ) +

    scale_x_continuous(
      name = "Cumulative volume (mL)",
      breaks = pretty(X_LIMITS, n = 5),
      expand = expansion(mult = 0)
    ) +

    scale_y_continuous(
      name = "UV absorbance (mAU)",
      breaks = y_breaks,
      expand = expansion(mult = 0),
      sec.axis = sec_axis(
        ~ (. - cond_offset) / cond_scale,
        name = "Conductivity (mS/cm)",
        breaks = cond_ticks
      )
    ) +

    coord_cartesian(
      xlim = X_LIMITS,
      ylim = c(plot_bottom, plot_top),
      clip = "on"
    ) +

    theme_classic(
      base_size = 10,
      base_family = FONT_FAMILY
    ) +

    theme(
      # Same axis-line and tick style on both sides.
      axis.line = element_line(
        colour = COL_AXIS,
        linewidth = 0.65
      ),
      axis.ticks = element_line(
        colour = COL_AXIS,
        linewidth = 0.65
      ),
      axis.ticks.length = grid::unit(1.2, "mm"),

      axis.text = element_text(
        size = 10,
        colour = COL_AXIS_TEXT
      ),

      axis.line.y.right = element_line(
        colour = COL_AXIS,
        linewidth = 0.65
      ),
      axis.ticks.y.right = element_line(
        colour = COL_AXIS,
        linewidth = 0.65
      ),
      axis.text.y.right = element_text(
        size = 10,
        colour = COL_AXIS_TEXT
      ),

      axis.title.x = element_text(
        size = 11,
        face = "bold",
        margin = margin(t = 6)
      ),
      axis.title.y.left = element_text(
        size = 11,
        face = "bold",
        colour = COL_UV,
        margin = margin(r = 6)
      ),
      axis.title.y.right = element_text(
        size = 10,
        face = "bold",
        colour = COL_COND_TITLE,
        margin = margin(l = 6)
      ),

      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.box = "horizontal",
      legend.box.just = "center",

      legend.title = element_text(
        size = 9,
        face = "bold",
        colour = COL_AXIS,
        margin = margin(r = 5)
      ),
      legend.text = element_text(
        size = 8.5,
        colour = COL_AXIS
      ),
      legend.spacing.x = grid::unit(2, "mm"),
      legend.margin = margin(t = 2, r = 0, b = 0, l = 0),
      legend.box.spacing = grid::unit(1, "mm"),
      legend.background = element_blank(),
      legend.key = element_blank(),

      plot.margin = margin(t = 7, r = 7, b = 5, l = 6),
      plot.background = element_rect(
        fill = "white",
        colour = NA
      )
    )

  figure_grob <- ggplotGrob(p)

  # -------------------- Render all formats -------------------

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

  staging_dir <- tempfile("fig1_render_")
  dir.create(staging_dir)
  on.exit(unlink(staging_dir, recursive = TRUE), add = TRUE)

  stem <- "Fig1_ion_exchange_chromatogram"
  devices <- list(
    png = "png",
    svg = svg_device,
    pdf = pdf_device
  )

  staged_files <- character()

  for (extension in names(devices)) {
    target <- file.path(
      staging_dir,
      paste0(stem, ".", extension)
    )

    ggsave(
      filename = target,
      plot = figure_grob,
      device = devices[[extension]],
      width = FIG_WIDTH,
      height = FIG_HEIGHT,
      units = "in",
      dpi = PNG_DPI,
      bg = "white"
    )

    if (
      !file.exists(target) ||
      !is.finite(file.info(target)$size) ||
      file.info(target)$size <= 0
    ) {
      stop("Export failed: ", target)
    }

    staged_files <- c(staged_files, target)
  }

  # -------------------- Data exports -------------------------

  settings <- data.frame(
    parameter = c(
      "plot_volume_origin_ml",
      "elution_start_original_ml",
      "view_start_original_ml",
      "view_end_original_ml",
      "UV_observation_count",
      "conductivity_observation_count",
      "baseline_subtracted_mAU",
      "UV_display_smoothing_points",
      "conductivity_smoothing_points",
      "conductivity_vertical_shift_fraction",
      "conductivity_axis_min_mS_cm",
      "conductivity_axis_max_mS_cm",
      "conductivity_plot_scale",
      "conductivity_plot_offset"
    ),
    value = as.character(c(
      0,
      ELUTION_START,
      X_LIMITS,
      nrow(uv),
      nrow(conductivity),
      0,
      SMOOTH_POINTS,
      1,
      COND_SHIFT,
      cond_low,
      cond_high,
      cond_scale,
      cond_offset
    ))
  )

  tables <- list(
    fig1_chromatogram_processed = plot_data,
    fig1_conductivity_processed = conductivity,
    fig1_gradient_raw = gradient,
    fig1_selected_fractions = selected,
    fig1_peak_positions = peaks,
    fig1_run_log = run_log,
    fig1_processing_settings = settings
  )

  for (name in names(tables)) {
    write.csv(
      tables[[name]],
      file.path(DATA_DIR, paste0(name, ".csv")),
      row.names = FALSE,
      na = ""
    )
  }

  writeLines(
    c(
      "Complete run displayed on the cumulative-volume axis.",
      "All valid UV and conductivity observations are retained.",
      "UV: burgundy solid line; left axis in mAU.",
      "Conductivity: blue-gray dashed line; right axis in mS/cm.",
      "Conductivity is shifted vertically for display only; raw values are unchanged.",
      "The secondary axis exactly inverts the conductivity plotting transformation.",
      "Conductivity is not smoothed.",
      "UV display: centered 21-point moving average; raw fallback at edges.",
      "Peak positions and heights use unsmoothed UV measurements.",
      "No UV baseline subtraction; negative readings retained.",
      "Peak labels use cumulative volumes.",
      "volume_from_elution_start_ml preserves the elution-relative coordinate.",
      "Fraction start_ml/end_ml are elution-relative.",
      "Fraction volume_original_ml/end_original_ml are cumulative.",
      "Buffer B uses nearest recorded values over the tiny axis-edge gaps.",
      "UV and conductivity traces are not extended beyond their observations."
    ),
    file.path(DATA_DIR, "fig1_analysis_notes.txt")
  )

  final_files <- file.path(OUTPUT_DIR, basename(staged_files))

  copied <- file.copy(
    staged_files,
    final_files,
    overwrite = TRUE
  )

  if (!all(copied)) {
    stop("Could not publish all output figures.")
  }

  if (!all(
    file.info(final_files)$size == file.info(staged_files)$size
  )) {
    stop("Output verification failed.")
  }

  if (interactive()) {
    tryCatch(
      {
        grid::grid.newpage()
        grid::grid.draw(figure_grob)
      },
      error = function(e) {
        warning(
          "Files saved, but preview failed: ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )
  }

  message(
    "\nFig. 1 exported successfully: PNG, SVG and PDF.",
    "\nComplete volume range: 0–",
    format(X_LIMITS[2], digits = 8), " mL",
    "\nOutput directory: ", normalizePath(OUTPUT_DIR)
  )

  print(peaks, row.names = FALSE)

  invisible(list(
    plot = p,
    peaks = peaks,
    fractions = selected,
    conductivity = conductivity,
    output_files = final_files
  ))
}

main()