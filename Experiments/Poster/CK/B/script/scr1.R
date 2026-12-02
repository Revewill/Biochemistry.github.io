
# ============================================================
# Fig. 1 | CK purification by ion-exchange chromatography
# Script: ~/data/CK/B/script/scr1.R
#
# Run:
# source("~/data/CK/B/script/scr1.R")
# ============================================================

main <- function() {

  # -------------------- 1. Settings -------------------------

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }

  library(ggplot2)

  PROJECT_ROOT <- path.expand("~/data/CK")

  INPUT_FILE <- file.path(
    PROJECT_ROOT, "B", "raw", "Data-04.11.26.csv"
  )
  DATA_DIR <- file.path(PROJECT_ROOT, "B", "data")
  OUTPUT_DIR <- file.path(PROJECT_ROOT, "B", "output")

  VIEW_RANGE <- c(26.3803, 46.0)
  VOLUME_ORIGIN <- NULL

  BASELINE_CORRECTION <- FALSE
  BASELINE_RANGE <- c(27.0, 30.0)

  SMOOTH_POINTS <- 21L
  FRACTION_SHIFT_ML <- 0

  FIG_WIDTH <- 4.8
  FIG_HEIGHT <- 3.8
  PNG_DPI <- 600

  FONT_FAMILY <- "sans"
  PANEL_LABEL <- ""

  COL_CURVE <- "#713E50"
  COL_FRACTION <- "#D5B78C"
  COL_TEXT <- "#333333"
  COL_BUFFER <- c(
    "#F1F4F6", "#C4CFD6", "#8FA4B3", "#526879"
  )

  # Extra space above chromatogram peaks.
  SHADE_TOP_PADDING <- 0.060

  groups <- list(
    "Peak 1" = c("T8", "T9", "T10"),
    "Peak 2" = c("T14", "T15", "T16")
  )

  if (!file.exists(INPUT_FILE)) {
    stop("Input file not found: ", INPUT_FILE)
  }

  stopifnot(
    length(VIEW_RANGE) == 2L,
    all(is.finite(VIEW_RANGE)),
    VIEW_RANGE[2] > VIEW_RANGE[1],
    SMOOTH_POINTS >= 1L,
    SMOOTH_POINTS %% 2L == 1L
  )

  dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

  # -------------------- 2. Read channels --------------------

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
      stop("Insufficient data for channel: ", value_name)
    }

    d
  }

  interpolate <- function(x, y, xout) {
    approx(
      x, y,
      xout = xout,
      ties = mean,
      rule = 1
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

  if (is.null(VOLUME_ORIGIN)) {

    hit <- which(grepl(
      "Phase Elution and Fractionation",
      run_log$event,
      fixed = TRUE
    ))

    if (length(hit) != 1L) {
      stop("Cannot identify a unique elution origin.")
    }

    VOLUME_ORIGIN <- run_log$volume_original_ml[hit]
  }

  # -------------------- 3. Process UV -----------------------

  baseline <- 0

  if (BASELINE_CORRECTION) {

    values <- uv$uv_raw_mAU[
      uv$volume_original_ml >= BASELINE_RANGE[1] &
        uv$volume_original_ml <= BASELINE_RANGE[2]
    ]

    if (length(values) < 3L) {
      stop("Insufficient observations in BASELINE_RANGE.")
    }

    baseline <- median(values)
  }

  uv$uv_analysis_mAU <- uv$uv_raw_mAU - baseline

  if (nrow(uv) < SMOOTH_POINTS) {
    stop("The smoothing window exceeds the available UV data.")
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

  missing <- !is.finite(uv$uv_display_mAU)

  uv$uv_display_mAU[missing] <- uv$uv_analysis_mAU[missing]

  uv$volume_from_elution_start_ml <-
    uv$volume_original_ml - VOLUME_ORIGIN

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

  plot_data <- uv[
    uv$volume_original_ml >= VIEW_RANGE[1] &
      uv$volume_original_ml <= VIEW_RANGE[2],
    , drop = FALSE
  ]

  if (nrow(plot_data) < SMOOTH_POINTS) {
    stop("Too few observations in VIEW_RANGE.")
  }

  # -------------------- 4. Fraction intervals ---------------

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

  fractions <- fraction_events[
    grepl("^T[0-9]+$", fraction_events$fraction),
    , drop = FALSE
  ]

  fractions$start_ml <-
    fractions$volume_original_ml +
    FRACTION_SHIFT_ML - VOLUME_ORIGIN

  fractions$end_ml <-
    fractions$end_original_ml +
    FRACTION_SHIFT_ML - VOLUME_ORIGIN

  requested <- unlist(groups, use.names = FALSE)

  selected <- fractions[
    fractions$fraction %in% requested,
    , drop = FALSE
  ]

  if (
    nrow(selected) != length(requested) ||
    !setequal(selected$fraction, requested) ||
    anyDuplicated(selected$fraction) > 0L ||
    any(!is.finite(selected$end_ml)) ||
    any(selected$end_ml <= selected$start_ml)
  ) {
    stop("Could not resolve all six selected fraction intervals.")
  }

  selected$group <- NA_character_

  for (g in names(groups)) {
    selected$group[selected$fraction %in% groups[[g]]] <- g
  }

  group_regions <- do.call(
    rbind,
    lapply(names(groups), function(g) {

      z <- selected[selected$group == g, , drop = FALSE]

      data.frame(
        group = g,
        xmin = min(z$start_ml),
        xmax = max(z$end_ml),
        fraction_label = paste(
          head(groups[[g]], 1),
          tail(groups[[g]], 1),
          sep = "\u2013"
        )
      )
    })
  )

  rownames(group_regions) <- NULL

  # -------------------- 5. Peak measurements ----------------

  peak_table <- do.call(
    rbind,
    lapply(seq_len(nrow(group_regions)), function(i) {

      region <- group_regions[i, ]

      z <- plot_data[
        plot_data$volume_from_elution_start_ml >= region$xmin &
          plot_data$volume_from_elution_start_ml < region$xmax,
        , drop = FALSE
      ]

      if (!nrow(z)) {
        stop("No UV observations within ", region$group)
      }

      peak_height <- max(z$uv_analysis_mAU)

      peak_x <- mean(
        z$volume_from_elution_start_ml[
          z$uv_analysis_mAU == peak_height
        ]
      )

      peak_original <- peak_x + VOLUME_ORIGIN

      data.frame(
        peak = region$group,
        volume_original_ml = peak_original,
        volume_from_elution_start_ml = peak_x,
        uv_raw_mAU = peak_height + baseline,
        uv_analysis_mAU = peak_height,
        uv_display_mAU = interpolate(
          z$volume_from_elution_start_ml,
          z$uv_display_mAU,
          peak_x
        ),
        programmed_buffer_B_percent = interpolate(
          gradient$volume_original_ml,
          gradient$buffer_B_percent,
          peak_original
        )
      )
    })
  )

  rownames(peak_table) <- NULL

  # -------------------- 6. Layout ---------------------------

  x_limits <- VIEW_RANGE - VOLUME_ORIGIN

  signal_min <- min(0, plot_data$uv_display_mAU)
  signal_max <- max(plot_data$uv_display_mAU)
  signal_span <- signal_max - signal_min

  if (!is.finite(signal_span) || signal_span <= 0) {
    stop("Invalid UV signal range.")
  }

  # Peak headings moved slightly upwards.
  header_y <- signal_max + 0.145 * signal_span

  # Keep the upper plotting boundary unchanged.
  plot_top <- signal_max + 0.235 * signal_span

  # Fraction labels.
  fraction_y <- signal_min - 0.075 * signal_span

  # Gold lines.
  fraction_rule_y <- fraction_y + 0.065 * signal_span

  strip_top <- signal_min - 0.180 * signal_span
  strip_bottom <- signal_min - 0.215 * signal_span
  plot_bottom <- signal_min - 0.245 * signal_span

  annotation_data <- group_regions

  peak_index <- match(
    annotation_data$group,
    peak_table$peak
  )

  if (anyNA(peak_index)) {
    stop("Collection regions and peak measurements do not match.")
  }

  annotation_data$centre <- with(
    annotation_data, (xmin + xmax) / 2
  )

  annotation_data$heading <- sprintf(
    "%s\n%.2f mL",
    peak_table$peak[peak_index],
    peak_table$volume_from_elution_start_ml[peak_index]
  )

  annotation_data$header_y <- header_y
  annotation_data$fraction_y <- fraction_y
  annotation_data$rule_y <- fraction_rule_y

  # Pale sand backgrounds.
  shade_layers <- 160L

  shading <- do.call(
    rbind,
    lapply(seq_len(nrow(group_regions)), function(i) {

      edges <- seq(
        signal_min,
        signal_max + SHADE_TOP_PADDING * signal_span,
        length.out = shade_layers + 1L
      )

      midpoint <- (head(edges, -1) + tail(edges, -1)) / 2

      fade <- pmin(
        1,
        pmax(0, (midpoint - signal_min) / (0.23 * signal_span))
      )

      blend <- grDevices::colorRamp(
        c("white", COL_FRACTION)
      )

      colours <- blend(0.20 * fade)

      data.frame(
        xmin = group_regions$xmin[i],
        xmax = group_regions$xmax[i],
        ymin = head(edges, -1),
        ymax = tail(edges, -1),
        shade = grDevices::rgb(
          colours[, 1],
          colours[, 2],
          colours[, 3],
          maxColorValue = 255
        )
      )
    })
  )

  heat_edges <- seq(
    x_limits[1], x_limits[2],
    length.out = 701L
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
      heat_centres + VOLUME_ORIGIN
    )
  )

  if (any(!is.finite(heat_data$buffer_B_percent))) {
    stop("Gradient data do not cover VIEW_RANGE.")
  }

  y_breaks <- pretty(c(0, signal_max), n = 4)

  y_breaks <- y_breaks[
    y_breaks >= 0 & y_breaks <= signal_max
  ]

  # -------------------- 7. Plot -----------------------------

  p <- ggplot() +

    geom_rect(
      data = shading,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = shading$shade,
      colour = NA
    ) +

    # UV curve without grey zero-baseline.
    geom_line(
      data = plot_data,
      aes(
        x = volume_from_elution_start_ml,
        y = uv_display_mAU
      ),
      colour = COL_CURVE,
      linewidth = 0.95,
      lineend = "round",
      linejoin = "round"
    ) +

    geom_point(
      data = peak_table,
      aes(
        x = volume_from_elution_start_ml,
        y = uv_display_mAU
      ),
      colour = COL_CURVE,
      size = 1.7
    ) +

    # Peak headings.
    geom_text(
      data = annotation_data,
      aes(x = centre, y = header_y, label = heading),
      family = FONT_FAMILY,
      fontface = "bold",
      colour = COL_TEXT,
      size = 3.0,
      lineheight = 0.9,
      hjust = 0.5,
      vjust = 0.5
    ) +

    # Fraction labels.
    geom_text(
      data = annotation_data,
      aes(
        x = centre,
        y = fraction_y,
        label = fraction_label
      ),
      family = FONT_FAMILY,
      fontface = "bold",
      colour = COL_FRACTION,
      size = 3.7,
      hjust = 0.5,
      vjust = 0.5
    ) +

    # Single continuous gold line above each fraction label.
    geom_segment(
      data = annotation_data,
      aes(
        x = xmin, xend = xmax,
        y = rule_y, yend = rule_y
      ),
      colour = COL_FRACTION,
      linewidth = 0.55,
      lineend = "butt"
    ) +

    # Buffer B gradient strip.
    geom_rect(
      data = heat_data,
      aes(
        xmin = xmin, xmax = xmax,
        ymin = ymin, ymax = ymax,
        fill = buffer_B_percent
      ),
      colour = NA
    ) +

    # Buffer B legend.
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
      name = "Elution volume (mL)",
      breaks = pretty(x_limits, n = 5),
      expand = expansion(mult = 0)
    ) +

    scale_y_continuous(
      name = "UV absorbance (mAU)",
      breaks = y_breaks,
      expand = expansion(mult = 0)
    ) +

    coord_cartesian(
      xlim = x_limits,
      ylim = c(plot_bottom, plot_top),
      clip = "on"
    ) +

    labs(
      tag = if (nzchar(PANEL_LABEL)) PANEL_LABEL else NULL
    ) +

    theme_classic(
      base_size = 10,
      base_family = FONT_FAMILY
    ) +

    theme(
      axis.line = element_line(
        colour = "#333333",
        linewidth = 0.65
      ),

      axis.ticks = element_line(
        colour = "#333333",
        linewidth = 0.65
      ),

      axis.ticks.length = grid::unit(1.2, "mm"),

      axis.text = element_text(
        size = 10,
        colour = "#292929"
      ),

      axis.title.x = element_text(
        size = 11,
        face = "bold",
        margin = margin(t = 6)
      ),

      axis.title.y = element_text(
        size = 11,
        face = "bold",
        margin = margin(r = 6)
      ),

      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.box = "horizontal",
      legend.box.just = "center",

      legend.title = element_text(
        size = 9,
        face = "bold",
        colour = COL_TEXT,
        margin = margin(r = 5)
      ),

      legend.text = element_text(
        size = 8.5,
        colour = COL_TEXT
      ),

      legend.spacing.x = grid::unit(2, "mm"),
      legend.margin = margin(t = 2, r = 0, b = 0, l = 0),
      legend.box.spacing = grid::unit(1, "mm"),
      legend.background = element_blank(),
      legend.key = element_blank(),

      plot.tag = element_text(
        size = 12,
        face = "bold",
        colour = COL_CURVE
      ),

      plot.margin = margin(t = 7, r = 9, b = 5, l = 6),

      plot.background = element_rect(
        fill = "white",
        colour = NA
      )
    )

  # Build the complete plot before writing any output.
  figure_grob <- ggplotGrob(p)

  # -------------------- 8. Render all formats ---------------

  staging_dir <- tempfile("fig1_render_")
  dir.create(staging_dir)

  on.exit(
    unlink(staging_dir, recursive = TRUE),
    add = TRUE
  )

  stem <- "Fig1_ion_exchange_chromatogram"

  svg_device <- if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite
  } else if (capabilities("cairo")) {
    grDevices::svg
  } else {
    stop("SVG export requires 'svglite' or Cairo support.")
  }

  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  devices <- list(
    png = "png",
    svg = svg_device,
    pdf = pdf_device
  )

  staged_files <- character(0)

  for (extension in names(devices)) {

    target <- file.path(
      staging_dir,
      paste0(stem, ".", extension)
    )

    tryCatch(
      ggsave(
        filename = target,
        plot = figure_grob,
        device = devices[[extension]],
        width = FIG_WIDTH,
        height = FIG_HEIGHT,
        units = "in",
        dpi = PNG_DPI,
        bg = "white"
      ),
      error = function(e) {
        stop(
          toupper(extension),
          " export failed: ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )

    if (!file.exists(target)) {
      stop("Export did not create: ", target)
    }

    file_size <- file.info(target)$size

    if (!is.finite(file_size) || file_size <= 0) {
      stop("Export created an empty file: ", target)
    }

    staged_files <- c(staged_files, target)
  }

  # -------------------- 9. Export data ----------------------

  settings <- data.frame(
    parameter = c(
      "volume_origin_ml",
      "view_start_original_ml",
      "view_end_original_ml",
      "baseline_correction",
      "baseline_subtracted_mAU",
      "smoothing_points",
      "fraction_shift_ml"
    ),

    value = as.character(c(
      VOLUME_ORIGIN,
      VIEW_RANGE,
      BASELINE_CORRECTION,
      baseline,
      SMOOTH_POINTS,
      FRACTION_SHIFT_ML
    ))
  )

  tables <- list(
    fig1_chromatogram_processed = plot_data,
    fig1_selected_fractions = selected,
    fig1_peak_positions = peak_table,
    fig1_run_log = run_log,
    fig1_processing_settings = settings
  )

  for (table_name in names(tables)) {

    write.csv(
      tables[[table_name]],
      file.path(DATA_DIR, paste0(table_name, ".csv")),
      row.names = FALSE,
      na = ""
    )

  }

  # Publish only after all three formats have rendered.
  final_files <- file.path(
    OUTPUT_DIR,
    basename(staged_files)
  )

  copied <- file.copy(
    from = staged_files,
    to = final_files,
    overwrite = TRUE
  )

  if (!all(copied)) {
    stop(
      "Could not copy output files: ",
      paste(basename(final_files[!copied]), collapse = ", ")
    )
  }

  if (!all(
    file.info(final_files)$size ==
      file.info(staged_files)$size
  )) {
    stop("Output file verification failed.")
  }

  # Preview errors do not affect successfully saved files.
  if (interactive()) {

    tryCatch(
      {
        grid::grid.newpage()
        grid::grid.draw(figure_grob)
      },

      error = function(e) {
        warning(
          "Figures saved, but preview failed: ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )

  }

  message(
    "\nFig. 1 successfully exported: PNG, SVG and PDF.",
    "\nVolume origin: ", VOLUME_ORIGIN, " mL",
    "\nBaseline subtracted: ", baseline, " mAU",
    "\nOutput directory: ", normalizePath(OUTPUT_DIR)
  )

  print(peak_table, row.names = FALSE)

  invisible(list(
    plot = p,
    peaks = peak_table,
    fractions = selected,
    output_files = final_files
  ))
}

# One function call: an error stops all subsequent steps.
main()
