# ============================================================
# Fig. 2 | Bradford assay and CK activity
# Panels a-d; Table 1 exported separately
# source("~/data/CK/C/script/scr2.R")
# ============================================================

main <- function() {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package ggplot2 is required.")
  }
  library(ggplot2)

  # -------------------- 1. Settings -------------------------

  ROOT <- path.expand("~/data/CK/C")
  RAW  <- file.path(ROOT, "raw")
  DATA <- file.path(ROOT, "data")
  OUT  <- file.path(ROOT, "output")

  dir.create(DATA, recursive = TRUE, showWarnings = FALSE)
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

  VOLUMES_ARE_PLACEHOLDERS <- FALSE

  SAMPLES <- c("F1", "F2", "F3")
  PRE_DILUTION <- c(F1 = 100, F2 = 100, F3 = 10)
  PLATE_DILUTION <- c(2, 4, 8, 16)

  FIT_END_S <- 180
  SUBSTRATE_ML <- 1
  ENZYME_ML <- 0.01
  ENZYME_PREDILUTION <- 1

  COL <- c(F1 = "#713E50", F2 = "#526879", F3 = "#D5B78C")
  SHAPE <- c(F1 = 16, F2 = 17, F3 = 15)
  FONT <- "sans"

  theme_fig <- function() {
    theme_classic(base_size = 10, base_family = FONT) +
      theme(
        axis.title = element_text(size = 11, face = "bold"),
        axis.text = element_text(size = 10, colour = "#292929"),
        axis.line = element_line(linewidth = 0.65),
        axis.ticks = element_line(linewidth = 0.65),
        axis.ticks.length = grid::unit(1.2, "mm"),
        strip.background = element_blank(),
        strip.text = element_text(size = 10, face = "bold"),
        legend.title = element_blank(),
        legend.position = "top",
        legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(size = 12, face = "bold"),
        plot.margin = margin(7, 9, 6, 7)
      )
  }

  read_raw <- function(name) {
    path <- file.path(RAW, name)
    if (!file.exists(path)) stop("Missing file: ", path)
    read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  }

  save_data <- function(x, name, directory = DATA) {
    write.csv(
      x, file.path(directory, name),
      row.names = FALSE, na = "NA"
    )
  }

  # -------------------- 2. Raw inputs -----------------------

  plate <- read_raw("Bradford_assay_A-H_1-5_raw.csv")
  kinetics <- read_raw("CK_activity_F1-F3_raw.csv")
  volumes <- read_raw("CK_fraction_volumes.csv")

  stopifnot(
    all(c("Row", as.character(1:5)) %in% names(plate)),
    all(c("Time_s", paste0(SAMPLES, "_A597")) %in% names(kinetics)),
    all(c("fraction", "volume_mL") %in% names(volumes)),
    setequal(volumes$fraction, SAMPLES),
    !anyDuplicated(volumes$fraction),
    all(is.finite(volumes$volume_mL)),
    all(volumes$volume_mL > 0)
  )

  plate <- plate[match(LETTERS[1:8], plate$Row), ]
  if (anyNA(plate$Row)) stop("Missing Bradford rows.")

  # -------------------- 3. Bradford calculations ------------

  standards <- data.frame(
    well = paste0(LETTERS[1:8], "5"),
    concentration = rep(c(0, 0.025, 0.05, 0.1), each = 2),
    A595 = as.numeric(plate[["5"]])
  )

  if (any(!is.finite(standards$A595))) {
    stop("Invalid standard readings.")
  }

  calibration_fit <- lm(A595 ~ concentration, data = standards)
  intercept <- unname(coef(calibration_fit)[1])
  slope <- unname(coef(calibration_fit)[2])
  fit_R2 <- summary(calibration_fit)$r.squared
  blank_mean <- mean(standards$A595[standards$concentration == 0])

  if (!is.finite(slope) || slope <= 0) {
    stop("Invalid Bradford calibration.")
  }

  bradford <- do.call(rbind, lapply(seq_along(SAMPLES), function(i) {
    sample <- SAMPLES[i]
    data.frame(
      fraction = sample,
      well = paste0(LETTERS[5:8], i + 1),
      dilution_step = 1:4,
      total_dilution = PRE_DILUTION[[sample]] * PLATE_DILUTION,
      A595 = as.numeric(plate[[as.character(i + 1)]][5:8])
    )
  }))

  bradford$diluted_concentration_mg_mL <-
    (bradford$A595 - intercept) / slope

  bradford$original_concentration_mg_mL <-
    bradford$diluted_concentration_mg_mL *
    bradford$total_dilution

  # Classify every point. No agreement-based exclusion.
  bradford$status <- "Included"

  bradford$status[
    bradford$diluted_concentration_mg_mL > 0.1
  ] <- "Above calibration range"

  bradford$status[
    bradford$diluted_concentration_mg_mL <= 0
  ] <- "Non-positive inverse estimate"

  bradford$status[
    bradford$A595 <= blank_mean
  ] <- "At or below blank"

  bradford$status[
    !is.finite(bradford$A595)
  ] <- "Missing reading"

  bradford$included <- bradford$status == "Included"

  # All inverse estimates inside the standard range can appear in a.
  # This flag is separate from the concentration-summary inclusion rule.
  bradford$show_interpolation <- with(
    bradford,
    is.finite(diluted_concentration_mg_mL) &
      diluted_concentration_mg_mL >= 0 &
      diluted_concentration_mg_mL <= 0.1
  )

  protein <- do.call(rbind, lapply(SAMPLES, function(sample) {
    x <- bradford$original_concentration_mg_mL[
      bradford$fraction == sample & bradford$included
    ]
    n <- length(x)

    data.frame(
      fraction = sample,
      n_dilutions = n,
      protein_mg_mL = if (n > 0) mean(x) else NA_real_,
      dilution_SD_mg_mL = if (n >= 2) sd(x) else NA_real_,
      dilution_CV_percent = if (n >= 2) 100 * sd(x) / mean(x) else NA_real_
    )
  }))

  # -------------------- 4. Full-window CK activity -----------

  kinetic_all <- do.call(rbind, lapply(SAMPLES, function(sample) {
    d <- data.frame(
      fraction = sample,
      time_s = kinetics$Time_s,
      A597 = kinetics[[paste0(sample, "_A597")]]
    )

    d <- d[is.finite(d$time_s) & is.finite(d$A597), ]
    d <- d[order(d$time_s), ]

    if (!nrow(d) || d$time_s[1] != 0 || anyDuplicated(d$time_s)) {
      stop("Invalid time series: ", sample)
    }

    d$delta_A597 <- d$A597[1] - d$A597
    d$used_in_fit <- d$time_s >= 0 & d$time_s <= FIT_END_S
    d
  }))

  kinetic_used <- kinetic_all[kinetic_all$used_in_fit, ]

  activity <- do.call(rbind, lapply(SAMPLES, function(sample) {
    d <- kinetic_used[kinetic_used$fraction == sample, ]

    if (nrow(d) < 3 || max(d$time_s) != FIT_END_S) {
      stop("Incomplete 0–180 s time series: ", sample)
    }

    fit <- lm(A597 ~ I(time_s / 60), data = d)
    rate <- -unname(coef(fit)[2])

    data.frame(
      fraction = sample,
      fit_start_s = min(d$time_s),
      fit_end_s = max(d$time_s),
      n_points = nrow(d),
      intercept_A597 = unname(coef(fit)[1]),
      decrease_A597_per_min = rate,
      R_squared = summary(fit)$r.squared,
      activity_U_mL =
        1.3 * rate * SUBSTRATE_ML / ENZYME_ML * ENZYME_PREDILUTION
    )
  }))

  # Full-window slope is an average rate, not an initial-rate estimate.
  summary_table <- merge(protein, activity, by = "fraction")
  summary_table <- merge(summary_table, volumes, by = "fraction")
  summary_table <- summary_table[match(SAMPLES, summary_table$fraction), ]

  summary_table$total_protein_mg <-
    summary_table$protein_mg_mL * summary_table$volume_mL
  summary_table$specific_activity_U_mg <-
    summary_table$activity_U_mL / summary_table$protein_mg_mL
  summary_table$total_activity_U <-
    summary_table$activity_U_mL * summary_table$volume_mL
  summary_table$purification_fold <-
    summary_table$specific_activity_U_mg /
    summary_table$specific_activity_U_mg[1]
  summary_table$recovery_percent <-
    100 * summary_table$total_activity_U /
    summary_table$total_activity_U[1]
  summary_table$volume_placeholder <- VOLUMES_ARE_PLACEHOLDERS

  # -------------------- 5. Panel a --------------------------

  grid_standard <- data.frame(concentration = seq(0, 0.1, length.out = 200))
  grid_standard$A595 <- predict(calibration_fit, grid_standard)

  unknown <- bradford[bradford$show_interpolation, ]
  unknown$concentration <- unknown$diluted_concentration_mg_mL

  yrange <- range(c(standards$A595, unknown$A595))
  yspan <- diff(yrange)
  ybottom <- min(yrange) - 0.065 * yspan

  # Compact manual legend in the lower-right empty region.
  legend_data <- data.frame(
    name = c("BSA", SAMPLES),
    x = 0.067,
    y = min(yrange) + yspan * c(0.32, 0.235, 0.15, 0.065),
    symbol = c(1, unname(SHAPE)),
    colour = c("#333333", unname(COL))
  )

  p_a <- ggplot() +
    geom_line(
      data = grid_standard,
      aes(concentration, A595),
      linewidth = 0.8, colour = "#526879"
    ) +
    geom_point(
      data = standards,
      aes(concentration, A595),
      shape = 1, size = 2.6, stroke = 0.75, colour = "#333333"
    ) +
    geom_point(
      data = unknown,
      aes(concentration, A595, colour = fraction, shape = fraction),
      size = 2.5, alpha = 0.85
    ) +
    geom_point(
      data = legend_data,
      aes(x, y),
      shape = legend_data$symbol,
      colour = legend_data$colour,
      size = 2.6
    ) +
    geom_text(
      data = legend_data,
      aes(x = x + 0.007, y = y, label = name),
      hjust = 0, size = 3, family = FONT
    ) +
    annotate(
      "text", x = 0.003, y = max(yrange),
      label = sprintf("R² = %.4f", fit_R2),
      hjust = 0, vjust = 1, size = 4.3, fontface = "bold"
    ) +
    scale_colour_manual(values = COL) +
    scale_shape_manual(values = SHAPE) +
    scale_x_continuous(
      limits = c(-0.0025, 0.104),
      breaks = c(0, 0.025, 0.05, 0.075, 0.1),
      labels = c("0", ".025", ".050", ".075", ".100"),
      expand = expansion(mult = c(0.05, 0.01))
    ) +
    scale_y_continuous(
      limits = c(ybottom, max(yrange) + 0.07 * yspan),
      expand = expansion(mult = 0)
    ) +
    labs(
      x = "Protein concentration (mg/mL)",
      y = expression(A[595]), tag = "a"
    ) +
    theme_fig() +
    theme(
      legend.position = "none",
      axis.title.y = element_text(size = 13.2, face = "bold", margin = margin(r = 10)),
      plot.tag.position = c(0.01, 0.99)
    )

  # -------------------- 6. Panel b --------------------------

  protein$x <- match(protein$fraction, SAMPLES)
  protein$lower <- protein$protein_mg_mL - protein$dilution_SD_mg_mL
  protein$upper <- protein$protein_mg_mL + protein$dilution_SD_mg_mL

  usable <- bradford[bradford$included, ]
  usable$x <- match(usable$fraction, SAMPLES)

  # Deterministic small offsets: one symbol per actual dilution.
  for (sample in SAMPLES) {
    idx <- which(usable$fraction == sample)
    if (length(idx)) {
      usable$x[idx] <- usable$x[idx] +
        if (length(idx) == 1) 0 else seq(-0.16, 0.16, length.out = length(idx))
    }
  }

  # Exploratory overall comparison among the three fractions.
  protein_test <- stats::anova(stats::lm(
    original_concentration_mg_mL ~ fraction,
    data = usable
  ))
  protein_test_F <- protein_test$`F value`[1]
  protein_test_df1 <- protein_test$Df[1]
  protein_test_df2 <- protein_test$Df[2]
  protein_test_p <- protein_test$`Pr(>F)`[1]
  protein_test_stars <- if (is.na(protein_test_p)) {
    "ns"
  } else if (protein_test_p < 0.001) {
    "***"
  } else if (protein_test_p < 0.01) {
    "**"
  } else if (protein_test_p < 0.05) {
    "*"
  } else {
    "ns"
  }

  ymax_obs_b <- max(c(protein$upper, usable$original_concentration_mg_mL), na.rm = TRUE)
  sig_y <- ymax_obs_b * 1.10
  sig_h <- ymax_obs_b * 0.045
  sig_label_y <- sig_y + sig_h * 0.8
  y_max_b <- sig_y + sig_h * 1.75
  sig_x1 <- 0.94
  sig_x2 <- 3.06

  p_b <- ggplot(protein, aes(x, protein_mg_mL)) +
    geom_col(
      aes(fill = fraction),
      width = 0.58, alpha = 0.78, na.rm = TRUE
    ) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      width = 0.16, linewidth = 0.6, na.rm = TRUE
    ) +
    geom_point(
      data = usable,
      aes(x, original_concentration_mg_mL),
      inherit.aes = FALSE,
      shape = 16, colour = "#BFBFBF",
      alpha = 0.7, size = 2.5
    ) +
    annotate("segment", x = sig_x1, xend = sig_x2, y = sig_y, yend = sig_y, linewidth = 0.6) +
    annotate("segment", x = sig_x1, xend = sig_x1, y = sig_y - sig_h, yend = sig_y, linewidth = 0.6) +
    annotate("segment", x = sig_x2, xend = sig_x2, y = sig_y - sig_h, yend = sig_y, linewidth = 0.6) +
    annotate("text", x = 2, y = sig_label_y, label = protein_test_stars,
             size = 6.2, fontface = "bold") +
    geom_text(
      data = protein[!is.finite(protein$protein_mg_mL), ],
      aes(x = x, y = 0, label = "NA"),
      inherit.aes = FALSE, vjust = -0.5, size = 3
    ) +
    scale_fill_manual(values = COL) +
    scale_x_continuous(
      breaks = 1:3,
      labels = paste0(SAMPLES, "\n(n=", protein$n_dilutions, ")"),
      limits = c(0.5, 3.5)
    ) +
    scale_y_continuous(
      limits = c(0, y_max_b),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      x = NULL,
      y = "Protein concentration (mg/mL)",
      tag = "b"
    ) +
    theme_fig() +
    theme(
    legend.position = "none",
    axis.title.y = element_text(size = 11, face = "bold", margin = margin(r = 6))
    )

  # -------------------- 7. Panel c: formerly d --------------

  p_c <- ggplot(
    kinetic_used,
    aes(time_s, delta_A597, colour = fraction, shape = fraction)
  ) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 2) +
    scale_colour_manual(values = COL, breaks = SAMPLES) +
    scale_shape_manual(values = SHAPE, breaks = SAMPLES) +
    scale_x_continuous(
      breaks = c(0, 45, 90, 135, 180),
      expand = expansion(mult = c(0.02, 0.03))
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.02, 0.07))
    ) +
    labs(
      x = "Time (s)",
      y = expression(A[597](0) - A[597](t)),
      tag = "c"
    ) +
    guides(
      colour = guide_legend(nrow = 1, byrow = TRUE),
      shape = guide_legend(nrow = 1, byrow = TRUE)
    ) +
    theme_fig() +
    theme(
      legend.position = c(0.16, 0.98),
      legend.justification = c(0, 1),
      legend.direction = "horizontal",
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.margin = margin(0, 0, 0, 0),
      legend.text = element_text(size = 9),
      legend.spacing.x = grid::unit(2, "mm")
    )

  # -------------------- 8. Panel d: formerly e --------------

  metrics <- c(
    specific_activity_U_mg = "Specific activity\n(U/mg)",
    total_activity_U = "Total activity\n(U)",
    recovery_percent = "Recovery\n(%)"
  )

  metric_data <- do.call(rbind, lapply(names(metrics), function(column) {
    data.frame(
      fraction = summary_table$fraction,
      metric = metrics[[column]],
      value = summary_table[[column]]
    )
  }))

  metric_data$fraction <- factor(metric_data$fraction, levels = SAMPLES)
  metric_data$metric <- factor(metric_data$metric, levels = unname(metrics))

  p_d <- ggplot(metric_data, aes(fraction, value, fill = fraction)) +
    geom_col(width = 0.6, alpha = 0.85, na.rm = TRUE) +
    geom_text(
      data = metric_data[is.finite(metric_data$value), ],
      aes(label = sprintf("%.1f", value)),
      vjust = -0.5, size = 3.1, fontface = "bold"
    ) +
    geom_text(
      data = metric_data[!is.finite(metric_data$value), ],
      aes(y = 0, label = "NA"),
      vjust = -0.5, size = 3
    ) +
    facet_wrap(~metric, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = COL) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.2))
    ) +
    labs(x = NULL, y = NULL, tag = "d") +
    theme_fig() +
    theme(
      legend.position = "none",
      panel.spacing = grid::unit(5, "mm")
    )

  # No error bars on derived activity metrics: no independent
  # enzyme-assay replicates were supplied.

  # -------------------- 9. Independent Table 1 --------------

  table1 <- summary_table[, c(
    "fraction", "volume_mL", "protein_mg_mL",
    "total_protein_mg", "specific_activity_U_mg",
    "total_activity_U", "purification_fold", "recovery_percent"
  )]

  make_table <- function() {
    headers <- c(
      "Fraction", "Volume\n(mL)", "Protein conc.\n(mg/mL)",
      "Total protein\n(mg)", "Specific activity\n(U/mg)",
      "Total activity\n(U)", "Purification\n(fold)", "Recovery\n(%)"
    )

    widths <- c(0.8, 0.85, 1.25, 1.2, 1.5, 1.2, 1.2, 1)
    edges <- 0.025 + 0.95 * c(0, cumsum(widths) / sum(widths))
    centres <- (head(edges, -1) + tail(edges, -1)) / 2

    formatted <- table1
    for (j in 2:ncol(formatted)) {
      formatted[[j]] <- ifelse(
        is.finite(formatted[[j]]),
        sprintf("%.2f", formatted[[j]]), "NA"
      )
    }

    children <- list(
      grid::textGrob(
        "Table 1 | Purification of creatine kinase",
        x = 0.025, y = 0.94, just = "left",
        gp = grid::gpar(fontsize = 12, fontface = "bold")
      ),
      grid::rectGrob(
        x = 0.5, y = 0.765, width = 0.95, height = 0.15,
        gp = grid::gpar(fill = "#E9D5DB", col = NA)
      ),
      grid::rectGrob(
        x = 0.5, y = 0.49, width = 0.95, height = 0.13,
        gp = grid::gpar(fill = "#F3F3F3", col = NA)
      ),
      grid::segmentsGrob(
        x0 = 0.025, x1 = 0.975,
        y0 = c(0.84, 0.69, 0.295),
        y1 = c(0.84, 0.69, 0.295),
        gp = grid::gpar(col = "#713E50", lwd = c(1.6, 0.8, 1.6))
      ),
      grid::textGrob(
        headers, x = centres, y = 0.765,
        gp = grid::gpar(fontsize = 9, fontface = "bold")
      )
    )

    for (i in 1:3) {
      children[[length(children) + 1]] <- grid::textGrob(
        as.character(unlist(formatted[i, ], use.names = FALSE)),
        x = centres, y = 0.62 - (i - 1) * 0.13,
        gp = grid::gpar(fontsize = 9.5)
      )
    }

    note <- paste0(
      "Protein concentration: mean of included dilution estimates. ",
      "Activity: full-window regression over 0–180 s.\n",
      "Purification and recovery are relative to F1. ",
      "NA indicates an unavailable estimate.",
      if (VOLUMES_ARE_PLACEHOLDERS) {
        "\nPreview: volumes are placeholders; volume-dependent results are provisional."
      } else ""
    )

    children[[length(children) + 1]] <- grid::textGrob(
      note, x = 0.025, y = 0.23, just = c("left", "top"),
      gp = grid::gpar(fontsize = 8, lineheight = 1.15)
    )

    grid::gTree(children = do.call(grid::gList, children))
  }

  # -------------------- 10. Data and method exports ---------

  save_data(standards, "fig2_bradford_standards.csv")
  save_data(
    data.frame(
      intercept = intercept, slope = slope, R_squared = fit_R2,
      blank_mean_A595 = blank_mean,
      F1_predilution = 100, F2_predilution = 100, F3_predilution = 10
    ),
    "fig2_bradford_calibration.csv"
  )
  save_data(bradford, "fig2_bradford_all_dilutions.csv")
  save_data(protein, "fig2_protein_summary.csv")
  save_data(
    data.frame(
      test = "One-way ANOVA",
      response = "Original protein concentration (mg/mL)",
      groups = "F1, F2, F3",
      df1 = protein_test_df1,
      df2 = protein_test_df2,
      statistic_F = protein_test_F,
      p_value = protein_test_p,
      significance = protein_test_stars,
      note = "Exploratory overall comparison across included dilution estimates."
    ),
    "fig2_protein_group_test.csv"
  )
  save_data(kinetic_all, "fig2_kinetics_processed.csv")
  save_data(activity, "fig2_full_window_activity.csv")
  save_data(summary_table, "fig2_purification_calculations.csv")
  save_data(table1, "Table1_CK_purification.csv", OUT)

  writeLines(
    c(
      "Bradford: all eight standard readings fitted by linear regression with intercept.",
      "Predilution: F1/F2 = 100; F3 = 10. Plate factors: 2, 4, 8, 16.",
      "No additional factor is applied for dye addition; standards and samples are matched.",
      "Protein summaries include positive inverse estimates <=0.1 mg/mL and above the measured blank.",
      "Panel a displays inverse estimates within the standard concentration range.",
      "Panel b: mean +/- sample SD across included dilution estimates; points are individual dilutions.",
      sprintf("Panel b exploratory one-way ANOVA across F1/F2/F3: F(%d, %d) = %.3f, p = %.4g.",
              protein_test_df1, protein_test_df2, protein_test_F, protein_test_p),
      "Dilutions are not independent biological replicates.",
      "Panel c: measured absorbance decreases over 0-180 s; no smoothing or fitted overlay.",
      "Enzyme activity uses linear regression of all 13 retained readings per fraction.",
      "The resulting slope describes the full-window average rate, not the initial rate.",
      "Activity concentration = 1.3 * absorbance decrease/min * 1 mL / 0.01 mL.",
      "Panel d has no uncertainty bars because independent activity replicates were not supplied.",
      paste0("Placeholder volumes: ", VOLUMES_ARE_PLACEHOLDERS)
    ),
    file.path(DATA, "fig2_analysis_notes.txt")
  )

  # -------------------- 11. Export figures ------------------

  svg_device <- if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite
  } else if (capabilities("cairo")) {
    grDevices::svg
  } else {
    stop("SVG export requires svglite or Cairo.")
  }

  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  export_plot <- function(plot, name, width, height) {
    grob <- ggplotGrob(plot)
    devices <- list(png = "png", svg = svg_device, pdf = pdf_device)

    for (ext in names(devices)) {
      path <- file.path(OUT, paste0(name, ".", ext))
      ggsave(
        path, plot = grob, device = devices[[ext]],
        width = width, height = height,
        units = "in", dpi = 600, bg = "white"
      )
      if (!file.exists(path) || file.info(path)$size <= 0) {
        stop("Export failed: ", path)
      }
    }
  }

  export_plot(p_a, "Fig2a_Bradford_interpolation", 4.2, 3.2)
  export_plot(p_b, "Fig2b_protein_mean_SD", 3.5, 3.0)
  export_plot(p_c, "Fig2c_CK_kinetics_0_180s", 4.2, 3.1)
  export_plot(p_d, "Fig2d_purification_bars", 7.2, 2.9)

  ggsave(
    file.path(OUT, "Table1_CK_purification.pdf"),
    plot = make_table(), device = pdf_device,
    width = 10, height = 2.8, units = "in", bg = "white"
  )

  if (interactive()) print(p_a)

  message(
    "\nCompleted: four panels (a-d) and independent Table 1.",
    "\nNew figure names:",
    "\n  Fig2a_Bradford_interpolation",
    "\n  Fig2b_protein_mean_SD",
    "\n  Fig2c_CK_kinetics_0_180s",
    "\n  Fig2d_purification_bars",
    "\nOutput: ", OUT
  )

  print(protein[, c(
    "fraction", "n_dilutions", "protein_mg_mL",
    "dilution_SD_mg_mL", "dilution_CV_percent"
  )], row.names = FALSE)

  invisible(list(
    panels = list(a = p_a, b = p_b, c = p_c, d = p_d),
    summary = summary_table
  ))
}

main()