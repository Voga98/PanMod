panmod_font_family <- "Arial"

panmod_theme <- function() {
  ggplot2::theme_minimal(base_size = 10, base_family = panmod_font_family) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = "#213341"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#E5EBEE", linewidth = 0.3),
      axis.title = ggplot2::element_text(colour = "#213341"),
      strip.background = ggplot2::element_rect(fill = "#EEF3F4", colour = NA),
      strip.text = ggplot2::element_text(face = "bold", colour = "#213341"),
      legend.title = ggplot2::element_text(colour = "#213341"),
      legend.key.width = grid::unit(1, "lines")
    )
}

choose_labels <- function(requested, available, label) {
  if (is.null(requested)) return(available)
  if (!is.character(requested) || !length(requested) || anyDuplicated(requested) ||
      !all(requested %in% available)) {
    stop("Choose ", label, " from: ", paste(available, collapse = ", "), ".", call. = FALSE)
  }
  requested
}

plot_score_matrix <- function(object, programs) {
  if (!inherits(object, "panmod_scores")) {
    stop("Provide a score object from score_bulk() or score_seurat().", call. = FALSE)
  }
  selected <- choose_labels(programs, rownames(object$scores), "programs")
  object$scores[selected, , drop = FALSE]
}

score_frame <- function(x) {
  data.frame(
    program = factor(rep(rownames(x), times = ncol(x)), levels = rownames(x)),
    observation = factor(rep(colnames(x), each = nrow(x)), levels = colnames(x)),
    value = as.vector(x)
  )
}

plot_scores <- function(object, groups = NULL, programs = NULL,
                        type = c("heatmap", "violin", "distribution"), scale = TRUE, ncol = 4L,
                        palette = "lagoon", cluster = c("rows", "both", "columns", "none")) {
  type <- match.arg(type)
  x <- plot_score_matrix(object, programs)
  palette <- resolve_palette(palette)
  if (type != "heatmap") {
    return(draw_score_distribution(x, groups, object$method, type, ncol, palette))
  }
  if (!(isTRUE(scale) || identical(scale, FALSE) || identical(scale, "percentile"))) {
    stop("scale must be TRUE, FALSE, or 'percentile'.", call. = FALSE)
  }
  draw_score_heatmap(x, groups, scale, match.arg(cluster), palette, object$method)
}

plot_embedding <- function(object, seurat, programs = NULL, reduction = "umap",
                           point_size = 0.35, ncol = 4L, palette = "lagoon") {
  x <- plot_score_matrix(object, programs)
  colours <- resolve_palette(palette)$sequential
  if (object$unit != "cell" || !requireNamespace("SeuratObject", quietly = TRUE) ||
      !inherits(seurat, "Seurat") || !reduction %in% SeuratObject::Reductions(seurat)) {
    stop("Provide cell-level scores and a Seurat object with the requested reduction.", call. = FALSE)
  }
  coords <- SeuratObject::Embeddings(seurat[[reduction]])
  if (ncol(coords) < 2L || !all(colnames(x) %in% rownames(coords))) {
    stop("The reduction needs two coordinates for each scored cell.", call. = FALSE)
  }
  frame <- score_frame(x)
  pos <- match(as.character(frame$observation), rownames(coords))
  frame$x <- coords[pos, 1L]
  frame$y <- coords[pos, 2L]
  frame <- frame[order(frame$value, na.last = FALSE), , drop = FALSE]
  ggplot2::ggplot(frame, ggplot2::aes(.data$x, .data$y, colour = .data$value)) +
    ggplot2::geom_point(size = point_size, stroke = 0) +
    ggplot2::facet_wrap(ggplot2::vars(.data$program), ncol = ncol) +
    ggplot2::coord_fixed() +
    ggplot2::scale_colour_gradientn(colours = colours,
                                     na.value = "#E8EBED") +
    ggplot2::labs(x = colnames(coords)[1L], y = colnames(coords)[2L],
                  colour = paste(object$method, "score")) +
    score_plot_theme() +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   axis.text = ggplot2::element_blank())
}

as_evaluation <- function(object) {
  if (inherits(object, "panmod_ab")) object <- object$evaluation
  if (!inherits(object, "panmod_evaluation")) {
    stop("Provide a result from fit_ab_survival() or evaluate_survival().", call. = FALSE)
  }
  object
}

evaluation_rows <- function(object, cohort) {
  choose_labels(cohort, unique(object$metrics$cohort), "cohorts")
}

model_labels <- function(object) {
  c(clinical = object$baseline, ridge = "Ridge Cox", lasso = "Lasso Cox",
    elastic_net = "Elastic-net Cox", combined = "Cox + expression")
}

model_colours <- function() {
  c(clinical = "#758995", ridge = "#14737A", lasso = "#B56F3D",
    elastic_net = "#6863A5", combined = "#127878")
}

percent_labels <- function(x) paste0(round(100 * x), "%")

plot_performance <- function(object, cohort = NULL, models = NULL) {
  object <- as_evaluation(object)
  cohorts <- evaluation_rows(object, cohort)
  models <- choose_labels(models, unique(object$metrics$model), "models")
  labels <- model_labels(object)
  rows <- object$metrics[object$metrics$cohort %in% cohorts & object$metrics$model %in% models, ]
  auc <- transform(rows, metric = "AUROC", value = rows$auroc)
  c_index <- transform(rows, metric = "Harrell C-index", value = rows$c_index)
  frame <- rbind(auc, c_index)
  frame$cohort <- display_cohort(frame$cohort, cohorts, object$assessment)
  frame$model <- factor(frame$model, levels = rev(models))
  frame$label <- ifelse(is.finite(frame$value), sprintf("%.3f", frame$value), "NA")
  if (identical(sort(models), c("clinical", "combined")) && any(is.finite(frame$value))) {
    frame <- frame[is.finite(frame$value), , drop = FALSE]
    limits <- range(frame$value) + c(-.035, .035)
    clinical <- frame[frame$model == "clinical", , drop = FALSE]
    combined <- frame[frame$model == "combined", , drop = FALSE]
    return(ggplot2::ggplot(frame, ggplot2::aes(.data$value, .data$cohort)) +
      ggplot2::geom_line(ggplot2::aes(group = .data$cohort), colour = "#A8C1BD", linewidth = .75) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$model, shape = .data$model), size = 2.9) +
      ggplot2::geom_text(data = clinical, ggplot2::aes(label = .data$label, colour = .data$model),
                         vjust = 1.9, size = 3.1, show.legend = FALSE, fontface = "bold",
                         family = panmod_font_family) +
      ggplot2::geom_text(data = combined, ggplot2::aes(label = .data$label, colour = .data$model),
                         vjust = -.95, size = 3.1, show.legend = FALSE, fontface = "bold",
                         family = panmod_font_family) +
      ggplot2::facet_wrap(ggplot2::vars(.data$metric), nrow = 1L) +
      ggplot2::scale_colour_manual(values = model_colours(), labels = labels[models], breaks = models) +
      ggplot2::scale_shape_manual(values = c(clinical = 15, combined = 16), labels = labels[models],
                                  breaks = models) +
      ggplot2::scale_y_discrete(limits = rev, expand = ggplot2::expansion(add = .6)) +
      ggplot2::coord_cartesian(xlim = limits) +
      ggplot2::labs(x = NULL, y = NULL, colour = NULL, shape = NULL) + panmod_theme() +
      ggplot2::theme(legend.position = "bottom", panel.grid.major.y = ggplot2::element_blank()))
  }
  labels_only <- frame
  labels_only$value[!is.finite(labels_only$value)] <- 0.5
  ggplot2::ggplot(frame, ggplot2::aes(.data$value, .data$model, colour = .data$model)) +
    ggplot2::geom_vline(xintercept = 0.5, linewidth = 0.35, colour = "#BAC8CE", linetype = "dashed") +
    ggplot2::geom_point(data = frame[is.finite(frame$value), ], size = 2.4) +
    ggplot2::geom_text(data = labels_only, ggplot2::aes(label = .data$label),
                       hjust = -0.25, size = 3.1, family = panmod_font_family) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$cohort), cols = ggplot2::vars(.data$metric)) +
    ggplot2::scale_colour_manual(values = model_colours(), guide = "none") +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::scale_x_continuous(limits = c(0, 1.13), breaks = seq(0, 1, by = 0.25)) +
    ggplot2::labs(x = NULL, y = NULL) + panmod_theme()
}

display_cohort <- function(x, levels, assessment) {
  labels <- if (identical(assessment, "A/B direct")) {
    unname(c(A = "A fit", B = "B assessment")[levels])
  } else levels
  factor(x, levels = levels, labels = labels)
}

plot_roc <- function(object, cohort = NULL, models = NULL, overlay = NULL) {
  object <- as_evaluation(object)
  cohorts <- evaluation_rows(object, cohort)
  if (is.null(overlay)) overlay <- length(cohorts) == 2L && object$assessment == "A/B direct"
  if (is.null(models)) models <- c("clinical", object$selected)
  models <- choose_labels(models, unique(object$metrics$model), "models")
  frame <- object$roc
  if (!is.null(frame)) frame <- frame[frame$cohort %in% cohorts & frame$model %in% models, ]
  if (is.null(frame) || !nrow(frame)) stop("No evaluable ROC curves for this selection.", call. = FALSE)
  frame$cohort <- factor(frame$cohort, levels = cohorts)
  frame$model <- factor(frame$model, levels = models)
  labels <- model_labels(object)
  colours <- model_colours()
  linetypes <- c(clinical = "dashed", ridge = "solid", lasso = "dotdash",
                 elastic_net = "longdash", combined = "solid")
  linetypes[[object$selected]] <- "solid"
  p <- ggplot2::ggplot(frame, ggplot2::aes(.data$fpr, .data$tpr)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "#B5C1C7", linetype = "dotted") +
    ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.25), labels = percent_labels) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25), labels = percent_labels) +
    ggplot2::coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "1 - specificity", y = "Sensitivity", colour = NULL, linetype = NULL) +
    panmod_theme() + ggplot2::theme(legend.position = "bottom",
                                   panel.spacing.x = grid::unit(1.25, "lines"))
  if (!overlay) {
    return(p + ggplot2::geom_path(ggplot2::aes(colour = .data$model, linetype = .data$model),
                                  linewidth = .82) +
      ggplot2::facet_wrap(ggplot2::vars(.data$cohort),
                          labeller = ggplot2::as_labeller(function(x) {
                            as.character(display_cohort(x, cohorts, object$assessment))
                          })) +
      ggplot2::scale_colour_manual(values = colours, labels = labels) +
      ggplot2::scale_linetype_manual(values = linetypes, labels = labels))
  }
  key <- expand.grid(model = models, cohort = cohorts, stringsAsFactors = FALSE)
  key$series <- paste(key$cohort, key$model, sep = "/")
  metric <- object$metrics
  auc <- metric$auroc[match(key$series, paste(metric$cohort, metric$model, sep = "/"))]
  display <- display_cohort(key$cohort, cohorts, object$assessment)
  legend <- paste(display, labels[key$model], sprintf("%.3f", auc), sep = "  ")
  styles <- rep(c("solid", "dashed", "dotdash", "longdash"), length.out = length(cohorts))
  p + ggplot2::geom_path(ggplot2::aes(colour = paste(.data$cohort, .data$model, sep = "/"),
                                      linetype = paste(.data$cohort, .data$model, sep = "/")),
                        linewidth = .85) +
    ggplot2::scale_colour_manual(values = stats::setNames(colours[key$model], key$series),
                                 labels = legend, breaks = key$series, name = NULL) +
    ggplot2::scale_linetype_manual(
      values = stats::setNames(styles[match(key$cohort, cohorts)], key$series),
      labels = legend, breaks = key$series, name = NULL
    ) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = min(2L, length(models))))
}

km_series <- function(data) {
  fit <- survival::survfit(survival::Surv(data$time, data$event) ~ 1)
  frame <- data.frame(time = c(0, fit$time), survival = c(1, fit$surv),
                      lower = c(1, fit$lower), upper = c(1, fit$upper),
                      censored = c(FALSE, fit$n.censor > 0L),
                      cohort = data$cohort[1L], group = data$risk_group[1L])
  rows <- seq_len(nrow(frame) - 1L)
  between <- frame[rows, ]
  between$time <- frame$time[rows + 1L]
  ribbon <- rbind(frame, between)
  ribbon <- ribbon[as.vector(rbind(rows, nrow(frame) + rows)), ]
  ribbon <- rbind(ribbon, frame[nrow(frame), ])
  list(curve = frame, ribbon = ribbon)
}

plot_km <- function(object, cohort = NULL, time_label = "Follow-up time", conf_int = TRUE,
                    overlay = NULL, event_probability = FALSE, times = NULL, line_width = .46,
                    risk_table = FALSE) {
  if (!is.numeric(line_width) || length(line_width) != 1L || !is.finite(line_width) || line_width <= 0) {
    stop("line_width must be a positive number.", call. = FALSE)
  }
  if (!is.logical(risk_table) || length(risk_table) != 1L || is.na(risk_table)) {
    stop("risk_table must be TRUE or FALSE.", call. = FALSE)
  }
  if (risk_table && !requireNamespace("patchwork", quietly = TRUE)) {
    stop("Install patchwork to display the aligned risk table.", call. = FALSE)
  }
  object <- as_evaluation(object)
  cohorts <- evaluation_rows(object, cohort)
  if (is.null(overlay)) {
    overlay <- !risk_table && length(cohorts) == 2L && object$assessment == "A/B direct"
  }
  data <- object$predictions
  data <- data[data$evaluable & data$cohort %in% cohorts, ]
  if (!nrow(data)) stop("No evaluable patients for this selection.", call. = FALSE)
  groups <- split(data, list(data$cohort, data$risk_group), drop = TRUE)
  fits <- lapply(groups, km_series)
  curves <- do.call(rbind, lapply(fits, function(x) x$curve))
  colours <- c(Lower = "#14737A", Higher = "#B05B39")
  styles <- stats::setNames(
    rep(c("solid", "dashed", "dotdash", "longdash"), length.out = length(cohorts)), cohorts
  )
  curves$cohort <- factor(curves$cohort, levels = cohorts)
  if (event_probability) curves$survival <- 1 - curves$survival
  p <- ggplot2::ggplot(curves, ggplot2::aes(.data$time, .data$survival, colour = .data$group,
                                            group = interaction(.data$cohort, .data$group)))
  if (conf_int) {
    ribbon <- do.call(rbind, lapply(fits, function(x) x$ribbon))
    ribbon$cohort <- factor(ribbon$cohort, levels = cohorts)
    # At zero survival, the default log confidence interval is undefined.
    ribbon$lower[is.na(ribbon$lower) & ribbon$survival == 0] <- 0
    ribbon$upper[is.na(ribbon$upper) & ribbon$survival == 0] <- 0
    if (event_probability) {
      lower <- 1 - ribbon$upper
      ribbon$upper <- 1 - ribbon$lower
      ribbon$lower <- lower
    }
    p <- p + ggplot2::geom_ribbon(
      data = ribbon, ggplot2::aes(ymin = .data$lower, ymax = .data$upper, fill = .data$group),
      alpha = 0.11, colour = NA, na.rm = TRUE
    ) + ggplot2::scale_fill_manual(values = colours, guide = "none")
  }
  p <- if (overlay) {
    p + ggplot2::geom_step(ggplot2::aes(linetype = .data$cohort), linewidth = line_width) +
      ggplot2::scale_linetype_manual(
        values = styles, labels = as.character(display_cohort(cohorts, cohorts, object$assessment))
      )
  } else {
    labels <- if (identical(object$assessment, "A/B direct")) {
      c(A = "Development cohort (A)", B = "Assessment cohort (B)")
    } else stats::setNames(cohorts, cohorts)
    p + ggplot2::geom_step(linewidth = line_width) +
      ggplot2::facet_wrap(ggplot2::vars(.data$cohort),
                          nrow = if (risk_table) 1L else NULL,
                          labeller = ggplot2::as_labeller(labels))
  }
  p <- p + ggplot2::geom_point(data = curves[curves$censored & curves$time < object$horizon, ],
                          shape = 3, size = 1, stroke = .31, alpha = .68) +
    ggplot2::scale_colour_manual(values = colours, breaks = c("Lower", "Higher"),
                                 labels = c("Lower risk", "Higher risk")) +
    ggplot2::scale_x_continuous(breaks = at_risk_times(times, object$horizon)) +
    ggplot2::scale_y_continuous(labels = percent_labels) +
    ggplot2::coord_cartesian(xlim = c(0, object$horizon), ylim = if (event_probability) NULL else c(0, 1)) +
    ggplot2::labs(x = time_label, y = if (event_probability) "Cumulative event probability" else
                    "Survival probability", colour = NULL, linetype = NULL) +
    panmod_theme() +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1L),
                    linetype = ggplot2::guide_legend(order = 2L)) +
    ggplot2::theme(
      plot.margin = ggplot2::margin(8, 12, 7, 8),
      panel.spacing.x = grid::unit(14, "pt"),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "#E7EBEE", linewidth = .22),
      axis.line = ggplot2::element_line(colour = "#85929A", linewidth = .30),
      axis.ticks = ggplot2::element_line(colour = "#85929A", linewidth = .27),
      axis.ticks.length = grid::unit(2, "pt"),
      axis.text = ggplot2::element_text(size = 8.7, colour = "#3E4C55"),
      axis.title.x = ggplot2::element_text(size = 9.7, margin = ggplot2::margin(t = 7)),
      axis.title.y = ggplot2::element_text(size = 9.7, margin = ggplot2::margin(r = 7)),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 10, face = "bold", hjust = 0,
                                        margin = ggplot2::margin(t = 4, b = 6)),
      legend.position = "top", legend.box = "horizontal",
      legend.key.width = grid::unit(20, "pt"), legend.key.height = grid::unit(9, "pt"),
      legend.key.spacing.x = grid::unit(9, "pt"),
      legend.text = ggplot2::element_text(size = 9),
      legend.box.spacing = grid::unit(3, "pt")
    )
  if (!risk_table) return(p)

  table <- plot_risk_table(object, cohort = cohorts, times = times)
  if (!overlay) {
    table$data$cohort <- factor(table$data$cohort, levels = cohorts)
    table$data$label <- factor(table$data$group, levels = c("Higher", "Lower"),
                               labels = c("Higher risk", "Lower risk"))
    table <- table + ggplot2::facet_wrap(ggplot2::vars(.data$cohort), nrow = 1L)
  }
  table <- table + ggplot2::labs(title = "Number at risk") +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.title = ggplot2::element_text(size = 8.7, face = "bold", margin = ggplot2::margin(b = 2)),
      plot.margin = ggplot2::margin(0, 12, 6, 8),
      panel.spacing.x = grid::unit(14, "pt"), strip.text = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 8.7, colour = "#3E4C55",
                                         margin = ggplot2::margin(r = 5))
    )
  patchwork::wrap_plots(p, table, ncol = 1L, heights = c(1, .085 * nlevels(table$data$label)))
}
