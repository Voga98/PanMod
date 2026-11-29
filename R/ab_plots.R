plot_ab_search <- function(object, gene_count = NULL, labels = TRUE) {
  if (!inherits(object, "panmod_ab")) stop("Provide a result from fit_ab_survival().", call. = FALSE)
  rows <- object$search
  if ("selector" %in% names(rows)) {
    if (!is.null(gene_count)) stop("The combination heatmap uses each selector's fitted gene count.", call. = FALSE)
    return(ab_comparison_heatmap(object, "both", "lagoon", labels = labels))
  }
  if (!is.null(gene_count)) {
    if (length(gene_count) != 1L || !gene_count %in% rows$gene_count) {
      stop("Choose a gene count present in the search.", call. = FALSE)
    }
    rows <- rows[rows$gene_count == gene_count, , drop = FALSE]
  }
  rows <- rows[order(-rows$selection_score, rows$retained, rows$config_id), , drop = FALSE]
  keys <- c("representation", "family", "alpha", "position")
  rows <- rows[!duplicated(rows[keys]), , drop = FALSE]
  panels <- c(a_auroc = "A fit  /  AUROC", a_c_index = "A fit  /  C-index",
              b_auroc = "B assessment  /  AUROC", b_c_index = "B assessment  /  C-index")
  has_b <- "B" %in% object$evaluation$metrics$cohort
  if (!has_b) panels <- panels[1:2]
  frame <- do.call(rbind, lapply(names(panels), function(key) {
    data.frame(rows[keys], config_id = rows$config_id, panel = key, value = rows[[key]])
  }))
  representation_names <- c(sample_rank = "Sample\nranks", common_reference = "Common\nreference",
                            study_reference = "Cohort\nreference", as_is = "Input\nfeatures")
  representation_keys <- intersect(names(representation_names), unique(frame$representation))
  frame$representation <- factor(frame$representation, levels = representation_keys,
                                 labels = unname(representation_names[representation_keys]))
  frame$panel <- factor(frame$panel, levels = names(panels), labels = unname(panels))
  frame$position <- factor(frame$position, levels = sort(unique(frame$position)))
  method_name <- function(alpha, family) {
    name <- ifelse(alpha == 0, "Ridge", ifelse(alpha == 1, "Lasso",
                   paste0("Elastic net ", format(alpha, trim = TRUE))))
    paste(name, ifelse(family == "cox", "Cox", "logistic"))
  }
  method_order <- unique(rows[order(rows$family, rows$alpha), c("family", "alpha")])
  frame$method <- factor(method_name(frame$alpha, frame$family),
                         levels = rev(method_name(method_order$alpha, method_order$family)))
  active <- rows$config_id[1L]
  if (is.null(gene_count)) active <- object$selected$config_id
  marked_panel <- if (has_b) panels[["b_auroc"]] else panels[["a_auroc"]]
  mark <- frame[frame$config_id == active & frame$panel == marked_panel, , drop = FALSE]
  valid <- frame$value[is.finite(frame$value)]
  if (!length(valid)) stop("No evaluable model configurations for these settings.", call. = FALSE)
  scale_limits <- range(valid)
  if (diff(scale_limits) == 0) scale_limits <- scale_limits + c(-.01, .01)
  palette <- c("#CE886F", "#ECC2A2", "#F8F4EA", "#B6D3C8", "#6BA6A2", "#317F86", "#18475A")
  # Quantile stops retain contrast when the four panels share most of their values.
  stops <- as.numeric(stats::quantile(valid, c(0, .20, .39, .57, .73, .9, 1)))
  if (anyDuplicated(stops)) stops <- seq(scale_limits[1L], scale_limits[2L], length.out = length(palette))
  position <- (stops - scale_limits[1L]) / diff(scale_limits)
  frame$text_colour <- ifelse(frame$value >= stops[6L], "white", "#243642")
  p <- ggplot2::ggplot(frame, ggplot2::aes(.data$position, .data$method)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$value), colour = "#FFFEFA", linewidth = .29) +
    ggplot2::facet_grid(ggplot2::vars(.data$representation), ggplot2::vars(.data$panel),
                        switch = "y") +
    ggplot2::scale_fill_gradientn(colours = palette, values = position, limits = scale_limits,
                                  na.value = "#E9EDEF", name = "AUROC / C-index") +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = "Penalty position", y = NULL) + panmod_theme() +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      strip.placement = "outside",
      strip.background.y = ggplot2::element_blank(),
      strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold", hjust = 1),
      axis.text = ggplot2::element_text(size = 8, colour = "#243642"),
      panel.spacing = grid::unit(3.2, "mm"),
      legend.position = "bottom",
      legend.key.width = grid::unit(9, "mm")
    )
  if (labels) {
    frame <- frame[is.finite(frame$value), , drop = FALSE]
    p <- p + ggplot2::geom_text(
      data = frame, ggplot2::aes(label = sprintf("%.3f", .data$value), colour = .data$text_colour),
      size = 2.3, family = panmod_font_family
    ) + ggplot2::scale_colour_identity()
  }
  if (nrow(mark)) {
    p <- p + ggplot2::geom_tile(data = mark, fill = NA, colour = "#D8943F", linewidth = .8)
  }
  p
}

plot_ab_comparison <- function(object, metric = c("both", "c_index", "auroc"), palette = "lagoon", top = NULL) {
  if (!inherits(object, "panmod_ab") || is.null(object$methods)) {
    stop("Provide a result from the current fit_ab_survival().", call. = FALSE)
  }
  ab_comparison_heatmap(object, match.arg(metric), palette, top = top)
}

ab_comparison_heatmap <- function(object, metric, palette, labels = TRUE, top = NULL) {
  if (!is.null(top) && (!is.numeric(top) || length(top) != 1L || !is.finite(top) ||
                       top < 1 || top != floor(top))) {
    stop("top must be a positive whole number.", call. = FALSE)
  }
  metric_names <- c(c_index = "Harrell C-index", auroc = "Time-dependent AUROC")
  metrics <- if (metric == "both") names(metric_names) else metric
  baseline <- object$evaluation$metrics[object$evaluation$metrics$model == "clinical", , drop = FALSE]
  combination_mode <- "selector" %in% names(object$methods)
  rows <- if (combination_mode) object$search else object$methods
  complete_rows <- combination_mode || metric == "both"
  groups <- intersect(c("A", "B"), baseline$cohort)
  if (complete_rows && !any(is.finite(as.matrix(rows[paste0("b_", metrics)])))) {
    groups <- setdiff(groups, "B")
  }
  columns <- expand.grid(cohort = groups, metric = metrics, stringsAsFactors = FALSE)
  score_fields <- paste0(tolower(columns$cohort), "_", columns$metric)
  base <- mapply(function(group, measure) baseline[[measure]][match(group, baseline$cohort)],
                 columns$cohort, columns$metric)
  if (complete_rows) {
    keep <- rowSums(is.finite(as.matrix(rows[score_fields]))) == length(score_fields)
    rows <- rows[keep, , drop = FALSE]
  }
  if (!nrow(rows)) stop("No strategy has all requested metrics in the displayed cohorts.", call. = FALSE)
  if (combination_mode || !is.null(top)) {
    rows <- rows[order(-rows$selection_score, rows$retained, rows$config_id), , drop = FALSE]
  }
  if (!is.null(top)) rows <- utils::head(rows, top)

  regularized_names <- c(ridge_cox = "Ridge Cox", elastic_net_cox = "Elastic net Cox",
                         lasso_cox = "Lasso Cox", ridge_logistic = "Ridge logistic",
                         elastic_net_logistic = "Elastic net logistic", lasso_logistic = "Lasso logistic")
  model <- if (combination_mode) sub(" \\+ ", " \u2192 ", rows$model) else unname(regularized_names[rows$method])
  ids <- rows$method
  show_baseline <- !complete_rows || all(is.finite(base))
  if (show_baseline) {
    model <- c(object$evaluation$baseline, model)
    ids <- c("clinical", ids)
  }
  y <- rev(seq_along(ids))
  frame <- do.call(rbind, lapply(seq_along(score_fields), function(i) {
    value <- rows[[score_fields[i]]]
    if (show_baseline) value <- c(base[i], value)
    data.frame(method = ids, y = y, cohort = columns$cohort[i], metric = columns$metric[i], value = value)
  }))
  frame$cohort <- display_cohort(frame$cohort, groups, object$evaluation$assessment)
  frame$metric <- factor(frame$metric, levels = metrics, labels = unname(metric_names[metrics]))
  colours <- resolve_palette(palette)$sequential
  valid <- is.finite(frame$value)
  limits <- if (any(valid)) pmin(1, pmax(0, range(frame$value[valid]) + c(-.018, .018))) else c(0, 1)
  frame$label <- ifelse(valid, sprintf("%.3f", frame$value), "\u2014")
  frame$ink <- "#213341"
  if (any(valid)) {
    position <- (frame$value[valid] - limits[1L]) / diff(limits)
    rgb <- grDevices::colorRamp(colours)(position) / 255
    frame$ink[valid] <- ifelse(drop(rgb %*% c(.2126, .7152, .0722)) < .49, "white", "#213341")
  }
  marked <- frame[frame$method == object$selected$method, , drop = FALSE]
  p <- ggplot2::ggplot(frame, ggplot2::aes(.data$cohort, .data$y)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$value), width = .95, height = .89) +
    ggplot2::geom_tile(data = marked, width = .95, height = .89,
                       fill = NA, colour = "#BE782F", linewidth = .46) +
    ggplot2::facet_grid(cols = ggplot2::vars(.data$metric)) +
    ggplot2::scale_fill_gradientn(colours = colours, limits = limits, na.value = "#EBEFF0", name = NULL,
                                  guide = ggplot2::guide_colourbar(barwidth = grid::unit(45, "mm"))) +
    ggplot2::scale_x_discrete(position = "top", expand = ggplot2::expansion(add = .50)) +
    ggplot2::scale_y_continuous(breaks = y, labels = model, expand = ggplot2::expansion(add = .07)) +
    ggplot2::labs(x = NULL, y = NULL) + panmod_theme() +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                   panel.spacing.x = grid::unit(3.2, "mm"),
                   strip.placement = "outside", legend.position = "bottom",
                   strip.background.x = ggplot2::element_rect(fill = "#E8F1F1", colour = NA),
                   strip.text.x = ggplot2::element_text(face = "bold", size = 10),
                   axis.text.x.top = ggplot2::element_text(colour = "#334B55", face = "bold", size = 9),
                   axis.text.y = ggplot2::element_text(colour = "#213341", size = 9),
                   plot.margin = ggplot2::margin(8, 11, 5, 9))
  if (labels) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = .data$label, colour = .data$ink),
                               size = 3.2, family = panmod_font_family) +
      ggplot2::scale_colour_identity()
  }
  p
}

at_risk_times <- function(times, horizon) {
  if (is.null(times)) times <- seq(0, horizon, length.out = 5L)
  if (!is.numeric(times) || !length(times) || any(!is.finite(times) | times < 0 | times > horizon)) {
    stop("Choose time points between zero and the model horizon.", call. = FALSE)
  }
  sort(unique(times))
}

plot_risk_table <- function(object, cohort = NULL, times = NULL) {
  object <- as_evaluation(object)
  cohorts <- evaluation_rows(object, cohort)
  times <- at_risk_times(times, object$horizon)
  frame <- object$predictions
  frame <- frame[frame$cohort %in% cohorts & frame$evaluable, , drop = FALSE]
  if (!nrow(frame)) stop("No evaluable patients for this selection.", call. = FALSE)
  data <- expand.grid(time = times, group = c("Lower", "Higher"), cohort = cohorts,
                      stringsAsFactors = FALSE)
  data$n <- vapply(seq_len(nrow(data)), function(i) {
    sum(frame$cohort == data$cohort[i] & frame$risk_group == data$group[i] &
          frame$time >= data$time[i])
  }, integer(1))
  data$label <- paste(display_cohort(data$cohort, cohorts, object$assessment),
                      tolower(data$group))
  data$label <- factor(data$label, levels = rev(unique(data$label)))
  ggplot2::ggplot(data, ggplot2::aes(.data$time, .data$label)) +
    ggplot2::geom_text(ggplot2::aes(label = .data$n, colour = .data$group),
                       size = 3.1, family = panmod_font_family) +
    ggplot2::scale_colour_manual(values = c(Lower = "#14737A", Higher = "#B05B39"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = times) +
    ggplot2::coord_cartesian(xlim = c(0, object$horizon)) +
    ggplot2::labs(title = "At risk", x = NULL, y = NULL) + panmod_theme() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 9, face = "bold"),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank()
    )
}
