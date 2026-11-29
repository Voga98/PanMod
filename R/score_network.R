score_correlations <- function(object, programs = NULL, groups = NULL,
                               method = c("spearman", "pearson"), min_n = 3L) {
  method <- match.arg(method)
  if (!is.numeric(min_n) || length(min_n) != 1L || !is.finite(min_n) ||
      min_n < 3L || min_n != floor(min_n)) {
    stop("min_n must be an integer of at least three.", call. = FALSE)
  }
  x <- plot_score_matrix(object, programs)
  if (nrow(x) < 2L) stop("Select at least two programs for correlations.", call. = FALSE)
  cohorts <- score_plot_groups(groups, colnames(x))
  pair <- t(utils::combn(seq_len(nrow(x)), 2L))
  estimate <- lapply(split(seq_along(cohorts), cohorts), function(rows) {
    if (length(rows) < min_n) {
      return(list(rho = rep(NA_real_, nrow(pair)), n = integer(nrow(pair))))
    }
    part <- x[, rows, drop = FALSE]
    n <- tcrossprod(is.finite(part))[pair]
    features <- suppressWarnings(stats::cor(t(part), use = "pairwise.complete.obs", method = method))
    correlation <- features[pair]
    correlation[n < min_n] <- NA_real_
    list(rho = correlation, n = ifelse(is.finite(correlation), n, 0L))
  })
  across_groups <- do.call(cbind, lapply(estimate, function(z) z$rho))
  counts <- do.call(cbind, lapply(estimate, function(z) z$n))
  rho <- apply(across_groups, 1L, stats::median, na.rm = TRUE)
  agreement <- rowMeans(sign(across_groups) == sign(rho), na.rm = TRUE)
  agreement[is.nan(agreement)] <- NA_real_
  data.frame(
    from = rownames(x)[pair[, 1L]], to = rownames(x)[pair[, 2L]],
    correlation = rho, n = rowSums(counts), groups = rowSums(is.finite(across_groups)),
    agreement = agreement,
    stringsAsFactors = FALSE
  )
}

wrap_network_label <- function(label, width) {
  lines <- strwrap(label, width = width + 1L)
  parts <- lapply(lines, function(line) {
    chunks <- character()
    while (nchar(line, type = "width") > width) {
      piece <- strtrim(line, width)
      chunks <- c(chunks, piece)
      line <- substring(line, nchar(piece) + 1L)
    }
    c(chunks, line)
  })
  paste(unlist(parts, use.names = FALSE), collapse = "\n")
}

plot_score_network <- function(object, programs = NULL, groups = NULL,
                                method = c("spearman", "pearson"), min_n = 3L,
                                min_abs_cor = .30, min_agreement = .80,
                                node_groups = NULL, palette = "lagoon", seed = 7L,
                                label_mode = c("auto", "name", "number", "none")) {
  method <- match.arg(method)
  label_mode <- match.arg(label_mode)
  check_fraction <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) && value >= 0 && value <= 1
  }
  if (!check_fraction(min_abs_cor) || !check_fraction(min_agreement)) {
    stop("Correlation and agreement thresholds must be between zero and one.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != floor(seed) || abs(seed) > .Machine$integer.max) {
    stop("Use a single integer layout seed.", call. = FALSE)
  }
  palette <- resolve_palette(palette)
  x <- plot_score_matrix(object, programs)
  ids <- rownames(x)
  if (label_mode == "auto") {
    use_names <- length(ids) <= 18L && all(nchar(ids, type = "width") <= 34L) &&
      requireNamespace("ggrepel", quietly = TRUE)
    label_mode <- if (use_names) "name" else "number"
  }
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Install igraph to draw the network.", call. = FALSE)
  }
  if (label_mode == "name" && !requireNamespace("ggrepel", quietly = TRUE)) {
    stop("Install ggrepel to label nodes by name, or use label_mode = 'number'.", call. = FALSE)
  }
  vertices <- data.frame(program = ids, id = seq_along(ids))
  if (is.null(node_groups)) {
    built_in <- unique(regulator_table()[, c("program", "molecule")])
    node_groups <- built_in$molecule[match(ids, built_in$program)]
    source <- object$coverage$source[match(ids, object$coverage$program)]
    node_groups[is.na(node_groups) | (!is.na(source) & source == "User gene set")] <- "Custom"
    node_groups <- factor(node_groups, levels = c("Protein", "RNA", "DNA", "Custom"))
  }
  vertices$category <- score_plot_groups(node_groups, ids)
  colours <- group_colours(levels(vertices$category), palette)
  vertices$colour <- unname(colours[as.character(vertices$category)])
  pairs <- score_correlations(object, ids, groups, method, min_n)
  # Include correlations at the cutoff even when their calculation rounds down by a few bits.
  tolerance <- 8 * .Machine$double.eps
  edges <- pairs[is.finite(pairs$correlation) & abs(pairs$correlation) >= min_abs_cor - tolerance &
                   pairs$correlation != 0 & pairs$agreement >= min_agreement, , drop = FALSE]
  edges$weight <- pmin(1, pmax(min_abs_cor, abs(edges$correlation)))
  edges$direction <- factor(ifelse(edges$correlation > 0, "Positive", "Negative"),
                            levels = c("Positive", "Negative"))
  edges <- edges[order(edges$weight), , drop = FALSE]
  network <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = FALSE,
                                          vertices = vertices$program)
  # Positive and negative connections contribute equally to the layout at the same magnitude.
  positions <- withr::with_seed(
    seed, igraph::layout_with_fr(network, niter = 1200L,
                                 weights = if (nrow(edges)) edges$weight^2 else NULL)
  )
  # Orient the longer dimension left to right for label space.
  if (diff(range(positions[, 1L])) < diff(range(positions[, 2L]))) positions <- positions[, 2:1, drop = FALSE]
  membership <- igraph::components(network)$membership
  centres <- cbind(stats::ave(positions[, 1L], membership), stats::ave(positions[, 2L], membership))
  if (nrow(edges)) {
    # Trim the gaps between disconnected components without changing their internal layouts.
    positions <- positions - .16 * sweep(centres, 2L, colMeans(positions))
  }
  vertices$x <- positions[, 1L]
  vertices$y <- positions[, 2L]
  vertices$degree <- as.integer(igraph::degree(network))
  degree_limit <- max(1L, vertices$degree)
  degree_breaks <- unique(round(c(min(vertices$degree), stats::median(vertices$degree), max(vertices$degree))))
  node_range <- if (label_mode == "number") c(4.0, 6.3) else c(2.8, 6.3)
  label_node_size <- node_range[1L] + diff(node_range) * sqrt(vertices$degree / degree_limit)
  hub <- vertices$degree >= max(3L, ceiling(2 * degree_limit / 3)) &
    vertices$degree > stats::median(vertices$degree)
  vertices$label <- switch(label_mode,
    name = vapply(ids, wrap_network_label, character(1), width = 22L),
    number = as.character(vertices$id),
    none = rep("", length(ids)))
  edges$x <- vertices$x[match(edges$from, ids)]
  edges$y <- vertices$y[match(edges$from, ids)]
  edges$xend <- vertices$x[match(edges$to, ids)]
  edges$yend <- vertices$y[match(edges$to, ids)]
  edge_colours <- stats::setNames(palette$diverging[c(3L, 1L)], levels(edges$direction))
  edge_signs <- c(Positive = "+", Negative = "\u2212")
  correlation_label <- if (method == "spearman") "Spearman" else "Pearson"
  weight_label <- paste0(correlation_label, if (method == "spearman") " |\u03c1|" else " |r|")
  if (!is.null(groups)) weight_label <- paste("Median", weight_label)
  note <- if (!any(is.finite(pairs$correlation))) {
    c("No estimable correlations.", paste("Need at least", min_n, "paired observations with variable scores."))
  } else if (!nrow(edges)) {
    "No correlations meet the display thresholds."
  } else if (min(edges$n) < 10L) {
    counts <- paste(unique(range(edges$n)), collapse = "\u2013")
    paste0(if (is.null(groups)) "Paired observations per edge: " else "Contributing observations per edge: ", counts)
  }
  show_classes <- length(colours) <= 8L
  if (label_mode == "number" || !show_classes) note <- c(note, "See the node key for full names and colors.")
  p <- ggplot2::ggplot(vertices, ggplot2::aes(.data$x, .data$y))
  if (nrow(edges)) {
    weight_breaks <- unique(c(min_abs_cor, (1 + min_abs_cor) / 2, 1))
    line_scale <- max(.48, min(1, 5 / mean(vertices$degree)))
    p <- p + ggplot2::geom_segment(
      data = edges, ggplot2::aes(xend = .data$xend, yend = .data$yend, linewidth = .data$weight,
                                colour = .data$direction, linetype = .data$direction,
                                alpha = .data$weight),
      lineend = "round"
    ) + ggplot2::scale_colour_manual(values = edge_colours, labels = edge_signs, name = "Sign") +
      ggplot2::scale_linetype_manual(values = c(Positive = "solid", Negative = "32"),
                                    labels = edge_signs, name = "Sign") +
      ggplot2::scale_alpha_continuous(range = c(.45, .91) * sqrt(line_scale),
                                      limits = c(min_abs_cor, 1), guide = "none") +
      ggplot2::scale_linewidth_continuous(range = c(.27, 1.32) * sqrt(line_scale), limits = c(min_abs_cor, 1),
                                         breaks = weight_breaks, name = weight_label)
  }
  p <- p + ggplot2::geom_point(ggplot2::aes(fill = .data$category, size = .data$degree),
                               shape = 21, colour = "white", stroke = .58)
  if (label_mode == "name") {
    # Move names away from their immediate neighbors, including within a large component.
    neighbours <- igraph::adjacent_vertices(network, seq_along(ids))
    outward <- t(vapply(seq_along(ids), function(i) {
      adjacent <- as.integer(neighbours[[i]])
      if (!length(adjacent)) return(c(0, 1))
      positions[i, ] - colMeans(positions[adjacent, , drop = FALSE])
    }, numeric(2L)))
    outward <- outward / pmax(sqrt(rowSums(outward^2)), .Machine$double.eps)
    # ggrepel 0.9.7 moved label borders to the linewidth aesthetic.
    outline <- if (utils::packageVersion("ggrepel") >= "0.9.7") list(linewidth = 0) else list(label.size = NA_real_)
    p <- p + do.call(ggrepel::geom_label_repel, c(list(
      mapping = ggplot2::aes(label = .data$label), seed = seed, size = 3.03, family = panmod_font_family,
      colour = "#243C47", fontface = ifelse(hub, "bold", "plain"), lineheight = .98, fill = "white",
      point.size = label_node_size, label.padding = .055,
      nudge_x = .046 * diff(range(vertices$x)) * outward[, 1L],
      nudge_y = .058 * diff(range(vertices$y)) * outward[, 2L],
      box.padding = .47, point.padding = .52, force = 2.5, force_pull = .18,
      max.time = 1.2, max.iter = 40000L, segment.colour = "#A3B1B7", segment.size = .22,
      min.segment.length = .21, max.overlaps = Inf, show.legend = FALSE
    ), outline))
  }
  if (label_mode == "number") {
    rgba <- grDevices::col2rgb(vertices$colour, alpha = TRUE) / 255
    rgb <- sweep(rgba[1:3, , drop = FALSE], 2L, rgba[4L, ], `*`)
    rgb <- sweep(rgb, 2L, 1 - rgba[4L, ], `+`)
    luminance <- colSums(c(.2126, .7152, .0722) * ifelse(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)^2.4))
    p <- p + ggplot2::geom_text(ggplot2::aes(label = .data$label),
                                colour = ifelse(luminance > .179, "#142832", "white"),
                                size = if (length(ids) < 100L) 2.05 else 1.80,
                                fontface = "bold", family = panmod_font_family, show.legend = FALSE)
  }
  p + ggplot2::scale_size_continuous(
      range = node_range, limits = c(0, degree_limit), breaks = degree_breaks, name = "Links"
    ) +
    ggplot2::scale_fill_manual(values = colours, name = "Class",
                              labels = function(x) vapply(x, wrap_network_label, character(1), width = 18L)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = .19, add = .12)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = .13, add = .12)) +
    score_plot_theme() + ggplot2::labs(caption = if (length(note)) paste(note, collapse = "\n")) +
    ggplot2::guides(fill = if (show_classes) ggplot2::guide_legend(
                      order = 1L, title.position = "left", ncol = min(3L, length(colours)),
                      override.aes = list(size = 3.9)
                    ) else "none",
                    colour = ggplot2::guide_legend(
                      order = 2L, title.position = "left", keywidth = grid::unit(7.0, "mm"),
                      override.aes = list(linewidth = .72, alpha = .87)
                    ),
                    linetype = ggplot2::guide_legend(order = 2L, title.position = "left"),
                    linewidth = ggplot2::guide_legend(
                      order = 3L, title.position = "left", override.aes = list(colour = "#69828F", alpha = .9)
                    ),
                    size = ggplot2::guide_legend(
                      order = 4L, title.position = "left", override.aes = list(fill = "#69828F")
                    )) +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(),
      plot.title.position = "plot", plot.margin = ggplot2::margin(9, 10, 9, 10),
      plot.caption = ggplot2::element_text(size = 7.5, colour = "#536975", hjust = .5,
                                           margin = ggplot2::margin(t = 4)),
      legend.box = "vertical", legend.box.just = "center", legend.direction = "horizontal",
      legend.key.width = grid::unit(4.7, "mm"), legend.key.height = grid::unit(3.6, "mm"),
      legend.spacing.y = grid::unit(.3, "mm"), legend.box.spacing = grid::unit(1.3, "mm"),
      legend.text = ggplot2::element_text(size = 8, colour = "#314854"),
      legend.title = ggplot2::element_text(size = 8, face = "bold", colour = "#314854")
    )
}
