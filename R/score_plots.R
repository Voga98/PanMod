score_plot_groups <- function(groups, ids) {
  if (is.null(groups)) return(factor(rep("All", length(ids))))
  aligned <- align_groups(groups, ids)
  order <- if (is.factor(groups)) intersect(levels(groups), aligned) else unique(aligned)
  factor(aligned, levels = order)
}

heatmap_scores <- function(x, groups, scale) {
  display <- x
  if (!is.null(groups)) {
    ids <- score_plot_groups(groups, colnames(x))
    summaries <- lapply(levels(ids), function(group) {
      apply(x[, ids == group, drop = FALSE], 1L, stats::median, na.rm = TRUE)
    })
    display <- matrix(unlist(summaries), nrow = nrow(x), dimnames = list(rownames(x), levels(ids)))
  }
  if (identical(scale, "percentile")) {
    for (i in seq_len(nrow(x))) {
      reference <- sort(x[i, is.finite(x[i, ])])
      keep <- is.finite(display[i, ])
      if (length(reference) && any(keep)) {
        observed <- display[i, keep]
        lower <- findInterval(observed, reference, left.open = TRUE)
        upper <- findInterval(observed, reference)
        display[i, keep] <- 50 * (lower + upper) / length(reference)
      }
    }
  } else if (isTRUE(scale)) {
    centre <- rowMeans(display, na.rm = TRUE)
    spread <- apply(display, 1L, stats::sd, na.rm = TRUE)
    spread[!is.finite(spread) | spread == 0] <- 1
    display <- (display - centre) / spread
  }
  display
}

score_tree <- function(x, cluster) {
  indices <- seq_len(nrow(x))
  result <- list(order = indices, branches = NULL)
  if (!cluster || length(indices) < 2L) return(result)
  eligible <- which(apply(x, 1L, function(row) length(unique(row[is.finite(row)])) > 1L))
  if (length(eligible) < 2L) return(result)
  similarity <- suppressWarnings(stats::cor(t(x[eligible, , drop = FALSE]),
                                             use = "pairwise.complete.obs", method = "spearman"))
  if (!any(is.finite(similarity[upper.tri(similarity)]))) return(result)
  similarity[!is.finite(similarity)] <- 0
  distance <- stats::as.dist(pmax(1 - similarity, 0))
  tree <- stats::hclust(distance, method = "average")
  leaves <- order(tree$order)
  heights <- tree$height / max(tree$height, 1e-8)
  centres <- numeric(nrow(tree$merge))
  branches <- vector("list", length(centres))
  for (i in seq_along(centres)) {
    children <- tree$merge[i, ]
    positions <- heights_before <- numeric(2L)
    for (j in 1:2) {
      if (children[j] < 0L) {
        positions[j] <- leaves[-children[j]]
      } else {
        positions[j] <- centres[children[j]]
        heights_before[j] <- heights[children[j]]
      }
    }
    centres[i] <- mean(positions)
    branches[[i]] <- data.frame(
      tip = c(positions, positions[1L]), tip_end = c(positions, positions[2L]),
      height = c(heights_before, heights[i]), height_end = rep(heights[i], 3L)
    )
  }
  list(order = c(eligible[tree$order], setdiff(indices, eligible)),
       branches = do.call(rbind, branches))
}

draw_score_heatmap <- function(x, groups, scale, cluster, palette, method) {
  x <- heatmap_scores(x, groups, scale)
  valid <- x[is.finite(x)]
  if (!length(valid)) stop("The selected programs have no finite scores.", call. = FALSE)
  rows <- score_tree(x, cluster %in% c("rows", "both"))
  cols <- score_tree(t(x), cluster %in% c("columns", "both"))
  x <- x[rows$order, cols$order, drop = FALSE]
  frame <- score_frame(x)
  frame$x <- as.integer(frame$observation)
  frame$y <- nrow(x) + 1L - as.integer(frame$program)
  p <- ggplot2::ggplot(frame, ggplot2::aes(.data$x, .data$y, fill = .data$value))
  p <- if (ncol(x) <= 48L) {
    p + ggplot2::geom_tile(colour = "white", linewidth = .22)
  } else {
    p + ggplot2::geom_raster()
  }
  if (!is.null(rows$branches)) {
    tree <- rows$branches
    width <- max(.55, ncol(x) * .092)
    tree$x <- .43 - width * tree$height
    tree$xend <- .43 - width * tree$height_end
    tree$y <- nrow(x) + 1 - tree$tip
    tree$yend <- nrow(x) + 1 - tree$tip_end
    p <- p + ggplot2::geom_segment(
      data = tree, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
      inherit.aes = FALSE, colour = "#82939D", linewidth = .3
    )
  }
  if (!is.null(cols$branches)) {
    tree <- cols$branches
    height <- max(.55, nrow(x) * .14)
    tree$y <- nrow(x) + .57 + height * tree$height
    tree$yend <- nrow(x) + .57 + height * tree$height_end
    p <- p + ggplot2::geom_segment(
      data = tree, ggplot2::aes(x = .data$tip, y = .data$y, xend = .data$tip_end, yend = .data$yend),
      inherit.aes = FALSE, colour = "#82939D", linewidth = .3
    )
  }
  if (isTRUE(scale) || identical(scale, "percentile")) {
    percentile <- identical(scale, "percentile")
    extent <- max(abs(valid))
    if (extent == 0) extent <- 1
    p <- p + ggplot2::scale_fill_gradient2(
      low = palette$diverging[1L], mid = palette$diverging[2L], high = palette$diverging[3L],
      midpoint = if (percentile) 50 else 0,
      limits = if (percentile) c(0, 100) else c(-extent, extent),
      na.value = "#E9ECEE", name = if (percentile) "Percentile" else "Row z-score"
    )
  } else {
    p <- p + ggplot2::scale_fill_gradientn(colours = palette$sequential, na.value = "#E9ECEE",
                                           name = paste(method, "score"))
  }
  label_columns <- ncol(x) <= if (is.null(groups)) 24L else 45L
  p + ggplot2::scale_x_continuous(breaks = seq_len(ncol(x)), labels = colnames(x),
                                  expand = ggplot2::expansion(add = .16)) +
    ggplot2::scale_y_continuous(breaks = seq_len(nrow(x)), labels = rev(rownames(x)),
                                expand = ggplot2::expansion(add = .17)) +
    ggplot2::labs(x = NULL, y = NULL) + score_plot_theme() +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.x = if (!label_columns) ggplot2::element_blank() else ggplot2::element_text(
        angle = if (ncol(x) > 12L) 55 else 0, hjust = if (ncol(x) > 12L) 1 else .5
      ),
      legend.key.width = grid::unit(9L, "mm")
    )
}

score_plot_theme <- function() {
  panmod_theme() + ggplot2::theme(
    plot.title = ggplot2::element_text(size = 12, face = "bold", margin = ggplot2::margin(b = 7)),
    axis.text = ggplot2::element_text(colour = "#314854", size = 8.5),
    strip.background = ggplot2::element_rect(fill = "#EDF2F3", colour = NA),
    legend.position = "bottom", legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.key.height = grid::unit(3, "mm"), panel.spacing = grid::unit(3, "mm")
  )
}

plot_score_distributions <- function(object, groups = NULL, programs = NULL, palette = "lagoon") {
  x <- plot_score_matrix(object, programs)
  palette <- resolve_palette(palette)
  if (is.null(groups)) {
    palette$groups <- group_colours(rownames(object$scores), palette)
  }
  panels <- lapply(rownames(x), function(program) {
    values <- x[program, , drop = FALSE]
    if (!any(is.finite(values))) {
      return(ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0, y = 0, label = "No scores available", colour = "#627884",
                          family = panmod_font_family) +
        ggplot2::labs(title = program) + ggplot2::theme_void(base_family = panmod_font_family) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", colour = "#213341")))
    }
    draw_score_distribution(values, groups, object$method, "distribution", 1L, palette) +
      ggplot2::labs(title = program) +
      ggplot2::theme(strip.text = ggplot2::element_blank(), strip.background = ggplot2::element_blank())
  })
  stats::setNames(panels, rownames(x))
}

draw_score_distribution <- function(x, groups, method, type, ncol, palette) {
  ids <- score_plot_groups(groups, colnames(x))
  values <- score_frame(x)
  values$group <- rep(ids, each = nrow(x))
  values$colour_group <- if (is.null(groups)) values$program else values$group
  values <- values[is.finite(values$value), , drop = FALSE]
  if (!nrow(values)) stop("The selected programs have no finite scores.", call. = FALSE)
  colours <- group_colours(levels(values$colour_group), palette)
  series <- split(values, list(values$program, values$group), drop = TRUE)
  if (identical(type, "violin")) {
    replicated <- do.call(rbind, Filter(function(group) {
      length(unique(group$value)) > 1L
    }, series))
    p <- ggplot2::ggplot(values, ggplot2::aes(.data$group, .data$value, fill = .data$colour_group))
    if (!is.null(replicated)) {
      p <- p + ggplot2::geom_violin(data = replicated, linewidth = .3,
                                    colour = "#647480", scale = "width", alpha = .76)
    }
    return(p + ggplot2::geom_boxplot(width = .14, outlier.shape = NA, fill = "white", linewidth = .38) +
      ggplot2::facet_wrap(ggplot2::vars(.data$program), scales = "free_y", ncol = ncol) +
      ggplot2::scale_fill_manual(values = colours, guide = "none") +
      ggplot2::labs(x = NULL, y = paste(method, "score")) + score_plot_theme() +
      ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                     axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)))
  }
  levels <- levels(ids)
  summaries <- lapply(series, function(group) {
    quartile <- stats::quantile(group$value, probs = c(.25, .5, .75), names = FALSE)
    data.frame(program = group$program[1L], group = group$group[1L],
               colour_group = group$colour_group[1L],
               y = length(levels) + 1L - as.integer(group$group[1L]),
               q25 = quartile[1L], median = quartile[2L], q75 = quartile[3L])
  })
  summaries <- do.call(rbind, summaries)
  ribbons <- lapply(seq_along(series), function(i) {
    value <- series[[i]]$value
    if (length(unique(value)) < 2L) return(NULL)
    density <- stats::density(value, n = 160, from = min(value), to = max(value))
    base <- summaries$y[i]
    data.frame(program = summaries$program[i], group = summaries$group[i],
               colour_group = summaries$colour_group[i],
               x = c(density$x, rev(density$x)),
               y = c(base + .04 + .36 * density$y / max(density$y), rep(base + .04, length(density$x))))
  })
  ribbons <- do.call(rbind, ribbons)
  p <- ggplot2::ggplot(summaries) +
    ggplot2::geom_hline(yintercept = seq_along(levels), colour = "#D8E2E6", linewidth = .3)
  if (!is.null(ribbons)) {
    p <- p + ggplot2::geom_polygon(
      data = ribbons, ggplot2::aes(.data$x, .data$y, fill = .data$colour_group, group = .data$group),
      colour = NA, alpha = .84
    )
  }
  raw <- do.call(rbind, Filter(function(group) nrow(group) <= 40L, series))
  if (!is.null(raw)) {
    raw$y <- length(levels) + 1L - as.integer(raw$group) - .25
    p <- p + ggplot2::geom_point(
      data = raw, ggplot2::aes(.data$value, .data$y, fill = .data$colour_group),
      position = ggplot2::position_jitter(width = 0, height = .055, seed = 7L),
      shape = 21, size = 1.55, stroke = .22, colour = "#FFFFFF", alpha = .88
    )
  }
  p + ggplot2::geom_segment(
    ggplot2::aes(x = .data$q25, xend = .data$q75, y = .data$y - .075, yend = .data$y - .075),
    linewidth = 1.05, colour = "#344D5B", lineend = "round"
  ) + ggplot2::geom_point(
    ggplot2::aes(.data$median, .data$y - .075, fill = .data$colour_group),
    shape = 21, size = 2.6, colour = "white", stroke = .5
  ) + ggplot2::facet_wrap(ggplot2::vars(.data$program), scales = "free_x", ncol = ncol) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_x_continuous(n.breaks = 4L, expand = ggplot2::expansion(mult = .055)) +
    ggplot2::scale_y_continuous(
      breaks = if (is.null(groups)) NULL else seq_along(levels),
      labels = if (is.null(groups)) NULL else rev(levels),
      expand = ggplot2::expansion(add = c(.17, .19))
    ) +
    ggplot2::labs(x = paste(method, "score"), y = NULL) + score_plot_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.spacing.x = grid::unit(5, "mm"))
}
