meta_cohort <- function(label, predictions, type) {
  d <- predictions[predictions$cohort == label & predictions$evaluable, , drop = FALSE]
  d$term <- if (type == "group") as.numeric(d$risk_group == "Higher") else d$risk_score
  row <- data.frame(cohort = label, patients = nrow(d), events = sum(d$event),
                    higher = sum(d$risk_group == "Higher"), lower = sum(d$risk_group == "Lower"),
                    log_hr = NA_real_, se = NA_real_, hr = NA_real_, lower_ci = NA_real_,
                    upper_ci = NA_real_, status = "No events or no score variation")
  if (!row$events || length(unique(d$term)) < 2L) return(row)
  fit <- ab_capture_fit(survival::coxph(survival::Surv(time, event) ~ term, data = d))
  if (inherits(fit$value, "error") || length(fit$warnings)) {
    row$status <- if (inherits(fit$value, "error")) conditionMessage(fit$value) else paste(fit$warnings, collapse = " | ")
    return(row)
  }
  beta <- unname(stats::coef(fit$value))
  se <- sqrt(unname(stats::vcov(fit$value)[1L, 1L]))
  hr_ci <- exp(beta + stats::qnorm(c(.5, .025, .975)) * se)
  if (length(beta) == 1L && is.finite(beta) && is.finite(se) && se > 0 && all(is.finite(hr_ci) & hr_ci > 0)) {
    row[1L, c("log_hr", "se", "hr", "lower_ci", "upper_ci")] <- c(beta, se, hr_ci)
    row$status <- "estimated"
  } else row$status <- "Nonfinite Cox estimate"
  row
}

meta_survival <- function(object, cohort = NULL, type = c("group", "continuous")) {
  if (!inherits(object, "panmod_evaluation") || identical(object$assessment, "A/B direct")) {
    stop("Use evaluate_survival() with the individual study labels before pooling.", call. = FALSE)
  }
  type <- match.arg(type)
  groups <- choose_labels(cohort, unique(object$predictions$cohort), "cohort labels")
  if (length(groups) < 2L) stop("Meta-analysis needs at least two cohorts.", call. = FALSE)
  estimates <- do.call(rbind, lapply(groups, meta_cohort, predictions = object$predictions, type = type))
  included <- estimates[estimates$status == "estimated", , drop = FALSE]
  pooled <- data.frame(method = c("Common effect", "Random effects"), cohorts = nrow(included),
                       hr = NA_real_, lower_ci = NA_real_, upper_ci = NA_real_, i2 = NA_real_,
                       tau2 = NA_real_, q_p_value = NA_real_, status = "Fewer than two estimable cohorts")
  if (nrow(included) >= 2L) {
    if (!requireNamespace("metafor", quietly = TRUE)) stop("Install metafor to pool hazard ratios.", call. = FALSE)
    methods <- c("EE", "REML")
    tests <- c("z", "adhoc")
    for (i in seq_along(methods)) {
      out <- ab_capture_fit(metafor::rma.uni(yi = included$log_hr, sei = included$se,
                                            method = methods[i], test = tests[i]))
      if (inherits(out$value, "error")) {
        pooled$status[i] <- conditionMessage(out$value)
        next
      }
      fit <- out$value
      estimate <- exp(c(as.numeric(fit$b), fit$ci.lb, fit$ci.ub))
      if (any(!is.finite(estimate) | estimate <= 0)) {
        pooled$status[i] <- "Nonfinite pooled estimate"
        next
      }
      pooled[i, c("hr", "lower_ci", "upper_ci", "i2", "tau2", "q_p_value")] <-
        c(estimate, fit$I2, fit$tau2, fit$QEp)
      pooled$status[i] <- if (length(out$warnings)) paste(out$warnings, collapse = " | ") else "estimated"
    }
  }
  structure(list(cohorts = estimates, pooled = pooled, type = type, horizon = object$horizon,
                 cutoff = object$cutoff, assessment = object$assessment), class = "panmod_meta")
}

plot_meta <- function(object, palette = "lagoon") {
  if (!inherits(object, "panmod_meta")) stop("Provide a meta_survival() result.", call. = FALSE)
  fields <- c("hr", "lower_ci", "upper_ci")
  cohorts <- object$cohorts[is.finite(object$cohorts$hr), , drop = FALSE]
  pooled <- object$pooled[is.finite(object$pooled$hr), , drop = FALSE]
  frame <- rbind(
    data.frame(label = cohorts$cohort, events = sprintf("%d / %d", cohorts$events, cohorts$patients),
               cohorts[fields], pooled = rep(FALSE, nrow(cohorts))),
    data.frame(label = pooled$method, events = rep("", nrow(pooled)),
               pooled[fields], pooled = rep(TRUE, nrow(pooled)))
  )
  if (!nrow(frame)) stop("No hazard ratio to plot. See the cohort results.", call. = FALSE)
  wrapped <- strwrap(frame$label, width = 23L, simplify = FALSE)
  frame$label <- vapply(wrapped, paste, character(1), collapse = "\n")
  row_height <- pmax(1, .55 + .45 * lengths(wrapped))
  bottom <- .55
  frame$row <- bottom + rev(cumsum(rev(row_height)) - rev(row_height) / 2)
  if (nrow(pooled) && nrow(cohorts)) frame$row[!frame$pooled] <- frame$row[!frame$pooled] + .20
  frame$face <- ifelse(frame$pooled, "bold", "plain")
  frame$interval <- sprintf("%.3f [%.3f, %.3f]", frame$hr, frame$lower_ci, frame$upper_ci)
  header_line <- max(frame$row + row_height / 2)

  extent <- range(log2(c(1, frame$lower_ci, frame$upper_ci)))
  axis <- c(min(-1, floor(extent[1L])), max(1, ceiling(extent[2L])))
  powers <- seq(axis[1L], axis[2L])
  step <- max(1, ceiling(length(powers) / 7))
  breaks <- powers[powers %% step == 0]
  span <- diff(axis)
  label_width <- max(23L, nchar(unlist(wrapped), type = "width")) / 23
  left <- axis[1L] - span * (.15 + .57 * label_width)
  events <- axis[1L] - .15 * span
  right <- axis[2L] + .55 * span
  limits <- c(left - .033 * span, right + .03 * span)
  colours <- resolve_palette(palette)$groups[1:2]
  study_rows <- frame[!frame$pooled, , drop = FALSE]
  summary_rows <- frame[frame$pooled, , drop = FALSE]

  p <- ggplot2::ggplot(frame, ggplot2::aes(y = .data$row))
  if (nrow(summary_rows)) {
    pooled_top <- max(frame$row[frame$pooled] + row_height[frame$pooled] / 2) + .10
    p <- p + ggplot2::annotate("rect", xmin = limits[1L], xmax = limits[2L],
                               ymin = bottom, ymax = pooled_top, fill = "#F9F4EE") +
      ggplot2::geom_hline(yintercept = pooled_top, colour = "#CBD3D6", linewidth = .28)
  }
  p <- p + ggplot2::geom_hline(yintercept = header_line, colour = "#A7B4BA", linewidth = .30) +
    ggplot2::annotate("segment", x = 0, xend = 0, y = bottom, yend = header_line,
                      colour = "#8C9AA1", linetype = "dashed", linewidth = .34) +
    ggplot2::annotate("segment", x = axis[1L], xend = axis[2L], y = bottom, yend = bottom,
                      colour = "#8C9AA1", linewidth = .34) +
    ggplot2::geom_segment(data = study_rows,
      ggplot2::aes(x = log2(.data$lower_ci), xend = log2(.data$upper_ci), yend = .data$row),
      colour = colours[1L], linewidth = .52, lineend = "round") +
    ggplot2::geom_point(data = study_rows, ggplot2::aes(x = log2(.data$hr)),
                        colour = colours[1L], shape = 15, size = 2.8)
  if (nrow(summary_rows)) {
    diamonds <- do.call(rbind, lapply(seq_len(nrow(summary_rows)), function(i) {
      estimate <- summary_rows[i, ]
      data.frame(id = i, x = log2(c(estimate$lower_ci, estimate$hr, estimate$upper_ci, estimate$hr)),
                 y = estimate$row + c(0, .15, 0, -.15))
    }))
    p <- p + ggplot2::geom_polygon(data = diamonds,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$id), inherit.aes = FALSE,
      colour = colours[2L], fill = colours[2L], alpha = .40, linewidth = .43)
  }
  x_label <- if (object$type == "group") "Hazard ratio (higher vs lower risk)" else
    "Hazard ratio per risk-score unit"
  p + ggplot2::geom_text(ggplot2::aes(label = .data$label, fontface = .data$face),
                        x = left, hjust = 0, size = 3.25, family = panmod_font_family, colour = "#213341") +
    ggplot2::geom_text(ggplot2::aes(label = .data$events),
                       x = events, size = 3.15, family = panmod_font_family, colour = "#475761") +
    ggplot2::geom_text(ggplot2::aes(label = .data$interval, fontface = .data$face),
                       x = right, hjust = 1, size = 3.15, family = panmod_font_family, colour = "#213341") +
    ggplot2::annotate("text", x = c(left, events, right), y = header_line + .35,
                      label = c("Cohort / model", "Events / N", "HR (95% CI)"),
                      hjust = c(0, .5, 1), size = 3.22, fontface = "bold",
                      colour = "#213341", family = panmod_font_family) +
    ggplot2::scale_x_continuous(limits = limits, breaks = breaks, expand = c(0, 0),
                                labels = function(x) sprintf("%.3g", 2^x)) +
    ggplot2::scale_y_continuous(limits = c(bottom, header_line + .77), expand = c(0, 0)) +
    ggplot2::labs(x = x_label, y = NULL) + panmod_theme() +
    ggplot2::theme(
      plot.margin = ggplot2::margin(8, 10, 6, 8), panel.grid.major = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(size = 8.5),
      axis.ticks.x = ggplot2::element_line(colour = "#8C9AA1", linewidth = .28),
      axis.ticks.length.x = grid::unit(2.3, "pt"),
      axis.title.x = ggplot2::element_text(size = 9.3, margin = ggplot2::margin(t = 6),
                                          hjust = (mean(axis) - limits[1L]) / diff(limits))
    )
}
