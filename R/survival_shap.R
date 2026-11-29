shap_measurements <- function(model, x, data) {
  if (inherits(model, "panmod_ab_model")) {
    if (model$normalise_symbols) x <- normalise_gene_rows(feature_assay(x))
    input <- ab_measurements(x, data, model)
    if (any(input$keep)) {
      input$x <- ab_convert(input$x, input$cohort, model$representation,
                           model$references, model$reference_cohort)
    }
    return(list(ids = input$ids[input$keep], clinical = input$clinical, molecular = input$x))
  }
  input <- survival_measurements(model, x, data)
  molecular <- input$molecular[input$keep, , drop = FALSE]
  colnames(molecular) <- model$features
  list(ids = input$ids[input$keep], clinical = input$clinical[input$keep, , drop = FALSE],
       molecular = molecular)
}

shap_linear <- function(x, background, beta) {
  x <- x[, names(beta), drop = FALSE]
  if (!length(beta)) return(list(values = x, shap = x, baseline = 0))
  center <- colMeans(background[, names(beta), drop = FALSE])
  list(values = x, shap = sweep(sweep(x, 2L, center, "-"), 2L, beta, "*"),
       baseline = sum(center * beta))
}

shap_clinical_labels <- function(columns, model) {
  field <- as.integer(sub("^clinical_([0-9]+)_[0-9]+$", "\\1", columns))
  level <- as.integer(sub("^clinical_[0-9]+_([0-9]+)$", "\\1", columns)) + 1L
  vapply(seq_along(columns), function(i) {
    name <- model$columns$clinical[field[i]]
    levels <- model$schema[[name]]
    if (is.null(levels)) name else paste(name, "=", levels[level[i]])
  }, character(1))
}

explain_survival <- function(object, x, data, background, max_samples = 64L,
                             background_size = 32L, seed = 1L) {
  if (inherits(object, "panmod_ab")) object <- object$model
  ab_model <- inherits(object, "panmod_ab_model")
  if (!ab_model && !inherits(object, "panmod_model")) {
    stop("Provide a saved model from fit_survival() or fit_ab_survival().", call. = FALSE)
  }
  if (!is.list(background) || is.null(background$expression) || !is.data.frame(background$data)) {
    stop("Provide background as a list of expression and data.", call. = FALSE)
  }
  for (limit in list(max_samples, background_size)) {
    if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) || limit < 1 || limit != floor(limit)) {
      stop("Use a positive whole number or Inf for each sample limit.", call. = FALSE)
    }
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("Provide a nonnegative integer seed.", call. = FALSE)
  }
  target <- shap_measurements(object, x, data)
  reference <- shap_measurements(object, background$expression, background$data)
  if (!length(target$ids) || !length(reference$ids)) {
    stop("SHAP requires complete predictors in the target and background.", call. = FALSE)
  }
  indices <- withr::with_seed(seed, list(
    target = sort(sample.int(length(target$ids), min(length(target$ids), max_samples))),
    reference = sort(sample.int(length(reference$ids), min(length(reference$ids), background_size)))
  ))
  ids <- target$ids[indices$target]
  molecular <- target$molecular[indices$target, , drop = FALSE]
  molecular_bg <- reference$molecular[indices$reference, , drop = FALSE]
  clinical <- target$clinical[indices$target, , drop = FALSE]
  clinical_bg <- reference$clinical[indices$reference, , drop = FALSE]
  if (ab_model) {
    clinical_beta <- object$clinical
    molecular_beta <- object$beta
  } else {
    beta <- object$coefficients[[object$selected]]
    clinical_beta <- beta[names(beta) %in% object$clinical_columns]
    molecular_beta <- beta[!names(beta) %in% object$clinical_columns]
    names(molecular_beta) <- object$features[as.integer(sub("^expression_", "", names(molecular_beta)))]
  }
  clinical_beta <- clinical_beta[clinical_beta != 0]
  clinical_part <- shap_linear(clinical, clinical_bg, clinical_beta)
  clinical_names <- shap_clinical_labels(names(clinical_beta), object)
  colnames(clinical_part$shap) <- colnames(clinical_part$values) <- clinical_names

  method <- "Exact additive SHAP"
  converged <- rep(TRUE, length(ids))
  if (is.null(object$native)) {
    molecular_part <- shap_linear(molecular, molecular_bg, molecular_beta[molecular_beta != 0])
  } else {
    features <- object$native$features
    values <- molecular[, features, drop = FALSE]
    bg <- molecular_bg[, features, drop = FALSE]
    score <- function(model, X) ab_molecular_score(model, as.matrix(X))
    if (ncol(values) == 1L) {
      center <- mean(score(object, bg))
      terms <- matrix(score(object, values) - center, ncol = 1L, dimnames = dimnames(values))
      molecular_part <- list(values = values, shap = terms, baseline = center)
    } else {
      if (!requireNamespace("kernelshap", quietly = TRUE)) {
        stop("Install kernelshap for SHAP with native survival learners.", call. = FALSE)
      }
      kernel <- kernelshap::kernelshap(object, values, bg_X = bg, pred_fun = score,
                                       hybrid_degree = 1L, seed = seed, verbose = FALSE)
      method <- if (isTRUE(kernel$exact)) "Exact Kernel SHAP" else "Hybrid Kernel SHAP"
      molecular_part <- list(values = values, shap = kernel$S, baseline = as.numeric(kernel$baseline))
      if (!is.null(kernel$converged)) converged <- kernel$converged
    }
  }
  contributions <- cbind(molecular_part$shap, clinical_part$shap)
  values <- cbind(molecular_part$values, clinical_part$values)
  if (!ncol(contributions)) stop("The fitted score has no nonzero terms to explain.", call. = FALSE)
  names <- make.unique(colnames(values))
  dimnames(contributions) <- dimnames(values) <- list(ids, names)
  baseline <- molecular_part$baseline + clinical_part$baseline
  predictions <- predict(object, x, data)
  risk <- stats::setNames(predictions$risk_score[match(ids, predictions$sample_id)], ids)
  error <- max(abs(risk - (baseline + rowSums(contributions))))
  if (!is.finite(error) || error > 1e-7 * max(1, abs(risk))) {
    stop("SHAP contributions could not reconstruct the frozen model score.", call. = FALSE)
  }
  importance <- data.frame(feature = names, mean_absolute_shap = colMeans(abs(contributions)),
                           row.names = NULL)
  importance <- importance[order(-importance$mean_absolute_shap), , drop = FALSE]
  structure(list(values = values, shap = contributions, prediction = risk, baseline = baseline,
                 importance = importance, method = method, converged = converged,
                 background_samples = length(indices$reference), reconstruction_error = error),
            class = "panmod_shap")
}

plot_shap <- function(object, top = 12L, palette = "lagoon") {
  if (!inherits(object, "panmod_shap")) stop("Provide an explain_survival() result.", call. = FALSE)
  if (!is.numeric(top) || length(top) != 1L || !is.finite(top) || top < 1 || top != floor(top)) {
    stop("top must be a positive whole number.", call. = FALSE)
  }
  terms <- utils::head(object$importance$feature, top)
  frame <- do.call(rbind, lapply(terms, function(term) {
    x <- object$values[, term]
    data.frame(feature = term, contribution = object$shap[, term],
               value = (rank(x, ties.method = "average") - .5) / length(x))
  }))
  frame$feature <- factor(frame$feature, levels = rev(terms))
  colours <- resolve_palette(palette)$diverging
  ggplot2::ggplot(frame, ggplot2::aes(.data$contribution, .data$feature)) +
    ggplot2::geom_vline(xintercept = 0, colour = "#98AAB1", linewidth = .37) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$value),
                        position = ggplot2::position_jitter(width = 0, height = .18, seed = 17L),
                        size = 1.45, alpha = .79) +
    ggplot2::scale_colour_gradientn(colours = colours, limits = c(0, 1),
                                    breaks = c(0, 1), labels = c("Low", "High"), name = "Feature value") +
    ggplot2::labs(x = "SHAP value (risk-score units)", y = NULL) + panmod_theme() +
    ggplot2::theme(legend.position = "bottom", panel.grid.major.x = ggplot2::element_blank())
}
