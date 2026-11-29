feature_assay <- function(x) {
  if (inherits(x, "panmod_scores")) {
    if (x$unit == "cell") {
      stop("Use aggregate_scores() to get one column per patient before fitting a survival model.",
           call. = FALSE)
    }
    x <- x$scores
  }
  check_assay(x, allow_missing = TRUE)
}

score_signature <- function(x, features) {
  if (!inherits(x, "panmod_scores")) return(NULL)
  list(method = x$method, unit = x$unit, max_rank = x$max_rank,
       background = x$background,
       measured = lapply(x$measured[features], sort, method = "radix"))
}

require_columns <- function(data, columns) {
  if (!is.data.frame(data) || anyDuplicated(names(data))) {
    stop("Supply a metadata data frame with unique column names.", call. = FALSE)
  }
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop("Metadata columns are missing: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}

align_model_inputs <- function(x, data, features, columns) {
  require_columns(data, c(columns$id, columns$clinical))
  ids <- as.character(data[[columns$id]])
  if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop("Metadata needs one row per patient and unique sample IDs.", call. = FALSE)
  }
  if (!all(features %in% rownames(x))) {
    stop("Missing molecular features: ", paste(setdiff(features, rownames(x)), collapse = ", "), call. = FALSE)
  }
  molecular <- t(as.matrix(x[features, , drop = FALSE]))[match(ids, colnames(x)), , drop = FALSE]
  rownames(molecular) <- ids
  colnames(molecular) <- paste0("expression_", seq_along(features))
  list(ids = ids, molecular = molecular)
}

clinical_inputs <- function(data, names) {
  result <- data[names]
  for (name in names) {
    x <- result[[name]]
    if (is.numeric(x) || is.logical(x)) {
      x <- as.numeric(x)
      x[!is.finite(x)] <- NA_real_
    } else if (is.character(x) || is.factor(x)) {
      x <- trimws(as.character(x))
      x[!nzchar(x)] <- NA_character_
    } else {
      stop("Use numeric or categorical clinical variables. Check ", name, ".", call. = FALSE)
    }
    result[[name]] <- x
  }
  result
}

clinical_design <- function(data, schema) {
  out <- matrix(numeric(), nrow(data), 0L)
  for (i in seq_along(schema)) {
    name <- names(schema)[i]
    values <- data[[name]]
    levels <- schema[[i]]
    if (is.null(levels)) {
      if (!is.numeric(values)) stop("Expected a numeric column: ", name, call. = FALSE)
      block <- matrix(values, ncol = 1L)
    } else {
      invalid <- setdiff(unique(values[!is.na(values)]), levels)
      if (length(invalid)) {
        stop("New levels in ", name, ": ", paste(invalid, collapse = ", "), call. = FALSE)
      }
      block <- outer(values, levels[-1L], "==") * 1
    }
    if (ncol(block)) {
      colnames(block) <- paste0("clinical_", i, "_", seq_len(ncol(block)))
      out <- cbind(out, block)
    }
  }
  out
}

survival_outcomes <- function(data, columns, horizon) {
  require_columns(data, c(columns$time, columns$event))
  time <- data[[columns$time]]
  event <- data[[columns$event]]
  if (!is.numeric(time) || any(is.infinite(time)) || any(time <= 0, na.rm = TRUE) ||
      (!is.numeric(event) && !is.logical(event)) || !all(event[!is.na(event)] %in% 0:1)) {
    stop("Use positive follow-up times and event codes 0 or 1.", call. = FALSE)
  }
  list(time = pmin(time, horizon), event = as.integer(event == 1 & time <= horizon),
       complete = !is.na(time) & !is.na(event))
}

assessment_groups <- function(data, cohort, default) {
  if (is.null(cohort)) return(rep(default, nrow(data)))
  require_columns(data, cohort)
  groups <- trimws(as.character(data[[cohort]]))
  if (anyNA(groups) || any(!nzchar(groups))) stop("Cohort labels must be present.", call. = FALSE)
  groups
}

development_folds <- function(events, cohorts, folds, seed) {
  if (length(unique(cohorts)) >= 3L && all(table(cohorts) >= 3L)) {
    by_cohort <- match(cohorts, unique(cohorts))
    cohort_events <- as.numeric(rowsum(events, by_cohort, reorder = FALSE))
    if (all(cohort_events >= 3L)) return(list(ids = by_cohort, grouping = "cohort"))
  }
  k <- min(folds, sum(events), floor(length(events) / 2L))
  if (k < 3L) stop("Cross-validation requires at least three observed development events.", call. = FALSE)
  seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  previous_seed <- if (seed_exists) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (seed_exists) assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(list = ".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(seed)
  ids <- integer(length(events))
  for (status in 0:1) {
    rows <- which(events == status)
    ids[rows[sample.int(length(rows))]] <- rep(seq_len(k), length.out = length(rows))
  }
  list(ids = ids, grouping = "patient")
}

fit_survival <- function(x, data, horizon, clinical = character(), features = NULL,
                         id = "sample_id", time = "time", event = "event", cohort = NULL,
                         methods = c("ridge", "lasso", "elastic_net"), folds = 5L, seed = 1L) {
  if (length(horizon) != 1L || !is.numeric(horizon) || !is.finite(horizon) || horizon <= 0) {
    stop("horizon must be a positive number in the same units as follow-up.", call. = FALSE)
  }
  if (!is.numeric(folds) || length(folds) != 1L || !is.finite(folds) ||
      folds < 3L || folds > .Machine$integer.max || folds != floor(folds)) {
    stop("folds must be an integer of at least three.", call. = FALSE)
  }
  if (!is.character(clinical) || anyNA(clinical) || anyDuplicated(clinical) ||
      length(intersect(clinical, c(id, time, event, cohort)))) {
    stop("Choose clinical predictors distinct from patient ID, outcomes and cohort labels.", call. = FALSE)
  }
  alpha <- c(ridge = 0, lasso = 1, elastic_net = .5)
  if (!length(methods) || anyDuplicated(methods) || !all(methods %in% names(alpha))) {
    stop("Choose ridge, lasso and/or elastic_net.", call. = FALSE)
  }
  columns <- list(id = id, time = time, event = event, cohort = cohort, clinical = clinical)
  assay <- feature_assay(x)
  if (is.null(features)) features <- rownames(assay)
  if (!is.character(features) || !length(features) || anyNA(features) || anyDuplicated(features)) {
    stop("Select at least one distinct molecular feature.", call. = FALSE)
  }
  joined <- align_model_inputs(assay, data, features, columns)
  outcome <- survival_outcomes(data, columns, horizon)
  cohorts <- assessment_groups(data, cohort, "Development")
  raw_clinical <- clinical_inputs(data, clinical)
  include <- outcome$complete & stats::complete.cases(joined$molecular) &
    stats::complete.cases(raw_clinical)
  biological <- joined$molecular[include, , drop = FALSE]
  if (sum(include) < 6L || sum(outcome$event[include]) < 3L) {
    stop("Too few complete development patients or events for Cox cross-validation.", call. = FALSE)
  }
  if (!any(apply(biological, 2L, stats::var) > 0)) {
    stop("At least one molecular feature must vary in development data.", call. = FALSE)
  }
  raw_clinical <- raw_clinical[include, , drop = FALSE]
  schema <- lapply(raw_clinical, function(value) {
    if (is.numeric(value)) NULL else sort(unique(value), method = "radix")
  })
  clinical_matrix <- clinical_design(raw_clinical, schema)
  clinical_columns <- colnames(clinical_matrix)
  if (ncol(clinical_matrix)) {
    qr_design <- qr(scale(clinical_matrix, center = TRUE, scale = FALSE))
    clinical_columns <- clinical_columns[sort(qr_design$pivot[seq_len(qr_design$rank)])]
    clinical_matrix <- clinical_matrix[, clinical_columns, drop = FALSE]
  }
  target <- survival::Surv(outcome$time[include], outcome$event[include])
  clinical_coefficients <- if (ncol(clinical_matrix)) {
    unname(stats::coef(survival::coxph(target ~ clinical_matrix, ties = "breslow")))
  } else numeric()
  if (any(!is.finite(clinical_coefficients))) stop("Clinical Cox fit did not yield finite coefficients.", call. = FALSE)
  design <- cbind(clinical_matrix, biological)
  used_design <- colnames(design)
  if (ncol(design) == 1L) {
    # glmnet requires two columns. A fixed zero column cannot affect predictions.
    design <- cbind(design, padding = rep(0, nrow(design)))
  }
  penalty <- c(rep(0, ncol(clinical_matrix)), rep(1, ncol(design) - ncol(clinical_matrix)))
  cv <- development_folds(outcome$event[include], cohorts[include], as.integer(folds), seed)
  fit_args <- list(x = design, y = target, family = "cox", penalty.factor = penalty,
                   foldid = cv$ids, type.measure = "deviance", grouped = cv$grouping != "cohort")
  if ("cox.ties" %in% names(formals(glmnet::glmnet))) fit_args$cox.ties <- "breslow"
  candidates <- data.frame(model = methods, lambda = NA_real_, cv_deviance = NA_real_,
                           error = NA_character_)
  coefficients <- list()
  for (i in seq_along(methods)) {
    method <- methods[i]
    result <- tryCatch({
      fit <- do.call(glmnet::cv.glmnet, c(fit_args, list(alpha = alpha[[method]])))
      loss <- fit$cvm[match(fit$lambda.min, fit$lambda)]
      b <- as.matrix(stats::coef(fit, s = "lambda.min"))[used_design, , drop = FALSE]
      if (length(loss) != 1L || !is.finite(loss) || any(!is.finite(b))) {
        stop("No finite CV loss and coefficients.")
      }
      list(lambda = fit$lambda.min, loss = loss, b = stats::setNames(as.numeric(b), used_design))
    }, error = function(e) e)
    if (inherits(result, "error")) {
      candidates$error[i] <- conditionMessage(result)
      next
    }
    candidates$lambda[i] <- result$lambda
    candidates$cv_deviance[i] <- result$loss
    coefficients[[method]] <- result$b
  }
  if (!length(coefficients)) {
    stop("No evaluable Cox fit. ", paste(unique(candidates$error), collapse = " "), call. = FALSE)
  }
  if (anyNA(candidates$cv_deviance)) {
    warning("Some Cox candidates could not be fitted. See the model's candidates table.", call. = FALSE)
  }
  chosen <- candidates$model[which.min(candidates$cv_deviance)]
  risk <- drop(design[, used_design, drop = FALSE] %*% coefficients[[chosen]])
  structure(list(columns = columns, horizon = horizon, features = features, selected = chosen,
                 score_signature = score_signature(x, features), schema = schema,
                 clinical_columns = clinical_columns, clinical_coefficients = clinical_coefficients,
                 candidates = candidates, coefficients = coefficients, cv_grouping = cv$grouping,
                 development = data.frame(sample_id = joined$ids[include], cohort = cohorts[include],
                                          fold = cv$ids, event = outcome$event[include]),
                 excluded = joined$ids[!include], cutoff = stats::median(risk)),
            class = "panmod_model")
}

survival_measurements <- function(model, x, data) {
  expected <- model$score_signature
  if (!identical(score_signature(x, model$features), expected)) {
    stop("Score method, background and measured signature genes must match development. ",
         "Use the saved scoring background for held-out data.", call. = FALSE)
  }
  joined <- align_model_inputs(feature_assay(x), data, model$features, model$columns)
  clinical_data <- clinical_inputs(data, model$columns$clinical)
  clinical <- clinical_design(clinical_data, model$schema)[, model$clinical_columns, drop = FALSE]
  complete_clinical <- stats::complete.cases(clinical_data)
  list(ids = joined$ids, molecular = joined$molecular, clinical = clinical,
       keep = complete_clinical & stats::complete.cases(joined$molecular))
}

model_predictions <- function(model, x, data) {
  input <- survival_measurements(model, x, data)
  clinical <- input$clinical
  complete <- input$keep
  baseline <- rep(NA_real_, length(input$ids))
  baseline[complete] <- if (ncol(clinical)) {
    drop(clinical[complete, , drop = FALSE] %*% model$clinical_coefficients)
  } else 0
  design <- cbind(clinical, input$molecular)
  lp <- matrix(NA_real_, length(input$ids), length(model$coefficients),
               dimnames = list(input$ids, names(model$coefficients)))
  for (name in names(model$coefficients)) {
    lp[complete, name] <- drop(design[complete, , drop = FALSE] %*% model$coefficients[[name]])
  }
  cbind(data.frame(sample_id = input$ids, clinical = baseline), as.data.frame(lp))
}

predict.panmod_model <- function(object, newdata, data, ...) {
  predictions <- model_predictions(object, newdata, data)
  predictions$risk_score <- predictions[[object$selected]]
  predictions$risk_group <- ifelse(predictions$risk_score > object$cutoff, "Higher", "Lower")
  predictions
}

# The time-dependent ROC uses censoring weights calculated in the assessment cohort.
roc_weights <- function(time, event, horizon) {
  cases <- event == 1L
  controls <- !cases & time == horizon
  censored <- !cases & !controls
  times <- sort(unique(time[censored]))
  remaining <- length(time) - findInterval(times, sort(time), left.open = TRUE)
  n_censored <- tabulate(match(time[censored], times), nbins = length(times))
  available <- c(1, cumprod(1 - n_censored/remaining))[
    findInterval(time, times, left.open = TRUE) + 1L
  ]
  weights <- matrix(0, length(time), 2L)
  if (any(available[cases | controls] <= 0)) return(weights)
  weights[cases, 1L] <- 1 / available[cases]
  weights[controls, 2L] <- 1 / available[controls]
  weights
}

roc_points <- function(score, weights) {
  totals <- colSums(weights)
  if (any(totals <= 0)) return(data.frame(fpr = numeric(), tpr = numeric()))
  index <- order(score, decreasing = TRUE)
  level <- cumsum(c(TRUE, diff(score[index]) != 0))
  steps <- rowsum(weights[index, , drop = FALSE], level, reorder = FALSE)
  data.frame(fpr = c(0, cumsum(steps[, 2L])/totals[2L]), tpr = c(0, cumsum(steps[, 1L])/totals[1L]))
}

roc_auc <- function(curve) {
  if (!nrow(curve)) return(NA_real_)
  sum(diff(curve$fpr) * (curve$tpr[-1L] + utils::head(curve$tpr, -1L)) / 2)
}

harrell_c <- function(target, score) {
  if (length(score) < 2L || !any(target[, "status"] == 1L)) return(NA_real_)
  value <- survival::concordancefit(target, score, reverse = TRUE, std.err = FALSE)$concordance
  if (is.finite(value)) value else NA_real_
}

evaluate_survival <- function(object, x, data, cohort = object$columns$cohort,
                              assessment = c("held_out", "apparent")) {
  ab_model <- inherits(object, "panmod_ab_model")
  if (!ab_model && !inherits(object, "panmod_model")) {
    stop("Provide a model from fit_survival() or fit_ab_survival().", call. = FALSE)
  }
  if (ab_model && missing(cohort) && !is.null(cohort) && !cohort %in% names(data)) cohort <- NULL
  assessment <- match.arg(assessment)
  predictions <- predict(object, x, data)
  if (assessment == "held_out") {
    development_ids <- if (ab_model) object$development_ids else object$development$sample_id
    if (is.null(development_ids)) {
      stop("This saved model lacks development IDs. Use assessment = 'apparent' or refit with the current package.",
           call. = FALSE)
    }
    if (any(predictions$sample_id %in% development_ids)) {
      stop("Assessment includes development IDs. Use unique IDs and held-out patients or select apparent assessment.",
           call. = FALSE)
    }
  }
  outcome <- survival_outcomes(data, object$columns, object$horizon)
  groups <- assessment_groups(data, cohort, "Assessment")
  include <- outcome$complete & is.finite(predictions$risk_score)
  if (!any(include)) stop("No patients have both a prediction and an observed outcome.", call. = FALSE)
  predictions$cohort <- groups
  predictions$time <- outcome$time
  predictions$event <- outcome$event
  predictions$evaluable <- include
  if (ab_model) {
    predictions$combined <- predictions$risk_score
    return(survival_evaluation(predictions, c("clinical", "combined"), "combined", object$cutoff,
                               object$horizon, if (length(object$baseline)) "Clinical Cox" else "Null Cox",
                               assessment))
  }
  models <- c("clinical", names(object$coefficients))
  survival_evaluation(predictions, models, object$selected, object$cutoff, object$horizon,
                      if (length(object$clinical_columns)) "Clinical Cox" else "Null Cox",
                      assessment)
}

survival_evaluation <- function(predictions, models, selected, cutoff, horizon, baseline_label, assessment) {
  groups <- predictions$cohort
  metrics <- list()
  curves <- list()
  for (group in unique(groups)) {
    population <- groups == group
    rows <- which(population & predictions$evaluable)
    target <- if (length(rows)) survival::Surv(predictions$time[rows], predictions$event[rows])
    weights <- if (length(rows)) roc_weights(predictions$time[rows], predictions$event[rows], horizon)
    for (name in models) {
      score <- predictions[[name]][rows]
      curve <- if (length(rows)) roc_points(score, weights) else data.frame(fpr = numeric(), tpr = numeric())
      metrics[[length(metrics) + 1L]] <- data.frame(
        cohort = group, model = name, patients = length(rows), enrolled = sum(population),
        events = sum(predictions$event[rows]), auroc = roc_auc(curve), c_index = harrell_c(target, score)
      )
      if (nrow(curve)) {
        curves[[length(curves) + 1L]] <- transform(curve, model = name, cohort = group)
      }
    }
  }
  metrics <- do.call(rbind, metrics)
  baseline <- metrics[metrics$model == "clinical", ]
  matched <- match(metrics$cohort, baseline$cohort)
  metrics$delta_auroc <- metrics$auroc - baseline$auroc[matched]
  metrics$delta_c_index <- metrics$c_index - baseline$c_index[matched]
  structure(list(metrics = metrics, roc = do.call(rbind, curves), predictions = predictions,
                 selected = selected, cutoff = cutoff, horizon = horizon,
                 baseline = baseline_label,
                 assessment = assessment), class = "panmod_evaluation")
}

print.panmod_model <- function(x, ...) {
  cat("Selected", x$selected, "Cox with", nrow(x$development), "development patients.\n")
  cat("Cross-validation by", x$cv_grouping, "with horizon", x$horizon, "\n")
  print(x$candidates, row.names = FALSE)
  invisible(x)
}

print.panmod_evaluation <- function(x, ...) {
  cat(x$assessment, "assessment at horizon", x$horizon, "\n")
  print(x$metrics, row.names = FALSE, digits = 3L)
  invisible(x)
}
