survival_combinations <- function() {
  utils::read.delim(system.file("extdata", "survival_combinations.tsv", package = "panmod", mustWork = TRUE),
                    encoding = "UTF-8", colClasses = "character", check.names = FALSE)
}

ab_capture_fit <- function(expr) {
  warnings <- character()
  value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warnings <<- unique(c(warnings, conditionMessage(w)))
    invokeRestart("muffleWarning")
  }), error = identity)
  list(value = value, warnings = warnings)
}

ab_molecular_score <- function(model, x) {
  if (is.null(model$native)) return(ab_lp(x, model$beta))
  if (!nrow(x)) return(numeric())
  design <- x[, model$native$features, drop = FALSE]
  colnames(design) <- model$native$engine$input_genes
  raw <- predict_native(model$native$engine, design)
  calibration <- model$native$calibration
  calibration[["coefficient"]] * (raw - calibration[["center"]]) / calibration[["scale"]]
}

ab_combination_search <- function(recipes, x, feature_order, representation, max_features,
                                  fit_outcome, joined_rows, clinical_x, clinical_outcome,
                                  clinical_groups, metric_a, seed, workers) {
  variable <- vapply(feature_order, function(gene) diff(range(x[, gene])) > 0, logical(1))
  pool <- utils::head(feature_order[variable], min(max_features, sum(variable)))
  if (!length(pool)) stop("A has no nonconstant molecular predictors.", call. = FALSE)
  design <- x[, pool, drop = FALSE]
  colnames(design) <- paste0("x", seq_along(pool))
  train <- data.frame(time_days = fit_outcome$time, event = fit_outcome$event)
  folds <- withr::with_seed(seed, folds_for(train$event, min(5L, nrow(train)), seed))
  fit_engine <- function(learner, indices) {
    withr::with_seed(seed, withr::with_options(list(rf.cores = 1L),
      fit_native(learner, design[, indices, drop = FALSE], train, seed = seed, folds = folds)))
  }
  run_jobs <- function(jobs, fit) {
    if (length(jobs) > 1L && workers > 1L && .Platform$OS.type == "unix") {
      parallel::mclapply(jobs, fit, mc.cores = min(workers, length(jobs)))
    } else lapply(jobs, fit)
  }

  selectors <- setdiff(unique(recipes$selector), "None")
  screened <- stats::setNames(run_jobs(selectors, function(selector) {
    ab_capture_fit(fit_engine(selector, seq_along(pool)))
  }), selectors)
  get_features <- function(selector) {
    if (selector == "None") return(seq_along(pool))
    screen <- screened[[selector]]
    if (inherits(screen, "try-error") || is.null(screen)) return(integer())
    fitted <- screen$value
    if (inherits(fitted, "error")) return(integer())
    which(colnames(design) %in% selector_genes(fitted))
  }
  inputs <- lapply(recipes$selector, get_features)
  keys <- paste(recipes$learner, vapply(inputs, paste, character(1), collapse = ","), sep = "|")
  first_fit <- which(lengths(inputs) > 0L & !duplicated(keys))

  fit_recipe <- function(i) {
    features <- inputs[[i]]
    learner <- recipes$learner[i]
    ab_capture_fit({
      engine <- if (identical(features, seq_along(pool)) && learner %in% selectors) {
        reuse <- screened[[learner]]
        if (length(reuse$warnings)) warning(paste(reuse$warnings, collapse = " | "), call. = FALSE)
        if (inherits(reuse$value, "error")) stop(reuse$value)
        reuse$value
      } else fit_engine(learner, features)
      if (!length(engine$used_genes)) stop("Learner retained no molecular predictors.")
      raw <- predict_native(engine, design[joined_rows, , drop = FALSE])
      spread <- stats::sd(raw)
      if (!is.finite(spread) || spread <= 0) stop("Learner returned a constant molecular score.")
      centered <- (raw - mean(raw)) / spread
      joint <- ab_clinical_fit(cbind(clinical_x, .molecular = centered), clinical_outcome, clinical_groups)
      coefficients <- stats::coef(joint)
      multiplier <- unname(coefficients[[".molecular"]])
      clinical <- coefficients[names(coefficients) != ".molecular"]
      score <- ab_lp(clinical_x, clinical) + multiplier * centered
      native <- list(engine = engine, features = pool[features],
                     calibration = c(center = mean(raw), scale = spread, coefficient = multiplier))
      list(native = native, clinical = clinical, beta = numeric(), cutoff = stats::median(score),
           a = score, metrics = ab_metrics(score, metric_a))
    })
  }
  attempts <- run_jobs(first_fit, fit_recipe)

  search <- data.frame(config_id = match(recipes$id, survival_combinations()$id), method = recipes$id,
                       model = recipes$model, selector = recipes$selector, learner = recipes$learner,
                       representation = representation, family = "survival", gene_count = lengths(inputs),
                       candidate_count = length(pool), alpha = NA_real_, position = NA_integer_,
                       lambda = NA_real_, retained = NA_integer_, a_auroc = NA_real_, a_c_index = NA_real_,
                       status = "No selected predictors", warning = "", stringsAsFactors = FALSE)
  search$selected_features <- vapply(inputs, function(i) paste(pool[i], collapse = ";"), character(1))
  search$learner_features <- rep("", nrow(search))
  search$fit_id <- search$method[first_fit][match(keys, keys[first_fit])]
  models <- vector("list", nrow(search))
  for (i in seq_len(nrow(search))) {
    screen <- screened[[recipes$selector[i]]]
    if (recipes$selector[i] %in% selectors && (inherits(screen, "try-error") || is.null(screen))) {
      search$status[i] <- "Selector worker did not return a fit"
      next
    }
    warnings <- screen$warnings
    if (inherits(screen$value, "error")) search$status[i] <- paste("Selector:", conditionMessage(screen$value))
    match_fit <- match(keys[i], keys[first_fit])
    if (!is.na(match_fit)) {
      attempt <- attempts[[match_fit]]
      if (inherits(attempt, "try-error") || is.null(attempt)) {
        search$status[i] <- "Learner worker did not return a fit"
      } else {
        warnings <- c(warnings, attempt$warnings)
        fitted <- attempt$value
        if (inherits(fitted, "error")) {
          search$status[i] <- paste("Learner:", conditionMessage(fitted))
        } else {
          models[[i]] <- fitted
          engine <- fitted$native$engine
          search$retained[i] <- length(engine$used_genes)
          search$learner_features[i] <- paste(pool[match(engine$used_genes, colnames(design))], collapse = ";")
          if (!is.null(engine$details$alpha)) search$alpha[i] <- engine$details$alpha
          if (!is.null(engine$details$lambda)) search$lambda[i] <- engine$details$lambda
          search$a_auroc[i] <- fitted$metrics[["auroc"]]
          search$a_c_index[i] <- fitted$metrics[["c_index"]]
          search$status[i] <- "scored"
        }
      }
    }
    search$warning[i] <- paste(unique(warnings), collapse = " | ")
  }
  list(search = search, models = models, pool = pool)
}
