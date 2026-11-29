ab_clinical_fit <- function(x, outcome, groups, gene_score = NULL) {
  Surv <- survival::Surv
  strata <- survival::strata
  data <- data.frame(.time = outcome$time, .event = outcome$event, .cohort = groups, x,
                     check.names = FALSE)
  terms <- c(colnames(x), "strata(.cohort)")
  if (!is.null(gene_score)) {
    data$.gene_score <- gene_score
    terms <- c(terms, "offset(.gene_score)")
  }
  formula <- stats::reformulate(terms, response = "Surv(.time, .event)")
  fit <- survival::coxph(formula, data = data, ties = "breslow")
  if (any(!is.finite(stats::coef(fit)))) stop("The clinical Cox coefficients are non-finite.")
  fit
}

ab_design <- function(data, fields, rows, groups) {
  input <- clinical_inputs(data, fields)[rows, , drop = FALSE]
  schema <- lapply(input, function(x) if (is.numeric(x)) NULL else sort(unique(x)))
  x <- clinical_design(input, schema)
  if (ncol(x)) {
    strata <- match(groups, unique(groups))
    centres <- rowsum(x, strata, reorder = FALSE) / tabulate(strata)
    rank <- qr(x - centres[strata, , drop = FALSE])
    x <- x[, sort(rank$pivot[seq_len(rank$rank)]), drop = FALSE]
  }
  list(x = x, schema = schema, columns = colnames(x))
}

ab_outcome_rows <- function(outcome, rows) {
  list(time = outcome$time[rows], event = outcome$event[rows])
}

ab_lp <- function(x, coefficients) {
  if (!length(coefficients)) return(numeric(nrow(x)))
  drop(x[, names(coefficients), drop = FALSE] %*% coefficients)
}

ab_rank_codes <- function(x) {
  size <- ncol(x)
  ranks <- vapply(seq_len(nrow(x)), function(i) rank(x[i, ], ties.method = "average"), numeric(size))
  matrix(2 * ranks - 1, nrow = nrow(x), byrow = TRUE, dimnames = dimnames(x))
}

ab_convert <- function(x, cohorts, representation, references, reference_cohort) {
  if (representation == "as_is") return(x)
  codes <- ab_rank_codes(x)
  if (representation == "sample_rank") return(codes / (2 * ncol(x)))
  reference <- function(query, template) {
    values <- vapply(colnames(query), function(gene) {
      ref <- template[, gene]
      left <- findInterval(query[, gene], ref, left.open = TRUE)
      right <- findInterval(query[, gene], ref)
      p <- ((left + right) / 2 + .5) / (length(ref) + 1)
      stats::qnorm(pmin(pmax(p, .02), .98))
    }, numeric(nrow(query)))
    matrix(values, nrow = nrow(query), dimnames = dimnames(query))
  }
  common <- reference(codes, references[[reference_cohort]])
  if (representation == "study_reference") {
    for (study in intersect(unique(cohorts), names(references))) {
      rows <- cohorts == study
      common[rows, ] <- reference(codes[rows, , drop = FALSE], references[[study]])
    }
  }
  common
}

ab_rank_features <- function(x, residual, groups, events) {
  association <- function(i) {
    z <- scale(x[i, , drop = FALSE])
    z[!is.finite(z)] <- 0
    drop(crossprod(z, residual[i])) / sqrt(sum(events[i]))
  }
  rows <- split(seq_len(nrow(x)), groups)
  rows <- Filter(function(i) sum(events[i]) >= 3L, rows)
  if (!length(rows)) rows <- list(seq_len(nrow(x)))
  signals <- do.call(cbind, lapply(rows, association))
  avg <- rowMeans(signals)
  strength <- abs(avg) * rowMeans(signals * sign(avg) > 0)
  colnames(x)[order(strength, decreasing = TRUE)]
}

ab_path <- function(x, screen, outcome, groups, weights, family, alpha, path_length) {
  x <- cbind(screen, x)
  penalty <- rep(1, ncol(x))
  penalty[seq_len(ncol(screen))] <- 0
  if (family == "cox") {
    target <- glmnet::stratifySurv(survival::Surv(outcome$time, outcome$event), groups)
    args <- list(y = target, family = "cox")
    if ("cox.ties" %in% names(formals(glmnet::glmnet))) args$cox.ties <- "breslow"
  } else {
    if (length(unique(outcome$event[weights > 0])) < 2L) stop("The horizon has no weighted cases or controls.")
    strata_matrix <- stats::model.matrix(~ groups - 1L)
    colnames(strata_matrix) <- levels(groups)
    x <- cbind(strata_matrix, x)
    penalty <- c(rep(0, ncol(strata_matrix)), penalty)
    args <- list(y = outcome$event, weights = weights, family = "binomial", intercept = FALSE)
  }
  if (ncol(x) == 1L) {
    x <- cbind(x, .padding = rep(0, nrow(x)))
    penalty <- c(penalty, 1)
  }
  if ("control" %in% names(formals(glmnet::glmnet))) {
    args$control <- list(fdev = 0, devmax = 1, maxit = 100000L)
  }
  do.call(glmnet::glmnet, c(args, list(x = x, alpha = alpha, penalty.factor = penalty,
                                      nlambda = path_length, lambda.min.ratio = .025,
                                      standardize = TRUE)))
}

ab_metric_data <- function(outcome, horizon) {
  list(target = survival::Surv(outcome$time, outcome$event),
       weights = roc_weights(outcome$time, outcome$event, horizon))
}

ab_metrics <- function(score, input) {
  c(auroc = roc_auc(roc_points(score, input$weights)), c_index = harrell_c(input$target, score))
}

ab_genes <- function(x, y, features, gene_sets) {
  if (!is.null(gene_sets)) {
    genes <- unique(unlist(validate_sets(gene_sets), use.names = FALSE))
    features <- if (is.null(features)) genes else intersect(features, genes)
  }
  if (is.null(features)) features <- rownames(x)
  if (!is.character(features) || !length(features) || anyNA(features) || anyDuplicated(features)) {
    stop("Select at least one distinct molecular feature.", call. = FALSE)
  }
  a <- features %in% rownames(x)
  b <- if (is.null(y)) rep(NA, length(features)) else features %in% rownames(y)
  data.frame(feature = features, in_A = a, in_B = b, used = if (is.null(y)) a else a & b)
}

ab_score_input <- function(x, data, features, columns) {
  joined <- align_model_inputs(x, data, features, columns)
  colnames(joined$molecular) <- features
  if (!is.null(columns$cohort) && columns$cohort %in% names(data)) {
    joined$cohort <- assessment_groups(data, columns$cohort, "B")
  } else {
    joined$cohort <- rep("B", nrow(data))
  }
  joined
}

ab_measurements <- function(x, data, model) {
  if (!identical(score_signature(x, model$panel), model$score_signature)) {
    stop("Scoring settings and measured genes must match the fitted model.", call. = FALSE)
  }
  joined <- ab_score_input(feature_assay(x), data, model$panel, model$columns)
  raw <- clinical_inputs(data, model$columns$clinical)
  keep <- stats::complete.cases(joined$molecular) & stats::complete.cases(raw)
  design <- clinical_design(raw[keep, , drop = FALSE], model$schema)
  list(ids = joined$ids, x = joined$molecular[keep, , drop = FALSE], clinical = design,
       cohort = joined$cohort[keep], keep = keep)
}

fit_ab_survival <- function(A, B = NULL, horizon, clinical = character(), screening = setdiff(clinical, stage),
                            features = NULL, gene_sets = NULL, id = "sample_id",
                            time = "time", event = "event", cohort = NULL, stage = NULL,
                            reference_cohort = NULL, representations = NULL,
                            gene_counts = c(24, 120, Inf), alpha = c(0, .4, 1),
                            lambda_positions = seq(3L, 27L, 3L), path_length = 30L,
                            families = c("cox", "logistic"),
                            select_by = c("both", "auroc", "c_index"), workers = 1L,
                            methods = NULL, combinations = NULL, combination_features = 48L, seed = 1L) {
  select_by <- match.arg(select_by)
  if (!is.numeric(workers) || length(workers) != 1L || !is.finite(workers) ||
      workers < 1 || workers != floor(workers)) {
    stop("workers must be a positive integer.", call. = FALSE)
  }
  recipes <- NULL
  if (!is.null(combinations)) {
    if (!is.null(methods)) stop("Use combinations or methods to select the search.", call. = FALSE)
    if (!is.numeric(combination_features) || length(combination_features) != 1L ||
        is.na(combination_features) || combination_features < 1 ||
        combination_features != floor(combination_features)) {
      stop("combination_features must be a positive integer or Inf.", call. = FALSE)
    }
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 1 ||
        seed != floor(seed) || seed > .Machine$integer.max) stop("Use a positive integer seed.", call. = FALSE)
    recipes <- survival_combinations()
    if (!identical(combinations, "all")) {
      ids <- choose_labels(combinations, recipes$id, "combination IDs")
      recipes <- recipes[recipes$id %in% ids, , drop = FALSE]
    }
  }
  has_b <- !is.null(B)
  inputs <- if (has_b) list(A, B) else list(A)
  for (source in inputs) {
    if (!is.list(source) || is.null(source$expression) || !is.data.frame(source$data)) {
      stop("Supply A and B as lists with expression and data.", call. = FALSE)
    }
  }
  if (!is.numeric(horizon) || length(horizon) != 1L || !is.finite(horizon) || horizon <= 0) {
    stop("horizon must be a positive number in the follow-up time units.", call. = FALSE)
  }
  field_name <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  identifiers <- list(id, time, event)
  for (name in list(cohort, stage)) {
    if (!is.null(name)) identifiers <- c(identifiers, list(name))
  }
  if (!all(vapply(identifiers, field_name, logical(1))) || anyDuplicated(unlist(identifiers))) {
    stop("Provide distinct column names for patient ID, time, event, cohort and stage.", call. = FALSE)
  }
  fields <- unique(c(clinical, screening, id, time, event, cohort, stage))
  if (!is.character(clinical) || !is.character(screening) || anyNA(fields) || any(!nzchar(fields)) ||
      anyDuplicated(clinical) || anyDuplicated(screening) ||
      length(intersect(c(id, time, event, cohort), c(clinical, screening)))) {
    stop("Choose distinct clinical and screening fields apart from the ID, outcome and cohort.", call. = FALSE)
  }
  require_columns(A$data, fields)
  columns <- list(id = id, time = time, event = event, cohort = cohort, clinical = clinical)
  ax <- feature_assay(A$expression)
  bx <- if (has_b) feature_assay(B$expression)
  if (!is.null(gene_sets)) {
    if (inherits(A$expression, "panmod_scores") || inherits(B$expression, "panmod_scores")) {
      stop("Provide gene expression matrices when supplying gene_sets.", call. = FALSE)
    }
    ax <- normalise_gene_rows(ax)
    if (has_b) bx <- normalise_gene_rows(bx)
    if (!is.null(features)) features <- gene_symbols(features)
  }
  coverage <- ab_genes(ax, bx, features, gene_sets)
  panel <- sort(coverage$feature[coverage$used])
  if (!length(panel)) stop("No requested features are measured in the supplied data.", call. = FALSE)
  signature <- score_signature(A$expression, panel)
  if (has_b && !identical(score_signature(B$expression, panel), signature)) {
    stop("Use the same signature measurements and scoring background in A and B.", call. = FALSE)
  }
  samples <- align_model_inputs(ax, A$data, panel, columns)
  if (has_b) {
    require_columns(B$data, id)
    if (any(samples$ids %in% as.character(B$data[[id]]))) {
      stop("A and B share sample IDs. Use identifiers unique across the two datasets.", call. = FALSE)
    }
  }
  colnames(samples$molecular) <- panel
  groups <- assessment_groups(A$data, cohort, "A")
  outcome <- survival_outcomes(A$data, columns, horizon)
  stages <- if (is.null(stage)) rep("all", nrow(A$data)) else trimws(as.character(A$data[[stage]]))
  screening_kept <- outcome$complete & stats::complete.cases(samples$molecular) &
    stats::complete.cases(clinical_inputs(A$data, screening)) & !is.na(stages) & nzchar(stages)
  rows <- which(screening_kept)
  joined_rows <- which(stats::complete.cases(clinical_inputs(A$data[rows, , drop = FALSE], clinical)))
  if (length(rows) < 3L || !any(outcome$event[rows] == 1L) ||
      length(joined_rows) < 3L || !any(outcome$event[rows[joined_rows]] == 1L)) {
    stop("A needs complete patients and observed events for both fitting steps.", call. = FALSE)
  }
  development <- samples$molecular[rows, , drop = FALSE]
  cohorts <- groups[rows]
  blocks <- factor(paste(cohorts, stages[rows], sep = " / "))
  fit_outcome <- ab_outcome_rows(outcome, rows)
  clinical_outcome <- ab_outcome_rows(fit_outcome, joined_rows)
  clinical_groups <- cohorts[joined_rows]
  screening_design <- ab_design(A$data, screening, rows, blocks)$x
  joined_design <- ab_design(A$data, clinical, rows[joined_rows], clinical_groups)
  residual <- stats::residuals(ab_clinical_fit(screening_design, fit_outcome, blocks), type = "martingale")
  baseline <- stats::coef(ab_clinical_fit(joined_design$x, clinical_outcome, clinical_groups))

  types <- c("sample_rank", "common_reference", "study_reference", "as_is")
  if (is.null(representations)) {
    representations <- if (!is.null(signature) || length(panel) == 1L) "as_is" else {
      types[seq_len(if (length(unique(cohorts)) > 1L) 3L else 2L)]
    }
    if (!is.null(recipes) && "common_reference" %in% representations) representations <- "common_reference"
  }
  if (!length(representations) || anyDuplicated(representations) || !all(representations %in% types)) {
    stop("Choose available expression representations.", call. = FALSE)
  }
  if (!is.null(recipes) && length(representations) != 1L) {
    stop("Choose one shared expression representation for the combination comparison.", call. = FALSE)
  }
  references <- list()
  if (any(representations %in% c("common_reference", "study_reference"))) {
    if (is.null(reference_cohort)) reference_cohort <- names(sort(table(cohorts), decreasing = TRUE))[1L]
    if (length(reference_cohort) != 1L || !reference_cohort %in% cohorts) {
      stop("Choose a reference cohort present among complete patients in A.", call. = FALSE)
    }
    codes <- ab_rank_codes(development)
    reference_rows <- if ("study_reference" %in% representations) split(seq_len(nrow(codes)), cohorts) else {
      stats::setNames(list(which(cohorts == reference_cohort)), reference_cohort)
    }
    references <- lapply(reference_rows, function(i) {
      refs <- vapply(seq_len(ncol(codes)), function(j) sort(codes[i, j]), numeric(length(i)))
      matrix(refs, nrow = length(i), dimnames = list(NULL, panel))
    })
  }
  input <- stats::setNames(lapply(representations, function(type) {
    ab_convert(development, cohorts, type, references, reference_cohort)
  }), representations)
  orders <- lapply(input, ab_rank_features, residual = residual, groups = blocks, events = fit_outcome$event)
  metric_a <- ab_metric_data(clinical_outcome, horizon)
  baseline_a <- ab_metrics(ab_lp(joined_design$x, baseline), metric_a)
  if (!is.null(recipes)) {
    result <- ab_combination_search(recipes, input[[1L]], orders[[1L]], representations, combination_features,
                                    fit_outcome, joined_rows, joined_design$x, clinical_outcome,
                                    clinical_groups, metric_a, as.integer(seed), workers)
    search <- result$search
    fits <- result$models
  } else {
    weights <- numeric(length(rows))
    for (group in unique(cohorts)) {
      i <- which(cohorts == group)
      weights[i] <- rowSums(roc_weights(fit_outcome$time[i], fit_outcome$event[i], horizon))
    }
    if (!is.numeric(gene_counts) || !length(gene_counts) || anyNA(gene_counts) ||
        any(gene_counts < 1 | gene_counts != floor(gene_counts)) ||
        !is.numeric(alpha) || !length(alpha) || any(!is.finite(alpha) | alpha < 0 | alpha > 1) ||
        !length(families) || !all(families %in% c("cox", "logistic")) ||
        !is.numeric(path_length) || length(path_length) != 1L || !is.finite(path_length) ||
        path_length != floor(path_length) || path_length < 2 ||
        !is.numeric(lambda_positions) || !length(lambda_positions) ||
        any(!is.finite(lambda_positions) | lambda_positions < 1 | lambda_positions > path_length |
              lambda_positions != floor(lambda_positions))) {
      stop("Use positive integer gene counts and path positions, and alpha from zero to one.", call. = FALSE)
    }
    grid <- expand.grid(position = sort(unique(lambda_positions)), alpha = sort(unique(alpha)),
                        family = sort(unique(families)), gene_count = sort(unique(pmin(gene_counts, length(panel)))),
                        representation = sort(representations), stringsAsFactors = FALSE,
                        KEEP.OUT.ATTRS = FALSE)
    grid$config_id <- seq_len(nrow(grid))
    penalty <- ifelse(grid$alpha == 0, "ridge", ifelse(grid$alpha == 1, "lasso", "elastic_net"))
    grid$method <- paste(penalty, grid$family, sep = "_")
    if (!is.null(methods)) {
      methods <- choose_labels(methods, unique(grid$method), "methods supported by families and alpha")
      grid <- grid[grid$method %in% methods, , drop = FALSE]
    }
    path_keys <- c("alpha", "family", "gene_count", "representation")
    paths <- split(grid, interaction(grid[path_keys], drop = TRUE))
    fit_path <- function(path) {
      representation <- path$representation[1L]
      genes <- utils::head(orders[[representation]], path$gene_count[1L])
      x <- input[[representation]][, genes, drop = FALSE]
      colnames(x) <- paste0("gene:", genes)
      warnings <- character()
      fit <- tryCatch(withCallingHandlers(
        ab_path(x, screening_design, fit_outcome, blocks, weights, path$family[1L], path$alpha[1L], path_length),
        warning = function(w) {
          warnings <<- unique(c(warnings, conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      ), error = identity)
      path$lambda <- path$a_auroc <- path$a_c_index <- NA_real_
      path$retained <- NA_integer_
      path$status <- if (inherits(fit, "error")) conditionMessage(fit) else "lambda_unavailable"
      path$warning <- paste(warnings, collapse = " | ")
      fitted <- vector("list", nrow(path))
      if (inherits(fit, "error")) return(list(search = path, models = fitted))
      for (j in which(path$position <= length(fit$lambda))) {
        p <- path$position[j]
        beta <- drop(as.matrix(fit$beta[colnames(x), p, drop = FALSE]))
        if (any(!is.finite(beta))) {
          path$status[j] <- "nonfinite_gene_coefficients"
          next
        }
        beta <- stats::setNames(beta, genes)
        beta <- beta[beta != 0]
        path$lambda[j] <- fit$lambda[p]
        path$retained[j] <- length(beta)
        if (!length(beta)) {
          path$status[j] <- "no_retained_features"
          next
        }
        molecular <- ab_lp(input[[representation]][joined_rows, , drop = FALSE], beta)
        joint <- tryCatch(withCallingHandlers(
          ab_clinical_fit(joined_design$x, clinical_outcome, clinical_groups, molecular),
          warning = function(w) {
            messages <- unique(c(path$warning[j], conditionMessage(w)))
            path$warning[j] <<- paste(messages[nzchar(messages)], collapse = " | ")
            invokeRestart("muffleWarning")
          }
        ), error = identity)
        if (inherits(joint, "error")) {
          path$status[j] <- conditionMessage(joint)
          next
        }
        coefficients <- stats::coef(joint)
        score <- ab_lp(joined_design$x, coefficients) + molecular
        metrics <- ab_metrics(score, metric_a)
        path$a_auroc[j] <- metrics["auroc"]
        path$a_c_index[j] <- metrics["c_index"]
        path$status[j] <- "scored"
        fitted[[j]] <- list(beta = beta, clinical = coefficients, cutoff = stats::median(score), a = score)
      }
      list(search = path, models = fitted)
    }
    result <- if (workers > 1L && .Platform$OS.type == "unix") {
      parallel::mclapply(paths, fit_path, mc.cores = min(workers, length(paths)))
    } else lapply(paths, fit_path)
    search <- do.call(rbind, lapply(result, function(x) x$search))
    fits <- do.call(c, unname(lapply(result, function(x) x$models)))
  }
  positions_order <- order(search$config_id)
  search <- search[positions_order, , drop = FALSE]
  fits <- fits[positions_order]
  search$a_delta_auroc <- search$a_auroc - baseline_a["auroc"]
  search$a_delta_c_index <- search$a_c_index - baseline_a["c_index"]
  search$selection_score <- switch(select_by, auroc = search$a_auroc, c_index = search$a_c_index,
                                   both = pmin(search$a_delta_auroc, search$a_delta_c_index))
  if (!any(is.finite(search$selection_score))) {
    detail <- utils::head(unique(search$status), 4L)
    stop("A has no configuration with the requested discrimination metrics. ",
         paste(detail, collapse = " | "), call. = FALSE)
  }
  eligible <- which(is.finite(search$selection_score))
  ranked <- eligible[order(-search$selection_score[eligible], search$retained[eligible], search$config_id[eligible])]
  selected <- ranked[1L]
  chosen <- fits[[selected]]
  method_rows <- ranked[!duplicated(search$method[ranked])]
  freeze <- function(i) {
    representation <- search$representation[i]
    selected_references <- switch(representation, common_reference = references[reference_cohort],
                                  study_reference = references, list())
    fitted <- fits[[i]]
    frozen <- list(columns = columns, panel = panel, score_signature = signature,
                   normalise_symbols = !is.null(gene_sets), schema = joined_design$schema,
                   representation = representation, references = selected_references,
                   reference_cohort = reference_cohort, baseline = baseline, beta = fitted$beta,
                   clinical = fitted$clinical, cutoff = fitted$cutoff, horizon = horizon,
                   development_ids = samples$ids[rows], configuration = search[i, , drop = FALSE])
    if (!is.null(fitted$native)) frozen$native <- fitted$native
    structure(frozen, class = "panmod_ab_model")
  }
  method_models <- stats::setNames(lapply(method_rows, freeze), search$method[method_rows])
  model <- method_models[[search$method[selected]]]

  predictions <- function(ids, label, out, keep, clinical_score, combined) {
    frame <- data.frame(sample_id = ids, cohort = label, time = out$time, event = out$event,
                        clinical = NA_real_, combined = NA_real_)
    frame$clinical[keep] <- clinical_score
    frame$combined[keep] <- combined
    frame$risk_score <- frame$combined
    frame$risk_group <- ifelse(frame$risk_score > chosen$cutoff, "Higher", "Lower")
    frame$evaluable <- out$complete & is.finite(frame$risk_score)
    frame
  }
  a_keep <- seq_len(nrow(A$data)) %in% rows[joined_rows]
  scores <- predictions(samples$ids, "A", outcome, a_keep, ab_lp(joined_design$x, baseline), chosen$a)
  search$b_auroc <- search$b_c_index <- search$b_delta_auroc <- search$b_delta_c_index <- NA_real_
  if (!is.null(recipes)) search$b_status <- NA_character_
  b_evaluable <- 0L
  if (has_b) {
    b <- ab_measurements(if (model$normalise_symbols) bx else B$expression, B$data, model)
    b_outcome <- survival_outcomes(B$data, columns, horizon)
    b_keep <- b_outcome$complete[b$keep]
    b_evaluable <- sum(b_keep)
    b_input <- stats::setNames(lapply(representations, function(type) {
      if (nrow(b$x)) ab_convert(b$x, b$cohort, type, references, reference_cohort) else b$x
    }), representations)
    baseline_b_score <- ab_lp(b$clinical, baseline)
    selected_b <- rep(NA_real_, nrow(b$x))
    b_predict_cache <- new.env(parent = emptyenv())
    if (b_evaluable) {
      metric_b <- ab_metric_data(ab_outcome_rows(b_outcome, which(b$keep)[b_keep]), horizon)
      baseline_b <- ab_metrics(baseline_b_score[b_keep], metric_b)
    }
    for (j in which(search$status == "scored")) {
      fitted <- fits[[j]]
      x <- b_input[[search$representation[j]]]
      if (is.null(recipes)) {
        molecular <- ab_molecular_score(fitted, x)
      } else {
        key <- search$fit_id[j]
        if (!exists(key, envir = b_predict_cache, inherits = FALSE)) {
          b_predict_cache[[key]] <- ab_capture_fit(ab_molecular_score(fitted, x))
        }
        assessment <- b_predict_cache[[key]]
        molecular <- assessment$value
        if (inherits(molecular, "error")) {
          search$b_status[j] <- conditionMessage(molecular)
          next
        }
        search$b_status[j] <- if (b_evaluable) "scored" else "No evaluable patients"
      }
      score <- molecular + ab_lp(b$clinical, fitted$clinical)
      if (j == selected) selected_b <- score
      if (b_evaluable) {
        metrics <- ab_metrics(score[b_keep], metric_b)
        search$b_auroc[j] <- metrics["auroc"]
        search$b_c_index[j] <- metrics["c_index"]
      }
    }
    if (b_evaluable) {
      search$b_delta_auroc <- search$b_auroc - baseline_b["auroc"]
      search$b_delta_c_index <- search$b_c_index - baseline_b["c_index"]
    }
    scores <- rbind(scores, predictions(b$ids, "B", b_outcome, b$keep, baseline_b_score, selected_b))
  }
  evaluation <- survival_evaluation(scores, c("clinical", "combined"), "combined", chosen$cutoff, horizon,
                                     if (length(baseline)) "Clinical Cox" else "Null Cox", "A/B direct")
  rownames(search) <- NULL
  method_names <- unique(search$method)
  summary_rows <- method_rows[match(method_names, search$method[method_rows])]
  summary_fields <- c("method", "config_id", "representation", "family", "gene_count", "alpha", "position",
                      "lambda", "retained", "a_auroc", "a_c_index", "b_auroc", "b_c_index",
                      "a_delta_auroc", "a_delta_c_index", "b_delta_auroc", "b_delta_c_index", "selection_score")
  if (!is.null(recipes)) summary_fields <- c(summary_fields, "model", "selector", "learner", "fit_id", "b_status")
  comparison <- search[summary_rows, summary_fields, drop = FALSE]
  comparison$method <- method_names
  if (!is.null(recipes)) {
    recipe_rows <- match(method_names, recipes$id)
    comparison[c("model", "selector", "learner")] <- recipes[recipe_rows, c("model", "selector", "learner")]
  }
  comparison$attempted <- as.integer(table(factor(search$method, levels = method_names)))
  comparison$ranked <- as.integer(table(factor(search$method[ranked], levels = method_names)))
  rownames(comparison) <- NULL
  output <- list(model = model, search = search, selected = search[selected, , drop = FALSE],
                 methods = comparison, method_models = method_models, evaluation = evaluation, coverage = coverage,
                 population = c(a_expression = length(rows), a_clinical = sum(a_keep),
                                b_evaluable = b_evaluable), select_by = select_by)
  if (!is.null(recipes)) output$combination_pool <- result$pool
  structure(output, class = "panmod_ab")
}

predict.panmod_ab_model <- function(object, newdata, data, ...) {
  if (object$normalise_symbols) newdata <- normalise_gene_rows(feature_assay(newdata))
  input <- ab_measurements(newdata, data, object)
  result <- data.frame(sample_id = input$ids, clinical = NA_real_, risk_score = NA_real_)
  if (any(input$keep)) {
    x <- ab_convert(input$x, input$cohort, object$representation, object$references, object$reference_cohort)
    result$clinical[input$keep] <- ab_lp(input$clinical, object$baseline)
    result$risk_score[input$keep] <- ab_lp(input$clinical, object$clinical) + ab_molecular_score(object, x)
  }
  result$risk_group <- ifelse(result$risk_score > object$cutoff, "Higher", "Lower")
  result
}

print.panmod_ab <- function(x, ...) {
  cat("A/B survival analysis with", sum(x$search$status == "scored"), "of", nrow(x$search),
      "configurations scored in A\n")
  fields <- if ("selector" %in% names(x$selected)) c("method", "model", "gene_count", "retained") else
    c("config_id", "representation", "family", "alpha", "lambda", "retained")
  print(x$selected[, fields], row.names = FALSE)
  print(x$evaluation, ...)
  invisible(x)
}
