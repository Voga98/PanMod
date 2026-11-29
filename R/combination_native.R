# Native implementations from the project's multi-cohort survival workflow.
native_or <- function(x, fallback) if (is.null(x)) fallback else x

folds_for <- function(event, k = 5L, seed = 20261117L) {
  k <- as.integer(k)
  if (length(k) != 1L || is.na(k) || k < 3L || k > length(event))
    stop("Inner folds must be between 3 and the number of training patients")
  set.seed(seed)
  fold <- integer(length(event))
  for (e in sort(unique(event))) {
    i <- which(event == e)
    fold[i] <- sample(rep(seq_len(k), length.out = length(i)))
  }
  fold
}

native_options <- function(params, kind, defaults, shared = NULL) {
  supplied <- native_or(params[[kind]], list())
  if (!is.null(shared)) supplied <- utils::modifyList(native_or(params[[shared]], list()), supplied)
  if (!is.list(supplied) || (length(supplied) && (is.null(names(supplied)) || any(!nzchar(names(supplied))))))
    stop("Native parameters must be a named list: ", kind)
  unknown <- setdiff(names(supplied), names(defaults))
  if (length(unknown)) stop("Unsupported native parameters for ", kind, ": ", paste(unknown, collapse = ", "))
  utils::modifyList(defaults, supplied)
}

fit_native <- function(learner, x, cl, seed = 20261117L, params = list(), folds = NULL) {
  x <- as.matrix(x)
  if (!is.numeric(x) || !ncol(x) || nrow(x) != nrow(cl) || any(!is.finite(x)))
    stop("Native learners require finite molecular predictors and aligned clinical rows.")
  if (is.null(colnames(x)) || anyDuplicated(colnames(x)) || any(colnames(x) %in% c("time_days", "event")))
    stop("Gene names must be unique and must not collide with time_days/event")
  if (any(!is.finite(cl$time_days) | cl$time_days <= 0) || any(!cl$event %in% c(0, 1)))
    stop("Training time_days must be positive and event must be 0/1")
  kind <- sub("\\[.*", "", learner)
  pkg <- switch(kind, RSF = "randomForestSRC", CoxBoost = "CoxBoost", StepCox = "survival",
                GBM = "gbm", plsRcox = "plsRcox", SuperPC = "superpc", `survival-SVM` = "survivalsvm",
                Enet = "glmnet", Lasso = "glmnet", Ridge = "glmnet", stop("UNKNOWN_LEARNER: ", learner))
  if (!requireNamespace(pkg, quietly = TRUE) || !requireNamespace("survival", quietly = TRUE))
    stop("Missing native package: ", pkg)
  inner <- native_or(folds, native_or(params$folds, folds_for(cl$event, native_or(params$k, 5L), seed)))
  inner <- as.integer(inner)
  if (length(inner) != nrow(x) || anyNA(inner) || any(inner < 1L) || length(unique(inner)) < 3L)
    stop("Fold identifiers must align with every training row and contain at least three folds")
  inner <- match(inner, sort(unique(inner)))
  k <- length(unique(inner))
  set.seed(seed)
  Surv <- survival::Surv
  d <- data.frame(time_days = cl$time_days, event = cl$event, x, check.names = FALSE)
  fml <- stats::as.formula("Surv(time_days,event) ~ .")
  used <- colnames(x)
  detail <- list()
  if (kind %in% c("Enet", "Lasso", "Ridge")) {
    alpha <- if (kind == "Lasso") 1 else if (kind == "Ridge") 0 else
      as.numeric(sub(".*=([^]]+)\\]", "\\1", learner))
    if (!is.finite(alpha) || alpha < 0 || alpha > 1) stop("Invalid elastic-net alpha label: ", learner)
    p <- native_options(params, kind, list(nlambda = 60L, standardize = TRUE,
                         maxit = 100000L, thresh = 1e-7, cox.ties = "breslow", lambda_choice = "lambda.min"), "glmnet")
    choice <- p$lambda_choice
    p$lambda_choice <- NULL
    if (!identical(p$cox.ties, "breslow")) stop("This engine requires glmnet Cox ties='breslow'")
    if (!choice %in% c("lambda.min", "lambda.1se")) stop("Unknown glmnet lambda_choice")
    if (any(names(p) %in% c("x", "y", "family", "alpha", "foldid", "parallel")))
      stop("glmnet parameters cannot override the learner, data or shared folds")
    design <- if (ncol(x) == 1L) cbind(x, .padding = 0) else x
    if (!"cox.ties" %in% names(formals(glmnet::glmnet))) p$cox.ties <- NULL
    f <- do.call(glmnet::cv.glmnet, c(list(x = design, y = Surv(cl$time_days, cl$event), family = "cox",
                 alpha = alpha, foldid = inner, parallel = FALSE), p))
    b <- as.matrix(stats::coef(f, s = choice))
    used <- intersect(colnames(x), rownames(b)[b[, 1] != 0])
    detail <- list(alpha = alpha, lambda = unname(f[[choice]]), lambda_choice = choice,
                   ties = "breslow", control = list(maxit = p$maxit, thresh = p$thresh), options = p)
  } else if (kind == "RSF") {
    p <- native_options(params, kind, list(ntree = 350L, nodesize = 10L, nsplit = 10L,
                         mtry = max(1L, floor(sqrt(ncol(x)))), splitrule = "logrank",
                         importance = "permute", forest = TRUE))
    f <- do.call(randomForestSRC::rfsrc, c(list(formula = fml, data = d, seed = -abs(as.integer(seed))), p))
    detail <- p
  } else if (kind == "CoxBoost") {
    p <- native_options(params, kind, list(maxstepno = 80L, penalty = 500, type = "verweij", standardize = TRUE))
    v <- CoxBoost::cv.CoxBoost(cl$time_days, cl$event, x, maxstepno = p$maxstepno,
                              K = k, type = p$type, penalty = p$penalty, standardize = p$standardize,
                              folds = split(seq_len(nrow(x)), inner), parallel = FALSE, trace = FALSE)
    s <- max(1L, v$optimal.step)
    f <- CoxBoost::CoxBoost(cl$time_days, cl$event, x, stepno = s, penalty = p$penalty,
                           standardize = p$standardize, trace = FALSE)
    b <- stats::coef(f)
    if (is.null(names(b))) names(b) <- colnames(x)
    used <- names(b)[is.finite(b) & b != 0]
    detail <- c(list(step = s), p)
  } else if (kind == "StepCox") {
    direction <- sub("StepCox\\[([^]]+)\\]", "\\1", learner)
    if (!direction %in% c("forward", "backward", "both")) stop("Unknown StepCox direction: ", direction)
    p <- native_options(params, kind, list(iter.max = 50L, ties = "efron", k = 2))
    ctrl <- survival::coxph.control(iter.max = p$iter.max)
    # Every gene in the shared candidate panel enters the stepwise scope.
    scope <- list(lower = ~1, upper = fml)
    initial <- if (direction == "forward") survival::coxph(Surv(time_days, event) ~ 1,
               data = d, ties = p$ties, control = ctrl, x = TRUE, y = TRUE) else
      survival::coxph(fml, data = d, ties = p$ties, control = ctrl, x = TRUE, y = TRUE)
    f <- stats::step(initial, scope = scope, direction = direction, k = p$k, trace = 0)
    if (any(!is.finite(stats::coef(f)))) stop("StepCox returned nonfinite coefficients")
    used <- all.vars(stats::delete.response(stats::terms(f)))
    detail <- c(list(direction = direction, initial_genes = colnames(x), AIC = stats::extractAIC(f)[2]), p)
  } else if (kind == "GBM") {
    p <- native_options(params, kind, list(n.trees = 350L, interaction.depth = 2L,
                         n.minobsinnode = 8L, shrinkage = .03, bag.fraction = .75, cv.folds = k))
    if (p$cv.folds < 2L) stop("GBM needs cv.folds >= 2 to select n.trees")
    # gbm::gbm creates its own seeded CV split; it has no foldid argument.
    f <- do.call(gbm::gbm, c(list(formula = fml, data = d, distribution = "coxph",
                                n.cores = 1L, keep.data = FALSE, verbose = FALSE), p))
    if (!any(is.finite(f$cv.error))) stop("GBM has no finite cross-validation error")
    detail <- c(list(best = which.min(replace(f$cv.error, !is.finite(f$cv.error), Inf)),
                    cv_fold_policy = "package-native seeded split"), p)
  } else if (kind == "plsRcox") {
    p <- native_options(params, kind, list(nt = min(2L, ncol(x) - 1L)))
    if (p$nt < 1L || p$nt >= ncol(x)) stop("plsRcox nt must be between 1 and n_genes - 1")
    f <- do.call(plsRcox::plsRcox, c(list(Xplan = x, time = cl$time_days, event = cl$event,
                                       verbose = FALSE), p))
    detail <- p
  } else if (kind == "SuperPC") {
    if (ncol(x) < 2L) stop("SuperPC requires at least two molecular predictors.")
    p <- native_options(params, kind, list(s0.perc = .5, n.threshold = 10L,
                         n.components = 1L, min.features = 2L, max.features = ncol(x)))
    td <- list(x = t(x), y = cl$time_days, censoring.status = cl$event, featurenames = colnames(x))
    f <- superpc::superpc.train(td, type = "survival", s0.perc = p$s0.perc)
    v <- superpc::superpc.cv(f, td, n.threshold = p$n.threshold, n.fold = k,
                           folds = split(seq_len(nrow(x)), inner), n.components = p$n.components,
                           min.features = p$min.features, max.features = min(ncol(x), p$max.features),
                           compute.fullcv = TRUE, compute.preval = FALSE)
    scores <- v$scor[p$n.components, ]
    if (!any(is.finite(scores))) stop("SuperPC has no finite cross-validation score")
    threshold <- v$thresholds[which.max(replace(scores, !is.finite(scores), -Inf))]
    used <- colnames(x)[abs(f$feature.scores) >= threshold]
    detail <- c(list(threshold = threshold, training = td), p)
  } else if (kind == "survival-SVM") {
    p <- native_options(params, kind, list(type = "regression", gamma.mu = 1,
                         kernel = "lin_kernel", opt.meth = "quadprog"))
    if (!identical(p$type, "regression")) stop("survival-SVM risk orientation is defined for regression type")
    if (ncol(x) == 1L) d$.padding <- 0
    f <- do.call(survivalsvm::survivalsvm, c(list(formula = fml, data = d), p))
    detail <- c(list(risk_multiplier = -1), p)
  }
  if (any(!used %in% colnames(x))) stop("Native learner reported genes outside its input")
  list(learner = learner, kind = kind, fit = f, input_genes = colnames(x), used_genes = used,
       details = detail, seed = seed, params = params, folds = inner,
       package = pkg, package_version = as.character(utils::packageVersion(pkg)))
}

predict_native <- function(a, x) {
  if (!requireNamespace(a$package, quietly = TRUE)) stop("Missing native package: ", a$package)
  if (length(setdiff(a$input_genes, colnames(x)))) stop("Prediction cohort lacks native model input genes")
  x <- as.matrix(x[, a$input_genes, drop = FALSE])
  if (any(!is.finite(x))) stop("Prediction input contains nonfinite values")
  d <- data.frame(x, check.names = FALSE)
  if (a$kind %in% c("Enet", "Lasso", "Ridge") && ncol(x) == 1L) x <- cbind(x, .padding = 0)
  out <- switch(a$kind,
    Enet = , Lasso = , Ridge = stats::predict(a$fit, newx = x, s = a$details$lambda_choice, type = "link"),
    RSF = stats::predict(a$fit, newdata = d, outcome = "train")$predicted,
    CoxBoost = stats::predict(a$fit, newdata = x, type = "lp"),
    StepCox = stats::predict(a$fit, newdata = d, type = "lp", reference = "zero"),
    GBM = stats::predict(a$fit, newdata = d, n.trees = a$details$best, type = "link"),
    plsRcox = stats::predict(a$fit, newdata = x, type = "lp"),
    SuperPC = superpc::superpc.predict(a$fit, a$details$training,
                list(x = t(x), featurenames = colnames(x)), threshold = a$details$threshold,
                n.components = a$details$n.components)$v.pred.1df,
    `survival-SVM` = {
      # predict.survivalsvm drops matrix dimensions for a singleton row or column.
      if (ncol(d) == 1L) d$.padding <- 0
      if (nrow(d) == 1L) d <- rbind(d, d)
      -stats::predict(a$fit, newdata = d)$predicted[seq_len(nrow(x))]
    },
    stop("UNKNOWN_PREDICT: ", a$kind))
  out <- as.numeric(out)
  if (length(out) != nrow(x) || any(!is.finite(out))) stop("Native prediction length/nonfinite failure")
  out
}

selector_genes <- function(a, params = list()) {
  if (a$kind != "RSF") return(a$input_genes[a$input_genes %in% a$used_genes])
  p <- native_or(native_or(params$selector, list())$RSF, list())
  cap <- as.integer(native_or(p$max_genes, 50L))
  if (length(cap) != 1L || is.na(cap) || cap < 1L) stop("RSF selector max_genes must be positive")
  v <- a$fit$importance
  v <- v[is.finite(v) & v > 0 & names(v) %in% a$input_genes]
  utils::head(names(sort(v, decreasing = TRUE)), cap)
}
