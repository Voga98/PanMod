gene_symbols <- function(x) {
  if (!is.character(x) || anyNA(x) || any(!nzchar(trimws(x)))) {
    stop("Use nonempty gene symbols.", call. = FALSE)
  }
  toupper(trimws(x))
}

validate_sets <- function(sets) {
  if (is.data.frame(sets)) {
    require_columns(sets, c("program", "gene"))
    program <- trimws(as.character(sets$program))
    if (!length(program) || anyNA(program) || any(!nzchar(program))) {
      stop("Every row of the gene-set table needs a program name.", call. = FALSE)
    }
    gene <- sets$gene
    if (is.factor(gene)) gene <- as.character(gene)
    sets <- split(gene, factor(program, levels = unique(program)))
  }
  if (!is.list(sets) || !length(sets) || is.null(names(sets)) ||
      anyNA(names(sets)) || any(!nzchar(trimws(names(sets)))) || anyDuplicated(names(sets))) {
    stop("Use a named list with unique signature names or a program/gene table.", call. = FALSE)
  }
  for (name in names(sets)) {
    if (!length(sets[[name]])) stop("Empty signature: ", name, call. = FALSE)
    sets[[name]] <- unique(gene_symbols(sets[[name]]))
  }
  sets
}

regulator_table <- function() {
  path <- system.file("extdata", "regulator_sets.tsv", package = "panmod", mustWork = TRUE)
  utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
}

modification_sets <- function(builtin = NULL, custom = list()) {
  table <- regulator_table()
  original_order <- unique(table$program)
  genes <- split(table$gene, factor(table$program, levels = original_order))
  if (is.null(builtin)) builtin <- original_order
  if (!is.character(builtin) || anyNA(builtin) || anyDuplicated(builtin) ||
      !all(builtin %in% original_order)) {
    stop("Choose unique built-in names from names(modification_sets()).", call. = FALSE)
  }
  if (!is.list(custom)) stop("Use a named list or a program/gene table for custom signatures.", call. = FALSE)
  if (length(custom)) custom <- validate_sets(custom)
  result <- validate_sets(c(genes[builtin], custom))
  attr(result, "source") <- stats::setNames(
    c(rep("Study gene set", length(builtin)), rep("User gene set", length(custom))), names(result)
  )
  result
}

bulk_background <- function() {
  path <- system.file("extdata", "bulk_background.txt", package = "panmod", mustWork = TRUE)
  readLines(path, warn = FALSE)
}

check_assay <- function(x, allow_missing = FALSE) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if ((!is.matrix(x) && !inherits(x, "Matrix")) || any(dim(x) == 0L)) {
    stop("Supply a nonempty genes-by-samples expression matrix.", call. = FALSE)
  }
  if (is.null(rownames(x)) || is.null(colnames(x)) || anyNA(rownames(x)) || anyNA(colnames(x)) ||
      any(!nzchar(trimws(rownames(x)))) || any(!nzchar(trimws(colnames(x)))) ||
      anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) {
    stop("Matrix rows and columns need unique, nonempty names.", call. = FALSE)
  }
  if (isS4(x) && "x" %in% methods::slotNames(x)) {
    values <- methods::slot(x, "x")
  } else {
    values <- x
  }
  if ((!is.numeric(values) && !is.logical(values)) || any(is.infinite(values)) ||
      (!allow_missing && anyNA(values))) {
    stop("Expression must contain finite numeric values.", call. = FALSE)
  }
  x
}

normalise_gene_rows <- function(x) {
  genes <- gene_symbols(rownames(x))
  if (anyDuplicated(genes)) stop("Resolve duplicate gene symbols before scoring.", call. = FALSE)
  rownames(x) <- genes
  x
}

score_setup <- function(gene_sets, background, min_coverage) {
  if (!is.numeric(min_coverage) || length(min_coverage) != 1L ||
      !is.finite(min_coverage) || min_coverage < 0 || min_coverage > 1) {
    stop("min_coverage must be a number between zero and one.", call. = FALSE)
  }
  sources <- attr(gene_sets, "source", exact = TRUE)
  gene_sets <- validate_sets(gene_sets)
  measured <- lapply(gene_sets, intersect, y = background)
  fraction <- lengths(measured) / lengths(gene_sets)
  status <- ifelse(lengths(measured) == 0L, "no_overlap",
                   ifelse(fraction < min_coverage, "below_coverage", "ok"))
  coverage <- data.frame(
    program = names(gene_sets),
    source = if (is.null(sources)) "User gene set" else unname(sources[names(gene_sets)]),
    requested = lengths(gene_sets),
    measured = lengths(measured),
    missing = lengths(gene_sets) - lengths(measured),
    fraction = fraction,
    status = status,
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  list(sets = gene_sets, measured = measured, coverage = coverage, min_coverage = min_coverage)
}

make_scores <- function(scores, setup, background, method, unit, max_rank = NULL) {
  poor <- setup$coverage$status != "ok"
  if (any(poor)) {
    warning("No score for ", paste(setup$coverage$program[poor], collapse = ", "),
            ". See the coverage table.", call. = FALSE)
  }
  structure(
    list(scores = scores, coverage = setup$coverage, gene_sets = setup$sets,
         measured = setup$measured, background = sort(background, method = "radix"),
         method = method, unit = unit, max_rank = max_rank, min_coverage = setup$min_coverage),
    class = "panmod_scores"
  )
}

score_bulk <- function(x, gene_sets = modification_sets(), background = NULL, min_coverage = 0) {
  x <- normalise_gene_rows(check_assay(x))
  if (!is.null(background)) {
    background <- unique(gene_symbols(background))
    if (length(background) < 2L) stop("A scoring background needs at least two genes.", call. = FALSE)
    missing <- setdiff(background, rownames(x))
    if (length(missing)) {
      stop("The requested scoring background is missing ", length(missing), " genes, including ",
           paste(utils::head(missing, 4L), collapse = ", "), ".", call. = FALSE)
    }
    x <- x[background, , drop = FALSE]
  }
  if (nrow(x) < 2L) stop("Bulk scoring needs at least two genes.", call. = FALSE)
  setup <- score_setup(gene_sets, rownames(x), min_coverage)
  setup$coverage$status[lengths(setup$measured) == nrow(x)] <- "entire_background"
  usable <- which(setup$coverage$status == "ok")
  indices <- lapply(setup$measured[usable], match, table = rownames(x))
  scores <- matrix(NA_real_, length(setup$sets), ncol(x), dimnames = list(names(setup$sets), colnames(x)))
  if (length(usable)) {
    n <- nrow(x)
    total_rank <- n * (n + 1) / 2
    for (sample in seq_len(ncol(x))) {
      ranks <- rank(x[, sample], ties.method = "average")
      scores[usable, sample] <- vapply(indices, function(position) {
        hit <- ranks[position]
        sum(hit * hit^0.25) / sum(hit^0.25) -
          (total_rank - sum(hit)) / (n - length(position))
      }, numeric(1))
    }
  }
  make_scores(scores, setup, rownames(x), "ssGSEA", "sample")
}

seurat_assay <- function(object, assay, layer) {
  if (!requireNamespace("SeuratObject", quietly = TRUE) || !inherits(object, "Seurat")) {
    stop("A Seurat object and SeuratObject 5 or later are required.", call. = FALSE)
  }
  if (!assay %in% SeuratObject::Assays(object)) stop("Seurat assay missing: ", assay, call. = FALSE)
  target <- object[[assay]]
  layers <- SeuratObject::Layers(target)
  if (layer %in% layers) return(SeuratObject::LayerData(target, layer = layer))
  split_layers <- layers[startsWith(layers, paste0(layer, "."))]
  if (!length(split_layers)) stop("Seurat layer missing: ", layer, call. = FALSE)
  parts <- lapply(split_layers, function(name) {
    normalise_gene_rows(check_assay(SeuratObject::LayerData(target, layer = name)))
  })
  common <- Reduce(intersect, lapply(parts, rownames))
  if (!length(common)) stop("The selected Seurat layers share no genes.", call. = FALSE)
  do.call(cbind, lapply(parts, function(x) x[common, , drop = FALSE]))
}

score_seurat <- function(object, gene_sets = modification_sets(), assay = "RNA",
                         layer = "counts", max_rank = 1500L, n_cores = 1L, min_coverage = 0) {
  if (!requireNamespace("UCell", quietly = TRUE)) stop("Install UCell to score Seurat objects.", call. = FALSE)
  if (!is.numeric(max_rank) || length(max_rank) != 1L || !is.finite(max_rank) ||
      max_rank < 2 || max_rank != floor(max_rank) ||
      !is.numeric(n_cores) || length(n_cores) != 1L || !is.finite(n_cores) ||
      n_cores < 1 || n_cores > .Machine$integer.max || n_cores != floor(n_cores)) {
    stop("max_rank and n_cores must be positive integers. max_rank must be at least two.", call. = FALSE)
  }
  x <- normalise_gene_rows(check_assay(seurat_assay(object, assay, layer)))
  if (nrow(x) < 2L || any(x < 0)) stop("Use a nonnegative RNA layer with at least two genes.", call. = FALSE)
  setup <- score_setup(gene_sets, rownames(x), min_coverage)
  usable <- which(setup$coverage$status == "ok")
  max_rank <- as.integer(min(max_rank, nrow(x)))
  scores <- matrix(NA_real_, length(setup$sets), ncol(x), dimnames = list(names(setup$sets), colnames(x)))
  if (length(usable)) {
    # Temporary names avoid changes to user-supplied labels in the upstream result.
    input <- stats::setNames(setup$measured[usable], paste0("set", seq_along(usable)))
    result <- UCell::ScoreSignatures_UCell(
      matrix = x, features = input, maxRank = max_rank, ties.method = "average",
      missing_genes = "skip", name = "", ncores = as.integer(n_cores)
    )
    if (!all(colnames(x) %in% rownames(result)) || !all(names(input) %in% colnames(result))) {
      stop("The UCell output could not be aligned to the requested cells and signatures.", call. = FALSE)
    }
    scores[usable, ] <- t(as.matrix(result[colnames(x), names(input), drop = FALSE]))
  }
  make_scores(scores, setup, rownames(x), "UCell", "cell", max_rank)
}

align_groups <- function(groups, ids) {
  if (!is.null(names(groups))) {
    if (anyDuplicated(names(groups)) || !all(ids %in% names(groups))) {
      stop("Name groups with the corresponding matrix column IDs.", call. = FALSE)
    }
    groups <- groups[ids]
  }
  groups <- as.character(groups)
  if (length(groups) != length(ids) || anyNA(groups) || any(!nzchar(groups))) {
    stop("Provide one nonempty group per matrix column.", call. = FALSE)
  }
  groups
}

aggregate_scores <- function(object, patient) {
  if (!inherits(object, "panmod_scores") || object$unit != "cell") {
    stop("Provide cell-level scores from score_seurat().", call. = FALSE)
  }
  groups <- align_groups(patient, colnames(object$scores))
  patients <- unique(groups)
  counts <- tabulate(match(groups, patients))
  means <- rowsum(t(object$scores), groups, reorder = FALSE) / counts
  object$scores <- t(means)
  object$unit <- "patient_mean"
  object$cell_counts <- stats::setNames(counts, patients)
  object
}

print.panmod_scores <- function(x, ...) {
  cat(nrow(x$scores), "programs by", ncol(x$scores), x$unit, "columns (", x$method, ")\n", sep = " ")
  coverage <- x$coverage[, c("program", "requested", "measured", "fraction", "status")]
  coverage$fraction <- sprintf("%.1f%%", 100 * coverage$fraction)
  print(coverage, row.names = FALSE)
  invisible(x)
}

as.data.frame.panmod_scores <- function(x, row.names = NULL, optional = FALSE, ...) {
  as.data.frame(t(x$scores), row.names = row.names, optional = optional, ...)
}
