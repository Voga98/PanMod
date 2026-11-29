library(panmod)

output_dir <- "demo_results"
dir.create(output_dir, showWarnings = FALSE)
write_tsv <- function(data, filename) {
  utils::write.table(data, file.path(output_dir, filename),
                     sep = "\t", row.names = FALSE, quote = FALSE)
}
save_figure <- function(plot, name, width, height, preview = FALSE) {
  ggplot2::ggsave(file.path(output_dir, paste0(name, ".pdf")), plot,
                  width = width, height = height, bg = "white", device = grDevices::cairo_pdf)
  if (preview) {
    ggplot2::ggsave(file.path(output_dir, paste0(name, ".png")), plot,
                    width = width, height = height, bg = "white", dpi = 180)
  }
}

# Select two built-in sets and read two custom sets from the supplied template.
template <- system.file("examples", "gene_sets.tsv", package = "panmod", mustWork = TRUE)
custom <- utils::read.delim(template, colClasses = "character")
sets <- modification_sets(builtin = c("RNA m6A", "Lactylation"), custom = custom)

# Generate example expression and follow-up for A and two evaluation studies.
set.seed(620L)
study <- rep(c("Development", "Assessment 1", "Assessment 2"), c(72L, 40L, 40L))
n <- length(study)
id <- sprintf("S%03d", seq_len(n))
stage <- sample(c("II", "III"), n, replace = TRUE)
age <- round(rnorm(n, mean = 64, sd = 9))
m6a_signal <- rnorm(n)
lactylation_signal <- -.45 * m6a_signal + rnorm(n, sd = .8)
genes <- unique(c(unlist(sets, use.names = FALSE), utils::head(bulk_background(), 120L)))
expr <- matrix(rnorm(length(genes) * n, mean = 5), nrow = length(genes),
               dimnames = list(genes, id))
expr[sets[["RNA m6A"]], ] <- sweep(expr[sets[["RNA m6A"]], , drop = FALSE], 2L, m6a_signal, "+")
expr[sets[["Lactylation"]], ] <- sweep(expr[sets[["Lactylation"]], , drop = FALSE],
                                       2L, lactylation_signal, "+")
failure <- rexp(n, rate = .027 * exp(.7 * m6a_signal + .4 * (stage == "III")))
censor <- runif(n, 16, 62)
clinical <- data.frame(sample_id = id, time = pmin(failure, censor), event = as.integer(failure <= censor),
                       age = age, stage = stage, study = study)

# A single cohort is enough to calculate expression scores.
train <- study == "Development"
scores <- score_bulk(expr[, train, drop = FALSE], gene_sets = sets)
stopifnot(identical(dim(scores$scores), c(4L, 72L)),
          all(is.finite(scores$scores)), all(scores$coverage$fraction == 1))
heatmap <- plot_scores(scores, scale = "percentile", cluster = "both", palette = "lagoon")
network <- plot_score_network(scores, min_abs_cor = .30, palette = "lagoon")
distributions <- plot_score_distributions(scores, palette = "iris")
write_tsv(scores$coverage, "gene_set_coverage.tsv")
write_tsv(data.frame(sample_id = rownames(as.data.frame(scores)), as.data.frame(scores), check.names = FALSE),
          "sample_scores.tsv")
save_figure(heatmap, "score_heatmap", 6.5, 3.05, preview = TRUE)
save_figure(network, "score_network", 5.0, 4.0)
for (program in names(distributions)) {
  filename <- tolower(gsub("[^A-Za-z0-9]+", "_", program))
  save_figure(distributions[[program]], paste0("distribution_", filename), 4.2, 2.8)
}

# Fit in A and evaluate the saved model in B.
A <- list(expression = expr[, train, drop = FALSE], data = clinical[train, ])
B <- list(expression = expr[, !train, drop = FALSE], data = clinical[!train, ])
fit <- fit_ab_survival(
  A, B, horizon = 36, clinical = c("age", "stage"), stage = "stage",
  cohort = "study", gene_sets = sets, representations = "as_is",
  methods = c("ridge_cox", "elastic_net_cox", "lasso_cox"),
  gene_counts = c(12L, 24L), lambda_positions = c(6L, 15L, 24L)
)
saveRDS(fit$model, file.path(output_dir, "model.rds"))
write_tsv(fit$evaluation$metrics, "model_metrics.tsv")
write_tsv(fit$methods, "models_compared.tsv")
comparison <- plot_ab_comparison(fit)
stopifnot(nrow(comparison$data) == 16L, all(is.finite(comparison$data$value)),
          length(unique(comparison$data$method)) == 4L,
          nrow(unique(comparison$data[c("cohort", "metric")])) == 4L)
km <- plot_km(fit, time_label = "Time (months)", times = c(0, 12, 24, 36), risk_table = TRUE)
save_figure(comparison, "model_comparison", 6.2, 2.75, preview = TRUE)
save_figure(km, "km", 6.2, 3.94, preview = TRUE)

model <- readRDS(file.path(output_dir, "model.rds"))
shap <- explain_survival(model, B$expression, B$data, background = A)
evaluation <- evaluate_survival(model, B$expression, B$data, cohort = "study")
meta <- meta_survival(evaluation, type = "continuous")
stopifnot(shap$reconstruction_error < 1e-7, nrow(meta$cohorts) == 2L,
          all(meta$cohorts$status == "estimated"), all(meta$pooled$status == "estimated"))
write_tsv(shap$importance, "shap_importance.tsv")
write_tsv(meta$cohorts, "cohort_hazard_ratios.tsv")
write_tsv(meta$pooled, "pooled_hazard_ratios.tsv")
save_figure(plot_shap(shap, top = 8L), "shap", 5.2, 3.7)
save_figure(plot_meta(meta), "meta", 7.1, 2.46, preview = TRUE)

print(scores$coverage, row.names = FALSE)
print(fit$evaluation$metrics, row.names = FALSE, digits = 3L)
cat("Saved the example to", normalizePath(output_dir), "\n")
