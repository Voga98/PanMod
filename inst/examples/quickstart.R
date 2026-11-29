library(panmod)

set.seed(420)
sets <- modification_sets(
  builtin = c("Ubiquitination", "RNA m6A", "Lactylation"),
  custom = list(MyPanel = c("LDHA", "SLC2A1", "HIF1A"))
)
genes <- unique(c(unlist(sets, use.names = FALSE), head(bulk_background(), 450L)))
cohort <- rep(c("Dev A", "Dev B", "Dev C", "Test A", "Test B"), each = 64L)
n <- length(cohort)
ids <- sprintf("P%03d", seq_len(n))
signal <- rnorm(n)
age <- round(rnorm(n, 62, 8))
stage <- sample(c("II", "III"), n, replace = TRUE)
event_time <- rexp(n, 0.019 * exp(0.75 * signal + 0.35 * (stage == "III")))
censor_time <- runif(n, 14, 66)
meta <- data.frame(
  sample_id = ids, cohort = cohort, age = age, stage = stage,
  time = pmin(event_time, censor_time), event = as.integer(event_time <= censor_time)
)
expression <- matrix(rnorm(length(genes) * n, 4, 1), nrow = length(genes),
                     dimnames = list(genes, ids))
expression[sets$MyPanel, ] <- sweep(expression[sets$MyPanel, ], 2L, signal, "+")
scores <- score_bulk(expression, sets, background = genes)
training <- startsWith(cohort, "Dev")
train <- score_bulk(expression[, training], sets, background = genes)
test <- score_bulk(expression[, !training], sets, background = genes)
fit <- fit_survival(train, meta[training, ], 36,
                    clinical = c("age", "stage"), cohort = "cohort")
evaluation <- evaluate_survival(fit, test, meta[!training, ])
print(evaluation)

demo_plots <- list(
  Heatmap = plot_scores(scores, groups = cohort),
  Violin = plot_scores(scores, groups = stage,
                       programs = c("RNA m6A", "MyPanel"), type = "violin", ncol = 2L),
  Performance = plot_performance(evaluation),
  ROC = plot_roc(evaluation),
  KM = plot_km(evaluation, time_label = "Months")
)

if (requireNamespace("SeuratObject", quietly = TRUE) && requireNamespace("UCell", quietly = TRUE)) {
  pbmc <- SeuratObject::pbmc_small
  pbmc_sets <- modification_sets(
    builtin = character(),
    custom = list(Myeloid = c("LYZ", "S100A8"), B_cell = c("CD79A", "MS4A1"))
  )
  pbmc_scores <- score_seurat(pbmc, pbmc_sets, layer = "data")
  demo_plots$Embedding <- plot_embedding(pbmc_scores, pbmc, reduction = "tsne",
                                        point_size = 1.1, ncol = 2L)
}

if (interactive()) print(demo_plots$Heatmap)
