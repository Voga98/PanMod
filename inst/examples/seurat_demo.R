library(panmod)

template <- system.file("examples", "gene_sets.tsv", package = "panmod", mustWork = TRUE)
custom <- utils::read.delim(template, colClasses = "character")
sets <- modification_sets(builtin = c("RNA m6A", "Lactylation"), custom = custom)

# Simulate six cell populations with different regulator-expression profiles.
set.seed(621L)
population <- rep(seq_len(6L), c(440L, 352L, 480L, 320L, 448L, 360L))
n_cells <- length(population)
cell_ids <- sprintf("Cell%04d", seq_len(n_cells))
patients <- rep(sprintf("P%02d", seq_len(8L)), length.out = n_cells)
genes <- unique(c(unlist(sets, use.names = FALSE), utils::head(bulk_background(), 180L)))
centers <- rbind(c(-3.25, .45), c(-1.65, 2.25), c(.95, 2.30),
                 c(2.95, .40), c(1.55, -1.78), c(-1.30, -1.80))
angle <- c(.80, -.30, .45, -1.05, .60, -.48)[population]
major_offset <- rnorm(n_cells, sd = .62)
minor_offset <- rnorm(n_cells, sd = .37)
coordinates <- centers[population, ] + cbind(
  major_offset * cos(angle) - minor_offset * sin(angle),
  major_offset * sin(angle) + minor_offset * cos(angle)
)
dimnames(coordinates) <- list(cell_ids, c("SIM_1", "SIM_2"))
activity <- rbind(c(1.65, .10, .10, .10), c(.20, 1.60, .10, -.10),
                  c(.35, .15, 2.20, -.15), c(0, .35, -.15, 2.10),
                  c(.75, .75, .55, .10), c(-.25, -.10, -.15, 0))
membership <- vapply(sets, function(set) genes %in% set, logical(length(genes)))
cell_activity <- t(activity[population, ]) + outer(c(.34, .27, .37, .37), major_offset) +
  matrix(rnorm(length(sets) * n_cells, sd = .25), nrow = length(sets))
log_rate <- membership %*% cell_activity +
  outer(rnorm(length(genes), mean = .3, sd = .5), rnorm(n_cells, sd = .22), "+")
counts <- matrix(stats::rpois(length(log_rate), lambda = exp(log_rate)),
                 nrow = length(genes), dimnames = list(genes, cell_ids))
metadata <- data.frame(patient_id = patients, population = population, row.names = cell_ids)
seu <- SeuratObject::CreateSeuratObject(counts = SeuratObject::as.sparse(counts),
                                       meta.data = metadata)
seu[["simulated"]] <- SeuratObject::CreateDimReducObject(embeddings = coordinates,
                                                      assay = "RNA", key = "SIM_")

cell_scores <- score_seurat(seu, gene_sets = sets, layer = "counts")
patient_scores <- aggregate_scores(cell_scores, seu$patient_id)
embedding <- plot_embedding(cell_scores, seu, reduction = "simulated", point_size = .58, ncol = 2L,
                            palette = list(sequential = c("#D8E6EB", "#83BBC3", "#247C91", "#133E60"))) +
  ggplot2::labs(x = "Simulated coordinate 1", y = "Simulated coordinate 2") +
  ggplot2::theme(panel.spacing = grid::unit(10, "pt"))
stopifnot(identical(dim(cell_scores$scores), c(4L, 2400L)),
          identical(colnames(cell_scores$scores), cell_ids),
          all(is.finite(cell_scores$scores)), all(cell_scores$coverage$fraction == 1),
          identical(dim(patient_scores$scores), c(4L, 8L)),
          all(patient_scores$cell_counts == 300L))

output_dir <- "demo_results"
dir.create(output_dir, showWarnings = FALSE)
patient_table <- data.frame(patient_id = names(patient_scores$cell_counts),
                            as.data.frame(patient_scores), check.names = FALSE)
utils::write.table(patient_table, file.path(output_dir, "seurat_patient_scores.tsv"),
                   sep = "\t", row.names = FALSE, quote = FALSE)
ggplot2::ggsave(file.path(output_dir, "seurat_embedding.pdf"), embedding,
                width = 7.3, height = 5.6, bg = "white", device = grDevices::cairo_pdf)
ggplot2::ggsave(file.path(output_dir, "seurat_embedding.png"), embedding,
                width = 7.3, height = 5.6, dpi = 180, bg = "white")
print(cell_scores$coverage, row.names = FALSE)
cat("Scored 2,400 simulated cells in six populations and aggregated to eight patients.\n")
