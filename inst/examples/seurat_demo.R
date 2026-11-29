library(panmod)

template <- system.file("examples", "gene_sets.tsv", package = "panmod", mustWork = TRUE)
custom <- utils::read.delim(template, colClasses = "character")
sets <- modification_sets(builtin = c("RNA m6A", "Lactylation"), custom = custom)

# Simulate RNA counts and two-dimensional coordinates for four patients.
set.seed(621L)
cell_ids <- sprintf("Cell%02d", seq_len(48L))
patients <- rep(sprintf("P%02d", seq_len(4L)), each = 12L)
genes <- unique(c(unlist(sets, use.names = FALSE), utils::head(bulk_background(), 80L)))
counts <- matrix(stats::rpois(length(genes) * length(cell_ids), lambda = 2),
                 nrow = length(genes), dimnames = list(genes, cell_ids))
metadata <- data.frame(patient_id = patients, row.names = cell_ids)
seu <- SeuratObject::CreateSeuratObject(counts = SeuratObject::as.sparse(counts),
                                       meta.data = metadata)
coordinates <- cbind(UMAP_1 = rep(c(-2, 2), each = 24L) + stats::rnorm(48L),
                     UMAP_2 = stats::rnorm(48L))
rownames(coordinates) <- cell_ids
seu[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = coordinates,
                                                 assay = "RNA", key = "UMAP_")

cell_scores <- score_seurat(seu, gene_sets = sets, layer = "counts")
patient_scores <- aggregate_scores(cell_scores, seu$patient_id)
embedding <- plot_embedding(cell_scores, seu, point_size = 1.2, ncol = 2L)
stopifnot(identical(dim(cell_scores$scores), c(4L, 48L)),
          identical(colnames(cell_scores$scores), cell_ids),
          all(is.finite(cell_scores$scores)), all(cell_scores$coverage$fraction == 1),
          identical(dim(patient_scores$scores), c(4L, 4L)),
          all(patient_scores$cell_counts == 12L))

output_dir <- "demo_results"
dir.create(output_dir, showWarnings = FALSE)
patient_table <- data.frame(patient_id = names(patient_scores$cell_counts),
                            as.data.frame(patient_scores), check.names = FALSE)
utils::write.table(patient_table, file.path(output_dir, "seurat_patient_scores.tsv"),
                   sep = "\t", row.names = FALSE, quote = FALSE)
ggplot2::ggsave(file.path(output_dir, "seurat_embedding.pdf"), embedding,
                width = 6, height = 4.7, bg = "white", device = grDevices::cairo_pdf)
print(cell_scores$coverage, row.names = FALSE)
cat("Scored 48 simulated cells and aggregated to four patients.\n")
