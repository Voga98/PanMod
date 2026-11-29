library(panmod)

sets <- modification_sets()
genes <- unique(c(unlist(sets, use.names = FALSE), head(bulk_background(), 130)))
samples <- sprintf("S%02d", seq_len(12L))
values <- sin(seq_len(length(genes) * length(samples)) / 50) +
  cos(seq_len(length(genes) * length(samples)) / 71)
expr <- matrix(values, length(genes), dimnames = list(genes, samples))
scores <- score_bulk(expr, sets)
print(scores)

palette <- panmod_palette("iris")
p_heatmap <- plot_scores(scores, scale = "percentile", cluster = "both", palette = palette)
p_distributions <- plot_score_distributions(scores, palette = palette)
p_rna_m6a <- p_distributions[["RNA m6A"]]
p_network <- NULL
if (requireNamespace("igraph", quietly = TRUE) && requireNamespace("ggrepel", quietly = TRUE)) {
  p_network <- plot_score_network(scores, palette = palette, min_abs_cor = .5)
}
if (interactive()) print(p_heatmap)
