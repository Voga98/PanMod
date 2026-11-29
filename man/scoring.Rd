\name{score_bulk}
\alias{score_bulk}
\alias{score_seurat}
\alias{modification_sets}
\alias{bulk_background}
\alias{aggregate_scores}
\alias{as.data.frame.panmod_scores}
\title{Score modification regulator expression programs}
\description{
Select the study gene sets, add custom signatures, and score bulk samples or
individual cells. Inspect gene coverage alongside each score.
}
\usage{
modification_sets(builtin = NULL, custom = list())
bulk_background()

score_bulk(x, gene_sets = modification_sets(), background = NULL,
  min_coverage = 0)

score_seurat(object, gene_sets = modification_sets(), assay = "RNA",
  layer = "counts", max_rank = 1500L, n_cores = 1L, min_coverage = 0)

aggregate_scores(object, patient)

\method{as.data.frame}{panmod_scores}(x, row.names = NULL, optional = FALSE, ...)
}
\arguments{
  \item{builtin}{Built-in program names. \code{NULL} selects all 14.
    Use \code{character()} to select custom signatures only.}
  \item{custom}{Named list of gene-symbol vectors or a data frame with
    \code{program} and \code{gene} columns.}
  \item{x}{Normalized numeric bulk expression matrix with human HGNC symbols
    in rows and sample IDs in columns, or a score object for
    \code{as.data.frame()}.}
  \item{gene_sets}{Named list returned by \code{modification_sets()}, a
    named list of gene-symbol vectors, or a data frame with \code{program}
    and \code{gene} columns. Each row pairs one program with one HGNC
    gene symbol.}
  \item{background}{Symbols defining the ranking universe. \code{NULL} uses
    all input rows. Supply \code{bulk_background()} for the study universe,
    or an explicit common set of measured genes for new cohorts.}
  \item{object}{A Seurat object for \code{score_seurat()}; a cell-level
    score object for \code{aggregate_scores()}.}
  \item{assay}{The Seurat RNA assay.}
  \item{layer}{A nonnegative RNA expression layer. Use \code{"data"} for
    log-normalized RNA. Split layers are restricted to their shared genes.}
  \item{max_rank}{Highest rank considered by UCell, capped at the
    number of measured genes.}
  \item{n_cores}{Number of UCell workers.}
  \item{min_coverage}{Minimum fraction of the signature's genes that must
    be measured. The default accepts every signature with measured genes.
    Signatures below this fraction receive missing scores.}
  \item{patient}{Patient ID per cell, ordered like the score columns or
    named with cell IDs.}
  \item{row.names, optional, ...}{Arguments passed to
    \code{\link[base]{as.data.frame}} for the transposed score matrix.}
}
\details{
Bulk scores use rank-based ssGSEA with exponent 0.25, average ranks for ties,
and no final range normalization. Seurat scores use UCell. Scoring uses
measured genes and reports coverage. Programs with zero overlap, or bulk
programs that span the entire background, have missing scores. Patient
aggregation computes cell-score means and stores the number of cells.
Interpret scores as expression signatures of regulators.
}
\value{
\code{modification_sets()} returns a named list. \code{bulk_background()}
returns a character vector. The scoring and aggregation functions return a
\code{panmod_scores} object containing a programs-by-observations
\code{scores} matrix, \code{coverage} table, and scoring settings.
\code{as.data.frame()} returns a table with one row per observation and one
column per program. Observation IDs are row names.
}
\examples{
sets <- modification_sets(
  builtin = "Lactylation",
  custom = list(MySet = c("LDHA", "GAPDH"))
)
genes <- unique(c(unlist(sets, use.names = FALSE), "ACTB"))
x <- matrix(seq_len(length(genes) * 3L), ncol = 3L,
            dimnames = list(genes, c("S1", "S2", "S3")))
score_bulk(x, sets)
}
