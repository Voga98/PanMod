\name{plot_scores}
\alias{plot_scores}
\alias{plot_score_distributions}
\alias{plot_embedding}
\alias{plot_performance}
\alias{plot_roc}
\alias{plot_km}
\alias{plot_ab_search}
\alias{plot_ab_comparison}
\alias{plot_risk_table}
\title{Plot expression scores and survival results}
\description{
Draw score heatmaps, violin distributions, embedding feature maps and
survival model performance from PanMod objects. Plots use Arial.
}
\usage{
plot_scores(object, groups = NULL, programs = NULL,
  type = c("heatmap", "violin", "distribution"), scale = TRUE, ncol = 4L,
  palette = "lagoon", cluster = c("rows", "both", "columns", "none"))
plot_score_distributions(object, groups = NULL, programs = NULL,
  palette = "lagoon")
plot_embedding(object, seurat, programs = NULL, reduction = "umap",
  point_size = 0.35, ncol = 4L, palette = "lagoon")
plot_performance(object, cohort = NULL, models = NULL)
plot_roc(object, cohort = NULL, models = NULL, overlay = NULL)
plot_km(object, cohort = NULL, time_label = "Follow-up time", conf_int = TRUE,
  overlay = NULL, event_probability = FALSE, times = NULL, line_width = .46,
  risk_table = FALSE)
plot_ab_search(object, gene_count = NULL, labels = TRUE)
plot_ab_comparison(object, metric = c("both", "c_index", "auroc"), palette = "lagoon",
  top = NULL)
plot_risk_table(object, cohort = NULL, times = NULL)
}
\arguments{
  \item{object}{A PanMod score object for score plots, or a
    \code{panmod_evaluation} or \code{panmod_ab} for survival plots.
    \code{plot_ab_search()} and \code{plot_ab_comparison()} require a
    \code{panmod_ab} result.}
  \item{groups}{Group per score column, in column order or named by column ID.
    The grouped heatmap uses the within-group median.}
  \item{programs}{Program names. \code{NULL} uses every program in the score
    object.}
  \item{type}{Heatmap, violin with box plot, or horizontal density with
    median and interquartile range. The horizontal distribution also
    displays the individual scores for groups of up to 40.}
  \item{scale}{Heatmap colour scale. \code{TRUE} centres and scales each
    visible row. \code{FALSE} uses raw scores. \code{"percentile"} locates
    each value in the original pooled distribution for that program.}
  \item{ncol}{Number of columns in feature maps or distribution panels.}
  \item{palette}{A built-in name or a list of colours. See
    \code{\link{panmod_palette}}.}
  \item{cluster}{Select heatmap dendrograms. Uses average linkage and a
    distance of one minus Spearman correlation.}
  \item{seurat}{Seurat object containing the original scored cells and a
    two-dimensional embedding.}
  \item{reduction}{Name of the Seurat reduction to plot. The first two
    coordinates are used.}
  \item{point_size}{Size of embedding points.}
  \item{cohort}{Cohort labels to display. \code{NULL} uses all cohorts.}
  \item{models}{Model identifiers from the evaluation table. Defaults to all
    fitted models for performance plots and clinical plus the selected model
    for ROC curves.}
  \item{time_label}{Label for the Kaplan--Meier time axis.}
  \item{conf_int}{Display 95 percent Kaplan--Meier confidence bands.}
  \item{overlay}{Draw scores for different datasets on common axes.
    The default overlays results for A and B without a risk table.
    A Kaplan--Meier plot with a risk table defaults to side-by-side cohorts.}
  \item{event_probability}{The default displays Kaplan--Meier survival
    probability for the event supplied when the model was evaluated.
    Set to \code{TRUE} to display one minus that probability.}
  \item{times}{Time-axis breaks for the plot or times for the risk table.}
  \item{line_width}{Line width of the Kaplan--Meier steps in ggplot units.}
  \item{risk_table}{Add counts at risk for both risk groups at the time
    breaks. Requires \pkg{patchwork}.}
  \item{gene_count}{Show a specified candidate count in the heatmap.
    With \code{NULL}, each cell uses the best A-ranked count for the
    given expression representation, model and penalty position. In
    combination mode use \code{NULL} to show one row per evaluable strategy.}
  \item{labels}{Show discrimination values in the heatmap cells.}
  \item{metric}{The default displays Harrell C-index and time-dependent
    AUROC together. Each row uses the same A-ranked configuration across
    metrics and datasets. Select \code{"c_index"} or \code{"auroc"} for a
    single metric.}
  \item{top}{Show up to this many strategies in A's selection order.
    With \code{NULL}, the combined view shows every strategy with all
    displayed scores. An evaluable clinical Cox comparison is shown above
    the strategy rows.}
}
\value{
\code{plot_score_distributions()} returns a named list of independent
\pkg{ggplot2} objects, one for each requested program. A program with no
finite scores receives a labelled empty plot. The other functions return
a single \pkg{ggplot2} object. With \code{risk_table = TRUE},
\code{plot_km()} returns the plot and aligned table as a \pkg{patchwork}
composition.
}
