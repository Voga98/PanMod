\name{score_correlations}
\alias{score_correlations}
\alias{plot_score_network}
\title{Inspect correlations among modification scores}
\description{
Estimate correlations between scores, optionally pooling within-group effects
by their median. Draw a network with node sizes indicating the number of
displayed connections. Edge width indicates absolute correlation, and solid
and dashed edges indicate positive and negative correlations, respectively.
}
\usage{
score_correlations(object, programs = NULL, groups = NULL,
  method = c("spearman", "pearson"), min_n = 3L)

plot_score_network(object, programs = NULL, groups = NULL,
  method = c("spearman", "pearson"), min_n = 3L, min_abs_cor = .30,
  min_agreement = .80, node_groups = NULL, palette = "lagoon", seed = 7L,
  label_mode = c("auto", "name", "number", "none"))
}
\arguments{
  \item{object}{A \code{panmod_scores} object.}
  \item{programs}{Programs to compare. Defaults to all programs.}
  \item{groups}{Optional group per observation, in column order or named
    by observation ID. Computes correlations separately within groups.}
  \item{method}{Spearman rank or Pearson correlation.}
  \item{min_n}{Minimum number of complete pairs within a group or the pooled
    dataset.}
  \item{min_abs_cor}{Minimum absolute correlation for a displayed edge.}
  \item{min_agreement}{Minimum fraction of evaluable groups with the same
    direction as the median correlation.}
  \item{node_groups}{Optional node classes in program order or named by
    program. The default uses the study molecule classes.}
  \item{palette}{A built-in name or a list from \code{\link{panmod_palette}}.}
  \item{seed}{Integer seed for the network layout and label placement.}
  \item{label_mode}{Use program names, numbers, or no node labels. The
    default \code{"auto"} uses names for up to 18 programs with names
    up to 34 display columns when \pkg{ggrepel} is available. It uses
    numbers otherwise.}
}
\details{
The grouped estimate is the unweighted median of evaluable group
correlations. Within-group correlations and sample counts use observations
with both scores present. Groups with insufficient paired observations or
zero variance are omitted. For single-cell data, patient-level scores can
be supplied via \code{\link{aggregate_scores}}.

The node key is available as
\code{plot$data[, c("id", "program", "category", "colour", "degree")]},
where \code{plot} is the returned object. For networks with more than eight
classes, the key gives the class colors. A caption describes the number of
paired observations when a displayed edge uses fewer than ten.
}
\value{
\code{score_correlations()} returns one row per unordered program pair, with
its correlation, count of contributing observations, number of evaluable
groups, and direction agreement fraction. \code{plot_score_network()}
returns a \pkg{ggplot2} object. Drawing the network requires \pkg{igraph}.
Repelling program names uses \pkg{ggrepel}.
}
