\name{panmod_palette}
\alias{panmod_palette}
\title{Palettes for score plots}
\description{
Use one palette across heatmaps, score distributions, networks, and Seurat
feature plots. To customise a palette, edit the fields of the returned list
and pass it to a plotting function.
}
\usage{
panmod_palette(name = NULL)
}
\arguments{
  \item{name}{One of \code{"lagoon"}, \code{"iris"}, \code{"cobalt"} and
    \code{"forest"}. \code{NULL} lists the available names.}
}
\value{
A character vector of names, or a list with three colour settings.
\describe{
  \item{\code{diverging}}{Three colours for low, middle and high values.
    The first and last colours mark negative and positive network edges.}
  \item{\code{sequential}}{At least two colours from lowest to highest,
    for raw heatmap scores and Seurat feature maps.}
  \item{\code{groups}}{Colours for categorical groups. An unnamed vector
    follows the grouping order. Named colours can override individual groups.}
}
}
\examples{
panmod_palette()
my_palette <- panmod_palette("iris")
my_palette$diverging <- c("#223C87", "#FAF8F4", "#BE4865")
my_palette$groups <- c(Tumour = "#AC3B65", Normal = "#157A7B")
}
