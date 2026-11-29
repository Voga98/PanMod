\name{explain_survival}
\alias{explain_survival}
\alias{plot_shap}
\alias{meta_survival}
\alias{plot_meta}
\title{Explain frozen survival scores and pool cohort hazard ratios}
\description{
Compute feature contributions to a frozen prediction and summarize the
association of the frozen score with survival across studies.
}
\usage{
explain_survival(object, x, data, background, max_samples = 64L,
  background_size = 32L, seed = 1L)
plot_shap(object, top = 12L, palette = "lagoon")
meta_survival(object, cohort = NULL, type = c("group", "continuous"))
plot_meta(object, palette = "lagoon")
}
\arguments{
  \item{object}{For \code{explain_survival()}, a fitted model or an A/B result.
    For \code{meta_survival()}, the result of \code{evaluate_survival()} with
    study-level cohort labels. Each plot takes the corresponding result.}
  \item{x}{Gene-by-patient expression or patient-level scores, as supplied
    to \code{predict()}.}
  \item{data}{Patient identifiers and model covariates.}
  \item{background}{A list with \code{expression} and \code{data} taken from
    the reference population, typically the development cohort.}
  \item{max_samples, background_size}{Maximum complete target and reference
    patients. Use \code{Inf} for all complete patients.}
  \item{seed}{Seed for sampling and the Kernel SHAP calculation.}
  \item{top}{Number of features to display by mean absolute SHAP value.}
  \item{palette}{A built-in name or a list of colours. See
    \code{\link{panmod_palette}}.}
  \item{cohort}{Cohort labels to pool. \code{NULL} uses all study labels
    present in the evaluation.}
  \item{type}{Compare the frozen higher- and lower-risk groups, or estimate
    the hazard ratio per unit of the continuous frozen score.}
}
\details{
SHAP contributions use the predictors on the scale supplied to the
frozen learner after its expression transformation and clinical encoding.
Additive terms use exact contributions. Native learners with multiple
molecular inputs use the optional \pkg{kernelshap} package. The background
mean score plus the contributions recovers the frozen risk score. Cohort
expansion and outcome data are unnecessary for computing SHAP.

For Meta-analysis, provide distinct study cohorts with the same endpoint,
time origin and time units. Cox regression estimates the effect within
each cohort over the model's follow-up horizon. The grouped analysis uses
the same cutoff throughout. The pooled results use inverse-variance
common-effect and REML random-effects estimates via \pkg{metafor}. The
random-effects interval uses the modified Knapp--Hartung adjustment.
The cohort table records inestimable effects and the pooled table records
how many cohorts contributed.
}
\value{
\code{explain_survival()} returns the SHAP matrix, model input values,
baseline, frozen predictions, mean absolute SHAP values and a
reconstruction check. \code{meta_survival()} returns the cohort-level
and pooled hazard ratios with 95 percent confidence intervals and
heterogeneity estimates. Each plot function returns a \pkg{ggplot2} object.
}
\seealso{\code{\link{evaluate_survival}}, \code{\link{plot_km}}}
