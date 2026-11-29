\name{fit_survival}
\alias{fit_survival}
\alias{evaluate_survival}
\alias{predict.panmod_model}
\title{Train and assess regularized survival models}
\description{
Train Cox candidates using patient-level molecular features and optional
clinical variables. Compare their discrimination on matched patients in
each assessment cohort.
}
\usage{
fit_survival(x, data, horizon, clinical = character(), features = NULL,
  id = "sample_id", time = "time", event = "event", cohort = NULL,
  methods = c("ridge", "lasso", "elastic_net"), folds = 5L, seed = 1L)

\method{predict}{panmod_model}(object, newdata, data, ...)

evaluate_survival(object, x, data, cohort = object$columns$cohort,
  assessment = c("held_out", "apparent"))
}
\arguments{
  \item{x, newdata}{Patient-level score object or numeric features-by-patients
    matrix. Give every patient a unique column ID across all cohorts.}
  \item{data}{One row per patient. For prediction, provide patient ID and
    fitted clinical variables. Training and assessment also require follow-up
    times and event indicators.}
  \item{horizon}{Positive assessment time in the units of \code{time}.}
  \item{clinical}{Clinical column names. Numeric columns are continuous.
    Character and factor columns are categorical.}
  \item{features}{Molecular row names to use. \code{NULL} uses all rows.}
  \item{id, time, event}{Metadata columns identifying patient, positive
    follow-up time and event indicator (1 for event and 0 for censoring).}
  \item{cohort}{Metadata column for the cohort label.}
  \item{methods}{Any of \code{"ridge"}, \code{"lasso"}, and
    \code{"elastic_net"}. The elastic-net mixing parameter is 0.5.}
  \item{folds}{Number of patient folds when cohort holdout is unavailable.
    The number is capped by available events and patients.}
  \item{seed}{Random seed for patient-fold assignments.}
  \item{object}{A trained \code{panmod_model}, or for assessment, a frozen
    \code{panmod_ab_model} from \code{\link{fit_ab_survival}}.}
  \item{assessment}{\code{"held_out"} checks for overlap with fitted
    patient IDs. \code{"apparent"} allows evaluation on fitted patients.}
  \item{...}{Additional arguments to the generic.}
}
\details{
The workflow uses complete cases. Follow-up is truncated at the horizon.
Clinical predictors are shared across the clinical Cox and molecular models
and are unpenalized. Cox models use Breslow ties. The baseline is a null Cox when the clinical design is
empty. Lambda and model choice use cross-validated deviance within development.
When at least three cohorts each have three eligible events, each development
cohort supplies one holdout fold. Otherwise folds are stratified by patient
event status. The final candidates are fitted on the complete development set.

Apply the same expression processing and gene universe in development and
assessment. Evaluation reports cumulative/dynamic IPCW AUROC and Harrell
C-index truncated at the chosen horizon. All models are evaluated on the
same patients within each cohort. Early censoring is handled by the
survival estimators. The median development linear predictor defines the
risk-group cutoff for the selected model.

For an A/B model, assessment uses the saved expression reference, coefficients,
risk direction and cutoff. Clinical and joint scores are evaluated by cohort.
}
\value{
\code{fit_survival()} returns a \code{panmod_model} with candidate results,
coefficients, training folds, fitted clinical encoding, and cutoff.
\code{predict()} returns model linear predictors and risk groups.
\code{evaluate_survival()} returns a \code{panmod_evaluation} with cohort
metrics, ROC coordinates, and patient predictions.
}
