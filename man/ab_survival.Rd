\name{fit_ab_survival}
\alias{fit_ab_survival}
\alias{survival_combinations}
\alias{predict.panmod_ab_model}
\title{Fit in dataset A and score dataset B}
\description{
Search regularized Cox and weighted logistic configurations or native
feature-selection and survival-learner combinations.
Fit an expression model and clinical Cox in dataset A, then apply the fitted
coefficients and risk threshold to dataset B.
}
\usage{
fit_ab_survival(A, B = NULL, horizon, clinical = character(),
  screening = setdiff(clinical, stage), features = NULL, gene_sets = NULL,
  id = "sample_id", time = "time", event = "event", cohort = NULL,
  stage = NULL, reference_cohort = NULL, representations = NULL,
  gene_counts = c(24, 120, Inf), alpha = c(0, .4, 1),
  lambda_positions = seq(3L, 27L, 3L), path_length = 30L,
  families = c("cox", "logistic"), select_by = c("both", "auroc", "c_index"),
  workers = 1L, methods = NULL, combinations = NULL, combination_features = 48L,
  seed = 1L)

survival_combinations()

\method{predict}{panmod_ab_model}(object, newdata, data, ...)
}
\arguments{
  \item{A, B}{Each supplied dataset is a list with \code{expression}, a normalized
    features-by-patients matrix or patient-level score object, and \code{data},
    one metadata row per patient. Use unique patient IDs across A and B.
    Set \code{B = NULL} to fit and save models before receiving an assessment dataset.}
  \item{horizon}{Positive prediction horizon, in follow-up time units.}
  \item{clinical}{Predictor fields for the clinical and joint Cox models.
    Supply factors or characters for categorical predictors.}
  \item{screening}{Clinical predictors for the expression ranking and
    gene-weight fitting steps in A.}
  \item{features}{Candidate row names. Uses all rows of A by default,
    or the union of \code{gene_sets} when supplied.}
  \item{gene_sets}{Optional named list of gene-symbol vectors or data frame
    with \code{program} and \code{gene} columns to limit the candidate
    expression rows. Accepts the output of \code{\link{modification_sets}}.}
  \item{id, time, event}{Column names for IDs, positive follow-up times,
    and event codes. Use 1 for events and 0 for censoring.}
  \item{cohort}{Optional study column. A and B can each pool cohorts.
    The reported A and B metrics are each pooled within the supplied dataset.}
  \item{stage}{Optional stage column for stratifying the expression fit in A.}
  \item{reference_cohort}{A study in A for the common expression reference.
    Defaults to the largest eligible cohort in A.}
  \item{representations}{Options \code{"sample_rank"}, \code{"common_reference"},
    \code{"study_reference"}, or \code{"as_is"}. The default uses the first
    three with multiple A cohorts and the first two with a single A cohort.
    Patient-level score objects and single-feature matrices use
    \code{"as_is"} by default.}
  \item{gene_counts}{Largest numbers of ranked features to try.
    \code{Inf} means all shared features.}
  \item{alpha}{Elastic-net mixing parameters between 0 and 1.}
  \item{lambda_positions}{Positions along the regularization path to assess.}
  \item{path_length}{Requested number of penalty settings per path.}
  \item{families}{Fit Cox, horizon-weighted logistic, or both.}
  \item{select_by}{In-sample ranking measure in A. \code{"both"} uses the
    smaller of the AUROC gain and C-index gain over the clinical comparator.}
  \item{workers}{Parallel workers for the path search on Unix. Windows uses
    serial fitting.}
  \item{methods}{Optional method names from the configured family and alpha
    grid. Choose any of \code{"ridge_cox"}, \code{"elastic_net_cox"},
    \code{"lasso_cox"}, \code{"ridge_logistic"}, \code{"elastic_net_logistic"},
    and \code{"lasso_logistic"}. \code{NULL} searches the full configured grid.}
  \item{combinations}{Use \code{"all"} or combination IDs from
    \code{survival_combinations()}. The combination search uses one shared
    expression representation. \code{NULL} uses the regularization paths.}
  \item{combination_features}{Maximum size of the common nonconstant
    molecular feature panel ranked in A. \code{Inf} uses all eligible features.}
  \item{seed}{Random seed for the combination search and in-A tuning.}
  \item{object}{The fitted \code{model} field returned by
    \code{fit_ab_survival()}.}
  \item{newdata}{Expression or score matrix containing the saved panel rows.}
  \item{data}{For prediction, a metadata frame with patient IDs and clinical
    predictors. A study label identifies development reference distributions.}
  \item{...}{Additional arguments to the generic.}
}
\details{
When B is supplied, the expression panel comprises selected features measured
in both datasets. When A is supplied alone, the panel uses features measured
in A. Assessment requires the saved panel, including the rank background.
Every eligible patient in A contributes to fitting. Missing predictors are
handled by complete cases. Cox fitting retains right-censored records.
A new cohort uses the frozen common reference for the cohort-specific
rank transformation.

The search ranks expression using clinical Cox martingale residuals and
fits a gene score using the selected penalty path. The gene score enters
a second Cox model as a fixed offset with the clinical variables.
The Cox model is stratified by development study. The model and the median
risk cutoff are fixed in A. B receives those same parameters.

The performance table reports cumulative/dynamic IPCW AUROC and Harrell
C-index through \code{horizon}. A's metrics are in-sample performance.
B's metrics compare the clinical and joint models on the same eligible
patients. For a later cohort, pass a saved model to \code{\link{evaluate_survival}}.
The predictions measure relative risk.

The combination search uses native survival learners. It first restricts the
shared candidate panel using the clinical residual ranking in A. Each
selector then runs within that panel. The learner is fitted on all eligible
A patients and its score enters an A-fitted clinical Cox model with a learned
coefficient. The resulting parameters and risk cutoff are fixed for B.
Learners with internal tuning use folds within A. Package availability,
fit failures, feature sets and assessment status are recorded in the search table.
}
\value{
A \code{panmod_ab} list with \code{model}, \code{search}, \code{selected},
\code{methods}, \code{method_models}, \code{evaluation}, \code{coverage}, and
patient counts. \code{methods} reports the highest A-ranked configuration
for each method and its A and B metrics. \code{method_models} contains the
corresponding frozen models by method name. The search table includes all
attempted configurations, fit status, penalty and number of retained features.
\code{predict()} returns risk scores and risk groups.
\code{survival_combinations()} returns the IDs, labels, feature selectors and
learners of the 117 predefined strategies. In combination mode the result
also records the shared molecular panel in \code{combination_pool}.
}
