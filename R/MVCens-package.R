#' MVCens: Matrix-Variate Models with Censoring and Asymmetry
#'
#' MVCens provides a common interface for generating, fitting, and evaluating
#' matrix-variate normal, censored, skewed, and heavy-tailed models. The main
#' user workflow is built around [mv_random()], [mv_fit()], and
#' [mv_monte_carlo()]. Lower-level density, log-likelihood, moment, and
#' reference-parameter functions are also available for direct calculations.
#'
#' @section Main workflow:
#'
#' - Use [mv_random()] to generate matrix-valued observations.
#' - Use [mv_fit()] to estimate a registered model by ECM.
#' - Use [mv_monte_carlo()] to assess an estimator in repeated samples.
#'
#' @section Supported models:
#' \tabular{llll}{
#'   Model \tab Generation \tab Fitting/Monte Carlo \tab Censored/missing data \cr
#'   MVN \tab Yes \tab Yes \tab No \cr
#'   MVNC \tab Yes \tab Yes \tab Yes \cr
#'   MVSN \tab Yes \tab Yes \tab No \cr
#'   MVSNC \tab Yes \tab Yes \tab Yes \cr
#'   MVST \tab Yes \tab Yes \tab No \cr
#'   MVRSN \tab Yes \tab Yes \tab No \cr
#'   MVHSN \tab Yes \tab Yes \tab No \cr
#'   MVREN \tab Yes \tab Yes \tab No \cr
#'   MVNIG \tab Yes \tab No \tab Generation only \cr
#'   MVVG \tab Yes \tab No \tab No
#' }
#' See [mv_fit()] for interval and missing-value encoding. Complete-data
#' models do not interpret `NA` as a missing-data instruction.
#' @section Numerical convention:
#' Matrix observations are stored in arrays of dimensions `p` by `q` by `n`.
#' Covariance structures use a `p` by `p` row component (`Sigma`) and a `q` by
#' `q` column component (`Psi`). Vectorization stacks columns, so the
#' Gaussian covariance is `kronecker(Psi, Sigma)`. Location and Gaussian
#' scale components need not be the marginal mean and covariance. Consult each function's help page for its
#' model-specific arguments and return value.
#'
#' @seealso [mv_random()], [mv_fit()], [mv_monte_carlo()]
#' @aliases MVCens
#' @docType package
#' @name MVCens-package
"_PACKAGE"
