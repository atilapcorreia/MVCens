#' Estimate a matrix-variate model by ECM
#'
#' Estimate model parameters from a sample of matrix observations. Supports
#' complete data and, for `MVNC` and `MVSNC`, interval-censored or missing
#' entries. Use the returned convergence information to assess the numerical
#' fit before interpreting estimates.
#'
#' @param model One of `MVN`, `MVNC`, `MVSN`, `MVSNC`, `MVST`, `MVRSN`,
#'   `MVHSN`, or `MVREN`; case-insensitive. `MVNIG` and `MVVG` cannot be fitted.
#' @param X Numeric `p` by `q` by `n` sample array. Complete-data models require
#'   finite observations. For censored models, observed entries contain their
#'   values and censored entries contain lower interval limits. No `NA` values
#'   are allowed; see the encoding below. `MVHSN` requires at least three
#'   observations for its default initialization.
#' @param cc Binary array with the same dimensions as `X`, required for
#'   `MVNC` and `MVSNC`: `0` for observed and `1` for censored or missing.
#'   Ignored by complete-data models.
#' @param LS Upper-limit array with the same dimensions as `X`, required for
#'   `MVNC` and `MVSNC`. Values are used where `cc = 1`; ignored otherwise.
#' @param precision Positive finite convergence tolerance; default `1e-6`.
#' @param max_iter Positive integer iteration limit; default `500`.
#'   Reaching the limit does not imply convergence.
#' @param samples Deprecated alias used only when `X = NULL`; emits a warning.
#' @param epsilon Positive numerical stabilization tolerance for `MVSN`,
#'   `MVSNC`, and `MVST`; `NULL` uses `1e-8`.
#' @param nu Initial degrees of freedom for `MVST`, strictly greater than two;
#'   `NULL` uses `4`. Fixed at this value when `get.nu = FALSE`.
#' @param get.nu Logical MVST control; `NULL` uses `TRUE` (estimate `nu`).
#' @param nu_bounds Length-two increasing interval above two for the MVST
#'   degrees-of-freedom update; `NULL` uses `c(2.01, 150)`.
#' @param normalize_Psi Logical MVRSN control; `NULL` uses `TRUE`, rescaling
#'   `Psi` to determinant one and compensating in `Sigma`.
#' @param M_init,A_init Optional finite `p` by `q` initial matrices for
#'   `MVRSN`, `MVHSN`, and `MVREN`. `NULL` uses model-specific initialization.
#' @param Sigma_init,Psi_init Optional symmetric positive-definite initial
#'   matrices of dimensions `p` by `p` and `q` by `q` for those models.
#' @param q_policy MVREN handling of a numerically near-singular conditional
#'   precision matrix: `"warn"` (regularize and warn; default), `"strict"`
#'   (stop), or `"regularize"` (regularize silently). See [dmvren()].
#' @param verbose Logical iteration output for `MVRSN`, `MVHSN`, and `MVREN`.
#'   `NULL` uses `TRUE` for MVRSN/MVREN and `FALSE` for MVHSN.
#' @param eig_floor Positive MVRSN eigenvalue floor; `NULL` uses `1e-8`.
#' @param monotone_tol Nonnegative MVRSN tolerance for likelihood decreases;
#'   `NULL` uses `1e-7`.
#' @param progress_callback Optional function for `MVREN` or `MVHSN`. MVREN
#'   supplies named arguments `iteration`, `max_iter`, and `criterion`.
#'   MVHSN supplies one progress list containing `stage`, `iteration`, `current`, and
#'   `total`, with additional stage-specific fields. `NULL` disables it.
#'
#' @return A model-specific list with estimated `M`, `Sigma`, and `Psi`,
#'   scalar final `loglik`, `BIC`, `iterations`, and logical `converged`.
#'   Asymmetric models also return `A`; MVST returns `nu`; MVREN returns
#'   its fixed unit-rate vector `lambda`. Location and Gaussian scale
#'   estimates need not equal the marginal mean and covariance.
#'
#'   Most models return `loglik_history`, final stopping `criterion`,
#'   `monotone`, and `monotone_drops`. MVHSN instead exposes iteration
#'   `history`, `termination_reason`, `monotone_loglik`, `stationary`, and
#'   `final_e_step_resolved`, plus grouped `estimates`, `convergence`, and
#'   `diagnostics`. Not every diagnostic is implemented for every model.
#'   `converged` means that the configured stopping rule was met; it does
#'   not establish a global maximum or validate model assumptions. MVHSN
#'   stationarity and final E-step diagnostics must be inspected separately.
#'
#' @section Censoring and missingness:
#'   At each entry with `cc = 1`, the unknown value lies between `X` and `LS`.
#'   Use `X = -Inf` and `LS = Inf` for a missing entry, `X = -Inf` for
#'   left censoring, or `LS = Inf` for right censoring. Observed entries
#'   (`cc = 0`) must be finite. A sample with no information (all entries
#'   missing with infinite bounds) is rejected. Generated censored data
#'   can be passed as `X = d$X.cens`, `cc = d$cc`, and `LS = d$LS`.
#'
#' @details Controls that do not apply to the selected model are ignored.
#'   In particular, supplying `cc` and `LS` to a complete-data model does
#'   not enable censored fitting. Covariance identification and stopping
#'   rules follow the selected model. MVHSN uses numerical truncated moments
#'   from MomTrunc and normal probabilities; cost increases with matrix size.
#'
#' @examples
#' set.seed(123)
#' M <- matrix(0, 2, 2)
#' x <- mv_random("MVN", 12, M, Sigma = diag(2), Psi = diag(2))
#' fit <- mv_fit("MVN", x, max_iter = 2)
#' fit[c("loglik", "iterations", "converged")]
#'
#' \donttest{
#' # Low iteration limits illustrate syntax, not a converged analysis.
#' d <- mv_random("MVNC", 12, M, Sigma = diag(2), Psi = diag(2), cens = .2)
#' fit_c <- mv_fit("MVNC", d$X.cens, cc = d$cc, LS = d$LS, max_iter = 2)
#' h <- mv_random("MVHSN", 8, M, matrix(.2, 2, 2), diag(2), diag(2))
#' fit_h <- mv_fit("MVHSN", h, max_iter = 1)
#' fit_h[c("converged", "termination_reason", "stationary")]
#' }
#' @family MVCens main interface
#' @export
mv_fit <- function(model, X = NULL, cc = NULL, LS = NULL,
                   precision = 1e-6, max_iter = 500L,
                   samples = NULL,
                   epsilon = NULL, nu = NULL, get.nu = NULL,
                   nu_bounds = NULL, normalize_Psi = NULL,
                   M_init = NULL, A_init = NULL,
                   Sigma_init = NULL, Psi_init = NULL,
                   q_policy = NULL, verbose = NULL,
                   eig_floor = NULL, monotone_tol = NULL,
                   progress_callback = NULL) {
  if (is.null(X) && !is.null(samples)) {
    X <- samples
    warning("'samples' is deprecated; use 'X'.", call. = FALSE)
  }
  if (is.null(X)) stop("'X' must be supplied.", call. = FALSE)

  spec <- get_model_spec(model, require_fit = TRUE)

  run_ecm_model(
    spec = spec, X = X, cc = cc, LS = LS,
    precision = precision, max_iter = max_iter,
    epsilon = epsilon, nu = nu, get.nu = get.nu,
    nu_bounds = nu_bounds, normalize_Psi = normalize_Psi,
    M_init = M_init, A_init = A_init,
    Sigma_init = Sigma_init, Psi_init = Psi_init,
    q_policy = q_policy, verbose = verbose,
    eig_floor = eig_floor, monotone_tol = monotone_tol,
    progress_callback = progress_callback
  )
}
