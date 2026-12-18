#' Generate matrix-valued observations
#'
#' Simulate independent matrix observations for a registered model. Use
#' [mv_fit()] for estimation and [mv_monte_carlo()] for repeated simulation
#' and fitting. Model availability and array conventions are listed in
#' [MVCens-package].
#'
#' @param model One of `MVN`, `MVNC`, `MVSN`, `MVSNC`, `MVST`, `MVRSN`,
#'   `MVHSN`, `MVREN`, `MVNIG`, or `MVVG`; case-insensitive.
#' @param n Positive integer number of observations.
#' @param M Finite numeric `p` by `q` location matrix. For asymmetric models,
#'   the location need not equal the distribution mean.
#' @param A Finite numeric `p` by `q` latent-effect matrix, required except
#'   for `MVN` and `MVNC`, which ignore it. Default `NULL`.
#' @param Sigma,Psi Symmetric positive-definite matrices of dimensions
#'   `p` by `p` and `q` by `q`. These describe the Gaussian covariance
#'   components or mixture scales, not generally the marginal covariance.
#' @param cens Proportion in `[0, 1]`, required for `MVNC` and `MVSNC`.
#'   For `MVNIG`, `NULL` means zero. Ignored by other models. Selection is
#'   based on a pooled empirical quantile, so ties can affect the realized
#'   proportion. A wholly missing sample (`cens = 1`, `Ind = 2`) is rejected.
#' @param Ind Mechanism for censored generation: `1` (default) for intervals,
#'   `2` for missing entries, or `3` for both. Used only by `MVNC`, `MVSNC`,
#'   and `MVNIG`.
#' @param nu Positive degrees of freedom, required for `MVST`; ignored otherwise.
#'   The fitting interface requires `nu > 2` even though generation allows
#'   any positive value.
#' @param lambda Optional positive rate vector of length `p` for `MVREN`.
#'   Only unit entries are accepted by this interface; `NULL` uses ones.
#' @param gamma_tilde Positive inverse-Gaussian parameter for `MVNIG`;
#'   default `2`.
#' @param rate Positive Gamma rate for `MVVG`; default `1`.
#' @param return_latent Logical, default `FALSE`. Return latent variables
#'   for `MVRSN`, `MVHSN`, and `MVREN`; ignored by other models.
#'
#' @return Usually a numeric `p` by `q` by `n` array. Exceptions:
#' \describe{
#'   \item{Censored generation}{`MVNC` and `MVSNC` return `X.cens`, `cc`,
#'     and `LS`, all arrays of that shape. `MVNIG` always returns this list
#'     and also `X.or`, the original complete sample, even when `cens = 0`.
#'     Their encoding is described in [mv_fit()].}
#'   \item{Latent output}{With `return_latent = TRUE`, `MVRSN` and `MVREN`
#'     return a list containing `X` and `W`, where `W` is `n` by `p`.
#'     `MVHSN` returns `X`, `W`, and `V` as `p` by `q` by `n` arrays,
#'     plus generating parameters and metadata.}
#' }
#'
#' @details Call `set.seed()` before generation for reproducible samples.
#'   `MVNIG` and `MVVG` support generation only. Censoring options do not
#'   add censoring support to a complete-data model.
#'
#' @examples
#' set.seed(123)
#' M <- matrix(0, 2, 2)
#' A <- matrix(.2, 2, 2)
#' x <- mv_random("MVN", 8, M, Sigma = diag(2), Psi = diag(2))
#' dim(x)
#'
#' # The same arguments select another complete-data model.
#' h <- mv_random("MVHSN", 8, M, A, diag(2), diag(2), return_latent = TRUE)
#' names(h)
#'
#' d <- mv_random("MVSNC", 8, M, A, diag(2), diag(2), cens = .2, Ind = 3)
#' names(d)
#'
#' # Additional model parameters are explicit.
#' t <- mv_random("MVST", 8, M, A, diag(2), diag(2), nu = 6)
#' g <- mv_random("MVVG", 8, M, A, diag(2), diag(2), rate = 1.5)
#' @family MVCens main interface
#' @export
mv_random <- function(model, n, M, A = NULL, Sigma, Psi,
                      cens = NULL, Ind = 1L, nu = NULL, lambda = NULL,
                      gamma_tilde = 2, rate = 1,
                      return_latent = FALSE) {
  spec <- get_model_spec(model)
  n <- validate_positive_integer(n, "n")

  switch(
    spec$name,
    MVN = {
      spec$validate(M = M, Sigma = Sigma, Psi = Psi, mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi)
    },
    MVNC = {
      spec$validate(M = M, Sigma = Sigma, Psi = Psi,
                    cens = cens, Ind = Ind, mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi,
                    cens = cens, Ind = Ind)
    },
    MVSN = {
      spec$validate(M = M, A = A, Sigma = Sigma, Psi = Psi,
                    mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi)
    },
    MVSNC = {
      spec$validate(M = M, A = A, Sigma = Sigma, Psi = Psi,
                    cens = cens, Ind = Ind, mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi,
                    cens = cens, Ind = Ind)
    },
    MVST = {
      if (is.null(nu)) {
        stop("'nu' must be supplied when model = 'MVST'.", call. = FALSE)
      }
      spec$validate(M = M, A = A, Sigma = Sigma, Psi = Psi,
                    nu = nu, mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi, nu = nu)
    },
    MVRSN = {
      spec$validate(M = M, A = A, Sigma = Sigma, Psi = Psi,
                    mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi,
                    return_latent = return_latent)
    },
    MVHSN = {
      spec$validate(M = M, A = A, Sigma = Sigma, Psi = Psi, mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi,
                    return_latent = return_latent)
    },
    MVREN = {
      spec$validate(M = M, A = A, Sigma = Sigma, Psi = Psi,
                    lambda = lambda, mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi,
                    lambda = lambda, return_latent = return_latent)
    },
    MVNIG = {
      if (is.null(cens)) cens <- 0
      spec$validate(M = M, A = A, Sigma = Sigma, Psi = Psi,
                    cens = cens, Ind = Ind, gamma_tilde = gamma_tilde,
                    mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi,
                    cens = cens, Ind = Ind, gamma_tilde = gamma_tilde)
    },
    MVVG = {
      spec$validate(M = M, A = A, Sigma = Sigma, Psi = Psi,
                    rate = rate, mode = "generate")
      spec$generate(n = n, M = M, A = A, Sigma = Sigma, Psi = Psi,
                    rate = rate)
    },
    stop(sprintf("Unsupported model '%s'.", spec$name), call. = FALSE)
  )
}
