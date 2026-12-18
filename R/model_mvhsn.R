mvcens_spec_mvhsn <- function() {
  new_model_spec(
    name = "MVHSN",
    validate = function(X = NULL, M = NULL, A = NULL, Sigma = NULL,
                        Psi = NULL, mode) {
      if (mode == "fit") validate_mvn_input(X)
      else validate_mvhsn_parameters(M, A, Sigma, Psi)
      invisible(TRUE)
    },
    loglik = function(X, M, A, Sigma, Psi, ...) sum(dmvhsn(X, M, A, Sigma, Psi, log = TRUE, ...)),
    generate = function(n, M, A, Sigma, Psi, return_latent = FALSE) {
      result <- rmvhsn(n, M, A, Sigma, Psi, keep_latent = return_latent)
      if (return_latent) result else result$X
    },
    parameter_count = mvhsn_parameter_count,
    fit = function(X, cc = NULL, LS = NULL, precision, max_iter, ...) {
      mvhsn_ecm(X, max_iter = max_iter, tolerance = precision, ...)
    }
  )
}


# MVHSN follows the common generation, fitting and Monte Carlo interfaces.
#' @importFrom stats rnorm setNames
#' @importFrom utils tail
NULL



# Canonical data-generation utilities for the MVHSN article.
#
# Vectorization follows R's column-major convention. If
# V = L_sigma %*% Z %*% t(L_psi), then
# Cov(vec(V)) = Psi %x% Sigma.

mvhsn_initial_parameters <- function() {
  M <- matrix(
    c(
      0.5, 1.0, 0.5, 1.0,
      1.0, 1.0, 0.5, 0.5,
      1.5, 1.5, 1.0, 1.5
    ),
    nrow = 3L, ncol = 4L, byrow = TRUE
  )

  A <- matrix(
    c(
      0.18, 0.25, 0.71, 1.62,
      0.73, 1.42, 1.16, 0.83,
      0.22, 0.02, 0.13, 0.81
    ),
    nrow = 3L, ncol = 4L, byrow = TRUE
  )

  Sigma <- matrix(
    c(
      0.100, 0.040, 0.016,
      0.040, 0.100, 0.040,
      0.016, 0.040, 0.100
    ),
    nrow = 3L, ncol = 3L, byrow = TRUE
  )

  Psi <- matrix(
    c(
      2.151657, 1.721326, 1.377061, 1.101649,
      1.721326, 2.151657, 1.721326, 1.377061,
      1.377061, 1.721326, 2.151657, 1.721326,
      1.101649, 1.377061, 1.721326, 2.151657
    ),
    nrow = 4L, ncol = 4L, byrow = TRUE
  )

  list(M = M, A = A, Sigma = Sigma, Psi = Psi)
}

validate_mvhsn_parameters <- function(M, A, Sigma, Psi, tolerance = 1e-10) {
  if (!is.matrix(M) || !is.numeric(M) || any(!is.finite(M))) {
    stop("M must be a finite numeric matrix.", call. = FALSE)
  }
  if (!is.matrix(A) || !is.numeric(A) || any(!is.finite(A))) {
    stop("A must be a finite numeric matrix.", call. = FALSE)
  }
  if (!identical(dim(M), dim(A))) {
    stop("M and A must have the same dimensions.", call. = FALSE)
  }

  p <- nrow(M)
  q <- ncol(M)
  if (!identical(dim(Sigma), c(p, p))) {
    stop("Sigma must be a p by p matrix.", call. = FALSE)
  }
  if (!identical(dim(Psi), c(q, q))) {
    stop("Psi must be a q by q matrix.", call. = FALSE)
  }
  if (any(!is.finite(Sigma)) || any(!is.finite(Psi))) {
    stop("Sigma and Psi must contain only finite values.", call. = FALSE)
  }
  if (!isTRUE(all.equal(Sigma, t(Sigma), tolerance = tolerance))) {
    stop("Sigma must be symmetric.", call. = FALSE)
  }
  if (!isTRUE(all.equal(Psi, t(Psi), tolerance = tolerance))) {
    stop("Psi must be symmetric.", call. = FALSE)
  }

  sigma_chol <- tryCatch(chol(Sigma), error = function(e) NULL)
  psi_chol <- tryCatch(chol(Psi), error = function(e) NULL)
  if (is.null(sigma_chol)) {
    stop("Sigma must be positive definite.", call. = FALSE)
  }
  if (is.null(psi_chol)) {
    stop("Psi must be positive definite.", call. = FALSE)
  }

  invisible(list(p = p, q = q))
}

# Internal generator used by the model registry.
rmvhsn <- function(
    n,
    M,
    A,
    Sigma,
    Psi,
    seed = NULL,
    keep_latent = TRUE) {
  if (length(n) != 1L || !is.finite(n) || n < 1L || n != as.integer(n)) {
    stop("n must be a positive integer.", call. = FALSE)
  }
  n <- as.integer(n)
  validate_mvhsn_parameters(M, A, Sigma, Psi)

  if (!is.null(seed)) {
    if (length(seed) != 1L || !is.finite(seed)) {
      stop("seed must be one finite number or NULL.", call. = FALSE)
    }
    set.seed(as.integer(seed))
  }

  p <- nrow(M)
  q <- ncol(M)
  lower_sigma <- t(chol(Sigma))
  lower_psi <- t(chol(Psi))

  X <- array(NA_real_, dim = c(p, q, n))
  W <- if (keep_latent) array(NA_real_, dim = c(p, q, n)) else NULL
  V <- if (keep_latent) array(NA_real_, dim = c(p, q, n)) else NULL

  for (i in seq_len(n)) {
    latent_w <- abs(matrix(rnorm(p * q), nrow = p, ncol = q))
    standard_z <- matrix(rnorm(p * q), nrow = p, ncol = q)
    gaussian_v <- lower_sigma %*% standard_z %*% t(lower_psi)
    X[, , i] <- M + A * latent_w + gaussian_v

    if (keep_latent) {
      W[, , i] <- latent_w
      V[, , i] <- gaussian_v
    }
  }

  structure(
    list(
      X = X,
      W = W,
      V = V,
      parameters = list(M = M, A = A, Sigma = Sigma, Psi = Psi),
      metadata = list(
        model = "MVHSN",
        representation = "X = M + A * W + V",
        n = n,
        p = p,
        q = q,
        seed = if (is.null(seed)) NA_integer_ else as.integer(seed),
        vectorization = "column-major",
        gaussian_covariance = "Psi %x% Sigma"
      )
    ),
    class = "mvhsn_simulation"
  )
}

generate_mvhsn_data <- function(n = 1000L, seed = 223L, keep_latent = TRUE) {
  parameters <- mvhsn_initial_parameters()
  do.call(
    rmvhsn,
    c(
      list(n = n, seed = seed, keep_latent = keep_latent),
      parameters
    )
  )
}

mvhsn_as_long_data <- function(simulation) {
  if (!inherits(simulation, "mvhsn_simulation")) {
    stop("simulation must be an mvhsn_simulation object.", call. = FALSE)
  }
  dimensions <- dim(simulation$X)
  indices <- expand.grid(
    row = seq_len(dimensions[1L]),
    column = seq_len(dimensions[2L]),
    observation = seq_len(dimensions[3L])
  )
  data.frame(
    observation = indices$observation,
    row = indices$row,
    column = indices$column,
    value = as.vector(simulation$X)
  )
}


# Theoretical and empirical diagnostics for the corrected MVHSN model.

mvhsn_half_normal_constants <- function() {
  list(
    mean = sqrt(2 / pi),
    variance = 1 - 2 / pi,
    third_central_moment = sqrt(2 / pi) * (4 / pi - 1)
  )
}

#' Theoretical moments of the matrix-variate Hadamard skew-normal model
#'
#' The model is `X = M + A * W + V`, with independent standard half-normal
#' entries in `W` and matrix-normal noise `V`. Multiplication is elementwise.
#' @param M,A Numeric `p` by `q` location and elementwise skewness matrices.
#' @param Sigma,Psi Symmetric positive-definite Gaussian covariance matrices
#'   of dimensions `p` by `p` and `q` by `q`, respectively.
#' @return A list of marginal moments:
#' \describe{
#'   \item{mean}{The `p` by `q` mean matrix.}
#'   \item{vector_covariance}{Full `p*q` by `p*q` covariance, stacking columns.}
#'   \item{gaussian_vector_covariance}{Covariance of the Gaussian noise only,
#'     with the same dimensions as `vector_covariance`.}
#'   \item{row_covariance}{The `p` by `p` expectation of centered `X %*% t(X)`.}
#'   \item{column_covariance}{The `q` by `q` expectation of centered `t(X) %*% X`.}
#'   \item{third_central_moment}{Entrywise third centered moments, `p` by `q`.}
#' }
#' Row and column summaries are not divided by a matrix dimension.
#' @seealso [mv_random()], [mv_fit()], [mv_monte_carlo()], [dmvhsn()]
#' @examples
#' mvhsn_theoretical_moments(matrix(0, 1, 1), matrix(.2, 1, 1),
#'                           diag(1), diag(1))$mean
#' @export
mvhsn_theoretical_moments <- function(M, A, Sigma, Psi) {
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  constants <- mvhsn_half_normal_constants()
  p <- nrow(M)
  q <- ncol(M)
  a <- as.vector(A)
  gaussian_covariance <- kronecker(Psi, Sigma)
  skew_covariance <- diag(constants$variance * a^2, nrow = p * q)

  list(
    mean = M + constants$mean * A,
    vector_covariance = gaussian_covariance + skew_covariance,
    gaussian_vector_covariance = gaussian_covariance,
    row_covariance =
      diag(constants$variance * rowSums(A^2), nrow = p) +
      sum(diag(Psi)) * Sigma,
    column_covariance =
      diag(constants$variance * colSums(A^2), nrow = q) +
      sum(diag(Sigma)) * Psi,
    third_central_moment = constants$third_central_moment * A^3
  )
}

mvhsn_relative_frobenius_error <- function(estimate, target) {
  denominator <- sqrt(sum(target^2))
  if (!is.finite(denominator) || denominator <= .Machine$double.eps) {
    stop("Target norm must be finite and positive.", call. = FALSE)
  }
  sqrt(sum((estimate - target)^2)) / denominator
}

mvhsn_preserve_random_seed <- function(seed, expression) {
  seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (seed_exists) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(as.integer(seed))
  force(expression)
}

mvhsn_probability_algorithm <- function(dimension, tolerance, maxpts) {
  if (dimension <= 3L) {
    mvtnorm::TVPACK(abseps = tolerance)
  } else {
    mvtnorm::GenzBretz(
      maxpts = as.integer(maxpts),
      abseps = tolerance,
      releps = tolerance
    )
  }
}

mvhsn_normal_probability <- function(
    lower,
    upper,
    mean,
    covariance,
    seed = 1L,
    tolerance = 1e-6,
    maxpts = NULL,
    retry = TRUE) {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) {
    stop("Package 'mvtnorm' is required for normal probabilities.",
         call. = FALSE)
  }
  dimension <- length(mean)
  if (!all(lengths(list(lower, upper)) == dimension) ||
      !identical(dim(covariance), c(dimension, dimension)) ||
      any(!is.finite(mean)) ||
      any(!is.finite(covariance)) ||
      any(is.na(lower)) ||
      any(is.na(upper)) ||
      any(lower > upper)) {
    stop("Invalid multivariate-normal probability arguments.",
         call. = FALSE)
  }
  if (length(tolerance) != 1L || !is.finite(tolerance) ||
      tolerance <= 0) {
    stop("tolerance must be positive and finite.", call. = FALSE)
  }
  if (is.null(maxpts)) {
    maxpts <- max(25000L, 5000L * dimension)
  }
  if (length(maxpts) != 1L || !is.finite(maxpts) ||
      maxpts < 1L || maxpts != as.integer(maxpts)) {
    stop("maxpts must be a positive integer.", call. = FALSE)
  }
  maxpts <- as.integer(maxpts)
  covariance <- (covariance + t(covariance)) / 2
  if (dimension == 1L) {
    standard_deviation <- sqrt(covariance[1L, 1L])
    standardized_lower <- (lower - mean) / standard_deviation
    standardized_upper <- (upper - mean) / standard_deviation
    logspace_subtract <- function(log_x, log_y) {
      if (is.infinite(log_y) && log_y < 0) return(log_x)
      if (log_y > log_x) {
        stop("Invalid univariate probability bounds.", call. = FALSE)
      }
      log_x + log1p(-exp(log_y - log_x))
    }
    log_probability <- if (is.infinite(standardized_lower) &&
        standardized_lower < 0) {
      stats::pnorm(standardized_upper, log.p = TRUE)
    } else if (is.infinite(standardized_upper) &&
        standardized_upper > 0) {
      stats::pnorm(
        standardized_lower, lower.tail = FALSE, log.p = TRUE
      )
    } else if (standardized_lower >= 0) {
      logspace_subtract(
        stats::pnorm(
          standardized_lower, lower.tail = FALSE, log.p = TRUE
        ),
        stats::pnorm(
          standardized_upper, lower.tail = FALSE, log.p = TRUE
        )
      )
    } else {
      logspace_subtract(
        stats::pnorm(standardized_upper, log.p = TRUE),
        stats::pnorm(standardized_lower, log.p = TRUE)
      )
    }
    if (!is.finite(log_probability) && log_probability != -Inf) {
      stop("Univariate normal probability is numerically invalid.",
           call. = FALSE)
    }
    return(list(
      probability = exp(log_probability),
      log_probability = log_probability,
      absolute_error = 0,
      log_error_bound = 0,
      message = "analytic univariate probability",
      algorithm = "pnorm",
      backend = "stats",
      package_version = as.character(getRversion()),
      tolerance = tolerance,
      maxpts = 0L,
      seed = as.integer(seed),
      dimension = dimension,
      status = "ok",
      attempts = 1L,
      retry_performed = FALSE,
      fallback_used = FALSE
    ))
  }

  attempt <- function(attempt_maxpts, attempt_seed) {
    algorithm <- mvhsn_probability_algorithm(
      dimension, tolerance, attempt_maxpts
    )
    raw <- tryCatch(
      mvhsn_preserve_random_seed(attempt_seed, mvtnorm::pmvnorm(
        lower = lower,
        upper = upper,
        mean = mean,
        sigma = covariance,
        algorithm = algorithm
      )),
      error = identity
    )
    if (inherits(raw, "error")) {
      return(list(
        valid = FALSE,
        error_message = conditionMessage(raw),
        probability = NA_real_,
        absolute_error = Inf,
        message = conditionMessage(raw),
        algorithm = class(algorithm)[1L],
        maxpts = attempt_maxpts,
        seed = attempt_seed
      ))
    }
    probability <- as.numeric(raw)
    absolute_error <- attr(raw, "error")
    if (is.null(absolute_error) || !is.finite(absolute_error)) {
      absolute_error <- 0
    }
    message <- attr(raw, "msg")
    if (is.null(message)) message <- ""
    list(
      valid = is.finite(probability) &&
        probability > 0 &&
        probability <= 1,
      error_message = "",
      probability = probability,
      absolute_error = as.numeric(absolute_error),
      message = as.character(message),
      algorithm = class(algorithm)[1L],
      maxpts = attempt_maxpts,
      seed = attempt_seed
    )
  }

  attempts <- list(attempt(maxpts, as.integer(seed)))
  first_message <- attempts[[1L]]$message
  needs_retry <- !attempts[[1L]]$valid ||
    (
      nzchar(first_message) &&
      !grepl("normal completion", first_message, ignore.case = TRUE)
    )
  if (isTRUE(retry) && dimension > 3L && needs_retry) {
    retry_seed <- as.integer(
      (as.double(seed) + 104729 - 1) %% 2147483646 + 1
    )
    attempts[[2L]] <- attempt(
      as.integer(min(.Machine$integer.max, 4 * as.double(maxpts))),
      retry_seed
    )
  }
  valid_attempts <- which(vapply(
    attempts, `[[`, logical(1), "valid"
  ))
  if (!length(valid_attempts)) {
    stop(
      "Normal probability is invalid or numerically unresolved: ",
      paste(
        unique(vapply(attempts, `[[`, character(1), "message")),
        collapse = " | "
      ),
      call. = FALSE
    )
  }
  selected_errors <- vapply(
    attempts[valid_attempts], `[[`, numeric(1), "absolute_error"
  )
  selected_index <- valid_attempts[[which.min(selected_errors)]]
  selected <- attempts[[selected_index]]
  probability <- selected$probability
  absolute_error <- selected$absolute_error
  log_error_bound <- absolute_error /
    max(probability - absolute_error, .Machine$double.xmin)
  status <- if (
    !nzchar(selected$message) ||
    grepl("normal completion", selected$message, ignore.case = TRUE)
  ) {
    "ok"
  } else {
    "warning"
  }
  list(
    probability = probability,
    log_probability = log(probability),
    absolute_error = absolute_error,
    log_error_bound = log_error_bound,
    message = selected$message,
    algorithm = selected$algorithm,
    backend = "mvtnorm",
    package_version = as.character(utils::packageVersion("mvtnorm")),
    tolerance = tolerance,
    maxpts = selected$maxpts,
    seed = selected$seed,
    dimension = dimension,
    status = status,
    attempts = length(attempts),
    retry_performed = length(attempts) > 1L,
    fallback_used = selected_index > 1L
  )
}

mvhsn_orthant_probability <- function(
    mean,
    covariance,
    seed = 1L,
    tolerance = 1e-6,
    maxpts = NULL) {
  dimension <- length(mean)
  mvhsn_normal_probability(
    lower = rep(0, dimension),
    upper = rep(Inf, dimension),
    mean = mean,
    covariance = covariance,
    seed = seed,
    tolerance = tolerance,
    maxpts = maxpts
  )
}

mvhsn_conditional_state <- function(M, A, Sigma, Psi) {
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  solve_spd <- function(value, rhs = diag(nrow(value))) {
    factor <- chol((value + t(value)) / 2)
    backsolve(factor, forwardsolve(t(factor), rhs))
  }
  dimension <- length(M)
  a <- as.vector(A)
  K <- kronecker(Psi, Sigma)
  K_inverse <- solve_spd(K)
  precision <- diag(dimension) +
    diag(a, dimension) %*% K_inverse %*% diag(a, dimension)
  covariance <- solve_spd(precision)
  list(
    covariance = (covariance + t(covariance)) / 2,
    precision = (precision + t(precision)) / 2,
    gaussian_precision = K_inverse,
    skewness_vector = a
  )
}

mvhsn_conditional_parameters <- function(
    x, M, A, Sigma, Psi, conditional_state = NULL) {
  if (!identical(dim(x), dim(M)) || any(!is.finite(x))) {
    stop("x must be a finite matrix with the same dimensions as M.",
         call. = FALSE)
  }
  state <- if (is.null(conditional_state)) {
    mvhsn_conditional_state(M, A, Sigma, Psi)
  } else {
    conditional_state
  }
  centered <- as.vector(x - M)
  mean <- as.vector(
    state$covariance %*%
      (state$skewness_vector *
         (state$gaussian_precision %*% centered))
  )
  list(
    mean = mean,
    covariance = state$covariance,
    precision = state$precision,
    gaussian_precision = state$gaussian_precision
  )
}

mvhsn_mgf <- function(T, M, A, Sigma, Psi, log = FALSE) {
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  if (!identical(dim(T), dim(M)) || any(!is.finite(T))) {
    stop("T must be a finite matrix with the same dimensions as M.",
         call. = FALSE)
  }
  hadamard_argument <- T * A
  gaussian_quadratic <- sum(diag(
    t(T) %*% Sigma %*% T %*% Psi
  ))
  log_value <- sum(T * M) +
    0.5 * gaussian_quadratic +
    sum(
      log(2) +
        0.5 * hadamard_argument^2 +
        stats::pnorm(hadamard_argument, log.p = TRUE)
    )
  if (log) log_value else exp(log_value)
}

dmvhsn_w <- function(W, log = FALSE) {
  if (!is.matrix(W) || !is.numeric(W) || any(!is.finite(W))) {
    stop("W must be a finite numeric matrix.", call. = FALSE)
  }
  if (any(W < 0)) {
    return(if (log) -Inf else 0)
  }
  log_density <- length(W) * log(2) +
    sum(stats::dnorm(as.vector(W), log = TRUE))
  if (log) log_density else exp(log_density)
}

dmvhsn_x_given_w <- function(
    X, W, M, A, Sigma, Psi, log = FALSE) {
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  if (!requireNamespace("mvtnorm", quietly = TRUE)) {
    stop("Package 'mvtnorm' is required for matrix-normal densities.",
         call. = FALSE)
  }
  if (!identical(dim(X), dim(M)) ||
      !identical(dim(W), dim(M)) ||
      any(!is.finite(X)) ||
      any(!is.finite(W))) {
    stop("X and W must be finite matrices with the same dimensions as M.",
         call. = FALSE)
  }
  mvtnorm::dmvnorm(
    as.vector(X),
    mean = as.vector(M + A * W),
    sigma = kronecker(Psi, Sigma),
    log = log
  )
}

dmvhsn_joint <- function(
    X, W, M, A, Sigma, Psi, log = FALSE) {
  log_density <- dmvhsn_x_given_w(
    X, W, M, A, Sigma, Psi, log = TRUE
  ) + dmvhsn_w(W, log = TRUE)
  if (log) log_density else exp(log_density)
}

dmvhsn_w_given_x <- function(
    W,
    X,
    M,
    A,
    Sigma,
    Psi,
    log = FALSE,
    probability_seed = 1L,
    cdf_tolerance = 1e-6,
    cdf_maxpts = NULL,
    diagnostics = FALSE) {
  if (!identical(dim(W), dim(M)) || any(!is.finite(W))) {
    stop("W must be a finite matrix with the same dimensions as M.",
         call. = FALSE)
  }
  conditional <- mvhsn_conditional_parameters(X, M, A, Sigma, Psi)
  probability <- mvhsn_orthant_probability(
    conditional$mean,
    conditional$covariance,
    seed = probability_seed,
    tolerance = cdf_tolerance,
    maxpts = cdf_maxpts
  )
  log_density <- if (any(W < 0)) {
    -Inf
  } else {
    mvtnorm::dmvnorm(
      as.vector(W),
      mean = conditional$mean,
      sigma = conditional$covariance,
      log = TRUE
    ) - probability$log_probability
  }
  if (diagnostics) {
    return(list(
      log_density = log_density,
      density = exp(log_density),
      conditional = conditional,
      probability = probability
    ))
  }
  if (log) log_density else exp(log_density)
}

#' Density of the matrix-variate Hadamard skew-normal model
#'
#' Evaluate the density of `X = M + A * W + V`, where multiplication is
#' elementwise, `W` has independent standard half-normal entries, and
#' `V` is matrix normal with covariance `Psi` Kronecker `Sigma`.
#' @param X A finite numeric `p` by `q` matrix or `p` by `q` by `n` array.
#' @param M,A Numeric `p` by `q` location and elementwise skewness matrices.
#' @param Sigma,Psi Symmetric positive-definite Gaussian covariance matrices
#'   of dimensions `p` by `p` and `q` by `q`, respectively.
#' @param log Return log densities when `TRUE`.
#' @param cdf_tolerance Positive absolute normal-probability tolerance;
#'   default `1e-6`.
#' @param cdf_maxpts Positive integer integration budget; `NULL` uses
#'   `max(25000, 5000 * p * q)`.
#' @param probability_seed Integer integration seed; default `1`.
#' @param diagnostics Whether to include numerical density diagnostics.
#' @return A numeric vector of densities or log densities. With
#'   `diagnostics = TRUE`, a list containing both `density` and `log_density`,
#'   `probability`, `probability_error`, aggregate error bounds, numerical
#'   algorithms/messages/statuses, and `probability_resolved`. The latter
#'   records whether all probability statuses and absolute errors satisfy
#'   the requested tolerance; it does not establish estimator convergence.
#' @details Accepts complete data only. Numerical normal probabilities can
#'   become costly with increasing `p * q`. Diagnostic output contains both
#'   density scales regardless of `log`.
#' @seealso [mv_random()], [mv_fit()], [mv_monte_carlo()],
#'   [loglik_mvhsn()], [mvhsn_theoretical_moments()]
#' @examples
#' dmvhsn(matrix(0, 1, 1), matrix(0, 1, 1), matrix(.2, 1, 1),
#'        diag(1), diag(1))
#' @export
dmvhsn <- function(
    X,
    M,
    A,
    Sigma,
    Psi,
    log = FALSE,
    cdf_tolerance = 1e-6,
    cdf_maxpts = NULL,
    probability_seed = 1L,
    diagnostics = FALSE) {
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  if (!requireNamespace("mvtnorm", quietly = TRUE)) {
    stop("Package 'mvtnorm' is required to evaluate the MVHSN density.",
         call. = FALSE)
  }
  if (length(dim(X)) == 2L) {
    X <- array(X, dim = c(nrow(X), ncol(X), 1L))
  }
  if (length(dim(X)) != 3L ||
      !identical(dim(X)[1:2], dim(M)) ||
      any(!is.finite(X))) {
    stop("X must be a finite p by q matrix or p by q by n array.",
         call. = FALSE)
  }
  if (length(cdf_tolerance) != 1L ||
      !is.finite(cdf_tolerance) ||
      cdf_tolerance <= 0) {
    stop("cdf_tolerance must be positive and finite.", call. = FALSE)
  }

  p <- nrow(M)
  q <- ncol(M)
  d <- p * q
  a <- as.vector(A)
  D <- diag(a, nrow = d)
  K <- kronecker(Psi, Sigma)
  chol_K <- chol(K)
  K_inverse_D <- backsolve(
    chol_K,
    forwardsolve(t(chol_K), D)
  )
  Q <- diag(d) + D %*% K_inverse_D
  Q <- (Q + t(Q)) / 2
  chol_Q <- chol(Q)
  Q_inverse <- chol2inv(chol_Q)
  log_determinant_Q <- 2 * sum(log(diag(chol_Q)))
  log_determinant_Sigma <- as.numeric(determinant(
    Sigma, logarithm = TRUE
  )$modulus)
  log_determinant_Psi <- as.numeric(determinant(
    Psi, logarithm = TRUE
  )$modulus)
  probabilities <- vector("list", dim(X)[3L])
  log_density <- vapply(seq_len(dim(X)[3L]), function(i) {
    y <- as.vector(X[, , i] - M)
    K_inverse_y <- backsolve(
      chol_K,
      forwardsolve(t(chol_K), y)
    )
    b <- a * K_inverse_y
    mu <- backsolve(
      chol_Q,
      forwardsolve(t(chol_Q), b)
    )
    quadratic <- sum(y * K_inverse_y) - sum(b * mu)
    probabilities[[i]] <<- mvhsn_orthant_probability(
      mu,
      Q_inverse,
      seed = as.integer(
        (as.double(probability_seed) + i - 2) %% 2147483646 + 1
      ),
      tolerance = cdf_tolerance,
      maxpts = cdf_maxpts
    )
    d * log(2) -
      0.5 * log_determinant_Q -
      0.5 * d * log(2 * pi) -
      0.5 * q * log_determinant_Sigma -
      0.5 * p * log_determinant_Psi -
      0.5 * quadratic +
      probabilities[[i]]$log_probability
  }, numeric(1))

  if (diagnostics) {
    errors <- vapply(
      probabilities, `[[`, numeric(1), "absolute_error"
    )
    log_error_bounds <- vapply(
      probabilities, `[[`, numeric(1), "log_error_bound"
    )
    statuses <- vapply(
      probabilities, `[[`, character(1), "status"
    )
    return(list(
      log_density = log_density,
      density = exp(log_density),
      probability = vapply(
        probabilities, `[[`, numeric(1), "probability"
      ),
      probability_error = errors,
      maximum_absolute_error = max(errors),
      sum_absolute_error = sum(errors),
      maximum_log_error_bound = max(log_error_bounds),
      sum_log_error_bound = sum(log_error_bounds),
      probability_messages = unique(vapply(
        probabilities, `[[`, character(1), "message"
      )),
      probability_algorithms = unique(vapply(
        probabilities, `[[`, character(1), "algorithm"
      )),
      probability_statuses = unique(vapply(
        probabilities, `[[`, character(1), "status"
      )),
      probability_resolved = all(statuses == "ok") &&
        all(errors <= cdf_tolerance),
      probability_fallbacks = sum(vapply(
        probabilities, `[[`, logical(1), "fallback_used"
      )),
      probability_diagnostics = probabilities
    ))
  }
  if (log) log_density else exp(log_density)
}

pmvhsn <- function(
    X,
    M,
    A,
    Sigma,
    Psi,
    log.p = FALSE,
    probability_seed = 1L,
    cdf_tolerance = 1e-6,
    cdf_maxpts = NULL,
    diagnostics = FALSE) {
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  if (length(dim(X)) == 2L) {
    X <- array(X, dim = c(nrow(X), ncol(X), 1L))
  }
  if (length(dim(X)) != 3L ||
      !identical(dim(X)[1:2], dim(M)) ||
      any(is.na(X))) {
    stop("X must be a p by q matrix or p by q by n array without NA.",
         call. = FALSE)
  }
  d <- length(M)
  lambda <- diag(as.vector(A), nrow = d)
  gaussian_covariance <- kronecker(Psi, Sigma)
  joint_covariance <- rbind(
    cbind(
      gaussian_covariance + tcrossprod(lambda),
      -lambda
    ),
    cbind(-t(lambda), diag(d))
  )
  joint_mean <- c(as.vector(M), rep(0, d))
  probabilities <- lapply(seq_len(dim(X)[3L]), function(index) {
    mvhsn_normal_probability(
      lower = rep(-Inf, 2L * d),
      upper = c(as.vector(X[, , index]), rep(0, d)),
      mean = joint_mean,
      covariance = joint_covariance,
      seed = as.integer(
        (as.double(probability_seed) + index - 2) %% 2147483646 + 1
      ),
      tolerance = cdf_tolerance / (2^d),
      maxpts = cdf_maxpts
    )
  })
  log_cdf <- vapply(
    probabilities, `[[`, numeric(1), "log_probability"
  ) + d * log(2)
  cdf <- exp(log_cdf)
  error <- vapply(
    probabilities, `[[`, numeric(1), "absolute_error"
  ) * (2^d)
  overshoot <- pmax(0, cdf - 1)
  if (any(overshoot > pmax(error, 10 * .Machine$double.eps))) {
    stop("The MVHSN CDF exceeded one beyond its numerical error bound.",
         call. = FALSE)
  }
  cdf <- pmin(1, cdf)
  log_cdf[cdf >= 1] <- 0
  if (diagnostics) {
    return(list(
      cdf = cdf,
      log_cdf = log_cdf,
      absolute_error = error,
      probability = probabilities,
      maximum_absolute_error = max(error),
      status = if (all(vapply(
        probabilities, `[[`, character(1), "status"
      ) == "ok")) "ok" else "warning"
    ))
  }
  if (log.p) log_cdf else cdf
}

mvhsn_empirical_diagnostics <- function(simulation) {
  if (!inherits(simulation, "mvhsn_simulation")) {
    stop("simulation must be an mvhsn_simulation object.", call. = FALSE)
  }
  X <- simulation$X
  W <- simulation$W
  V <- simulation$V
  if (is.null(W) || is.null(V)) {
    stop("Latent W and V are required for the theory audit.", call. = FALSE)
  }

  parameters <- simulation$parameters
  theory <- do.call(mvhsn_theoretical_moments, parameters)
  n <- dim(X)[3L]
  p <- dim(X)[1L]
  q <- dim(X)[2L]
  empirical_mean <- apply(X, c(1L, 2L), mean)
  centered <- sweep(X, c(1L, 2L), empirical_mean, FUN = "-")
  vectors <- vapply(seq_len(n), function(i) as.vector(X[, , i]), numeric(p * q))
  v_vectors <- vapply(seq_len(n), function(i) as.vector(V[, , i]), numeric(p * q))

  empirical_vector_covariance <- stats::cov(t(vectors))
  empirical_gaussian_covariance <- stats::cov(t(v_vectors))
  empirical_row_covariance <- Reduce(
    `+`,
    lapply(seq_len(n), function(i) centered[, , i] %*% t(centered[, , i]))
  ) / n
  empirical_column_covariance <- Reduce(
    `+`,
    lapply(seq_len(n), function(i) t(centered[, , i]) %*% centered[, , i])
  ) / n
  empirical_third <- apply(
    X, c(1L, 2L),
    function(values) mean((values - mean(values))^3)
  )

  mean_standard_error <- matrix(
    sqrt(diag(theory$vector_covariance) / n),
    nrow = p, ncol = q
  )
  mean_z <- (empirical_mean - theory$mean) / mean_standard_error
  constants <- mvhsn_half_normal_constants()
  reconstructed <- array(parameters$M, dim = dim(X)) +
    array(parameters$A, dim = dim(X)) * W + V

  metrics <- data.frame(
    n = n,
    mean_rmse = sqrt(mean((empirical_mean - theory$mean)^2)),
    mean_max_abs_z = max(abs(mean_z)),
    mean_z_rms = sqrt(mean(mean_z^2)),
    mean_coverage_95 = mean(abs(mean_z) <= stats::qnorm(0.975)),
    vector_covariance_relative_error = mvhsn_relative_frobenius_error(
      empirical_vector_covariance, theory$vector_covariance
    ),
    row_covariance_relative_error = mvhsn_relative_frobenius_error(
      empirical_row_covariance, theory$row_covariance
    ),
    column_covariance_relative_error = mvhsn_relative_frobenius_error(
      empirical_column_covariance, theory$column_covariance
    ),
    third_moment_relative_error = mvhsn_relative_frobenius_error(
      empirical_third, theory$third_central_moment
    ),
    gaussian_covariance_relative_error = mvhsn_relative_frobenius_error(
      empirical_gaussian_covariance, theory$gaussian_vector_covariance
    ),
    latent_mean_error = mean(W) - constants$mean,
    latent_variance_error = stats::var(as.vector(W)) - constants$variance,
    reconstruction_max_error = max(abs(X - reconstructed)),
    finite = all(is.finite(X)) && all(is.finite(mean_z)),
    stringsAsFactors = FALSE
  )

  list(
    metrics = metrics,
    empirical = list(
      mean = empirical_mean,
      vector_covariance = empirical_vector_covariance,
      row_covariance = empirical_row_covariance,
      column_covariance = empirical_column_covariance,
      third_central_moment = empirical_third,
      gaussian_vector_covariance = empirical_gaussian_covariance
    ),
    theoretical = theory
  )
}

mvhsn_run_theory_task <- function(task) {
  required <- c(
    "scenario", "task_id", "n", "replication", "sample_seed",
    "calculation_key"
  )
  missing <- setdiff(required, names(task))
  if (length(missing)) {
    stop("Task lacks: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  started <- Sys.time()
  simulation <- generate_mvhsn_data(
    n = as.integer(task$n),
    seed = as.integer(task$sample_seed),
    keep_latent = TRUE
  )
  diagnostics <- mvhsn_empirical_diagnostics(simulation)
  diagnostics$metrics$scenario <- as.character(task$scenario)
  diagnostics$metrics$replication <- as.integer(task$replication)
  diagnostics$metrics$sample_seed <- as.integer(task$sample_seed)
  diagnostics$metrics$calculation_key <- as.character(task$calculation_key)
  diagnostics$metrics$elapsed_seconds <- as.numeric(
    difftime(Sys.time(), started, units = "secs")
  )
  diagnostics$metrics$valid <-
    diagnostics$metrics$finite &&
    diagnostics$metrics$reconstruction_max_error <= 1e-12

  list(
    schema_version = "mvhsn-theory-task-v1",
    task = task,
    metrics = diagnostics$metrics,
    empirical = diagnostics$empirical,
    theoretical = diagnostics$theoretical,
    parameters = simulation$parameters,
    completed_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
}


# ---------------------------------------------------------------------------
# MVHSN ECM estimation and diagnostics
# ---------------------------------------------------------------------------

# Expectation/conditional-maximization estimation for the MVHSN model.
#
# Model and vectorization contract:
#   X = M + A * W + V
#   vec(W) ~ N(0, I) truncated to the positive orthant
#   vec(V) ~ N(0, Psi %x% Sigma)
#   vec(.) follows R's column-major convention.

# Opt-in, iteration-boundary recovery. A checkpoint is never a scientific
# result; the queue must additionally verify its SHA-256 and lease owner.
mvhsn_checkpoint_digest <- function(bytes) {
  temporary <- tempfile("mvhsn-checkpoint-digest-")
  on.exit(unlink(temporary), add = TRUE)
  writeBin(bytes, temporary)
  unname(tools::md5sum(temporary))
}

mvhsn_checkpoint_write <- function(path, identity, state) {
  if (!nzchar(path)) stop("Checkpoint path is empty.", call. = FALSE)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  bytes <- serialize(list(identity = identity, state = state), NULL,
                     version = 3L)
  temporary <- paste0(path, ".tmp-", Sys.getpid())
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(list(schema = "mvhsn-ecm-checkpoint-v1", bytes = bytes,
               digest = mvhsn_checkpoint_digest(bytes)), temporary,
          version = 3L)
  if (.Platform$OS.type == "unix" && nzchar(Sys.which("sync")) &&
      system2("sync", c("-f", shQuote(temporary))) != 0L) {
    stop("Checkpoint file sync failed.", call. = FALSE)
  }
  if (!file.rename(temporary, path)) {
    stop("Atomic checkpoint publication failed.", call. = FALSE)
  }
  if (.Platform$OS.type == "unix" && nzchar(Sys.which("sync")) &&
      system2("sync", c("-f", shQuote(dirname(path)))) != 0L) {
    stop("Checkpoint directory sync failed.", call. = FALSE)
  }
  invisible(path)
}

mvhsn_checkpoint_read <- function(path, identity) {
  if (!file.exists(path)) stop("Required checkpoint is absent.", call. = FALSE)
  wrapper <- tryCatch(readRDS(path), error = base::identity)
  if (inherits(wrapper, "error") || !is.list(wrapper) ||
      !identical(wrapper$schema, "mvhsn-ecm-checkpoint-v1") ||
      !is.raw(wrapper$bytes) ||
      !identical(mvhsn_checkpoint_digest(wrapper$bytes), wrapper$digest)) {
    stop("Checkpoint is corrupt or has an invalid schema.", call. = FALSE)
  }
  payload <- tryCatch(unserialize(wrapper$bytes), error = base::identity)
  if (inherits(payload, "error") || !is.list(payload) ||
      !identical(payload$identity, identity)) {
    stop("Checkpoint identity is incompatible.", call. = FALSE)
  }
  payload$state
}

mvhsn_runtime_metadata <- function(
    packages = c("mvtnorm", "MomTrunc")) {
  versions <- vapply(packages, function(package) {
    if (requireNamespace(package, quietly = TRUE)) {
      as.character(utils::packageVersion(package))
    } else {
      NA_character_
    }
  }, character(1))
  list(
    R = R.version.string,
    platform = R.version$platform,
    os = Sys.info()[["sysname"]],
    release = Sys.info()[["release"]],
    packages = versions,
    blas_threads = c(
      OMP_NUM_THREADS = Sys.getenv("OMP_NUM_THREADS", unset = NA),
      OPENBLAS_NUM_THREADS = Sys.getenv(
        "OPENBLAS_NUM_THREADS", unset = NA
      ),
      MKL_NUM_THREADS = Sys.getenv("MKL_NUM_THREADS", unset = NA)
    )
  )
}

mvhsn_symmetrize <- function(x) {
  (x + t(x)) / 2
}

mvhsn_is_positive_definite <- function(x, tolerance = 1e-10) {
  if (!is.matrix(x) || nrow(x) != ncol(x) || any(!is.finite(x))) {
    return(FALSE)
  }
  values <- eigen(mvhsn_symmetrize(x), symmetric = TRUE, only.values = TRUE)$values
  min(values) > tolerance * max(1, max(abs(values)))
}

mvhsn_condition_number <- function(x) {
  values <- eigen(
    mvhsn_symmetrize(x), symmetric = TRUE, only.values = TRUE
  )$values
  if (any(!is.finite(values)) || min(values) <= 0) return(Inf)
  max(values) / min(values)
}

# Diagnostics only: does not alter the model, objective, or CM updates.
mvhsn_matrix_diagnostics <- function(x) {
  x <- mvhsn_symmetrize(x)
  values <- tryCatch(
    eigen(x, symmetric = TRUE, only.values = TRUE)$values,
    error = function(error) rep(NA_real_, nrow(x))
  )
  list(
    finite = all(is.finite(x)),
    minimum_eigenvalue = if (all(is.finite(values))) min(values) else NA_real_,
    maximum_eigenvalue = if (all(is.finite(values)) ) max(values) else NA_real_,
    condition_number = mvhsn_condition_number(x)
  )
}

mvhsn_make_positive_definite <- function(x, relative_floor = 1e-8) {
  x <- mvhsn_symmetrize(x)
  decomposition <- eigen(x, symmetric = TRUE)
  scale <- max(1, max(abs(decomposition$values)))
  floor <- relative_floor * scale
  adjusted <- pmax(decomposition$values, floor)
  result <- decomposition$vectors %*%
    (adjusted * t(decomposition$vectors))
  result <- mvhsn_symmetrize(result)
  attr(result, "safeguard_info") <- list(
    minimum_eigenvalue_before = min(decomposition$values),
    maximum_eigenvalue_before = max(decomposition$values),
    eigenvalue_floor = floor,
    adjusted_eigenvalues = sum(decomposition$values < floor),
    frobenius_adjustment = sqrt(sum((result - x)^2)),
    relative_adjustment = sqrt(sum((result - x)^2)) /
      max(1, sqrt(sum(x^2))),
    condition_number_before = mvhsn_condition_number(x),
    condition_number_after = mvhsn_condition_number(result)
  )
  result
}

mvhsn_solve_spd <- function(x, rhs = diag(nrow(x))) {
  factor <- chol(mvhsn_symmetrize(x))
  backsolve(factor, forwardsolve(t(factor), rhs))
}

mvhsn_logdet_spd <- function(x) {
  factor <- chol(mvhsn_symmetrize(x))
  2 * sum(log(diag(factor)))
}

mvhsn_normalize_kronecker <- function(Sigma, Psi) {
  q <- nrow(Psi)
  scale <- exp(mvhsn_logdet_spd(Psi) / q)
  list(
    Sigma = mvhsn_symmetrize(Sigma * scale),
    Psi = mvhsn_symmetrize(Psi / scale),
    scale = scale
  )
}

mvhsn_stop_ecm <- function(
    message,
    reason,
    iteration,
    history,
    parameters) {
  condition <- structure(
    list(
      message = message,
      call = NULL,
      reason = reason,
      iteration = iteration,
      history = history,
      parameters = parameters
    ),
    class = c("mvhsn_ecm_failure", "error", "condition")
  )
  stop(condition)
}

mvhsn_e_step_one <- function(
    x,
    M,
    A,
    Sigma,
    Psi,
    backend = "MomTrunc",
    fallback_backend = "none",
    probability_seed = 1L,
    cdf_tolerance = 1e-6,
    cdf_maxpts = NULL,
    conditional_state = NULL) {
  backend <- match.arg(
    backend, c("MomTrunc")
  )
  fallback_backend <- match.arg(fallback_backend, c("none", "MomTrunc"))
  conditional <- mvhsn_conditional_parameters(
    x, M, A, Sigma, Psi, conditional_state = conditional_state
  )
  dimension <- length(conditional$mean)
  lower <- rep(0, dimension)
  upper <- rep(Inf, dimension)

  evaluate_backend <- function() {
    if (!requireNamespace("MomTrunc", quietly = TRUE)) {
      stop("Package 'MomTrunc' is not installed.", call. = FALSE)
    }
    value <- suppressMessages(MomTrunc::meanvarTMD(
      lower = lower,
      upper = upper,
      mu = conditional$mean,
      Sigma = conditional$covariance,
      dist = "normal"
    ))
    mean <- as.vector(value$mean)
    covariance <- as.matrix(value$varcov)
    list(
      mean = mean,
      covariance = covariance,
      second = as.matrix(value$EYY),
      backend = "MomTrunc",
      backend_version = as.character(utils::packageVersion("MomTrunc")),
      engine_diagnostics = NULL
    )
  }
  moments_started <- proc.time()[["elapsed"]]
  primary <- tryCatch(evaluate_backend(), error = identity)
  validate_backend_result <- function(value) {
    if (length(value$mean) != dimension ||
        !identical(dim(value$covariance), c(dimension, dimension)) ||
        !identical(dim(value$second), c(dimension, dimension))) {
      stop("backend returned moments with invalid dimensions", call. = FALSE)
    }
    if (any(!is.finite(c(
      value$mean, value$covariance, value$second
    )))) {
      stop("backend returned non-finite moments", call. = FALSE)
    }
    symmetry_error <- max(abs(value$covariance - t(value$covariance)))
    covariance_scale <- max(1, max(abs(diag(value$covariance))))
    minimum_eigenvalue <- min(eigen(
      (value$covariance + t(value$covariance)) / 2,
      symmetric = TRUE, only.values = TRUE
    )$values)
    if (symmetry_error > 1e-8 * covariance_scale ||
        minimum_eigenvalue < -1e-8 * covariance_scale) {
      stop(
        sprintf(
          paste0("backend returned an invalid covariance ",
                 "(symmetry %.6g, minimum eigenvalue %.6g)"),
          symmetry_error, minimum_eigenvalue
        ),
        call. = FALSE
      )
    }
    consistency <- max(abs(
      value$second -
        (value$covariance + tcrossprod(value$mean))
    ))
    if (!is.finite(consistency) || consistency > 1e-6) {
      stop(
        sprintf(
          "backend returned inconsistent moments (error %.6g)",
          consistency
        ),
        call. = FALSE
      )
    }
    value
  }
  if (!inherits(primary, "error")) {
    primary <- tryCatch(
      validate_backend_result(primary), error = identity
    )
  }
  fallback_used <- FALSE
  fallback_reason <- ""
  if (inherits(primary, "error") && fallback_backend == "MomTrunc" &&
      backend != "MomTrunc") {
    fallback_used <- TRUE
    fallback_reason <- conditionMessage(primary)
    requested_backend <- backend
    backend <- "MomTrunc"
    primary <- tryCatch(evaluate_backend(), error = identity)
    backend <- requested_backend
    if (!inherits(primary, "error")) {
      primary <- tryCatch(
        validate_backend_result(primary), error = identity
      )
    }
  }
  if (inherits(primary, "error")) {
    stop(
      sprintf(
        "Truncated-normal moments failed with backend '%s': %s",
        backend,
        conditionMessage(primary)
      ),
      call. = FALSE
    )
  }
  used_backend <- primary$backend
  used_backend_version <- primary$backend_version
  engine_diagnostics <- primary$engine_diagnostics
  moments <- primary[c("mean", "covariance", "second")]
  moments_seconds <- proc.time()[["elapsed"]] - moments_started
  moments$covariance <- mvhsn_symmetrize(moments$covariance)
  moments$second <- mvhsn_symmetrize(moments$second)
  consistency_error <- max(abs(
    moments$second -
      (moments$covariance + tcrossprod(moments$mean))
  ))
  probability_started <- proc.time()[["elapsed"]]
  probability <- mvhsn_orthant_probability(
    conditional$mean,
    conditional$covariance,
    seed = probability_seed,
    tolerance = cdf_tolerance,
    maxpts = cdf_maxpts
  )
  probability_seconds <- proc.time()[["elapsed"]] - probability_started
  c(
    moments,
    list(
      conditional = conditional,
      probability = probability,
      backend = used_backend,
      requested_backend = backend,
      backend_version = used_backend_version,
      fallback_used = fallback_used,
      fallback_reason = fallback_reason,
      engine_diagnostics = engine_diagnostics,
      consistency_error = consistency_error,
      moments_seconds = moments_seconds,
      probability_seconds = probability_seconds,
      status = "ok",
      dimension = dimension,
      cdf_tolerance = cdf_tolerance,
      cdf_maxpts = probability$maxpts
    )
  )
}

mvhsn_e_step <- function(
    X,
    M,
    A,
    Sigma,
    Psi,
    backend = "MomTrunc",
    fallback_backend = "none",
    probability_seed = 1L,
    cdf_tolerance = 1e-6,
    cdf_maxpts = NULL,
    progress_callback = NULL,
    progress_interval = 10L) {
  backend <- match.arg(backend, "MomTrunc")
  fallback_backend <- match.arg(fallback_backend, c("none", "MomTrunc"))
  if (length(dim(X)) == 2L) {
    X <- array(X, dim = c(nrow(X), ncol(X), 1L))
  }
  if (length(dim(X)) != 3L ||
      !identical(dim(X)[1:2], dim(M)) ||
      any(!is.finite(X))) {
    stop("X must be a finite p by q matrix or p by q by n array.",
         call. = FALSE)
  }
  n <- dim(X)[3L]
  if (!is.null(progress_callback) && !is.function(progress_callback)) {
    stop("progress_callback must be a function or NULL.", call. = FALSE)
  }
  if (length(progress_interval) != 1L || !is.finite(progress_interval) ||
      progress_interval < 1L || progress_interval != as.integer(progress_interval)) {
    stop("progress_interval must be a positive integer.", call. = FALSE)
  }
  dimension <- length(M)
  # K, K^{-1}, Q and Q^{-1} depend only on the current ECM parameters.
  # Cache them once per iteration; each observation still gets its own
  # conditional mean and truncated-normal moments.
  conditional_state <- mvhsn_conditional_state(M, A, Sigma, Psi)
  means <- matrix(NA_real_, nrow = dimension, ncol = n)
  covariances <- array(NA_real_, dim = c(dimension, dimension, n))
  seconds <- array(NA_real_, dim = c(dimension, dimension, n))
  log_probabilities <- numeric(n)
  probability_errors <- numeric(n)
  consistency_errors <- numeric(n)
  messages <- character(n)
  used_backends <- character(n)
  backend_versions <- character(n)
  fallback_used <- logical(n)
  fallback_reasons <- character(n)
  probability_algorithms <- character(n)
  probability_statuses <- character(n)
  probability_attempts <- integer(n)
  moments_seconds <- numeric(n)
  probability_seconds <- numeric(n)
  engine_algorithms <- character(n)
  engine_samples_per_randomization <- rep(NA_real_, n)
  engine_randomizations <- rep(NA_integer_, n)
  engine_accuracy_escalations <- rep(NA_integer_, n)

  for (i in seq_len(n)) {
    value <- mvhsn_e_step_one(
      matrix(
        X[, , i],
        nrow = dim(X)[1L], ncol = dim(X)[2L]
      ),
      M, A, Sigma, Psi,
      backend = backend,
      fallback_backend = fallback_backend,
      probability_seed = as.integer(
        (as.double(probability_seed) + i - 2) %% 2147483646 + 1
      ),
      cdf_tolerance = cdf_tolerance,
      cdf_maxpts = cdf_maxpts,
      conditional_state = conditional_state
    )
    means[, i] <- value$mean
    covariances[, , i] <- value$covariance
    seconds[, , i] <- value$second
    log_probabilities[i] <- value$probability$log_probability
    probability_errors[i] <- value$probability$absolute_error
    consistency_errors[i] <- value$consistency_error
    messages[i] <- value$probability$message
    used_backends[i] <- value$backend
    backend_versions[i] <- value$backend_version
    fallback_used[i] <- value$fallback_used
    fallback_reasons[i] <- value$fallback_reason
    probability_algorithms[i] <- value$probability$algorithm
    probability_statuses[i] <- value$probability$status
    probability_attempts[i] <- value$probability$attempts
    moments_seconds[i] <- value$moments_seconds
    probability_seconds[i] <- value$probability_seconds
    if (!is.null(value$engine_diagnostics)) {
      engine_algorithms[i] <- value$engine_diagnostics$algorithm
      engine_samples_per_randomization[i] <-
        value$engine_diagnostics$samples_per_randomization
      engine_randomizations[i] <-
        value$engine_diagnostics$randomizations
      if (!is.null(value$engine_diagnostics$accuracy_escalations)) {
        engine_accuracy_escalations[i] <-
          value$engine_diagnostics$accuracy_escalations
      }
    }
    if (!is.null(progress_callback) &&
        (i %% as.integer(progress_interval) == 0L || i == n)) {
      progress_callback(i, n)
    }
  }
  list(
    mean = means,
    covariance = covariances,
    second = seconds,
    log_probability = log_probabilities,
    probability_error = probability_errors,
    diagnostics = list(
      requested_backend = backend,
      used_backends = unique(used_backends),
      backend_versions = unique(paste(
        used_backends, backend_versions, sep = "="
      )),
      fallback_used = any(fallback_used),
      fallback_count = sum(fallback_used),
      fallback_reasons = unique(fallback_reasons[nzchar(fallback_reasons)]),
      dimension = dimension,
      cdf_tolerance = cdf_tolerance,
      cdf_maxpts = if (is.null(cdf_maxpts)) NA_integer_ else cdf_maxpts,
      probability_algorithms = unique(probability_algorithms),
      probability_statuses = unique(probability_statuses),
      probability_resolved = all(probability_statuses == "ok") &&
        all(probability_errors <= cdf_tolerance),
      maximum_probability_attempts = max(probability_attempts),
      maximum_probability_error = max(probability_errors),
      sum_probability_error = sum(probability_errors),
      maximum_consistency_error = max(consistency_errors),
      moments_seconds = sum(moments_seconds),
      probability_seconds = sum(probability_seconds),
      mean_moments_seconds = mean(moments_seconds),
      mean_probability_seconds = mean(probability_seconds),
      engine_algorithms = unique(engine_algorithms[nzchar(engine_algorithms)]),
      engine_samples_per_randomization =
        engine_samples_per_randomization[is.finite(
          engine_samples_per_randomization
        )],
      engine_accuracy_escalations =
        engine_accuracy_escalations[!is.na(
          engine_accuracy_escalations
        )],
      maximum_engine_accuracy_escalations = if (any(!is.na(
        engine_accuracy_escalations
      ))) {
        max(engine_accuracy_escalations, na.rm = TRUE)
      } else {
        NA_integer_
      },
      engine_randomizations = unique(engine_randomizations[!is.na(
        engine_randomizations
      )]),
      messages = unique(messages[nzchar(messages)])
    )
  )
}

mvhsn_residual_second_moments <- function(X, M, A, moments) {
  n <- dim(X)[3L]
  dimension <- length(M)
  a <- as.vector(A)
  result <- array(NA_real_, dim = c(dimension, dimension, n))
  for (i in seq_len(n)) {
    y <- as.vector(X[, , i] - M)
    residual_mean <- y - a * moments$mean[, i]
    result[, , i] <- mvhsn_symmetrize(
      tcrossprod(residual_mean) +
        (a %o% a) * moments$covariance[, , i]
    )
  }
  result
}

mvhsn_update_M <- function(X, A, moments) {
  sample_mean <- apply(X, c(1L, 2L), mean)
  latent_mean <- matrix(
    rowMeans(moments$mean),
    nrow = nrow(A),
    ncol = ncol(A)
  )
  sample_mean - A * latent_mean
}

mvhsn_update_A <- function(
    X,
    M,
    Sigma,
    Psi,
    moments,
    safeguard = FALSE,
    condition_limit = 1e12) {
  n <- dim(X)[3L]
  dimension <- length(M)
  precision <- kronecker(
    mvhsn_solve_spd(Psi),
    mvhsn_solve_spd(Sigma)
  )
  lhs <- matrix(0, nrow = dimension, ncol = dimension)
  rhs <- numeric(dimension)
  for (i in seq_len(n)) {
    lhs <- lhs + precision * moments$second[, , i]
    rhs <- rhs +
      moments$mean[, i] * (precision %*% as.vector(X[, , i] - M))
  }
  lhs <- mvhsn_symmetrize(lhs)
  safeguarded <- FALSE
  safeguard_info <- NULL
  condition_number <- mvhsn_condition_number(lhs)
  if (!mvhsn_is_positive_definite(lhs, tolerance = 1e-12) ||
      condition_number > condition_limit) {
    if (!safeguard) {
      stop(
        sprintf(
          paste0(
            "The A CM-step system is not numerically admissible ",
            "(condition number %.6g)."
          ),
          condition_number
        ),
        call. = FALSE
      )
    }
    lhs <- mvhsn_make_positive_definite(lhs, relative_floor = 1e-10)
    safeguard_info <- attr(lhs, "safeguard_info")
    attr(lhs, "safeguard_info") <- NULL
    safeguarded <- TRUE
  }
  result <- matrix(
    mvhsn_solve_spd(lhs, rhs), nrow = nrow(M), ncol = ncol(M)
  )
  attr(result, "safeguarded") <- safeguarded
  attr(result, "safeguard_info") <- safeguard_info
  attr(result, "condition_number") <- condition_number
  result
}

mvhsn_update_Psi <- function(
    residual_seconds,
    Sigma,
    p,
    q,
    safeguard = FALSE,
    condition_limit = 1e12) {
  n <- dim(residual_seconds)[3L]
  sigma_inverse <- mvhsn_solve_spd(Sigma)
  update <- matrix(0, nrow = q, ncol = q)
  for (i in seq_len(n)) {
    for (column in seq_len(q)) {
      rows_column <- ((column - 1L) * p + 1L):(column * p)
      for (other in seq_len(q)) {
        rows_other <- ((other - 1L) * p + 1L):(other * p)
        block <- residual_seconds[rows_column, rows_other, i]
        update[column, other] <- update[column, other] +
          sum(sigma_inverse * t(block))
      }
    }
  }
  update <- mvhsn_symmetrize(update / (n * p))
  safeguarded <- FALSE
  safeguard_info <- NULL
  condition_number <- mvhsn_condition_number(update)
  if (!mvhsn_is_positive_definite(update, tolerance = 1e-12) ||
      condition_number > condition_limit) {
    if (!safeguard) {
      stop(
        sprintf(
          paste0(
            "The Psi CM-step update is not numerically admissible ",
            "(condition number %.6g)."
          ),
          condition_number
        ),
        call. = FALSE
      )
    }
    update <- mvhsn_make_positive_definite(update, relative_floor = 1e-10)
    safeguard_info <- attr(update, "safeguard_info")
    attr(update, "safeguard_info") <- NULL
    safeguarded <- TRUE
  }
  determinant_scale <- exp(mvhsn_logdet_spd(update) / q)
  result <- mvhsn_symmetrize(update / determinant_scale)
  attr(result, "safeguarded") <- safeguarded
  attr(result, "safeguard_info") <- safeguard_info
  attr(result, "condition_number") <- condition_number
  result
}

mvhsn_damp_Psi <- function(previous, proposed, weight) {
  if (weight >= 1) return(proposed)
  blended <- mvhsn_symmetrize((1 - weight) * previous + weight * proposed)
  scale <- exp(mvhsn_logdet_spd(blended) / nrow(blended))
  mvhsn_symmetrize(blended / scale)
}

mvhsn_update_Sigma <- function(
    residual_seconds,
    Psi,
    p,
    q,
    safeguard = FALSE,
    condition_limit = 1e12) {
  n <- dim(residual_seconds)[3L]
  psi_inverse <- mvhsn_solve_spd(Psi)
  update <- matrix(0, nrow = p, ncol = p)
  for (i in seq_len(n)) {
    for (column in seq_len(q)) {
      rows_column <- ((column - 1L) * p + 1L):(column * p)
      for (other in seq_len(q)) {
        rows_other <- ((other - 1L) * p + 1L):(other * p)
        update <- update +
          psi_inverse[other, column] *
          residual_seconds[rows_column, rows_other, i]
      }
    }
  }
  update <- mvhsn_symmetrize(update / (n * q))
  safeguarded <- FALSE
  safeguard_info <- NULL
  condition_number <- mvhsn_condition_number(update)
  if (!mvhsn_is_positive_definite(update, tolerance = 1e-12) ||
      condition_number > condition_limit) {
    if (!safeguard) {
      stop(
        sprintf(
          paste0(
            "The Sigma CM-step update is not numerically admissible ",
            "(condition number %.6g)."
          ),
          condition_number
        ),
        call. = FALSE
      )
    }
    update <- mvhsn_make_positive_definite(update, relative_floor = 1e-10)
    safeguard_info <- attr(update, "safeguard_info")
    attr(update, "safeguard_info") <- NULL
    safeguarded <- TRUE
  }
  attr(update, "safeguarded") <- safeguarded
  attr(update, "safeguard_info") <- safeguard_info
  attr(update, "condition_number") <- condition_number
  update
}

mvhsn_q_state <- function(Sigma, Psi) {
  list(
    precision = kronecker(
      mvhsn_solve_spd(Psi),
      mvhsn_solve_spd(Sigma)
    ),
    logdet_sigma = mvhsn_logdet_spd(Sigma),
    logdet_psi = mvhsn_logdet_spd(Psi)
  )
}

mvhsn_q_function <- function(
    X, M, A, Sigma, Psi, moments,
    residual_seconds = NULL,
    q_state = NULL) {
  p <- nrow(M)
  q <- ncol(M)
  n <- dim(X)[3L]
  if (is.null(residual_seconds)) {
    residual_seconds <- mvhsn_residual_second_moments(X, M, A, moments)
  }
  if (is.null(q_state)) {
    q_state <- mvhsn_q_state(Sigma, Psi)
  }
  quadratic <- sum(vapply(seq_len(n), function(i) {
    sum(q_state$precision * t(residual_seconds[, , i]))
  }, numeric(1)))
  -0.5 * n * q * q_state$logdet_sigma -
    0.5 * n * p * q_state$logdet_psi -
    0.5 * quadratic
}

#' Total log-likelihood for the matrix-variate Hadamard skew-normal model
#'
#' Evaluate supplied parameters by summing MVHSN log-density contributions.
#' This function does not estimate parameters; use [mv_fit()] for estimation.
#'
#' @inheritParams dmvhsn
#' @param diagnostics Logical, default `FALSE`. Return the density evaluator's
#'   numerical diagnostics together with the total log-likelihood.
#' @return With `diagnostics = FALSE`, a numeric scalar containing the total
#'   log-likelihood, not the average. With `diagnostics = TRUE`, a list with
#'   scalar `loglik` and all fields returned by [dmvhsn()] in diagnostic mode,
#'   including per-observation `log_density`, `probability_error`, and
#'   `probability_resolved`.
#' @details Accepts one finite `p` by `q` matrix or a complete `p` by `q` by
#'   `n` sample array. Censored and missing entries are not supported.
#'   Numerical integration controls have the same meaning as in [dmvhsn()].
#' @examples
#' x <- array(c(-.2, .3, 1), c(1, 1, 3))
#' M <- matrix(0, 1, 1)
#' A <- matrix(.2, 1, 1)
#' loglik_mvhsn(x, M, A, Sigma = diag(1), Psi = diag(1))
#' out <- loglik_mvhsn(x, M, A, diag(1), diag(1), diagnostics = TRUE)
#' out$loglik
#' out$probability_resolved
#' @seealso [dmvhsn()], [mv_fit()]
#' @export
loglik_mvhsn <- function(
    X,
    M,
    A,
    Sigma,
    Psi,
    probability_seed = 1L,
    cdf_tolerance = 1e-6,
    cdf_maxpts = NULL,
    diagnostics = FALSE) {
  value <- dmvhsn(
    X, M, A, Sigma, Psi,
    log = TRUE,
    cdf_tolerance = cdf_tolerance,
    cdf_maxpts = cdf_maxpts,
    probability_seed = probability_seed,
    diagnostics = diagnostics
  )
  if (diagnostics) {
    value$loglik <- sum(value$log_density)
    value
  } else {
    sum(value)
  }
}

mvhsn_initial_values <- function(X, skewness_shrinkage = 0.7) {
  if (length(dim(X)) != 3L || dim(X)[3L] < 3L || any(!is.finite(X))) {
    stop("X must be a finite p by q by n array with n >= 3.",
         call. = FALSE)
  }
  p <- dim(X)[1L]
  q <- dim(X)[2L]
  n <- dim(X)[3L]
  dimension <- p * q
  vectors <- matrix(
    vapply(
      seq_len(n), function(i) as.vector(X[, , i]),
      numeric(dimension)
    ),
    nrow = dimension, ncol = n
  )
  sample_mean <- rowMeans(vectors)
  centered <- sweep(vectors, 1L, sample_mean, FUN = "-")
  marginal_variance <- rowMeans(centered^2)
  marginal_third <- rowMeans(centered^3)
  constants <- mvhsn_half_normal_constants()
  a <- sign(marginal_third) *
    abs(marginal_third / constants$third_central_moment)^(1 / 3)
  maximum_a <- sqrt(
    pmax(marginal_variance, .Machine$double.eps) /
      constants$variance
  ) * 0.95
  a <- skewness_shrinkage * pmax(-maximum_a, pmin(maximum_a, a))
  M <- matrix(
    sample_mean - constants$mean * a,
    nrow = p, ncol = q
  )
  A <- matrix(a, nrow = p, ncol = q)

  empirical_covariance <- if (n > 1L) {
    matrix(stats::cov(t(vectors)), nrow = dimension, ncol = dimension)
  } else {
    diag(dimension)
  }
  gaussian_covariance <- empirical_covariance -
    diag(constants$variance * a^2, dimension)
  gaussian_covariance <- mvhsn_make_positive_definite(
    gaussian_covariance,
    relative_floor = 1e-6
  )
  initialization_safeguard <- attr(
    gaussian_covariance, "safeguard_info"
  )
  attr(gaussian_covariance, "safeguard_info") <- NULL
  Sigma <- diag(p)
  Psi <- diag(q)
  for (iteration in seq_len(10L)) {
    Psi <- mvhsn_update_Psi(
      array(gaussian_covariance, dim = c(dimension, dimension, 1L)),
      Sigma, p, q
    )
    attr(Psi, "safeguarded") <- NULL
    attr(Psi, "safeguard_info") <- NULL
    attr(Psi, "condition_number") <- NULL
    Sigma <- mvhsn_update_Sigma(
      array(gaussian_covariance, dim = c(dimension, dimension, 1L)),
      Psi, p, q
    )
    attr(Sigma, "safeguarded") <- NULL
    attr(Sigma, "safeguard_info") <- NULL
    attr(Sigma, "condition_number") <- NULL
  }
  normalized <- mvhsn_normalize_kronecker(Sigma, Psi)
  list(
    M = M,
    A = A,
    Sigma = normalized$Sigma,
    Psi = normalized$Psi,
    diagnostics = list(
      method = "marginal-third-moments",
      gaussian_covariance_safeguard = initialization_safeguard,
      kronecker_normalization_scale = normalized$scale
    )
  )
}

mvhsn_parameter_count <- function(p, q) {
  2L * p * q +
    p * (p + 1L) / 2L +
    q * (q + 1L) / 2L -
    1L
}

mvhsn_pack_parameters <- function(M, A, Sigma, Psi) {
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  p <- nrow(M)
  q <- ncol(M)
  normalized <- mvhsn_normalize_kronecker(Sigma, Psi)
  sigma_cholesky <- t(chol(normalized$Sigma))
  psi_cholesky <- t(chol(normalized$Psi))
  sigma_lower <- which(lower.tri(sigma_cholesky), arr.ind = TRUE)
  psi_lower <- which(lower.tri(psi_cholesky), arr.ind = TRUE)
  values <- c(
    as.vector(M),
    as.vector(A),
    log(diag(sigma_cholesky)),
    if (nrow(sigma_lower)) sigma_cholesky[sigma_lower] else numeric(),
    if (q > 1L) log(diag(psi_cholesky))[seq_len(q - 1L)] else numeric(),
    if (nrow(psi_lower)) psi_cholesky[psi_lower] else numeric()
  )
  names(values) <- c(
    paste0("M[", seq_len(p * q), "]"),
    paste0("A[", seq_len(p * q), "]"),
    paste0("log_chol_Sigma_diag[", seq_len(p), "]"),
    if (nrow(sigma_lower)) {
      sprintf(
        "chol_Sigma[%d,%d]",
        sigma_lower[, 1L], sigma_lower[, 2L]
      )
    } else character(),
    if (q > 1L) {
      paste0("log_chol_Psi_diag[", seq_len(q - 1L), "]")
    } else character(),
    if (nrow(psi_lower)) {
      sprintf(
        "chol_Psi[%d,%d]",
        psi_lower[, 1L], psi_lower[, 2L]
      )
    } else character()
  )
  stopifnot(length(values) == mvhsn_parameter_count(p, q))
  attr(values, "p") <- p
  attr(values, "q") <- q
  values
}

mvhsn_unpack_parameters <- function(values, p = NULL, q = NULL) {
  if (is.null(p)) p <- attr(values, "p")
  if (is.null(q)) q <- attr(values, "q")
  if (is.null(p) || is.null(q) ||
      length(values) != mvhsn_parameter_count(p, q) ||
      any(!is.finite(values))) {
    stop("Invalid identifiable MVHSN parameter vector.", call. = FALSE)
  }
  position <- 1L
  take <- function(count) {
    if (count == 0L) return(numeric())
    selected <- values[position:(position + count - 1L)]
    position <<- position + count
    unname(selected)
  }
  M <- matrix(take(p * q), nrow = p, ncol = q)
  A <- matrix(take(p * q), nrow = p, ncol = q)
  sigma_cholesky <- matrix(0, nrow = p, ncol = p)
  diag(sigma_cholesky) <- exp(take(p))
  sigma_lower <- which(lower.tri(sigma_cholesky), arr.ind = TRUE)
  if (nrow(sigma_lower)) {
    sigma_cholesky[sigma_lower] <- take(nrow(sigma_lower))
  }
  Sigma <- tcrossprod(sigma_cholesky)

  psi_cholesky <- matrix(0, nrow = q, ncol = q)
  psi_log_diagonal <- numeric(q)
  if (q > 1L) {
    psi_log_diagonal[seq_len(q - 1L)] <- take(q - 1L)
    psi_log_diagonal[q] <- -sum(psi_log_diagonal[seq_len(q - 1L)])
  }
  diag(psi_cholesky) <- exp(psi_log_diagonal)
  psi_lower <- which(lower.tri(psi_cholesky), arr.ind = TRUE)
  if (nrow(psi_lower)) {
    psi_cholesky[psi_lower] <- take(nrow(psi_lower))
  }
  Psi <- tcrossprod(psi_cholesky)
  stopifnot(position == length(values) + 1L)
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  list(M = M, A = A, Sigma = Sigma, Psi = Psi)
}

mvhsn_natural_parameter_vector <- function(M, A, Sigma, Psi) {
  validate_mvhsn_parameters(M, A, Sigma, Psi)
  p <- nrow(M)
  q <- ncol(M)
  sigma_lower <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  psi_lower <- which(lower.tri(Psi, diag = TRUE), arr.ind = TRUE)
  values <- c(
    as.vector(M),
    as.vector(A),
    Sigma[sigma_lower],
    Psi[psi_lower]
  )
  names(values) <- c(
    paste0("M[", seq_len(p * q), "]"),
    paste0("A[", seq_len(p * q), "]"),
    sprintf(
      "Sigma[%d,%d]", sigma_lower[, 1L], sigma_lower[, 2L]
    ),
    sprintf(
      "Psi[%d,%d]", psi_lower[, 1L], psi_lower[, 2L]
    )
  )
  values
}

mvhsn_relative_parameter_change <- function(old, new) {
  numerator <- sqrt(sum(vapply(names(old), function(name) {
    sum((new[[name]] - old[[name]])^2)
  }, numeric(1))))
  denominator <- sqrt(sum(vapply(names(old), function(name) {
    sum(old[[name]]^2)
  }, numeric(1))))
  numerator / max(1, denominator)
}

mvhsn_absolute_parameter_change <- function(old, new) {
  sqrt(sum(vapply(names(old), function(name) {
    sum((new[[name]] - old[[name]])^2)
  }, numeric(1))))
}

mvhsn_stationarity_score <- function(
    X,
    M,
    A,
    Sigma,
    Psi,
    moments,
    relative_step = .Machine$double.eps^(1 / 3)) {
  values <- mvhsn_pack_parameters(M, A, Sigma, Psi)
  p <- nrow(M)
  q <- ncol(M)
  n <- dim(X)[3L]
  objective <- function(candidate_values) {
    candidate <- mvhsn_unpack_parameters(candidate_values, p = p, q = q)
    mvhsn_q_function(
      X,
      candidate$M,
      candidate$A,
      candidate$Sigma,
      candidate$Psi,
      moments
    )
  }
  gradient <- vapply(seq_along(values), function(index) {
    step <- relative_step * max(1, abs(values[index]))
    upper <- values
    lower <- values
    upper[index] <- upper[index] + step
    lower[index] <- lower[index] - step
    (objective(upper) - objective(lower)) / (2 * step)
  }, numeric(1))
  names(gradient) <- names(values)
  gradient_per_observation <- gradient / n
  parameter_blocks <- sub("\\[.*$", "", names(gradient_per_observation))
  parameter_blocks[grepl("Sigma", parameter_blocks, fixed = TRUE)] <- "Sigma"
  parameter_blocks[grepl("Psi", parameter_blocks, fixed = TRUE)] <- "Psi"
  block_maximum_absolute_gradient_per_observation <- vapply(
    c("M", "A", "Sigma", "Psi"),
    function(block) {
      selected <- gradient_per_observation[parameter_blocks == block]
      if (length(selected)) max(abs(selected)) else 0
    },
    numeric(1)
  )
  list(
    gradient = gradient,
    gradient_per_observation = gradient_per_observation,
    maximum_absolute_gradient_per_observation = max(
      abs(gradient_per_observation)
    ),
    l2_gradient_per_observation = sqrt(sum(
      gradient_per_observation^2
    )),
    block_maximum_absolute_gradient_per_observation =
      block_maximum_absolute_gradient_per_observation,
    relative_step = relative_step,
    parameterization = "identifiable-log-Cholesky",
    resolved = all(is.finite(gradient_per_observation))
  )
}

mvhsn_convergence_pregate <- function(
    relative_change,
    absolute_change,
    loglik_change,
    loglik,
    relative_tolerance,
    absolute_tolerance,
    probability_resolved) {
  parameter_stable <- (
    is.finite(relative_change) &&
      relative_change <= relative_tolerance
  ) || (
    is.finite(absolute_change) &&
      absolute_change <= absolute_tolerance
  )
  likelihood_stable <- is.finite(loglik_change) &&
    is.finite(loglik) &&
    abs(loglik_change) <=
      absolute_tolerance + relative_tolerance * max(1, abs(loglik))
  parameter_stable && likelihood_stable && isTRUE(probability_resolved)
}

mvhsn_joint_convergence <- function(
    relative_change,
    absolute_change,
    loglik_change,
    loglik,
    relative_tolerance,
    absolute_tolerance,
    score_resolved,
    score_max_per_observation,
    score_tolerance,
    probability_resolved) {
  pregate_passed <- mvhsn_convergence_pregate(
    relative_change = relative_change,
    absolute_change = absolute_change,
    loglik_change = loglik_change,
    loglik = loglik,
    relative_tolerance = relative_tolerance,
    absolute_tolerance = absolute_tolerance,
    probability_resolved = probability_resolved
  )
  score_stable <- isTRUE(score_resolved) &&
    is.finite(score_max_per_observation) &&
    score_max_per_observation <= score_tolerance
  pregate_passed && score_stable
}

# Match the MVRSN ECM rule: one relative observed-loglikelihood increment.
mvhsn_mvrsn_relative_increment <- function(loglik_change, previous_loglik) {
  if (!is.finite(loglik_change) || !is.finite(previous_loglik)) return(Inf)
  abs(loglik_change) / (abs(previous_loglik) + .Machine$double.eps)
}

# Internal ECM implementation used by mv_fit().
mvhsn_ecm <- function(
    X,
    M_init = NULL,
    A_init = NULL,
    Sigma_init = NULL,
    Psi_init = NULL,
    max_iter = 100L,
    tolerance = 1e-6,
    stop_criterion = c("mvrsn_relative", "joint"),
    absolute_tolerance = tolerance,
    relative_tolerance = tolerance,
    backend = "MomTrunc",
    fallback_backend = "none",
    probability_seed = 20260728L,
    cdf_tolerance = 1e-6,
    cdf_maxpts = NULL,
    q_tolerance = 1e-7,
    loglik_tolerance = 1e-5,
    safeguard = FALSE,
    condition_limit = 1e12,
    stationarity_tolerance = tolerance,
    score_tolerance = sqrt(relative_tolerance),
    cm_inner_min_iter = 1L,
    cm_inner_max_iter = 1L,
    cm_inner_tolerance = 1e-6,
    psi_update = c("direct", "damped"),
    psi_damping = 0.5,
    q_polish_max_iter = 0L,
    q_polish_reltol = 1e-8,
    verbose = FALSE,
    checkpoint_path = NULL,
    checkpoint_identity = NULL,
    resume = FALSE,
    progress_callback = NULL) {
  backend <- match.arg(backend, "MomTrunc")
  fallback_backend <- match.arg(fallback_backend, c("none", "MomTrunc"))
  psi_update <- match.arg(psi_update)
  stop_criterion <- match.arg(stop_criterion)
  if (length(dim(X)) == 2L) {
    X <- array(X, dim = c(nrow(X), ncol(X), 1L))
  }
  if (length(dim(X)) != 3L || dim(X)[3L] < 2L || any(!is.finite(X))) {
    stop("X must be a finite p by q by n array with n >= 2.",
         call. = FALSE)
  }
  if (length(max_iter) != 1L || !is.finite(max_iter) ||
      max_iter < 1L || max_iter != as.integer(max_iter)) {
    stop("max_iter must be a positive integer.", call. = FALSE)
  }
  if (!is.finite(tolerance) || tolerance <= 0) {
    stop("tolerance must be positive and finite.", call. = FALSE)
  }
  if (length(q_tolerance) != 1L || !is.finite(q_tolerance) ||
      q_tolerance < 0 ||
      length(loglik_tolerance) != 1L ||
      !is.finite(loglik_tolerance) ||
      loglik_tolerance < 0 ||
      length(condition_limit) != 1L ||
      !is.finite(condition_limit) ||
      condition_limit <= 1 ||
      length(absolute_tolerance) != 1L ||
      !is.finite(absolute_tolerance) ||
      absolute_tolerance <= 0 ||
      length(relative_tolerance) != 1L ||
      !is.finite(relative_tolerance) ||
      relative_tolerance <= 0 ||
      length(stationarity_tolerance) != 1L ||
      !is.finite(stationarity_tolerance) ||
      stationarity_tolerance <= 0 ||
      length(score_tolerance) != 1L ||
      !is.finite(score_tolerance) ||
      score_tolerance <= 0 ||
      length(safeguard) != 1L ||
      !is.logical(safeguard) ||
      is.na(safeguard) ||
      length(cm_inner_max_iter) != 1L ||
      !is.finite(cm_inner_max_iter) ||
      length(cm_inner_min_iter) != 1L ||
      !is.finite(cm_inner_min_iter) ||
      cm_inner_min_iter < 1L ||
      cm_inner_min_iter != as.integer(cm_inner_min_iter) ||
      cm_inner_min_iter > cm_inner_max_iter ||
      cm_inner_max_iter < 1L ||
      cm_inner_max_iter != as.integer(cm_inner_max_iter) ||
      length(cm_inner_tolerance) != 1L ||
      !is.finite(cm_inner_tolerance) ||
      cm_inner_tolerance <= 0 ||
      length(psi_damping) != 1L || !is.finite(psi_damping) ||
      psi_damping <= 0 || psi_damping > 1 ||
      length(q_polish_max_iter) != 1L ||
      !is.finite(q_polish_max_iter) ||
      q_polish_max_iter < 0L ||
      q_polish_max_iter != as.integer(q_polish_max_iter) ||
      length(q_polish_reltol) != 1L ||
      !is.finite(q_polish_reltol) ||
      q_polish_reltol <= 0) {
    stop("Invalid ECM numerical controls.", call. = FALSE)
  }
  if (length(probability_seed) != 1L ||
      !is.finite(probability_seed)) {
    stop("probability_seed must be one finite number.", call. = FALSE)
  }
  probability_seed <- as.integer(
    (as.double(probability_seed) - 1) %% 2147483646 + 1
  )
  if (!is.null(progress_callback) && !is.function(progress_callback)) {
    stop("progress_callback must be a function or NULL.", call. = FALSE)
  }
  if (length(resume) != 1L || !is.logical(resume) || is.na(resume)) {
    stop("resume must be TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(resume) && is.null(checkpoint_path)) {
    stop("resume requires checkpoint_path.", call. = FALSE)
  }
  if (!is.null(checkpoint_path) &&
      (length(checkpoint_path) != 1L || !is.character(checkpoint_path) ||
       !nzchar(checkpoint_path) || is.null(checkpoint_identity))) {
    stop("checkpoint_path requires a non-empty path and identity.", call. = FALSE)
  }
  p <- dim(X)[1L]
  q <- dim(X)[2L]
  n <- dim(X)[3L]
  supplied <- c(
    !is.null(M_init), !is.null(A_init),
    !is.null(Sigma_init), !is.null(Psi_init)
  )
  if (any(supplied) && !all(supplied)) {
    stop("Supply either all four initial matrices or none of them.",
         call. = FALSE)
  }
  initial <- if (all(supplied)) {
    list(
      M = M_init,
      A = A_init,
      Sigma = Sigma_init,
      Psi = Psi_init,
      diagnostics = list(
        method = "user-supplied",
        gaussian_covariance_safeguard = NULL
      )
    )
  } else {
    mvhsn_initial_values(X)
  }
  initialization_diagnostics <- initial$diagnostics
  validate_mvhsn_parameters(
    initial$M, initial$A, initial$Sigma, initial$Psi
  )
  if (!identical(dim(initial$M), c(p, q))) {
    stop("Initial M and A dimensions do not match X.", call. = FALSE)
  }
  normalized <- mvhsn_normalize_kronecker(initial$Sigma, initial$Psi)
  parameters <- list(
    M = initial$M,
    A = initial$A,
    Sigma = normalized$Sigma,
    Psi = normalized$Psi
  )
  report_progress <- function(stage, iteration, current = NA_integer_,
                              total = NA_integer_, extra = list()) {
    if (!is.null(progress_callback)) {
      progress_callback(c(list(
        stage = stage, iteration = as.integer(iteration),
        current = as.integer(current), total = as.integer(total),
        timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3%z")
      ), extra))
    }
    invisible(NULL)
  }
  checkpoint_contract <- if (!is.null(checkpoint_path)) list(
    schema = "mvhsn-ecm-contract-v1",
    external = checkpoint_identity,
    data_md5 = mvhsn_checkpoint_digest(serialize(X, NULL, version = 3L)),
    initial_md5 = mvhsn_checkpoint_digest(serialize(
      initial[c("M", "A", "Sigma", "Psi")], NULL, version = 3L
    )),
    controls = list(
      max_iter = max_iter, tolerance = tolerance,
      stop_criterion = stop_criterion,
      absolute_tolerance = absolute_tolerance,
      relative_tolerance = relative_tolerance,
      stationarity_tolerance = stationarity_tolerance,
      score_tolerance = score_tolerance, backend = backend,
      fallback_backend = fallback_backend,
      probability_seed = probability_seed, cdf_tolerance = cdf_tolerance,
      cdf_maxpts = cdf_maxpts, q_tolerance = q_tolerance,
      loglik_tolerance = loglik_tolerance, safeguard = safeguard,
      condition_limit = condition_limit,
      cm_inner_max_iter = cm_inner_max_iter,
      cm_inner_min_iter = cm_inner_min_iter,
      cm_inner_tolerance = cm_inner_tolerance,
      psi_update = psi_update, psi_damping = psi_damping,
      q_polish_max_iter = q_polish_max_iter,
      q_polish_reltol = q_polish_reltol
    ),
    runtime = list(
      R = R.version.string,
      backend_version = local({
        package <- backend
        if (requireNamespace(package, quietly = TRUE)) {
          as.character(utils::packageVersion(package))
        } else NA_character_
      }),
      mvtnorm_version = if (requireNamespace("mvtnorm", quietly = TRUE)) {
        as.character(utils::packageVersion("mvtnorm"))
      } else NA_character_
    )
  ) else NULL
  history <- data.frame(
    iteration = integer(),
    loglik = numeric(),
    loglik_change = numeric(),
    relative_loglik_change = numeric(),
    relative_parameter_change = numeric(),
    current_score_max_per_observation = numeric(),
    convergence_confirmation_attempted = logical(),
    convergence_confirmation_probability_resolved = logical(),
    absolute_parameter_change = numeric(),
    q_start = numeric(),
    q_after_M = numeric(),
    q_after_A = numeric(),
    q_after_Psi = numeric(),
    q_after_Sigma = numeric(),
    q_after_polish = numeric(),
    cm_inner_iterations = integer(),
    cm_inner_min_q_difference = numeric(),
    q_polish_accepted = logical(),
    q_polish_convergence = integer(),
    q_polish_function_evaluations = integer(),
    q_polish_seconds = numeric(),
    maximum_cdf_error = numeric(),
    cdf_log_error_bound = numeric(),
    cdf_resolved = logical(),
    e_step_probability_resolved = logical(),
    safeguarded_updates = integer(),
    safeguard_max_relative_adjustment = numeric(),
    safeguard_matrices = character(),
    condition_A = numeric(),
    condition_Psi = numeric(),
    condition_Sigma = numeric(),
    finite_parameters = logical(),
    min_eigen_Psi = numeric(),
    min_eigen_Sigma = numeric(),
    max_eigen_Psi = numeric(),
    max_eigen_Sigma = numeric(),
    e_step_fallbacks = integer(),
    e_step_seconds = numeric(),
    e_step_moments_seconds = numeric(),
    e_step_probability_seconds = numeric(),
    likelihood_seconds = numeric(),
    iteration_seconds = numeric()
  )
  # Diagnostic trace for isolating long-run parameter plateaus. This does not
  # participate in the ECM updates or convergence decisions.
  parameter_history <- list(`0` = parameters)
  initial_likelihood_started <- proc.time()[["elapsed"]]
  initial_likelihood <- loglik_mvhsn(
    X,
    parameters$M, parameters$A, parameters$Sigma, parameters$Psi,
    probability_seed = probability_seed,
    cdf_tolerance = cdf_tolerance,
    cdf_maxpts = cdf_maxpts,
    diagnostics = TRUE
  )
  initial_likelihood_seconds <- (
    proc.time()[["elapsed"]] - initial_likelihood_started
  )
  previous_loglik <- initial_likelihood$loglik
  initial_row <- data.frame(
    iteration = 0L,
    loglik = previous_loglik,
    loglik_change = NA_real_,
    relative_loglik_change = NA_real_,
    relative_parameter_change = NA_real_,
    current_score_max_per_observation = NA_real_,
    convergence_confirmation_attempted = FALSE,
    convergence_confirmation_probability_resolved = NA,
    absolute_parameter_change = NA_real_,
    q_start = NA_real_,
    q_after_M = NA_real_,
    q_after_A = NA_real_,
    q_after_Psi = NA_real_,
    q_after_Sigma = NA_real_,
    q_after_polish = NA_real_,
    cm_inner_iterations = 0L,
    cm_inner_min_q_difference = NA_real_,
    q_polish_accepted = FALSE,
    q_polish_convergence = NA_integer_,
    q_polish_function_evaluations = 0L,
    q_polish_seconds = 0,
    maximum_cdf_error = initial_likelihood$maximum_absolute_error,
    cdf_log_error_bound = initial_likelihood$sum_log_error_bound,
    cdf_resolved = initial_likelihood$probability_resolved,
    e_step_probability_resolved = NA,
    safeguarded_updates = 0L,
    safeguard_max_relative_adjustment = 0,
    safeguard_matrices = "",
    condition_A = NA_real_,
    condition_Psi = NA_real_,
    condition_Sigma = NA_real_,
    finite_parameters = all(is.finite(c(
      parameters$M, parameters$A, parameters$Sigma, parameters$Psi
    ))),
    min_eigen_Psi = mvhsn_matrix_diagnostics(parameters$Psi)$minimum_eigenvalue,
    min_eigen_Sigma = mvhsn_matrix_diagnostics(parameters$Sigma)$minimum_eigenvalue,
    max_eigen_Psi = mvhsn_matrix_diagnostics(parameters$Psi)$maximum_eigenvalue,
    max_eigen_Sigma = mvhsn_matrix_diagnostics(parameters$Sigma)$maximum_eigenvalue,
    e_step_fallbacks = 0L,
    e_step_seconds = NA_real_,
    e_step_moments_seconds = NA_real_,
    e_step_probability_seconds = NA_real_,
    likelihood_seconds = initial_likelihood_seconds,
    iteration_seconds = NA_real_
  )
  history <- rbind(history, initial_row)
  converged <- FALSE
  termination_reason <- "maximum_iterations"
  latest_e_step <- NULL
  e_step_details <- list()
  safeguard_details <- list()
  inner_cycle_history <- list()
  score_history <- list()
  convergence_confirmation_attempts <- 0L

  start_iteration <- 1L
  if (isTRUE(resume)) {
    restored <- mvhsn_checkpoint_read(checkpoint_path, checkpoint_contract)
    required_state <- c(
      "parameters", "history", "parameter_history", "previous_loglik",
      "initial_likelihood", "latest_e_step", "e_step_details",
      "safeguard_details", "convergence_confirmation_attempts",
      "converged", "termination_reason", "rng_kind", "rng_state"
    )
    if (!is.list(restored) || !all(required_state %in% names(restored)) ||
        !is.data.frame(restored$history) ||
        !identical(as.integer(tail(restored$history$iteration, 1L)),
                   as.integer(restored$iteration)) ||
        restored$iteration < 1L || restored$iteration > max_iter) {
      stop("Checkpoint ECM state is invalid.", call. = FALSE)
    }
    validate_mvhsn_parameters(
      restored$parameters$M, restored$parameters$A,
      restored$parameters$Sigma, restored$parameters$Psi
    )
    parameters <- restored$parameters
    history <- restored$history
    parameter_history <- restored$parameter_history
    previous_loglik <- restored$previous_loglik
    initial_likelihood <- restored$initial_likelihood
    latest_e_step <- restored$latest_e_step
    e_step_details <- restored$e_step_details
    safeguard_details <- restored$safeguard_details
    inner_cycle_history <- if (is.null(restored$inner_cycle_history)) {
      list()
    } else restored$inner_cycle_history
    score_history <- if (is.null(restored$score_history)) {
      list()
    } else restored$score_history
    convergence_confirmation_attempts <-
      restored$convergence_confirmation_attempts
    converged <- restored$converged
    termination_reason <- restored$termination_reason
    do.call(RNGkind, as.list(restored$rng_kind))
    if (is.null(restored$rng_state)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", restored$rng_state, envir = .GlobalEnv)
    }
    start_iteration <- as.integer(restored$iteration) + 1L
    report_progress("restored", restored$iteration,
                    extra = list(checkpoint_iteration = restored$iteration))
  }

  iteration_sequence <- if (start_iteration <= max_iter && !converged) {
    seq.int(start_iteration, as.integer(max_iter))
  } else integer()
  for (iteration in iteration_sequence) {
    report_progress("iteration_start", iteration)
    iteration_started <- proc.time()[["elapsed"]]
    e_started <- proc.time()[["elapsed"]]
    iteration_probability_seed <- as.integer(
      (
        as.double(probability_seed) +
          as.double(iteration) * 100003 - 1
      ) %% 2147483646 + 1
    )
    moments <- mvhsn_e_step(
      X,
      parameters$M, parameters$A, parameters$Sigma, parameters$Psi,
      backend = backend,
      fallback_backend = fallback_backend,
      probability_seed = iteration_probability_seed,
      cdf_tolerance = cdf_tolerance,
      cdf_maxpts = cdf_maxpts,
      progress_callback = if (is.null(progress_callback)) NULL else {
        function(current, total) report_progress(
          "e_step_observations", iteration, current, total
        )
      }
    )
    e_seconds <- proc.time()[["elapsed"]] - e_started
    report_progress("e_step_complete", iteration, n, n,
                    extra = list(e_step_seconds = e_seconds))
    latest_e_step <- moments$diagnostics
    e_step_details[[length(e_step_details) + 1L]] <- c(
      list(iteration = iteration),
      moments$diagnostics
    )
    q_start_residual_seconds <- mvhsn_residual_second_moments(
      X, parameters$M, parameters$A, moments
    )
    q_start <- mvhsn_q_function(
      X,
      parameters$M, parameters$A, parameters$Sigma, parameters$Psi,
      moments,
      residual_seconds = q_start_residual_seconds
    )

    candidate <- parameters
    q_path <- q_start
    safeguarded_updates <- 0L
    a_safeguard_info <- NULL
    psi_safeguard_info <- NULL
    sigma_safeguard_info <- NULL
    condition_A <- NA_real_
    condition_Psi <- NA_real_
    condition_Sigma <- NA_real_
    cm_inner_iterations <- 0L
    iteration_inner_cycle_history <- list()
    for (cm_inner_iteration in seq_len(as.integer(cm_inner_max_iter))) {
      report_progress("cm_cycle", iteration, cm_inner_iteration,
                      cm_inner_max_iter)
      cm_inner_start <- candidate
      # PDF 155, CM-steps 1--4: Psi -> Sigma -> M -> A.  The same
      # E-step moments are held fixed throughout an optional inner cycle.
      residual_seconds <- mvhsn_residual_second_moments(
        X, candidate$M, candidate$A, moments
      )
      candidate$Psi <- mvhsn_update_Psi(
        residual_seconds, candidate$Sigma, p, q,
        safeguard = safeguard,
        condition_limit = condition_limit
      )
      report_progress("cm_psi", iteration, cm_inner_iteration,
                      cm_inner_max_iter)
      if (identical(psi_update, "damped")) {
        candidate$Psi <- mvhsn_damp_Psi(
          cm_inner_start$Psi, candidate$Psi, psi_damping
        )
      }
      psi_safeguard_info <- attr(candidate$Psi, "safeguard_info")
      condition_Psi <- attr(candidate$Psi, "condition_number")
      safeguarded_updates <- safeguarded_updates + as.integer(
        isTRUE(attr(candidate$Psi, "safeguarded"))
      )
      attr(candidate$Psi, "safeguarded") <- NULL
      attr(candidate$Psi, "safeguard_info") <- NULL
      attr(candidate$Psi, "condition_number") <- NULL
      q_after_Psi <- mvhsn_q_function(
        X,
        candidate$M, candidate$A, candidate$Sigma, candidate$Psi,
        moments,
        residual_seconds = residual_seconds
      )
      candidate$Sigma <- mvhsn_update_Sigma(
        residual_seconds, candidate$Psi, p, q,
        safeguard = safeguard,
        condition_limit = condition_limit
      )
      report_progress("cm_sigma", iteration, cm_inner_iteration,
                      cm_inner_max_iter)
      sigma_safeguard_info <- attr(candidate$Sigma, "safeguard_info")
      condition_Sigma <- attr(candidate$Sigma, "condition_number")
      safeguarded_updates <- safeguarded_updates + as.integer(
        isTRUE(attr(candidate$Sigma, "safeguarded"))
      )
      attr(candidate$Sigma, "safeguarded") <- NULL
      attr(candidate$Sigma, "safeguard_info") <- NULL
      attr(candidate$Sigma, "condition_number") <- NULL
      q_after_Sigma <- mvhsn_q_function(
        X,
        candidate$M, candidate$A, candidate$Sigma, candidate$Psi,
        moments,
        residual_seconds = residual_seconds
      )
      candidate$M <- mvhsn_update_M(X, candidate$A, moments)
      report_progress("cm_m", iteration, cm_inner_iteration,
                      cm_inner_max_iter)
      q_state <- mvhsn_q_state(candidate$Sigma, candidate$Psi)
      residual_seconds_M <- mvhsn_residual_second_moments(
        X, candidate$M, candidate$A, moments
      )
      q_after_M <- mvhsn_q_function(
        X,
        candidate$M, candidate$A, candidate$Sigma, candidate$Psi,
        moments,
        residual_seconds = residual_seconds_M,
        q_state = q_state
      )
      candidate$A <- mvhsn_update_A(
        X, candidate$M, candidate$Sigma, candidate$Psi, moments,
        safeguard = safeguard,
        condition_limit = condition_limit
      )
      report_progress("cm_a", iteration, cm_inner_iteration,
                      cm_inner_max_iter)
      a_safeguard_info <- attr(candidate$A, "safeguard_info")
      condition_A <- attr(candidate$A, "condition_number")
      safeguarded_updates <- safeguarded_updates + as.integer(
        isTRUE(attr(candidate$A, "safeguarded"))
      )
      attr(candidate$A, "safeguarded") <- NULL
      attr(candidate$A, "safeguard_info") <- NULL
      attr(candidate$A, "condition_number") <- NULL
      q_after_A <- mvhsn_q_function(
        X,
        candidate$M, candidate$A, candidate$Sigma, candidate$Psi,
        moments,
        q_state = q_state
      )
      q_path <- c(
        q_path, q_after_Psi, q_after_Sigma, q_after_M, q_after_A
      )
      cm_inner_iterations <- cm_inner_iteration
      iteration_inner_cycle_history[[length(iteration_inner_cycle_history) + 1L]] <- list(
        outer_iteration = iteration,
        inner_iteration = cm_inner_iteration,
        q_after_Psi = q_after_Psi,
        q_after_Sigma = q_after_Sigma,
        q_after_M = q_after_M,
        q_after_A = q_after_A,
        relative_parameter_change = mvhsn_relative_parameter_change(
          cm_inner_start, candidate
        )
      )
      if (mvhsn_relative_parameter_change(
          cm_inner_start, candidate
        ) <= cm_inner_tolerance && cm_inner_iteration >= cm_inner_min_iter) {
        break
      }
    }
    inner_cycle_history[[length(inner_cycle_history) + 1L]] <-
      iteration_inner_cycle_history
    q_after_polish <- q_after_A
    q_polish_accepted <- FALSE
    q_polish_convergence <- NA_integer_
    q_polish_function_evaluations <- 0L
    q_polish_seconds <- 0
    if (q_polish_max_iter > 0L) {
      polish_started <- proc.time()[["elapsed"]]
      polish_start <- mvhsn_pack_parameters(
        candidate$M, candidate$A, candidate$Sigma, candidate$Psi
      )
      polish <- tryCatch(
        stats::optim(
          polish_start,
          function(values) {
            proposed <- tryCatch(
              mvhsn_unpack_parameters(values, p = p, q = q),
              error = function(error) NULL
            )
            if (is.null(proposed)) return(.Machine$double.xmax / 100)
            value <- tryCatch(
              mvhsn_q_function(
                X,
                proposed$M, proposed$A,
                proposed$Sigma, proposed$Psi,
                moments
              ),
              error = function(error) -Inf
            )
            if (is.finite(value)) -value else .Machine$double.xmax / 100
          },
          method = "BFGS",
          control = list(
            maxit = as.integer(q_polish_max_iter),
            reltol = q_polish_reltol
          )
        ),
        error = function(error) NULL
      )
      q_polish_seconds <- proc.time()[["elapsed"]] - polish_started
      if (!is.null(polish)) {
        q_polish_convergence <- as.integer(polish$convergence)
        q_polish_function_evaluations <- as.integer(polish$counts[["function"]])
        polished_candidate <- tryCatch(
          mvhsn_unpack_parameters(polish$par, p = p, q = q),
          error = function(error) NULL
        )
        polished_q <- if (is.null(polished_candidate)) {
          -Inf
        } else {
          -as.numeric(polish$value)
        }
        if (is.finite(polished_q) &&
            polished_q >= q_after_A -
              q_tolerance * max(1, abs(q_after_A))) {
          candidate <- polished_candidate
          q_after_polish <- polished_q
          q_polish_accepted <- TRUE
        }
      }
      q_path <- c(q_path, q_after_polish)
    }
    q_differences <- diff(q_path)
    q_scale <- max(1, max(abs(q_path)))
    if (any(q_differences < -q_tolerance * q_scale)) {
      termination_reason <- "q_function_decreased"
      mvhsn_stop_ecm(
        message = sprintf(
          "A CM-step decreased Q at iteration %d: %s",
          iteration,
          paste(format(q_differences, digits = 8), collapse = ", ")
        ),
        reason = termination_reason,
        iteration = iteration,
        history = history,
        parameters = parameters
      )
    }

    report_progress("likelihood", iteration)
    likelihood_started <- proc.time()[["elapsed"]]
    likelihood <- loglik_mvhsn(
      X,
      candidate$M, candidate$A, candidate$Sigma, candidate$Psi,
      probability_seed = probability_seed,
      cdf_tolerance = cdf_tolerance,
      cdf_maxpts = cdf_maxpts,
      diagnostics = TRUE
    )
    likelihood_seconds <- proc.time()[["elapsed"]] - likelihood_started
    loglik_change <- likelihood$loglik - previous_loglik
    relative_loglik_change <- mvhsn_mvrsn_relative_increment(
      loglik_change, previous_loglik
    )
    likelihood_scale <- max(1, abs(previous_loglik))
    numerical_allowance <- loglik_tolerance * likelihood_scale +
      likelihood$sum_log_error_bound +
      initial_likelihood$sum_log_error_bound
    if (loglik_change < -numerical_allowance) {
      termination_reason <- "observed_loglik_decreased"
      mvhsn_stop_ecm(
        message = sprintf(
          paste0(
            "Observed log-likelihood decreased at iteration %d ",
            "(change %.8g, numerical allowance %.8g)."
          ),
          iteration, loglik_change, numerical_allowance
        ),
        reason = termination_reason,
        iteration = iteration,
        history = history,
        parameters = parameters
      )
    }
    relative_change <- mvhsn_relative_parameter_change(
      parameters, candidate
    )
    absolute_change <- mvhsn_absolute_parameter_change(
      parameters, candidate
    )
    convergence_confirmation_attempted <- FALSE
    confirmation_probability_resolved <- FALSE
    current_score <- list(
      resolved = FALSE,
      message = "convergence pregate not reached",
      maximum_absolute_gradient_per_observation = Inf,
      l2_gradient_per_observation = Inf,
      gradient = numeric(),
      gradient_per_observation = numeric(),
      block_maximum_absolute_gradient_per_observation = setNames(
        rep(Inf, 4L), c("M", "A", "Sigma", "Psi")
      ),
      parameterization = "identifiable-log-Cholesky"
    )
    # Record a score diagnostic at every external iteration. When the
    # convergence confirmation E-step is needed below, its fresher score
    # replaces this provisional score in the same iteration record.
    current_score <- tryCatch(
      mvhsn_stationarity_score(
        X,
        candidate$M, candidate$A,
        candidate$Sigma, candidate$Psi,
        moments
      ),
      error = function(error) {
        diagnostic <- current_score
        diagnostic$message <- conditionMessage(error)
        diagnostic
      }
    )
    if (stop_criterion == "joint" && mvhsn_convergence_pregate(
      relative_change = relative_change,
      absolute_change = absolute_change,
      loglik_change = loglik_change,
      loglik = likelihood$loglik,
      relative_tolerance = relative_tolerance,
      absolute_tolerance = absolute_tolerance,
      probability_resolved = likelihood$probability_resolved
    )) {
      report_progress("convergence_confirmation", iteration)
      convergence_confirmation_attempted <- TRUE
      convergence_confirmation_attempts <-
        convergence_confirmation_attempts + 1L
      confirmation_moments <- tryCatch(
        mvhsn_e_step(
          X,
          candidate$M, candidate$A,
          candidate$Sigma, candidate$Psi,
          backend = backend,
          fallback_backend = fallback_backend,
          probability_seed = probability_seed,
          cdf_tolerance = cdf_tolerance,
          cdf_maxpts = cdf_maxpts,
          progress_callback = if (is.null(progress_callback)) NULL else {
            function(current, total) report_progress(
              "confirmation_observations", iteration, current, total
            )
          }
        ),
        error = identity
      )
      if (!inherits(confirmation_moments, "error")) {
        confirmation_probability_resolved <- isTRUE(
          confirmation_moments$diagnostics$probability_resolved
        )
        current_score <- tryCatch(
          mvhsn_stationarity_score(
            X,
            candidate$M, candidate$A,
            candidate$Sigma, candidate$Psi,
            confirmation_moments
          ),
          error = function(error) {
            diagnostic <- current_score
            diagnostic$message <- conditionMessage(error)
            diagnostic
          }
        )
        e_step_details[[length(e_step_details) + 1L]] <- c(
          list(
            iteration = iteration,
            stage = "convergence-confirmation",
            candidate_consistent = TRUE
          ),
          confirmation_moments$diagnostics
        )
      } else {
        current_score$message <- conditionMessage(confirmation_moments)
        e_step_details[[length(e_step_details) + 1L]] <- list(
          iteration = iteration,
          stage = "convergence-confirmation",
          candidate_consistent = TRUE,
          error = conditionMessage(confirmation_moments)
        )
      }
    }
    current_score_max <- if (isTRUE(current_score$resolved)) {
      current_score$maximum_absolute_gradient_per_observation
    } else {
      NA_real_
    }
    score_history[[length(score_history) + 1L]] <- list(
      iteration = iteration,
      resolved = isTRUE(current_score$resolved),
      message = if (is.null(current_score$message)) "" else current_score$message,
      maximum_absolute_gradient_per_observation = current_score$maximum_absolute_gradient_per_observation,
      l2_gradient_per_observation = current_score$l2_gradient_per_observation,
      block_maximum_absolute_gradient_per_observation = current_score$block_maximum_absolute_gradient_per_observation,
      gradient_per_observation = current_score$gradient_per_observation
    )
    iteration_safeguards <- Filter(
      Negate(is.null),
      list(
        A = a_safeguard_info,
        Psi = psi_safeguard_info,
        Sigma = sigma_safeguard_info
      )
    )
    safeguard_details[[length(safeguard_details) + 1L]] <- list(
      iteration = iteration,
      matrices = iteration_safeguards
    )
    safeguard_adjustments <- vapply(
      iteration_safeguards,
      function(value) value$relative_adjustment,
      numeric(1)
    )
    iteration_seconds <- proc.time()[["elapsed"]] - iteration_started
    psi_diagnostics <- mvhsn_matrix_diagnostics(candidate$Psi)
    sigma_diagnostics <- mvhsn_matrix_diagnostics(candidate$Sigma)
    history <- rbind(history, data.frame(
      iteration = iteration,
      loglik = likelihood$loglik,
      loglik_change = loglik_change,
      relative_loglik_change = relative_loglik_change,
      relative_parameter_change = relative_change,
      current_score_max_per_observation = current_score_max,
      convergence_confirmation_attempted =
        convergence_confirmation_attempted,
      convergence_confirmation_probability_resolved =
        confirmation_probability_resolved,
      absolute_parameter_change = absolute_change,
      q_start = q_start,
      q_after_M = q_after_M,
      q_after_A = q_after_A,
      q_after_Psi = q_after_Psi,
      q_after_Sigma = q_after_Sigma,
      q_after_polish = q_after_polish,
      cm_inner_iterations = cm_inner_iterations,
      cm_inner_min_q_difference = min(q_differences),
      q_polish_accepted = q_polish_accepted,
      q_polish_convergence = q_polish_convergence,
      q_polish_function_evaluations = q_polish_function_evaluations,
      q_polish_seconds = q_polish_seconds,
      maximum_cdf_error = likelihood$maximum_absolute_error,
      cdf_log_error_bound = likelihood$sum_log_error_bound,
      cdf_resolved = likelihood$probability_resolved,
      e_step_probability_resolved =
        moments$diagnostics$probability_resolved,
      safeguarded_updates = safeguarded_updates,
      safeguard_max_relative_adjustment = if (
        length(safeguard_adjustments)
      ) max(safeguard_adjustments) else 0,
      safeguard_matrices = paste(
        names(iteration_safeguards), collapse = ","
      ),
      condition_A = condition_A,
      condition_Psi = condition_Psi,
      condition_Sigma = condition_Sigma,
      finite_parameters = all(is.finite(c(
        candidate$M, candidate$A, candidate$Sigma, candidate$Psi
      ))),
      min_eigen_Psi = psi_diagnostics$minimum_eigenvalue,
      min_eigen_Sigma = sigma_diagnostics$minimum_eigenvalue,
      max_eigen_Psi = psi_diagnostics$maximum_eigenvalue,
      max_eigen_Sigma = sigma_diagnostics$maximum_eigenvalue,
      e_step_fallbacks = moments$diagnostics$fallback_count,
      e_step_seconds = e_seconds,
      e_step_moments_seconds = moments$diagnostics$moments_seconds,
      e_step_probability_seconds =
        moments$diagnostics$probability_seconds,
      likelihood_seconds = likelihood_seconds,
      iteration_seconds = iteration_seconds
    ))
    parameters <- candidate
    parameter_history[[as.character(iteration)]] <- candidate
    previous_loglik <- likelihood$loglik
    initial_likelihood <- likelihood
    if (verbose) {
      message(sprintf(
        paste0(
          "[MVHSN_ECM] iteration=%d loglik=%.8f delta=%.6g ",
          "relative_change=%.6g e_step_seconds=%.3f"
        ),
        iteration, previous_loglik, loglik_change,
        relative_change, e_seconds
      ))
    }
    iteration_converged <- if (stop_criterion == "mvrsn_relative") {
      iteration >= 2L && relative_loglik_change <= tolerance
    } else mvhsn_joint_convergence(
      relative_change = relative_change,
      absolute_change = absolute_change,
      loglik_change = loglik_change,
      loglik = previous_loglik,
      relative_tolerance = relative_tolerance,
      absolute_tolerance = absolute_tolerance,
      score_resolved = current_score$resolved,
      score_max_per_observation = current_score_max,
      score_tolerance = score_tolerance,
      probability_resolved = confirmation_probability_resolved
    )
    if (iteration_converged) {
      converged <- TRUE
      termination_reason <- if (stop_criterion == "mvrsn_relative") {
        "mvrsn_relative_loglik"
      } else "joint_convergence"
    }
    if (!is.null(checkpoint_path)) {
      mvhsn_checkpoint_write(checkpoint_path, checkpoint_contract, list(
        iteration = iteration, parameters = parameters, history = history,
        parameter_history = parameter_history,
        previous_loglik = previous_loglik,
        initial_likelihood = initial_likelihood,
        latest_e_step = latest_e_step,
        e_step_details = e_step_details,
        safeguard_details = safeguard_details,
        inner_cycle_history = inner_cycle_history,
        score_history = score_history,
        convergence_confirmation_attempts = convergence_confirmation_attempts,
        converged = converged, termination_reason = termination_reason,
        rng_kind = RNGkind(),
        rng_state = get0(".Random.seed", envir = .GlobalEnv,
                         inherits = FALSE)
      ))
      report_progress("checkpoint", iteration,
                      extra = list(
                        checkpoint_iteration = iteration,
                        loglik = previous_loglik,
                        loglik_delta = loglik_change,
                        relative_change = relative_change,
                        e_step_seconds = e_seconds
                      ))
    }
    if (iteration_converged) {
      break
    }
  }
  report_progress("final_diagnostics", max(history$iteration))
  parameter_count <- mvhsn_parameter_count(p, q)
  fixed_point_residual <- if (nrow(history) > 1L) {
    tail(history$relative_parameter_change, 1L)
  } else {
    Inf
  }
  fixed_point_absolute_residual <- if (nrow(history) > 1L) {
    tail(history$absolute_parameter_change, 1L)
  } else {
    Inf
  }
  fixed_point_stationary <- (
      (
        is.finite(fixed_point_residual) &&
        fixed_point_residual <= stationarity_tolerance
      ) ||
      (
        is.finite(fixed_point_absolute_residual) &&
        fixed_point_absolute_residual <= absolute_tolerance
      )
    )
  score_diagnostic <- list(
    resolved = FALSE,
    message = "final stationarity diagnostic was not resolved",
    maximum_absolute_gradient_per_observation = Inf,
    l2_gradient_per_observation = Inf,
    gradient = numeric(),
    gradient_per_observation = numeric(),
    block_maximum_absolute_gradient_per_observation = setNames(
      rep(Inf, 4L), c("M", "A", "Sigma", "Psi")
    ),
    parameterization = "identifiable-log-Cholesky"
  )
  final_e_step_resolved <- FALSE
  final_moments <- tryCatch(
    mvhsn_e_step(
      X,
      parameters$M, parameters$A,
      parameters$Sigma, parameters$Psi,
      backend = backend,
      fallback_backend = fallback_backend,
      probability_seed = probability_seed,
      cdf_tolerance = cdf_tolerance,
      cdf_maxpts = cdf_maxpts,
      progress_callback = if (is.null(progress_callback)) NULL else {
        function(current, total) report_progress(
          "final_observations", max(history$iteration), current, total
        )
      }
    ),
    error = identity
  )
  if (!inherits(final_moments, "error")) {
    final_e_step_resolved <- isTRUE(
      final_moments$diagnostics$probability_resolved
    )
    score_diagnostic <- tryCatch(
      mvhsn_stationarity_score(
        X,
        parameters$M, parameters$A,
        parameters$Sigma, parameters$Psi,
        final_moments
      ),
      error = function(error) {
        list(
          resolved = FALSE,
          message = conditionMessage(error),
          maximum_absolute_gradient_per_observation = Inf,
          l2_gradient_per_observation = Inf,
          gradient = numeric(),
          gradient_per_observation = numeric(),
          block_maximum_absolute_gradient_per_observation = setNames(
            rep(Inf, 4L), c("M", "A", "Sigma", "Psi")
          ),
          parameterization = "identifiable-log-Cholesky"
        )
      }
    )
    e_step_details[[length(e_step_details) + 1L]] <- c(
      list(stage = "final-stationarity"),
      final_moments$diagnostics
    )
  } else {
    score_diagnostic$message <- conditionMessage(final_moments)
  }
  score_stationary <- isTRUE(score_diagnostic$resolved) &&
    score_diagnostic$maximum_absolute_gradient_per_observation <=
      score_tolerance
  stationary <- fixed_point_stationary && score_stationary
  nonconvergence_reason <- if (converged) {
    NA_character_
  } else if (!final_e_step_resolved) {
    "e_step_not_converged"
  } else if (fixed_point_stationary && !isTRUE(score_diagnostic$resolved)) {
    "score_unresolved"
  } else if (fixed_point_stationary && !score_stationary) {
    "parameter_stable_score_failed"
  } else {
    termination_reason
  }
  iteration_history <- history[history$iteration > 0L, , drop = FALSE]
  monotone_q <- all(
    apply(iteration_history[, c(
      "q_start", "q_after_Psi", "q_after_Sigma",
      "q_after_M", "q_after_A", "q_after_polish"
    ), drop = FALSE], 1L, function(values) {
      all(diff(values) >= -q_tolerance * max(1, max(abs(values))))
    })
  )
  monotone_loglik <- all(
    history$loglik_change[-1L] >=
      -loglik_tolerance *
        pmax(1, abs(history$loglik[-nrow(history)])) -
        history$cdf_log_error_bound[-1L] -
        history$cdf_log_error_bound[-nrow(history)]
  )
  scientific_backend_resolved <- identical(backend, "MomTrunc")
  scientifically_valid <- scientific_backend_resolved &&
    converged && stationary &&
    monotone_q && monotone_loglik &&
    all(history$cdf_resolved) &&
    all(history$e_step_probability_resolved[-1L]) &&
    final_e_step_resolved &&
    abs(det(parameters$Psi) - 1) <= 1e-8 &&
    all(is.finite(c(
      parameters$M, parameters$A, parameters$Sigma,
      parameters$Psi, previous_loglik
    )))
  structure(
    c(
      parameters,
      list(
        # Structured API. The flat fields below are retained as compatibility
        # aliases for existing callers and do not change the estimator.
        estimates = list(
          M = parameters$M,
          A = parameters$A,
          Sigma = parameters$Sigma,
          Psi = parameters$Psi,
          loglik = previous_loglik,
          parameter_count = parameter_count,
          AIC = -2 * previous_loglik + 2 * parameter_count,
          BIC = -2 * previous_loglik + log(n) * parameter_count
        ),
        convergence = list(
          converged = converged,
          iterations = max(history$iteration),
          termination_reason = termination_reason,
          stop_criterion = stop_criterion,
          stop_tolerance = tolerance,
          nonconvergence_reason = nonconvergence_reason,
          fixed_point_residual = fixed_point_residual,
          fixed_point_absolute_residual = fixed_point_absolute_residual,
          fixed_point_stationary = fixed_point_stationary,
          score_stationary = score_stationary,
          score_tolerance = score_tolerance,
          stationarity_score = score_diagnostic,
          convergence_confirmation_attempts =
            convergence_confirmation_attempts,
          final_e_step_resolved = final_e_step_resolved,
          stationary = stationary,
          scientifically_valid = scientifically_valid,
          scientific_backend_resolved = scientific_backend_resolved,
          monotone_q = monotone_q,
          monotone_loglik = monotone_loglik
        ),
        diagnostics = list(
          e_step = latest_e_step,
          e_step_history = e_step_details,
          convergence_confirmation_attempts =
            convergence_confirmation_attempts,
          parameter_history = parameter_history,
          initialization = initialization_diagnostics,
          safeguarded_updates = sum(history$safeguarded_updates),
          safeguard_details = safeguard_details,
          inner_cycle_history = inner_cycle_history,
          score_history = score_history,
          matrix_diagnostics = history[, c(
            "iteration", "finite_parameters", "condition_Psi",
            "condition_Sigma", "min_eigen_Psi", "min_eigen_Sigma",
            "max_eigen_Psi", "max_eigen_Sigma"
          ), drop = FALSE],
          timing = history[, c(
            "iteration", "e_step_seconds", "e_step_moments_seconds",
            "e_step_probability_seconds", "likelihood_seconds",
            "q_polish_seconds", "iteration_seconds"
          ), drop = FALSE]
        ),
        provenance = list(
          backend = backend,
          fallback_backend = fallback_backend,
          theory_source = "MVHSN_Atila-155.pdf",
          cm_order = "Psi-Sigma-M-A",
          call = match.call(),
          controls = list(
            max_iter = as.integer(max_iter),
            tolerance = tolerance,
            stop_criterion = stop_criterion,
            absolute_tolerance = absolute_tolerance,
            relative_tolerance = relative_tolerance,
            stationarity_tolerance = stationarity_tolerance,
            score_tolerance = score_tolerance,
            cdf_tolerance = cdf_tolerance,
            cdf_maxpts = cdf_maxpts,
            safeguard = safeguard,
            condition_limit = condition_limit,
            cm_inner_min_iter = as.integer(cm_inner_min_iter),
            cm_inner_max_iter = as.integer(cm_inner_max_iter),
            cm_inner_tolerance = cm_inner_tolerance,
            q_polish_max_iter = as.integer(q_polish_max_iter),
            q_polish_reltol = q_polish_reltol
          )
        ),
        loglik = previous_loglik,
        history = history,
        converged = converged,
        iterations = max(history$iteration),
        termination_reason = termination_reason,
        stop_criterion = stop_criterion,
        stop_tolerance = tolerance,
        nonconvergence_reason = nonconvergence_reason,
        fixed_point_residual = fixed_point_residual,
        fixed_point_absolute_residual = fixed_point_absolute_residual,
        fixed_point_stationary = fixed_point_stationary,
        score_stationary = score_stationary,
        score_tolerance = score_tolerance,
        stationarity_score = score_diagnostic,
        convergence_confirmation_attempts =
          convergence_confirmation_attempts,
        final_e_step_resolved = final_e_step_resolved,
        stationary = stationary,
        stationarity_tolerance = stationarity_tolerance,
        absolute_tolerance = absolute_tolerance,
        relative_tolerance = relative_tolerance,
        scientifically_valid = scientifically_valid,
        scientific_backend_resolved = scientific_backend_resolved,
        monotone_q = monotone_q,
        monotone_loglik = monotone_loglik,
        parameter_count = parameter_count,
        AIC = -2 * previous_loglik + 2 * parameter_count,
        BIC = -2 * previous_loglik + log(n) * parameter_count,
        e_step_diagnostics = latest_e_step,
        e_step_history = e_step_details,
        safeguarded_updates = sum(history$safeguarded_updates),
        safeguard_details = safeguard_details,
        inner_cycle_history = inner_cycle_history,
        score_history = score_history,
        cm_inner_max_iter = as.integer(cm_inner_max_iter),
        cm_inner_min_iter = as.integer(cm_inner_min_iter),
        cm_inner_tolerance = cm_inner_tolerance,
        cm_inner_iterations = sum(history$cm_inner_iterations),
        q_polish_max_iter = as.integer(q_polish_max_iter),
        q_polish_reltol = q_polish_reltol,
        q_polish_acceptances = sum(history$q_polish_accepted),
        q_polish_seconds = sum(history$q_polish_seconds),
        initialization_diagnostics = initialization_diagnostics,
        backend = backend,
        fallback_backend = fallback_backend,
        theory_source = "MVHSN_Atila-155.pdf",
        cm_order = "Psi-Sigma-M-A",
        call = match.call()
      )
    ),
    class = "mvhsn_ecm_fit"
  )
}

mvhsn_ecm_multistart <- function(
    X,
    starts = 3L,
    start_seed = 20260728L,
    first_start = NULL,
    ...) {
  if (starts < 1L || starts != as.integer(starts)) {
    stop("starts must be a positive integer.", call. = FALSE)
  }
  starts <- as.integer(starts)
  base <- if (is.null(first_start)) {
    mvhsn_initial_values(X)
  } else {
    required <- c("M", "A", "Sigma", "Psi")
    if (!is.list(first_start) || !all(required %in% names(first_start))) {
      stop(
        "first_start must provide M, A, Sigma and Psi.",
        call. = FALSE
      )
    }
    validate_mvhsn_parameters(
      first_start$M, first_start$A,
      first_start$Sigma, first_start$Psi
    )
    if (!identical(dim(first_start$M), dim(X)[1:2]) ||
        !identical(dim(first_start$A), dim(X)[1:2])) {
      stop("first_start dimensions do not match X.", call. = FALSE)
    }
    list(
      M = first_start$M,
      A = first_start$A,
      Sigma = first_start$Sigma,
      Psi = first_start$Psi,
      diagnostics = list(method = "warm-start")
    )
  }
  sample_mean <- apply(X, c(1L, 2L), mean)
  constants <- mvhsn_half_normal_constants()
  initial_values <- vector("list", starts)
  initial_values[[1L]] <- base
  if (starts > 1L) {
    for (index in 2:starts) {
      initial_values[[index]] <- mvhsn_preserve_random_seed(
        as.integer(
          (
            as.double(start_seed) + as.double(index) * 1009 - 1
          ) %% 2147483646 + 1
        ),
        {
          scale <- stats::runif(1L, 0.55, 1.45)
          noise_scale <- 0.08 * max(0.1, sqrt(mean(base$A^2)))
          A <- base$A * scale +
            matrix(
              stats::rnorm(length(base$A), sd = noise_scale),
              nrow = nrow(base$A), ncol = ncol(base$A)
            )
          list(
            M = sample_mean - constants$mean * A,
            A = A,
            Sigma = base$Sigma,
            Psi = base$Psi
          )
        }
      )
    }
  }
  fits <- vector("list", starts)
  errors <- character(starts)
  failure_details <- vector("list", starts)
  for (index in seq_len(starts)) {
    initial <- initial_values[[index]]
    fits[[index]] <- tryCatch(
      mvhsn_ecm(
        X,
        M_init = initial$M,
        A_init = initial$A,
        Sigma_init = initial$Sigma,
        Psi_init = initial$Psi,
        ...
      ),
      error = function(error) {
        errors[[index]] <<- conditionMessage(error)
        failure_details[[index]] <<- error
        NULL
      }
    )
  }
  valid <- which(vapply(fits, function(fit) {
    !is.null(fit) && is.finite(fit$loglik)
  }, logical(1)))
  if (!length(valid)) {
    stop(
      "All ECM starts failed: ",
      paste(unique(errors[nzchar(errors)]), collapse = " | "),
      call. = FALSE
    )
  }
  scientifically_valid <- valid[vapply(
    fits[valid],
    function(fit) isTRUE(fit$scientifically_valid),
    logical(1)
  )]
  converged <- valid[vapply(
    fits[valid],
    function(fit) isTRUE(fit$converged),
    logical(1)
  )]
  selection_pool <- if (length(scientifically_valid)) {
    scientifically_valid
  } else if (length(converged)) {
    converged
  } else {
    valid
  }
  loglik <- vapply(fits[selection_pool], `[[`, numeric(1), "loglik")
  best_index <- selection_pool[[which.max(loglik)]]
  structure(
    list(
      best = fits[[best_index]],
      best_start = best_index,
      fits = fits,
      errors = errors,
      failure_details = failure_details,
      best_scientifically_valid = isTRUE(
        fits[[best_index]]$scientifically_valid
      ),
      summary = data.frame(
        start = seq_len(starts),
        succeeded = vapply(fits, Negate(is.null), logical(1)),
        converged = vapply(fits, function(fit) {
          if (is.null(fit)) FALSE else fit$converged
        }, logical(1)),
        stationary = vapply(fits, function(fit) {
          if (is.null(fit)) FALSE else fit$stationary
        }, logical(1)),
        scientifically_valid = vapply(fits, function(fit) {
          if (is.null(fit)) FALSE else fit$scientifically_valid
        }, logical(1)),
        loglik = vapply(fits, function(fit) {
          if (is.null(fit)) NA_real_ else fit$loglik
        }, numeric(1)),
        error = errors,
        stringsAsFactors = FALSE
      )
    ),
    class = "mvhsn_ecm_multistart"
  )
}

mvhsn_parametric_bootstrap <- function(
    fit,
    X,
    replications = 200L,
    confidence = 0.95,
    seed = 20260729L,
    workers = 1L,
    minimum_success_rate = 0.8,
    refit_control = list()) {
  if (!inherits(fit, "mvhsn_ecm_fit")) {
    stop("fit must be an mvhsn_ecm_fit object.", call. = FALSE)
  }
  if (!isTRUE(fit$scientifically_valid)) {
    stop(
      "Parametric bootstrap requires a scientifically valid ECM fit.",
      call. = FALSE
    )
  }
  if (length(dim(X)) == 2L) {
    X <- array(X, dim = c(nrow(X), ncol(X), 1L))
  }
  if (length(dim(X)) != 3L ||
      !identical(dim(X)[1:2], dim(fit$M)) ||
      any(!is.finite(X))) {
    stop("X is incompatible with the fitted MVHSN model.", call. = FALSE)
  }
  if (length(replications) != 1L ||
      !is.finite(replications) ||
      replications < 2L ||
      replications != as.integer(replications) ||
      length(workers) != 1L ||
      !is.finite(workers) ||
      workers < 1L ||
      workers != as.integer(workers) ||
      length(confidence) != 1L ||
      !is.finite(confidence) ||
      confidence <= 0 ||
      confidence >= 1 ||
      length(minimum_success_rate) != 1L ||
      !is.finite(minimum_success_rate) ||
      minimum_success_rate <= 0 ||
      minimum_success_rate > 1 ||
      length(seed) != 1L ||
      !is.finite(seed)) {
    stop("Invalid parametric-bootstrap controls.", call. = FALSE)
  }
  forbidden <- intersect(
    names(refit_control),
    c("X", "M_init", "A_init", "Sigma_init", "Psi_init")
  )
  if (length(forbidden)) {
    stop(
      "refit_control cannot override: ",
      paste(forbidden, collapse = ", "),
      call. = FALSE
    )
  }
  replications <- as.integer(replications)
  workers <- as.integer(workers)
  n <- dim(X)[3L]
  identifiable_point <- mvhsn_pack_parameters(
    fit$M, fit$A, fit$Sigma, fit$Psi
  )
  natural_point <- mvhsn_natural_parameter_vector(
    fit$M, fit$A, fit$Sigma, fit$Psi
  )
  run_replication <- function(index) {
    sample_seed <- as.integer(
      (as.double(seed) + index * 10007 - 1) %% 2147483646 + 1
    )
    probability_seed <- as.integer(
      (as.double(seed) + index * 20011 - 1) %% 2147483646 + 1
    )
    simulated <- rmvhsn(
      n,
      fit$M, fit$A, fit$Sigma, fit$Psi,
      seed = sample_seed,
      keep_latent = FALSE
    )
    arguments <- c(
      list(
        X = simulated$X,
        M_init = fit$M,
        A_init = fit$A,
        Sigma_init = fit$Sigma,
        Psi_init = fit$Psi,
        probability_seed = probability_seed
      ),
      refit_control
    )
    refit <- tryCatch(
      do.call(mvhsn_ecm, arguments),
      error = identity
    )
    if (inherits(refit, "error")) {
      return(list(
        success = FALSE,
        identifiable_estimate = rep(
          NA_real_, length(identifiable_point)
        ),
        natural_estimate = rep(NA_real_, length(natural_point)),
        reason = conditionMessage(refit),
        sample_seed = sample_seed,
        probability_seed = probability_seed
      ))
    }
    if (!isTRUE(refit$scientifically_valid)) {
      return(list(
        success = FALSE,
        identifiable_estimate = rep(
          NA_real_, length(identifiable_point)
        ),
        natural_estimate = rep(NA_real_, length(natural_point)),
        reason = paste0(
          "refit_not_scientifically_valid:",
          refit$termination_reason
        ),
        sample_seed = sample_seed,
        probability_seed = probability_seed
      ))
    }
    list(
      success = TRUE,
      identifiable_estimate = mvhsn_pack_parameters(
        refit$M, refit$A, refit$Sigma, refit$Psi
      ),
      natural_estimate = mvhsn_natural_parameter_vector(
        refit$M, refit$A, refit$Sigma, refit$Psi
      ),
      reason = "",
      sample_seed = sample_seed,
      probability_seed = probability_seed
    )
  }
  indices <- seq_len(replications)
  results <- if (workers > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(
      indices,
      run_replication,
      mc.cores = workers,
      mc.preschedule = FALSE,
      mc.set.seed = FALSE
    )
  } else {
    lapply(indices, run_replication)
  }
  success <- vapply(results, `[[`, logical(1), "success")
  identifiable_estimates <- do.call(rbind, lapply(
    results, `[[`, "identifiable_estimate"
  ))
  colnames(identifiable_estimates) <- names(identifiable_point)
  natural_estimates <- do.call(rbind, lapply(
    results, `[[`, "natural_estimate"
  ))
  colnames(natural_estimates) <- names(natural_point)
  successful_identifiable <- identifiable_estimates[
    success, , drop = FALSE
  ]
  successful_natural <- natural_estimates[success, , drop = FALSE]
  success_rate <- mean(success)
  valid <- sum(success) >= 2L &&
    success_rate >= minimum_success_rate
  identifiable_covariance <- if (sum(success) >= 2L) {
    stats::cov(successful_identifiable)
  } else {
    matrix(
      NA_real_,
      nrow = length(identifiable_point),
      ncol = length(identifiable_point),
      dimnames = list(
        names(identifiable_point), names(identifiable_point)
      )
    )
  }
  covariance <- if (sum(success) >= 2L) {
    stats::cov(successful_natural)
  } else {
    matrix(
      NA_real_,
      nrow = length(natural_point),
      ncol = length(natural_point),
      dimnames = list(names(natural_point), names(natural_point))
    )
  }
  standard_error <- sqrt(diag(covariance))
  identifiable_standard_error <- sqrt(diag(identifiable_covariance))
  alpha <- (1 - confidence) / 2
  intervals <- if (sum(success) >= 2L) {
    t(apply(
      successful_natural,
      2L,
      stats::quantile,
      probs = c(alpha, 1 - alpha),
      names = FALSE,
      type = 8
    ))
  } else {
    matrix(
      NA_real_, nrow = length(natural_point), ncol = 2L,
      dimnames = list(names(natural_point), c("lower", "upper"))
    )
  }
  colnames(intervals) <- c("lower", "upper")
  structure(
    list(
      method = "parametric bootstrap",
      point_estimate = natural_point,
      standard_error = standard_error,
      covariance = covariance,
      identifiable_point_estimate = identifiable_point,
      identifiable_standard_error = identifiable_standard_error,
      identifiable_covariance = identifiable_covariance,
      confidence = confidence,
      intervals = intervals,
      estimates = natural_estimates,
      identifiable_estimates = identifiable_estimates,
      replication_status = data.frame(
        replication = indices,
        success = success,
        sample_seed = vapply(
          results, `[[`, integer(1), "sample_seed"
        ),
        probability_seed = vapply(
          results, `[[`, integer(1), "probability_seed"
        ),
        reason = vapply(results, `[[`, character(1), "reason"),
        stringsAsFactors = FALSE
      ),
      requested_replications = replications,
      successful_replications = sum(success),
      success_rate = success_rate,
      minimum_success_rate = minimum_success_rate,
      valid = valid,
      seed = seed,
      workers = workers,
      refit_control = refit_control
    ),
    class = "mvhsn_bootstrap"
  )
}

#' @export
print.mvhsn_ecm_fit <- function(x, ...) {
  cat("MVHSN ECM fit\n")
  cat("  convergence:", x$converged, "(", x$termination_reason, ")\n")
  cat("  iterations:", x$iterations, "\n")
  cat("  log-likelihood:", format(x$loglik, digits = 10), "\n")
  cat("  AIC:", format(x$AIC, digits = 10), "\n")
  cat("  BIC:", format(x$BIC, digits = 10), "\n")
  cat("  fixed-point residual:",
      format(x$fixed_point_residual, digits = 6), "\n")
  cat("  stationary:", x$stationary, "\n")
  cat("  scientifically valid:", x$scientifically_valid, "\n")
  cat("  monotone Q:", x$monotone_q, "\n")
  cat("  monotone observed log-likelihood:", x$monotone_loglik, "\n")
  invisible(x)
}

#' @export
print.mvhsn_bootstrap <- function(x, ...) {
  cat("MVHSN parametric bootstrap\n")
  cat("  successful:",
      x$successful_replications, "/", x$requested_replications, "\n")
  cat("  success rate:", format(x$success_rate, digits = 5), "\n")
  cat("  confidence:", x$confidence, "\n")
  cat("  scientifically valid:", x$valid, "\n")
  invisible(x)
}

#' @export
print.mvhsn_ecm_multistart <- function(x, ...) {
  cat("MVHSN ECM multi-start fit\n")
  cat("  starts:", nrow(x$summary), "\n")
  cat("  successful:", sum(x$summary$succeeded), "\n")
  cat("  best start:", x$best_start, "\n")
  cat("  best scientifically valid:", x$best_scientifically_valid, "\n")
  print(x$best)
  invisible(x)
}
