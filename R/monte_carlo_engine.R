# Shared, deterministic Monte Carlo infrastructure.

`%||%` <- function(left, right) if (!is.null(left)) left else right

default_mc_truth <- function(skew = FALSE, nu = NULL) {
  truth <- list(M = matrix(0, 2L, 2L), Sigma = diag(2L), Psi = diag(2L))
  if (skew) truth$A <- matrix(0.2, 2L, 2L)
  if (!is.null(nu)) truth$nu <- nu
  truth
}

# Each task receives its own L'Ecuyer stream before scheduling. Consequently,
# a campaign is reproducible for a fixed seed regardless of worker count.
run_independent_tasks <- function(tasks, worker, seed, workers = NULL) {
  if (!length(tasks)) return(list())
  seed <- as.integer(seed)
  if (length(seed) != 1L || is.na(seed)) {
    stop("'seed' must be one integer.", call. = FALSE)
  }
  if (is.null(workers)) workers <- parallel::detectCores(logical = TRUE)
  workers <- max(1L, min(validate_positive_integer(workers, "workers"), length(tasks)))

  old_kind <- RNGkind()
  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (old_seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (old_seed_exists) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  streams <- vector("list", length(tasks))
  streams[[1L]] <- get(".Random.seed", envir = .GlobalEnv)
  if (length(tasks) > 1L) {
    for (i in 2:length(tasks)) {
      streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])
    }
  }
  seeded_tasks <- Map(function(task, stream) list(task = task, stream = stream),
                      tasks, streams)
  execute <- function(item) {
    assign(".Random.seed", item$stream, envir = .GlobalEnv)
    worker(item$task)
  }

  if (workers == 1L || length(tasks) == 1L) return(lapply(seeded_tasks, execute))
  if (.Platform$OS.type == "windows") {
    cluster <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    return(parallel::parLapplyLB(cluster, seeded_tasks, execute))
  }
  parallel::mclapply(seeded_tasks, execute, mc.preschedule = FALSE,
                     mc.cores = workers, mc.set.seed = FALSE)
}

summarize_mc_results <- function(results) {
  groups <- split(results, results$n)
  summary <- do.call(rbind, lapply(groups, function(data) {
    output <- data.frame(
      n = unique(data$n), replications = nrow(data),
      convergence_rate = mean(data$converged, na.rm = TRUE),
      monotone_rate = mean(data$monotone, na.rm = TRUE),
      median_iterations = stats::median(data$iterations, na.rm = TRUE)
    )
    for (column in grep("^err_", names(data), value = TRUE)) {
      values <- data[[column]]
      output[[paste0("median_", column)]] <- if (all(is.na(values))) {
        NA_real_
      } else {
        stats::median(values, na.rm = TRUE)
      }
    }
    output
  }))
  rownames(summary) <- NULL
  summary
}

mc_result_row <- function(model, task, fit, truth) {
  result <- data.frame(
    model = model, n = task$n, replication = task$replication,
    err_M = NA_real_, err_A = NA_real_, err_Sigma = NA_real_,
    err_Psi = NA_real_, err_nu = NA_real_, err_lambda = NA_real_,
    loglik = NA_real_, BIC = NA_real_, iterations = NA_integer_,
    converged = FALSE, monotone = NA, det_Psi = NA_real_,
    error = NA_character_, stringsAsFactors = FALSE
  )
  if (inherits(fit, "error")) {
    result$error <- conditionMessage(fit)
    return(result)
  }

  result$err_M <- relative_frobenius_error(fit$M %||% fit$mu, truth$M)
  if (!is.null(truth$A) && !is.null(fit$A)) {
    result$err_A <- relative_frobenius_error(fit$A, truth$A)
  }
  result$err_Sigma <- relative_frobenius_error(fit$Sigma, truth$Sigma)
  result$err_Psi <- relative_frobenius_error(fit$Psi, truth$Psi)
  if (!is.null(truth$nu) && !is.null(fit$nu)) result$err_nu <- abs(fit$nu - truth$nu)
  if (!is.null(truth$lambda) && !is.null(fit$lambda)) {
    result$err_lambda <- relative_frobenius_error(fit$lambda, truth$lambda)
  }
  result$loglik <- utils::tail(fit$loglik, 1L)
  result$BIC <- fit$BIC
  result$iterations <- fit$iterations %||% fit$iter
  result$converged <- isTRUE(fit$converged)
  result$monotone <- fit$monotone %||% fit$monotone_loglik %||% NA
  result$det_Psi <- det(fit$Psi)
  result
}

run_model_monte_carlo <- function(model, sample_sizes, replications, truth,
                                  precision, max_iter, seed, workers,
                                  cens = NULL, Ind = NULL, verbose = FALSE,
                                  progress_dir = NULL,
                                  nu = NULL, lambda = NULL,
                                  epsilon = NULL, get.nu = NULL,
                                  nu_bounds = NULL, normalize_Psi = NULL,
                                  M_init = NULL, A_init = NULL,
                                  Sigma_init = NULL, Psi_init = NULL,
                                  q_policy = NULL, eig_floor = NULL,
                                  monotone_tol = NULL) {
  spec <- get_model_spec(model, require_fit = TRUE)
  if (!length(sample_sizes)) {
    stop("'sample_sizes' must contain positive integers.", call. = FALSE)
  }
  sample_sizes <- vapply(sample_sizes, validate_positive_integer, integer(1L),
                         name = "sample_sizes")
  replications <- validate_positive_integer(replications, "replications")
  validate_fit_controls(precision, max_iter)

  if (is.null(Ind)) Ind <- 1L
  if (isTRUE(spec$censored) && is.null(cens)) {
    stop("'cens' must be supplied for censored Monte Carlo campaigns.",
         call. = FALSE)
  }
  if (identical(model, "MVST") && is.null(nu) && is.null(truth$nu)) {
    stop("'nu' must be supplied either directly or in 'truth' for MVST.",
         call. = FALSE)
  }

  tasks <- unlist(lapply(sample_sizes, function(n) {
    lapply(seq_len(replications), function(replication) {
      list(n = n, replication = replication)
    })
  }), recursive = FALSE)

  rows <- run_independent_tasks(tasks, function(task) {
    progress_file <- NULL
    progress_callback <- NULL
    if (!is.null(progress_dir) && identical(model, "MVREN")) {
      dir.create(progress_dir, recursive = TRUE, showWarnings = FALSE)
      progress_file <- file.path(progress_dir, sprintf(
        "active_%d_%d_%d.tsv", task$n, task$replication, Sys.getpid()
      ))
      progress_callback <- function(iteration, max_iter, criterion) {
        line <- paste(
          Sys.getpid(), task$n, task$replication, iteration, max_iter,
          as.numeric(Sys.time()), sep = "\t"
        )
        tmp <- paste0(progress_file, ".tmp")
        writeLines(line, tmp, useBytes = TRUE)
        file.rename(tmp, progress_file)
        invisible(NULL)
      }
      on.exit(unlink(c(progress_file, paste0(progress_file, ".tmp"))), add = TRUE)
    }

    generation_args <- list(
      n = task$n,
      M = truth$M,
      A = truth$A %||% NULL,
      Sigma = truth$Sigma,
      Psi = truth$Psi
    )

    if (identical(model, "MVNC") || identical(model, "MVSNC")) {
      generation_args$cens <- cens
      generation_args$Ind <- Ind
    }

    if (identical(model, "MVST")) {
      generation_nu <- nu %||% truth$nu
      generation_args$nu <- generation_nu
    }

    if (identical(model, "MVREN")) {
      generation_args$lambda <- lambda %||% truth$lambda
    }

    fit <- tryCatch({
      generated <- do.call(spec$generate, generation_args)
      generated_X <- if (isTRUE(spec$censored)) generated$X.cens else generated
      generated_cc <- if (isTRUE(spec$censored)) generated$cc else NULL
      generated_LS <- if (isTRUE(spec$censored)) generated$LS else NULL

      fit_nu <- if (identical(model, "MVST")) {
        nu %||% truth$nu
      } else {
        NULL
      }

      suppressWarnings(run_ecm_model(
        spec = spec,
        X = generated_X,
        cc = generated_cc,
        LS = generated_LS,
        precision = precision,
        max_iter = max_iter,
        epsilon = epsilon,
        nu = fit_nu,
        get.nu = get.nu,
        nu_bounds = nu_bounds,
        normalize_Psi = normalize_Psi,
        M_init = M_init,
        A_init = A_init,
        Sigma_init = Sigma_init,
        Psi_init = Psi_init,
        q_policy = q_policy,
        verbose = verbose,
        eig_floor = eig_floor,
        monotone_tol = monotone_tol,
        progress_callback = progress_callback
      ))
    }, error = function(error) error)

    mc_result_row(model, task, fit, truth)
  }, seed = seed, workers = workers)

  results <- do.call(rbind, rows)
  list(results = results, summary = summarize_mc_results(results), truth = truth)
}

#' Run repeated simulation and estimation experiments
#'
#' Generate and fit a sample for each sample-size/replication pair. Independent
#' random streams make results reproducible across worker counts for a fixed
#' seed and task ordering. Parallelism applies to replications, not to ECM
#' iterations. No campaign files are saved unless `progress_dir` is supplied.
#' @param model One of `MVN`, `MVNC`, `MVSN`, `MVSNC`, `MVST`, `MVRSN`,
#'   `MVHSN`, or `MVREN`. MVHSN generates and fits complete observations.
#' @param sample_sizes Nonempty positive integer vector; default
#'   `c(50, 100, 200, 400)`. MVHSN default initialization requires sizes >= 3.
#' @param replications Positive integer number of replications per sample size.
#' @param truth Named list containing the data-generating parameters, typically
#'   `M`, `Sigma`, `Psi`, and, for skewed or latent-effect models, `A`.
#'   `MVST` may also obtain `nu` from this list and `MVREN` may obtain `lambda`
#'   from it.
#' @param workers Positive integer worker count. `NULL` uses all logical
#'   CPUs, capped at the number of tasks. Use `1` for sequential execution.
#' @param seed Integer random seed.
#' @param progress_dir Optional directory used to publish transient per-worker
#'   MVREN ECM iteration progress. Files are removed when each replication
#'   finishes. `NULL` disables progress reporting.
#' @param cens Censoring proportion in `[0, 1]` for `MVNC` and `MVSNC`. Required
#'   for censored campaigns.
#' @param Ind Integer censoring/missingness mechanism for `MVNC` and `MVSNC`:
#'   `1` for interval censoring, `2` for missing values, and `3` for a mixture.
#' @param nu Optional degrees of freedom for `MVST`. If `NULL`, the value in
#'   `truth$nu` is used. One of these must be supplied, and it must be
#'   greater than two because each sample is also fitted.
#' @param lambda Optional exponential-rate vector used when generating `MVREN`
#'   samples; supplied entries must be one. If `NULL`, `truth$lambda` is
#'   used; if that is also `NULL`, the
#'   MVREN generator uses its identified vector of ones.
#' @param verbose Logical iteration output; default `FALSE`. Passed only to
#'   models that support it.
#' @inheritParams mv_fit
#' @details Fitting controls have the same meaning as in [mv_fit()].
#'   Only `MVNC` and `MVSNC` support censored campaigns. `MVNIG` and `MVVG`
#'   have no estimator and are rejected. Warnings from individual fits are
#'   suppressed by the simulation engine; inspect `results` rather than
#'   relying on console output. Matrix error measures compare the supplied
#'   parameterization directly, so use matching covariance identification
#'   conventions in `truth` and fitting.
#' @return A list containing:
#' \describe{
#'   \item{results}{One data-frame row per replication, including `model`, `n`,
#'     `replication`, `loglik`, `BIC`, `iterations`, `converged`, `monotone`,
#'     `det_Psi`, and `error`. Failed fits have an error message,
#'     `converged = FALSE`, and missing estimates and diagnostics.
#'     Error columns `err_M`, `err_A`, `err_Sigma`, `err_Psi`, and
#'     `err_lambda` are relative Frobenius errors, using absolute error
#'     when the true norm is effectively zero; `err_nu` is absolute error.
#'     Inapplicable measures are `NA`.}
#'   \item{summary}{One row per sample size: replication count,
#'     `convergence_rate` and `monotone_rate`, plus `median_iterations`
#'     and `median_err_*`. Medians exclude missing values but include available
#'     estimates from nonconverged fits. Failed fits count against convergence;
#'     unavailable monotonicity diagnostics are excluded from its rate.
#'     All-missing error groups return `NA`; an all-missing rate can be `NaN`.}
#'   \item{truth}{The supplied generating-parameter list.}
#' }
#'
#' @examples
#' # Minimal syntax example; increase replications and max_iter for analysis.
#' \donttest{
#' truth <- list(M = matrix(1, 2, 2), Sigma = diag(2), Psi = diag(2))
#' mc <- mv_monte_carlo("MVN", sample_sizes = c(12, 20), replications = 2,
#'                      truth = truth, workers = 1, max_iter = 2, seed = 123)
#' mc$summary
#' mc$results[c("n", "replication", "converged", "error")]
#'
#' truth_h <- c(truth, list(A = matrix(.2, 2, 2)))
#' mc_h <- mv_monte_carlo("MVHSN", sample_sizes = 8, replications = 1,
#'                        truth = truth_h, workers = 1, max_iter = 1)
#' }
#' @family MVCens main interface
#' @export
mv_monte_carlo <- function(model, sample_sizes = c(50, 100, 200, 400),
                           replications = 200, truth, workers = NULL,
                           precision = 1e-6, max_iter = 500L,
                           seed = 123L, progress_dir = NULL,
                           cens = NULL, Ind = 1L, verbose = FALSE,
                           nu = NULL, lambda = NULL,
                           epsilon = NULL, get.nu = NULL,
                           nu_bounds = NULL, normalize_Psi = NULL,
                           M_init = NULL, A_init = NULL,
                           Sigma_init = NULL, Psi_init = NULL,
                           q_policy = NULL, eig_floor = NULL,
                           monotone_tol = NULL) {
  spec <- get_model_spec(model, require_fit = TRUE)
  if (!length(sample_sizes)) {
    stop("'sample_sizes' must contain positive integers.", call. = FALSE)
  }
  sample_sizes <- vapply(sample_sizes, validate_positive_integer, integer(1L),
                         name = "sample_sizes")
  replications <- validate_positive_integer(replications, "replications")
  validate_fit_controls(precision, max_iter)

  run_model_monte_carlo(
    model = spec$name,
    sample_sizes = sample_sizes,
    replications = replications,
    truth = truth,
    precision = precision,
    max_iter = max_iter,
    seed = seed,
    workers = workers,
    cens = cens,
    Ind = Ind,
    verbose = verbose,
    progress_dir = progress_dir,
    nu = nu,
    lambda = lambda,
    epsilon = epsilon,
    get.nu = get.nu,
    nu_bounds = nu_bounds,
    normalize_Psi = normalize_Psi,
    M_init = M_init,
    A_init = A_init,
    Sigma_init = Sigma_init,
    Psi_init = Psi_init,
    q_policy = q_policy,
    eig_floor = eig_floor,
    monotone_tol = monotone_tol
  )
}
