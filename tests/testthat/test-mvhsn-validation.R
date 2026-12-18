test_that("MVHSN checkpoints resume without changing scientific results", {
  X <- rmvhsn(12L, matrix(.5, 1), matrix(1, 1), matrix(.7, 1),
              matrix(1, 1), seed = 12, keep_latent = FALSE)$X
  initial <- MVCens:::mvhsn_initial_values(X)
  path <- tempfile("mvhsn-checkpoint-", fileext = ".rds")
  identity <- list(campaign = "test", task = "scalar")
  common <- c(list(X = X, max_iter = 3L, probability_seed = 123L,
                   cdf_tolerance = 1e-8),
              stats::setNames(initial[c("M", "A", "Sigma", "Psi")],
                              c("M_init", "A_init", "Sigma_init", "Psi_init")))
  pause <- function(event) if (identical(event$stage, "checkpoint") &&
                               event$iteration == 1L) stop("planned interruption")
  set.seed(111)
  expect_error(do.call(mvhsn_ecm, c(common, list(checkpoint_path = path,
    checkpoint_identity = identity, progress_callback = pause))), "planned interruption")
  expect_true(file.exists(path))
  expect_error(do.call(mvhsn_ecm, c(common, list(checkpoint_path = path,
    checkpoint_identity = list(task = "other"), resume = TRUE))), "incompatible")
  set.seed(999)
  resumed <- do.call(mvhsn_ecm, c(common, list(checkpoint_path = path,
    checkpoint_identity = identity, resume = TRUE)))
  set.seed(111)
  continuous <- do.call(mvhsn_ecm, common)
  for (name in c("M", "A", "Sigma", "Psi", "loglik", "iterations"))
    expect_equal(resumed[[name]], continuous[[name]], tolerance = 1e-10, info = name)
  expect_equal(resumed$history$loglik, continuous$history$loglik, tolerance = 1e-10)
  corrupt <- tempfile("mvhsn-corrupt-")
  writeBin(charToRaw("corrupt"), corrupt)
  expect_error(do.call(mvhsn_ecm, c(common, list(checkpoint_path = corrupt,
    checkpoint_identity = identity, resume = TRUE))), "corrupt", ignore.case = TRUE)
})

test_that("MVHSN Monte Carlo is reproducible across worker counts", {
  skip_on_os("windows")
  truth <- list(M = matrix(.5, 1), A = matrix(.4, 1),
                Sigma = matrix(.7, 1), Psi = matrix(1, 1))
  args <- list(model = "MVHSN", sample_sizes = 8L, replications = 3L,
               truth = truth, max_iter = 2L, seed = 923L)
  serial <- do.call(mv_monte_carlo, c(args, list(workers = 1L)))
  parallel <- do.call(mv_monte_carlo, c(args, list(workers = 2L)))
  expect_true(all(is.na(serial$results$error)))
  expect_equal(serial$results, parallel$results, tolerance = 1e-10)
  expect_equal(serial$summary, parallel$summary, tolerance = 1e-10)
})
