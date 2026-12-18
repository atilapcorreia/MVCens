test_that("MVHSN integrates generation, theory, density and fitting", {
  M <- matrix(0, 2, 2); A <- matrix(.2, 2, 2)
  Sigma <- diag(2); Psi <- diag(2)
  set.seed(42)
  x <- mv_random("MVHSN", n = 8, M = M, A = A, Sigma = Sigma, Psi = Psi)
  expect_equal(dim(x), c(2, 2, 8))
  expect_equal(mvhsn_theoretical_moments(M, A, Sigma, Psi)$mean,
               M + sqrt(2 / pi) * A)
  expect_true(is.finite(dmvhsn(x[, , 1], M, A, Sigma, Psi, log = TRUE)))
  fit <- mv_fit("MVHSN", X = x, max_iter = 1)
  expect_equal(fit$iterations, 1)
})


test_that("public MVHSN likelihood agrees with the normal special case", {
  expect_true("loglik_mvhsn" %in% getNamespaceExports("MVCens"))
  x <- array(c(-.2, .3, 1), c(1, 1, 3))
  M <- matrix(.1, 1, 1)
  A <- matrix(0, 1, 1)
  Sigma <- matrix(2, 1, 1)
  Psi <- matrix(3, 1, 1)
  expected <- sum(dnorm(as.vector(x), mean = .1, sd = sqrt(6), log = TRUE))
  expect_equal(loglik_mvhsn(x, M, A, Sigma, Psi), expected, tolerance = 1e-10)
})


test_that("public MVHSN likelihood preserves numerical controls and diagnostics", {
  x <- array(seq(-.2, 1, length.out = 12), c(2, 2, 3))
  args <- list(X = x, M = matrix(0, 2, 2), A = matrix(.2, 2, 2),
               Sigma = diag(2), Psi = diag(2), probability_seed = 17L,
               cdf_tolerance = 1e-5, cdf_maxpts = 25000L)
  actual <- do.call(loglik_mvhsn, args)
  reference <- sum(do.call(dmvhsn, c(args, list(log = TRUE))))
  expect_identical(actual, reference)
  diagnostic_args <- c(args, list(diagnostics = TRUE))
  diagnostic <- do.call(loglik_mvhsn, diagnostic_args)
  reference_diagnostic <- do.call(dmvhsn, c(diagnostic_args, list(log = TRUE)))
  reference_diagnostic$loglik <- sum(reference_diagnostic$log_density)
  expect_identical(diagnostic, reference_diagnostic)
  expect_equal(diagnostic$loglik, sum(diagnostic$log_density))
  expect_length(diagnostic$log_density, 3L)
  args$X <- matrix(x[, , 1], 2, 2)
  expect_length(do.call(loglik_mvhsn, args), 1L)
  args$X[1, 1] <- NA_real_
  expect_error(do.call(loglik_mvhsn, args), "finite")
})
