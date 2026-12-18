test_that("MVHSN ECM agrees with the local reference implementation", {
  ref_root <- Sys.getenv("MVHSN_REFERENCE_ROOT", unset = "")
  skip_if(!nzchar(ref_root), "Set MVHSN_REFERENCE_ROOT to run reference comparisons")
  files <- file.path(ref_root, "R", c("mvhsn_data_generation.R", "mvhsn_theory.R", "mvhsn_ecm.R"))
  skip_if_not(all(file.exists(files)), "Reference source files unavailable")
  reference <- new.env(parent = globalenv())
  for (path in files) sys.source(path, envir = reference)
  cases <- list(c(p = 1, q = 1, n = 8, skew = .1),
                c(p = 1, q = 2, n = 12, skew = .5),
                c(p = 2, q = 2, n = 16, skew = -.3))
  for (i in seq_along(cases)) {
    case <- cases[[i]]
    M <- matrix(.5, case[['p']], case[['q']])
    A <- matrix(case[['skew']], case[['p']], case[['q']])
    Sigma <- diag(case[['p']]); Psi <- diag(case[['q']])
    set.seed(100 + i)
    X <- rmvhsn(case[['n']], M, A, Sigma, Psi, keep_latent = FALSE)$X
    set.seed(200 + i)
    expected <- reference$mvhsn_ecm(X, max_iter = 3L, probability_seed = 17L)
    set.seed(200 + i)
    actual <- mvhsn_ecm(X, max_iter = 3L, probability_seed = 17L)
    for (name in c('M', 'A', 'Sigma', 'Psi', 'loglik', 'converged', 'iterations'))
      expect_equal(actual[[name]], expected[[name]], tolerance = 1e-8,
                   info = paste('case', i, name))
  }
})
