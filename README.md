# MVCens

**Simulate, fit, and compare statistical models for matrix-valued data in R.**

MVCens preserves the row-and-column structure of observations, such as
variables measured at several times or locations. It provides normal,
asymmetric, and heavy-tailed models, including models for censored and
missing entries.

Three functions cover the main workflow:

| Function | Purpose |
|:---------|:--------|
| `mv_random()` | Generate a sample from a selected model. |
| `mv_fit()` | Estimate parameters using an EM-type algorithm. |
| `mv_monte_carlo()` | Repeat generation and fitting to assess estimation performance. |

This is a development package. Check the installed version with
`packageVersion("MVCens")`.

## Installation

Extract `MVCens-main.zip` first. In R, set `package_dir` to the extracted
folder containing `DESCRIPTION`, then install the local source and its
required dependencies:

```r
package_dir <- "MVCens-main" # Relative to your current working directory.
# Use "." instead if R is already running inside that folder.

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}
remotes::install_local(
  package_dir, dependencies = NA, upgrade = "never",
  repos = "https://cloud.r-project.org"
)
library(MVCens)
```

Internet access is needed to obtain missing dependencies. Source dependencies
with compiled code may require a compiler toolchain. The dependency list is
in [DESCRIPTION](DESCRIPTION). If all required dependencies are already
installed, the package can also be installed with
`install.packages(package_dir, repos = NULL, type = "source")`.

## Data layout and notation

A sample is a numeric array of dimensions **`p × q × n`**: `p` rows,
`q` columns, and `n` observations. `X[, , i]` is the *i*th matrix observation.
Keep the third dimension even for a single observation.

| Parameter | Meaning | Dimensions |
|:----------|:--------|:-----------|
| `M` | Location | `p × q` |
| `A` | Skewness or latent effect, where applicable | `p × q` |
| `Sigma` | Gaussian row covariance or mixture scale | `p × p` |
| `Psi` | Gaussian column covariance or mixture scale | `q × q` |

`Sigma` and `Psi` must be symmetric and positive definite. In asymmetric or
mixture models, `M` need not be the marginal mean, and the scale components
need not give the full marginal covariance.

## Generate and fit a sample

```r
set.seed(123)
M <- matrix(0, 2, 2)
Sigma <- diag(2)
Psi <- diag(2)

X <- mv_random("MVN", n = 40, M = M, Sigma = Sigma, Psi = Psi)
dim(X) # 2 2 40

fit <- mv_fit("MVN", X = X, precision = 1e-6, max_iter = 500)
fit$M
fit[c("loglik", "BIC", "iterations", "converged")]
```

Choose a model through the same `model` argument. For example, generate
Hadamard skew-normal observations by adding an effect matrix:

```r
A <- matrix(.2, 2, 2)
X_h <- mv_random("MVHSN", n = 40, M = M, A = A, Sigma = Sigma, Psi = Psi)
# Fit with mv_fit("MVHSN", X = X_h).
```

Generation usually returns an array directly. Exceptions are censored-data
models, `MVNIG`, and requests for latent output; see `?mv_random`.

## Available models

| Model | Distribution | Generate | Fit / Monte Carlo | Censored or missing entries |
|:------|:-------------|:--------:|:-----------------:|:---------------------------|
| `MVN` | Normal | Yes | Yes | No |
| `MVNC` | Censored normal | Yes | Yes | Yes |
| `MVSN` | Skew-normal | Yes | Yes | No |
| `MVSNC` | Censored skew-normal | Yes | Yes | Yes |
| `MVST` | Skew-t | Yes | Yes | No |
| `MVRSN` | Row skew-normal | Yes | Yes | No |
| `MVHSN` | Hadamard skew-normal | Yes | Yes | No |
| `MVREN` | Row exponential-normal | Yes | Yes | No |
| `MVNIG` | Normal-inverse Gaussian | Yes | No | Generation only |
| `MVVG` | Variance-gamma | Yes | No | No |

`MVREN` uses complete observations only. Its generation and fitting interfaces
fix exponential rates to one. `MVST` generation requires `nu`; fitting
requires degrees of freedom greater than two. Model-specific arguments and
numerical controls are documented in the function help pages.

## Censored and missing observations

Use `MVNC` or `MVSNC` for fitting incomplete data. Their generators return
three arrays of matching dimensions: `X.cens`, `cc`, and `LS`.

```r
sim <- mv_random(
  "MVNC", n = 40, M = M, Sigma = Sigma, Psi = Psi,
  cens = .15, Ind = 3
)
fit_c <- mv_fit(
  "MVNC", X = sim$X.cens, cc = sim$cc, LS = sim$LS,
  precision = 1e-6, max_iter = 500
)
fit_c$converged
```

`Ind = 1` generates intervals, `2` missing entries, and `3` both. For your
own data, encode each entry as follows:

| Entry | `X` | `cc` | `LS` |
|:------|:----|:----:|:-----|
| Observed | Measured value | `0` | Unused; supply a nonmissing placeholder |
| Interval-censored | Lower limit | `1` | Upper limit |
| Missing | `-Inf` | `1` | `Inf` |

Use an infinite endpoint for one-sided censoring. Do not represent missing
entries with `NA`. Passing censoring arrays to a complete-data model does
not enable censored fitting. See `?mv_fit` for the full input contract.

## Run a Monte Carlo study

```r
truth <- list(M = M, Sigma = Sigma, Psi = Psi)
study <- mv_monte_carlo(
  "MVN", sample_sizes = c(20, 40), replications = 3,
  truth = truth, workers = 1, max_iter = 100, seed = 123
)
study$summary
study$results[c("n", "replication", "converged", "error")]
```

This small study illustrates the interface. Choose replication counts and
iteration limits appropriate to your analysis. The returned list contains
per-replication `results`, a grouped `summary`, and `truth`. Inspect failures
and convergence alongside parameter errors: summary medians can include
estimates from nonconverged fits.

A fixed seed and task ordering give reproducible random streams across
worker counts. `workers` controls parallel replications on the local machine;
`1` runs sequentially. See `?mv_monte_carlo` for error definitions and summaries.

## Interpret a fit

Check `converged`, iteration counts, and likelihood diagnostics before using
estimates. Reaching `max_iter` does not establish convergence, and meeting a
stopping rule does not establish a global maximum or validate assumptions.

Returned diagnostics vary by model. For MVHSN, also inspect `stationary`,
`termination_reason`, and `final_e_step_resolved`. The model uses numerical
truncated moments and normal probabilities, whose cost grows with matrix
size. Detailed field descriptions are in `?mv_fit`.

## Data and further documentation

| Data preparation function | Source and observation shape |
|:--------------------------|:-----------------------------|
| `prepare_climate_data()` | Bundled NASA POWER snapshot; 612 daily `4 × 4` matrices. |
| `prepare_beijing_mvren()` | Downloads UCI Beijing air-quality data; `3 × 4` matrices per station-day. |

These functions save processed files to `output_dir`. See their help pages
for transformations, standardization, file overwriting, and data provenance.
Time-ordered observations may be dependent; assess that before assuming
independent matrices. When using the climate data, acknowledge NASA POWER
following its [referencing guide](https://power.larc.nasa.gov/docs/referencing/).

The package also exposes density, log-likelihood, theoretical-moment, and
reference-parameter functions. Start with the help index:

```r
help(package = "MVCens")
?mv_random
?mv_fit
?mv_monte_carlo
```

The [PDF manual](MVCens_Manual.pdf) contains the public function reference.
Its roxygen2 sources are in [R/](R/); generated help pages are in [man/](man/).

## License

MIT. See [LICENSE](LICENSE).
