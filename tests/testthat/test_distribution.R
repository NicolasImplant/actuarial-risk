library(testthat)

source("../../R/distribution.R")

# ── Shared fixtures ────────────────────────────────────────────────────────────

beta_data   <- rbeta(100, shape1 = 2, shape2 = 5)   # bounded [0,1], right-skewed
weibull_data <- rweibull(100, shape = 2, scale = 0.5) |> (\(x) x[x > 0 & x <= 1])()
wind_data   <- runif(40, 0.1, 0.9)

LIMITS <- c(lim_inf = 0.25, lim_int = 0.75, lim_sup = 1.0)

# ── DistributionFitter (abstract) ──────────────────────────────────────────────

test_that("abstract methods stop with a clear message", {
  base <- DistributionFitter$new()
  expect_error(base$fit(beta_data),  "Abstract")
  expect_error(base$cdf(0.5),        "Abstract")
})

# ── Concrete distributions: fit + cdf + category_probabilities ────────────────

run_standard_checks <- function(cls, data, label) {
  test_that(paste(label, "fits without error"), {
    expect_no_error(cls$new()$fit(data))
  })

  test_that(paste(label, "cdf is in [0, 1]"), {
    d   <- cls$new()$fit(data)
    cdf <- d$cdf(c(0.1, 0.5, 0.9))
    expect_true(all(cdf >= 0 & cdf <= 1))
  })

  test_that(paste(label, "cdf is monotone non-decreasing"), {
    d   <- cls$new()$fit(data)
    qs  <- seq(0.01, 0.99, by = 0.1)
    cdf <- vapply(qs, d$cdf, numeric(1L))
    expect_true(all(diff(cdf) >= -1e-10))
  })

  test_that(paste(label, "category_probabilities sums to ~1"), {
    d    <- cls$new()$fit(data)
    probs <- d$category_probabilities(LIMITS)
    expect_equal(sum(probs), 1, tolerance = 1e-6)
  })

  test_that(paste(label, "category_probabilities are non-negative"), {
    d    <- cls$new()$fit(data)
    probs <- d$category_probabilities(LIMITS)
    expect_true(all(probs >= 0))
  })

  test_that(paste(label, "exceedance + cumulative = 1"), {
    d <- cls$new()$fit(data)
    for (t in c(0.2, 0.5, 0.8)) {
      expect_equal(d$exceedance_probability(t) + d$cumulative_probability(t),
                   1, tolerance = 1e-10)
    }
  })
}

run_standard_checks(ExponentialDist,  beta_data, "ExponentialDist")
run_standard_checks(WeibullDist,      beta_data, "WeibullDist")
run_standard_checks(LogNormalDist,    beta_data, "LogNormalDist")
run_standard_checks(NormalDist,       beta_data, "NormalDist")
run_standard_checks(GammaDist,        beta_data, "GammaDist")
run_standard_checks(BetaDist,         beta_data, "BetaDist")
run_standard_checks(UniformDist,      beta_data, "UniformDist")
run_standard_checks(LogisticDist,     beta_data, "LogisticDist")
run_standard_checks(LogLogisticDist,  beta_data, "LogLogisticDist")

# ── StudentDist (special case) ────────────────────────────────────────────────

test_that("StudentDist fits from empirical moments", {
  d <- StudentDist$new()$fit(wind_data)
  expect_no_error(d$cdf(0.5))
})

test_that("StudentDist category_probabilities sum to ~1", {
  d     <- StudentDist$new()$fit(wind_data)
  probs <- d$category_probabilities(LIMITS)
  expect_equal(sum(probs), 1, tolerance = 1e-6)
})

test_that("StudentDist ks_statistic raises informative error", {
  d <- StudentDist$new()$fit(wind_data)
  expect_error(d$ks_statistic, "KS statistic is not available")
})

# ── Method chaining ────────────────────────────────────────────────────────────

test_that("fit() returns self for chaining", {
  d <- BetaDist$new()
  result <- d$fit(beta_data)
  expect_identical(result, d)
})

test_that("chained call works end-to-end", {
  probs <- BetaDist$new()$fit(beta_data)$category_probabilities(LIMITS)
  expect_length(probs, 4L)
})

# ── DistributionSelector ──────────────────────────────────────────────────────

test_that("DistributionSelector returns a fitted DistributionFitter", {
  selector <- DistributionSelector$new(LIMITS)
  best     <- selector$select(beta_data)
  expect_true(inherits(best, "DistributionFitter"))
  expect_false(is.null(best$fit_result))
})

test_that("DistributionSelector category_probabilities sum to ~1", {
  selector <- DistributionSelector$new(LIMITS)
  probs    <- selector$category_probabilities(beta_data)
  expect_equal(sum(probs), 1, tolerance = 1e-6)
})

test_that("DistributionSelector prefers BetaDist for beta-distributed data", {
  # Beta data on [0,1] should consistently win with BetaDist
  set.seed(42L)
  data     <- rbeta(200, 2, 5)
  selector <- DistributionSelector$new(LIMITS)
  best     <- selector$select(data)
  expect_true(inherits(best, "BetaDist"))
})

test_that("DistributionSelector errors on empty data", {
  selector <- DistributionSelector$new(LIMITS)
  expect_error(selector$select(numeric(0L)))
})
