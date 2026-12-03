zt_loglik <- function(p, k, n) {
  sum(k * log(p) + (n - k) * log(1 - p) - log(1 - (1 - p)^n))
}

test_that("the estimate maximizes the zero-truncated likelihood", {
  k <- c(3, 2, 4, 1, 3, 2); n <- rep(6, 6)
  est <- estimate_p_truncated(k, n)
  brute <- stats::optimize(zt_loglik, c(1e-6, 1 - 1e-6), k = k, n = n,
                           maximum = TRUE, tol = 1e-12)$maximum
  expect_equal(est$estimate, brute, tolerance = 1e-6)
  expect_equal(est$naive, sum(k) / sum(n))
  expect_lt(est$estimate, est$naive)        # truncation corrects upward bias
  expect_identical(est$boundary, "none")
  expect_length(est$warnings, 0)
  expect_s3_class(est, "multidetect_ptrunc")
})

test_that("the profile interval meets the likelihood-ratio cutoff", {
  k <- c(3, 2, 4, 1, 3, 2); n <- rep(6, 6)
  est <- estimate_p_truncated(k, n)
  cut <- stats::qchisq(0.95, 1) / 2
  ll <- zt_loglik(est$estimate, k, n)
  expect_equal(ll - zt_loglik(est$lower, k, n), cut, tolerance = 1e-6)
  expect_equal(ll - zt_loglik(est$upper, k, n), cut, tolerance = 1e-6)
  expect_lt(est$lower, est$estimate)
  expect_gt(est$upper, est$estimate)
  narrow <- estimate_p_truncated(k, n, level = 0.5)
  expect_gt(narrow$lower, est$lower)
  expect_lt(narrow$upper, est$upper)
})

test_that("the estimate approaches the naive one as replicates grow", {
  few <- estimate_p_truncated(rep(2, 10), rep(4, 10))
  many <- estimate_p_truncated(rep(20, 10), rep(40, 10))
  expect_lt(abs(many$estimate - many$naive), abs(few$estimate - few$naive))
  expect_equal(many$estimate, 0.5, tolerance = 1e-4)
})

test_that("trials may differ among parents", {
  k <- c(1, 2, 3, 2, 5); n <- c(3, 6, 6, 4, 10)
  est <- estimate_p_truncated(k, n)
  brute <- stats::optimize(zt_loglik, c(1e-6, 1 - 1e-6), k = k, n = n,
                           maximum = TRUE, tol = 1e-12)$maximum
  expect_equal(est$estimate, brute, tolerance = 1e-6)
})

test_that("known-present parents enter as ordinary binomial terms", {
  k <- c(3, 2, 4, 1, 3, 2); n <- rep(6, 6)
  est <- estimate_p_truncated(k, n, known_successes = c(0, 2),
                              known_trials = c(6, 6))
  f <- function(p) zt_loglik(p, k, n) + sum(c(0, 2) * log(p) +
                                              c(6, 4) * log(1 - p))
  brute <- stats::optimize(f, c(1e-6, 1 - 1e-6), maximum = TRUE,
                           tol = 1e-12)$maximum
  expect_equal(est$estimate, brute, tolerance = 1e-6)
  expect_equal(est$n_known, 2L)
  expect_lt(est$estimate, estimate_p_truncated(k, n)$estimate)
})

test_that("one success in every parent cannot be estimated", {
  est <- estimate_p_truncated(rep(1, 6), rep(6, 6))
  expect_identical(est$boundary, "lower")
  expect_identical(est$estimate, 0)
  expect_identical(est$lower, 0)
  expect_true(any(grepl("exactly one success", est$warnings)))
  ## a known-present parent with a success lifts it off the boundary
  ok <- estimate_p_truncated(rep(1, 6), rep(6, 6), known_successes = 2,
                             known_trials = 6)
  expect_identical(ok$boundary, "none")
})

test_that("every replicate positive gives the upper limit", {
  est <- estimate_p_truncated(rep(6, 6), rep(6, 6))
  expect_identical(est$boundary, "upper")
  expect_identical(est$estimate, 1)
  expect_identical(est$upper, 1)
  expect_true(any(grepl("Every replicate detected", est$warnings)))
})

test_that("few positive parents give a warning", {
  est <- estimate_p_truncated(c(2, 3), c(6, 6))
  expect_true(any(grepl("Only 2 positive parents", est$warnings)))
  expect_length(estimate_p_truncated(c(2, 3), c(6, 6),
                                     min_parents = 2)$warnings, 0)
})

test_that("bad input is rejected", {
  expect_error(estimate_p_truncated(numeric(0), numeric(0)), "at least one")
  expect_error(estimate_p_truncated(c(0, 2), c(6, 6)), "at least one success")
  expect_error(estimate_p_truncated(7, 6), "more than trials")
  expect_error(estimate_p_truncated(1.5, 6), "whole numbers")
  expect_error(estimate_p_truncated(c(1, 2), 6), "same length")
  expect_error(estimate_p_truncated(1, 0), "at least 1")
  expect_error(estimate_p_truncated("a", 6), "numeric")
  expect_error(estimate_p_truncated(2, 6, known_successes = 1), "both")
  expect_error(estimate_p_truncated(2, 6, known_successes = -1,
                                    known_trials = 6), "negative")
  expect_error(estimate_p_truncated(2, 6, level = 1), "between 0 and 1")
})

test_that("printing works", {
  expect_output(print(estimate_p_truncated(c(3, 2, 4, 1, 3), rep(6, 5))),
                "zero-truncated")
})
