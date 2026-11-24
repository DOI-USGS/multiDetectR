test_that("posterior matches the Beta formulas and qbeta", {
  est <- estimate_theta(successes = c(3, 6, 18), trials = c(10, 15, 36))
  expect_s3_class(est, "multidetect_theta")
  expect_equal(est$alpha, c(4, 7, 19))
  expect_equal(est$beta, c(8, 10, 19))
  expect_equal(est$mean, est$alpha / (est$alpha + est$beta))
  expect_equal(est$median, stats::qbeta(0.5, est$alpha, est$beta))
  expect_equal(est$lower, stats::qbeta(0.025, est$alpha, est$beta))
  expect_equal(est$upper, stats::qbeta(0.975, est$alpha, est$beta))
  expect_equal(attr(est, "level"), 0.95)
})

test_that("the lake example gives the values quoted in the documentation", {
  est <- estimate_theta(c(3, 6, 18), c(10, 15, 36))
  expect_equal(round(est$mean, 3), c(0.333, 0.412, 0.500))
  expect_true(all(est$lower < est$mean & est$mean < est$upper))
})

test_that("the default prior is flat and a custom prior shifts the result", {
  flat <- estimate_theta(2, 10)
  expect_equal(flat$alpha, 3)
  expect_equal(flat$beta, 9)
  strong <- estimate_theta(2, 10, prior = c(10, 10))
  expect_equal(strong$alpha, 12)
  expect_equal(strong$beta, 18)
  expect_gt(strong$mean, flat$mean)
})

test_that("the credible level changes the interval width", {
  wide <- estimate_theta(5, 10, level = 0.99)
  narrow <- estimate_theta(5, 10, level = 0.5)
  expect_gt(wide$upper - wide$lower, narrow$upper - narrow$lower)
  expect_equal(attr(wide, "level"), 0.99)
})

test_that("more trials narrow the interval", {
  few <- estimate_theta(5, 10)
  many <- estimate_theta(50, 100)
  expect_lt(many$upper - many$lower, few$upper - few$lower)
})

test_that("zero and complete successes stay inside (0, 1)", {
  none <- estimate_theta(0, 10)
  all_ <- estimate_theta(10, 10)
  expect_gt(none$mean, 0)
  expect_lt(all_$mean, 1)
  ## With zero successes in ten trials the posterior is Beta(1, 11), whose
  ## 2.5% quantile is 1 - 0.975^(1 / 11), about 0.0023.
  expect_equal(none$lower, 1 - 0.975^(1 / 11))
  expect_lt(none$lower, 0.01)
  expect_equal(all_$upper, 0.975^(1 / 11))
  expect_gt(all_$upper, 0.99)
})

test_that("non-integer counts (expected counts from the literature) work", {
  est <- estimate_theta(4.5, 10)
  expect_equal(est$alpha, 5.5)
  expect_equal(est$beta, 6.5)
})

test_that("input guards fire", {
  expect_error(estimate_theta(1, 0), "greater than 0")
  expect_error(estimate_theta(-1, 10), "negative")
  expect_error(estimate_theta(11, 10), "exceed")
  expect_error(estimate_theta(c(1, 2), 10), "same length")
  expect_error(estimate_theta("a", 10), "numeric")
  expect_error(estimate_theta(NA_real_, 10), "finite")
  expect_error(estimate_theta(1, 10, prior = c(1, -1)), "positive")
  expect_error(estimate_theta(1, 10, prior = 1), "positive")
  expect_error(estimate_theta(1, 10, level = 1), "between 0 and 1")
})

test_that("print and plot run without error", {
  est <- estimate_theta(c(3, 6, 18), c(10, 15, 36))
  out <- utils::capture.output(print(est))
  expect_true(any(grepl("credible interval", out)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(est))
  expect_silent(plot(est, main = c("a", "b", "c"), xlab = "x", ylab = "y"))
  expect_silent(plot(estimate_theta(0, 5)))
})

test_that("plot restores the graphics parameters", {
  est <- estimate_theta(c(3, 6), c(10, 15))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  before <- graphics::par("mfrow")
  plot(est)
  expect_equal(graphics::par("mfrow"), before)
})
