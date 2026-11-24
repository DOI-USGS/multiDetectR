est <- estimate_theta(successes = c(3, 6, 3), trials = c(10, 15, 6))
cost <- c(200, 20, 2)

test_that("allocate_scenarios gives one design per scenario", {
  sc <- allocate_scenarios(est, cost, budget = 5000)
  expect_s3_class(sc, "multidetect_scenarios")
  expect_equal(sc$table$scenario, c("mean", "lower", "upper"))
  expect_equal(nrow(sc$theta), 3L)
  expect_equal(unname(sc$theta["mean", ]), est$mean)
  expect_equal(unname(sc$theta["lower", ]), est$lower)
  expect_equal(unname(sc$theta["upper", ]), est$upper)
  ref <- allocate(est$mean, cost, budget = 5000)
  expect_equal(unname(unlist(sc$table[1, c("n1", "n2", "n3")])), ref$n)
  expect_equal(sc$table$P1[1], ref$P1)
})

test_that("the mean design equals its own scenario and is no better elsewhere", {
  sc <- allocate_scenarios(est, cost, budget = 5000)
  expect_equal(sc$table$P1_mean_design[1], sc$table$P1[1])
  ## Each scenario's own design is at least as good as the mean design there,
  ## up to integer rounding.
  expect_true(all(sc$table$P1 >= sc$table$P1_mean_design - 0.02))
  ## Higher detection chances give higher detection.
  expect_true(sc$table$P1[3] > sc$table$P1[2])
})

test_that("allocate_scenarios works with a required detection probability", {
  sc <- allocate_scenarios(est, cost, P_target = 0.9)
  expect_true(all(sc$table$P1 >= 0.9))
})

test_that("allocate_scenarios validates its input", {
  expect_error(allocate_scenarios(data.frame(x = 1), cost, budget = 5000),
               "estimate_theta")
  expect_error(allocate_scenarios(est, c(1, 2), budget = 5000), "cost")
})

test_that("allocate_scenarios handles a single level", {
  e1 <- estimate_theta(4, 10)
  sc <- allocate_scenarios(e1, 10, budget = 500)
  expect_equal(nrow(sc$table), 3L)
})

test_that("allocate_uncertain returns the expected structure", {
  u <- allocate_uncertain(est, cost, budget = 5000, n_draws = 100, seed = 1)
  expect_s3_class(u, "multidetect_uncertainty")
  expect_equal(dim(u$theta), c(100L, 3L))
  expect_equal(dim(u$n), c(100L, 3L))
  expect_true(all(u$theta > 0 & u$theta < 1))
  expect_equal(u$n_failed, 0L)
  expect_true(all(c("n1", "n2", "n3", "P1_own", "P1_mean_design", "C") %in%
                    u$summary$quantity))
  expect_true(all(u$summary$lower <= u$summary$mean + 1e-9 |
                    u$summary$quantity == "n1"))
  expect_true(all(u$summary$lower <= u$summary$upper))
  expect_true(all(u$C <= 5000 + 1e-8, na.rm = TRUE))
})

test_that("each draw's own design is about as good as the mean design", {
  u <- allocate_uncertain(est, cost, budget = 5000, n_draws = 100, seed = 2)
  expect_true(mean(u$P1_own >= u$P1_mean_design - 0.02) > 0.95)
})

test_that("the seed makes draws repeatable and restores the random state", {
  set.seed(99)
  before <- .Random.seed
  a <- allocate_uncertain(est, cost, budget = 5000, n_draws = 50, seed = 7)
  expect_identical(.Random.seed, before)
  b <- allocate_uncertain(est, cost, budget = 5000, n_draws = 50, seed = 7)
  expect_equal(a$theta, b$theta)
})

test_that("draws follow the Beta posteriors", {
  u <- allocate_uncertain(est, cost, budget = 5000, n_draws = 4000, seed = 3)
  expect_equal(unname(colMeans(u$theta)), est$mean, tolerance = 0.02)
})

test_that("allocate_uncertain works with P_target and the count goal", {
  u1 <- allocate_uncertain(est, cost, P_target = 0.9, n_draws = 50, seed = 1)
  expect_true(all(u1$P1_own >= 0.9 - 1e-8, na.rm = TRUE))
  u2 <- allocate_uncertain(est, cost, goal = "count", budget = 5000,
                           n_draws = 50, seed = 1)
  expect_s3_class(u2, "multidetect_uncertainty")
})

test_that("allocate_uncertain stops when no draw can be solved", {
  expect_error(
    suppressWarnings(allocate_uncertain(est, cost, budget = 10,
                                        n_draws = 20, seed = 1)),
    "too small|No draw")
})

test_that("allocate_uncertain validates arguments", {
  expect_error(allocate_uncertain(est, cost, budget = 5000, n_draws = 1))
  expect_error(allocate_uncertain(est, cost, budget = 5000, level = 1.5))
  expect_error(allocate_uncertain(list(), cost, budget = 5000), "estimate_theta")
})

test_that("print and plot methods run", {
  sc <- allocate_scenarios(est, cost, budget = 5000)
  expect_output(print(sc), "multidetect_scenarios")
  u <- allocate_uncertain(est, cost, budget = 5000, n_draws = 30, seed = 1)
  expect_output(print(u), "multidetect_uncertainty")
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plot(u))
})
