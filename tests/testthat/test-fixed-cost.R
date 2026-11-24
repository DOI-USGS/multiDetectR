test_that("fixed = 0 reproduces allocate() exactly", {
  theta <- c(0.3, 0.5, 0.6)
  cost <- c(100, 40, 4)
  a <- allocate(theta, cost, goal = "detection", budget = 5000)
  b <- allocate_fixed_cost(theta, cost, fixed = 0, goal = "detection",
                           budget = 5000)
  expect_equal(b$n, a$n)
  expect_equal(b$C, a$C)
  expect_equal(b$P1, a$P1)
  expect_equal(b$kappa1, a$kappa1)
  expect_equal(b$fixed_total, 0)
})

test_that("a scalar fixed cost applies to the outermost level only", {
  theta <- c(0.3, 0.5, 0.6)
  cost <- c(100, 40, 4)
  ## Scalar 500 == vector c(500, 0, 0).
  s <- allocate_fixed_cost(theta, cost, fixed = 500, goal = "detection",
                           budget = 5000)
  v <- allocate_fixed_cost(theta, cost, fixed = c(500, 0, 0),
                           goal = "detection", budget = 5000)
  expect_equal(s$n, v$n)
  expect_equal(s$C, v$C)
})

test_that("outermost fixed cost: inner design unchanged, budget reduced", {
  theta <- c(0.3, 0.5, 0.6)
  cost <- c(100, 40, 4)
  a <- allocate(theta, cost, goal = "detection", budget = 5000)
  b <- allocate_fixed_cost(theta, cost, fixed = 500, goal = "detection",
                           budget = 5000)
  as_if_4500 <- allocate(theta, cost, goal = "detection", budget = 4500)
  expect_equal(b$n[-1], a$n[-1])          # inner design unchanged
  expect_equal(b$n[1], as_if_4500$n[1])   # n_1 from the reduced budget
  expect_equal(b$budget_effective, 4500)
})

test_that("total_cost_fixed matches the per-level fixed-cost formula", {
  cost <- c(100, 40, 4)
  fixed <- c(500, 50, 5)
  n <- c(10, 3, 2)
  ## C = sum_i (fixed_i + cost_i * n_i) * prod_{j < i} n_j
  parents <- c(1, 10, 30)
  expect_equal(total_cost_fixed(cost, fixed, n),
               sum((fixed + cost * n) * parents))
})

test_that("unit_cost_full_fixed adds the inner fixed cost once per parent", {
  cost <- c(100, 40, 4)
  fixed <- c(500, 50, 5)
  n <- c(10, 3, 2)
  C <- unit_cost_full_fixed(cost, fixed, n)
  ## C_3 = cost_3; C_2 = cost_2 + fixed_3 + n_3 C_3; C_1 = cost_1 + fixed_2 + n_2 C_2.
  C3 <- 4
  C2 <- 40 + 5 + 2 * C3
  C1 <- 100 + 50 + 3 * C2
  expect_equal(C, c(C1, C2, C3))
  ## With zero inner fixed costs it matches unit_cost_full().
  expect_equal(unit_cost_full_fixed(cost, c(500, 0, 0), n),
               unit_cost_full(cost, n))
})

test_that("per-level fixed costs: design stays within budget and detects", {
  theta <- c(0.3, 0.5, 0.6)
  cost <- c(100, 40, 4)
  fixed <- c(500, 50, 5)
  des <- allocate_fixed_cost(theta, cost, fixed = fixed, goal = "detection",
                             budget = 5000)
  expect_s3_class(des, "multidetect_design")
  expect_lte(des$C, 5000 + 1e-6)
  expect_true(is.finite(des$P1) && des$P1 > 0 && des$P1 < 1)
  ## The reported total equals the per-level fixed-cost formula at the design.
  expect_equal(des$C, total_cost_fixed(cost, fixed, des$n), tolerance = 1e-6)
})

test_that("a per-sample fixed cost is amortized by taking more samples per site", {
  theta <- c(0.3, 0.5, 0.6)
  cost <- c(100, 40, 4)
  ## A one-time per-sample setup cost is paid once per site regardless of how
  ## many samples the site holds, so a costly setup is amortized by taking MORE
  ## samples per site (and, with the budget fixed, fewer sites). This is the
  ## economically correct response and the reason inner fixed costs reshape the
  ## design rather than just trimming the budget.
  cheap <- allocate_fixed_cost(theta, cost, fixed = c(500, 0, 0),
                               goal = "detection", budget = 20000,
                               integer = FALSE)
  pricey <- allocate_fixed_cost(theta, cost, fixed = c(500, 2000, 0),
                                goal = "detection", budget = 20000,
                                integer = FALSE)
  expect_gt(pricey$n[2], cheap$n[2])      # more samples per site to amortize
  expect_lt(pricey$n[1], cheap$n[1])      # fewer sites under the fixed budget
})

test_that("count goal is rejected with inner fixed costs", {
  expect_error(
    allocate_fixed_cost(c(0.3, 0.5, 0.6), c(100, 40, 4),
                        fixed = c(500, 50, 5), goal = "count", budget = 5000),
    "count goal is not supported")
})

test_that("a budget below the outermost fixed cost returns n_1 = 0", {
  theta <- c(0.3, 0.5, 0.6)
  cost <- c(100, 40, 4)
  expect_warning(
    des <- allocate_fixed_cost(theta, cost, fixed = c(500, 50, 5),
                               goal = "detection", budget = 400),
    "does not cover")
  expect_equal(des$n[1], 0)
  expect_equal(des$P1, 0)
})

test_that("input guards fire", {
  theta <- c(0.3, 0.5)
  cost <- c(100, 4)
  expect_error(allocate_fixed_cost(theta, cost, fixed = -1, budget = 1000),
               "non-negative")
  expect_error(allocate_fixed_cost(theta, cost, fixed = c(1, 2, 3),
                                   budget = 1000),
               "length 1")
  expect_error(allocate_fixed_cost(theta, cost, goal = "detection"),
               "exactly one")
})
