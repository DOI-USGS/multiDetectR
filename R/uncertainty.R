## Carry uncertainty in the detection chances (theta) into a design.
##
## Option A, allocate_scenarios(): three scenarios (mean, lower, upper), each
## with its own optimal design.
## Option B, allocate_uncertain(): simulate theta from the Beta posteriors
## returned by estimate_theta() and solve a design for every draw.

## Keep draws and bounds strictly inside (0, 1), as allocate() requires.
clip_theta <- function(x) pmin(pmax(x, 1e-6), 1 - 1e-6)

## Check that `est` looks like the output of estimate_theta().
check_theta_estimate <- function(est, cost, need = c("mean", "lower", "upper")) {
  if (!is.data.frame(est) || !all(need %in% names(est))) {
    stop("`est` must be the result of estimate_theta().", call. = FALSE)
  }
  if (!is.numeric(cost) || length(cost) != nrow(est)) {
    stop("`cost` must be numeric with one value per level of `est`.",
         call. = FALSE)
  }
  invisible(TRUE)
}

## Solve one design, with a plain message when the budget buys no unit.
solve_design <- function(theta, cost, goal, budget, P_target, integer) {
  tryCatch(
    suppressWarnings(allocate(theta, cost, goal = goal, budget = budget,
                              P_target = P_target, integer = integer)),
    error = function(e) {
      if (grepl("(counts) must be positive", conditionMessage(e),
                fixed = TRUE)) {
        stop("The budget is too small to buy even one outermost unit. ",
             "Raise the budget or lower the cost at level 1.", call. = FALSE)
      }
      stop(e)
    })
}

## Detection probability of design `n` under detection chances `theta`.
## A design with no outermost units detects nothing.
detection_of <- function(theta, n) {
  if (n[1] < 1) return(0)
  detection_recursion(theta, n)$P1
}

#' Designs for the mean, lower, and upper detection chances
#'
#' Solves the allocation problem three times, once with the posterior mean of
#' each detection chance, once with the lower bound of its credible interval,
#' and once with the upper bound. Each scenario gets its own optimal design.
#' The function also reports how well the design built from the means performs
#' if the true detection chances are the lower or the upper values.
#'
#' @param est The result of [estimate_theta()], a data frame with the columns
#'   `mean`, `lower`, and `upper` (one row per level).
#' @param cost Numeric vector of per-level marginal unit costs, one per row of
#'   `est`.
#' @inheritParams allocate
#'
#' @return An object of class `multidetect_scenarios`, a list with
#'   `table` (one row per scenario, with the per-level counts `n1`, `n2`, and so
#'   on, the detection probability `P1`, the total cost `C`, and `P1_mean_design`,
#'   the detection probability of the mean design under that scenario's
#'   detection chances), `theta` (a matrix of the detection chances used), and
#'   `designs` (the three `multidetect_design` objects).
#'
#' @details This is a sensitivity check and not an interval.
#' Setting every level to its lower (or upper) bound at the same time is more
#' extreme than the 95% credible interval of any result built from those
#' levels, so the lower and upper scenarios bracket the plausible range
#' loosely.
#' Use [allocate_uncertain()] to carry the uncertainty through by simulation.
#'
#' @examples
#' est <- estimate_theta(successes = c(3, 6, 3), trials = c(10, 15, 6))
#' allocate_scenarios(est, cost = c(200, 20, 2), budget = 5000)
#' @seealso [allocate_uncertain()], [estimate_theta()]
#' @export
allocate_scenarios <- function(est, cost, goal = c("detection", "count"),
                               budget = NULL, P_target = NULL,
                               integer = TRUE) {
  goal <- match.arg(goal)
  check_theta_estimate(est, cost)
  theta <- rbind(mean = est$mean, lower = est$lower, upper = est$upper)
  theta <- clip_theta(theta)
  colnames(theta) <- paste0("level", seq_len(nrow(est)))
  designs <- lapply(rownames(theta), function(s) {
    solve_design(theta[s, ], cost, goal, budget, P_target, integer)
  })
  names(designs) <- rownames(theta)
  ref <- designs[["mean"]]
  n_mat <- do.call(rbind, lapply(designs, function(x) x$n))
  colnames(n_mat) <- paste0("n", seq_along(cost))
  tab <- data.frame(
    scenario = rownames(theta),
    n_mat,
    P1 = vapply(designs, function(x) x$P1, numeric(1)),
    C = vapply(designs, function(x) x$C, numeric(1)),
    P1_mean_design = vapply(rownames(theta), function(s) {
      detection_of(theta[s, ], ref$n)
    }, numeric(1)),
    row.names = NULL
  )
  structure(list(table = tab, theta = theta, designs = designs,
                 goal = goal),
            class = "multidetect_scenarios")
}

#' @export
print.multidetect_scenarios <- function(x, digits = 3, ...) {
  cat("<multidetect_scenarios> mean, lower, and upper detection chances\n")
  th <- as.data.frame(round(x$theta, digits))
  print(th)
  cat("\nEach scenario's own optimal design:\n")
  print(x$table, digits = digits, row.names = FALSE)
  cat("\nP1_mean_design is the detection probability of the mean design",
      "under each scenario.\n")
  invisible(x)
}

#' Carry detection-chance uncertainty through by simulation
#'
#' Draws detection chances from the Beta posteriors returned by
#' [estimate_theta()], solves the allocation problem for every draw, and
#' summarizes the spread of the best design, its detection probability, and its
#' cost.
#' It also evaluates the design built from the posterior means under every
#' draw, which shows how much detection that design can lose when the detection
#' chances are uncertain.
#'
#' @inheritParams allocate_scenarios
#' @param n_draws Number of posterior draws.
#' @param level Width of the reported interval, 0.95 by default.
#' @param seed Optional random seed. The previous random state is restored on
#'   exit.
#'
#' @return An object of class `multidetect_uncertainty`, a list with
#'   `summary` (the mean and interval of each quantity), `theta` (the matrix of
#'   draws), `n` (the best design for each draw), `P1_own` (detection of each
#'   draw's own best design), `P1_mean_design` (detection of the mean design
#'   under each draw), `C` (the cost of each draw's design), `reference` (the
#'   mean design), `level`, `n_draws`, and `n_failed` (draws with no solution).
#'
#' @details Levels are drawn independently, which is how [estimate_theta()]
#' treats them.
#' A draw that cannot be solved, for example when the budget buys no outermost
#' unit, is dropped and counted in `n_failed`.
#' Run time grows with `n_draws` and the number of levels, and a thousand draws
#' take a few seconds.
#'
#' @examples
#' est <- estimate_theta(successes = c(3, 6, 3), trials = c(10, 15, 6))
#' u <- allocate_uncertain(est, cost = c(200, 20, 2), budget = 5000,
#'                         n_draws = 200, seed = 1)
#' u
#' @seealso [allocate_scenarios()], [estimate_theta()]
#' @export
allocate_uncertain <- function(est, cost, goal = c("detection", "count"),
                               budget = NULL, P_target = NULL,
                               integer = TRUE, n_draws = 1000,
                               level = 0.95, seed = NULL) {
  goal <- match.arg(goal)
  check_theta_estimate(est, cost, need = c("mean", "alpha", "beta"))
  if (!is.numeric(n_draws) || length(n_draws) != 1L || n_draws < 2) {
    stop("`n_draws` must be a single number of at least 2.", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("`level` must be a single number between 0 and 1.", call. = FALSE)
  }
  n_draws <- as.integer(n_draws)
  d <- nrow(est)
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit({
      if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    }, add = TRUE)
    set.seed(seed)
  }
  theta <- vapply(seq_len(d), function(i) {
    clip_theta(stats::rbeta(n_draws, est$alpha[i], est$beta[i]))
  }, numeric(n_draws))
  theta <- matrix(theta, nrow = n_draws, ncol = d)
  colnames(theta) <- paste0("level", seq_len(d))

  ref <- solve_design(clip_theta(est$mean), cost, goal, budget, P_target,
                      integer)
  n <- matrix(NA_real_, n_draws, d, dimnames = list(NULL, paste0("n", seq_len(d))))
  P1_own <- C <- P1_ref <- rep(NA_real_, n_draws)
  for (k in seq_len(n_draws)) {
    des <- tryCatch(
      solve_design(theta[k, ], cost, goal, budget, P_target, integer),
      error = function(e) NULL)
    if (is.null(des) || des$n[1] < 1) next
    n[k, ] <- des$n
    P1_own[k] <- des$P1
    C[k] <- des$C
    P1_ref[k] <- detection_of(theta[k, ], ref$n)
  }
  ok <- !is.na(P1_own)
  if (!any(ok)) {
    stop("No draw could be solved. Check the budget and the costs.",
         call. = FALSE)
  }
  tail <- (1 - level) / 2
  one <- function(v) {
    v <- v[!is.na(v)]
    c(mean = mean(v), lower = unname(stats::quantile(v, tail)),
      upper = unname(stats::quantile(v, 1 - tail)))
  }
  quantities <- cbind(n, P1_own = P1_own, P1_mean_design = P1_ref, C = C)
  smry <- data.frame(quantity = colnames(quantities),
                     t(apply(quantities, 2, one)), row.names = NULL)
  structure(
    list(summary = smry, theta = theta, n = n, P1_own = P1_own,
         P1_mean_design = P1_ref, C = C, reference = ref, level = level,
         n_draws = n_draws, n_failed = sum(!ok), goal = goal),
    class = "multidetect_uncertainty"
  )
}

#' @export
print.multidetect_uncertainty <- function(x, digits = 3, ...) {
  cat(sprintf("<multidetect_uncertainty> %d draws (%d unsolved), %g%% intervals\n",
              x$n_draws, x$n_failed, 100 * x$level))
  cat("Mean design (from the posterior means):",
      paste(format(x$reference$n, digits = 4), collapse = ", "), "\n\n")
  print(x$summary, digits = digits, row.names = FALSE)
  cat("\nn1, n2, ...: the best count at each level, drawn by draw.\n",
      "P1_own: detection of each draw's own best design.\n",
      "P1_mean_design: detection of the mean design under each draw.\n",
      sep = "")
  invisible(x)
}

#' Plot the spread of a simulated design
#'
#' Left: histograms of the detection probability of the mean design and of each
#' draw's own best design.
#' Right: box plots of the best count at each level.
#'
#' @param x A `multidetect_uncertainty` object.
#' @param ... Passed to [graphics::hist()].
#' @return The object, invisibly.
#' @examples
#' est <- estimate_theta(successes = c(3, 6, 3), trials = c(10, 15, 6))
#' u <- allocate_uncertain(est, cost = c(200, 20, 2), budget = 5000,
#'                         n_draws = 200, seed = 1)
#' plot(u)
#' @export
plot.multidetect_uncertainty <- function(x, ...) {
  op <- graphics::par(mfrow = c(1, 2))
  on.exit(graphics::par(op), add = TRUE)
  a <- x$P1_mean_design[!is.na(x$P1_mean_design)]
  b <- x$P1_own[!is.na(x$P1_own)]
  brk <- seq(0, 1, length.out = 41)
  graphics::hist(a, breaks = brk, col = grDevices::adjustcolor("firebrick", 0.5),
                 border = NA, main = "Detection probability",
                 xlab = "Detection probability (P1)", ...)
  graphics::hist(b, breaks = brk, col = grDevices::adjustcolor("steelblue", 0.5),
                 border = NA, add = TRUE)
  graphics::legend("topleft", bty = "n", fill = c(
    grDevices::adjustcolor("firebrick", 0.5),
    grDevices::adjustcolor("steelblue", 0.5)),
    legend = c("Mean design", "Each draw's own design"))
  graphics::boxplot(x$n[!is.na(x$P1_own), , drop = FALSE],
                    names = seq_len(ncol(x$n)), xlab = "Level",
                    ylab = "Best count", main = "Best design by level")
  invisible(x)
}
