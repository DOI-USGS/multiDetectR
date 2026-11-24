#' Total cost of a design with per-level fixed and per-unit costs
#'
#' Generalizes [total_cost()] (equation (3)) to a cost model in which each level
#' carries a one-time fixed cost in addition to a per-unit cost. Within one
#' parent unit, taking `n_i` level-`i` units costs `fixed_i + cost_i * n_i`, and
#' that charge is incurred once per parent, so it compounds outward like every
#' other cost:
#' `C = sum_i (fixed_i + cost_i * n_i) * prod_{j < i} n_j`.
#'
#' @param cost Numeric vector of per-level marginal unit costs, outermost to
#'   innermost.
#' @param fixed Numeric vector of per-level one-time fixed costs, same length as
#'   `cost`. A level with `fixed_i = 0` behaves exactly as in [total_cost()].
#' @param n Numeric vector of per-level counts, same length as `cost`.
#'
#' @return The scalar total cost.
#'
#' @examples
#' total_cost_fixed(cost = c(100, 40, 4), fixed = c(500, 50, 5),
#'                  n = c(10, 3, 2))
#' @export
total_cost_fixed <- function(cost, fixed, n) {
  check_levels(cost, n, prob = FALSE)
  if (length(fixed) != length(cost)) {
    stop("`fixed` must be the same length as `cost`.", call. = FALSE)
  }
  ## prod_{j < i} n_j: 1 for level 1, then cumulative products shifted by one.
  parents <- c(1, cumprod(n)[-length(n)])
  sum((fixed + cost * n) * parents)
}

#' Full cost of one unit including its contents, with per-level fixed costs
#'
#' Generalizes [unit_cost_full()] (equation (8)) to the per-level fixed-cost
#' model. The full cost of one level-`i` unit together with everything nested
#' inside it is
#' `C_i = cost_i + fixed_{i+1} + n_{i+1} * C_{i+1}`, with `C_d = cost_d`, where
#' `fixed_{i+1}` is the one-time charge the contents incur once per parent.
#'
#' @inheritParams total_cost_fixed
#'
#' @return A numeric vector `C_1, ..., C_d`; `C_1` is the full cost of one
#'   outermost unit and everything below it, excluding the level-1 fixed cost.
#'
#' @examples
#' unit_cost_full_fixed(cost = c(100, 40, 4), fixed = c(500, 50, 5),
#'                      n = c(10, 3, 2))
#' @export
unit_cost_full_fixed <- function(cost, fixed, n) {
  check_levels(cost, n, prob = FALSE)
  if (length(fixed) != length(cost)) {
    stop("`fixed` must be the same length as `cost`.", call. = FALSE)
  }
  d <- length(cost)
  C_full <- numeric(d)
  C_full[d] <- cost[d]
  if (d >= 2) {
    for (i in (d - 1):1) {
      C_full[i] <- cost[i] + fixed[i + 1] + n[i + 1] * C_full[i + 1]
    }
  }
  C_full
}

#' Allocate detection effort with per-level fixed plus per-unit costs
#'
#' A variant of [allocate()] for surveys in which each level carries a one-time
#' fixed cost in addition to a per-unit (marginal) cost. For example, a field
#' crew might cost a flat amount to mobilize plus a smaller amount per site, and
#' each site might carry a setup cost plus a per-sample cost, and so on at every
#' level. Within one parent unit, taking `n_i` level-`i` units costs
#' `fixed_i + cost_i * n_i`, and that charge is incurred once per parent.
#'
#' @param theta Numeric vector of per-level detectabilities in `(0, 1)`, ordered
#'   outermost (level 1) to innermost (level `d`), as in [allocate()].
#' @param cost Numeric vector of per-level **marginal** unit costs, the same
#'   length as `theta`. `cost[i]` is the cost of one additional level-`i` unit,
#'   excluding that level's one-time fixed charge.
#' @param fixed Non-negative per-level one-time fixed costs. Either a single
#'   number (applied to the outermost level only) or a vector the same length as
#'   `theta` (one per level). `fixed = 0` reproduces [allocate()] exactly.
#' @param goal `"detection"` or `"count"`, as in [allocate()].
#' @param budget Total budget `B`. Supply exactly one of `budget` or `P_target`.
#' @param P_target Required detection probability `P*` (Problem 2).
#' @param integer Logical; if `TRUE` (default) inner replicate counts and the
#'   number of outermost units are integers.
#'
#' @return An object of class `multidetect_design`, the same class [allocate()]
#'   returns, so its `print()`, `summary()`, and `plot()` methods all work. It
#'   carries the usual elements plus `fixed` (the per-level fixed-cost vector
#'   applied), `fixed_total` (the one-time fixed cost the returned design
#'   incurs), and `budget_effective` (the budget net of the level-1 fixed cost,
#'   for a budget problem). The reported total cost `C` includes all fixed
#'   charges.
#'
#' @details A fixed cost at an inner level is paid once per parent unit, so it
#'   enters the full cost of a unit (equation (8) generalized by
#'   [unit_cost_full_fixed()]) as a constant that does not scale with the
#'   inner count. This breaks the clean per-level separation the closed form of
#'   [allocate()] relies on, so the inner design is chosen by a short numerical
#'   optimization that maximizes the detection the budget buys,
#'   `P(B) = 1 - exp(-n_1 h_1)` with `n_1 = (B - fixed_1) / C_1`, exactly the
#'   budget-aware objective used for assemblages in [allocate_assemblage()].
#'   When every inner fixed cost is zero the objective reduces to minimizing the
#'   outermost price of a detection and the result matches [allocate()] with the
#'   level-1 fixed cost netted off the budget.
#'
#' @seealso [allocate()] for the constant per-unit-cost case;
#'   [total_cost_fixed()] and [unit_cost_full_fixed()] for the cost model.
#'
#' @examples
#' ## Per-level fixed costs: $500 crew mobilization, $50 per-site setup, $5
#' ## per-sample setup, plus per-unit costs $100 / $40 / $4.
#' allocate_fixed_cost(theta = c(0.3, 0.5, 0.6), cost = c(100, 40, 4),
#'                     fixed = c(500, 50, 5), goal = "detection",
#'                     budget = 5000)
#' @export
allocate_fixed_cost <- function(theta, cost, fixed = 0,
                                goal = c("detection", "count"),
                                budget = NULL, P_target = NULL,
                                integer = TRUE) {
  goal <- match.arg(goal)
  check_levels(theta, cost, prob = TRUE)
  d <- length(theta)

  ## Accept a scalar (outermost-only) or a full per-level vector of fixed costs.
  if (!is.numeric(fixed) || any(!is.finite(fixed)) || any(fixed < 0)) {
    stop("`fixed` must be non-negative and finite.", call. = FALSE)
  }
  if (length(fixed) == 1L) {
    fixed <- c(fixed, rep(0, d - 1))
  } else if (length(fixed) != d) {
    stop("`fixed` must be length 1 (outermost only) or length(theta).",
         call. = FALSE)
  }

  if (is.null(budget) == is.null(P_target)) {
    stop("Supply exactly one of `budget` or `P_target`.", call. = FALSE)
  }
  if (!is.null(P_target) && goal == "count") {
    stop("`P_target` applies to the detection goal; use `budget` for the ",
         "count goal.", call. = FALSE)
  }
  if (!is.null(budget) &&
        (!is.numeric(budget) || length(budget) != 1L || budget <= 0)) {
    stop("`budget` must be a single positive number.", call. = FALSE)
  }

  ## Fast path: no inner fixed costs. Then only the outermost fixed cost bites,
  ## and it merely reduces the budget without changing the inner design, so the
  ## exact closed form of allocate() still applies.
  if (all(fixed[-1] == 0)) {
    return(allocate_fixed_outer(theta, cost, fixed[1], goal, budget,
                                P_target, integer))
  }

  ## General case: inner fixed costs break the per-level separation, so choose
  ## the inner counts numerically against the budget-aware detection objective,
  ## the same approach allocate_assemblage() uses. The count goal is not
  ## supported here because its level-1 objective (n_1 * P_2) interacts with the
  ## fixed costs differently; fall back only for the detection goal.
  if (goal == "count") {
    stop("The count goal is not supported with inner fixed costs; use ",
         "goal = \"detection\", or put the fixed cost only at the outermost ",
         "level.", call. = FALSE)
  }

  ## Detection the budget buys for a given inner design (continuous counts).
  ## With n_1 = (B - fixed_1) / C_1 outermost units and outermost hazard h_1,
  ## P(B) = 1 - exp(-n_1 h_1).
  detect_at_budget <- function(inner, B) {
    n <- c(1, inner)
    C1 <- unit_cost_full_fixed(cost, fixed, n)[1]
    avail <- B - fixed[1]
    if (avail <= 0 || C1 <= 0) return(0)
    n1 <- avail / C1
    P2 <- if (d >= 2) inner_detection(theta, inner) else 1
    h1 <- -log1p(-theta[1] * P2)
    -expm1(-n1 * h1)
  }

  ## A reference budget to choose the inner design against. For a budget
  ## problem use it directly; for a P_target problem use the budget a proxy
  ## average-theta design would need, as allocate_assemblage() does.
  ref_budget <- if (!is.null(budget)) {
    budget
  } else {
    proxy <- allocate(theta, cost, goal = "detection",
                      P_target = min(P_target, 0.999), integer = FALSE)
    proxy$C + fixed[1] + sum(fixed[-1])
  }

  ## Optimize inner counts (log scale, so counts stay positive).
  neg_obj <- function(z) -detect_at_budget(exp(z), ref_budget)
  if (d == 2L) {
    opt <- stats::optimize(neg_obj, interval = c(log(1), log(1e4)))
    best_inner <- exp(opt$minimum)
  } else {
    best <- Inf
    best_inner <- rep(2, d - 1)
    for (s in 1:8) {
      set.seed(s)
      st <- log(stats::runif(d - 1, 1, 5))
      fit <- stats::optim(st, neg_obj, method = "Nelder-Mead",
                          control = list(reltol = 1e-10, maxit = 4000))
      if (fit$value < best) {
        best <- fit$value
        best_inner <- exp(fit$par)
      }
    }
  }
  if (integer) best_inner <- pmax(1, round(best_inner))

  ## Set n_1 from the budget (net of the level-1 fixed cost) or the target.
  n <- c(1, best_inner)
  C1 <- unit_cost_full_fixed(cost, fixed, n)[1]
  budget_effective <- NULL
  if (!is.null(budget)) {
    budget_effective <- budget - fixed[1]
    if (budget_effective <= 0) {
      warning("Budget does not cover the outermost fixed cost; returning ",
              "n_1 = 0.", call. = FALSE)
      n[1] <- 0
    } else {
      n[1] <- if (integer) floor(budget_effective / C1) else
        budget_effective / C1
      if (integer && n[1] < 1) {
        warning("Budget buys fewer than one outermost unit; returning ",
                "n_1 = 0.", call. = FALSE)
        n[1] <- 0
      }
    }
  } else {
    need_nats <- nats(P_target)
    P2 <- inner_detection(theta, best_inner)
    h1 <- -log1p(-theta[1] * P2)
    n[1] <- if (integer) ceiling(need_nats / h1) else need_nats / h1
  }

  ## Realized quantities under the chosen design.
  P1 <- if (n[1] >= 1) detection_recursion(theta, n)$P1 else 0
  C <- if (n[1] >= 1) total_cost_fixed(cost, fixed, n) else fixed[1]
  fixed_total <- if (n[1] >= 1) {
    parents <- c(1, cumprod(n)[-length(n)])
    sum(fixed * parents)
  } else {
    fixed[1]
  }
  h1 <- -log1p(-theta[1] * inner_detection(theta, best_inner))
  kappa1 <- C1 / h1

  structure(
    list(n = n, P1 = P1, C = C, kappa1 = kappa1,
         kappa = rep(NA_real_, d), h = rep(NA_real_, d), u = rep(NA_real_, d),
         goal = goal, theta = theta, cost = cost, integer = integer,
         fixed = fixed, fixed_total = fixed_total,
         budget_effective = budget_effective),
    class = "multidetect_design"
  )
}

#' Outermost-only fixed cost (closed-form path)
#'
#' Internal helper for [allocate_fixed_cost()] when only the outermost level
#' carries a fixed cost. The fixed cost then reduces the budget without changing
#' the inner design, so the exact [allocate()] solution applies with the fixed
#' cost netted off the budget (manuscript, "Fixed costs reduce the effective
#' budget without altering any ratio in equation (3)").
#'
#' @keywords internal
#' @noRd
allocate_fixed_outer <- function(theta, cost, fixed1, goal, budget, P_target,
                                 integer) {
  d <- length(theta)
  fixed <- c(fixed1, rep(0, d - 1))
  budget_effective <- NULL
  if (!is.null(budget)) {
    if (budget <= fixed1) {
      warning("Budget does not cover the fixed cost; returning n_1 = 0.",
              call. = FALSE)
      base <- allocate(theta, cost, goal = goal, budget = budget,
                       P_target = NULL, integer = integer)
      base$n[1] <- 0
      base$C <- fixed1
      base$P1 <- 0
      base$fixed <- fixed
      base$fixed_total <- fixed1
      base$budget_effective <- 0
      return(base)
    }
    budget_effective <- budget - fixed1
    base <- allocate(theta, cost, goal = goal, budget = budget_effective,
                     P_target = NULL, integer = integer)
  } else {
    base <- allocate(theta, cost, goal = goal, budget = NULL,
                     P_target = P_target, integer = integer)
  }
  base$C <- base$C + fixed1
  base$fixed <- fixed
  base$fixed_total <- fixed1
  base$budget_effective <- budget_effective
  base
}

#' Detection within one outermost unit for a given inner design
#'
#' Internal helper: the probability `P_2` that the target is detected somewhere
#' inside one level-1 unit that carries it, given the inner counts
#' `inner = (n_2, ..., n_d)` (continuous or integer). Returns 1 for a one-level
#' design.
#'
#' @keywords internal
#' @noRd
inner_detection <- function(theta, inner) {
  d <- length(theta)
  if (d < 2) return(1)
  P <- 1 - (1 - theta[d])^inner[d - 1]
  if (d >= 3) {
    for (i in (d - 1):2) P <- 1 - (1 - theta[i] * P)^inner[i - 1]
  }
  P
}
