## Continuous-grid validation of the closed-form rule (Results, "The closed-form
## solution and its validation").
##
## Port of K. Lafferty's check (memo of 31 August 2026; answer 6, 2026-12-02):
## for each taxon, the rule's price of a detection at level 1 (kappa_1, from
## multiDetectR::allocate() with continuous counts) is compared with the lowest
## kappa_1 on a fine grid of continuous inner designs, 1,600 values of n_2 by
## 1,200 values of n_3. kappa_1 does not depend on the budget, so one grid per
## taxon tests the whole frontier. If the rule is exact, no grid design beats
## it, and the grid's best design costs slightly more per detection because it
## only gets near the optimum.
##
## kappa_1 = C_1 / h_1 with C_1 = c_1 + n_2 (c_2 + n_3 c_3) (equation 8) and
## h_1 = -log(1 - theta_1 P_2), P_2 = 1 - (1 - theta_2 P_3)^n_2,
## P_3 = 1 - (1 - theta_3)^n_3 (equations 1, 2, and 7).

kappa1_grid <- function(theta, cost, n2, n3) {
  P3 <- -expm1(n3 * log1p(-theta[3]))
  P2 <- -expm1(outer(n2, log1p(-theta[2] * P3)))     # rows n2, columns n3
  h1 <- -log1p(-theta[1] * P2)
  C1 <- cost[1] + outer(n2, cost[2] + n3 * cost[3])
  C1 / h1
}

grid_check <- function(est, cost = c(100, 100, 5),
                       n2 = exp(seq(log(0.05), log(50), length.out = 1600)),
                       n3 = exp(seq(log(0.1), log(500), length.out = 1200))) {
  rows <- lapply(seq_len(nrow(est)), function(i) {
    theta <- c(est$phi[i], est$theta[i], est$p[i])
    rule <- multiDetectR::allocate(theta, cost, goal = "detection",
                                   budget = 1000, integer = FALSE)
    k_rule <- rule$kappa1
    ## the same formula at the rule's own design, as a check on the port
    k_rule_formula <- kappa1_grid(theta, cost, rule$n[2], rule$n[3])[1, 1]
    K <- kappa1_grid(theta, cost, n2, n3)
    w <- which(K == min(K), arr.ind = TRUE)[1, ]
    data.frame(
      taxon = est$taxon[i], kappa1_rule = k_rule,
      kappa1_rule_formula = k_rule_formula, kappa1_grid = K[w[1], w[2]],
      n2_rule = rule$n[2], n3_rule = rule$n[3],
      n2_grid = n2[w[1]], n3_grid = n3[w[2]],
      grid_at_edge = w[1] %in% c(1, length(n2)) || w[2] %in% c(1, length(n3)))
  })
  out <- do.call(rbind, rows)
  out$grid_beats_rule <- (out$kappa1_rule - out$kappa1_grid) / out$kappa1_rule
  out$grid_cost_excess <- (out$kappa1_grid - out$kappa1_rule) / out$kappa1_rule
  out
}

grid_check_summary <- function(g, label) {
  data.frame(
    parameter_set = label, n_taxa = nrow(g),
    grid_designs_per_taxon = 1600 * 1200,
    max_grid_beats_rule = max(g$grid_beats_rule),
    max_grid_cost_excess = max(g$grid_cost_excess),
    median_grid_cost_excess = stats::median(g$grid_cost_excess),
    n_grid_optimum_at_edge = sum(g$grid_at_edge),
    max_rule_formula_mismatch = max(abs(g$kappa1_rule_formula - g$kappa1_rule) /
                                      g$kappa1_rule))
}
