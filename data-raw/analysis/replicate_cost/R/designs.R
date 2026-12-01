## Best designs under five ways of pricing and pooling molecular replicates.
##
## R port of K. Lafferty's replicate_cost_sensitivity.py (2026-11-18).
## Enumerates X = 1-30 sites, N = 1-3 samples, K = 1-30 replicates, with
## cost = c0 + X * (cx + N * (cn + K * ck)), c0 = $500, cx = cn = $100.
## Expected richness = sum over taxa of 1 - (1 - phi * A)^X, with
## A = 1 - (1 - theta * B)^N and B = 1 - (1 - p)^K_eff.

replicate_scenarios <- function() {
  list(
    A = list(label = "Pooled, fully effective", ck = 5, s = 1),
    D = list(label = "Pooled, half as effective", ck = 5, s = 0.5),
    E = list(label = "Pooled, one-tenth as effective", ck = 5, s = 0.1),
    C = list(label = "Independent, contract rate", ck = 25, s = 1),
    B = list(label = "Independent, list price", ck = 70, s = 1)
  )
}

replicate_designs <- function(est, budgets = c(1500, 3000, 6000),
                              c0 = 500, cx = 100, cn = 100) {
  rich <- function(X, N, Keff) {
    B <- 1 - (1 - est$p)^Keff
    A <- 1 - (1 - est$theta * B)^N
    sum(1 - (1 - est$phi * A)^X)
  }
  grid <- expand.grid(X = 1:30, N = 1:3, K = 1:30)
  sc <- replicate_scenarios()
  rows <- list()
  for (id in names(sc)) {
    s <- sc[[id]]
    g <- grid
    g$cost <- c0 + g$X * (cx + g$N * (cn + g$K * s$ck))
    g$richness <- mapply(function(X, N, K) rich(X, N, 1 + s$s * (K - 1)),
                         g$X, g$N, g$K)
    for (b in budgets) {
      ok <- g[g$cost <= b, ]
      best <- ok[which.max(ok$richness), ]
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = id, label = s$label, price_per_replicate = s$ck,
        efficiency = s$s, budget = b, X = best$X, N = best$N, K = best$K,
        cost = best$cost, richness = round(best$richness, 1),
        n_taxa = nrow(est))
    }
  }
  do.call(rbind, rows)
}

## Kevin's table (pcr_replicate_guidance_for_richard.md), in the order of
## replicate_designs(): X, N, K, and richness at $1,500, $3,000, $6,000.
check_port <- function(designs) {
  expected <- data.frame(
    scenario = rep(c("A", "D", "E", "C", "B"), each = 3),
    X = c(4, 6, 14, 2, 5, 12, 2, 5, 10, 2, 5, 10, 2, 4, 10),
    N = c(1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1),
    K = c(10, 11, 9, 20, 20, 15, 20, 20, 25, 4, 4, 5, 4, 6, 5),
    richness = c(39.4, 53.9, 60.6, 37.1, 51.3, 59.5, 28.1, 41.8, 53.5,
                 30.8, 45.0, 56.2, 22.9, 35.9, 48.2))
  got <- designs[, c("scenario", "X", "N", "K", "richness")]
  ok <- isTRUE(all.equal(got, expected, check.attributes = FALSE))
  if (!ok) stop("replicate_designs() does not reproduce Kevin's table.",
                call. = FALSE)
  data.frame(check = "replicate_designs() reproduces Kevin's 15 designs",
             passed = TRUE)
}
