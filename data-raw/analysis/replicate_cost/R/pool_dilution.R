## Pool dilution check on the May 2024 12S experiment.
##
## For each pool and taxon, the expected reads in the pool are the pool's
## depth times the taxon's mean read share across the single-PCR libraries
## from the same filter. Pool detection is then tabulated against those
## expected reads, and a logistic curve gives the 50% point. This is an
## independent check of the mechanism in K. Lafferty's email of 2026-11-23
## (his pool_dilution_test.py was not received).

pool_dilution <- function(inp) {
  depth <- stats::setNames(c(inp$singles$reads_all_esvs, inp$pools$reads_all_esvs),
                           c(inp$singles$library_id, inp$pools$library_id))
  agg <- stats::aggregate(reads ~ library_id + Barcode + taxon,
                          data = inp$reads, FUN = sum)
  agg$share <- agg$reads / depth[agg$library_id]
  rows <- list()
  for (i in seq_len(nrow(inp$pools))) {
    pl <- inp$pools[i, ]
    sg <- inp$singles$library_id[inp$singles$Barcode == pl$Barcode]
    a <- agg[agg$library_id %in% sg, ]
    if (!length(sg) || !nrow(a)) next
    ms <- tapply(a$share, a$taxon, sum) / length(sg)
    in_pool <- agg$taxon[agg$library_id == pl$library_id]
    rows[[length(rows) + 1L]] <- data.frame(
      Barcode = pl$Barcode, pool = pl$library_id, K = length(sg),
      depth = depth[[pl$library_id]], taxon = names(ms),
      expected_reads = depth[[pl$library_id]] * as.numeric(ms),
      detected = names(ms) %in% in_pool)
  }
  do.call(rbind, rows)
}

pool_dilution_summary <- function(rows) {
  br <- c(0, 2, 4, 8, 16, 32, Inf)
  rows$bin <- cut(rows$expected_reads, br, right = FALSE)
  bins <- do.call(rbind, lapply(split(rows, rows$bin), function(x) {
    data.frame(n = nrow(x), detected = if (nrow(x)) mean(x$detected) else NA)
  }))
  bins$bin <- rownames(bins)
  fit <- stats::glm(detected ~ log(expected_reads), family = stats::binomial,
                    data = rows)
  list(
    bins = bins[, c("bin", "n", "detected")],
    summary = data.frame(
      taxon_pool_pairs = nrow(rows),
      pool_detection = mean(rows$detected),
      expected_reads_50pct = unname(exp(-stats::coef(fit)[1] /
                                          stats::coef(fit)[2])),
      median_pool_depth = stats::median(unique(rows[, c("pool", "depth")])$depth),
      singles_per_pool = paste(sort(unique(rows$K)), collapse = " ")))
}
