# 33_a_sensitivity.R -- 2026-12-02 (Kevin's answer 3): do the rule designs change
# if the extract fraction is a = 0.01 (the 1.0 uL template of the earlier runs)
# instead of a = 0.03 (3 uL of a 100 uL eluate, the later Nanopore runs)?
# Compares the rule designs (25_rule_designs.R) from the two template fits,
# budget by budget and marker set by marker set. Writes t_a_sensitivity_rule.csv
# to the top of OUT. Reads only; run after both rule targets.
source("common.R")
base <- utils::read.csv(paste0(FITDIR, "costs_hours_2026-10-11_template/t_rule_designs_template_v2.csv"))
alt  <- utils::read.csv(paste0(FITDIR, "costs_hours_2026-10-11_template_a0.01/t_rule_designs_template_a0.01_v2.csv"))
keep <- c("markers", "budget", "rule_design", "S_rule", "cost_rule")
x <- merge(base[, keep], alt[, keep], by = c("markers", "budget"), suffixes = c("_a0.03", "_a0.01"))
x$same_design <- x$rule_design_a0.03 == x$rule_design_a0.01
x$dS <- x$S_rule_a0.01 - x$S_rule_a0.03
x$dS_pct <- 100 * x$dS / x$S_rule_a0.03
x <- x[order(x$markers, x$budget), ]
OUT <- FITDIR
wcsv(x, "t_a_sensitivity_rule")
print(do.call(rbind, lapply(split(x, x$markers), function(d) data.frame(
  markers = d$markers[1], share_same_design = mean(d$same_design),
  max_abs_dS_pct = max(abs(d$dS_pct))))))
