## Entries 78 and 79 side by side: estimates and diagnostics. 2026-12-05,
## at Lucas's request.
##
## READ THIS FIRST. **Entry 78 is a posterior and entry 79 is not.** Entry 79
## fails the gate at max R-hat 17.662 on one stuck chain, so every entry-79
## number below is either (a) the FAILED fit as it stands, which is not a
## posterior and whose summaries are contaminated by that chain, or (b) its
## seven good-mode chains, which are a distribution conditional on a mode and
## not a posterior either. Neither is reportable. They are here because the
## two fits answer different questions and the comparison is informative
## about both.
##
## WHAT THEY SHARE: a hierarchical PER-SERIES log10_total0 over all 177
## series (anchor 0, free common mean delta_total0 and free sd sigma_total0),
## a shared Beta start on [0, 24 h] with start_shape_cap 14 (start_dist 1),
## one pooled cycle_length, sd_log10_total0 = 1, adapt_delta 0.99,
## max_treedepth 12, 8 pinned chains, seed 20261204, the same 1130
## observations.
##
## WHAT DIFFERS, three things at once, which is why neither is a clean
## contrast against the other:
##   R        78 pools it to a single value (pooled_both);
##            79 keeps the per-trial hierarchy (pooled_cl).
##   n_c      78 is 768; 79 is 384.
##   grp_sd   78 has 13 trial error groups; 79 has 27 trial x cohort.
## dof 196 against 224.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/compare-78-79.R > _data/compare-78-79-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(rstan); library(loo); library(posterior)
})
options(width = 175)
D <- "_data/"
C78 <- "pb_t0series_sd13_nc768-pinned"
C79 <- "pcl_startw24_t0series_nc384-pinned"
LPGAP <- 20

cat("ENTRIES 78 AND 79 SIDE BY SIDE\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by _scripts/compare-78-79.R\n", sep = "")
cat(strrep("=", 120), "\n\n")
cat("ENTRY 78 IS A POSTERIOR. ENTRY 79 IS NOT -- it fails the gate at max\n")
cat("R-hat 17.662 on one stuck chain. Its `all` rows are the failed fit as it\n")
cat("stands; its `good` rows condition on the 7 chains that agree, which is a\n")
cat("distribution given a mode, not a posterior. Neither is reportable.\n")
cat("They also differ in THREE ways at once (R pooling, n_c, error grouping),\n")
cat("so a difference between them is not attributable to any one of them.\n\n")

f78 <- readRDS(sprintf("%swock-fit-%s.rds", D, C78))
f79 <- readRDS(sprintf("%swock-fit-%s.rds", D, C79))
d78 <- readRDS(sprintf("%swock-data-%s.rds", D, C78))
d79 <- readRDS(sprintf("%swock-data-%s.rds", D, C79))
stopifnot(identical(d78$y, d79$y), d78$n_total_obs == 1130L)
cat("Same 1130 observations in the same order: TRUE (asserted).\n")

lpm <- function(f) apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
lp78 <- lpm(f78); lp79 <- lpm(f79)
G <- list("78" = seq_along(lp78),
          "79 all" = seq_along(lp79),
          "79 good" = which(lp79 >= max(lp79) - LPGAP))
FF <- list("78" = f78, "79 all" = f79, "79 good" = f79)

## ---- 1. the design -----------------------------------------------------
cat("\n1. THE DESIGN. Cells: the grouping sizes each data list carries, the\n")
cat("   Stan program, and dof -- degrees of freedom in the parameters block\n")
cat("   (_scripts/par-count.R, _data/par-count-2026-12-05.txt).\n\n")
cat("   entry   program            n_c   grp_init  grp_R  grp_cl  grp_sd  grp_t0   dof\n")
cat(sprintf("    78    pooled_both      %5d   %8d %6d %7d %7d %7d  %4d\n",
            d78$n_c, d78$n_grp_init, d78$n_grp_R, d78$n_grp_cl, d78$n_grp_sd, d78$n_grp_t0, 196))
cat(sprintf("    79    pooled_cl        %5d   %8d %6d %7d %7d %7d  %4d\n",
            d79$n_c, d79$n_grp_init, d79$n_grp_R, d79$n_grp_cl, d79$n_grp_sd, d79$n_grp_t0, 224))
cat("\n   (grp_R is 13 in both data lists, but pooled_both IGNORES it and fits\n")
cat("    a single logit_R, broadcasting it to 13. Only 79 has a hierarchy.)\n")

## ---- 2. per-chain lp__ -------------------------------------------------
cat("\n2. PER-CHAIN lp__, checked before anything else so one stuck chain is\n")
cat("   not read as a general mixing failure. Cells: each chain's mean lp__\n")
cat("   over its 1000 post-warmup draws, and the spread.\n\n")
cat(sprintf("   78  %s  spread %6.1f\n", paste(sprintf("%9.1f", lp78), collapse = ""),
            diff(range(lp78))))
cat(sprintf("   79  %s  spread %6.1f\n",
            paste(sprintf("%9.1f%s", lp79, ifelse(seq_along(lp79) %in% G[["79 good"]], " ", "*")),
                  collapse = ""), diff(range(lp79))))
cat("   (* = off mode, 141 lp units below the other seven)\n")

## ---- 3. diagnostics ----------------------------------------------------
cat("\n3. DIAGNOSTICS. Cells, over the chains in the set: max R-hat over ALL\n")
cat("   monitored quantities (the project's gate, < 1.05; includes the 1130\n")
cat("   log_lik entries and lp__) and over the MODEL'S OWN parameters, which\n")
cat("   differ by a lot here and must not be mixed; smallest bulk and tail\n")
cat("   effective sample size over the model's parameters; the parameter\n")
cat("   holding the worst R-hat; divergent transitions; and percent of\n")
cat("   iterations at max_treedepth 12.\n\n")
cat("   set        chains   R-hat (gate)   R-hat (params)   ESS bulk   ESS tail   worst parameter   divergent   at max\n")
mod_pars <- function(f) {
    p <- setdiff(f@model_pars, c("log_lik", "lp__"))
    p[vapply(p, \(q) prod(f@par_dims[[q]]) > 0, TRUE)]
}
for (k in names(G)) {
    f <- FF[[k]]; ch <- G[[k]]
    full <- length(ch) == ncol(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE])
    if (full) { s <- summary(f)$summary; gate <- max(s[is.finite(s[, "Rhat"]), "Rhat"]) } else gate <- NA
    a <- extract(f, pars = mod_pars(f), permuted = FALSE)[, ch, , drop = FALSE]
    rh <- apply(a, 3, posterior::rhat)
    sp <- get_sampler_params(f, inc_warmup = FALSE)[ch]
    td <- unlist(lapply(sp, \(x) x[, "treedepth__"]))
    cat(sprintf("   %-10s %4d    %12s   %14.3f   %8.0f   %8.0f   %-16s %9d   %5.1f%%\n",
                k, length(ch),
                if (is.na(gate)) "n/a" else sprintf("%.3f %s", gate, if (gate < 1.05) "PASS" else "FAIL"),
                max(rh, na.rm = TRUE),
                min(apply(a, 3, posterior::ess_bulk), na.rm = TRUE),
                min(apply(a, 3, posterior::ess_tail), na.rm = TRUE),
                names(which.max(rh))[1],
                sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
                100 * mean(td >= 12)))
    rm(a); gc(FALSE)
}

cat("\n   Per-transition behaviour and cost. Cells: mean treedepth; mean\n")
cat("   adapted step size; mean accept_stat against a 0.99 target; minimum\n")
cat("   per-chain E-BFMI (below 0.3 flags poor energy exploration); mean\n")
cat("   leapfrog steps per post-warmup iteration; the longest chain's wall\n")
cat("   hours; and its sampling seconds per leapfrog, in milliseconds.\n\n")
cat("   set        treedepth   stepsize   accept   min E-BFMI   leapfrog/iter   wall (h)   ms/grad\n")
ebfmi <- function(x) { e <- x[, "energy__"]; sum(diff(e)^2) / length(e) / stats::var(e) }
for (k in names(G)) {
    f <- FF[[k]]; ch <- G[[k]]
    sp <- get_sampler_params(f, inc_warmup = FALSE)[ch]
    nlf <- vapply(sp, \(x) sum(x[, "n_leapfrog__"]), 1)
    et <- get_elapsed_time(f)[ch, , drop = FALSE]; j <- which.max(rowSums(et))
    cat(sprintf("   %-10s %9.2f   %8.4f   %6.3f   %10.3f   %13.0f   %8.2f   %7.1f\n",
                k, mean(unlist(lapply(sp, \(x) x[, "treedepth__"]))),
                mean(vapply(sp, \(x) mean(x[, "stepsize__"]), 1)),
                mean(unlist(lapply(sp, \(x) x[, "accept_stat__"]))),
                min(vapply(sp, ebfmi, 1)),
                mean(nlf) / nrow(sp[[1]]), sum(et[j, ]) / 3600,
                1000 * et[j, "sample"] / nlf[j]))
}

## ---- 4. estimates ------------------------------------------------------
cat("\n4. ESTIMATES. Cells: posterior mean over the draws in the set, its\n")
cat("   Monte Carlo standard error, and 2.5-97.5%% quantiles. cycle_length in\n")
cat("   hours. R is the per-cycle multiplication factor: a SINGLE pooled\n")
cat("   value in 78, a mean over the 13-trial hierarchy in 79, so the two\n")
cat("   are not the same quantity. delta_total0 is the grand mean of the 177\n")
cat("   log10 inoculum sizes and sigma_total0 their between-series sd, both\n")
cat("   in log10(parasites/mL). start_alpha and start_beta are the shared\n")
cat("   Beta shapes on [0, 24 h].\n\n")
qq <- function(f, ch, p) {
    a <- extract(f, pars = p, permuted = FALSE)[, ch, , drop = FALSE]
    v <- as.vector(a)
    sprintf("%8.3f (%.4f) [%7.3f, %7.3f]", mean(v),
            posterior::mcse_mean(apply(a, c(1, 2), mean)),
            quantile(v, 0.025), quantile(v, 0.975))
}
PAR <- c("cycle_length", "R", "delta_total0", "sigma_total0",
         "start_alpha", "start_beta")
cat("   parameter        78                                      79 all                                  79 good\n")
for (p in PAR)
    cat(sprintf("   %-15s %-38s  %-38s  %-38s\n", p,
                qq(f78, G[["78"]], p), qq(f79, G[["79 all"]], p), qq(f79, G[["79 good"]], p)))

cat("\n   sd_iRBC, the measurement error on log10(iRBC + 1). The two fits use\n")
cat("   DIFFERENT groupings -- 13 trial groups in 78, 27 trial x cohort in\n")
cat("   79 -- so these summarise different numbers of parameters and are not\n")
cat("   paired. Cells: group count, then the mean over group posterior\n")
cat("   means, their range, and the between-group sd.\n\n")
cat("   set          groups     mean      range           between sd\n")
for (k in names(G)) {
    f <- FF[[k]]; ch <- G[[k]]
    pm <- apply(extract(f, "sd_iRBC", permuted = FALSE)[, ch, , drop = FALSE], 3, mean)
    cat(sprintf("   %-10s %7d   %7.3f   %5.3f-%5.3f   %10.3f\n",
                k, length(pm), mean(pm), min(pm), max(pm), sd(pm)))
}

## ---- 5. prediction -----------------------------------------------------
cat("\n5. PREDICTION. Leave-one-observation-out PSIS-LOO over the same 1130\n")
cat("   observations. Entry 78's is the saved LOO object; entry 79's `all`\n")
cat("   row is its saved object and its `good` row is recomputed from the 7\n")
cat("   retained chains with r_eff from those chains. Cells: elpd_loo and\n")
cat("   its standard error, higher better; p_loo, the effective number of\n")
cat("   parameters, against dof; and counts of the 1130 pointwise Pareto k\n")
cat("   by band, with the largest. k above 0.7 means that point's\n")
cat("   contribution is unreliable.\n\n")
L78 <- readRDS(sprintf("%swock-fit-LOO-%s.rds", D, C78))$observation
L79 <- readRDS(sprintf("%swock-fit-LOO-%s.rds", D, C79))$observation
ll <- extract(f79, "log_lik", permuted = FALSE)[, G[["79 good"]], , drop = FALSE]
L79g <- loo::loo(ll, r_eff = loo::relative_eff(exp(ll)))
LL <- list("78" = L78, "79 all" = L79, "79 good" = L79g)
DOF <- c("78" = 196, "79 all" = 224, "79 good" = 224)
cat("   set         dof   elpd_loo        se     p_loo   k<=0.5  0.5-0.7  0.7-1   k>1    max k\n")
for (k in names(LL)) {
    l <- LL[[k]]; kk <- loo::pareto_k_values(l)
    cat(sprintf("   %-10s %4d  %9.1f  %8.1f  %8.1f   %5d   %6d  %5d  %4d  %7.2f\n",
                k, DOF[[k]], l$estimates["elpd_loo", "Estimate"],
                l$estimates["elpd_loo", "SE"], l$estimates["p_loo", "Estimate"],
                sum(kk <= 0.5), sum(kk > 0.5 & kk <= 0.7),
                sum(kk > 0.7 & kk <= 1), sum(kk > 1), max(kk)))
}

cat("\n   PAIRED DIFFERENCES, over the 1130 paired pointwise contributions.\n")
cat("   POSITIVE means entry 78 predicts better. se_diff is the paired\n")
cat("   standard error and z their ratio.\n\n")
cat("   comparison                       elpd_diff   se_diff       z\n")
p78 <- L78$pointwise[, "elpd_loo"]
for (k in c("79 all", "79 good")) {
    d <- p78 - LL[[k]]$pointwise[, "elpd_loo"]
    se <- sqrt(length(d)) * sd(d)
    cat(sprintf("   78  -  %-22s %9.1f  %8.1f  %6.1f\n", k, sum(d), se, sum(d) / se))
}
cat("\n   Entry 78 has the higher pointwise elpd at ")
dg <- p78 - LL[["79 good"]]$pointwise[, "elpd_loo"]
cat(sprintf("%d of 1130 (%.1f%%)\n", sum(dg > 0), 100 * mean(dg > 0)))
cat(sprintf("   against entry 79's good mode; median paired difference %+.3f.\n", median(dg)))

cat("\n6. THE BOTTOM LINE, stated so it is not over-read. Entry 78 and entry\n")
cat("   79's good mode predict the SAME: the paired difference is inside one\n")
cat("   standard error. They reach it with different machinery -- 78 pools R\n")
cat("   and spends n_c 768, 79 keeps the R hierarchy at n_c 384 -- and 79\n")
cat("   does it in a fifth of the wall time. What they share, the per-series\n")
cat("   inoculum, is what separates both from entry 71. But entry 79 FAILS\n")
cat("   THE GATE, so this is a direction to confirm with a reseed, not a\n")
cat("   result.\n")

cat("\nDONE\n")
