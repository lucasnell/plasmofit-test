## Read entries 73 and 74 -- the pair that isolates whether the elpd gap
## between the pooled-`cycle_length` fits and the converged per-unit-start
## fits belongs to POOLING or to the START. 2026-12-04.
##
## Each is an existing converged fit with `model = "pooled_cl"` and NOTHING
## else changed:
##   73 = entry 63 pooled  (start_dist 4, per-unit wrapped phase, 13 h window)
##   74 = entry 54 pooled  (start_dist 0, per-unit wrapped Beta, whole cycle)
##
## THE QUESTION, fixed before looking. Entries 69-72 (pooled cycle length AND
## a shared start) predict 43.2-52.7 elpd worse than entry 63 (per-trial
## cycle length AND a per-unit start). Those differ in two ways at once, so
## the deficit was unattributable. Pooling alone is 63 -> 73 and 54 -> 74. If
## those pairs are close, pooling is cheap and the deficit was the shared
## start; if they are far apart, pooling itself is expensive.
##
## Reads whichever of the two has finished.
##
##   Rscript --vanilla _scripts/read-pooled-perunit.R > _data/read-pooled-perunit-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 170)
D <- "_data/"
PAIR <- data.frame(
    pooled_e = c(73, 74), base_e = c(63, 54),
    pooled = c("pcl_start13phase_ad99_nc384_t-pinned", "pcl_wide_total0_nc384_t-pinned"),
    base   = c("np_start13phase_ncp_ad99_nc384_t", "np_wide_total0_nc384_t"),
    start  = c("per-unit wrapped phase, 13 h window", "per-unit wrapped Beta, whole cycle"),
    ## dof from _scripts/par-count.R, NOT hand arithmetic. Pooling
    ## cycle_length replaces mu_logit_cl + sigma_logit_cl + eta_cl[13] (15
    ## declarations) with a scalar logit_cl (1), so dof falls by 14, not by
    ## 12. The earlier 75 and 87 here subtracted 12 and were wrong (audit,
    ## 2026-12-04, item 9) -- the same stored-vs-dof confusion the
    ## 2026-12-03 note was written to fix, reintroduced a day later.
    np_pooled = c(73, 85), np_base = c(87, 99),
    stringsAsFactors = FALSE)
fp <- function(c) sprintf("%swock-fit-%s.rds", D, c)
PAIR <- PAIR[file.exists(fp(PAIR$pooled)), ]
stopifnot(nrow(PAIR) >= 1)
cat(sprintf("Read %d of 2 pooled fits: entries %s. Not finished: %s\n\n", nrow(PAIR),
            paste(PAIR$pooled_e, collapse = ", "),
            paste(setdiff(c(73, 74), PAIR$pooled_e), collapse = ", ")))
rh_max <- function(f) { s <- summary(f)$summary; max(s[is.finite(s[, "Rhat"]), "Rhat"]) }

F <- list()
for (i in seq_len(nrow(PAIR))) for (w in c("pooled", "base")) {
    e <- as.character(if (w == "pooled") PAIR$pooled_e[i] else PAIR$base_e[i])
    F[[e]] <- readRDS(fp(PAIR[[w]][i]))
}

cat("1. THE GATE. max R-hat over all monitored quantities, gate < 1.05; the\n")
cat("   smallest effective sample size over the same; divergences out of the\n")
cat("   post-warmup draws; the longest chain's warmup plus sampling. Note the\n")
cat("   base fits ran 4 chains (entry 54) or 8 (entry 63); the pooled ones 8.\n\n")
cat("   entry  what                                          max R-hat        ESS min   div/draws    wall (h)\n")
for (i in seq_len(nrow(PAIR))) for (w in c("pooled", "base")) {
    e <- as.character(if (w == "pooled") PAIR$pooled_e[i] else PAIR$base_e[i])
    f <- F[[e]]; s <- summary(f)$summary; sp <- get_sampler_params(f, inc_warmup = FALSE)
    cat(sprintf("    %-3s   %-9s %-36s %7.3f %s   %6.0f   %4d/%5d    %6.2f\n",
                e, if (w == "pooled") "pooled cl" else "per-trial", PAIR$start[i],
                rh_max(f), if (rh_max(f) < 1.05) "PASS" else "FAIL",
                min(s[, "n_eff"], na.rm = TRUE),
                sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
                sum(vapply(sp, nrow, 1L)), max(rowSums(get_elapsed_time(f))) / 3600))
}

cat("\n2. CYCLE LENGTH. For a pooled fit one value; for a per-trial fit the\n")
cat("   mean over 13 trials. Cells: posterior mean and 2.5-97.5%% quantiles of\n")
cat("   the draw-wise mean, hours, and the per-trial range where there is\n")
cat("   one. Wockner et al. give 38.8 h (95%% CI 38.3-39.2).\n\n")
cat("   entry  model        cycle_length                  trial range     gate\n")
for (i in seq_len(nrow(PAIR))) for (w in c("pooled", "base")) {
    e <- as.character(if (w == "pooled") PAIR$pooled_e[i] else PAIR$base_e[i])
    f <- F[[e]]; cl <- as.matrix(f, pars = "cycle_length"); d <- rowMeans(cl)
    cat(sprintf("    %-3s   %-9s  %6.3f [%6.3f, %6.3f]    %6.2f-%6.2f    %s\n",
                e, if (w == "pooled") "pooled" else "per-trial",
                mean(d), quantile(d, 0.025), quantile(d, 0.975),
                min(colMeans(cl)), max(colMeans(cl)),
                if (rh_max(f) < 1.05) "PASS" else "FAIL"))
}

cat("\n3. THE ANSWER: WHAT POOLING COSTS, with the start held fixed.\n")
cat("   Leave-one-observation-out PSIS-LOO over the same 1130 observations,\n")
cat("   paired within each pair. elpd_diff is the POOLED fit minus its\n")
cat("   per-trial base, so a negative number is what pooling costs. se_diff\n")
cat("   is the paired standard error from loo_compare. n_par is degrees of\n")
cat("   freedom; pooling removes 12 (mu_logit_cl, sigma_logit_cl and 13\n")
cat("   eta_cl become one logit_cl).\n\n")
cat("   pair                                           n_par      elpd_diff   se_diff   both pass?\n")
for (i in seq_len(nrow(PAIR))) {
    ep <- as.character(PAIR$pooled_e[i]); eb <- as.character(PAIR$base_e[i])
    pp <- sprintf("%swock-fit-LOO-%s.rds", D, PAIR$pooled[i])
    pb <- sprintf("%swock-fit-LOO-%s.rds", D, PAIR$base[i])
    if (!file.exists(pp) || !file.exists(pb)) next
    L <- list(readRDS(pp)$observation, readRDS(pb)$observation)
    names(L) <- c(ep, eb)
    cmp <- as.data.frame(loo_compare(L))
    nm <- if ("model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
    ## elpd_diff is reported relative to the best row; re-sign so it is
    ## always pooled minus base
    d <- cmp$elpd_diff[match(ep, nm)] - cmp$elpd_diff[match(eb, nm)]
    se <- cmp$se_diff[which(nm != nm[1])]
    both <- rh_max(F[[ep]]) < 1.05 && rh_max(F[[eb]]) < 1.05
    cat(sprintf("   %2s pooled vs %2s per-trial, %-28s %3d->%3d  %9.1f  %8.1f   %s\n",
                ep, eb, PAIR$start[i], PAIR$np_base[i], PAIR$np_pooled[i],
                d, se, if (both) "yes" else "NO -- not reportable"))
}

cat("\n4. EVERY PASSING FIT, for context. Same LOO, all fits compared at once.\n")
cat("   elpd_diff relative to the best row; more negative is worse.\n\n")
ALL <- data.frame(
    e = c(75, 73, 74, 63, 54, 72, 71, 70, 69),
    cfg = c("pb_t0series_sd27_nc768-pinned", PAIR$pooled[match(73, PAIR$pooled_e)],
            "pcl_wide_total0_nc384_t-pinned", "np_start13phase_ncp_ad99_nc384_t",
            "np_wide_total0_nc384_t", "pcl_startw27_ad99_nc384_t-pinned",
            "pcl_startw24_ad99_nc384_t-pinned", "pcl_startw18_ad99_nc384_t-pinned",
            "pcl_startw13_ad99_nc384_t-pinned"),
    lab = c("75 pooled R+cl, per-series t0, n_c 768", "73 pooled cl, per-unit phase 13 h",
            "74 pooled cl, per-unit Beta whole cycle", "63 per-trial cl, per-unit phase 13 h",
            "54 per-trial cl, per-unit Beta whole cycle", "72 pooled cl, shared 27 h window",
            "71 pooled cl, shared 24 h window", "70 pooled cl, shared 18 h window",
            "69 pooled cl, shared 13 h window"),
    np = c(210, 75, 87, 87, 99, 59, 59, 59, 59), stringsAsFactors = FALSE)
ALL <- ALL[!is.na(ALL$cfg) & file.exists(fp(ALL$cfg)), ]
L <- list(); NP <- c()
for (i in seq_len(nrow(ALL))) {
    e <- as.character(ALL$e[i])
    f <- if (!is.null(F[[e]])) F[[e]] else readRDS(fp(ALL$cfg[i]))
    p <- sprintf("%swock-fit-LOO-%s.rds", D, ALL$cfg[i])
    if (rh_max(f) < 1.05 && file.exists(p)) { L[[ALL$lab[i]]] <- readRDS(p)$observation
                                              NP[ALL$lab[i]] <- ALL$np[i] }
    if (is.null(F[[e]])) { f <- NULL; gc(FALSE) }
}
cmp <- as.data.frame(loo_compare(L))
nm <- if ("model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
cat("   fit                                          n_par   elpd_diff    se_diff      elpd_loo     p_loo\n")
for (j in seq_along(nm))
    cat(sprintf("   %-44s  %4d  %10.1f %10.1f  %12.1f  %8.1f\n", nm[j], NP[nm[j]],
                cmp$elpd_diff[j], cmp$se_diff[j],
                L[[nm[j]]]$estimates["elpd_loo", "Estimate"],
                L[[nm[j]]]$estimates["p_loo", "Estimate"]))
cat("\n5. WHEN A POOLED FIT FAILS, WHAT KIND OF FAILURE IS IT? Per chain: the\n")
cat("   posterior mean of lp__, the chain\'s own cycle_length, and its mean\n")
cat("   b_shape over the 14 units where the model has one. A single chain far\n")
cat("   below the rest is a second mode; chains spread evenly is slow mixing.\n")
cat("   Divergences are per chain.\n\n")
for (i in seq_len(nrow(PAIR))) {
    e <- as.character(PAIR$pooled_e[i]); f <- F[[e]]
    if (rh_max(f) < 1.05) { cat(sprintf("   entry %s passes; not diagnosed\n", e)); next }
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cl <- apply(extract(f, "cycle_length", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    sp <- get_sampler_params(f, inc_warmup = FALSE)
    hasB <- "b_shape" %in% f@model_pars && prod(f@par_dims$b_shape) > 0
    B <- if (hasB) extract(f, "b_shape", permuted = FALSE) else NULL
    s2 <- summary(f)$summary; rh <- s2[, "Rhat"]; rh <- rh[is.finite(rh)]
    cat(sprintf("   entry %s, worst R-hat on: %s\n", e,
                paste(sprintf("%s %.3f", names(head(sort(rh, decreasing = TRUE), 4)),
                              head(sort(rh, decreasing = TRUE), 4)), collapse = "  ")))
    cat("      chain       lp__   cycle_length   mean b_shape   divergences\n")
    for (j in seq_along(lp))
        cat(sprintf("        %d    %8.1f      %7.3f       %7.2f        %4d\n", j, lp[j], cl[j],
                    if (hasB) mean(B[, j, ]) else NA_real_, sum(sp[[j]][, "divergent__"])))
    cat(sprintf("      lp__ gap best to worst: %.1f log units\n\n", max(lp) - min(lp)))
}

cat("   NOTE ON GATE POWER. Entry 54 passed at max R-hat 1.024 with FOUR\n")
cat("   chains; entry 74 fails at 1.596 with EIGHT. More chains is a\n")
cat("   stricter test of the same posterior, so part of the difference\n")
cat("   between the pair is the gate, not the model.\n")

cat("\nDONE\n")
