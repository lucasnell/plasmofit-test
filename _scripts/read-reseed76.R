## Read the PRE-REGISTERED single reseed of entry 76 (SLURM 35573, seed
## 20261203, suffix `-pinned-s20261203`) beside the original. 2026-12-04.
##
## Entry 76 is archer_fit_pooled_both.stan: ONE R and ONE cycle_length, a
## shared Beta start on [0, 24 h] with start_shape_cap 14, per-SERIES
## log10_total0 hierarchical over all 177 series, and ONE sd_iRBC for every
## series -- the only difference from entry 75, which keeps 27 trial x cohort
## error groups. n_c 768, adapt_delta 0.99, 8 pinned chains, 184 parameters.
##
## The original failed at max R-hat 15.474 with chain 1 sitting 146 log units
## below the other seven, and the worst R-hat on logit_cl.
##
## PRE-REGISTERED, written into TODO.md before the job ran: ONE reseed,
## reported either way. If a chain again lands in a second mode, that is the
## posterior's geometry and the single-sd_iRBC variant is not usable -- in
## which case entry 75's 27 error groups stand as the error model UNTESTED
## against the alternative, not preferred over it, and must be written up
## that way.
##
##   Rscript --vanilla _scripts/read-reseed76.R > _data/read-reseed76-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 165)
D <- "_data/"
CFG <- c(orig = "pb_t0series_sd1_nc768-pinned",
         seed = "pb_t0series_sd1_nc768-pinned-s20261203",
         e75  = "pb_t0series_sd27_nc768-pinned")
fp <- function(c) sprintf("%swock-fit-%s.rds", D, c)
stopifnot(all(file.exists(fp(CFG))))
F <- lapply(CFG, \(c) readRDS(fp(c)))
rh_max <- function(f) { s <- summary(f)$summary; max(s[is.finite(s[, "Rhat"]), "Rhat"]) }
LAB <- c(orig = "76 original", seed = "76 reseed", e75 = "75 (27 sd groups)")

cat("1. THE GATE. max R-hat over all monitored quantities, which must be\n")
cat("   below 1.05; the smallest effective sample size over the same, out of\n")
cat("   8000 post-warmup draws; divergent transitions; and the longest\n")
cat("   chain's warmup plus sampling, hours. Entry 75 is the sibling that\n")
cat("   differs only in having 27 error groups instead of one.\n\n")
cat("   run                 max R-hat        ESS min   divergent/draws   wall (h)\n")
for (k in names(CFG)) {
    f <- F[[k]]; s <- summary(f)$summary; sp <- get_sampler_params(f, inc_warmup = FALSE)
    cat(sprintf("   %-18s %8.3f %s   %6.0f      %5d/%5d     %6.2f\n", LAB[[k]],
                rh_max(f), if (rh_max(f) < 1.05) "PASS" else "FAIL",
                min(s[, "n_eff"], na.rm = TRUE),
                sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
                sum(vapply(sp, nrow, 1L)),
                max(rowSums(get_elapsed_time(f))) / 3600))
}

cat("\n2. WHERE THE WORST R-hat SITS: the six monitored quantities with the\n")
cat("   largest R-hat, named.\n\n")
for (k in names(CFG)) {
    s <- summary(F[[k]])$summary; rh <- s[, "Rhat"]; rh <- rh[is.finite(rh)]
    o <- head(sort(rh, decreasing = TRUE), 6)
    cat(sprintf("   %-18s %s\n", LAB[[k]], paste(sprintf("%s %.3f", names(o), o), collapse = "  ")))
}

cat("\n3. PER-CHAIN DETAIL. For each of the 8 chains: the posterior mean of\n")
cat("   lp__ over its own post-warmup draws, and the chain's own posterior\n")
cat("   mean cycle_length and R. A chain in a second mode shows as an lp__\n")
cat("   far below the others with parameters to match.\n\n")
for (k in names(CFG)) {
    f <- F[[k]]
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cl <- apply(extract(f, "cycle_length", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    rr <- apply(extract(f, "R", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cat(sprintf("   %s:\n      chain       lp__   cycle_length       R\n", LAB[[k]]))
    for (j in seq_along(lp))
        cat(sprintf("        %d    %8.1f       %7.3f  %6.2f\n", j, lp[j], cl[j], rr[j]))
    cat(sprintf("      lp__ gap best to worst: %.1f log units\n\n", max(lp) - min(lp)))
}

cat("4. THE ESTIMATES, for runs that pass the gate only. Posterior mean and\n")
cat("   2.5-97.5%% quantiles of the single cycle_length (hours) and the\n")
cat("   single R; then sd_iRBC, which is one value in entry 76 and 27 in\n")
cat("   entry 75 (mean over groups shown). Wockner et al.'s sine-wave fit\n")
cat("   gives 38.8 h; Garg et al.'s 3-D burst size for 3D7 is 22.\n\n")
cat("   run                 gate    cycle_length                R                      sd_iRBC\n")
for (k in names(CFG)) {
    f <- F[[k]]
    cl <- rowMeans(as.matrix(f, pars = "cycle_length")); rr <- rowMeans(as.matrix(f, pars = "R"))
    sdv <- colMeans(as.matrix(f, pars = "sd_iRBC"))
    cat(sprintf("   %-18s %-5s  %6.3f [%6.3f,%6.3f]   %6.2f [%6.2f,%6.2f]   %6.3f over %2d group(s)\n",
                LAB[[k]], if (rh_max(f) < 1.05) "PASS" else "FAIL",
                mean(cl), quantile(cl, 0.025), quantile(cl, 0.975),
                mean(rr), quantile(rr, 0.025), quantile(rr, 0.975),
                mean(sdv), length(sdv)))
}

cat("\n5. PREDICTION, leave-one-observation-out PSIS-LOO over the same 1130\n")
cat("   observations. Shown for ALL runs; a comparison involving a FAIL is\n")
cat("   not reportable. Pareto k counts are given because 177 per-series\n")
cat("   intercepts over 4-8 observations each is where PSIS breaks.\n\n")
cat("   run                 gate    elpd_loo        se     p_loo   k>0.7   max k\n")
for (k in names(CFG)) {
    p <- sprintf("%swock-fit-LOO-%s.rds", D, CFG[[k]]); if (!file.exists(p)) next
    l <- readRDS(p)$observation; kk <- l$diagnostics$pareto_k
    cat(sprintf("   %-18s %-5s %9.1f  %8.1f  %8.1f   %5d  %6.2f\n", LAB[[k]],
                if (rh_max(F[[k]]) < 1.05) "PASS" else "FAIL",
                l$estimates["elpd_loo", "Estimate"], l$estimates["elpd_loo", "SE"],
                l$estimates["p_loo", "Estimate"], sum(kk > 0.7), max(kk)))
}

cat("\n6. THE PRE-REGISTERED VERDICT.\n\n")
fs <- F$seed
rhs <- rh_max(fs)
lp <- apply(extract(fs, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
gap <- max(lp) - min(lp); nout <- sum(lp < max(lp) - 20)
if (rhs < 1.05) {
    cat("   The reseed PASSES the gate. The original's failure was the starting\n")
    cat("   values, not the geometry, and the single-sd_iRBC model is usable.\n")
    cat("   The 27-vs-1 error-structure question can now be decided on elpd.\n")
} else if (nout > 0) {
    cat(sprintf("   The reseed FAILS the gate (max R-hat %.3f) and %d of 8 chains sit\n", rhs, nout))
    cat(sprintf("   more than 20 log units below the best (gap %.1f). As pre-registered,\n", gap))
    cat("   that is the posterior's geometry and the SINGLE-sd_iRBC VARIANT IS NOT\n")
    cat("   USABLE. Entry 75's 27 trial x cohort error groups therefore stand as\n")
    cat("   the error model UNTESTED against the alternative, not preferred over\n")
    cat("   it, and must be written up that way.\n")
} else {
    cat(sprintf("   The reseed FAILS the gate (max R-hat %.3f) but no chain is far below\n", rhs))
    cat("   the others, so the failure has moved and the pre-registered reading\n")
    cat("   does not apply as written.\n")
}
cat("\nDONE\n")
