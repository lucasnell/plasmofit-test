## Read entries 75 and 76, the per-SERIES inoculum fits (SLURM 35545),
## against entry 71 and against every other fit in the project that passes
## the convergence gate. 2026-12-03.
##
## WHAT THEY ARE. archer_fit_pooled_both.stan: ONE R and ONE cycle_length for
## all 177 series, a shared Beta start on [0, 24 h] with start_shape_cap 14,
## n_c 768, adapt_delta 0.99, 8 pinned chains. Every series has its own
## log10_total0, drawn from one distribution whose mean (delta_total0) and sd
## (sigma_total0) are both estimated -- anchor_log10_total0 = 0 for every
## group turns archer_fit's anchor branch into exactly that, with
## sd_bs_total0 = 1. 75 keeps the 27 trial x cohort error groups (210
## parameters); 76 estimates ONE sd_iRBC for all 177 series (184).
##
## THE QUESTION, fixed before looking. Entries 69-72 converge but predict
## 43.2-52.7 elpd worse than entry 63 (se 11.8). Entry 71 is the closest
## comparison here: same shared windowed start, same pooled cycle_length,
## but n_c 384, per-trial R, and log10_total0 per grp_init unit rather than
## per series. Does giving each series its own inoculum close that gap, and
## does the observation error shrink when it does? The 27-vs-1 contrast
## between 75 and 76 asks whether the trial x cohort error structure still
## earns its place once per-series intercepts exist.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-t0series.R > _data/read-t0series-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 170)
D <- "_data/"

FITS <- data.frame(
    entry = c(75, 76, 71, 70, 72, 69, 54, 63),
    cfg = c("pb_t0series_sd27_nc768-pinned", "pb_t0series_sd1_nc768-pinned",
            "pcl_startw24_ad99_nc384_t-pinned", "pcl_startw18_ad99_nc384_t-pinned",
            "pcl_startw27_ad99_nc384_t-pinned", "pcl_startw13_ad99_nc384_t-pinned",
            "np_wide_total0_nc384_t", "np_start13phase_ncp_ad99_nc384_t"),
    lab = c("75 pooled R+cl, per-series t0, 27 sd, n_c 768",
            "76 pooled R+cl, per-series t0,  1 sd, n_c 768",
            "71 pooled cl, 24 h window, n_c 384",
            "70 pooled cl, 18 h window, n_c 384",
            "72 pooled cl, 27 h window, n_c 384",
            "69 pooled cl, 13 h window, n_c 384",
            "54 per-unit wrapped Beta, whole cycle",
            "63 per-unit phase, 13 h window"),
    npar = c(210, 184, 59, 59, 59, 59, 99, 87),
    stringsAsFactors = FALSE)
fp <- function(c) sprintf("%swock-fit-%s.rds", D, c)
FITS <- FITS[file.exists(fp(FITS$cfg)), ]
NEW <- c("75", "76")

rh_max <- function(f) { s <- summary(f)$summary; max(s[is.finite(s[, "Rhat"]), "Rhat"]) }

cat("1. THE GATE for the two new fits. max R-hat is over all monitored\n")
cat("   quantities and must be below 1.05 for the fit to be a posterior at\n")
cat("   all; ESS min is the smallest effective sample size over the same;\n")
cat("   div is divergent transitions out of 8 chains x 1000 post-warmup\n")
cat("   draws; wall is the longest chain's warmup plus sampling, hours.\n")
cat("   Entry 71, the nearest converged comparison, is shown beneath.\n\n")
cat("   entry  n_par   max R-hat        ESS min   divergent/draws   wall (h)\n")
F <- list()
for (i in seq_len(nrow(FITS))) {
    e <- as.character(FITS$entry[i])
    if (!(e %in% c(NEW, "71"))) next
    f <- readRDS(fp(FITS$cfg[i])); F[[e]] <- f
    s <- summary(f)$summary; sp <- get_sampler_params(f, inc_warmup = FALSE)
    cat(sprintf("    %-3s    %4d   %7.3f %s   %6.0f      %5d/%5d     %6.2f\n",
                e, FITS$npar[i], rh_max(f), if (rh_max(f) < 1.05) "PASS" else "FAIL",
                min(s[, "n_eff"], na.rm = TRUE),
                sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
                sum(vapply(sp, nrow, 1L)),
                max(rowSums(get_elapsed_time(f))) / 3600))
}

cat("\n2. WHERE THE WORST R-hat SITS, new fits only: the six monitored\n")
cat("   quantities with the largest R-hat, named.\n\n")
for (e in NEW) {
    s <- summary(F[[e]])$summary; rh <- s[, "Rhat"]; rh <- rh[is.finite(rh)]
    o <- head(sort(rh, decreasing = TRUE), 6)
    cat(sprintf("   entry %s: %s\n", e, paste(sprintf("%s %.3f", names(o), o), collapse = "  ")))
}

cat("\n3. PER-CHAIN lp__, new fits only. Posterior mean of the log density in\n")
cat("   each of the 8 chains, post-warmup, and the best-to-worst gap in log\n")
cat("   units. A large gap with the rest clustered is one stuck chain.\n\n")
for (e in NEW) {
    lp <- apply(extract(F[[e]], "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cat(sprintf("   entry %s: %s | gap %6.1f\n", e,
                paste(sprintf("%8.1f", lp), collapse = " "), max(lp) - min(lp)))
}

cat("\n4. THE PARAMETERS THESE MODELS HAVE AND ENTRY 71 DOES NOT. Posterior\n")
cat("   mean, sd and 2.5-97.5%% quantiles over the 8000 post-warmup draws.\n")
cat("   delta_total0 is the common mean of the 177 series inoculum sizes on\n")
cat("   the log10 scale (the anchor is 0, so it IS the grand mean);\n")
cat("   sigma_total0 is the between-series sd the hierarchy estimates, whose\n")
cat("   prior is half-normal(0, 1). `spread of the 177` is the sd ACROSS the\n")
cat("   177 posterior means, which is the realised spread rather than the\n")
cat("   hyperparameter.\n\n")
cat("   entry   delta_total0              sigma_total0            spread of the 177   range of the 177\n")
for (e in NEW) {
    s <- summary(F[[e]])$summary
    t0 <- colMeans(as.matrix(F[[e]], pars = "log10_total0"))
    cat(sprintf("    %s    %6.3f (%5.3f) [%6.3f,%6.3f]   %5.3f (%5.3f) [%5.3f,%5.3f]      %5.3f            %6.2f to %6.2f\n",
                e, s["delta_total0[1]", "mean"], s["delta_total0[1]", "sd"],
                s["delta_total0[1]", "2.5%"], s["delta_total0[1]", "97.5%"],
                s["sigma_total0[1]", "mean"], s["sigma_total0[1]", "sd"],
                s["sigma_total0[1]", "2.5%"], s["sigma_total0[1]", "97.5%"],
                sd(t0), min(t0), max(t0)))
}
cat("\n   Entry 71 for scale: its 14 per-unit log10_total0 posterior means span\n")
t71 <- colMeans(as.matrix(F[["71"]], pars = "log10_total0"))
cat(sprintf("   %6.3f to %6.3f, sd across units %5.3f, with no hierarchy over them\n",
            min(t71), max(t71), sd(t71)))

cat("\n5. DOES THE OBSERVATION ERROR SHRINK? sd_iRBC is the measurement error\n")
cat("   on log10(iRBC + 1). Cells: posterior mean over draws for each error\n")
cat("   group, then summarised over groups. Entry 75 and entry 71 both have\n")
cat("   27 trial x cohort groups, so they are directly comparable; entry 76\n")
cat("   has one. If per-series inoculum parameters absorb between-series\n")
cat("   level differences that sd_iRBC was previously carrying, 75 should sit\n")
cat("   below 71.\n\n")
cat("   entry   groups   mean over groups   min      max\n")
for (e in c("75", "76", "71")) {
    sdv <- colMeans(as.matrix(F[[e]], pars = "sd_iRBC"))
    cat(sprintf("    %-3s      %3d        %6.3f        %6.3f   %6.3f\n",
                e, length(sdv), mean(sdv), min(sdv), max(sdv)))
}

cat("\n6. CYCLE LENGTH AND BURST SIZE. cycle_length is a single value in 75,\n")
cat("   76 and 71 (broadcast to 13 trials); R is single in 75 and 76 and\n")
cat("   per-trial in 71. Cells: posterior mean and 2.5-97.5%% quantiles of\n")
cat("   the draw-wise mean, hours for cycle_length. Wockner et al.'s\n")
cat("   sine-wave fit on these data gives 38.8 h (95%% CI 38.3-39.2).\n\n")
cat("   entry   cycle_length                      R\n")
for (e in c("75", "76", "71")) {
    cl <- rowMeans(as.matrix(F[[e]], pars = "cycle_length"))
    rr <- rowMeans(as.matrix(F[[e]], pars = "R"))
    cat(sprintf("    %-3s    %6.3f [%6.3f, %6.3f]        %6.3f [%6.3f, %6.3f]\n",
                e, mean(cl), quantile(cl, 0.025), quantile(cl, 0.975),
                mean(rr), quantile(rr, 0.025), quantile(rr, 0.975)))
}

cat("\n7. IS THE WINDOW STILL BINDING? Posterior mean +/- sd of the two shared\n")
cat("   Beta shapes on [0, 24 h], cap 14, then the sd of the STARTING AGES\n")
cat("   they imply, computed per draw as w*sqrt(ab/((a+b)^2(a+b+1))) and\n")
cat("   averaged over draws. A uniform start on 24 h would give 6.93 h.\n")
cat("   Every windowed fit so far has reported 3.2-3.7 h whatever the window.\n\n")
cat("   entry   n_c    start_alpha        start_beta       sd of ages   %% of widest\n")
for (e in c("75", "76", "71")) {
    A <- as.matrix(F[[e]], pars = "start_alpha")[, 1]
    B <- as.matrix(F[[e]], pars = "start_beta")[, 1]
    sa <- 24 * sqrt(A * B / ((A + B)^2 * (A + B + 1)))
    cat(sprintf("    %-3s   %4d   %6.3f +/- %5.3f   %6.3f +/- %5.3f    %5.2f h       %5.1f%%\n",
                e, if (e == "71") 384 else 768, mean(A), sd(A), mean(B), sd(B),
                mean(sa), 100 * mean(sa) / (24 / sqrt(12))))
}

cat("\n8. PREDICTION across every fit in the project that PASSES the gate.\n")
cat("   Leave-one-observation-out PSIS-LOO over the same 1130 observations,\n")
cat("   paired. elpd_diff is relative to the best row and more negative is\n")
cat("   worse; a gap inside about two se_diff is not a separation. n_par is\n")
cat("   degrees of freedom in the Stan parameters block, a unit_vector[2]\n")
cat("   counted once (_scripts/par-count.R). p_loo is the effective number\n")
cat("   of parameters; read it against n_par.\n\n")
L <- list(); NP <- c()
for (i in seq_len(nrow(FITS))) {
    e <- as.character(FITS$entry[i])
    f <- if (!is.null(F[[e]])) F[[e]] else readRDS(fp(FITS$cfg[i]))
    if (rh_max(f) >= 1.05) { f <- NULL; next }
    p <- sprintf("%swock-fit-LOO-%s.rds", D, FITS$cfg[i])
    if (!file.exists(p)) { f <- NULL; next }
    nm <- FITS$lab[i]; L[[nm]] <- readRDS(p)$observation; NP[nm] <- FITS$npar[i]
    if (!(e %in% c(NEW, "71"))) { f <- NULL; gc(FALSE) }
}
cmp <- as.data.frame(loo_compare(L))
nm <- if ("model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
stopifnot(length(nm) == nrow(cmp), all(nm %in% names(L)))
cat("   fit                                              n_par   elpd_diff    se_diff      elpd_loo        se     p_loo\n")
for (j in seq_along(nm))
    cat(sprintf("   %-46s  %4d  %10.1f %10.1f  %12.1f  %8.1f  %8.1f\n", nm[j], NP[nm[j]],
                cmp$elpd_diff[j], cmp$se_diff[j],
                L[[nm[j]]]$estimates["elpd_loo", "Estimate"],
                L[[nm[j]]]$estimates["elpd_loo", "SE"],
                L[[nm[j]]]$estimates["p_loo", "Estimate"]))

cat("\n9. SAMPLER COST. leapfrog/iter is the mean gradient evaluations per\n")
cat("   post-warmup iteration over 8 chains; `at max` the percent of those\n")
cat("   iterations at max_treedepth = 12; stepsize the mean adapted step;\n")
cat("   warmup and sample the longest chain's hours; ms/grad that chain's\n")
cat("   sampling seconds over its own post-warmup leapfrog count.\n\n")
cat("   entry  leapfrog/iter  treedepth  at max   stepsize   warmup(h)  sample(h)  ms/grad\n")
for (e in c("75", "76", "71")) {
    sp <- get_sampler_params(F[[e]], inc_warmup = FALSE)
    nlf <- vapply(sp, \(x) sum(x[, "n_leapfrog__"]), 1)
    et <- get_elapsed_time(F[[e]]); k <- which.max(rowSums(et))
    cat(sprintf("    %-3s     %8.0f      %5.1f   %5.1f%%   %8.4f    %7.2f    %7.2f   %6.1f\n",
                e, mean(nlf) / nrow(sp[[1]]),
                mean(unlist(lapply(sp, \(x) x[, "treedepth__"]))),
                100 * mean(unlist(lapply(sp, \(x) x[, "treedepth__"])) >= 12),
                mean(vapply(sp, \(x) mean(x[, "stepsize__"]), 1)),
                et[k, "warmup"] / 3600, et[k, "sample"] / 3600,
                1000 * et[k, "sample"] / nlf[k]))
}
cat("\n10. PARETO k. With 177 per-series intercepts and only 4-8 observations\n")
cat("    per series, leaving one observation out is a large perturbation and\n")
cat("    PSIS can fail, which would make section 8 unreportable. Cells:\n")
cat("    counts of the 1130 pointwise k by the usual bands, and the largest.\n")
cat("    k above 0.7 means that point\'s elpd contribution is unreliable.\n\n")
cat("    entry   k<=0.5   0.5-0.7   0.7-1   k>1    max k\n")
for (i in seq_len(nrow(FITS))) {
    e <- as.character(FITS$entry[i])
    p <- sprintf("%swock-fit-LOO-%s.rds", D, FITS$cfg[i]); if (!file.exists(p)) next
    k <- readRDS(p)$observation$diagnostics$pareto_k
    cat(sprintf("     %-3s    %5d    %6d   %5d  %4d   %6.2f\n", e,
                sum(k <= 0.5), sum(k > 0.5 & k <= 0.7), sum(k > 0.7 & k <= 1),
                sum(k > 1), max(k)))
}

cat("\n11. WHERE THE 177 INOCULUM SIZES VARY: within grp_init units, or\n")
cat("    between them? Entry 75\'s 177 posterior mean log10_total0 split by\n")
cat("    the same 14-unit grouping entry 71 uses for its own log10_total0.\n")
cat("    Cells: sd of the 14 unit means; the pooled within-unit sd; and the\n")
cat("    share of total variance that is within. A large within share means\n")
cat("    the per-series freedom is capturing variation no grp_init-level\n")
cat("    parameter could represent, which is the mechanism by which it could\n")
cat("    earn its elpd.\n\n")
d71 <- readRDS(sprintf("%swock-data-pcl_startw24_ad99_nc384_t-pinned.rds", D))
t0 <- colMeans(as.matrix(F[["75"]], pars = "log10_total0"))
stopifnot(length(t0) == d71$n_ts)
g <- d71$grp_init
bm <- tapply(t0, g, mean)
wv <- mean(tapply(t0, g, \(x) if (length(x) > 1) var(x) else NA), na.rm = TRUE)
cat(sprintf("    between-unit sd %5.3f over %d units; within-unit sd %5.3f;\n",
            sd(bm), length(bm), sqrt(wv)))
cat(sprintf("    within share of variance %4.1f%%; series per unit %d to %d\n",
            100 * wv / (wv + var(bm)), min(table(g)), max(table(g))))

cat("\n12. SLOWEST-MIXING PARAMETERS of entry 75, out of 8000 post-warmup\n")
cat("    draws: the six smallest effective sample sizes, with their R-hat.\n\n")
s75 <- summary(F[["75"]])$summary; o <- head(sort(s75[, "n_eff"]), 6)
for (n in names(o))
    cat(sprintf("    %-18s n_eff %6.0f   R-hat %5.3f\n", n, s75[n, "n_eff"], s75[n, "Rhat"]))

cat("\nDONE\n")
