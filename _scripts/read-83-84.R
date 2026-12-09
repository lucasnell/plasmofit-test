## THE PER-COHORT START LOCATION, READ. SLURM 35753, both tasks finished
## 2026-12-08/09. 2026-12-09, Lucas: "all jobs finished".
##
## THE LADDER. Three fits, each entry 78 with ONE thing changed, the
## starting age distribution. Everything else is identical: pooled_both,
## `n_c` 768, per-series hierarchical `log10_total0`, 13 trial error
## groups, [0, 24 h] window, `start_shape_cap` 14, adapt_delta 0.99,
## max_treedepth 12, 8 pinned chains.
##
##   78  pb_t0series_sd13_nc768  start_dist 1, start_alpha and start_beta
##                               flat on [1, 14]           196 dof, 14 traj
##   83  pb_start1_sd13_nc768    start_dist 5, grp_start one group,
##                               location POOLED           196 dof, 14 traj
##   84  pb_start27_sd13_nc768   start_dist 5, grp_start trial x cohort,
##                               27 groups                 224 dof, 27 traj
##
## so 78 -> 83 is the parameterisation and `start_alpha` freed below 1, and
## 83 -> 84 is the hierarchy. `sigma_start_m` is the estimand and is on the
## LOGIT scale; section 4 converts it to hours, which is the only scale it
## should ever be quoted on.
##
## THE GATE is max R-hat < 1.05 over every monitored quantity. A fit that
## fails it is not a posterior and its numbers are diagnostic only; this
## script says so per fit rather than quietly reporting means.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-83-84.R > _data/read-83-84-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(posterior); library(loo)})
options(width = 175)

ENT <- list(list(e = "78", cfg = "pb_t0series_sd13_nc768",
                 what = "start_dist 1, shared Beta, start_alpha >= 1"),
            list(e = "83", cfg = "pb_start1_sd13_nc768",
                 what = "start_dist 5, location POOLED, start_alpha free"),
            list(e = "84", cfg = "pb_start27_sd13_nc768",
                 what = "start_dist 5, location per trial x cohort (27)"))
WIN <- 24

cat("THE PER-COHORT START LOCATION: ENTRIES 78, 83 AND 84\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/read-83-84.R\n", sep = "")
cat(strrep("=", 160), "\n\n")

F <- list(); D <- list(); L <- list()
for (z in ENT) {
    p <- sprintf("_data/wock-fit-%s-pinned.rds", z$cfg)
    if (!file.exists(p)) { cat("missing:", p, "\n"); next }
    F[[z$e]] <- readRDS(p)
    D[[z$e]] <- readRDS(sprintf("_data/wock-data-%s-pinned.rds", z$cfg))
    lp <- sprintf("_data/wock-fit-LOO-%s-pinned.rds", z$cfg)
    if (file.exists(lp)) L[[z$e]] <- readRDS(lp)
}

## ------------------------------------------------------------ 1. the gate
cat("1. THE GATE, AND WHAT THE SAMPLER DID. Cells: max R-hat over every\n")
cat("   monitored quantity (gate < 1.05) and P/F against it; the smallest\n")
cat("   bulk ESS over the same; divergent transitions out of 8000 retained\n")
cat("   draws; the spread of mean lp__ across the 8 chains, which separates\n")
cat("   one stuck chain from a general failure; and the wall time of the\n")
cat("   slowest chain in hours.\n\n")
cat("   entry  what                                              max R-hat      min ESS   divergent   lp__ spread   slowest chain (h)\n")
GATE <- c()
for (z in ENT) {
    f <- F[[z$e]]; if (is.null(f)) next
    s <- summary(f)$summary; ok <- is.finite(s[, "Rhat"])
    rh <- max(s[ok, "Rhat"]); GATE[z$e] <- rh
    lpc <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    et <- get_elapsed_time(f)
    cat(sprintf("    %-3s   %-48s %9.3f %s %12.0f %11d %13.1f %19.2f\n",
                z$e, z$what, rh, if (rh < 1.05) "P" else "F",
                min(s[ok, "n_eff"], na.rm = TRUE),
                sum(get_divergent_iterations(f)), diff(range(lpc)),
                max(rowSums(et)) / 3600))
}
cat("\n   NOTE. Entries 83 and 84 both exited 1 and show FAILED in sacct, but\n")
cat("   the fit, the data list and the LOO all wrote. The failure is in the\n")
cat("   RES step AFTER them: `start_pars_for()` in the driver did not list\n")
cat("   start_dist 5's mu_start_m, so unconstrain_pars() rejected the draw.\n")
cat("   Fixed 2026-12-09. Nothing in this file depends on the RES file.\n")

## ------------------------------------------------- 2. the headline numbers
cat("\n2. CYCLE LENGTH AND R, ALL CHAINS. Cells: posterior mean with its 95%\n")
cat("   interval over every retained draw, failed chains included, which is\n")
cat("   why 83 and 84's intervals are so wide. Section 3 and\n")
cat("   `_scripts/diagnose-83-84.R` give the good-mode values. Cells: `cycle_length` is a single pooled value in\n")
cat("   this model family (pooled_both), as is `R`, so these are scalars\n")
cat("   and not means over groups. Wockner et al.'s sine-wave fit on these\n")
cat("   data gives 38.8 h (95% CI 38.3-39.2).\n\n")
cat("   entry   cycle_length (h)        95%% interval          R            95%% interval\n")
for (z in ENT) {
    f <- F[[z$e]]; if (is.null(f)) next
    g <- function(q) as.vector(extract(f, q, permuted = FALSE))
    cl <- g("cycle_length"); R <- g("R")
    cat(sprintf("    %-3s %14.3f %12.3f - %-8.3f %10.3f %8.3f - %-8.3f%s\n",
                z$e, mean(cl), quantile(cl, .025), quantile(cl, .975),
                mean(R), quantile(R, .025), quantile(R, .975),
                if (GATE[[z$e]] >= 1.05) "   <-- FAILED THE GATE, diagnostic only" else ""))
}

## ------------------------------------------------------- 3. the start shapes
cat("\n3. THE START ITSELF, ON THE GOOD-MODE CHAINS. Entries 83 and 84 each\n")
cat("   have chains that fell off the model (see\n")
cat("   `_scripts/diagnose-83-84.R`), and pooling them makes the start look\n")
cat("   like nothing either mode holds, so this section uses the chains\n")
cat("   within 20 lp units of the best. Entry 78 uses all 8, its lp__\n")
cat("   spread being 1.1. Cells: posterior mean of the Beta shapes; the\n")
cat("   mean starting age in hours and the sd of starting ages in hours,\n")
cat("   both computed PER DRAW from that draw's shapes and then averaged,\n")
cat("   not from the mean shapes; for entry 84 the shapes differ by group,\n")
cat("   so its row is the mean over the 27 groups. The last column is the\n")
cat("   largest sd an a >= 1 Beta could have at that mean on a 24 h window,\n")
cat("   mean*sqrt((24-mean)/(24+mean)): a fitted sd above it is a start\n")
cat("   entry 78 could not have represented at any shapes.\n\n")
bmean <- function(a, b) WIN * a / (a + b)
bsd <- function(a, b) WIN * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
goodchains <- function(f) {
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    which(lp >= max(lp) - 20)
}
cat("   entry  chains   start_a   start_b   mean age (h)    sd of ages (h)   a>=1 ceiling (h)   over?\n")
for (z in ENT) {
    f <- F[[z$e]]; if (is.null(f)) next
    g <- goodchains(f)
    if (z$e == "78") {
        a <- as.vector(extract(f, "start_alpha", permuted = FALSE)[, g, 1])
        b <- as.vector(extract(f, "start_beta", permuted = FALSE)[, g, 1])
    } else {
        aa <- extract(f, "start_a", permuted = FALSE)[, g, , drop = FALSE]
        bb <- extract(f, "start_b", permuted = FALSE)[, g, , drop = FALSE]
        a <- as.vector(apply(aa, c(1, 2), mean)); b <- as.vector(apply(bb, c(1, 2), mean))
    }
    mu <- mean(bmean(a, b)); sdv <- mean(bsd(a, b))
    cap <- mu * sqrt((WIN - mu) / (WIN + mu))
    cat(sprintf("    %-3s %7d %9.4f %9.4f %14.4f %17.4f %18.4f   %s\n",
                z$e, length(g), mean(a), mean(b), mu, sdv, cap,
                if (sdv > cap) "YES" else "no"))
}

## ------------------------------------- 4. the estimand, converted to hours
cat("\n4. THE ESTIMAND: IS THERE A PER-COHORT SHIFT? `sigma_start_m` is the\n")
cat("   between-group sd of logit(mean age / 24 h) and is not interpretable\n")
cat("   as it stands. Cells: its posterior mean and 95% interval on the\n")
cat("   logit scale; then, computed PER DRAW, the sd in HOURS of that\n")
cat("   draw's 27 group means `start_mean_h`, summarised the same way. A\n")
cat("   lower interval bound near zero in hours is the answer that these\n")
cat("   data do not resolve a per-cohort shift. GOOD-MODE CHAINS ONLY, as\n")
cat("   in section 3; `_scripts/diagnose-83-84.R` section 5 sets the same\n")
cat("   numbers against what the PRIOR alone would give, which is the\n")
cat("   comparison that decides whether the data said anything.\n\n")
f <- F[["84"]]
if (!is.null(f)) {
    g <- goodchains(f)
    sg <- as.vector(extract(f, "sigma_start_m", permuted = FALSE)[, g, 1])
    mh <- extract(f, "start_mean_h", permuted = FALSE)[, g, , drop = FALSE]
    nG <- dim(mh)[3]
    sd_h <- apply(matrix(aperm(mh, c(3, 1, 2)), nrow = nG), 2, sd)
    rng_h <- apply(matrix(aperm(mh, c(3, 1, 2)), nrow = nG), 2, \(v) diff(range(v)))
    q <- function(v) sprintf("%8.4f  [%7.4f, %7.4f]", mean(v), quantile(v, .025), quantile(v, .975))
    cat(sprintf("   sigma_start_m, logit scale          %s\n", q(sg)))
    cat(sprintf("   sd of the %d group means, HOURS      %s\n", nG, q(sd_h)))
    cat(sprintf("   full range of the %d group means, h  %s\n", nG, q(rng_h)))
    cat(sprintf("\n   For scale: the fitted sd of starting ages WITHIN a cohort is\n"))
    aa <- extract(f, "start_a", permuted = FALSE)[, g, , drop = FALSE]
    bb <- extract(f, "start_b", permuted = FALSE)[, g, , drop = FALSE]
    cat(sprintf("   about %.2f h, so a between-cohort sd of %.2f h is %.1f%% of it.\n",
                mean(bsd(as.vector(aa), as.vector(bb))), mean(sd_h),
                100 * mean(sd_h) / mean(bsd(as.vector(aa), as.vector(bb)))))

    cat("\n   THE 27 GROUPS. Cells: each group's posterior mean starting age in\n")
    cat("   hours with its 95% interval, and its posterior sd, sorted by mean.\n")
    cat("   Overlapping intervals across groups are the visual form of the\n")
    cat("   same question.\n\n")
    gm <- apply(mh, 3, mean); glo <- apply(mh, 3, quantile, .025)
    ghi <- apply(mh, 3, quantile, .975); gsd <- apply(mh, 3, sd)
    lv <- attr(D[["84"]], "levels")
    nmv <- if (!is.null(lv) && !is.null(lv[["obs_error"]])) lv[["obs_error"]] else
           paste("group", seq_len(nG))
    o <- order(gm)
    cat("   group                       mean (h)     95% interval      post sd (h)\n")
    for (i in o)
        cat(sprintf("   %-24s %10.3f  %7.3f - %-7.3f %11.3f\n",
                    nmv[i], gm[i], glo[i], ghi[i], gsd[i]))
}

## ---------------------------------------------------------- 5. prediction
cat("\n5. PREDICTION. Cells: elpd_loo with its standard error, and p_loo\n")
cat("   against the fit's degrees of freedom; then each fit's difference\n")
cat("   from entry 78 with the standard error OF THE PAIRED DIFFERENCE,\n")
cat("   which is what a comparison is read on. Positive favours the row.\n")
cat("   The two contrasts to read are 78 -> 83, the parameterisation and\n")
cat("   the freed bound, and 83 -> 84, the hierarchy.\n\n")
DOF <- c("78" = 196, "83" = 196, "84" = 224)
getll <- function(e) {
    f <- F[[e]]; ll <- extract(f, "log_lik", permuted = FALSE)
    matrix(ll, nrow = prod(dim(ll)[1:2]), ncol = dim(ll)[3])
}
LL <- list(); LO <- list()
for (z in ENT) if (!is.null(F[[z$e]])) {
    LL[[z$e]] <- getll(z$e)
    LO[[z$e]] <- loo::loo(LL[[z$e]], r_eff = loo::relative_eff(exp(LL[[z$e]]),
                          chain_id = rep(1:dim(extract(F[[z$e]], "log_lik",
                                permuted = FALSE))[2],
                                each = dim(extract(F[[z$e]], "log_lik",
                                permuted = FALSE))[1])))
}
cat("   entry   elpd_loo        se     p_loo    dof    bad k (>0.7)\n")
for (z in ENT) {
    o <- LO[[z$e]]; if (is.null(o)) next
    k <- sum(o$diagnostics$pareto_k > 0.7)
    cat(sprintf("    %-3s %10.1f %9.1f %9.1f %6d %12d\n", z$e,
                o$estimates["elpd_loo", 1], o$estimates["elpd_loo", 2],
                o$estimates["p_loo", 1], DOF[[z$e]], k))
}
cat("\n   PAIRED DIFFERENCES.\n")
pair <- function(a, b) {
    d <- LO[[a]]$pointwise[, "elpd_loo"] - LO[[b]]$pointwise[, "elpd_loo"]
    c(sum(d), sqrt(length(d)) * sd(d))
}
for (p in list(c("83", "78"), c("84", "78"), c("84", "83"))) {
    if (is.null(LO[[p[1]]]) || is.null(LO[[p[2]]])) next
    v <- pair(p[1], p[2])
    cat(sprintf("   %s minus %s: %+9.2f elpd (se %.2f), %.1f se%s\n",
                p[1], p[2], v[1], v[2], abs(v[1]) / v[2],
                if (abs(v[1]) < 2 * v[2]) "   -- inside 2 se, not a difference" else ""))
}
cat("\n   THESE POOL EVERY CHAIN, failed ones included, so for 83 and 84 they\n")
cat("   score a mixture of modes and are NOT the comparison to read.\n")
cat("   `_scripts/diagnose-83-84.R` section 4 recomputes them on the\n")
cat("   good-mode chains and reverses the sign of every contrast.\n")
cat("\n   CAVEAT ON p_loo AND PARETO k. These are hierarchical models fitted\n")
cat("   to 1130 observations in 177 series, and leave-one-OBSERVATION-out\n")
cat("   is not leave-one-series-out. A p_loo near or above the dof, or many\n")
cat("   high k, means the pointwise approximation is straining and the\n")
cat("   comparison is weaker than its standard error suggests.\n")

cat("\nDONE\n")
