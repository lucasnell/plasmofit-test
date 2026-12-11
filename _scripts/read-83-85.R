## THE PER-COHORT START LOCATION, RESEEDED AND READ. SLURM 35767, three
## tasks, submitted 2026-12-10, all three finished 2026-12-10. 2026-12-11,
## Lucas: "jobs finished".
##
## This supersedes `_scripts/read-83-84.R`, which read the 2026-12-08/09
## fits of entries 83 and 84 (suffix `-pinned`). BOTH OF THOSE FAILED THE
## GATE at max R-hat 9.552 and 20.956 with 980 and 1000 divergences, so
## every number in that file was good-mode-chains-only and diagnostic. The
## fits read here are the reseeds (suffix `-pinned-s20261209`), started
## from the 8 validated inits built by `_scripts/make-init-83-85.R`
## through `_scripts/make-init-fn.R`, and they add entry 85.
##
## THE LADDER. Four fits, each entry 78 with ONE thing changed, the
## starting age distribution. Everything else is identical: pooled_both,
## `n_c` 768, per-series hierarchical `log10_total0`, 13 trial error
## groups, [0, 24 h] window, `start_shape_cap` 14, adapt_delta 0.99,
## max_treedepth 12, 8 pinned chains.
##
##   78  pb_t0series_sd13_nc768  start_dist 1, start_alpha and start_beta
##                               flat on [1, 14]           196 dof, 14 traj
##   83  pb_start1_sd13_nc768    start_dist 5, grp_start one group,
##                               location POOLED           196 dof, 14 traj
##   85  pb_start13_sd13_nc768   start_dist 5, grp_start trial,
##                               13 groups                 210 dof
##   84  pb_start27_sd13_nc768   start_dist 5, grp_start trial x cohort,
##                               27 groups                 224 dof, 27 traj
##
## so 78 -> 83 is the parameterisation and `start_alpha` freed below 1,
## 83 -> 85 is the trial-level hierarchy, 85 -> 84 is the cohort split at
## 14 further parameters. `sigma_start_m` is the estimand and is on the
## LOGIT scale; section 4 converts it to hours, which is the only scale it
## should ever be quoted on.
##
## THE GATE is max R-hat < 1.05 over every monitored quantity. A fit that
## fails it is not a posterior and its numbers are diagnostic only; this
## script says so per fit rather than quietly reporting means.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-83-85.R > _data/read-83-85-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(posterior); library(loo)})
options(width = 175)

SUF <- "-pinned-s20261209"
ENT <- list(list(e = "78", cfg = "pb_t0series_sd13_nc768", suf = "-pinned",
                 dof = 196, lvl = NA,
                 what = "start_dist 1, shared Beta, start_alpha >= 1"),
            list(e = "83", cfg = "pb_start1_sd13_nc768", suf = SUF,
                 dof = 196, lvl = NA,
                 what = "start_dist 5, location POOLED, start_alpha free"),
            list(e = "85", cfg = "pb_start13_sd13_nc768", suf = SUF,
                 dof = 210, lvl = "trial",
                 what = "start_dist 5, location per trial (13)"),
            list(e = "84", cfg = "pb_start27_sd13_nc768", suf = SUF,
                 dof = 224, lvl = "obs_error",
                 what = "start_dist 5, location per trial x cohort (27)"))
WIN <- 24
ORD <- vapply(ENT, \(z) z$e, "")

cat("THE START LOCATION RESEEDED: ENTRIES 78, 83, 85 AND 84\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/read-83-85.R\n", sep = "")
cat(strrep("=", 160), "\n\n")

F <- list(); D <- list()
for (z in ENT) {
    p <- sprintf("_data/wock-fit-%s%s.rds", z$cfg, z$suf)
    if (!file.exists(p)) { cat("missing:", p, "\n"); next }
    F[[z$e]] <- readRDS(p)
    D[[z$e]] <- readRDS(sprintf("_data/wock-data-%s%s.rds", z$cfg, z$suf))
}

## ------------------------------------------------------------ 1. the gate
cat("1. THE GATE, AND WHAT THE SAMPLER DID. Cells: max R-hat over every\n")
cat("   monitored quantity (gate < 1.05) and P/F against it; the smallest\n")
cat("   bulk ESS over the same; divergent transitions out of the retained\n")
cat("   draws; the spread of mean lp__ across the 8 chains, which separates\n")
cat("   one stuck chain from a general failure; and the wall time of the\n")
cat("   slowest chain in hours. The last column is the SAME fit's max R-hat\n")
cat("   in the 2026-12-08/09 run that failed, for 83 and 84 only.\n\n")
PREV <- c("83" = 9.552, "84" = 20.956)
cat("   entry  what                                              max R-hat      min ESS   divergent   lp__ spread   slowest chain (h)   prev max R-hat\n")
GATE <- c(); LPSPREAD <- c()
for (z in ENT) {
    f <- F[[z$e]]; if (is.null(f)) next
    s <- summary(f)$summary; ok <- is.finite(s[, "Rhat"])
    rh <- max(s[ok, "Rhat"]); GATE[z$e] <- rh
    lpc <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    LPSPREAD[z$e] <- diff(range(lpc))
    et <- get_elapsed_time(f)
    cat(sprintf("    %-3s   %-48s %9.3f %s %12.0f %11d %13.1f %19.2f %16s\n",
                z$e, z$what, rh, if (rh < 1.05) "P" else "F",
                min(s[ok, "n_eff"], na.rm = TRUE),
                sum(get_divergent_iterations(f)), LPSPREAD[z$e],
                max(rowSums(et)) / 3600,
                if (!is.na(PREV[z$e])) sprintf("%.3f", PREV[z$e]) else "--"))
}
cat("\n   PER-CHAIN mean lp__, which is how the 2026-12-09 failures showed\n")
cat("   themselves (one or two chains 110 to 719 units below the rest).\n\n")
for (z in ENT) {
    f <- F[[z$e]]; if (is.null(f)) next
    lpc <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cat(sprintf("    %-3s  %s\n", z$e, paste(sprintf("%9.1f", lpc), collapse = " ")))
}

## ------------------------------------------------- 2. the headline numbers
cat("\n2. CYCLE LENGTH AND R, ALL CHAINS, no mode selection anywhere in this\n")
cat("   file. Cells: posterior mean with its 95% interval over all 8000\n")
cat("   retained draws. `cycle_length` is a single pooled value in this\n")
cat("   model family (pooled_both), as is `R`, so these are scalars and not\n")
cat("   means over groups; units are hours for `cycle_length` and\n")
cat("   dimensionless for `R`. Wockner et al.'s sine-wave fit on these data\n")
cat("   gives 38.8 h (95% CI 38.3-39.2).\n\n")
cat("   entry   cycle_length (h)        95% interval          R            95% interval\n")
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
cat("\n3. THE START ITSELF. Cells: posterior mean of the Beta shapes; the\n")
cat("   mean starting age in hours and the sd of starting ages in hours,\n")
cat("   both computed PER DRAW from that draw's shapes and then averaged,\n")
cat("   not from the mean shapes; where the shapes differ by group (85, 84)\n")
cat("   the row is the mean over those groups. The last column is the\n")
cat("   largest sd an a >= 1 Beta could have at that mean on a 24 h window,\n")
cat("   mean*sqrt((24-mean)/(24+mean)): a fitted sd above it is a start\n")
cat("   entry 78 could not have represented at any shapes. `below 1` is the\n")
cat("   share of draws with start_a < 1, the region entry 78's bound\n")
cat("   excluded.\n\n")
bmean <- function(a, b) WIN * a / (a + b)
bsd <- function(a, b) WIN * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
cat("   entry   start_a   start_b   mean age (h)    sd of ages (h)   a>=1 ceiling (h)   over?   below 1\n")
for (z in ENT) {
    f <- F[[z$e]]; if (is.null(f)) next
    if (z$e == "78") {
        a <- as.vector(extract(f, "start_alpha", permuted = FALSE))
        b <- as.vector(extract(f, "start_beta", permuted = FALSE))
    } else {
        aa <- extract(f, "start_a", permuted = FALSE)
        bb <- extract(f, "start_b", permuted = FALSE)
        a <- as.vector(apply(aa, c(1, 2), mean)); b <- as.vector(apply(bb, c(1, 2), mean))
    }
    mu <- mean(bmean(a, b)); sdv <- mean(bsd(a, b))
    cap <- mu * sqrt((WIN - mu) / (WIN + mu))
    cat(sprintf("    %-3s %9.4f %9.4f %14.4f %17.4f %18.4f   %-5s %8.1f%%\n",
                z$e, mean(a), mean(b), mu, sdv, cap,
                if (sdv > cap) "YES" else "no", 100 * mean(a < 1)))
}

## ------------------------------------- 4. the estimand, converted to hours
cat("\n4. THE ESTIMAND: IS THERE A PER-GROUP SHIFT? `sigma_start_m` is the\n")
cat("   between-group sd of logit(mean age / 24 h) and is not interpretable\n")
cat("   as it stands. Cells: its posterior mean and 95% interval on the\n")
cat("   logit scale; then, computed PER DRAW, the sd in HOURS of that\n")
cat("   draw's group means `start_mean_h`, and their full range, each\n")
cat("   summarised the same way. A lower interval bound near zero in hours\n")
cat("   is the answer that these data do not resolve a per-group shift.\n")
cat("   Entry 83 is the one-group control and has no `sigma_start_m`.\n")
q <- function(v) sprintf("%8.4f  [%7.4f, %7.4f]", mean(v), quantile(v, .025), quantile(v, .975))
for (z in ENT) {
    if (is.na(z$lvl)) next
    f <- F[[z$e]]; if (is.null(f)) next
    cat(sprintf("\n   ENTRY %s, %s\n", z$e, z$what))
    sg <- as.vector(extract(f, "sigma_start_m", permuted = FALSE))
    mh <- extract(f, "start_mean_h", permuted = FALSE)
    nG <- dim(mh)[3]
    M <- matrix(aperm(mh, c(3, 1, 2)), nrow = nG)
    sd_h <- apply(M, 2, sd); rng_h <- apply(M, 2, \(v) diff(range(v)))
    cat(sprintf("   sigma_start_m, logit scale          %s\n", q(sg)))
    cat(sprintf("   sd of the %2d group means, HOURS     %s\n", nG, q(sd_h)))
    cat(sprintf("   full range of the %2d group means, h %s\n", nG, q(rng_h)))
    aa <- extract(f, "start_a", permuted = FALSE)
    bb <- extract(f, "start_b", permuted = FALSE)
    wsd <- mean(bsd(as.vector(aa), as.vector(bb)))
    cat(sprintf("   For scale: the fitted sd of starting ages WITHIN a group is\n"))
    cat(sprintf("   about %.2f h, so a between-group sd of %.2f h is %.1f%% of it.\n",
                wsd, mean(sd_h), 100 * mean(sd_h) / wsd))
    gm <- apply(mh, 3, mean); glo <- apply(mh, 3, quantile, .025)
    ghi <- apply(mh, 3, quantile, .975); gsd <- apply(mh, 3, sd)
    lv <- attr(D[[z$e]], "levels")
    nmv <- if (!is.null(lv) && !is.null(lv[[z$lvl]])) lv[[z$lvl]] else
           paste("group", seq_len(nG))
    cat("\n   Each group's posterior mean starting age in hours with its 95%\n")
    cat("   interval and its posterior sd, sorted by mean.\n\n")
    cat("   group                       mean (h)     95% interval      post sd (h)\n")
    for (i in order(gm))
        cat(sprintf("   %-24s %10.3f  %7.3f - %-7.3f %11.3f\n",
                    nmv[i], gm[i], glo[i], ghi[i], gsd[i]))
}

## ---------------------------------------------------------- 5. prediction
cat("\n5. PREDICTION. Cells: elpd_loo with its standard error, and p_loo\n")
cat("   against the fit's degrees of freedom; then each contrast with the\n")
cat("   standard error OF THE PAIRED DIFFERENCE over the 1130 observations,\n")
cat("   which is what a comparison is read on. Positive favours the first\n")
cat("   entry named. The contrasts: 78 -> 83 is the parameterisation and\n")
cat("   the freed bound, 83 -> 85 the trial-level hierarchy, 85 -> 84 the\n")
cat("   cohort split at 14 further parameters.\n\n")
getll <- function(e) {
    ll <- extract(F[[e]], "log_lik", permuted = FALSE)
    list(m = matrix(ll, nrow = prod(dim(ll)[1:2]), ncol = dim(ll)[3]),
         cid = rep(seq_len(dim(ll)[2]), each = dim(ll)[1]))
}
LO <- list()
for (z in ENT) if (!is.null(F[[z$e]])) {
    x <- getll(z$e)
    LO[[z$e]] <- loo::loo(x$m, r_eff = loo::relative_eff(exp(x$m), chain_id = x$cid))
}
cat("   entry   elpd_loo        se     p_loo    dof    bad k (>0.7)\n")
for (z in ENT) {
    o <- LO[[z$e]]; if (is.null(o)) next
    cat(sprintf("    %-3s %10.1f %9.1f %9.1f %6d %12d\n", z$e,
                o$estimates["elpd_loo", 1], o$estimates["elpd_loo", 2],
                o$estimates["p_loo", 1], z$dof,
                sum(o$diagnostics$pareto_k > 0.7)))
}
cat("\n   PAIRED DIFFERENCES.\n")
pair <- function(a, b) {
    d <- LO[[a]]$pointwise[, "elpd_loo"] - LO[[b]]$pointwise[, "elpd_loo"]
    c(sum(d), sqrt(length(d)) * sd(d))
}
for (p in list(c("83", "78"), c("85", "78"), c("84", "78"),
               c("85", "83"), c("84", "83"), c("84", "85"))) {
    if (is.null(LO[[p[1]]]) || is.null(LO[[p[2]]])) next
    v <- pair(p[1], p[2])
    cat(sprintf("   %s minus %s: %+9.2f elpd (se %.2f), %.1f se%s\n",
                p[1], p[2], v[1], v[2], abs(v[1]) / v[2],
                if (abs(v[1]) < 2 * v[2]) "   -- inside 2 se, not a difference" else ""))
}
cat("\n   CAVEAT ON p_loo AND PARETO k. These are hierarchical models fitted\n")
cat("   to 1130 observations in 177 series, and leave-one-OBSERVATION-out\n")
cat("   is not leave-one-series-out. A p_loo near or above the dof, or many\n")
cat("   high k, means the pointwise approximation is straining and the\n")
cat("   comparison is weaker than its standard error suggests.\n")

cat("\nDONE\n")
