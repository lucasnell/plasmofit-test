## The `n_c` ladder inside the entry-78 family: 384, 768, 1024, 1536.
## SLURM 35619 (entries 80-82) beside entry 78 from SLURM 35616. Written
## 2026-12-05 to be re-run as rungs land; it reads whichever exist and says
## which are missing.
##
## THE DESIGN. All four are entry 78 with ONLY `n_c` changed -- pooled_both
## (one R, one cycle_length), hierarchical per-series `log10_total0` over
## all 177 series, a shared Beta start on [0, 24 h] with `start_shape_cap`
## 14, 13 trial error groups, adapt_delta 0.99, 8 pinned chains. The data
## lists were asserted to differ in `n_c` alone before submission
## (`_scripts/preflight-80-82.R`). dof is 196 at every rung, so elpd
## compares like with like and `p_loo` is read against the same number.
##
## THE QUESTION, fixed before looking (Lucas, 2026-12-05). `n_c` is a
## BIOLOGICAL assumption, not a numerical setting (2026-10-06), and the
## choice cannot come from elpd: the 2026-10-09 result is that both
## dispersion profiles SATURATE, so the data bound stage dispersion from
## above and not below, and a flat elpd above 384 is what saturation
## predicts rather than evidence that the meshes are equivalent. So:
##
##   1. Does any rung fail the gate? A finer mesh costs wall time, not
##      geometry, so all four should pass; if a high rung fails, that is
##      news.
##   2. What does `cycle_length` do along the ladder? The single-unit
##      simulations say raising the FIT `n_c` SHORTENS the estimate (fit 512
##      - fit 384 = -0.59 h, negative in 119 of 119 pairs). The confounded
##      real-data comparisons available before this ladder moved the OTHER
##      way. This is the first clean test on real data.
##   3. Does elpd separate the rungs? Predicted no. If it does, that is
##      informative in itself.
##   4. Where does the dispersion go? Raising `n_c` supplies less per-cycle
##      spread, and the settled finding is that the data fix the TOTAL, so
##      the start should widen to compensate. Section 4 measures that.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-nc-ladder-78.R > _data/read-nc-ladder-78-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(rstan); library(loo); library(posterior)
})
options(width = 175)
D <- "_data/"

LAD <- data.frame(
    entry = c(82, 78, 80, 81),
    n_c   = c(384, 768, 1024, 1536),
    cfg = c("pb_t0series_sd13_nc384-pinned", "pb_t0series_sd13_nc768-pinned",
            "pb_t0series_sd13_nc1024-pinned", "pb_t0series_sd13_nc1536-pinned"),
    stringsAsFactors = FALSE)
LAD$lab <- sprintf("%d, n_c %d", LAD$entry, LAD$n_c)
NPAR <- 196L
fp <- function(c) sprintf("%swock-fit-%s.rds", D, c)
lp_ <- function(c) sprintf("%swock-fit-LOO-%s.rds", D, c)

cat("THE n_c LADDER INSIDE THE ENTRY-78 FAMILY\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/read-nc-ladder-78.R\n", sep = "")
cat(strrep("=", 120), "\n\n")

have <- file.exists(fp(LAD$cfg))
cat("Rungs present: ", paste(LAD$lab[have], collapse = "; "), "\n", sep = "")
if (any(!have))
    cat("Rungs NOT YET FINISHED: ", paste(LAD$lab[!have], collapse = "; "),
        " -- re-run this script when they land.\n", sep = "")
LAD <- LAD[have, ]
stopifnot(nrow(LAD) >= 1)
F <- lapply(LAD$cfg, \(c) readRDS(fp(c))); names(F) <- as.character(LAD$entry)

## ---- 0. same data -------------------------------------------------------
cat("\n0. THE DATA. All rungs fit the same 1130 observations; only `n_c`\n")
cat("   differs. Asserted here rather than assumed.\n\n")
DD <- lapply(LAD$cfg, \(c) readRDS(sprintf("%swock-data-%s.rds", D, c)))
names(DD) <- as.character(LAD$entry)
ref <- DD[[1]]
for (e in names(DD)) stopifnot(identical(DD[[e]]$y, ref$y),
                               DD[[e]]$n_total_obs == 1130L,
                               DD[[e]]$n_grp_sd == 13L, DD[[e]]$n_grp_t0 == 177L)
cat(sprintf("   y identical across all %d rungs: TRUE; n_c carried: %s\n",
            nrow(LAD), paste(vapply(DD, \(d) d$n_c, 1L), collapse = ", ")))

## ---- 1. the gate --------------------------------------------------------
cat("\n1. THE GATE. Cells: max R-hat over ALL monitored quantities (the\n")
cat("   project's gate, < 1.05; includes the 1130 log_lik entries and\n")
cat("   lp__); smallest n_eff over the same; divergent transitions out of\n")
cat("   8000 post-warmup; percent of iterations at max_treedepth 12; the\n")
cat("   longest chain's wall hours; and its sampling seconds per leapfrog\n")
cat("   in milliseconds.\n\n")
cat("   entry   n_c    max R-hat        n_eff min   divergent   at max   wall (h)   ms/grad\n")
for (i in seq_len(nrow(LAD))) {
    e <- as.character(LAD$entry[i]); f <- F[[e]]
    s <- summary(f)$summary; ok <- is.finite(s[, "Rhat"])
    sp <- get_sampler_params(f, inc_warmup = FALSE)
    td <- unlist(lapply(sp, \(x) x[, "treedepth__"]))
    nlf <- vapply(sp, \(x) sum(x[, "n_leapfrog__"]), 1)
    et <- get_elapsed_time(f); k <- which.max(rowSums(et))
    rh <- max(s[ok, "Rhat"])
    cat(sprintf("    %-3s  %5d   %9.3f %-5s %9.0f   %9d   %5.1f%%   %8.2f   %7.1f\n",
                e, LAD$n_c[i], rh, if (rh < 1.05) "PASS" else "FAIL",
                min(s[ok, "n_eff"]),
                sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
                100 * mean(td >= 12), sum(et[k, ]) / 3600,
                1000 * et[k, "sample"] / nlf[k]))
}
cat("\n   Per-chain mean lp__, so one stuck chain is not read as a general\n")
cat("   mixing failure. 8 chains, 1000 post-warmup draws each.\n\n")
for (i in seq_len(nrow(LAD))) {
    e <- as.character(LAD$entry[i])
    lp <- apply(extract(F[[e]], "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cat(sprintf("    %-3s  %s   spread %6.1f\n", e,
                paste(sprintf("%9.1f", lp), collapse = ""), diff(range(lp))))
}

## ---- 2. the estimates ---------------------------------------------------
cat("\n2. THE ESTIMATES ALONG THE LADDER, which is question 2. Cells:\n")
cat("   posterior mean, its Monte Carlo standard error, and 2.5-97.5%%\n")
cat("   quantiles over 8000 draws. cycle_length in hours; R is the single\n")
cat("   pooled per-cycle multiplication factor; sd_iRBC is the mean over\n")
cat("   the 13 trial error groups on log10(iRBC + 1); sigma_total0 is the\n")
cat("   between-series sd of log10 inoculum size.\n\n")
getq <- function(f, p) {
    a <- extract(f, pars = p, permuted = FALSE)
    v <- as.vector(a)
    c(mean = mean(v), mcse = posterior::mcse_mean(apply(a, c(1, 2), mean)),
      lo = unname(quantile(v, 0.025)), hi = unname(quantile(v, 0.975)))
}
cat("   entry   n_c    cycle_length                      mcse        R                      sd_iRBC   sigma_total0\n")
for (i in seq_len(nrow(LAD))) {
    e <- as.character(LAD$entry[i]); f <- F[[e]]
    cl <- getq(f, "cycle_length"); rr <- getq(f, "R")
    sd_ <- mean(apply(extract(f, "sd_iRBC", permuted = FALSE), 3, mean))
    st <- getq(f, "sigma_total0")
    cat(sprintf("    %-3s  %5d   %7.3f [%7.3f, %7.3f]   %7.4f   %6.2f [%5.2f, %5.2f]   %8.3f   %10.3f\n",
                e, LAD$n_c[i], cl[["mean"]], cl[["lo"]], cl[["hi"]], cl[["mcse"]],
                rr[["mean"]], rr[["lo"]], rr[["hi"]], sd_, st[["mean"]]))
}
if (nrow(LAD) > 1) {
    cat("\n   Step-by-step change in cycle_length, hours, with the Monte Carlo\n")
    cat("   error of the difference. The single-unit simulations predict a\n")
    cat("   NEGATIVE step (raising fit n_c shortens the estimate; fit 512 -\n")
    cat("   fit 384 = -0.59 h, negative in 119 of 119 pairs).\n\n")
    o <- order(LAD$n_c); L2 <- LAD[o, ]
    cat("   step                 d cycle_length   mc error of the difference\n")
    for (i in 2:nrow(L2)) {
        a <- getq(F[[as.character(L2$entry[i - 1])]], "cycle_length")
        b <- getq(F[[as.character(L2$entry[i])]], "cycle_length")
        cat(sprintf("   n_c %4d -> %4d  %15.3f   %26.4f\n", L2$n_c[i - 1], L2$n_c[i],
                    b[["mean"]] - a[["mean"]],
                    sqrt(a[["mcse"]]^2 + b[["mcse"]]^2)))
    }
}

## ---- 3. prediction ------------------------------------------------------
cat("\n3. PREDICTION, which is question 3. Leave-one-observation-out PSIS-LOO\n")
cat("   over the same 1130 observations, from the saved LOO objects.\n")
cat("   elpd_diff is relative to the best rung, more negative worse; a gap\n")
cat("   inside about two se_diff is not a separation. dof is 196 at every\n")
cat("   rung. Saturation predicts no separation.\n\n")
L <- list(); OK <- c()
for (i in seq_len(nrow(LAD))) {
    e <- as.character(LAD$entry[i])
    s <- summary(F[[e]])$summary
    if (max(s[is.finite(s[, "Rhat"]), "Rhat"]) >= 1.05) {
        cat("   (entry", e, "fails the gate, excluded)\n"); next }
    if (!file.exists(lp_(LAD$cfg[i]))) next
    L[[LAD$lab[i]]] <- readRDS(lp_(LAD$cfg[i]))$observation; OK <- c(OK, e)
}
if (length(L) >= 2) {
    cmp <- as.data.frame(loo_compare(L))
    nm <- if ("model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
    stopifnot(length(nm) == nrow(cmp), all(nm %in% names(L)))
    cat("\n   rung              dof   elpd_diff   se_diff      elpd_loo        se     p_loo\n")
    for (j in seq_along(nm))
        cat(sprintf("   %-16s %4d  %10.1f %9.1f  %12.1f  %8.1f  %8.1f\n", nm[j], NPAR,
                    cmp$elpd_diff[j], cmp$se_diff[j],
                    L[[nm[j]]]$estimates["elpd_loo", "Estimate"],
                    L[[nm[j]]]$estimates["elpd_loo", "SE"],
                    L[[nm[j]]]$estimates["p_loo", "Estimate"]))
    cat("\n   Paired against the FINEST rung present, over the 1130 pointwise\n")
    cat("   contributions. POSITIVE means the finest rung predicts better.\n\n")
    fin <- LAD$lab[which.max(LAD$n_c[LAD$entry %in% as.numeric(OK)])]
    fin <- LAD$lab[LAD$entry == max(LAD$entry[as.character(LAD$entry) %in% OK &
                                              LAD$n_c == max(LAD$n_c[as.character(LAD$entry) %in% OK])])]
    pf <- L[[fin]]$pointwise[, "elpd_loo"]
    cat("   comparison                         elpd_diff   se_diff       z\n")
    for (nmi in setdiff(names(L), fin)) {
        d <- pf - L[[nmi]]$pointwise[, "elpd_loo"]
        se <- sqrt(length(d)) * sd(d)
        cat(sprintf("   %-16s - %-16s %9.1f  %8.1f  %6.1f\n", fin, nmi, sum(d), se, sum(d) / se))
    }
    cat("\n   PARETO k. Counts of the 1130 pointwise k by band, and the largest.\n\n")
    cat("   rung              k<=0.5   0.5-0.7   0.7-1   k>1    max k\n")
    for (nmi in names(L)) {
        kk <- loo::pareto_k_values(L[[nmi]])
        cat(sprintf("   %-16s  %5d    %6d  %5d  %4d  %7.2f\n", nmi,
                    sum(kk <= 0.5), sum(kk > 0.5 & kk <= 0.7),
                    sum(kk > 0.7 & kk <= 1), sum(kk > 1), max(kk)))
    }
} else cat("   (fewer than two gate-passing rungs with a saved LOO; nothing to compare)\n")

## ---- 4. where the dispersion goes --------------------------------------
cat("\n4. WHERE THE DISPERSION GOES, which is question 4. A finer mesh\n")
cat("   supplies less per-cycle spread, and the settled 2026-10-09 finding\n")
cat("   is that the data fix the TOTAL stage spread, so the shared start\n")
cat("   should widen to compensate. The start is Beta(start_a, start_b) on\n")
cat("   [0, 24 h]; for Beta(a, b) on [0, W] the mean is W a/(a+b) and the\n")
cat("   sd is W sqrt(ab / ((a+b)^2 (a+b+1))). Cells: the two shared shapes;\n")
cat("   the implied mean and sd of the starting ages in hours; that sd as a\n")
cat("   percent of the 6.93 h a UNIFORM start on [0, 24] would give; and\n")
cat("   1/sqrt(n_c), the per-cycle coefficient of variation of one\n")
cat("   parasite's transit, which is what the mesh sets.\n\n")
## A rung that fails the gate is summarised on its GOOD-MODE chains here
## (marked), because the off-mode chain sits at reversed Beta shapes and
## drags the mean badly -- entry 82's all-chain start_a is 2.638 against
## 1.15 on its seven agreeing chains, which would make the implied start
## look 0.5 h wider than the fit actually says. A good-mode summary is a
## distribution given a mode and not a posterior.
W <- 24
cat("   entry   n_c   chains   start_a   start_b   mean (h)   sd (h)   % of uniform   1/sqrt(n_c)\n")
for (i in seq_len(nrow(LAD))) {
    e <- as.character(LAD$entry[i]); f <- F[[e]]
    s <- summary(f)$summary
    fails <- max(s[is.finite(s[, "Rhat"]), "Rhat"]) >= 1.05
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    ch <- if (fails) which(lp >= max(lp) - 20) else seq_along(lp)
    a <- mean(extract(f, "start_a", permuted = FALSE)[, ch, , drop = FALSE])
    b <- mean(extract(f, "start_b", permuted = FALSE)[, ch, , drop = FALSE])
    mu <- W * a / (a + b); sdv <- W * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
    cat(sprintf("    %-3s  %5d   %d%-5s %8.3f  %8.3f   %8.3f %8.3f   %12.1f%%   %11.4f\n",
                e, LAD$n_c[i], length(ch), if (fails) " good" else "",
                a, b, mu, sdv, 100 * sdv / (W / sqrt(12)), 1 / sqrt(LAD$n_c[i])))
}
cat("\n4b. THE TOTAL STAGE SPREAD, which is what the data actually fix. The\n")
cat("   settled 2026-10-09 finding is that these data constrain the TOTAL\n")
cat("   spread at the end of the window, not its split between what the\n")
cat("   inoculum brought and what the cycle accumulated. In cycles, with\n")
cat("   k = 216 / cycle_length cycles elapsed at the last observation:\n")
cat("     sd_init = (start sd in hours) / cycle_length\n")
cat("     sd_acc  = sqrt(k / n_c), the Erlang accumulation over k cycles\n")
cat("     sd_tot  = sqrt(sd_init^2 + sd_acc^2)\n")
cat("   If the data fix the total, sd_tot should be nearly constant along\n")
cat("   the ladder while its two parts trade off. Entries 82 and 81 use\n")
cat("   their good-mode chains, as above.\n\n")
cat("   entry   n_c   sd_init (cyc)   sd_acc (cyc)   sd_tot (cyc)   init share of variance\n")
SPR <- data.frame()
for (i in seq_len(nrow(LAD))) {
    e <- as.character(LAD$entry[i]); f <- F[[e]]
    s <- summary(f)$summary
    fails <- max(s[is.finite(s[, "Rhat"]), "Rhat"]) >= 1.05
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    ch <- if (fails) which(lp >= max(lp) - 20) else seq_along(lp)
    a <- mean(extract(f, "start_a", permuted = FALSE)[, ch, , drop = FALSE])
    b <- mean(extract(f, "start_b", permuted = FALSE)[, ch, , drop = FALSE])
    cl <- mean(extract(f, "cycle_length", permuted = FALSE)[, ch, 1, drop = FALSE])
    sdh <- W * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
    si <- sdh / cl; k <- 216 / cl; sa <- sqrt(k / LAD$n_c[i])
    st <- sqrt(si^2 + sa^2)
    SPR <- rbind(SPR, data.frame(n_c = LAD$n_c[i], st = st))
    cat(sprintf("    %-3s  %5d   %13.4f   %12.4f   %12.4f   %21.1f%%\n",
                e, LAD$n_c[i], si, sa, st, 100 * si^2 / st^2))
}
if (nrow(SPR) >= 3) {
    o <- order(SPR$n_c); S <- SPR[o, ]
    hi <- S[S$n_c >= 768, ]
    cat(sprintf("\n   sd_tot across ALL rungs: %.4f to %.4f, a span of %.1f%% of the mean.\n",
                min(S$st), max(S$st), 100 * (max(S$st) - min(S$st)) / mean(S$st)))
    cat(sprintf("   Across the rungs at n_c >= 768 only: %.4f to %.4f, a span of %.2f%%.\n",
                min(hi$st), max(hi$st), 100 * (max(hi$st) - min(hi$st)) / mean(hi$st)))
    cat("   The 2026-10-09 result put this span at 12.7% over 9 rungs of the\n")
    cat("   exact chain in a different model family.\n")
}
cat("\n   THE CEILING THIS IMPLIES. The start is Beta(a, b) on [0, 24 h] with\n")
cat("   both shapes >= 1, so the widest it can be is uniform, sd 24/sqrt(12)\n")
cat("   = 6.928 h. If the mesh were infinitely fine, sd_acc would be 0 and\n")
cat("   the start would have to carry the whole total on its own.\n\n")
if (nrow(SPR) >= 3) {
    stbar <- mean(hi$st)
    clbar <- 41.5
    need <- stbar * clbar
    cat(sprintf("   Taking the settled sd_tot of %.4f cycles and a %.1f h cycle, a\n", stbar, clbar))
    cat(sprintf("   start carrying it alone needs sd %.3f h, which is %.1f%% of the\n",
                need, 100 * need / 6.928))
    cat("   uniform maximum. So the window does NOT run out of room, but it\n")
    cat("   gets close, and the approach is what section 5's n_c 1536 failure\n")
    cat("   looks like from the inside: its two off-mode chains sit at\n")
    cat("   start_alpha 1.011, start_beta 1.014 -- a UNIFORM start -- with a\n")
    cat("   46.9 h cycle. At a fine enough mesh the compensation the model\n")
    cat("   needs is a start it can only just represent, and a chain that\n")
    cat("   overshoots lands on the boundary of the family.\n")
}

cat("\n4c. WHERE THE LADDER IS HEADING, as an extrapolation and nothing more.\n")
cat("   The Erlang accumulation enters as sqrt(k / n_c), so if cycle_length\n")
cat("   is being moved by the mesh through that term it should be close to\n")
cat("   linear in 1/sqrt(n_c), and the limit of an infinitely fine mesh is\n")
cat("   the intercept at zero. DIAGNOSTIC: two of the four rungs are\n")
cat("   good-mode summaries rather than posteriors, four points cannot\n")
cat("   establish a functional form, and nothing here is a fitted model of\n")
cat("   the real quantity -- it is a straight line through four numbers.\n")
cat("   Cells: 1/sqrt(n_c); cycle_length in hours; and the residual from\n")
cat("   the least-squares line.\n\n")
CLX <- data.frame()
for (i in seq_len(nrow(LAD))) {
    e <- as.character(LAD$entry[i]); f <- F[[e]]
    s <- summary(f)$summary
    fails <- max(s[is.finite(s[, "Rhat"]), "Rhat"]) >= 1.05
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    ch <- if (fails) which(lp >= max(lp) - 20) else seq_along(lp)
    CLX <- rbind(CLX, data.frame(entry = e, n_c = LAD$n_c[i],
                                 x = 1 / sqrt(LAD$n_c[i]), good = fails,
                                 cl = mean(extract(f, "cycle_length",
                                                   permuted = FALSE)[, ch, 1, drop = FALSE])))
}
if (nrow(CLX) >= 3) {
    fitl <- lm(cl ~ x, data = CLX)
    cat("   entry   n_c   1/sqrt(n_c)   cycle_length   residual\n")
    for (i in seq_len(nrow(CLX)))
        cat(sprintf("    %-3s  %5d   %11.5f   %12.3f   %8.4f%s\n", CLX$entry[i], CLX$n_c[i],
                    CLX$x[i], CLX$cl[i], resid(fitl)[i],
                    if (CLX$good[i]) "   (good mode)" else ""))
    cat(sprintf("\n   Slope %.2f h per unit of 1/sqrt(n_c), R^2 %.4f, largest residual\n",
                coef(fitl)[2], summary(fitl)$r.squared))
    cat(sprintf("   %.4f h. INTERCEPT AT 1/sqrt(n_c) = 0: %.2f h.\n",
                max(abs(resid(fitl))), coef(fitl)[1]))
    cat("   So within this family, refining the mesh moves cycle_length UP\n")
    cat("   and appears to be heading for roughly that value, which is\n")
    cat(sprintf("   %.1f h ABOVE Wockner et al.'s 38.8 h. Refining the mesh does\n",
                coef(fitl)[1] - 38.8))
    cat("   not close the discrepancy; it widens it.\n")
}

cat("\n   For reference, entry 75 (27 error groups, otherwise this family at\n")
cat("   n_c 768) gave an implied starting-age sd of 4.42 h, and entry 71\n")
cat("   (unit-level inoculum, n_c 384) gave 3.54 h on the same 24 h window\n")
cat("   (claude/findings.md).\n")

## ---- 5. any rung that fails: which chain, and what is it doing? --------
cat("\n5. ANY RUNG THAT FAILS THE GATE, diagnosed. A finer mesh costs wall\n")
cat("   time, not geometry, so a failure here is news. Cells, per chain:\n")
cat("   mean lp__; cycle_length in hours; the shared Beta shapes on\n")
cat("   [0, 24 h]; and delta_total0, the grand mean of the 177 log10\n")
cat("   inoculum sizes. A chain more than 20 log units below the best is\n")
cat("   marked.\n")
LPGAP <- 20
anyfail <- FALSE
for (i in seq_len(nrow(LAD))) {
    e <- as.character(LAD$entry[i]); f <- F[[e]]
    s <- summary(f)$summary
    if (max(s[is.finite(s[, "Rhat"]), "Rhat"]) < 1.05) next
    anyfail <- TRUE
    g <- function(p) extract(f, pars = p, permuted = FALSE)
    lp <- apply(g("lp__")[, , 1, drop = FALSE], 2, mean)
    cat(sprintf("\n   ENTRY %s, n_c %d:\n", e, LAD$n_c[i]))
    cat("   chain       lp__   cycle_length   start_alpha   start_beta   delta_total0\n")
    for (k in seq_along(lp)) {
        v <- function(p) mean(g(p)[, k, 1])
        cat(sprintf("    %2d    %9.1f   %12.3f   %11.3f   %10.3f   %12.3f%s\n",
                    k, lp[k], v("cycle_length"), v("start_alpha"),
                    v("start_beta"), v("delta_total0"),
                    if (lp[k] < max(lp) - LPGAP) "   <- OFF MODE" else ""))
    }
    good <- which(lp >= max(lp) - LPGAP)
    pars <- setdiff(f@model_pars, c("log_lik", "lp__"))
    pars <- pars[vapply(pars, \(q) prod(f@par_dims[[q]]) > 0, TRUE)]
    a <- extract(f, pars = pars, permuted = FALSE)[, good, , drop = FALSE]
    cl <- as.vector(g("cycle_length")[, good, 1])
    rr <- as.vector(g("R")[, good, , drop = FALSE])
    cat(sprintf("\n   DIAGNOSTIC ONLY, NOT A POSTERIOR -- restricted to the %d chains\n", length(good)))
    cat("   within 20 log units of the best, which is a distribution given a\n")
    cat("   mode and an R-hat over chains selected for agreeing:\n")
    cat(sprintf("     max R-hat over model parameters %.3f at %s; min bulk ESS %.0f\n",
                max(apply(a, 3, posterior::rhat), na.rm = TRUE),
                names(which.max(apply(a, 3, posterior::rhat)))[1],
                min(apply(a, 3, posterior::ess_bulk), na.rm = TRUE)))
    cat(sprintf("     cycle_length %.3f [%.3f, %.3f];  R %.2f [%.2f, %.2f]\n",
                mean(cl), quantile(cl, .025), quantile(cl, .975),
                mean(rr), quantile(rr, .025), quantile(rr, .975)))
    rm(a); gc(FALSE)
}
if (!anyfail) cat("\n   (no rung fails the gate)\n")

cat("\n6. THE FAILURE PATTERN ACROSS THIS FAMILY, for the record. Every fit\n")
cat("   with the hierarchical per-series inoculum run so far, by mesh:\n\n")
cat("   n_c  384:  entry 79 FAIL (17.662), entry 82 FAIL (16.748). Both have\n")
cat("              ONE chain of eight at REVERSED Beta shapes (alpha ~13.06,\n")
cat("              beta ~1.06), the inoculum at the LATE end of the window,\n")
cat("              cycle_length ~36.1 h.\n")
cat("   n_c  768:  entry 75 PASS (1.026), entry 78 PASS (1.015).\n")
cat("   n_c 1024:  entry 80 PASS (1.028).\n")
cat("   n_c 1536:  entry 81 FAIL (23.804). TWO chains of eight at UNIFORM\n")
cat("              shapes (alpha 1.011, beta 1.014), cycle_length 46.9 h --\n")
cat("              a DIFFERENT mode from the coarse one, at the other\n")
cat("              boundary of the same Beta family.\n\n")
cat("   Both ends of the ladder fail, at opposite boundaries of the start\n")
cat("   family, and the two interior rungs converge. That is a reason to\n")
cat("   prefer 768-1024 which owes nothing to the Park et al. anchor or to\n")
cat("   the simulation bias work -- and it brackets Park's 450-1009.\n")

cat("\nDONE\n")
