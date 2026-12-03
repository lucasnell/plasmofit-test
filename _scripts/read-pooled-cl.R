## Read the POOLED-CYCLE-LENGTH arm, wockner-fit.R entries 69-72 (SLURM
## 35535), each paired against its no_pool counterpart among entries 64-67
## (SLURM 35508). 2026-12-02.
##
## The pairs share a BYTE-IDENTICAL Stan data list; the only difference is
## the model. archer_fit.stan gives every trial its own cycle_length through
## a logit-scale hierarchy; archer_fit_pooled_cl.stan has ONE logit_cl and
## broadcasts it to all 13 trials, so there is no sigma_logit_cl and no
## per-trial spread. `center_cl` and `sd_bs_cl` are accepted and ignored.
##
##   69 <-> 64  window 13 h, start_shape_cap 3
##   70 <-> 65  window 18 h, start_shape_cap 7
##   71 <-> 66  window 24 h, start_shape_cap 14
##   72 <-> 67  window 27 h, start_shape_cap 18
##
## THE QUESTION, fixed before looking. All five no_pool rungs failed the gate,
## and the failure was ENTIRELY in per-trial cycle_length: the six worst
## R-hat values in every rung were cycle_length[j], with chains splitting
## between the 35 h and 50 h bounds (claude/findings.md, "The window-width
## ladder, all five rungs read 2026-12-02"). If that multimodality is the
## per-trial hierarchy wandering between bounds, removing it should let the
## fit converge. If the fit still fails, the bad geometry is somewhere else
## and pooling is not the fix.
##
## Reads whichever of 69-72 have finished, so it can be rerun as the array
## drains.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-pooled-cl.R > _data/read-pooled-cl-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 170)
D <- "_data/"

PAIR <- data.frame(
    w     = c(13, 18, 24, 27),
    cap   = c(3, 7, 14, 18),
    pcl_e = 69:72,
    np_e  = 64:67,
    pcl   = sprintf("pcl_startw%d_ad99_nc384_t-pinned", c(13, 18, 24, 27)),
    np    = sprintf("np_startw%d_ncp_ad99_nc384_t-pinned", c(13, 18, 24, 27)),
    stringsAsFactors = FALSE)

fp   <- function(c) sprintf("%swock-fit-%s.rds", D, c)
have <- function(c) file.exists(fp(c))
PAIR <- PAIR[vapply(PAIR$pcl, have, TRUE), ]
stopifnot(nrow(PAIR) >= 1)

FP <- lapply(PAIR$pcl, \(c) readRDS(fp(c))); names(FP) <- as.character(PAIR$pcl_e)
FN <- lapply(PAIR$np,  \(c) if (have(c)) readRDS(fp(c)) else NULL)
names(FN) <- as.character(PAIR$np_e)

cat(sprintf("Read %d pooled-cl fits: entries %s. Not finished: %s\n",
            nrow(PAIR), paste(PAIR$pcl_e, collapse = ", "),
            paste(setdiff(69:72, PAIR$pcl_e), collapse = ", ")))

## ---- 0. the data lists really are identical -------------------------------
cat("\n0. PAIRING CHECK. The two members of a pair must have been handed the\n")
cat("   same Stan data list, so that any difference is the model's. Compared\n")
cat("   with identical() on the saved wock-data-*.rds, element by element,\n")
cat("   ignoring only the model name itself.\n\n")
for (i in seq_len(nrow(PAIR))) {
    pa <- sprintf("%swock-data-%s.rds", D, PAIR$pcl[i])
    pb <- sprintf("%swock-data-%s.rds", D, PAIR$np[i])
    if (!file.exists(pa) || !file.exists(pb)) {
        cat(sprintf("   %2d h: one of the data files is missing; not checked\n", PAIR$w[i])); next
    }
    a <- readRDS(pa); b <- readRDS(pb)
    ka <- setdiff(names(a), "model"); kb <- setdiff(names(b), "model")
    same <- identical(sort(ka), sort(kb)) && all(vapply(ka, \(k) identical(a[[k]], b[[k]]), TRUE))
    cat(sprintf("   %2d h: entries %d and %d, %d elements, identical: %s\n",
                PAIR$w[i], PAIR$pcl_e[i], PAIR$np_e[i], length(ka), if (same) "YES" else "NO"))
    stopifnot(same)
}

rh_max <- function(f) { s <- summary(f)$summary; max(s[is.finite(s[, "Rhat"]), "Rhat"]) }

## ---- 1. the gate -----------------------------------------------------------
cat("\n1. THE GATE, pooled against per-trial at the same window. max R-hat is\n")
cat("   over all monitored quantities and must be below 1.05 for the fit to be\n")
cat("   a posterior at all. ESS min is the smallest effective sample size over\n")
cat("   the same quantities. div is divergent transitions out of the total\n")
cat("   post-warmup draws, 8 chains x 1000. Wall is the longest chain's\n")
cat("   warmup plus sampling time, in hours.\n\n")
cat("   window  model      entry   max R-hat        ESS min   divergent/draws   wall (h)\n")
for (i in seq_len(nrow(PAIR))) {
    for (which in c("pcl", "np")) {
        e <- if (which == "pcl") PAIR$pcl_e[i] else PAIR$np_e[i]
        f <- if (which == "pcl") FP[[as.character(e)]] else FN[[as.character(e)]]
        if (is.null(f)) next
        s <- summary(f)$summary
        sp <- get_sampler_params(f, inc_warmup = FALSE)
        cat(sprintf("    %2g h   %-9s  %3d    %7.3f %s   %6.0f      %5d/%5d     %6.2f\n",
                    PAIR$w[i], if (which == "pcl") "pooled" else "per-trial", e,
                    rh_max(f), if (rh_max(f) < 1.05) "PASS" else "FAIL",
                    min(s[, "n_eff"], na.rm = TRUE),
                    sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
                    sum(vapply(sp, nrow, 1L)),
                    max(rowSums(get_elapsed_time(f))) / 3600))
    }
}

## ---- 2. where the non-convergence is ---------------------------------------
cat("\n2. WHERE THE WORST R-hat SITS, pooled fits only. The six monitored\n")
cat("   quantities with the largest R-hat, named. In the per-trial rungs all\n")
cat("   six were cycle_length[j]; if pooling moved the problem rather than\n")
cat("   removing it, a different name appears here.\n\n")
for (i in seq_len(nrow(PAIR))) {
    e <- as.character(PAIR$pcl_e[i]); f <- FP[[e]]
    s <- summary(f)$summary; rh <- s[, "Rhat"]; rh <- rh[is.finite(rh)]
    o <- head(sort(rh, decreasing = TRUE), 6)
    cat(sprintf("   entry %s (%2g h): %s\n", e, PAIR$w[i],
                paste(sprintf("%s %.3f", names(o), o), collapse = "  ")))
}

## ---- 3. per-chain lp__ ------------------------------------------------------
cat("\n3. PER-CHAIN lp__, pooled fits only. Posterior mean of the log density\n")
cat("   in each of the 8 chains, post-warmup, and the gap between the best and\n")
cat("   worst chain in log units. A large gap with the rest clustered is one\n")
cat("   stuck chain; chains spread evenly is a general failure.\n\n")
for (i in seq_len(nrow(PAIR))) {
    e <- as.character(PAIR$pcl_e[i]); f <- FP[[e]]
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cat(sprintf("   entry %s (%2g h): %s | gap %7.1f\n", e, PAIR$w[i],
                paste(sprintf("%8.1f", lp), collapse = " "), max(lp) - min(lp)))
}

## ---- 4. cycle length --------------------------------------------------------
cat("\n4. CYCLE LENGTH, in hours. For a pooled fit there is one cycle_length\n")
cat("   for all 13 trials, so the cells are its posterior mean, posterior sd,\n")
cat("   and 2.5-97.5% quantiles over the 8000 post-warmup draws. For the\n")
cat("   per-trial counterpart the mean is over draws AND the 13 trials, the\n")
cat("   range is of the 13 trial posterior means, and sigma_logit_cl is the\n")
cat("   hierarchy's own sd on the logit scale. Bounds are 35 and 50 h.\n")
cat("   A per-trial fit that FAILS the gate is not a posterior and its number\n")
cat("   is shown only to locate the pooled one against it.\n\n")
cat("   window  model      entry    mean     sd      2.5%     97.5%    per-trial range    sigma_logit_cl   gate\n")
for (i in seq_len(nrow(PAIR))) {
    for (which in c("pcl", "np")) {
        e <- if (which == "pcl") PAIR$pcl_e[i] else PAIR$np_e[i]
        f <- if (which == "pcl") FP[[as.character(e)]] else FN[[as.character(e)]]
        if (is.null(f)) next
        cl <- as.matrix(f, pars = "cycle_length")
        d  <- rowMeans(cl)
        sg <- if ("sigma_logit_cl" %in% f@model_pars)
                  sprintf("%10.3f", summary(f)$summary["sigma_logit_cl", "mean"]) else
                  sprintf("%10s", "--")
        cat(sprintf("    %2g h   %-9s  %3d   %7.3f %6.3f  %7.3f  %7.3f   %6.2f-%6.2f   %s    %s\n",
                    PAIR$w[i], if (which == "pcl") "pooled" else "per-trial", e,
                    mean(d), sd(d), quantile(d, 0.025), quantile(d, 0.975),
                    min(colMeans(cl)), max(colMeans(cl)), sg,
                    if (rh_max(f) < 1.05) "PASS" else "FAIL"))
    }
}

## ---- 5. is the window still binding -----------------------------------------
cat("\n5. IS THE WINDOW STILL BINDING? Posterior mean +/- sd of the two shared\n")
cat("   Beta shapes, then the sd of the STARTING AGES in hours they imply,\n")
cat("   computed per draw as w*sqrt(ab/((a+b)^2(a+b+1))) and averaged over\n")
cat("   draws. `widest` is what a uniform start on that window would give,\n")
cat("   w/sqrt(12); `% of widest` is the posterior mean over it. The per-trial\n")
cat("   ladder held the implied sd at 3.23-3.60 h at every window from 13 to\n")
cat("   34 h while the ceiling tripled.\n\n")
cat("   window  model      entry    cap    start_alpha        start_beta       sd of ages   widest   % of widest\n")
for (i in seq_len(nrow(PAIR))) {
    for (which in c("pcl", "np")) {
        e <- if (which == "pcl") PAIR$pcl_e[i] else PAIR$np_e[i]
        f <- if (which == "pcl") FP[[as.character(e)]] else FN[[as.character(e)]]
        if (is.null(f) || !("start_alpha" %in% f@model_pars)) next
        w <- PAIR$w[i]
        A <- as.matrix(f, pars = "start_alpha")[, 1]; B <- as.matrix(f, pars = "start_beta")[, 1]
        sd_age <- w * sqrt(A * B / ((A + B)^2 * (A + B + 1)))
        widest <- w / sqrt(12)
        cat(sprintf("    %2g h   %-9s  %3d   %4g   %6.3f +/- %5.3f   %6.3f +/- %5.3f    %5.2f h   %5.2f h      %5.1f%%\n",
                    w, if (which == "pcl") "pooled" else "per-trial", e, PAIR$cap[i],
                    mean(A), sd(A), mean(B), sd(B), mean(sd_age), widest,
                    100 * mean(sd_age) / widest))
    }
}

## ---- 6. prediction -----------------------------------------------------------
cat("\n6. PREDICTION, PSIS-LOO over the same 1130 observations. The saved LOO\n")
cat("   object is a list of two groupings; `observation` is the\n")
cat("   leave-one-observation-out one, which is what is comparable here.\n")
cat("   Cells: elpd_diff relative to the best fit shown, with its standard\n")
cat("   error; 0.0 marks the best, and more negative is worse. A difference\n")
cat("   inside about two standard errors is not a separation. p_loo is the\n")
cat("   effective number of parameters: the pooled models have 59 free ones\n")
cat("   and the per-trial 73, so a p_loo far above that is a diagnostic of\n")
cat("   multimodality, not a count. Counts are DEGREES OF FREEDOM in the\n")
cat("   Stan parameters block, with a unit_vector[2] counted once; they are\n")
cat("   re-derived from each fit by _scripts/par-count.R, not asserted.\n")
cat("   EVERY fit here is listed, passing or not; the gate column says which\n")
cat("   are posteriors. A comparison involving a FAIL is NOT reportable.\n\n")
getL <- function(c) { p <- sprintf("%swock-fit-LOO-%s.rds", D, c)
                      if (file.exists(p)) readRDS(p)$observation else NULL }
LL <- list(); GATE <- c()
for (i in seq_len(nrow(PAIR))) {
    for (which in c("pcl", "np")) {
        e <- if (which == "pcl") PAIR$pcl_e[i] else PAIR$np_e[i]
        cfg <- if (which == "pcl") PAIR$pcl[i] else PAIR$np[i]
        f <- if (which == "pcl") FP[[as.character(e)]] else FN[[as.character(e)]]
        if (is.null(f)) next
        l <- getL(cfg); if (is.null(l)) next
        nm <- sprintf("%d_%s_%gh", e, if (which == "pcl") "pooled" else "pertrial", PAIR$w[i])
        LL[[nm]] <- l; GATE[nm] <- if (rh_max(f) < 1.05) "PASS" else "FAIL"
    }
}
if (length(LL) >= 2) {
    cmp <- as.data.frame(loo_compare(LL))
    ## this loo returns a data.frame with rownames "1","2",... and the names
    ## in a `model` column; indexing by rownames gives NULL and cat() of a
    ## zero-length sprintf prints NOTHING (claude/gotchas.md)
    nm <- if ("model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
    stopifnot(length(nm) == nrow(cmp), all(nm %in% names(LL)))
    cat("   fit                    gate     elpd_diff    se_diff      elpd_loo        se      p_loo\n")
    for (j in seq_along(nm))
        cat(sprintf("   %-22s %-4s  %10.1f %10.1f  %12.1f  %8.1f  %9.1f\n", nm[j], GATE[nm[j]],
                    cmp$elpd_diff[j], cmp$se_diff[j],
                    LL[[nm[j]]]$estimates["elpd_loo", "Estimate"],
                    LL[[nm[j]]]$estimates["elpd_loo", "SE"],
                    LL[[nm[j]]]$estimates["p_loo", "Estimate"]))
} else cat("   fewer than two LOO objects; no comparison yet.\n")

## ---- 7. sampler cost ----------------------------------------------------------
cat("\n7. SAMPLER COST, pooled fits only. leapfrog/iter is the mean gradient\n")
cat("   evaluations per post-warmup iteration over the 8 chains; treedepth is\n")
cat("   their mean, and `at max` the percent of post-warmup iterations that hit\n")
cat("   max_treedepth = 12; stepsize is the mean adapted step size. warmup and\n")
cat("   sample are the longest chain's hours in each phase. ms/grad is that\n")
cat("   chain's sampling seconds over its own post-warmup leapfrog count.\n")
cat("   Entry 67 (27 h, per-trial, failed) ran at 217 leapfrog/iter and\n")
cat("   20.5 ms/grad; entry 63 (13 h phase, passed) at 3926 and 18.3.\n\n")
cat("   entry  window   leapfrog/iter  treedepth  at max   stepsize   warmup(h)  sample(h)  ms/grad\n")
for (i in seq_len(nrow(PAIR))) {
    e <- as.character(PAIR$pcl_e[i]); f <- FP[[e]]
    sp <- get_sampler_params(f, inc_warmup = FALSE)
    nlf <- vapply(sp, \(x) sum(x[, "n_leapfrog__"]), 1)
    td  <- mean(unlist(lapply(sp, \(x) x[, "treedepth__"])))
    atm <- mean(unlist(lapply(sp, \(x) x[, "treedepth__"])) >= 12)
    ss  <- mean(vapply(sp, \(x) mean(x[, "stepsize__"]), 1))
    et  <- get_elapsed_time(f); k <- which.max(rowSums(et))
    cat(sprintf("    %s    %2g h     %8.0f      %5.1f   %5.1f%%   %8.4f    %7.2f    %7.2f   %6.1f\n",
                e, PAIR$w[i], mean(nlf) / nrow(sp[[1]]), td, 100 * atm, ss,
                et[k, "warmup"] / 3600, et[k, "sample"] / 3600,
                1000 * et[k, "sample"] / nlf[k]))
}

## ---- 8. against every OTHER fit that passes the gate ------------------------
cat("\n8. AGAINST THE CONVERGED FIELD. The pooled fits are compared with every\n")
cat("   other fit in this project that passes max R-hat < 1.05, so this is a\n")
cat("   comparison among posteriors only and IS reportable. Same 1130\n")
cat("   observations, same leave-one-observation-out PSIS-LOO, paired.\n")
cat("   elpd_diff is relative to the best row and more negative is worse;\n")
cat("   a gap inside about two se_diff is not a separation. n_par is the\n")
cat("   model's free parameter count -- degrees of freedom in the Stan\n")
cat("   parameters block, a unit_vector[2] counted once -- for reading p_loo\n")
cat("   against; re-derived by _scripts/par-count.R.\n\n")
OTHER <- data.frame(
    cfg  = c("np_wide_total0_nc384_t", "np_start13phase_ncp_ad99_nc384_t"),
    nm   = c("54_percycle_wholecycle", "63_perunit_phase_13h"),
    npar = c(99, 87), stringsAsFactors = FALSE)
PASSL <- LL[GATE == "PASS"]
NPAR  <- setNames(rep(NA_real_, length(PASSL)), names(PASSL))
NPAR[grepl("_pooled_", names(PASSL))]   <- 59
NPAR[grepl("_pertrial_", names(PASSL))] <- 73
for (i in seq_len(nrow(OTHER))) {
    if (!have(OTHER$cfg[i])) next
    f <- readRDS(fp(OTHER$cfg[i])); if (rh_max(f) >= 1.05) next
    l <- getL(OTHER$cfg[i]); if (is.null(l)) next
    PASSL[[OTHER$nm[i]]] <- l; NPAR[OTHER$nm[i]] <- OTHER$npar[i]
    rm(f)
}
if (length(PASSL) >= 2) {
    cmp2 <- as.data.frame(loo_compare(PASSL))
    nm2 <- if ("model" %in% names(cmp2)) as.character(cmp2$model) else rownames(cmp2)
    stopifnot(length(nm2) == nrow(cmp2), all(nm2 %in% names(PASSL)))
    cat("   fit                      n_par    elpd_diff    se_diff      elpd_loo        se      p_loo\n")
    for (j in seq_along(nm2))
        cat(sprintf("   %-24s %4.0f   %10.1f %10.1f  %12.1f  %8.1f  %9.1f\n", nm2[j], NPAR[nm2[j]],
                    cmp2$elpd_diff[j], cmp2$se_diff[j],
                    PASSL[[nm2[j]]]$estimates["elpd_loo", "Estimate"],
                    PASSL[[nm2[j]]]$estimates["elpd_loo", "SE"],
                    PASSL[[nm2[j]]]$estimates["p_loo", "Estimate"]))
} else cat("   fewer than two passing fits; no comparison.\n")

cat("\n9. CYCLE LENGTH AMONG THE PASSING FITS ONLY, in hours. Posterior mean\n")
cat("   over draws and over whatever grouping that model has for cycle_length\n")
cat("   (1 for pooled, 13 trials otherwise), with the 2.5-97.5% quantiles of\n")
cat("   the draw-wise mean. Wockner et al.'s sine-wave fit on these data gives\n")
cat("   38.8 h (95% CI 38.3-39.2).\n\n")
cat("   fit                       mean     2.5%    97.5%\n")
for (nmx in names(PASSL)) {
    cfgx <- if (grepl("^69", nmx)) PAIR$pcl[PAIR$pcl_e == 69] else
            if (grepl("^70", nmx)) PAIR$pcl[PAIR$pcl_e == 70] else
            if (grepl("^71", nmx)) PAIR$pcl[PAIR$pcl_e == 71] else
            if (grepl("^72", nmx)) PAIR$pcl[PAIR$pcl_e == 72] else
            OTHER$cfg[match(nmx, OTHER$nm)]
    if (is.na(cfgx) || length(cfgx) == 0 || !have(cfgx)) next
    fx <- readRDS(fp(cfgx)); d <- rowMeans(as.matrix(fx, pars = "cycle_length"))
    cat(sprintf("   %-24s %7.3f  %7.3f  %7.3f\n", nmx, mean(d),
                quantile(d, 0.025), quantile(d, 0.975)))
    rm(fx); gc(FALSE)
}

cat("\nDONE\n")
