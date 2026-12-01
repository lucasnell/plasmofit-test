## Read the WINDOW-WIDTH ladder, wockner-fit.R entries 64-68 (SLURM 35508),
## beside entry 54 (per-unit wrapped Beta over the whole cycle) and entry 63
## (shared 13 h window at a per-unit phase). 2026-12-01.
##
## Reads whichever rungs have finished, so it can be rerun as the array
## drains. The ladder is 13, 18, 24, 27 and 34 h with start_shape_cap 3, 7,
## 14, 18 and 30, chosen so the PRIOR MEAN sd of the starting ages stays at
## the 13 h rung's 2.87 h and the support is the only thing that changes
## (claude/findings.md, "The window-width ladder").
##
## THE QUESTION. At 13 h both shared shapes rest near their lower bound of 1
## and the implied spread is 88% of the widest that window allows, so the
## window is binding rather than measured (findings.md, "The shared
## starting-age shapes"). Does the shape come off the floor once the window
## opens, and does prediction improve when it does?
##
## GOOD MODE, defined before looking, as in read-entry6263.R: a chain whose
## mean sigma_logit_cl is below 0.5 AND with no trial within 0.5 h of the
## 35 or 50 h bound.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-ladder.R > _data/read-ladder-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 160)
D <- "_data/"
RUNG <- data.frame(entry = 64:68, w = c(13, 18, 24, 27, 34), cap = c(3, 7, 14, 18, 30),
                   cfg = sprintf("np_startw%d_ncp_ad99_nc384_t-pinned", c(13, 18, 24, 27, 34)))
REF <- data.frame(entry = c(54, 63), w = c(NA, 13), cap = c(NA, 3),
                  cfg = c("np_wide_total0_nc384_t", "np_start13phase_ncp_ad99_nc384_t"))
have <- function(c) file.exists(sprintf("%swock-fit-%s.rds", D, c))
ALL <- rbind(RUNG, REF); ALL <- ALL[vapply(ALL$cfg, have, TRUE), ]
stopifnot(nrow(ALL) >= 1)
F <- lapply(ALL$cfg, \(c) readRDS(sprintf("%swock-fit-%s.rds", D, c)))
names(F) <- as.character(ALL$entry)
cat(sprintf("Read %d fits: entries %s. Missing (not finished): %s\n\n",
            nrow(ALL), paste(ALL$entry, collapse = ", "),
            paste(setdiff(c(RUNG$entry, REF$entry), ALL$entry), collapse = ", ")))

good <- function(f) {
    sg <- apply(extract(f, "sigma_logit_cl", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cm <- apply(extract(f, "cycle_length", permuted = FALSE), c(2, 3), mean)
    sg < 0.5 & apply(cm, 1, \(v) !any(v < 35.5 | v > 49.5))
}

cat("1. THE GATE. max R-hat over all monitored quantities, which must be below\n")
cat("   1.05 for the fit to be a posterior at all; the smallest effective sample\n")
cat("   size; divergent transitions out of the post-warmup draws; chains in the\n")
cat("   good mode as the header defines it; and the longest chain's wall time.\n\n")
for (i in seq_len(nrow(ALL))) {
    e <- as.character(ALL$entry[i]); f <- F[[e]]
    s <- summary(f)$summary; rh <- s[, "Rhat"]; rh <- rh[is.finite(rh)]
    sp <- get_sampler_params(f, inc_warmup = FALSE); g <- good(f)
    cat(sprintf("   entry %s (%s): max R-hat %7.3f %s | ESS min %5.0f | div %4d of %5d | good mode %d of %d | longest chain %5.2f h\n",
                e, if (is.na(ALL$w[i])) "whole cycle" else sprintf("%g h window", ALL$w[i]),
                max(rh), if (max(rh) < 1.05) "PASS" else "FAIL",
                min(s[, "n_eff"], na.rm = TRUE),
                sum(unlist(lapply(sp, \(x) x[, "divergent__"]))), sum(vapply(sp, nrow, 1L)),
                sum(g), length(g), max(rowSums(get_elapsed_time(f))) / 3600))
}

cat("\n2. IS THE WINDOW STILL BINDING? Posterior mean +/- sd of the two shared\n")
cat("   Beta shapes, then the sd of the STARTING AGES in hours they imply,\n")
cat("   computed per draw and summarised over draws. `widest` is what a uniform\n")
cat("   start on that window would give, w/sqrt(12), and `% of widest` is the\n")
cat("   posterior mean over it. At 13 h entry 63 sits at 88%: the data want the\n")
cat("   widest start the window permits. A rung that comes off that ceiling is\n")
cat("   measuring the spread rather than reporting the constraint.\n\n")
cat("   entry  window   cap   start_alpha      start_beta      sd of ages   widest   % of widest\n")
sdrow <- list()
for (i in seq_len(nrow(ALL))) {
    e <- as.character(ALL$entry[i]); f <- F[[e]]; w <- ALL$w[i]
    pr <- f@model_pars
    if (is.na(w) || !("start_alpha" %in% pr)) next
    A <- as.matrix(f, pars = "start_alpha")[, 1]; B <- as.matrix(f, pars = "start_beta")[, 1]
    sd_age <- w * sqrt(A * B / ((A + B)^2 * (A + B + 1)))
    widest <- w / sqrt(12)
    sdrow[[e]] <- c(w = w, sd = mean(sd_age), widest = widest)
    cat(sprintf("      %s   %2g h  %4g   %5.3f +/- %5.3f   %5.3f +/- %5.3f    %5.2f h     %5.2f h      %4.1f%%\n",
                e, w, ALL$cap[i], mean(A), sd(A), mean(B), sd(B),
                mean(sd_age), widest, 100 * mean(sd_age) / widest))
}

cat("\n3. CYCLE LENGTH. Posterior mean over the 13 trials of that fit, in hours,\n")
cat("   and the spread across trials; then the hierarchy's own sd on the logit\n")
cat("   scale, which is what tells a good chain from a stuck one here.\n\n")
for (i in seq_len(nrow(ALL))) {
    e <- as.character(ALL$entry[i]); f <- F[[e]]
    cl <- as.matrix(f, pars = "cycle_length")
    s <- summary(f)$summary
    cat(sprintf("   entry %s: cycle_length %6.3f h (trial means %5.2f-%5.2f, post sd %4.2f) | sigma_logit_cl %5.3f\n",
                e, mean(cl), min(colMeans(cl)), max(colMeans(cl)), sd(rowMeans(cl)),
                s["sigma_logit_cl", "mean"]))
}

cat("\n4. PREDICTION, PSIS-LOO over the same 1130 observations, PAIRED.\n")
cat("   Cells: elpd_diff relative to the best fit shown, with its standard\n")
cat("   error; 0.0 marks the best. More positive is worse. A difference inside\n")
cat("   about two standard errors is not a separation. p_loo is the effective\n")
cat("   number of parameters; the models have 73 (windowed) or 113 (entry 54).\n\n")
## the saved LOO object is a list of two groupings; `observation` is the
## leave-one-observation-out one, which is what is comparable across fits
L <- lapply(ALL$cfg, \(c) {
    p <- sprintf("%swock-fit-LOO-%s.rds", D, c)
    if (file.exists(p)) readRDS(p)$observation else NULL
})
names(L) <- as.character(ALL$entry)
L <- L[!vapply(L, is.null, TRUE)]
## only fits that pass the gate are posteriors, so only they are compared;
## the failures are listed below with their elpd for information only
pass <- vapply(names(L), \(e) {
    s <- summary(F[[e]])$summary; max(s[is.finite(s[, "Rhat"]), "Rhat"]) < 1.05
}, TRUE)
if (sum(pass) >= 2) {
    LC <- L[pass]
    cmp <- as.data.frame(loo_compare(LC))
    ## This loo returns a data.frame whose rownames are "1", "2", ... and
    ## carries the names in a `model` column. Indexing by rownames gives
    ## NULL, sprintf() of a NULL is character(0), and cat() of that prints
    ## NOTHING -- a silently empty table, not an error. Take the names from
    ## the column when it is there.
    nm <- if ("model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
    stopifnot(length(nm) == nrow(cmp), all(nm %in% names(LC)))
    cat("   Among the fits that PASS the gate:\n")
    cat("   entry   elpd_diff     se_diff      elpd_loo        se     p_loo\n")
    for (j in seq_along(nm))
        cat(sprintf("      %-4s %10.1f  %10.1f  %12.1f  %8.1f  %8.1f\n", nm[j],
                    cmp$elpd_diff[j], cmp$se_diff[j],
                    LC[[nm[j]]]$estimates["elpd_loo", "Estimate"],
                    LC[[nm[j]]]$estimates["elpd_loo", "SE"],
                    LC[[nm[j]]]$estimates["p_loo", "Estimate"]))
} else cat("   fewer than two PASSING fits; no comparison is meaningful yet.\n")
if (any(!pass)) {
    cat("\n   Fits that FAIL the gate, elpd shown for information only and NOT\n")
    cat("   comparable -- these are not posteriors:\n")
    for (e in names(L)[!pass])
        cat(sprintf("      %-4s elpd_loo %12.1f (se %6.1f)  p_loo %7.1f\n", e,
                    L[[e]]$estimates["elpd_loo", "Estimate"],
                    L[[e]]$estimates["elpd_loo", "SE"],
                    L[[e]]$estimates["p_loo", "Estimate"]))
}
if (FALSE) {
    NULL
}

cat("\n5. GATE SUMMARY. Only fits that pass max R-hat < 1.05 are posteriors and\n")
cat("   may be quoted; the rest are diagnostics about the sampler.\n\n")
for (i in seq_len(nrow(ALL))) {
    e <- as.character(ALL$entry[i])
    s <- summary(F[[e]])$summary; rh <- max(s[is.finite(s[, "Rhat"]), "Rhat"])
    cat(sprintf("   entry %s: %s\n", e, if (rh < 1.05) "PASS -- quotable" else
        sprintf("FAIL (%.3f) -- not a posterior", rh)))
}
cat("\nDONE\n")
