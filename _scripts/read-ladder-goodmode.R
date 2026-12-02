## PSIS-LOO and the R-hat gate recomputed on the GOOD-MODE CHAINS ONLY, for
## the window-width ladder (entries 64-68). 2026-12-02, Lucas asked for it.
##
## THIS IS A DIAGNOSTIC AND NOTHING HERE IS REPORTABLE. Dropping chains by a
## criterion and then scoring what is left does not give the model's elpd; it
## gives the elpd of one mode, conditional on having found it. Two specific
## distortions to keep in mind:
##   - p_loo falls mechanically, because a chunk of what inflated it was the
##     mixture of two modes rather than the model's flexibility;
##   - the standard errors shrink for the same reason, and the draws left are
##     fewer, so the Monte Carlo error goes the other way.
## The one thing it CAN establish is whether the retained chains agree AMONG
## THEMSELVES, which is what a reseed would have to reproduce from dispersed
## starts to count.
##
## GOOD MODE is the criterion fixed before looking in read-entry6263.R: a
## chain whose mean sigma_logit_cl is below 0.5 AND with no trial within 0.5 h
## of the 35 or 50 h bound.
##
## ENTRY 54 IS EXCLUDED FROM THE SUBSETTING. That criterion was built for the
## start_dist 1 and 4 family, where stuck chains sit at sigma_logit_cl 1.3-2.1
## and good ones at 0.15-0.4. Entry 54's posterior sigma_logit_cl is 0.776,
## so the criterion calls all four of its chains bad although the fit passes
## the gate outright. It is shown whole, as a reference.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-ladder-goodmode.R > _data/read-ladder-goodmode-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 165)
CFG <- c(`64`="np_startw13_ncp_ad99_nc384_t-pinned", `65`="np_startw18_ncp_ad99_nc384_t-pinned",
         `66`="np_startw24_ncp_ad99_nc384_t-pinned", `67`="np_startw27_ncp_ad99_nc384_t-pinned",
         `68`="np_startw34_ncp_ad99_nc384_t-pinned", `63`="np_start13phase_ncp_ad99_nc384_t",
         `54`="np_wide_total0_nc384_t")
W <- c(`64`=13,`65`=18,`66`=24,`67`=27,`68`=34,`63`=13,`54`=NA)
SUBSET <- c(`64`=TRUE,`65`=TRUE,`66`=TRUE,`67`=TRUE,`68`=TRUE,`63`=TRUE,`54`=FALSE)
KEY <- function(f) {
    p <- f@model_pars
    c(sprintf("cycle_length[%d]", 1:13), "sigma_logit_cl", "mu_logit_cl",
      if ("start_alpha" %in% p) c("start_alpha[1]", "start_beta[1]"),
      sprintf("log10_total0[%d]", 1:14), "lp__")
}
res <- list()
for (e in names(CFG)) {
    f <- readRDS(sprintf("_data/wock-fit-%s.rds", CFG[e]))
    sg <- apply(extract(f, "sigma_logit_cl", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cm <- apply(extract(f, "cycle_length", permuted = FALSE), c(2, 3), mean)
    g <- sg < 0.5 & apply(cm, 1, \(v) !any(v < 35.5 | v > 49.5))
    keep <- if (SUBSET[[e]]) which(g) else seq_along(g)
    ll <- extract(f, "log_lik", permuted = FALSE)[, keep, , drop = FALSE]
    ## R-hat among the RETAINED chains only, over the model's own parameters
    ## (not log_lik), via rstan::monitor on the subset array
    sims <- extract(f, pars = KEY(f), permuted = FALSE)[, keep, , drop = FALSE]
    rh <- if (length(keep) >= 2)
        suppressWarnings(max(rstan::monitor(sims, print = FALSE)$Rhat, na.rm = TRUE)) else NA_real_
    lo <- if (length(keep) >= 1) {
        re <- loo::relative_eff(exp(ll), chain_id = rep(seq_along(keep), each = dim(ll)[1]))
        suppressWarnings(loo::loo(ll, r_eff = re))
    } else NULL
    res[[e]] <- list(w = W[[e]], n_all = length(g), n_keep = length(keep),
                     rh = rh, lo = lo,
                     cl = mean(apply(extract(f, "cycle_length", permuted = FALSE)[, keep, , drop = FALSE], 3, mean)),
                     sg = mean(sg[keep]),
                     hik = if (!is.null(lo)) sum(lo$diagnostics$pareto_k > 0.7) else NA)
    rm(f, ll, sims); invisible(gc(verbose = FALSE))
}

cat("PSIS-LOO over the same 1130 observations, recomputed on the GOOD-MODE\n")
cat("CHAINS ONLY. Cells: `chains` is retained of run; `R-hat` is the maximum\n")
cat("over cycle_length, sigma_logit_cl, mu_logit_cl, the start shapes and\n")
cat("log10_total0 AMONG THE RETAINED CHAINS, so it asks whether those chains\n")
cat("agree with each other, not whether the fit converged; `elpd_loo` and\n")
cat("`p_loo` are from loo() on the retained draws with relative_eff computed\n")
cat("from them; `k>0.7` counts observations whose Pareto k exceeds 0.7;\n")
cat("`cycle_length` is the posterior mean over 13 trials on those chains.\n")
cat("Entry 54 is shown whole, see the header.\n\n")
cat("  entry  window   chains   R-hat(kept)   elpd_loo       se     p_loo   k>0.7   cycle_length   sigma_logit_cl\n")
for (e in names(CFG)) {
    r <- res[[e]]
    cat(sprintf("     %s   %5s   %d of %d   %11s   %8.1f  %7.1f  %8.1f   %5d       %6.2f h          %5.3f\n",
        e, if (is.na(r$w)) "whole" else sprintf("%g h", r$w), r$n_keep, r$n_all,
        if (is.na(r$rh)) "--" else sprintf("%.3f%s", r$rh, if (r$rh < 1.05) " P" else " F"),
        r$lo$estimates["elpd_loo","Estimate"], r$lo$estimates["elpd_loo","SE"],
        r$lo$estimates["p_loo","Estimate"], r$hik, r$cl, r$sg))
}

cat("\nPAIRED comparison among the good-mode subsets, elpd_diff relative to the\n")
cat("best, with its standard error; more positive is worse. STILL NOT A MODEL\n")
cat("COMPARISON: each column has been conditioned on its own mode.\n\n")
L <- lapply(res, \(r) r$lo); L <- L[!vapply(L, is.null, TRUE)]
cmp <- as.data.frame(loo_compare(L))
nm <- if ("model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
stopifnot(length(nm) == nrow(cmp), all(nm %in% names(L)))
cat("  entry   elpd_diff   se_diff\n")
for (j in seq_along(nm)) cat(sprintf("     %-4s %10.1f %9.1f\n", nm[j], cmp$elpd_diff[j], cmp$se_diff[j]))
cat("\nDONE\n")
