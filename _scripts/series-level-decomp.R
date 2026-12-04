## At what LEVEL does each per-series quantity actually vary? 2026-12-04,
## Lucas: "did we have any insights on whether anything other than sd_iRBC
## may differ by series, trial, etc.?"
##
## WHY THIS, AND WHY NOW. The audit of 2026-12-04 retracted "per-series is
## the right level" for the PHASE: the per-series phase coefficients are
## one-parameter fits to 4-8 residuals each, their rms sampling se is 2.72 h
## against an observed sd of 3.51 h, and once that sampling variance is
## removed the WITHIN-COHORT component vanishes entirely. The 60.7%
## between-cohort share in `series-structure.R` was therefore an
## underestimate of how cohort-level the phase is.
##
## The identical question has never been put to `log10_total0`, and it is
## the one that matters most: entry 75's +154.7 elpd over entry 63 rests on
## giving each of the 177 SERIES its own inoculum, and its stated mechanism
## is that 71.5% of the variation is WITHIN `grp_init` units. But `grp_init`
## is trial x inoculum size, 14 groups, and the cohort grouping `grp_sd` is
## 27. **Variation "within a unit" can be entirely BETWEEN COHORTS of that
## unit.** If it is, the headline result is real but its resolution is
## wrong, and a per-cohort inoculum would buy most of the 154.7 with 150
## fewer parameters.
##
## This is a cheaper and cleaner test than the phase one, because
## `log10_total0` is an actual model parameter: its per-series estimation
## uncertainty is the posterior sd, read directly, rather than something
## that has to be derived from a post-hoc linear perturbation.
##
## THE METHOD. For a quantity with per-series posterior means m_i and
## posterior sds e_i, grouped by g(i):
##
##   observed total variance   V_obs  = var(m_i)
##   mean sampling variance    V_samp = mean(e_i^2)
##   corrected total variance  V_tot  = V_obs - V_samp          (floored at 0)
##
## and within a grouping, with n_g series in group g:
##
##   observed within variance  W_obs  = pooled var(m_i) within groups
##   corrected within          W      = W_obs - V_samp          (floored at 0)
##   corrected between         B      = V_tot - W
##
## A corrected within of zero means the data are consistent with the
## quantity being constant inside a group, i.e. that the grouping is the
## right resolution and anything finer is fitting noise.
##
## THE PRE-REGISTERED READ, fixed before looking. For each grouping, report
## the corrected between share B / V_tot. If `log10_total0`'s corrected
## WITHIN-COHORT variance is at or near zero, the per-series inoculum is
## really a per-cohort inoculum and entry 75 is over-parameterised by 150
## parameters. If it is a substantial fraction of the total, the per-series
## resolution is doing real work and the +154.7 stands as stated.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/series-level-decomp.R \
##       > _data/series-level-decomp-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan)})
options(width = 170)
D <- "_data/"
CFG <- "pb_t0series_sd27_nc768-pinned"

cat("AT WHAT LEVEL DOES EACH PER-SERIES QUANTITY VARY?\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by ",
    "_scripts/series-level-decomp.R\n", sep = "")
cat(strrep("=", 110), "\n\n")

f <- readRDS(sprintf("%swock-fit-%s.rds", D, CFG))
d <- readRDS(sprintf("%swock-data-%s.rds", D, CFG))
stopifnot(d$n_ts == 177L, d$n_total_obs == 1130L)

## ---- groupings, one entry per SERIES -----------------------------------
lv <- attr(d, "levels"); gc_ <- attr(d, "grp_columns")
lab_of <- function(key, codes) {
    nm <- gc_[[key]]
    l <- if (!is.null(nm) && !is.null(lv[[nm]])) lv[[nm]] else NULL
    if (is.null(l) || length(l) < max(codes)) paste0(key, codes) else l[codes]
}
G <- list("grp_cl, trial"              = as.integer(d$grp_cl),
          "grp_init, trial x inoculum" = as.integer(d$grp_init),
          "grp_sd, trial x cohort"     = as.integer(d$grp_sd))
for (k in names(G)) stopifnot(length(G[[k]]) == d$n_ts)

cat("1. THE GROUPINGS, one entry per series. Cells: number of groups, and\n")
cat("   the smallest, median and largest number of series in a group.\n\n")
cat("   grouping                       groups   min   median   max\n")
for (k in names(G)) {
    n <- as.vector(table(G[[k]]))
    cat(sprintf("   %-30s %5d  %4d   %6.1f  %4d\n", k, length(n), min(n), median(n), max(n)))
}
cat(sprintf("   %-30s %5d  %4d   %6.1f  %4d\n", "series (the finest)", d$n_ts, 1, 1, 1))

## ---- the quantity: per-series log10_total0 -----------------------------
a <- extract(f, pars = "log10_total0", permuted = FALSE)   # iter x chain x 177
stopifnot(dim(a)[3] == 177L)
m <- apply(a, 3, mean)
e <- apply(a, 3, sd)

cat("\n2. PER-SERIES `log10_total0` FROM ENTRY 75. Cells: the 177 posterior\n")
cat("   means and posterior sds, summarised. The posterior sd is this\n")
cat("   series' estimation uncertainty and is what the correction removes.\n")
cat("   Units are log10(parasites/mL) at t = 0.\n\n")
cat(sprintf("   posterior mean over the 177 series:  mean %+.3f, sd %.3f, range %+.3f to %+.3f\n",
            mean(m), sd(m), min(m), max(m)))
cat(sprintf("   posterior sd   over the 177 series:  mean  %.3f, range  %.3f to  %.3f\n",
            mean(e), min(e), max(e)))
cat(sprintf("   observed variance of the means %.4f; mean sampling variance %.4f;\n",
            var(m), mean(e^2)))
cat(sprintf("   so sampling noise is %.1f%% of the observed spread, and the\n",
            100 * mean(e^2) / var(m)))
cat(sprintf("   NOISE-CORRECTED sd of the true per-series values is %.3f.\n",
            sqrt(max(0, var(m) - mean(e^2)))))

## ---- the decomposition -------------------------------------------------
decomp <- function(m, e, g) {
    g <- as.integer(factor(g))
    V_obs  <- var(m)
    V_samp <- mean(e^2)
    V_tot  <- max(0, V_obs - V_samp)
    ## pooled within-group variance of the means
    ss <- 0; df <- 0
    for (j in unique(g)) {
        x <- m[g == j]
        if (length(x) > 1) { ss <- ss + sum((x - mean(x))^2); df <- df + length(x) - 1 }
    }
    W_obs <- if (df > 0) ss / df else 0
    W <- max(0, W_obs - V_samp)
    B <- max(0, V_tot - W)
    c(V_obs = V_obs, V_samp = V_samp, V_tot = V_tot,
      W_obs = W_obs, W = W, B = B,
      share = if (V_tot > 0) B / V_tot else NA_real_)
}

cat("\n3. VARIANCE DECOMPOSITION OF `log10_total0`, THE HEADLINE TEST.\n")
cat("   Cells, all variances in (log10 parasites/mL)^2 unless marked sd:\n")
cat("   obs within = pooled within-group variance of the 177 posterior\n")
cat("   means; sampling = mean posterior variance, the same for every row;\n")
cat("   corr within = obs within minus sampling, floored at zero, the\n")
cat("   variance of the TRUE values inside a group; corr between = the\n")
cat("   corrected total minus that; between share = corrected between over\n")
cat("   corrected total. corr within sd is the square root of corr within,\n")
cat("   in log10 units, and is the number to read: it is how much two\n")
cat("   series in the SAME group really differ in starting load.\n\n")
cat(sprintf("   corrected TOTAL variance %.4f (sd %.3f)\n\n",
            max(0, var(m) - mean(e^2)), sqrt(max(0, var(m) - mean(e^2)))))
cat("   grouping                       obs within  sampling  corr within  corr between  between share  corr within sd\n")
RES <- list()
for (k in names(G)) {
    r <- decomp(m, e, G[[k]]); RES[[k]] <- r
    cat(sprintf("   %-30s %10.4f %9.4f %12.4f %13.4f %13.1f%% %15.3f\n",
                k, r["W_obs"], r["V_samp"], r["W"], r["B"], 100 * r["share"], sqrt(r["W"])))
}

cat("\n   For comparison, the UNCORRECTED within share quoted in\n")
cat("   claude/findings.md for grp_init is 71.5%, computed from the raw\n")
cat("   posterior means with no sampling correction. The corrected\n")
cat("   equivalent is", sprintf("%.1f%%", 100 * (1 - RES[["grp_init, trial x inoculum"]]["share"])),
    "within.\n")

## ---- how much of the within-unit variation is between cohorts ----------
cat("\n4. THE SPECIFIC QUESTION: is the WITHIN-UNIT variation really\n")
cat("   BETWEEN-COHORT? `grp_init` has 14 groups and `grp_sd` has 27, and\n")
cat("   every cohort sits inside exactly one unit (asserted below), so the\n")
cat("   cohort grouping is a refinement of the unit grouping. The\n")
cat("   within-unit variance therefore splits into a between-cohort-\n")
cat("   within-unit part and a within-cohort part. Cells: corrected\n")
cat("   variances in (log10 parasites/mL)^2, and each as a percent of the\n")
cat("   corrected TOTAL.\n\n")

## cohort nested in unit?
nest <- tapply(G[["grp_init, trial x inoculum"]], G[["grp_sd, trial x cohort"]],
               \(x) length(unique(x)))
cat(sprintf("   cohorts sitting in exactly one grp_init unit: %d of %d%s\n\n",
            sum(nest == 1), length(nest),
            if (all(nest == 1)) "  (clean nesting)" else "  -- NOT NESTED, section invalid"))

V_tot <- max(0, var(m) - mean(e^2))
W_unit   <- RES[["grp_init, trial x inoculum"]]["W"]
W_cohort <- RES[["grp_sd, trial x cohort"]]["W"]
B_unit   <- RES[["grp_init, trial x inoculum"]]["B"]
B_coh_in_unit <- max(0, W_unit - W_cohort)
cat("   component                                    variance   % of total\n")
cat(sprintf("   between grp_init units                     %10.4f %11.1f%%\n", B_unit, 100 * B_unit / V_tot))
cat(sprintf("   between cohorts, within a unit             %10.4f %11.1f%%\n", B_coh_in_unit, 100 * B_coh_in_unit / V_tot))
cat(sprintf("   within cohort (genuinely per-series)       %10.4f %11.1f%%\n", W_cohort, 100 * W_cohort / V_tot))
cat(sprintf("   %-42s %10.4f %11.1f%%\n", "TOTAL (corrected)", V_tot, 100))
cat(sprintf("\n   Genuinely per-series sd: %.3f log10 units, a factor of %.2f in\n",
            sqrt(W_cohort), 10^sqrt(W_cohort)))
cat("   starting parasite load between two series in the same cohort.\n")

## ---- a sanity check on the correction ----------------------------------
cat("\n5. SANITY CHECK ON THE CORRECTION. If the 177 posterior means were\n")
cat("   pure noise around a per-group constant, the observed within-group\n")
cat("   variance would equal the mean sampling variance and the ratio below\n")
cat("   would be 1. A ratio well above 1 means there is real within-group\n")
cat("   structure that the correction has NOT explained away.\n\n")
cat("   grouping                       obs within / sampling\n")
for (k in names(G))
    cat(sprintf("   %-30s %21.2f\n", k, RES[[k]]["W_obs"] / RES[[k]]["V_samp"]))
cat("   series (each its own group)                     n/a (zero within by construction)\n")

## ---- the other per-series quantity in the model ------------------------
cat("\n6. IS THERE ANYTHING ELSE PER-SERIES IN ENTRY 75? Cells: every\n")
cat("   parameter in the fit whose dimension is 177, i.e. indexed by\n")
cat("   series. Anything NOT listed here cannot vary by series in this\n")
cat("   model, however much the data might want it to.\n\n")
pd <- f@par_dims
per_series <- names(pd)[vapply(pd, \(x) length(x) == 1L && identical(as.integer(x), 177L), TRUE)]
for (p in per_series) cat("   ", p, "\n", sep = "")
if (!length(per_series)) cat("   (none)\n")
cat("\n   And the dimensions of every other non-scalar parameter, for the\n")
cat("   record -- this is the map of what varies at what level in entry 75:\n\n")
for (p in names(pd)) {
    dd <- pd[[p]]
    if (!length(dd)) next
    lab <- switch(as.character(dd[1]),
                  "177" = " (series)", "27" = " (trial x cohort)",
                  "14" = " (trial x inoculum)", "13" = " (trial)", "")
    cat(sprintf("   %-22s [%s]%s\n", p, paste(dd, collapse = ", "), lab))
}

cat("\nDONE\n")
