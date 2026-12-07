## HOW MUCH PHASE DIFFERENCE DID THE PER-UNIT FITS ACTUALLY IMPLY?
## 2026-12-07, Lucas: "When we fit multiple phases, how much of a
## difference among phases was implied by the fits?"
##
## WHY THE RECORDED NUMBER NEEDS REDOING. `claude/findings.md` and
## `TODO.md` quote entry 63's per-unit phases as spanning "7.75 to
## 38.92 h". That is a LINEAR min-to-max on a CIRCULAR quantity: the
## phase is an angle on a ~41 h cycle, so 7.75 and 38.92 are 10.3 h apart
## going one way round and 31.2 h the other. Quoting the larger number
## makes the spread look like three quarters of a cycle when it may be a
## quarter. Everything below is computed with circular statistics and the
## linear range is shown only for continuity with the old note.
##
## THE TWO FITS THAT HAVE ONE. Both are per `grp_init` unit, 14 units:
##   entry 63  `np_start13phase_ncp_ad99_nc384_t` -- `start_dist` 4, a
##             windowed start at a per-unit phase, `start_phase` as a
##             fraction of the cycle. Passes the gate.
##   entry 54  `np_wide_total0_nc384_t` -- `start_dist` 0, a wrapped Beta
##             over the whole cycle, `b_offset` as a fraction of the
##             cycle. The same role, a different start family.
##
## HOW MUCH OF THE SPREAD IS REAL. Each unit's phase is itself estimated
## with uncertainty, and a spread of point estimates is inflated by it --
## the same correction that retracted the per-series phase on 2026-12-04
## (observed sd 3.51 h against an rms sampling se of 2.72 h, leaving
## 2.22 h). Section 3 does it here: the between-unit circular variance
## against the mean within-unit posterior circular variance.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/phase-spread.R \
##       > _data/phase-spread-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(rstan))
options(width = 170)

FITS <- list(
    list(e = "63", cfg = "np_start13phase_ncp_ad99_nc384_t", par = "start_phase",
         what = "start_dist 4, windowed start at a per-unit phase"),
    list(e = "54", cfg = "np_wide_total0_nc384_t", par = "b_offset",
         what = "start_dist 0, wrapped Beta over the whole cycle"))

## circular summaries for angles given as a FRACTION of a cycle in [0, 1)
circ <- function(frac) {
    th <- 2 * pi * frac
    C <- mean(cos(th)); S <- mean(sin(th))
    Rbar <- sqrt(C^2 + S^2)
    mu <- (atan2(S, C) / (2 * pi)) %% 1
    ## circular sd in RADIANS, Mardia: sqrt(-2 log Rbar)
    list(mean = mu, Rbar = Rbar,
         sd_frac = if (Rbar > 0) sqrt(-2 * log(Rbar)) / (2 * pi) else NA_real_)
}
## smallest separation between two phases, as a fraction of a cycle
sep <- function(a, b) { d <- abs(a - b) %% 1; pmin(d, 1 - d) }

cat("PHASE SPREAD IMPLIED BY THE PER-UNIT FITS\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/phase-spread.R\n", sep = "")
cat(strrep("=", 120), "\n\n")

for (F in FITS) {
    p <- sprintf("_data/wock-fit-%s.rds", F$cfg)
    if (!file.exists(p)) { cat("entry", F$e, ": fit not found\n\n"); next }
    f <- readRDS(p)
    a <- extract(f, pars = F$par, permuted = FALSE)      # iter x chain x unit
    if (!prod(dim(a))) { cat("entry", F$e, ": no", F$par, "\n\n"); next }
    cl <- mean(extract(f, "cycle_length", permuted = FALSE))
    nU <- dim(a)[3]
    ## per-unit posterior circular mean and circular sd, from the draws
    pm <- numeric(nU); psd <- numeric(nU)
    for (u in seq_len(nU)) {
        z <- circ(as.vector(a[, , u]) %% 1)
        pm[u] <- z$mean; psd[u] <- z$sd_frac
    }
    b <- circ(pm)

    cat(sprintf("ENTRY %s (%s), %s, %d units, mean cycle_length %.3f h\n",
                F$e, F$cfg, F$what, nU, cl))
    cat("\n1. THE UNITS. Cells: each unit's posterior circular mean phase as a\n")
    cat("   fraction of a cycle and in hours; its own posterior circular sd in\n")
    cat("   hours; and its separation from the overall circular mean, measured\n")
    cat("   the SHORT way round, which is at most half a cycle.\n\n")
    cat("   unit   phase (frac)   phase (h)   post sd (h)   from mean (h)\n")
    o <- order(pm)
    for (u in o)
        cat(sprintf("   %4d   %12.4f   %9.3f   %11.3f   %13.3f\n", u, pm[u],
                    pm[u] * cl, psd[u] * cl, sep(pm[u], b$mean) * cl))

    cat("\n2. THE SPREAD. Cells: the circular mean; the circular sd (Mardia,\n")
    cat("   sqrt(-2 log Rbar)); the mean resultant length Rbar, which is 1 for\n")
    cat("   identical phases and 0 for phases spread evenly round the cycle;\n")
    cat("   the largest separation between ANY TWO units the short way round;\n")
    cat("   and the LINEAR min-to-max for continuity with the old note, which\n")
    cat("   is the number that should not be quoted.\n\n")
    pw <- outer(pm, pm, sep)
    cat(sprintf("   circular mean               %8.3f h  (fraction %.4f)\n", b$mean * cl, b$mean))
    cat(sprintf("   circular sd                 %8.3f h  (%.1f%% of a cycle)\n",
                b$sd_frac * cl, 100 * b$sd_frac))
    cat(sprintf("   mean resultant length Rbar  %8.4f\n", b$Rbar))
    cat(sprintf("   largest pairwise separation %8.3f h  (max possible %.3f h)\n",
                max(pw) * cl, cl / 2))
    cat(sprintf("   LINEAR min-to-max           %8.3f h  (%.3f to %.3f h) -- misleading\n",
                (max(pm) - min(pm)) * cl, min(pm) * cl, max(pm) * cl))

    cat("\n3. HOW MUCH IS REAL. A spread of point estimates is inflated by each\n")
    cat("   unit's own uncertainty. Cells: the between-unit circular variance\n")
    cat("   (circular sd squared, in h^2); the mean within-unit posterior\n")
    cat("   circular variance; their difference, floored at zero; and the\n")
    cat("   noise-corrected sd. A corrected sd near zero would mean the units\n")
    cat("   are consistent with sharing one phase.\n\n")
    vb <- (b$sd_frac * cl)^2
    vw <- mean((psd * cl)^2)
    cat(sprintf("   between-unit variance        %9.4f h^2  (sd %.3f h)\n", vb, sqrt(vb)))
    cat(sprintf("   mean within-unit variance    %9.4f h^2  (sd %.3f h)\n", vw, sqrt(vw)))
    cat(sprintf("   corrected between variance   %9.4f h^2\n", max(0, vb - vw)))
    cat(sprintf("   NOISE-CORRECTED phase sd     %9.3f h  (%.1f%% of a cycle)\n",
                sqrt(max(0, vb - vw)), 100 * sqrt(max(0, vb - vw)) / cl))
    cat(sprintf("   ratio of between to within sd %8.2f\n\n", sqrt(vb / vw)))
    rm(f, a); gc(FALSE)
    cat(strrep("-", 110), "\n\n")
}

cat("FOR CONTEXT. The 2026-12-04 audit retracted the PER-SERIES phase on\n")
cat("exactly this correction: an observed sd of 3.51 h against an rms\n")
cat("sampling se of 2.72 h leaves 2.22 h, and the WITHIN-COHORT component\n")
cat("vanishes entirely, so the evidence supports a per-COHORT phase and not\n")
cat("a per-series one. The units here are `grp_init`, trial x inoculum,\n")
cat("which is coarser than cohort.\n")
cat("\nDONE\n")
