## Evidence for choosing `n_c` and for costing a PER-SERIES log10_total0,
## ahead of the two entry-71 variants Lucas asked for. 2026-12-03.
##
## Three things the design decision needs and none of which is on record:
##
##   1. Is log10_total0 a PURE MULTIPLICATIVE SCALE on the trajectory? If it
##      is, a per-series total0 does not need its own trajectory, and the
##      combo explosion below is avoidable with a package change rather than
##      paid for in wall time.
##   2. How many trajectory combos does each grouping imply? The likelihood
##      dedups on (grp_init, grp_cl, grp_R); moving log10_total0 to the
##      series means grp_init = series, so this is the cost multiplier.
##   3. How does `ew_poly_series_win` -- the function the LIKELIHOOD calls,
##      not mat_exp_series -- scale in time and hold accuracy above n_c 384?
##      The recorded 2.9x-per-doubling is whole-fit wall time, which mixes
##      the forward map with the sampler's leapfrog count.
##
## Single-threaded, seconds to a few minutes; runs on the login node.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/nc-choice-probe.R > _data/nc-choice-probe-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(plasmofit))
options(width = 150)

D <- readRDS("_data/wock-data-pcl_startw24_ad99_nc384_t-pinned.rds")
## entry 71's posterior means, so the probe sits where the fit actually is
CL <- 41.022; A <- 1.186; B <- 4.981; W <- 24; RR <- 12.0; MU <- 0

trunc_for <- function(n_c, ts, min_cl = 35, max_cl = 50) {
    M <- ceiling(max(ts) / min_cl) + 4
    r_max <- M * n_c + n_c
    tau <- n_c * ts / CL
    r_lo <- as.integer(pmax(1, floor(tau - 10 * sqrt(tau))))
    r_hi <- as.integer(ceiling(tau + 10 * sqrt(tau)))
    list(M = as.integer(M), r_max = as.integer(r_max),
         lgam = lgamma(1:r_max), r_less1 = (1:r_max) - 1,
         r_lo = r_lo, r_hi = r_hi,
         m_lo = as.integer(pmax(1, ceiling(r_lo / n_c - 1))),
         m_hi = as.integer(floor((r_hi - 2) / n_c + 1)))
}
series_win <- function(n_c, ts, lt0, R = RR) {
    k <- trunc_for(n_c, ts)
    plasmofit:::ew_poly_series_win(CL, n_c, W, A, B, lt0, R, MU, length(ts), ts,
                                   k$M, k$r_max, k$lgam, k$r_less1,
                                   k$r_lo, k$r_hi, k$m_lo, k$m_hi)
}

cat("1. IS log10_total0 A PURE SCALE? The chain is linear and\n")
cat("   windowed_beta_starts returns total0 * softmax(...), so the whole\n")
cat("   trajectory should be proportional to 10^log10_total0. Cells: the\n")
cat("   maximum over 13 observation times of |y(lt0)/y(0) / 10^lt0 - 1|,\n")
cat("   which is 0 if the proportionality is exact.\n\n")
ts13 <- seq(72, 216, length.out = 13)
y0 <- series_win(384L, ts13, 0)
cat("   log10_total0   max relative departure from exact proportionality\n")
worst <- 0
for (lt0 in c(-2, -1, -0.5, 0.5, 1, 2, 3)) {
    yl <- series_win(384L, ts13, lt0)
    e <- max(abs(yl / y0 / 10^lt0 - 1)); worst <- max(worst, e)
    cat(sprintf("   %12.1f   %.3e\n", lt0, e))
}
cat(sprintf("\n   worst %.3e -- log10_total0 IS a pure scale on the trajectory.\n", worst))
stopifnot(worst < 1e-10)

cat("\n2. TRAJECTORY COMBOS PER GROUPING. The likelihood evaluates one\n")
cat("   trajectory per distinct (grp_init, grp_cl, grp_R) and reuses it for\n")
cat("   every series and observation sharing that key. Cells: the number of\n")
cat("   distinct keys, and the observations each trajectory serves on\n")
cat("   average, over the 177 series and 1130 observations of these data.\n\n")
nobs_per_series <- D$n_obs
series_init <- D$grp_init; series_cl <- D$grp_cl; series_R <- D$grp_R
combos <- function(gi, gc, gr) length(unique(paste(gi, gc, gr, sep = "_")))
now  <- combos(series_init, series_cl, series_R)
pser <- combos(seq_along(series_init), series_cl, series_R)
cat(sprintf("   entry 71 as run   (grp_init = trial x inoculum, 14 levels): %3d combos, %6.1f obs each\n",
            now, sum(nobs_per_series) / now))
cat(sprintf("   per-series total0 (grp_init = series, 177 levels):          %3d combos, %6.1f obs each\n",
            pser, sum(nobs_per_series) / pser))
cat(sprintf("\n   forward-map work multiplier: %.1fx\n", pser / now))

cat("\n3. COST AND ACCURACY OF ew_poly_series_win ABOVE n_c 384. This is the\n")
cat("   function the likelihood calls. Cells: seconds for ONE 13-point\n")
cat("   trajectory, median of 5 runs; the cost relative to n_c 384; the\n")
cat("   implied per-cycle CV of one parasite's cycle duration, 1/sqrt(n_c),\n")
cat("   and the sd in hours it gives at cycle_length 41.02 h; and the max\n")
cat("   relative difference against mat_exp_series over the same 13 times,\n")
cat("   which is the independent forward map behind run_check.\n\n")
cat("   Timing loops the call NREP times and divides, since one call is below\n")
cat("   the clock's resolution; `14 traj` and `177 traj` are that per-call\n")
cat("   cost times the combo counts of section 2, i.e. the forward-map work\n")
cat("   in one gradient under each grouping.\n\n")
NREP <- 400L
cat("   n_c    ms/traj   rel 384   14 traj   177 traj   CV of one cycle   sd (h)   max rel diff vs mat_exp\n")
t384 <- NA
for (n_c in c(384L, 512L, 768L, 1024L)) {
    tm <- system.time(for (i in seq_len(NREP)) series_win(n_c, ts13, 0))[["elapsed"]] / NREP
    if (n_c == 384L) t384 <- tm
    yw <- series_win(n_c, ts13, 0)
    y0v <- plasmofit:::generate_starts_win(CL, n_c, W, A, B, 0)
    ym <- plasmofit:::mat_exp_series(y0v, CL, n_c, RR, MU, ts13, 0.01)
    e <- max(abs(yw - ym) / pmax(ym, 1e-300))
    cat(sprintf("  %5d  %8.3f  %7.2fx  %7.3f s  %7.3f s   %13.2f%%   %6.2f   %.3e\n",
                n_c, 1000 * tm, tm / t384, 14 * tm, 177 * tm,
                100 / sqrt(n_c), CL / sqrt(n_c), e))
}

cat("\n4. WHAT THE EXTERNAL ANCHOR SAYS. Park et al. (2020) Table 1, burst-to-\n")
cat("   burst time-lapse of single 3D7 parasites, splits the interval into a\n")
cat("   persistent per-parasite part (sigma_i) and a per-cycle part\n")
cat("   (sigma_k). Only sigma_k is what n_c represents. Cells: their mean\n")
cat("   period and sigma_k, the CV those give, and the n_c that CV implies,\n")
cat("   1/CV^2. From claude/findings.md, 'Park et al. (2020) is the anchor'.\n\n")
PK <- data.frame(rep = c("synchronized 1", "synchronized 2", "unsynchronized 1"),
                 period = c(54.0, 57.3, 57.5), sk = c(1.7, 2.7, 5.0))
cat("   replicate            mean period   sigma_k   CV      implied n_c\n")
for (i in seq_len(nrow(PK))) {
    cv <- PK$sk[i] / PK$period[i]
    cat(sprintf("   %-18s   %8.1f h  %6.1f h   %5.2f%%  %10.0f\n",
                PK$rep[i], PK$period[i], PK$sk[i], 100 * cv, 1 / cv^2))
}
cat("\n   The ring-selected IBSM inoculum makes the SYNCHRONIZED replicates the\n")
cat("   right analogue, so the anchor is n_c between 450 and 1009.\n")

cat("\nDONE\n")
