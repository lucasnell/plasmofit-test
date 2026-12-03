## Does regressing log10(circulating iRBC) on time measure the per-cycle
## multiplication rate, or does the circulating fraction trend and corrupt
## it? 2026-12-03, after Lucas pushed back on the slope argument in
## `_scripts/R-plausibility.R` section 2: the data and the model are BOTH
## circulating-only, and this project has already found that naive patterns
## in circulating iRBC mislead (findings.md, "The observable period is not
## the cycle_length parameter"; the 2026-10-28 correction that the apparent
## period depends on which marker times it).
##
## THE TEST. In the model the total population is exactly
## total0 * R^(t / cycle_length) -- the chain conserves mass and multiplies
## by R once per cycle -- while the observable is the circulating part,
## total * f(t), where f is the fraction of the age distribution not
## sequestered. If f has no trend over 72-216 h then
##     d log10(circulating) / dt = log10(R) / cycle_length
## and the regression measures what I claimed. If f trends, it does not, and
## the bound on cycle_length in R-plausibility.R section 5 is wrong by that
## amount.
##
## This computes f(t) directly from entry 75's posterior means through the
## likelihood's own forward map, so it is the model's answer, not an
## argument about it.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/circ-fraction-slope.R > _data/circ-fraction-slope-<date>.txt

.libPaths(c("/home2/lan68/plasmofit/.Rlib-t0",
            "/home/lan68/R/x86_64-pc-linux-gnu-library/4.6"))
suppressPackageStartupMessages({library(plasmofit); library(rstan); library(readr)})
options(width = 160)
D <- "_data/"

f75 <- readRDS(sprintf("%swock-fit-pb_t0series_sd27_nc768-pinned.rds", D))
s <- summary(f75)$summary
CL <- s["cycle_length[1]", "mean"]; RV <- s["R[1]", "mean"]
A  <- s["start_alpha[1]", "mean"];  B  <- s["start_beta[1]", "mean"]
NC <- 768L; W <- 24; MU <- 0
cat(sprintf("entry 75 posterior means: cycle_length %.3f h, R %.3f, start Beta(%.3f, %.3f) on [0, %g] h, n_c %d\n\n",
            CL, RV, A, B, W, NC))

tr <- function(ts) {
    M <- ceiling(max(ts) / 35) + 4; r_max <- M * NC + NC
    tau <- NC * ts / CL
    rl <- as.integer(pmax(1, floor(tau - 10 * sqrt(tau))))
    rh <- as.integer(ceiling(tau + 10 * sqrt(tau)))
    plasmofit:::ew_poly_series_win(CL, NC, W, A, B, 0, RV, MU, length(ts), ts,
                                   as.integer(M), as.integer(r_max),
                                   lgamma(1:r_max), (1:r_max) - 1, rl, rh,
                                   as.integer(pmax(1, ceiling(rl / NC - 1))),
                                   as.integer(floor((rh - 2) / NC + 1)))
}

cat("1. THE CIRCULATING FRACTION OVER THE OBSERVED WINDOW. The model's total\n")
cat("   population at time t is exactly total0 * R^(t/cycle_length); the\n")
cat("   forward map returns the CIRCULATING part. Their ratio is f(t). Cells:\n")
cat("   f at a grid of times through the window, computed at log10_total0 = 0\n")
cat("   so total0 = 1. f oscillates within each cycle, so what matters for a\n")
cat("   slope is whether its CYCLE-AVERAGE trends.\n\n")
tg <- seq(72, 216, by = 2)
yc <- tr(tg); tot <- RV^(tg / CL)
fr <- yc / tot
cat("    t (h)   circulating f(t)\n")
for (k in seq(1, length(tg), by = 8)) cat(sprintf("   %6.1f        %8.5f\n", tg[k], fr[k]))
## cycle-average of f, by averaging over one full cycle centred on each point
ca <- vapply(tg, function(t0) {
    u <- seq(t0 - CL/2, t0 + CL/2, length.out = 61); u <- u[u > 0]
    mean(tr(u) / RV^(u / CL))
}, 0)
cat(sprintf("\n   cycle-averaged f: %.5f at 72 h, %.5f at 144 h, %.5f at 216 h\n",
            ca[1], ca[which.min(abs(tg - 144))], ca[length(ca)]))
cat(sprintf("   change over the window: %+.2f%% of its value at 72 h\n",
            100 * (ca[length(ca)] / ca[1] - 1)))

cat("\n2. WHAT THAT DOES TO A SLOPE. Cells: the per-hour log10 growth of the\n")
cat("   TOTAL population, which is log10(R)/cycle_length and is what R means;\n")
cat("   the slope a regression recovers from the model's own noiseless\n")
cat("   CIRCULATING trajectory on the real observation times with a free\n")
cat("   intercept per series, exactly as _scripts/R-plausibility.R does to\n")
cat("   the data; and the same regression on the real data.\n\n")
pf <- read_csv(sprintf("%swockner-cleaned.csv", D), col_types = "cccdcdd")
pf$yhat <- NA_real_
for (idv in unique(pf$id)) {
    k <- which(pf$id == idv); ts <- pf$time[k]
    o <- order(ts); v <- tr(sort(ts)); pf$yhat[k[o]] <- v
}
sl_tot  <- log10(RV) / CL
sl_mod  <- coef(lm(log10(yhat) ~ 0 + id + time, data = pf))["time"]
m_dat   <- lm(log10(para) ~ 0 + id + time, data = pf)
sl_dat  <- coef(m_dat)["time"]; se_dat <- coef(summary(m_dat))["time", "Std. Error"]
cat(sprintf("   total population, log10(R)/cycle_length          %.6f log10/h\n", sl_tot))
cat(sprintf("   model's own circulating trajectory, regressed    %.6f log10/h\n", sl_mod))
cat(sprintf("   the real data, regressed                         %.6f +/- %.6f log10/h\n", sl_dat, se_dat))
cat(sprintf("\n   circulating-vs-total bias in the slope: %+.6f log10/h (%+.2f%%)\n",
            sl_mod - sl_tot, 100 * (sl_mod / sl_tot - 1)))

cat("\n3. THE CONSEQUENCE FOR THE BOUND. R-plausibility.R section 2 read R off\n")
cat("   the data's slope as 10^(slope * cycle_length). Cells: that naive\n")
cat("   reading, the same reading corrected by the circulating-vs-total bias\n")
cat("   measured above, and the model's own fitted R, all at entry 75's\n")
cat("   cycle length. If the naive reading is close to the fitted R the\n")
cat("   argument survives; if not, it does not.\n\n")
cat(sprintf("   naive from the data's slope      R = %6.2f\n", 10^(sl_dat * CL)))
cat(sprintf("   corrected for the f(t) trend     R = %6.2f\n", 10^((sl_dat - (sl_mod - sl_tot)) * CL)))
cat(sprintf("   entry 75's fitted R              R = %6.2f\n", RV))

cat("\n4. AND THE CYCLE-LENGTH CEILING, redone. cl_max = log10(R_max) / slope,\n")
cat("   using the bias-corrected slope rather than the raw one.\n\n")
slc <- sl_dat - (sl_mod - sl_tot)
cat("   ceiling on R   cl_max naive (h)   cl_max corrected (h)\n")
for (rm_ in c(18, 15, 14.4, 8))
    cat(sprintf("      %5.1f          %7.1f            %7.1f\n",
                rm_, log10(rm_) / sl_dat, log10(rm_) / slc))

cat("\nDONE\n")
