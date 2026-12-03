## Does the peak-to-peak interval measure the cycle, or the waveform's shape?
## Same noiseless trajectories as nc-period-check.R (cycle_length 45.012 h,
## R 6.5, mu 0, b_offset 0.25, log10_total0 1, 0.25 h grid to 200 h), timed by
## three phase markers: (1) peaks of the detrended log10 series (what the
## figure uses), (2) peaks of the raw log10 series, which has no detrending,
## and (3) upward crossings of the trend line, on the rising edge after each
## burst. If the cycle itself repeats every cycle_length, any marker whose
## intervals differ from it is reading a change in waveform shape.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/nc-period-markers.R > _data/nc-period-markers-<date>.txt

suppressPackageStartupMessages(library(plasmofit))

CL <- 45.012; R <- 6.5; MU <- 0; DT <- 0.25
ts <- seq(DT, 200, by = DT)

refine_max <- function(r, k) {
    y1 <- r[k - 1]; y2 <- r[k]; y3 <- r[k + 1]
    ts[k] + DT * 0.5 * (y1 - y3) / (y1 - 2 * y2 + y3)
}
local_max <- function(r) {
    i <- which(diff(sign(diff(r))) == -2) + 1
    vapply(i[i > 1 & i < length(r)], \(k) refine_max(r, k), 0)
}
up_cross <- function(r) {
    i <- which(r[-length(r)] < 0 & r[-1] >= 0)
    ts[i] + DT * (-r[i]) / (r[i + 1] - r[i])   # linear interpolation
}

cat("Cells: intervals (h) between successive markers; cycle_length ", CL, " h.\n",
    "detrended peaks = maxima of log10(y+1) minus its linear trend over 0-200 h;\n",
    "raw peaks = maxima of log10(y+1); rising edge = upward crossings of the trend.\n",
    sep = "")
for (bs in c(15, 400)) for (nc in c(96L, 384L)) {
    y0 <- plasmofit:::generate_starts(CL, nc, bs, 0.25, 1)
    l  <- log10(plasmofit:::mat_exp_series(y0, CL, nc, R, MU, ts, DT) + 1)
    r  <- residuals(lm(l ~ ts))
    f  <- function(x) paste(sprintf("%.2f", diff(x)), collapse = ", ")
    cat(sprintf("\nb_shape %3g, n_c %3d\n  detrended peaks: %s\n  raw peaks:       %s\n  rising edge:     %s\n",
                bs, nc, f(local_max(r)), f(local_max(l)), f(up_cross(r))))
}
