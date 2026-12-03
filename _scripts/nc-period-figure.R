## Data for the shared report's visible-period figure: the noiseless, detrended
## log10 circulating density that nc-period-check.R measures, on a 1 h grid,
## and its peak times. Same settings as nc-period-check.R (cycle_length
## 45.012 h, R 6.5, mu 0, b_offset 0.25, log10_total0 1, b_shape 15, solved on
## a 0.25 h grid to 200 h), at n_c 96, 192, and 384. Deterministic: no noise,
## no fitting.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/nc-period-figure.R
## writes _data/nc-period-figure-trajectory-<date>.csv and
##        _data/nc-period-figure-peaks-<date>.csv, and prints a summary.

suppressPackageStartupMessages(library(plasmofit))

CL <- 45.012; R <- 6.5; MU <- 0; DT <- 0.25; BS <- 15
ts <- seq(DT, 200, by = DT)
stamp <- format(Sys.Date())

one <- function(nc) {
    y0 <- plasmofit:::generate_starts(CL, nc, BS, 0.25, 1)
    y  <- plasmofit:::mat_exp_series(y0, CL, nc, R, MU, ts, DT)
    l  <- log10(y + 1)
    r  <- residuals(lm(l ~ ts))
    i  <- which(diff(sign(diff(r))) == -2) + 1
    refine <- function(k) {
        y1 <- r[k - 1]; y2 <- r[k]; y3 <- r[k + 1]
        ts[k] + DT * 0.5 * (y1 - y3) / (y1 - 2 * y2 + y3)
    }
    keep <- abs(ts %% 1) < 1e-9
    list(traj = data.frame(n_c = nc, t = ts[keep], detrended = round(r[keep], 4)),
         peaks = data.frame(n_c = nc, peak = seq_along(i), t = round(vapply(i, refine, 0), 3)))
}

out <- lapply(c(96L, 192L, 384L), one)
traj  <- do.call(rbind, lapply(out, `[[`, "traj"))
peaks <- do.call(rbind, lapply(out, `[[`, "peaks"))
write.csv(traj,  sprintf("_data/nc-period-figure-trajectory-%s.csv", stamp), row.names = FALSE)
write.csv(peaks, sprintf("_data/nc-period-figure-peaks-%s.csv", stamp), row.names = FALSE)

cat("Cells: peak times of the detrended log10 circulating density (h) and the\n",
    "intervals between successive peaks (h); generated at cycle_length ", CL,
    " h, b_shape ", BS, ".\n\n", sep = "")
for (nc in c(96L, 192L, 384L)) {
    p <- peaks$t[peaks$n_c == nc]
    cat(sprintf("n_c %3d | peaks %s | intervals %s\n", nc,
                paste(sprintf("%.2f", p), collapse = ", "),
                paste(sprintf("%.3f", diff(p)), collapse = ", ")))
}
cat(sprintf("\nrows written: trajectory %d, peaks %d\n", nrow(traj), nrow(peaks)))
