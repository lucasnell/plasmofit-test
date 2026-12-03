## PDF of the visible-period figure for one b_shape: (A) the noiseless,
## detrended log10 circulating density over time at n_c 96, 192, and 384, and
## (B) the interval between successive peaks against the cycle_length that
## generated the trajectories. Same settings as nc-period-check.R and
## nc-period-figure.R: cycle_length 45.012 h, R 6.5, mu 0, b_offset 0.25,
## log10_total0 1, solved on a 0.25 h grid to 200 h, peaks refined by a
## parabola through each grid maximum. Deterministic: no noise, no fitting.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/nc-period-figure-pdf.R 400 [pdf path] > _data/nc-period-figure-bs400-<date>.txt
## writes reports/visible-period-bshape<b_shape>.pdf and
##        _data/nc-period-figure-bs<b_shape>-{trajectory,peaks}-<date>.csv

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(plasmofit)
    library(ggplot2)
    library(gridExtra)
})

args <- commandArgs(trailingOnly = TRUE)
BS <- if (length(args) >= 1) as.numeric(args[1]) else 400
CL <- 45.012; R <- 6.5; MU <- 0; DT <- 0.25
NCS <- c(96L, 192L, 384L)
ts <- seq(DT, 200, by = DT)
stamp <- format(Sys.Date())

one <- function(nc) {
    y0 <- plasmofit:::generate_starts(CL, nc, BS, 0.25, 1)
    y  <- plasmofit:::mat_exp_series(y0, CL, nc, R, MU, ts, DT)
    l  <- log10(y + 1)
    r  <- residuals(lm(l ~ ts))
    i  <- which(diff(sign(diff(r))) == -2) + 1
    i  <- i[i > 1 & i < length(r)]
    refine <- function(k) {
        y1 <- r[k - 1]; y2 <- r[k]; y3 <- r[k + 1]
        ts[k] + DT * 0.5 * (y1 - y3) / (y1 - 2 * y2 + y3)
    }
    pt <- vapply(i, refine, 0)
    list(traj  = data.frame(n_c = nc, t = ts, detrended = r),
         peaks = data.frame(n_c = nc, peak = seq_along(pt), t = pt,
                            detrended = r[i]))
}

out   <- lapply(NCS, one)
traj  <- do.call(rbind, lapply(out, `[[`, "traj"))
peaks <- do.call(rbind, lapply(out, `[[`, "peaks"))
ivals <- do.call(rbind, lapply(split(peaks, peaks$n_c), \(p) data.frame(
    n_c = p$n_c[-1], interval = seq_len(nrow(p) - 1), hours = diff(p$t))))

write.csv(traj, sprintf("_data/nc-period-figure-bs%g-trajectory-%s.csv", BS, stamp),
          row.names = FALSE)
write.csv(peaks, sprintf("_data/nc-period-figure-bs%g-peaks-%s.csv", BS, stamp),
          row.names = FALSE)

cat("Cells: peak times of the detrended log10 circulating density (h) and the\n",
    "intervals between successive peaks (h); generated noiselessly at\n",
    "cycle_length ", CL, " h, b_shape ", BS, ".\n\n", sep = "")
for (nc in NCS) {
    p <- peaks$t[peaks$n_c == nc]
    cat(sprintf("n_c %3d | peaks %s | intervals %s | last interval minus cycle_length %+.2f h\n",
                nc, paste(sprintf("%.2f", p), collapse = ", "),
                paste(sprintf("%.3f", diff(p)), collapse = ", "),
                tail(diff(p), 1) - CL))
}

## ---- figure ---------------------------------------------------------------
nc_lab <- function(x) factor(paste0("n_c ", x), levels = paste0("n_c ", NCS))
traj$series  <- nc_lab(traj$n_c)
peaks$series <- nc_lab(peaks$n_c)
ivals$series <- nc_lab(ivals$n_c)
cols <- setNames(c("#a8c4e8", "#5b8fd1", "#1f5fb4"), levels(traj$series))

last <- ivals[ivals$interval == max(ivals$interval), ]
dev_lab <- function(nc) {
    d <- last$hours[last$n_c == nc] - CL
    sprintf("%.2f h %s", abs(d), if (d < 0) "short" else "long")
}
title <- sprintf("b_shape %g: by the third interval the visible period is %s at n_c 96 and %s at n_c 384",
                 BS, dev_lab(96L), dev_lab(384L))

base_theme <- theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(size = 10.5, face = "bold"),
          legend.position = "top", legend.title = element_blank())

pa <- ggplot(traj, aes(t, detrended, colour = series)) +
    annotate("rect", xmin = 72, xmax = 200, ymin = -Inf, ymax = Inf,
             fill = "grey92") +
    geom_line(linewidth = 0.6) +
    geom_point(data = peaks, size = 1.6) +
    scale_colour_manual(values = cols) +
    scale_x_continuous(breaks = seq(0, 200, 50), expand = expansion(mult = 0.01)) +
    labs(title = "A. Circulating density over time, growth trend removed",
         subtitle = "Shaded: the observed window, 72 h onward",
         x = "hours since inoculation", y = "log10 density, detrended") +
    base_theme

pb <- ggplot(ivals, aes(interval, hours, colour = series)) +
    geom_hline(yintercept = CL, linetype = "dashed", colour = "grey45") +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2) +
    geom_text(data = last, aes(label = sprintf("%.2f h", hours)),
              hjust = -0.25, size = 3, show.legend = FALSE) +
    scale_colour_manual(values = cols) +
    scale_x_continuous(breaks = 1:3, labels = c("peaks 1 to 2", "peaks 2 to 3", "peaks 3 to 4"),
                       limits = c(0.7, 3.4)) +
    labs(title = "B. Time between successive peaks, against the cycle length that generated them",
         subtitle = sprintf("Dashed line: cycle_length %.2f h", CL),
         x = NULL, y = "hours") +
    base_theme + theme(legend.position = "none")

pdf_path <- if (length(args) >= 2) args[2] else sprintf("reports/visible-period-bshape%g.pdf", BS)
pdf(pdf_path, width = 8.5, height = 8)
grid.arrange(pa, pb, ncol = 1, heights = c(1.15, 1),
             top = grid::textGrob(title, gp = grid::gpar(fontsize = 11, fontface = "bold"),
                                  x = 0.02, hjust = 0),
             bottom = grid::textGrob(sprintf(paste0(
                 "Noiseless model trajectories: cycle_length %.2f h, b_shape %g, R 6.5, b_offset 0.25, log10_total0 1; no fitting.\n",
                 "Detrended = log10(density + 1) minus its straight-line trend over 0-200 h. Peak times refined between the 0.25 h solver steps."),
                 CL, BS),
                 gp = grid::gpar(fontsize = 8, col = "grey30"), x = 0.02, hjust = 0))
invisible(dev.off())
cat(sprintf("\nwrote %s\n", pdf_path))
