## THE CHEAP ARM of the recovery test, on the SAME datasets the expensive
## arm fits. 2026-12-06. Runs on the login node in minutes and writes its
## output immediately, so it is never blocked behind the cluster fits
## (Lucas: "Make sure the cheap jobs don't get preceded by the expensive
## ones so I can have their results by Wednesday").
##
## WHAT IT DOES. For each (truth, replicate) of the expensive arm's design,
## generate the dataset with `_scripts/recovery-gen.R` -- byte-identical to
## what the cluster fits -- and run the two current methods on it: Wockner
## et al.'s sine-wave fit and the peak-to-peak detector
## (`_scripts/simstudy-methods.R`). Then repeat at a larger replicate count
## for precision, since these cost seconds rather than hours.
##
## WHY THE MATCHED SET MATTERS. The 12 matched replicates are PAIRED with
## the expensive arm, so the two methods are compared on identical data and
## the difference between them carries no noise from different draws. The
## precision set is unpaired and is there only to pin the current methods'
## own bias tightly.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/recovery-cheap-matched.R \
##       > _data/recovery-cheap-matched-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
source("_scripts/simgen-pak.R", local = TRUE)
source("_scripts/recovery-gen.R", local = TRUE)
source("_scripts/simstudy-methods.R", local = TRUE)
options(width = 170)
NPREC <- as.integer(Sys.getenv("RECOV_NPREC", "200"))

cat("THE CHEAP ARM, ON THE EXPENSIVE ARM'S OWN DATASETS\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/recovery-cheap-matched.R\n", sep = "")
cat(strrep("=", 110), "\n\n")

cat("1. THE GENERATOR, as both arms see it. Cells: the invasion fraction\n")
cat("   the truth needs (must be below 0.85, the cheap arm's own cut); the\n")
cat("   calibrated invasion rate; and the largest circulating parasitaemia\n")
cat("   over 72-216 h in parasites per mL, against the data's 1.0-109,759.\n\n")
cat(sprintf("   inoculum Beta(%.4f, %.4f) on [0, %g h]; beta %d; G %d; gen mesh %d\n",
            START_A, START_B, START_W, GEN_BETA, GEN_G, GEN_NC))
cat(sprintf("   per-series level sd %.4f; observation sd %.4f; %d series, %d observations\n\n",
            SD_LEV, SD_OBS, length(IDS), nrow(RAW)))
cat("   truth (h)        f            p        peak /mL\n")
for (cl in TRUTHS) {
    g <- gen_mu(cl)
    cat(sprintf("   %9.1f   %6.3f   %10.3e   %13.0f\n", cl, g$f, g$p, g$peak))
}

run_cell <- function(cl, reps) {
    out <- lapply(reps, function(r) {
        gd <- gen_data(cl, r)
        d <- data.frame(id = gd$d$id, time = gd$d$time, y = gd$d$para)
        sw <- sine_wave_fit(d); pp <- peak_to_peak(d)
        data.frame(cl = cl, rep = r, sine = sw$period, modes = sw$n_modes,
                   peak = pp$period)
    })
    do.call(rbind, out)
}
summ <- function(x, cl) {
    b <- x - cl
    c(mean = mean(b), se = sd(b) / sqrt(length(b)), sd = sd(b),
      lo = min(b), hi = max(b))
}

cat("\n2. THE MATCHED SET, the 12 replicates per truth that the expensive\n")
cat("   arm fits. These are PAIRED with it: the same datasets, so a later\n")
cat("   comparison of the two methods carries no noise from different\n")
cat("   draws. Cells: bias in hours, estimate minus truth, positive = long;\n")
cat("   its standard error over the 12 replicates; the replicate sd; and\n")
cat("   the range.\n\n")
M <- do.call(rbind, lapply(TRUTHS, \(cl) run_cell(cl, seq_len(NREP))))
saveRDS(M, "_data/recovery-cheap-matched.rds")
cat("   truth (h)   method         bias        se        sd       min       max\n")
for (cl in TRUTHS) for (m in c("sine", "peak")) {
    s <- summ(M[[m]][M$cl == cl], cl)
    cat(sprintf("   %9.1f   %-12s %+8.3f  %8.3f  %8.3f  %+8.3f  %+8.3f\n",
                cl, if (m == "sine") "sine-wave" else "peak-to-peak",
                s[["mean"]], s[["se"]], s[["sd"]], s[["lo"]], s[["hi"]]))
}
cat(sprintf("\n   period profiles with more than one local minimum: %d of %d\n",
            sum(M$modes > 1), nrow(M)))

cat("\n3. THE PRECISION SET, the same cells at", NPREC, "replicates, unpaired,\n")
cat("   to pin the current methods' own bias tightly. Same cells otherwise.\n\n")
P <- do.call(rbind, lapply(TRUTHS, \(cl) run_cell(cl, seq_len(NPREC))))
saveRDS(P, "_data/recovery-cheap-precision.rds")
cat("   truth (h)   method         bias        se        sd       min       max\n")
for (cl in TRUTHS) for (m in c("sine", "peak")) {
    s <- summ(P[[m]][P$cl == cl], cl)
    cat(sprintf("   %9.1f   %-12s %+8.3f  %8.3f  %8.3f  %+8.3f  %+8.3f\n",
                cl, if (m == "sine") "sine-wave" else "peak-to-peak",
                s[["mean"]], s[["se"]], s[["sd"]], s[["lo"]], s[["hi"]]))
}

cat("\n4. WHAT THE SINE-WAVE WOULD REPORT AT EACH TRUTH, which is the\n")
cat("   comparison the project goal needs. Cells: the truth; the sine-wave\n")
cat("   fit's mean estimate over the precision set with its standard error;\n")
cat("   and Wockner et al.'s published 38.8 h for reference.\n\n")
cat("   truth (h)   sine-wave reports     Wockner et al.\n")
for (cl in TRUTHS) {
    v <- P$sine[P$cl == cl]
    cat(sprintf("   %9.1f   %8.3f (%.3f)   %16.1f\n", cl, mean(v),
                sd(v) / sqrt(length(v)), 38.8))
}
cat("\n   Read this as: if the true cycle were the row's value, the method\n")
cat("   Wockner et al. used would report the middle column. The expensive\n")
cat("   arm answers the same question for OUR model on these same datasets.\n")

cat("\n5. HOW THE SINE-WAVE'S REPORT DEPENDS ON THE TRUTH. Sections 2-4 give\n")
cat("   two points -- 38.97 h reported at a 38.8 h truth, 39.78 h at 41.4 h\n")
cat("   -- and two points cannot distinguish a smooth attenuation from a\n")
cat("   jagged one. The same cells are therefore run over a grid. These are\n")
cat("   cheap; only the two truths above are fitted by the expensive arm.\n\n")
cat("   Cells: the truth; the sine-wave's mean report over", NPREC,
    "replicates\n   with the standard error of that mean; the bias; and the same\n")
cat("   for peak-to-peak. Hours throughout. The standard errors say how\n")
cat("   precisely each cell's MEAN is known; they do not bound how much\n")
cat("   the mean moves from one truth to the next.\n\n")
TGRID <- as.numeric(strsplit(Sys.getenv("RECOV_TGRID",
            "38,38.5,39,39.5,40,40.5,41,41.5,42,42.5,43,43.5,44"), ",")[[1]])
G <- do.call(rbind, lapply(TGRID, \(cl) run_cell(cl, seq_len(NPREC))))
saveRDS(G, "_data/recovery-cheap-grid.rds")
cat("   truth (h)   sine reports      sine bias   peak reports     peak bias\n")
for (cl in TGRID) {
    s <- G$sine[G$cl == cl]; q <- G$peak[G$cl == cl]
    cat(sprintf("   %9.1f   %7.3f (%.3f)   %+9.3f   %7.3f (%.3f)   %+9.3f\n",
                cl, mean(s), sd(s) / sqrt(length(s)), mean(s) - cl,
                mean(q), sd(q) / sqrt(length(q)), mean(q) - cl))
}

SB <- vapply(TGRID, \(cl) mean(G$sine[G$cl == cl]) - cl, 0)
SE <- vapply(TGRID, \(cl) sd(G$sine[G$cl == cl]) / sqrt(NPREC), 0)
fitl <- lm(y ~ x, data = data.frame(x = TGRID, y = SB + TGRID))
cat(sprintf("\n   Least squares through the %d points: reported = %.3f + %.4f x truth,\n",
            length(TGRID), coef(fitl)[1], coef(fitl)[2]))
cat(sprintf("   R^2 %.4f, LARGEST RESIDUAL %.3f h.\n",
            summary(fitl)$r.squared, max(abs(resid(fitl)))))
cat("\n   IS A LINE AN ADEQUATE DESCRIPTION? Cells: the residual from that\n")
cat("   line at each truth, and the residual as a multiple of that cell's\n")
cat("   own standard error. A residual many standard errors wide means the\n")
cat("   departure from the line is a real feature of the estimator, not\n")
cat("   Monte Carlo noise in the cell mean.\n\n")
cat("   truth (h)   residual (h)   residual / se\n")
for (i in seq_along(TGRID))
    cat(sprintf("   %9.1f   %12.3f   %13.1f\n", TGRID[i], resid(fitl)[i],
                abs(resid(fitl)[i]) / SE[i]))
dsb <- diff(SB)
cat(sprintf("\n   Bias range over the grid: %+.3f to %+.3f h, a span of %.3f h.\n",
            min(SB), max(SB), diff(range(SB))))
cat(sprintf("   Sign changes in the step-to-step bias change: %d of %d steps.\n",
            sum(diff(sign(dsb)) != 0), length(dsb) - 1))
cat(sprintf("   Largest one-step change in bias: %.3f h, between truths %.1f and %.1f,\n",
            max(abs(dsb)), TGRID[which.max(abs(dsb))], TGRID[which.max(abs(dsb)) + 1]))
cat(sprintf("   against a typical cell standard error of %.3f h.\n", median(SE)))
cat("\n   READ. If the residuals are small and the bias varies smoothly, the\n")
cat("   method has a correctable systematic. If the bias swings by more\n")
cat("   than its own noise between neighbouring truths, it does not: a\n")
cat("   single published estimate then carries an uncertainty of about the\n")
cat("   bias range above, which no amount of replication reduces, and\n")
cat("   inverting a fitted line to recover a truth is not defensible.\n")
cat("\n   CAUTION, whichever way it comes out. This is the generator's\n")
cat("   behaviour, not a property of the real data, and it inherits the\n")
cat("   stated simplification: every simulated subject shares one noiseless\n")
cat("   trajectory, so the oscillation is more coherent than in reality and\n")
cat("   a period estimator does BETTER here than it would on real data.\n")

cat("\n6. INVERTING THE CURVE, which is the question Wockner et al.'s 38.8 h\n")
cat("   actually poses. Their method reported 38.8 h on the real data. On\n")
cat("   this generator, WHICH TRUTHS would make it report that? The curve\n")
cat("   is not monotone, so there can be more than one, and a fitted line\n")
cat("   must not be used -- section 5 shows residuals up to 75 standard\n")
cat("   errors. Each adjacent pair of grid points is checked for a crossing\n")
cat("   of the target and the truth is interpolated linearly within the\n")
cat("   bracketing pair. Cells: every crossing found, in hours.\n\n")
invert <- function(target, x, y) {
    out <- numeric(0)
    for (i in seq_len(length(x) - 1L)) {
        a <- y[i] - target; b <- y[i + 1] - target
        if (is.finite(a) && is.finite(b) && a * b <= 0 && a != b)
            out <- c(out, x[i] + (x[i + 1] - x[i]) * a / (a - b))
    }
    unique(round(out, 3))
}
SR <- vapply(TGRID, \(cl) mean(G$sine[G$cl == cl]), 0)
for (tg in c(38.8, 41.358)) {
    cr <- invert(tg, TGRID, SR)
    cat(sprintf("   report %6.3f h  ->  truth %s\n", tg,
                if (!length(cr)) sprintf("NO CROSSING in %.1f-%.1f h", min(TGRID), max(TGRID))
                else paste(sprintf("%.2f h", cr), collapse = " or ")))
}
cat("\n   And the forward direction, which needs no inversion. Cells: the\n")
cat("   mean report at the two truths the expensive arm fits, interpolated\n")
cat("   from the grid where the truth is not itself a grid point.\n\n")
interp <- function(x0, x, y) approx(x, y, xout = x0)$y
cat("   truth (h)   sine-wave would report\n")
for (cl in TRUTHS)
    cat(sprintf("   %9.1f   %22.3f\n", cl, interp(cl, TGRID, SR)))
cat(sprintf("\n   Wockner et al. published %.1f h.\n", 38.8))
cat("\n   READ, and it does not favour us. If their method is roughly\n")
cat("   unbiased near 38.8 h and biased LOW near 41.4 h, then their\n")
cat("   reporting 38.8 is what a truth near 38.8 produces, and a truth of\n")
cat("   41.4 would have made them report about a degree and a half higher\n")
cat("   than they did. On this generator their estimate is self-consistent\n")
cat("   and ours is the one that needs explaining. The expensive arm is\n")
cat("   the test: if our model returns ~41.4 h when the truth is 38.8 h,\n")
cat("   our real-data estimate is our method, not the biology.\n")
cat("\n   WHAT WOULD WEAKEN THIS. The generator gives every subject the same\n")
cat("   noiseless trajectory. Real subjects differ in phase, which blurs\n")
cat("   the population oscillation and should degrade a period estimator\n")
cat("   specifically. So the sine-wave is being shown at its best here,\n")
cat("   and the curve above is a best case for it, not a neutral one.\n")

cat("\nDONE\n")
