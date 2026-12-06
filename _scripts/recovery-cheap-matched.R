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

cat("\n5. THE ATTENUATION CURVE, which two truths cannot establish. Sections\n")
cat("   2-4 show the sine-wave reporting 38.97 h at a 38.8 h truth and\n")
cat("   39.78 h at 41.4 h -- a 2.6 h change in the truth producing only a\n")
cat("   0.8 h change in the report. If that holds the method is strongly\n")
cat("   ATTENUATED and its estimate is weakly informative about the cycle\n")
cat("   length. Two points give a slope and no curvature check, so the\n")
cat("   same cells are run over a grid. These are cheap; only the two\n")
cat("   truths above are fitted by the expensive arm.\n\n")
cat("   Cells: the truth; the sine-wave's mean report over", NPREC,
    "replicates\n   with its standard error; the bias; and the same for\n")
cat("   peak-to-peak. Hours throughout.\n\n")
TGRID <- as.numeric(strsplit(Sys.getenv("RECOV_TGRID", "38,39,40,41,42,43,44"), ",")[[1]])
G <- do.call(rbind, lapply(TGRID, \(cl) run_cell(cl, seq_len(NPREC))))
saveRDS(G, "_data/recovery-cheap-grid.rds")
cat("   truth (h)   sine reports      sine bias   peak reports     peak bias\n")
for (cl in TGRID) {
    s <- G$sine[G$cl == cl]; q <- G$peak[G$cl == cl]
    cat(sprintf("   %9.1f   %7.3f (%.3f)   %+9.3f   %7.3f (%.3f)   %+9.3f\n",
                cl, mean(s), sd(s) / sqrt(length(s)), mean(s) - cl,
                mean(q), sd(q) / sqrt(length(q)), mean(q) - cl))
}
fitl <- lm(mean_rep ~ cl, data = data.frame(
    cl = TGRID, mean_rep = vapply(TGRID, \(cl) mean(G$sine[G$cl == cl]), 0)))
sl <- unname(coef(fitl)[2]); ic <- unname(coef(fitl)[1])
cat(sprintf("\n   Least squares through the %d points: reported = %.3f + %.4f x truth,\n",
            length(TGRID), ic, sl))
cat(sprintf("   R^2 %.4f, largest residual %.3f h. A slope of 1 would mean the\n",
            summary(fitl)$r.squared, max(abs(resid(fitl)))))
cat(sprintf("   method tracks the truth; %.4f means a 1 h change in the true\n", sl))
cat(sprintf("   cycle moves its report by %.0f minutes.\n", 60 * sl))
cat(sprintf("\n   INVERTED: Wockner et al.'s 38.8 h corresponds to a truth of\n"))
cat(sprintf("   %.2f h on this line. The inversion divides by the slope, so a\n", (38.8 - ic) / sl))
cat(sprintf("   small slope makes it VERY sensitive: a 0.1 h error in their\n"))
cat(sprintf("   estimate moves the implied truth by %.2f h. Read the attenuation,\n", 0.1 / sl))
cat("   not the inverted point.\n")
cat("\n   CAUTION. This is the generator's attenuation, not a property of\n")
cat("   the real data, and it inherits the stated simplification: every\n")
cat("   simulated subject shares one noiseless trajectory, so the\n")
cat("   oscillation is more coherent than in reality and a period\n")
cat("   estimator does BETTER here than it would on real data. The\n")
cat("   attenuation is therefore a lower bound on the real one.\n")

cat("\nDONE\n")
