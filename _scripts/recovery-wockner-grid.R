## DOES PMRLC's ERROR WAVE IN THE TRUTH, as the period estimator's does?
## 2026-12-07, Lucas: "Think it's worth also checking whether PMRLC changes
## across the same cycle lengths used to find the wave with their
## cycle_length estimator?"
##
## WHY IT IS A CLEAN TEST. `_scripts/recovery-cheap-matched.R` found the
## sine-wave's CYCLE LENGTH bias to be a smooth but strongly non-monotone
## wave over truths 38-44 h, spanning 2.816 h, with residuals from a line up
## to 75 times a cell's standard error -- deterministic aliasing of the
## oscillation against the fixed 12-hourly design, not noise. PMRLC is
## 10^(m * period) with BOTH the growth `m` and the `period` fitted per
## subject, so if the period waves, PMRLC inherits it unless the two happen
## to cancel.
##
## And the target does not move. `R0 = beta * f * exp(-muR * alpha)` with
## `f = pak_R0_from_G(G, n) / (beta * exp(-muR * alpha))`, so
## **R0 = pak_R0_from_G(G, n) exactly, independent of the cycle length**.
## Section 1 asserts that. So every wiggle in PMRLC's bias against R0 is
## the estimator, with nothing moving underneath it -- which is not true of
## the observable `PMR_circ`, reported beside it, which does vary with the
## truth.
##
## METHOD. The same driver as `_scripts/recovery-wockner-arm.R`: generate
## the recovery test's own noisy datasets with `gen_data(cl, rep)` and fit
## them with `_scripts/wockner-sinewave.R` through `WOCK_FILE`, so these are
## Wockner et al.'s methods as published, not a reimplementation. Medians
## over the 177 subjects within a replicate, then the mean over replicates.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/recovery-wockner-grid.R \
##       > _data/recovery-wockner-grid-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
source("_scripts/simgen-pak.R", local = TRUE)
Sys.setenv(RECOV_ARM = "main")
source("_scripts/recovery-gen.R", local = TRUE)
options(width = 175)
GRID <- as.numeric(strsplit(Sys.getenv("RECOV_WGRID",
          "38,38.5,39,39.5,40,40.5,41,41.5,42,42.5,43,43.5,44"), ",")[[1]])
NR <- as.integer(Sys.getenv("RECOV_WREP", "6"))
muR <- 1 / 115
DIR <- "_data/recovery-wockner/"
dir.create(DIR, showWarnings = FALSE)

cat("DOES PMRLC's ERROR WAVE IN THE TRUTH?\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/recovery-wockner-grid.R\n", sep = "")
cat(strrep("=", 130), "\n\n")

cat("1. THE TARGET DOES NOT MOVE. R0 = beta*f*exp(-muR*alpha) with f chosen\n")
cat("   to hit the growth target, which makes R0 = pak_R0_from_G(G, n),\n")
cat("   independent of the cycle length. Asserted across the grid so the\n")
cat("   wave check cannot be an artefact of a moving target. PMR_circ, the\n")
cat("   realised circulating growth a fit can see, DOES move and is shown.\n\n")
TT <- list()
for (cl in GRID) {
    f <- pak_f_for_G(GEN_G, GEN_BETA, cl / 24)
    p <- pak_p_for_G(GEN_G, GEN_BETA, cl / 24)
    s <- pak_simulate(cl, NA, GEN_BETA, T0, START_A, START_B, START_W,
                      GEN_NC, 240, 1 / 60, p = p)
    k <- s$time >= 72 & s$time <= 216 & s$circulating > 0
    TT[[as.character(cl)]] <- c(
        R0 = GEN_BETA * f * exp(-muR * cl / 24),
        PMR_circ = exp(coef(lm(log(s$circulating[k]) ~ s$time[k]))[[2]] * cl))
}
R0v <- vapply(TT, \(z) z[["R0"]], 0)
cat(sprintf("   R0 across the %d truths: %.4f to %.4f (span %.2e) -- constant\n",
            length(GRID), min(R0v), max(R0v), diff(range(R0v))))
stopifnot(diff(range(R0v)) < 1e-9)
cat(sprintf("   PMR_circ across the same truths: %.3f to %.3f (span %.3f)\n\n",
            min(vapply(TT, \(z) z[["PMR_circ"]], 0)),
            max(vapply(TT, \(z) z[["PMR_circ"]], 0)),
            diff(range(vapply(TT, \(z) z[["PMR_circ"]], 0)))))

RSCRIPT <- file.path(R.home("bin"), "Rscript")
one <- function(cl, rep) {
    tag <- sprintf("grid-cl%s-rep%02d", sub("[.]", "p", format(cl, nsmall = 1)), rep)
    rds <- sprintf("_data/wockner-sinewave-%s.rds", tag)
    if (!file.exists(rds)) {
        gd <- gen_data(cl, rep)
        csv <- sprintf("%s%s.csv", DIR, tag)
        write.csv(gd$d, csv, row.names = FALSE)
        st <- system2(RSCRIPT, c("--vanilla", "_scripts/wockner-sinewave.R"),
                      env = c(sprintf("WOCK_FILE=%s", csv),
                              sprintf("WOCK_TAG=%s", tag), "WOCK_OVERALL=0"),
                      stdout = sprintf("%s%s.log", DIR, tag),
                      stderr = sprintf("%s%s.err", DIR, tag))
        if (st != 0 || !file.exists(rds)) { message("  FAILED: ", tag); return(NULL) }
    }
    z <- readRDS(rds)
    med <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
    data.frame(cl = cl, rep = rep, pmrlc = med(z$pmr$pmrlc_sw),
               pmr48 = med(z$pmr$pmr48_sw), lc = med(z$subject$sw_lc),
               m_sw = med(z$subject$sw_m_used))
}
cat(sprintf("2. RUNNING %d replicates at each of %d truths.\n\n", NR, length(GRID)))
A <- list()
for (cl in GRID) for (r in seq_len(NR)) {
    v <- one(cl, r); if (!is.null(v)) A[[length(A) + 1]] <- v
}
A <- do.call(rbind, A)
saveRDS(A, "_data/recovery-wockner-grid.rds")

cat("3. PMRLC ACROSS THE TRUTH GRID. Cells: the mean over replicates of the\n")
cat("   per-replicate median over 177 subjects, with its standard error;\n")
cat("   the bias against the CONSTANT R0, in percent; the median fitted\n")
cat("   life cycle in hours and its error against the truth, for comparison\n")
cat("   with the period wave; and the median fitted growth rate per day.\n\n")
cat("   truth    PMRLC      se   bias vs R0     fitted lc   lc error    growth m\n")
S <- data.frame()
for (cl in GRID) {
    x <- A[A$cl == cl, ]; if (!nrow(x)) next
    m <- mean(x$pmrlc, na.rm = TRUE); se <- sd(x$pmrlc, na.rm = TRUE) / sqrt(nrow(x))
    b <- 100 * (m - TT[[as.character(cl)]][["R0"]]) / TT[[as.character(cl)]][["R0"]]
    lc <- mean(x$lc, na.rm = TRUE)
    S <- rbind(S, data.frame(cl = cl, pmrlc = m, se = se, bias = b, lc = lc))
    cat(sprintf("   %5.1f  %8.3f %7.3f   %+8.2f%%   %9.2f   %+8.2f   %9.3f\n",
                cl, m, se, b, lc, lc - cl, mean(x$m_sw, na.rm = TRUE)))
}

cat("\n4. IS IT A WAVE? Cells: the span of PMRLC's bias over the grid; a\n")
cat("   least-squares line through it and its largest residual, expressed\n")
cat("   in units of a cell's own standard error; and how many of the\n")
cat("   step-to-step changes reverse sign. A residual many standard errors\n")
cat("   wide, with few sign reversals, is a smooth wave rather than noise\n")
cat("   -- which is what the period estimator showed.\n\n")
fit <- lm(bias ~ cl, data = S)
se_pct <- 100 * S$se / R0v[1]
d <- diff(S$bias)
cat(sprintf("   PMRLC bias span over the grid:      %+.2f%% to %+.2f%% (span %.2f points)\n",
            min(S$bias), max(S$bias), diff(range(S$bias))))
cat(sprintf("   least-squares line: slope %+.3f %%/h, R^2 %.4f\n",
            coef(fit)[2], summary(fit)$r.squared))
cat(sprintf("   largest residual: %.2f points = %.1f standard errors of its cell\n",
            max(abs(resid(fit))), max(abs(resid(fit) / se_pct))))
cat(sprintf("   step-to-step sign reversals: %d of %d steps\n",
            sum(diff(sign(d)) != 0), length(d) - 1))
cat(sprintf("   typical cell standard error: %.2f percentage points\n", median(se_pct)))
cat("\n   For comparison, the CYCLE LENGTH estimator over the same grid\n")
cat("   (`_data/recovery-cheap-matched-2026-12-06.txt`) spans 2.816 h with\n")
cat("   residuals up to 75 standard errors and 4 of 11 sign reversals.\n")

cat("\n5. WHERE THE TREND COMES FROM. PMRLC = 10^(m * period) with both\n")
cat("   fitted. If both were recovered exactly, PMRLC would equal the\n")
cat("   constant R0 at every truth. The TRUE growth rate is not constant:\n")
cat("   a fixed per-cycle multiplication spread over a longer cycle is\n")
cat("   slower per day, so m_true = log10(R0) / (cl/24). Cells: the true\n")
cat("   growth rate; the fitted one; their ratio; the true and fitted\n")
cat("   period as a ratio; and the product of the two ratios, which is\n")
cat("   what PMRLC's bias is on the log scale. A product above 1 means the\n")
cat("   two errors compound rather than cancel.\n\n")
cat("   truth   m_true   m_fit   m ratio   lc ratio   log-scale product\n")
for (cl in GRID) {
    x <- A[A$cl == cl, ]; if (!nrow(x)) next
    mt <- log10(R0v[[1]]) / (cl / 24)
    mf <- mean(x$m_sw, na.rm = TRUE); lf <- mean(x$lc, na.rm = TRUE)
    cat(sprintf("   %5.1f  %7.4f %7.4f  %8.4f   %8.4f   %17.4f\n",
                cl, mt, mf, mf / mt, lf / cl, (mf / mt) * (lf / cl)))
}
cat("\n   The product is what multiplies log10(R0), so a value of 1.10 means\n")
cat("   PMRLC overstates R0 by a factor 10^(0.10 * log10(R0)) = R0^0.10.\n")

cat("\n   CAVEAT. Same generator simplification as everywhere else: every\n")
cat("   simulated subject shares one noiseless trajectory and differs only\n")
cat("   in level and noise, so a growth-rate fit is cleaner here than on\n")
cat("   real data.\n")
cat("\nDONE\n")
