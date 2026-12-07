## OUR `R` AGAINST THE CURRENT MULTIPLICATION-RATE ESTIMATORS, on the
## expensive arm's own datasets. 2026-12-07, Lucas: "compare against other
## PMR estimators".
##
## WHY A SEPARATE SCRIPT. `_scripts/recovery-cheap-matched.R` was rewritten
## on 2026-12-06 and I narrowed it to the PERIOD estimators, dropping the
## multiplication-rate ones the original `simstudy-cheap-arm.R` carried.
## That gap is what this fills. It is a separate file because SLURM 35650
## and 35653 are reading `recovery-gen.R` and `recovery-expensive.R` right
## now, and editing a driver mid-array already cost six replicates today
## (`claude/gotchas.md`). Sourcing is read-only and safe; editing is not.
##
## THE TWO TRUTHS THESE ESTIMATORS FACE, and they are not the same number.
## `_scripts/recovery-truth-R.R` established that our model's `R` is the
## NET PER-CYCLE MULTIPLICATION PER PARASITE -- `A[1, n_c] = R * lambda`
## with `mu` = 0 -- whose generator counterpart is
## `R0 = beta * f * exp(-muR * alpha)`. The PMR estimators do not estimate
## that. They read a growth rate off the OBSERVED circulating series, so
## what they are unbiased for, at best, is `PMR_circ`: the realised
## per-cycle growth of the circulating population over 72-216 h.
##
## Those differ, and by a truth-dependent amount:
##   at a 38.8 h truth  R0 15.841, PMR_circ 14.506  -- observable 8.4% LOW
##   at a 41.4 h truth  R0 15.841, PMR_circ 16.041  -- observable 1.3% HIGH
## That gap is the definitional one the 2026-12-04 audit identified, not
## estimator error. So every estimator is scored against BOTH: against
## `PMR_circ` to ask whether it measures the observable well, and against
## `R0` to ask whether it recovers the biological quantity our model
## targets. Only the second is a like-for-like comparison with our `R`.
##
## THE ESTIMATORS (`_scripts/simstudy-methods.R`):
##   pmr_true_cl   log-linear slope with per-series intercepts, raised to
##                 the TRUE cycle length. The best case: it is given the
##                 period, which in practice nobody knows.
##   pmr48         the same slope raised to 48 h, Wockner et al.'s
##                 convention. Reading a shorter cycle's growth over 48 h
##                 inflates the exponent by 48/cl.
##   pmr_median    Greischar & Childs's PMRobs rendered as the MEDIAN over
##                 observation pairs about one cycle apart.
##   pmr_max       the same pairs' MAXIMUM. Reported only because the audit
##                 retracted a 200-fold figure built on it: the max of a
##                 noisy set is an extreme-value statistic, not a method.
##                 **Do not quote it as anyone's method.**
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/recovery-pmr-compare.R \
##       > _data/recovery-pmr-compare-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
source("_scripts/simgen-pak.R", local = TRUE)
Sys.setenv(RECOV_ARM = "main")
source("_scripts/recovery-gen.R", local = TRUE)
source("_scripts/simstudy-methods.R", local = TRUE)
options(width = 175)
NPREC <- as.integer(Sys.getenv("RECOV_NPREC", "100"))
muR <- 1 / 115

cat("OUR R AGAINST THE CURRENT MULTIPLICATION-RATE ESTIMATORS\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/recovery-pmr-compare.R\n", sep = "")
cat(strrep("=", 120), "\n\n")

## ---- the truths, recomputed here so the file stands alone ---------------
truths <- list()
for (cl in TRUTHS) {
    f <- pak_f_for_G(GEN_G, GEN_BETA, cl / 24)
    p <- pak_p_for_G(GEN_G, GEN_BETA, cl / 24)
    s <- pak_simulate(cl, NA, GEN_BETA, T0, START_A, START_B, START_W,
                      GEN_NC, 240, 1 / 60, p = p)
    rel <- function(w) { k <- s$time >= 72 & s$time <= 216 & s[[w]] > 0
        exp(coef(lm(log(s[[w]][k]) ~ s$time[k]))[[2]] * cl) }
    truths[[as.character(cl)]] <- c(R0 = GEN_BETA * f * exp(-muR * cl / 24),
                                    PMR_circ = rel("circulating"))
}
cat("1. THE TWO TARGETS. Cells: `R0` the per-burst multiplication our model\n")
cat("   estimates; `PMR_circ` the realised per-cycle growth of the\n")
cat("   CIRCULATING population over 72-216 h, which is what a growth-rate\n")
cat("   estimator can see; and the gap between them as a percent of R0.\n")
cat("   `_scripts/recovery-truth-R.R` derives both.\n\n")
cat("   truth        R0   PMR_circ   observable minus R0\n")
for (cl in TRUTHS) { t <- truths[[as.character(cl)]]
    cat(sprintf("   %5.1f  %8.4f  %9.4f   %+8.3f (%+5.1f%%)\n", cl, t[["R0"]],
                t[["PMR_circ"]], t[["PMR_circ"]] - t[["R0"]],
                100 * (t[["PMR_circ"]] - t[["R0"]]) / t[["R0"]])) }

## ---- run the estimators -------------------------------------------------
run <- function(cl, reps) do.call(rbind, lapply(reps, function(r) {
    gd <- gen_data(cl, r)
    d <- data.frame(id = gd$d$id, time = gd$d$time, y = gd$d$para)
    lp <- pmr_loglinear(d, cycle_true = cl, cycle_hat = cl)
    po <- pmr_observed(d, cycle = cl)
    data.frame(cl = cl, rep = r, pmr_true_cl = lp$pmr_true_cl, pmr48 = lp$pmr48,
               pmr_median = po$pmr_median, pmr_max = po$pmr_max)
}))
P <- do.call(rbind, lapply(TRUTHS, \(cl) run(cl, seq_len(NPREC))))
saveRDS(P, "_data/recovery-pmr-compare.rds")

EST <- c(pmr_true_cl = "log-linear at the true cl",
         pmr48 = "PMR48 (Wockner convention)",
         pmr_median = "PMRobs, median over pairs")
cat(sprintf("\n2. THE ESTIMATORS, %d replicates per truth. Cells: the mean\n", NPREC))
cat("   estimate with the standard error of that mean; then the bias\n")
cat("   against the OBSERVABLE it can see (PMR_circ) and against the\n")
cat("   BIOLOGICAL quantity our model targets (R0), each as a percent.\n")
cat("   Dimensionless per-cycle multiplications throughout.\n\n")
cat("   truth  estimator                       mean      se    vs PMR_circ      vs R0\n")
for (cl in TRUTHS) { t <- truths[[as.character(cl)]]
    for (e in names(EST)) {
        v <- P[[e]][P$cl == cl]; m <- mean(v)
        cat(sprintf("   %5.1f  %-30s %6.3f %7.3f  %+6.2f%%       %+7.2f%%\n",
                    cl, EST[[e]], m, sd(v) / sqrt(length(v)),
                    100 * (m - t[["PMR_circ"]]) / t[["PMR_circ"]],
                    100 * (m - t[["R0"]]) / t[["R0"]]))
    } }
cat("\n   pmr_max, for the record only and NOT anyone's method (audit item 3):\n")
for (cl in TRUTHS)
    cat(sprintf("     truth %5.1f: mean %8.1f, median over replicates %8.1f\n",
                cl, mean(P$pmr_max[P$cl == cl]), median(P$pmr_max[P$cl == cl])))

## ---- our model ----------------------------------------------------------
cat("\n3. OUR MODEL ON THE SAME DATASETS. DIAGNOSTIC: these are good-mode\n")
cat("   chains and 1 of 14 fits passes the gate. Cells: mean over the\n")
cat("   fitted replicates, the standard error over replicates, and the bias\n")
cat("   against R0 -- the only one of the two targets our R estimates.\n\n")
RR <- readRDS("_data/read-recovery-expensive-2026-12-07.rds")
cat("   truth    n   our R      se        vs R0\n")
ours <- list()
for (cl in TRUTHS) {
    x <- RR[RR$truth == cl, ]; if (!nrow(x)) next
    m <- mean(x$R_good); se <- sd(x$R_good) / sqrt(nrow(x))
    t <- truths[[as.character(cl)]]; ours[[as.character(cl)]] <- c(m = m, se = se)
    cat(sprintf("   %5.1f %4d  %6.3f  %6.3f   %+7.2f%%\n", cl, nrow(x), m, se,
                100 * (m - t[["R0"]]) / t[["R0"]]))
}

cat("\n4. THE HEAD-TO-HEAD, against R0, which is the quantity of interest.\n")
cat("   Cells: absolute percent error in recovering R0. Lower is better.\n")
cat("   The PMR estimators are not built to recover R0 -- they measure the\n")
cat("   observable -- so this table is not a criticism of them as growth\n")
cat("   estimators. It is the answer to what each one would tell a reader\n")
cat("   who wanted the per-burst multiplication.\n\n")
cat("   method                           truth 38.8   truth 41.4\n")
rowfmt <- function(lab, f) cat(sprintf("   %-30s %10s   %10s\n", lab,
    sprintf("%.2f%%", f(TRUTHS[1])), sprintf("%.2f%%", f(TRUTHS[2]))))
for (e in names(EST)) rowfmt(EST[[e]], function(cl) {
    t <- truths[[as.character(cl)]]
    abs(100 * (mean(P[[e]][P$cl == cl]) - t[["R0"]]) / t[["R0"]]) })
rowfmt("OUR MODEL (diagnostic)", function(cl) {
    t <- truths[[as.character(cl)]]; o <- ours[[as.character(cl)]]
    if (is.null(o)) NA_real_ else abs(100 * (o[["m"]] - t[["R0"]]) / t[["R0"]]) })
cat("\n   CAVEAT that applies to every row. The generator gives every\n")
cat("   simulated subject the same noiseless trajectory, differing only in\n")
cat("   level and noise. Real subjects differ in phase. Coherent phase\n")
cat("   makes a growth-rate fit cleaner than reality, so the log-linear\n")
cat("   rows are shown at their best here, as the period estimators were.\n")

cat("\nDONE\n")
