## WOCKNER ET AL.'S OWN METHODS on the recovery test's simulated replicates.
## 2026-12-07, Lucas: "the other methods need to be fit using noisy
## simulated data like the ones used in the expensive arm being run now",
## after catching that my first comparison omitted PMRLC -- the estimator
## `claude/findings.md` identifies as "the comparator for this project's R"
## -- and computed PMR48 pooled rather than per subject.
##
## WHAT THIS RUNS, and why it is not a reimplementation. It drives
## `_scripts/wockner-sinewave.R`, which reproduces their Table 5 (by cohort
## life cycle 39.00 (2.50) against their 39.0 (2.46); by subject 39.64
## (3.99) against 39.5 (4.04); growth rates to two decimals). That script
## carries the two details their Supplementary Methods say decide
## reproduction -- **the cohort fits come first and seed the subject fits**,
## and **OZ439 Cohort 2's period is fixed** at 38.4 h -- which a fresh
## by-subject fitter would not. Driving it is the only way to compare
## against what they actually did rather than against something wearing
## their name.
##
## THE FOUR ESTIMATORS it returns, per subject:
##   pmrlc_sw   10^(m * period), the sine-wave growth raised to that
##              SUBJECT'S OWN fitted life cycle. **The comparator for our R.**
##   pmr48_sw   10^(2 m), the same growth over an assumed 48 h cycle
##   pmr_reg    the log-linear slope over 48 h; algebraically Wockner's
##              log-linear PMR48 by subject, and Greischar & Childs's PMRreg
##   pmr_obs    PMRobs, the maximum observed 2-day fold change in a subject
## Summarised as the MEDIAN over subjects, which is the convention
## `findings.md` uses for the real data (PMRLC 19.9, PMRreg 29.7, sine-wave
## PMR48 33.7, PMRobs 52.0).
##
## THE DATA ARE THE EXPENSIVE ARM'S OWN. `gen_data(cl, rep)` is the same
## call `_scripts/recovery-expensive.R` makes with the same replicate seeds,
## so replicates 1-8 here are byte-identical to the datasets SLURM 35650 is
## fitting: same per-series level draws (sd 0.4197) and the same observation
## error (sd 0.3973). Noisy, not noiseless.
##
## WHAT IT IS SCORED AGAINST. `_scripts/recovery-truth-R.R` established that
## our model's `R` is the net per-cycle multiplication per parasite, whose
## generator counterpart is R0 = beta * f * exp(-muR * alpha). PMRLC is also
## per life cycle, so R0 is its target too. The realised growth of the
## CIRCULATING population (PMR_circ) is reported beside it because that is
## what a growth-rate estimator can actually see, and the two differ by a
## truth-dependent amount -- the definitional gap the 2026-12-04 audit
## identified, not estimator error.
##
## COST. Each replicate is 27 cohort mixed-effects fits plus 177 subject
## nonlinear fits. `WOCK_OVERALL=0` skips the overall fit, which the notes
## record as the slow one and which PMRLC does not need. Run in the
## background; it competes with the arrays for the node.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/recovery-wockner-arm.R \
##       > _data/recovery-wockner-arm-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
source("_scripts/simgen-pak.R", local = TRUE)
Sys.setenv(RECOV_ARM = "main")
source("_scripts/recovery-gen.R", local = TRUE)
options(width = 175)
NREP_W <- as.integer(Sys.getenv("RECOV_WREP", "8"))
muR <- 1 / 115
DIR <- "_data/recovery-wockner/"
dir.create(DIR, showWarnings = FALSE)

cat("WOCKNER ET AL.'S METHODS ON THE RECOVERY TEST'S SIMULATED REPLICATES\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/recovery-wockner-arm.R\n", sep = "")
cat(strrep("=", 125), "\n\n")

## ---- the targets --------------------------------------------------------
truths <- list()
for (cl in TRUTHS) {
    f <- pak_f_for_G(GEN_G, GEN_BETA, cl / 24)
    p <- pak_p_for_G(GEN_G, GEN_BETA, cl / 24)
    s <- pak_simulate(cl, NA, GEN_BETA, T0, START_A, START_B, START_W,
                      GEN_NC, 240, 1 / 60, p = p)
    k <- s$time >= 72 & s$time <= 216 & s$circulating > 0
    truths[[as.character(cl)]] <- c(
        R0 = GEN_BETA * f * exp(-muR * cl / 24),
        PMR_circ = exp(coef(lm(log(s$circulating[k]) ~ s$time[k]))[[2]] * cl))
}
cat("1. THE TARGETS. `R0` is the per-burst multiplication our R and PMRLC\n")
cat("   both aim at; `PMR_circ` is the realised per-cycle growth of the\n")
cat("   circulating population over 72-216 h, which is what a growth-rate\n")
cat("   fit can see. Derived in `_scripts/recovery-truth-R.R`.\n\n")
cat("   truth        R0   PMR_circ\n")
for (cl in TRUTHS) cat(sprintf("   %5.1f  %8.4f  %9.4f\n", cl,
    truths[[as.character(cl)]][["R0"]], truths[[as.character(cl)]][["PMR_circ"]]))

## ---- run their fitter on each replicate ---------------------------------
RSCRIPT <- file.path(R.home("bin"), "Rscript")
one <- function(cl, rep) {
    tag <- sprintf("sim-cl%s-rep%02d", sub("[.]", "p", format(cl, nsmall = 1)), rep)
    rds <- sprintf("_data/wockner-sinewave-%s.rds", tag)
    if (!file.exists(rds)) {
        gd <- gen_data(cl, rep)
        csv <- sprintf("%s%s.csv", DIR, tag)
        write.csv(gd$d, csv, row.names = FALSE)
        st <- system2(RSCRIPT, c("--vanilla", "_scripts/wockner-sinewave.R"),
                      env = c(sprintf("WOCK_FILE=%s", csv),
                              sprintf("WOCK_TAG=%s", tag), "WOCK_OVERALL=0"),
                      ## stderr to the same log: a failure here is a syntax
                      ## or convergence error worth reading, and discarding
                      ## it once already hid one
                      stdout = sprintf("%s%s.log", DIR, tag),
                      stderr = sprintf("%s%s.err", DIR, tag))
        if (st != 0 || !file.exists(rds)) {
            message("  FAILED: ", tag, " (exit ", st, ")"); return(NULL)
        }
    }
    z <- readRDS(rds)
    med <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
    data.frame(cl = cl, rep = rep,
               pmrlc = med(z$pmr$pmrlc_sw), pmr48_sw = med(z$pmr$pmr48_sw),
               pmr_reg = med(z$pmr$pmr_reg), pmr_obs = med(z$pmr$pmr_obs),
               lc_med = med(z$subject$sw_lc), n_sw_ok = sum(z$subject$sw_ok))
}
cat(sprintf("\n2. RUNNING their fitter on %d replicates at each truth. Each is 27\n", NREP_W))
cat("   cohort fits seeding 177 subject fits; the overall fit is skipped.\n\n")
R <- list()
for (cl in TRUTHS) for (r in seq_len(NREP_W)) {
    t0 <- Sys.time()
    v <- one(cl, r)
    if (!is.null(v)) {
        R[[length(R) + 1]] <- v
        cat(sprintf("   truth %5.1f rep %d: PMRLC %7.3f  PMR48sw %7.3f  PMRreg %7.3f  PMRobs %9.2f  lc %6.2f h  sw ok %3d/177  (%.1f min)\n",
                    cl, r, v$pmrlc, v$pmr48_sw, v$pmr_reg, v$pmr_obs, v$lc_med,
                    v$n_sw_ok, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
}
R <- do.call(rbind, R)
saveRDS(R, "_data/recovery-wockner-arm.rds")

## ---- the comparison -----------------------------------------------------
EST <- c(pmrlc = "Wockner sine-wave PMRLC (fitted cycle)",
         pmr48_sw = "Wockner sine-wave PMR48 (48 h assumed)",
         pmr_reg = "PMRreg = Wockner log-linear PMR48",
         pmr_obs = "PMRobs, max over 2 d (G and C)")
cat("\n3. THEIR ESTIMATORS, median over the 177 subjects within a replicate,\n")
cat("   then mean and standard error over replicates. Bias against R0 as a\n")
cat("   percent, and against the observable PMR_circ beside it.\n\n")
cat("   truth  estimator                                  mean      se     vs R0     vs PMR_circ\n")
for (cl in TRUTHS) {
    if (is.null(R) || !nrow(R)) { cat("   (no replicates completed)\n"); break }
    x <- R[R$cl == cl, ]; if (!nrow(x)) next
    t <- truths[[as.character(cl)]]
    for (e in names(EST)) {
        v <- x[[e]]; m <- mean(v, na.rm = TRUE)
        cat(sprintf("   %5.1f  %-40s %7.3f %7.3f  %+7.2f%%   %+9.2f%%\n", cl, EST[[e]], m,
                    sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))),
                    100 * (m - t[["R0"]]) / t[["R0"]],
                    100 * (m - t[["PMR_circ"]]) / t[["PMR_circ"]]))
    }
}

cat("\n4. HEAD TO HEAD AGAINST R0, the quantity of interest. Absolute percent\n")
cat("   error; lower is better. Our row is DIAGNOSTIC -- good-mode chains,\n")
cat("   1 of 14 fits passing the gate -- and is on the same replicates.\n\n")
RR <- readRDS("_data/read-recovery-expensive-2026-12-07.rds")
cat("   method                                     truth 38.8   truth 41.4\n")
pct <- function(m, cl) sprintf("%.2f%%", abs(100 * (m - truths[[as.character(cl)]][["R0"]]) /
                                             truths[[as.character(cl)]][["R0"]]))
for (e in names(EST))
    cat(sprintf("   %-40s %10s   %10s\n", EST[[e]],
                pct(mean(R[[e]][R$cl == TRUTHS[1]], na.rm = TRUE), TRUTHS[1]),
                pct(mean(R[[e]][R$cl == TRUTHS[2]], na.rm = TRUE), TRUTHS[2])))
cat(sprintf("   %-40s %10s   %10s\n", "OUR MODEL (diagnostic)",
            pct(mean(RR$R_good[RR$truth == TRUTHS[1]]), TRUTHS[1]),
            pct(mean(RR$R_good[RR$truth == TRUTHS[2]]), TRUTHS[2])))
cat("\n   PMRLC is the fair comparator: it is per life cycle, as our R is.\n")
cat("   The other three use conventions (48 h, or a maximum over pairs)\n")
cat("   that are known to inflate, so beating them is less informative.\n")
cat("\n   CAVEAT on every row. The generator gives every simulated subject\n")
cat("   the same noiseless trajectory, differing only in level and noise;\n")
cat("   real subjects differ in phase. Coherent phase makes a growth-rate\n")
cat("   fit cleaner than reality, so their methods are shown at their best.\n")

cat("\nDONE\n")
