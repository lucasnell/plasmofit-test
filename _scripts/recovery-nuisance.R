## DID THE RECOVERY FITS RECOVER THE NUISANCES? 2026-12-07, Lucas: "what
## were the sd_iRBC, alpha, and beta estimates for our recovery fits?"
##
## `cycle_length` and `R` are the headline, but the generator fixes every
## other fitted quantity too, so each is a recovery test of its own. The
## truths are set in `_scripts/recovery-gen.R` and are entry 78's own
## posterior means, which is what makes the generator a plausible stand-in
## for these data:
##
##   start_alpha   1.0510     the shared Beta start's first shape
##   start_beta    3.1890     its second shape, on [0, 24 h]
##   sd_iRBC       0.3973     observation error on log10, applied to EVERY
##                            observation identically
##   sigma_total0  0.4197     the between-series sd of log10 inoculum
##   delta_total0 -1.2248     log10(T0 per mL); T0 = 5.96e-5 per uL
##
## ONE ASYMMETRY WORTH THE SPACE. The generator's observation error is
## HOMOGENEOUS -- one sd for all 1130 observations -- while the fit
## estimates 13 trial-level `sd_iRBC` groups. So the truth for every group
## is the same number, and **the spread the fit returns across its 13
## groups is pure estimation noise**. That calibrates something the real
## data cannot: on the real data entry 78's 13 groups span 0.268 to 0.742,
## and the question of how much of that is real has never had a null to
## compare against. This supplies one.
##
## All of it is DIAGNOSTIC: these are the random-init fits, 1 of which
## passes the gate, read on chains within 20 log units of the best.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/recovery-nuisance.R \
##       > _data/recovery-nuisance-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(posterior)})
options(width = 175)
Sys.setenv(RECOV_ARM = "main")
source("_scripts/simgen-pak.R", local = TRUE)
source("_scripts/recovery-gen.R", local = TRUE)
LPGAP <- 20
TRUE_D0 <- log10(T0 * 1000)      # per mL

cat("NUISANCE RECOVERY IN THE EXPENSIVE ARM\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/recovery-nuisance.R\n", sep = "")
cat(strrep("=", 125), "\n\n")
cat("Truths, all from entry 78's posterior and set in recovery-gen.R:\n")
cat(sprintf("   start_alpha %.4f   start_beta %.4f   sd_iRBC %.4f (homogeneous)\n",
            START_A, START_B, SD_OBS))
cat(sprintf("   sigma_total0 %.4f   delta_total0 %.4f\n\n", SD_LEV, TRUE_D0))

tasks <- seq_len(2L * NREP)
rows <- list(); SPREAD <- list()
for (tk in tasks) {
    cell <- task_cell(tk)
    p <- sprintf("_data/recovery/fit-%s-flat.rds", cell_token(cell))
    if (!file.exists(p)) next
    f <- readRDS(p)
    g <- function(q) extract(f, pars = q, permuted = FALSE)
    lp <- apply(g("lp__")[, , 1, drop = FALSE], 2, mean)
    good <- which(lp >= max(lp) - LPGAP)
    sdg <- apply(g("sd_iRBC")[, good, , drop = FALSE], 3, mean)
    rows[[length(rows) + 1]] <- data.frame(
        truth = cell$cl, rep = cell$rep, n_good = length(good),
        start_a = mean(g("start_a")[, good, 1]),
        start_b = mean(g("start_b")[, good, 1]),
        sd_mean = mean(sdg), sd_min = min(sdg), sd_max = max(sdg),
        sd_sd = sd(sdg),
        sigma_total0 = mean(g("sigma_total0")[, good, 1]),
        delta_total0 = mean(g("delta_total0")[, good, 1]))
    SPREAD[[length(SPREAD) + 1]] <- sdg
    rm(f); gc(FALSE)
}
R <- do.call(rbind, rows)
stopifnot(nrow(R) > 0)
saveRDS(list(summary = R, sd_groups = SPREAD), "_data/recovery-nuisance.rds")

cat(sprintf("1. PER REPLICATE, %d fitted. Cells: posterior mean over good-mode\n", nrow(R)))
cat("   chains. `start_a`/`start_b` are the two shared Beta shapes;\n")
cat("   `sd_iRBC` is summarised over the fit's 13 trial groups, whose truth\n")
cat("   is one number for all of them.\n\n")
cat("   truth rep good  start_a  start_b   sd_iRBC mean   (min-max)        sigma_total0  delta_total0\n")
for (i in order(R$truth, R$rep)) with(R[i, ],
    cat(sprintf("   %5.1f %3d  %d/8  %7.4f  %7.4f   %11.4f   (%.3f-%.3f)   %10.4f   %11.4f\n",
                truth, rep, n_good, start_a, start_b, sd_mean, sd_min, sd_max,
                sigma_total0, delta_total0)))

cat("\n2. RECOVERY. Cells: mean over replicates, its standard error over\n")
cat("   replicates, the truth, and the bias as a percent of the truth.\n\n")
one <- function(lab, col, tv) {
    for (tr in TRUTHS) {
        x <- R[[col]][R$truth == tr]; if (!length(x)) next
        cat(sprintf("   %-14s truth %5.1f  %9.4f  se %7.4f   truth %9.4f   %+8.2f%%\n",
                    lab, tr, mean(x), sd(x) / sqrt(length(x)), tv,
                    100 * (mean(x) - tv) / abs(tv)))
    }
}
one("start_alpha", "start_a", START_A)
one("start_beta", "start_b", START_B)
one("sd_iRBC mean", "sd_mean", SD_OBS)
one("sigma_total0", "sigma_total0", SD_LEV)
one("delta_total0", "delta_total0", TRUE_D0)

cat("\n3. THE sd_iRBC SPREAD IS A NULL FOR THE REAL DATA. The generator's\n")
cat("   observation error is one number for every observation, so any\n")
cat("   spread the fit returns across its 13 trial groups is estimation\n")
cat("   noise. Cells: pooled over all fitted replicates, the sd of the 13\n")
cat("   group means within a replicate, and the range they cover.\n\n")
S <- do.call(rbind, SPREAD)
within_sd <- apply(S, 1, sd)
cat(sprintf("   replicates pooled                     %d\n", nrow(S)))
cat(sprintf("   sd across the 13 groups, mean         %.4f  (range %.4f-%.4f)\n",
            mean(within_sd), min(within_sd), max(within_sd)))
cat(sprintf("   widest group range in any replicate   %.3f to %.3f\n",
            min(S), max(S)))
cat(sprintf("\n   On the REAL data entry 78's 13 trial groups span 0.268 to 0.742,\n"))
cat(sprintf("   an sd of 0.126. Here, with a HOMOGENEOUS truth, the same fit\n"))
cat(sprintf("   returns an sd of %.4f. So the real spread is about %.1f times\n",
            mean(within_sd), 0.126 / mean(within_sd)))
cat("   what pure estimation noise produces, which is the first null this\n")
cat("   project has had for that question.\n")

cat("\nDONE\n")
