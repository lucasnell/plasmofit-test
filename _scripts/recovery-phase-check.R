## Pre-flight for the phase-jitter arm and the calibration fix. 2026-12-08.
##   1. SD_PHASE = 0 must reproduce the already-fitted datasets BYTE for
##      byte, or the main and mesh arms stop being comparable.
##   2. the calibration fix must change the realised growth by the -0.50%
##      `_scripts/recovery-truth-R.R` predicted, and nothing else.
##   3. the jitter must have the intended per-series sd and leave the
##      marginal level distribution alone.
##   4. linear interpolation on the 0.25 h grid must be far below the
##      0.3973 observation noise.
##
##   Rscript --vanilla _scripts/recovery-phase-check.R
.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
source("_scripts/simgen-pak.R", local = TRUE)
options(width = 170)
cat("PHASE-JITTER AND CALIBRATION PRE-FLIGHT\n", strrep("=", 90), "\n\n")

cat("1. SD_PHASE = 0 REPRODUCES THE FITTED DATA. The calibration fix changes\n")
cat("   the generator, so this is checked against the OLD calibration by\n")
cat("   forcing n = 384 the way the old code did.\n\n")
## recovery-gen.R uses the pak_* functions but does not source them, so a
## private environment needs both files.
mkenv <- function(arm, sdp) {
    Sys.setenv(RECOV_ARM = arm, RECOV_SD_PHASE = sdp)
    v <- new.env(parent = globalenv())
    sys.source("_scripts/simgen-pak.R", envir = v)
    sys.source("_scripts/recovery-gen.R", envir = v)
    v
}
e <- mkenv("main", "0")
for (tok in c("cl38p8-rep01", "cl41p4-rep03")) {
    old <- readRDS(sprintf("_data/recovery/data-%s-flat.rds", tok))$y
    cl <- as.numeric(sub("p", ".", sub("^cl([0-9p]+)-rep.*$", "\\1", tok)))
    rp <- as.integer(sub("^.*-rep0*([0-9]+)$", "\\1", tok))
    ## reproduce the OLD call: calibration at n = 384
    f <- e$pak_f_for_G(e$GEN_G, e$GEN_BETA, cl/24, n = 384L)
    p <- e$pak_p_for_G(e$GEN_G, e$GEN_BETA, cl/24, n = 384L)
    s <- e$pak_simulate(cl, NA, e$GEN_BETA, e$T0, e$START_A, e$START_B,
                        e$START_W, e$GEN_NC, 240, 1/60, p = p, out_times = e$OT)
    mu <- setNames(log10(s$circulating * 1000), as.character(e$OT))
    set.seed(e$REP_SEEDS[rp])
    lev <- setNames(rnorm(length(e$IDS), 0, e$SD_LEV), e$IDS)
    y <- 10^(mu[as.character(e$RAW$time)] + lev[e$RAW$id] +
             rnorm(nrow(e$RAW), 0, e$SD_OBS))
    cat(sprintf("   %-14s old calibration reproduces the fitted y: %s\n",
                tok, isTRUE(all.equal(as.numeric(old), as.numeric(y)))))
}

cat("\n2. THE CALIBRATION FIX. Cells: realised asymptotic growth under each\n")
cat("   calibration at the simulated mesh, against the target 16.\n\n")
for (cl in e$TRUTHS) {
    r_old <- e$pak_R0_from_G(e$GEN_G, 384L); r_new <- e$pak_R0_from_G(e$GEN_G, e$GEN_NC)
    cat(sprintf("   truth %5.1f  old G %.4f   new G %.4f   change %+.4f (%+.2f%%)\n", cl,
                e$pak_G_from_R0(r_old, e$GEN_NC), e$pak_G_from_R0(r_new, e$GEN_NC),
                e$pak_G_from_R0(r_new, e$GEN_NC) - e$pak_G_from_R0(r_old, e$GEN_NC),
                100*(e$pak_G_from_R0(r_new, e$GEN_NC) - e$pak_G_from_R0(r_old, e$GEN_NC))/16))
}

cat("\n3. THE JITTER. Cells: the realised sd of the 177 drawn phases; the sd\n")
cat("   of the per-series mean log10 density, which the jitter perturbs\n")
cat("   through growth as well as phase; and the same with no jitter.\n\n")
e2 <- mkenv("phase", "3.3")
for (cl in e2$TRUTHS) {
    gd <- e2$gen_data(cl, 1)
    phi <- attr(gd$d, "phi")
    m <- tapply(log10(gd$d$para), gd$d$id, mean)
    e0 <- mkenv("main", "0")
    g0 <- e0$gen_data(cl, 1)
    m0 <- tapply(log10(g0$d$para), g0$d$id, mean)
    cat(sprintf("   truth %5.1f  phase sd %.3f h (target 3.3)   per-series level sd: %.4f jittered vs %.4f not\n",
                cl, sd(phi), sd(m), sd(m0)))
}

cat("\n4. INTERPOLATION ERROR. The dense grid is 0.25 h; a shifted series is\n")
cat("   read off it by linear interpolation. Cells: the largest absolute\n")
cat("   error in log10 density against EXACT evaluation at the shifted\n")
cat("   times, over 200 random shifts, against the 0.3973 observation sd.\n\n")
cl <- 41.4
dn <- e2$gen_dense(cl)
## pak_simulate indexes out_times onto its 1/60 h integration grid, so two
## requested times that round to the same step collapse and one comes back
## as 0 -> -Inf. Snap to the grid and dedupe; that is a property of the
## exact-evaluation check, not of the interpolation being tested.
set.seed(1); tt <- sort(unique(round(runif(200, 72, 216) * 60) / 60))
f <- e2$pak_f_for_G(e2$GEN_G, e2$GEN_BETA, cl/24, n = e2$GEN_NC)
p <- e2$pak_p_for_G(e2$GEN_G, e2$GEN_BETA, cl/24, n = e2$GEN_NC)
ex <- e2$pak_simulate(cl, NA, e2$GEN_BETA, e2$T0, e2$START_A, e2$START_B,
                      e2$START_W, e2$GEN_NC, 240, 1/60, p = p, out_times = tt)
ey <- log10(ex$circulating * 1000); ok <- is.finite(ey)
err <- abs(approx(dn$t, dn$y10, xout = tt[ok])$y - ey[ok])
stopifnot(sum(ok) > 150)
cat(sprintf("   %d exact points; max %.2e, median %.2e log10 units; observation sd 0.3973\n",
            sum(ok), max(err), median(err)))
cat(sprintf("   largest error is %.1e of the observation noise\n", max(err)/0.3973))
cat("\nDONE\n")
