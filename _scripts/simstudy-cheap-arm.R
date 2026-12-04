## THE RECOVERY TEST, current methods only. 2026-12-04.
##
## Generate from Pak et al. (2024)'s structure with Kriek/Archer
## sequestration (`_scripts/simgen-pak.R`), at a KNOWN cycle length and
## per-cycle multiplication, then hand the simulated observations to the
## methods currently used on these data (`_scripts/simstudy-methods.R`) and
## measure how far each lands from the truth.
##
## DESIGN, all of it settled in `claude/simulation-design.md`:
##   generator   Pak structure, n 384, muR 1/115, muM 199.6 (Boyle 5 min),
##               Rstar 4.742e6 (Fulgoni NHANES), resource limitation kept
##               though inert at these densities
##   truth       per-cycle growth G = exp(n (R0^(1/n) - 1)), closed form, and
##               p computed from it -- NOT the window fit, which carries
##               +/-8% of phase artefact (`_scripts/pmr-formula-gap.R`)
##   burst size  16 (Reilly's 2-D count, now believed an undercount),
##               22 (Garg's 3-D count for 3D7, the default), 34 (upper)
##   cycle       40 and 48 h
##   G           per burst size, everything with invasion fraction <= 0.85
##   window      FIXED 72-216 h, the real data's own (Lucas, 2026-12-04)
##   design      the real 177 series at their real observation times
##   noise       per-series level lognormal sd 0.419 (entry 75 sigma_total0)
##               and observation error lognormal sd 0.424 on log10 (entry 75
##               mean sd_iRBC)
##
## STATED SIMPLIFICATION: every subject shares one noiseless trajectory and
## differs only in level and noise. Real subjects differ in PHASE too, and
## no mechanism for that is settled. Identical phases make the task EASIER
## for a period estimator, so every bias here is a LOWER BOUND.
##
##   Rscript --vanilla _scripts/simstudy-cheap-arm.R > _data/simstudy-cheap-arm-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(readr); library(dplyr)})
source("_scripts/simgen-pak.R", local = TRUE)
source("_scripts/simstudy-methods.R", local = TRUE)
options(width = 175)
set.seed(20261204)
NREP <- as.integer(Sys.getenv("SIMSTUDY_NREP", "100"))
T0 <- 5.96e-5; NC <- 384L; SD_LEV <- 0.419; SD_OBS <- 0.424

pf <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    select(id, time) |> filter(time >= 72, time <= 216)
OT <- sort(unique(pf$time)); IDS <- unique(pf$id)
cat(sprintf("design: %d series, %d observations, %g-%g h, %d replicates per cell\n\n",
            length(IDS), nrow(pf), min(OT), max(OT), NREP))

GRID <- do.call(rbind, lapply(c(16, 22, 34), \(b)
    expand.grid(beta = b, cl = c(40, 48),
                G = if (b == 16) c(4, 8, 12) else if (b == 22) c(4, 8, 12, 16)
                    else c(4, 8, 12, 16, 20, 24))))
GRID$f <- mapply(\(G, b, cl) pak_f_for_G(G, b, cl / 24), GRID$G, GRID$beta, GRID$cl)
GRID <- GRID[is.finite(GRID$f) & GRID$f <= 0.85, ]
cat(sprintf("%d cells after the invasion-fraction cut\n\n", nrow(GRID)))

res <- list()
for (i in seq_len(nrow(GRID))) {
    b <- GRID$beta[i]; cl <- GRID$cl[i]; G <- GRID$G[i]
    p <- pak_p_for_G(G, b, cl / 24)
    s <- pak_simulate(cl, NA, b, T0, 1, 1, 13, NC, 240, 1/60, p = p, out_times = OT)
    yh <- setNames(s$circulating * 1000, s$time)          # per mL
    mu <- log10(yh[as.character(pf$time)])
    stopifnot(all(is.finite(mu)))
    for (r in seq_len(NREP)) {
        lev <- setNames(rnorm(length(IDS), 0, SD_LEV), IDS)
        d <- pf; d$y <- 10^(mu + lev[d$id] + rnorm(nrow(d), 0, SD_OBS))
        sw <- sine_wave_fit(d); pp <- peak_to_peak(d)
        lp <- pmr_loglinear(d, cycle_true = cl, cycle_hat = sw$period)
        po <- pmr_observed(d, cycle = cl)
        res[[length(res) + 1]] <- data.frame(
            beta = b, cl = cl, G = G, rep = r,
            sine = sw$period, modes = sw$n_modes, peak = pp$period,
            pmr_true_cl = lp$pmr_true_cl, pmr_hat_cl = lp$pmr_hat_cl,
            pmr48 = lp$pmr48, pmr_obs_max = po$pmr_max, pmr_obs_med = po$pmr_median)
    }
    cat(sprintf("  done beta %2g cycle %2g G %2g  (%d/%d cells)\n", b, cl, G, i, nrow(GRID)))
}
R <- do.call(rbind, res)
saveRDS(R, "_data/simstudy-cheap-arm-2026-12-04.rds")

q <- function(x) sprintf("%6.2f [%6.2f,%6.2f]", mean(x, na.rm = TRUE),
                         quantile(x, 0.025, na.rm = TRUE), quantile(x, 0.975, na.rm = TRUE))
cat("\n\n1. CYCLE LENGTH. Cells: the estimate's mean over replicates with its\n")
cat("   2.5-97.5%% range, then the mean BIAS in hours, estimate minus truth.\n")
cat("   Negative means the method reports a SHORTER cycle than the truth.\n\n")
cat("  beta cycle   G      sine-wave                bias     peak-to-peak             bias\n")
for (i in seq_len(nrow(GRID))) {
    a <- R[R$beta == GRID$beta[i] & R$cl == GRID$cl[i] & R$G == GRID$G[i], ]
    cat(sprintf(" %4g %4g h %4g   %s  %+6.2f   %s  %+6.2f\n", GRID$beta[i], GRID$cl[i],
                GRID$G[i], q(a$sine), mean(a$sine - a$cl, na.rm = TRUE),
                q(a$peak), mean(a$peak - a$cl, na.rm = TRUE)))
}

cat("\n2. MULTIPLICATION RATE. Cells: mean over replicates with the\n")
cat("   2.5-97.5%% range, and the RATIO to the truth G. A ratio above 1 is\n")
cat("   overestimation. pmr48 is Wockner et al.'s convention, the log-linear\n")
cat("   slope read over 48 h whatever the cycle length is; pmr_true_cl reads\n")
cat("   the same slope over the TRUE cycle; pmr_obs_max is Greischar &\n")
cat("   Childs's PMRobs, the largest fold change seen over about one cycle.\n\n")
cat("  beta cycle   G    pmr at true cl   ratio   pmr48            ratio   PMRobs max        ratio\n")
for (i in seq_len(nrow(GRID))) {
    a <- R[R$beta == GRID$beta[i] & R$cl == GRID$cl[i] & R$G == GRID$G[i], ]
    cat(sprintf(" %4g %4g h %4g   %s  %5.2f   %s  %5.2f   %s  %6.1f\n",
                GRID$beta[i], GRID$cl[i], GRID$G[i],
                q(a$pmr_true_cl), mean(a$pmr_true_cl, na.rm = TRUE) / GRID$G[i],
                q(a$pmr48), mean(a$pmr48, na.rm = TRUE) / GRID$G[i],
                q(a$pmr_obs_max), mean(a$pmr_obs_max, na.rm = TRUE) / GRID$G[i]))
}

cat("\n3. AGAINST THE PUBLISHED NUMBERS. Wockner et al. report 38.8 h\n")
cat("   (95%% CI 38.3-39.2) and a PMR48 median near 30 on these data;\n")
cat("   Greischar & Childs report PMRobs near 52. The cell that matters is\n")
cat("   the one whose growth matches the data: G 16 at a 40 h cycle.\n\n")
a <- R[R$G == 16 & R$cl == 40, ]
if (nrow(a)) {
    cat(sprintf("   true cycle 40 h, true G 16, %d replicates over %d burst sizes\n",
                nrow(a), length(unique(a$beta))))
    cat(sprintf("     sine-wave        %s   bias %+.2f h\n", q(a$sine), mean(a$sine - 40, na.rm = TRUE)))
    cat(sprintf("     peak-to-peak     %s   bias %+.2f h\n", q(a$peak), mean(a$peak - 40, na.rm = TRUE)))
    cat(sprintf("     PMR48            %s   ratio %.2f\n", q(a$pmr48), mean(a$pmr48, na.rm = TRUE) / 16))
    cat(sprintf("     PMRobs max       %s   ratio %.1f\n", q(a$pmr_obs_max), mean(a$pmr_obs_max, na.rm = TRUE) / 16))
} else cat("   no such cell in the grid\n")
cat("\nDONE\n")
