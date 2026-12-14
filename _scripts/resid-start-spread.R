## IS THE SHARED `start_beta` MISFITTING ANY TRIAL? ENTRY 85's RESIDUALS.
## 2026-12-14, Lucas: "what about having variation in starting among-stage
## sd?", then "do the residual check".
##
## THE ASSUMPTION UNDER TEST. Entry 85 has ONE shared `start_beta` (2.5151
## [2.0682, 3.0159]) and a per-trial start LOCATION. With the concentration
## shared, a group's within-group sd of starting ages is a deterministic
## function of its mean, not a free quantity: Mefloquine's 1.110 h mean
## forces sd 2.634 h, while every trial starting past ~7 h gets 5.15-5.18 h.
## Nothing biological requires that coupling, and it bites hardest on
## Mefloquine -- the trial that carried the whole cohort-k-fold verdict
## (-53.50 of the -30.81).
##
## WHAT CAN AND CANNOT BE MEASURED HERE. The package stores `log_lik` but no
## fitted means, so the SIGNED residual is not recoverable. From
## `log_lik = normal_lpdf(y_trans | mu, sd_iRBC[g])` the STANDARDISED
## residual's square is exact:
##
##     z^2 = -2 * ( log_lik + log(sd_iRBC) + 0.5*log(2*pi) )
##
## so everything below is built from |z|, per draw and then averaged over
## draws -- the posterior mean squared standardised residual, not z^2 at the
## posterior mean. A misfit in the start SPREAD shows up two ways that |z|
## can see: as an inflated `sd_iRBC` for that trial, since the error scale
## is the only thing free to absorb it, and as |z| that varies with PHASE
## within the cycle, since getting the oscillation's amplitude wrong misses
## at peaks and troughs rather than uniformly. What |z| cannot say is
## WHICH WAY -- too narrow or too wide. That needs the sign, and so needs a
## fit that stores fitted values.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/resid-start-spread.R \
##       > _data/resid-start-spread-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(rstan))
options(width = 170)
CFG <- "pb_start13_sd13_nc768"; SUF <- "-pinned-s20261209"; WIN <- 24

f <- readRDS(sprintf("_data/wock-fit-%s%s.rds", CFG, SUF))
d <- readRDS(sprintf("_data/wock-data-%s%s.rds", CFG, SUF))
lv <- attr(d, "levels")
trial <- lv[["trial"]]

cat("ENTRY 85's RESIDUALS: IS THE SHARED start_beta MISFITTING ANY TRIAL?\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/resid-start-spread.R\n", sep = "")
cat(strrep("=", 168), "\n\n")

ser  <- rep(seq_len(d$n_ts), d$n_obs)      # observation -> series
gsd  <- d$grp_sd[ser]                      # observation -> trial (grp_sd = trial)
gst  <- d$grp_start[ser]                   # observation -> start group (= trial)
stopifnot(length(gsd) == d$n_total_obs, all(gsd == gst))

ll <- extract(f, "log_lik", permuted = FALSE)
S <- prod(dim(ll)[1:2]); ll <- matrix(ll, nrow = S, ncol = dim(ll)[3])
sdi <- extract(f, "sd_iRBC", permuted = FALSE)
sdi <- matrix(sdi, nrow = S, ncol = dim(sdi)[3])[, gsd, drop = FALSE]
z2 <- -2 * (ll + log(sdi) + 0.5 * log(2 * pi))
z2[z2 < 0] <- 0                            # rounding only; see the max below
cat(sprintf("recovered z^2 from log_lik: %d draws x %d observations; most negative value before flooring %.3g\n\n",
            S, ncol(z2), min(-2 * (ll + log(sdi) + 0.5 * log(2 * pi)))))
mz  <- colMeans(sqrt(z2))                  # posterior mean |z| per observation
mz2 <- colMeans(z2)
rm(ll, sdi); gc()

## ------------------------------------------------- 1. per-trial error scale
cat("1. THE ERROR SCALE, WHICH IS WHAT ABSORBS A START MISFIT. `sd_iRBC` is\n")
cat("   estimated per TRIAL (13 groups), so a trial whose forced start\n")
cat("   spread is wrong can only pay for it by inflating its own error.\n")
cat("   Cells: posterior mean `sd_iRBC` with 95%% interval, in log10 units;\n")
cat("   the trial's posterior mean start and the sd of starting ages that\n")
cat("   the SHARED `start_beta` forces at that mean, both in hours; and the\n")
cat("   trial's observation count. Sorted by start mean, so the forced\n")
cat("   coupling runs down the table.\n\n")
sdp <- summary(f, pars = "sd_iRBC")$summary
a <- extract(f, "start_a", permuted = FALSE); b <- extract(f, "start_b", permuted = FALSE)
bsd <- function(a, b) WIN * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
bmu <- function(a, b) WIN * a / (a + b)
g_sd <- apply(bsd(a, b), 3, mean); g_mu <- apply(bmu(a, b), 3, mean)
nobs <- as.vector(table(factor(gsd, levels = seq_along(trial))))
o <- order(g_mu)
cat("   trial                    sd_iRBC        95% interval      start mean (h)   forced start sd (h)    obs\n")
for (i in o)
    cat(sprintf("   %-22s %9.4f  %8.4f - %-8.4f %14.3f %21.3f %6d\n",
                trial[i], sdp[i, "mean"], sdp[i, "2.5%"], sdp[i, "97.5%"],
                g_mu[i], g_sd[i], nobs[i]))
cat(sprintf("\n   sd_iRBC across trials: %.4f to %.4f, ratio %.2f\n",
            min(sdp[, "mean"]), max(sdp[, "mean"]),
            max(sdp[, "mean"]) / min(sdp[, "mean"])))
cr <- cor(g_sd, sdp[, "mean"], method = "spearman")
cat(sprintf("   Spearman correlation between the forced start sd and sd_iRBC: %+.3f\n", cr))
cat("   A strongly NEGATIVE value would be the signature to worry about --\n")
cat("   the trials whose start the coupling forces narrowest paying for it\n")
cat("   with the largest error scale.\n")

## -------------------------------------------- 2. per-trial standardised fit
cat("\n2. IS ANY TRIAL FITTED WORSE THAN ITS OWN ERROR SCALE ALLOWS? Cells:\n")
cat("   the posterior mean |z| and mean z^2 over that trial's observations,\n")
cat("   where z is the standardised residual. If the error model is right\n")
cat("   these are about 0.798 and 1.00 EVERYWHERE, because `sd_iRBC` is\n")
cat("   free per trial and will scale itself to make them so. A trial above\n")
cat("   1 on mean z^2 is one whose error scale is being held down by the\n")
cat("   other trials' data -- it cannot be, here, since the groups are\n")
cat("   separate -- so departures measure the PRIOR's pull and the shared\n")
cat("   hierarchy, not misfit. Read section 3 for the diagnostic that bites.\n\n")
cat("   trial                    mean |z|   mean z^2    obs\n")
for (i in o)
    cat(sprintf("   %-22s %9.3f %10.3f %6d\n", trial[i],
                mean(mz[gsd == i]), mean(mz2[gsd == i]), nobs[i]))
cat(sprintf("\n   over all 1130: mean |z| %.3f, mean z^2 %.3f (reference 0.798 and 1.00)\n",
            mean(mz), mean(mz2)))

## ---------------------------------------------------- 3. misfit by phase
cat("\n3. THE DIAGNOSTIC THAT BITES: DOES THE MISFIT DEPEND ON PHASE? Getting\n")
cat("   a start spread wrong gets the oscillation's AMPLITUDE wrong, which\n")
cat("   misses at peaks and troughs rather than uniformly, so |z| should\n")
cat("   then vary with position in the cycle. Phase is computed per\n")
cat("   observation as ((t - that trial's mean start) mod cycle_length) /\n")
cat("   cycle_length, at the posterior mean `cycle_length` of %.3f h, so the\n")
cat("   13 trials are aligned on the same biological phase rather than on\n")
cat("   clock time. Cells: mean |z| in each of 4 phase quarters, the spread\n")
cat("   across them (max - min), and the trial's observation count.\n\n")
cl <- mean(as.vector(extract(f, "cycle_length", permuted = FALSE)))
cat(sprintf("   (cycle_length %.3f h)\n\n", cl))
ph <- ((d$ts - g_mu[gsd]) %% cl) / cl
qb <- cut(ph, breaks = seq(0, 1, by = 0.25), include.lowest = TRUE,
          labels = c("0-.25", ".25-.5", ".5-.75", ".75-1"))
cat("   trial                    0-.25   .25-.5   .5-.75    .75-1    spread    obs\n")
sprd <- numeric(length(trial))
for (i in o) {
    v <- tapply(mz[gsd == i], qb[gsd == i], mean)
    sprd[i] <- diff(range(v, na.rm = TRUE))
    cat(sprintf("   %-22s %7s %8s %8s %8s %9.3f %6d\n", trial[i],
                sprintf("%.3f", v[1]), sprintf("%.3f", v[2]),
                sprintf("%.3f", v[3]), sprintf("%.3f", v[4]), sprd[i], nobs[i]))
}
v <- tapply(mz, qb, mean)
cat(sprintf("\n   ALL TRIALS POOLED       %7.3f %8.3f %8.3f %8.3f %9.3f %6d\n",
            v[1], v[2], v[3], v[4], diff(range(v)), length(mz)))
cat(sprintf("\n   Spearman correlation between a trial's forced start sd and its\n"))
cat(sprintf("   phase spread: %+.3f. Mefloquine's spread is %.3f against a\n",
            cor(g_sd, sprd, method = "spearman"), sprd[match("Mefloquine", trial)]))
cat(sprintf("   median of %.3f over the other 12.\n",
            median(sprd[trial != "Mefloquine"])))

## ------------------------------------------------- 4. a null for the spread
cat("\n4. IS THAT PHASE SPREAD MORE THAN NOISE? The same statistic computed on\n")
cat("   1000 random reallocations of each trial's own observations to phase\n")
cat("   quarters, keeping each trial's |z| values and quarter counts fixed.\n")
cat("   Cells: the observed spread, the null's mean and 95th percentile, and\n")
cat("   the permutation p-value, which is the share of nulls at or above the\n")
cat("   observed. This is a per-trial test with 13 of them, so a single p\n")
cat("   near 0.05 is not evidence; a trial standing far out is.\n\n")
set.seed(20261214); NPERM <- 1000L
cat("   trial                    observed    null mean   null 95%    p      obs\n")
for (i in o) {
    zz <- mz[gsd == i]; qq <- qb[gsd == i]
    nullv <- replicate(NPERM, diff(range(tapply(zz, sample(qq), mean), na.rm = TRUE)))
    cat(sprintf("   %-22s %9.3f %12.3f %10.3f %6.3f %6d\n", trial[i], sprd[i],
                mean(nullv), quantile(nullv, .95), mean(nullv >= sprd[i]), nobs[i]))
}

## ------------------------------- 5. is it PHASE, or just time in the window?
cat("\n5. THE CONFOUND, AND IT HAS TO BE RULED OUT. Observations sit on a\n")
cat("   12 h grid and the cycle is 41.954 h, so 3.496 samples per cycle: a\n")
cat("   trial\'s phase does NOT sample the cycle evenly and is correlated\n")
cat("   with time since inoculation. Three trials have an EMPTY phase\n")
cat("   quarter above, which is that aliasing showing. So a plain trend in\n")
cat("   |z| over the observation window -- worse fit late, say -- would\n")
cat("   masquerade as phase structure. Cells: mean |z| by time quartile of\n")
cat("   the 72-216 h window, pooled and for the three trials section 4\n")
cat("   flagged; then the phase spread recomputed on residuals with a\n")
cat("   per-trial linear time trend REMOVED, with its own permutation p.\n\n")
tq <- cut(d$ts, breaks = quantile(d$ts, 0:4/4), include.lowest = TRUE,
          labels = c("72-120", "120-156", "156-192", "192-216"))
cat("   set                      ", paste(sprintf("%9s", levels(tq)), collapse = ""), "   spread\n")
showt <- function(lab, i) {
    v <- tapply(mz[i], tq[i], mean)
    cat(sprintf("   %-24s %s %9.3f\n", lab,
                paste(sprintf("%9s", sprintf("%.3f", v)), collapse = ""),
                diff(range(v, na.rm = TRUE))))
}
showt("ALL TRIALS POOLED", rep(TRUE, length(mz)))
for (nm in c("Mefloquine", "SJ733IBSMCS", "OZ439"))
    showt(nm, gsd == match(nm, trial))
cat("\n   Now the same phase statistic on time-detrended |z|: within each\n")
cat("   trial, |z| minus its own least-squares fit on time. Cells: the\n")
cat("   detrended phase spread, the permutation null\'s mean and 95th\n")
cat("   percentile over 1000 reallocations, and p.\n\n")
set.seed(20261215)
cat("   trial                    detrended   null mean   null 95%    p      obs\n")
for (i in o) {
    k <- which(gsd == i)
    r <- residuals(lm(mz[k] ~ d$ts[k]))
    sp <- diff(range(tapply(r, qb[k], mean), na.rm = TRUE))
    nullv <- replicate(NPERM, diff(range(tapply(r, sample(qb[k]), mean), na.rm = TRUE)))
    cat(sprintf("   %-22s %9.3f %12.3f %10.3f %6.3f %6d\n", trial[i], sp,
                mean(nullv), quantile(nullv, .95), mean(nullv >= sp), length(k)))
}
cat("\n   A trial whose p survives detrending has phase structure that a\n")
cat("   time trend does not explain. One that does not has an artefact of\n")
cat("   the 12 h sampling grid, not evidence about the start spread.\n")

cat("\nDONE\n")
