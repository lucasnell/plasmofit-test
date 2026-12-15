## SIGNED RESIDUALS: DOES ENTRY 85 OVER- OR UNDER-OSCILLATE, AND WHERE?
## 2026-12-15.
##
## WHY. `_scripts/resid-start-spread.R` found phase-structured misfit in 4
## of 13 trials (p <= 0.011 after detrending) but could not attribute it,
## because `log_lik` gives only |z| and not the sign. The direction is the
## whole question: a start that is too NARROW makes the model oscillate
## MORE than the data, a start that is too WIDE makes it oscillate less.
##
## HOW, WITHOUT A REFIT. The package's generated quantities does not store
## fitted values, so `_scripts/stan-gqs/archer_fit_pooled_both_yhat.stan` is
## a copy of the package's model with two lines added -- a `y_hat`
## declaration and its assignment beside `log_lik`, on the same
## log10(y + 1) scale -- compiled STANDALONE into
## `_data/stanmodel-pooled_both-yhat.rds`. It is never installed, so a
## running array keeps using the installed binary untouched.
## `rstan::gqs()` then replays entry 85's saved draws through it.
##
## THE ESTIMAND. Within each series, fit `y_hat` on time by least squares
## and call the residual `o`, the model's own predicted OSCILLATION about
## its trend. Let `r = y_trans - y_hat` be the signed residual. The slope
##
##     b = cov(r, o) / var(o)
##
## pooled within a trial is the FRACTIONAL AMPLITUDE ERROR: b > 0 means the
## data oscillate about b*100% MORE than the model predicts (the model
## under-oscillates, consistent with a start too wide), b < 0 means the
## model over-oscillates (start too narrow). b = 0 is a model whose
## oscillation amplitude is right.
##
## WHAT WOULD IMPLICATE THE SHARED `start_beta`. It forces Mefloquine's
## start to 2.634 h and everything past ~7 h to 5.15-5.18 h. If that
## coupling is the problem, Mefloquine should show b < 0 -- forced too
## narrow, so over-oscillating -- while the saturated trials do not, and b
## should track the forced start sd across trials. If b is scattered with
## no relation to it, the phase misfit is something else.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/signed-resid-amplitude.R \
##       > _data/signed-resid-amplitude-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(rstan))
options(width = 170)
CFG <- "pb_start13_sd13_nc768"; SUF <- "-pinned-s20261209"; WIN <- 24
YH <- "_data/yhat-pb_start13_sd13_nc768.rds"

f <- readRDS(sprintf("_data/wock-fit-%s%s.rds", CFG, SUF))
d <- readRDS(sprintf("_data/wock-data-%s%s.rds", CFG, SUF))
trial <- attr(d, "levels")[["trial"]]

cat("SIGNED RESIDUALS: DOES ENTRY 85 OVER- OR UNDER-OSCILLATE?\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/signed-resid-amplitude.R\n", sep = "")
cat(strrep("=", 168), "\n\n")

## ------------------------------------------------- the gqs replay, cached
if (!file.exists(YH)) {
    m <- readRDS("_data/stanmodel-pooled_both-yhat.rds")
    ## gqs() wants the PARAMETERS block only, on the constrained scale.
    ## rstan::get_inits() names exactly that block, which is why it is used
    ## here rather than the fit's model_pars (those include transformed and
    ## generated quantities). Zero-sized parameters are dropped: this
    ## configuration declares several, and as.matrix() cannot take them.
    ini <- rstan::get_inits(f)[[1]]
    want <- names(ini)[vapply(ini, length, 0L) > 0L]
    dr <- as.matrix(f, pars = want)
    ## THINNED to every 4th draw. Only the posterior MEAN fitted value is
    ## used below, and it is a smooth functional, so 2000 draws is ample;
    ## the point of thinning is that SLURM 36113 is using the half-node
    ## budget and this replay should stay a rounding error beside it.
    dr <- dr[seq(1, nrow(dr), by = 4), , drop = FALSE]
    cat("gqs replay: ", nrow(dr), " draws (thinned by 4) over ", length(want),
        " parameter blocks\n", sep = "")
    t0 <- Sys.time()
    g <- rstan::gqs(m, data = d, draws = dr)
    cat("  took ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
        " min\n", sep = "")
    yh <- rstan::extract(g, "y_hat", permuted = FALSE)
    yh <- matrix(yh, nrow = prod(dim(yh)[1:2]), ncol = dim(yh)[3])
    saveRDS(colMeans(yh), YH)
    rm(g, yh); gc()
}
yhat <- readRDS(YH)
y <- log10(d$y + 1)
stopifnot(length(yhat) == length(y), length(y) == d$n_total_obs)
r <- y - yhat
ser <- rep(seq_len(d$n_ts), d$n_obs)
gsd <- d$grp_sd[ser]

cat(sprintf("posterior mean fitted values for all %d observations; residual sd %.4f\n\n",
            length(y), sd(r)))

## ------------------------------------------- the predicted oscillation
## within each series, y_hat minus its own least-squares line in time
o <- numeric(length(y))
for (i in seq_len(d$n_ts)) {
    k <- which(ser == i)
    o[k] <- if (length(k) >= 3L) residuals(lm(yhat[k] ~ d$ts[k])) else 0
}
use <- o != 0

cat("1. HOW MUCH OSCILLATION IS THERE TO SEE? Cells: per trial, the sd of\n")
cat("   the model's own predicted oscillation `o` in log10 units -- the\n")
cat("   signal this test works on -- the sd of the signed residual `r`, and\n")
cat("   the observations usable (a series needs >= 3 points to detrend).\n")
cat("   Where `o` is small against `r` the slope below is poorly determined\n")
cat("   whatever it says.\n\n")
cat("   trial                    sd(o)    sd(r)   o/r    obs used\n")
for (i in seq_along(trial)) {
    k <- which(gsd == i & use)
    cat(sprintf("   %-22s %8.4f %8.4f %6.2f %8d\n", trial[i],
                sd(o[k]), sd(r[k]), sd(o[k]) / sd(r[k]), length(k)))
}
k <- which(use)
cat(sprintf("\n   ALL                    %8.4f %8.4f %6.2f %8d\n",
            sd(o[k]), sd(r[k]), sd(o[k]) / sd(r[k]), length(k)))

## ------------------------------------------------- 2. the amplitude error
cat("\n2. THE FRACTIONAL AMPLITUDE ERROR. Cells: the slope b of the signed\n")
cat("   residual on the predicted oscillation, pooled within the trial,\n")
cat("   with its standard error and t = b/se; then the trial's start mean\n")
cat("   and the sd the shared `start_beta` forces at that mean, both in\n")
cat("   hours. POSITIVE b means the data oscillate more than the model\n")
cat("   predicts -- the model under-oscillates, which a start too WIDE\n")
cat("   would cause. NEGATIVE means it over-oscillates, which a start too\n")
cat("   NARROW would cause. Sorted by the forced start sd, so the coupling\n")
cat("   runs down the table.\n\n")
a <- extract(f, "start_a", permuted = FALSE); b_ <- extract(f, "start_b", permuted = FALSE)
bsd <- function(a, b) WIN * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
bmu <- function(a, b) WIN * a / (a + b)
g_sd <- apply(bsd(a, b_), 3, mean); g_mu <- apply(bmu(a, b_), 3, mean)
slope <- se <- numeric(length(trial))
cat("   trial                        b       se       t    start mean (h)   forced start sd (h)   obs\n")
o2 <- order(g_sd)
for (i in o2) {
    k <- which(gsd == i & use)
    fm <- lm(r[k] ~ o[k] - 1)              # through the origin: o has mean 0 within series
    slope[i] <- coef(fm)[1]; se[i] <- summary(fm)$coefficients[1, 2]
    cat(sprintf("   %-22s %9.4f %8.4f %7.2f %14.3f %21.3f %6d\n", trial[i],
                slope[i], se[i], slope[i] / se[i], g_mu[i], g_sd[i], length(k)))
}
k <- which(use)
fm <- lm(r[k] ~ o[k] - 1)
cat(sprintf("\n   ALL TRIALS POOLED      %9.4f %8.4f %7.2f %42d\n",
            coef(fm)[1], summary(fm)$coefficients[1, 2],
            coef(fm)[1] / summary(fm)$coefficients[1, 2], length(k)))

## ------------------------------------- 3. does it track the coupling?
cat("\n3. DOES IT TRACK THE FORCED COUPLING? If the shared `start_beta` is\n")
cat("   the problem, the trials it forces narrowest should over-oscillate\n")
cat("   (b < 0) and b should RISE with the forced start sd. Cells: the\n")
cat("   Spearman and Pearson correlations of b with the forced start sd\n")
cat("   across the 13 trials, and the same weighted by 1/se^2 for Pearson.\n")
cat("   Eleven of the thirteen forced values are tied to within 0.18 h, so\n")
cat("   a Spearman over them is unstable; both are shown and neither should\n")
cat("   carry the conclusion on its own.\n\n")
w <- 1 / se^2
cat(sprintf("   Spearman(b, forced start sd)              %+.3f\n",
            cor(slope, g_sd, method = "spearman")))
cat(sprintf("   Pearson (b, forced start sd)              %+.3f\n", cor(slope, g_sd)))
cat(sprintf("   Pearson, weighted by 1/se^2               %+.3f\n",
            cov.wt(cbind(slope, g_sd), wt = w, cor = TRUE)$cor[1, 2]))
cat(sprintf("\n   Mefloquine, the trial the coupling binds hardest (forced %.3f h):\n", g_sd[match("Mefloquine", trial)]))
i <- match("Mefloquine", trial)
cat(sprintf("     b = %+.4f (se %.4f), t = %.2f\n", slope[i], se[i], slope[i] / se[i]))
cat(sprintf("   the other 12: b from %+.4f to %+.4f, median %+.4f\n",
            min(slope[-i]), max(slope[-i]), median(slope[-i])))

## -------------------------------------- 4. is the per-trial scatter real?
cat("\n4. IS THE AMPLITUDE ERROR HETEROGENEOUS ACROSS TRIALS? This is the\n")
cat("   question a per-group start SPREAD would answer, and it is separate\n")
cat("   from whether the mean-sd coupling is the cause. Cochran's Q on the\n")
cat("   13 slopes against their own standard errors: Q = sum (b_i - b_w)^2 /\n")
cat("   se_i^2 with b_w the inverse-variance weighted mean, which is\n")
cat("   chi-square on 12 df if every trial shares one amplitude error.\n")
cat("   I^2 = max(0, (Q - df)/Q) is the share of the scatter that is not\n")
cat("   sampling noise. Cells: the weighted mean slope and its se, Q, df,\n")
cat("   p, and I^2.\n\n")
bw <- sum(slope * w) / sum(w); sew <- sqrt(1 / sum(w))
Q <- sum(w * (slope - bw)^2); df <- length(slope) - 1L
cat(sprintf("   weighted mean b   %+.4f (se %.4f), t = %.2f\n", bw, sew, bw / sew))
cat(sprintf("   Cochran Q         %.2f on %d df, p = %.4g\n", Q, df, pchisq(Q, df, lower.tail = FALSE)))
cat(sprintf("   I^2               %.1f%%\n", 100 * max(0, (Q - df) / Q)))
cat(sprintf("   tau (between-trial sd of b, method of moments)  %.4f\n",
            sqrt(max(0, (Q - df) / (sum(w) - sum(w^2) / sum(w))))))
cat("\n   A large Q says the model's oscillation AMPLITUDE is wrong by\n")
cat("   different amounts in different trials, which one shared start\n")
cat("   spread cannot produce and a per-trial one could. It does NOT say\n")
cat("   the mean-sd coupling is the cause: section 3 is that question, and\n")
cat("   the two trials with the largest |t| sit at forced spreads of 5.169\n")
cat("   and 5.161 h and point OPPOSITE ways.\n")

## ----------------------------- 5. start-like or cycle-length-like?
cat("\n5. DOES THE AMPLITUDE ERROR GROW ACROSS THE WINDOW? This separates\n")
cat("   the two candidate causes without another fit. A wrong START SPREAD\n")
cat("   gets the amplitude wrong from the first observation and the error\n")
cat("   is roughly flat in time. A wrong CYCLE LENGTH for that trial --\n")
cat("   `cycle_length` is POOLED in this model family -- puts the predicted\n")
cat("   wave slightly out of phase, and the error GROWS as the phase slips,\n")
cat("   over the 3.4 cycles the window spans. Cells: the slope b computed\n")
cat("   on the early and late halves of each trial's own observation times,\n")
cat("   and late minus early with the se of that difference.\n\n")
cat("   trial                   b early   b late   late-early      se       t    obs\n")
de <- dse <- numeric(length(trial))
for (i in o2) {
    k <- which(gsd == i & use)
    md <- median(d$ts[k])
    k1 <- k[d$ts[k] <= md]; k2 <- k[d$ts[k] > md]
    if (length(k1) < 5 || length(k2) < 5) { de[i] <- NA; next }
    f1 <- lm(r[k1] ~ o[k1] - 1); f2 <- lm(r[k2] ~ o[k2] - 1)
    b1 <- coef(f1)[1]; b2 <- coef(f2)[1]
    s1 <- summary(f1)$coefficients[1, 2]; s2 <- summary(f2)$coefficients[1, 2]
    de[i] <- b2 - b1; dse[i] <- sqrt(s1^2 + s2^2)
    cat(sprintf("   %-22s %8.4f %8.4f %12.4f %8.4f %7.2f %6d\n",
                trial[i], b1, b2, de[i], dse[i], de[i] / dse[i], length(k)))
}
ok <- !is.na(de) & de != 0
wd <- 1 / dse[ok]^2
cat(sprintf("\n   weighted mean late-early  %+.4f (se %.4f), t = %.2f\n",
            sum(de[ok] * wd) / sum(wd), sqrt(1 / sum(wd)),
            (sum(de[ok] * wd) / sum(wd)) / sqrt(1 / sum(wd))))
cat(sprintf("   trials with |t| > 2 on the difference: %d of %d\n",
            sum(abs(de[ok] / dse[ok]) > 2), sum(ok)))
cat("\n   A weighted mean near zero with little scatter says the amplitude\n")
cat("   error is ALREADY THERE at the first observation, which points at\n")
cat("   the start rather than at an accumulating phase error.\n")

cat("\nDONE\n")
