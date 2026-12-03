## The CURRENT METHODS, implemented so the recovery test can score them
## against a known truth. Sourced by the study driver.
##
## Each takes a long data frame with columns `id`, `time` (hours) and `y`
## (parasites per uL, already noisy) and returns a named list.
##
## FIDELITY. These are renderings from published descriptions, not the
## authors' code, and each is labelled with what it does and does not copy.
## Where a choice was open it was made in the method's favour.

## ---- 1. Wockner et al.'s sine-wave fit ------------------------------------
## Wockner et al. (2020, J Infect Dis 221:963) fit log10 parasitaemia with a
## linear trend plus a sinusoid whose period is the asexual cycle length,
## with a cohort-level random effect on phase, giving 38.8 h (95% CI
## 38.3-39.2) on these data.
##
## Rendered here as a PROFILE over the period: for a fixed period P the
## model is linear, because A_i sin(2 pi t / P + phi_i) = c_i sin + d_i cos,
## so a per-subject (c_i, d_i) pair is a per-subject amplitude AND phase.
## Fit by least squares for each P on a grid, refine the minimum by golden
## section, and report the P that minimises the residual sum of squares.
##
## DIFFERENCE FROM THEIRS, stated rather than hidden: the phase here is a
## FIXED per-subject effect, not a random one, so it is not shrunk toward a
## common value, and the amplitude is free per subject too. Both make this
## version MORE flexible than Wockner's, which if anything helps it. The
## confidence interval is from inverting the profile at the usual F
## criterion, not from their mixed-model standard error.
sine_wave_fit <- function(dat, p_lo = 30, p_hi = 60, n_grid = 601L) {
    dat <- dat[is.finite(dat$y) & dat$y > 0, ]
    ly <- log10(dat$y); idf <- factor(dat$id); tt <- dat$time
    X0 <- model.matrix(~ 0 + idf)              # per-subject intercept
    rss_at <- function(P) {
        s <- sin(2 * pi * tt / P); c <- cos(2 * pi * tt / P)
        X <- cbind(X0, tt, X0 * s, X0 * c)     # slope shared, sin/cos per subject
        X <- X[, qr(X)$pivot[seq_len(qr(X)$rank)], drop = FALSE]
        sum(qr.resid(qr(X), ly)^2)
    }
    grid <- seq(p_lo, p_hi, length.out = n_grid)
    r <- vapply(grid, rss_at, 0)
    i <- which.min(r)
    lo <- grid[max(1, i - 1)]; hi <- grid[min(length(grid), i + 1)]
    opt <- optimize(rss_at, c(lo, hi), tol = 1e-6)
    Phat <- opt$minimum; rmin <- opt$objective
    ## profile interval: F criterion with 1 parameter
    n <- length(ly); k <- qr(cbind(X0, tt, X0, X0))$rank
    thr <- rmin * (1 + qf(0.95, 1, max(1, n - k)) / max(1, n - k))
    inside <- grid[r <= thr]
    list(period = Phat,
         lwr = if (length(inside)) min(inside) else NA_real_,
         upr = if (length(inside)) max(inside) else NA_real_,
         rss = rmin)
}

## ---- 2. Peak-to-peak -------------------------------------------------------
## The oldest method: detrend log10 parasitaemia, find successive maxima, and
## call their mean spacing the cycle length. Uses this project's own guarded
## detector (`_scripts/nc-period-check.R`): detrend with a linear fit, take
## interior maxima of the differenced sign, and refine each sub-grid with a
## parabola through it and its two neighbours, which matters because raw
## peak times are quantised to the sampling interval.
##
## Pooled across subjects: every subject contributes its own successive
## intervals and the estimate is their mean. Subjects with fewer than two
## interior peaks contribute nothing.
peak_to_peak <- function(dat) {
    ints <- c()
    for (s in split(dat, dat$id)) {
        s <- s[order(s$time), ]; s <- s[is.finite(s$y) & s$y > 0, ]
        if (nrow(s) < 5) next
        l <- log10(s$y); r <- residuals(lm(l ~ s$time))
        pk <- which(diff(sign(diff(r))) == -2) + 1
        pk <- pk[pk > 1 & pk < length(r)]
        if (length(pk) < 2) next
        tp <- vapply(pk, function(j) {
            x <- s$time[(j-1):(j+1)]; yv <- r[(j-1):(j+1)]
            d <- (x[1]-x[2])*(x[1]-x[3])*(x[2]-x[3])
            if (abs(d) < 1e-12) return(x[2])
            A <- (x[3]*(yv[2]-yv[1]) + x[2]*(yv[1]-yv[3]) + x[1]*(yv[3]-yv[2])) / d
            B <- (x[3]^2*(yv[1]-yv[2]) + x[2]^2*(yv[3]-yv[1]) + x[1]^2*(yv[2]-yv[3])) / d
            if (A >= 0) x[2] else -B / (2 * A)
        }, 0)
        ints <- c(ints, diff(sort(tp)))
    }
    list(period = if (length(ints)) mean(ints) else NA_real_,
         n_intervals = length(ints),
         sd = if (length(ints) > 1) sd(ints) else NA_real_)
}

## ---- 3. Log-linear parasite multiplication rate ----------------------------
## Wockner et al. report PMR over 48 h from the slope of log10 parasitaemia;
## Greischar & Childs call this PMRreg and give its median on these data as
## about 30. Here: a common slope with a free intercept per subject, exactly
## as `_scripts/R-plausibility.R` does to the real data, then
## PMR(h) = 10^(slope * h). Reported at 48 h, at the TRUE cycle length, and
## at whatever period the sine-wave fit returned, since the choice of
## denominator is itself a source of disagreement between methods.
pmr_loglinear <- function(dat, cycle_true = NULL, cycle_hat = NULL) {
    dat <- dat[is.finite(dat$y) & dat$y > 0, ]
    m <- lm(log10(y) ~ 0 + factor(id) + time, data = dat)
    b <- coef(summary(m))["time", c("Estimate", "Std. Error")]
    f <- function(h) if (is.null(h)) NA_real_ else 10^(b[1] * h)
    list(slope = b[1], slope_se = b[2],
         pmr48 = 10^(b[1] * 48), pmr_true_cl = f(cycle_true), pmr_hat_cl = f(cycle_hat))
}

## ---- 4. Maximum observed fold change over one cycle ------------------------
## Greischar & Childs's PMRobs: the largest multiplication actually seen
## between two observations about one cycle apart, which is the estimator
## they show is most inflated (their PMRobs on these data is about 52).
## Here: for every pair of observations in a subject whose separation is
## within `tol` hours of the cycle length, the ratio; the estimate is the
## maximum over all pairs, and the median is reported beside it because the
## maximum of a noisy set is an extreme statistic by construction.
pmr_observed <- function(dat, cycle, tol = 6) {
    rs <- c()
    for (s in split(dat, dat$id)) {
        s <- s[order(s$time), ]; s <- s[is.finite(s$y) & s$y > 0, ]
        if (nrow(s) < 2) next
        for (i in seq_len(nrow(s) - 1)) for (j in (i+1):nrow(s)) {
            d <- s$time[j] - s$time[i]
            if (abs(d - cycle) <= tol) rs <- c(rs, (s$y[j] / s$y[i])^(cycle / d))
        }
    }
    list(pmr_max = if (length(rs)) max(rs) else NA_real_,
         pmr_median = if (length(rs)) median(rs) else NA_real_, n_pairs = length(rs))
}
