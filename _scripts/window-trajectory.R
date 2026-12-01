## What does WIDENING THE INOCULUM WINDOW do to the circulating iRBC signal?
## 2026-12-01, for Lucas. Deterministic and noiseless: no priors, no sampler,
## no estimation, so whatever appears is built into the model's forward map.
##
## WHY. Entries 64-68 (SLURM 35508) are fitting windows 13, 18, 24, 27 and
## 34 h and will take days. This is the forward map's own answer, and it
## stands on its own: two settled results predict it and have never been put
## on one figure. (1) The observable period is not the `cycle_length`
## parameter (CLAUDE.md, 2026-10-07) -- sequestration begins at a fixed
## 18.58 h, so only ~40% of the cycle is visible, and convolving that
## one-sided window with a broadening, right-skewed age distribution moves
## the peak of the VISIBLE signal. A wider start is a broader age
## distribution from t = 0. (2) The data constrain the total stage spread,
## not how it splits between initial synchrony and accumulated
## desynchronisation (2026-10-09).
##
## THE CONFOUND THIS AVOIDS. A uniform start on [0, w] has mean w/2, so
## simply widening the window moves the inoculum's CENTRE later at the same
## time as it widens its SPREAD, and the two effects cannot be told apart.
## Each family below holds one of them fixed; both share the uniform start on
## [0, 13] h, so they agree at the base and diverge only as the window opens.
##
##   A  wider start, same centre: mean age pinned at 6.5 h, the widest start
##      with that mean, i.e. a = 1 and b = w/6.5 - 1.
##   B  same width, later centre: sd pinned at the 13 h rung's 3.753 h with
##      symmetric shapes a = b = c, so the mode sits at the window's centre.
##   C  the literal case, shapes left at a = b = 1: spread AND centre move
##      together. This is what a fit would drift toward if start_shape_cap
##      were left at 3 while the window widened.
##
## Every (a, b) here is inside the matching fitted rung's start_shape_cap
## (3, 7, 14, 18, 30), asserted below, so no simulated start is one its fit
## could not reach.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/window-trajectory.R \
##       > _data/window-trajectory-2026-12-01.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(plasmofit); library(rstan); library(jsonlite)})
OUT  <- "_data/window-trajectory-2026-12-01.json"
FIT  <- "_data/wock-fit-np_start13phase_ncp_ad99_nc384_t.rds"
N_C  <- 384L
MU   <- 0
DT   <- 0.25
TMAX <- 240
OBS  <- c(72, 216)                 # the only stretch anyone observes
## Detrending and peak finding start one cycle in. Before the first burst
## (~cycle_length = 41 h) the signal is the injected cohort sequestering, not
## an oscillation, and a straight line fitted through that transient tilts
## the residuals by about 2 log10 units -- several times the oscillation
## being measured. 48 h is just past the first burst and still well before
## the first observation at 72 h.
TFIT <- 48
WIN  <- c(13, 18, 24, 27, 34)      # entries 64-68
CAPS <- c(3, 7, 14, 18, 30)        # their start_shape_cap
REF_W <- 13                        # the rung both families share

## ---- the fixed parameters, from entry 63 -------------------------------------
## Entry 63 is the only converged, dispersed-chain fit with a windowed start.
## No unit is picked: cycle_length and R are the posterior means over the 13
## trials and log10_total0 is the median over the 14 grp_init units, so the
## trajectory is a typical one rather than any particular trial's.
fitobj <- readRDS(FIT)
su <- rstan::summary(fitobj)$summary
CL  <- mean(su[grep("^cycle_length\\[", rownames(su)), "mean"])
RR  <- mean(su[grep("^R\\[", rownames(su)), "mean"])
LT0 <- median(su[grep("^log10_total0\\[", rownames(su)), "mean"])
rm(fitobj); invisible(gc(verbose = FALSE))
cat("Circulating iRBC trajectories under widening inoculum windows.\n")
cat("Deterministic and noiseless. Everything not varied is held at entry 63's\n")
cat("posterior: cycle_length and R are means over its 13 trials, log10_total0\n")
cat("the median over its 14 grp_init units.\n\n")
cat(sprintf("  cycle_length %.4f h, R %.3f, log10_total0 %.4f, n_c %d, mu %g\n",
            CL, RR, LT0, N_C, MU))
cat(sprintf("  time grid %g to %g h by %g h; observation window %g-%g h\n\n",
            DT, TMAX, DT, OBS[1], OBS[2]))

## ---- the three families ------------------------------------------------------
sd_age   <- function(a, b, w) w * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
mean_age <- function(a, b, w) w * a / (a + b)
REF_SD   <- sd_age(1, 1, REF_W)                       # 3.7528 h
REF_MEAN <- mean_age(1, 1, REF_W)                     # 6.5 h
shapes <- function(fam, w) switch(fam,
    ## widest start whose mean is REF_MEAN: a at its floor of 1
    A = c(1, w / REF_MEAN - 1),
    ## symmetric shapes giving sd = REF_SD. At w = REF_W the exact answer is
    ## 1 and floating point lands a few ulp below it, so clamp, but only
    ## within tolerance: a genuine value below 1 is a design error, not noise.
    B = { cc <- ((w / (2 * REF_SD))^2 - 1) / 2
          stopifnot(cc > 1 - 1e-8); rep(max(1, cc), 2) },
    C = c(1, 1))
FAMS <- list(
    A = "wider start, same centre (mean age fixed at 6.5 h)",
    B = "same width, later centre (sd of ages fixed at 3.75 h)",
    C = "both at once (shapes left uniform on each window)")

cfg <- do.call(rbind, lapply(names(FAMS), function(fam)
    do.call(rbind, lapply(seq_along(WIN), function(i) {
        ab <- shapes(fam, WIN[i])
        data.frame(fam = fam, w = WIN[i], cap = CAPS[i], a = ab[1], b = ab[2],
                   mean_age = mean_age(ab[1], ab[2], WIN[i]),
                   sd_age = sd_age(ab[1], ab[2], WIN[i]))
    }))))
## the design must hold what it claims, and every start must be reachable
stopifnot(all(cfg$a >= 1), all(cfg$b >= 1),
          all(cfg$a <= cfg$cap + 1e-9), all(cfg$b <= cfg$cap + 1e-9),
          all(abs(cfg$mean_age[cfg$fam == "A"] - REF_MEAN) < 1e-6),
          all(abs(cfg$sd_age[cfg$fam == "B"] - REF_SD) < 1e-6),
          all(cfg$w < 35))                            # archer_stan_data()'s bound
cat("The three families. Cells: the Beta shapes on [0, w] hours, then the mean\n")
cat("and sd of the STARTING AGES in hours they imply. `cap` is the matching\n")
cat("fitted rung's start_shape_cap; both shapes must be inside it.\n\n")
cat("  family  window   cap       a       b   mean age   sd of ages\n")
for (i in seq_len(nrow(cfg)))
    cat(sprintf("     %s      %2g h  %4g  %6.3f  %6.3f    %5.2f h      %5.2f h\n",
                cfg$fam[i], cfg$w[i], cfg$cap[i], cfg$a[i], cfg$b[i],
                cfg$mean_age[i], cfg$sd_age[i]))

## ---- the forward map ----------------------------------------------------------
## ew_poly_series_win() is the likelihood's own path and builds no matrix per
## configuration. Its truncation bounds are computed the way archer_fit.stan's
## transformed data computes them, with min_cl = max_cl = CL since there is
## one known cycle length (_scripts/start-ml-init.R does the same).
ts <- seq(DT, TMAX, by = DT)
M  <- as.integer(ceiling(TMAX / CL) + 4)
RMAX <- as.integer(M * N_C + N_C)
LG <- lgamma(seq_len(RMAX)); RL1 <- as.numeric(seq_len(RMAX) - 1)
tau <- N_C * ts / CL
R_LO <- as.integer(pmax(1, floor(tau - 10 * sqrt(tau))))
R_HI <- as.integer(ceiling(tau + 10 * sqrt(tau)))
stopifnot(max(R_HI) <= RMAX)
M_LO <- as.integer(pmax(1, ceiling(R_LO / N_C - 1)))
M_HI <- as.integer(floor((R_HI - 2) / N_C + 1))
stopifnot(max(M_HI) <= M)

traj <- function(w, a, b)
    plasmofit:::ew_poly_series_win(CL, N_C, w, a, b, LT0, RR, MU,
                                   length(ts), ts, M, RMAX, LG, RL1,
                                   R_LO, R_HI, M_LO, M_HI)

## ---- peaks, exactly as nc-period-check.R finds them ---------------------------
## Local maxima of the detrended log10 signal, each refined sub-grid by a
## parabola through the maximum and its two neighbours. Without the refinement
## every interval lands on the DT grid, which is coarser than the differences
## being measured (claude/findings.md, "Why cycle_length shifts with n_c").
peak_times <- function(r) {
    ok <- which(is.finite(r)); lo <- min(ok); hi <- max(ok)
    i <- which(diff(sign(diff(r))) == -2) + 1
    i <- i[i > lo & i < hi]
    vapply(i, function(k) {
        y1 <- r[k - 1]; y2 <- r[k]; y3 <- r[k + 1]
        den <- y1 - 2 * y2 + y3
        if (!is.finite(den) || den == 0) ts[k] else ts[k] + DT * 0.5 * (y1 - y3) / den
    }, numeric(1))
}

inobs <- ts >= OBS[1] & ts <= OBS[2]
post  <- ts >= TFIT
res <- list(); rows <- list()
for (i in seq_len(nrow(cfg))) {
    k <- cfg[i, ]
    y <- traj(k$w, k$a, k$b)
    stopifnot(all(is.finite(y)), all(y > 0))
    l <- log10(y + 1)
    r_full <- rep(NA_real_, length(ts))              # trend fitted on 48-240 h
    r_full[post] <- residuals(lm(l[post] ~ ts[post]))
    r_obs <- rep(NA_real_, length(ts))               # trend refitted on 72-216 h
    r_obs[inobs] <- residuals(lm(l[inobs] ~ ts[inobs]))
    pk <- peak_times(r_full)
    stopifnot(length(pk) >= 3)
    iv <- diff(pk)
    pk_obs <- pk[pk >= OBS[1] & pk <= OBS[2]]
    ## The intervals are PROGRESSIVE -- they shorten as the spread accumulates
    ## (claude/findings.md, "Why cycle_length shifts with n_c") -- so a mean
    ## over all of them blends the early transient with the part anyone sees.
    ## The headline is the mean of the intervals whose MIDPOINT falls inside
    ## the observation window.
    mid <- (pk[-length(pk)] + pk[-1]) / 2
    sel <- mid >= OBS[1] & mid <= OBS[2]
    stopifnot(sum(sel) >= 2)
    rows[[i]] <- data.frame(k,
        n_peaks = length(pk),
        period_obs = mean(iv[sel]), n_iv_obs = sum(sel),
        period_mean = mean(iv), period_last = iv[length(iv)],
        period_minus_cl = mean(iv[sel]) - CL,
        amp_post = sd(r_full[post]), amp_obs = sd(r_obs[inobs]),
        ptt_obs = diff(range(r_obs[inobs])),
        n_peaks_obs = length(pk_obs))
    ## thinned for the figure: detrended on a 0.5 h grid, raw log10 on 1 h
    h5 <- abs(ts %% 0.5) < 1e-9 & post; h1 <- abs(ts %% 1) < 1e-9 & post
    res[[paste0(k$fam, k$w)]] <- list(fam = k$fam, w = k$w, a = k$a, b = k$b,
        mean_age = round(k$mean_age, 4), sd_age = round(k$sd_age, 4),
        detrended = round(r_full[h5], 5), log10y = round(l[h1], 5),
        peaks = round(pk, 3), intervals = round(iv, 3),
        iv_in_obs = sel)
}
tab <- do.call(rbind, rows)

cat("\nWhat widening does. Cells, per configuration: `period` is the mean of the\n")
cat("peak-to-peak intervals of the detrended log10 circulating trajectory whose\n")
cat("MIDPOINT falls inside 72-216 h, in hours, and `- cl` is that minus the\n")
cat(sprintf("cycle_length that generated it (%.3f h), so negative means the\n", CL))
cat("OBSERVABLE period runs SHORT of the parameter. `amp` is the sd of the\n")
cat("detrended series, in log10 units: `post` over 48-240 h with one trend, `obs`\n")
cat("over 72-216 h with the trend refitted there. `p-to-t` is the peak-to-trough\n")
cat("range of that observed-window series. Lower amp means a flatter, harder to\n")
cat("read oscillation.\n\n")
cat("  family  window      a       b   sd ages   period    - cl   amp post   amp obs   p-to-t   every interval (h)\n")
for (i in seq_len(nrow(tab))) {
    t <- tab[i, ]
    z <- res[[paste0(t$fam, t$w)]]
    cat(sprintf("     %s      %2g h  %6.3f  %6.3f   %5.2f h  %6.2f h  %+5.2f     %.4f    %.4f   %.4f   %s\n",
                t$fam, t$w, t$a, t$b, t$sd_age, t$period_obs, t$period_minus_cl,
                t$amp_post, t$amp_obs, t$ptt_obs,
                paste(ifelse(z$iv_in_obs, sprintf("[%.2f]", z$intervals), sprintf(" %.2f ", z$intervals)), collapse = "")))
}
cat("\n  `period` is the mean of the BRACKETED intervals, those whose midpoint falls\n")
cat("  inside 72-216 h; the unbracketed ones fall outside it.\n")
for (fam in names(FAMS)) {
    s <- tab[tab$fam == fam, ]
    cat(sprintf("\n  %s - %s\n", fam, FAMS[[fam]]))
    cat(sprintf("     13 h -> 34 h: amplitude in the observed window %.4f -> %.4f (%+.1f%%), observable period %+.2f -> %+.2f h against cycle_length\n",
                s$amp_obs[1], s$amp_obs[nrow(s)],
                100 * (s$amp_obs[nrow(s)] / s$amp_obs[1] - 1),
                s$period_minus_cl[1], s$period_minus_cl[nrow(s)]))
}

## ---- verification -------------------------------------------------------------
cat("\n\nVERIFICATION\n")
cat("1. The fast path against an independent matrix exponential of the same\n")
cat("   all-circulating starting state, one configuration per family, read at\n")
cat("   12-240 h by 12 h. Cells: max |fast - matrix_exp| / fast.\n\n")
tchk <- seq(12, 240, by = 12)
tauk <- N_C * tchk / CL
bb <- list(M = M, RMAX = RMAX,
           r_lo = as.integer(pmax(1, floor(tauk - 10 * sqrt(tauk)))),
           r_hi = as.integer(ceiling(tauk + 10 * sqrt(tauk))))
bb$m_lo <- as.integer(pmax(1, ceiling(bb$r_lo / N_C - 1)))
bb$m_hi <- as.integer(floor((bb$r_hi - 2) / N_C + 1))
worst <- 0
for (fam in names(FAMS)) for (w in c(REF_W, 34)) {
    ab <- shapes(fam, w)
    fast <- plasmofit:::ew_poly_series_win(CL, N_C, w, ab[1], ab[2], LT0, RR, MU,
               length(tchk), tchk, bb$M, bb$RMAX, LG, RL1, bb$r_lo, bb$r_hi, bb$m_lo, bb$m_hi)
    y0 <- plasmofit:::generate_starts_win(CL, N_C, w, ab[1], ab[2], LT0)
    stopifnot(abs(sum(y0[1:N_C]) - 10^LT0) < 1e-12 * 10^LT0,
              sum(y0[(N_C + 1):(2 * N_C)]) == 0)
    mx <- plasmofit:::mat_exp_series(y0, CL, N_C, RR, MU, tchk, 1)
    e <- max(abs(fast - mx) / fast); worst <- max(worst, e)
    cat(sprintf("   family %s, window %2g h: %.2e\n", fam, w, e))
}
cat(sprintf("   worst: %.2e\n", worst))
stopifnot(worst < 1e-8)
cat("2. Every starting state sums to 10^log10_total0 in the circulating\n")
cat("   compartments and is exactly zero in the sequestered ones: checked above.\n")
cat(sprintf("3. Family A's mean ages are all %.4f h and family B's sds all %.4f h,\n", REF_MEAN, REF_SD))
cat("   to 1e-6: asserted from the shapes.\n")
cat("4. Every shape is inside its rung's start_shape_cap: asserted.\n")
cat(sprintf("5. Peak detector found %d to %d interior peaks per configuration, with\n",
            min(tab$n_peaks), max(tab$n_peaks)))
cat(sprintf("   observable periods %.2f to %.2f h against cycle_length %.2f h, from\n",
            min(tab$period_obs), max(tab$period_obs), CL))
cat(sprintf("   %d to %d intervals inside the observation window each.\n",
            min(tab$n_iv_obs), max(tab$n_iv_obs)))
stopifnot(all(abs(tab$period_obs - CL) < 5), all(tab$n_iv_obs >= 2))

## ---- the starting age densities, for the figure --------------------------------
ag <- seq(0, 34, by = 0.25)
startd <- lapply(res, function(z)
    round(ifelse(ag <= z$w, dbeta(pmin(pmax(ag / z$w, 1e-9), 1 - 1e-9), z$a, z$b) / z$w, 0), 5))

## the two time grids are shared by every series, so they are stored once
write_json(list(cycle_length = CL, R = RR, log10_total0 = LT0, n_c = N_C,
                obs = OBS, windows = WIN, caps = CAPS, ref_sd = REF_SD,
                ref_mean = REF_MEAN, families = FAMS, age_grid = ag,
                tfit = TFIT,
                t5 = ts[abs(ts %% 0.5) < 1e-9 & post],
                t1 = ts[abs(ts %% 1) < 1e-9 & post],
                series = res, start_density = startd,
                table = tab), OUT, auto_unbox = TRUE, digits = NA,
           dataframe = "columns")
cat(sprintf("\nwritten %s (%.1f KB)\n", OUT, file.size(OUT) / 1024))
cat("\nALL CHECKS PASSED\n")
