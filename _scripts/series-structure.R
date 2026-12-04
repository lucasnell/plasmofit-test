## IS sd_iRBC ABSORBING SOMETHING REAL? 2026-12-04, Lucas: "The sd_iRBC
## grouping is not motivated by any biology I am aware of. I suspect it's
## taking the place of something else that varies either by individual time
## series, trial, etc."
##
## The suspicion has a concrete shape. `grp_sd` is trial x cohort, 27
## groups, and it is FINER than any grouping in the mean model: `grp_init`
## is trial x inoculum (14), `grp_cl` and `grp_R` are trial (13). Only
## `log10_total0` is per series, and only since entry 75. So if anything
## real varies at the cohort or series level, the mean model cannot
## represent it and a per-group error scale is the only place for it to go.
##
## THE TEST. Take entry 75's fit, which passes the gate and already gives
## every series its own level. Its residual for series i at time t is
##
##     r_i(t) = log10(y) - log10(10^lt0_i * shape(t) + 1)
##
## where `shape` is the single shared trajectory. Two specific departures
## leave specific signatures, both LINEAR in the residual:
##
##   a PHASE shift of delta_i hours        r_i(t) ~ delta_i * s(t)
##   a CYCLE LENGTH error of eps_i         r_i(t) ~ eps_i * (t/cl) * s(t)
##
## with s(t) = d log10(shape) / dt. A phase shift moves the whole curve; a
## cycle-length error moves it progressively more as t grows. Fitting both
## per series says which, if either, is there -- and how much of the
## residual variance each removes, against `sd_iRBC` itself.
##
##   Rscript --vanilla _scripts/series-structure.R > _data/series-structure-<date>.txt

.libPaths(c("/home2/lan68/plasmofit/.Rlib-t0",
            "/home/lan68/R/x86_64-pc-linux-gnu-library/4.6"))
suppressPackageStartupMessages({library(plasmofit); library(rstan)
                                library(readr); library(dplyr)})
options(width = 170)
D <- "_data/"

f <- readRDS(sprintf("%swock-fit-pb_t0series_sd27_nc768-pinned.rds", D))
s <- summary(f)$summary
CL <- s["cycle_length[1]", "mean"]; RV <- s["R[1]", "mean"]
A  <- s["start_alpha[1]", "mean"]; B <- s["start_beta[1]", "mean"]
NC <- 768L; W <- 24
lt0 <- colMeans(as.matrix(f, pars = "log10_total0"))
sdv <- colMeans(as.matrix(f, pars = "sd_iRBC"))
cat(sprintf("entry 75: cycle_length %.3f h, R %.2f, start Beta(%.3f, %.3f) on [0,%g] h, n_c %d\n",
            CL, RV, A, B, W, NC))
cat(sprintf("          %d per-series log10_total0, %d sd_iRBC groups\n\n", length(lt0), length(sdv)))

pf <- read_csv(sprintf("%swockner-cleaned.csv", D), col_types = "cccdcdd") |>
    mutate(inoc = paste(interaction(trial, inoc_size, drop = TRUE)),
           obs_error = paste(interaction(trial, cohort, drop = TRUE)))
first <- !duplicated(pf$id); sid <- pf$id[first]
gi <- as.integer(factor(pf$inoc[first], levels = unique(pf$inoc[first])))
gsd <- as.integer(factor(pf$obs_error[first], levels = unique(pf$obs_error[first])))
names(gi) <- sid; names(gsd) <- sid
## log10_total0 is indexed by grp_t0, which archer_stan_data() codes as
## factor(v[first_row], levels = unique(v[first_row])) -- FIRST-APPEARANCE
## order of the series id, not alphabetical. Name it accordingly or the
## lookup below silently returns NA.
stopifnot(length(lt0) == length(sid), length(sdv) == max(gsd))
names(lt0) <- sid

## the single shared noiseless shape, and its log10 derivative, on a fine grid
tg <- seq(60, 228, by = 0.25)
M <- ceiling(max(tg) / 35) + 4; r_max <- M * NC + NC
tau <- NC * tg / CL
rl <- as.integer(pmax(1, floor(tau - 10 * sqrt(tau))))
rh <- as.integer(ceiling(tau + 10 * sqrt(tau)))
shape <- plasmofit:::ew_poly_series_win(CL, NC, W, A, B, 0, RV, 0, length(tg), tg,
                                        as.integer(M), as.integer(r_max),
                                        lgamma(1:r_max), (1:r_max) - 1, rl, rh,
                                        as.integer(pmax(1, ceiling(rl / NC - 1))),
                                        as.integer(floor((rh - 2) / NC + 1)))
lsh <- log10(shape)
dsh <- c(NA, diff(lsh) / diff(tg))          # d log10(shape) / dt
sh_at <- approxfun(tg, shape); d_at <- approxfun(tg[-1], dsh[-1])

pf$yhat <- 10^(lt0[pf$id]) * sh_at(pf$time)
pf$resid <- log10(pf$para) - log10(pf$yhat + 1)
pf$s <- d_at(pf$time)
stopifnot(all(is.finite(pf$resid)), all(is.finite(pf$s)))

cat("1. IS THERE A PER-SERIES SIGNATURE AT ALL? Cells: the residual sd of\n")
cat("   entry 75 as fitted, then after removing, series by series, a free\n")
cat("   PHASE shift, a free CYCLE-LENGTH error, or both. `% removed` is the\n")
cat("   reduction in residual variance. Each per-series term costs one\n")
cat("   degree of freedom in 177 series over 1130 observations, so a term\n")
cat("   that removes less than about 16% is buying nothing.\n\n")
base <- sum(pf$resid^2); n <- nrow(pf)
fitper <- function(cols) {
    rss <- 0; est <- c()
    for (k in split(seq_len(n), pf$id)) {
        X <- do.call(cbind, lapply(cols, \(f) f(pf[k, ])))
        q <- qr(X); rss <- rss + sum(qr.resid(q, pf$resid[k])^2)
        est <- c(est, qr.coef(q, pf$resid[k])[1])
    }
    list(rss = rss, est = est)
}
ph <- fitper(list(\(d) d$s))
cle <- fitper(list(\(d) (d$time / CL) * d$s))
bo <- fitper(list(\(d) d$s, \(d) (d$time / CL) * d$s))
cat(sprintf("   as fitted                      residual sd %.4f\n", sqrt(base / n)))
cat(sprintf("   + per-series phase             residual sd %.4f   %5.1f%% removed\n",
            sqrt(ph$rss / n), 100 * (1 - ph$rss / base)))
cat(sprintf("   + per-series cycle-length      residual sd %.4f   %5.1f%% removed\n",
            sqrt(cle$rss / n), 100 * (1 - cle$rss / base)))
cat(sprintf("   + both                         residual sd %.4f   %5.1f%% removed\n",
            sqrt(bo$rss / n), 100 * (1 - bo$rss / base)))
cat(sprintf("   (a per-series intercept, which entry 75 already has, would remove %5.1f%%)\n",
            100 * (1 - fitper(list(\(d) rep(1, nrow(d))))$rss / base)))

cat("\n2. HOW BIG ARE THEY? Cells: the per-series estimates' spread. A phase\n")
cat("   shift is in hours; a cycle-length error is in hours of cycle. Entry\n")
cat("   63's per-UNIT phases span 7.75 to 38.92 h of a ~40.8 h cycle, so\n")
cat("   that is the scale to beat.\n\n")
cat(sprintf("   per-series phase shift      sd %6.3f h, range %+6.2f to %+6.2f, IQR %6.3f\n",
            sd(ph$est), min(ph$est), max(ph$est), IQR(ph$est)))
cat(sprintf("   per-series cycle-length err sd %6.3f h, range %+6.2f to %+6.2f, IQR %6.3f\n",
            sd(cle$est), min(cle$est), max(cle$est), IQR(cle$est)))

cat("\n3. DOES IT LIVE AT THE SERIES, THE COHORT, OR THE UNIT? Variance of the\n")
cat("   per-series phase estimate decomposed over the groupings the model\n")
cat("   has. If most of it is BETWEEN cohorts, a per-cohort phase would\n")
cat("   capture it and `grp_sd`'s 27 groups are the right resolution --\n")
cat("   which would be the mechanism Lucas suspects.\n\n")
ps <- setNames(ph$est, names(split(seq_len(n), pf$id)))
gg <- data.frame(id = names(ps), phase = as.numeric(ps),
                 unit = gi[names(ps)], cohort = gsd[names(ps)])
for (lv in c("unit", "cohort")) {
    m <- tapply(gg$phase, gg[[lv]], mean)
    wv <- mean(tapply(gg$phase, gg[[lv]], \(x) if (length(x) > 1) var(x) else NA), na.rm = TRUE)
    cat(sprintf("   by %-7s (%2d groups): between sd %6.3f h, within sd %6.3f h, between share %4.1f%%\n",
                lv, length(m), sd(m), sqrt(wv), 100 * var(m) / (var(m) + wv)))
}

cat("\n4. DOES IT EXPLAIN sd_iRBC? If the 27 error scales are absorbing a\n")
cat("   phase spread the mean model cannot express, a cohort whose series\n")
cat("   disagree in phase should have a LARGER fitted sd_iRBC. Cells: the\n")
cat("   Spearman correlation across the 27 cohorts between the fitted\n")
cat("   sd_iRBC and the within-cohort spread of the per-series phase, and\n")
cat("   the same against the within-cohort residual sd for comparison.\n\n")
coh <- gg |> group_by(cohort) |>
    summarise(n = n(), phase_sd = if (n() > 1) sd(phase) else NA_real_, .groups = "drop")
coh$sd_iRBC <- sdv[coh$cohort]
rr <- pf |> mutate(cohort = gsd[id]) |> group_by(cohort) |>
    summarise(res_sd = sd(resid), .groups = "drop")
coh <- left_join(coh, rr, by = "cohort")
ok <- !is.na(coh$phase_sd)
cat(sprintf("   sd_iRBC vs within-cohort phase spread : Spearman %+.3f over %d cohorts\n",
            cor(coh$sd_iRBC[ok], coh$phase_sd[ok], method = "spearman"), sum(ok)))
cat(sprintf("   sd_iRBC vs within-cohort residual sd  : Spearman %+.3f over %d cohorts\n",
            cor(coh$sd_iRBC, coh$res_sd, method = "spearman"), nrow(coh)))
cat(sprintf("   sd_iRBC itself: %.3f to %.3f over 27 cohorts; series per cohort %d to %d\n",
            min(sdv), max(sdv), min(coh$n), max(coh$n)))
cat("\nDONE\n")
