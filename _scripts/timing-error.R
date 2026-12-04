## HOW MUCH SAMPLE-TIMING ERROR DO THE DATA IMPLY? 2026-12-04, Lucas asking
## after `_scripts/series-structure.R` found a per-series phase shift of
## sd 3.51 h and I raised timing error as an alternative to biology.
##
## THE DISCRIMINATOR. Timing error comes in two kinds and they look
## completely different in the residuals, with s(t) = d log10(shape)/dt:
##
##   PER-OBSERVATION jitter, sd sigma_t: each draw is early or late
##     independently. Adds variance sigma_t^2 * s(t)^2 to the residual --
##     HETEROSCEDASTIC, larger where the curve is steep, and it does NOT
##     produce a coherent per-series shift. With n_i observations it would
##     fake a per-series shift of only about sigma_t / sqrt(n_i).
##
##   PER-SERIES offset, sd sigma_s: the whole series is mis-dated, e.g. the
##     inoculation time was recorded wrongly. Produces exactly the coherent
##     shift series-structure.R measured.
##
## So the two are separable, and the question is how much of the 3.51 h
## needs each.
##
##   Rscript --vanilla _scripts/timing-error.R > _data/timing-error-<date>.txt

.libPaths(c("/home2/lan68/plasmofit/.Rlib-t0",
            "/home/lan68/R/x86_64-pc-linux-gnu-library/4.6"))
suppressPackageStartupMessages({library(plasmofit); library(rstan)
                                library(readr); library(dplyr)})
options(width = 170)
D <- "_data/"
f <- readRDS(sprintf("%swock-fit-pb_t0series_sd27_nc768-pinned.rds", D))
s <- summary(f)$summary
CL <- s["cycle_length[1]", "mean"]; RV <- s["R[1]", "mean"]
A <- s["start_alpha[1]", "mean"]; B <- s["start_beta[1]", "mean"]
NC <- 768L; W <- 24
lt0 <- colMeans(as.matrix(f, pars = "log10_total0"))
sdv <- colMeans(as.matrix(f, pars = "sd_iRBC"))

pf <- read_csv(sprintf("%swockner-cleaned.csv", D), col_types = "cccdcdd") |>
    mutate(obs_error = paste(interaction(trial, cohort, drop = TRUE)))
first <- !duplicated(pf$id); sid <- pf$id[first]
names(lt0) <- sid
gsd <- setNames(as.integer(factor(pf$obs_error[first],
                levels = unique(pf$obs_error[first]))), sid)

tg <- seq(60, 228, by = 0.25)
M <- ceiling(max(tg)/35) + 4; r_max <- M*NC + NC; tau <- NC*tg/CL
rl <- as.integer(pmax(1, floor(tau - 10*sqrt(tau)))); rh <- as.integer(ceiling(tau + 10*sqrt(tau)))
shape <- plasmofit:::ew_poly_series_win(CL, NC, W, A, B, 0, RV, 0, length(tg), tg,
    as.integer(M), as.integer(r_max), lgamma(1:r_max), (1:r_max)-1, rl, rh,
    as.integer(pmax(1, ceiling(rl/NC - 1))), as.integer(floor((rh-2)/NC + 1)))
sh_at <- approxfun(tg, shape); d_at <- approxfun(tg[-1], diff(log10(shape))/diff(tg))
pf$yhat <- 10^(lt0[pf$id]) * sh_at(pf$time)
pf$resid <- log10(pf$para) - log10(pf$yhat + 1)
pf$s <- d_at(pf$time)
pf$sd_i <- sdv[gsd[pf$id]]
stopifnot(all(is.finite(pf$resid)), all(is.finite(pf$s)))

cat("1. THE EXCHANGE RATE between hours of timing error and log10 units of\n")
cat("   residual. |s(t)| is how fast the fitted curve moves. Cells: its\n")
cat("   distribution over the 1130 observations, and what one hour of\n")
cat("   mistiming costs in log10 at each.\n\n")
qs <- quantile(abs(pf$s), c(0.1, 0.25, 0.5, 0.75, 0.9))
cat("   quantile of |s|      10%     25%     50%     75%     90%\n")
cat(sprintf("   log10 per hour    %7.4f %7.4f %7.4f %7.4f %7.4f\n", qs[1], qs[2], qs[3], qs[4], qs[5]))
cat(sprintf("   mean |s| %.4f log10/h, so the fitted residual sd of %.4f corresponds to\n",
            mean(abs(pf$s)), sd(pf$resid)))
cat(sprintf("   %.2f h of mistiming IF every bit of residual were timing error.\n",
            sd(pf$resid) / mean(abs(pf$s))))

cat("\n2. IS THE RESIDUAL HETEROSCEDASTIC IN |s|? Per-observation jitter of sd\n")
cat("   sigma_t adds sigma_t^2 * s^2 to the residual variance, so regressing\n")
cat("   the squared residual on s^2 estimates it. Cells: the fitted slope\n")
cat("   with its standard error, the implied sigma_t in hours, and the\n")
cat("   intercept, which is the timing-free error variance. Done within\n")
cat("   sd_iRBC group so the known heteroscedasticity between cohorts does\n")
cat("   not masquerade as this.\n\n")
pf$r2 <- pf$resid^2; pf$s2 <- pf$s^2
m <- lm(r2 ~ 0 + factor(gsd[id]) + s2, data = pf)
co <- coef(summary(m))["s2", ]
icpt <- mean(coef(m)[grep("factor", names(coef(m)))])
cat(sprintf("   slope on s^2  %+.4f (se %.4f), t = %+.2f\n", co[1], co[2], co[1]/co[2]))
cat(sprintf("   implied per-observation timing sd  %s\n",
    if (co[1] > 0) sprintf("%.2f h  [%.2f, %.2f]", sqrt(co[1]),
        sqrt(max(0, co[1] - 1.96*co[2])), sqrt(co[1] + 1.96*co[2])) else
        "none: the slope is negative, so there is no heteroscedasticity in |s| to explain"))
cat(sprintf("   mean timing-free error variance %.4f  (sd %.4f log10)\n", icpt, sqrt(icpt)))

cat("\n3. COULD PER-OBSERVATION JITTER FAKE THE PER-SERIES SHIFT? Random\n")
cat("   jitter of sd sigma_t over n_i observations produces an apparent\n")
cat("   coherent shift of about sigma_t / sqrt(n_i). Cells: the observed\n")
cat("   per-series shift sd from series-structure.R against what jitter\n")
cat("   alone would fake, at a range of sigma_t.\n\n")
ni <- as.numeric(table(pf$id)); OBS <- 3.512
cat(sprintf("   observations per series: %d to %d, mean %.1f\n\n", min(ni), max(ni), mean(ni)))
cat("   if per-observation sigma_t were   it would fake a per-series shift sd of\n")
for (st in c(0.5, 1, 2, 3, 5, 8)) cat(sprintf("        %4.1f h                              %5.2f h\n",
                                              st, st / sqrt(mean(ni))))
cat(sprintf("\n   OBSERVED per-series shift sd: %.2f h\n", OBS))
cat(sprintf("   jitter alone would need sigma_t = %.1f h to fake it -- and that much\n",
            OBS * sqrt(mean(ni))))
cat("   jitter would also show up in section 2 as strong heteroscedasticity.\n")

cat("\n4. WHAT THE RESIDUALS LOOK LIKE WHERE THE CURVE IS FLAT. If the\n")
cat("   residual were mostly timing error it would nearly vanish at the\n")
cat("   peaks and troughs, where s is near zero. Cells: the residual sd in\n")
cat("   quintiles of |s|, with the count in each.\n\n")
pf$bin <- cut(abs(pf$s), quantile(abs(pf$s), seq(0, 1, 0.2)), include.lowest = TRUE)
z <- pf |> group_by(bin) |> summarise(n = n(), mean_abs_s = mean(abs(s)),
                                      resid_sd = sd(resid), .groups = "drop")
cat("   |s| bin                       n   mean |s|   residual sd\n")
for (i in seq_len(nrow(z)))
    cat(sprintf("   %-24s %4d    %7.4f      %7.4f\n", z$bin[i], z$n[i], z$mean_abs_s[i], z$resid_sd[i]))
cat(sprintf("\n   flattest quintile residual sd %.4f against steepest %.4f, ratio %.2f\n",
            z$resid_sd[1], z$resid_sd[nrow(z)], z$resid_sd[nrow(z)]/z$resid_sd[1]))
cat("   Timing error alone predicts a ratio equal to the ratio of mean |s|,\n")
cat(sprintf("   which is %.1f. A ratio near 1 means the residual is mostly NOT timing.\n",
            z$mean_abs_s[nrow(z)]/z$mean_abs_s[1]))
cat("\nDONE\n")
