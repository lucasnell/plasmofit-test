## Wöckner et al.'s own growth models, plus the two simpler comparators, as a
## benchmark for this project's mechanistic fits. 2026-11-30, Lucas: "Write
## the sine-wave fitter ... Make sure the fitting process is the same as by
## Wockner and reproduces their results. We are interested in comparing
## estimates of both cycle length and R."
##
## The project's goal is an analysis that WORKS BETTER than the current
## methods (`CLAUDE.md`, "GOAL"); nothing has ever been scored against them.
## This script implements them. It does NOT run the simulation recovery test
## -- that waits on the inoculum question and on agreeing how to simulate.
##
## ---------------------------------------------------------------------------
## THE METHODS, as published
## ---------------------------------------------------------------------------
## Wöckner et al. (2020) J Infect Dis 221:963-972, Methods and Supplementary
## Methods (`_data/new-info/new-info/Wockner-2020/`), read 2026-11-30:
##
##   log-linear   log10(Y) = a + m * time
##   sine-wave    log10(Y) = a + m * time + c * sin(2*pi/period * time + k)
##
## with Y = parasites/mL by qPCR and time in DAYS. Fitted three ways:
##   by subject  ordinary least squares (log-linear) or nls (sine-wave)
##   by cohort   random intercept on `a` by subject
##   overall     nested random intercept on `a`, cohort and subject-in-cohort
## They report the growth rate m per day, the amplitude c, and the life cycle
## as period * 24 h. Derived rates:
##   PMR48  = 10^(2 m)            (2 days, the "accepted" 48 h cycle)
##   PMRLC  = 10^(m * period)     (one fitted life cycle)
##
## Two details from their Supplementary Methods that matter for reproduction:
##   - the sine-wave by subject did NOT converge for 41 of 177 subjects
##     ("five data points or fewer"); they used the log-linear estimate for
##     those, and a t test showed the two did not differ;
##   - "This model was fitted by subject using nonlinear regression and by
##     cohort and overall using a nonlinear mixed-effects model. The same
##     random effects described in the log-linear model were applied. In
##     addition ... the model fitted overall included a random effect for the
##     sine-wave phase shift modeled at the cohort level and assumed to be
##     independent of the random effect for a."
##   - "Model convergence and parameter estimation for the sine-wave models
##     fitted by subject were sensitive to the starting values of the model,
##     which were chosen as the estimated parameters of the sine-wave model
##     fitted by cohort, for the cohort to which the subject belonged." So the
##     cohort fits come FIRST and seed the subject fits; a bare grid search
##     instead returns negative and over-long periods, which is what a first
##     version of this script did.
##   - OZ439 Cohort 2 (n = 8) shows no sinusoid, so its period was FIXED.
##     Their Table 5 footnote says 38.4 h (1.6 days); their Supplementary
##     Methods text says 38.8 h. The two disagree; this script uses 1.6 days
##     as the table states, and FIX_LC_H can be set to 38.8 to check.
##
## Greischar and Childs (2023), "Extraordinary parasite multiplication rates
## in human malaria infections", Trends in Parasitology (`mmcm.pdf`, `mmc1.pdf`):
##
##   PMRobs  the observed iRBC count 2 days ahead divided by the count now,
##           max over t within a patient ("maximum observed PMR"). Needs
##           counts at t and t + 2 d.
##   PMRreg  linear regression of log10 iRBC count on day, per patient.
##           This is ALGEBRAICALLY Wöckner's log-linear PMR48 fitted by
##           subject, so the two literatures' "regression PMR" is one method;
##           the script computes it once and reports it under both names.
##
## Peak-to-peak cycle length, the simplest comparator (Lucas asked for "the
## time between iRBC peaks"). There is no published recipe, so this is a
## definition, stated here and open to change: remove each subject's
## log-linear trend, call a point a PEAK when it exceeds both neighbours in
## the residual series, and take the cycle length as the mean gap between
## successive peaks. A subject contributes only if it has at least two peaks.
## It is deliberately crude: it uses no model of sequestration and is limited
## by the ~0.5 d sampling, and that is the point of including it.
##
## ---------------------------------------------------------------------------
## DATA
## ---------------------------------------------------------------------------
## Their released processed data, Supplementary Table 2, parsed to
## `_data/wockner-suppl-table2.csv`: Time (days since inoculation),
## log10.av.ppml, av.ppml, Time.centered, Inoculum.Cohort.ID,
## Inoculum.Coh.Subject.ID; 1130 rows, 177 subjects, 27 cohorts. That is the
## set to reproduce against. It is NOT identical to this project's
## `_data/wockner-cleaned.csv`: both have 1130 rows and the same keys, but 48
## of our series have five points or fewer against their 41 non-converging,
## so the two differ somewhere. WOCK_DATA=cleaned fits our file instead, for
## the later comparison against our own posteriors on the same observations.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/wockner-sinewave.R > _data/wockner-sinewave-<date>.txt
##   WOCK_DATA=cleaned Rscript --vanilla _scripts/wockner-sinewave.R > _data/wockner-sinewave-cleaned-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(nlme))
options(width = 150)
## WOCK_FILE (added 2026-12-07): fit an arbitrary CSV in the
## `_data/wockner-cleaned.csv` column format -- time (h), para (per mL),
## trial, cohort, id. Used by `_scripts/recovery-wockner-arm.R` to run these
## methods on the recovery test's SIMULATED replicates, so the current
## methods and our model are scored on byte-identical data. WOCK_TAG names
## the cohort cache and the output rds; it MUST differ between replicates or
## the cohort fits of one would seed and overwrite the next.
WOCK_FILE <- Sys.getenv("WOCK_FILE", "")
SRC <- if (nzchar(WOCK_FILE)) {
    Sys.getenv("WOCK_TAG", "file")
} else {
    Sys.getenv("WOCK_DATA", "published")
}
FIX_LC_H <- as.numeric(Sys.getenv("WOCK_FIX_LC_H", "38.4"))   # OZ439 Cohort 2
FIX_COHORT <- "OZ439:CH2"

## ---- data ---------------------------------------------------------------
if (nzchar(WOCK_FILE)) {
    d <- read.csv(WOCK_FILE)
    stopifnot(all(c("time", "para", "trial", "cohort", "id") %in% names(d)))
    d <- data.frame(t = d$time / 24, y10 = log10(d$para),
                    coh = paste(d$trial, d$cohort, sep = ":"), subj = d$id)
} else if (SRC == "cleaned") {
    d <- read.csv("_data/wockner-cleaned.csv")
    d <- data.frame(t = d$time / 24, y10 = log10(d$para),
                    coh = paste(d$trial, d$cohort, sep = ":"), subj = d$id)
} else {
    r <- read.csv("_data/wockner-suppl-table2.csv", skip = 9)
    d <- data.frame(t = as.numeric(r$Time), y10 = as.numeric(r$log10.av.ppml),
                    coh = r$Inoculum.Cohort.ID, subj = r$Inoculum.Coh.Subject.ID)
}
d <- d[is.finite(d$t) & is.finite(d$y10), ]
d$coh <- factor(d$coh); d$subj <- factor(d$subj)
## time centred within cohort, as their Time.centered column is defined
d$tc <- d$t - ave(d$t, d$coh, FUN = mean)
cat(sprintf("DATA: %s | %d observations, %d subjects, %d cohorts | time %.2f-%.2f d | log10 parasites/mL %.2f-%.2f\n",
            SRC, nrow(d), nlevels(d$subj), nlevels(d$coh), min(d$t), max(d$t), min(d$y10), max(d$y10)))
npp <- table(d$subj)
cat(sprintf("        observations per subject: %s\n",
            paste(sprintf("%d:%d", as.integer(names(table(npp))), as.vector(table(npp))), collapse = " ")))

## ---- the models ----------------------------------------------------------
SINE <- y10 ~ a + m * t + c * sin(2 * pi / period * t + k)
PER_LO <- 0.8; PER_HI <- 3.0          # days; guard rails, reported if hit

## grid start for a cohort's population curve, used only to seed nlme
grid_start <- function(tt, yy) {
    lin <- lm(yy ~ tt); a0 <- coef(lin)[1]; m0 <- coef(lin)[2]
    c0 <- max(sqrt(2) * sd(residuals(lin)), 0.05); best <- NULL
    for (p0 in seq(1.2, 2.2, by = 0.05)) for (k0 in seq(0, 2 * pi, length.out = 9)[-9]) {
        f <- tryCatch(nls(yy ~ a + m * tt + c * sin(2 * pi / p0 * tt + k),
                          start = list(a = a0, m = m0, c = c0, k = k0),
                          control = nls.control(maxiter = 100, warnOnly = TRUE)),
                      error = function(e) NULL)
        if (!is.null(f) && (is.null(best) || deviance(f) < best$dev))
            best <- list(dev = deviance(f), v = c(coef(f)["a"], coef(f)["m"], coef(f)["c"],
                                                  period = p0, coef(f)["k"]))
    }
    if (is.null(best)) return(NULL)
    v <- best$v; names(v) <- c("a", "m", "c", "period", "k"); v
}
## one cohort, nlme with a random intercept on `a` by subject
fit_sine_cohort <- function(dc, fixed_period = NA) {
    st <- grid_start(dc$t, dc$y10); if (is.null(st)) return(NULL)
    if (!is.na(fixed_period)) {
        pf <- fixed_period
        f <- tryCatch(nlme(y10 ~ a + m * t + c * sin(2 * pi / pf * t + k),
                           fixed = a + m + c + k ~ 1, random = a ~ 1 | subj, data = dc,
                           start = st[c("a", "m", "c", "k")], method = "ML",
                           control = nlmeControl(maxIter = 200, msMaxIter = 200, pnlsTol = 0.1,
                                                 returnObject = TRUE)), error = function(e) NULL)
        if (is.null(f)) return(NULL)
        fe <- fixef(f)
        return(list(m = unname(fe["m"]), amp = abs(unname(fe["c"])), period = fixed_period,
                    k = unname(fe["k"]), a = unname(fe["a"])))
    }
    f <- tryCatch(nlme(SINE, fixed = a + m + c + period + k ~ 1, random = a ~ 1 | subj,
                       data = dc, start = st, method = "ML",
                       control = nlmeControl(maxIter = 200, msMaxIter = 200, pnlsTol = 0.1,
                                             returnObject = TRUE)), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    fe <- fixef(f)
    list(m = unname(fe["m"]), amp = abs(unname(fe["c"])), period = abs(unname(fe["period"])),
         k = unname(fe["k"]), a = unname(fe["a"]))
}
## one subject, nls seeded from its cohort's fit, as their Methods specify
## The free-period model has FIVE parameters (a, m, c, period, k) and the
## fixed-period one FOUR, so a fit needs at least six and five points
## respectively to have any residual degrees of freedom. Below that nls does
## not error on the underdetermined system, it SPINS: subject OZ439:CH3:S035,
## with 4 points, held a run at 99% CPU for 11 minutes before this guard was
## added (2026-11-30). Wockner et al. report the same boundary from the other
## side -- their by-subject sine-wave "did not converge for 41 of the 177
## subjects because insufficient data were available (five data points or
## fewer)" -- and fall back to the log-linear estimate, as this does.
fit_sine_subject <- function(tt, yy, seed, fixed_period = NA) {
    min_pts <- if (is.na(fixed_period)) 6L else 5L
    if (length(yy) < min_pts || is.null(seed)) return(NULL)
    if (!is.na(fixed_period)) {
        pf <- fixed_period
        f <- tryCatch(nls(yy ~ a + m * tt + c * sin(2 * pi / pf * tt + k),
                          start = list(a = seed["a"], m = seed["m"], c = seed["c"], k = seed["k"]),
                          control = nls.control(maxiter = 200, minFactor = 1/4096)),
                      error = function(e) NULL)
        if (is.null(f)) return(NULL)
        co <- coef(f)
        return(list(m = unname(co["m"]), amp = abs(unname(co["c"])), period = fixed_period, bound = FALSE))
    }
    f <- tryCatch(nls(yy ~ a + m * tt + c * sin(2 * pi / period * tt + k),
                      start = list(a = seed["a"], m = seed["m"], c = seed["c"],
                                   period = seed["period"], k = seed["k"]),
                      algorithm = "port",
                      lower = c(a = -Inf, m = -Inf, c = -Inf, period = PER_LO, k = -Inf),
                      upper = c(a = Inf, m = Inf, c = Inf, period = PER_HI, k = Inf),
                      control = nls.control(maxiter = 50, minFactor = 1/1024)),
                  error = function(e) NULL)
    if (is.null(f)) return(NULL)
    co <- coef(f); per <- unname(co["period"])
    list(m = unname(co["m"]), amp = abs(unname(co["c"])), period = per,
         bound = isTRUE(all.equal(per, PER_LO)) || isTRUE(all.equal(per, PER_HI)))
}

sm <- function(v, lab, published) {
    v <- v[is.finite(v)]
    cat(sprintf("   %-28s %6.2f (%5.2f)  %6.2f / %-6.2f  n = %3d    published: %s\n",
                lab, mean(v), sd(v), min(v), max(v), length(v), published))
}

## ---- by cohort, FIRST, because the subject fits are seeded from it --------
## The cohort stage takes ~35 min, so it is cached: delete the file to redo it.
COH_CACHE <- sprintf("_data/wockner-sinewave-cohortfits-%s.rds", SRC)
if (file.exists(COH_CACHE)) {
    .cc <- readRDS(COH_CACHE); coh_tab <- .cc$coh_tab; coh_seed <- .cc$coh_seed
    cat("\n(cohort fits read from ", COH_CACHE, ")\n", sep = "")
}
if (!exists("coh_tab")) {
cat("\n", strrep("-", 110), "\n1. BY COHORT. Sine-wave by nonlinear mixed-effects with a random intercept\n",
    "   on `a` by subject; log-linear likewise. Cells: mean (SD) over cohorts of\n",
    "   the per-cohort estimate, then min/max and the number of cohorts.\n\n", sep = "")
cohs <- levels(d$coh)
coh_tab <- data.frame(coh = cohs, ll_m = NA_real_, sw_m = NA_real_,
                      sw_amp = NA_real_, sw_lc = NA_real_, fixed = FALSE)
coh_seed <- vector("list", length(cohs)); names(coh_seed) <- cohs
for (i in seq_along(cohs)) {
    dc <- d[d$coh == cohs[i], ]; dc$subj <- droplevels(dc$subj)
    coh_tab$ll_m[i] <- tryCatch(fixef(lme(y10 ~ t, random = ~ 1 | subj, data = dc,
                                          method = "ML"))[2], error = function(e) NA_real_)
    fx <- if (identical(cohs[i], FIX_COHORT)) FIX_LC_H / 24 else NA
    s <- fit_sine_cohort(dc, fixed_period = fx)
    if (!is.null(s)) {
        coh_tab$sw_m[i] <- s$m; coh_tab$sw_amp[i] <- s$amp; coh_tab$sw_lc[i] <- s$period * 24
        coh_tab$fixed[i] <- !is.na(fx)
        coh_seed[[i]] <- c(a = s$a, m = s$m, c = s$amp, period = s$period, k = s$k)
    }
}
cat("   quantity                       mean (SD)      min / max      n          Wockner Table 5\n")
sm(coh_tab$ll_m, "log-linear growth rate", "0.73 (0.11), 0.56/0.99, n=27")
sm(coh_tab$sw_m, "sine-wave growth rate",  "0.77 (0.10), 0.62/0.97, n=27")
sm(coh_tab$sw_amp, "sine-wave amplitude",  "0.68 (0.17), 0.22/1.11, n=27")
sm(coh_tab$sw_lc[!coh_tab$fixed], "sine-wave life cycle (h)", "39.0 (2.46), 35.6/45.6, n=26")
}
saveRDS(list(coh_tab = coh_tab, coh_seed = coh_seed), COH_CACHE)

## ---- by subject, seeded from the cohort fit -------------------------------
cat("\n", strrep("-", 110), "\n2. BY SUBJECT, seeded from the subject's own cohort fit, as their Methods\n",
    "   specify. The period was FIXED at ", FIX_LC_H, " h for ", FIX_COHORT,
    ", excluded from the\n   life-cycle summary as they exclude it.\n\n", sep = "")
subj <- levels(d$subj)
out <- data.frame(subj = subj, coh = NA_character_, n = NA_integer_,
                  ll_m = NA_real_, sw_m = NA_real_, sw_amp = NA_real_, sw_lc = NA_real_,
                  sw_ok = FALSE, fixed = FALSE, at_bound = FALSE)
for (i in seq_along(subj)) {
    k <- d$subj == subj[i]; tt <- d$t[k]; yy <- d$y10[k]
    out$coh[i] <- as.character(d$coh[k][1]); out$n[i] <- length(yy)
    out$ll_m[i] <- unname(coef(lm(yy ~ tt))[2])
    fx <- if (identical(out$coh[i], FIX_COHORT)) FIX_LC_H / 24 else NA
    .t0 <- Sys.time()
    s <- fit_sine_subject(tt, yy, coh_seed[[out$coh[i]]], fixed_period = fx)
    .el <- as.numeric(difftime(Sys.time(), .t0, units = "secs"))
    if (.el > 5) message(sprintf("  SLOW subject %s (%d points): %.1f s", subj[i], length(yy), .el))
    if (i %% 25 == 0 || .el > 2) message(sprintf("  subject %d of %d, %.2f s", i, length(subj), .el))
    if (!is.null(s)) { out$sw_m[i] <- s$m; out$sw_amp[i] <- s$amp; out$sw_lc[i] <- s$period * 24
                       out$sw_ok[i] <- TRUE; out$fixed[i] <- !is.na(fx); out$at_bound[i] <- s$bound }
}
out$sw_m_used <- ifelse(out$sw_ok, out$sw_m, out$ll_m)
cat("   quantity                       mean (SD)      min / max      n          Wockner Table 5\n")
sm(out$ll_m,  "log-linear growth rate",  "0.72 (0.19), 0.11/1.73, n=177")
sm(out$sw_m,  "sine-wave growth rate",   "0.76 (0.16), 0.20/1.29, n=136")
sm(out$sw_amp, "sine-wave amplitude",    "0.70 (0.25), 0.14/1.59, n=136")
sm(out$sw_lc[!out$fixed], "sine-wave life cycle (h)", "39.5 (4.04), 30.6/55.0, n=128")
cat(sprintf("   sine-wave converged for %d of %d subjects (Wockner: 136 of 177)\n", sum(out$sw_ok), nrow(out)))
cat(sprintf("   subjects with <= 5 observations here: %d (Wockner's 41 failures had <= 5 points)\n", sum(out$n <= 5)))
cat(sprintf("   period at the [%.1f, %.1f] d guard rail: %d subjects\n", PER_LO, PER_HI, sum(out$at_bound)))

## ---- overall ---------------------------------------------------------------
cat("\n", strrep("-", 110), "\n3. OVERALL, all 177 subjects at once. Log-linear: nested random intercept on\n",
    "   `a`, cohort and subject-within-cohort. Sine-wave: the same, PLUS a\n",
    "   cohort-level random effect on the phase k, independent of the one on `a`,\n",
    "   as their Methods specify. Cells: estimate (95% interval).\n\n", sep = "")
ci <- function(est, se) sprintf("%.2f (%.2f-%.2f)", est, est - 1.96 * se, est + 1.96 * se)
ll_all <- lme(y10 ~ t, random = ~ 1 | coh/subj, data = d, method = "ML")
cat(sprintf("   log-linear growth rate: %-22s published: 0.71 (0.67-0.74)\n",
            ci(fixef(ll_all)[2], sqrt(vcov(ll_all)[2, 2]))))
st_all <- c(a = mean(d$y10), m = unname(fixef(ll_all)[2]),
            c = median(coh_tab$sw_amp, na.rm = TRUE),
            period = median(coh_tab$sw_lc, na.rm = TRUE) / 24, k = 0)
## The overall fit is the slow one: two random effects over 1130 points ran
## for 2.5 h without finishing on 2026-11-30. It is capped so the rest of the
## script still reports; raise WOCK_OVERALL_S if it times out.
## setTimeLimit does not interrupt compiled code inside nlme -- it ran 2.5 h
## past a 30 min limit on 2026-11-30 -- so the overall fit is SKIPPABLE
## instead, and when wanted is run under an external `timeout`.
sw_all <- if (Sys.getenv("WOCK_OVERALL", "1") != "1") {
    cat("   sine-wave overall: SKIPPED (WOCK_OVERALL=0)\n"); NULL
} else tryCatch(
    nlme(SINE, fixed = a + m + c + period + k ~ 1,
         random = list(coh = pdDiag(a + k ~ 1), subj = a ~ 1),
         groups = ~ coh/subj, data = d, start = st_all, method = "ML",
         control = nlmeControl(maxIter = 300, msMaxIter = 300, pnlsTol = 0.5, returnObject = TRUE)),
    error = function(e) {cat("   sine-wave overall did not fit:", conditionMessage(e), "\n"); NULL})
if (!is.null(sw_all)) {
    fe <- fixef(sw_all); se <- sqrt(diag(vcov(sw_all)))
    cat(sprintf("   sine-wave growth rate:  %-22s published: 0.75 (0.73-0.77)\n", ci(fe["m"], se["m"])))
    cat(sprintf("   sine-wave amplitude:    %-22s published: 0.63 (0.59-0.66)\n", ci(abs(fe["c"]), se["c"])))
    cat(sprintf("   sine-wave life cycle:   %-22s published: 38.8 (38.3-39.2) h\n",
                paste0(ci(abs(fe["period"]) * 24, se["period"] * 24), " h")))
}

## ---- cycle length: the simplest comparator ---------------------------------
cat("\n", strrep("-", 110), "\n4. PEAK-TO-PEAK CYCLE LENGTH (definition in the header; not a published\n",
    "   method). Cells: hours between successive peaks in the detrended series,\n",
    "   pooled over all gaps, and the per-subject mean.\n\n", sep = "")
gaps <- c(); nsub <- 0
for (s in subj) {
    k <- d$subj == s; tt <- d$t[k]; yy <- d$y10[k]
    o <- order(tt); tt <- tt[o]; yy <- yy[o]
    if (length(yy) < 5) next
    r <- residuals(lm(yy ~ tt))
    pk <- which(r[-c(1, length(r))] > r[-c(length(r) - 1, length(r))] &
                r[-c(1, length(r))] > r[-c(1, 2)]) + 1
    if (length(pk) >= 2) { gaps <- c(gaps, diff(tt[pk]) * 24); nsub <- nsub + 1 }
}
if (length(gaps)) {
    cat(sprintf("   %d gaps from %d subjects with two or more peaks: mean %.2f h (SD %.2f), median %.2f, range %.2f-%.2f\n",
                length(gaps), nsub, mean(gaps), sd(gaps), median(gaps), min(gaps), max(gaps)))
} else cat("   no subject had two or more peaks in the detrended series\n")

## ---- R: the three published estimators -------------------------------------
cat("\n", strrep("-", 110), "\n5. MULTIPLICATION RATE. PMRobs and PMRreg are Greischar and Childs's two\n",
    "   estimators; PMRreg is algebraically Wockner's log-linear PMR48 by subject,\n",
    "   so it appears once. PMR48 uses an assumed 48 h cycle; PMRLC uses each\n",
    "   subject's own fitted life cycle, and is the one comparable with this\n",
    "   project's R, which is per cycle. Cells: median over subjects, then the\n",
    "   interquartile range, the maximum, and how many exceed 16, a plausible\n",
    "   median burst size (Greischar and Childs's own yardstick).\n\n", sep = "")
pmr_obs <- vapply(subj, function(s) {
    k <- d$subj == s; tt <- d$t[k]; yy <- d$y10[k]
    o <- order(tt); tt <- tt[o]; yy <- yy[o]
    r <- vapply(seq_along(tt), function(i) {
        j <- which(abs(tt - (tt[i] + 2)) < 1e-6)
        if (length(j) == 1) 10^(yy[j] - yy[i]) else NA_real_ }, 0)
    if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE) }, 0)
pmr_reg <- 10^(2 * out$ll_m)
pmr48_sw <- 10^(2 * out$sw_m_used)
pmrlc_sw <- ifelse(out$sw_ok, 10^(out$sw_m_used * out$sw_lc / 24), NA)
row <- function(v, lab) { v <- v[is.finite(v)]
    cat(sprintf("   %-42s %8.1f  %8.1f-%-8.1f %10.1f   %3d of %3d\n", lab,
                median(v), quantile(v, 0.25), quantile(v, 0.75), max(v), sum(v > 16), length(v))) }
cat("   estimator                                   median        IQR              max      > 16\n")
row(pmr_obs,  "PMRobs, max observed over 2 d (G and C)")
row(pmr_reg,  "PMRreg = Wockner log-linear PMR48")
row(pmr48_sw, "Wockner sine-wave PMR48 (48 h assumed)")
row(pmrlc_sw, "Wockner sine-wave PMRLC (fitted cycle)")
cat(sprintf("\n   subjects with no pair of observations exactly 2 d apart, so no PMRobs: %d of %d\n",
            sum(!is.finite(pmr_obs)), length(pmr_obs)))
cat("   For reference, this project's mechanistic R is per life cycle and is\n",
    "   reported per trial, not per subject, so PMRLC is its comparator.\n", sep = "")

saveRDS(list(subject = out, cohort = coh_tab, gaps = gaps,
             pmr = data.frame(subj = subj, pmr_obs = pmr_obs, pmr_reg = pmr_reg,
                              pmr48_sw = pmr48_sw, pmrlc_sw = pmrlc_sw),
             source = SRC),
        sprintf("_data/wockner-sinewave-%s.rds", SRC))
cat(sprintf("\nwritten _data/wockner-sinewave-%s.rds\n", SRC))
