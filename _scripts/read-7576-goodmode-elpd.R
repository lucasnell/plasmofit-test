## Entry 75 against the GOOD-MODE CHAINS of entry 76, on PREDICTION as well
## as sampler diagnostics. 2026-12-04, at Lucas's request: "compare the
## diagnostics (including elpd, etc) for entry 75 to just the good-mode
## chains of entry 76. Not reportable, I know, but useful."
##
## Companion to `_scripts/read-7576-goodmode.R`, which did the same chain
## selection for cycle_length, R and sd_iRBC but computed no LOO. Everything
## here is the part that script left out.
##
## NOT REPORTABLE, and for a reason that bites harder on elpd than on the
## parameter summaries:
##
##   1. Conditioning on the chains that agree gives the posterior GIVEN a
##      mode, not the posterior. A LOO computed from it is the expected
##      log predictive density of a DIFFERENT, narrower predictive
##      distribution. It is not an estimate of entry 76's elpd.
##   2. Discarding the other modes removes between-mode variance from the
##      predictive, which generally RAISES elpd when the retained mode fits
##      well. So a good-mode elpd flatters entry 76, and any gap entry 75
##      still shows over it is, if anything, a lower bound.
##   3. The retained draw counts differ (8000 / 7000 / 6000), which changes
##      the Monte Carlo error of each elpd but not its expectation.
##   4. `loo_compare()`'s se_diff assumes both inputs are posteriors from
##      the same data. Only the "same data" half holds here.
##
## Entry 76's pre-registered verdict is unaffected: max R-hat 15.474 on the
## original and 23.905 on the reseed, so the single-`sd_iRBC` variant is not
## usable and entry 75's 27 trial x cohort error groups stand UNTESTED
## against it rather than preferred over it.
##
## GOOD MODE, defined exactly as in read-7576-goodmode.R and in the entry-76
## verdict: a chain whose posterior mean lp__ is within 20 log units of the
## best chain's. Entry 75 keeps 8 of 8, so it is the control.
##
## THE QUESTION, fixed before looking. The good mode moves entry 76's cycle
## length to 41.94 h against entry 75's 41.24 h, a 0.70 h difference with no
## convergence failure to blame it on. Does the 27-group error structure pay
## for itself in PREDICTION over a single scale once both are read on
## well-behaved chains, and if so, is the gain concentrated in the trial x
## cohort groups whose fitted scale is furthest from the single pooled one?
## Section 6 is that test, and it is the one that would explain the 0.70 h.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-7576-goodmode-elpd.R \
##       > _data/read-7576-goodmode-elpd-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(rstan); library(loo); library(posterior)
})
options(width = 170)
D <- "_data/"
LPGAP <- 20

CFG <- c("75"          = "pb_t0series_sd27_nc768-pinned",
         "76 original" = "pb_t0series_sd1_nc768-pinned",
         "76 reseed"   = "pb_t0series_sd1_nc768-pinned-s20261203")
NPAR <- c("75" = 210, "76 original" = 184, "76 reseed" = 184)

fp  <- function(c) sprintf("%swock-fit-%s.rds",  D, c)
dp  <- function(c) sprintf("%swock-data-%s.rds", D, c)

cat("ENTRY 75 AGAINST ENTRY 76's GOOD-MODE CHAINS: diagnostics and elpd\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by ",
    "_scripts/read-7576-goodmode-elpd.R\n", sep = "")
cat(strrep("=", 110), "\n\n")
cat("NOT REPORTABLE. A good-mode LOO is the predictive density of a\n")
cat("mode-conditioned distribution, not of entry 76's posterior, and\n")
cat("dropping the other modes narrows the predictive in entry 76's favour.\n")
cat("Entry 76 FAILS the gate (15.474 original, 23.905 reseed) and the\n")
cat("single-sd_iRBC variant remains unusable. Read the script header.\n\n")

## ---------------------------------------------------------------- 1. chains
cat("1. WHICH CHAINS ARE IN THE GOOD MODE. Cells: each chain's posterior\n")
cat("   mean lp__ over its 1000 post-warmup draws, and whether it is within\n")
cat("   20 log units of that fit's best chain. Same criterion as the\n")
cat("   entry-76 verdict and as _scripts/read-7576-goodmode.R.\n\n")

F <- list(); GOOD <- list(); NCH <- c()
for (k in names(CFG)) {
    f <- readRDS(fp(CFG[[k]])); F[[k]] <- f
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    g <- lp >= max(lp) - LPGAP
    GOOD[[k]] <- which(g); NCH[k] <- length(lp)
    cat(sprintf("   %-12s %s  -> keeping %d of %d\n", k,
                paste(sprintf("%9.1f%s", lp, ifelse(g, " ", "*")), collapse = ""),
                sum(g), length(lp)))
}
cat("   (* = dropped)\n")
stopifnot(length(GOOD[["75"]]) == NCH["75"])   # the control must keep all 8

## ------------------------------------------------- 2. sampler diagnostics
cat("\n2. SAMPLER DIAGNOSTICS, all chains against good-mode chains only.\n")
cat("   These are per-transition quantities, so restricting to a chain\n")
cat("   subset is legitimate for them in a way it is not for R-hat. Cells,\n")
cat("   over post-warmup transitions of the chains in the set: divergent\n")
cat("   transitions (count and percent), percent of iterations at\n")
cat("   max_treedepth = 12, mean treedepth, mean adapted step size, mean\n")
cat("   accept_stat (target 0.99), and the minimum per-chain E-BFMI\n")
cat("   (values below 0.3 flag poor energy exploration).\n\n")
cat("   fit            chains  divergent        at max  treedepth  stepsize  accept  min E-BFMI\n")

ebfmi <- function(x) {
    e <- x[, "energy__"]
    sum(diff(e)^2) / length(e) / stats::var(e)
}
for (k in names(CFG)) {
    sp <- get_sampler_params(F[[k]], inc_warmup = FALSE)
    for (lab in c("all", "good")) {
        ch <- if (lab == "all") seq_len(NCH[k]) else GOOD[[k]]
        s <- sp[ch]
        nit <- sum(vapply(s, nrow, 1L))
        dv <- sum(unlist(lapply(s, \(x) x[, "divergent__"])))
        td <- unlist(lapply(s, \(x) x[, "treedepth__"]))
        cat(sprintf("   %-12s %2d      %5d (%4.1f%%)  %5.1f%%   %8.2f  %8.4f  %6.3f  %10.3f\n",
                    if (lab == "all") k else "", length(ch),
                    dv, 100 * dv / nit, 100 * mean(td >= 12), mean(td),
                    mean(vapply(s, \(x) mean(x[, "stepsize__"]), 1)),
                    mean(unlist(lapply(s, \(x) x[, "accept_stat__"]))),
                    min(vapply(s, ebfmi, 1))))
    }
}

## ------------------------------------------------------- 3. R-hat and ESS
cat("\n3. MIXING, all chains against good-mode chains only. Cells: max R-hat\n")
cat("   and the minimum bulk and tail effective sample sizes over the\n")
cat("   MODEL'S OWN parameters (log_lik and lp__ excluded, so these are\n")
cat("   about the model rather than 1130 derived quantities), with the\n")
cat("   parameter holding the worst R-hat. Draws is the retained total.\n")
cat("   The all-chains row is the real diagnostic; the good-mode row is an\n")
cat("   agreement statistic over chains SELECTED for agreeing, and cannot\n")
cat("   be read as a convergence check.\n\n")
cat("   fit            chains   draws   max R-hat   ESS bulk   ESS tail   worst parameter\n")

mod_pars <- function(f) {
    p <- setdiff(f@model_pars, c("log_lik", "lp__"))
    p[vapply(p, \(q) prod(f@par_dims[[q]]) > 0, TRUE)]
}
for (k in names(CFG)) {
    f <- F[[k]]; pars <- mod_pars(f)
    a_all <- extract(f, pars = pars, permuted = FALSE)
    for (lab in c("all", "good")) {
        ch <- if (lab == "all") seq_len(NCH[k]) else GOOD[[k]]
        a <- a_all[, ch, , drop = FALSE]
        rh <- apply(a, 3, posterior::rhat)
        eb <- apply(a, 3, posterior::ess_bulk)
        et <- apply(a, 3, posterior::ess_tail)
        cat(sprintf("   %-12s %2d     %6d   %9.3f   %8.0f   %8.0f   %s\n",
                    if (lab == "all") k else "", length(ch),
                    prod(dim(a)[1:2]),
                    max(rh, na.rm = TRUE), min(eb, na.rm = TRUE),
                    min(et, na.rm = TRUE), names(which.max(rh))[1]))
    }
    rm(a_all); gc(FALSE)
}

## ------------------------------------------- 4. estimates with MC error
cat("\n4. THE ESTIMATES, good-mode chains only, WITH MONTE CARLO ERROR. The\n")
cat("   0.70 h cycle-length difference between 75 and 76's good mode has to\n")
cat("   be judged against this, not against the posterior sd. Cells:\n")
cat("   posterior mean, its Monte Carlo standard error, posterior sd, and\n")
cat("   the 2.5-97.5%% quantiles, over the retained draws. cycle_length in\n")
cat("   hours; R is the single pooled per-cycle multiplication factor;\n")
cat("   sd_iRBC is on log10(iRBC + 1) and is a MEAN OVER GROUPS for entry\n")
cat("   75 (27 trial x cohort groups) and a single parameter for entry 76.\n\n")
cat("   fit            quantity         mean      mcse       sd    [     2.5%%,    97.5%%]\n")

sub <- function(f, ch, p) extract(f, pars = p, permuted = FALSE)[, ch, , drop = FALSE]
for (k in names(CFG)) {
    f <- F[[k]]; ch <- GOOD[[k]]
    for (q in c("cycle_length", "R")) {
        a <- sub(f, ch, q)[, , 1, drop = FALSE]
        v <- as.vector(a)
        cat(sprintf("   %-12s   %-14s %7.3f  %8.4f %8.4f   [%8.3f, %8.3f]\n",
                    k, q, mean(v), posterior::mcse_mean(a[, , 1]), sd(v),
                    quantile(v, 0.025), quantile(v, 0.975)))
    }
    a <- sub(f, ch, "sd_iRBC")
    if (dim(a)[3] == 1L) {
        v <- as.vector(a)
        cat(sprintf("   %-12s   %-14s %7.3f  %8.4f %8.4f   [%8.3f, %8.3f]\n",
                    k, "sd_iRBC (1 grp)", mean(v), posterior::mcse_mean(a[, , 1]),
                    sd(v), quantile(v, 0.025), quantile(v, 0.975)))
    } else {
        pm <- apply(a, 3, mean)
        cat(sprintf("   %-12s   %-14s %7.3f  %8s %8.4f   [%8.3f, %8.3f]  (range over %d groups)\n",
                    k, "sd_iRBC (mean)", mean(pm), "--", sd(pm),
                    min(pm), max(pm), length(pm)))
    }
}

## ------------------------------------------------------------- 5. the LOO
cat("\n5. PREDICTION. Leave-one-observation-out PSIS-LOO over the same 1130\n")
cat("   observations, recomputed from the retained chains only --\n")
cat("   loo::loo(ll, r_eff = loo::relative_eff(exp(ll))), the same call\n")
cat("   archer_loo() makes, with the chain dimension subset first so r_eff\n")
cat("   is computed from the chains actually used. Cells: elpd_loo and its\n")
cat("   standard error (higher is better); p_loo, the effective number of\n")
cat("   parameters, to be read against n_par, the degrees of freedom in the\n")
cat("   Stan parameters block; and counts of the 1130 pointwise Pareto k by\n")
cat("   the usual bands, with the largest. k above 0.7 means that point's\n")
cat("   contribution is unreliable.\n\n")

D75 <- readRDS(dp(CFG[["75"]]))
D76 <- readRDS(dp(CFG[["76 original"]]))
D76r <- readRDS(dp(CFG[["76 reseed"]]))
stopifnot(identical(D75$y, D76$y), identical(D75$y, D76r$y),
          D75$n_total_obs == 1130L)
cat("   (data lists asserted: entries 75, 76 and the 76 reseed hold the\n")
cat("    same 1130 observations in the same order.)\n\n")

ll_sub <- function(f, ch) {
    ll <- extract(f, "log_lik", permuted = FALSE)
    ll[, ch, , drop = FALSE]
}
LL <- list(); LOO <- list(); NP <- c()
SETS <- list(c("75", "all"), c("76 original", "all"), c("76 original", "good"),
             c("76 reseed", "all"), c("76 reseed", "good"))
for (s in SETS) {
    k <- s[1]; lab <- s[2]
    ch <- if (lab == "all") seq_len(NCH[k]) else GOOD[[k]]
    nm <- sprintf("%s, %s (%d ch)", k, lab, length(ch))
    ll <- ll_sub(F[[k]], ch)
    LL[[nm]] <- ll
    LOO[[nm]] <- loo::loo(ll, r_eff = loo::relative_eff(exp(ll)))
    NP[nm] <- NPAR[k]
    gc(FALSE)
}
cat("   fit                        n_par   elpd_loo        se     p_loo   k<=0.5  0.5-0.7  0.7-1   k>1    max k\n")
for (nm in names(LOO)) {
    l <- LOO[[nm]]; kk <- loo::pareto_k_values(l)
    cat(sprintf("   %-26s %5d  %9.1f  %8.1f  %8.1f   %5d   %6d  %5d  %4d  %7.2f\n",
                nm, NP[nm],
                l$estimates["elpd_loo", "Estimate"], l$estimates["elpd_loo", "SE"],
                l$estimates["p_loo", "Estimate"],
                sum(kk <= 0.5), sum(kk > 0.5 & kk <= 0.7),
                sum(kk > 0.7 & kk <= 1), sum(kk > 1), max(kk)))
}

cat("\n   PAIRED DIFFERENCES against entry 75. Cells: elpd_diff is entry 75\n")
cat("   minus the row, over the 1130 paired pointwise contributions, so a\n")
cat("   POSITIVE value means entry 75 predicts better; se_diff is the\n")
cat("   standard error of that paired difference, and z is their ratio.\n")
cat("   Computed directly from the pointwise columns rather than through\n")
cat("   loo_compare(), so the sign and the pairing are explicit.\n\n")
cat("   comparison                                 elpd_diff   se_diff       z\n")
p75 <- LOO[[names(LOO)[1]]]$pointwise[, "elpd_loo"]
for (nm in names(LOO)[-1]) {
    d <- p75 - LOO[[nm]]$pointwise[, "elpd_loo"]
    se <- sqrt(length(d)) * sd(d)
    cat(sprintf("   75 (8 ch)  -  %-28s %9.1f  %8.1f  %6.1f\n", nm, sum(d), se, sum(d) / se))
}

## ------------------------------------------- 6. where the difference lives
cat("\n6. WHERE THE DIFFERENCE LIVES, which is the mechanism test. Entry 75\n")
cat("   fits 27 trial x cohort error scales spanning 0.247-0.820; entry 76\n")
cat("   forces one. If the 27 groups earn their elpd, the gain should be\n")
cat("   concentrated in the groups whose own scale is furthest from entry\n")
cat("   76's single pooled value, and should be small where the two agree.\n")
cat("   Cells, one row per trial x cohort group: n_obs in the group; entry\n")
cat("   75's posterior mean sd_iRBC for it; the ratio of that to entry 76's\n")
cat("   good-mode single sd_iRBC; the summed pointwise elpd difference\n")
cat("   (75 minus 76 good-mode, positive favours 75); and that difference\n")
cat("   per observation. Sorted by the ratio.\n\n")

## observation -> grp_sd, replicating obs_group_index(data, "grp_sd")
series_of_obs <- rep(seq_len(D75$n_ts), D75$n_obs)
gidx <- D75$grp_sd[series_of_obs]
stopifnot(length(gidx) == 1130L)
glab <- attr(D75, "levels")[[attr(D75, "grp_columns")[["grp_sd"]]]]
if (is.null(glab) || length(glab) != max(gidx)) glab <- paste0("grp", seq_len(max(gidx)))

sd75 <- apply(sub(F[["75"]], GOOD[["75"]], "sd_iRBC"), 3, mean)
sd76 <- mean(sub(F[["76 original"]], GOOD[["76 original"]], "sd_iRBC"))
nm76g <- names(LOO)[3]
dd <- p75 - LOO[[nm76g]]$pointwise[, "elpd_loo"]

tab <- data.frame(g = seq_len(max(gidx)),
                  lab = glab[seq_len(max(gidx))],
                  n = as.vector(table(factor(gidx, levels = seq_len(max(gidx))))),
                  sd75 = sd75,
                  ratio = sd75 / sd76,
                  d = vapply(seq_len(max(gidx)), \(g) sum(dd[gidx == g]), 1))
tab$per_obs <- tab$d / tab$n
tab <- tab[order(tab$ratio), ]
cat(sprintf("   entry 76's single good-mode sd_iRBC = %.3f; entry 75's 27 groups span %.3f-%.3f\n\n",
            sd76, min(sd75), max(sd75)))
cat("   group                               n_obs   sd_iRBC(75)   ratio to 76   elpd diff   per obs\n")
for (i in seq_len(nrow(tab)))
    cat(sprintf("   %-33s %6d   %11.3f   %11.2f   %9.1f  %8.3f\n",
                substr(tab$lab[i], 1, 33), tab$n[i], tab$sd75[i], tab$ratio[i],
                tab$d[i], tab$per_obs[i]))
cat(sprintf("\n   TOTAL                             %6d   %11.3f   %11s   %9.1f  %8.3f\n",
            sum(tab$n), mean(tab$sd75), "--", sum(tab$d), sum(tab$d) / sum(tab$n)))

ct <- suppressWarnings(cor(abs(log(tab$ratio)), tab$per_obs, method = "spearman"))
cp <- suppressWarnings(cor(abs(log(tab$ratio)), tab$per_obs, method = "pearson"))
cat(sprintf("\n   Spearman correlation of |log(ratio)| with elpd difference per\n"))
cat(sprintf("   observation over the %d groups: %+.3f (Pearson %+.3f).\n",
            nrow(tab), ct, cp))
cat("   A strongly POSITIVE value is the prediction: entry 75 gains most\n")
cat("   where its own error scale is furthest from the single pooled one.\n")
cat("   A value near zero says the 27 groups are not what buys the elpd.\n")

## -------------------------------------------------------- 7. robustness
cat("\n7. IS THE 61.4 ROBUST? Three checks, all on the paired pointwise\n")
cat("   differences of section 5 (entry 75 minus entry 76's good mode,\n")
cat("   positive favours 75). Cells: the summed difference over the\n")
cat("   observations retained by each check, its paired standard error,\n")
cat("   their ratio, and how many of the 1130 observations are kept.\n")
cat("   (a) drops the observations where entry 75's own Pareto k exceeds\n")
cat("   0.7, since PSIS tends to be OPTIMISTIC at high k and all of those\n")
cat("   points are on entry 75's side of the comparison; (b) drops the\n")
cat("   single largest-contributing error group, to show the result is not\n")
cat("   one cohort; (c) drops the whole Mefloquine trial, its three\n")
cat("   cohorts being the three widest fitted error scales.\n\n")
cat("   check                                        elpd_diff   se_diff       z    n_obs\n")
k75 <- loo::pareto_k_values(LOO[[names(LOO)[1]]])
mef <- grepl("^Mefloquine", glab[gidx])
big <- tab$g[which.max(tab$d)]
KEEP <- list("none (section 5 as printed)"   = rep(TRUE, length(dd)),
             "(a) drop entry 75's k > 0.7"   = k75 <= 0.7,
             "(b) drop the largest group"    = gidx != big,
             "(c) drop the Mefloquine trial" = !mef)
names(KEEP)[3] <- sprintf("(b) drop %s", substr(glab[big], 1, 24))
for (nm in names(KEEP)) {
    m <- KEEP[[nm]]; d <- dd[m]
    se <- sqrt(length(d)) * sd(d)
    cat(sprintf("   %-42s %9.1f  %8.1f  %6.1f   %6d\n", nm, sum(d), se, sum(d) / se, sum(m)))
}
cat(sprintf("\n   Entry 75 has the higher pointwise elpd at %d of the 1130\n",
            sum(dd > 0)))
cat(sprintf("   observations (%.1f%%); the paired differences have median %+.3f\n",
            100 * mean(dd > 0), median(dd)))
cat(sprintf("   and interquartile range %.3f, so the total is not one tail.\n",
            IQR(dd)))

cat("\n8. REFERENCE. Entry 75's full-fit numbers as reported in\n")
cat("   claude/findings.md, so a drift in this script shows up: elpd_loo\n")
cat("   -697.8, p_loo 186.8, max R-hat 1.026, min ESS 288 (ESS reported\n")
cat("   there is bulk over model parameters; section 3's control row should\n")
cat("   reproduce it), cycle_length 41.242 h [40.990, 41.523], R 17.51\n")
cat("   [16.01, 19.09], mean sd_iRBC 0.424 over 27 groups.\n")

cat("\nDONE\n")
