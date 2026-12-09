## WHY DID start_dist 5 FAIL THE GATE? 2026-12-09.
##
## Entries 83 and 84 (SLURM 35753) both failed badly: max R-hat 9.55 and
## 20.96, ~1000 divergences of 8000, and `lp__` spread across the 8 chains
## of 174.7 and 718.7 log units. Entry 78, the same data and the same model
## with the OLD start, passes at 1.015 with 0 divergences and an `lp__`
## spread of 1.1. So the failure belongs to the new start, and this script
## asks which kind of failure it is.
##
## TWO KINDS, WITH DIFFERENT REMEDIES.
##   (a) MULTIMODALITY the sampler cannot cross. Chains sit in separate
##       basins, each one internally fine. The project has seen this before
##       -- `_scripts/mode-barrier-profile.R` showed the two modes of the
##       old start family are ~818 log units apart even after
##       re-optimisation -- and the remedy is a better start, not a new
##       model.
##   (b) A GENUINELY UNIDENTIFIED hierarchy. The 27 group means in entry 84
##       span 1 h to 23 h at 95%, nearly the whole window, which is what a
##       flat likelihood in the location looks like. No initialisation
##       fixes that.
##
## They are distinguished by whether the best-mode chains agree WITH EACH
## OTHER and with entry 78. Everything here is DIAGNOSTIC: a distribution
## given a mode is not a posterior, and none of these numbers is reportable.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/diagnose-83-84.R > _data/diagnose-83-84-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(posterior)})
options(width = 165)
WIN <- 24; LPGAP <- 20
bmean <- function(a, b) WIN * a / (a + b)
bsd <- function(a, b) WIN * sqrt(a * b / ((a + b)^2 * (a + b + 1)))

cat("WHY start_dist 5 FAILED THE GATE\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/diagnose-83-84.R\n", sep = "")
cat(strrep("=", 150), "\n\n")

ENT <- list(list(e = "83", cfg = "pb_start1_sd13_nc768", what = "location POOLED"),
            list(e = "84", cfg = "pb_start27_sd13_nc768", what = "location per trial x cohort"))
F78 <- readRDS("_data/wock-fit-pb_t0series_sd13_nc768-pinned.rds")
A78 <- mean(extract(F78, "start_alpha", permuted = FALSE))
B78 <- mean(extract(F78, "start_beta", permuted = FALSE))
CL78 <- mean(extract(F78, "cycle_length", permuted = FALSE))

cat("1. CHAIN BY CHAIN. Cells: each chain's mean lp__ and its distance\n")
cat("   below the best chain's; the chain's own mean cycle_length in hours;\n")
cat("   the mean Beta shapes it sits at, for entry 84 averaged over the 27\n")
cat("   groups; the mean and sd of starting age in hours those imply; and\n")
cat("   its divergent transitions out of 1000. Entry 78 for reference sits\n")
cat(sprintf("   at cycle_length %.3f h, start_a %.4f, start_b %.4f.\n\n", CL78, A78, B78))
for (z in ENT) {
    f <- readRDS(sprintf("_data/wock-fit-%s-pinned.rds", z$cfg))
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cl <- apply(extract(f, "cycle_length", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    aa <- extract(f, "start_a", permuted = FALSE)
    bb <- extract(f, "start_b", permuted = FALSE)
    a <- apply(aa, 2, mean); b <- apply(bb, 2, mean)
    dv <- get_divergent_iterations(f)
    nit <- length(dv) / dim(aa)[2]
    dvc <- tapply(dv, rep(seq_len(dim(aa)[2]), each = nit), sum)
    cat(sprintf("   ENTRY %s (%s), 8 chains\n", z$e, z$what))
    cat("   chain      mean lp__   below best   cycle_length    start_a   start_b   mean age (h)   sd (h)   divergent\n")
    for (k in order(-lp))
        cat(sprintf("   %5d %14.1f %12.1f %14.3f %10.4f %9.4f %14.3f %8.3f %11d\n",
                    k, lp[k], lp[k] - max(lp), cl[k], a[k], b[k],
                    bmean(a[k], b[k]), bsd(a[k], b[k]), dvc[[k]]))
    good <- which(lp >= max(lp) - LPGAP)
    pars <- setdiff(f@model_pars, c("log_lik", "lp__"))
    pars <- pars[vapply(pars, \(q) prod(f@par_dims[[q]]) > 0, TRUE)]
    rg <- if (length(good) > 1) {
        ar <- extract(f, pars = pars, permuted = FALSE)[, good, , drop = FALSE]
        max(apply(ar, 3, posterior::rhat), na.rm = TRUE)
    } else NA_real_
    cg <- as.vector(extract(f, "cycle_length", permuted = FALSE)[, good, 1])
    cat(sprintf("\n   chains within %d lp units of the best: %d of 8\n", LPGAP, length(good)))
    cat(sprintf("   max R-hat on those chains alone:      %s\n",
                if (is.na(rg)) "n/a, one chain" else sprintf("%.3f%s", rg,
                    if (rg < 1.05) "  (would pass)" else "  (still fails)")))
    if (length(good) > 1)
        cat(sprintf("   their cycle_length:                   %.3f h [%.3f, %.3f]\n",
                    mean(cg), quantile(cg, .025), quantile(cg, .975)))
    cat("\n", strrep("-", 140), "\n\n", sep = "")
    rm(f); gc(FALSE)
}

cat("2. WHAT THE BEST CHAIN DOES WITH THE FREED BOUND. The whole point of\n")
cat("   start_dist 5 was to let start_a fall below 1. Cells: for entry 83's\n")
cat("   best chain, the posterior mean, 2.5%% and 97.5%% of start_a, and the\n")
cat("   fraction of its draws that actually sit below 1. If the chains that\n")
cat("   fit best never go below 1, the freed bound bought nothing and the\n")
cat("   extra failure modes came for free.\n\n")
f <- readRDS("_data/wock-fit-pb_start1_sd13_nc768-pinned.rds")
lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
aa <- extract(f, "start_a", permuted = FALSE)
cat("   chain    mean start_a      2.5%      97.5%    frac below 1\n")
for (k in order(-lp)) {
    v <- as.vector(aa[, k, 1])
    cat(sprintf("   %5d %15.4f %9.4f %10.4f %15.4f\n", k, mean(v),
                quantile(v, .025), quantile(v, .975), mean(v < 1)))
}
v <- as.vector(aa)
cat(sprintf("\n   pooled over all 8 chains: %.4f of draws have start_a < 1\n", mean(v < 1)))
rm(f); gc(FALSE)

cat("\n3. IS ENTRY 84's HIERARCHY IDENTIFIED AT ALL? Cells: the posterior of\n")
cat("   sigma_start_m against its own prior, half-normal(0, sd_bs_start_m)\n")
cat("   with sd_bs_start_m = 0.5 as supplied. A posterior that reproduces\n")
cat("   the prior is the signature of a parameter the data do not inform.\n")
cat("   Quantiles on the logit scale.\n\n")
f <- readRDS("_data/wock-fit-pb_start27_sd13_nc768-pinned.rds")
d84 <- readRDS("_data/wock-data-pb_start27_sd13_nc768-pinned.rds")
sg <- as.vector(extract(f, "sigma_start_m", permuted = FALSE))
set.seed(1); pr <- abs(rnorm(length(sg), 0, d84$sd_bs_start_m))
qs <- c(.05, .25, .5, .75, .95)
cat(sprintf("   sd_bs_start_m as supplied: %.3f\n\n", d84$sd_bs_start_m))
cat("   quantile        5%       25%       50%       75%       95%     mean\n")
cat(sprintf("   posterior %9.4f %9.4f %9.4f %9.4f %9.4f %8.4f\n",
            quantile(sg, qs)[1], quantile(sg, qs)[2], quantile(sg, qs)[3],
            quantile(sg, qs)[4], quantile(sg, qs)[5], mean(sg)))
cat(sprintf("   prior     %9.4f %9.4f %9.4f %9.4f %9.4f %8.4f\n",
            quantile(pr, qs)[1], quantile(pr, qs)[2], quantile(pr, qs)[3],
            quantile(pr, qs)[4], quantile(pr, qs)[5], mean(pr)))

cat("\n   AND THE SAME ON THE ONLY SCALE WORTH QUOTING. Cells: the sd in\n")
cat("   HOURS of the 27 group means, computed per draw, for the posterior\n")
cat("   and for draws from the prior pushed through the same map with the\n")
cat("   posterior's own mu_start_m. If the two agree, the 2.89 h figure is\n")
cat("   the prior speaking, not the data.\n\n")
mu <- as.vector(extract(f, "mu_start_m", permuted = FALSE))
mh <- extract(f, "start_mean_h", permuted = FALSE); nG <- dim(mh)[3]
sd_post <- apply(matrix(aperm(mh, c(3, 1, 2)), nrow = nG), 2, sd)
set.seed(2)
sd_prior <- vapply(seq_along(pr), function(i)
    sd(WIN * plogis(mu[i] + pr[i] * rnorm(nG))), 0)
cat("                      5%       25%       50%       75%       95%     mean\n")
cat(sprintf("   posterior %9.3f %9.3f %9.3f %9.3f %9.3f %8.3f\n",
            quantile(sd_post, qs)[1], quantile(sd_post, qs)[2], quantile(sd_post, qs)[3],
            quantile(sd_post, qs)[4], quantile(sd_post, qs)[5], mean(sd_post)))
cat(sprintf("   prior     %9.3f %9.3f %9.3f %9.3f %9.3f %8.3f\n",
            quantile(sd_prior, qs)[1], quantile(sd_prior, qs)[2], quantile(sd_prior, qs)[3],
            quantile(sd_prior, qs)[4], quantile(sd_prior, qs)[5], mean(sd_prior)))
cat("\nDONE\n")

## ---------------------------------------------------------------------------
## Sections 4 and 5 read the GOOD-MODE chains only -- those within 20 lp units
## of the best. The project has done this before (entry 75 against entry 76,
## 2026-12-04) and the justification is the same: the discarded chains sit
## 110 to 719 log units below with 980-1000 divergences out of 1000, which is
## not a competing mode so much as a chain that fell off the model. A
## selection at that separation is unambiguous. It is still a distribution
## GIVEN a mode and NOT a posterior, and nothing here is reportable until a
## reseed passes the gate on all 8 chains.
## ---------------------------------------------------------------------------
suppressPackageStartupMessages(library(loo))
goodchains <- function(f) {
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    which(lp >= max(lp) - LPGAP)
}
CFG <- c("78" = "pb_t0series_sd13_nc768", "83" = "pb_start1_sd13_nc768",
         "84" = "pb_start27_sd13_nc768")
DOF <- c("78" = 196, "83" = 196, "84" = 224)

cat("\n4. PREDICTION ON THE GOOD-MODE CHAINS. The elpd in\n")
cat("   `_data/read-83-84-2026-12-09.txt` pools every chain, so entries 83\n")
cat("   and 84 are scored partly on chains that had fallen off the model.\n")
cat("   Cells: chains retained of 8; elpd_loo recomputed from those chains\n")
cat("   alone with its standard error; p_loo against the dof; and the\n")
cat("   paired difference from entry 78 with the standard error of the\n")
cat("   difference. Positive favours the row.\n\n")
PW <- list()
cat("   entry   chains   elpd_loo        se      p_loo    dof   bad k (>0.7)\n")
for (e in names(CFG)) {
    f <- readRDS(sprintf("_data/wock-fit-%s-pinned.rds", CFG[[e]]))
    g <- goodchains(f)
    ll <- extract(f, "log_lik", permuted = FALSE)[, g, , drop = FALSE]
    m <- matrix(ll, nrow = prod(dim(ll)[1:2]), ncol = dim(ll)[3])
    cid <- rep(seq_along(g), each = dim(ll)[1])
    o <- loo::loo(m, r_eff = loo::relative_eff(exp(m), chain_id = cid))
    PW[[e]] <- o$pointwise[, "elpd_loo"]
    cat(sprintf("    %-3s %8d %10.1f %9.1f %10.1f %6d %14d\n", e, length(g),
                o$estimates["elpd_loo", 1], o$estimates["elpd_loo", 2],
                o$estimates["p_loo", 1], DOF[[e]],
                sum(o$diagnostics$pareto_k > 0.7)))
    rm(f, ll, m); gc(FALSE)
}
cat("\n")
for (p in list(c("83", "78"), c("84", "78"), c("84", "83"))) {
    d <- PW[[p[1]]] - PW[[p[2]]]
    v <- c(sum(d), sqrt(length(d)) * sd(d))
    cat(sprintf("   %s minus %s: %+9.2f elpd (se %.2f), %.1f se%s\n",
                p[1], p[2], v[1], v[2], abs(v[1]) / v[2],
                if (abs(v[1]) < 2 * v[2]) "   -- inside 2 se, not a difference" else ""))
}

cat("\n5. THE ESTIMAND ON THE GOOD-MODE CHAINS. Cells: as in section 3, but\n")
cat("   over the retained chains only. `sigma_start_m` on the logit scale,\n")
cat("   then the sd in HOURS of the 27 group means computed per draw,\n")
cat("   against the same quantity under the prior. The comparison that\n")
cat("   matters is posterior against prior in hours: if the data say\n")
cat("   nothing, the two coincide.\n\n")
f <- readRDS("_data/wock-fit-pb_start27_sd13_nc768-pinned.rds")
d84 <- readRDS("_data/wock-data-pb_start27_sd13_nc768-pinned.rds")
g <- goodchains(f)
sg <- as.vector(extract(f, "sigma_start_m", permuted = FALSE)[, g, 1])
mu <- as.vector(extract(f, "mu_start_m", permuted = FALSE)[, g, 1])
mh <- extract(f, "start_mean_h", permuted = FALSE)[, g, , drop = FALSE]
nG <- dim(mh)[3]
sd_post <- apply(matrix(aperm(mh, c(3, 1, 2)), nrow = nG), 2, sd)
set.seed(11); pr <- abs(rnorm(length(sg), 0, d84$sd_bs_start_m))
set.seed(12)
sd_prior <- vapply(seq_along(pr), function(i)
    sd(WIN * plogis(mu[i] + pr[i] * rnorm(nG))), 0)
qs <- c(.05, .25, .5, .75, .95)
row <- function(lab, v) cat(sprintf("   %-26s %8.3f %9.3f %9.3f %9.3f %9.3f %9.3f\n",
    lab, quantile(v, qs)[1], quantile(v, qs)[2], quantile(v, qs)[3],
    quantile(v, qs)[4], quantile(v, qs)[5], mean(v)))
cat(sprintf("   retained chains: %d of 8\n\n", length(g)))
cat("                                     5%       25%       50%       75%       95%      mean\n")
row("sigma_start_m, logit", sg)
row("  its prior, logit", pr)
row("sd of 27 means, HOURS", sd_post)
row("  its prior, HOURS", sd_prior)
cat(sprintf("\n   mean starting age overall: %.3f h\n", mean(WIN * plogis(mu))))
mg <- apply(mh, 3, mean)
cat(sprintf("   the 27 group means span %.3f to %.3f h\n", min(mg), max(mg)))
cat("\nDONE (sections 4-5)\n")

cat("\n6. IS THE SPREAD BETWEEN TRIALS OR BETWEEN COHORTS WITHIN A TRIAL?\n")
cat("   The 27 groups are trial x cohort, and the good-mode means look\n")
cat("   clustered by TRIAL: all three Mefloquine cohorts sit near 1-2 h and\n")
cat("   all four Piperaquine cohorts near 8-11 h. If the spread is almost\n")
cat("   all between trials, a 13-group `grp_start = \"trial\"` rung would\n")
cat("   capture it with 14 fewer parameters and fewer trajectories.\n")
cat("   Cells: a noise-corrected variance decomposition of the 27 group\n")
cat("   means in hours, the same correction used on log10_total0 in\n")
cat("   `_scripts/series-level-decomp.R` -- the observed between-group\n")
cat("   variance minus the mean within-group POSTERIOR variance, floored at\n")
cat("   zero, so that spread which is only estimation uncertainty does not\n")
cat("   count as structure. Good-mode chains only.\n\n")
f <- readRDS("_data/wock-fit-pb_start27_sd13_nc768-pinned.rds")
d84 <- readRDS("_data/wock-data-pb_start27_sd13_nc768-pinned.rds")
g <- goodchains(f)
mh <- extract(f, "start_mean_h", permuted = FALSE)[, g, , drop = FALSE]
m <- apply(mh, 3, mean); e <- apply(mh, 3, sd)
lv <- attr(d84, "levels")
nmv <- if (!is.null(lv) && !is.null(lv[["obs_error"]])) lv[["obs_error"]] else
       paste0("g", seq_along(m))
trial <- sub("[.][^.]*$", "", nmv)
V_obs <- var(m); V_samp <- mean(e^2); V_tot <- max(0, V_obs - V_samp)
tm <- tapply(m, trial, mean)
W_obs <- mean(tapply(seq_along(m), trial, function(i)
    if (length(i) > 1) var(m[i]) else 0))
W <- max(0, W_obs - V_samp); B <- max(0, V_tot - W)
cat(sprintf("   groups %d in %d trials; group means %.3f to %.3f h\n",
            length(m), length(unique(trial)), min(m), max(m)))
cat(sprintf("   observed between-group variance      %8.4f h^2  (sd %.3f h)\n", V_obs, sqrt(V_obs)))
cat(sprintf("   mean within-group posterior variance %8.4f h^2  (sd %.3f h)\n", V_samp, sqrt(V_samp)))
cat(sprintf("   noise-corrected total                %8.4f h^2  (sd %.3f h)\n", V_tot, sqrt(V_tot)))
cat(sprintf("   of which BETWEEN trials              %8.4f h^2  (%.1f%%)\n", B, 100 * B / V_tot))
cat(sprintf("   of which between cohorts WITHIN one  %8.4f h^2  (%.1f%%)\n", W, 100 * W / V_tot))
cat("\n   per trial: mean of its cohorts, and their spread\n")
cat("   trial                      cohorts    mean (h)   within-trial sd (h)\n")
for (t in names(sort(tm))) {
    i <- which(trial == t)
    cat(sprintf("   %-26s %6d %11.3f %20s\n", t, length(i), mean(m[i]),
                if (length(i) > 1) sprintf("%.3f", sd(m[i])) else "-"))
}
cat("\nDONE (section 6)\n")
