## Entries 78 and 79, read. SLURM 35616, finished 2026-12-04; entry 77 of
## the same array is still running.
##
## THE TWO QUESTIONS, fixed before looking (TODO.md, 2026-12-04).
##
## 78 `pb_t0series_sd13_nc768` -- entry 75 with `grp_sd = trial` (13 error
##    groups) and NOTHING else; its data list differs from entry 75's in
##    `n_grp_sd` and `grp_sd` alone, asserted by
##    `_scripts/preflight-77-79.R`. On entry 76's good-mode chains, ONE
##    shared scale costs 61.4 elpd (se 18.0) against entry 75's 27 and moves
##    `cycle_length` by 0.698 h. That says 1 is too few; it does not say 27
##    is right. **Does 13 recover most of the 61.4 and most of the 0.70 h?**
##    If it does, the trial x cohort split is not carrying much and 27 is
##    more resolution than the data need.
##
## 79 `pcl_startw24_t0series_nc384` -- entry 71 with entry 75's
##    hierarchical per-series inoculum and nothing else. Entry 75 beat entry
##    63 by +154.7 elpd (se 26.7) while differing from it in FIVE ways at
##    once. **This changes one thing against entry 71 and attributes the
##    gain.** Its data list differs from entry 75's only in `n_c`, so the
##    79 - 75 difference is the remaining two changes together (`n_c` 768
##    against 384, and pooled `R` against a per-trial hierarchy).
##
## THE GATE is max R-hat < 1.05 over ALL monitored quantities, which is the
## convention every earlier entry was judged on and which includes the 1130
## `log_lik` entries and `lp__`. Section 2 also reports it over the model's
## own parameters, because the two differ by a lot here -- entry 76 is
## 15.474 by the gate and 1.335 over its parameters -- and a number quoted
## from one must not be set beside a number from the other.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-78-79.R > _data/read-78-79-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(rstan); library(loo); library(posterior)
})
options(width = 175)
D <- "_data/"

FITS <- data.frame(
    entry = c(78, 79, 75, 71, 72, 70, 69, 63, 54),
    cfg = c("pb_t0series_sd13_nc768-pinned",
            "pcl_startw24_t0series_nc384-pinned",
            "pb_t0series_sd27_nc768-pinned",
            "pcl_startw24_ad99_nc384_t-pinned",
            "pcl_startw27_ad99_nc384_t-pinned",
            "pcl_startw18_ad99_nc384_t-pinned",
            "pcl_startw13_ad99_nc384_t-pinned",
            "np_start13phase_ncp_ad99_nc384_t",
            "np_wide_total0_nc384_t"),
    lab = c("78 pooled R+cl, per-series t0, 13 sd, n_c 768",
            "79 pooled cl, per-series t0, 27 sd, n_c 384",
            "75 pooled R+cl, per-series t0, 27 sd, n_c 768",
            "71 pooled cl, unit t0, 27 sd, n_c 384",
            "72 pooled cl, unit t0, 27 h window, n_c 384",
            "70 pooled cl, unit t0, 18 h window, n_c 384",
            "69 pooled cl, unit t0, 13 h window, n_c 384",
            "63 per-unit phase, unit t0, 13 h window",
            "54 per-unit wrapped Beta, unit t0"),
    ## dof from _scripts/par-count.R, output _data/par-count-2026-12-05.txt
    npar = c(196, 224, 210, 59, 59, 59, 59, 87, 99),
    stringsAsFactors = FALSE)
fp <- function(c) sprintf("%swock-fit-%s.rds", D, c)
lp_ <- function(c) sprintf("%swock-fit-LOO-%s.rds", D, c)
NEW <- c("78", "79")
KEEP <- c("78", "79", "75", "71")

cat("ENTRIES 78 AND 79, READ\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by _scripts/read-78-79.R\n", sep = "")
cat(strrep("=", 120), "\n\n")

F <- list()
for (i in seq_len(nrow(FITS))) {
    e <- as.character(FITS$entry[i])
    if (!file.exists(fp(FITS$cfg[i]))) { cat("MISSING:", FITS$lab[i], "\n"); next }
    if (e %in% KEEP) F[[e]] <- readRDS(fp(FITS$cfg[i]))
}
stopifnot(all(NEW %in% names(F)))

## ---- 0. the data lists are the ones that were pre-flighted -------------
cat("0. THE DATA. All fits below are over the SAME 1130 observations, which\n")
cat("   is what makes the paired elpd differences meaningful. Asserted here\n")
cat("   rather than assumed.\n\n")
dl <- function(c) readRDS(sprintf("%swock-data-%s.rds", D, c))
d78 <- dl("pb_t0series_sd13_nc768-pinned"); d79 <- dl("pcl_startw24_t0series_nc384-pinned")
d75 <- dl("pb_t0series_sd27_nc768-pinned"); d71 <- dl("pcl_startw24_ad99_nc384_t-pinned")
stopifnot(identical(d78$y, d75$y), identical(d79$y, d75$y), identical(d71$y, d75$y),
          d75$n_total_obs == 1130L)
cat(sprintf("   y identical across 71, 75, 78, 79: TRUE; 1130 observations, 177 series\n"))
cat(sprintf("   78 vs 75 data differs in: n_grp_sd %d -> %d, grp_sd; nothing else (preflight)\n",
            d75$n_grp_sd, d78$n_grp_sd))
cat(sprintf("   79 vs 75 data differs in: n_c %d -> %d; nothing else (preflight)\n",
            d75$n_c, d79$n_c))
cat(sprintf("   79 vs 71 data differs in: n_grp_t0 %d -> %d, grp_t0, the anchor\n\n",
            d71$n_grp_t0, d79$n_grp_t0))

## ---- 1. the gate --------------------------------------------------------
cat("1. THE GATE. Cells: max R-hat over ALL monitored quantities, which is\n")
cat("   the project's gate (< 1.05) and includes the 1130 log_lik entries\n")
cat("   and lp__; the smallest n_eff over the same; divergent transitions\n")
cat("   out of 8000 post-warmup; percent of iterations at max_treedepth 12;\n")
cat("   and the longest chain's warmup plus sampling in hours.\n\n")
cat("   entry   max R-hat        n_eff min   divergent   at max   wall (h)\n")
for (e in c(NEW, "75", "71")) {
    f <- F[[e]]; s <- summary(f)$summary
    ok <- is.finite(s[, "Rhat"])
    sp <- get_sampler_params(f, inc_warmup = FALSE)
    td <- unlist(lapply(sp, \(x) x[, "treedepth__"]))
    et <- get_elapsed_time(f); k <- which.max(rowSums(et))
    rh <- max(s[ok, "Rhat"])
    cat(sprintf("    %-3s   %9.3f %-6s %9.0f   %9d   %5.1f%%   %8.2f\n",
                e, rh, if (rh < 1.05) "PASS" else "FAIL", min(s[ok, "n_eff"]),
                sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
                100 * mean(td >= 12), sum(et[k, ]) / 3600))
}

cat("\n   Per-chain mean lp__, to tell one stuck chain from a general mixing\n")
cat("   failure before diagnosing anything. 8 chains, 1000 draws each.\n\n")
for (e in c(NEW, "75")) {
    lp <- apply(extract(F[[e]], "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cat(sprintf("    %-3s  %s   spread %.1f\n", e,
                paste(sprintf("%9.1f", lp), collapse = ""), diff(range(lp))))
}

## ---- 2. mixing on the model's own parameters ---------------------------
cat("\n2. MIXING ON THE MODEL'S OWN PARAMETERS, log_lik and lp__ excluded.\n")
cat("   Reported because the two conventions differ by a lot in this family\n")
cat("   (entry 76 is 15.474 by the gate and 1.335 here) and the numbers must\n")
cat("   not be mixed. Cells: max R-hat, minimum bulk and tail effective\n")
cat("   sample size, and the parameter holding the worst R-hat.\n\n")
cat("   entry   max R-hat   ESS bulk   ESS tail   worst parameter\n")
for (e in c(NEW, "75", "71")) {
    f <- F[[e]]
    pars <- setdiff(f@model_pars, c("log_lik", "lp__"))
    pars <- pars[vapply(pars, \(p) prod(f@par_dims[[p]]) > 0, TRUE)]
    a <- extract(f, pars = pars, permuted = FALSE)
    rh <- apply(a, 3, posterior::rhat)
    cat(sprintf("    %-3s   %9.3f   %8.0f   %8.0f   %s\n", e,
                max(rh, na.rm = TRUE),
                min(apply(a, 3, posterior::ess_bulk), na.rm = TRUE),
                min(apply(a, 3, posterior::ess_tail), na.rm = TRUE),
                names(which.max(rh))[1]))
    rm(a); gc(FALSE)
}

## ---- 3. the estimates ---------------------------------------------------
cat("\n3. THE ESTIMATES. Cells: posterior mean, Monte Carlo standard error of\n")
cat("   that mean, and 2.5-97.5%% quantiles over 8000 draws. cycle_length in\n")
cat("   hours; R is the per-cycle multiplication factor (a single pooled\n")
cat("   value in 75 and 78, a mean over 13 trials in 79 and 71, which have a\n")
cat("   per-trial hierarchy). Entry 76's row is its GOOD-MODE value from\n")
cat("   _scripts/read-7576-goodmode-elpd.R and is NOT a posterior.\n\n")
cat("   entry   sd groups   cycle_length                       mcse        R\n")
getq <- function(f, p) {
    a <- extract(f, pars = p, permuted = FALSE)
    v <- as.vector(a)
    c(mean = mean(v), mcse = posterior::mcse_mean(apply(a, c(1, 2), mean)),
      lo = unname(quantile(v, 0.025)), hi = unname(quantile(v, 0.975)))
}
NSD <- c("78" = 13, "79" = 27, "75" = 27, "71" = 27)
for (e in c(NEW, "75", "71")) {
    cl <- getq(F[[e]], "cycle_length"); rr <- getq(F[[e]], "R")
    cat(sprintf("    %-3s     %4d      %7.3f [%7.3f, %7.3f]    %7.4f   %6.2f [%5.2f, %5.2f]\n",
                e, NSD[[e]], cl[["mean"]], cl[["lo"]], cl[["hi"]], cl[["mcse"]],
                rr[["mean"]], rr[["lo"]], rr[["hi"]]))
}
cat("    76       1      41.940 [ 41.627,  42.288]     0.0028   17.56 [15.77, 19.49]  (good mode, NOT a posterior)\n")

## ---- 4. prediction ------------------------------------------------------
cat("\n4. PREDICTION. Leave-one-observation-out PSIS-LOO over the same 1130\n")
cat("   observations, from the saved LOO objects (the `observation`\n")
cat("   element, not the list). elpd_diff is relative to the best row and\n")
cat("   more negative is worse; a gap inside about two se_diff is not a\n")
cat("   separation. n_par is degrees of freedom in the Stan parameters\n")
cat("   block (_scripts/par-count.R, _data/par-count-2026-12-05.txt);\n")
cat("   p_loo is the effective number of parameters, to be read against it.\n\n")
L <- list(); NP <- c()
rh_gate <- function(f) { s <- summary(f)$summary; max(s[is.finite(s[, "Rhat"]), "Rhat"]) }
for (i in seq_len(nrow(FITS))) {
    e <- as.character(FITS$entry[i])
    if (!file.exists(fp(FITS$cfg[i])) || !file.exists(lp_(FITS$cfg[i]))) next
    f <- if (!is.null(F[[e]])) F[[e]] else readRDS(fp(FITS$cfg[i]))
    if (rh_gate(f) >= 1.05) { cat("   (entry", e, "fails the gate, excluded)\n"); next }
    nm <- FITS$lab[i]; L[[nm]] <- readRDS(lp_(FITS$cfg[i]))$observation
    NP[nm] <- FITS$npar[i]
    if (!(e %in% KEEP)) { f <- NULL; gc(FALSE) }
}
cmp <- as.data.frame(loo_compare(L))
nm <- if ("model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
stopifnot(length(nm) == nrow(cmp), all(nm %in% names(L)))
cat("\n   fit                                             n_par   elpd_diff   se_diff      elpd_loo        se     p_loo\n")
for (j in seq_along(nm))
    cat(sprintf("   %-46s  %4d  %10.1f %9.1f  %12.1f  %8.1f  %8.1f\n", nm[j], NP[nm[j]],
                cmp$elpd_diff[j], cmp$se_diff[j],
                L[[nm[j]]]$estimates["elpd_loo", "Estimate"],
                L[[nm[j]]]$estimates["elpd_loo", "SE"],
                L[[nm[j]]]$estimates["p_loo", "Estimate"]))

pw <- function(e) {
    i <- which(FITS$entry == as.numeric(e)); L[[FITS$lab[i]]]$pointwise[, "elpd_loo"]
}
pdiff <- function(a, b) {
    d <- pw(a) - pw(b); se <- sqrt(length(d)) * sd(d)
    c(diff = sum(d), se = se, z = sum(d) / se)
}
cat("\n   THE TWO DESIGNED CONTRASTS, paired over the 1130 pointwise\n")
cat("   contributions. POSITIVE means the first entry predicts better.\n\n")
cat("   contrast                                                        elpd_diff   se_diff       z\n")
CON <- list(
    c("79", "71", "79 - 71   THE ATTRIBUTION: per-series inoculum, one change"),
    c("75", "79", "75 - 79   what n_c 768 plus a pooled R add on top"),
    c("75", "78", "75 - 78   27 error groups against 13"),
    c("78", "71", "78 - 71   both changes at 13 error groups"),
    c("75", "71", "75 - 71   all three changes together"))
for (cc in CON) {
    r <- pdiff(cc[1], cc[2])
    cat(sprintf("   %-62s %9.1f  %8.1f  %6.1f\n", cc[3], r[["diff"]], r[["se"]], r[["z"]]))
}

## ---- 5. the sd_iRBC ladder ---------------------------------------------
cat("\n5. THE sd_iRBC LADDER, which is entry 78's question. Rungs: 1 group\n")
cat("   (entry 76, FAILED the gate, good-mode values only), 13 trial groups\n")
cat("   (entry 78), 27 trial x cohort groups (entry 75). Everything else is\n")
cat("   identical across the three. Cells: dof; elpd_loo; the paired elpd\n")
cat("   difference from entry 75 with its standard error; cycle_length; and\n")
cat("   the mean, range and between-group sd of the fitted error scales on\n")
cat("   log10(iRBC + 1).\n\n")
sdstat <- function(f) {
    a <- extract(f, "sd_iRBC", permuted = FALSE); pm <- apply(a, 3, mean)
    c(n = length(pm), mean = mean(pm), lo = min(pm), hi = max(pm),
      sd = if (length(pm) > 1) sd(pm) else 0)
}
cat("   rung                       dof    elpd_loo   vs 75 (se)        cycle_length   sd_iRBC mean   range          between sd\n")
s75 <- sdstat(F[["75"]]); s78 <- sdstat(F[["78"]])
e75 <- L[[FITS$lab[FITS$entry == 75]]]$estimates["elpd_loo", "Estimate"]
e78 <- L[[FITS$lab[FITS$entry == 78]]]$estimates["elpd_loo", "Estimate"]
d78 <- pdiff("78", "75")
cat(sprintf("    1 group  (76, FAILED)     184     -759.2   -61.4 (18.0)        41.940       0.439      --              --\n"))
cat(sprintf("   13 groups (78)             196   %8.1f   %+5.1f (%4.1f)        %6.3f       %5.3f      %5.3f-%5.3f    %6.3f\n",
            e78, d78[["diff"]], d78[["se"]], getq(F[["78"]], "cycle_length")[["mean"]],
            s78[["mean"]], s78[["lo"]], s78[["hi"]], s78[["sd"]]))
cat(sprintf("   27 groups (75)             210   %8.1f     0.0  (0.0)        %6.3f       %5.3f      %5.3f-%5.3f    %6.3f\n",
            e75, getq(F[["75"]], "cycle_length")[["mean"]],
            s75[["mean"]], s75[["lo"]], s75[["hi"]], s75[["sd"]]))
cat("\n   (the 1-group row is entry 76's GOOD-MODE value from\n")
cat("    _scripts/read-7576-goodmode-elpd.R, not a posterior; it is here for\n")
cat("    the shape of the ladder and must not be quoted as entry 76's elpd.)\n")
cl75 <- getq(F[["75"]], "cycle_length")[["mean"]]; cl78 <- getq(F[["78"]], "cycle_length")[["mean"]]
cat(sprintf("\n   RECOVERY FRACTIONS, the question this rung was run to answer.\n"))
cat(sprintf("   Of the 61.4 elpd that 27 groups buy over 1, going from 1 to 13\n"))
cat(sprintf("   recovers %.1f (%.0f%%) and 13 to 27 the remaining %.1f (%.0f%%).\n",
            e78 - (-759.2), 100 * (e78 + 759.2) / 61.4,
            e75 - e78, 100 * (e75 - e78) / 61.4))
cat(sprintf("   Of the 0.698 h that 27 groups move cycle_length from 1 group's\n"))
cat(sprintf("   41.940 h, 13 groups give %.3f h (%.0f%%), leaving %.3f h (%.0f%%).\n",
            41.940 - cl78, 100 * (41.940 - cl78) / 0.698,
            cl78 - cl75, 100 * (cl78 - cl75) / 0.698))

## ---- 6. does cohort structure exist inside a trial? ---------------------
cat("\n6. IS THERE REAL COHORT STRUCTURE INSIDE A TRIAL? Entry 75's 27 scales\n")
cat("   nest inside entry 78's 13 (every cohort belongs to one trial). If\n")
cat("   the cohort split were noise, entry 75's scales would scatter around\n")
cat("   their trial's value by no more than their own posterior uncertainty.\n")
cat("   Cells, per trial: entry 78's single fitted scale; the number of\n")
cat("   cohorts entry 75 splits it into and the range of their scales; the\n")
cat("   sd of those cohort scales; and the mean posterior sd of one cohort\n")
cat("   scale. A spread well above the posterior sd is real structure.\n\n")
a75 <- extract(F[["75"]], "sd_iRBC", permuted = FALSE)
pm75 <- apply(a75, 3, mean); ps75 <- apply(a75, 3, sd)
pm78 <- apply(extract(F[["78"]], "sd_iRBC", permuted = FALSE), 3, mean)
lv <- attr(d75, "levels"); gcn <- attr(d75, "grp_columns")
coh <- lv[[gcn[["grp_sd"]]]]
tri <- lv[[attr(d75, "grp_columns")[["grp_cl"]]]]
## map each of the 27 cohort groups to its trial by the series that carry it
coh_tr <- tapply(as.integer(d75$grp_cl), as.integer(d75$grp_sd), \(x) unique(x))
stopifnot(all(vapply(coh_tr, length, 1L) == 1L))
coh_tr <- unlist(coh_tr)
cat("   trial                      78's scale   cohorts   75's range       sd    mean post sd   ratio\n")
for (j in sort(unique(coh_tr))) {
    k <- which(coh_tr == j)
    s <- pm75[k]
    cat(sprintf("   %-24s %10.3f   %5d   %5.3f-%5.3f   %6.3f   %10.3f   %5.2f\n",
                substr(tri[j], 1, 24), pm78[j], length(k), min(s), max(s),
                if (length(s) > 1) sd(s) else 0, mean(ps75[k]),
                if (length(s) > 1 && mean(ps75[k]) > 0) sd(s) / mean(ps75[k]) else NA))
}
wi <- unlist(lapply(sort(unique(coh_tr)), \(j) { k <- which(coh_tr == j)
    if (length(k) > 1) pm75[k] - mean(pm75[k]) else NULL }))
cat(sprintf("\n   Pooled within-trial sd of the 27 cohort scales: %.3f, against a\n", sd(wi)))
cat(sprintf("   mean posterior sd of one scale of %.3f -- a ratio of %.2f.\n",
            mean(ps75), sd(wi) / mean(ps75)))

## ---- 7. Pareto k --------------------------------------------------------
cat("\n7. PARETO k. With 177 per-series intercepts over 4-8 observations each,\n")
cat("   leaving one out is a large perturbation and PSIS can fail, which\n")
cat("   would make section 4 unreportable. Cells: counts of the 1130\n")
cat("   pointwise k by band, and the largest.\n\n")
cat("   entry   k<=0.5   0.5-0.7   0.7-1   k>1    max k\n")
for (i in seq_len(nrow(FITS))) {
    e <- as.character(FITS$entry[i]); nmi <- FITS$lab[i]
    if (is.null(L[[nmi]])) next
    kk <- loo::pareto_k_values(L[[nmi]])
    cat(sprintf("    %-3s    %5d    %6d  %5d  %4d  %7.2f\n", e,
                sum(kk <= 0.5), sum(kk > 0.5 & kk <= 0.7),
                sum(kk > 0.7 & kk <= 1), sum(kk > 1), max(kk)))
}

## ---- 8. entry 79's failure, and a diagnostic attribution ---------------
cat("\n8. WHY ENTRY 79 FAILED, and what its good mode says. ONE chain in\n")
cat("   eight is off; the other seven agree tightly. Cells, per chain: mean\n")
cat("   lp__; cycle_length in hours; delta_total0, the grand mean of the 177\n")
cat("   log10 inoculum sizes; and start_alpha, start_beta, the shared Beta\n")
cat("   shapes on [0, 24 h].\n\n")
f79 <- F[["79"]]
g79 <- function(p) extract(f79, pars = p, permuted = FALSE)
lp79 <- apply(g79("lp__")[, , 1, drop = FALSE], 2, mean)
cat("   chain       lp__   cycle_length   delta_total0   start_alpha   start_beta\n")
for (k in seq_along(lp79)) {
    v <- function(p) mean(g79(p)[, k, 1])
    cat(sprintf("    %2d    %9.1f   %12.3f   %12.3f   %11.3f   %10.3f%s\n",
                k, lp79[k], v("cycle_length"), v("delta_total0"),
                v("start_alpha"), v("start_beta"),
                if (lp79[k] < max(lp79) - 20) "   <- OFF MODE" else ""))
}
good79 <- which(lp79 >= max(lp79) - 20)
cat(sprintf("\n   The off-mode chain is not a slow-mixing chain in the same region:\n"))
cat(sprintf("   it has the Beta shapes nearly REVERSED (alpha 13.06, beta 1.06\n"))
cat(sprintf("   against the good mode's 1.13, 4.98), which puts the inoculum at\n"))
cat(sprintf("   the LATE end of the 24 h window instead of the early end, and it\n"))
cat(sprintf("   pays 141 log units for it. That is one stuck chain in a clearly\n"))
cat(sprintf("   inferior mode, which the project's own rule says wants a seed or\n"))
cat(sprintf("   more warmup, not a reparameterisation (claude/gotchas.md).\n"))

cat("\n   DIAGNOSTIC ONLY, NOT REPORTABLE -- entry 79 restricted to its 7\n")
cat("   good-mode chains, for what it indicates about the attribution while\n")
cat("   a reseed is pending. Conditioning on the chains that agree is not a\n")
cat("   posterior, and a LOO computed from them is a NARROWER predictive\n")
cat("   that flatters entry 79. Entry 79 FAILS the gate at 17.662 and no\n")
cat("   number here is a result.\n\n")
ll79 <- extract(f79, "log_lik", permuted = FALSE)[, good79, , drop = FALSE]
loo79g <- loo::loo(ll79, r_eff = loo::relative_eff(exp(ll79)))
pars79 <- setdiff(f79@model_pars, c("log_lik", "lp__"))
pars79 <- pars79[vapply(pars79, \(p) prod(f79@par_dims[[p]]) > 0, TRUE)]
a79 <- extract(f79, pars = pars79, permuted = FALSE)[, good79, , drop = FALSE]
cl79 <- as.vector(g79("cycle_length")[, good79, 1])
## ALL 13 elements, not [, , 1]. `R` is a per-trial VECTOR in pooled_cl, so
## indexing element 1 reports ONE TRIAL and not the mean over the hierarchy.
## That slip put 13.27 in the first version of this section and in
## claude/findings.md on 2026-12-05; the mean over 13 trials is 17.46, which
## is NOT meaningfully different from entry 78's pooled 17.29. cycle_length
## is a broadcast scalar in both programs, so [, , 1] is correct for it.
rr79 <- as.vector(g79("R")[, good79, , drop = FALSE])
stopifnot(dim(g79("R"))[3] == 13L)
cat(sprintf("   good-mode chains: %s (%d of 8)\n", paste(good79, collapse = ","), length(good79)))
cat(sprintf("   max R-hat over model parameters on those chains: %.3f at %s\n",
            max(apply(a79, 3, posterior::rhat), na.rm = TRUE),
            names(which.max(apply(a79, 3, posterior::rhat)))[1]))
cat(sprintf("   cycle_length %.3f [%.3f, %.3f];  R %.2f [%.2f, %.2f]\n",
            mean(cl79), quantile(cl79, .025), quantile(cl79, .975),
            mean(rr79), quantile(rr79, .025), quantile(rr79, .975)))
cat(sprintf("   elpd_loo %.1f (se %.1f), p_loo %.1f, dof 224\n",
            loo79g$estimates["elpd_loo", "Estimate"],
            loo79g$estimates["elpd_loo", "SE"],
            loo79g$estimates["p_loo", "Estimate"]))
p79 <- loo79g$pointwise[, "elpd_loo"]
cat("\n   contrast                                                        elpd_diff   se_diff       z\n")
for (cc in list(c("71", "79 good - 71    THE ATTRIBUTION, indicative only"),
                c("75", "75 - 79 good    n_c 768 plus a pooled R, indicative"),
                c("78", "78 - 79 good    the same plus 13 error groups"))) {
    d <- if (cc[1] == "71") p79 - pw("71") else pw(cc[1]) - p79
    se <- sqrt(length(d)) * sd(d)
    cat(sprintf("   %-62s %9.1f  %8.1f  %6.1f\n", cc[2], sum(d), se, sum(d) / se))
}

cat("\nDONE\n")
