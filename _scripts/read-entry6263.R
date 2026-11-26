## Read wockner-fit.R entries 62 and 63 beside 54 and 61. 2026-11-26.
##   54  per-unit wrapped Beta over the whole cycle, centred hierarchy (passes)
##   61  shared Beta on [0, 13] h + per-unit DELAY, centred, chains started at
##       the maximum-likelihood point (passes, but conditional on that start)
##   62  61's model, NON-CENTRED hierarchy, 8 chains, adapt_delta 0.99,
##       ordinary random inits: how often do dispersed starts find the good mode?
##   63  the same shared window slid to a per-unit PHASE (start_dist 4),
##       otherwise 62's settings: does the delay do anything a phase cannot?
##
## GOOD MODE, defined before looking: a chain whose mean sigma_logit_cl is
## below 0.5 AND which has no trial within 0.5 h of the 35 or 50 h bound.
## Entry 61's chains sit at 0.15-0.18; entries 59-60's bad chains at 1.4-1.9.
##
##   Rscript --vanilla _scripts/read-entry6263.R > _data/read-entry6263-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 150)
D <- "_data/"
CFG <- c(`54` = "np_wide_total0_nc384_t", `61` = "np_start13delay12_mlinit_nc384_t",
         `62` = "np_start13delay12_ncp_ad99_nc384_t", `63` = "np_start13phase_ncp_ad99_nc384_t")
F <- lapply(CFG, \(c) readRDS(sprintf("%swock-fit-%s.rds", D, c)))
lv <- attr(readRDS(sprintf("%swock-data-%s.rds", D, CFG[["63"]])), "levels")
good <- function(f) {
    sg <- apply(extract(f, "sigma_logit_cl", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cm <- apply(extract(f, "cycle_length", permuted = FALSE), c(2, 3), mean)
    sg < 0.5 & apply(cm, 1, \(v) !any(v < 35.5 | v > 49.5))
}

cat("1. GATE and MODE COUNT. max R-hat over all monitored quantities (pass < 1.05);\n",
    "   chains in the good mode as defined in the header, of the chains run.\n\n", sep = "")
for (e in names(F)) {
    f <- F[[e]]; s <- summary(f)$summary; rh <- s[, "Rhat"]; rh <- rh[is.finite(rh)]
    sp <- get_sampler_params(f, inc_warmup = FALSE); g <- good(f)
    cat(sprintf("   %s: max R-hat %7.3f %s | ESS min %4.0f | div %4d of %d | good mode %d of %d chains | longest chain %5.2f h\n",
                e, max(rh), if (max(rh) < 1.05) "PASS" else "FAIL",
                min(s[, "n_eff"], na.rm = TRUE), sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
                sum(vapply(sp, nrow, 1L)), sum(g), length(g),
                max(rowSums(get_elapsed_time(f))) / 3600))
}

cat("\n2. PER CHAIN for entries 62 and 63. sum_log_lik = the pointwise\n",
    "   log-likelihood summed over 1130 observations (priors excluded), chain mean.\n",
    "   sigma = chain mean of sigma_logit_cl. cl13 = chain mean of the mean\n",
    "   cycle_length over 13 trials. Reference: entry 54 means -807, entry 61 -810.\n\n", sep = "")
for (e in c("62", "63")) {
    f <- F[[e]]
    ll <- apply(extract(f, "log_lik", permuted = FALSE), c(1, 2), sum)
    sg <- apply(extract(f, "sigma_logit_cl", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cm <- apply(extract(f, "cycle_length", permuted = FALSE), c(2, 3), mean)
    g <- good(f)
    for (k in seq_along(sg)) {
        b <- which(cm[k, ] < 35.5 | cm[k, ] > 49.5)
        cat(sprintf("   %s chain %d: mean %8.1f | sigma %5.2f | cl13 %5.2f | %s | at_bound %d\n",
                    e, k, mean(ll[, k]), sg[k], mean(cm[k, ]),
                    if (g[k]) "GOOD " else "stuck", length(b)))
    }
}

cat("\n3. PREDICTIVE COMPARISON, PSIS-LOO over the same 1130 observations, paired.\n",
    "   Only entries that pass the gate are a fair comparison; others are shown\n",
    "   for the record and marked.\n\n", sep = "")
pass <- vapply(F, \(f) { rh <- summary(f)$summary[, "Rhat"]; max(rh[is.finite(rh)]) < 1.05 }, TRUE)
L <- lapply(names(F), \(e) readRDS(sprintf("%swock-fit-LOO-%s.rds", D, CFG[[e]]))$observation)
names(L) <- names(F)
for (e in names(F)) cat(sprintf("   %s: elpd_loo %8.1f (se %4.1f), p_loo %5.1f, Pareto k > 0.7: %3d%s\n",
    e, L[[e]]$estimates["elpd_loo", 1], L[[e]]$estimates["elpd_loo", 2],
    L[[e]]$estimates["p_loo", 1], sum(L[[e]]$diagnostics$pareto_k > 0.7),
    if (pass[e]) "" else "   (fails the gate)"))
cat("\n   paired loo_compare (elpd_diff and its se over the 1130 pointwise differences):\n")
print(loo_compare(L))

cat("\n4. CYCLE LENGTH for entries that pass the gate. Posterior mean per trial (h).\n\n")
ct <- data.frame(trial = lv$trial)
for (e in names(F)[pass]) ct[[paste0("e", e)]] <- round(colMeans(as.matrix(F[[e]], pars = "cycle_length")), 2)
print(ct, row.names = FALSE)
for (e in names(F)[pass]) { m <- rowMeans(as.matrix(F[[e]], pars = "cycle_length"))
    cat(sprintf("   %s mean13 %.2f h (sd %.2f)\n", e, mean(m), sd(m))) }
if (!all(pass)) cat("   not reported (fails the gate):", paste(names(F)[!pass], collapse = ", "), "\n")

cat("\n5. DELAY AGAINST PHASE, per grp_init unit. Entry 61's delay (hours) is how\n",
    "   long the trajectory is shifted LATER. Entry 63's phase is a fraction of a\n",
    "   cycle added to the starting AGES, which advances the oscillation, so the\n",
    "   comparable lag is (cycle_length - phase_h) modulo cycle_length. Posterior\n",
    "   means; phase_h uses each draw's own cycle_length for that unit's trial.\n\n", sep = "")
u2t <- vapply(seq_along(lv$inoc), \(g) { d63 <- readRDS(sprintf("%swock-data-%s.rds", D, CFG[["63"]]))
    os <- rep(seq_len(d63$n_ts), d63$n_obs); unique(d63$grp_cl[os][d63$grp_init[os] == g]) }, 1L)
ph <- extract(F[["63"]], "start_phase", permuted = FALSE)
cl63 <- extract(F[["63"]], "cycle_length", permuted = FALSE)
ph_h <- array(0, dim(ph)); for (g in seq_len(dim(ph)[3])) ph_h[, , g] <- ph[, , g] * cl63[, , u2t[g]]
lag <- array(0, dim(ph)); for (g in seq_len(dim(ph)[3])) lag[, , g] <- (cl63[, , u2t[g]] - ph_h[, , g]) %% cl63[, , u2t[g]]
dl61 <- colMeans(as.matrix(F[["61"]], pars = "delay"))
tab <- data.frame(unit = lv$inoc, e61_delay_h = round(dl61, 2),
                  e63_phase_h = round(apply(ph_h, 3, mean), 2),
                  e63_lag_h = round(apply(lag, 3, mean), 2))
print(tab, row.names = FALSE)
cat(sprintf("\n   Spearman, entry 63's implied lag against entry 61's delay over 14 units: %.2f\n",
            cor(tab$e63_lag_h, tab$e61_delay_h, method = "spearman")))
cat(sprintf("   entry 63's phase spans %.2f to %.2f h of a ~%.1f h cycle; %d of 14 units sit beyond the 13 h ring window\n",
            min(tab$e63_phase_h), max(tab$e63_phase_h), mean(colMeans(as.matrix(F[["63"]], pars = "cycle_length"))),
            sum(tab$e63_phase_h > 13)))
