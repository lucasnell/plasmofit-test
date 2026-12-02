## Read the PRE-REGISTERED single reseed of entry 67 (SLURM 35534, seed
## 20261202, suffix `-pinned-s20261202`) beside the original entry 67
## (SLURM 35508). 2026-12-02.
##
## Entry 67 is archer_fit.stan with a shared Beta start on a 27 h window
## (`start_dist` 1, `start_shape_cap` 18), per-trial cycle_length through the
## non-centred logit hierarchy, n_c 384, b_shape 400, adapt_delta 0.99,
## max_treedepth 12, 8 pinned chains. The original failed the gate at max
## R-hat 14.422 with 7 of its 8 chains in the good mode; those 7 agreed among
## themselves at 1.037.
##
## PRE-REGISTERED, written down before this job was submitted: ONE reseed,
## reported either way. If a chain sticks at a cycle_length bound again,
## that is the posterior's geometry, not bad luck, and the shared-start
## family is exhausted at this window.
##
## GOOD MODE, the criterion fixed 2026-11-26 in read-entry6263.R before any
## of these fits existed: a chain whose mean sigma_logit_cl is below 0.5 AND
## with no trial mean within 0.5 h of the 35 or 50 h bound.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-reseed67.R > _data/read-reseed67-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 170)
D <- "_data/"
CFG <- c(orig = "np_startw27_ncp_ad99_nc384_t-pinned",
         seed = "np_startw27_ncp_ad99_nc384_t-pinned-s20261202")
fp <- function(c) sprintf("%swock-fit-%s.rds", D, c)
stopifnot(all(file.exists(fp(CFG))))
F <- lapply(CFG, \(c) readRDS(fp(c)))

good <- function(f) {
    sg <- apply(extract(f, "sigma_logit_cl", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cm <- apply(extract(f, "cycle_length", permuted = FALSE), c(2, 3), mean)
    sg < 0.5 & apply(cm, 1, \(v) !any(v < 35.5 | v > 49.5))
}
rh_max <- function(f) { s <- summary(f)$summary; max(s[is.finite(s[, "Rhat"]), "Rhat"]) }

cat("1. THE GATE. max R-hat over all monitored quantities, which must be below\n")
cat("   1.05; the smallest effective sample size over the same; divergent\n")
cat("   transitions out of 8 chains x 1000 post-warmup draws; chains in the\n")
cat("   good mode as the header defines it; and the longest chain's wall time\n")
cat("   in hours, warmup plus sampling.\n\n")
cat("   run        max R-hat        ESS min   divergent/draws   good mode   wall (h)\n")
for (k in names(CFG)) {
    f <- F[[k]]; s <- summary(f)$summary; sp <- get_sampler_params(f, inc_warmup = FALSE)
    g <- good(f)
    cat(sprintf("   %-9s  %7.3f %s   %6.0f      %5d/%5d      %d of %d    %6.2f\n",
                if (k == "orig") "original" else "reseed",
                rh_max(f), if (rh_max(f) < 1.05) "PASS" else "FAIL",
                min(s[, "n_eff"], na.rm = TRUE),
                sum(unlist(lapply(sp, \(x) x[, "divergent__"]))), sum(vapply(sp, nrow, 1L)),
                sum(g), length(g), max(rowSums(get_elapsed_time(f))) / 3600))
}

cat("\n2. WHERE THE WORST R-hat SITS. The six monitored quantities with the\n")
cat("   largest R-hat, named.\n\n")
for (k in names(CFG)) {
    f <- F[[k]]; s <- summary(f)$summary; rh <- s[, "Rhat"]; rh <- rh[is.finite(rh)]
    o <- head(sort(rh, decreasing = TRUE), 6)
    cat(sprintf("   %-9s %s\n", if (k == "orig") "original" else "reseed",
                paste(sprintf("%s %.3f", names(o), o), collapse = "  ")))
}

cat("\n3. PER-CHAIN DETAIL. For each of the 8 chains: the posterior mean of\n")
cat("   lp__ over its own post-warmup draws; its mean sigma_logit_cl, the\n")
cat("   hierarchy's sd on the logit scale; the lowest and highest of its 13\n")
cat("   per-trial cycle_length posterior means, in hours, against bounds of\n")
cat("   35 and 50; and whether that chain is in the good mode. `bound` marks\n")
cat("   a chain with a trial within 0.5 h of either bound -- the specific\n")
cat("   failure the reseed was asking about.\n\n")
for (k in names(CFG)) {
    f <- F[[k]]
    cat(sprintf("   %s:\n", if (k == "orig") "ORIGINAL (seed as submitted)" else "RESEED (seed 20261202)"))
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    sg <- apply(extract(f, "sigma_logit_cl", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cm <- apply(extract(f, "cycle_length", permuted = FALSE), c(2, 3), mean)
    g  <- good(f)
    cat("      chain       lp__   sigma_logit_cl   min cl   max cl   good   note\n")
    for (j in seq_along(lp))
        cat(sprintf("        %d    %8.1f       %7.3f   %6.2f   %6.2f    %-3s   %s\n", j, lp[j], sg[j],
                    min(cm[j, ]), max(cm[j, ]), if (g[j]) "yes" else "NO",
                    if (any(cm[j, ] < 35.5 | cm[j, ] > 49.5)) "bound" else ""))
    cat(sprintf("      lp__ gap best to worst: %.1f log units\n\n", max(lp) - min(lp)))
}

cat("4. CYCLE LENGTH, in hours. Posterior mean over draws and over the 13\n")
cat("   trials; the range of the 13 trial posterior means; the posterior sd of\n")
cat("   the draw-wise trial mean; and sigma_logit_cl. A fit that FAILS the\n")
cat("   gate is not a posterior and these numbers are diagnostics only.\n\n")
cat("   run         mean   trial range     post sd   sigma_logit_cl   gate\n")
for (k in names(CFG)) {
    f <- F[[k]]; cl <- as.matrix(f, pars = "cycle_length")
    cat(sprintf("   %-9s %6.3f  %6.2f-%6.2f    %6.3f        %7.3f    %s\n",
                if (k == "orig") "original" else "reseed",
                mean(cl), min(colMeans(cl)), max(colMeans(cl)), sd(rowMeans(cl)),
                summary(f)$summary["sigma_logit_cl", "mean"],
                if (rh_max(f) < 1.05) "PASS" else "FAIL"))
}

cat("\n5. STARTING-AGE SHAPES. Posterior mean +/- sd of the two shared Beta\n")
cat("   shapes on the 27 h window (start_shape_cap 18), and the sd of the\n")
cat("   starting ages they imply, computed per draw as\n")
cat("   w*sqrt(ab/((a+b)^2(a+b+1))) and averaged over draws. A uniform start\n")
cat("   on 27 h would give 7.79 h.\n\n")
cat("   run        start_alpha        start_beta       sd of ages   % of widest\n")
for (k in names(CFG)) {
    f <- F[[k]]; w <- 27
    A <- as.matrix(f, pars = "start_alpha")[, 1]; B <- as.matrix(f, pars = "start_beta")[, 1]
    sd_age <- w * sqrt(A * B / ((A + B)^2 * (A + B + 1)))
    cat(sprintf("   %-9s %6.3f +/- %5.3f   %6.3f +/- %5.3f    %5.2f h        %5.1f%%\n",
                if (k == "orig") "original" else "reseed",
                mean(A), sd(A), mean(B), sd(B), mean(sd_age),
                100 * mean(sd_age) / (w / sqrt(12))))
}

cat("\n6. PREDICTION. Leave-one-observation-out PSIS-LOO over the same 1130\n")
cat("   observations. Shown for information ONLY: neither run passes the\n")
cat("   gate, so neither is a posterior and the difference is not reportable.\n")
cat("   p_loo is the effective number of parameters against the model's 73.\n\n")
cat("   run          elpd_loo        se      p_loo\n")
for (k in names(CFG)) {
    p <- sprintf("%swock-fit-LOO-%s.rds", D, CFG[[k]])
    if (!file.exists(p)) { cat(sprintf("   %-9s (no LOO file)\n", k)); next }
    l <- readRDS(p)$observation
    cat(sprintf("   %-9s %12.1f  %8.1f  %9.1f\n", if (k == "orig") "original" else "reseed",
                l$estimates["elpd_loo", "Estimate"], l$estimates["elpd_loo", "SE"],
                l$estimates["p_loo", "Estimate"]))
}

cat("\n7. THE PRE-REGISTERED VERDICT.\n\n")
gs <- good(F$seed)
bd <- apply(apply(extract(F$seed, "cycle_length", permuted = FALSE), c(2, 3), mean), 1,
            \(v) any(v < 35.5 | v > 49.5))
if (rh_max(F$seed) < 1.05) {
    cat("   The reseed PASSES the gate. The original's failure was the starting\n")
    cat("   values, not the geometry, and entry 67 is a posterior under this seed.\n")
} else if (any(bd)) {
    cat(sprintf("   The reseed FAILS the gate (max R-hat %.3f) and %d of 8 chains again\n",
                rh_max(F$seed), sum(bd)))
    cat("   put a trial cycle_length within 0.5 h of a bound. As pre-registered,\n")
    cat("   that is the posterior's geometry and the SHARED-START FAMILY WITH A\n")
    cat("   PER-TRIAL CYCLE LENGTH IS EXHAUSTED at this window.\n")
} else {
    cat(sprintf("   The reseed FAILS the gate (max R-hat %.3f) but NO chain is stuck at\n",
                rh_max(F$seed)))
    cat("   a cycle_length bound, so the failure has moved somewhere else and the\n")
    cat("   pre-registered reading does not apply as written.\n")
}
cat(sprintf("   Chains in the good mode: %d of 8 in the reseed, %d of 8 in the original.\n",
            sum(gs), sum(good(F$orig))))

cat("\nDONE\n")
