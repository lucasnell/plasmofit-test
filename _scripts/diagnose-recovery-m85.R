## THE ENTRY-85 RECOVERY PILOT, DIAGNOSED. SLURM 35888 task 2, finished
## 2026-12-13. Truth 41.4 h, replicate 1, `RECOV_MODEL=start13`.
##
## WHAT THE PILOT WAS FOR. The expensive arm fitted with entry 78's model
## fails the gate in 15 of 16 tasks, and the 2026-12-07 diagnosis is that
## this is a second MODE at the start family's lower boundary -- both Beta
## shapes pressed toward 1, a near-uniform inoculum, ~47.8 h and `R` ~34,
## 750 log units down, with ZERO divergences. `RECOV_INIT=interior` was
## built against it and does not work: chains that start in the interior
## migrate to the boundary during warmup. Entry 85's `start_dist` 5 DROPS
## `start_alpha`'s lower bound, so that boundary does not exist in its
## parameterisation; this one replicate tests whether that is enough.
##
## Reports the per-chain picture, which is what separates "a rival mode"
## from "a chain that fell off the model", and compares the signature with
## the two failures already on record.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/diagnose-recovery-m85.R \
##       > _data/diagnose-recovery-m85-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(rstan))
options(width = 165)
TOK <- Sys.getenv("RECOV_TOKEN", "cl41p4-rep01-flat-m85")
TRUTH <- as.numeric(Sys.getenv("RECOV_TRUTH", "41.4"))
WIN <- 24

f <- readRDS(sprintf("_data/recovery/fit-%s.rds", TOK))
cat("THE ENTRY-85 RECOVERY PILOT, DIAGNOSED\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/diagnose-recovery-m85.R   (", TOK, ")\n", sep = "")
cat(strrep("=", 160), "\n\n")

g <- function(q) extract(f, q, permuted = FALSE)
lp <- g("lp__")[, , 1]; cl <- g("cycle_length")[, , 1]; R <- g("R")[, , 1]
sa <- apply(g("start_a"), c(1, 2), mean); sb <- apply(g("start_b"), c(1, 2), mean)
sg <- g("sigma_start_m")[, , 1]
nd <- nrow(lp); dv <- get_divergent_iterations(f)
div <- vapply(seq_len(ncol(lp)), function(k) sum(dv[((k - 1) * nd + 1):(k * nd)]), 0)
m <- colMeans(lp)
s <- summary(f)$summary; okr <- is.finite(s[, "Rhat"])

cat("1. THE GATE, which this fit FAILS. Cells: max R-hat over every\n")
cat("   monitored quantity against the 1.05 gate; smallest bulk ESS;\n")
cat("   divergent transitions out of 8000; spread of mean lp__ across the 8\n")
cat("   chains.\n\n")
cat(sprintf("   max R-hat %.3f %s   min ESS %.1f   divergent %d of 8000   lp__ spread %.1f\n",
            max(s[okr, "Rhat"]), if (max(s[okr, "Rhat"]) < 1.05) "P" else "F",
            min(s[okr, "n_eff"], na.rm = TRUE), sum(dv), diff(range(m))))

cat("\n2. PER CHAIN, which is what the verdict turns on. Cells: each chain's\n")
cat("   mean lp__ and its gap below the best; its posterior mean\n")
cat("   `cycle_length` in hours and `R`; its Beta shapes averaged over the\n")
cat("   13 trial groups; `sigma_start_m` on the logit scale; the mean\n")
cat("   starting age in hours those shapes imply; and its divergent\n")
cat("   transitions out of 1000. Truth: cycle_length", TRUTH,
    "h, start Beta(1.0510, 3.1890), sigma_start_m 0.\n\n")
cat("   chain   mean lp__   gap to best   cycle_length        R   start_a   start_b   sigma_start_m   mean start (h)   divergent\n")
for (k in order(-m))
    cat(sprintf("   %5d %11.1f %13.1f %14.3f %8.2f %9.4f %9.4f %15.4f %16.2f %11d\n",
                k, m[k], m[k] - max(m), mean(cl[, k]), mean(R[, k]),
                mean(sa[, k]), mean(sb[, k]), mean(sg[, k]),
                WIN * mean(sa[, k]) / (mean(sa[, k]) + mean(sb[, k])), div[k]))

good <- which(m >= max(m) - 20)
cat(sprintf("\n   chains within 20 lp units of the best: %d of %d; they agree to %.1f lp units\n",
            length(good), ncol(lp), diff(range(m[good]))))
cat(sprintf("   divergences among them: %d of %d draws\n", sum(div[good]), length(good) * nd))

cat("\n3. THE SIGNATURE, AGAINST THE TWO FAILURES ALREADY ON RECORD. Cells:\n")
cat("   what the off chains do in each case. The distinction that matters is\n")
cat("   a rival MODE -- settled, few or no divergences -- against a chain\n")
cat("   that FELL OFF the model, which is divergence-ridden.\n\n")
cat("   case                                        off chains   gap (lp)   off-mode start_a   divergences in them\n")
cat("   entry 78, expensive arm (2026-12-07)             2 of 8      ~750              1.007        0 of 2000\n")
cat("   entries 83 and 84, REAL data (2026-12-09)   1 and 2 of 8    110-719            78, 29      980-1000 per chain\n")
cat(sprintf("   entry 85, this pilot                        %d of 8 %9.1f %18.4f %12d of %d\n",
            ncol(lp) - length(good), min(m[good]) - min(m),
            mean(sa[, which.min(m)]), div[which.min(m)], nd))
cat("\n   Entry 78's boundary mode is at `start_a` -> 1, its LOWER bound, with\n")
cat("   no divergences: a feature of that posterior, and interior inits do\n")
cat("   not escape it. This pilot's off chain is at the OTHER end -- a mean\n")
cat(sprintf("   start of %.1f h on a %g h window -- and is divergence-ridden, which\n",
            WIN * mean(sa[, which.min(m)]) /
            (mean(sa[, which.min(m)]) + mean(sb[, which.min(m)])), WIN))
cat("   is the signature of entries 83 and 84 before their reseed, not of a\n")
cat("   rival mode. NO chain went to the lower boundary.\n")

cat("\n4. RECOVERY ON THE AGREEING CHAINS, DIAGNOSTIC ONLY -- this fit does\n")
cat("   not pass the gate and nothing here is reportable. Cells: posterior\n")
cat("   mean `cycle_length` with its 95% interval over the agreeing chains,\n")
cat("   and the bias against the truth in hours, positive = long.\n\n")
clg <- as.vector(cl[, good])
cat(sprintf("   cycle_length %.3f [%.3f, %.3f]   bias %+.3f h\n",
            mean(clg), quantile(clg, .025), quantile(clg, .975), mean(clg) - TRUTH))
cat(sprintf("   sigma_start_m %.4f [%.4f, %.4f]   TRUTH 0\n",
            mean(sg[, good]), quantile(as.vector(sg[, good]), .025),
            quantile(as.vector(sg[, good]), .975)))
mh <- extract(f, "start_mean_h", permuted = FALSE)[, good, , drop = FALSE]
gm <- apply(mh, 3, mean)
cat(sprintf("   the 13 trial start means span %.2f to %.2f h (sd %.3f) -- the\n",
            min(gm), max(gm), sd(gm)))
cat("   generator gives every subject the SAME start, so a wide span here\n")
cat("   would be the model inventing structure. It does not.\n")
cat("\n   FOR COMPARISON, entry 78's good-mode bias at this truth was +0.143 h,\n")
cat("   mean over 7 replicates, replicate sd 0.205. This is ONE replicate and\n")
cat("   one mode; it is not that comparison. Entry 78 is also correctly\n")
cat("   specified for this generator and entry 85 is not, since the true\n")
cat("   sigma_start_m is 0.\n")

cat("\nDONE\n")
