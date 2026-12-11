## WHERE THE START-LOCATION SPREAD SITS, ON THE CONVERGED FITS. 2026-12-11.
##
## `_scripts/diagnose-83-84.R` section 6 ran this decomposition on the
## 2026-12-08/09 entry 84, which FAILED the gate at max R-hat 20.956, so it
## was good-mode chains of a non-posterior and the 86.8%-between-trials
## figure it gave was diagnostic. The reseeds (SLURM 35767, suffix
## `-pinned-s20261209`) all pass at max R-hat <= 1.038 with 0 divergences
## (`_data/read-83-85-2026-12-11.txt`), so the same decomposition is redone
## here on ALL 8 chains of the converged entry 84, and entry 85's 13 trial
## means are set beside entry 84's cohort means averaged within trial.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/decomp-85-vs-84.R > _data/decomp-85-vs-84-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan)})
options(width = 150)
SUF <- "-pinned-s20261209"

cat("START-LOCATION SPREAD: BETWEEN TRIALS OR BETWEEN COHORTS?\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/decomp-85-vs-84.R\n", sep = "")
cat(strrep("=", 140), "\n\n")

get <- function(cfg, lvl) {
    f <- readRDS(sprintf("_data/wock-fit-%s%s.rds", cfg, SUF))
    d <- readRDS(sprintf("_data/wock-data-%s%s.rds", cfg, SUF))
    mh <- extract(f, "start_mean_h", permuted = FALSE)
    lv <- attr(d, "levels")
    list(m = apply(mh, 3, mean), e = apply(mh, 3, sd),
         nm = if (!is.null(lv[[lvl]])) lv[[lvl]] else paste0("g", seq_len(dim(mh)[3])))
}
G84 <- get("pb_start27_sd13_nc768", "obs_error")
G85 <- get("pb_start13_sd13_nc768", "trial")

## ---------------------------------------------------------- 1. decomposition
cat("1. NOISE-CORRECTED VARIANCE DECOMPOSITION OF ENTRY 84's 27 GROUP MEANS.\n")
cat("   Cells: variances in h^2 of the 27 posterior MEAN starting ages (one\n")
cat("   number per trial x cohort group), with the sd in hours beside each.\n")
cat("   The correction, as in `_scripts/series-level-decomp.R`, subtracts\n")
cat("   the mean WITHIN-group posterior variance from the observed between-\n")
cat("   group variance and floors at zero, so spread that is only estimation\n")
cat("   uncertainty does not count as structure. ALL 8 CHAINS, max R-hat\n")
cat("   1.037. Percentages are of the noise-corrected total.\n\n")
m <- G84$m; e <- G84$e; trial <- sub("[.][^.]*$", "", G84$nm)
V_obs <- var(m); V_samp <- mean(e^2); V_tot <- max(0, V_obs - V_samp)
W_obs <- mean(tapply(seq_along(m), trial, \(i) if (length(i) > 1) var(m[i]) else 0))
W <- max(0, W_obs - V_samp); B <- max(0, V_tot - W)
cat(sprintf("   groups %d in %d trials; group means %.3f to %.3f h\n",
            length(m), length(unique(trial)), min(m), max(m)))
cat(sprintf("   observed between-group variance      %8.4f h^2  (sd %.3f h)\n", V_obs, sqrt(V_obs)))
cat(sprintf("   mean within-group posterior variance %8.4f h^2  (sd %.3f h)\n", V_samp, sqrt(V_samp)))
cat(sprintf("   noise-corrected total                %8.4f h^2  (sd %.3f h)\n", V_tot, sqrt(V_tot)))
cat(sprintf("   of which BETWEEN trials              %8.4f h^2  (%.1f%%)\n", B, 100 * B / V_tot))
cat(sprintf("   of which between cohorts WITHIN one  %8.4f h^2  (%.1f%%)\n", W, 100 * W / V_tot))
cat("\n   The 2026-12-08/09 good-mode read of the FAILED fit gave 86.8% /\n")
cat("   13.2% here. That fit was not a posterior; this line is the number.\n")

## ------------------------------------------------- 2. the two rungs side by side
cat("\n2. ENTRY 85's TRIAL MEANS AGAINST ENTRY 84's COHORT MEANS AVERAGED\n")
cat("   WITHIN TRIAL. Cells: posterior mean starting age in hours. Column 2\n")
cat("   is entry 85's `start_mean_h` for that trial (13 groups, one draw-\n")
cat("   wise posterior per trial, summarised by its mean). Column 3 is the\n")
cat("   unweighted mean of entry 84's posterior mean starting ages over\n")
cat("   that trial's cohorts, so it is a mean of means and carries no\n")
cat("   interval. Column 4 is 85 minus 84, hours, positive meaning entry 85\n")
cat("   puts that trial's inoculum later. Column 5 is the sd across entry\n")
cat("   84's cohorts within the trial, the structure entry 85 cannot hold.\n\n")
t84 <- tapply(m, trial, mean)
w84 <- tapply(seq_along(m), trial, \(i) if (length(i) > 1) sd(m[i]) else NA_real_)
n84 <- tapply(seq_along(m), trial, length)
cat("   trial                      85 mean (h)   84 trial mean (h)   85 - 84 (h)   cohorts   84 within-trial sd (h)\n")
o <- order(G85$m)
for (k in o) {
    tn <- G85$nm[k]
    cat(sprintf("   %-26s %11.3f %19s %13s %9s %24s\n", tn, G85$m[k],
                if (tn %in% names(t84)) sprintf("%.3f", t84[[tn]]) else "-",
                if (tn %in% names(t84)) sprintf("%+.3f", G85$m[k] - t84[[tn]]) else "-",
                if (tn %in% names(n84)) n84[[tn]] else "-",
                if (tn %in% names(w84) && !is.na(w84[[tn]])) sprintf("%.3f", w84[[tn]]) else "-"))
}
ok <- G85$nm %in% names(t84)
cat(sprintf("\n   mean |85 - 84| over the %d trials: %.3f h; largest %.3f h (%s)\n",
            sum(ok), mean(abs(G85$m[ok] - t84[G85$nm[ok]])),
            max(abs(G85$m[ok] - t84[G85$nm[ok]])),
            G85$nm[ok][which.max(abs(G85$m[ok] - t84[G85$nm[ok]]))]))
cat(sprintf("   mean within-trial sd over the %d multi-cohort trials: %.3f h\n",
            sum(!is.na(w84)), mean(w84, na.rm = TRUE)))

cat("\nDONE\n")
