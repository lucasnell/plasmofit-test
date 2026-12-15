## THE COHORT-LEVEL K-FOLD ASSIGNMENT, defined once and used in two places.
## Built 2026-12-11, Lucas: "set up the k-fold by cohort for 84 and 85".
##
## WHY THIS TEST EXISTS. Entry 84 (start location per trial x cohort, 27
## groups) beats entry 85 (per trial, 13) by +18.24 elpd (se 8.02) on
## leave-one-OBSERVATION-out, and that criterion cannot be trusted to answer
## the question: entry 84's 27 start groups hold 14 to 61 observations each,
## so dropping one leaves 13 to 60 behind to pin that group's start, and
## `p_loo` rises by only 14.6 for 14 extra parameters. A finer grouping wins
## almost by construction. Holding out a WHOLE COHORT is the test that
## discriminates -- entry 85 must then predict it from its trial-mates,
## entry 84 from the hyperprior alone.
##
## THE ASSIGNMENT RULE, fixed before any fit runs.
##   1. 5 folds. Every cohort is held out exactly once, so each mask scores
##      its own fifth of the 1130 observations and the five together score
##      all of them.
##   2. **No trial may lose two cohorts in the same fold.** If it did, entry
##      85's trial-level start would lose the information the comparison is
##      about, and the fold would stop discriminating. The largest trial has
##      4 cohorts (Piperaquine), so 5 folds is the smallest number that can
##      always satisfy this.
##   3. Subject to 1 and 2, balance observation counts: trials are taken in
##      decreasing cohort count, and each of a trial's cohorts goes to the
##      eligible fold holding the fewest observations so far. Ties break on
##      fold number, so the assignment is deterministic with no seed.
##
## WHAT RULE 2 CANNOT FIX. Five trials have only ONE cohort (DSMOZ_2,
## KAE609, ACT451840, MMV048_PIB, Ferroquine). Holding that cohort out
## removes the whole trial, so entries 84 and 85 BOTH fall back on the
## hyperprior and the fold carries no information about the contrast. Those
## five cohorts are assigned one per fold to spread them, and the reader
## scores them SEPARATELY: the headline contrast is the 22 cohorts in
## multi-cohort trials, and the 5 are reported beside it as the check that
## nothing strange happens where the two models coincide by construction.
##
## USED BY. `_scripts/wockner-fit.R` sources this file to build the mask
## columns `ho_coh1`..`ho_coh5` and `ho_coha1`..`ho_coha5`; running this
## file directly prints the assignment and its balance.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/kfold-cohort-folds.R \
##       > _data/kfold-cohort-folds-<date>.txt

K_FOLDS <- 5L        # what entries 86-105 were built with; DO NOT CHANGE

## FOUR FOLDS, added 2026-12-15 (Lucas: "use 4 folds and 4 chains") for the
## three-way comparison of entries 78, 85 and the (mean, spread) rung. It is
## the FLOOR, not a free choice: rule 2 below forbids a trial losing two
## cohorts in one fold, and Piperaquine has 4 cohorts, so three folds could
## not place them apart. Going 5 -> 4 drops a fifth of the fits and still
## scores every observation exactly once; each model then trains on 75% of
## the data instead of 80%, equally, and the comparison stays paired.
##
## The 5-fold assignment is LEFT ALONE. Entries 86-105 were fitted against
## it, so changing `K_FOLDS` would silently re-point masks that saved fits
## already used.
K_FOLDS_4 <- 4L

## cohort_folds(df, K) -> data.frame(obs_error, trial, fold, n_series, n_obs,
## trial_n_cohorts, discriminating). `df` needs columns `trial`, `cohort`,
## `id`; one row per observation. K defaults to the 5 that entries 86-105
## use, so every existing caller is unchanged.
cohort_folds <- function(df, K = K_FOLDS) {
    coh <- paste(interaction(df$trial, df$cohort, drop = TRUE))
    tab <- data.frame(obs_error = coh, trial = df$trial, id = df$id,
                      stringsAsFactors = FALSE)
    agg <- do.call(rbind, lapply(split(tab, tab$obs_error), function(z)
        data.frame(obs_error = z$obs_error[1], trial = z$trial[1],
                   n_series = length(unique(z$id)), n_obs = nrow(z),
                   stringsAsFactors = FALSE)))
    agg <- agg[order(agg$obs_error), , drop = FALSE]
    rownames(agg) <- NULL
    ncoh <- table(agg$trial)
    agg$trial_n_cohorts <- as.integer(ncoh[agg$trial])
    agg$discriminating <- agg$trial_n_cohorts > 1L

    ## trials in decreasing cohort count, then by name, so the order is fixed
    tr <- names(sort(-ncoh))
    tr <- tr[order(-as.integer(ncoh[tr]), tr)]
    agg$fold <- NA_integer_
    load <- integer(K)              # observations placed in each fold
    for (t in tr) {
        i <- which(agg$trial == t)
        i <- i[order(-agg$n_obs[i], agg$obs_error[i])]
        used <- integer(0)                # folds this trial has already used
        for (j in i) {
            elig <- setdiff(seq_len(K), used)
            f <- elig[order(load[elig], elig)][1]
            agg$fold[j] <- f
            load[f] <- load[f] + agg$n_obs[j]
            used <- c(used, f)
        }
    }
    stopifnot(!anyNA(agg$fold))
    ## rule 2, asserted rather than assumed
    chk <- table(agg$trial, agg$fold)
    stopifnot(max(chk) <= 1L)
    agg[order(agg$fold, agg$obs_error),
        c("obs_error", "trial", "fold", "n_series", "n_obs",
          "trial_n_cohorts", "discriminating")]
}

## ------------------------------------------------------------- report mode
if (sys.nframe() == 0L) {
    .libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
    suppressPackageStartupMessages(library(readr))
    options(width = 150)
    d <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd")
    K <- as.integer(Sys.getenv("KFOLD_K", as.character(K_FOLDS)))
    fo <- cohort_folds(d, K)

    cat(sprintf("COHORT-LEVEL %d-FOLD ASSIGNMENT\n", K))
    cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
        " by _scripts/kfold-cohort-folds.R\n", sep = "")
    cat(strrep("=", 130), "\n\n")

    cat("1. THE ASSIGNMENT. Cells: the trial x cohort group; its trial; the\n")
    cat("   fold that holds it out; how many series and observations it\n")
    cat("   holds; how many cohorts its trial has; and whether the fold can\n")
    cat("   discriminate entry 84 from entry 85 for this cohort, which it\n")
    cat("   can only do when the trial has another cohort left in training.\n\n")
    cat("   cohort                     trial                 fold   series   obs   trial cohorts   discriminating\n")
    for (r in seq_len(nrow(fo)))
        cat(sprintf("   %-26s %-20s %6d %8d %5d %15d   %s\n",
                    fo$obs_error[r], fo$trial[r], fo$fold[r], fo$n_series[r],
                    fo$n_obs[r], fo$trial_n_cohorts[r],
                    if (fo$discriminating[r]) "yes" else "NO"))

    cat("\n2. BALANCE. Cells: per fold, the cohorts, series and observations\n")
    cat("   held out, and how many of those cohorts are discriminating.\n\n")
    cat("   fold   cohorts   series    obs   discriminating cohorts   obs in them\n")
    for (k in seq_len(K)) {
        z <- fo[fo$fold == k, ]
        cat(sprintf("   %4d %9d %8d %6d %24d %13d\n", k, nrow(z),
                    sum(z$n_series), sum(z$n_obs), sum(z$discriminating),
                    sum(z$n_obs[z$discriminating])))
    }
    cat(sprintf("\n   total %8d %8d %6d %24d %13d\n", nrow(fo),
                sum(fo$n_series), sum(fo$n_obs), sum(fo$discriminating),
                sum(fo$n_obs[fo$discriminating])))
    cat(sprintf("   observation spread across folds: %d to %d\n",
                min(tapply(fo$n_obs, fo$fold, sum)),
                max(tapply(fo$n_obs, fo$fold, sum))))

    cat("\n3. RULE 2 CHECK: no trial loses two cohorts in one fold.\n")
    chk <- table(fo$trial, fo$fold)
    cat(sprintf("   max cohorts of one trial in one fold: %d (must be 1)\n", max(chk)))
    cat("\n   trial                      cohorts   folds used\n")
    for (t in sort(unique(fo$trial))) {
        z <- fo[fo$trial == t, ]
        cat(sprintf("   %-26s %7d   %s\n", t, nrow(z),
                    paste(sort(z$fold), collapse = " ")))
    }

    fn <- if (K == K_FOLDS) "_data/kfold-cohort-folds.csv" else sprintf("_data/kfold-cohort-folds-k%d.csv", K)
    write.csv(fo, fn, row.names = FALSE)
    cat("\nwrote ", fn, "\n", sep = "")
    cat("\nDONE\n")
}
