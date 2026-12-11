## PREFLIGHT FOR THE COHORT-LEVEL K-FOLD, entries 86-105. 2026-12-11.
##
## Nothing here samples. It checks the things that would waste a day of node
## time if they were wrong, and it checks them against the DRIVER that will
## run the fits (`_scripts/wockner-fit.R` in `WOCKFIT_MODE=data`), not
## against a copy of its data-building code.
##
##   1. the 20 new configs sit at indices 86-105 and entries 78, 83, 84, 85
##      still sit where they did, so no earlier array index has moved;
##   2. the whole-cohort masks PARTITION the 1130 observations -- every
##      observation held out exactly once across the 5 folds -- and each
##      anchored mask is its whole-cohort mask minus one point per series;
##   3. a masked data list has the SAME groupings as the unmasked entry 84
##      or 85 list, element for element, so the saved inits still fit and
##      the fold fits are comparable to the full-data ones;
##   4. which `grp_sd` (trial) groups lose ALL their data in a fold, which
##      happens for the five single-cohort trials and is what makes those
##      cohorts unable to discriminate entry 84 from entry 85;
##   5. the init file loads, jitters to 8 chains, and log_prob is finite at
##      every one of them ON THE MASKED DATA -- the check that was missing
##      when SLURM 35763 lost three tasks to an init shape bug.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/preflight-kfold-cohort.R \
##       > _data/preflight-kfold-cohort-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(plasmofit); library(readr)})
options(width = 165)
PF <- "-pfkf"                     # suffix for this script's throwaway data lists
MODEL <- "archer_fit_pooled_both"

cat("PREFLIGHT: COHORT-LEVEL K-FOLD FOR ENTRIES 84 AND 85\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/preflight-kfold-cohort.R\n", sep = "")
cat(strrep("=", 160), "\n\n")

IDX <- c(78L, 83L, 84L, 85L, 86:105)

## The appended order in `_scripts/wockner-fit.R` is: mask in (kfc, kfa),
## then fold 1..5, then start13 before start27. Written out here rather than
## read from the driver, so that a change to either is caught by section 1
## instead of agreeing with itself.
nm_expected <- c("78" = "pb_t0series_sd13_nc768",
                 "83" = "pb_start1_sd13_nc768",
                 "84" = "pb_start27_sd13_nc768",
                 "85" = "pb_start13_sd13_nc768")
.nms <- character(0)
for (m in c("kfc", "kfa")) for (k in 1:5) for (s in c("start13", "start27"))
    .nms <- c(.nms, sprintf("%s%d_%s", m, k, s))
nm_expected <- c(nm_expected, setNames(.nms, as.character(86:105)))
stopifnot(length(nm_expected) == 24L,
          nm_expected[["86"]] == "kfc1_start13",
          nm_expected[["95"]] == "kfc5_start27",
          nm_expected[["96"]] == "kfa1_start13",
          nm_expected[["105"]] == "kfa5_start27")

## ---------------------------------------------- build every list, via the driver
## The driver prints "config: <name>", which is what section 1 checks; the
## name is captured from that line, NOT reconstructed from nm_expected, or
## the check would only confirm the script agrees with itself.
GOT <- character(0)
build <- function(i) {
    r <- system2("bash", c("-lc", shQuote(sprintf(
        "cd _data && SLURM_ARRAY_TASK_ID=%d SLURM_CPUS_PER_TASK=4 WOCKFIT_CHAINS=8 WOCKFIT_MODE=data WOCKFIT_SUFFIX=%s Rscript --vanilla ../_scripts/wockner-fit.R",
        i, PF))), stdout = TRUE, stderr = TRUE)
    nmline <- grep("^config:", r, value = TRUE)
    if (!length(nmline)) { cat(paste(r, collapse = "\n"), "\n"); stop("index ", i, " failed") }
    nm <- sub(paste0(PF, "$"), "", trimws(sub("\\|.*$", "", sub("^config:", "", nmline[1]))))
    GOT[[as.character(i)]] <<- nm
    readRDS(sprintf("_data/wock-data-%s%s.rds", nm, PF))
}
D <- lapply(IDX, build); names(D) <- as.character(IDX)

## --------------------------------------------------------- 1. the index map
cat("1. THE INDEX MAP. An array index means the config's POSITION, so a new\n")
cat("   config inserted rather than appended would silently re-point every\n")
cat("   later index. Cells: the index, the config name the DRIVER reported\n")
cat("   at it, the name this script expected, and whether they agree.\n\n")
cat("   index   driver said                 expected                    ok\n")
okall <- TRUE
for (i in IDX) {
    got <- GOT[[as.character(i)]]; exp <- nm_expected[[as.character(i)]]
    ok <- identical(got, exp); okall <- okall && ok
    cat(sprintf("   %5d   %-27s %-27s %s\n", i, got, exp, if (ok) "yes" else "NO"))
}
cat(sprintf("\n   all %d indices resolve as expected: %s\n", length(IDX),
            if (okall) "YES" else "NO"))

## ----------------------------------------------------- 2. the masks partition
cat("\n2. THE MASKS. Cells: per fold, observations held out by the\n")
cat("   whole-cohort mask and by the anchored mask, the difference (which\n")
cat("   must equal the number of series in the fold, one anchor each), and\n")
cat("   how many series keep nothing at all.\n\n")
nobs_of <- function(d) d$n_obs
series_of <- function(d) rep(seq_len(d$n_ts), d$n_obs)
cat("   fold   whole-cohort   anchored   difference   series in fold   fully masked series\n")
part <- integer(1130); tot_c <- 0L
for (k in 1:5) {
    dc <- D[[as.character(84L + 2L * k)]]          # kfc<k>_start13 at 86,88,...
    da <- D[[as.character(94L + 2L * k)]]          # kfa<k>_start13 at 96,98,...
    sc <- series_of(dc)
    full <- sum(tapply(dc$hold_out, sc, function(v) all(v == 1)))
    nser <- length(unique(sc[dc$hold_out == 1]))
    cat(sprintf("   %4d %14d %10d %12d %16d %20d\n", k, sum(dc$hold_out),
                sum(da$hold_out), sum(dc$hold_out) - sum(da$hold_out), nser, full))
    part <- part + dc$hold_out; tot_c <- tot_c + sum(dc$hold_out)
}
cat(sprintf("\n   total held out over the 5 whole-cohort folds: %d (must be 1130)\n", tot_c))
cat(sprintf("   every observation held out exactly once: %s (min %d, max %d)\n",
            if (all(part == 1L)) "YES" else "NO", min(part), max(part)))

## -------------------------------------------- 3. groupings are untouched
cat("\n3. GROUPINGS UNDER A MASK. A mask is per observation and must not\n")
cat("   change which group anything belongs to, or the saved inits would not\n")
cat("   fit and the fold fits would not be comparable to the full-data ones.\n")
cat("   Cells: for each new config, whether every grouping vector and count\n")
cat("   is identical to its unmasked parent (entry 85 for start13, entry 84\n")
cat("   for start27), and whether the two lists differ in NOTHING but\n")
cat("   hold_out.\n\n")
GF <- c("n_grp_init", "n_grp_R", "n_grp_cl", "n_grp_sd", "n_grp_t0",
        "n_grp_start", "grp_init", "grp_R", "grp_cl", "grp_sd", "grp_t0",
        "grp_start", "n_ts", "n_obs", "n_total_obs", "ts", "y")
cat("   config               parent   groupings identical   fields differing\n")
for (i in 86:105) {
    d <- D[[as.character(i)]]
    par <- if (grepl("start13$", nm_expected[[as.character(i)]])) "85" else "84"
    p <- D[[par]]
    same <- vapply(GF, function(f) identical(d[[f]], p[[f]]), TRUE)
    dif <- names(d)[!vapply(names(d), function(f) identical(d[[f]], p[[f]]), TRUE)]
    cat(sprintf("   %-20s %6s   %-19s   %s\n", nm_expected[[as.character(i)]], par,
                if (all(same)) "yes" else paste("NO:", paste(names(same)[!same], collapse = " ")),
                paste(dif, collapse = " ")))
}

## ------------------------------------- 4. which trials go dark in a fold
cat("\n4. TRIALS THAT LOSE ALL THEIR DATA IN A FOLD. `grp_sd` is the trial,\n")
cat("   so a trial with no retained observation has its `sd_iRBC` drawn from\n")
cat("   the prior. This happens exactly for the five SINGLE-COHORT trials,\n")
cat("   and those are the cohorts that cannot discriminate entry 84 from\n")
cat("   entry 85, since both models then fall back on the hyperprior for the\n")
cat("   held-out start. Cells: the fold, and the trial index that goes dark.\n\n")
fo <- read.csv("_data/kfold-cohort-folds.csv", stringsAsFactors = FALSE)
for (k in 1:5) {
    d <- D[[as.character(84L + 2L * k)]]
    kept <- tapply(1 - d$hold_out, d$grp_sd[series_of(d)], sum)
    dark <- names(kept)[kept == 0]
    z <- fo[fo$fold == k & !fo$discriminating, ]
    cat(sprintf("   fold %d: grp_sd groups with nothing retained: %s | single-cohort cohorts held out: %s\n",
                k, if (length(dark)) paste(dark, collapse = " ") else "none",
                if (nrow(z)) paste(z$obs_error, collapse = " ") else "none"))
}

## --------------------------------------------- 5. the inits, on masked data
cat("\n5. THE INITS ON MASKED DATA. `_scripts/make-init-fn.R`'s jitter is\n")
cat("   applied for chains 1-8 and log_prob evaluated at each, on the MASKED\n")
cat("   data list the fold will actually use. Every one must be finite, or\n")
cat("   the chain dies at iteration 0 as 7 of 8 did in SLURM 35763. Cells:\n")
cat("   the config, how many of 8 inits give a finite log_prob, and the\n")
cat("   range of those values.\n\n")
source("_scripts/make-init-fn.R", local = TRUE)
handle <- function(d) suppressWarnings(rstan::sampling(
    plasmofit:::stanmodels[[MODEL]], data = d, chains = 1, iter = 1,
    warmup = 0, refresh = 0, show_messages = FALSE))
SEED <- 538065874
cat("   config               init file                               chains ok   log_prob range\n")
for (i in c(86L, 87L, 96L, 97L, 94L, 95L)) {
    nm <- nm_expected[[as.character(i)]]
    d <- D[[as.character(i)]]
    src <- if (grepl("start13$", nm)) "pb_start13_sd13_nc768" else "pb_start27_sd13_nc768"
    ifile <- sprintf("_data/init-%s.rds", src)
    h <- handle(d); z <- readRDS(ifile)
    lps <- vapply(1:8, function(k) {
        x <- jitter_init(z$init, k, SEED, d$start_dist, d$start_shape_cap, d$delay_max)
        v <- try(rstan::log_prob(h, rstan::unconstrain_pars(h, x)), silent = TRUE)
        if (inherits(v, "try-error") || !is.finite(v)) NA_real_ else v
    }, 0)
    cat(sprintf("   %-20s %-39s %9s   %s\n", nm, basename(ifile),
                sprintf("%d/8", sum(is.finite(lps))),
                if (all(is.na(lps))) "none finite"
                else sprintf("%.1f to %.1f", min(lps, na.rm = TRUE), max(lps, na.rm = TRUE))))
}

cat("\n   (only 6 of the 20 are checked: the inits depend on the config's\n")
cat("   start grouping and on the mask only through the likelihood, so one\n")
cat("   fold of each mask and model plus the last whole-cohort fold covers\n")
cat("   every distinct shape.)\n")

unlink(sprintf("_data/wock-data-%s%s.rds", nm_expected[as.character(86:105)], PF))
unlink(sprintf("_data/wock-data-%s%s.rds", nm_expected[as.character(c(78,83,84,85))], PF))
cat("\nremoved this script's throwaway data lists\n")
cat("\nDONE\n")
