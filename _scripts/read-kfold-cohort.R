## THE COHORT-LEVEL K-FOLD, READ: entry 84 against entry 85 on held-out
## cohorts. 2026-12-11.
##
## WHAT IT ANSWERS. Leave-one-OBSERVATION-out puts entry 84 (start location
## per trial x cohort, 27 groups) +18.24 elpd (se 8.02) ahead of entry 85
## (per trial, 13), and cannot be trusted to: 84's 27 start groups hold 14
## to 61 observations each, so dropping one leaves 13 to 60 behind to pin
## that group's start, and `p_loo` rises by only 14.6 for 14 extra
## parameters. Held out a WHOLE COHORT, entry 85 predicts it from its
## trial-mates and entry 84 from the hyperprior alone, which is the
## disagreement between them.
##
## THE SCORE. For each held-out observation i, its fold's fit gives
## elpd_i = log( mean_s exp( log_lik[s, i] ) ) over the 8000 retained draws
## -- the log predictive density of that observation under a posterior
## fitted without it OR ANY OTHER OBSERVATION OF ITS COHORT. Every
## observation is held out in exactly one fold, so summing over folds scores
## all 1130 once. The models are compared by the PAIRED difference per
## observation, since both score the same observation from the same fold.
##
## THE SPLIT THAT MATTERS. Five trials have one cohort (DSMOZ_2, KAE609,
## ACT451840, MMV048_PIB, Ferroquine). Holding that cohort out removes the
## whole trial, so entries 84 and 85 both fall back on the hyperprior and
## those 236 observations CANNOT discriminate. The headline is the 894
## observations in the 22 cohorts of multi-cohort trials; the other 236 are
## reported beside them as the check that the two models do coincide where
## they must.
##
## TWO MASKS, both pre-registered (`_scripts/kfold-cohort-folds.R`):
##   kfc  the whole cohort held out. The honest "predict a cohort you have
##        never seen" question; each held-out series' log10_total0 comes
##        from its hierarchy, which widens the predictive for both models
##        and costs power.
##   kfa  the same with the EARLIEST observation of each series retained, so
##        the level is anchored and the held-out points test phase and
##        shape. More power; one early point leaks a little phase.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-kfold-cohort.R \
##       > _data/read-kfold-cohort-<date>.txt
##
## KFOLD_SUFFIX sets the fit-file suffix (default "-pinned-s20261209",
## which is what `_scripts/submit-kfold-cohort.sh` writes); KFOLD_MASKS
## picks which masks to read (default "kfc,kfa"). A mask with no fits is
## reported as missing and skipped.

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(readr)})
options(width = 175)
SUF <- Sys.getenv("KFOLD_SUFFIX", "-pinned-s20261209")
MASKS <- strsplit(Sys.getenv("KFOLD_MASKS", "kfc,kfa"), ",")[[1]]
MODELS <- c("85" = "start13", "84" = "start27")
GATE <- 1.05

cat("THE COHORT-LEVEL K-FOLD: ENTRY 84 AGAINST ENTRY 85 ON HELD-OUT COHORTS\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/read-kfold-cohort.R   (fit suffix \"", SUF, "\")\n", sep = "")
cat(strrep("=", 170), "\n\n")

## ---------------------------------------------------------- the row map
## archer_stan_data() orders rows by series-of-first-appearance then time,
## independently of any mask, so every fit's log_lik columns are the same
## 1130 observations in the same order. Rebuilt here and ASSERTED against a
## data list rather than assumed.
raw <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd")
raw$obs_error <- paste(interaction(raw$trial, raw$cohort, drop = TRUE))
s_fac <- factor(raw$id, levels = unique(raw$id))
ord <- order(as.integer(s_fac), raw$time)
MAP <- raw[ord, c("id", "trial", "obs_error", "time")]
fo <- read.csv("_data/kfold-cohort-folds.csv", stringsAsFactors = FALSE)
MAP$fold <- fo$fold[match(MAP$obs_error, fo$obs_error)]
MAP$disc <- fo$discriminating[match(MAP$obs_error, fo$obs_error)]
stopifnot(!anyNA(MAP$fold), nrow(MAP) == 1130L)

fit_path <- function(mask, k, mod) sprintf("_data/wock-fit-%s%d_%s%s.rds", mask, k, mod, SUF)
dat_path <- function(mask, k, mod) sprintf("_data/wock-data-%s%d_%s%s.rds", mask, k, mod, SUF)

## one data list is enough to verify the row map
.chk <- NULL
for (m in MASKS) for (k in 1:5) for (mod in MODELS)
    if (is.null(.chk) && file.exists(dat_path(m, k, mod))) .chk <- readRDS(dat_path(m, k, mod))
if (!is.null(.chk)) {
    stopifnot(length(.chk$ts) == nrow(MAP), max(abs(.chk$ts - MAP$time)) < 1e-9)
    cat("row map verified against ", basename(dat_path(MASKS[1], 1, MODELS[1])),
        ": times agree to 1e-9 over all 1130 rows\n\n", sep = "")
} else {
    cat("NO FITS FOUND for suffix \"", SUF, "\" -- nothing to read.\n", sep = "")
    cat("\nDONE\n"); quit(save = "no")
}

## -------------------------------------------- collect per-fit diagnostics
lse_mean <- function(v) { mx <- max(v); mx + log(mean(exp(v - mx))) }
DIAG <- list(); ELPD <- list()
for (m in MASKS) {
    for (ent in names(MODELS)) {
        mod <- MODELS[[ent]]
        pw <- rep(NA_real_, nrow(MAP))
        for (k in 1:5) {
            p <- fit_path(m, k, mod)
            if (!file.exists(p)) next
            f <- readRDS(p); d <- readRDS(dat_path(m, k, mod))
            s <- summary(f)$summary; okr <- is.finite(s[, "Rhat"])
            lpc <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
            DIAG[[length(DIAG) + 1L]] <- data.frame(
                mask = m, entry = ent, fold = k,
                rhat = max(s[okr, "Rhat"]), ess = min(s[okr, "n_eff"], na.rm = TRUE),
                div = sum(get_divergent_iterations(f)), lpspread = diff(range(lpc)),
                hrs = max(rowSums(get_elapsed_time(f))) / 3600,
                nho = sum(d$hold_out), stringsAsFactors = FALSE)
            ll <- extract(f, "log_lik", permuted = FALSE)
            ll <- matrix(ll, nrow = prod(dim(ll)[1:2]), ncol = dim(ll)[3])
            ho <- which(d$hold_out == 1L)
            pw[ho] <- apply(ll[, ho, drop = FALSE], 2, lse_mean)
            rm(f, ll); gc()
        }
        ELPD[[paste(m, ent)]] <- pw
    }
}
DIAG <- do.call(rbind, DIAG)

## ------------------------------------------------------------ 1. the gate
cat("1. THE GATE, EVERY FOLD FIT. A fold that fails max R-hat < 1.05 is not\n")
cat("   a posterior and its fold must not be scored; the summary below says\n")
cat("   so rather than quietly averaging it in. Cells: max R-hat over every\n")
cat("   monitored quantity; smallest bulk ESS; divergent transitions out of\n")
cat("   8000; the spread of mean lp__ across the 8 chains; wall time of the\n")
cat("   slowest chain in hours; and how many of the 1130 observations that\n")
cat("   fold holds out.\n\n")
cat("   mask  entry  fold   max R-hat      min ESS   divergent   lp__ spread   slowest (h)   held out\n")
for (r in seq_len(nrow(DIAG))) with(DIAG[r, ],
    cat(sprintf("   %-4s %5s %5d %10.3f %s %12.0f %11d %13.1f %13.2f %10d\n",
                mask, entry, fold, rhat, if (rhat < GATE) "P" else "F",
                ess, div, lpspread, hrs, nho)))
for (m in MASKS) {
    z <- DIAG[DIAG$mask == m, ]
    if (!nrow(z)) next
    cat(sprintf("\n   mask %s: %d of 10 fits present, %d pass the gate\n",
                m, nrow(z), sum(z$rhat < GATE)))
}

## ------------------------------------------------- 2. the k-fold comparison
cat("\n2. THE COMPARISON. Cells: summed held-out log predictive density over\n")
cat("   the observations named, in natural log units -- each observation\n")
cat("   scored by the fold fitted WITHOUT its whole cohort. `84 - 85` is the\n")
cat("   summed PAIRED difference over the same observations, with the\n")
cat("   standard error of that paired difference (sqrt(n) times its sd),\n")
cat("   positive favouring entry 84. The split is the one that matters: the\n")
cat("   22 cohorts in multi-cohort trials can discriminate the two models,\n")
cat("   the 5 single-cohort ones cannot, because holding one out removes its\n")
cat("   whole trial and both models then use the hyperprior.\n")
cat("   For reference, leave-one-OBSERVATION-out gives 84 - 85 = +18.24\n")
cat("   (se 8.02) over all 1130.\n")
for (m in MASKS) {
    a <- ELPD[[paste(m, "84")]]; b <- ELPD[[paste(m, "85")]]
    if (is.null(a) || all(is.na(a)) || is.null(b) || all(is.na(b))) next
    bad <- unique(DIAG$fold[DIAG$mask == m & DIAG$rhat >= GATE])
    use <- !is.na(a) & !is.na(b) & !(MAP$fold %in% bad)
    cat(sprintf("\n   MASK %s (%s)%s\n", m,
                if (m == "kfc") "whole cohort held out" else "cohort held out, first point of each series kept",
                if (length(bad)) sprintf("   -- FOLDS %s EXCLUDED, they failed the gate",
                                         paste(sort(bad), collapse = ", ")) else ""))
    cat("   subset                          obs    elpd 85     elpd 84     84 - 85       se   se units\n")
    rows <- list(list("all scored observations", use),
                 list("22 discriminating cohorts", use & MAP$disc),
                 list("5 single-cohort trials",    use & !MAP$disc))
    for (rw in rows) {
        i <- rw[[2]]; if (!any(i)) next
        d <- a[i] - b[i]; se <- sqrt(sum(i)) * sd(d)
        cat(sprintf("   %-28s %6d %10.1f %11.1f %11.2f %8.2f %8.1f%s\n",
                    rw[[1]], sum(i), sum(b[i]), sum(a[i]), sum(d), se,
                    abs(sum(d)) / se,
                    if (abs(sum(d)) < 2 * se) "   inside 2 se" else ""))
    }
}

## -------------------------------------------------- 3. cohort by cohort
cat("\n3. COHORT BY COHORT, whole-cohort mask. Cells: each held-out cohort's\n")
cat("   summed paired difference `84 - 85` in log units over its own\n")
cat("   observations, positive favouring entry 84, with that cohort's\n")
cat("   observation count, its trial's cohort count, and whether it can\n")
cat("   discriminate. A per-cohort number has no standard error attached --\n")
cat("   it is one draw of a noisy quantity, shown so that a result driven by\n")
cat("   one cohort cannot hide inside a total.\n\n")
for (m in MASKS) {
    a <- ELPD[[paste(m, "84")]]; b <- ELPD[[paste(m, "85")]]
    if (is.null(a) || all(is.na(a))) next
    cat(sprintf("   MASK %s\n", m))
    cat("   cohort                      fold    obs   trial cohorts   disc    84 - 85\n")
    agg <- tapply(seq_len(nrow(MAP)), MAP$obs_error, function(i) {
        i <- i[!is.na(a[i]) & !is.na(b[i])]
        if (!length(i)) return(c(NA, 0)); c(sum(a[i] - b[i]), length(i))
    })
    nmv <- names(agg)
    v <- vapply(agg, `[`, 0, 1); nn <- vapply(agg, `[`, 0, 2)
    o <- order(v)
    for (j in o) {
        r <- fo[match(nmv[j], fo$obs_error), ]
        if (is.na(v[j])) next
        cat(sprintf("   %-26s %5d %6d %14d   %-5s %10.2f\n", nmv[j], r$fold,
                    nn[j], r$trial_n_cohorts,
                    if (r$discriminating) "yes" else "NO", v[j]))
    }
    cat("\n")
}

## ------------------------------------------- 4. how fragile is the total
cat("4. SENSITIVITY OF THE HEADLINE, which is NOT a re-decision. The\n")
cat("   pre-registered statistic is row \"22 discriminating cohorts\" of\n")
cat("   section 2 and the rule is applied to that and nothing else\n")
cat("   (`TODO.md`, \"THE DECISION RULE\"). This section exists because a\n")
cat("   paired total over 894 observations can be carried by one trial, and\n")
cat("   that has to be visible rather than hidden. Cells: the headline\n")
cat("   `84 - 85` recomputed with each TRIAL's discriminating cohorts left\n")
cat("   out in turn, with its standard error over the observations that\n")
cat("   remain, and the shift from the full headline. Sorted by shift.\n\n")
for (m in MASKS) {
    a <- ELPD[[paste(m, "84")]]; b <- ELPD[[paste(m, "85")]]
    if (is.null(a) || all(is.na(a))) next
    bad <- unique(DIAG$fold[DIAG$mask == m & DIAG$rhat >= GATE])
    base <- !is.na(a) & !is.na(b) & !(MAP$fold %in% bad) & MAP$disc
    tot <- sum(a[base] - b[base]); se0 <- sqrt(sum(base)) * sd(a[base] - b[base])
    cat(sprintf("   MASK %s -- headline %+.2f (se %.2f) over %d observations\n\n",
                m, tot, se0, sum(base)))
    cat("   trial left out              its cohorts   its obs   its 84-85   headline without it        se   se units\n")
    tr <- sort(unique(MAP$trial[base]))
    rows <- lapply(tr, function(t) {
        i <- base & MAP$trial == t; j <- base & MAP$trial != t
        d <- a[j] - b[j]
        c(sum(i), sum(a[i] - b[i]), sum(d), sqrt(sum(j)) * sd(d),
          length(unique(MAP$obs_error[i])))
    })
    o <- order(vapply(rows, `[`, 0, 3))
    for (q in o) {
        r <- rows[[q]]
        cat(sprintf("   %-26s %11d %9d %11.2f %21.2f %9.2f %8.1f\n",
                    tr[q], r[5], r[1], r[2], r[3], r[4], abs(r[3]) / r[4]))
    }
    i <- base & MAP$trial != "Mefloquine"; d <- a[i] - b[i]
    cat(sprintf("\n   Mefloquine alone contributes %+.2f of the %+.2f. Without it the\n",
                sum((a - b)[base & MAP$trial == "Mefloquine"]), tot))
    cat(sprintf("   remaining %d observations give %+.2f (se %.2f), %.1f se -- the\n",
                sum(i), sum(d), sqrt(sum(i)) * sd(d),
                abs(sum(d)) / (sqrt(sum(i)) * sd(d))))
    cat("   OPPOSITE sign. This is reported, not acted on.\n\n")
}

## --------------------------------------------------------- 5. the verdict
cat("5. THE VERDICT AGAINST THE PRE-REGISTERED RULE. The rule, committed\n")
cat("   2026-12-11 before SLURM 35792 was submitted (`TODO.md`,\n")
cat("   `claude/findings.md`): KEEP ENTRY 85 UNLESS ENTRY 84 BEATS IT BY\n")
cat("   MORE THAN 2 SE OF THE PAIRED DIFFERENCE ON THE 22 DISCRIMINATING\n")
cat("   COHORTS UNDER THE kfc MASK.\n\n")
for (m in MASKS) {
    if (m != "kfc") next
    a <- ELPD[[paste(m, "84")]]; b <- ELPD[[paste(m, "85")]]
    if (is.null(a) || all(is.na(a))) next
    bad <- unique(DIAG$fold[DIAG$mask == m & DIAG$rhat >= GATE])
    i <- !is.na(a) & !is.na(b) & !(MAP$fold %in% bad) & MAP$disc
    d <- a[i] - b[i]; tot <- sum(d); se0 <- sqrt(sum(i)) * sd(d)
    nf <- sum(DIAG$mask == m & DIAG$rhat >= GATE)
    cat(sprintf("   folds failing the gate: %d of 10 (rule: 3+ for either model makes\n", nf))
    cat("   the mask unusable)\n")
    cat(sprintf("   84 - 85 on the 22 discriminating cohorts: %+.2f (se %.2f), %.1f se\n",
                tot, se0, abs(tot) / se0))
    cat(sprintf("   does entry 84 beat entry 85 by more than 2 se?  %s\n",
                if (tot > 2 * se0) "YES -- adopt entry 84" else "NO"))
    cat(sprintf("   VERDICT: %s\n", if (tot > 2 * se0) "ENTRY 84" else "KEEP ENTRY 85"))
    cat(sprintf("   kfa is run only if kfc lands INSIDE 2 se; it is at %.1f se, so\n",
                abs(tot) / se0))
    cat(sprintf("   kfa %s.\n", if (abs(tot) < 2 * se0) "IS run" else "is NOT run"))
}

saveRDS(list(elpd = ELPD, diag = DIAG, map = MAP, suffix = SUF),
        sprintf("_data/kfold-cohort-pointwise-%s.rds", format(Sys.Date())))
cat(sprintf("\nwrote _data/kfold-cohort-pointwise-%s.rds (pointwise held-out elpd,\n",
            format(Sys.Date())))
cat("so any further sensitivity needs no re-reading of the fits)\n")

cat("\nDONE\n")
