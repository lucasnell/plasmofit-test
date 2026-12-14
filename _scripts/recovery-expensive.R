## THE EXPENSIVE ARM of the recovery test: OUR model fitted to the Pak
## generator's data. 2026-12-06 (Lucas: "1 - c", "2 - 78", "3 - full
## model", "4 - no", "12 is fine").
##
## THE QUESTION, and it is the project's own goal. The cheap arm shows what
## the CURRENT methods do on data from a known truth. It says nothing about
## whether we are better. This arm fits entry 78's model to the SAME
## datasets -- byte-identical, built by `_scripts/recovery-gen.R`, already
## run through the current methods by
## `_scripts/recovery-cheap-matched.R` -- so the two arms differ in the
## method and in nothing else.
##
## THE TRUTHS, the decisive pair: 38.8 h (Wockner et al.'s estimate) and
## 41.4 h (ours). Generator, inoculum and noise: see `recovery-gen.R`.
##
## THE FIT: entry 78 exactly -- `pooled_both` (one R, one cycle_length),
## per-series hierarchical `log10_total0` over all 177 series, shared Beta
## start on [0, 24 h] with `start_shape_cap` 14, 13 trial error groups,
## `n_c` 768, adapt_delta 0.99, max_treedepth 12, 8 pinned chains,
## 700 warmup + 1000 draws -- WITH ONE DELIBERATE CHANGE.
##
## THE PRIOR (Lucas, 2026-12-06: "make the default prior the wide one given
## previous simulation results"). The production prior is logit-normal with
## `cl_prior_center` 48 h and `sd_logit_cl` 1. The previous simulation
## results say two things about it. First, its 48 h CENTRE is the largest
## single bias source in the single-unit study. Second, widening it at that
## centre barely matters: the `-pwide` arm (`sd_logit_cl` 1.49) moved the
## estimate by +0.04 to -0.41 h, and `findings.md` concludes "the prior's
## centre, not its width, carried the truth-centred arm's shift". So
## widening alone would not remove the thing the simulations indicted.
##
## The default here is therefore the NEAR-FLAT prior: `mean_logit_cl` 0 and
## `sd_logit_cl` 1.7, which the 2026-10-26 analysis found to be within
## 1.20x of flat over 35.5-49.5 h with no package change
## (`_data/unitsim-read-flatprior-shapes-2026-10-26.txt`). Its implied
## centre is 42.5 h, the midpoint of the [35, 50] bounds, which is ABOVE
## both truths -- so a fit that learned nothing would read as biased LONG
## by 3.7 h and 1.1 h, and the prior cannot flatter the result. Section 0
## verifies the flatness numerically rather than trusting the note.
##
## `RECOV_PRIOR=wide48` selects the other reading of "wide" -- the 48 h
## centre with `sd_logit_cl` 1.49, the single-unit study's `-pwide` arm --
## and `RECOV_PRIOR=prod` the production prior, for a sensitivity arm.
##
## TASK LAYOUT (Lucas: write output as each replicate finishes, and
## alternate the truths). One array task = ONE replicate of ONE truth, so
## its outputs are written when it finishes and nothing waits on the rest.
## `recovery-gen.R`'s `task_cell()` interleaves: odd tasks are truth 1,
## even tasks truth 2, so after any even number of completions the two
## truths have equal replicate counts. Each finishing task also APPENDS one
## line to `_data/recovery-expensive-progress.txt`, so progress can be read
## with `cat` without loading anything.
##
## MODES, matching `_scripts/wockner-fit.R` so the pinned driver can run it:
##   chain  (default) one chain, `WOCKFIT_CHAIN` = k
##   merge  merge this task's chains, write the fit, the summary and the
##          progress line
##   check  build one task's data and print the checks; no sampling
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   SLURM_ARRAY_TASK_ID=1 WOCKFIT_MODE=check Rscript --vanilla \
##       _scripts/recovery-expensive.R

## `_scripts/wockner-fit-pinned.sh` sets --chdir to _data/, and
## `wockner-fit.R` is written for that (it reads "wockner-cleaned.csv" and
## writes "wock-fit-*.rds" with no directory). This script keeps every path
## REPO-ROOT-relative instead, because the cheap arm runs from the root and
## the two must source the same generator by the same path. Normalise first.
if (!file.exists("_scripts/recovery-gen.R") &&
    file.exists("../_scripts/recovery-gen.R")) setwd("..")
stopifnot(file.exists("_scripts/recovery-gen.R"),
          file.exists("_data/wockner-cleaned.csv"))

LIB <- Sys.getenv("WOCKFIT_LIB", "")
.libPaths(if (nzchar(LIB)) c(LIB, .libPaths()) else
          "/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(plasmofit); library(rstan)})
options(width = 170)

MODE   <- Sys.getenv("WOCKFIT_MODE", "chain")
NTHR   <- as.integer(Sys.getenv("WOCKFIT_THREADS", "4"))
rstan_options(threads_per_chain = NTHR)
N_CHAINS <- as.integer(Sys.getenv("WOCKFIT_CHAINS", "8"))
WARMUP <- 700L; ITER <- 1000L + WARMUP
SEED0  <- 20261206L
OUT    <- "_data/recovery/"
dir.create(OUT, showWarnings = FALSE)
PROG   <- "_data/recovery-expensive-progress.txt"

source("_scripts/simgen-pak.R", local = TRUE)
source("_scripts/recovery-gen.R", local = TRUE)

PRIOR <- Sys.getenv("RECOV_PRIOR", "flat")
stopifnot(PRIOR %in% c("flat", "wide48", "prod"))
prior_args <- switch(PRIOR,
    flat   = list(mean_logit_cl = 0,  sd_logit_cl = 1.7),
    wide48 = list(cl_prior_center = 48, sd_logit_cl = 1.49),
    prod   = list(cl_prior_center = 48, sd_logit_cl = 1))

TASK <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
cell <- task_cell(TASK)
## The TOKEN carries the init scheme, so an interior-init rerun writes to
## NEW names and cannot overwrite the random-init run already on disk. The
## untagged names belong to the first run, which the 2026-12-07 diagnostic
## read is built from.
## RECOV_INIT:
##   random     Stan's default uniform(-2, 2) on the unconstrained scale.
##   interior   the 2026-12-07 attempt: `start_alpha` and `start_beta` put
##              in the interval every real-data fit occupies. **It does not
##              work** -- chains that start there migrate to the boundary
##              during warmup anyway (`findings.md`, "CORRECTED 2026-12-07").
##              Kept because it documents what was tried.
##   validated  (2026-12-14) the whole parameter vector from
##              `_data/recovery/init-<model>.rds`, jittered per chain by
##              `_scripts/make-init-fn.R` -- the SAME machinery that took
##              entries 83 and 84 from max R-hat 9.552 and 20.956 to 1.038
##              and 1.037 with zero divergences.
##
## WHY `validated` IS NOT `interior` AGAIN. They answer different failures.
## `interior` was aimed at entry 78's boundary MODE -- `start_a` pressed to
## its lower limit of 1, settled, ZERO divergences -- and a mode is not
## something an init can avoid. The entry-85 pilot fails differently: 7 of
## 8 chains agree to 1.1 lp units with zero divergences, and the eighth
## sits 242 units down at a mean start of 23.5 h on a 24 h window with 970
## of 1000 divergences. That is a chain that FELL OFF the model, which is
## the signature entries 83 and 84 showed before their reseed and which the
## validated init cured. It would be falsified by a reseeded pilot still
## losing a chain to the high-mean end.
INIT <- Sys.getenv("RECOV_INIT", "random")
stopifnot(INIT %in% c("random", "interior", "validated"))

## RECOV_MODEL picks WHICH MODEL is fitted to the simulated data, added
## 2026-12-13 after the cohort k-fold made entry 85 the model (SLURM 35792;
## `claude/findings.md`, "The cohort-level k-fold: ENTRY 85 IS KEPT").
##
##   start1   entry 78's: `start_dist` 1, one shared Beta start with
##            `start_alpha >= 1`. Everything already on disk is this.
##   start13  entry 85's: `start_dist` 5, the start LOCATION hierarchical
##            over `grp_start = "trial"` (13 groups) and `start_alpha`
##            FREE BELOW 1.
##
## WHY IT MIGHT FIX WHAT INTERIOR INITS DID NOT. The gate failure here is a
## second mode at the start family's LOWER BOUNDARY -- `start_a` pressed to
## its limit of 1, a near-uniform inoculum, ~47.8 h and `R` ~34 against a
## true 15.8, 750 log units down (`findings.md`, "CORRECTED 2026-12-07: the
## gate failure is a boundary MODE, not an initialisation basin"). Entry
## 85's `start_dist` 5 DROPS that bound, so the boundary the attractor sits
## on does not exist in this parameterisation. Whether the sampler then
## flows back to the good region is an empirical question, which is what
## the one-replicate pilot is for -- not something to assume by running all
## 16 tasks.
##
## WHAT IS MISSPECIFIED EITHER WAY, and must be said in any write-up: the
## generator gives every simulated subject the SAME start, Beta(1.0510,
## 3.1890) on [0, 24 h], so the TRUE `sigma_start_m` is ZERO and entry 85
## is richer than the truth. The model is non-centred in `z_start_m`, which
## is the parameterisation that handles a variance at zero, but a
## hierarchical sd with a true value of 0 is still the harder case.
MODEL <- Sys.getenv("RECOV_MODEL", "start1")
stopifnot(MODEL %in% c("start1", "start13"))

## The TOKEN carries the model as well as the init scheme, so nothing
## written here can overwrite the entry-78 run already on disk.
TOK  <- sprintf("%s-%s%s%s", cell_token(cell), PRIOR,
                switch(INIT, interior = "-init", validated = "-vinit", ""),
                if (MODEL == "start13") "-m85" else "")
fit_path   <- sprintf("%sfit-%s.rds", OUT, TOK)
data_path  <- sprintf("%sdata-%s.rds", OUT, TOK)
sum_path   <- sprintf("%ssum-%s.rds", OUT, TOK)
chain_path <- function(k) sprintf("%schain-%s-c%d.rds", OUT, TOK, k)

build <- function() {
    gd <- gen_data(cell$cl, cell$rep, cell$gen_nc)
    d <- do.call(archer_stan_data,
                 c(list(data = gd$d, series = "id", time = "time",
                        abundance = "para", grp_init = "inoc",
                        grp_R = "trial", grp_cl = "trial", grp_sd = "trial",
                        grp_t0 = "id", sd_log10_total0 = 1, n_c = 768L,
                        start_window = 24,
                        start_shape_cap = 14, center_cl = 0L,
                        anchor_log10_total0 = rep(0, 177), sd_bs_total0 = 1,
                        calc_log_lik = 1L),
                   if (MODEL == "start13")
                       list(start_dist = 5L, grp_start = "trial")
                   else list(start_dist = 1L),
                   prior_args))
    stopifnot(d$n_total_obs == 1130L, d$n_ts == 177L, d$n_grp_sd == 13L,
              d$n_grp_t0 == 177L, d$n_c == 768L,
              d$start_dist == if (MODEL == "start13") 5L else 1L,
              d$n_grp_start == if (MODEL == "start13") 13L else d$n_grp_init)
    list(d = d, gd = gd)
}

cat(sprintf("recovery-expensive: arm %s, task %d -> truth %.1f h, gen n_c %d, fit n_c 768, replicate %d, prior %s, init %s, model %s\n",
            cell$arm, TASK, cell$cl, cell$gen_nc, cell$rep, PRIOR, INIT, MODEL))

if (MODE == "check") {
    b <- build(); d <- b$d
    cat(sprintf("  %d series, %d observations; groups init/R/cl/sd/t0: %d/%d/%d/%d/%d\n",
                d$n_ts, d$n_total_obs, d$n_grp_init, d$n_grp_R, d$n_grp_cl,
                d$n_grp_sd, d$n_grp_t0))
    cat(sprintf("  simulated para: %.3g to %.3g per mL, median %.1f (data: 1.0 to 109759, median 531.5)\n",
                min(b$gd$d$para), max(b$gd$d$para), median(b$gd$d$para)))
    cat("\n0. IS THE PRIOR FLAT? The density of cycle_length implied by the\n")
    cat("   logit-normal on logit((cl - 35) / 15), evaluated on a grid and\n")
    cat("   divided by its own mean, so a value of 1 everywhere is flat.\n")
    cat("   Cells: the ratio at each cycle length, and the largest ratio of\n")
    cat("   max to min over 35.5-49.5 h.\n\n")
    gr <- seq(35.5, 49.5, by = 1)
    z <- (gr - 35) / 15
    dens <- dnorm(qlogis(z), d$mean_logit_cl, d$sd_logit_cl) / (15 * z * (1 - z))
    rel <- dens / mean(dens)
    cat("   cl (h) "); cat(sprintf("%7.1f", gr), sep = ""); cat("\n")
    cat("   rel    "); cat(sprintf("%7.2f", rel), sep = ""); cat("\n")
    cat(sprintf("\n   max/min over the grid: %.3f   (prior %s: mean_logit_cl %.4f, sd %.3f)\n",
                max(rel) / min(rel), PRIOR, d$mean_logit_cl, d$sd_logit_cl))
    cat(sprintf("   implied prior centre %.2f h; the two truths are %s\n",
                35 + 15 * plogis(d$mean_logit_cl),
                paste(TRUTHS, collapse = " and ")))
    f <- suppressWarnings(rstan::sampling(
        plasmofit:::stanmodels[["archer_fit_pooled_both"]], data = d, chains = 1,
        iter = 1, refresh = 0, seed = 1, algorithm = "Fixed_param"))
    cat(sprintf("\n   Stan accepts the data; free parameters %d (entry 78 has 196)\n",
                rstan::get_num_upars(f)))
    quit(save = "no")
}

if (MODE == "chain") {
    k <- as.integer(Sys.getenv("WOCKFIT_CHAIN", "1"))
    stopifnot(k >= 1L, k <= N_CHAINS)
    if (file.exists(chain_path(k))) { cat("  chain", k, "exists; skipping\n"); quit(save = "no") }
    b <- build()
    ## RECOV_INIT=interior (added 2026-12-07). The first run failed the gate
    ## in 13 of 14 finished fits, and the per-chain picture is unambiguous:
    ## the off chains sit ~750 log units below the rest at a near-UNIFORM
    ## start (start_a ~1.007, start_b ~1.25, both at their lower bound of 1)
    ## with cycle_length ~47.8 h and R ~32 against a true ~15. That is the
    ## boundary attractor entry 81 hit at n_c 1536. At 750 units it is not a
    ## competing explanation of the data; it is a basin some chains
    ## initialise into and never leave, since Stan's default init is
    ## uniform(-2, 2) on the unconstrained scale and that reaches the bound.
    ##
    ## The fix initialises the two SHARED start shapes in the interior and
    ## leaves every other parameter to Stan. The interval is where every
    ## real-data fit in this family sits (start_a 1.03-1.17, start_b
    ## 2.5-4.8 in entries 75, 78, 80 and 82), it is the SAME at both truths
    ## so it cannot bias the truth comparison, the chains stay dispersed
    ## within it, and it does not touch cycle_length, the quantity being
    ## recovered.
    ini <- "random"
    if (INIT == "validated") {
        ipath <- sprintf("%sinit-%s.rds", OUT, MODEL)
        if (!file.exists(ipath)) stop("validated init not found: ", ipath)
        source("_scripts/make-init-fn.R", local = TRUE)
        iz <- readRDS(ipath)
        cat(sprintf("  validated init from %s (chain 1 exactly there; log_prob %.2f)\n",
                    basename(ipath), if (is.null(iz$lp)) NA_real_ else iz$lp))
        ini <- list(jitter_init(iz$init, k, SEED0 + TASK, b$d$start_dist,
                                b$d$start_shape_cap, b$d$delay_max))
    }
    if (INIT == "interior") {
        set.seed(SEED0 + 1000L * TASK + k)
        ini <- list(list(start_alpha = array(runif(1, 1.10, 1.60), 1),
                         start_beta  = array(runif(1, 2.20, 4.60), 1)))
    }
    f <- archer_fit(b$d, model = "pooled_both", chains = 1L, iter = ITER,
                    warmup = WARMUP, seed = SEED0 + TASK, chain_id = k,
                    init = ini,
                    control = list(adapt_delta = 0.99, max_treedepth = 12))
    saveRDS(list(fit = f, d = b$d, cell = cell, chain = k, prior = PRIOR,
                 truth = cell$cl), chain_path(k))
    cat("  chain", k, "written\n")
    quit(save = "no")
}

if (MODE == "merge") {
    paths <- vapply(seq_len(N_CHAINS), chain_path, character(1))
    stopifnot(all(file.exists(paths)))
    parts <- lapply(paths, readRDS)
    for (p in parts) stopifnot(identical(p$d, parts[[1]]$d))
    f <- rstan::sflist2stanfit(lapply(parts, `[[`, "fit"))
    d <- parts[[1]]$d
    saveRDS(f, fit_path); saveRDS(d, data_path)

    s <- rstan::summary(f)$summary
    rh <- s[is.finite(s[, "Rhat"]), "Rhat"]
    cl <- as.vector(rstan::extract(f, "cycle_length", permuted = FALSE)[, , 1])
    RR <- as.vector(rstan::extract(f, "R", permuted = FALSE))
    sp <- rstan::get_sampler_params(f, inc_warmup = FALSE)
    et <- rstan::get_elapsed_time(f)
    lp <- apply(rstan::extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    row <- data.frame(
        task = TASK, arm = cell$arm, truth = cell$cl, gen_nc = cell$gen_nc,
        rep = cell$rep, prior = PRIOR, init = INIT,
        max_rhat = max(rh), min_neff = min(s[is.finite(s[, "n_eff"]), "n_eff"]),
        divergent = sum(unlist(lapply(sp, \(x) x[, "divergent__"]))),
        lp_spread = diff(range(lp)),
        cl_mean = mean(cl), cl_sd = sd(cl),
        cl_lo = unname(quantile(cl, 0.025)), cl_hi = unname(quantile(cl, 0.975)),
        bias = mean(cl) - cell$cl,
        covers = as.integer(quantile(cl, 0.025) <= cell$cl &&
                            cell$cl <= quantile(cl, 0.975)),
        R_mean = mean(RR), wall_h = max(rowSums(et)) / 3600,
        stringsAsFactors = FALSE)
    saveRDS(row, sum_path)

    ## one human-readable line per finished replicate, appended immediately
    line <- sprintf("%s  %-4s task %2d  truth %5.1f  gen_nc %4d  rep %2d  %s/%s  cl %7.3f [%7.3f, %7.3f]  bias %+6.3f  cover %d  Rhat %6.3f  div %4d  %5.2f h",
                    format(Sys.time(), "%Y-%m-%d %H:%M"), cell$arm, TASK, cell$cl,
                    cell$gen_nc, cell$rep, PRIOR, INIT, row$cl_mean, row$cl_lo,
                    row$cl_hi, row$bias, row$covers, row$max_rhat, row$divergent,
                    row$wall_h)
    cat(line, "\n", sep = "", file = PROG, append = TRUE)
    cat(line, "\n")
    quit(save = "no")
}

stop("unknown WOCKFIT_MODE: ", MODE)
