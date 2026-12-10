## INITIAL VALUES FOR THE ENTRY 83/84/85 RESEEDS. 2026-12-09, Lucas: "build
## the trial-level rung and submit all three".
##
## WHY. Entries 83 and 84 failed the gate because 1 chain of 8 and 2 of 8
## left the model entirely -- 110 to 719 `lp__` units below the rest with
## 980-1000 of 1000 divergences, at `start_a` 78 and 29, which put the whole
## inoculum at the OLD end of the window. The retained chains agreed to
## within 1.4 and 2.4 `lp__` units and would have passed at 1.027 and 1.047
## (`_scripts/diagnose-83-84.R`). So the reseed starts every chain inside
## the region those chains occupied.
##
## WHAT THIS BUYS AND WHAT IT DOES NOT. It should stop chains falling into
## the divergence trap, which is a geometry problem and not a rival mode.
## It CANNOT establish that no other mode exists: chains that start together
## and stay together make R-hat a weaker statement than chains dispersed
## over the prior. That limitation has to travel with any result from the
## reseeds. The jitter is therefore deliberately wide -- `mu_start_m` by
## 0.30 on the logit scale, which moves the mean starting age by roughly a
## factor 1.3 either way, and `start_beta` by 0.30 -- so the chains are not
## starting from one point.
##
## WHERE THE NUMBERS COME FROM. The good-mode posterior mean of the matching
## fit, on the constrained scale, which is a valid point because every
## bounded parameter's mean lies inside its bounds. Entry 85 is new and has
## no fit, so its 13 `z_start_m` are entry 84's 27 averaged within trial,
## and everything else is entry 84's.
##
## The template comes from rstan::get_inits() on a one-iteration handle
## built on the config's OWN data list, so the names, the shapes and the
## zero-sized declarations are exactly what the model wants.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/make-init-83-85.R \
##       > _data/make-init-83-85-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(plasmofit); library(rstan); library(readr); library(dplyr)
})
rstan_options(threads_per_chain = 1L)
options(width = 150)
LPGAP <- 20; WIN <- 24

cat("INITIAL VALUES FOR THE 83/84/85 RESEEDS\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/make-init-83-85.R\n", sep = "")
cat(strrep("=", 140), "\n\n")

paras_df <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = paste(interaction(trial, inoc_size, drop = TRUE)),
           obs_error = paste(interaction(trial, cohort, drop = TRUE)),
           one = "all")
src <- readLines("_scripts/wockner-fit.R")
i <- grep("^CONFIGS <- list\\(", src); j <- grep("^\\)$", src); j <- min(j[j > i])
CONFIGS <- eval(parse(text = paste(src[i:j], collapse = "\n")))
build <- function(nm) do.call(archer_stan_data,
    modifyList(list(data = paras_df, series = "id", time = "time",
                    abundance = "para", grp_init = "inoc", grp_R = "trial",
                    grp_cl = "trial", grp_sd = "obs_error", calc_log_lik = 0L),
               CONFIGS[[nm]]$data))
handle <- function(d) suppressWarnings(rstan::sampling(
    plasmofit:::stanmodels[["archer_fit_pooled_both"]], data = d, chains = 1,
    iter = 2, warmup = 1, refresh = 0, seed = 1, algorithm = "Fixed_param"))
goodchains <- function(f) {
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    which(lp >= max(lp) - LPGAP)
}
## good-mode posterior mean of every parameter the source fit carries
good_means <- function(f) {
    g <- goodchains(f)
    out <- list()
    for (p in f@model_pars) {
        dm <- f@par_dims[[p]]
        if (is.null(dm) || prod(dm) == 0 || p %in% c("lp__", "log_lik")) next
        a <- extract(f, p, permuted = FALSE)[, g, , drop = FALSE]
        out[[p]] <- apply(a, 3, mean)
    }
    out
}

SRC <- c(pb_start1_sd13_nc768  = "pb_start1_sd13_nc768",
         pb_start27_sd13_nc768 = "pb_start27_sd13_nc768",
         pb_start13_sd13_nc768 = "pb_start27_sd13_nc768")  # 85 borrows 84's

cat("1. WHAT EACH INIT IS BUILT FROM. Cells: the config being initialised;\n")
cat("   the fit its values come from; how many of that fit's 8 chains were\n")
cat("   inside 20 lp units of the best; and the number of start groups the\n")
cat("   target config has.\n\n")
cat("   config                       source fit                   chains   groups\n")
FITS <- list()
for (nm in names(SRC)) {
    sf <- SRC[[nm]]
    if (is.null(FITS[[sf]]))
        FITS[[sf]] <- readRDS(sprintf("_data/wock-fit-%s-pinned.rds", sf))
    d <- build(nm)
    cat(sprintf("   %-28s %-28s %6d %8d\n", nm, sf,
                length(goodchains(FITS[[sf]])), d$n_grp_start))
}

cat("\n2. THE INITS. Cells: the config; log_prob at the init point, which\n")
cat("   must be finite; the largest absolute gradient component there, a\n")
cat("   blown-up value meaning the point is on a cliff; and the start the\n")
cat("   init implies -- start_beta, the overall mean starting age in hours\n")
cat("   from mu_start_m, and the sd in hours of the group means. Entry 78\n")
cat("   fits a mean of 5.97 h; entry 83's good mode 3.44 h and entry 84's\n")
cat("   6.67 h.\n\n")
cat("   config                       log_prob     max |grad|   start_beta   mean age (h)   sd of group means (h)\n")
for (nm in names(SRC)) {
    d <- build(nm); h <- handle(d)
    x <- rstan::get_inits(h)[[1]]
    gm <- good_means(FITS[[SRC[[nm]]]])
    skipped <- character()
    for (p in names(x)) {
        if (!length(x[[p]])) next
        v <- gm[[p]]
        if (is.null(v)) next
        if (length(v) == length(x[[p]])) {
            x[[p]][] <- v
        } else if (p != "z_start_m") {
            ## a TRANSFORMED parameter whose length follows the grouping --
            ## start_a, start_b, start_m, start_mean_h. Stan recomputes
            ## these from the parameter block, and rstan ignores them in an
            ## init list, so a stale value is harmless. Recorded, not fixed.
            skipped <<- c(skipped, p)
        } else {
            ## 27 cohort values -> 13 trial values, averaged within trial
            lv <- attr(readRDS("_data/wock-data-pb_start27_sd13_nc768-pinned.rds"),
                       "levels")[["obs_error"]]
            tr <- sub("[.][^.]*$", "", lv)
            tgt <- attr(d, "levels")[["trial"]]
            agg <- tapply(v, tr, mean)
            stopifnot(all(tgt %in% names(agg)), length(tgt) == length(x[[p]]))
            x[[p]][] <- as.numeric(agg[tgt])
        }
    }
    if (length(skipped))
        cat(sprintf("   (%s: transformed parameters left at the handle's own values: %s)\n",
                    nm, paste(unique(skipped), collapse = ", ")))
    u <- rstan::unconstrain_pars(h, x)
    lp <- rstan::log_prob(h, u); gr <- rstan::grad_log_prob(h, u)
    mu <- if (length(x$mu_start_m)) x$mu_start_m[1] else NA_real_
    sdh <- if (length(x$z_start_m))
        sd(WIN * plogis(mu + x$sigma_start_m[1] * x$z_start_m)) else 0
    cat(sprintf("   %-28s %11.1f %14.3g %12.4f %14.3f %23.3f\n",
                nm, lp, max(abs(gr)), x$start_beta[1], WIN * plogis(mu), sdh))
    stopifnot(is.finite(lp), all(is.finite(gr)))
    write_rds(list(init = x, ll = lp, source = SRC[[nm]],
                   made = Sys.time()), sprintf("_data/init-%s.rds", nm))
    rm(h); gc(FALSE)
}

cat("\n3. EVERY CHAIN'S INIT VALIDATES, NOT JUST CHAIN 1'S. This is the\n")
cat("   check that was missing on 2026-12-09 and cost all three tasks of\n")
cat("   SLURM 35763: chain 1 is returned unjittered, so a validator that\n")
cat("   only looked at the init POINT passed while chains 2-8 died at\n")
cat("   \"dims declared=(); dims found=(1)\" for logit_R. The jitter now\n")
cat("   lives in `_scripts/make-init-fn.R`, which the driver sources too,\n")
cat("   and is applied HERE through that same function. Cells: for each\n")
cat("   config, log_prob at every chain's init, which must be finite for\n")
cat("   all 8, and the spread of the mean starting age across the 8 inits\n")
cat("   in hours -- chains that all start at one point make R-hat a weak\n")
cat("   statement, so this should not be near zero.\n\n")
source("_scripts/make-init-fn.R", local = TRUE)
SEED <- 20261209L
cat("   config                       chains ok   log_prob range           mean age across inits (h)\n")
for (nm in names(SRC)) {
    d <- build(nm); h <- handle(d)
    x0 <- readRDS(sprintf("_data/init-%s.rds", nm))$init
    lps <- numeric(8); ages <- numeric(8); ok <- 0L
    for (k in 1:8) {
        xk <- jitter_init(x0, k, SEED, d$start_dist, d$start_shape_cap, d$delay_max)
        v <- try(rstan::log_prob(h, rstan::unconstrain_pars(h, xk)), silent = TRUE)
        if (inherits(v, "try-error") || !is.finite(v)) { lps[k] <- NA; next }
        lps[k] <- v; ok <- ok + 1L
        ages[k] <- WIN * plogis(xk$mu_start_m[1])
    }
    cat(sprintf("   %-28s %6d/8   %9.1f to %-9.1f %12.3f to %-8.3f%s\n", nm, ok,
                min(lps, na.rm = TRUE), max(lps, na.rm = TRUE),
                min(ages), max(ages), if (ok == 8L) "" else "   <-- FAILED"))
    stopifnot(ok == 8L)
    rm(h); gc(FALSE)
}

cat("\n4. THE JITTER THE DRIVER WILL APPLY. Chain 1 starts exactly at the\n")
cat("   point above; chains 2-8 are jittered on the constrained scale by\n")
cat("   `make_init()` in `_scripts/wockner-fit.R`. Cells: the parameter and\n")
cat("   the sd of its jitter, with what that does to the quantity it\n")
cat("   controls. Wide on purpose: chains that start at one point and stay\n")
cat("   together make R-hat a weak statement.\n\n")
cat("   mu_start_m      0.30 logit   mean starting age x/ 1.3 either way\n")
cat("   start_beta      0.30         the old-age tail\n")
cat("   sigma_start_m   0.20 logit   the between-group spread\n")
cat("   z_start_m       0.30         each group's offset\n")
cat("   log10_total0    0.05         per-series inoculum\n")
cat("   logit_R, logit_cl, delta_total0, sigma_total0, z_sd_iRBC   0.05\n")
cat("\n   AND THE LIMITATION, which travels with any result from these fits:\n")
cat("   starting every chain inside the good mode cannot show that no other\n")
cat("   mode exists. It can only show that the good mode is stable and that\n")
cat("   the divergence trap at start_a ~ 78 is avoidable.\n")
cat("\nDONE\n")
