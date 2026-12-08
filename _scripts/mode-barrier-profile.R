## IS THERE A REAL BARRIER BETWEEN THE TWO MODES? 2026-12-07/08, Lucas:
## "run the profile between the two modes", after asking whether a
## symmetric Beta start would fix the sampling problem.
##
## WHY THIS BEFORE ANY REPARAMETERISATION. A bijective reparameterisation
## cannot remove a mode -- it relocates it and changes the geometry the
## sampler sees. So the question that decides whether a geometry fix can
## help is whether the two modes are separated by a genuine barrier in the
## POSTERIOR, or only along the straight line between them, which is an
## artefact of direction and metric rather than of the distribution.
##
##   SLICE    log_prob along the straight line joining the two modes in the
##            UNCONSTRAINED space, which is the space HMC moves in. A deep
##            trough here is what a chain travelling in that direction
##            would meet. It is NOT evidence of a genuine barrier: any two
##            points in a curved landscape can have a ridge between them.
##   PROFILE  `cycle_length` fixed on a grid spanning the two modes, every
##            OTHER coordinate re-optimised by L-BFGS-B with analytic
##            gradients. This is the cheapest path the sampler could find
##            at each cycle length. If the profile is nearly as deep as
##            the slice, the separation is real and reparameterising will
##            not remove it. If the profile is much shallower, the barrier
##            is the straight line's fault and a better metric or
##            parameterisation has something to work with.
##
## THE FIT. Task 13 of the random-init expensive arm, truth 38.8 h,
## replicate 7, which shows both modes cleanly over 8 chains:
##   good  chains 1, 5      lp ~ -452, cycle_length 39.24, start_a 1.26
##   badA  chains 2,3,6,7   lp ~ -1202, cycle_length 47.76, start_a 1.007
##   badB  chains 4, 8      lp ~ -1172, cycle_length 49.97, start_a 1.006
## badA is the dominant off-mode and is the one profiled; badB is reported
## at its endpoint for completeness.
##
## WHAT THIS IS NOT. A profile with the other coordinates re-optimised is a
## penalised profile of the posterior, not a marginal. Only the DEPTH of
## the trough relative to the endpoints is read, and only the comparison
## between the slice and the profile.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/mode-barrier-profile.R \
##       > _data/mode-barrier-profile-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(plasmofit); library(rstan)})
rstan_options(threads_per_chain = 1L)
options(width = 170)
Sys.setenv(RECOV_ARM = "main")
source("_scripts/simgen-pak.R", local = TRUE)
source("_scripts/recovery-gen.R", local = TRUE)
MIN_CL <- 35; MAX_CL <- 50

## log_prob can throw at an interpolated or trial point where the forward
## map overflows (a normal_lpdf location becomes inf). That is a genuinely
## invalid point, not a numerical nuisance, so it is reported as -Inf
## rather than allowed to abort the run.
LP <- function(u) tryCatch(rstan::log_prob(h, u), error = function(e) -Inf)
GR <- function(u) tryCatch(rstan::grad_log_prob(h, u),
                           error = function(e) rep(0, length(u)))

cat("THE BARRIER BETWEEN THE TWO MODES\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/mode-barrier-profile.R\n", sep = "")
cat(strrep("=", 118), "\n\n")

## ---- the data list this replicate was fitted with -----------------------
gd <- gen_data(38.8, 7)
d <- archer_stan_data(gd$d, series = "id", time = "time", abundance = "para",
                      grp_init = "inoc", grp_R = "trial", grp_cl = "trial",
                      grp_sd = "trial", grp_t0 = "id", sd_log10_total0 = 1,
                      n_c = 768L, start_dist = 1L, start_window = 24,
                      start_shape_cap = 14, center_cl = 0L,
                      anchor_log10_total0 = rep(0, 177), sd_bs_total0 = 1,
                      mean_logit_cl = 0, sd_logit_cl = 1.7, calc_log_lik = 0L)
h <- suppressWarnings(rstan::sampling(
    plasmofit:::stanmodels[["archer_fit_pooled_both"]], data = d, chains = 1,
    iter = 1, refresh = 0, seed = 1, algorithm = "Fixed_param"))

f <- readRDS("_data/recovery/fit-cl38p8-rep07-flat.rds")
lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
cls <- vapply(seq_along(lp), \(k) mean(extract(f, "cycle_length",
                                               permuted = FALSE)[, k, 1]), 0)
GOOD <- which(lp >= max(lp) - 20)
BADA <- which(lp < max(lp) - 20 & cls < 48.5)
BADB <- which(lp < max(lp) - 20 & cls >= 48.5)
cat(sprintf("chains: good %s (cl %.2f) | badA %s (cl %.2f) | badB %s (cl %.2f)\n\n",
            paste(GOOD, collapse = ","), mean(cls[GOOD]),
            paste(BADA, collapse = ","), mean(cls[BADA]),
            paste(BADB, collapse = ","), mean(cls[BADB])))

## ---- each mode as an unconstrained vector -------------------------------
PARS <- c("start_alpha", "start_beta", "log10_total0", "delta_total0",
          "sigma_total0", "logit_R", "logit_cl", "z_sd_iRBC")
plist <- function(ch) {
    L <- list(b_shape_free = numeric(0), b_off_vec = array(0, dim = c(0, 2)),
              phase_vec = array(0, dim = c(0, 2)), start_mode = numeric(0),
              start_conc = numeric(0), delay = numeric(0))
    for (p in PARS) {
        a <- extract(f, pars = p, permuted = FALSE)[, ch, , drop = FALSE]
        v <- apply(a, 3, mean)
        L[[p]] <- if (p %in% c("logit_R", "logit_cl")) unname(v[1]) else as.array(unname(v))
    }
    L$start_alpha <- array(L$start_alpha, 1); L$start_beta <- array(L$start_beta, 1)
    L$delta_total0 <- array(L$delta_total0, 1); L$sigma_total0 <- array(L$sigma_total0, 1)
    L
}
uG <- rstan::unconstrain_pars(h, plist(GOOD))
uA <- rstan::unconstrain_pars(h, plist(BADA))
uB <- rstan::unconstrain_pars(h, plist(BADB))
lpG <- rstan::log_prob(h, uG); lpA <- rstan::log_prob(h, uA); lpB <- rstan::log_prob(h, uB)
cat(sprintf("log_prob at the mode centres: good %.1f | badA %.1f | badB %.1f\n",
            lpG, lpA, lpB))
cat(sprintf("gaps from good: badA %.1f, badB %.1f log units\n\n", lpG - lpA, lpG - lpB))

## ---- 1. the slice -------------------------------------------------------
cat("1. THE SLICE. log_prob along the straight line from the good mode to\n")
cat("   badA in the unconstrained space. Cells: the fraction of the way\n")
cat("   along; log_prob; and the drop below the BETTER endpoint. A trough\n")
cat("   far below both ends is a ridge along THIS direction, not proof of\n")
cat("   a barrier.\n\n")
ts <- seq(0, 1, by = 0.05)
sl <- vapply(ts, \(t) LP((1 - t) * uG + t * uA), 0)
cat("   t     log_prob     below best end\n")
for (i in seq_along(ts))
    cat(sprintf("   %4.2f %11s %15s\n", ts[i],
                if (is.finite(sl[i])) sprintf("%.1f", sl[i]) else "invalid",
                if (is.finite(sl[i])) sprintf("%.1f", sl[i] - max(lpG, lpA)) else "--"))
fin <- is.finite(sl)
cat(sprintf("\n   %d of %d slice points are valid; deepest valid: %.1f at t = %.2f,\n",
            sum(fin), length(sl), min(sl[fin]), ts[fin][which.min(sl[fin])]))
cat(sprintf("   %.1f below the good mode. Invalid points are places the forward map\n",
            min(sl[fin]) - lpG))
cat("   overflows, which is itself a kind of barrier: a chain cannot pass\n")
cat("   through them.\n")

## ---- 2. the profile -----------------------------------------------------
cat("\n2. THE PROFILE. `cycle_length` fixed on a grid from the good mode to\n")
cat("   badA; every other coordinate re-optimised by L-BFGS-B from the\n")
cat("   interpolated point. Cells: the fixed cycle length; the maximised\n")
cat("   log_prob; and the drop below the good mode.\n\n")
idx_of <- function(field, bump) {
    L <- plist(GOOD); L[[field]] <- L[[field]] + bump
    which(abs(rstan::unconstrain_pars(h, L) - uG) > 1e-12)
}
i_cl <- idx_of("logit_cl", 0.05); stopifnot(length(i_cl) == 1L)
## THE VARIANCE PARAMETERS MUST BE HELD. A first version maximised
## log_prob over every other coordinate and returned values ABOVE the good
## mode -- +1174 against -354 -- because the joint density of a
## hierarchical model is UNBOUNDED as a variance goes to zero: drive
## `sigma_total0` down with the 177 `log10_total0` following `delta_total0`,
## or `sd_iRBC` down with the residuals, and the density diverges. That
## spike carries no posterior mass, so a chain never goes there, but an
## optimiser does. Maximising the joint density is therefore the wrong
## tool for "is there a barrier", and the fix is to hold the scales at
## values interpolated between the two modes and ask only whether the
## SHAPE and LOCATION coordinates can find a cheap path.
i_sig <- idx_of("sigma_total0", 0.05)
i_zsd <- idx_of("z_sd_iRBC", rep(0.05, d$n_grp_sd))
HELD <- c(i_cl, i_sig, i_zsd)
cat(sprintf("   holding %d coordinates: logit_cl, sigma_total0 and the %d z_sd_iRBC
",
            length(HELD), length(i_zsd)))
cl_of <- function(u) MIN_CL + (MAX_CL - MIN_CL) / (1 + exp(-u[i_cl]))
clG <- cl_of(uG); clA <- cl_of(uA)
grid <- seq(clG, clA, length.out = 14)
free <- setdiff(seq_along(uG), HELD)
prof <- numeric(length(grid))
for (j in seq_along(grid)) {
    t <- (grid[j] - clG) / (clA - clG)
    u0 <- (1 - t) * uG + t * uA
    u0[i_cl] <- log((grid[j] - MIN_CL) / (MAX_CL - grid[j]))
    fn <- function(v) { w <- u0; w[free] <- v; z <- LP(w); if (is.finite(z)) -z else 1e10 }
    gr <- function(v) { w <- u0; w[free] <- v; -GR(w)[free] }
    o <- optim(u0[free], fn, gr, method = "L-BFGS-B",
               control = list(maxit = 400, factr = 1e9))
    prof[j] <- if (o$value < 1e9) -o$value else NA_real_
}
cat("   cycle_length   profile log_prob   below the good mode\n")
for (j in seq_along(grid))
    cat(sprintf("   %12.3f %18s %21s\n", grid[j],
                if (is.finite(prof[j])) sprintf("%.1f", prof[j]) else "no valid point",
                if (is.finite(prof[j])) sprintf("%.1f", prof[j] - max(prof, na.rm = TRUE)) else "--"))
pf <- is.finite(prof)
cat(sprintf("\n   deepest point on the profile: %.1f at cl = %.2f, %.1f below the best\n",
            min(prof[pf]), grid[pf][which.min(prof[pf])],
            min(prof[pf]) - max(prof[pf])))

## ---- 3. the read --------------------------------------------------------
cat("\n3. THE READ, fixed before the numbers were seen. If the profile's\n")
cat("   trough is within a few log units of the slice's, the separation is\n")
cat("   real and no reparameterisation of the same family removes it. If\n")
cat("   the profile is far shallower, the barrier is the straight line's\n")
cat("   and a better metric or parameterisation has something to work with.\n")
cat("   A profile trough under about 5 log units would mean the modes are\n")
cat("   effectively connected and the problem is purely the sampler.\n\n")
sd_ <- min(sl[fin]) - lpG; pd_ <- min(prof[pf]) - max(prof[pf])
cat(sprintf("   slice trough below the good mode    %9.1f log units\n", sd_))
cat(sprintf("   profile trough below the best       %9.1f log units\n", pd_))
cat(sprintf("   ratio profile/slice depth           %9.3f\n", pd_ / sd_))
cat(sprintf("   slice points where the map overflows %8d of %d\n", sum(!fin), length(sl)))
cat("\nDONE\n")
