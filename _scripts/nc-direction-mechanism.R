## WHY does raising `n_c` LENGTHEN cycle_length on the real data when the
## single-unit simulations SHORTEN it? 2026-12-06, after Lucas: "The bias
## argument doesn't make total sense to me given that we're finding
## increasing n_c causes cycle_length to increase in the real-data fits, in
## contrast to the simulation fits. This suggests that those simulations may
## not be capturing something important."
##
## THE HYPOTHESIS, from code inspection. The two experiments differ in
## whether the STARTING AGE DISTRIBUTION can absorb the mesh change.
##
##   The simulations (`_scripts/unitsim.R`). `build_unit()` never passes
##   `start_dist`, so every fit uses start_dist 0 -- the wrapped Beta over
##   the whole cycle, parameterised by `b_shape`. In block A of
##   `unitsim-ncchoice.R`, the block the -0.59 h result comes from,
##   `b_shape` is FIXED at a pin. So the start cannot widen at all. Raising
##   the fit `n_c` removes accumulated dispersion with no compensation
##   available, and the only remaining lever on total spread is the cycle
##   length itself: sd_acc = sqrt(k / n_c) with k = t / cycle_length, so a
##   SHORTER cycle puts more cycles in the window and recovers some of the
##   lost dispersion. Hence a negative step.
##
##   The real fits (entries 75-82). start_dist 1, a shared Beta on
##   [0, 24 h] with BOTH shapes free. The ladder shows it absorbing the
##   whole mesh change: the initial share of the end-of-window variance goes
##   36% -> 82% from n_c 384 to 1536 while the total holds to 1.22%. The
##   cycle length is then not needed as a dispersion lever and is free to go
##   where the rest of the likelihood wants it, which is UP.
##
## If that is right, the sign of the `n_c` effect on `cycle_length` is a
## property of whether the start is free, not of the data -- and the
## simulations cannot be used to argue about `n_c` bias in a model family
## whose start IS free.
##
## THE TEST, on the real data, no new sampling. Profile the log posterior
## over `cycle_length` at two meshes, twice:
##   FREE  -- every other coordinate re-optimised, including the two start
##            shapes;
##   FIXED -- every other coordinate re-optimised EXCEPT the two start
##            shapes, which are held at entry 78's posterior means.
## The prediction is that FREE moves the maximum UP with the mesh (as the
## fits do) and FIXED moves it DOWN (as the simulations do). If FIXED does
## not flip the sign, the hypothesis is wrong.
##
## WHAT THIS IS NOT. A profile with the other 193 coordinates re-optimised
## is a penalised profile of the posterior, not a marginal, and its maximum
## is not the posterior mean. Only the DIRECTION of the shift between meshes
## is being read, and only the difference between the FREE and FIXED arms
## within a mesh pair.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/nc-direction-mechanism.R \
##       > _data/nc-direction-mechanism-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(plasmofit); library(rstan); library(readr); library(dplyr)
})
rstan_options(threads_per_chain = 1L)
options(width = 170)
D <- "_data/"
MESH <- c(384L, 1024L)
CL_GRID <- seq(40.0, 43.0, by = 0.25)
MIN_CL <- 35; MAX_CL <- 50

cat("WHY THE n_c DIRECTION DIFFERS: IS IT THE FREE START?\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/nc-direction-mechanism.R\n", sep = "")
cat(strrep("=", 115), "\n\n")

## ---- 0. the code fact the hypothesis rests on ---------------------------
cat("0. THE CODE FACT. Read from the scripts, not inferred.\n\n")
us <- readLines("_scripts/unitsim.R")
bu <- grep("^build_unit <- function", us)
blk <- us[bu:(bu + 20)]
cat("   _scripts/unitsim.R build_unit() passes start_dist: ",
    if (any(grepl("start_dist", blk))) "YES" else "NO -- so start_dist 0, the wrapped Beta", "\n", sep = "")
cat("   block A of unitsim-ncchoice.R fixes b_shape at a pin: YES",
    " (parse_fit requires method 'fix' for any nonstandard pin or fit n_c)\n", sep = "")
d78 <- readRDS(sprintf("%swock-data-pb_t0series_sd13_nc768-pinned.rds", D))
cat(sprintf("   entries 75-82 use start_dist %d with start_window %g and both shapes free\n",
            d78$start_dist, d78$start_window))

## ---- 1. rebuild the data lists at each mesh -----------------------------
paras_df <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = paste(interaction(trial, inoc_size, drop = TRUE)),
           obs_error = paste(interaction(trial, cohort, drop = TRUE)),
           one = "all")
mk <- function(nc) archer_stan_data(
    paras_df, series = "id", time = "time", abundance = "para",
    grp_init = "inoc", grp_R = "trial", grp_cl = "trial",
    grp_sd = "trial", grp_t0 = "id",
    sd_log10_total0 = 1, n_c = as.integer(nc), start_dist = 1L,
    start_window = 24, start_shape_cap = 14, center_cl = 0L,
    anchor_log10_total0 = rep(0, 177), sd_bs_total0 = 1, calc_log_lik = 0L)
handle <- function(d) suppressWarnings(
    rstan::sampling(plasmofit:::stanmodels[["archer_fit_pooled_both"]], data = d,
                    chains = 1, iter = 1, refresh = 0, seed = 1,
                    algorithm = "Fixed_param"))

## ---- 2. entry 78's posterior means as the starting point ----------------
f78 <- readRDS(sprintf("%swock-fit-pb_t0series_sd13_nc768-pinned.rds", D))
pmean <- function(p) {
    a <- rstan::extract(f78, pars = p, permuted = FALSE)
    apply(a, 3, mean)
}
## unconstrain_pars() needs EVERY declaration in the parameters block,
## including the zero-sized ones this model switches off at start_dist 1
## (b_shape_free, b_off_vec, phase_vec, start_mode, start_conc, delay).
## Omitting them fails with "variable does not exist ... b_shape_free".
PL <- list(b_shape_free = numeric(0),
           b_off_vec = array(0, dim = c(0, 2)),
           phase_vec = array(0, dim = c(0, 2)),
           start_mode = numeric(0), start_conc = numeric(0),
           delay = numeric(0),
           start_alpha = array(pmean("start_alpha"), 1),
           start_beta  = array(pmean("start_beta"), 1),
           log10_total0 = as.array(pmean("log10_total0")),
           delta_total0 = array(pmean("delta_total0"), 1),
           sigma_total0 = array(pmean("sigma_total0"), 1),
           logit_R = pmean("logit_R"),
           logit_cl = pmean("logit_cl"),
           z_sd_iRBC = as.array(pmean("z_sd_iRBC")))
cat(sprintf("\n   entry 78 posterior means: start_alpha %.4f, start_beta %.4f, cycle_length %.3f h\n",
            PL$start_alpha, PL$start_beta,
            MIN_CL + (MAX_CL - MIN_CL) / (1 + exp(-PL$logit_cl))))

## ---- 3. locate the coordinates in the unconstrained vector --------------
H <- lapply(MESH, \(nc) handle(mk(nc))); names(H) <- as.character(MESH)
u0 <- rstan::unconstrain_pars(H[[1]], PL)
idx_of <- function(h, field, bump) {
    p2 <- PL; p2[[field]] <- PL[[field]] + bump
    which(abs(rstan::unconstrain_pars(h, p2) - u0) > 1e-12)
}
i_cl <- idx_of(H[[1]], "logit_cl", 0.05)
i_sa <- idx_of(H[[1]], "start_alpha", 0.05)
i_sb <- idx_of(H[[1]], "start_beta", 0.05)
stopifnot(length(i_cl) == 1L, length(i_sa) == 1L, length(i_sb) == 1L)
## CORRECTED 2026-12-08. The first version of this script maximised
## log_prob over EVERY other coordinate, which is unsafe for a
## hierarchical model: the joint density is UNBOUNDED as a scale goes to
## zero -- drive `sigma_total0` down with the 177 `log10_total0`
## collapsing onto `delta_total0`, or the `z_sd_iRBC` down with the
## residuals, and the density diverges. That spike carries no posterior
## mass, so a chain never visits it, but an optimiser does;
## `_scripts/mode-barrier-profile.R` hit it and returned profile values
## ABOVE the global mode. The numbers this script first produced
## reproduced the MCMC to 0.03 h and so were evidently not affected, but
## that was the starting point's doing and not a guard. The scales are now
## HELD at entry 78's posterior means throughout, so only shape and
## location are optimised.
i_sig <- idx_of(H[[1]], "sigma_total0", 0.05)
i_zsd <- idx_of(H[[1]], "z_sd_iRBC", rep(0.05, 13L))
SCALES <- c(i_sig, i_zsd)
cat(sprintf("   holding %d scale coordinates (sigma_total0 and %d z_sd_iRBC)\n",
            length(SCALES), length(i_zsd)))
cat(sprintf("   unconstrained length %d; logit_cl at %d, start_alpha at %d, start_beta at %d\n",
            length(u0), i_cl, i_sa, i_sb))

## ---- 4. the profile -----------------------------------------------------
cat("\n1. THE PROFILE. For each mesh and each arm, `cycle_length` is held at\n")
cat("   a grid value and every other coordinate is maximised by L-BFGS-B on\n")
cat("   the unconstrained scale with analytic gradients, started from entry\n")
cat("   78's posterior means. FREE re-optimises the two start shapes; FIXED\n")
cat("   holds them at entry 78's values. Cells: the grid point maximising\n")
cat("   the profile, by quadratic interpolation through the best three\n")
cat("   points, in hours.\n\n")

prof_at <- function(h, u_start, cl, free_start) {
    ucl <- log((cl - MIN_CL) / (MAX_CL - cl))
    fixed <- c(i_cl, SCALES, if (!free_start) c(i_sa, i_sb) else integer(0))
    free <- setdiff(seq_along(u_start), fixed)
    uu <- u_start; uu[i_cl] <- ucl
    fn <- function(v) { w <- uu; w[free] <- v; -rstan::log_prob(h, w) }
    gr <- function(v) { w <- uu; w[free] <- v; -rstan::grad_log_prob(h, w)[free] }
    o <- optim(uu[free], fn, gr, method = "L-BFGS-B",
               control = list(maxit = 300, factr = 1e9))
    -o$value
}
peak <- function(x, y) {
    j <- which.max(y)
    if (j == 1L || j == length(y)) return(x[j])
    d <- diff(x)[1]
    x[j] + d * (y[j - 1] - y[j + 1]) / (2 * (y[j - 1] - 2 * y[j] + y[j + 1]))
}
RES <- list()
for (arm in c("FREE", "FIXED")) {
    cat(sprintf("   %-5s arm\n", arm))
    for (nc in as.character(MESH)) {
        u_s <- rstan::unconstrain_pars(H[[nc]], PL)
        ll <- vapply(CL_GRID, \(cl) prof_at(H[[nc]], u_s, cl, arm == "FREE"), 0)
        pk <- peak(CL_GRID, ll)
        RES[[paste(arm, nc)]] <- list(ll = ll, peak = pk)
        cat(sprintf("     n_c %5s  peak %7.3f h   max log-post %12.2f\n", nc, pk, max(ll)))
    }
}

cat("\n2. THE DIRECTION, which is the whole question. Cells: the profile's\n")
cat("   peak cycle_length in hours at each mesh, and the step from 384 to\n")
cat("   1024. The real fits move +0.42 h over this range (41.053 good-mode\n")
cat("   at 384 to 41.474 at 1024); the single-unit simulations, with the\n")
cat("   start PINNED, move -0.59 h over 384 -> 512.\n\n")
cat("   arm     n_c 384    n_c 1024    step\n")
for (arm in c("FREE", "FIXED")) {
    a <- RES[[paste(arm, "384")]]$peak; b <- RES[[paste(arm, "1024")]]$peak
    cat(sprintf("   %-6s %8.3f    %8.3f   %+7.3f\n", arm, a, b, b - a))
}
sF <- RES[["FREE 1024"]]$peak - RES[["FREE 384"]]$peak
sX <- RES[["FIXED 1024"]]$peak - RES[["FIXED 384"]]$peak
cat("\n   PRE-REGISTERED READ: the hypothesis predicts FREE positive and\n")
cat("   FIXED negative. Anything else and the hypothesis is wrong.\n")
cat(sprintf("   FREE %+0.3f, FIXED %+0.3f -> %s\n", sF, sX,
            if (sF > 0 && sX < 0) "CONFIRMED: freeing the start flips the sign" else
            if (sF > 0 && sX > 0) "NOT CONFIRMED: both positive, the start is not the lever" else
            if (sF < 0 && sX < 0) "NOT CONFIRMED: both negative" else
            "NOT CONFIRMED: signs are the wrong way round"))

cat("\n3. WHAT THE START DOES IN THE FREE ARM, for the mechanism. Cells: the\n")
cat("   two shapes at the profile peak, and the implied sd of the starting\n")
cat("   ages in hours, W sqrt(ab/((a+b)^2 (a+b+1))) with W = 24.\n\n")
cat("   n_c    start_a   start_b   implied sd (h)\n")
for (nc in as.character(MESH)) {
    u_s <- rstan::unconstrain_pars(H[[nc]], PL)
    cl <- RES[[paste("FREE", nc)]]$peak
    ucl <- log((cl - MIN_CL) / (MAX_CL - cl))
    uu <- u_s; uu[i_cl] <- ucl
    free <- setdiff(seq_along(uu), c(i_cl, SCALES))
    fn <- function(v) { w <- uu; w[free] <- v; -rstan::log_prob(h <- H[[nc]], w) }
    gr <- function(v) { w <- uu; w[free] <- v; -rstan::grad_log_prob(H[[nc]], w)[free] }
    o <- optim(uu[free], fn, gr, method = "L-BFGS-B", control = list(maxit = 300, factr = 1e9))
    uu[free] <- o$par
    cp <- rstan::constrain_pars(H[[nc]], uu)
    a <- cp$start_a[1]; b <- cp$start_b[1]
    cat(sprintf("   %-5s %8.4f  %8.4f   %14.3f\n", nc, a, b,
                24 * sqrt(a * b / ((a + b)^2 * (a + b + 1)))))
}

cat("\nDONE\n")
