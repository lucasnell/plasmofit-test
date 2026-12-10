## THE JITTER APPLIED TO CHAIN 2 AND UP WHEN A FIT IS GIVEN EXPLICIT INITS.
##
## Lives in its own file so that `_scripts/wockner-fit.R`, which uses it, and
## `_scripts/make-init-83-85.R`, which VALIDATES it before anything is
## submitted, cannot drift apart. They did on 2026-12-09, and SLURM 35763
## lost all three tasks: chains 2-8 died at
##
##   "mismatch in number dimensions declared and found in context;
##    variable name=logit_R; dims declared=(); dims found=(1)"
##
## because the jitter wrapped `logit_R` and `logit_cl` in array(., 1). In the
## POOLED models those are plain `real`, declared with no dimensions, while
## `delta_total0` and `start_beta` are `array[1] real` -- so hardcoding a
## shape is wrong for half the parameters either way. Chain 1 survived
## because it is returned unjittered, which is exactly why a validator that
## only checked the init POINT passed it.
##
## The fix is to never set a shape: jitter in place and restore whatever
## `dim()` the value already had, which is the shape rstan::get_inits() gave
## it and therefore the shape the model declares.

## jitter one value, keeping its shape and respecting bounds
jit_keep <- function(v, s, lo = -Inf, hi = Inf) {
    if (!length(v)) return(v)
    d <- dim(v)
    out <- pmin(pmax(v + rnorm(length(v), 0, s), lo), hi)
    if (!is.null(d)) dim(out) <- d
    out
}

## x        one Stan init list, as rstan::get_inits() shapes it
## k        chain number; k = 1 returns x untouched
## seed     the run's seed; the jitter is seeded as seed + 1000 * k
## start_dist, shape_cap, delay_max   from the data list
jitter_init <- function(x, k, seed, start_dist, shape_cap, delay_max = 0) {
    if (k == 1L) return(x)
    set.seed(seed + 1000L * k)
    if (start_dist == 5L) {
        ## start_dist 5 gets a WIDER jitter than entry 61's start: the point
        ## of a reseed here is chains that start apart and still agree, so a
        ## jitter of 0.02 on the shapes would make R-hat meaningless.
        x$start_beta    <- jit_keep(x$start_beta, 0.30, 1.01, shape_cap - 0.01)
        x$mu_start_m    <- jit_keep(x$mu_start_m, 0.30, -4, 1)
        x$sigma_start_m <- jit_keep(x$sigma_start_m, 0.20, 0.02, 3)
        x$z_start_m     <- jit_keep(x$z_start_m, 0.30)
    } else {
        ## entry 61's original scales, unchanged, so that config reproduces
        x$delay       <- jit_keep(x$delay, 0.3, 0.01, delay_max - 0.01)
        x$start_alpha <- jit_keep(x$start_alpha, 0.02, 1.001, shape_cap - 0.001)
        x$start_beta  <- jit_keep(x$start_beta, 0.02, 1.001, shape_cap - 0.001)
    }
    x$log10_total0 <- jit_keep(x$log10_total0, 0.05)
    x$z_sd_iRBC    <- jit_keep(x$z_sd_iRBC, 0.05)
    ## the R and cycle_length blocks differ by model: the hierarchical ones
    ## carry eta_*/mu_*/sigma_*, the pooled ones a single logit_*. Jitter
    ## whichever is there, and keep a hierarchy's mean and spread consistent
    ## with its own jittered per-group values.
    if (length(x$eta_R)) {
        x$eta_R <- jit_keep(x$eta_R, 0.05)
        x$mu_logit_R <- mean(x$eta_R); x$sigma_logit_R <- max(sd(x$eta_R), 0.05)
    }
    if (length(x$eta_cl)) {
        x$eta_cl <- jit_keep(x$eta_cl, 0.05)
        x$mu_logit_cl <- mean(x$eta_cl); x$sigma_logit_cl <- max(sd(x$eta_cl), 0.05)
    }
    x$logit_R      <- jit_keep(x$logit_R, 0.05)
    x$logit_cl     <- jit_keep(x$logit_cl, 0.05)
    x$delta_total0 <- jit_keep(x$delta_total0, 0.05)
    x$sigma_total0 <- jit_keep(x$sigma_total0, 0.05, 0.02, 5)
    x
}
