## THE VALIDATED INIT FOR THE ENTRY-85 EXPENSIVE ARM. 2026-12-14.
##
## WHY. The entry-85 pilot (SLURM 35888 task 2) fails the gate at max R-hat
## 10.612, but 7 of its 8 chains agree to 1.1 lp units with ZERO
## divergences; the eighth sits 242 units down at a mean starting age of
## 23.5 h on a 24 h window with 970 of 1000 divergences
## (`_data/diagnose-recovery-m85-2026-12-14.txt`). That is a chain that
## fell off the model, which is the signature entries 83 and 84 showed on
## the real data before their reseed, and which this machinery cured.
##
## IT IS NOT `RECOV_INIT=interior` AGAIN. That was aimed at entry 78's
## boundary MODE -- `start_a` pressed to its lower limit, settled, zero
## divergences -- and an init cannot avoid a mode. No chain of the entry-85
## pilot went near that boundary; `start_dist` 5 removed it.
##
## WHAT IS SET, AND WHAT DELIBERATELY IS NOT. Only the four START
## parameters: `start_beta`, `mu_start_m`, `sigma_start_m`, `z_start_m`.
## rstan honours a partial init list (verified 2026-12-07) and
## `jitter_init()` leaves absent parameters alone, so everything else --
## `logit_cl` above all -- is left to Stan's own random init.
##
## **This is what keeps the recovery test honest.** `cycle_length` is the
## quantity being recovered and nothing here touches it. The start values
## are legitimate at BOTH truths because the generator's start does not
## depend on the cycle length: `_scripts/recovery-gen.R` fixes
## `START_A = 1.0510`, `START_B = 3.1890` on [0, 24 h] for every dataset at
## either truth. So one init file serves all 16 tasks and cannot favour
## 38.8 h over 41.4 h or the reverse.
##
## The values are the pilot's good-mode posterior means. Chains 2-8 are
## jittered from them by `_scripts/make-init-fn.R` at sd 0.30 on
## `start_beta`, `mu_start_m` and `z_start_m` and 0.20 on `sigma_start_m`,
## which is wide enough that eight chains agreeing still means something.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/make-init-recovery-m85.R \
##       > _data/make-init-recovery-m85-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(plasmofit)})
options(width = 165)
SRC_TOK <- "cl41p4-rep01-flat-m85"
OUT     <- "_data/recovery/init-start13.rds"
PARS    <- c("start_beta", "mu_start_m", "sigma_start_m", "z_start_m")
WIN     <- 24
SEED0   <- 20261206L
source("_scripts/make-init-fn.R", local = TRUE)

cat("THE VALIDATED INIT FOR THE ENTRY-85 EXPENSIVE ARM\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/make-init-recovery-m85.R\n", sep = "")
cat(strrep("=", 160), "\n\n")

f <- readRDS(sprintf("_data/recovery/fit-%s.rds", SRC_TOK))
d <- readRDS(sprintf("_data/recovery/data-%s.rds", SRC_TOK))
lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
good <- which(lp >= max(lp) - 20)

cat("1. THE SOURCE. Cells: the pilot's per-chain mean lp__, and which\n")
cat("   chains the init is built from -- those within 20 lp units of the\n")
cat("   best. The discarded chain is the divergence-ridden one.\n\n")
cat("   chain  mean lp__   used\n")
for (k in seq_along(lp))
    cat(sprintf("   %5d %10.1f   %s\n", k, lp[k], if (k %in% good) "yes" else "NO"))
cat(sprintf("\n   %d of %d chains used; they agree to %.1f lp units\n",
            length(good), length(lp), diff(range(lp[good]))))

handle <- function(dd) suppressWarnings(rstan::sampling(
    plasmofit:::stanmodels[["archer_fit_pooled_both"]], data = dd, chains = 1,
    iter = 1, warmup = 0, refresh = 0, show_messages = FALSE))
h <- handle(d)
tmpl <- rstan::get_inits(h)[[1]]

init <- list()
for (p in PARS) {
    v <- extract(f, p, permuted = FALSE)[, good, , drop = FALSE]
    m <- apply(v, 3, mean)
    x <- tmpl[[p]]
    stopifnot(!is.null(x), length(x) == length(m))
    x[] <- m
    init[[p]] <- x
}

cat("\n2. THE INIT POINT. Cells: each parameter set, its length, and its\n")
cat("   value (the first few where it is a vector). Everything NOT listed\n")
cat("   is left to Stan, `logit_cl` above all.\n\n")
for (p in PARS)
    cat(sprintf("   %-16s n = %-3d  %s\n", p, length(init[[p]]),
                paste(sprintf("%.4f", head(as.vector(init[[p]]), 6)), collapse = " ")))
mu <- init$mu_start_m[1]
cat(sprintf("\n   implied overall mean start %.3f h; the 13 trial means span %.3f to %.3f h\n",
            WIN * plogis(mu),
            min(WIN * plogis(mu + init$sigma_start_m[1] * init$z_start_m)),
            max(WIN * plogis(mu + init$sigma_start_m[1] * init$z_start_m))))
cat(sprintf("   generator truth: Beta(1.0510, 3.1890) on [0, %g h], mean %.3f h, sigma_start_m 0\n",
            WIN, WIN * 1.0510 / (1.0510 + 3.1890)))

cat("\n3. ALL 8 CHAINS VALIDATE. `jitter_init()` is applied for k = 1..8 with\n")
cat("   the seed the driver will use, and log_prob is evaluated at each on\n")
cat("   the pilot's own data list. Every one must be finite, or a chain dies\n")
cat("   at iteration 0 as 7 of 8 did in SLURM 35763. Cells: the chain, its\n")
cat("   log_prob, and the start the jittered point implies.\n\n")
cat("   chain    log_prob   start_beta   mu_start_m   sigma_start_m   mean start (h)\n")
ok <- 0L
for (k in 1:8) {
    x <- jitter_init(init, k, SEED0 + 2L, d$start_dist, d$start_shape_cap, d$delay_max)
    v <- try(rstan::log_prob(h, rstan::unconstrain_pars(h,
             modifyList(tmpl, x))), silent = TRUE)
    fin <- !inherits(v, "try-error") && is.finite(v)
    ok <- ok + fin
    cat(sprintf("   %5d %11s %12.4f %12.4f %15.4f %16.3f\n", k,
                if (fin) sprintf("%.1f", v) else "NOT FINITE",
                x$start_beta[1], x$mu_start_m[1], x$sigma_start_m[1],
                WIN * plogis(x$mu_start_m[1])))
}
cat(sprintf("\n   %d of 8 finite\n", ok))
if (ok < 8L) stop("not every chain validates; the init is NOT written")

saveRDS(list(init = init, lp = NA_real_, src = SRC_TOK, pars = PARS), OUT)
cat(sprintf("\nwrote %s\n", OUT))
cat("\n   NOTE on scope: the parameter SHAPES follow the design, which is the\n")
cat("   same 177 series, 13 trials and 14 inoculum groups in every task, so\n")
cat("   one file serves all 16. It was validated against task 2's data list\n")
cat("   because that is the only entry-85 dataset built so far.\n")
cat("\nDONE\n")
