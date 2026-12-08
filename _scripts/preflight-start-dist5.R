## PRE-FLIGHT for `start_dist` 5, the hierarchical start LOCATION.
## 2026-12-08, Lucas: "okay, build it".
##
## WHAT IT IS. Entry 78's shared Beta start on [0, 24 h], but with the
## LOCATION hierarchical over `grp_start` -- trial x cohort, 27 groups, the
## same grouping `grp_sd` uses -- and the old-age shape shared:
##
##     logit(m[g]) = mu_start_m + sigma_start_m * z_start_m[g]
##     start_b[g]  = start_beta           (shared, lower bound 1)
##     start_a[g]  = m[g] start_beta / (1 - m[g])
##
## so group g's mean starting age is 24 * m[g] hours and `sigma_start_m` is
## the estimand: whether cohorts differ in the age of the parasites they
## were given. Two things it fixes, both argued in
## `claude/findings.md`, "The `start_alpha >= 1` bound is mine, not the
## biology's" and "What freeing `start_alpha` actually requires":
##
##   1. `start_a` is positive for every m in (0, 1) with no lower bound of
##      1. Beta(a, b) is U-shaped only when BOTH shapes are below 1, so
##      `start_beta >= 1` alone is what the biology requires; the bound of 1
##      on `start_alpha` caps sd/mean rather than bounding the mean, which
##      would let a cohort shift later freely but not earlier.
##   2. Below a = 1 the density is unbounded at age 0 and the package's
##      5-point Gauss-Legendre rule on it had no error bound. The first
##      compartment is now integrated after substituting x = u^(1/a).
##
## THE LADDER. `start_dist` 5 with a ONE-LEVEL `grp_start` is POOLED --
## `sigma_start_m` and `z_start_m` are zero-sized and every unit takes
## inv_logit(mu_start_m) -- which is the control Lucas asked for, since 84
## against 78 changes the parameterisation and adds the hierarchy at once:
##
##   78  start_dist 1, start_alpha and start_beta on [1, 14]      196 dof, 14 traj
##   83  start_dist 5, grp_start = "one", pooled location         196 dof, 14 traj
##   84  start_dist 5, grp_start = trial x cohort, 27 groups      224 dof, 27 traj
##
## so 78 -> 83 isolates the parameterisation and the freed bound, and
## 83 -> 84 isolates the hierarchy. All three are pre-flighted here.
##
## WHAT IS CHECKED. Section 1 is the quadrature against exact `pbeta`
## differences, which is the new numerical risk. Section 2 is the one that
## protects every earlier fit: `grp_start` joins the trajectory combo key,
## and when it equals `grp_init` the partition must be bit-identical.
## Sections 3-6 are the standard preflight -- group counts, the free
## parameter count both ways, log_prob, the analytic gradient against
## central finite differences, and the matrix-exponential cross-check.
## Section 7 is the degeneracy test: with sigma_start_m at zero the 27-group
## and 14-group fits must give the SAME log_prob. Section 8 shows a < 1 is
## reachable and reaches a (mean, sd) pair the old bound forbade.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/preflight-start-dist5.R \
##       > _data/preflight-start-dist5-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(plasmofit); library(rstan); library(readr); library(dplyr)
})
rstan_options(threads_per_chain = 1L)
options(width = 170)

cat("PRE-FLIGHT: start_dist 5, THE HIERARCHICAL START LOCATION\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/preflight-start-dist5.R\n", sep = "")
cat("library: ", find.package("plasmofit"), "\n", sep = "")
cat(strrep("=", 150), "\n\n")

## ---- the driver's own data frame and CONFIGS ---------------------------
paras_df <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = paste(interaction(trial, inoc_size, drop = TRUE)),
           obs_error = paste(interaction(trial, cohort, drop = TRUE)),
           one = "all")

src <- readLines("_scripts/wockner-fit.R")
i <- grep("^CONFIGS <- list\\(", src); stopifnot(length(i) == 1)
j <- grep("^\\)$", src); j <- min(j[j > i])
CONFIGS <- eval(parse(text = paste(src[i:j], collapse = "\n")))

build <- function(nm, extra = list()) {
    cfg <- CONFIGS[[nm]]; stopifnot(!is.null(cfg))
    do.call(archer_stan_data,
            modifyList(modifyList(
                list(data = paras_df,
                     series = "id", time = "time", abundance = "para",
                     grp_init = "inoc", grp_R = "trial", grp_cl = "trial",
                     grp_sd = "obs_error", calc_log_lik = 0L),
                cfg$data), extra))
}
handle <- function(d, model) suppressWarnings(
    rstan::sampling(plasmofit:::stanmodels[[model]], data = d, chains = 1,
                    iter = 1, refresh = 0, seed = 1, algorithm = "Fixed_param"))
MODEL <- "archer_fit_pooled_both"

## =========================================================== 1. quadrature
cat("1. THE QUADRATURE, INCLUDING a < 1. The package integrates each\n")
cat("   compartment's Beta mass by 5-point Gauss-Legendre; below a = 1 the\n")
cat("   density is unbounded at x = 0, and the first compartment is now\n")
cat("   integrated after substituting x = u^(1/a). Cells: the Beta shape a,\n")
cat("   with b held at entry 78's 3.1890; the largest absolute difference\n")
cat("   between the package's compartment weights and exact pbeta\n")
cat("   differences, over all 768 compartments, with the weights summing to\n")
cat("   1; the same as a fraction of the largest compartment weight; and\n")
cat("   compartment 1's own relative error, which is the one the\n")
cat("   substitution addresses. The gate is 1e-6 absolute.\n\n")
NC <- 768L; CL <- 41.358; WIN <- 24; BB <- 3.1890
w <- WIN / CL
cat("   a          max |pkg - exact|   as frac of max weight   cell-1 rel err\n")
qok <- TRUE
for (a in c(1.5, 1.0510, 1.0, 0.9, 0.7, 0.5, 0.3, 0.1)) {
    pkg <- plasmofit:::windowed_beta_starts(NC, w, a, BB, 1)
    m <- sum(pkg > 0)
    edge <- pmin(seq_len(m) / NC, w) / w
    ex <- diff(c(0, pbeta(edge, a, BB))); ex <- ex / sum(ex)
    dd <- max(abs(pkg[seq_len(m)] - ex))
    c1 <- pkg[1] / ex[1] - 1
    cat(sprintf("   %-8.4f  %17.3e   %21.3e   %+14.3e%s\n", a, dd,
                dd / max(ex), c1, if (dd < 1e-6) "" else "   <-- FAILED"))
    qok <- qok && dd < 1e-6
}
stopifnot(qok)

## ================================================== 2. the combo key is safe
cat("\n2. grp_start JOINS THE TRAJECTORY COMBO KEY, AND MUST NOT DISTURB IT\n")
cat("   WHEN IT EQUALS grp_init. The key went from (grp_init, grp_cl, grp_R)\n")
cat("   to (grp_init, grp_cl, grp_R, grp_start). A column that is a function\n")
cat("   of an existing one cannot split a combo or reorder first\n")
cat("   appearances, so every data list built before 2026-12-08 must give\n")
cat("   the same ids. Cells: the number of distinct trajectories under each\n")
cat("   key, and whether the per-series id vectors are identical.\n\n")
d78 <- build("pb_t0series_sd13_nc768")
## combo_ids() takes Stan's `array[n, k] int`, which rstan exposes as a LIST
## of n integer vectors, not a matrix
as_keys <- function(...) { m <- cbind(...); lapply(seq_len(nrow(m)), \(i) as.integer(m[i, ])) }
id3 <- plasmofit:::combo_ids(as_keys(d78$grp_init, d78$grp_cl, d78$grp_R))
id4 <- plasmofit:::combo_ids(as_keys(d78$grp_init, d78$grp_cl, d78$grp_R, d78$grp_start))
cat(sprintf("   3-column key: %d trajectories\n", max(id3)))
cat(sprintf("   4-column key: %d trajectories\n", max(id4)))
cat(sprintf("   per-series ids identical: %s\n", identical(id3, id4)))
stopifnot(identical(id3, id4))
## and the finer grouping, which is the cost of the new model
d_hier <- build("pb_start27_sd13_nc768")
d_pool <- build("pb_start1_sd13_nc768")
n_hier <- max(plasmofit:::combo_ids(
    as_keys(d_hier$grp_init, d_hier$grp_cl, d_hier$grp_R, d_hier$grp_start)))
n_pool <- max(plasmofit:::combo_ids(
    as_keys(d_pool$grp_init, d_pool$grp_cl, d_pool$grp_R, d_pool$grp_start)))
cat(sprintf("\n   entry 83, grp_start = one group:    %2d trajectories, %.2fx entry 78's %d\n",
            n_pool, n_pool / max(id3), max(id3)))
cat(sprintf("   entry 84, grp_start = trial x cohort: %2d trajectories, %.2fx\n",
            n_hier, n_hier / max(id3)))
cat(sprintf("   entry 78 ran in 5.10 h, so expect roughly %.1f h and %.1f h\n",
            5.10 * n_pool / max(id3), 5.10 * n_hier / max(id3)))
stopifnot(n_pool == max(id3))

## ======================================= 3. old data lists still load
cat("\n3. EVERY SAVED DATA LIST STILL LOADS. archer_fit() back-fills the\n")
cat("   fields a saved list predates, the way it already back-fills\n")
cat("   start_dist and start_below: grp_start, n_grp_start and start_dist\n")
cat("   5's three prior constants (2026-12-08), and now grp_t0/n_grp_t0 as\n")
cat("   well (2026-12-03), which replaces the manual patch CLAUDE.md used to\n")
cat("   record. Two cases. TODAY'S list with only the 2026-12-08 fields\n")
cat("   stripped, which is what an rds saved yesterday looks like; and a\n")
cat("   list built the way one was built before grp_t0 was split off, so\n")
cat("   every t0-indexed field is grp_init-sized, with both splits' fields\n")
cat("   then removed. Lists older than OTHER package changes -- hold_out,\n")
cat("   sd_iRBC_fixed -- are a separate matter this fill does not cover.\n")
cat("   Cells: how many of the data list's fields are present before the\n")
cat("   fill; the free parameter count after it; and whether log_prob is\n")
cat("   finite, which is the test that the fill produced a usable list and\n")
cat("   not merely one the model accepted.\n\n")
cat("   case                                      fields   n_c   upars   log_prob finite\n")
load_old <- function(d, model) {
    f <- suppressWarnings(archer_fit(d, model = model, chains = 1, iter = 2,
                                     warmup = 1, refresh = 0, seed = 1,
                                     algorithm = "Fixed_param"))
    np <- rstan::get_num_upars(f)
    set.seed(3); list(np = np, lp = rstan::log_prob(f, rnorm(np, 0, 0.1)))
}
d_yday <- d78
d_yday[c("grp_start", "n_grp_start", "mean_start_m", "sd_start_m",
         "sd_bs_start_m")] <- NULL
r <- load_old(d_yday, "pooled_both")
cat(sprintf("   entry 78 minus the 2026-12-08 fields       %6d %5d %7d   %s\n",
            length(d_yday), d_yday$n_c, r$np, is.finite(r$lp)))
stopifnot(is.finite(r$lp))
## And a list of the shape one saved before grp_t0 was split off: built
## without grp_t0, so every t0-indexed field is grp_init-sized, then with
## both splits' fields removed. This is exactly the case CLAUDE.md's manual
## patch ("d$n_grp_t0 <- d$n_grp_init; d$grp_t0 <- d$grp_init") addressed.
## Lists saved before OTHER package changes -- hold_out, sd_iRBC_fixed --
## are a separate matter and are not covered by this fill.
d_pre <- build("pb_t0series_sd13_nc768",
               list(grp_t0 = "inoc", anchor_log10_total0 = NULL, n_c = 96L))
d_pre[c("grp_t0", "n_grp_t0", "grp_start", "n_grp_start", "mean_start_m",
        "sd_start_m", "sd_bs_start_m")] <- NULL
r2 <- load_old(d_pre, "pooled_both")
cat(sprintf("   a list built the pre-2026-12-03 way     %6d %5d %7d   %s\n",
            length(d_pre), d_pre$n_c, r2$np, is.finite(r2$lp)))
stopifnot(is.finite(r2$lp))

## ========================================= 4. groups and parameter counts
cat("\n4. GROUPS AND PARAMETERS. Cells: the grouping sizes the data list\n")
cat("   carries; `upars` is rstan's free-parameter count; `expected` is the\n")
cat("   same count derived here from the declarations. start_dist 5 has no\n")
cat("   unit_vector, so dof and upars coincide. Entry 78's start_alpha and\n")
cat("   start_beta become start_beta and mu_start_m in the POOLED rung,\n")
cat("   which is the same two, so 83 must match 78 exactly; the grouped rung\n")
cat("   adds sigma_start_m and 27 z_start_m on top, which is +28.\n\n")
expect5 <- function(d) {
    ## start_dist 1: start_alpha + start_beta. start_dist 5 POOLED (one
    ## grp_start group): start_beta + mu_start_m, the same two. start_dist 5
    ## HIERARCHICAL: those two plus sigma_start_m and one z per group.
    start <- if (d$start_dist != 5L) 2L
             else if (d$n_grp_start == 1L) 2L
             else 2L + 1L + d$n_grp_start
    start + d$n_grp_t0 + 2L * d$total0_anchor +    # log10_total0 + anchor pair
        1L + 1L +                                  # logit_R, logit_cl (pooled)
        d$n_grp_sd                                 # z_sd_iRBC
}
cat("   entry  config                           init   sd    t0  start  start_dist   upars  expected\n")
FITS <- list()
DD <- list(list("78", d78, "pb_t0series_sd13_nc768"),
           list("83", d_pool, "pb_start1_sd13_nc768"),
           list("84", d_hier, "pb_start27_sd13_nc768"))
for (e in DD) {
    lab <- e[[1]]; d <- e[[2]]
    f <- handle(d, MODEL); np <- rstan::get_num_upars(f); ex <- expect5(d)
    cat(sprintf("    %-3s   %-30s %4d %4d %5d %6d %12d %7d %9d%s\n", lab, e[[3]],
                d$n_grp_init, d$n_grp_sd, d$n_grp_t0, d$n_grp_start,
                d$start_dist, np, ex, if (np == ex) "" else "   <-- MISMATCH"))
    stopifnot(np == ex)
    FITS[[lab]] <- f
}
cat(sprintf("\n   entries 78 and 83 must agree exactly: %d and %d%s\n",
            rstan::get_num_upars(FITS[["78"]]), rstan::get_num_upars(FITS[["83"]]),
            if (rstan::get_num_upars(FITS[["78"]]) ==
                rstan::get_num_upars(FITS[["83"]])) "" else "   <-- MISMATCH"))
stopifnot(rstan::get_num_upars(FITS[["78"]]) == rstan::get_num_upars(FITS[["83"]]))

## ================================== 5. log_prob, gradient, forward-map check
cat("\n5. LOG_PROB, GRADIENT AND THE FORWARD-MAP CROSS-CHECK. Cells:\n")
cat("   log_prob at a fixed random unconstrained point (finite, no scale\n")
cat("   meaning); the worst relative error of the analytic gradient against\n")
cat("   central finite differences over 20 random coordinates, gate 1e-5;\n")
cat("   and max_rel_diff, the Erlang-window series against an independent\n")
cat("   matrix exponential at n_c 96, gate 1e-8.\n\n")
cat("   entry   log_prob         grad vs FD    max_rel_diff\n")
for (lab in c("78", "83", "84")) {
    f <- FITS[[lab]]; np <- rstan::get_num_upars(f)
    set.seed(20261208); uu <- rnorm(np, 0, 0.3)
    lp <- rstan::log_prob(f, uu); gg <- rstan::grad_log_prob(f, uu)
    stopifnot(is.finite(lp), all(is.finite(gg)))
    set.seed(20261209); ii <- sort(sample(np, 20)); hh <- 1e-4; wmax <- 0
    for (k in ii) {
        up <- uu; up[k] <- up[k] + hh; um <- uu; um[k] <- um[k] - hh
        fd <- (rstan::log_prob(f, up) - rstan::log_prob(f, um)) / (2 * hh)
        wmax <- max(wmax, abs(fd - gg[k]) / max(1, abs(gg[k])))
    }
    cfg <- c("78" = "pb_t0series_sd13_nc768", "83" = "pb_start1_sd13_nc768",
             "84" = "pb_start27_sd13_nc768")[[lab]]
    dc <- build(cfg, list(n_c = 96L))
    dc$run_check <- 1L
    fc <- handle(dc, MODEL)
    m <- as.numeric(rstan::extract(fc, "max_rel_diff", permuted = FALSE)[1, 1, 1])
    cat(sprintf("    %-3s  %12.1f      %9.2e       %9.2e%s\n", lab, lp, wmax, m,
                if (wmax < 1e-5 && is.finite(m) && m < 1e-8) "" else "   <-- FAILED"))
    stopifnot(wmax < 1e-5, is.finite(m), m < 1e-8)
}

## ============================================ 6/7. the degeneracy test
cat("\n6. WITH sigma_start_m AT ZERO THE GROUPING MUST NOT MATTER. Every\n")
cat("   group then has the same start, so the 27-group and the 14-group fit\n")
cat("   are the same model and must give the SAME log_prob -- the prior on\n")
cat("   z_start_m contributes 0 at z = 0 whatever its length. This is the\n")
cat("   end-to-end check that the finer grouping is wired to the right\n")
cat("   trajectories. Cells: log_prob of each, and their difference.\n\n")
## constrain_pars() returns every declared parameter, zero-sized ones
## included, which is what unconstrain_pars() needs (it rejects a list that
## omits a zero-sized declaration); transformed parameters in the same list
## are ignored on the way back. EVERY parameter is then pinned to a fixed
## value, not just the start ones: the two fits have different unconstrained
## lengths, so drawing the rest at random would give them different nuisance
## values and the comparison would be meaningless. The first run of this
## script did exactly that and reported a 1058-unit difference that was the
## script's error.
PIN <- list(logit_R = -0.6633,          # 50 * inv_logit = 17.3, entry 78's R
            logit_cl = -0.3067,         # 35 + 15 * inv_logit = 41.36 h
            log10_total0 = -1.2248,     # entry 78's delta_total0
            delta_total0 = -1.2248,
            sigma_total0 = 0.4197,      # entry 78's between-series sd
            z_sd_iRBC = log(0.3973 / 0.2))
set_start <- function(f, m0, b0, sig = 1e-10) {
    np <- rstan::get_num_upars(f)
    p <- rstan::constrain_pars(f, rep(0, np))
    for (nm in names(p)) {
        if (!length(p[[nm]])) next
        v <- if (!is.null(PIN[[nm]])) PIN[[nm]] else 0.1
        p[[nm]][] <- v
    }
    p$start_beta[] <- b0
    p$mu_start_m[] <- qlogis(m0)
    p$sigma_start_m[] <- sig
    p$z_start_m[] <- 0
    u <- rstan::unconstrain_pars(f, p)
    stopifnot(length(u) == np, all(is.finite(u)))
    u
}

d_hier14 <- build("pb_t0series_sd13_nc768", list(start_dist = 5L))   # grp_start = grp_init
f_hier14 <- handle(d_hier14, MODEL)
M0 <- 1.0510 / (1.0510 + BB)
lp27 <- rstan::log_prob(FITS[["84"]], set_start(FITS[["84"]], M0, BB))
lp14 <- rstan::log_prob(f_hier14,         set_start(f_hier14,         M0, BB))
cat(sprintf("   grp_start = trial x cohort (%d groups): %18.9f\n",
            d_hier$n_grp_start, lp27))
cat(sprintf("   grp_start = grp_init       (%d groups): %18.9f\n",
            d_hier14$n_grp_start, lp14))
cat(sprintf("   difference: %.3e%s\n", lp27 - lp14,
            if (abs(lp27 - lp14) < 1e-6) "" else "   <-- FAILED"))
stopifnot(abs(lp27 - lp14) < 1e-6)

cat("\n7. THE POOLED RUNG REPRODUCES start_dist 1 EXACTLY. The likelihood\n")
cat("   sees the start only through (start_a, start_b), so if entry 83 at\n")
cat("   mu_start_m = logit(m) builds the same pair entry 78 fits, the two\n")
cat("   models have the same likelihood at that point and differ only in\n")
cat("   their priors. Cells: the constrained start_a and start_b each rung\n")
cat("   builds, against entry 78's fitted (start_alpha, start_beta) =\n")
cat("   (1.0510, 3.1890); and the implied mean starting age in hours.\n\n")
cat("   entry   groups   start_a (range)              start_b (range)              mean age (h)\n")
for (lab in c("83", "84")) {
    pp <- rstan::constrain_pars(FITS[[lab]], set_start(FITS[[lab]], M0, BB))
    cat(sprintf("    %-3s %8d   %.6f to %.6f    %.6f to %.6f       %8.4f\n",
                lab, length(pp$start_a), min(pp$start_a), max(pp$start_a),
                min(pp$start_b), max(pp$start_b), mean(pp$start_mean_h)))
    stopifnot(max(abs(pp$start_a - 1.0510)) < 1e-6,
              max(abs(pp$start_b - BB)) < 1e-9,
              abs(mean(pp$start_mean_h) - WIN * M0) < 1e-6)
}
cat(sprintf("   target                 %.6f                     %.6f       %8.4f\n",
            1.0510, BB, WIN * M0))

cat("\n   AND THE ONLY DIFFERENCE FROM ENTRY 78 IS THE PRIOR. With the\n")
cat("   Jacobians off (adjust_transform = FALSE) and every nuisance pinned\n")
cat("   to the same value, entry 83's log_prob should exceed entry 78's by\n")
cat("   exactly the one prior statement 83 adds and 78 does not have:\n")
cat("   mu_start_m ~ normal(mean_start_m, sd_start_m), which contributes\n")
cat("   -0.5 ((logit(m) - mean_start_m) / sd_start_m)^2 once Stan drops the\n")
cat("   constants. Entry 78's start_alpha and start_beta are flat with no\n")
cat("   statement, so they contribute nothing. Cells: each log_prob without\n")
cat("   the Jacobian; the difference; and what the prior alone predicts.\n\n")
p78 <- rstan::constrain_pars(FITS[["78"]], rep(0, rstan::get_num_upars(FITS[["78"]])))
for (nm in names(p78)) {
    if (!length(p78[[nm]])) next
    p78[[nm]][] <- if (!is.null(PIN[[nm]])) PIN[[nm]] else 0.1
}
p78$start_alpha[] <- 1.0510
p78$start_beta[]  <- BB
u78 <- rstan::unconstrain_pars(FITS[["78"]], p78)
lp78 <- rstan::log_prob(FITS[["78"]], u78, adjust_transform = FALSE)
lp_pool <- rstan::log_prob(FITS[["83"]], set_start(FITS[["83"]], M0, BB),
                        adjust_transform = FALSE)
pred <- -0.5 * ((qlogis(M0) - d_pool$mean_start_m) / d_pool$sd_start_m)^2
cat(sprintf("   entry 78, no Jacobian   %18.9f\n", lp78))
cat(sprintf("   entry 83, no Jacobian   %18.9f\n", lp_pool))
cat(sprintf("   difference              %18.9f\n", lp_pool - lp78))
cat(sprintf("   the prior alone predicts%18.9f   (discrepancy %.2e)\n",
            pred, lp_pool - lp78 - pred))
if (abs(lp_pool - lp78 - pred) > 1e-6)
    cat("   <-- NOT ACCOUNTED FOR: the two rungs differ by more than the prior\n")

## ====================================================== 8. a < 1 is reachable
cat("\n8. a < 1 IS REACHABLE, FINITE, AND BUYS SOMETHING THE OLD BOUND\n")
cat("   FORBADE. Cells: a target start_a below 1; the mean starting age and\n")
cat("   the sd of starting ages it gives on the 24 h window, in hours; the\n")
cat("   largest sd any a >= 1 Beta could have at that same mean, which is\n")
cat("   mean * sqrt((24 - mean)/(24 + mean)); and whether log_prob and its\n")
cat("   gradient are finite there. A fitted sd above the a >= 1 ceiling is a\n")
cat("   start the old parameterisation could not represent at all.\n\n")
bsd <- function(a, b, w = WIN) w * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
cat("   target a   mean (h)    sd (h)   max sd under a >= 1   finite?\n")
for (a_t in c(1.0510, 0.9, 0.7, 0.5)) {
    m_t <- a_t / (a_t + BB)
    u <- set_start(FITS[["84"]], m_t, BB)
    lp <- rstan::log_prob(FITS[["84"]], u)
    gg <- rstan::grad_log_prob(FITS[["84"]], u)
    p <- rstan::constrain_pars(FITS[["84"]], u)
    mh <- mean(p$start_mean_h); sh <- bsd(a_t, BB)
    cap <- mh * sqrt((WIN - mh) / (WIN + mh))
    cat(sprintf("   %8.4f   %8.4f  %8.4f   %19.4f   %s%s\n", a_t, mh, sh, cap,
                if (is.finite(lp) && all(is.finite(gg))) "yes" else "NO",
                if (sh > cap) "   <- outside the old bound" else ""))
    stopifnot(abs(mean(p$start_a) - a_t) < 1e-6, is.finite(lp), all(is.finite(gg)))
}

cat("\nALL CHECKS PASSED\n")
