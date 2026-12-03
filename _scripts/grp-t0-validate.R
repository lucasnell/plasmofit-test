## Validate the grp_t0 refactor before anything samples with it. 2026-12-03.
##
## WHAT CHANGED. log10_total0 is a pure multiplicative scale on the
## trajectory -- the chain is linear and every start function returns
## total0 * softmax(...) -- measured to 6.7e-16 in
## _data/nc-choice-probe-2026-12-03.txt. It used to be built INTO the
## trajectory, which put it in the deduplication key (grp_init, grp_cl,
## grp_R) and meant a per-series inoculum cost one trajectory per series.
## It is now applied per observation AFTER the deduplicated trajectory, and
## is indexed by a NEW grouping `grp_t0` that archer_stan_data() defaults to
## the grp_init column.
##
## NOTE FOR REUSING OLD DATA LISTS. Every saved _data/wock-data-*.rds predates
## the change and lacks n_grp_t0 and grp_t0. The new Stan models require both,
## so a saved list must be patched with add_t0() below before it will run.
##
## MODES (T0_VALIDATE):
##   old  in the LIVE library, which still holds the pre-change build:
##        log_prob and grad_log_prob of two production data lists at K fixed
##        unconstrained points, saved to _data/grp-t0-validate-old.rds.
##          A. entry 71, pooled_cl, start_dist 1, 24 h window, n_c 384
##          B. entry 54, no_pool,   start_dist 0, whole cycle,  n_c 384
##   new  in the SCRATCH library /home2/lan68/plasmofit/.Rlib-t0:
##          A, B. the same two at the same points: the refactor must leave
##             every existing model bit-for-bit, to rounding.
##          C. grp_init collapsed to ONE level against grp_init = 14, both
##             with grp_t0 = 14 and start_dist 1 (where the start is shared,
##             so the two are the same model). Identical log_prob and
##             gradient, and the combo count must fall from 14 to 1.
##          D. grp_t0 = series (177) with grp_init = 1: parameter count,
##             finite log_prob, and the gradient against central finite
##             differences.
##          E. Stan's own log_lik under D against an R-side reconstruction
##             that applies each series' total0 to its own trajectory.
##          F. run_check at n_c 96 under D: max_rel_diff against an
##             independent matrix exponential.
##          G. archer_stan_data(grp_init = "one", grp_t0 = "id") built from
##             the csv must equal the hand-patched list used in C-F.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   T0_VALIDATE=old Rscript --vanilla _scripts/grp-t0-validate.R
##   T0_VALIDATE=new Rscript --vanilla _scripts/grp-t0-validate.R > _data/grp-t0-validate-<date>.txt

MODE <- Sys.getenv("T0_VALIDATE", "new")
LIVE <- "/home/lan68/R/x86_64-pc-linux-gnu-library/4.6"
DEV  <- Sys.getenv("T0_VALIDATE_LIB", "/home2/lan68/plasmofit/.Rlib-t0")
## DEV holds only plasmofit, so LIVE stays on the path behind it for the
## dependencies; DEV first means its plasmofit is the one that loads.
.libPaths(if (MODE == "old") LIVE else c(DEV, LIVE))
suppressPackageStartupMessages({library(plasmofit); library(rstan)})
rstan_options(threads_per_chain = 1L)
options(width = 150)
REF <- "_data/grp-t0-validate-old.rds"
K <- 8L
cat("library:", find.package("plasmofit"), "\n\n")

suppressPackageStartupMessages({library(readr); library(dplyr)})
paras_df <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = paste(interaction(trial, inoc_size, drop = TRUE)),
           obs_error = paste(interaction(trial, cohort, drop = TRUE)),
           one = "all")

d71 <- readRDS("_data/wock-data-pcl_startw24_ad99_nc384_t-pinned.rds")
## Entry 54's SAVED list predates start_dist and will not load into either
## build, so case B rebuilds its configuration from the csv instead: the
## same columns, sd_log10_total0 = 1, n_c 384, start_dist 0 (the default),
## b_shape free. The point of B is to exercise the start_dist 0 code path
## on both builds, which this does.
d54 <- archer_stan_data(paras_df, series = "id", time = "time",
                        abundance = "para", grp_init = "inoc",
                        grp_R = "trial", grp_cl = "trial", grp_sd = "obs_error",
                        sd_log10_total0 = 1, n_c = 384L, calc_log_lik = 0L)

## Saved data lists predate grp_t0; the new models need it. Defaulting it to
## grp_init is exactly what those lists meant.
add_t0 <- function(d) {
    if (!is.null(d$n_grp_t0)) return(d)
    d$n_grp_t0 <- d$n_grp_init; d$grp_t0 <- d$grp_init; d
}
handle <- function(d, model) suppressWarnings(
    rstan::sampling(plasmofit:::stanmodels[[model]], data = d, chains = 1,
                    iter = 1, refresh = 0, seed = 1, algorithm = "Fixed_param"))
probe <- function(d, model, seed) {
    f <- handle(d, model); np <- rstan::get_num_upars(f)
    set.seed(seed); U <- matrix(rnorm(K * np, 0, 0.5), K, np)
    list(np = np,
         lp = vapply(seq_len(K), \(i) rstan::log_prob(f, U[i, ]), 0),
         gr = t(vapply(seq_len(K), \(i) rstan::grad_log_prob(f, U[i, ]), numeric(np))))
}

if (MODE == "old") {
    r <- list(A = probe(d71, "archer_fit_pooled_cl", 20261203),
              B = probe(d54, "archer_fit", 20261204))
    saveRDS(r, REF)
    cat(sprintf("A entry 71 pooled_cl: %d parameters, log_prob %.6f to %.6f\n",
                r$A$np, min(r$A$lp), max(r$A$lp)))
    cat(sprintf("B entry 54 no_pool:   %d parameters, log_prob %.6f to %.6f\n",
                r$B$np, min(r$B$lp), max(r$B$lp)))
    cat("\nreference written to ", REF, "\nDONE\n", sep = "")
    quit(save = "no")
}

stopifnot(file.exists(REF))
ref <- readRDS(REF)

cat("A-B. THE REFACTOR MUST CHANGE NOTHING THAT EXISTED. log_prob and\n")
cat("   grad_log_prob of two production data lists at the same K = 8 fixed\n")
cat("   unconstrained points as the pre-change build evaluated. Cells: the\n")
cat("   worst absolute difference in log_prob over the 8 points, and the\n")
cat("   worst absolute difference in any gradient component over the 8\n")
cat("   points and all parameters. Both must be rounding.\n\n")
cat("   case                                      n_par   worst |d log_prob|   worst |d gradient|\n")
worstAB <- 0
for (cs in list(list("A", d71, "archer_fit_pooled_cl", 20261203,
                     "entry 71, pooled_cl, start_dist 1, 24 h"),
                list("B", d54, "archer_fit", 20261204,
                     "entry 54, no_pool, start_dist 0, whole cycle"))) {
    nm <- cs[[1]]; p <- probe(add_t0(cs[[2]]), cs[[3]], cs[[4]])
    stopifnot(p$np == ref[[nm]]$np)
    dl <- max(abs(p$lp - ref[[nm]]$lp)); dg <- max(abs(p$gr - ref[[nm]]$gr))
    worstAB <- max(worstAB, dl, dg)
    cat(sprintf("   %s %-40s %4d   %18.3e   %17.3e\n", nm, cs[[5]], p$np, dl, dg))
}
cat(sprintf("\n   worst over both: %.3e\n", worstAB))
stopifnot(worstAB < 1e-8)

cat("\nC. COLLAPSING grp_init MUST NOT CHANGE THE MODEL when the start is\n")
cat("   shared. With start_dist 1 every unit gets the same Beta, so one\n")
cat("   grp_init level and 14 are the same model; only the trajectory combo\n")
cat("   count differs. Cells: worst absolute difference in log_prob over 8\n")
cat("   points, worst in any gradient component, and the parameter count,\n")
cat("   which must be equal.\n\n")
d14 <- add_t0(d71)
d1  <- d14
d1$n_grp_init <- 1L; d1$grp_init <- rep(1L, d14$n_ts)
## as.array, not [1]: a length-1 R vector has no dim, and Stan rejects it
## for a `vector[1]` declaration ("dims declared=(1); dims found=()")
d1$mean_log_b_shape <- as.array(d14$mean_log_b_shape[1])
d1$sd_log_b_shape   <- as.array(d14$sd_log_b_shape[1])
p14 <- probe(d14, "archer_fit_pooled_cl", 20261205)
p1  <- probe(d1,  "archer_fit_pooled_cl", 20261205)
cat(sprintf("   grp_init 14 levels: %d parameters;  grp_init 1 level: %d parameters\n",
            p14$np, p1$np))
stopifnot(p14$np == p1$np)
cat(sprintf("   worst |d log_prob| %.3e   worst |d gradient| %.3e\n",
            max(abs(p14$lp - p1$lp)), max(abs(p14$gr - p1$gr))))
stopifnot(max(abs(p14$lp - p1$lp)) < 1e-8, max(abs(p14$gr - p1$gr)) < 1e-8)

cat("\nD. PER-SERIES log10_total0. grp_init = 1, grp_t0 = series (177).\n")
cat("   Cells: the parameter count against the 2 start shapes + 177 total0 +\n")
cat("   mu_logit_R + sigma_logit_R + 13 eta_R + logit_cl + 27 z_sd_iRBC = 222\n")
cat("   the declarations imply; log_prob at the first fixed point; and the\n")
cat("   worst relative difference between grad_log_prob and a central finite\n")
cat("   difference over 12 randomly chosen coordinates at h = 1e-4.\n\n")
dS <- d1
dS$n_grp_t0 <- d1$n_ts; dS$grp_t0 <- seq_len(d1$n_ts)
dS$mean_log10_total0 <- rep(d1$mean_log10_total0[1], dS$n_grp_t0)
dS$sd_log10_total0   <- rep(d1$sd_log10_total0[1],   dS$n_grp_t0)
dS$anchor_log10_total0 <- rep(0, dS$n_grp_t0)
fS <- handle(dS, "archer_fit_pooled_cl"); npS <- rstan::get_num_upars(fS)
cat(sprintf("   parameters: %d (expected 222)\n", npS))
stopifnot(npS == 222L)
set.seed(20261206); u <- rnorm(npS, 0, 0.3)
lp0 <- rstan::log_prob(fS, u); g <- rstan::grad_log_prob(fS, u)
cat(sprintf("   log_prob %.6f, all gradient components finite: %s\n",
            lp0, all(is.finite(g))))
stopifnot(is.finite(lp0), all(is.finite(g)))
set.seed(20261207); idx <- sort(sample(npS, 12)); h <- 1e-4; worstD <- 0
for (j in idx) {
    up <- u; up[j] <- up[j] + h; um <- u; um[j] <- um[j] - h
    fd <- (rstan::log_prob(fS, up) - rstan::log_prob(fS, um)) / (2 * h)
    worstD <- max(worstD, abs(fd - g[j]) / max(1, abs(g[j])))
}
cat(sprintf("   worst relative gradient error against central differences: %.3e\n", worstD))
stopifnot(worstD < 1e-5)

cat("\nE. STAN'S log_lik AGAINST AN R-SIDE RECONSTRUCTION. Under D, each\n")
cat("   series' predicted curve is its own 10^log10_total0 times the single\n")
cat("   shared trajectory. This rebuilds all 1130 values in R from\n")
cat("   ew_poly_series_win and compares them with the model's generated\n")
cat("   quantity. Cells: the worst absolute difference over 1130 entries.\n\n")
dE <- dS; dE$calc_log_lik <- 1L
fE <- handle(dE, "archer_fit_pooled_cl")
pars <- rstan::constrain_pars(fE, u)
ll_stan <- rstan::extract(fE, "log_lik", permuted = FALSE)[1, 1, ]
## the Fixed_param handle sampled at its own inits, so read THOSE parameters
pu <- rstan::unconstrain_pars(fE, rstan::get_inits(fE)[[1]])
pars <- rstan::constrain_pars(fE, pu)
cl <- pars$cycle_length[1]; Rv <- pars$R; lt0 <- pars$log10_total0
sa <- pars$start_a[1]; sb <- pars$start_b[1]; sdv <- pars$sd_iRBC
n_c <- dE$n_c; W <- dE$start_window
M <- ceiling(max(dE$ts) / dE$min_cl) + 4; r_max <- M * n_c + n_c
lgam <- lgamma(1:r_max); rl1 <- (1:r_max) - 1
start_idx <- cumsum(c(1L, head(dE$n_obs, -1))); end_idx <- cumsum(dE$n_obs)
y_trans <- log10(dE$y + 1); ll_R <- numeric(dE$n_total_obs)
for (i in seq_len(dE$n_ts)) {
    k <- start_idx[i]:end_idx[i]; tsi <- dE$ts[k]
    tau <- n_c * tsi / cl
    rlo <- as.integer(pmax(1, floor(tau - 10 * sqrt(tau))))
    rhi <- as.integer(ceiling(tau + 10 * sqrt(tau)))
    yv <- plasmofit:::ew_poly_series_win(cl, n_c, W, sa, sb, 0,
                                         Rv[dE$grp_R[i]], dE$mu, length(tsi), tsi,
                                         as.integer(M), as.integer(r_max), lgam, rl1,
                                         rlo, rhi,
                                         as.integer(pmax(1, ceiling(rlo / n_c - 1))),
                                         as.integer(floor((rhi - 2) / n_c + 1)))
    yv <- yv * 10^lt0[dE$grp_t0[i]]
    ll_R[k] <- dnorm(y_trans[k], log10(yv + 1), sdv[dE$grp_sd[i]], log = TRUE)
}
cat(sprintf("   worst |Stan log_lik - R reconstruction| over %d entries: %.3e\n",
            length(ll_R), max(abs(ll_stan - ll_R))))
stopifnot(max(abs(ll_stan - ll_R)) < 1e-8)

cat("\nF. THE MATRIX-EXPONENTIAL CROSS-CHECK under D, at n_c 96 so the\n")
cat("   matrix_exp is affordable. max_rel_diff is the largest relative\n")
cat("   difference between the Erlang-window likelihood path and an\n")
cat("   independent matrix exponential of the same starting state, over\n")
cat("   every series and observation time.\n\n")
dF <- dS; dF$n_c <- 96L; dF$run_check <- 1L
fF <- handle(dF, "archer_fit_pooled_cl")
mrd <- as.numeric(rstan::extract(fF, "max_rel_diff", permuted = FALSE)[1, 1, 1])
cat(sprintf("   max_rel_diff %.3e\n", mrd))
stopifnot(is.finite(mrd), mrd < 1e-8)

cat("\nG. THE R BUILDER. archer_stan_data(grp_init = \"one\", grp_t0 = \"id\")\n")
cat("   built from the csv must reproduce the hand-patched list used above,\n")
cat("   element by element, for every element both carry.\n\n")
dG <- archer_stan_data(paras_df, series = "id", time = "time", abundance = "para",
                       grp_init = "one", grp_R = "trial", grp_cl = "trial",
                       grp_sd = "obs_error", grp_t0 = "id",
                       sd_log10_total0 = 1, n_c = 384L, start_dist = 1L,
                       start_window = 24, start_shape_cap = 14, center_cl = 0L,
                       ## match dS, which inherited this from entry 71's
                       ## saved list; it is a switch, not part of the model
                       calc_log_lik = as.integer(dS$calc_log_lik))
shared <- intersect(names(dG), names(dS))
bad <- shared[!vapply(shared, \(k) isTRUE(all.equal(unname(as.vector(dG[[k]])),
                                                    unname(as.vector(dS[[k]])),
                                                    tolerance = 1e-12)), TRUE)]
cat(sprintf("   %d shared elements; differing: %s\n", length(shared),
            if (length(bad) == 0) "none" else paste(bad, collapse = ", ")))
cat(sprintf("   n_grp_init %d, n_grp_t0 %d, n_grp_R %d, n_grp_cl %d, n_grp_sd %d\n",
            dG$n_grp_init, dG$n_grp_t0, dG$n_grp_R, dG$n_grp_cl, dG$n_grp_sd))
stopifnot(length(bad) == 0, dG$n_grp_init == 1L, dG$n_grp_t0 == 177L)

cat("\nH. WHAT THE REFACTOR BOUGHT. Milliseconds per grad_log_prob call,\n")
cat("   median of 20, single-threaded, at a fixed unconstrained point. The\n")
cat("   fitted entry 71 measured 16.7 ms per gradient in production\n")
cat("   (claude/findings.md, \"Pooling cycle_length\"), which is the figure\n")
cat("   the first row should land near. `combos` is the number of distinct\n")
cat("   trajectories one gradient evaluates.\n\n")
bench <- function(d, lab, combos) {
    f <- handle(d, "archer_fit_pooled_cl"); np <- rstan::get_num_upars(f)
    set.seed(1); uu <- rnorm(np, 0, 0.3)
    rstan::grad_log_prob(f, uu)
    tm <- median(replicate(20, system.time(rstan::grad_log_prob(f, uu))[["elapsed"]]))
    cat(sprintf("   %-46s combos %3d   n_par %3d   %7.1f ms\n", lab, combos, np, 1000 * tm))
    1000 * tm
}
dH <- dS; dH$calc_log_lik <- 0L
dH768 <- dH; dH768$n_c <- 768L
d14H <- d14; d14H$calc_log_lik <- 0L
## The brute-force alternative the refactor was meant to avoid: grp_init =
## series, so log10_total0 is per series WITHOUT the split and the combo key
## carries all 177. Measured here rather than assumed, because the case for
## the refactor rested on this being much slower.
dBF <- dH; dBF$n_grp_init <- dH$n_ts; dBF$grp_init <- seq_len(dH$n_ts)
dBF$mean_log_b_shape <- rep(d14$mean_log_b_shape[1], dH$n_ts)
dBF$sd_log_b_shape   <- rep(d14$sd_log_b_shape[1],   dH$n_ts)
dBF768 <- dBF; dBF768$n_c <- 768L
t14  <- bench(d14H,   "entry 71 as run, n_c 384", 14)
t1   <- bench(dH,     "grp_init 1, grp_t0 = series, n_c 384", 1)
tBF  <- bench(dBF,    "grp_init = series (brute force), n_c 384", 177)
t768 <- bench(dH768,  "grp_init 1, grp_t0 = series, n_c 768", 1)
tBF8 <- bench(dBF768, "grp_init = series (brute force), n_c 768", 177)
cat(sprintf("\n   per-series total0 at n_c 384 costs %.2fx entry 71 with the split and\n", t1 / t14))
cat(sprintf("   %.2fx without it; at n_c 768, %.2fx and %.2fx.\n",
            tBF / t14, t768 / t14, tBF8 / t14))

cat("\nI. THE EXACT DATA LISTS ENTRIES 75 AND 76 WILL FIT, built the way the\n")
cat("   driver builds them. Both are pooled_both (one R, one cycle_length),\n")
cat("   a shared Beta start on [0, 24 h] with cap 14, grp_t0 = series so\n")
cat("   log10_total0 is per series and hierarchical (anchor 0 with a free\n")
cat("   common mean delta_total0 and a free sd sigma_total0, half-normal(0,\n")
cat("   1)), n_c 768. 75 keeps the 27 trial x cohort error groups; 76 has\n")
cat("   one sd_iRBC for everything. Cells: the parameter count against what\n")
cat("   the declarations imply; log_prob at a fixed point; the worst\n")
cat("   relative gradient error against central differences over 12\n")
cat("   coordinates; and max_rel_diff from the matrix-exponential\n")
cat("   cross-check, run at n_c 96 so matrix_exp is affordable.\n\n")
mk <- function(grp_sd_col, n_c) archer_stan_data(
    paras_df, series = "id", time = "time", abundance = "para",
    grp_init = "inoc", grp_R = "trial", grp_cl = "trial",
    grp_sd = grp_sd_col, grp_t0 = "id",
    sd_log10_total0 = 1, n_c = n_c, start_dist = 1L, start_window = 24,
    start_shape_cap = 14, center_cl = 0L,
    anchor_log10_total0 = rep(0, 177), sd_bs_total0 = 1, calc_log_lik = 0L)
cat("   entry   grp_sd groups   n_par (expected)   log_prob      grad vs FD   max_rel_diff\n")
for (cs in list(list(75, "obs_error", 210L), list(76, "one", 184L))) {
    d <- mk(cs[[2]], 768L)
    f <- handle(d, "archer_fit_pooled_both"); np <- rstan::get_num_upars(f)
    set.seed(20261208); uu <- rnorm(np, 0, 0.3)
    lp <- rstan::log_prob(f, uu); gg <- rstan::grad_log_prob(f, uu)
    stopifnot(np == cs[[3]], is.finite(lp), all(is.finite(gg)))
    set.seed(20261209); ii <- sort(sample(np, 12)); hh <- 1e-4; w <- 0
    for (j in ii) {
        up <- uu; up[j] <- up[j] + hh; um <- uu; um[j] <- um[j] - hh
        fd <- (rstan::log_prob(f, up) - rstan::log_prob(f, um)) / (2 * hh)
        w <- max(w, abs(fd - gg[j]) / max(1, abs(gg[j])))
    }
    dc <- mk(cs[[2]], 96L); dc$run_check <- 1L
    fc <- handle(dc, "archer_fit_pooled_both")
    m <- as.numeric(rstan::extract(fc, "max_rel_diff", permuted = FALSE)[1, 1, 1])
    stopifnot(w < 1e-5, is.finite(m), m < 1e-8)
    cat(sprintf("     %d        %3d          %3d (%3d)     %12.1f     %9.2e      %9.2e\n",
                cs[[1]], d$n_grp_sd, np, cs[[3]], lp, w, m))
}

cat("\nALL CHECKS PASSED\n")
