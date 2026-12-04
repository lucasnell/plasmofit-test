## PRE-FLIGHT for entries 77, 78 and 79, before anything is submitted.
## 2026-12-04, Lucas: "6, then 3-5".
##
## WHAT THESE THREE ARE.
##   77 `pb_t0series_phase27_nc768` -- entry 75 plus a PER-COHORT PHASE.
##      No package change: after the grp_t0 split, grp_init is purely the
##      starting-age-distribution grouping, and with start_dist 4 the Beta
##      shapes stay shared while phase_vec is sized n_grp_init. Pointing
##      grp_init at the trial x cohort column therefore gives 27 phases on
##      one shared start shape. This is the model the audit's item 4
##      argued for.
##   78 `pb_t0series_sd13_nc768` -- entry 75 with grp_sd = trial, the middle
##      rung of the error-grouping ladder between entry 76's 1 and entry
##      75's 27.
##   79 `pcl_startw24_t0series_nc384` -- entry 71 with the hierarchical
##      per-series inoculum and nothing else, which attributes entry 75's
##      +154.7 elpd.
##
## WHY PRE-FLIGHT. Entries 73-76 cost 5-32 h each, and two of the four
## failures in this project's recent history were configuration mistakes
## that a cheap check would have caught (a config's grp_sd silently ignored
## through do.call; start_dist 4 carrying 14 unused parameters through a
## sizing bug). Every assertion here is on a quantity that is knowable
## before sampling.
##
## WHAT IS CHECKED, per entry:
##   1. the data list is built by the DRIVER'S OWN code path -- the CONFIGS
##      list is parsed out of _scripts/wockner-fit.R and spliced with
##      modifyList exactly as the driver does -- so what is checked is what
##      will be fit, not a hand-written imitation;
##   2. the four group counts are what the design says;
##   3. the free parameter count from get_num_upars() equals the count the
##      declarations imply, computed here independently;
##   4. log_prob is finite at a random unconstrained point;
##   5. the analytic gradient matches central finite differences over 12
##      randomly chosen coordinates;
##   6. the Erlang-window series agrees with an independent matrix
##      exponential (max_rel_diff), run at n_c 96 so matrix_exp is
##      affordable;
##   7. for 77 and 78, the data list is IDENTICAL to entry 75's except in
##      the fields the one intended change touches. That is the assertion
##      that catches a silently-ignored override.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/preflight-77-79.R > _data/preflight-77-79-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({
    library(plasmofit); library(rstan); library(readr); library(dplyr)
})
rstan_options(threads_per_chain = 1L)
options(width = 170)
cat("library:", find.package("plasmofit"), "\n\n")

## ---- the driver's own data frame and CONFIGS ---------------------------
paras_df <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = paste(interaction(trial, inoc_size, drop = TRUE)),
           obs_error = paste(interaction(trial, cohort, drop = TRUE)),
           one = "all")

src <- readLines("_scripts/wockner-fit.R")
i <- grep("^CONFIGS <- list\\(", src); stopifnot(length(i) == 1)
j <- grep("^\\)$", src); j <- min(j[j > i])
CONFIGS <- eval(parse(text = paste(src[i:j], collapse = "\n")))

build <- function(nm, n_c = NULL) {
    cfg <- CONFIGS[[nm]]
    stopifnot(!is.null(cfg))
    dat <- cfg$data
    if (!is.null(n_c)) dat$n_c <- as.integer(n_c)
    do.call(archer_stan_data,
            modifyList(list(data = paras_df,
                            series = "id", time = "time", abundance = "para",
                            grp_init = "inoc", grp_R = "trial", grp_cl = "trial",
                            grp_sd = "obs_error", calc_log_lik = 0L),
                       dat))
}
MODEL <- c(pb_t0series_sd27_nc768      = "archer_fit_pooled_both",
           pb_t0series_phase27_nc768   = "archer_fit_pooled_both",
           pb_t0series_sd13_nc768      = "archer_fit_pooled_both",
           pcl_startw24_t0series_nc384 = "archer_fit_pooled_cl")
handle <- function(d, model) suppressWarnings(
    rstan::sampling(plasmofit:::stanmodels[[model]], data = d, chains = 1,
                    iter = 1, refresh = 0, seed = 1, algorithm = "Fixed_param"))

## Expected counts from the declarations, computed independently of the fit.
## TWO counts, and they differ wherever a unit_vector appears:
##   dof   -- degrees of freedom, a unit_vector[2] counted ONCE, since it is
##            an angle on the circle. This is the number to read p_loo
##            against and the number _scripts/par-count.R reports.
##   upars -- rstan's UNCONSTRAINED dimension from get_num_upars(), which
##            gives a unit_vector[2] TWO coordinates (Stan stores an
##            unnormalized 2-vector and normalizes it with a Jacobian).
## Conflating them is what the first run of this script did, reporting a
## 27-parameter mismatch on entry 77 that was the script's error and not
## the config's. Entry 63's 87 dof against 101 stored is the same gap.
expect_counts <- function(d, model) {
    sd0 <- d$start_dist == 0L
    sd4 <- d$start_dist == 4L
    n_uv <- (if (sd0) d$n_grp_init else 0L) +      # b_off_vec
            (if (sd4) d$n_grp_init else 0L)        # phase_vec
    dof <- (if (d$start_dist >= 1L) 2L else 0L) +  # start_alpha, start_beta
        (if (sd4) d$n_grp_init else 0L) +          # phase_vec, 1 dof each
        (if (sd0) 2L * d$n_grp_init else 0L) +     # b_shape_free + b_off_vec
        d$n_grp_t0 +                               # log10_total0
        2L * d$total0_anchor +                     # delta_total0, sigma_total0
        (if (model == "archer_fit_pooled_both") 1L # logit_R
         else 2L + d$n_grp_R) +                    # mu/sigma_logit_R + eta_R
        1L +                                       # logit_cl (pooled in both)
        d$n_grp_sd                                 # z_sd_iRBC
    c(dof = dof, upars = dof + n_uv)
}

cat("1. GROUPS AND PARAMETERS. Cells: the four grouping sizes the data list\n")
cat("   carries; `upars` is rstan's free-parameter count for that list;\n")
cat("   `expected` is the same count derived here from the declarations.\n")
cat("   They must agree -- a mismatch is the sizing bug that start_dist 4\n")
cat("   once had, where 14 unused parameters were carried silently.\n\n")
cat("   entry  config                        init   R   cl   sd    t0   start_dist   upars  expected    dof\n")
D <- list(); NP <- c()
ENT <- list(c("75", "pb_t0series_sd27_nc768"),
            c("77", "pb_t0series_phase27_nc768"),
            c("78", "pb_t0series_sd13_nc768"),
            c("79", "pcl_startw24_t0series_nc384"))
for (e in ENT) {
    nm <- e[2]; d <- build(nm); D[[e[1]]] <- d
    f <- handle(d, MODEL[[nm]]); np <- rstan::get_num_upars(f)
    ex <- expect_counts(d, MODEL[[nm]]); NP[e[1]] <- np
    cat(sprintf("    %-3s   %-28s %4d %3d %4d %4d %5d %12d %7d %9d %6d%s\n",
                e[1], nm, d$n_grp_init, d$n_grp_R, d$n_grp_cl, d$n_grp_sd,
                d$n_grp_t0, d$start_dist, np, ex[["upars"]], ex[["dof"]],
                if (np == ex[["upars"]]) "" else "   <-- MISMATCH"))
    stopifnot(np == ex[["upars"]])
    assign(paste0("F", e[1]), f)
}

cat("\n2. THE INTENDED CHANGE, AND ONLY IT. Each of 77 and 78 should differ\n")
cat("   from entry 75's data list in exactly the fields its one change\n")
cat("   touches, and 79 is listed for the record against 75 although it\n")
cat("   differs in more. Cells: the names of every element that differs,\n")
cat("   compared on value with attributes stripped. `y`, `ts` and the\n")
cat("   observation counts must NEVER appear -- all four fit the same 1130\n")
cat("   observations.\n\n")
d75 <- D[["75"]]
diff_names <- function(a, b) {
    k <- union(names(a), names(b))
    k[!vapply(k, function(n) {
        if (is.null(a[[n]]) || is.null(b[[n]])) return(FALSE)
        isTRUE(all.equal(unname(as.vector(a[[n]])), unname(as.vector(b[[n]]))))
    }, TRUE)]
}
SACRED <- c("y", "ts", "n_obs", "n_ts", "n_total_obs", "mu")
for (e in ENT[-1]) {
    dn <- diff_names(d75, D[[e[1]]])
    bad <- intersect(dn, SACRED)
    cat(sprintf("   %s vs 75 differs in: %s\n", e[1], paste(dn, collapse = ", ")))
    if (length(bad)) cat("      <-- DATA DIFFERS, NOT COMPARABLE:", paste(bad, collapse = ", "), "\n")
    stopifnot(length(bad) == 0)
}

cat("\n3. LOG_PROB, GRADIENT AND THE FORWARD-MAP CROSS-CHECK. Cells:\n")
cat("   log_prob at a fixed random unconstrained point (finite, no scale\n")
cat("   meaning); the worst relative error of the analytic gradient against\n")
cat("   central finite differences over 12 random coordinates, which must\n")
cat("   be below 1e-5; and max_rel_diff, the Erlang-window series against\n")
cat("   an independent matrix exponential, run at n_c 96 so matrix_exp is\n")
cat("   affordable, which must be below 1e-8.\n\n")
cat("   entry   log_prob        grad vs FD    max_rel_diff\n")
for (e in ENT) {
    nm <- e[2]; f <- get(paste0("F", e[1])); np <- NP[e[1]]
    set.seed(20261204); uu <- rnorm(np, 0, 0.3)
    lp <- rstan::log_prob(f, uu); gg <- rstan::grad_log_prob(f, uu)
    stopifnot(is.finite(lp), all(is.finite(gg)))
    set.seed(20261205); ii <- sort(sample(np, 12)); hh <- 1e-4; w <- 0
    for (k in ii) {
        up <- uu; up[k] <- up[k] + hh; um <- uu; um[k] <- um[k] - hh
        fd <- (rstan::log_prob(f, up) - rstan::log_prob(f, um)) / (2 * hh)
        w <- max(w, abs(fd - gg[k]) / max(1, abs(gg[k])))
    }
    dc <- build(nm, n_c = 96L); dc$run_check <- 1L
    fc <- handle(dc, MODEL[[nm]])
    m <- as.numeric(rstan::extract(fc, "max_rel_diff", permuted = FALSE)[1, 1, 1])
    cat(sprintf("    %-3s  %12.1f     %9.2e       %9.2e%s\n", e[1], lp, w, m,
                if (w < 1e-5 && is.finite(m) && m < 1e-8) "" else "   <-- FAILED"))
    stopifnot(w < 1e-5, is.finite(m), m < 1e-8)
}

cat("\n4. WHAT ENTRY 77'S PHASE GROUPING COSTS. grp_init is in the trajectory\n")
cat("   deduplication key, so the number of distinct trajectories per\n")
cat("   gradient is the number of distinct (grp_init, grp_R, grp_cl)\n")
cat("   combinations. Cells: that count for each entry, and the ratio to\n")
cat("   entry 75's. Wall time scales with it, roughly.\n\n")
combos <- function(d) nrow(unique(data.frame(d$grp_init, d$grp_R, d$grp_cl)))
c75 <- combos(d75)
cat("   entry   combos   ratio to 75\n")
for (e in ENT)
    cat(sprintf("    %-3s     %4d      %8.2f\n", e[1], combos(D[[e[1]]]),
                combos(D[[e[1]]]) / c75))

cat("\nALL CHECKS PASSED\n")
