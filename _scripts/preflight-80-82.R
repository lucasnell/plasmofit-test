## PRE-FLIGHT for entries 80, 81 and 82, before anything is submitted.
## 2026-12-05, Lucas: "do 1-3".
##
## WHAT THESE THREE ARE. The `n_c` ladder inside the entry-78 family, with
## ONLY `n_c` changed: 1024, 1536 and 384 against entry 78's 768. Section 2
## is the assertion that matters -- each data list must differ from entry
## 78's in `n_c` and NOTHING else, which makes the four fits a one-factor
## ladder.
##
## WHY UP. Entry 79 ties entry 78 on elpd, but the 2026-10-09 result is that
## both dispersion profiles SATURATE -- the data bound stage dispersion from
## above and not below -- so a flat elpd above 384 is what saturation
## predicts and cannot discriminate. The choice comes from outside the data:
## Park et al. (2020) imply `n_c` 450-1009, and the single-unit simulations
## make the risk one-sided (mean |bias| 0.69 h overshooting a 384 truth by a
## third, 3.39-3.70 h undershooting a 1024 truth), with undershooting biased
## LONG -- the direction of the whole discrepancy with Wockner et al.
##
## ON max_rel_diff. The model's own cross-check recomputes the trajectory
## with `matrix_exp`, which is O(n_c^3) and unaffordable at these meshes, so
## section 3 runs it at `n_c` 96 as the structural check only. The documented
## trend is 8.05e-13 at 96, 1.39e-12 at 192, 2.81e-12 at 384 (findings.md),
## roughly linear in `n_c`, which extrapolates to ~1e-11 at 1536 -- eleven
## orders below anything that matters. `_scripts/nc-accuracy-probe.R`
## measures it at the real meshes as far as matrix_exp remains affordable.
##
## WHAT IS CHECKED, per entry: the data list is built by the DRIVER'S OWN
## code path (CONFIGS parsed out of _scripts/wockner-fit.R and spliced with
## modifyList); the group counts; the free parameter count from
## get_num_upars() against the count the declarations imply, reported as both
## dof and rstan's unconstrained `upars` since the two differ wherever a
## unit_vector appears; finite log_prob; the analytic gradient against
## central finite differences; the matrix-exponential cross-check at n_c 96;
## and the trajectory combo count that sets the cost.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/preflight-80-82.R > _data/preflight-80-82-<date>.txt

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
MODEL <- c(pb_t0series_sd13_nc768  = "archer_fit_pooled_both",
           pb_t0series_sd13_nc1024 = "archer_fit_pooled_both",
           pb_t0series_sd13_nc1536 = "archer_fit_pooled_both",
           pb_t0series_sd13_nc384  = "archer_fit_pooled_both")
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
ENT <- list(c("78", "pb_t0series_sd13_nc768"),
            c("80", "pb_t0series_sd13_nc1024"),
            c("81", "pb_t0series_sd13_nc1536"),
            c("82", "pb_t0series_sd13_nc384"))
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

cat("\n2. ONE FACTOR, AND ONLY ONE. This is the assertion the ladder rests on:\n")
cat("   each of 80, 81 and 82 must differ from entry 78's data list in `n_c`\n")
cat("   and NOTHING else. Cells: the names of every element that differs,\n")
cat("   compared on value with attributes stripped. `y`, `ts` and the\n")
cat("   observation counts must NEVER appear -- all four fit the same 1130\n")
cat("   observations -- and nothing but n_c and any n_c-derived field should\n")
cat("   appear at all.\n\n")
d75 <- D[["78"]]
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
    cat(sprintf("   %s vs 78 differs in: %s\n", e[1], paste(dn, collapse = ", ")))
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

cat("\n4. COMBOS AND PROJECTED COST. The trajectory deduplication key is\n")
cat("   (grp_init, grp_R, grp_cl), so the combo count must be 14 for all\n")
cat("   four -- only n_c changes. Projected wall time uses the exponent\n")
cat("   measured from entries 78 and 79, which share everything but n_c and\n")
cat("   the R pooling: 14.4 ms per gradient at 384 against 81.5 at 768, so\n")
cat("   cost goes as n_c^2.50, against entry 78's measured 5.10 h.\n\n")
combos <- function(d) nrow(unique(data.frame(d$grp_init, d$grp_R, d$grp_cl)))
c75 <- combos(d75)
cat("   entry    n_c   combos   projected wall (h)   projected ms/grad\n")
for (e in ENT) {
    nc <- D[[e[1]]]$n_c; f <- (nc / 768)^2.50
    cat(sprintf("    %-3s   %5d     %4d   %18.1f   %17.1f%s\n", e[1], nc,
                combos(D[[e[1]]]), 5.10 * f, 81.5 * f,
                if (combos(D[[e[1]]]) == c75) "" else "   <-- COMBOS DIFFER"))
    stopifnot(combos(D[[e[1]]]) == c75)
}

cat("\nALL CHECKS PASSED\n")
