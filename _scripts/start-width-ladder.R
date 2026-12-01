## Design of the WINDOW-WIDTH ladder, wockner-fit.R entries 64-68.
## 2026-12-01, after Lucas's collaborator ruled out a post-inoculation
## developmental delay.
##
## WHY A LADDER. The 13 h ring-only window cannot fit these data: entries
## 55-57 all failed the gate, the ring-only start costs 29.8 log-likelihood
## units against a free start, and entry 63 put 13 of 14 units past 13 h
## (claude/findings.md). Widening the support is the remaining move. The
## whole inoculum stays CIRCULATING at t = 0, which every start_dist >= 1
## start does by construction.
##
## WHY THE CAP MOVES WITH THE WINDOW. `start_shape_cap` bounds the Beta
## shapes a, b, so together with the window it sets how NARROW the start can
## be, not only how wide: on [0, w] hours, Beta(a, b) has
##
##     sd = w sqrt( a b / ( (a + b)^2 (a + b + 1) ) ),
##
## which at a = b = cap is w / (2 sqrt(2 cap + 1)). Holding cap at 3 while
## widening to 34 h makes the NARROWEST attainable start 6.43 h, above the
## firm 5.9 h ceiling (the ages of a fully asynchronous donor's circulating
## iRBCs), and puts the whole prior above it. That rung would be
## misspecified, not wider, and the ladder would confound support with
## width. Each cap here is instead chosen so the prior mean sd of the
## starting ages stays at the 13 h rung's value, leaving the support as the
## only thing that changes.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/start-width-ladder.R > _data/start-width-ladder-2026-12-01.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(plasmofit); library(dplyr); library(readr)})
RUNGS <- list(c(13, 3), c(18, 7), c(24, 14), c(27, 18), c(34, 30))
N <- 200000
sdw <- function(a, b, w) w * sqrt(a * b / ((a + b)^2 * (a + b + 1)))
summ <- function(w, cap) {
    set.seed(1)
    s <- sdw(runif(N, 1, cap), runif(N, 1, cap), w)
    c(mean = mean(s), p = mean(s > 5.9), narrow = sdw(cap, cap, w), wide = w / sqrt(12))
}

cat("1. The chosen caps. Cells: the sd of the STARTING AGES in hours implied\n",
    "   by the Beta shapes, under the flat prior a, b ~ Uniform(1, cap) that\n",
    "   start_dist 1 uses; mean and P(.) are over ", format(N, big.mark = ","),
    " prior draws, narrowest is\n   a = b = cap and widest is the uniform start a = b = 1.\n\n", sep = "")
cat("   rung  window   cap   prior mean sd   P(sd > 5.9 h)   narrowest   widest\n")
for (i in seq_along(RUNGS)) {
    w <- RUNGS[[i]][1]; cap <- RUNGS[[i]][2]; s <- summ(w, cap)
    cat(sprintf("     %2d    %2g h  %4g        %.2f h          %.3f        %.2f h    %.2f h\n",
                63 + i, w, cap, s[1], s[2], s[3], s[4]))
}
cat("\n2. The alternative, holding the cap at 3. Same cells. The last two rungs\n",
    "   cannot represent a start narrower than the 5.9 h ceiling at all.\n\n", sep = "")
cat("   rung  window   cap   prior mean sd   P(sd > 5.9 h)   narrowest   widest\n")
for (i in seq_along(RUNGS)) {
    w <- RUNGS[[i]][1]; s <- summ(w, 3)
    cat(sprintf("     %2d    %2g h     3        %.2f h          %.3f        %.2f h    %.2f h\n",
                63 + i, w, s[1], s[2], s[3], s[4]))
}

cat("\n3. Each rung's data list through archer_stan_data(), and the compiled\n",
    "   model evaluated at one fixed unconstrained point. All five must have\n",
    "   the SAME parameter count, so the ladder compares like with like.\n\n", sep = "")
paras_df <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = interaction(trial, inoc_size, drop = TRUE) |> paste(),
           obs_error = interaction(trial, cohort, drop = TRUE) |> paste())
nps <- integer(0)
for (i in seq_along(RUNGS)) {
    w <- RUNGS[[i]][1]; cap <- RUNGS[[i]][2]
    d <- archer_stan_data(paras_df, series = "id", time = "time", abundance = "para",
                          grp_init = "inoc", grp_R = "trial", grp_cl = "trial",
                          grp_sd = "obs_error", calc_log_lik = 1L, sd_log10_total0 = 1,
                          n_c = 384L, start_dist = 1L, start_window = w,
                          start_shape_cap = cap, center_cl = 0L)
    f <- suppressWarnings(rstan::sampling(plasmofit:::stanmodels$archer_fit, data = d, chains = 1,
                                          iter = 1, refresh = 0, seed = 1, algorithm = "Fixed_param"))
    np <- rstan::get_num_upars(f); nps <- c(nps, np)
    set.seed(1); u <- rnorm(np, 0, 0.3)
    cat(sprintf("   rung %2d, window %2g h, cap %2g: %d parameters, log_prob %.1f, gradient all finite %s\n",
                63 + i, w, cap, np, rstan::log_prob(f, u), all(is.finite(rstan::grad_log_prob(f, u)))))
    stopifnot(d$start_window == w, d$start_shape_cap == cap, d$start_dist == 1L,
              d$center_cl == 0L, d$start_below == 0, d$start_delay == 0L,
              w < d$min_cl)
}
stopifnot(length(unique(nps)) == 1L)
cat(sprintf("\n   all five rungs have %d parameters; 34 h is the ceiling, since\n", nps[1]))
cat(sprintf("   archer_stan_data() requires start_window < min_cl (%g h).\n", 35))
cat("\nLADDER OK\n")
