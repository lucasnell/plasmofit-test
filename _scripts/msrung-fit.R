## THE (MEAN, SPREAD) RUNG: start_dist 6, fitted from a STANDALONE program.
## 2026-12-15, Lucas: "how 85 compares to the version you described where
## each trial gets its own m_g and s_g" and "do it; use 4 folds and 4
## chains".
##
## WHAT THE RUNG IS. Entry 85 has a per-trial start LOCATION and ONE shared
## `start_beta`, which makes each trial's sd of starting ages a
## deterministic function of its mean -- 2.634 h at Mefloquine's 1.110 h,
## saturating near 5.15-5.18 h past 7 h. `start_dist` 6 makes the SPREAD
## hierarchical too, by sampling where it sits in the band its own mean
## allows:
##
##     m_g = inv_logit(mu_start_m + sigma_start_m z_start_m[g])
##     p_g = inv_logit(eta_start_s + sigma_start_s z_start_s[g])
##     s_g = s_lo(m_g) + (s_hi(m_g) - s_lo(m_g)) p_g
##     nu_g = m_g(1-m_g)/s_g^2 - 1,  a_g = m_g nu_g,  b_g = (1-m_g) nu_g
##
## with s_hi the b = 1 limit and s_lo the `start_shape_cap` limit, so both
## bounds hold by construction and no chain has a boundary to press against.
## **sigma_start_s is the estimand**, and sigma_start_s = 0 reproduces entry
## 85 to about 0.07 h of sd at the tightest trial, because entry 85's shared
## `start_beta` sits at p = 0.574 to 0.605 in every one of the 13 trials
## (`claude/start-dist-design.md`).
##
## WHY A SEPARATE DRIVER. The model is not in the package. Installing it
## would recompile the Stan programs under SLURM 36113, which is running
## against the installed binary, so it is compiled STANDALONE to
## `_data/stanmodel-pooled_both-ms.rds` and fitted from here. The data list
## is still built by `archer_stan_data()` with entry 85's own arguments and
## then has `start_dist` set to 6 and the three new prior fields added, so
## it differs from entry 85's in exactly those four places -- asserted below
## at startup, not assumed.
##
## It honours the same chain/merge contract as `_scripts/wockner-fit.R`, so
## `_scripts/wockner-fit-pinned.sh` drives it through `WOCKFIT_SCRIPT`.
##
##   MSRUNG_FOLD   0 (default) fits all 1130 observations; 1..4 applies the
##                 FOUR-FOLD cohort mask ho_c4_<k> from
##                 `_scripts/kfold-cohort-folds.R`, the same assignment
##                 entries 107-114 use.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   sbatch --array=1 --cpus-per-task=32 --mem=64G \
##     --export=ALL,WOCKFIT_CHAINS=4,WOCKFIT_SCRIPT=_scripts/msrung-fit.R,MSRUNG_FOLD=0 \
##     _scripts/wockner-fit-pinned.sh

LIB <- Sys.getenv("WOCKFIT_LIB", "")
.libPaths(if (nzchar(LIB)) c(LIB, .libPaths()) else
          "/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(plasmofit); library(rstan); library(readr); library(dplyr)})
options(width = 170)

## the pinned driver sets --chdir to _data/
if (!file.exists("_scripts/msrung-fit.R") &&
    file.exists("../_scripts/msrung-fit.R")) setwd("..")

MODE   <- Sys.getenv("WOCKFIT_MODE", "chain")
stopifnot(MODE %in% c("chain", "merge", "data"))
N_CHAINS <- as.integer(Sys.getenv("WOCKFIT_CHAINS", "4"))
NTHR   <- as.integer(Sys.getenv("WOCKFIT_THREADS", "4"))
rstan_options(threads_per_chain = NTHR)
WARMUP <- 700L; ITER <- 1000L + WARMUP
SEED   <- as.integer(Sys.getenv("WOCKFIT_SEED", "538065874"))
FOLD   <- as.integer(Sys.getenv("MSRUNG_FOLD", "0"))
stopifnot(FOLD >= 0L, FOLD <= 4L)
SUFFIX <- Sys.getenv("WOCKFIT_SUFFIX", "")
NAME   <- sprintf("msrung%s%s", if (FOLD > 0L) sprintf("_kq%d", FOLD) else "", SUFFIX)

## ------------------------------------------------------------- the data
paras_df <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = interaction(trial, inoc_size, drop = TRUE) |> paste(),
           obs_error = interaction(trial, cohort, drop = TRUE) |> paste(),
           one = "all")
source("_scripts/kfold-cohort-folds.R", local = TRUE)
fo4 <- cohort_folds(paras_df, K_FOLDS_4)
paras_df$.fold4 <- fo4$fold[match(paras_df$obs_error, fo4$obs_error)]
stopifnot(!anyNA(paras_df$.fold4))
for (k in seq_len(K_FOLDS_4))
    paras_df[[sprintf("ho_c4_%d", k)]] <- as.integer(paras_df$.fold4 == k)
paras_df$.fold4 <- NULL

## entry 85's arguments, verbatim
E85 <- list(sd_log10_total0 = 1, n_c = 768L, start_dist = 5L,
            start_window = 24, start_shape_cap = 14, center_cl = 0L,
            grp_t0 = "id", grp_sd = "trial", grp_start = "trial",
            anchor_log10_total0 = rep(0, 177), sd_bs_total0 = 1)
d <- do.call(archer_stan_data,
             c(list(data = paras_df, series = "id", time = "time",
                    abundance = "para", grp_init = "inoc", grp_R = "trial",
                    grp_cl = "trial", calc_log_lik = 1L), E85,
               if (FOLD > 0L) list(hold_out = sprintf("ho_c4_%d", FOLD)) else list()))

## ---- the four changes from entry 85, and an assertion that they are the only ones
d85 <- d
d$start_dist   <- 6L
d$mean_start_s <- 0
d$sd_start_s   <- 1
d$sd_bs_start_s <- 0.5
dif <- union(names(d), names(d85))
dif <- dif[!vapply(dif, function(f) identical(d[[f]], d85[[f]]), TRUE)]
stopifnot(setequal(dif, c("start_dist", "mean_start_s", "sd_start_s", "sd_bs_start_s")))

cat(sprintf("msrung: %s | fold %d | %d chains, %d threads, seed %d\n",
            NAME, FOLD, N_CHAINS, NTHR, SEED))
cat(sprintf("  %d series, %d observations, n_c = %d; groups init/R/cl/sd/t0/start: %d/%d/%d/%d/%d/%d\n",
            d$n_ts, d$n_total_obs, d$n_c, d$n_grp_init, d$n_grp_R, d$n_grp_cl,
            d$n_grp_sd, d$n_grp_t0, d$n_grp_start))
cat(sprintf("  hold_out: %d of %d masked; start_dist %d; priors on the spread: N(%g, %g), half-N(0, %g)\n",
            sum(d$hold_out), length(d$hold_out), d$start_dist,
            d$mean_start_s, d$sd_start_s, d$sd_bs_start_s))

MODEL <- readRDS("_data/stanmodel-pooled_both-ms.rds")
chain_path <- function(k) sprintf("_data/wock-chain-%s-%d.rds", NAME, k)

if (MODE == "data") {
    saveRDS(d, sprintf("_data/wock-data-%s.rds", NAME))
    cat("data mode: wrote the data list; not sampling\n"); quit(save = "no")
}

## ------------------------------------------------------------- the init
## Entry 85's validated point carries over for the MEAN; the SPREAD starts
## at entry 85's own band position, logit(0.58) = 0.323, with a small
## between-trial sd. That is the model being generalised, so it is the
## natural interior point, and it does NOT touch cycle_length.
source("_scripts/make-init-fn.R", local = TRUE)
make_init <- function(k) {
    z <- readRDS("_data/init-pb_start13_sd13_nc768.rds")$init
    x <- list(mu_start_m = z$mu_start_m, sigma_start_m = z$sigma_start_m,
              z_start_m = z$z_start_m,
              eta_start_s = array(0.323, 1))
    if (d$n_grp_start > 1L) {
        x$sigma_start_s <- array(0.30, 1)
        x$z_start_s <- rep(0, d$n_grp_start)
    }
    if (k == 1L) return(x)
    set.seed(SEED + 1000L * k)
    x$mu_start_m    <- jit_keep(x$mu_start_m, 0.30, -4, 1)
    x$sigma_start_m <- jit_keep(x$sigma_start_m, 0.20, 0.02, 3)
    x$z_start_m     <- jit_keep(x$z_start_m, 0.30)
    x$eta_start_s   <- jit_keep(x$eta_start_s, 0.60, -3, 3)
    x$sigma_start_s <- jit_keep(x$sigma_start_s, 0.20, 0.02, 3)
    x$z_start_s     <- jit_keep(x$z_start_s, 0.30)
    x
}

if (MODE == "chain") {
    k <- as.integer(Sys.getenv("WOCKFIT_CHAIN", "1"))
    stopifnot(k >= 1L, k <= N_CHAINS)
    if (file.exists(chain_path(k))) { cat("  chain", k, "exists; skipping\n"); quit(save = "no") }
    fk <- rstan::sampling(MODEL, data = d, chains = 1L, iter = ITER,
                          warmup = WARMUP, seed = SEED, chain_id = k,
                          init = list(make_init(k)),
                          control = list(adapt_delta = 0.99, max_treedepth = 12))
    saveRDS(list(fit = fk, data = d, chain = k, seed = SEED), chain_path(k))
    cat("\nFinished chain", k, "of", NAME, "\n"); print(rstan::get_elapsed_time(fk))
    quit(save = "no")
}

## -------------------------------------------------------------- the merge
paths <- vapply(seq_len(N_CHAINS), chain_path, character(1))
if (!all(file.exists(paths)))
    stop("merge: missing chain files: ", paste(paths[!file.exists(paths)], collapse = ", "))
parts <- lapply(paths, readRDS)
for (pt in parts) stopifnot(identical(pt$data, d), pt$seed == SEED)
stopifnot(identical(vapply(parts, `[[`, integer(1), "chain"), seq_len(N_CHAINS)))
f <- rstan::sflist2stanfit(lapply(parts, `[[`, "fit"))
rm(parts); gc()
saveRDS(f, sprintf("_data/wock-fit-%s.rds", NAME))
saveRDS(d, sprintf("_data/wock-data-%s.rds", NAME))

s <- summary(f)$summary; ok <- is.finite(s[, "Rhat"])
lpc <- apply(rstan::extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
cat(sprintf("\nFinished %s\n  max R-hat %.3f %s | min ESS %.0f | divergent %d | lp__ spread %.1f | slowest %.2f h\n",
            NAME, max(s[ok, "Rhat"]), if (max(s[ok, "Rhat"]) < 1.05) "P" else "F",
            min(s[ok, "n_eff"], na.rm = TRUE),
            sum(rstan::get_divergent_iterations(f)), diff(range(lpc)),
            max(rowSums(rstan::get_elapsed_time(f))) / 3600))
g <- function(q) as.vector(rstan::extract(f, q, permuted = FALSE))
cat(sprintf("  cycle_length %.3f [%.3f, %.3f] | R %.3f\n", mean(g("cycle_length")),
            quantile(g("cycle_length"), .025), quantile(g("cycle_length"), .975), mean(g("R"))))
if (d$n_grp_start > 1L) {
    sh <- rstan::extract(f, "start_sd_h", permuted = FALSE)
    sg <- g("sigma_start_s")
    cat(sprintf("  sigma_start_s %.4f [%.4f, %.4f] (logit of band position; 0 = entry 85)\n",
                mean(sg), quantile(sg, .025), quantile(sg, .975)))
    cat(sprintf("  start_sd_h over the %d trials: %.3f to %.3f h; sd of the group sds %.3f h\n",
                dim(sh)[3], min(apply(sh, 3, mean)), max(apply(sh, 3, mean)),
                mean(apply(matrix(aperm(sh, c(3, 1, 2)), nrow = dim(sh)[3]), 2, sd))))
}
cat("\nDONE\n")
