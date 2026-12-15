## PREFLIGHT FOR THE (mean, spread) RUNG, start_dist 6. 2026-12-15.
##
## Nothing here samples. It checks what would waste node time if wrong:
##   1. the data list differs from entry 85's in exactly four fields;
##   2. the free parameter count is 224 -- entry 85's 210, plus eta_start_s,
##      sigma_start_s and z_start_s[13], minus the now-derived start_beta;
##   3. the band transform ROUND-TRIPS: entry 85's fitted (a, b) -> (m, s)
##      -> p -> (a, b) returns what it started from, which is the algebraic
##      statement that sigma_start_s = 0 reproduces entry 85;
##   4. Stan's own transformed parameters agree with that R arithmetic, so
##      the Stan code and the algebra are the same thing;
##   5. log_prob is finite at every chain's init and the analytic gradient
##      matches finite differences;
##   6. a ONE-group grp_start makes sigma_start_s and z_start_s zero-sized,
##      which is the pooled control.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/preflight-msrung.R \
##       > _data/preflight-msrung-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(plasmofit); library(readr); library(dplyr)})
options(width = 165)
W <- 24; CAP <- 14

cat("PREFLIGHT: THE (MEAN, SPREAD) RUNG, start_dist 6\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/preflight-msrung.R\n", sep = "")
cat(strrep("=", 160), "\n\n")

## COMPILED IN THIS SESSION, not read from the saved object. A stanmodel
## loaded with readRDS can be SAMPLED from, but rstan's post-hoc functions
## -- get_num_upars, log_prob, grad_log_prob, constrain_pars -- fail on it
## with "the model object is not created or not valid", because the stanfit
## carries the unloaded DSO. Sections 2, 4, 5 and 6 need exactly those, so
## this script pays the ~9 min compile. `_scripts/msrung-fit.R` only ever
## calls sampling(), which works from the saved object, so the fits do not.
cat("compiling in-session (rstan's log_prob needs it); ~9 min ...\n")
.t0 <- Sys.time()
M <- rstan::stan_model(file = "_scripts/stan-rung/archer_fit_pooled_both_ms.stan",
                       model_name = "archer_fit_pooled_both_ms",
                       isystem = "/home2/lan68/plasmofit/plasmofit/inst/stan",
                       auto_write = FALSE)
cat(sprintf("compiled in %.1f min\n\n", as.numeric(difftime(Sys.time(), .t0, units = "mins"))))
system2("bash", c("-lc", shQuote(
  "MSRUNG_FOLD=0 WOCKFIT_MODE=data Rscript --vanilla _scripts/msrung-fit.R")),
  stdout = NULL, stderr = NULL)
d  <- readRDS("_data/wock-data-msrung.rds")
d85 <- readRDS("_data/wock-data-pb_start13_sd13_nc768-pinned-s20261209.rds")
f85 <- readRDS("_data/wock-fit-pb_start13_sd13_nc768-pinned-s20261209.rds")

## -------------------------------------------------- 1. the data list
cat("1. THE DATA LIST AGAINST ENTRY 85's. Anything beyond the four fields\n")
cat("   below would mean the rung differs from entry 85 in more than the\n")
cat("   start, and the comparison would not be about the start.\n\n")
nm <- union(names(d), names(d85))
dif <- nm[!vapply(nm, function(x) identical(d[[x]], d85[[x]]), TRUE)]
for (x in dif)
    cat(sprintf("   %-18s entry 85: %-12s rung: %s\n", x,
                if (is.null(d85[[x]])) "<absent>" else format(d85[[x]]),
                if (is.null(d[[x]])) "<absent>" else format(d[[x]])))
cat(sprintf("\n   fields differing: %d -- %s\n", length(dif),
            if (setequal(dif, c("start_dist", "mean_start_s", "sd_start_s", "sd_bs_start_s")))
                "exactly the four expected" else "UNEXPECTED"))

## ------------------------------------------------- 2. parameter count
## the project's working idiom: Fixed_param with a warmup iteration. A
## stanfit built with warmup = 0 and no algorithm is rejected by rstan's
## post-hoc functions as "not created or not valid"
## (`_scripts/preflight-start-dist5.R`, `_scripts/make-init-83-85.R`).
handle <- function(mod, dd) suppressWarnings(rstan::sampling(
    mod, data = dd, chains = 1, iter = 2, warmup = 1, refresh = 0,
    seed = 1, algorithm = "Fixed_param"))
h  <- handle(M, d)
h85 <- handle(plasmofit:::stanmodels[["archer_fit_pooled_both"]], d85)
np <- rstan::get_num_upars(h); np85 <- rstan::get_num_upars(h85)
cat(sprintf("\n2. FREE PARAMETERS. entry 85 %d, rung %d, difference %+d\n",
            np85, np, np - np85))
cat(sprintf("   expected +14: eta_start_s (1) + sigma_start_s (1) + z_start_s (%d) - start_beta (1)\n",
            d$n_grp_start))
cat(sprintf("   %s\n", if (np - np85 == 14L) "   as expected" else "   NOT AS EXPECTED"))

## --------------------------------------------- 3. the band round-trip
cat("\n3. THE BAND TRANSFORM ROUND-TRIPS. Entry 85's posterior mean (a, b)\n")
cat("   per trial, mapped to (m, s), to the band position p, and forward\n")
cat("   again through the rung's own formulas. Cells: the position p, and\n")
cat("   the largest absolute discrepancy in `a` and in `b` on the way back.\n")
cat("   A p strictly inside (0, 1) everywhere is what makes sigma_start_s =\n")
cat("   0 able to reproduce entry 85 at all.\n\n")
a85 <- apply(extract(f85, "start_a", permuted = FALSE), 3, mean)
b85 <- apply(extract(f85, "start_b", permuted = FALSE), 3, mean)
m  <- a85 / (a85 + b85)
s  <- sqrt(m * (1 - m) / (a85 + b85 + 1))
s_hi <- (1 - m) * sqrt(m / (2 - m))
s_lo <- sqrt(m * (1 - m) / (CAP / pmax(m, 1 - m) + 1))
p  <- (s - s_lo) / (s_hi - s_lo)
s2 <- s_lo + (s_hi - s_lo) * p
nu2 <- m * (1 - m) / s2^2 - 1
a2 <- m * nu2; b2 <- (1 - m) * nu2
lv <- attr(d85, "levels")[["trial"]]
cat("   trial                       p      a (85)   a (round-trip)    b (85)   b (round-trip)\n")
for (i in order(m))
    cat(sprintf("   %-22s %7.4f %11.5f %16.5f %10.5f %16.5f\n",
                lv[i], p[i], a85[i], a2[i], b85[i], b2[i]))
cat(sprintf("\n   p ranges %.4f to %.4f, all strictly inside (0, 1): %s\n",
            min(p), max(p), if (all(p > 0 & p < 1)) "YES" else "NO"))
cat(sprintf("   max |a - a_roundtrip| %.3g ; max |b - b_roundtrip| %.3g\n",
            max(abs(a85 - a2)), max(abs(b85 - b2))))

## ------------------------------- 4. Stan agrees with the R arithmetic
cat("\n4. STAN'S OWN TRANSFORM AGAINST THAT ARITHMETIC. The rung is\n")
cat("   initialised at entry 85's m and p -- sigma_start_s set to 0 so\n")
cat("   every group takes inv_logit(eta_start_s) -- and its transformed\n")
cat("   `start_a`, `start_b` and `start_sd_h` are read back. Cells: the\n")
cat("   largest absolute difference from the R values above.\n\n")
tmpl <- rstan::get_inits(h)[[1]]
x <- tmpl
x$mu_start_m    <- array(mean(qlogis(m)), 1)
x$sigma_start_m <- array(1, 1)
x$z_start_m     <- (qlogis(m) - mean(qlogis(m)))
x$eta_start_s   <- array(mean(qlogis(p)), 1)
x$sigma_start_s <- array(1, 1)
x$z_start_s     <- (qlogis(p) - mean(qlogis(p)))
u  <- rstan::unconstrain_pars(h, x)
cp <- rstan::constrain_pars(h, u)
cat(sprintf("   max |start_a  Stan - R| %.3g\n", max(abs(cp$start_a - a2))))
cat(sprintf("   max |start_b  Stan - R| %.3g\n", max(abs(cp$start_b - b2))))
cat(sprintf("   max |start_sd_h Stan - W*s| %.3g   (sd in hours: %.3f to %.3f)\n",
            max(abs(cp$start_sd_h - W * s2)), min(cp$start_sd_h), max(cp$start_sd_h)))
cat(sprintf("   max |start_mean_h Stan - W*m| %.3g\n", max(abs(cp$start_mean_h - W * m))))

## ------------------------------------ 5. log_prob and the gradient
cat("\n5. log_prob AND THE GRADIENT. Cells: log_prob at the point above,\n")
cat("   which must be finite; the largest absolute gradient component; and\n")
cat("   the largest relative difference between the analytic gradient and a\n")
cat("   central finite difference over 12 coordinates spread through the\n")
cat("   vector. A blown-up value means the point sits on a cliff.\n\n")
lp <- rstan::log_prob(h, u); gr <- rstan::grad_log_prob(h, u)
cat(sprintf("   log_prob %.3f (finite: %s); max |grad| %.4g\n", lp, is.finite(lp), max(abs(gr))))
set.seed(6); idx <- sort(sample(seq_along(u), 12))
hh <- 1e-5; worst <- 0
for (i in idx) {
    up <- u; um <- u; up[i] <- up[i] + hh; um[i] <- um[i] - hh
    fd <- (rstan::log_prob(h, up) - rstan::log_prob(h, um)) / (2 * hh)
    worst <- max(worst, abs(fd - gr[i]) / max(1, abs(gr[i])))
}
cat(sprintf("   worst relative gradient error over 12 coordinates: %.3g\n", worst))

## ----------------------------------------- 6. the pooled control
cat("\n6. A ONE-GROUP grp_start IS THE POOLED CONTROL. Rebuilt with\n")
cat("   `grp_start = \"one\"`; `sigma_start_s` and `z_start_s` must then be\n")
cat("   zero-sized, so every group takes inv_logit(eta_start_s) and the\n")
cat("   rung has one spread, not thirteen.\n\n")
raw <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = interaction(trial, inoc_size, drop = TRUE) |> paste(),
           obs_error = interaction(trial, cohort, drop = TRUE) |> paste(), one = "all")
d1 <- archer_stan_data(data = raw, series = "id", time = "time", abundance = "para",
                       grp_init = "inoc", grp_R = "trial", grp_cl = "trial",
                       grp_sd = "trial", grp_t0 = "id", grp_start = "one",
                       sd_log10_total0 = 1, n_c = 768L, start_dist = 5L,
                       start_window = 24, start_shape_cap = 14, center_cl = 0L,
                       anchor_log10_total0 = rep(0, 177), sd_bs_total0 = 1,
                       calc_log_lik = 1L)
d1$start_dist <- 6L; d1$mean_start_s <- 0; d1$sd_start_s <- 1; d1$sd_bs_start_s <- 0.5
h1 <- handle(M, d1); i1 <- rstan::get_inits(h1)[[1]]
cat(sprintf("   n_grp_start %d; sigma_start_s length %d; z_start_s length %d; free parameters %d\n",
            d1$n_grp_start, length(i1$sigma_start_s), length(i1$z_start_s),
            rstan::get_num_upars(h1)))
cat(sprintf("   zero-sized as required: %s\n",
            if (length(i1$sigma_start_s) == 0 && length(i1$z_start_s) == 0) "YES" else "NO"))

cat("\nDONE\n")
