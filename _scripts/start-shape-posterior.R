## Posterior of the two SHARED starting-age shape parameters, start_alpha and
## start_beta, for every fit that has them. 2026-12-01, for Lucas's artifact.
##
## WHICH FITS HAVE THEM. start_dist 1 and 4 put ONE Beta shape pair on the
## whole dataset: every series in all 14 grp_init units draws its starting
## ages from Beta(start_alpha, start_beta) rescaled to [0, start_window]
## hours. start_dist 2 and 3 give each unit its own mode, so they are not
## included. The fits differ in what ELSE varies per unit:
##   entry 55  nothing -- one identical start for all 14 units
##   entries 59-62  a per-unit delay in TIME on [0, 12] h
##   entry 63  a per-unit PHASE in AGE, wrapped round the cycle
##
## THE GATE DECIDES WHAT IS A POSTERIOR. Only entries 61 and 63 pass max
## R-hat < 1.05 (CLAUDE.md). Entry 61's chains were all started at the
## maximum-likelihood point, so it is a diagnostic, not a posterior. Entry 63
## is the only one of these that is both converged and started from dispersed
## chains. The others are written out so the artifact can SHOW why they are
## not reportable, never as results.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/start-shape-posterior.R \
##       > _data/start-shape-posterior-2026-12-01.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(jsonlite)})
W <- 13                      # start_window, hours, in every fit here
CAP <- 3                     # start_shape_cap: a, b ~ Uniform(1, CAP) a priori
NTHIN <- 900                 # draws kept per fit for the scatter
GRID <- seq(0, W, by = 0.1)
OUT <- "_data/start-shape-posterior-2026-12-01.json"

FITS <- list(
    list(id = "e63", entry = 63, file = "np_start13phase_ncp_ad99_nc384_t",
         label = "Entry 63 — shared shape, per-unit phase",
         note = "8 dispersed chains, non-centred cycle_length, adapt_delta 0.99"),
    list(id = "e61", entry = 61, file = "np_start13delay12_mlinit_nc384_t",
         label = "Entry 61 — shared shape, per-unit delay, chains started at the maximum",
         note = "diagnostic only: 4 chains all started at the ML point"),
    list(id = "e55", entry = 55, file = "np_start13_nc384_t",
         label = "Entry 55 — one identical start for all 14 units",
         note = "4 centred chains, adapt_delta 0.95"),
    list(id = "e62", entry = 62, file = "np_start13delay12_ncp_ad99_nc384_t",
         label = "Entry 62 — shared shape, per-unit delay, dispersed chains",
         note = "8 dispersed chains, non-centred cycle_length, adapt_delta 0.99"))

## age density of Beta(a, b) rescaled to [0, W], per hour
dens <- function(a, b, g = GRID) dbeta(pmin(pmax(g / W, 1e-9), 1 - 1e-9), a, b) / W
band <- function(A, B) {
    M <- vapply(seq_along(A), \(i) dens(A[i], B[i]), numeric(length(GRID)))
    q <- apply(M, 1, quantile, c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE)
    list(grid = GRID, mean = rowMeans(M), lo90 = q[1, ], lo50 = q[2, ],
         med = q[3, ], hi50 = q[4, ], hi90 = q[5, ])
}
derived <- function(a, b) {
    mode <- ifelse(a > 1 & b > 1, W * (a - 1) / (a + b - 2), ifelse(a <= b, 0, W))
    list(mean_age = W * a / (a + b),
         sd_age = W * sqrt(a * b / ((a + b)^2 * (a + b + 1))), mode_age = mode)
}
qsum <- function(x) c(mean = mean(x), sd = sd(x),
                      unname(quantile(x, c(0.025, 0.5, 0.975))))
## Marginal as a HISTOGRAM on the prior's own support, not a kernel density:
## start_alpha piles against its lower bound of 1 in several of these fits, and
## a kernel smooths that pile away from the boundary into something that looks
## like a mode just inside it.
NB <- 40
BRK <- seq(1, CAP, length.out = NB + 1)
hist_d <- function(x) round(hist(pmin(pmax(x, 1), CAP), breaks = BRK,
                                 plot = FALSE)$density, 4)

out <- list(window = W, cap = CAP, n_bins = NB, breaks = round(BRK, 4),
            fits = list())
cat(sprintf("Shared starting-age shapes, Beta(start_alpha, start_beta) on [0, %g] h.\n", W))
cat("Cells below: posterior mean, sd, and the 2.5/50/97.5 percentiles over the\n")
cat("draws of each fit; R-hat and n_eff are rstan's, max R-hat is over ALL\n")
cat("parameters of that fit. The convergence gate is max R-hat < 1.05.\n\n")
for (fi in FITS) {
    p <- sprintf("_data/wock-fit-%s.rds", fi$file)
    stopifnot(file.exists(p))
    f <- readRDS(p)
    su <- rstan::summary(f)$summary
    maxrh <- max(su[, "Rhat"], na.rm = TRUE)
    A <- as.matrix(f, pars = "start_alpha")[, 1]
    B <- as.matrix(f, pars = "start_beta")[, 1]
    nch <- dim(rstan::extract(f, "start_alpha", permuted = FALSE))[2]
    ## per-chain means, which is what tells a converged fit from a stuck one
    ch <- rstan::extract(f, pars = c("start_alpha", "start_beta"), permuted = FALSE)
    chm <- data.frame(chain = seq_len(nch),
                      alpha = apply(ch[, , 1], 2, mean), beta = apply(ch[, , 2], 2, mean))
    keep <- unique(round(seq(1, length(A), length.out = min(NTHIN, length(A)))))
    dv <- derived(A, B)
    cat(sprintf("Entry %d (%s), %d chains, %d draws, max R-hat %.3f -- %s\n",
                fi$entry, fi$file, nch, length(A), maxrh,
                if (maxrh < 1.05) "PASSES the gate" else "FAILS the gate, not a posterior"))
    for (nm in c("start_alpha", "start_beta"))
        cat(sprintf("   %-11s mean %.3f sd %.3f  [%.3f, %.3f, %.3f]  R-hat %.3f  n_eff %.0f\n",
                    nm, su[paste0(nm, "[1]"), "mean"], su[paste0(nm, "[1]"), "sd"],
                    su[paste0(nm, "[1]"), "2.5%"], su[paste0(nm, "[1]"), "50%"],
                    su[paste0(nm, "[1]"), "97.5%"], su[paste0(nm, "[1]"), "Rhat"],
                    su[paste0(nm, "[1]"), "n_eff"]))
    for (nm in names(dv)) {
        q <- qsum(dv[[nm]])
        cat(sprintf("   %-11s mean %.2f h sd %.2f h  [%.2f, %.2f, %.2f] h\n",
                    sub("_age", " age", nm), q[1], q[2], q[3], q[4], q[5]))
    }
    cat(sprintf("   per-chain posterior means of (start_alpha, start_beta): %s\n\n",
                paste(sprintf("(%.2f, %.2f)", chm$alpha, chm$beta), collapse = " ")))
    out$fits[[fi$id]] <- c(fi[c("id", "entry", "label", "note")],
        list(max_rhat = maxrh, passes = maxrh < 1.05, n_chains = nch, n_draws = length(A),
             rhat_alpha = unname(su["start_alpha[1]", "Rhat"]),
             rhat_beta = unname(su["start_beta[1]", "Rhat"]),
             neff_alpha = unname(su["start_alpha[1]", "n_eff"]),
             neff_beta = unname(su["start_beta[1]", "n_eff"]),
             alpha = round(A[keep], 3), beta = round(B[keep], 3),
             hist_alpha = hist_d(A), hist_beta = hist_d(B),
             chain_means = chm,
             summary = lapply(c(list(alpha = A, beta = B), dv), \(x) round(qsum(x), 4)),
             density = lapply(band(A[keep], B[keep]), \(x) round(x, 5))))
    rm(f); gc(verbose = FALSE)
}

## the prior, for the same quantities: a, b ~ Uniform(1, CAP), independent
set.seed(1); n <- 20000
pa <- runif(n, 1, CAP); pb <- runif(n, 1, CAP)
pd <- derived(pa, pb)
cat(sprintf("Prior, start_alpha and start_beta ~ Uniform(1, %g), %d draws:\n", CAP, n))
for (nm in names(pd)) {
    q <- qsum(pd[[nm]])
    cat(sprintf("   %-11s mean %.2f h sd %.2f h  [%.2f, %.2f, %.2f] h\n",
                sub("_age", " age", nm), q[1], q[2], q[3], q[4], q[5]))
}
kp <- seq(1, n, length.out = NTHIN)
out$prior <- list(alpha = round(pa[kp], 3), beta = round(pb[kp], 3),
                  hist_alpha = hist_d(pa), hist_beta = hist_d(pb),
                  summary = lapply(c(list(alpha = pa, beta = pb), pd), \(x) round(qsum(x), 4)),
                  density = lapply(band(pa[kp], pb[kp]), \(x) round(x, 5)))

write_json(out, OUT, auto_unbox = TRUE, digits = NA, dataframe = "columns")
cat(sprintf("\nwritten %s (%.1f KB)\n", OUT, file.size(OUT) / 1024))
