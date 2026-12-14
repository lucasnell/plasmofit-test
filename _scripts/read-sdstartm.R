## THE `sd_start_m` SENSITIVITY ON ENTRY 85. 2026-12-13/14, SLURM 35887.
##
## Entry 106 is entry 85 with the prior on the start LOCATION relaxed from
## sd 1 to sd 2 and NOTHING else changed -- the two data lists differ in
## `sd_start_m` alone. `mu_start_m[1] ~ normal(logit(0.25), sd_start_m)`
## puts a 95% prior interval of 1.08-16.87 h on the overall mean starting
## age at sd 1, and 0.16-22.65 h at sd 2, essentially the whole window.
##
## THE QUESTION is whether entry 85's ABSOLUTE start location is
## prior-driven. If the posterior does not move when the prior is relaxed,
## the data hold it. Wider and not tighter was fixed before the fit ran: a
## tighter prior moving the posterior would show only that a tight prior is
## tight. The 83 -> 85 -> 84 contrasts are untouched either way, since all
## three share this prior, so nothing here can disturb the k-fold verdict.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-sdstartm.R > _data/read-sdstartm-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(loo)})
options(width = 165)
SUF <- "-pinned-s20261209"
E <- list(list(e = "85", cfg = "pb_start13_sd13_nc768",      sd = 1),
          list(e = "106", cfg = "pb_start13_sdm2_sd13_nc768", sd = 2))
WIN <- 24

cat("THE sd_start_m SENSITIVITY ON ENTRY 85\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/read-sdstartm.R\n", sep = "")
cat(strrep("=", 160), "\n\n")

F <- list(); D <- list()
for (z in E) {
    p <- sprintf("_data/wock-fit-%s%s.rds", z$cfg, SUF)
    if (!file.exists(p)) { cat("missing:", p, "\n"); next }
    F[[z$e]] <- readRDS(p)
    D[[z$e]] <- readRDS(sprintf("_data/wock-data-%s%s.rds", z$cfg, SUF))
}
stopifnot(length(F) == 2L)

cat("0. THE TWO DATA LISTS DIFFER IN ONE FIELD. Anything else here would\n")
cat("   mean the sensitivity is confounded.\n\n")
dif <- names(D[["85"]])[!vapply(names(D[["85"]]),
        function(f) identical(D[["85"]][[f]], D[["106"]][[f]]), TRUE)]
cat("   fields differing:", paste(dif, collapse = " "), "\n")
cat(sprintf("   sd_start_m %g -> %g\n", D[["85"]]$sd_start_m, D[["106"]]$sd_start_m))
for (z in E)
    cat(sprintf("   prior 95%% for the overall mean start at sd %g: %.2f to %.2f h\n",
                z$sd, WIN * plogis(D[["85"]]$mean_start_m - 1.96 * z$sd),
                WIN * plogis(D[["85"]]$mean_start_m + 1.96 * z$sd)))

cat("\n1. THE GATE. Cells: max R-hat over every monitored quantity (gate\n")
cat("   < 1.05); smallest bulk ESS; divergent transitions out of 8000; the\n")
cat("   spread of mean lp__ across the 8 chains; slowest chain in hours.\n\n")
cat("   entry  sd_start_m   max R-hat      min ESS   divergent   lp__ spread   slowest (h)\n")
for (z in E) {
    f <- F[[z$e]]; s <- summary(f)$summary; ok <- is.finite(s[, "Rhat"])
    rh <- max(s[ok, "Rhat"])
    lpc <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    cat(sprintf("    %-4s %10g %11.3f %s %12.0f %11d %13.1f %13.2f\n",
                z$e, z$sd, rh, if (rh < 1.05) "P" else "F",
                min(s[ok, "n_eff"], na.rm = TRUE),
                sum(get_divergent_iterations(f)), diff(range(lpc)),
                max(rowSums(get_elapsed_time(f))) / 3600))
}

cat("\n2. DOES THE LOCATION MOVE? Cells: posterior mean with 95% interval,\n")
cat("   over all 8000 draws. `mu_start_m` is on the logit scale and is not\n")
cat("   readable as it stands; the row below it is the overall mean start in\n")
cat("   HOURS, 24 * inv_logit(mu_start_m), computed per draw. `sigma_start_m`\n")
cat("   is the between-trial sd on the logit scale, and the row below IT is\n")
cat("   the sd in hours of that draw's 13 group means. The last column is\n")
cat("   the shift from entry 85, in the row's own units.\n\n")
q <- function(v) sprintf("%8.4f  [%7.4f, %7.4f]", mean(v), quantile(v, .025), quantile(v, .975))
rows <- list(
  list("mu_start_m, logit",          function(f) as.vector(extract(f, "mu_start_m", permuted = FALSE))),
  list("overall mean start, HOURS",  function(f) WIN * plogis(as.vector(extract(f, "mu_start_m", permuted = FALSE)))),
  list("sigma_start_m, logit",       function(f) as.vector(extract(f, "sigma_start_m", permuted = FALSE))),
  list("sd of the 13 means, HOURS",  function(f) { mh <- extract(f, "start_mean_h", permuted = FALSE)
                                                   apply(matrix(aperm(mh, c(3,1,2)), nrow = dim(mh)[3]), 2, sd) }),
  list("start_beta",                 function(f) as.vector(extract(f, "start_beta", permuted = FALSE))),
  list("cycle_length, HOURS",        function(f) as.vector(extract(f, "cycle_length", permuted = FALSE))),
  list("R",                          function(f) as.vector(extract(f, "R", permuted = FALSE))))
cat("   quantity                      entry 85 (sd 1)                entry 106 (sd 2)              shift\n")
for (rw in rows) {
    a <- rw[[2]](F[["85"]]); b <- rw[[2]](F[["106"]])
    cat(sprintf("   %-28s %-30s %-30s %+8.4f\n", rw[[1]], q(a), q(b), mean(b) - mean(a)))
}

cat("\n3. THE 13 TRIAL MEANS. Cells: each trial's posterior mean starting age\n")
cat("   in hours under each prior, and the shift. Sorted by entry 85's value.\n\n")
mh <- function(e) apply(extract(F[[e]], "start_mean_h", permuted = FALSE), 3, mean)
a <- mh("85"); b <- mh("106")
lv <- attr(D[["85"]], "levels")
nmv <- if (!is.null(lv) && !is.null(lv[["trial"]])) lv[["trial"]] else paste("group", seq_along(a))
cat("   trial                      entry 85 (h)   entry 106 (h)   shift (h)\n")
for (i in order(a))
    cat(sprintf("   %-26s %12.3f %15.3f %11.3f\n", nmv[i], a[i], b[i], b[i] - a[i]))
cat(sprintf("\n   mean |shift| %.3f h, largest %.3f h (%s)\n",
            mean(abs(b - a)), max(abs(b - a)), nmv[which.max(abs(b - a))]))

cat("\n4. PREDICTION. Cells: elpd_loo with its standard error and p_loo, then\n")
cat("   the summed PAIRED difference over the 1130 observations with the\n")
cat("   standard error of that difference, positive favouring entry 106.\n")
cat("   A prior change this large should barely move elpd if the data hold\n")
cat("   the location.\n\n")
LO <- list()
for (z in E) {
    ll <- extract(F[[z$e]], "log_lik", permuted = FALSE)
    m <- matrix(ll, nrow = prod(dim(ll)[1:2]), ncol = dim(ll)[3])
    cid <- rep(seq_len(dim(ll)[2]), each = dim(ll)[1])
    LO[[z$e]] <- loo::loo(m, r_eff = loo::relative_eff(exp(m), chain_id = cid))
}
cat("   entry   elpd_loo        se     p_loo    bad k (>0.7)\n")
for (z in E) {
    o <- LO[[z$e]]
    cat(sprintf("    %-4s %9.1f %9.1f %9.1f %12d\n", z$e,
                o$estimates["elpd_loo", 1], o$estimates["elpd_loo", 2],
                o$estimates["p_loo", 1], sum(o$diagnostics$pareto_k > 0.7)))
}
d <- LO[["106"]]$pointwise[, "elpd_loo"] - LO[["85"]]$pointwise[, "elpd_loo"]
cat(sprintf("\n   106 minus 85: %+.2f elpd (se %.2f), %.1f se%s\n",
            sum(d), sqrt(length(d)) * sd(d),
            abs(sum(d)) / (sqrt(length(d)) * sd(d)),
            if (abs(sum(d)) < 2 * sqrt(length(d)) * sd(d)) "   -- inside 2 se, not a difference" else ""))

cat("\nDONE\n")
