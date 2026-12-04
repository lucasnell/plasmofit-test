## Entries 75 and 76 restricted to their GOOD-MODE CHAINS. 2026-12-04, at
## Lucas's request: "I know this isn't reportable, but I find it
## informative nonetheless."
##
## NOT REPORTABLE, and the reason is not a technicality. Conditioning on the
## chains that found one mode discards the posterior's other modes, so what
## comes out is the conditional distribution given a mode, not the
## posterior. R-hat computed on a hand-picked subset is a measure of
## agreement among chains SELECTED for agreeing. Entry 76's own
## pre-registered verdict stands: the single-sd_iRBC variant is not usable.
##
## GOOD MODE, defined the same way as the entry-76 verdict: a chain whose
## posterior mean lp__ is within 20 log units of the best chain's. Entry 75
## passes the gate on all 8 chains, so it is the control -- its subset is
## the whole fit and its numbers should be unchanged.
##
##   Rscript --vanilla _scripts/read-7576-goodmode.R > _data/read-7576-goodmode-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(posterior)})
options(width = 170)
D <- "_data/"
CFG <- c("75"                = "pb_t0series_sd27_nc768-pinned",
         "76 original"       = "pb_t0series_sd1_nc768-pinned",
         "76 reseed"         = "pb_t0series_sd1_nc768-pinned-s20261203")
LPGAP <- 20

cat("1. WHICH CHAINS ARE IN THE GOOD MODE. Cells: each chain's posterior\n")
cat("   mean lp__, and whether it is within 20 log units of the best.\n\n")
F <- list(); GOOD <- list()
for (k in names(CFG)) {
    f <- readRDS(sprintf("%swock-fit-%s.rds", D, CFG[[k]])); F[[k]] <- f
    lp <- apply(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE], 2, mean)
    g <- lp >= max(lp) - LPGAP; GOOD[[k]] <- which(g)
    cat(sprintf("   %-12s %s  -> keeping %d of %d\n", k,
                paste(sprintf("%8.1f%s", lp, ifelse(g, " ", "*")), collapse = ""),
                sum(g), length(lp)))
}
cat("   (* = dropped)\n")

sub_draws <- function(f, chains, pars) {
    a <- extract(f, pars = pars, permuted = FALSE)   # iter x chain x par
    a[, chains, , drop = FALSE]
}
diag_on <- function(f, chains, pars) {
    a <- sub_draws(f, chains, pars)
    rh <- apply(a, 3, \(m) posterior::rhat(m))
    es <- apply(a, 3, \(m) posterior::ess_bulk(m))
    c(max_rhat = max(rh, na.rm = TRUE), min_ess = min(es, na.rm = TRUE),
      worst = names(which.max(rh))[1])
}

cat("\n2. DIAGNOSTICS, all chains against good-mode chains only. Cells: max\n")
cat("   R-hat and minimum bulk effective sample size over the MODEL'S OWN\n")
cat("   parameters (log_lik and lp__ excluded, so the numbers are about the\n")
cat("   model rather than 1130 derived quantities). The all-chains column is\n")
cat("   the real diagnostic; the good-mode column is conditional on a mode.\n\n")
cat("   fit            chains   max R-hat   min ESS    worst parameter\n")
for (k in names(CFG)) {
    f <- F[[k]]
    pars <- setdiff(f@model_pars, c("log_lik", "lp__"))
    pars <- pars[vapply(pars, \(p) prod(f@par_dims[[p]]) > 0, TRUE)]
    nch <- ncol(extract(f, "lp__", permuted = FALSE)[, , 1, drop = FALSE])
    for (lab in c("all", "good")) {
        ch <- if (lab == "all") seq_len(nch) else GOOD[[k]]
        d <- diag_on(f, ch, pars)
        cat(sprintf("   %-12s   %-5s  %9.3f  %8.0f    %s\n", k,
                    sprintf("%d", length(ch)), as.numeric(d["max_rhat"]),
                    as.numeric(d["min_ess"]), d["worst"]))
    }
}

cat("\n3. THE ESTIMATES ON GOOD-MODE CHAINS. Cells: posterior mean and\n")
cat("   2.5-97.5%% quantiles over the retained draws, for the single\n")
cat("   cycle_length (hours) and the single R. Entry 75 is the control: its\n")
cat("   subset is all 8 chains, so its row must match the full fit.\n\n")
cat("   fit            chains   cycle_length                 R\n")
for (k in names(CFG)) {
    f <- F[[k]]; ch <- GOOD[[k]]
    cl <- as.vector(sub_draws(f, ch, "cycle_length")[, , 1])
    rr <- as.vector(sub_draws(f, ch, "R")[, , 1])
    cat(sprintf("   %-12s   %d of 8  %6.3f [%6.3f, %6.3f]    %6.2f [%6.2f, %6.2f]\n",
                k, length(ch), mean(cl), quantile(cl, 0.025), quantile(cl, 0.975),
                mean(rr), quantile(rr, 0.025), quantile(rr, 0.975)))
}

cat("\n4. sd_iRBC ON GOOD-MODE CHAINS -- the comparison Lucas asked for. Entry\n")
cat("   75 has 27 trial x cohort groups and entry 76 has ONE, so the\n")
cat("   question is whether 76's single value lands near 75's average or\n")
cat("   somewhere else once the bad chains are dropped. Cells for 75: the\n")
cat("   mean over the 27 group posterior means, their range, and the\n")
cat("   between-group sd. For 76: the single value with its 2.5-97.5%%\n")
cat("   interval.\n\n")
for (k in names(CFG)) {
    f <- F[[k]]; ch <- GOOD[[k]]
    a <- sub_draws(f, ch, "sd_iRBC")
    pm <- apply(a, 3, mean)
    if (length(pm) == 1) {
        v <- as.vector(a[, , 1])
        cat(sprintf("   %-12s  1 group    %6.3f [%6.3f, %6.3f]\n", k, mean(v),
                    quantile(v, 0.025), quantile(v, 0.975)))
    } else {
        cat(sprintf("   %-12s %2d groups   mean %6.3f, range %6.3f-%6.3f, between-group sd %5.3f\n",
                    k, length(pm), mean(pm), min(pm), max(pm), sd(pm)))
    }
}
cat("\n   For reference, entry 71 (pooled cl, shared 24 h window, n_c 384, 27\n")
cat("   groups, passes the gate) has a mean sd_iRBC of 0.522 over its 27\n")
cat("   groups, and entry 75 lowered that to 0.424 by giving each series its\n")
cat("   own inoculum (claude/findings.md).\n")

cat("\n5. WHAT CHANGED BY DROPPING THE BAD CHAINS. Cells: the full-fit value\n")
cat("   against the good-mode value, for the quantities above. A large move\n")
cat("   means the bad chains were dragging the full posterior; a small one\n")
cat("   means they were a minority that barely shifted it.\n\n")
cat("   fit            quantity        all chains   good mode    change\n")
for (k in names(CFG)) {
    f <- F[[k]]; ch <- GOOD[[k]]
    for (q in c("cycle_length", "R", "sd_iRBC")) {
        ## mean over ALL elements, not element 1: entry 75 has 27 sd_iRBC
        ## groups and `[, , 1]` would silently report only the first
        aa <- mean(extract(f, pars = q, permuted = FALSE))
        gg <- mean(sub_draws(f, ch, q))
        cat(sprintf("   %-12s   %-14s %9.3f   %9.3f   %+8.3f\n", k, q, aa, gg, gg - aa))
    }
}
cat("\nDONE\n")
