## The MESH arm, read. SLURM 35653, 12 replicates finished 2026-12-08.
##
## THE QUESTION. The head-to-head arm generates and fits at the same mesh,
## `n_c` 768, which hands our model a correct structural assumption the
## sine-wave is not given and assumes away the one setting known to move
## the answer (the real-data ladder shifts `cycle_length` 41.05 -> 41.58 h
## across 384 -> 1536). This arm generates at Park et al.'s two
## synchronized replicates, `n_c` 450 and 1009, and still FITS at 768 -- a
## 1.71x overshoot and a 1.31x undershoot. Truth 41.4 h throughout, 6
## replicates at each mesh, interior inits.
##
## GOOD-MODE READ, with the same justification as elsewhere: most fits fail
## the gate at the boundary mode, which `_scripts/mode-barrier-profile.R`
## showed is separated from the good mode by ~818 log units even after
## re-optimisation. A chain selection at that separation is unambiguous.
## It is still a distribution GIVEN a mode and not a posterior.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-recovery-mesh.R \
##       > _data/read-recovery-mesh-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(posterior)})
options(width = 175)
Sys.setenv(RECOV_ARM = "mesh")
source("_scripts/simgen-pak.R", local = TRUE)
source("_scripts/recovery-gen.R", local = TRUE)
LPGAP <- 20; muR <- 1 / 115

cat("THE MESH ARM: GENERATED AT n_c 450 AND 1009, FITTED AT 768\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/read-recovery-mesh.R\n", sep = "")
cat(strrep("=", 125), "\n\n")

R0 <- GEN_BETA * pak_f_for_G(GEN_G, GEN_BETA, MESH_CL / 24) * exp(-muR * MESH_CL / 24)
cat(sprintf("truth: cycle_length %.1f h, R0 %.4f (constant across meshes)\n\n", MESH_CL, R0))

rows <- list()
for (tk in seq_len(2L * NREP)) {
    cell <- task_cell(tk)
    p <- sprintf("_data/recovery/fit-%s-flat-init.rds", cell_token(cell))
    if (!file.exists(p)) { cat("missing: task", tk, "\n"); next }
    f <- readRDS(p); g <- function(q) extract(f, pars = q, permuted = FALSE)
    s <- summary(f)$summary; ok <- is.finite(s[, "Rhat"])
    lp <- apply(g("lp__")[, , 1, drop = FALSE], 2, mean)
    good <- which(lp >= max(lp) - LPGAP)
    cg <- as.vector(g("cycle_length")[, good, 1])
    pars <- setdiff(f@model_pars, c("log_lik", "lp__"))
    pars <- pars[vapply(pars, \(q) prod(f@par_dims[[q]]) > 0, TRUE)]
    a <- extract(f, pars = pars, permuted = FALSE)[, good, , drop = FALSE]
    rows[[length(rows) + 1]] <- data.frame(
        task = tk, gen_nc = cell$gen_nc, rep = cell$rep,
        rhat_all = max(s[ok, "Rhat"]), n_good = length(good), lp_gap = diff(range(lp)),
        rhat_good = if (length(good) > 1) max(apply(a, 3, posterior::rhat), na.rm = TRUE) else NA,
        cl = mean(cg), lo = quantile(cg, .025), hi = quantile(cg, .975),
        R = mean(as.vector(g("R")[, good, , drop = FALSE])),
        sa = mean(g("start_a")[, good, 1]), sb = mean(g("start_b")[, good, 1]))
    rm(f, a); gc(FALSE)
}
R <- do.call(rbind, rows); R$bias <- R$cl - MESH_CL
R$cover <- as.integer(R$lo <= MESH_CL & MESH_CL <= R$hi)
saveRDS(R, sprintf("_data/read-recovery-mesh-%s.rds", format(Sys.Date())))

cat("1. EVERY REPLICATE. Cells: max R-hat over all monitored quantities\n")
cat("   (gate < 1.05); good chains of 8 and the lp__ spread; max R-hat on\n")
cat("   the retained chains; recovered cycle_length with its retained\n")
cat("   interval; the bias; and the two start shapes.\n\n")
cat("   gen_nc rep   R-hat(8)      good  lp gap   R-hat(good)       cl    bias   cover   start_a  start_b\n")
for (i in order(R$gen_nc, R$rep)) with(R[i, ],
    cat(sprintf("   %6d %3d  %9.3f %s  %d/8 %8.1f   %9.3f  %7.3f %+7.3f    %d    %7.3f  %7.3f\n",
                gen_nc, rep, rhat_all, if (rhat_all < 1.05) "P" else "F",
                n_good, lp_gap, rhat_good, cl, bias, cover, sa, sb)))

cat("\n2. THE GATE.\n")
cat(sprintf("   pass on all 8 chains: %d of %d\n", sum(R$rhat_all < 1.05), nrow(R)))
cat(sprintf("   would pass on retained chains only: %d of %d\n",
            sum(R$rhat_good < 1.05, na.rm = TRUE), nrow(R)))

cat("\n3. DOES A WRONG MESH MATTER? Cells: replicates; mean bias in hours\n")
cat("   over the retained chains with its standard error over replicates;\n")
cat("   the replicate sd; and mean R against the truth R0. The head-to-head\n")
cat("   arm, generating and fitting at 768, gave +0.143 h (se 0.077) and\n")
cat("   R -2.34%% at this truth.\n\n")
cat("   gen_nc   fit/gen    n   mean bias      se       sd    mean R   R bias\n")
for (nc in MESH_NC) {
    x <- R[R$gen_nc == nc, ]; if (!nrow(x)) next
    cat(sprintf("   %6d   %7.2f %4d    %+8.3f %7.3f  %7.3f   %7.3f  %+6.2f%%\n",
                nc, 768 / nc, nrow(x), mean(x$bias), sd(x$bias) / sqrt(nrow(x)),
                sd(x$bias), mean(x$R), 100 * (mean(x$R) - R0) / R0))
}
cat(sprintf("      768      1.00    8      +0.143   0.077    0.205   %7.3f  %+6.2f%%  (head-to-head arm)\n",
            15.471, 100 * (15.471 - R0) / R0))

if (sum(R$gen_nc == MESH_NC[1]) && sum(R$gen_nc == MESH_NC[2])) {
    d <- mean(R$bias[R$gen_nc == MESH_NC[2]]) - mean(R$bias[R$gen_nc == MESH_NC[1]])
    se <- sqrt(sd(R$bias[R$gen_nc == MESH_NC[1]])^2 / sum(R$gen_nc == MESH_NC[1]) +
               sd(R$bias[R$gen_nc == MESH_NC[2]])^2 / sum(R$gen_nc == MESH_NC[2]))
    cat(sprintf("\n   1009 minus 450: %+.3f h (se %.3f), z %.1f\n", d, se, d / se))
}
cat("\n   A mesh error of 1.3-1.7x either way is the range Park et al.'s two\n")
cat("   replicates allow. If the bias at both ends is within a standard\n")
cat("   error or two of the matched-mesh arm's, the head-to-head does not\n")
cat("   depend on knowing `n_c`; if not, it does and must be reported so.\n")
cat("\nDONE\n")
