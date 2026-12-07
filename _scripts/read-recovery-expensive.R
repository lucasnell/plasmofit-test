## The expensive arm, read as it lands. 2026-12-07. SLURM 35624.
##
## Written to be re-run while the array is still going: it reads whichever
## replicates have finished and says which have not.
##
## WHY A GOOD-MODE READ IS NEEDED HERE, and what it is worth. Most of these
## fits FAIL the gate at max R-hat 12-34. The per-chain picture is not a
## close-run multimodality: the off chains sit about **750 log units**
## below the rest, at a near-UNIFORM start (`start_a` ~1.007, `start_b`
## ~1.25) with `cycle_length` ~47.8 h and `R` ~32 against a true ~15. That
## is the same boundary attractor entry 81 hit at `n_c` 1536 -- the start
## family flattening out -- and at 750 units it is not a competing
## explanation of the data, it is a region some chains initialise into and
## never leave.
##
## So this script reports BOTH, and neither replaces the other:
##   gate   the honest convergence verdict on all 8 chains. A fit that
##          fails is not a posterior and its interval is not reportable.
##   good   the same fit restricted to chains within 20 log units of the
##          best. This is a distribution GIVEN a mode, not a posterior,
##          and an R-hat over chains selected for agreeing. It is here
##          because the question the study asks -- does our model recover
##          the truth -- is answerable from it while the sampler problem
##          is fixed separately, and because a 750-unit gap makes the
##          selection unambiguous in a way a 2-unit gap would not.
##
## Reporting rule, fixed here before the numbers are read: **the headline
## recovery claim needs fits that pass the gate.** Until they exist, every
## number below is a diagnostic and must be labelled one.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/read-recovery-expensive.R \
##       > _data/read-recovery-expensive-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(posterior)})
options(width = 175)
source("_scripts/simgen-pak.R", local = TRUE)
source("_scripts/recovery-gen.R", local = TRUE)
PRIOR <- Sys.getenv("RECOV_PRIOR", "flat")
LPGAP <- 20

cat("THE EXPENSIVE ARM OF THE RECOVERY TEST, READ AS IT LANDS\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/read-recovery-expensive.R\n", sep = "")
cat(strrep("=", 120), "\n\n")

tasks <- seq_len(2L * NREP)
cells <- lapply(tasks, task_cell)
paths <- vapply(cells, \(cl) sprintf("_data/recovery/fit-%s-%s.rds",
                                     cell_token(cl), PRIOR), character(1))
have <- file.exists(paths)
cat(sprintf("Finished: %d of %d. Outstanding tasks: %s\n\n", sum(have), length(tasks),
            if (all(have)) "none" else paste(tasks[!have], collapse = ", ")))
stopifnot(any(have))

R <- list()
for (i in which(have)) {
    f <- readRDS(paths[i]); cl <- cells[[i]]
    s <- summary(f)$summary; ok <- is.finite(s[, "Rhat"])
    g <- function(p) extract(f, pars = p, permuted = FALSE)
    lp <- apply(g("lp__")[, , 1, drop = FALSE], 2, mean)
    good <- which(lp >= max(lp) - LPGAP)
    cv <- as.vector(g("cycle_length")[, , 1])
    cg <- as.vector(g("cycle_length")[, good, 1])
    pars <- setdiff(f@model_pars, c("log_lik", "lp__"))
    pars <- pars[vapply(pars, \(q) prod(f@par_dims[[q]]) > 0, TRUE)]
    a <- extract(f, pars = pars, permuted = FALSE)[, good, , drop = FALSE]
    R[[length(R) + 1]] <- data.frame(
        task = cl$task, truth = cl$cl, rep = cl$rep,
        rhat_all = max(s[ok, "Rhat"]), n_good = length(good), n_chain = length(lp),
        lp_gap = diff(range(lp)),
        rhat_good = if (length(good) > 1) max(apply(a, 3, posterior::rhat), na.rm = TRUE) else NA_real_,
        cl_all = mean(cv), cl_good = mean(cg),
        lo_good = unname(quantile(cg, 0.025)), hi_good = unname(quantile(cg, 0.975)),
        R_good = mean(as.vector(g("R")[, good, , drop = FALSE])),
        stringsAsFactors = FALSE)
    rm(f, a); gc(FALSE)
}
R <- do.call(rbind, R)
R$bias_all <- R$cl_all - R$truth
R$bias_good <- R$cl_good - R$truth
R$cover_good <- as.integer(R$lo_good <= R$truth & R$truth <= R$hi_good)

cat("1. EVERY FINISHED REPLICATE. Cells: max R-hat over all monitored\n")
cat("   quantities (gate < 1.05); how many of the 8 chains are within 20\n")
cat("   log units of the best, and the lp__ spread over all 8; max R-hat\n")
cat("   over the model's own parameters on the retained chains; the\n")
cat("   recovered cycle_length in hours over ALL chains and over the\n")
cat("   retained ones, with the retained 2.5-97.5%% interval; and the bias\n")
cat("   of each, estimate minus truth.\n\n")
cat("   task truth rep   R-hat(8)  good   lp gap  R-hat(good)   cl(all)  bias(all)   cl(good)  bias(good)   [2.5%, 97.5%] good\n")
for (i in order(R$truth, R$rep)) with(R[i, ],
    cat(sprintf("   %4d %5.1f %3d   %8.3f %s %2d/%d %8.1f   %10.3f  %8.3f  %+9.3f  %9.3f  %+10.3f   [%7.3f, %7.3f]\n",
                task, truth, rep, rhat_all, if (rhat_all < 1.05) "P" else "F",
                n_good, n_chain, lp_gap, rhat_good, cl_all, bias_all,
                cl_good, bias_good, lo_good, hi_good)))

cat("\n2. THE GATE, which is the honest verdict. Cells: how many finished\n")
cat("   fits pass max R-hat < 1.05 on all 8 chains, and how many would pass\n")
cat("   on their retained chains alone -- the second is not a convergence\n")
cat("   statement, it is an agreement statistic over chains chosen for\n")
cat("   agreeing.\n\n")
cat(sprintf("   pass on all 8 chains:        %d of %d\n", sum(R$rhat_all < 1.05), nrow(R)))
cat(sprintf("   would pass on retained only: %d of %d\n",
            sum(R$rhat_good < 1.05, na.rm = TRUE), nrow(R)))
cat(sprintf("   median lp__ spread over 8 chains: %.1f; median retained %d of 8\n",
            median(R$lp_gap), median(R$n_good)))

cat("\n3. RECOVERY, DIAGNOSTIC ONLY. Bias in hours, estimate minus truth,\n")
cat("   positive = long, over the retained chains. Cells: replicates\n")
cat("   finished at that truth; mean bias and its standard error over\n")
cat("   replicates; the replicate sd; the range; and how many of the\n")
cat("   retained-chain 95%% intervals contain the truth.\n\n")
cat("   truth    n   mean bias       se        sd        min        max   cover\n")
for (tr in TRUTHS) {
    x <- R[R$truth == tr, ]
    if (!nrow(x)) next
    cat(sprintf("   %5.1f %4d    %+8.3f %8.3f  %8.3f  %+9.3f  %+9.3f   %d/%d\n",
                tr, nrow(x), mean(x$bias_good), sd(x$bias_good) / sqrt(nrow(x)),
                sd(x$bias_good), min(x$bias_good), max(x$bias_good),
                sum(x$cover_good), nrow(x)))
}

cat("\n4. THE COMPARISON THE STUDY EXISTS FOR, on the SAME datasets.\n")
cat("   Cells: the truth; our model's mean recovered cycle_length over the\n")
cat("   finished replicates (retained chains, DIAGNOSTIC); the sine-wave's\n")
cat("   over its 200-replicate precision set from\n")
cat("   `_data/recovery-cheap-matched-2026-12-06.txt`; and each one's bias.\n\n")
SW <- c("38.8" = 38.969, "41.4" = 39.782)
cat("   truth    ours (diagnostic)   bias     sine-wave   bias\n")
for (tr in TRUTHS) {
    x <- R[R$truth == tr, ]
    if (!nrow(x)) next
    sw <- SW[[as.character(tr)]]
    cat(sprintf("   %5.1f   %17.3f  %+6.3f   %9.3f  %+6.3f\n",
                tr, mean(x$cl_good), mean(x$bias_good), sw, sw - tr))
}
cat("\n   Read nothing final from this: our column is a good-mode diagnostic\n")
cat("   and the sine-wave column is a posterior-free point estimate with no\n")
cat("   convergence question attached. They are not yet on equal footing.\n")

saveRDS(R, sprintf("_data/read-recovery-expensive-%s.rds", format(Sys.Date())))
cat("\nDONE\n")
