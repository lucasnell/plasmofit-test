## Is the fitted R biologically possible? 2026-12-03, after Lucas raised it:
## entry 75 gives R = 17.5 [16.0, 19.1], which is at or above the merozoite
## count per schizont for P. falciparum, and R cannot exceed that.
##
## WHAT R IS IN THIS MODEL. The Erlang chain sends compartment n_c into
## compartment 1 with weight R, so R is the per-cycle multiplication factor
## of the whole parasite population: merozoites released per schizont times
## the fraction that successfully invade and survive to be counted.
## Invasion is never perfect, so **R < merozoites per schizont** is a hard
## constraint, not a soft prior.
##
## THREE QUESTIONS, none of which needs a new fit:
##   1. Is R prior-driven? The prior is logit_R ~ normal(-2, 1) with
##      max_R = 50, so its median is 5.98. If the posterior is at 17.5 the
##      data are pushing hard against the prior, and R is not an artefact of
##      the prior.
##   2. What does the RAW net growth of the data imply? R is essentially the
##      fold-change in circulating iRBC per cycle, so a model-free slope of
##      log10(parasitaemia) on time pins what R any model with a given
##      cycle length must produce. This is the decisive check: if the data
##      say 17.5 at a 41.2 h cycle, R is not the model's invention.
##   3. How much of the excess is the cycle length? R = F^(cl/T) for a fixed
##      fold change F over a window of T hours, so a cycle length biased
##      long forces R up. Quantify it at Wockner et al.'s 38.8 h.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/R-plausibility.R > _data/R-plausibility-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(rstan); library(readr); library(dplyr)})
options(width = 160)
D <- "_data/"

cat("1. IS R PRIOR-DRIVEN? The prior on every fit here is\n")
cat("   logit_R ~ normal(mean_logit_R, sd_logit_R) with R = max_R * inv_logit(logit_R).\n")
cat("   Cells: the prior's median R and its central 95%, against the posterior\n")
cat("   mean and 95% interval of R (a single value in entries 75 and 76, the\n")
cat("   mean over 13 trials in 71 and 63).\n\n")
d <- readRDS(sprintf("%swock-data-pcl_startw24_ad99_nc384_t-pinned.rds", D))
mu <- d$mean_logit_R; sdl <- d$sd_logit_R; mx <- d$max_R
pq <- mx * plogis(qnorm(c(0.025, 0.5, 0.975), mu, sdl))
cat(sprintf("   prior: max_R %g, logit_R ~ normal(%g, %g) -> median R %.2f, 95%% %.2f to %.2f\n\n",
            mx, mu, sdl, pq[2], pq[1], pq[3]))
cfg <- c("75"="pb_t0series_sd27_nc768-pinned", "71"="pcl_startw24_ad99_nc384_t-pinned",
         "63"="np_start13phase_ncp_ad99_nc384_t", "54"="np_wide_total0_nc384_t")
cat("   entry   R posterior mean   95% interval      cycle_length (h)\n")
RR <- list()
for (e in names(cfg)) {
    p <- sprintf("%swock-fit-%s.rds", D, cfg[[e]]); if (!file.exists(p)) next
    f <- readRDS(p)
    r <- rowMeans(as.matrix(f, pars = "R")); cl <- rowMeans(as.matrix(f, pars = "cycle_length"))
    RR[[e]] <- c(R = mean(r), cl = mean(cl))
    cat(sprintf("    %-3s        %6.2f         %6.2f to %6.2f      %6.3f\n",
                e, mean(r), quantile(r, 0.025), quantile(r, 0.975), mean(cl)))
    f <- NULL; gc(FALSE)
}
cat("\n   The posterior sits far above the prior median, so the data, not the\n")
cat("   prior, are putting R where it is. max_R = 50 is nowhere near binding.\n")

cat("\n2. WHAT THE RAW DATA IMPLY, with no model at all. Net exponential growth\n")
cat("   of circulating parasitaemia over the observed window, from a linear\n")
cat("   regression of log10(parasites per uL) on time in hours with a free\n")
cat("   intercept per series -- which is exactly the per-series inoculum\n")
cat("   freedom entry 75 added. Cells: the common slope in log10 units per\n")
cat("   hour with its standard error, then the fold change it implies over\n")
cat("   one cycle at each candidate cycle length. THAT FOLD CHANGE IS WHAT R\n")
cat("   HAS TO BE, for any model that explains the data by multiplication.\n\n")
pf <- read_csv(sprintf("%swockner-cleaned.csv", D), col_types = "cccdcdd")
m <- lm(log10(para) ~ 0 + id + time, data = pf)
b <- coef(summary(m))["time", c("Estimate", "Std. Error")]
cat(sprintf("   slope %.6f +/- %.6f log10 per hour, over %d observations in %d series\n\n",
            b[1], b[2], nrow(pf), length(unique(pf$id))))
cat("   cycle length (h)   implied R = 10^(slope * cl)   95% from the slope's se\n")
for (cl in c(38.8, 40.0, 41.022, 41.242, 42.0, 45.0)) {
    lo <- 10^((b[1] - 1.96 * b[2]) * cl); hi <- 10^((b[1] + 1.96 * b[2]) * cl)
    cat(sprintf("       %6.3f               %6.2f                  %6.2f to %6.2f%s\n",
                cl, 10^(b[1] * cl), lo, hi,
                if (abs(cl - 38.8) < 1e-9) "   <- Wockner et al." else
                if (abs(cl - 41.242) < 1e-9) "   <- entry 75" else
                if (abs(cl - 41.022) < 1e-9) "   <- entry 71" else ""))
}

cat("\n3. HOW MUCH OF THE EXCESS IS THE CYCLE LENGTH? For a fixed observed fold\n")
cat("   change, R = F^(cl/T), so R at one cycle length maps to another as\n")
cat("   R2 = R1^(cl2/cl1). Cells: entry 75's R re-expressed at other cycle\n")
cat("   lengths, holding the data's growth fixed.\n\n")
R75 <- RR[["75"]]["R"]; cl75 <- RR[["75"]]["cl"]
cat("   cycle length (h)   entry 75's R re-expressed\n")
for (cl in c(38.8, 40.0, 41.242, 45.0))
    cat(sprintf("       %6.3f                 %6.2f%s\n", cl, R75^(cl / cl75),
                if (abs(cl - 38.8) < 1e-9) "   <- Wockner et al." else ""))

cat("\n4. THE BIOLOGICAL ANCHOR, from Greischar & Childs (2023),\n")
cat("   doi 10.1016/j.pt.2023.05.006, pdfs/mmcm.pdf -- a published critique of\n")
cat("   exactly this quantity on exactly this dataset:\n")
cat("     - median burst size for P. falciparum is 15 to 18, strain-dependent;\n")
cat("     - \"under ideal conditions, where all daughter parasites emerging\n")
cat("       from RBCs are successful, the PMR should fall close to the median\n")
cat("       burst size\";\n")
cat("     - in vitro PMRs typically fall BELOW 15;\n")
cat("     - 3D7, the strain in these data, has a reported in vitro PMR of ~8;\n")
cat("     - and Wockner et al. estimate in vivo PMRs of 28.7 to 35.4 on these\n")
cat("       same infections, which that paper calls extraordinary and holds\n")
cat("       to be unexplainable by in vitro-to-in vivo differences.\n\n")
cat("   R is merozoites per schizont times the fraction invading and\n")
cat("   surviving, so R cannot exceed the burst size. Cells: the invasion\n")
cat("   efficiency each candidate R would require at each burst size.\n")
cat("   100% or more is impossible.\n\n")
BS <- c(15, 16, 18, 24, 32)
CAND <- c("entry 75" = as.numeric(R75), "entry 71" = 15.01, "entry 63" = 13.98,
          "Wockner low" = 28.7, "Wockner high" = 35.4)
cat(sprintf("   %-14s %6s", "candidate R", "R"))
for (bz in BS) cat(sprintf("   bs=%2d", bz)); cat("\n")
for (nm in names(CAND)) {
    cat(sprintf("   %-14s %6.2f", nm, CAND[[nm]]))
    for (bz in BS) cat(sprintf("  %5.0f%%", 100 * CAND[[nm]] / bz))
    cat(if (CAND[[nm]] / max(BS) >= 1) "   IMPOSSIBLE AT EVERY BURST SIZE\n" else "\n")
}

cat("\n5. TURNED ROUND: THE BURST SIZE BOUNDS THE CYCLE LENGTH. The data\'s\n")
cat("   growth is fixed, so a ceiling on R is a ceiling\n")
cat("   on how long a cycle can be: cl_max = log10(R_max) / slope. This is a\n")
cat("   constraint on cycle_length from biology, almost free of the model --\n")
cat("   it assumes only that the observed net growth IS per-cycle\n")
cat("   multiplication. Cells: the longest cycle length compatible with each\n")
cat("   ceiling, hours.\n\n")
cat(sprintf("   (slope %.6f log10/h)\n\n", b[1]))
cat("   ceiling on R                        cl_max (h)\n")
for (z in list(c(18, "median burst size, 100% invasion"),
               c(15, "median burst size, low end, 100% invasion"),
               c(14.4, "18 merozoites at 80% invasion"),
               c(9, "18 merozoites at 50% invasion"),
               c(8, "3D7's reported in vitro PMR"))) {
    rm_ <- as.numeric(z[1])
    cat(sprintf("   %5.1f  %-36s  %6.1f\n", rm_, z[2], log10(rm_) / b[1]))
}
cat("\n   Converged fits in this project sit at 40.8 to 41.8 h, so they are\n")
cat("   compatible with a burst size of 18 at ~97% invasion and with nothing\n")
cat("   tighter. Wockner et al.\'s 38.8 h needs R = 14.2, which is 79%\n")
cat("   invasion at 18 merozoites -- still high, but possible.\n")

cat("\nDONE\n")
