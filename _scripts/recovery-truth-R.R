## WHAT IS THE GENERATOR'S TRUTH FOR `R`? 2026-12-06/07, Lucas: "Let's
## resolve this issue with the generator's truth first."
##
## The expensive arm recovers an `R` of about 15.4. Before that can be
## called biased or unbiased, the quantity it is estimating has to be
## matched to something the generator actually has, and the generator has
## at least four candidates that differ by several percent.
##
## WHAT OUR MODEL'S `R` IS. In `archer_fit_pooled_both.stan`, `build_A()`
## puts `A[1, n_c] = R * lambda` and `A[1, 2*n_c] = R * lambda`: a bursting
## parasite at the end of the chain contributes `R` new parasites to
## compartment 1. Mortality is a SEPARATE term, `A[i, i] = -(lambda + mu)`,
## and **`mu` is 0 in every production fit** (`archer_stan_data()` defaults
## it to 0; the saved data lists carry `mu = 0`). So our `R` is the net
## per-cycle multiplication per parasite, with nothing else removing
## parasites.
##
## Crucially it is NOT the population's realised growth. With Erlang
## development the population grows at the rate solving Euler-Lotka, so the
## per-cycle growth is exp(n (R^(1/n) - 1)), not `R`. Our model and the
## generator are in the same position here, which is what makes them
## comparable.
##
## WHAT THE GENERATOR HAS, in increasing distance from our `R`:
##   R0        beta * f * exp(-muR * alpha): new parasites per parasite per
##             cycle, after merozoite loss (in f) and red-cell death during
##             the cycle. **This is our `R`'s counterpart.**
##   G_asym    exp(n (R0^(1/n) - 1)): the population's asymptotic per-cycle
##             growth. Bigger than R0 because dispersion lets the fastest
##             lineages compound.
##   PMR_tot   the realised per-cycle growth of the TOTAL population over
##             72-216 h, from a log-linear fit. Differs from G_asym because
##             the generator has not relaxed to its stable age distribution
##             and because resource limitation has begun to bite.
##   PMR_circ  the same on the CIRCULATING population, which is what any
##             method sees. The 2026-12-04 audit's point: the "10-30% PMR
##             overestimate" is this gap, a definitional one, not estimator
##             bias.
##
## A CALIBRATION MISMATCH THIS SCRIPT ALSO REPORTS. `pak_f_for_G()` and
## `pak_p_for_G()` default to `n = 384L`, and `_scripts/recovery-gen.R`
## calls them WITHOUT passing `n`, while the simulation runs at
## `GEN_NC = 768`. The target growth G is converted to R0 through the
## inverse Euler-Lotka, which depends on n, so the realised asymptotic
## growth is not exactly the 16 that was asked for. Section 3 measures how
## far off it is. The datasets already fitted are not invalidated -- the
## truth is simply the realised value, which is what this script computes
## -- but the calibration should pass `n` explicitly from now on.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/recovery-truth-R.R \
##       > _data/recovery-truth-R-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages({library(plasmofit)})
source("_scripts/simgen-pak.R", local = TRUE)
Sys.setenv(RECOV_ARM = "main")
source("_scripts/recovery-gen.R", local = TRUE)
options(width = 170)

cat("THE GENERATOR'S TRUTH FOR R\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/recovery-truth-R.R\n", sep = "")
cat(strrep("=", 115), "\n\n")

cat("1. OUR MODEL'S `R`, read from the Stan source rather than assumed.\n")
d <- readRDS("_data/recovery/data-cl41p4-rep01-flat.rds")
cat(sprintf("   build_A(): A[1, n_c] = R * lambda, so R is the per-burst\n"))
cat(sprintf("   multiplication; mortality is the separate `mu`, and the fitted\n"))
cat(sprintf("   data lists carry mu = %g. So R is the NET per-cycle\n", d$mu))
cat(sprintf("   multiplication per parasite, and the population's growth is\n"))
cat(sprintf("   exp(n_c (R^(1/n_c) - 1)), not R.\n\n"))

cat("2. THE GENERATOR'S FOUR CANDIDATES, at each truth. Cells, all\n")
cat("   dimensionless per-cycle multiplications: `f` the invasion fraction\n")
cat("   the calibration needs; `R0` = beta*f*exp(-muR*alpha), the\n")
cat("   counterpart of our R; `G_asym` the asymptotic population growth\n")
cat("   exp(n(R0^(1/n)-1)) at the SIMULATED mesh; `PMR_tot` and `PMR_circ`\n")
cat("   the realised per-cycle growth of the total and circulating\n")
cat("   populations over 72-216 h, from log-linear fits.\n\n")
alpha <- function(cl) cl / 24
muR <- 1 / 115
realised <- function(s, cl, what) {
    k <- s$time >= 72 & s$time <= 216 & is.finite(s[[what]]) & s[[what]] > 0
    exp(coef(lm(log(s[[what]][k]) ~ s$time[k]))[[2]] * cl)
}
cat("   truth      f        R0     G_asym    PMR_tot   PMR_circ\n")
TR <- list()
for (cl in TRUTHS) {
    f <- pak_f_for_G(GEN_G, GEN_BETA, alpha(cl))          # as recovery-gen calls it
    R0 <- GEN_BETA * f * exp(-muR * alpha(cl))
    p <- pak_p_for_G(GEN_G, GEN_BETA, alpha(cl))
    s <- pak_simulate(cl, NA, GEN_BETA, T0, START_A, START_B, START_W,
                      GEN_NC, 240, 1 / 60, p = p)
    g_as <- pak_G_from_R0(R0, GEN_NC)
    pt <- realised(s, cl, "total"); pc <- realised(s, cl, "circulating")
    TR[[as.character(cl)]] <- c(f = f, R0 = R0, G = g_as, PMR_tot = pt, PMR_circ = pc)
    cat(sprintf("   %5.1f  %6.4f  %8.4f  %9.4f  %9.4f  %9.4f\n", cl, f, R0, g_as, pt, pc))
}

cat("\n3. THE CALIBRATION MISMATCH. `pak_f_for_G()` defaults to n = 384 and\n")
cat("   `recovery-gen.R` does not pass `n`, while the simulation runs at\n")
cat(sprintf("   GEN_NC = %d. Cells: the R0 the calibration produced; the R0 it\n", GEN_NC))
cat("   WOULD have produced had it been told the simulated mesh; and the\n")
cat("   asymptotic growth each implies at the simulated mesh, against the\n")
cat(sprintf("   target G = %g that was asked for.\n\n", GEN_G))
cat("   quantity                                   value\n")
R0_as_called <- pak_R0_from_G(GEN_G, 384L)
R0_correct   <- pak_R0_from_G(GEN_G, GEN_NC)
cat(sprintf("   R0 from the calibration, n = 384          %9.4f\n", R0_as_called))
cat(sprintf("   R0 it should have used, n = %-4d          %9.4f\n", GEN_NC, R0_correct))
cat(sprintf("   realised asymptotic G at n = %-4d         %9.4f\n", GEN_NC,
            pak_G_from_R0(R0_as_called, GEN_NC)))
cat(sprintf("   target G that was asked for               %9.4f\n", GEN_G))
cat(sprintf("   error in realised G                       %+9.4f (%.2f%%)\n",
            pak_G_from_R0(R0_as_called, GEN_NC) - GEN_G,
            100 * (pak_G_from_R0(R0_as_called, GEN_NC) - GEN_G) / GEN_G))
cat("\n   The datasets already fitted are NOT invalidated: the truth is the\n")
cat("   realised value, which section 2 computes from the simulation rather\n")
cat("   than from the target. But the calibration should pass `n`.\n")

cat("\n4. OUR FITTED `R` AGAINST THE RIGHT TRUTH. The counterpart of our R is\n")
cat("   R0, for the reason in section 1: both are per-burst multiplications\n")
cat("   that then produce population growth through the same Euler-Lotka\n")
cat("   relation. Cells: our mean over replicates on good-mode chains\n")
cat("   (DIAGNOSTIC -- 1 of 14 fits passes the gate), its standard error\n")
cat("   over replicates, the truth R0, the bias and the bias in standard\n")
cat("   errors. Also shown against the other three candidates, to make the\n")
cat("   size of the definitional choice visible.\n\n")
RR <- readRDS("_data/read-recovery-expensive-2026-12-07.rds")
cat("   truth    n   our R    se     vs R0        vs G_asym    vs PMR_tot   vs PMR_circ\n")
for (cl in TRUTHS) {
    x <- RR[RR$truth == cl, ]
    if (!nrow(x)) next
    m <- mean(x$R_good); se <- sd(x$R_good) / sqrt(nrow(x)); t <- TR[[as.character(cl)]]
    cat(sprintf("   %5.1f %4d  %6.3f %6.3f  %+6.3f (%4.1f)  %+6.3f      %+6.3f      %+6.3f\n",
                cl, nrow(x), m, se, m - t[["R0"]], (m - t[["R0"]]) / se,
                m - t[["G"]], m - t[["PMR_tot"]], m - t[["PMR_circ"]]))
}
cat("\n   Read the `vs R0` column. The others are there to show that the\n")
cat("   choice of truth moves the answer by more than the measurement\n")
cat("   error, which is why it had to be settled before any comparison.\n")

cat("\nDONE\n")
