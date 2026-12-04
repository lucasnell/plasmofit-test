## WHY does the generator's realised per-cycle multiplication differ from the
## naive formula PMR = beta * [pR/(pR+muM)] * exp(-muR*alpha)? 2026-12-04,
## after Lucas asked whether it is the inoculum's non-equilibrium stage
## structure.
##
## The gap measured on 2026-12-03 was -1.3% at a 40 h cycle and +5.0% at
## 48 h for a target of 6 -- note the SIGN FLIPS, which a systematic formula
## error would not do. Three candidate causes, two of which can be computed
## in closed form and so ruled in or out without simulating:
##
##  1. GENERATION-TIME DISPERSION. With an Erlang(n) development time the
##     population's growth rate solves Euler-Lotka, 1 = R0 (1 + r alpha/n)^-n,
##     so the per-cycle growth is exp(r alpha) = exp(n (R0^(1/n) - 1)), not
##     R0. Closed form below.
##  2. MEROZOITES NOT AT QUASI-STEADY STATE. The formula's invasion fraction
##     pR/(pR + muM) assumes dM/dt = 0; under growth at rate r it is
##     pR/(r + pR + muM), which is SMALLER. Closed form below.
##  3. THE INOCULUM TRANSIENT -- Lucas's hypothesis. The generator starts
##     with every parasite circulating in a narrow age window, far from the
##     stable age distribution, and 72-216 h is only 3.0 to 3.6 cycles later.
##     Measured below by sliding a whole-cycle window out to 400 h, which is
##     still before resource limitation bites.
##
##   Rscript --vanilla _scripts/pmr-formula-gap.R > _data/pmr-formula-gap-<date>.txt

source("_scripts/simgen-pak.R", local = TRUE)
options(width = 160)
T0 <- 5.96e-5; muR <- 1/115; muM <- 199.6; Rstar <- 4.742e6; NC <- 384L

cat("1. THE TWO CLOSED-FORM CORRECTIONS, which need no simulation. Cells: the\n")
cat("   per-cycle multiplication each predicts against the naive R0, and the\n")
cat("   percent it moves it. Both are tiny, so neither can explain a 5% gap.\n\n")
cat("   R0   cycle   n     Euler-Lotka exp(r*alpha)   shift     merozoite QSS shift\n")
for (R0 in c(2, 6, 16)) for (cl in c(40, 48)) {
    ad <- cl / 24
    el <- exp(NC * (R0^(1/NC) - 1))
    r  <- log(R0) / ad
    p  <- pak_p_for_pmr(R0, 22, ad, muR, muM, Rstar)
    f  <- p * Rstar / (p * Rstar + muM); fe <- p * Rstar / (r + p * Rstar + muM)
    cat(sprintf("  %3g   %4g h  %3d       %8.4f        %+6.2f%%        %+6.2f%%\n",
                R0, cl, NC, el, 100 * (el / R0 - 1), 100 * (fe / f - 1)))
}

cat("\n2. THE TRANSIENT. Realised per-cycle multiplication from a log-linear\n")
cat("   fit of the TOTAL parasite curve over a window of exactly three\n")
cat("   cycles, slid outward from 72 h. If the inoculum's stage structure is\n")
cat("   the cause, the value should settle as the window moves away from\n")
cat("   t = 0 and the age distribution relaxes. The target is 6 throughout,\n")
cat("   with p calibrated on 72-216 h, so the 72 h row is 6 by construction\n")
cat("   and every later row shows the drift.\n\n")
for (cl in c(40, 48)) {
    pc <- pak_calibrate_p(cl, 6, 22, T0)
    s <- pak_simulate(cl, NA, 22, T0, 1, 1, 13, NC, 440, 1/60, p = pc)
    cat(sprintf("   cycle_length %g h, calibrated p %.4e\n", cl, pc))
    cat("      window start (h)   cycles since t=0   realised PMR\n")
    for (st in seq(72, 440 - 3 * cl, by = cl / 2)) {
        r <- pak_realised_pmr(s, cl, c(st, st + 3 * cl))
        cat(sprintf("        %8.1f             %5.2f            %7.4f\n", st, st / cl, r))
    }
    cat("\n")
}

## CORRECTED 2026-12-04 (audit item 11). This section's header used to say
## the generator was "started from the state the FIRST run reached at 400 h,
## rescaled back down". It does no such thing: there is no restart and no
## rescaling. It runs the SAME inoculum start out to 440 h and measures the
## growth over the last three cycles, by which time the age distribution has
## relaxed on its own. That is a legitimate way to get a near-stable age
## structure, but it is a different procedure and it carries a different
## risk -- the population is 200 h larger, so resource depletion, not the
## transient, could be what moves the number. The header now describes what
## the code does, and the depletion is MEASURED rather than asserted.
cat("3. WHAT IT WOULD BE WITH NO TRANSIENT AT ALL. The same generator run from\n")
cat("   the SAME inoculum start out to 440 h, with the growth measured over\n")
cat("   the last three cycles instead of over 72-216 h. No restart and no\n")
cat("   rescaling: the age distribution relaxes on its own over 440 h. Cells:\n")
cat("   realised PMR over 72-216 h from the inoculum start; the same over the\n")
cat("   last three cycles of the 440 h run; the Euler-Lotka prediction; and\n")
cat("   the smallest red-cell count over that late window as a fraction of\n")
cat("   Rstar, which must stay near 1 or depletion is what moved the number.\n\n")
cat("   cycle   from the inoculum   late in a 440 h run   Euler-Lotka   min RBC/Rstar\n")
for (cl in c(40, 48)) {
    pc <- pak_calibrate_p(cl, 6, 22, T0)
    a <- pak_realised_pmr(pak_simulate(cl, NA, 22, T0, 1, 1, 13, NC, 240, 1/60, p = pc), cl)
    s2 <- pak_simulate(cl, NA, 22, T0, 1, 1, 13, NC, 440, 1/60, p = pc)
    b <- pak_realised_pmr(s2, cl, c(440 - 3 * cl, 440))
    w <- s2$time >= 440 - 3 * cl & s2$time <= 440
    dep <- min(s2$rbc[w]) / 4.742e6
    cat(sprintf("   %4g h      %8.4f              %8.4f          %8.4f      %8.5f%s\n",
                cl, a, b, exp(NC * (6^(1/NC) - 1)), dep,
                if (dep < 0.99) "  <- DEPLETED, number not usable" else ""))
}
cat("\nDONE\n")
