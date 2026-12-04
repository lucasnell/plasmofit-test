## GENERATOR for the recovery test: Pak et al. (2024)'s structure with
## Kriek/Archer sequestration added. Specification and parameter sources:
## `claude/simulation-design.md` (Lucas chose this generator 2026-11-30).
## Sourced by the study driver; running it directly runs the verification.
##
## STATE. Red cells R, merozoites M, and a development chain of n
## compartments split into circulating C and sequestered S:
##
##   dR/dt   = lambda (1 - R/K) - p M R - muR R
##   dC_1/dt = p M R                - g C_1 - muR C_1
##   dC_k/dt = g C_{k-1} (1 - q_k)  - g C_k - muR C_k        k = 2..n
##   dS_k/dt = g C_{k-1} q_k + g S_{k-1} - g S_k - muR S_k   k = 2..n
##   dM/dt   = beta g (C_n + S_n)   - p M R - muM M
##
## with g = n / alpha. q_k is the Archer (2018) convention taken from the
## Kriek (2003) sigmoid, IDENTICAL to make_q_vals in the package: q_1 = 0 and
## q_k = 1 - y_k / y_{k-1} for the non-sequestration probability y. The
## observable is sum(C), circulating iRBC, as in the data.
##
## WHAT IS INDEPENDENT OF OUR MODEL, and what is not. Independent: an
## explicit merozoite stage with its own mortality and invasion kinetics,
## resource limitation, and RBC mortality acting on infected cells. NOT
## independent: the sequestration curve, which is the only published one and
## is shared with our model and with Greischar & Childs's. Any claim rests on
## it (`claude/references.md`, "Where the sequestration curve actually comes
## from").
##
##   Rscript --vanilla _scripts/simgen-pak.R > _data/simgen-pak-verify-<date>.txt

## ---- sequestration, byte-equivalent to the package ------------------------
pak_q_vals <- function(cycle_length, n) {
    p1 <- 11.3869 / 467.6209; p2 <- 1.0; p3 <- 18.5802; p4 <- 0.2242
    step <- cycle_length / n
    l1 <- log1p(-p1); l2 <- if (p2 < 1) log1p(-p2) else -Inf
    k <- seq_len(n); lu <- p4 * (p3 - k * step) * log(10)
    ## log_sum_exp(l1 + lu, l2) - log1p_exp(lu)
    a <- l1 + lu
    lse <- if (is.infinite(l2)) a else pmax(a, l2) + log1p(exp(-abs(a - l2)))
    log_y <- lse - (pmax(lu, 0) + log1p(exp(-abs(lu))))
    q <- c(0, -expm1(diff(log_y)))
    list(q = q, y = exp(log_y))
}

## ---- invasion rate solved from a target per-cycle multiplication ----------
## PMR = beta * [p R* / (p R* + muM)] * exp(-muR * alpha), so for an invasion
## fraction f the rate is p = muM / R* * f / (1 - f).
pak_p_for_pmr <- function(pmr, beta, alpha_d, muR, muM, Rstar) {
    f <- pmr / (beta * exp(-muR * alpha_d))
    if (f >= 1) return(NA_real_)          # unreachable at this burst size
    muM / Rstar * f / (1 - f)
}
pak_max_pmr <- function(beta, alpha_d, muR) beta * exp(-muR * alpha_d)

## ---- the generator --------------------------------------------------------
## cycle_length and times in HOURS; rates internally per DAY.
## DENSITIES ARE PER MICROLITRE, because Rstar is, while `para` in
## _data/wockner-cleaned.csv is per MILLILITRE. Entry 75's delta_total0 of
## -1.225 log10 per mL is therefore total0 = 5.96e-5 per uL here. Getting
## this wrong by 1000x is the difference between a run inside the data's
## range and one that depletes the red cells.
## start_a, start_b, start_window: the inoculum's ages at t = 0 follow
## Beta(start_a, start_b) on [0, start_window] hours, ALL CIRCULATING
## (settled 2026-12-01), scaled to total0 parasites per uL.
pak_simulate <- function(cycle_length, pmr, beta, total0,
                         start_a = 1, start_b = 1, start_window = 13,
                         n = 384L, t_max = 240, dt_h = 1/60,
                         Rstar = 4.742e6, muR = 1/115, muM = 199.6,
                         lambda_mult = 5, p = NULL, out_times = NULL) {
    alpha_d <- cycle_length / 24
    if (is.null(p)) p <- pak_p_for_pmr(pmr, beta, alpha_d, muR, muM, Rstar)
    if (is.na(p)) stop("PMR ", pmr, " is unreachable at burst size ", beta)
    lam <- lambda_mult * muR * Rstar
    K   <- Rstar / (1 - muR * Rstar / lam)
    g   <- n / alpha_d
    q   <- pak_q_vals(cycle_length, n)$q
    om1 <- 1 - q

    ## initial condition: Beta(a, b) on [0, w] in hours, mapped to the
    ## compartments it covers, all circulating
    step <- cycle_length / n
    edges <- pmin(seq(0, n) * step, start_window) / start_window
    mass <- diff(pbeta(edges, start_a, start_b))
    C <- total0 * mass; S <- rep(0, n); Rc <- Rstar; M <- 0

    dt <- dt_h / 24
    nst <- as.integer(round(t_max / dt_h))
    keep <- if (is.null(out_times)) seq(0, t_max, by = 0.25) else sort(unique(out_times))
    ki <- as.integer(round(keep / dt_h)) + 1L
    circ <- numeric(length(keep)); tot <- numeric(length(keep))
    rbc <- numeric(length(keep)); j <- 1L

    deriv <- function(Rc, C, S, M) {
        inv <- p * M * Rc
        fC <- g * C; fS <- g * S
        dC <- c(inv, fC[-n] * om1[-1]) - fC - muR * C
        dS <- c(0, fC[-n] * q[-1] + fS[-n]) - fS - muR * S
        dR <- lam * (1 - Rc / K) - inv - muR * Rc
        dM <- beta * g * (C[n] + S[n]) - inv - muM * M
        list(dR = dR, dC = dC, dS = dS, dM = dM)
    }
    for (i in seq_len(nst + 1L)) {
        if (j <= length(ki) && i == ki[j]) {
            circ[j] <- sum(C); tot[j] <- sum(C) + sum(S); rbc[j] <- Rc; j <- j + 1L
        }
        if (i > nst) break
        k1 <- deriv(Rc, C, S, M)
        k2 <- deriv(Rc + dt/2*k1$dR, C + dt/2*k1$dC, S + dt/2*k1$dS, M + dt/2*k1$dM)
        k3 <- deriv(Rc + dt/2*k2$dR, C + dt/2*k2$dC, S + dt/2*k2$dS, M + dt/2*k2$dM)
        k4 <- deriv(Rc + dt*k3$dR,   C + dt*k3$dC,   S + dt*k3$dS,   M + dt*k3$dM)
        Rc <- Rc + dt/6*(k1$dR + 2*k2$dR + 2*k3$dR + k4$dR)
        C  <- C  + dt/6*(k1$dC + 2*k2$dC + 2*k3$dC + k4$dC)
        S  <- S  + dt/6*(k1$dS + 2*k2$dS + 2*k3$dS + k4$dS)
        M  <- M  + dt/6*(k1$dM + 2*k2$dM + 2*k3$dM + k4$dM)
        C[C < 0] <- 0; S[S < 0] <- 0; M <- max(M, 0)
    }
    list(time = keep, circulating = circ, total = tot, rbc = rbc,
         p = p, g = g, K = K, lambda = lam)
}

## ---- the TRUTH, in closed form ---------------------------------------------
## SUPERSEDES the calibrated, window-based definition used on 2026-12-03.
## That one measured the realised multiplication by a log-linear fit over a
## window, which carries +/-8% of PHASE artefact even across a whole number
## of cycles, because for y = A e^{rt} g(t) with g periodic the OLS slope
## picks up cov(t, log g) (`_scripts/pmr-formula-gap.R`). Two cells both
## labelled PMR 16 could then differ by more than the bias under test.
##
## The truth is instead the population's asymptotic per-cycle growth, which
## is exact and phase-free. With an Erlang(n) development time the growth
## rate solves Euler-Lotka, 1 = R0 (1 + r alpha / n)^-n, so
##
##     per-cycle growth  G = exp(r alpha) = exp(n (R0^(1/n) - 1))
##     net reproduction  R0 = beta * f * exp(-muR alpha),  f = pR*/(pR* + muM)
##
## Both directions are closed form, so a cell is LABELLED by G and p is
## COMPUTED, with no root-find. Dropping the search also removes the failure
## mode that let it land above f = 0.85 in a region where the generator has
## blown up (`claude/simulation-design.md`, the grid scan).
pak_G_from_R0 <- function(R0, n = 384L) exp(n * (R0^(1 / n) - 1))
pak_R0_from_G <- function(G, n = 384L) (1 + log(G) / n)^n

## invasion fraction, then invasion rate, for a target per-cycle growth G
pak_f_for_G <- function(G, beta, alpha_d, muR = 1/115, n = 384L)
    pak_R0_from_G(G, n) / (beta * exp(-muR * alpha_d))
pak_p_for_G <- function(G, beta, alpha_d, muR = 1/115, muM = 199.6,
                        Rstar = 4.742e6, n = 384L) {
    f <- pak_f_for_G(G, beta, alpha_d, muR, n)
    if (!is.finite(f) || f >= 1) return(NA_real_)
    muM / Rstar * f / (1 - f)
}
## the largest per-cycle growth a burst size allows, as f -> 1
pak_max_G <- function(beta, alpha_d, muR = 1/115, n = 384L)
    pak_G_from_R0(beta * exp(-muR * alpha_d), n)

## SUPERSEDED but RESTORED 2026-12-04: `p` is now computed in closed form
## above, and this root-find was removed when that landed -- but five call
## sites in this file, `simstudy-grid-scan.R` and `pmr-formula-gap.R` still
## reference it, so deleting it left three scripts unable to run and three
## saved outputs unreproducible. Kept so those outputs can be regenerated.
## DO NOT use it for new work: it calibrates against a windowed log-linear
## fit that carries +/-8% of phase artefact, which is why it was replaced.
pak_calibrate_p <- function(cycle_length, pmr_target, beta, total0,
                            start_a = 1, start_b = 1, start_window = 13,
                            n = 384L, tol = 1e-4, window = c(72, 216), ...) {
    alpha_d <- cycle_length / 24
    f_need <- pmr_target / pak_max_pmr(beta, alpha_d, 1/115)
    if (!is.finite(f_need) || f_need > 0.85) return(NA_real_)
    p0 <- pak_p_for_pmr(pmr_target, beta, alpha_d, 1/115, 199.6, 4.742e6)
    if (is.na(p0)) return(NA_real_)
    f <- function(lp) {
        s <- pak_simulate(cycle_length, NA, beta, total0, start_a, start_b,
                          start_window, n, t_max = max(window) + 24,
                          p = exp(lp), ...)
        r <- pak_realised_pmr(s, cycle_length, window)
        if (!is.finite(r) || r <= 0) return(NA_real_)
        log(r) - log(pmr_target)
    }
    lo <- log(p0) - 1.5; hi <- log(p0) + 1.5
    fh <- f(hi); while (is.finite(fh) && fh < 0) {
        hi <- hi + 1; if (hi > 0) stop("p search diverged"); fh <- f(hi) }
    if (!is.finite(fh)) return(NA_real_)
    fl <- f(lo); while (is.finite(fl) && fl > 0) { lo <- lo - 1; fl <- f(lo) }
    if (!is.finite(fl)) return(NA_real_)
    pc <- exp(uniroot(f, c(lo, hi), tol = tol)$root)
    chk <- pak_simulate(cycle_length, NA, beta, total0, start_a, start_b,
                        start_window, n, t_max = max(window) + 24, p = pc, ...)
    r <- pak_realised_pmr(chk, cycle_length, window)
    if (!is.finite(r) || abs(r / pmr_target - 1) > 1e-3 ||
        !all(is.finite(chk$circulating))) return(NA_real_)
    pc
}

## PHASE-AVERAGED measurement, for verifying the above ONCE rather than per
## cell: regress log(total) on time WITH harmonics of the cycle, so the
## oscillation is absorbed instead of leaking into the slope.
pak_growth_harmonic <- function(sim, cycle_length, window = c(72, 216), K = 3L) {
    k <- sim$time >= window[1] & sim$time <= window[2] & is.finite(sim$total) &
         sim$total > 0
    if (sum(k) < 4 + 2 * K) return(NA_real_)
    t <- sim$time[k]; y <- log(sim$total[k])
    H <- do.call(cbind, lapply(seq_len(K), \(m)
        cbind(sin(2 * pi * m * t / cycle_length), cos(2 * pi * m * t / cycle_length))))
    exp(coef(lm(y ~ t + H))[["t"]] * cycle_length)
}

## kept for the record: the superseded window-fit measurement, which is what
## the phase diagnostic measured and should not be used as a truth
pak_realised_pmr <- function(sim, cycle_length, window = c(72, 216)) {
    k <- sim$time >= window[1] & sim$time <= window[2] & is.finite(sim$total) &
         sim$total > 0
    if (sum(k) < 3) return(NA_real_)
    exp(coef(lm(log(sim$total[k]) ~ sim$time[k]))[[2]] * cycle_length)
}

## ---- verification, run when this file is executed directly ----------------
if (sys.nframe() == 0L) {
    options(width = 150)
    T0 <- 5.96e-5   # per uL; entry 75's delta_total0 = -1.225 log10 per mL
    cat("GENERATOR VERIFICATION, Pak et al. 2024 structure with Kriek/Archer\n")
    cat("sequestration. All checks are stopifnot-gated.\n\n")

    cat("1. SEQUESTRATION MATCHES THE PACKAGE. q from pak_q_vals against the\n")
    cat("   installed plasmofit::make_q_vals at the same cycle_length and n_c.\n")
    cat("   Cells: the largest absolute difference over all compartments.\n\n")
    .libPaths(c("/home2/lan68/plasmofit/.Rlib-t0",
                "/home/lan68/R/x86_64-pc-linux-gnu-library/4.6"))
    stopifnot(requireNamespace("plasmofit", quietly = TRUE))
    worst <- 0
    for (cl in c(40, 44, 48)) for (nc in c(96L, 384L)) {
        d <- max(abs(pak_q_vals(cl, nc)$q - plasmofit:::make_q_vals(cl, nc)))
        worst <- max(worst, d)
        cat(sprintf("   cycle_length %2g, n %3d: max |diff| %.3e\n", cl, nc, d))
    }
    stopifnot(worst < 1e-12)

    cat("\n2. THE MAXIMUM ATTAINABLE PMR, which the burst size caps because an\n")
    cat("   invasion fraction cannot exceed 1. Cells: beta*exp(-muR*alpha),\n")
    cat("   and the STARTING invasion rate p from the naive formula, per uL\n")
    cat("   per merozoite per day. These supersede the table in\n")
    cat("   simulation-design.md, which used muM 124.8 and muR 1/120.\n\n")
    muR <- 1/115; muM <- 199.6; Rstar <- 4.742e6
    cat("   beta  cycle   max PMR     p for PMR 2 / 4 / 6 / 8 / 16 / 32\n")
    for (beta in c(16, 34)) for (cl in c(40, 48)) {
        ad <- cl / 24
        ps <- vapply(c(2, 4, 6, 8, 16, 32),
                     \(x) pak_p_for_pmr(x, beta, ad, muR, muM, Rstar), 0)
        cat(sprintf("   %4g  %4g h   %6.2f     %s\n", beta, cl,
                    pak_max_pmr(beta, ad, muR),
                    paste(ifelse(is.na(ps), "    --   ", sprintf("%.2e", ps)), collapse = " / ")))
    }

    cat("\n3. THE NAIVE FORMULA IS NOT THE TRUTH, which is why p is calibrated.\n")
    cat("   Cells: the per-cycle multiplication the generator actually\n")
    cat("   realises over 72-216 h at the naive p, against the target. The\n")
    cat("   gap is the Erlang chain's generation-time dispersion plus the\n")
    cat("   inoculum transient, and it grows with the cycle length.\n\n")
    cat("   beta  cycle   target   realised at naive p   rel. error\n")
    for (beta in c(16, 34)) for (cl in c(40, 48)) for (pm in c(2, 6)) {
        s <- pak_simulate(cl, pm, beta, T0, 1, 1, 13, 384L, 240, 1/60)
        r <- pak_realised_pmr(s, cl)
        cat(sprintf("   %4g  %4g h    %5.1f          %7.3f          %8.2e\n",
                    beta, cl, pm, r, abs(r / pm - 1)))
    }

    cat("\n4. CALIBRATION HITS THE TARGET. p solved so the realised per-cycle\n")
    cat("   multiplication over 72-216 h equals the target. Cells: the\n")
    cat("   calibrated p and the realised value it produces.\n\n")
    cat("   beta  cycle   target   calibrated p   realised   rel. error\n")
    worst4 <- 0
    for (beta in c(16, 34)) for (cl in c(40, 48)) for (pm in c(2, 6)) {
        pc <- pak_calibrate_p(cl, pm, beta, T0)
        s <- pak_simulate(cl, NA, beta, T0, 1, 1, 13, 384L, 240, 1/60, p = pc)
        r <- pak_realised_pmr(s, cl); e <- abs(r / pm - 1); worst4 <- max(worst4, e)
        cat(sprintf("   %4g  %4g h    %5.1f      %.4e    %7.4f    %8.2e\n",
                    beta, cl, pm, pc, r, e))
    }
    cat(sprintf("\n   worst relative error %.2e\n", worst4))
    stopifnot(worst4 < 1e-3)

    cat("\n5. THE INTEGRATOR HAS CONVERGED. Same run at 1/60 h and 1/240 h\n")
    cat("   steps; cells are the largest relative difference in the\n")
    cat("   circulating curve over 72-216 h.\n\n")
    for (cl in c(40, 48)) {
        a <- pak_simulate(cl, 6, 16, T0, 1, 1, 13, 384L, 240, 1/60)
        b <- pak_simulate(cl, 6, 16, T0, 1, 1, 13, 384L, 240, 1/240)
        k <- a$time >= 72 & a$time <= 216
        d <- max(abs(a$circulating[k] - b$circulating[k]) / b$circulating[k])
        cat(sprintf("   cycle_length %g h: max relative difference %.3e\n", cl, d))
        stopifnot(d < 1e-4)
    }

    cat("\n6. SEQUESTRATION IS DOING WHAT IT SHOULD: the cycle-averaged\n")
    cat("   circulating fraction over the last cycle before 216 h. The\n")
    cat("   Kriek/Archer curve has half-sequestration at 18.58 h, so a longer\n")
    cat("   cycle must give a SMALLER fraction. The level is above the naive\n")
    cat("   18.58/cycle_length because a growing population is weighted toward\n")
    cat("   young, still-circulating ages; entry 75's own model gives 0.40 at\n")
    cat("   41.2 h and R 17.5, so the two are not directly comparable.\n\n")
    for (cl in c(40, 48)) {
        s <- pak_simulate(cl, 6, 16, T0, 1, 1, 13, 384L, 240, 1/60)
        k <- s$time >= 216 - cl & s$time <= 216
        cat(sprintf("   cycle_length %g h: %.3f\n", cl, mean(s$circulating[k] / s$total[k])))
    }

    cat("\n7. RESOURCE LIMITATION IS INERT OVER THE OBSERVED WINDOW, as\n")
    cat("   simulation-design.md predicted, and only over it: by 456-600 h at\n")
    cat("   PMR 6 the realised multiplication has collapsed to 0.61, which is\n")
    cat("   why the truth is defined on 72-216 h. Cells: peak circulating\n")
    cat("   parasitaemia per uL against the data's maximum of 110, and the\n")
    cat("   percent of red cells depleted by 216 h.\n\n")
    cat("   The data's own maximum is 110 per uL, so a cell whose peak is far\n")
    cat("   from that is not a realistic IBSM infection whatever its PMR.\n\n")
    cat("   beta  cycle   PMR   peak circ/uL   RBC depleted by 216 h\n")
    for (beta in c(16, 22, 34)) for (cl in c(40, 48)) for (pm in c(2, 8, 16, 32)) {
        pc <- pak_calibrate_p(cl, pm, beta, T0)
        if (is.na(pc)) { cat(sprintf("   %4g  %4g h  %4g      unreachable at this burst size\n",
                                     beta, cl, pm)); next }
        s <- pak_simulate(cl, NA, beta, T0, 1, 1, 13, 384L, 240, 1/60, p = pc)
        k <- s$time <= 216
        cat(sprintf("   %4g  %4g h  %4g      %9.2f            %8.4f%%\n", beta, cl, pm,
                    max(s$circulating[k]),
                    100 * (1 - s$rbc[max(which(k))] / s$rbc[1])))
    }

    cat("\nALL CHECKS PASSED\n")
}
