## Choose the recovery test's PMR grid on evidence rather than by analogy.
## 2026-12-04, after Lucas asked whether Garg et al.'s larger burst size
## should buy a higher true PMR. It should: the real data's own growth
## implies a PMR near 17 (entry 75's R = 17.51; the model-free slope gives
## 16.8 at a 41.2 h cycle), and before Garg that value was unreachable at
## every burst size the design allowed.
##
## For each (burst size, cycle length, target PMR): whether it is reachable,
## the invasion fraction f = PMR / (beta exp(-muR alpha)) it needs, the
## calibrated invasion rate, and the PEAK CIRCULATING PARASITAEMIA over
## 72-216 h in parasites per mL -- to be read against the data's own range,
## 1.0 to 109,759 per mL, median 531.5.
##
##   Rscript --vanilla _scripts/simstudy-grid-scan.R > _data/simstudy-grid-scan-<date>.txt

source("_scripts/simgen-pak.R", local = TRUE)
options(width = 165)
T0 <- 5.96e-5           # per uL; entry 75's delta_total0 = -1.225 log10 per mL
muR <- 1/115; muM <- 199.6; Rstar <- 4.742e6
DATA_MIN <- 1.0; DATA_MED <- 531.5; DATA_MAX <- 109759.3   # per mL

cat("THE DATA, for reading the peaks against: parasites per mL run from\n")
cat(sprintf("%.1f to %.1f, median %.1f.\n\n", DATA_MIN, DATA_MAX, DATA_MED))

cat("Cells: `f` is the invasion fraction the target needs, and must be below\n")
cat("1; `p` is the calibrated invasion rate (per uL per merozoite per day),\n")
cat("NA when the generator cannot realise the target over 72-216 h however\n")
cat("large p is; `peak` is the largest circulating parasitaemia over\n")
cat("72-216 h in parasites per mL; `verdict` reads the peak against the\n")
cat("data's range.\n\n")
cat("  beta  cycle    PMR       f        p          peak /mL     verdict\n")
res <- list()
for (beta in c(16, 22, 34)) for (cl in c(40, 48)) {
    for (pm in c(4, 6, 8, 12, 16, 20, 24, 29, 32)) {
        f <- pm / pak_max_pmr(beta, cl / 24, muR)
        if (f >= 1) {
            cat(sprintf("  %4g  %4g h  %5g   %6.3f   unreachable: needs invasion above 1\n",
                        beta, cl, pm, f)); next
        }
        pc <- try(pak_calibrate_p(cl, pm, beta, T0), silent = TRUE)
        if (inherits(pc, "try-error") || is.na(pc)) {
            cat(sprintf("  %4g  %4g h  %5g   %6.3f   NA         --           generator cannot realise it\n",
                        beta, cl, pm, f)); next
        }
        s <- pak_simulate(cl, NA, beta, T0, 1, 1, 13, 384L, 240, 1/60, p = pc)
        k <- s$time >= 72 & s$time <= 216
        pk <- max(s$circulating[k]) * 1000
        v <- if (pk < DATA_MIN) "BELOW the assay floor" else
             if (pk < 10 * DATA_MIN) "at the floor" else
             if (pk <= DATA_MAX) "inside the data's range" else
             sprintf("%.0fx the data's maximum", pk / DATA_MAX)
        cat(sprintf("  %4g  %4g h  %5g   %6.3f   %.3e  %10.1f   %s\n", beta, cl, pm, f, pc, pk, v))
        res[[length(res) + 1]] <- data.frame(beta, cl, pm, f, pk)
    }
}
R <- do.call(rbind, res)

cat("\nWHICH TARGET MATCHES THE DATA'S OWN GROWTH, per cycle length. The data\n")
cat("reach 109,759 per mL; the cell closest to that is the one an IBSM trial\n")
cat("would actually have produced, and is where the recovery test has most\n")
cat("to say about the published estimates.\n\n")
for (cl in c(40, 48)) {
    a <- R[R$cl == cl, ]
    i <- which.min(abs(log(a$pk) - log(DATA_MAX)))
    cat(sprintf("   cycle %g h: PMR %g at burst size %g, peak %.0f per mL\n",
                cl, a$pm[i], a$beta[i], a$pk[i]))
}
cat("\nDONE\n")
