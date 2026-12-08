## CAN `start_alpha` GO BELOW 1? 2026-12-08, Lucas: "start_alpha should be
## bound > 0, right?"
##
## Mathematically yes -- Beta(a, b) is defined for any a > 0, and with
## b >= 1 every a > 0 gives a strictly decreasing density, which is the shape
## a blood-stage inoculum should have (findings.md, "The `start_alpha >= 1`
## bound is mine, not the biology's"). But the bound is not only a
## declaration. `windowed_beta_starts()` in the package
## (`inst/stan/functions/plasmofit.stan`) integrates the RAW DENSITY over
## each compartment by 5-point Gauss-Legendre, and its own header says
## "Requires a, b >= 1 (below 1 the density is unbounded at an edge)". A
## 5-point polynomial rule on an integrable singularity has no error bound.
##
## THIS SCRIPT measures that error, shows it is confined to compartment 1,
## and tests the fix: on [0, h] substitute x = u^(1/a), which turns
##   int_0^h x^(a-1) (1-x)^(b-1) dx  into  (1/a) int_0^(h^a) (1-u^(1/a))^(b-1) du,
## an integrand with no singularity, so the same 5-point rule is accurate.
## Only compartment 1 needs it: b >= 1 leaves the x = 1 edge regular.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/start-alpha-below-one.R \
##       > _data/start-alpha-below-one-<date>.txt

options(width = 110)
GX  <- c(-0.9061798459386640, -0.5384693101056831, 0,
          0.5384693101056831,  0.9061798459386640)
GW  <- c(0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
         0.4786286704993665, 0.2369268850561891)

## the package's rule, on the UNIT scale x in [0, 1] of the window
gl_cell <- function(lo, hi, a, b) {
    mid <- 0.5 * (lo + hi); half <- 0.5 * (hi - lo)
    x <- mid + half * GX
    half * sum(GW * x^(a - 1) * (1 - x)^(b - 1))
}
## the fix, for the cell touching x = 0 only
gl_cell0 <- function(hi, a, b) {
    ua <- hi^a
    mid <- 0.5 * ua; half <- 0.5 * ua
    u <- mid + half * GX
    (1 / a) * half * sum(GW * (1 - u^(1 / a))^(b - 1))
}
exact <- function(lo, hi, a, b) (pbeta(hi, a, b) - pbeta(lo, a, b)) * beta(a, b)

cat("CAN start_alpha GO BELOW 1? THE QUADRATURE, NOT THE BETA, IS THE LIMIT\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/start-alpha-below-one.R\n", sep = "")
cat(strrep("=", 110), "\n\n")

B <- 3.1890                       # entry 78's start_beta
NC <- 768; CL <- 41.358; WIN <- 24
w  <- WIN / CL                    # window as a fraction of a cycle
m  <- floor(w * NC)               # compartments inside the window
h  <- (1 / NC) / w                # one compartment, on the window's unit scale
cat(sprintf("Setting: entry 78's geometry. n_c %d, cycle_length %.3f h,\n", NC, CL))
cat(sprintf("start_window %g h, so the window is %.4f of a cycle and spans %d\n", WIN, w, m))
cat(sprintf("compartments; one compartment is %.6f of the window (%.4f h).\n",
            h, CL / NC))
cat(sprintf("start_beta held at entry 78's %.4f throughout.\n\n", B))

cat("1. THE ERROR IS IN COMPARTMENT 1 ONLY. Cells: the compartment's exact\n")
cat("   Beta mass as a fraction of the whole window (pbeta differences); the\n")
cat("   package's 5-point Gauss-Legendre value the same way; and the signed\n")
cat("   relative error of the quadrature, in percent. Three values of\n")
cat("   `start_alpha`, one at the current bound and two below it.\n\n")
cat("   start_alpha   cell   exact mass    GL mass    rel err\n")
for (a in c(1.0510, 0.7, 0.3)) {
    tot <- beta(a, B)
    for (i in 1:4) {
        lo <- (i - 1) * h; hi <- i * h
        e <- exact(lo, hi, a, B) / tot; q <- gl_cell(lo, hi, a, B) / tot
        cat(sprintf("   %11.4f %6d   %10.6f %10.6f  %+8.3f%%\n",
                    a, i, e, q, 100 * (q - e) / e))
    }
    cat("\n")
}

cat("2. WHAT IT COSTS THE WHOLE START. Cells: `start_alpha`; the exact mass\n")
cat("   in compartment 1 as a percent of the inoculum; the quadrature's\n")
cat("   relative error there; the resulting error in compartment 1's share\n")
cat("   of the inoculum, in percentage points AFTER the softmax renormalises\n")
cat("   every compartment; and the mean starting age in hours, exact against\n")
cat("   the quadrature's.\n\n")
cat("   start_alpha   cell-1 mass   cell-1 err   after renorm   mean age (exact)   (GL)\n")
for (a in c(1.0510, 1.0, 0.9, 0.7, 0.5, 0.3)) {
    tot <- beta(a, B)
    lo <- (0:(m - 1)) * h; hi <- pmin((1:m) * h, 1)
    e <- (pbeta(hi, a, B) - pbeta(lo, a, B))
    q <- vapply(seq_len(m), \(i) gl_cell(lo[i], hi[i], a, B), 0) / tot
    e <- e / sum(e); q <- q / sum(q)
    ages <- (lo + hi) / 2 * WIN
    cat(sprintf("   %11.4f   %10.4f%%   %+9.3f%%   %+11.4f pp   %16.4f %6.4f\n",
                a, 100 * e[1], 100 * (gl_cell(0, h, a, B) / tot /
                   (pbeta(h, a, B) - pbeta(0, a, B)) - 1),
                100 * (q[1] - e[1]), sum(e * ages), sum(q * ages)))
}

cat("\n3. THE FIX. Substituting x = u^(1/a) on [0, h] removes the singularity\n")
cat("   and the same 5-point rule becomes accurate. Cells: `start_alpha`;\n")
cat("   compartment 1's relative error under the package's rule; and under\n")
cat("   the substitution. Only compartment 1 needs it, since b >= 1 leaves\n")
cat("   the x = 1 edge regular -- section 1 shows compartments 2-4 are\n")
cat("   already exact to a few parts in 10^4.\n\n")
cat("   start_alpha   GL as written   with substitution\n")
for (a in c(1.0510, 1.0, 0.9, 0.7, 0.5, 0.3, 0.1)) {
    tot <- beta(a, B)
    ex <- (pbeta(h, a, B) - pbeta(0, a, B))
    cat(sprintf("   %11.4f   %+13.4f%%   %+17.3e\n", a,
                100 * (gl_cell(0, h, a, B) / tot / ex - 1),
                (gl_cell0(h, a, B) / tot / ex - 1)))
}
cat("\n   The substitution is exact to machine precision at a = 1 as well, so\n")
cat("   it can replace the first cell unconditionally rather than branching.\n")
cat("\nDONE\n")
