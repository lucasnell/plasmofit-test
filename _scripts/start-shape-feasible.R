## WHAT DOES THE `start_alpha >= 1` BOUND ACTUALLY FORBID? 2026-12-08, Lucas:
## "Given that the sd is likely to change when we include hierarchical
## differences in beta centers across trial x cohort groups, I don't see the
## constraint you mentioned for a fixed window approach being very
## convincing."
##
## THE CLAIM BEING CHECKED. I argued that on a FIXED [0, 24 h] window a
## per-cohort start cannot shift EARLIER, because at entry 78's fitted sd the
## earliest reachable mean under `start_alpha >= 1` is 5.79 h and entry 78
## already sits at 5.95 h. That calculation HELD THE SD FIXED. Lucas's point
## is that a hierarchy over the centres would move the sd too. This script
## works out the whole feasible region instead of one slice of it, and
## separates two different bounds that I had conflated:
##
##   a >= 1 AND b >= 1   what `archer_fit.stan` imposes today
##                       (`real<lower=1, upper=start_shape_cap> start_alpha`,
##                       same for `start_beta`), and what I had been treating
##                       as the biological requirement
##   b >= 1 only         what "no U-shape" actually requires. Beta(a, b) is
##                       U-shaped only when a < 1 AND b < 1. With b >= 1 and
##                       a < 1 the density is strictly DECREASING on the whole
##                       window -- most mass at young ages with a tail to the
##                       old ones -- which is the shape a blood-stage inoculum
##                       from a donor's circulating parasites should have.
##
## A note on where the window matters: section 4 asks whether a sub-window
## [c, c + w] with w < 24 can even reproduce entry 78's fitted start, which is
## a precondition for using one as the vehicle for a per-cohort shift.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/start-shape-feasible.R \
##       > _data/start-shape-feasible-<date>.txt

options(width = 110)
W  <- 24                       # start_window, hours
A0 <- 1.0510; B0 <- 3.1890     # entry 78 posterior means (recovery-gen.R)

bmean <- function(a, b, w = W) w * a / (a + b)
bsd   <- function(a, b, w = W) w * sqrt(a * b / ((a + b)^2 * (a + b + 1)))

cat("WHAT THE start_alpha >= 1 BOUND FORBIDS\n")
cat("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"),
    " by _scripts/start-shape-feasible.R\n", sep = "")
cat(strrep("=", 110), "\n\n")

cat("1. WHERE ENTRY 78 SITS. Cells: the fitted Beta shapes and the mean and\n")
cat("   sd of starting age they imply on a 24 h window, in hours; then the\n")
cat("   ratio sd/mean, which is the quantity the shape bound constrains.\n\n")
M0 <- bmean(A0, B0); S0 <- bsd(A0, B0)
cat(sprintf("   start_alpha  %7.4f   (hard lower bound in the Stan model: 1)\n", A0))
cat(sprintf("   start_beta   %7.4f\n", B0))
cat(sprintf("   mean         %7.4f h\n", M0))
cat(sprintf("   sd           %7.4f h\n", S0))
cat(sprintf("   sd / mean    %7.4f\n", S0 / M0))
cat(sprintf("   alpha is %.1f%% above its lower bound\n\n", 100 * (A0 - 1)))

cat("2. THE CEILING THAT a >= 1 PUTS ON SPREAD. With a = 1 exactly and b\n")
cat("   free, mean = W/(1+b) and sd = mean * sqrt((W-mean)/(W+mean)), and\n")
cat("   raising a above 1 only lowers the ratio. So a >= 1 does NOT put a\n")
cat("   floor under the mean -- it caps sd/mean, and the cap tightens as the\n")
cat("   mean falls. Cells: a candidate cohort mean in hours; the largest sd\n")
cat("   in hours any a >= 1, b >= 1 Beta on [0, 24] can have at that mean;\n")
cat("   and that sd as a fraction of entry 78's fitted 4.527 h.\n\n")
ratio_cap <- function(m, w = W) sqrt((w - m) / (w + m))   # a = 1 branch
cat("   mean (h)   max sd (h)   as frac of fitted sd\n")
for (m in c(2, 3, 4, 5, M0, 7, 8, 10, 12)) {
    cap <- m * ratio_cap(m)
    cat(sprintf("   %8.2f   %10.3f   %20.3f%s\n", m, cap, cap / S0,
                if (abs(m - M0) < 1e-6) "   <- entry 78" else ""))
}
mfloor <- uniroot(function(m) m * ratio_cap(m) - S0, c(0.01, W / 2))$root
cat(sprintf("\n   At the FITTED sd of %.3f h the earliest mean reachable is %.2f h;\n",
            S0, mfloor))
cat(sprintf("   entry 78 fits %.2f h, i.e. %.2f h above it. That was the\n", M0, M0 - mfloor))
cat("   number I quoted, and it is the right number ONLY if the sd is held.\n")

cat("\n3. WITH THE SD FREE TO MOVE. A hierarchy over the centres moves the sd\n")
cat("   too, so the relevant question is how much spread a cohort has to\n")
cat("   give up to sit earlier. Cells: a per-cohort mean; the max sd there;\n")
cat("   and the ratio of that max sd to the max sd at entry 78's mean, i.e.\n")
cat("   the proportional loss of spread capacity the bound forces.\n\n")
cap0 <- M0 * ratio_cap(M0)
cat("   mean (h)   shift from 5.95 h   max sd (h)   spread capacity vs entry 78\n")
for (m in c(2.95, 3.95, 4.95, M0, 6.95, 7.95, 9.95)) {
    cap <- m * ratio_cap(m)
    cat(sprintf("   %8.2f   %17.2f   %10.3f   %26.3f\n", m, m - M0, cap, cap / cap0))
}
cat("\n   The coupling is close to proportional, because entry 78 already\n")
cat(sprintf("   sits at %.1f%% of the ceiling: a cohort 2 h earlier may keep only\n",
            100 * S0 / cap0))
cat("   about three quarters of the spread, and one 3 h earlier about two\n")
cat("   thirds. So the model would be forced to read 'earlier' and 'more\n")
cat("   synchronised' as the same direction -- not a floor, but a built-in\n")
cat("   mean-sd correlation with no mechanism behind it.\n")

cat("\n4. CAN A SUB-WINDOW [c, c + w] EVEN REPRODUCE ENTRY 78? The same cap\n")
cat("   applies with W replaced by w, so a narrower window tightens it. A\n")
cat("   cohort whose mean is 5.95 h sits at a relative position 5.95 - c\n")
cat("   inside its window, and the cap rises with that relative position, so\n")
cat("   the best case is c = 0. Cells: the window width; the mean's position\n")
cat("   inside the window at c = 0; the largest sd in hours available there;\n")
cat("   and whether entry 78's fitted 4.527 h is reachable AT ITS OWN MEAN.\n\n")
cat("   w (h)   rel. mean at c = 0 (h)   max sd (h)   fitted sd at that mean?\n")
for (w in c(16, 18, 20, 22, 24)) {
    cap_w <- M0 * sqrt((w - M0) / (w + M0))
    cat(sprintf("   %5d   %22.2f   %10.3f   %s\n", w, M0, cap_w,
                if (cap_w >= S0) "yes" else "NO"))
}
cat("\n   This is the part I had wrong in the other direction: the sub-window\n")
cat("   I proposed as the fix cannot represent the start the data currently\n")
cat("   want. Entry 78 needs essentially the full 24 h at a = 1, so any w\n")
cat("   that leaves room to shift leaves too little room to spread.\n")

cat("\n5. WHAT THE BIOLOGY ACTUALLY RULES OUT. Beta(a, b) is U-shaped only\n")
cat("   when BOTH a < 1 and b < 1. Cells: a shape pair; the shape of the\n")
cat("   density; whether it is U-shaped; and the mean and sd it gives.\n\n")
cat("   a       b       density shape                  U?    mean (h)   sd (h)\n")
shp <- function(a, b) if (a < 1 && b < 1) "U, mass at both ends" else
    if (a < 1) "strictly decreasing (J)" else if (b < 1) "strictly increasing" else
    if (a == 1 && b > 1) "decreasing from a finite peak" else "interior mode"
for (ab in list(c(A0, B0), c(1, 3.19), c(0.7, 3.19), c(0.4, 3.19), c(0.4, 0.7), c(2, 3.19))) {
    a <- ab[1]; b <- ab[2]
    cat(sprintf("   %-7.3f %-7.3f %-29s %-5s %8.3f %8.3f\n", a, b, shp(a, b),
                if (a < 1 && b < 1) "YES" else "no", bmean(a, b), bsd(a, b)))
}
cat("\n   So the biological requirement is b >= 1, not a >= 1. Dropping the\n")
cat("   bound on a alone keeps every admissible shape monotone decreasing.\n")

cat("\n6. WHAT b >= 1 ALONE COSTS. Reparameterise to the mean fraction\n")
cat("   m = mean/W and the concentration k = a + b, so a = m k and\n")
cat("   b = (1 - m) k. Then b >= 1 is just k >= 1/(1 - m). Cells: a cohort\n")
cat("   mean in hours; the smallest concentration it allows; the largest sd\n")
cat("   in hours at that concentration; and entry 78's own k for scale.\n\n")
cat("   mean (h)   min k   max sd (h)   fitted sd reachable?\n")
for (m in c(2, 3, 4, 5, M0, 8, 12)) {
    f <- m / W; kmin <- 1 / (1 - f)
    a <- f * kmin; b <- (1 - f) * kmin
    cat(sprintf("   %8.2f %7.3f   %10.3f   %s\n", m, kmin, bsd(a, b),
                if (bsd(a, b) >= S0) "yes" else "no"))
}
cat(sprintf("\n   entry 78's concentration k = a + b = %.3f, far above every min k\n",
            A0 + B0))
cat("   above, so the constraint is slack everywhere a cohort might sit and\n")
cat("   a hierarchical mean is not truncated on either side.\n")
cat("\nDONE\n")
