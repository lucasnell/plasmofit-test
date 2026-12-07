## SHARED GENERATOR for the recovery test's two arms. 2026-12-06.
## Sourced by `_scripts/recovery-cheap-matched.R` (the current methods) and
## `_scripts/recovery-expensive.R` (our model), so BOTH ARMS SEE BYTE-
## IDENTICAL DATA and the comparison is exactly paired. Nothing here fits
## or samples; it only defines the design and the data.
##
## THE DESIGN (Lucas, 2026-12-06: "1 - c", "2 - 78", "3 - full model",
## "4 - no", then "12 is fine").
##
## GENERATOR: Pak et al.'s structure with Kriek/Archer sequestration
## (`_scripts/simgen-pak.R`), which is NOT our model -- it carries explicit
## merozoites, red-cell depletion and resource limitation. That is the
## point: both methods face the same independent process.
##
## TRUTHS, the decisive pair rather than a grid:
##   38.8 h  Wockner et al.'s estimate. If our model returns ~41.4 here,
##           our number is explained by our method.
##   41.4 h  ours (entry 78 gives 41.358). If the sine-wave returns ~38.8
##           here, their number is explained by theirs.
##
## INOCULUM: entry 78's own fitted start, Beta(1.0510, 3.1890) on [0, 24 h].
## This is the parameter the 2026-12-04 audit showed the recovery test is
## most sensitive to -- the cheap arm's first run used the simulate
## function's defaults, Beta(1,1) on [0,13], and the sine-wave bias moves
## over -1.95 to +0.95 h across that choice.
##
## OTHER GENERATOR SETTINGS, all from entry 78 or from the data:
##   beta 22            Garg et al. (2015) 3-D merozoite count for 3D7
##   G 16               the per-cycle growth these data show
##   n (gen mesh) 768   entry 78's own `n_c`, so the fit is correctly
##                      specified in MESH and the test isolates the method
##                      from mesh misspecification, which is a separate arm
##   T0 5.96e-5 /uL     as the cheap arm; log10 = -1.225 per mL against
##                      entry 78's fitted delta_total0 of -1.203
##   per-series level sd 0.4197   entry 78's sigma_total0
##   observation sd     0.3973    entry 78's mean sd_iRBC over 13 trial groups
##
## SCHEDULE: the real 177-series design over 72-216 h, 1130 observations.
##
## STATED SIMPLIFICATION, inherited from the cheap arm and still true: every
## simulated subject shares one noiseless trajectory and differs only in
## level and noise. Real subjects differ in PHASE too. Identical phases make
## every oscillation coherent and so make the task EASIER for a period
## estimator, so any bias measured in the CURRENT methods is a lower bound.
## It does not flatter our model in the same way -- our model does not use
## the oscillation as a period estimator -- so the two arms are not equally
## affected and the comparison must say so.
##
## TASK ORDER: interleaved, so one truth does not finish all its replicates
## before the other starts (Lucas, 2026-12-06). Task t -> truth
## TRUTHS[((t-1) %% 2) + 1], replicate ((t-1) %/% 2) + 1. After any even
## number of completed tasks the two truths have equal replicate counts.
##
## NOISE: `set.seed(REP_SEEDS[rep])` before drawing, the SAME seed at both
## truths, so the level and observation draws are common random numbers
## across truths at a given replicate. The noiseless trajectories differ, so
## the pairing is partial, as it was in `simstudy2.R`.

suppressPackageStartupMessages({library(readr); library(dplyr)})

## ARMS (Lucas, 2026-12-07, option 3).
##   main  the head-to-head: 2 truths x NREP replicates, generator mesh
##         equal to the fit mesh of 768.
##   mesh  the misspecification arm, which the head-to-head assumes away.
##         ONE truth (41.4 h, ours) generated at Park et al.'s two
##         synchronized replicates -- `n_c` 450 and 1009 -- and still
##         FITTED at 768. That is a 1.71x overshoot and a 1.31x undershoot,
##         the two ends of the only external measurement of this quantity.
##         Without it, "we recover the truth" is conditional on knowing the
##         mesh, which on real data we do not: the `n_c` ladder moves
##         `cycle_length` 41.05 -> 41.58 h across 384 -> 1536.
ARM      <- Sys.getenv("RECOV_ARM", "main")
stopifnot(ARM %in% c("main", "mesh"))
TRUTHS   <- c(38.8, 41.4)
MESH_CL  <- 41.4
MESH_NC  <- c(450L, 1009L)
NREP     <- as.integer(Sys.getenv("RECOV_NREP", if (ARM == "main") "8" else "6"))
GEN_BETA <- 22
GEN_G    <- 16
GEN_NC   <- 768L
T0       <- 5.96e-5
START_A  <- 1.0510
START_B  <- 3.1890
START_W  <- 24
SD_LEV   <- 0.4197
SD_OBS   <- 0.3973

## 2000 replicate seeds drawn once, so every replicate count draws from the
## same vector and a larger run CONTAINS a smaller one as a prefix: the
## cheap arm's 200-replicate precision set has the 12 matched replicates as
## its first 12, with byte-identical data. Raising NREP later reuses them
## unchanged.
set.seed(20261206)
REP_SEEDS <- sample.int(.Machine$integer.max, 2000L)

## The derived grouping columns, built exactly as _scripts/wockner-fit.R
## builds them, so archer_stan_data() sees the same factor levels in the
## same row order and the simulated data list matches a real one field for
## field apart from `y`. The 72-216 h filter is a no-op on these data (the
## row count is unchanged at 1130) and is kept so the design is explicit.
RAW <- read_csv("_data/wockner-cleaned.csv", col_types = "cccdcdd") |>
    mutate(inoc = paste(interaction(trial, inoc_size, drop = TRUE)),
           obs_error = paste(interaction(trial, cohort, drop = TRUE)),
           one = "all") |>
    filter(time >= 72, time <= 216)
stopifnot(nrow(RAW) == 1130L, length(unique(RAW$id)) == 177L,
          length(unique(RAW$inoc)) == 14L, length(unique(RAW$obs_error)) == 27L,
          length(unique(RAW$trial)) == 13L)
OT  <- sort(unique(RAW$time))
IDS <- unique(RAW$id)

## task index -> cell. In BOTH arms the two levels of the varying factor
## alternate, so one level never finishes all its replicates before the
## other starts: odd tasks take level 1, even tasks level 2, and after any
## even number of completions the two are level. In `main` the factor is
## the truth; in `mesh` it is the generating mesh at a fixed truth.
task_cell <- function(t) {
    t <- as.integer(t)
    stopifnot(t >= 1L, t <= 2L * NREP)
    i <- ((t - 1L) %% 2L) + 1L
    rep <- ((t - 1L) %/% 2L) + 1L
    if (ARM == "main")
        list(arm = "main", truth_i = i, cl = TRUTHS[i], gen_nc = GEN_NC,
             rep = rep, task = t)
    else
        list(arm = "mesh", truth_i = 1L, cl = MESH_CL, gen_nc = MESH_NC[i],
             rep = rep, task = t)
}
## The token carries the generating mesh only when it is NOT the fit mesh,
## so every `main` name is unchanged from the first run and nothing on disk
## can be overwritten by the new arms.
cell_token <- function(cell)
    sprintf("cl%s%s-rep%02d", sub("[.]", "p", format(cell$cl, nsmall = 1)),
            if (identical(as.integer(cell$gen_nc), GEN_NC)) ""
            else sprintf("-g%d", cell$gen_nc),
            cell$rep)

## The noiseless circulating trajectory at a truth, parasites per mL at OT.
## Memoised: there are only two distinct trajectories, and the cheap arm
## asks for them hundreds of times.
.MU_CACHE <- new.env(parent = emptyenv())
gen_mu <- function(cl, gen_nc = GEN_NC) {
    key <- paste(format(cl, nsmall = 4), as.integer(gen_nc))
    if (!is.null(.MU_CACHE[[key]])) return(.MU_CACHE[[key]])
    v <- gen_mu_raw(cl, gen_nc)
    .MU_CACHE[[key]] <- v
    v
}
gen_mu_raw <- function(cl, gen_nc = GEN_NC) {
    f <- pak_f_for_G(GEN_G, GEN_BETA, cl / 24)
    if (!is.finite(f) || f > 0.85)
        stop("truth ", cl, " needs invasion fraction ", round(f, 3), " > 0.85")
    p <- pak_p_for_G(GEN_G, GEN_BETA, cl / 24)
    s <- pak_simulate(cl, NA, GEN_BETA, T0, START_A, START_B, START_W,
                      as.integer(gen_nc), 240, 1 / 60, p = p, out_times = OT)
    yh <- setNames(s$circulating * 1000, s$time)
    mu <- log10(yh[as.character(OT)])
    stopifnot(all(is.finite(mu)))
    list(mu = setNames(as.numeric(mu), as.character(OT)), f = f, p = p,
         peak = max(s$circulating[s$time >= 72 & s$time <= 216]) * 1000)
}

## One replicate's data: the real rows with `para` replaced by simulated
## values. Deterministic in (cl, rep) alone, independent of call order.
gen_data <- function(cl, rep, gen_nc = GEN_NC) {
    g <- gen_mu(cl, gen_nc)
    set.seed(REP_SEEDS[rep])
    lev <- setNames(rnorm(length(IDS), 0, SD_LEV), IDS)
    d <- RAW
    d$para <- 10^(g$mu[as.character(d$time)] + lev[d$id] +
                  rnorm(nrow(d), 0, SD_OBS))
    stopifnot(nrow(d) == 1130L, all(is.finite(d$para)), all(d$para > 0))
    list(d = d, gen = g)
}
