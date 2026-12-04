# Simulation design for the recovery test

The project's goal is an analysis that works better than the current methods
(`CLAUDE.md`, "GOAL"). The test that would show it: simulate from a generator
neither method assumes, fit both, and see which recovers the truth. Lucas
chose the generator on 2026-11-30: **Pak et al. (2024)'s structure with
sequestration added**. This file is the specification and the open decisions.
Nothing has been run.

## The generator

Pak, Kamiya and Greischar 2024 (Evolution 78:1287), equations 3-5, with
transmission investment c = 0 since only asexual dynamics are needed:

    dR/dt  = lambda (1 - R/K) - p M R - muR R
    dI_1/dt = p M R - (n/alpha) I_1 - muR I_1
    dI_i/dt = (n/alpha) I_{i-1} - (n/alpha) I_i - muR I_i      i = 2..n
    dM/dt  = beta (n/alpha) I_n - p M R - muM M

plus **sequestration, which Pak et al. do not have**: each development
compartment is split into circulating and sequestered, with the
stage-specific hazard from the Kriek (2003) / Archer (2018) sigmoid,
exactly as in `make_log_y_vals` and in Greischar and Childs's own
`RunRBC.m`. The observable is the CIRCULATING sum.

**What this buys over Greischar and Childs's `RunRBC.m`** (which is
structurally our own model; `claude/references.md`, "Candidate generators"):
an explicit merozoite stage with its own mortality and delay, growth that is
resource-limited rather than constant-PMR, and a development-time
distribution we choose rather than inherit. **What it cannot buy:** an
independent sequestration curve. Kriek/Archer is the only published one, so
that component is shared with both our model and theirs, and any claim we
make rests on it being right.

## Parameters

Taken from existing sources where they exist; two were searched for on
2026-11-30 and are flagged.

| symbol | meaning | value | source |
|---|---|---|---|
| `R*` = R(0) | RBC density | **4.74e6 per uL** (5.02e6 men, 4.46e6 women) | **Fulgoni et al. 2019** (Am J Clin Pathol; NHANES 1999-2012), supplementary workbook read 2026-11-30: N-weighted mean over the 12 five-year age bands from 20-25 to 76-79, **21,671 adults** -- all 4.742, men 5.016 (N = 10,708), women 4.457 (N = 10,963), in million cells/uL. The 2.5th-97.5th interval runs about 3.6-5.9 in men and 3.6-5.4 in women, and the mean declines with age (men 5.15 at 20-25 to 4.73 at 76-79). Agrees with **Wu et al. 2015** (PLoS ONE, doi 10.1371/journal.pone.0119669), 4,642 healthy Han Chinese adults, 4.28-5.81 x10^12/L men and 3.81-5.13 women |
| `muR` | RBC mortality | **1/115 per day** | **Franco 2012** (Transfus Med Hemother 39:302, doi 10.1159/000342232), read 2026-11-30: "In a normal individual with a mean RBC lifespan of 115 days, this value may vary between 70 and 140 days", and between individuals the mean varies by about +/-15%. **Not 120 d**; the Pantaleo 2008 citation I gave earlier could not be verified and should not be used |
| -- | implied baseline production `muR R*` | 41,667 per uL per day | derived; matches the textbook ~2e11 cells/day over 5 L (40,000) |
| `lambda` | maximum RBC replenishment | 5 x baseline = 208,333 per uL per day | **Hillman 1969** (J Clin Invest 48:443, doi 10.1172/JCI106001), read 2026-11-30: six normal volunteers and two patients phlebotomised to graded anaemia held 3-5 weeks, spanning marrow production "one to five times normal". The 4-8x I quoted earlier came from a search summary of a different study and is dropped. INERT here, see below |
| `K` | replenishment carrying capacity | 5.714e6 per uL | solved from homeostasis, `lambda (1 - R*/K) = muR R*`; the identity reproduces Pak's chabaudi numbers exactly (212,500 both sides) |
| `alpha` | intraerythrocytic development time | the simulation TRUTH | our converged fits give 39.97-41.82 h; Wockner's sine-wave 38.8 h |
| `n` | development-chain shape | >= 384 | this project's settled floor; Park et al. 2020's single-cell figure is 450-1009 |
| `beta` | burst size | 16 (plausible) and 34 (raised) | **Reilly et al. 2007**, Table 3, read 2026-11-30: merozoites per mature schizont, Dd2 mean 17.52 (median 17.76, mode 18, range 8-26), HB3 mean 14.83 (median 15.08, mode 16, range 8-22), 50-60 schizonts in each of five replicates per clone. 16 sits between the two clones. **Neither clone is 3D7**, the strain in these data. 34 is not biology, see "both burst sizes" below |
| `muM` | merozoite mortality | **199.6 per day** | **Boyle et al. 2010** (PNAS 107:14378, doi 10.1073/pnas.1009198107), read 2026-11-30, verbatim: "the half-life of merozoite invasive capacity after rupture is 5 min at 37 C, and 15 min at room temperature". **Pak et al. 2024 say 8 min and cite this paper; the paper says 5.** Kumar et al. 2017 is about a long-lived merozoite phenotype and quotes ~20 min for P. knowlesi, so it does not support 8 min either. 5 min gives muM = ln(2)/(5/1440) = 199.6 per day |
| `p` | invasion rate | CALIBRATED, not looked up | **searched, no falciparum estimate found**. Pak's chabaudi value, 4.0e-6 from Greischar et al. 2014, gives PMR 2.18 at human RBC density -- far below these data. `p` and `beta` are confounded in the realised PMR, so `p` is solved from the target PMR instead |
| `c` | transmission investment | 0 | asexual dynamics only |

Realised per-cycle multiplication, at abundant RBC:

    PMR = beta * [p R / (p R + muM)] * exp(-muR * alpha)

so `p = muM/R* * f/(1-f)` for an invasion fraction `f = PMR / (beta e^{-muR alpha})`.
PMR 5 needs `p` = 1.16e-5, PMR 10 needs 4.32e-5 (per uL per merozoite per day).

## Two consequences that the arithmetic forces

**1. Resource limitation cannot bite at IBSM densities, so it is not where
the independence comes from.** The highest parasitaemia in the data is 1.1e5
per mL = 110 per uL, which is 2.2e-5 of the RBC pool; cumulative RBC
consumption over the whole observed infection at PMR 10 is ~122 per uL,
2.4e-5 of the pool, against replenishment of 41,667 per uL per day. The
depletion term is numerically inert. Keep it in for honesty -- it is part of
the structure, and it matters if we ever simulate to higher densities -- but
the generator's independence from our model rests on the MEROZOITE STAGE and
the DEVELOPMENT-TIME DISTRIBUTION, not on resource limitation.

**2. A burst size of 16 caps the true PMR at about 15.8, below what the
standard methods report from these data.** With `beta` = 16 and the 8 min
merozoite half-life, PMR 16 needs an invasion fraction of 1.01 and PMR 30
needs 1.90: both impossible. Meanwhile Wockner's log-linear PMR48 has a
median of about 30 across subjects and Greischar and Childs's PMRobs about
52. So **the generator cannot produce a truth as large as the published
estimates** -- which is Greischar and Childs's entire thesis, now forced on
us by the parameterisation. The recovery test therefore has to be run at a
true PMR well below the published numbers, and the question becomes how far
each method overshoots.

## Open decisions, for Lucas

SETTLED by Lucas, 2026-11-30:
1. **True PMR values: Greischar and Childs's own.** From their code: R = 6 in
   the main figures, `PMRvec = [2 4 8 16 32]` in the Figure S3 sweep (and
   [0.1 0.25 0.5 0.75 0.9] for declining infections, Figure S4, not relevant
   to IBSM growth). Their own runs use `cycle_len` 48, `ICshape` 100 and no
   mortality. **COLLISION:** consequence 2 above caps the true PMR below 15.8
   at burst size 16, so 16 and 32 are UNREACHABLE in this generator. Either
   run {2, 4, 6, 8}, or raise the burst size past what in vitro supports and
   say so. Not resolved.
2. **True cycle lengths: 40 and 48 h.**
3. **The initial age distribution is deferred** and is now a TODO item; the
   recovery test waits on it.

4. **BOTH burst sizes** (Lucas, 2026-11-30, "do 3"). Two sets:
   - **plausible**, `beta` = 16, true PMR in {2, 4, 6, 8}. This is the
     headline: every value is reachable with a burst size Reilly et al.
     measured, and 16 and 32 are NOT, which is the point.
   - **raised**, `beta` = 34, true PMR in {2, 4, 8, 16, 32}, matching
     Greischar and Childs's Figure S3 sweep exactly so our numbers can be
     put beside theirs. 34 exceeds anything Reilly measured (their maximum
     single schizont was 26) and must be labelled as such wherever it
     appears.
   Both at cycle lengths 40 and 48 h. `p` solved for each combination:

   | `beta` | cycle | max attainable PMR | p for PMR 2 / 4 / 6 / 8 / 16 / 32 |
   |---|---|---|---|
   | 16 | 40 h | 15.8 | 3.62e-6 / 8.47e-6 / 1.53e-5 / 2.57e-5 / -- / -- |
   NOTE: these p values were computed with muM = 124.8 (an 8 min half-life)
   and muR = 1/120. With the corrected muM = 199.6 and muR = 1/115 they must
   be recomputed; the attainable PMR ceiling, which depends only on beta and
   muR, barely moves.
   | 16 | 48 h | 15.7 | 3.63e-6 / 8.51e-6 / 1.54e-5 / 2.58e-5 / -- / -- |
   | 34 | 40 h | 33.5 | 1.58e-6 / 3.38e-6 / 5.44e-6 / 7.82e-6 / 2.28e-5 / 5.22e-4 |
   | 34 | 48 h | 33.4 | 1.59e-6 / 3.39e-6 / 5.46e-6 / 7.85e-6 / 2.29e-5 / 5.55e-4 |

   (per uL per merozoite per day; "--" means unreachable because it needs an
   invasion fraction above 1.)

## Two anchors Reilly et al. 2007 supplies that we did not have

Read 2026-11-30 for the burst size; it also measured, in vitro, for Dd2 and
HB3 (NOT 3D7):

- **Erythrocytic cycle duration** (their Table 2): Dd2 mean 44.1 h (SEM
  1.06), median 43 h, range 39-48 h; HB3 mean 49.7 h (SEM 1.20), median
  51 h, range 42-54 h. **Every in vivo estimate we have is SHORTER than
  both**: our converged fits 39.97-41.82 h, Wockner's sine-wave 38.8 h.
- **Fold change per erythrocytic cycle** (their Table 1, from blood smear
  parasitaemias): Dd2 6.48, 6.84, 3.04, 20.81 over four cycles; HB3 8.73,
  3.03, 3.08, 9.33. So **in vitro per-cycle multiplication is mostly 3-9**,
  against the IBSM estimates of 30 (Wockner log-linear PMR48, median over
  subjects) and 52 (Greischar and Childs's PMRobs). That is independent
  support for their argument, from a culture system with no sequestration
  and no host.

Neither is a 3D7 measurement and in vitro is not in vivo, so neither settles
anything; both belong in the comparison.


## AMENDED 2026-12-03: the burst sizes, after Garg et al. (2015)

`pdfs/Garg-2015.pdf` counted the same 100 **3D7** schizonts two ways: 2-D
light microscopy gives 15 merozoites, 3-D volumetric confocal gives **22**
(`claude/references.md`). Reilly et al., the source of the `beta` = 16 used
above, counted in 2-D. So the grid's burst sizes change:

| `beta` | status | max attainable PMR at 40 h | note |
|---|---|---|---|
| 16 | kept for continuity | 15.8 | Reilly's 2-D figure; now believed to be an undercount |
| **22** | **the new default** | **21.7** | Garg's 3-D count for the right strain |
| 34 | upper | 33.5 | was labelled "not biology"; it is now inside the genus-wide 8-36 range and only 1.5x Garg's 3-D mean, so that label is withdrawn |

**Consequence 2 above is softened, not removed.** At `beta` = 22 the true
PMR can reach 21.7, so Greischar & Childs's 16 becomes reachable and only
their 32 needs the raised burst size. The generator still cannot produce a
truth as large as the published estimates from these data (Wockner's PMR48
median ~30, Greischar & Childs's PMRobs ~52), which remains the point.

## Verified 2026-12-03, and two things the arithmetic forces on the grid

`_scripts/simgen-pak.R`, output `_data/simgen-pak-verify-2026-12-03.txt`.
Seven checks, all `stopifnot`-gated: the sequestration hazard reproduces
`plasmofit:::make_q_vals` to **0.00e+00**; calibrating `p` hits the target
per-cycle multiplication to **6.6e-06**; the integrator agrees with itself at
a quarter step to **8e-10**.

**`p` has to be calibrated, not computed.** At the naive
`PMR = beta * [pR/(pR+muM)] * exp(-muR*alpha)` the generator realises 6.297
against a target of 6 at a 48 h cycle -- 5% out, from the Erlang chain's
generation-time dispersion and the inoculum transient. The truth is now the
realised multiplication over 72-216 h and `p` is solved for it.

**DENSITIES ARE PER MICROLITRE here and per MILLILITRE in the data.** Entry
75's `delta_total0` of -1.225 log10 per mL is `total0` = 5.96e-5 per uL. A
first run of the verification used 0.06 per uL, a thousandfold overdose,
which is what produced a 1798 per uL peak against the data's 110.

### 1. beta = 34 with PMR 32 must be dropped

It is nominally reachable but produces a peak of **5.5e6 per uL and depletes
99.8% of the red cells by 216 h**. That is a lethal hyperparasitaemia, not an
IBSM infection, and the calibration root-find hits the broken region
(`uniroot` warns). Exclude the cell; Greischar & Childs's PMR 32 has no
counterpart in this design.

### 2. THE GRID'S PMR VALUES DO NOT PRODUCE IBSM-LIKE INFECTIONS

Peak circulating parasitaemia over 72-216 h from `total0` = 5.96e-5 per uL,
against the data's maximum of **110 per uL**:

| cycle | PMR 2 | PMR 8 | PMR 16 |
|---|---|---|---|
| 40 h | 0.00 | 1.79 | **57.6** |
| 48 h | 0.00 | 0.17 | 2.57 |

Only 40 h with PMR 16 lands anywhere near the data; everything else is one to
three orders of magnitude below, and at 0.17 per uL the infection would be
under the detection limit. The cause is simple: 216 h holds 5.4 cycles at
40 h but 4.5 at 48 h, so the same PMR gives 17x less growth.

### CORRECTION, 2026-12-04: the above compares against the wrong thing

The table above sets the simulated peaks against **110 per uL, the data's
MAXIMUM**. The right comparison is the data's RANGE: `para` runs from
**1.0 to 109,759 per mL** with a median of **531.5**, and 93 of the 1130
observations are at or below 10 per mL.

**A table of converted peaks stood here and has been DELETED (audit,
2026-12-04, item 5).** It gave 189,450 per mL for PMR 16 at 40 h where the
table above it gives 57.6 per uL, so it was not that table times 1000, it
matched no saved output, and it carried a PMR 4 column the design has no
cell for. Nothing was ever derived from it.

**The conclusion it was written to support is independently right**, from
`_scripts/simstudy-grid-scan.R`, output
`_data/simstudy-grid-scan-2026-12-04.txt`, which calibrates each cell and
reports its peak against the data's range directly. Reading PMR 16 at
`beta` 22 there: **57,599 per mL at a 40 h cycle and 2,567 at 48 h**, both
inside the data's 1.0 to 109,759 per mL. Every cell at PMR 4 to 12 is
inside the range at both cycle lengths, from 10.9 per mL upward. What the
scan actually rules out is the opposite end: PMR 16 is **unreachable at
`beta` 16** (it needs an invasion fraction of 1.015), and PMR 20 at
`beta` 22 overshoots to 2653x the data's maximum.

The claim that the grid "does not produce IBSM-like
infections" was overstated: it is the high-PMR cells that fall outside,
through unreachability or overshoot, not the low ones through being too
faint.

**And the level was the wrong worry anyway.** The observation error is
multiplicative -- `sd_iRBC` is on the log10 scale -- so a given relative
scatter is the same at 1 per mL as at 100,000. Changing the level does NOT
change the signal-to-noise an estimator sees. Only two things actually
differ with the window:

1. **the detection limit**, which bites only at PMR 2; and
2. **how far the cohort has desynchronised by the time of observation**,
   which damps the oscillation the period estimators depend on, and which
   this project's own results say is the main driver of their bias.

The second is not a nuisance to be equalised away. It is the mechanism under
test.

**This is not a flaw in the generator, it is a statement about the grid.**
Greischar & Childs's PMR values are right for comparability with their
figures, but at IBSM inoculum sizes they describe infections no IBSM trial
would have observed in this window. Scoring estimators on signal they would
never see is not a fair test of them.

**The fix, and it is a design decision.** A real trial samples once
parasitaemia is detectable, so the window is a consequence of the growth
rate, not a constant. Positioning the same 144 h span per cell so that peak
parasitaemia matches the data's ~110 per uL keeps the signal-to-noise
comparable across cells, which is what makes the comparison about the
estimators rather than about detectability. The truth then moves with the
window, which the operational definition already allows. The alternative --
fix 72-216 h and let low-PMR cells be uninformative -- is defensible only if
the write-up says the low-PMR results are detectability, not bias.

## The grid, chosen from a scan rather than by analogy (2026-12-04)

`_scripts/simstudy-grid-scan.R`, output `_data/simstudy-grid-scan-2026-12-04.txt`.
For every (burst size, cycle length, target PMR): the invasion fraction
`f = PMR / (beta exp(-muR alpha))` the target needs, the calibrated `p`, and
the peak circulating parasitaemia over 72-216 h in parasites per mL, read
against the data's own range of 1.0 to 109,759 (median 531.5).

### A numerical failure the scan exposed, now guarded

**Targets needing an invasion fraction above about 0.85 are unreliable.**
At `beta` 22, cycle 40 h, PMR 20 (`f` = 0.922) the calibration returned
`p` = 1.4e-3 and a peak of **291 million per mL, 2653x the data's maximum**,
while the SAME target PMR at `beta` 34 (`f` = 0.597) gives 176,956. The same
happened at `beta` 34, cycle 48 h, PMR 32 (`f` = 0.958): 3.2 billion per mL.
`uniroot` warned five times about non-finite values. The root-find reports
success, so nothing downstream would have caught it.

`pak_calibrate_p` now refuses `f` > 0.85 outright and, after solving,
re-simulates and rejects the answer unless the realised PMR is within 1e-3
of the target and the whole trajectory is finite. Verifying the solution
rather than trusting the solver is the general lesson.

### A 48 h cycle cannot reproduce these data at any defensible burst size

Peak parasitaemia at a 48 h cycle, against the data's 109,759 per mL:

| PMR | 12 | 16 | 20 | 24 | 29 |
|---|---|---|---|---|---|
| peak per mL | 820 | 2,568 | 6,238 | 12,909 | 27,508 |

Even PMR 29 -- which needs `f` = 0.868 at `beta` 34, above the reliability
cut and far above anything in vitro supports -- reaches only a quarter of
what the data reach. Matching them at 48 h would take a PMR near 40, so a
burst size above 40. **216 h holds 5.4 cycles at 40 h but only 4.5 at 48 h,
and that difference is worth more than any plausible burst size.** This is
the `cl_max` bound of `claude/findings.md` arriving from the other
direction, and independently of it.

### The grid

Everything with `f` <= 0.85, PMR 2 dropped (Lucas, 2026-12-04: at the assay
floor), PMR 6 dropped as redundant between 4 and 8, window fixed at
72-216 h, no second window.

| `beta` | status | PMR values | largest `f` |
|---|---|---|---|
| 16 | Reilly's 2-D count, now believed an undercount; kept for continuity | 4, 8, 12 | 0.763 |
| **22** | **Garg's 3-D count for 3D7: the default** | 4, 8, 12, **16** | 0.740 |
| 34 | upper, inside the genus-wide 8-36 | 4, 8, 12, 16, 20, 24 | 0.718 |

Both cycle lengths, so 26 cells.

**The headline cell is PMR 16 at a 40 h cycle**, reachable at `beta` 22 and
34 and nowhere near reachable at 16. Its peak of 57,599 per mL is half the
data's maximum, the closest any defensible cell comes. The real data imply a
PMR near 17 (entry 75's R = 17.51; the model-free slope 16.8 at 41.2 h), so
this is the cell that asks the question that matters: **when the truth is
what these data imply, what do the published methods return?** Before Garg
raised the burst size it could not have been asked at all.

## CORRECTION 2026-12-04: the gap was my measurement, not the generator

Lucas asked whether the gap between the naive PMR formula and the simulated
value is the inoculum's non-equilibrium stage structure.
`_scripts/pmr-formula-gap.R`, output `_data/pmr-formula-gap-2026-12-04.txt`.
**It is mostly neither the formula nor the transient. It is the way I was
measuring the realised PMR.**

**The two closed-form corrections are small.** Generation-time dispersion
moves the per-cycle growth from `R0` to `exp(n (R0^(1/n) - 1))`, the
Euler-Lotka root: **+0.42%** at R0 6 and **+1.01%** at R0 16, with n 384.
Merozoites not being at quasi-steady state moves it **-0.2 to -0.4%**, the
other way. Neither approaches the 5% seen.

**The measurement is phase-sensitive by +/-8%.** Sliding a window of exactly
THREE CYCLES outward from 72 h, with `p` calibrated so the 72 h window gives
exactly 6:

| window start (h) | 72 | 92 | 112 | 132 | 152 | ... | 312 |
|---|---|---|---|---|---|---|---|
| realised PMR, 40 h cycle | 5.588 | 6.599 | 5.619 | 6.573 | 5.647 | ... | 5.740 |

It alternates with the cycle and converges only slowly toward about 6.1. A
log-linear fit over a whole number of cycles does NOT average the
oscillation out: for `y = A e^{rt} g(t)` with `g` periodic, the OLS slope
picks up `cov(t, log g)` over the window, which is phase-dependent even when
the window spans exactly n periods.

**Once the age distribution has relaxed, the generator moves toward theory
but does not land on it.** CORRECTED 2026-12-04 (audit item 11): the
procedure is NOT "taking the state the model reached at 400 h and
restarting", as this paragraph used to say -- `pmr-formula-gap.R` does no
restart and no rescaling. It runs the SAME inoculum start out to 440 h and
measures growth over the last three cycles, by which time the age
distribution has relaxed on its own. The numbers are unchanged and were
re-derived 2026-12-04; the description was wrong, not the arithmetic.

Cells: realised per-cycle multiplication, dimensionless, over the window
named in the column. `min RBC/Rstar` is the smallest red-cell count over
the late window as a fraction of its starting value, which has to stay near
1 or depletion rather than the transient is what moved the number -- the
risk the longer run introduces and that the old description hid.

| cycle | from the inoculum, 72-216 h | late in a 440 h run | Euler-Lotka | min RBC/Rstar |
|---|---|---|---|---|
| 40 h | 6.0001 (by construction) | 6.0910 | 6.0252 | 0.99507 |
| 48 h | 6.0001 (by construction) | 6.0175 | 6.0252 | 0.99991 |

Depletion is at most 0.5%, so the late window is usable. But the agreement
is one-sided: at 48 h the relaxed value sits **0.13% below** Euler-Lotka,
at 40 h **1.09% above** it. The residual is the same phase sensitivity that
section measures at +/-8%, which is larger than either gap, so these two
numbers cannot distinguish "agrees with theory" from "does not". **The
inoculum transient is real and small**, and it decays over many more cycles
than the observed window holds -- which is itself worth knowing, since it
means the observation window never sees a stable age distribution.

### What has to change

**The truth was badly defined.** "Realised per-cycle multiplication over
72-216 h" carries +/-8% of phase artefact, so cells labelled PMR 16 could
differ from each other by more than the bias we are trying to measure.
Replace it with:

- **truth = `exp(n (R0^(1/n) - 1))` where `R0 = beta * f * exp(-muR*alpha)`**,
  closed form, exact, phase-free, and computed rather than searched; and
- **`p` computed from the target, not calibrated.** The root-find was
  chasing a noisy objective, which is also what let it land in the broken
  region above `f` 0.85 (see the grid scan). Dropping it removes ~8
  simulations per cell.
- **verify once**, not per cell, with a phase-AVERAGED measurement: average
  the log-linear slope over window starts spanning one full cycle.

This supersedes "THE NAIVE FORMULA IS NOT THE TRUTH, which is why p is
calibrated" above. The naive formula IS nearly the truth; it needs only the
Euler-Lotka correction, which is 0.4-1.0% and known in closed form.


## The estimators, and what they cost (2026-12-04)

`_scripts/simstudy-methods.R`, verified in
`_data/sine-fast-verify-2026-12-04.txt`.

The sine-wave fit was 86 s per dataset at the real 177-series design: one
least-squares fit per grid point with 3 columns per subject plus the shared
slope, 532 columns in all, over a 601-point period grid. Rewritten with
**Frisch-Waugh-Lovell** -- the per-subject blocks are block diagonal, so
residualising `log y` and time against each subject's own 3 columns reduces
the profile to a univariate regression, with the 3x3 solves vectorised
through `rowsum()`.

| | slow | fast | speedup |
|---|---|---|---|
| seconds per dataset | 56.6-57.1 | 0.61-0.70 | **82-93x** |

Exact, not approximate: worst disagreement over the whole 601-point RSS
profile is **2.2e-15 relative**, and 3.0e-09 h on the returned period,
across six cells. It got there via a silent indexing bug worth 3 h of
period (`claude/gotchas.md`).

That buys replicates, which is the point: 100 per cell is about 40 minutes
for the whole grid, where the slow fit allowed perhaps 20 overnight.

### A simplification that must be stated with the results

Every simulated subject shares ONE noiseless trajectory and differs only in
level (lognormal, sd 0.419, entry 75's `sigma_total0`) and in observation
noise (lognormal, sd 0.424 on log10, entry 75's mean `sd_iRBC`). Real
subjects differ in PHASE as well -- entry 63's per-unit phases span 7.75 to
38.92 h of a ~40.8 h cycle -- and no mechanism for that is settled, which is
the deferred initial-age-distribution question.

Leaving phase identical makes the task EASIER for a period estimator,
because every subject's oscillation is coherent. **Any bias the study finds
is therefore a lower bound on the bias at the real data's phase spread**,
and that is how it has to be reported.
