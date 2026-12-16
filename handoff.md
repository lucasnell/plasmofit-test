# Handoff — 2026-12-16

## State of play right now — read this first

**The node was restarted at 10:00 on 2026-12-16 for an OS upgrade.
`TODO.md`'s first section, "READ FIRST AFTER THE 2026-12-16 OS UPGRADE",
is the checklist; the one item that matters is VERIFYING THE COMPILED
BINARIES before resubmitting anything, because every Stan program here is
compiled C++ and an OS upgrade can change the toolchain under it.**

**The model is ENTRY 85** (`pb_start13_sd13_nc768`): `start_dist` 5, the
starting age distribution's LOCATION hierarchical over TRIAL (13 groups),
`start_alpha` free below 1, everything else entry 78's. `cycle_length`
**41.954 h [41.562, 42.280]**, against Wockner et al.'s 38.8 h
[38.3, 39.2]. The cohort-level k-fold chose it over entry 84 under a rule
fixed before the array ran.

### What has happened since 2026-12-13

1. **The `sd_start_m` sensitivity passed** (SLURM 35887, entry 106).
   Doubling the prior sd on the start location moves the overall mean start
   by 0.071 h and `cycle_length` by 0.003 h. Entry 85's start location is
   the data's, not the prior's.
2. **The recovery arm now fits entry 85 and converges.** The entry-78
   arm's failure was a boundary MODE no init escapes; `start_dist` 5 drops
   that bound. The reseeded pilot passes at max R-hat 1.0345 with zero
   divergences. **SLURM 36113 got 7 of 16 tasks done before the restart**;
   59 chain files are on disk and the driver skips chains already written,
   so resubmitting resumes rather than restarts.
3. **The residual work says the model has real lack of fit, but not where
   I first thought.** Entry 85's oscillation AMPLITUDE is wrong by about
   ±14% between trials (Cochran Q = 41.53 on 12 df, p = 4.0e−5, I² = 71%),
   which one shared start spread cannot produce. But it is NOT the
   mean–sd coupling: MMV048_PIB (+0.375, t = 4.34) and MMV048_PartB
   (−0.270, t = −2.86) sit at forced spreads of 5.169 and 5.161 h and point
   opposite ways.
4. **The (mean, spread) rung is built and validated but not yet fitted.**
   `start_dist` 6, 224 free parameters, compiled standalone and never
   installed. `sigma_start_s` is the estimand and 0 reproduces entry 85 —
   verified by a band round-trip exact to 1.8e−15.

### What to do next, in order

1. **Verify the binaries** (`_scripts/preflight-msrung.R` exercises both
   the installed package model and the standalone one and checks `log_prob`
   against finite differences, so a miscompile shows as a number).
2. **Resubmit SLURM 36113's remaining tasks.** It is the result that
   decides whether entry 85 beats the published method at all. **Watch the
   bias**: the pilot gave +0.4745 h at the 41.4 h truth against entry 78's
   +0.143 h over 7 replicates. The generator's true `sigma_start_m` is
   ZERO, so entry 85 is richer than this truth and entry 78 is not — any
   comparison must say so.
3. **Then the three-way k-fold**: entries 78, 85 and the rung, 4 folds × 4
   chains, ~20 h. Entries 107–114 are the 78 and 85 folds;
   `_scripts/msrung-fit.R` with `MSRUNG_FOLD=1..4` is the rung's.
   **The decision rules are already written down** (`claude/findings.md`,
   "The decision rules, pre-registered 2026-12-15") and must be applied
   unmodified: keep 78 unless 85 beats it by more than 2 se; keep 85 unless
   the rung beats it by more than 2 se, both on the 894 observations of
   the 22 discriminating cohorts.

### The limitation that travels with all of it

Every chain of entries 83/84/85 and of the recovery arm starts from a
validated interior point. A passing R-hat shows that mode is stable and the
known traps are avoidable; it cannot show no other mode exists.

---

## Earlier state, 2026-12-13 — the k-fold had just settled entry 85

**The headline, and why it mattered to run.** The statistic is the summed
PAIRED held-out log predictive density over the 894 observations of the 22
cohorts in multi-cohort trials, entry 84 minus entry 85, each observation
scored by the fold fitted without its whole cohort:

    84 - 85 = -30.81 (se 14.78), 2.1 se      cohort-level k-fold
    84 - 85 = +18.24 (se  8.02), 2.3 se      PSIS-LOO on the full fits

**The sign reverses.** With 14 to 61 observations per start group, dropping
one leaves 13 to 60 behind to pin that group's start, so leave-one-
observation-out pays almost nothing for the 14 extra parameters. Asked to
predict a cohort it has never seen, the cohort-level start does not
generalise.

**The sensitivity is stark, and is recorded rather than acted on.**
Mefloquine's three cohorts contribute -53.50 of the -30.81; without that
trial the sign flips to +22.69 (se 10.18). The statistic was fixed in
advance precisely so a trial cannot be dropped afterwards for what it does
to the answer. Two things stop it being a one-outlier result: the
contribution is spread over all three Mefloquine cohorts (-27.16, -16.90,
-9.44), each held out in a different fold; and the mechanism is the one
under test, since Mefloquine's cohorts sit at 1.03-1.76 h, the earliest and
tightest in the data, exactly where trial-level pooling is worth most.
OZ439 runs the other way for the same reason -- its cohorts span 3.68 h, so
pooling mis-predicts and entry 84 gains +16.41. **Each rung wins where its
own assumption holds.**

`kfa` (entries 96-105) was NOT run: the rule runs it only if `kfc` lands
inside 2 se, and it is at 2.1.

**What to do next.**

1. **Score Wockner et al.'s method on the real data.** Now the headline
   comparison, and the last thing between here and a write-up. Entry 85
   gives 41.954 h [41.562, 42.280] against their 38.8 h [38.3, 39.2],
   non-overlapping. Their method is already implemented
   (`_scripts/wockner-sinewave.R`, reproduces their Table 5) and scored on
   simulated data; what is missing is a common predictive score on the real
   1130 observations, and a gate-passing version of the simulation
   head-to-head (1 of 16 expensive fits passes).
2. **The `sd_start_m` sensitivity, now on entry 85.**
   `mu_start_m ~ normal(logit(0.25), 1)` is in every `start_dist` 5 fit. It
   does not touch the 83 -> 85 -> 84 contrasts, which share it, but it does
   touch the absolute location entry 85 reports.
3. **A model neither rung implements**, if it is judged worth reopening the
   question: a within-trial cohort spread that VARIES BY TRIAL, tight for
   Mefloquine and loose for OZ439. New model, new pre-registered test.

---

## Earlier state, 2026-12-11 — the reseeds had just landed

**The result, and it is a real one.** The per-group start LOCATION is the
largest single gain in prediction this project has found. All numbers all 8
chains, `elpd_loo` over 1130 observations with the se of the PAIRED
difference, `cycle_length` the pooled scalar's posterior mean:

| entry | `grp_start` | dof | elpd vs 78 | `cycle_length` (h) |
|---|---|---|---|---|
| 78 | — (`start_dist` 1) | 196 | — | 41.358 |
| 83 | one group | 196 | +5.41 (se 2.88), 1.9 se | 40.652 |
| 85 | trial (13) | 210 | +85.32 (se 13.26) | 41.954 |
| 84 | trial x cohort (27) | 224 | **+103.57 (se 14.95)** | 42.025 |

84 over 85 is +18.24 elpd (se 8.02), 2.3 se — so the cohort split clears
2 se but buys an order of magnitude less than the first hierarchy rung.

**Three things follow, and the third is uncomfortable.**

1. *Freeing `start_alpha` below 1 buys nothing on its own* (+5.41 at 1.9
   se). In the pooled rung 99.8% of draws sit below 1; give the model a
   per-group location and only 3.9% (84) and 5.5% (85) do. The sub-1 shape
   was standing in for the missing location. Keep the freed bound as the
   right modelling choice — it was my bound, not the biology's — but it is
   not where the fit came from.
2. *The shift is mostly between trials, with a real cohort remainder.* The
   noise-corrected decomposition of entry 84's 27 group means, now on a
   converged fit (`_scripts/decomp-85-vs-84.R`), puts 86.5% between trials
   and 13.5% between cohorts within a trial — the 2026-12-09 diagnostic
   said 86.8 / 13.2 and was right. That 13.5% is what 84's 18.24 elpd over
   85 is buying, and it is not noise: OZ439's three cohorts span 3.68 h.
3. *`cycle_length` moves AWAY from Wockner et al.* The rung that moves
   toward their 38.8 h (83, at 40.652) is the one that buys nothing; both
   rungs that buy a lot move away, to 41.954 and 42.025, with intervals
   that do not overlap 38.3–39.2. The better the model predicts, the wider
   the disagreement with the published estimate. **State that plainly; do
   not go looking for the rung that closes the gap.**

**What to do first in a new session.**

1. **Decide 84 against 85 first** (Lucas, 2026-12-11: "We need to settle
   84 vs 85 before doing this"). The +18.24 elpd is NOT enough, because
   leave-one-OBSERVATION-out structurally favours the finer grouping: 84's
   27 start groups hold 14 to 61 observations each, so dropping one leaves
   13 to 60 behind to pin that group's start, and `p_loo` rises by only
   14.6 for 14 extra parameters. The test that discriminates is k-fold
   leaving out whole COHORTS or whole TRIALS and refitting — 85 then
   predicts a held-out cohort from its trial-mates, 84 from the hyperprior.
   13 leave-one-trial-out refits is ~165 CPU-hours for the pair; 5-fold by
   cohort is the cheap version. **Recovery cannot do this job as the
   generator stands**: `recovery-gen.R` gives every subject the same
   noiseless trajectory, so there is no per-cohort start structure in the
   truth. The `phase` arm, drawn at the cohort level instead of per series,
   is the change that would make it bite.
2. **Then the real-data comparison against Wockner et al.** CORRECTED
   2026-12-11 (Lucas): a previous version of this list said their method
   had "never been scored", repeating stale wording in `CLAUDE.md`'s GOAL.
   `_scripts/wockner-sinewave.R` implements it and reproduces their Table 5;
   `recovery-cheap-matched.R` and `recovery-wockner-arm/-grid.R` score its
   bias on simulated data; and `_data/read-recovery-expensive-2026-12-08.txt`
   section 4 has the head-to-head on the same datasets (at a 41.4 h truth
   ours +0.171 h, the sine-wave −1.618 h). **What is missing is a common
   predictive score on the REAL 1130 observations** — there the two
   families are compared only by point estimate — and the recovery
   head-to-head is not reportable while 15 of 16 expensive fits fail the
   gate and the sine-wave column carries no convergence question at all.
3. The `sd_start_m` sensitivity is live for 84 and 85, not just 83
   (Lucas, 2026-12-11): `mu_start_m ~ normal(logit(0.25), 1)` is in every
   `start_dist` 5 fit. It does not touch the 83 → 85 → 84 contrasts, which
   share it, but it does touch 78 → 83 and every absolute location. The
   hierarchy itself is not prior-driven: `sigma_start_m`'s posterior lower
   bounds, 0.488 (85) and 0.629 (84), are above its half-normal(0, 0.5)
   prior median of 0.337.

**The limitation that travels with these three fits.** Every chain started
inside the good mode, so a passing R-hat shows that mode is stable and the
divergence trap at `start_a` ~ 78 is avoidable. It cannot show no other
mode exists. The jitter is wide on purpose and
`_scripts/make-init-83-85.R` reports the spread of the starting mean across
the 8 inits (2.97–4.34 h for 83, 5.96–8.17 h for 84 and 85), but that does
not remove the limitation.

**One loose end.** Entry 83's RES file does not write: with a one-level
`grp_start` the model declares `sigma_start_m` zero-sized, so
`start_pars_for()` naming it fails at `unconstrain_pars()` after the fit,
the data list and the LOO have all written. 85 and 84 wrote theirs. No
reader needs it.

**Two files at the repo root I did not create** and have left alone:
`entry78-estimates.csv` and `entry78-pred.json`, both 2026-12-09 07:59,
alongside the untracked `_scripts/recovery-shapes-sd.R` and its two CSVs.

---

## Earlier state, 2026-12-10 — the reseeds were not yet run

### What that session's state of play said

**The live work is the per-cohort START LOCATION, `start_dist` 5. Nothing
is running.** SLURM 35763 lost all three of its tasks to a bug in my own
init code; it is fixed and the resubmit command is at the top of
`TODO.md`. Read `PROJECT_INDEX.md` for the ladder, then
`claude/findings.md` sections "`start_dist` 5: the per-cohort start
location, built" and "Entries 83 and 84 fitted: both FAIL the gate".

**What to do first in a new session.** Resubmit 35763. Keep `--array=1-3%2`
— the half-node rule came back into force on 2026-12-10 and two 64-CPU
tasks is exactly the budget.

**What `start_dist` 5 changed, in one line each.** The Beta start's
location is hierarchical over a new `grp_start` grouping, defaulting to the
`grp_init` column so no earlier fit moves; `start_alpha`'s lower bound of 1
is dropped, because only a < 1 AND b < 1 gives the U-shape biology rules
out; `windowed_beta_starts()` integrates its first compartment after
substituting x = u^(1/a), without which a < 1 was silently biased;
`archer_fit()` back-fills `grp_start` and `grp_t0`, which retires the
manual `grp_t0` patch CLAUDE.md used to record.

**The result so far, and why it is not a result.** Entries 83 and 84 both
failed the gate at R-hat 9.552 and 20.956. The good-mode read — chains
within 20 `lp__` units of the best, 7 of 8 and 6 of 8 — is interesting:
the freed bound is used, entry 84 beats entry 78 by +105.8 elpd, and the 27
cohort start means span 1.04 to 11.11 h. But 86.8% of that spread is
between TRIALS, not between cohorts within a trial, which is what entry 85
(13 groups, and no more expensive than entry 78) tests. **No number from
either fit is reportable, and the two rungs move `cycle_length` in opposite
directions.**

**The limitation that travels with the reseeds.** Every chain starts inside
the good mode, so a passing R-hat shows that mode is stable and that the
divergence trap at `start_a` ~ 78 is avoidable. It cannot show no other
mode exists. The jitter is wide on purpose and
`_scripts/make-init-83-85.R` reports the spread of the starting mean across
the 8 inits, but that does not remove the limitation.

**Two files at the repo root I did not create** and have left alone:
`entry78-estimates.csv` and `entry78-pred.json`, both 2026-12-09 07:59,
alongside the older `_scripts/recovery-shapes-sd.R` and its two CSVs.

## Earlier state, 2026-12-07 — the recovery test, now complete

*Dead ends.* Entry 77 (per-cohort phase) cancelled -- treedepth saturation,
8-16 days against a 7-day walltime. Entry 81 (`n_c` 1536) fails at the
start family's uniform boundary. Entry 79 not reseeded (Lucas).


**2026-12-04 (later): housekeeping cleared and THREE FITS RUNNING as SLURM
35616** (Lucas: "6, then 3-5"). `TODO.md` has each one's design, cost and
reading rule.

*The temporary driver is gone.* `_scripts/wockner-fit-t0.R` and
`wockner-fit-pinned-t0.sh` are folded back into `wockner-fit.R` and deleted.
The fold was verified two ways: the remaining diff against the temporary
copy was the header and nothing else, and config indices 1-74 are unchanged,
so an array index still means the same fit it did before. The "data
overrides" echo no longer prints a page of garbage for a 177-long
`anchor_log10_total0`.

*The `grp_t0` build is LIVE and verified there, not in the source.* Installed
2026-12-04 (`_data/install-2026-12-04.log`, exit 0) after `rm src/*.o
src/*.so` and `--preclean`, with the latent `as.array()` bug fixed first
(package `c7764c8`): `rep_init`, `rep_t0` and the fixed-`sd_iRBC` branch
emitted dim-less length-1 vectors when a grouping had one level, which Stan
rejects. All nine sections of `_scripts/grp-t0-validate.R` pass against the
INSTALLED binary — worst |d log_prob| 2.9e-11 and worst |d gradient| 9.3e-10
against the pre-change reference
(`_data/grp-t0-validate-live-2026-12-04.txt`) — and a data list with both
`grp_init` and `grp_sd` at one level now loads. The three scratch libraries
are redundant.

*Four audit items fixed*, recorded in `claude/audit-2026-12-04.md` under
"What has been fixed since": the dof hardcodes (73 and 85, not 75 and 87),
`par-count.R`'s missing `logit_R` (now 210 and 184, matching the hand
counts), the unsupported peaks table in `simulation-design.md`, and
`pmr-formula-gap.R` section 3's header, which described a restart the code
does not do and now prints the red-cell depletion so the number can be
judged. Items 6, 7, 8, 12 and 13 remain.

*Two results added, both from the questions Lucas asked on 12-04.*
**(1)** Entry 75 against entry 76's good mode: the two differ in exactly one
thing, the error grouping, and that one change is worth **61.4 elpd
(se 18.0)** and **0.698 h of cycle length** against a Monte Carlo error of
0.0035 h. Dropping entry 75's 9 high-Pareto-k points RAISES the gap to 84.5,
so PSIS optimism is not making it. Every per-transition diagnostic is
identical across all five chain sets, so a fit here can be badly multimodal
with a spotless divergence-and-treedepth report. NOT reportable: a
mode-conditioned LOO is a narrower predictive, which flatters entry 76.
**(2)** The per-series inoculum SURVIVES the noise correction that retracted
the per-series phase: 55.0% of the corrected variance in `log10_total0` is
WITHIN cohort, so entry 75's resolution is real and the +154.7 stands. The
headline 71.5% is raw posterior means; the corrected equivalent is 64.6%,
now carried beside it everywhere it appears. The two come out differently
because the inoculum is identified from a series' LEVEL at about 3:1 signal
to noise and the phase from the SHAPE of 4-8 residuals at about 1:1.


**2026-12-04: an audit retracted four claims. Read
`claude/audit-2026-12-04.md` before building on anything from 12-03/04.**

*What stands.* Entry 75 is the best model by a wide margin: +154.7 elpd
(se 26.7) over entry 63, max R-hat 1.026, zero divergences, cycle_length
41.242 h, R 17.51. The mechanism is solid and independently checked --
71.5% of inoculum variation is WITHIN `grp_init` units (64.6% noise-
corrected, 55.0% of it within COHORT, so per-series is the right level --
unlike the phase), and `sd_iRBC` falls
from 0.522 to 0.424 when series get their own level. The Garg et al. (2015)
3-D merozoite count for 3D7 (22 against the 2-D 15) raises the burst size
and moves the `cl_max` ceiling from 41.7 h to 44.6 h, so entry 75's R of
17.51 needs ~80% invasion rather than being impossible.

*What was retracted.* (1) The recovery test's headline: the cheap arm ran
on the simulate function's DEFAULT inoculum, `Beta(1,1)` on [0,13], a
window this project settled as wrong on 12-01, while entry 75's own start
is `Beta(1.049,3.332)` on [0,24]. The sine-wave bias spans -1.95 to +0.95 h
across that choice and is -0.07 h at entry 75's start, so -0.81 h and the
implied 39.61 h are gone. The direction survives and is stronger.
(2) The "10-30% PMR overestimate" reproduces on NOISELESS data, so it is a
circulating-versus-total definitional gap, not estimator bias. (3) The
per-series phase sd of 3.51 h is mostly estimation noise (rms se 2.72 h,
corrected sd 2.22 h) and the within-cohort component vanishes after
correction, so a per-COHORT phase is what the evidence supports, not
per-series. (4) Two algebra errors in the timing-error bound leave the
margin against sampling jitter at ~1.3x, not 3x.

*Four fits failed.* 73 and 74 (pooled cycle length with a per-unit start)
both fail on CIRCULAR parameters -- `phase_vec` and `b_off_vec` -- which is
a pattern worth a mechanism. 76 and its pre-registered reseed fail on
`logit_cl` with three modes; the single-`sd_iRBC` variant is not usable and
entry 75's 27 error groups stand UNTESTED against it, not preferred.

*State of the tooling.* The `grp_t0` package refactor (package `f3046ab`,
pushed) separates `log10_total0`'s grouping from `grp_init` and is
validated to 9.3e-10 against the pre-change build -- but it is installed
ONLY in `/home2/lan68/plasmofit/.Rlib-t0`, not live. `_scripts/wockner-fit-t0.R`
and `wockner-fit-pinned-t0.sh` are TEMPORARY copies that must be folded back
and deleted. The half-node rule is suspended until 2026-12-10.

**2026-12-03: the refactor, and four jobs on the whole node.** Everything
below from 2026-12-02 is read and recorded. Today added three things.

*The pooled arm is read, all four.* Entries 69-72 (one `logit_cl` for all 13
trials, shared windowed start) ALL PASS the gate at max R-hat 1.001-1.002
with ZERO divergences in 1.4-2.0 h -- the first shared windowed start to
converge, and the first fits of any kind here with no divergences. `p_loo` is
57.8-58.1 against 59 free parameters, which confirms the `no_pool` ladder's
113-270 was multimodality, not complexity. **The window question is closed:**
13 h to 18 h buys 9.5 elpd (se 4.4), nothing is bought past 18 h, and the
implied starting-age sd settles at 3.46-3.73 h while the window's ceiling
doubles. **But all four predict 43.2-52.7 elpd worse than entry 63** (se
11.8), 3.7 standard errors, and the gap does not shrink with the window. It
is NOT attributable yet, because 69-72 differ from entry 63 in two ways at
once. `_scripts/read-pooled-cl.R`.

*The pre-registered reseed of entry 67 reproduced its failure exactly.* 7 of
8 chains good, one out: chain 5 at `sigma_logit_cl` 1.506 with a trial 0.40 h
off the LOWER bound, where the original's chain 4 was 0.15 h off the upper.
The second mode is reachable from dispersed inits at roughly 1 chain in 8 and
exists at both bounds, so **the shared-start family with a per-trial
`cycle_length` is exhausted** and no further reseeds of it are warranted.
`_scripts/read-reseed67.R`.

*`grp_t0` split from `grp_init`* (package `f3046ab`). `log10_total0` is a pure
multiplicative scale on the trajectory, so it is now applied per observation
AFTER the deduplicated trajectory and indexed by its own grouping, which
`archer_stan_data()` defaults to the `grp_init` column. Validated in nine
sections by `_scripts/grp-t0-validate.R` against a reference captured from
the pre-change build; existing models reproduce to 9.3e-10 on log_prob and
every gradient component. **I over-claimed its speed benefit by about 6x** --
I argued a per-series inoculum would cost 12.6x the forward-map work and
measured 1.9x, because per-gradient cost is not proportional to the combo
count. The refactor's real value is that `grp_init` and `grp_t0` are now
separable, so a model can have a per-unit start AND a per-series inoculum.
The build is in `/home2/lan68/plasmofit/.Rlib-t0`, NOT yet live.

*Running now.* **SLURM 35541**, entries 73-74 (entries 63 and 54 with
`model = "pooled_cl"` and nothing else changed), 17 h in, which isolates whether the 43.2 belongs to pooling or to
the per-unit start. **SLURM 35545**, entries 75-76 (one `R`, one
`cycle_length`, per-series hierarchical `log10_total0`, `n_c` 768; 75 keeps
the 27 error groups, 76 has one). Together 256 of 256 CPUs under a temporary
exception scoped to 75-76. 75-76 run from `_scripts/wockner-fit-t0.R`, a
TEMPORARY copy of the driver that must be folded back and deleted once 35541
ends -- see `TODO.md`.

**2026-12-02: the ladder is read and two jobs are running.** All five rungs
of the window-width ladder FAIL the gate, but the obstacle is per-trial
`cycle_length`, never the start: the six worst R-hat values in every rung are
`cycle_length[j]`, and at 34 h six of eight chains agree while one sits at
the 50 h bound and one near 35 h. Widening does release the window -- the
implied sd of the starting ages is 3.23-3.60 h at EVERY window from 13 to
34 h while the ceiling triples -- so the data want a spread of about 3.4 h
and the 13 h window was binding at 86% of its maximum. Restricted to their
good-mode chains (criterion fixed 2026-11-26, before these fits existed) all
five rungs agree on 40.98-41.19 h and p_loo falls from 270/205/205/113/115 to
63-70 against 73 real parameters. Running now: **SLURM 35534**, a
pre-registered single reseed of entry 67, and **SLURM 35535**, entries 69-72,
which are 64-67 with one pooled `cycle_length` for all 13 trials. `TODO.md`
has the reading instructions for both.

**2026-12-01 (later still): what widening the window does, simulated.**
`_scripts/window-trajectory.R`, artifact published. Noiseless forward map at
entry 63's posterior, three families that each change one thing. **The window
is identified through AMPLITUDE, not period**: a wider start at a fixed
centre loses 40.8% of the oscillation over 72-216 h and leaving the shapes
uniform loses 61.7%, while moving the inoculum later at constant width
changes it by under 1%, and the observable period moves by at most 0.23 h
across all 15 configurations. `findings.md`, "What widening the inoculum
window does to the trajectory".

**2026-12-01 (later): the DELAY THREAD IS CLOSED and the window-width
ladder is running.** Lucas's collaborator found no evidence that development
pauses after inoculation, so entries 59, 61 and 62 are diagnostics about the
sampler, not candidate models, and 61's 39.97 h is not a candidate estimate.
The move instead is to widen the window, inoculum still all circulating at
t = 0. **SLURM 35508, entries 64-68**: `start_dist` 1 at windows 13, 18, 24,
27 and 34 h, with `start_shape_cap` 3, 7, 14, 18 and 30 -- the cap has to
move with the window or the wide rungs cannot represent a start narrower
than the firm 5.9 h ceiling (`findings.md`, "The window-width ladder"). Eight
chains, non-centred `cycle_length`, adapt_delta 0.99, two at a time; 1.5 to 4
days. All five rungs have 73 parameters. Nothing to do until the email.

**2026-12-01: 54c230d is installed in the LIVE library and verified there.**
The live library (`/home/lan68/R/x86_64-pc-linux-gnu-library/4.6`) had been
two commits behind the pushed source since 2026-11-18, so anything run
without `WOCKFIT_LIB` lacked `start_below`, `start_delay` and `start_dist` 4.
`squeue` was clear, so the install went to the live library directly
(`rm src/*.o src/*.so`, `R CMD INSTALL --preclean`, 20 min,
`_data/install-2026-12-01.log`). The three scratch libraries are now
redundant: `.Rlib-dev` holds cda47a0 and `.Rlib-dev2` holds 54c230d.
`start_dist` 4 had never been written into `start-dist-validate.R` -- its
checks last session were ad hoc at the prompt -- so **section 8 was added**
and the whole script run against the live binary
(`_data/start-dist-validate-live-2026-12-01.txt`): every section passes,
`start_dist` 0 reproduces the pre-install build to 0.00e+00 on log_prob and
gradient at 8 points, and 101 parameters for `start_dist` 4 confirms the
sizing bug stays fixed. Nothing else changed; no jobs running.

**2026-11-30: GOAL RESTATED by Lucas, correcting my framing.** The goal is an
analysis that **works better than current methods**, Wockner et al.'s
sine-wave fit above all -- not a catalogue of how much the answer moves
between analyses. I had proposed reporting the 1.85 h spread as the headline;
that is wrong, and the relevant notes are corrected (`CLAUDE.md` "GOAL",
`findings.md` "Entries 62 and 63", `TODO.md`). The spread is a problem to be
resolved, and **we have never scored anything against Wockner's own method**.
Next step there: a criterion fixed in advance, with simulation recovery the
stronger option, since our own settled result that the observable period is
not the `cycle_length` parameter predicts a sine-wave fit should be biased.

**2026-11-26: THREE converged models, tied on prediction, 1.85 h apart on
cycle length** (`findings.md`, "Entries 62 and 63"). Entry 63, the per-unit
PHASE model, passes the gate with all 8 dispersed chains agreeing
(cycle_length 40.84 h); entry 61, the delay started at its maximum, gives
39.97 h; entry 54 gives 41.82 h. Paired elpd differences are -1.9 (se 3.9)
and -4.0 (se 7.8) -- all inside one standard error. Entry 62 (delay, random
starts) still fails the gate although 5 of 8 chains find the good mode, so
39.97 h is not reportable from it. **Entry 63 is NOT a ring-only model**: 13
of 14 units put their starting window past 13 h. And the delay is not just a
phase -- the two models' per-unit offsets correlate at Spearman -0.58 where
equivalence predicts +1. Next step is Lucas's. No jobs running.

**2026-11-24: two fits running.** SLURM 35506, entry 62: the non-centred
delay model with 8 chains and adapt_delta 0.99, asking how often dispersed
starts find the good mode (2 of 4 did at 0.95). SLURM 35507, entry 63: the
per-unit PHASE model, `start_dist` 4, new in the package and built into a
SEPARATE library `.Rlib-dev2` so entry 62's library could not be disturbed.
Together they test whether the delay does anything a phase cannot. How to
read: `TODO.md`. Validation of `start_dist` 4 caught a sizing bug
(`start_mode` was `start_dist >= 2`, so value 4 silently carried 14 unused
parameters); fixed before anything sampled.

**2026-11-23 (night): the delay model CONVERGES and ties entry 54 on
prediction, with a cycle length 1.85 h shorter** (`findings.md`, "Entry
61"). Entry 61 (entry 59 started at its maximum-likelihood point) passes the
gate: max R-hat 1.017, all chains at `sigma_logit_cl` ~0.16, every trial near
40 h, nothing at a bound. elpd_diff against entry 54 is -4.0 (se 7.8) in the
delay model's favour with 12 FEWER parameters, and its cycle_length is
39.97 h (sd 0.27) against 41.82 h (sd 0.58). The mode is credible because
entry 60's chains 3-4 reached it independently from random inits (delays
Pearson 0.997). **But 39.97 h is not reportable yet**: entry 61's chains were
started in that mode, so the next step is a run that finds it from dispersed
starts (`TODO.md`). No jobs running.

**2026-11-23 (evening): the delay model is nearly as good as entry 54 once
the sampler can reach its good region** (`findings.md`, "Entry 60"). The
non-centred cycle_length hierarchy let two of four chains find a tight region
(`sigma_logit_cl` 0.15, trials near 40 h, nothing at a bound) fitting within
3-5 log-likelihood units of entry 54 with 12 FEWER parameters; entry 59's
chains never came within 70. The gate still fails (max R-hat 16.1) because
the other two chains went to the loose region. Separately, freeing the
sequestration SLOPE as well as the midpoint changes the 59 - 54 gap by 0.58
units, so the remaining deficit is not schedule-shaped. Entry 61 (chains
started at the maximum-likelihood point) is running as SLURM 35505 after the
first attempt died on a path bug (`TODO.md`).

**2026-11-23 (later): three follow-ups running** (Lucas: "1-3"). SLURM
35412, entries 60 (non-centred cycle_length hierarchy) and 61 (chains
started at entry 59's maximum-likelihood point, a DIAGNOSTIC only), both
asking whether entry 59's ~87-unit sampling gap is the sampler or the model.
SLURM 35414, the 2-D profile of the sequestration schedule over midpoint and
slope, since only the position was free before. How to read: `TODO.md`.
Also done: the shared core of the profile scripts was extracted to
`_scripts/start-seq-core.R`, with start-seq.R's check and merge output
verified byte-identical before and after.

**2026-11-23: the sequestration midpoint does NOT rescue the ring-only
start, but both ring-only models prefer the published value** (`findings.md`,
"Profile of the sequestration midpoint"; SLURM 35357 and 35396, complete).
Freeing p3 leaves entry 57 24.67 log-likelihood units below entry 54 at equal
parameter count, against 29.78 with p3 fixed: 17% of the deficit was the
schedule. p3 is barely identified under 54's free start, which drifts to an
implausible 12 h, and sharply identified under 57's (peak 21 h) and 59's
(peak 18 h, worth +0.48). Entry 59 is the best ring-only-compatible model:
it beats 57 by 3.12 units at the peaks with 12 FEWER parameters, and sits
21.55 below 54 (19.1 AIC). No jobs running. Next step is Lucas's.

**2026-11-20 (night): SLURM 35357 running**, profile of the sequestration
midpoint p3 (fixed at 18.5802 h since Archer, never estimated) under entries
54, 57 and 59's starts. Motivation: the start carries all of the phase, so a
wrong schedule would be absorbed by the start and the ring-only window would
be rejected for the wrong reason. `_scripts/start-seq.R`; how to merge and
the reading rule: `TODO.md` and the script header. Closed on the way:
a free-phase ring-only start would be entry 54 with extra steps (phase and
ring identity live on the same age axis), and entry 54's start family
reproduces entry 59's trajectories to 0.02-0.06 log10 units.

**2026-11-20 (evening): start-model maximum likelihood READ**
(`findings.md`, "Maximum likelihood of the start models"; SLURM 35292).
Priors ignored: the ring-only [0, 13] h window costs 29.8 log-likelihood
units against entry 54 at equal parameter count; letting it reach 6 h below
age 0 (late schizonts) recovers 20.4; a per-unit delay on a shared start
gains 15.0 for 14 parameters. 58 and 59's chains never got within ~90
units of their own maxima. Entry 54's maximum puts OZ439 at 50 h and KAE609
at 35 h: its posterior holds them in through the priors. No jobs running.

**2026-11-20 (later): entries 58 and 59 BOTH FAIL the gate**
(`findings.md`, "Entries 58 and 59"): more freedom in the start's phase
(a window reaching 6 h below age 0; a per-unit delay) makes the
multimodality worse, with stuck chains at `cycle_length` 50 h. 59 contains
55 but never found 55's best region, so it is a search failure. Hypothesis:
phase on an interval rather than a circle traps chains. No jobs running;
scratch library cda47a0, live and package `main` 13db2bd. Next step is
Lucas's.

**2026-11-20: entries 58 and 59 running as SLURM 35290** (Lucas: "do
both"). 58 lets the per-unit windowed start reach 6 h below age 0
([-6, 13] h: late schizonts bursting soon after injection); 59 keeps 55's
shared ring-only start on [0, 13] h and adds a per-unit delay of 0-12 h
before development. New build cda47a0 (`start_below`, `start_delay`) is in
the SCRATCH library only, validated
(`_data/start-dist-validate-below-delay-2026-11-20.txt`); live and package
`main` stay at 13db2bd. How to read them: `TODO.md`.

**2026-11-19 (evening): entries 56 and 57 BOTH FAIL the gate**
(`findings.md`, "Entries 56 and 57"): per-unit modes, and per-unit modes
and spreads, inside the 13 h window fail exactly as the shared start did,
with two chains agreeing and the rest stuck with trials' `cycle_length` at
35 or 50 h. So the window, not the sharing, is the suspect; even 57's best
region fits 17-18 log-likelihood units worse than entry 54 with as many
start parameters. Hypothesis: the window restricts each unit's oscillation
phase to a third of the cycle. A wider window needs no rebuild. No jobs
running; the scratch library holds fc7db77, live and package `main` 13db2bd.

**2026-11-19 (later): entries 56 and 57 running as SLURM 35288**, testing
why 55 failed: 56 gives each unit its own mode with a shared concentration
(`start_dist` 2), 57 both per unit (`start_dist` 3). New build fc7db77 is in
the SCRATCH library only; live and package `main` stay at 13db2bd. How to
read them: `TODO.md`.

**2026-11-19: entry 55 FAILED the gate** (`findings.md`, "Entry 55"):
max R-hat 18.3, chains apart, some trials' `cycle_length` pinned at the 35
and 50 h bounds, every chain's summed log-likelihood below entry 54's.
Hypothesis: the shared start removed the per-unit phase (`b_offset`), so
`cycle_length` has to fit phase as well as period. Package `main`
fast-forwarded to the live build (13db2bd, not pushed); the two `gqs`
scripts patched for old data lists. No jobs running. Next step is Lucas's.

**2026-11-18: windowed, shared start BUILT AND VALIDATED in a scratch
clone; nothing sampled, nothing installed live** (`claude/start-dist-design.md`,
"Status"). Lucas's choices: 13 h window, shared, flat priors on the two
shapes over [1, cap], cap = 3 as a data constant, run only the 13 h arm.
Scratch clone `/home2/lan68/plasmofit/plasmofit-dev` (branch `start-dist`,
d39b20e), scratch library `/home2/lan68/plasmofit/.Rlib-dev`; the live
package and library are untouched. `start_dist` = 0 reproduces the old
build's log density and gradient exactly (difference 0 at 8 points on the
production data). `wockner-fit.R` gained entry 55 (`np_start13_nc384_t`) and
summary-helper support for the new parameters (old configs unaffected).
Later the same day, at Lucas's request: the whole inoculum is now
circulating at t = 0 (037fb6b; correct, but no effect on these data, since
observations start after every injected parasite has burst once); the
build is **installed live** and the installed binary re-validated; and
**entry 55 is running as SLURM 35287** (`TODO.md`). The live library is
NOT on the package repo's `main`.

**2026-11-09 (late): the `n_c` choice checked against the simulations**
(`findings.md`, "Choosing fit `n_c` from outside the data";
`_scripts/unitsim-ncchoice.R`). The risk is one-sided. Fitting at 512 when
the truth is 384 shortens `cycle_length` by 0.59 h (119 of 119 pairs) and
costs no accuracy (mean |bias| 0.69 h against 0.79 h correct); fitting at
384 when the truth is 1024 costs +1.0 to +1.4 h of long bias. **But no cell
generates at 1024 and fits at 512**, which is where Park's figure would put
the real fit. Filling it is one 60-fit arm, under a day. **The other
parameters move the same way** (`unitsim-ncother.R`): raising the fit `n_c`
improves `R`, `log10_total0` and `b_offset` too and leaves `sd_iRBC` flat,
so nothing is traded away. Nothing submitted.

**2026-11-09 (afternoon): starting-distribution design drafted, no code**
(`claude/start-dist-design.md`; Lucas chose this ahead of refitting at
higher `n_c`). A Beta on [0, ~24 h] in place of the wrapped full-cycle
Beta, mean-and-concentration parameterised, shared across the 14 units,
behind a `start_dist` flag that defaults to the current behaviour. The
width is pinned from both sides and the sharing is firm; **the mode is
not** — fever timing cannot pin it, because falciparum fever is irregular,
and Cheng's 39% is a crude fitted device, not a measurement (the findings
entry now says so). Four decisions await Lucas. Nothing installed; the
package is still byte-identical to `8dde0c1`.

**2026-11-09: the inoculum's ages** (`findings.md`, "The inoculum's ages";
`_scripts/inoculum-age-check.R`). Every QIMR-B inoculum is one donor unit of
circulating iRBCs (drawn 6 h after fever onset, Glycerolyte-frozen, so rings
only), shared by all 14 units. That allows at most an sd of ~5.9 h and
nothing past ~23 h; the real-data fit instead puts 7-42% of the starting
mass (median 20%) in sequestered compartments, because its wrapped Beta
straddles the cycle end. Proposed, untested: one shared, one-sided start.
**Primary sources read the same day** from Lucas's `malaria-inoc.tar.gz`
(Cheng 1997, Woolley 2021, McCarthy 2011, Cao 2019, ATCC sheet): donors bled
6 h after fever onset at 18 and 290 parasites/uL, 12.5-13.5 days after the
bites; **neither paper reports 3D7-V2's stage composition**, though inocula
are dosed on ring counts. Two numbers added: Cheng's 39% dividing in the
first 24 h against 0.02-0.40 in this fit, and a donor-history bound giving
`n_c` >= ~360-430 (median over units), a second line pointing above 384
after Park et al. No jobs running.

**2026-11-02 (afternoon): trough-depth check built and read** (`findings.md`,
"Trough-depth predictive check"; `_scripts/unitsim-trough.R`,
`_data/unitsim-read-trough-2026-11-02.txt`). Across the 11 grid cells it
reads the stage-spread mismatch almost perfectly (Spearman −0.99, −0.95) and
the bias with it (−0.96, −1.00), far better than elpd's −0.23 — but mean p
crosses 0.5 at a spread mismatch of +0.0097 cycles at the 168 h window, not
0, and per dataset choosing the smallest |p − 0.5| is WORSE than a random
pick (|bias| 1.73 against 1.44 h). It ran as a plain background process on
the login node, not under SLURM, so it never appeared in `squeue`.

**2026-11-02: external anchors, from the papers Lucas supplied**
(`_data/new-info/`, gitignored; `findings.md`, "What the literature can and
cannot anchor"). **Park et al. (2020) is the anchor for `n_c`**: single-cell
time-lapse of 3D7, sibling (per-cycle) sd gives `n_c` 450 and 1009 in two
synchronized replicates, both above the current 384. **Smith et al. (2020)
is not**: their CoV is persistent per-parasite heterogeneity by explicit
assumption, a mechanism the model has no term for — and Park measures it
directly, as large as the per-cycle part. `sd_iRBC` cannot be anchored:
Wöckner averaged the qPCR replicates before release. Open with Lucas: what,
if anything, to do with an `n_c` anchor of 450-1009. No jobs running.

**2026-11-02: fixed-pin grid read** (`findings.md`, "Single-unit fixed-pin
grid"; `_data/unitsim-read-pins-2026-11-02.txt`). 1193 of 1200 pass. Bias
follows the fit's spread mismatch at 168 h; the least-biased cell is the
spread-matched pin at fit `n_c` 288, not the true model. Choosing among the
11 fixed (`b_shape`, `n_c`) fits by elpd_loo gives the |bias| of a random
pick; nearly every candidate is within 2 se of the best. No jobs running;
the 75% allowance has ended. Next step is Lucas's.

**2026-10-29: fixed-pin grid running as SLURM 32439** (75% of the node,
Lucas, this grid only; ~43 h; `TODO.md`). Before it, the total-spread
formula was checked against the model (`findings.md`, "The total-spread
formula"): exact per lineage; the population's spread departs from it with
phase, but matched pairs agree at 168 h. Probe 32437: ~2.7 days at half
the node, hence the 75%.

**2026-10-28: SLURM 32435 read** (`findings.md`, "Single-unit wider
production prior"): 477 of 480 pass; the wider prior moves the estimate by
+0.04 to −0.41 h, so the prior's centre, not its width, carried the
truth-centred arm's shift. Lucas then chose the truth-centred prior for the
fixed-pin grid; timing probe SLURM 32437 submitted (`TODO.md`). Report
republished (version 7) with the wider prior as extension (d).

**2026-10-27: fixed-pin grid built and checked, not run.** Lucas's choices:
pins x2 / half / truth plus the spread-matched pin; fit `n_c` 288 / 512;
both windows; prior after the 32435 read; diagnostics in the reading rule.
His goal: choose among fixed (`b_shape`, `n_c`) fits by a model-comparison
measure and see whether the choice is the least biased; selection by
elpd_loo is now the primary read. Status in `TODO.md`. Original planning
note follows.
**Fixed-pin grid, planning (Lucas: "don't do this; let's plan").** `b_shape` always fixed: truth / high / low, crossed with fit
`n_c` true / high / low, generating `n_c` 384 on the main study's datasets.
Planning numbers (`_scripts/unitsim-pinplan.R`,
`_data/unitsim-read-pinplan-2026-10-27.txt`): no pin lets a fit at `n_c`
192 reproduce the truth's total stage spread at 168 h (its accumulated
spread alone exceeds it); 256 needs `b_shape` ~130, 288 ~46, 512 ~14, 768
~10.7. Fixed fits at 384 take 0.23 h per chain (median); cost at higher fit
`n_c` is unmeasured. Open: levels of `b_shape` and fit `n_c`, whether to add
the spread-matched pin, prior, windows, replicates.

**2026-10-27 (afternoon): can the data pick out the less-biased fits?**
(Lucas's question; `findings.md`, "Single-unit: can the data pick out";
`_scripts/unitsim-diag.R`, `_data/unitsim-read-diag-2026-10-27.txt`.)
Barely: sampler diagnostics do not separate them; PSIS-LOO leans toward
`b_shape` fixed at the truth and toward the truth-centred prior on average,
but per replicate rarely clearly, and wrongly at the low-synchrony truth;
the Bayes factor mildly prefers the 48 h prior at the real schedule with
`b_shape` estimated. Pass counts corrected: 1675 of 1680 (findings said
1437 of 1440 for three arms; it is 1435). Report republished (version 6)
with the correction and a diagnostics section; Lucas does not want the
diagnostics rerun on the wide-prior fits.

**2026-10-27: SLURM 32435 running** (wider production prior: centre 48 h,
`sd_logit_cl` 1.49 = 2.99 h sd; all 8 cells; ~21 h, ends ~07:00
2026-10-28). Lucas chose one weakly informative arm over a flat prior: 48 h
as the literature value, width capped at 3 h because a logit-normal centred
at 48 h piles mass on the 50 h bound beyond that. How to read it: `TODO.md`.
**32432 read** (`findings.md`, "Single-unit, `b_shape` not mapped"). The
report `reports/unitsim-2026-10-26.html` was corrected (the truth-centred
prior arm also widened the prior, 1.99 to 3.12 h sd), extended with the
unmapped-`b_shape` arm as (c), and republished (version 4) at the same
private link.

**2026-10-26 (afternoon): SLURM 32432 submitted** — the single-unit main
study's four gen `n_c` 1024 cells refitted with `b_shape` NOT mapped (20.10
instead of 9.54), so gen 384 and 1024 share initial synchrony and differ only
in desynchronisation rate. The true total stage spread at 168 h is then
0.0995 cycles (sd) at gen 1024 against 0.1276 at 384 (formula in the
`_scripts/unitsim.R` header). 240 fits, ~11 h; details and how to read it in
`TODO.md`.

**Uninformative `cycle_length` prior — planning, nothing built.** The
package's prior is logit-normal on `logit((cl - 35) / 15)`; there is no flat
option. Points raised with Lucas 2026-10-26:
- mean 0, `sd_logit_cl` 1.7 is within 1.20x of flat over 35.5-49.5 h with
  no package change; an exact uniform needs a Stan flag and a reinstall,
  which must wait for 32432 (`_scripts/unitsim-flatprior-shapes.R`, `_data/unitsim-read-flatprior-shapes-2026-10-26.txt`).
- With a flat prior the bounds [35, 50] h are the prior. Its mean, 42.5 h,
  sits 0.34 h below the truth (42.844), so a fit that learns nothing reads as
  nearly unbiased; posterior sd against the prior's 4.33 h has to be read
  alongside bias.
- The truth-centred arm's posteriors sit at 43.3-44.7 h (medians of
  posterior means), so the likelihood pulls long; under a flat prior the
  50 h bound may truncate it. Mass near the bound needs recording.
- MMV048_PIB's real-data profile had two peaks (38.5, 43.0 h); a flat
  prior may expose the same in simulated data, as gate failures.

Lucas then asked about a weakly informative prior instead. Raised: the prior
arm (32426) changed width in hours as well as centre (1.99 to 3.12 h sd at
the same `sd_logit_cl`; `findings.md` correction); a logit-normal centred at
48 h cannot be wider than ~3 h without piling mass on the 50 h bound
(`sd_logit_cl` 1.5: sd 3.01 h, 30% above 49 h); proposed separating centre
and width in hours as a small grid. He chose one arm (2026-10-27, above).

**2026-10-26: single-unit follow-ups read** (`findings.md`, "Single-unit
follow-ups"; `_data/unitsim-read-study-2026-10-26.txt`). Centring the
`cycle_length` prior at the truth instead of 48 h shortens the estimate in
every paired fit, by up to 2.7 h; a long bias of +0.4 to +1.8 h remains even
then. A less synchronous truth (`b_shape` 5.86) is still biased long. Next
step is Lucas's (`TODO.md`). Concise report:
`reports/unitsim-2026-10-26.html`, published privately at
https://claude.ai/artifact/AVjgDY5ULD5nmaYVRsb2Fm.

**2026-10-23: single-unit study read** (`findings.md`, "Single-unit study,
read 2026-10-23"): 477 of 480 pass; biased long everywhere; with MMV048_PIB's
real 168 h schedule and `b_shape` estimated the `cycle_length` posterior is
close to the prior (centred 48 h). The prior arm (SLURM 32426) and the
low-synchrony truth (SLURM 32428) followed; read 2026-10-26, above.

**2026-10-22: single-unit study designed; layout benchmark read.** Design
and reading rule in the `_scripts/unitsim.R` header: one unit (MMV048_PIB.1800),
one truth, its real schedule ending at 168 h against the same series extended
to 192 h, gen `n_c` 384/1024, `b_shape` estimated (production length) or fixed
at truth (2000 + 2000); 60 replicates; readable at >= 45 of 60. (A two-unit
design was dropped the same morning: it confounded window with series count,
starts, cohorts, and truth.) Benchmark read: two chains per L3 group cut throughput
27%; load-balancing timing shows combos even and most trajectory cost fixed
(`findings.md`). Script frozen (`unitsim-run-4.R`) and smoke-tested. **Submitted as
SLURM 32423** (2026-10-22 11:14, one chain per L3 group, ~22 h); how to read it
is in `TODO.md`.

**New simulation work, 2026-10-21** (`findings.md`, "Second simulation study
and single-unit study"). Lucas wants fewer fits, each sampled enough to
converge, always fit at `n_c` 384, with one truth: the posterior means of the
real-data fit `np_wide_total0_nc384_t` (`no_pool`, `n_c` 384, `b_shape`
estimated under lognormal(2, 0.5), tuned sampler; 41.815 h). Data generated
at `n_c` 384 and 1024 (at 1024 `b_shape` lowered to keep the total stage
spread). Two instruments:

- **Single-unit study, running first** (`_scripts/unitsim.R`): one `grp_init`
  unit's series fitted alone with `pooled_both`. **Timing probe SLURM 32409**
  (MMV048_PIB.1800 and Mefloquine.1800, 4 chains each) submitted 15:22.
  It took 10 min: single-unit chains run 5-10 min, both fits passed
  (`_data/unitsim-read-probe-2026-10-21.txt`). **Second probe SLURM 32412**
  (fixed `b_shape`, and gen 1024) submitted 15:51. Units settled as
  MMV048_PIB.1800 and Mefloquine.1800; replicates and threading still open
  (`TODO.md`).
- **Full-model study** (`_scripts/simstudy2.R`): built, **on hold; do not run
  unless Lucas explicitly says so.**

Cost found on the way: the real-data fit with `b_shape` estimated at `n_c`
384 runs at tree depth 11-12, ~24 h per pinned chain, ~5x the leapfrog steps
of pin 15 at the same cost per gradient (`_data/simstudy2-cost-2026-10-21.txt`).
`_scripts/simstudy-pinned.sh` now takes `SIMSTUDY_DIR`/`SIMSTUDY_RUN` (defaults
unchanged) and token task IDs.

**Simulation study of `cycle_length` bias: finished and read 2026-10-20**
(`findings.md`, "Simulation study, full read";
`_data/simstudy-read-2026-10-20-v2.txt`). 62 of 205 fits pass the gate and
9 of 48 cells are readable, none of them the misspecified gen `n_c` 384 /
fit 192 cells. Readable biases run −0.60 to +1.19 h, with replicate ranges
1-2 h wide. **Fitting `n_c` 384 instead of 192 shortens `cycle_length` in
all 12 paired replicates, mean −0.55 h**, at either generating `n_c`.
Fixed `b_shape` at fit 384 passes 1 of 25. The job's own read file has NA
ranges from a reader bug, fixed; use `-v2`. Reported as it stands (Lucas,
2026-10-21, no second stage): `reports/simstudy-2026-10-21.html`, published
privately at https://claude.ai/artifact/7seQba92rjtufpQgHxWn3H. The 75% node allowance has lapsed.

**Partial read 2026-10-18** (96 of 240 fits; `findings.md`, "Simulation
study, partial read"): 24 of 96 pass the gate, no cell readable yet.
Fixed `b_shape` at fit `n_c` 384 fails in 23 of 24 fits, 20 severely, even
at the true value, so Lucas had every remaining fixed-`b_shape` `n_c` 384
chain task cancelled (pending and running, reps 3-5). Elsewhere failures
are mostly marginal, possibly from the 500-draw chains. The node allowance for it is 75%, not 50%, by Lucas's
temporary exception in `CLAUDE.md`.

**Fit time, 2026-10-18** (`findings.md`, "Where the simulation study's
time goes"): the study's `n_c` 384 chains take 7.3-7.5x as long as its 192
chains, 1.3-1.7x from more gradients and 6.0-6.8x from cost per gradient,
~6.8x worse than one chain per core with few running. The layout, not the
model, is most of the 13 h. Lucas's proposal of a low `n_c` plus a
desynchronisation parameter was weighed against `claude/ipm-decision.md`;
no decision. Lucas moved the 192 pending `n_c` 384 chain tasks, plus 16 that had
run under ~1 h, to the pinned layout with `_scripts/simstudy-relayout.sh`
(13:34): pinned jobs 31864 and 31865, 30875 throttled to 48, 30876 waits on
all three (`TODO.md`). **Always use the pinned layout**
(`CLAUDE.md`).

**SLURM 30858 read 2026-10-15** (`_data/seed-probe-read-2026-10-15.txt`;
`findings.md`, "Seed probe, complete"): free `b_shape` passes the gate in 2
of 4 runs against pin 15's 1 of 5, and the two passing free runs give 41.82
and 41.79 h (mean over 13 trials). Both free failures have one chain at
higher `lp__`, not yet examined.

**SLURM 30869 read 2026-10-14** (`_data/cl-profile-read-2026-10-14.txt`;
`findings.md`, "The `cycle_length` profile"). MMV048_PIB at pin 15 has two
likelihood peaks, 38.5 and 43.0 h, within 0.65 ll units of each other and
the lower one marginally higher; MCMC sits mostly in the upper one. With
`b_shape` free it is one peak at 40.0 h with `b_shape` at its 5000 cap.
MMV048_PartB's free profile is flat over 38.5-43.5 h. The KAE609 control
reads TWO PEAKS (free) by the rule, through the 36.0 h grid edge.

**Progress report** `reports/progress-2026-10-14.html`, published privately
at https://claude.ai/artifact/KU7hd3wiDXkRSVcfAdMuiE (version 2). Written
before 30869 landed.

**Pooled pin 15** (`_data/pin15-pooled-2026-10-14.txt`): the five runs'
mean over 13 trials spans 41.29-41.41 h (pooled 41.335). The trial-level
second regions barely move the headline.

**SLURM 30858 partly landed (read 2026-10-14).** The three pin-15 seeds
finished; the three free-`b_shape` seeds (tasks 4-6) are still running.
First read: `_data/seed-probe-read-2026-10-14-partial.txt`, write-up in
`findings.md`, "Seed probe, first read". **Pin 15 passes the gate in 1 of
5 runs**; failures sit in different trials (MMV048_PIB, MMV048_PartB,
Mefloquine, EFITA_OZGAM). Both MMV048 trials have two regions ~3 h apart,
and the converged free run passed the gate with a chain in MMV048_PIB's low
region. When 4-6 land, rerun `_scripts/seed-probe-read.R` into
`_data/seed-probe-read-<date>.txt`. **Do not edit `wockner-fit.R` or
`wockner-fit-pinned.sh` while it runs.** No watcher shells: Lucas gets an
email (memory, `no-job-watchers`).

The pinned-driver validation (SLURM 30856, entry 43
refit, seed as the original) finished 2026-10-13 in **3.20 h against the
original's 38.52 h** (12x), and agrees with it in 12 of 13 trials — but it
**fails the gate** (max R-hat 1.141): one chain found a region ~3 h lower
for MMV048_PIB (39.9 against 43.0 h) at equal `lp__`, which the original's
chains never visited. The driver is not the cause; the original pin-15
result is less secure than it looked. Outputs
`_data/pinned-validate-2026-10-13.txt` and
`_data/pinned-unit7-modes-2026-10-13.txt`; write-up in `findings.md`, "The
pinned driver". Next step is Lucas's call (`TODO.md`).

Cancelled 2026-10-13: entry 42 (after 3 d 4 h, projected to overrun its
walltime) and 30837 (49-53, same reason; 49 duplicated converged 43).
Entries 49-54 are back in `wockner-fit.R`; the two copies are deleted.

**The `n_c` = 384 ladder, read 2026-10-13** (`_scripts/nc384-ladder-read.R`,
`_data/nc384-ladder-read-2026-10-13.txt`; `findings.md`, "The `b_shape`
ladder at `n_c` = 384"):

- **Only two fits converge:** `b_shape` pinned at **15** (max R-hat 1.033)
  and **free** at tuned settings (1.024). Every pin from 50 up fails the way
  400 did, all four chains apart, worst R-hat `cycle_length[13]`
  (MMV048_PartB).
- **Free `b_shape` = 12.2**, mean over 14 units, matching the ML screen's
  9-15. Pin 15 against free: **−0.49 elpd (se 4.06)**, a tie.
- **`cycle_length`, mean over 13 trials: 41.34 h (pin 15) and 41.82 h
  (free).**
- **The plateau cannot be read**: no high pin has converged.

**Runtime, the current thread (2026-10-13).** Lucas: a two-week fit is not
practical. Two results, both in `findings.md`:

1. **Where the time goes** (`_scripts/nc384-cost-decompose.R`): the same
   model ran at 89 to 345 ms per gradient depending on how many of our own
   tasks shared the node.
2. **Thread-layout benchmark** (30843-30853, `_scripts/thread-bench*.{R,sh}`,
   `_data/thread-bench-read-2026-10-13.txt`): a chain sharing its L3 cache
   group (4 physical cores, 16 MB) with another busy chain runs at half
   speed, and hyperthread siblings slow it further. One chain per L3 group,
   one thread per core: **~16 ms per gradient against 83 ms** for the
   production layout. Thread count is set only by pinning (`taskset`);
   `STAN_NUM_THREADS` and `RcppParallel` settings are ignored.

**Built 2026-10-13:** `wockner-fit.R` now takes `WOCKFIT_MODE` = `chain`
(one chain, `chain_id` k, saved as `wock-chain-<cfg>-<k>.rds`) or `merge`
(`rstan::sflist2stanfit`, then the usual outputs); unset is unchanged.
`_scripts/wockner-fit-pinned.sh` reads the L3 groups from `/sys`, pins each
chain to one whole group with 4 threads, then merges. 40 CPUs per task, so
at most 3 at once (`--array=...%3`).

**Why the ladder was run.** SLURM 30829, the entry 40 reseed (`np_bs400_nc384`,
`n_c` = 384, `b_shape` pinned at 400), finished 2026-10-10 05:27 after
20:21:41 and **FAILED the gate**: max R-hat 7.744. Read with
`_scripts/nc-bs400-ladder-read.R`, output
`_data/nc-bs400-ladder-read-2026-10-10.txt`; full write-up in
`claude/findings.md`, "Entry 40 failed again on a reseed".

Cells: per-chain mean `lp__`, 4 chains × 1000 post-warmup draws.

| fit | `lp__` by chain | spread | max R-hat | treedepth at 10 |
|---|---|---|---|---|
| 30525, `n_c` 192 | −834.7, −828.3, −836.5, −830.1 | 8.3 | 1.043 PASS | 2.0% |
| 30829, `n_c` 384 | −895.5, −973.1, −1065.3, −954.2 | 169.8 | 7.744 FAIL | 34.0% |

**This is not the failure the notes planned for.** The plan said: if one
chain sticks again, report multimodality and do not reseed a third time. Here
all four chains are apart, which is a general mixing failure. So neither
branch of the plan applies. Lucas chose (2026-10-10) to run both the tuned
retry and a `b_shape` ladder at 384 (SLURM 30830), plus tuned insurance
copies of the ladder (30837, 30842).

Two things this changed in the notes:

- **Withdrawn:** "the tuned retry is less justified because 30525 saturated
  treedepth in only 2%." That inferred from `n_c` 192 to 384; at 384 it is
  34.0%.
- **Flag raised:** the 400 pin was chosen on a ladder at `n_c` = 96, and
  `b_shape` falls as `n_c` rises (14 of 14 units), so the pin may be what makes
  384 hard. Untested.

**Display only:** every chain at 384 puts the mean over trials of
`cycle_length` at 38.72–39.28 h, against 41.15–41.25 h at 192. Unmixed chains
can share a bias, so this does not count and must not be quoted as a result.

**State of the repos.** Package unchanged at `8dde0c1`. `plasmofit-test` was
last pushed 2026-10-10; `git log origin/main..HEAD` lists anything unpushed. A push needs Lucas's say-so each time; the auto-mode check
blocks it unless he has asked in the same turn.

**Everything in `_data/` is gitignored except the reader outputs**, which are
negated in `_data/.gitignore` so any number quoted in the notes can be
re-derived from the repo alone. The fits themselves — about 5 GB — exist only
on the cluster filesystem.

## The answer: the data constrain the TOTAL spread, not its split

This is the result that closes the thread, and everything else follows from
it. Fitted stage-distribution spread in **cycles** at the last observation
(k = 4.8), pooled over the 14 `grp_init` units: `sd_init` from the fitted
`b_shape`, `sd_acc` = √(4.8/rung) from the rung, `sd_tot` their quadrature sum.

| profile | accumulated spread varies by | **total** spread varies by |
|---|---|---|
| exact chain, 9 rungs | **2.0×** | **12.7%** of its mean |
| gamma IPM, 16 rungs | **4.4×** | 23.8% of its mean |

**The fit holds the total nearly fixed and trades initial against
accumulated.** `b_shape` falls monotonically as the rung rises in **14 of 14
units** — Spearman correlation of log(`b_shape`) with log(rung) is **−1.00**.

That one fact explains four separate open questions at once:

- **why the decay law was not learnable** (29684) — if the end-of-window
  spread is nearly fixed, its *growth law* is barely constrained;
- **why the `n_c` profile saturates** — any rung fits, because `b_shape`
  compensates;
- **why an IPM's `sigma_d` would sit at a boundary** — the data constrain the
  sum, not the accumulation term;
- **why `b_shape` is unidentified** — observations begin 1.6 cycles in, so it
  and the accumulation rate enter only through their sum.

At the best rungs the split is ~0.11 cycles initial against 0.05–0.08
accumulated: **the desynchronisation is mostly inherited from t = 0, not
acquired during the observation window.**

## What follows: do not build the IPM

Both profiles **SATURATE** under the rule pre-registered in
`nc-dispersion-profile-read.R`: the data put an upper bound on dispersion and
**no lower bound**, so they do not exclude zero. An IPM would return `sigma_d`
pressed against zero with an interval touching it — a boundary estimate, not
a rate.

| profile | best | 2-unit interval | top-rung gain | unimodality violation | verdict |
|---|---|---|---|---|---|
| exact chain, 64–1024 | 1024 | {512, 1024} | +1.30 | 0.00 | SATURATES |
| gamma IPM, mesh fixed 192 | 2264 | {1683, 4096} | +0.69 | 0.69 | SATURATES |

Non-uniform stage rates do not rescue it either: they can only **add**
dispersion above the Erlang floor, and the data want less, not more. And the
cost argument had already gone, when the exact chain turned out to be a
convolution that is 38× faster with no rewrite and no change of model.

`claude/ipm-decision.md` holds the full case; this is its conclusion.

## The cycle length, and why it is not final

**SLURM 30525 converged.** Entry 39 (`np_bs400_nc192`), reseeded: **max R-hat
1.0432**, inside the gate, with `lp__` means −834.7, −828.3, −836.5, −830.1 —
a spread of **8.3** against 29635's ~96. The stuck chain is gone; reseeding
was the right diagnosis and the tuned retry was not needed.

**Mean `cycle_length` = 41.203 h** over the 13 trials, range 40.762–41.982, sd
across trials 0.412.

Two caveats that travel with it:

- **5.8% divergences** (233 of 4000), above the 4.0% that was previously the
  worst in the project. This is a mean over an imperfectly explored posterior.
- **It is one rung.** Entry 40 (`n_c` = 384) failed in 29635 and again on its
  reseed (30829, 2026-10-10), so the question the ladder exists to answer —
  does the `n_c` effect survive a pinned `b_shape`? — is still open.

Independently, the ML profile says `cycle_length` is **stable at 40.93–41.15 h
once `n_c` ≥ 384** (spread 0.22 h across the 2-log-likelihood interval),
against a 3.20 h span over the original ladder. The large span came from `n_c`
= 96 and 192, now known to be wrong.

## SLURM 30829, entry 40 — the plan as written before it ran

*Finished 2026-10-10 and FAILED; see the top of this file. Kept as the
pre-registered reading plan.*

`_scripts/wockner-fit-nc-bs400-reseed40.sh`. `np_bs400_nc384`,
`WOCKFIT_SEED=20261009`, `WOCKFIT_SUFFIX=-seed2`, walltime 3 days against a
measured 24:34:15.

**Why it matters.** Entry 39 converged, so one rung of the production ladder
exists and the other never has. The question the ladder exists to answer —
does the `n_c` effect on `cycle_length` survive a pinned `b_shape`? — needs
both and cannot be answered from one.

**How to read it.**

1. **`lp__` per chain first**, before the R-hat gate. One stuck chain and a
   general failure want different fixes, and the stuck chain is this config's
   known failure mode (29635_40: lp__ −996.0 against −925.6, −955.3, −957.8).
2. **Max R-hat < 1.05.** A run that fails is not a posterior and is not
   reported, however well the other chains agree.
3. **Compare `cycle_length` against entry 39's 41.203 h.** The deterministic
   tests predict the `n_c` effect **persists and grows** with `b_shape`
   pinned: 0.98 h at `b_shape` 400 against 0.72 h at 15, in all twelve cells
   of the least-squares table. **If it converges and the effect is gone, the
   mechanistic account is wrong** and should be revisited, not patched.
4. For context, the ML profile — `b_shape` free, no priors — puts
   `cycle_length` at **40.93–41.15 h once `n_c` ≥ 384**.

**If a chain sticks again** at a similar lp gap, the mode is real: report it
as multimodality, show both modes, and **do not reseed a third time**. The
tuned retry (`wockner-fit-nc-bs400-retry.sh`) remains unsubmitted and is now
*less* justified than when written — it raises `max_treedepth` on the strength
of 46–61% saturation from 29635, but 30525 saturated in only 2% of
transitions with a maximum of 10.

## The forward map: added, measured, removed (2026-10-09)

Nothing in the package changed in the end — it is byte-identical to `8dde0c1`
— but the episode produced two results worth keeping and four corrections.

**What happened.** The exact chain can be written as a convolution in absolute
developmental age, which is **394x faster than `mat_exp_series`**. That was
used to argue an `n_c` = 768 production fit would become affordable, so it was
built into the package as `conv_series()` with a `use_conv` switch, validated
over 448 parameter sets, and gradient-checked. Then it was measured **through
`grad_log_prob` on the real data** and turned out to be **5x slower** at
`n_c` = 96 and 2.8x at 768. The likelihood never calls `mat_exp_series`; it
calls `ew_poly_eval`. It is also less accurate at high `n_c` — 5.1e−10 at 768
against a `mat_exp_series` that is stable to 3e−16 across step sizes. Removed
by revert (`bba580f`).

**Do not re-open this** without new evidence. Two things that look like reasons
to are already answered: Stan **does** have an FFT (2.39.0, and it
differentiates correctly), and an `n_c` = 768 production fit is **~3 days**,
not the ~540 h an earlier note claimed.

**What survives, and is the useful part.**

- Two independently written forward maps agree to **6.4e−14 on `log_prob` and
  1.7e−13 on its gradient**, on the real data inside the fitted model. That is
  a stronger statement about the Erlang-window series than existed before.
- **`mat_exp_series` is stable to 3e−16 across step sizes**, which had not been
  established. It matters because `check_erlang_window()`'s `max_rel_diff` uses
  it as the reference, and that reference is now known to be sound — so the
  recorded growth of `max_rel_diff` with `n_c` reflects the series, not the
  arbiter.

**Still working.** `_scripts/convolution-forward-map.R` is the R-side
implementation and is untouched; it drives `nc-profile-fast.R`,
`ipm-prototype.R` and the dispersion profile, and depends only on
`make_y_vals()`, `beta_starts()`, `generate_starts()` and `mat_exp_series`.
The five `conv-series-*` / `forward-map-*` / `high-nc-*` scripts need a package
built from `05c9c1f`; each says so in its header and its output is tracked.

**Four claims corrected**, all from asserting a number before measuring the
thing it described: the 394x speedup (wrong baseline), ~540 h for `n_c` = 768
(wrong scaling law), "the Erlang-window series is roughly linear in `n_c`" (it
is `n_c^1.26`), and "`mat_exp_series` is probably the one drifting" (it is
stable; the convolution drifts). A fifth needed narrowing rather than
retracting: `conv_series` is exact to 1e−12 only at `n_c` <= 384.

## Mistakes made in the 2026-10-09 session, so they are not repeated

Nine, all mine, all in the instruments rather than the science. They are in
`claude/gotchas.md` in full.

1. **A two-sided regression check failed six tasks for improving.** It was
   written for a two-start run, where values should match exactly; with eight
   starts a higher log-likelihood is an improvement, not drift. Ask which
   direction a difference can legitimately go, and re-ask when the thing being
   compared changes.
2. **That check ran before `saveRDS`**, so stopping threw away ~2.5 h of
   completed fitting per task. **Write results first, then judge them.**
3. **A loess residual was used to measure optimiser noise.** It measures
   *curvature*. The eight-start chain profile is strictly monotone — zero sign
   reversals — and still scored 2.51. Replaced with a **unimodality**
   violation, which scores 0.00 on that same profile.
4. **A mesh-convergence check was mistaken for independent confirmation.** It
   refit the same rung at twice the mesh and moved it 0.50, which looked like
   the drop was real; both meshes ran the same optimiser from the same starts.
   A resolution check cannot detect optimiser error.
5. **A speedup was measured against a function the model never calls.** 394x
   against `mat_exp_series`; the likelihood uses `ew_poly_eval`. Benchmark
   through the interface production uses, and grep the hot path first.
6. **A cost was extrapolated from the wrong scaling law.** `n_c` = 768 was
   called ~540 h from the matrix exponential's cubic cost; it is ~3 days.
7. **`pgrep -f` matched its own command line**, three times. A watcher
   reported a failed build as running for two hours; two `pkill` attempts
   killed the calling shell; and a watcher that DID use the bracket guard
   still spun for two days, because the guard protects the pattern and its
   payload named the same file. Poll the artefact, not the process list.
8. **`Rscript --vanilla` hid a broken `~/.Renviron`** through four failed
   installs, because `--vanilla` implies `--no-environ`. Diagnose with the
   same flags the failing command uses. (Lucas has since emptied the file.)
9. **An FFT convolution was called exact outside its validated range.** It is
   1e-12 at `n_c` <= 384 and 1e-9 by 1536.

The near-miss worth remembering: the two-start profile appeared to **turn
over**, which is the branch that would have justified building the IPM. It was
one unit's optimiser failure worth **+11.29** log-likelihood units.

## Context for the next session

**Arbitrating optimiser disagreements.** The two-start `mat_exp_series` path
says the profile TURNS OVER at `n_c` = 512; the eight-start convolution says
SATURATES. There is nothing to adjudicate: the forward maps agree to 1e−11,
every rung-wise difference is ≥ 0, and the two-start path is **4.10 units
short at `n_c` = 768**, which alone flips its 512 → 768 step from +0.61 to
−2.81. More starts can only raise a maximum, so the higher value wins.

**A flag, not a contradiction.** The free `b_shape` in the ML screen settles
near **9–15** at the best rungs, against the production pin of **400**, whose
initial spread is six times smaller. The screen has no priors and no
hierarchy, so the two are not directly comparable — but the gap is large and
has not been explained.

**What did not work, so it is not retried.** Sequestration-grid discretisation
as the cause of the `n_c` shift (wrong sign, eight times too small); the
pre-registered reading rule for `nc-mechanism.R` (the shift shrinks with
window length, not grows); and three cost extrapolations, every one low — the
worst by 9× across rungs of the *same* model, because the optimiser's
iteration count grows with the rung.

**Everything in `_data/` is gitignored except the reader outputs**, which are
negated in `_data/.gitignore` so a number quoted in the notes can be
re-derived from the repo alone. The fits themselves — 5.2 GB — exist only on
the cluster filesystem.

**Where things live.** Root `CLAUDE.md` (stable context and settled
decisions), `PROJECT_INDEX.md` (status, workstreams, decision log), `TODO.md`
(actionable layer), this file. Detail in `claude/`: `findings.md` (results,
every table's cells defined), `gotchas.md` (**read before running anything**),
`scripts.md`, `threads.md`, `references.md`, and `ipm-decision.md` (the
age-structure design decision, now closed).

