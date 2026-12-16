# plasmofit — malaria within-host dynamics — index

**Status as of 2026-12-16. The node restarted at 10:00 for an OS upgrade;
`TODO.md`'s first section is the post-upgrade checklist, and the item that
matters is verifying the compiled binaries before resubmitting anything.**

**THE MODEL IS ENTRY 85.** The starting age distribution's LOCATION varies
by TRIAL (13 groups), not by trial x cohort (27), chosen by the
cohort-level k-fold under a rule fixed before the array ran.

> **`cycle_length` 41.954 h, 95% interval 41.562-42.280, against Wockner et
> al.'s 38.8 h [38.3, 39.2].**

**Three things are in flight.** (i) SLURM 36113, the entry-85 recovery arm,
got 7 of 16 tasks done before the restart and resumes from the 59 chain
files on disk. (ii) A three-way cohort k-fold of entries 78, 85 and the
(mean, spread) rung is built, with its decision rules pre-registered, and
needs ~20 h. (iii) The rung itself, `start_dist` 6, is validated but not
fitted.

**Two results since 2026-12-13.** The `sd_start_m` sensitivity passed:
doubling the prior sd on the start location moves the mean start 0.071 h
and `cycle_length` 0.003 h, so the location is the data's. And signed
residuals show entry 85's oscillation AMPLITUDE is wrong by about +-14%
between trials (Cochran Q 41.53 on 12 df, p = 4.0e-5) -- real lack of fit,
but NOT attributable to the shared `start_beta`.

**What `start_dist` 5 is.** Package `bc71ddf`/`3e21293`: the Beta start on
[0, 24 h] keeps its old-age shape but its LOCATION becomes hierarchical
over a new grouping `grp_start`, and `start_alpha`'s lower bound of 1 is
dropped. That bound was the package's choice, not biology's -- Beta(a, b)
is U-shaped only when BOTH shapes are below 1 -- and it caps sd/mean rather
than bounding the mean. Freeing it needed `windowed_beta_starts()` fixed
first: below a = 1 its 5-point rule left compartment 1 2.2% light at
a = 0.7 and 23.6% at a = 0.3.

**The ladder, all four sharing entry 78's settings and differing only in
the start.** An entry number is the config's POSITION in
`_scripts/wockner-fit.R`'s `CONFIGS`. Cells: max R-hat over every monitored
quantity against the 1.05 gate; the summed PAIRED `elpd_loo` difference
from entry 78 over 1130 observations with its own standard error, positive
favouring the row; `cycle_length` the pooled scalar's posterior mean in
hours. All over 8000 draws from 8 chains, no mode selection.
`_data/read-83-85-2026-12-11.txt`.

| entry | config | start grouping | dof | traj | max R-hat | elpd vs 78 | `cycle_length` (h) |
|---|---|---|---|---|---|---|---|
| 78 | `pb_t0series_sd13_nc768` | `start_dist` 1, shapes flat on [1, 14] | 196 | 14 | 1.015 P | — | 41.358 |
| 83 | `pb_start1_sd13_nc768` | `start_dist` 5, pooled | 196 | 14 | 1.038 P | +5.41 (se 2.88) | 40.652 |
| **85** | `pb_start13_sd13_nc768` | `start_dist` 5, trial, 13 | 210 | 14 | 1.035 P | **+85.32 (se 13.26)** | **41.954** |
| 84 | `pb_start27_sd13_nc768` | `start_dist` 5, trial x cohort, 27 | 224 | 27 | 1.037 P | +103.57 (se 14.95) | 42.025 |

**Why entry 85 and not entry 84, which has the higher elpd.** PSIS-LOO puts
84 ahead by +18.24 (se 8.02), and it cannot be trusted to: each of 84's 27
start groups holds 14 to 61 observations, so leaving one out leaves 13 to
60 behind to pin that group's start and the 14 extra parameters cost almost
nothing. The cohort-level k-fold (SLURM 35792, entries 86-95) holds out a
WHOLE COHORT, so entry 85 must predict it from its trial-mates and entry 84
from the hyperprior. **The sign reverses: 84 - 85 = -30.81 (se 14.78) over
the 894 observations of the 22 cohorts in multi-cohort trials.** The rule
-- keep 85 unless 84 wins by more than 2 se -- was committed before the
array was submitted. Mefloquine's three cohorts carry -53.50 of that total
and the sign flips without them; that is recorded as a sensitivity, not
acted on. `claude/findings.md`, "The cohort-level k-fold: ENTRY 85 IS
KEPT".

**What the ladder also says.** Freeing `start_alpha` below 1 buys nothing
on its own (1.9 se): in the pooled rung 99.8% of draws sit below 1, but
with a per-group location only 5.5% (85) do, so the sub-1 shape was
standing in for the missing location. The spread is 86.5% between trials
and 13.5% between cohorts within a trial. **And `cycle_length` moves AWAY
from Wockner et al.'s 38.8 h**: the one rung that moves toward it is the
one that buys nothing.

**The open items** are scoring Wockner et al.'s method on the real data,
which is now the headline comparison, and an `sd_start_m` sensitivity on
entry 85. `TODO.md`.

**THE RECOVERY TEST is complete and written up** (`claude/findings.md`,
`claude/recovery-test-map.md`), and is no longer the live work.

**Entries 77 and 81 are dead ends as configured.** 77 (a per-cohort phase,
27 `unit_vector[2]` phases at `n_c` 768) was cancelled: it saturated
treedepth and projected 8-16 days against a 7-day walltime. 81 (`n_c`
1536) failed with 2 chains at the start family's uniform boundary. Read `claude/audit-2026-12-04.md` BEFORE
anything else: an independent agent re-derived the 2026-12-03/04 work and
four claims are retracted, including the recovery test's headline; four of
its code defects are now fixed and the rest are listed there.

**The `grp_t0` build is live and verified against the installed binary**
(package `c7764c8`, which also fixes the length-1 grouping bug). The
temporary `-t0` driver is folded back and deleted.

**2026-12-06: the `n_c` ladder is read. 768 and 1024 both converge and are
indistinguishable; 768 is cheaper and marginally better behaved.** An
earlier version of this line called 1024 "best-justified" because it "sits
inside Park et al.'s 450-1009" -- WRONG twice: Park's replicates imply 1009
and 450, so 1024 is just above the upper one and 768 is the midpoint. On
R-hat, `n_eff`, elpd, wall time and distance from the start's uniform
ceiling, 768 is equal or better. Entry 78 with only `n_c` changed, at
384 / 768 / 1024 / 1536: **both ends FAIL and both interior rungs PASS**,
at opposite boundaries of the Beta start family -- 384 puts one chain at
reversed shapes (late inoculum, 36.1 h) and 1536 puts two at uniform shapes
(46.9 h). Entry 80 passes at max R-hat 1.028 with zero divergences and
ties entry 78 on elpd (-0.9, se 1.0, which is saturation showing up exactly
where 2026-10-09 said it would). **Entry 78: cycle_length 41.358 h [41.095,
41.659], R 17.29. Entry 80: 41.474 h [41.210, 41.794], R 17.13.** Which to
prefer is open and the ncgap simulation arm (SLURM 35623) is what settles
it; see `claude/findings.md`.

**But `cycle_length` does NOT saturate: it rises monotonically with the
mesh** -- 41.053, 41.358, 41.474, 41.577 -- linearly in 1/sqrt(`n_c`)
(R^2 0.9988), extrapolating to **42.11 h** at an infinitely fine mesh. So
refining the mesh moves the estimate AWAY from Wockner et al.'s 38.8 h.
The mechanism is the settled total-spread trade-off, now confirmed to
**1.22%** across the rungs at `n_c` >= 768 while the initial share of the
variance goes from 36% to 82%. `claude/findings.md`, "The `n_c` ladder, all
four rungs".

**2026-12-05: the whole gain is the PER-SERIES INOCULUM, and nothing else
in entry 75 is buying anything.** Entry 79 (entry 71 with the per-series
inoculum and NOTHING else, `n_c` 384) indicates +204.3 elpd (se 21.9) over
entry 71 on its 7 good-mode chains -- more than entry 75's +198.1 over the
same baseline -- while `n_c` 768 plus a pooled `R` are worth -6.3 (se 4.2)
and the error grouping nothing beyond trial level. Entry 79 FAILS the gate
on one stuck chain in a mirror mode of the start (`start_alpha` 13.06
against the good mode's 1.13), so that is indicative and a reseed would
settle it. It ran in **0.91 h**: if it holds, this family becomes one-hour
fits at `n_c` 384. **Entry 78** (entry 75 with 13 TRIAL error groups) PASSES
at max R-hat 1.015 with zero divergences and ties entry 75 at -5.7 elpd
(se 6.6) with 14 fewer parameters; the trial x cohort split estimates
almost nothing (within-trial spread 0.056 against a posterior sd of 0.053).
`claude/findings.md`, "Entries 78 and 79".

**Entry 75** (`pb_t0series_sd27_nc768`) was the best model as of 12-03: one
`R`, one `cycle_length`, a shared Beta start on [0, 24 h], `n_c` 768, and a
per-SERIES hierarchical `log10_total0`. It passes at max R-hat 1.026 with
zero divergences and beats entry 63 by **+154.7 elpd (se 26.7)**, the first
decisive gain in this project. **cycle_length 41.242 h [40.990, 41.523],
R 17.51 [16.01, 19.09].** Why it wins: 71.5% of the inoculum variation is
WITHIN `grp_init` units (64.6% after removing per-series estimation noise,
of which 55.0% of the corrected total is within COHORT, so the per-series
resolution is real; `_scripts/series-level-decomp.R`, 2026-12-04), which no earlier model could represent, and the
measurement error falls from 0.522 to 0.424 as a result.

**Four fits since then all FAIL the gate** and none is a posterior: 73
(entry 63 pooled, 1.093, on the circular `phase_vec`), 74 (entry 54 pooled,
1.596, on `b_off_vec`), 76 (one `sd_iRBC`, 15.474) and its pre-registered
reseed (23.905, worse). Pooling the cycle length appears to cost only 5-9
elpd against the shared start's 43-53, but both pooled fits fail so that is
a direction, not a result.

**Every converged model is still 2.0-3.0 h above Wockner et al.'s 38.8 h,
and the recovery test does not explain the gap.** At the generator's own
fitted inoculum the sine-wave method's bias is -0.07 h, so Wockner's 38.8
implies a truth near 38.9 h -- which makes the discrepancy with our 41.2 h
larger, not smaller. No `cycle_length` number is final.

**What is settled since 2026-11-19.** The window question is closed: among
converged fits, widening the shared start from 13 h to 18 h buys 9.5 elpd
(se 4.4) and nothing is bought past 18 h, while the implied sd of the
starting ages holds at 3.2-3.7 h however wide the window gets. The
shared-start family with a PER-TRIAL `cycle_length` is exhausted -- all five
ladder rungs (64-68) fail the gate, always on `cycle_length[j]`, and the
pre-registered reseed of entry 67 reproduced the failure exactly (7 of 8
chains good, one at a bound). Pooling `cycle_length` removes that mode by
construction: entries 69-72 all PASS at max R-hat 1.001-1.002 with ZERO
divergences in 1.4-2.0 h, the first shared windowed start to converge.

**But pooling costs prediction.** The best pooled fit is 43.2 elpd (se 11.8)
worse than entry 63, which is 3.7 standard errors and a real separation.
That deficit is NOT yet attributable: entries 69-72 differ from entry 63 in
two ways at once, pooled cycle length AND a shared rather than per-unit
start. Entries 73-74 isolate it.

**No `cycle_length` number is final**, and every converged model still sits
2.0-3.0 h above Wockner et al.'s 38.8 h -- the comparison the project GOAL
requires and the one still never done.

**Age structure: answered.** The data constrain only the total stage spread at
the end of the window, not its split between initial synchrony and accumulated
desynchronisation. That closes the IPM question (do not build it) and explains
why `b_shape` is unidentified. The convolution forward map was added and
removed (slower, less accurate).

**Real-data cycle length, current candidates** (means over 13 trials):
- ML profile, no priors: stable at **40.93–41.15 h once `n_c` >= 384**.
- `n_c` 192, `b_shape` pinned at 400: **41.20 h** (SLURM 30525), 5.8% divergences.
- `n_c` 384: only `b_shape` pinned at 15 (**41.34 h**, passes the gate in 1 of
  5 runs) and `b_shape` estimated (**41.82 h**, 2 of 4 runs) converge; every pin
  from 50 up fails. MMV048_PIB has two likelihood peaks (38.5 and 43.0 h) at
  pin 15.

**Bias simulations.**
- First study (2026-10-15 to 20): 9 of 48 cells readable; fitting `n_c` 384
  instead of 192 shortens `cycle_length` by 0.55 h on average (12 of 12 paired
  replicates). `reports/simstudy-2026-10-21.html`.
- Single-unit studies (2026-10-22 to 26; MMV048_PIB alone, 1440 fits): biased
  long in every cell (+0.4 to +4.3 h). The production `cycle_length` prior's
  48 h centre is the largest source; with the prior centred at the truth a
  long residual of +0.4 to +1.8 h remains, more when `b_shape` is estimated or
  the true `n_c` is 1024. One unit without the hierarchy, so not a correction
  for the full model. `reports/unitsim-2026-10-26.html`; `claude/findings.md`,
  "Single-unit follow-ups".
- Full-model second study (`_scripts/simstudy2.R`): built, **on hold until
  Lucas says to run it**.

**Runtime.** Always the pinned layout: one chain per L3 cache group (12x
faster for the production fit; two chains per group cut throughput 27%).

**Open decisions** (`TODO.md`): where to centre the `cycle_length` prior
(`cl_prior_center`), which cycle-length number to report and with what
qualifications, and whether to run the full-model study.

## The question

How long is the asexual blood-stage replication cycle of *P. falciparum* in
human volunteer infection studies, and — the part that has taken the work —
how much of any estimate is an artefact of modelling choices nobody checked?

The raw estimate has moved between 38.7 h and 45.5 h across settings that were
chosen for numerical convenience or left at defaults. Establishing which
number to believe, and with what qualifications, is the deliverable.

## Approach

A hierarchical Bayesian ODE model (Stan, via the `plasmofit` package) of
stage-structured parasite dynamics. Parasites advance through `n_c` sequential
exponential compartments, so transit over one cycle is Erlang; late stages
sequester and leave circulation, and only circulating parasites are observed
as iRBC/mL. Four model variants differ in what is pooled across trials
(`no_pool`, `pooled_R`, `pooled_cl`, `pooled_both`).

Two instruments run alongside the real-data fits:

1. **A schedule simulation** that generates data from the fitted model and
   refits, measuring estimator bias against a known truth. This is what showed
   the +1.97 h cycle-length bias and attributed it.
2. **Deterministic forward-map tests**, noiseless and prior-free, which
   isolate what is built into the model's arithmetic from what comes from
   estimation.

Model comparison is by PSIS-LOO on observations, with held-out elpd where a
mask is appropriate. The convergence gate is max R-hat < 1.05.

## Current state

| Workstream | State | Next |
|---|---|---|
| Cycle-length bias attribution | **Attributed** to `b_shape` (−0.92 h of +1.97 h); `fix_bshape` stands at n_pair = 1 | Simulation study read 2026-10-20: 9 of 48 cells readable, biases −0.60 to +1.19 h; fitting `n_c` 384 instead of 192 shortens `cycle_length` in 12 of 12 paired replicates (mean −0.55 h); the misspecified gen 384 / fit 192 cells are unreadable. Reported as it stands, no second stage (Lucas, 2026-10-21): `reports/simstudy-2026-10-21.html`. **Single-unit studies (2026-10-22 to 26):** in MMV048_PIB alone every cell is biased long; the `cycle_length` prior's 48 h centre is the largest source, and +0.4 to +1.8 h remains with the prior at the truth (`reports/unitsim-2026-10-26.html`) |
| Production `n_c` ladder | **One rung converged** (30525, `n_c` = 192, 41.20 h, max R-hat 1.043) at 5.8% divergences | Entry 40 failed twice (29635; reseed 30829, 2026-10-10, general mixing failure, 34% treedepth saturation). `n_c` = 384 ladder partly read: only pin 15 and free converge (41.34, 41.82 h). 42 and 49–53 cancelled. Pinned driver 12x faster (30856) and adopted; its refit of pin 15 failed the gate via a second region for MMV048_PIB. **SLURM 30858**: pin 15 passes the gate in 1 of 5 runs (failures in four different trials; two regions ~3 h apart in both MMV048 trials); pooled over 5 runs the mean over trials spans only 41.29–41.41 h. **Profile (30869, 2026-10-14):** MMV048_PIB at pin 15 has two likelihood peaks, 38.5 and 43.0 h, within 0.65 ll units; MMV048_PartB's free profile is flat over 38.5–43.5 h. **Free seeds (30858, 2026-10-15):** 2 of 4 runs pass, giving 41.82 and 41.79 h; both failures have one chain at higher `lp__`. **Simulation study of `cycle_length` bias running** (SLURM 30875, 2026-10-15; `TODO.md`) |
| `n_c` as a biological assumption | **Resolved**: 96 and 192 are wrong, and `cycle_length` is stable at 40.93–41.15 h once `n_c` >= 384. The `b_shape`/rung trade-off is the mechanism (Spearman −1.00 in 14/14 units) | Second production rung at `b_shape` 400 failed twice; the 400 pin was chosen at `n_c` = 96 and may not carry to 384 |
| Decay law (√ vs linear) | **Indecisive, and now explained**: the total spread is nearly fixed across rungs, so its growth law is barely constrained | Closed |
| Age-structure rewrite (IPM) | **Closed — do not build it.** Both profiles saturate, so an IPM returns `sigma_d` at a boundary rather than a rate | Nothing |
| Forward map | **Closed.** The convolution was added to the package and removed again (`bba580f`): slower and less accurate than the Erlang-window series at every usable `n_c` | Nothing; do not re-open without new evidence |
| Hierarchy / model comparison | **Closed** — no robust evidence either way | Nothing unless a design argument changes |
| Per-individual initial density | **Scoped**, not estimable as a free effect | Blocked on subject weights |
| Package | Pushed, `8dde0c1`; generated bindings now match the Stan sources | — |

## Key links

- Package repo: `github.com/lucasnell/plasmofit` (`/home2/lan68/plasmofit/plasmofit`)
- Analysis repo: `github.com/lucasnell/plasmofit-test` (this folder)
- Data: `_data/wockner-cleaned.csv`
- Results in full: `claude/findings.md`
- Shareable account of the cycle-length bias (2026-10-18):
  `reports/cycle-length-bias-2026-10-18.md` (markdown for Google Docs
  import) and `.html`, published privately at
  https://claude.ai/artifact/4z8jeubKob6e341xXayFcK (version 2, rewritten
  2026-10-19 for collaborators who know the model but not this project; the
  markdown is the earlier internal-audience version). Editable version
  (Claude Docs, private, same content plus a chart): "Why the model's
  cycle-length estimates are biased",
  https://claude.ai/artifact/7oqaSakURUpyJjDGjyjwg5 (2026-10-19). Edits
  made there are not mirrored in the repo files
- Simulation study report (2026-10-21, for Lucas, statistics explained):
  `reports/simstudy-2026-10-21.html`, published privately at
  https://claude.ai/artifact/7seQba92rjtufpQgHxWn3H
- **The recovery test, which is the live work: `claude/recovery-test-map.md`**
  — arm names, every script in both repos, naming tokens, and the caveats
- Age-structure design decision and the validated prototype: `claude/ipm-decision.md`
- Prior art on the same confound: Greischar & Childs (2023) *Trends
  Parasitol* 39(8). PDFs at the repo root as `mmcm.pdf` / `mmc1.pdf`,
  **untracked** (published, and this repo is public), so a clone will not
  have them. Summary in `claude/references.md`.

## Decision log

Append-only. Supersede a line with a new one rather than editing it.

| Date | Decision | Why |
|---|---|---|
| 2026-09-24 | Relax the `log10_total0` prior to sd 1 | `normal(1, 0.25)` is misspecified; relaxing gains 104.7 elpd (se 12.8) and moves `R` into the range burst size implies |
| 2026-09-24 | Drop the inoculum anchor as a route to `R` | It adds nothing over simply widening the prior (2.13 ± 2.91); `R` is not identified by these data |
| 2026-10-01 | Fix `b_shape` rather than estimate it | +28 to +36 elpd at every rung, 10–12 standard errors |
| 2026-10-02 | Pin `b_shape` at 400 | The ladder plateaus there; `cycle_length` is flat from 250 upward |
| 2026-10-02 | Report any cycle length with the `b_shape` ladder | The estimate is conditional on the pin: 44.0 h at 50, 43.6 h at 250 |
| 2026-10-04 | Withdraw the claim that the hierarchy earns its keep | Design A is mask-dependent; the signal sat on training-set points |
| 2026-10-04 | Masks use `rank(time)`, never `arrange()` | Reordering rows changes derived group factor levels and invalidates comparison with every earlier fit |
| 2026-10-05 | Close the horizon ladder as flat | Its one signal came from a fit that failed to converge; reseeded, no rung reaches \|z\| = 2 |
| 2026-10-05 | Park SBC | It was the branch for `fix_bshape` returning near zero, which it did not; it checks code that has not changed |
| 2026-10-06 | Do not reseed `fix_bshape` a third time | Two seeds reproduced the same biases and both stalled just above the gate; pre-registered stopping rule |
| 2026-10-06 | Treat `n_c` as a biological assumption, not a numerical setting | 96 predicts 71.8 elpd worse than 192, and `max_rel_diff` of 8e−13 rules out an arithmetic cause |
| 2026-10-07 | Gate any IPM rewrite on the decay-law test | A 1-D IPM with a Gaussian kernel reproduces the √ law it would replace, so the law must be settled first |
| 2026-10-07 | Hold all cycle-length numbers until the production `n_c` ladder converges | The failed run leaves open whether the effect survives a pinned `b_shape` |
| 2026-10-08 | Do not treat the √ decay law as established | 29684 could not distinguish it from linear: at the predicted sigma = 0.033 a linear component buys at most +0.396 and typically +0.0000 log-likelihood units over 1130 observations |
| 2026-10-08 | A nested model scoring worse counts as optimiser failure, not evidence | B contains A at sigma = 0, so six negative `d_ll` values are impossible as evidence; their worst, 0.521, is the noise floor |
| 2026-10-08 | Settle the IPM question on the Erlang variance floor, not on the decay law | Transit CV is `1/√n_c` and Erlang is the minimum-variance case at fixed stage count, so the only thing a chain cannot do is go below that floor |
| 2026-10-08 | Reseed entry 39, not entry 41 | 41-42 already carry `adapt_delta` 0.95 and `max_treedepth` 12, so a reseed-only run means 39; earlier notes said 41 and were wrong |
| 2026-10-08 | Never take more than half the node | `cbsugreischar` is one shared node (256 CPUs, 1,031,340 MB); arrays that would exceed 128 CPUs or 515,670 MB get `--array=1-N%M`. Rule and the formula for M are in `CLAUDE.md` |
| 2026-10-08 | Judge the dispersion profile on whether it is bounded in the fine direction, not on an interior maximum | A saturating profile never has an interior maximum, and saturation means the data do not exclude zero dispersion — which argues against an IPM rather than for it |
| 2026-10-08 | The exact chain is a convolution, not only a matrix exponential | In absolute developmental age, transport is pure-birth, growth and sequestration are weights; reproduces `mat_exp_series` to 1e-12 and runs 38x faster at `n_c` = 384, so cost is no longer a reason to rewrite |
| 2026-10-08 | An IPM is a different model, not a reparameterisation | The stage at time t is exactly Poisson, a lattice distribution; any continuous kernel differs in the tails, worth 0.06 log10 units at the deepest trough and growing with `n_c` |
| 2026-10-08 | Keep 30527 running although 30576 supersedes it | 30527 is the production `mat_exp_series` path and the convolution's cross-check; if the two ever disagree, believe `mat_exp_series` |
| 2026-10-09 | Do not build the IPM | Both profiles saturate, so the data put an upper bound on dispersion and no lower bound; `sigma_d` would come back at a boundary rather than as a measured rate |
| 2026-10-09 | The data constrain only the TOTAL stage spread | Accumulated spread varies 2.0–4.4x across rungs while the total varies 12.7–23.8%; `b_shape` falls monotonically with the rung in 14 of 14 units |
| 2026-10-09 | Arbitrate optimiser disagreements by the higher log-likelihood | Two-start `mat_exp_series` said TURNS OVER, eight-start convolution said SATURATES; forward maps agree to 1e-11 and the two-start path was 4.10 units short at `n_c` = 768 |
| 2026-10-09 | Keep the Erlang-window series; remove the convolution | Measured through `grad_log_prob` on the real data it is 5x slower at `n_c` = 96 and 2.8x at 768, and less accurate at high `n_c`; the 394x figure was against `mat_exp_series`, which the likelihood never calls |
| 2026-10-09 | Benchmark through the interface production uses | Two cost claims this session were wrong from measuring the wrong function: the 394x speedup, and ~540 h for an `n_c` = 768 fit that is really ~3 days |
| 2026-10-10 | Run the tuned retry of entry 40 AND a `b_shape` ladder at `n_c` = 384 (SLURM 30830) | Entry 40's reseed failed by general mixing failure, not one stuck chain, with 34% treedepth saturation; the 400 pin was chosen at `n_c` = 96 and `b_shape` falls as `n_c` rises, so the pin itself is in question at 384 |
| 2026-10-13 | Do not read an elpd plateau at `n_c` = 384 from the default-settings ladder | Only pin 15 and free converged; every pin from 50 up failed the gate, so there is no ladder of converged rungs to plateau |
| 2026-10-13 | Cancel 30837 (49–53) | Projected 250–370 h against a 168 h walltime, and 49 duplicated converged entry 43 |
| 2026-10-13 | Treat fit runtime as a layout problem before a model problem | Same model ran 89–345 ms per gradient by node load; benchmark: sharing an L3 group halves speed, best layout ~16 ms against 83 ms in production |
| 2026-10-13 | Cancel entry 42 | Projected ~180 h against a 168 h walltime; a timed-out task writes nothing |
| 2026-10-13 | Run chains as separate pinned processes, one per L3 cache group | Thread count follows the CPUs a process may use, and only pinning sets it; benchmark puts this layout at ~16 ms per gradient against 83 ms |
| 2026-10-13 | Adopt the pinned driver for all fits | Refit entry 43 in 3.2 h against 38.5 h with `log_prob` unchanged by layout; posterior agreed in every trial apart from a region the original never visited |
| 2026-10-13 | Probe MMV048_PIB's second region with three more seeds each of pin 15 and free | One of eight pin-15 chains found a region ~3 h lower at equal `lp__`; at ~3-13 h per fit, seeds are now cheap enough to measure how often |
| 2026-10-15 | Run the simulation study of `cycle_length` bias: 2 truths × `n_c` 2x2 {192, 384} × true `b_shape` ×{0.5, 1, 3} × {estimated under the wide prior, fixed at truth} × 5 reps, 8 chains, simulations only | Measure the bias at production settings, never measured at `n_c` 384 or with `b_shape` fixed; Lucas chose the design, no pilot, and a 75% node allowance for this study only |
| 2026-10-18 | Cancel every remaining fixed-`b_shape` `n_c` 384 chain task (reps 3-5) | 23 of 24 such fits failed the gate in reps 1-2, 20 severely, even at the true value; they were the slowest tasks (median 18 h) and their bias could not become readable |
| 2026-10-18 | Move the simulation study's remaining fit `n_c` 384 chains (192 pending, 16 just started) to the pinned layout; always pin from now on | Packed single-threaded chains ran at ~260 ms per gradient against 28 ms pinned; most of a 13 h chain was layout (`findings.md`, "Where the simulation study's time goes"). Lucas, 2026-10-18 |
| 2026-10-21 | Report the simulation study as it stands; no 1000-draw second stage | 39 of 48 cells unreadable, but a refit would take ~3.7-7 days at the half-node budget, and refitting only the failures gives them a second try the passing fits do not get. Lucas |
| 2026-10-21 | Second simulation work: one truth (posterior means of `np_wide_total0_nc384_t`), generate at `n_c` 384 and 1024, always fit at 384, `b_shape` prior lognormal(2, 0.5), one fitting procedure (that real-data fit's) | Fewer fits, each sampled to converge; the ML profile puts the best rung at 1024 (2-unit interval {512, 1024}), so the plausible misspecification is a true `n_c` above the fit's. Lucas |
| 2026-10-21 | Run a single-unit study first (`_scripts/unitsim.R`); the full-model study (`_scripts/simstudy2.R`) is on hold and runs only on Lucas's explicit say-so | If the concern is structural bias, start with the smallest problem that has it: one trajectory, no hierarchy, cheap enough for many replicates. Lucas |
| 2026-10-21 | Single-unit study: the shortest-window unit (MMV048_PIB.1800) and the longest (Mefloquine.1800); `b_shape` both estimated and fixed at truth, the fixed arm's sampler settings to be chosen from a convergence probe | Units chosen on design alone; the fixed arm tests whether the full model's fixed-`b_shape` failures (1 of 25 passed) occur within one trajectory. Lucas |
| 2026-10-21 | Single-unit study: n = 60 replicates per cell, fixed in advance; benchmark two chains per L3 group rather than change the package's threading | At 5-15 min per chain cost no longer binds, so n is set for precision (se ~0.25 h if replicate sd ~2 h). Lucas |
| 2026-10-22 | Single-unit study: fixed `b_shape` arm at 2000 warmup + 2000 draws for every fit, estimated arm at production length; no retries; a cell readable at >= 45 of 60 passing; refit replicate 1 | The fixed arm passed 3 of 4 probe fits at production length, the failure marginal; one setting per arm, chosen before the study, avoids giving failures a second try. Lucas |
| 2026-10-22 | Benchmark two chains per L3 group against one before the study; Lucas decides the layout from the numbers | Single-unit fits keep 2 of 4 pinned cores busy; a package change to thread over time points was weighed and not chosen. Lucas |
| 2026-10-22 | Single-unit study redesigned: one unit (MMV048_PIB.1800), one truth, its real schedule (to 168 h) against the same six series extended to 192 h | The two real units differed in series count (6 vs 22), start times, cohorts, and truth, not only window; in the real data every series ends at 168 or 192 h, and Mefloquine's 216 h was one series. Lucas |
| 2026-10-22 | Keep one chain per L3 group for the single-unit study; submit it (SLURM 32423) | Two chains per group cut throughput 27% in the benchmark. Lucas |
| 2026-10-23 | Single-unit follow-ups: refit all 480 datasets with the `cycle_length` prior centred at the truth (SLURM 32426); then a less synchronous truth (only `b_shape` lowered), production prior, all cells | The main study's 168 h / estimated posterior sat near the production prior (centred 48 h); these separate the prior's location from the likelihood, and test whether the `b_shape` and `n_c` costs depend on synchrony. Lucas |
| 2026-10-18 | Correct the `n_c` elpd figure: 96 is 68.6 (se 9.7) behind 192 and 71.8 (se 13.2) behind 384 | The 2026-10-06 row and `CLAUDE.md` gave 71.8 against 192; recomputed from the saved LOO objects (`_scripts/nc-ladder-loo.R`, `_data/nc-ladder-loo-2026-10-18.txt`). The conclusion is unchanged |
| 2026-10-19 | Correct the `log10_total0` elpd figure: widening the prior alone gains 102.6 (se 10.7) | The 2026-09-24 row and `CLAUDE.md` gave 104.7 (se 12.8), which is the inoculum-anchored prior's gain; recomputed from the saved LOO objects (`_scripts/total0-prior-loo.R`, `_data/total0-prior-loo-2026-10-19.txt`). The conclusion is unchanged |
| 2026-12-11 | Pre-register the 84-vs-85 rule before submitting SLURM 35792: keep entry 85 unless entry 84 beats it by more than 2 se of the paired difference on the 22 discriminating cohorts under the `kfc` mask | PSIS-LOO cannot answer it -- each of 84's 27 start groups keeps 14 to 61 observations when one is dropped, so the finer grouping is nearly free. Entry 85 is the default on parsimony: 210 parameters against 224, 13 trajectories against 27, 3.84 h against 8.81 h. Lucas: "use your decision rule" |
| 2026-12-13 | **Keep ENTRY 85: the start location varies by TRIAL, 13 groups, not by trial x cohort** | SLURM 35792, 10 of 10 folds pass the gate with zero divergences. Held out a whole cohort, 84 - 85 = -30.81 (se 14.78) over 894 observations -- the OPPOSITE sign to PSIS-LOO's +18.24 (se 8.02). Mefloquine carries -53.50 of it and the sign flips without that trial; recorded as a sensitivity, not acted on, since the statistic was fixed in advance. `kfa` not run, per the rule |
