# Scripts, configs, file naming, and running on the cluster

*Detail file. Orientation and settled decisions are in the repo-root
`CLAUDE.md`; current status in `PROJECT_INDEX.md`; live work in `TODO.md`;
the last session in `handoff.md`. (These four replaced `claude/CLAUDE.md`
as the top layer on 2026-10-07.)*

## The scripts

Four, after consolidating seven (commit `0538cd2`), plus two added for the
cycle-length hierarchy comparison and four for the schedule-bias simulation
(both below).

| script | runs where | does what |
|---|---|---|
| `wockner-read.R` | local | builds `_data/wockner-cleaned.csv` from the Wockner supplementary `.docx`/`.xlsx` (needs the files in `~/Box/`) |
| `wockner-fit.R` | cluster | fits the Wockner data, one config per SLURM array task |
| `wockner-fit-analyze.R` | local | reads the saved fits and reports diagnostics and `loo` |
| `wockner-fit-kfold.R` | cluster | leave-one-trial-out stability check, one (model, trial) fold per SLURM array task |
| `wockner-kfold-analyze.R` | local | reads the saved kfold summaries and reports fold-to-fold stability |
| `simstudy.R` | cluster | 2026-10-15 simulation study of `cycle_length` bias (48 cells × 5 reps); modes `chain` (one chain per array task), `merge` (fits plus one-row summaries), `check` (no sampling); design and reading rule in its header. Outputs in `_data/simstudy/`: `chain-<name>-c<k>.rds`, `fit-<name>.rds`, `sum-<name>.rds`; `smoke-*` files are the 20-iteration smoke test |
| `simstudy.sh` / `simstudy-merge.sh` | cluster | the 1920-task chain array (runs the frozen copy `_data/simstudy/simstudy-run.R`) and the merge-plus-read job |
| `simstudy-read.R` | cluster | applies the study's reading rule to the summaries; `SIMSTUDY_SUMGLOB` points it elsewhere. Per-cell ranges were NA before the 2026-10-20 fix; use `_data/simstudy-read-2026-10-20-v2.txt` |
| `simstudy-health.R` | cluster | descriptive breakdown of gate failures by method and fit `n_c` (bins chosen after the data; not part of the reading rule) |
| `simstudy-eta.R` | cluster | replays the remaining chain queue through 96 slots with run times resampled from completed chains, to estimate the finish. **Stale after the 2026-10-18 relayout** (48 slots plus pinned workers); do not rerun as is |
| `simstudy-cost.R` | cluster | splits the study's fit `n_c` 384 / 192 chain-time ratio into gradients (`n_leapfrog`) and ms per gradient, from the merged fits |
| `simstudy-pinned.sh` | cluster | pinned-layout workers: one job's physical cores split into workers (whole L3 groups first), each running chain tasks from a list, claimed by `mkdir` locks; generalised 2026-10-21/22, see the later row |
| `simstudy-pinned-speed.R` | cluster | per-chain gradients, ms per gradient, and hours for fit `n_c` 384 chains, pinned against packed, from the chain files; crude end projection for the pinned queue |
| `simstudy-relayout.sh` | cluster | one-off 2026-10-18: moves the pending fit `n_c` 384 tasks from 30875 into two pinned jobs within the 192-CPU allowance and extends 30876's dependency |
| `wockner-pooling-offset.R` | local | decomposes the no_pool / pooled_cl cycle-length gap from the saved fits |
| `wockner-cl-clustering.R` | local | tests whether the per-trial cycle_length clustering is real |
| `test-archer-fit.R` | local | simulates from known parameters, fits, checks recovery |
| `wockner-schedule-sim.R` | cluster | simulates all 13 trials from one true `cycle_length` at the real observation times, one (prior arm, replicate) per SLURM array task |
| `wockner-schedule-sim.sh` | cluster | sbatch wrapper for the above, `--array=1-6` |
| `wockner-fit.sh` | cluster | sbatch wrapper for `wockner-fit.R`; runs with the working directory set to `_data/`, so outputs land beside the other saved fits |
| `wockner-schedule-sim-analyze.R` | cluster | pools the simulation replicates and compares them against the real fit |
| `wockner-schedule-sim-check.R` | cluster | `run_check = 1` cross-check that the simulator and the likelihood share a forward model |
| `wockner-schedule-bias-profile.R` | cluster | maximum-likelihood `cycle_length` at the real schedules, per trial and pooled -- no prior, no hierarchy, no MCMC |
| `wockner-schedule-sim-mode.R` | cluster | posterior mean vs mode of the population `cycle_length` in the saved simulation fits |
| `wockner-ridge.R` | cluster | posterior correlations and prior-vs-posterior in the real fit; tests whether the simulation's weak identification is real |
| `wockner-inoc-prior.R` | cluster | compares fitted `log10_total0` against `log10(inoculum / 5000 mL)`; sizes the offset the anchored prior has to absorb |
| `wockner-anchor-regression.R` | cluster | checks that `total0_anchor = 0` targets the same posterior as the pre-anchor code |
| `wockner-sim-information.R` | cluster | compares the information the simulated and real designs carry about the oscillation, post-hoc |
| `wockner-anchor-check.R` | cluster | reads the anchored fit against its predictions, against the unanchored fit, and against the widened-prior control |
| `wockner-prior-panel.R` | cluster | reads threads 2 and 3 off the eight-fit real-data panel: sampler health, posterior means, `loo`, and the paired prior and pooling contrasts |
| `wockner-ppc-trend.R` (`.sh`) | cluster | option 1: posterior predictive check on the within-series trend statistic, over the four fits spanning the `b_shape` contrast. Post-hoc on saved fits, no refitting, but slow -- 200 draws x 177 series x 4 fits |
| `wockner-bshape-ladder.R` | cluster | reads the pinned-`b_shape` rungs against the free-`b_shape` fit: sampler health, posterior means with the implied starting-stage age range, and paired `loo` against two references |
| `wockner-schedule-sim-bounds.sh` | cluster | thread 2's bound-geometry arms, `cl_move` and `cl_wide_move`, tasks 36-38 and 41-43 |
| `bshape-upper-range.R` | cluster | converts `b_shape` to a starting-stage age range and checks the real posterior against the `max_shape` bound |
| `schedsim-truthfit-check.R` | cluster | reads the `SCHEDSIM_TRUTH_FIT` replicates one at a time against the same arm's `pooled_cl`-truth replicates, so `b_shape` recovery at two truths can be read side by side under identical priors |
| `wockner-schedule-sim-truth.sh` | cluster | option 2: submits `wockner-schedule-sim.R` with `SCHEDSIM_TRUTH_FIT=pl_wide_both`, so the truth has `b_shape` ~ 65 and `cycle_length` 43.7361 h. Tasks 31-33 |
| `panel-bshape-spread.R` | anywhere | reads `_data/wock-prior-panel.rds` only (87 KB, no fits): posterior sd and CV of `b_shape` against its prior's CV, and the within-fit posterior sd of `cycle_length`; seconds to run |
| `_data/panel-watch.sh` | *deleted* | scaffolding, in history at `071cd34`: waits for a SLURM array to drain, logs exit states and which fits landed, then runs the analysis. Run under `setsid` it survives a cleared session or a dropped SSH -- worth copying when arming a long run |
| `simstudy2.R` | cluster | second full-model simulation study (2026-10-21; ON HOLD): one truth, gen `n_c` 384/1024, fit 384 as `np_wide_total0_nc384_t`; modes check/chain/merge; design and reading rule in its header |
| `simstudy2-cost.R` | cluster | cost per chain of the estimated-`b_shape` fit at `n_c` 384 from saved chains (real-data pinned, pin 15, old simulated); output `_data/simstudy2-cost-<date>.txt` |
| `unitsim.R` | cluster | single-unit simulation study (2026-10-21 to 27): MMV048_PIB.1800 alone, fitted with `pooled_both` at `n_c` 384; schedules to 168 or 192 h; design and reading rule in its header. Tokens `w<168|192>-g<gen_nc>-<est|fix>-rep<r>[-bslow|-bconst][-pin<x2|half|match>][-f<288|512>][-ptruth|-pwide]-c<k>` (`-bslow`: `b_shape` 5.86 truth; `-bconst`: gen 1024 with `b_shape` not mapped, 20.10; `-pin<x2|half|match>` and `-f<288|512>`: fixed-pin grid; `-ptruth`: prior centred at the truth; `-pwide`: production centre, `sd_logit_cl` 1.49 = 2.99 h); modes check/tasks/chain/merge; `UNITSIM_DIR` default `_data/unitsim/study/`. Earlier `u<unit>-...` tokens (probes, benchmark) belong to the frozen copies `_data/unitsim/unitsim-run{,-2,-3}.R`; the study arms ran `-run-4`, `-run-5`, `-run-6`, `-run-7`, `-run-8` **2026-12-05:** the token regex takes `-f768` and a nonstandard fit `n_c` is allowed at gen 1024 as well as gen 384, for the `ncgap` arm (`UNITSIM_TASKS=ncgap`): gen 1024 fitted at 512 and 768, `b_shape` fixed at the truth, truth-centred prior, both windows, 60 reps. A nonstandard PIN is still gen 384 only. |
| `simstudy-pinned.sh` | cluster | pinned-layout workers for any study: `SIMSTUDY_DIR` (claims, logs), `SIMSTUDY_RUN` (frozen script), `SIMSTUDY_CORES_PER_WORKER` (1, 2, or 4; default 4, the always-pin layout), defaults the first simulation study's; list lines may be tokens |
| `unitsim-read.R` | cluster | the single-unit study's reader, implementing the reading rule in `unitsim.R`'s header: per cell by truth set, prior, window, gen `n_c`, and method: pass counts and failure bins, mean and se of bias over passing fits, 80% coverage, posterior against prior; paired contrasts w192 - w168, est - fix, gen 1024 - 384, truth-centred - production prior, wide - production prior, low-synchrony - main truth, unmapped `b_shape` gen 1024 - main gen 384 and - main gen 1024; per-fit and per-chain detail for probes (`UNITSIM_DIR=_data/unitsim`) or with `UNITSIM_DETAIL=1` |
| `unitsim-flatprior-shapes.R` | anywhere | planning aid (2026-10-26): how close a mean-0 logit-normal `cycle_length` prior comes to uniform on [35, 50] h for several `sd_logit_cl` |
| `unitsim-diag.R` | cluster | single-unit fits: recomputes `log_lik` from saved draws (`rstan::gqs`), PSIS-LOO per fit, Savage-Dickey and importance-weighted Bayes factors; paired fix − est and truth-centred − production prior comparisons against the bias. Modes `UNITSIM_DIAG` = check / compute / read; per-fit `diag-<fit>.rds` in `_data/unitsim/study/` |
| `unitsim-pinplan.R` | anywhere | planning aid (2026-10-27) for a fixed-`b_shape` grid: the `b_shape` a fit at each `n_c` needs to match the truth's total stage spread, initial spread of candidate pins, and fixed-fit chain hours |
| `ring-stage-window.R` | cluster | how long the 3D7 ring stage is, from Smith et al.'s fitted transition phase and from Llinas et al.'s Figure 1 read off by pixel classification; converts both to the inoculum's age window at each cycle length |
| `read-ladder-goodmode.R` | login | the ladder's PSIS-LOO and R-hat recomputed on the GOOD-MODE CHAINS ONLY, using the criterion fixed in `read-entry6263.R` before any of these fits existed. A DIAGNOSTIC: conditioning on a mode is not the model's elpd. Excludes entry 54 from the subsetting, since that criterion mislabels its four chains. Output `_data/read-ladder-goodmode-<date>.txt` |
| `read-ladder.R` | login | reads whichever rungs of the window-width ladder (entries 64-68) have finished, beside entries 54 and 63: the gate, whether the posterior shapes still sit against the window's ceiling, cycle_length, and PSIS-LOO among the PASSING fits only. Rerunnable as the array drains; output `_data/read-ladder-<date>.txt` |
| `window-trajectory.R` | login | deterministic, noiseless: what WIDENING the inoculum window does to the circulating iRBC trajectory, in three families that each change one thing (A wider start at fixed centre, B same width at a later centre, C both). Fixed parameters from entry 63. Uses `ew_poly_series_win` and cross-checks it against `mat_exp_series`; peaks refined sub-grid as `nc-period-check.R` does. Writes `_data/window-trajectory-<date>.json`, embedded by `reports/window-trajectory-<date>.html`, and a printed summary to `.txt` |
| `start-shape-posterior.R` | login | pulls the SHARED starting-age shapes `start_alpha` and `start_beta` out of every fit that has them (entries 55, 61, 62, 63), with per-chain means, the implied age density on [0, 13] h, and the matching prior. Writes `_data/start-shape-posterior-<date>.json`, which `reports/start-shape-posterior-<date>.html` embeds, and a printed summary to `.txt` |
| `start-width-ladder.R` | login | designs the window-width ladder (`wockner-fit.R` entries 64-68): the `start_shape_cap` each window needs so the prior mean sd of the starting ages stays at the 13 h rung's 2.87 h, the same table holding the cap at 3 for comparison, and each rung's data list through `archer_stan_data()` with the compiled model evaluated at a fixed point. Writes nothing; output to `_data/start-width-ladder-<date>.txt` |
| `start-dist-validate.R` | cluster | validates the scratch `start_dist` build without sampling: windowed starts against exact, `start_dist` = 0 against the live build at fixed points, `start_dist` = 1 layout and gradients, the matrix_exp cross-check, and `wockner-fit.R` entry 55's data and helpers. Section 6 covers `start_dist` 2-3; section 7 `start_below` and `start_delay` (entries 58-59), including the fast path against a matrix exponential at off-grid read times, per series in R; section 8 (2026-12-01) `start_dist` 4, the per-unit wrapped phase (entry 63) -- the wrapped windowed start against exact `pbeta`, the parameter layout that catches the `start_mode` sizing bug, `log_lik` against the model block under permuted phases, and the fast path against a matrix exponential at five phases, two of which wrap. Modes `START_VALIDATE` = old and ref1 (live library, before an install: references for `start_dist` 0 and 1) / ref23 (scratch library while it held fc7db77: reference for `start_dist` 2 and 3) / new (scratch library, or the live one with `START_VALIDATE_LIB=live` to verify the installed binary) |
| `read-entry55.R` | cluster | reads `wockner-fit.R` entry 55 (windowed shared start) against entry 54: gate, `cycle_length` per trial, the start's shapes and implied ages, `R`/`log10_total0`/`sd_iRBC`, LOO, and per-chain positions with summed log-likelihood |
| `read-entry5657.R` | cluster | reads entries 56 and 57 (per-unit windowed starts) beside 54 and 55: gate, per-chain summed log-likelihood and trials at the `cycle_length` bounds, trials that split the chains, per-unit modes against entry 54, LOO for the record |
| `read-entry5859.R` | cluster | reads entries 58 (per-unit start on [-6, 13] h) and 59 (shared start plus per-unit delay) beside 54, 55 and 57: gate, per-chain summed log-likelihood and trials at the `cycle_length` bounds, trials that split the chains, 58's modes and share of the start below age 0, 59's delays, `cycle_length` only for entries that pass, LOO for the record |
| `read-entry5859-maxll.R` | cluster | per-chain mean and maximum over draws of the summed log-likelihood for entries 54-59, since the mean penalises models with more parameters |
| `start-ml.R` / `start-ml.sh` | cluster | maximum likelihood (priors ignored, sds profiled) of entries 54, 55, 57, 58, 59 by Nelder-Mead + BFGS from 50+ starts per trial, (alpha, beta) profiled on a grid for 55 and 59; modes `SML_MODE` = check (against Stan log_lik) / run (array task, model x trial) / merge; outputs `_data/start-ml/`, `_data/start-ml-<date>.txt` |
| `start-ml-cl.R` | cluster | cycle_length at each start model's per-trial maximum likelihood against entry 54's posterior mean |
| `sigma-cl-chains.R` | cluster | entries 54-59: cycle_length hierarchy settings and per-chain sigma_logit_cl, mu_logit_cl and trials at the bounds |
| `start-seq.R` / `start-seq.sh` | cluster | profile likelihood of the sequestration midpoint `p3` (12-26 h, shared) under entries 54, 57 and 59's starts, by multistart optimiser; R forward map with free `p3` built on the package's `ew_poly_eval`; modes `SSQ_MODE` = check / run / merge; outputs `_data/start-seq/`, `_data/start-seq-<date>.txt` |
| `start-seq-core.R` | cluster | shared core of the schedule profiles: data, the forward map with a free sequestration curve, the per-trial likelihood with profiled sds, the parameterisation, the optimiser. Sourced, never run |
| `start-seq2.R` / `start-seq2.sh` | cluster | 2-D profile of the sequestration schedule, midpoint x slope, under entries 54, 57 and 59; modes `SSQ2_MODE` = check / run / merge; outputs `_data/start-seq2/`, `_data/start-seq2-<date>.txt` |
| `wockner-sinewave.R` | cluster | Wockner et al.'s own log-linear and sine-wave growth models, by subject, by cohort and overall, fitted to their released Supplementary Table 2 (parsed to `_data/wockner-suppl-table2.csv`) and reproducing their Table 5; plus peak-to-peak cycle length and Greischar and Childs's PMRobs and PMRreg. `WOCK_DATA=cleaned` fits our file instead; `WOCK_OVERALL=0` skips the slow overall mixed-effects fit; the cohort stage is cached to `_data/wockner-sinewave-cohortfits-*.rds` |
| `start-seq-p38.sh` | cluster | one array task per `p3` grid point for the single `start-seq.R` task that hit the 24 h wall, via `SSQ_P3ONLY`; merge mode stitches the per-point files |
| `start-ml-init.R` | cluster | writes entry 59's maximum-likelihood point as a Stan init list (`_data/start-ml-init-59.rds`) for wockner-fit.R entry 61, with the summed log-likelihood checked against `start-ml.R` and against Stan's own `log_lik` |
| `read-entry6061.R` | cluster | reads entries 60 (non-centred hierarchy) and 61 (chains started at the maximum-likelihood point) beside 54 and 59: gate, per-chain summed log-likelihood with the gap to the optimiser's maximum, `sigma_logit_cl`, trials at the bounds, delays, cycle_length for entries that pass |
| `read-entry6263.R` | cluster | reads entries 62 (delay, 8 random starts) and 63 (per-unit phase) beside 54 and 61: gate and a count of chains in the good mode, per-chain `sigma_logit_cl` and cycle_length, paired PSIS-LOO over all four, and entry 63's phase against entry 61's delay |
| `window-mass-check.R` | cluster | where entry 54's per-unit starts put mass outside the 13 h window, by age band (13-24 h against the cycle's last 6 h), with the circulating share by age |
| `unitsim-pins-read.R` | cluster | reader for the fixed-pin grid (`unitsim.R` header): per cell bias, spread mismatch, paired difference from the reference fit; selection of the highest-elpd candidate per dataset against the reference and the least-biased candidate. `UNITSIM_PIN_PRIOR` picks the prior arm |
| `unitsim-ncchoice.R` | cluster | what the single-unit fits say about choosing fit `n_c` from outside the data: bias when fitting above the truth (grid, gen 384) against below it (gen 1024 fitted at 384), and the asymmetry between the two |
| `unitsim-ncother.R` | cluster | the same question for the OTHER parameters: `R`, `log10_total0`, `b_offset` and `sd_iRBC` across fit `n_c` 288 / 384 / 512 at the truth pin, per cell and paired |
| `unitsim-spread-check.R` | cluster | checks the total-spread formula behind the `b_shape` mappings against the model's own stage distribution (`expm` of the package's `build_A`), per lineage (R = 1) and for the population |
| `unitsim-external-anchors.R` | anywhere | the externally measurable quantities `n_c` and `b_shape` imply: CV of one parasite's cycle duration (1/sqrt(`n_c`)) and the width of the t = 0 age distribution, both ways |
| `unitsim-nuisance-pilot.R` | cluster | exploratory pilot (6 datasets): do the other parameters differ across the fixed-pin candidates and track |bias| better than elpd? |
| `unitsim-trough.R` | cluster | trough-depth posterior predictive check: recovers each draw's mean trajectory from `log_lik` (no re-run), compares the peak-to-trough range of OLS-detrended log10(y+1) with replicates, and selects by \|p - 0.5\| against elpd, the least-biased candidate, and a random pick. Modes `UNITSIM_TROUGH` = check / compute / read |
| `unitsim-bench-read.R` | cluster | reads the 2026-10-22 layout benchmark (one vs two single-unit chains per L3 group): wall time, throughput per L3 group, paired per-chain time and ms per gradient |
| `loadbalance-test.R` (`.sh`) | cluster | times `grad_log_prob` (no sampling): each full-model trajectory combo alone (hold-out), the full model on 1 and 4 threads, and Mefloquine's marginal cost per time point; bounds what threading over (combo, time) pairs could gain |

The cluster workflow is in the header comment of `wockner-fit.R` (and
`wockner-fit-kfold.R`, which follows the same pattern): `scp` the script and
CSV up, `sbatch`, `scp` the `.rds` files back into `_data/`. Host alias
`biohpc` (`cbsugreischar.biohpc.cornell.edu`, user `lan68`).

`wockner-fit.R` is driven by a `CONFIGS` list; each entry gives a `model`
(passed to `archer_fit()`) and `data` overrides (passed to
`archer_stan_data()`), and the array range in the sbatch script has to match
its length. It currently fits `no_pool` vs `pooled_cl` to test the
cycle-length hierarchy — see `findings.md`, "Cycle-length hierarchy:
no_pool vs pooled_cl". Earlier runs used it to establish `max_cl = 50` /
`sd_bs_cl = 0.5` as the settled data overrides (still the default when `data`
is empty); those configs (`wide_max_cl`, `tight_sd_bs`) were removed once
the evidence was in, and are in git history if needed.

### What was removed and why

`wock-fit-2.R`, `wockner-fit-cnc.R` and `cluster-test-archer-fit.R` all
hand-built the Stan data list, which is now `archer_stan_data()`'s job. They
are in git history if needed. `test-archer-fit.R` was kept but largely
rewritten: its simulation front half was sound, while the back half read a fit
from the pre-move `_testing/` path, referenced variables that no longer
existed, and plotted `y_hat_full`, which had been removed from the model
entirely. That was dead code, not working analysis.

## Background needed to read the configs

The defaults in `plasmofit` (`max_cl = 50`, `sd_bs_cl = 0.5`) were not
arbitrary; they were settled by the runs saved in `_data/`.

- **The posterior is multimodal.** With `max_cl = 55` there is a second mode at
  the upper bound (`cycle_length` ~54 h, with `R` correspondingly larger) which
  fits about 16 log units *worse* than the ~45 h mode. Chains split between
  them and R-hat blows up to 1.5–1.7. `max_cl = 50` removes it, and the
  posterior then sits at ~44.8–45.3 h, well clear of the bound, so the bound is
  not doing the work.
- **Because of that, always set a `seed`.** Without one, two runs differ by
  which mode each chain initialized into, not just by Monte Carlo error. The
  runs before `wock-fit-none.rds` did not set one, which made a "did we break
  something" scare much harder to diagnose than it needed to be. Current runs
  use `538065874`.
- **There is a funnel in the cycle-length hierarchy**, and the tight
  `sd_bs_cl = 0.1` prior was partly causing it by forcing `sigma_logit_cl`
  toward zero, into the neck. Widening to 0.5 pulled it out: divergences
  dropped and the `div_by_sigma` gap narrowed from ~11x to ~1.6x.
- **`center_cl = 0` (non-centred) made things worse**, not better (R-hat 1.74
  vs 1.55). The funnel diagnosis was right, but the dominant problem is
  separated modes in the *global* level `mu_logit_cl`, which non-centring does
  nothing about. Keep `center_cl = 1`.
- **Whether the cycle-length hierarchy earns its keep: tested, still not
  settled, but leaning "no".** See `findings.md`, "Cycle-length hierarchy:
  no_pool vs pooled_cl" for the full comparison. Short version:
  observation-level `loo` can't distinguish `no_pool` from `pooled_cl`
  (`elpd_diff` -1.4 ± 1.0), and `sigma_logit_cl` sits at essentially its
  prior scale (~0.49) across every leave-one-trial-out refit, not just the
  full-data fit -- so, as before, the data cannot rule out zero
  between-trial variation, and now that looks robust rather than a one-off.
  The one comparison sharp enough to settle it (trial-level `loo`) is
  uninterpretable: Pareto k > 0.7 for all 13 trial-units, in both models.
- **Threading buys ~nothing here.** Measured ~1.0x: there are only ~14 distinct
  trajectory combinations to split over. `wockner-fit.R` sets
  `threads_per_chain = 1` deliberately; cores are better spent on chains. The
  old `n_threads %/% 4` setting was spending 3 cores per chain for nothing.

## `_data/` file naming

Three naming generations are mixed in there, which is worth knowing before
comparing anything.

| pattern | what it is |
|---|---|
| `fit3.rds` … `fit8.rds` | oldest, provenance unclear |
| `wock-fit-400.rds`, `wock-fit-700.rds` | pre-optimization runs, no leading zero |
| `wock-fit-0400/0700/1000.rds` | warmup-length comparison, `%04i` naming, no fixed seed |
| `wock-fit-<config>.rds` | current: config-named, seed `538065874` |
| `wock-fit-RES-<config>.rds` | `summarize_fit()` output (diagnostics, needs a live DSO to produce) |
| `wock-fit-LOO-<config>.rds` | `loo` objects, only from runs with `calc_log_lik = 1` |
| `wock-data-<config>.rds` | the Stan data list, written alongside the fit |
| `wock-schedsim-fit-<arm>-rep<n>.rds` | schedule-bias simulation fits |
| `wock-schedsim-RES-<arm>-rep<n>.rds` | their summaries, read by `wockner-schedule-sim-analyze.R` |
| `wock-schedsim-{fit,RES}-default-rep2-draw<i>.rds` | same, but simulated from posterior **draw** `i` of `wock-fit-pooled_cl.rds` rather than the posterior mean vector. These carry `truth_source` and `truth_nuisance` in the summary; mean-vector replicates do not, and the analyze script falls back to the `pooled_cl` means for those |
| `regress-ref-{fit,RES}-default-rep2.rds` | frozen copy of `default-rep2` from before the inoculum-anchor package change, kept as the regression reference |
| `wock-ridge.rds` | `wockner-ridge.R` output |
| `wock-inoc-prior.rds` | `wockner-inoc-prior.R` output |

**None of the saved fits contain `log_lik`** — all of them predate it. Any
`loo` work needs fresh fits with `calc_log_lik = 1L`.

Note also that `lp__` is not comparable across configs that change a prior or a
bound (`sd_bs_cl`, `max_cl`, `center_cl` all do), because the prior density term
differs. Compare on the constrained scale instead.

## Running this on the cluster directly

The workflow above assumes editing locally and `scp`-ing up. If instead you
are working *on* `biohpc`, three things change:

- **The fits are already there**, and they are the large artifacts git does
  not carry (`_data/.gitignore` excludes `*.rds`). Baseline and kfold output
  live in `/home2/lan68/plasmofit/wock-fit/` and
  `/home2/lan68/plasmofit/wock-fit-kfold/`. The analysis scripts all read
  `_data/`, so symlink or copy them in rather than editing paths:
  `ln -s /home2/lan68/plasmofit/wock-fit/*.rds _data/`. `wockner-cleaned.csv`
  *is* tracked, so a clone has it.
- **`.libPaths()` at the top of `wockner-fit.R` is correct there**, and the
  "neutralize it to source locally" gotcha below stops applying. It is only a
  problem in the other direction.
- **Do the analysis in an interactive job, not on the login node.** Each
  saved fit is ~54 MB compressed and `rstan::extract` on it is memory-hungry;
  `wockner-pooling-offset.R` and `wockner-cl-clustering.R` both load a full
  fit. `srun -N 1 -n 1 -c 4 --mem=8G --pty R --vanilla` (or `Rscript`).

## Reference library

Papers bearing on thread 2, kept here so a search is not repeated.

| work | why it matters |
|---|---|
| Greischar & Childs (2023) *Trends Parasitol* 39(8), doi 10.1016/j.pt.2023.05.006 — PDF at the repo root as `mmcm.pdf`, supplement `mmc1.pdf`, both **untracked**, so a fresh clone will not have them | PMR estimates are biased in SYNCHRONOUS infections, worst when initial median parasite age is offset from sampling by ~12 h, because samples land where parasites are sequestered. Asynchronous infections estimate fine. The two controlling quantities are this model's `b_shape` and `b_offset`. |
| Greischar, Reece, Savill, Mideo (2019) *Trends Parasitol*, "The Challenge of Quantifying Synchrony in Malaria Parasites" | Synchrony is hard to quantify from data of this kind — corroborates `b_shape` being unidentified here rather than badly fitted. |
| Subudhi et al. (2020) *Nat Commun* 11, "Malaria parasites regulate intra-erythrocytic development duration via serpentine receptor 10" | The IDC completes in multiples of 24 h under circadian coordination. Makes `cl_prior_center = 48` a biologically motivated choice rather than an arbitrary one. |
| O'Donnell, Greischar, Reece (2021) *Parasite Immunol* 43 | IDC duration is plastic and shortens when mistimed relative to host rhythms — relevant to whether a single `cycle_length` per trial is the right structure at all. |

## `n_c` work, 2026-10-05/06

- `_scripts/nc-sizing.R` — times probe fits at each `n_c` and reports the
  per-leapfrog cost ratio. **A lower bound, not an estimate**: the leapfrog
  count also rises (see `gotchas.md`).
- `_scripts/wockner-fit-nc.sh` — entries 37-38, the real-data `n_c` ladder
  with `b_shape` estimated. SLURM 29633, done.
- `_scripts/nc-ladder-read.R` — reads that ladder: `b_shape`, `cycle_length`,
  sampler health across `n_c`.
- `_scripts/nc-ladder-loo.R` — paired PSIS-LOO for the same ladder, from the
  saved LOO objects; output `_data/nc-ladder-loo-<date>.txt`.
- `_scripts/bias-paired-levels.R` — the paired single-change contrasts of
  `wockner-schedule-sim-analyze.R` as levels (variant and `default` mean
  estimates over the same converged datasets), plus `no_hier`; output
  `_data/bias-paired-levels-<date>.txt`.
- `_scripts/nc-period-figure.R` — noiseless detrended trajectories (1 h grid)
  and peak times at `n_c` 96/192/384, `b_shape` 15, same settings as
  `nc-period-check.R`, for the shared doc's visible-period figure; outputs
  `_data/nc-period-figure-{trajectory,peaks}-<date>.csv` and a summary
  `_data/nc-period-figure-<date>.txt`.
- `_scripts/nc-mechanism-window.R` — `nc-mechanism.R`'s whole-trajectory
  least-squares test restricted to the observed window (72-216 h), both `n_c`
  directions, with `b_shape` at the truth or fitted; output
  `_data/nc-mechanism-window-<date>.txt`.
- `_scripts/nc-period-markers.R` — times the noiseless trajectories by three
  markers (detrended peaks, raw peaks, rising-edge crossings) to test whether
  peak intervals measure the cycle; output `_data/nc-period-markers-<date>.txt`.
- `_scripts/nc-period-figure-pdf.R` — PDF of the visible-period figure for one
  `b_shape` (argument; default 400), same settings as `nc-period-check.R`:
  detrended noiseless trajectories at `n_c` 96/192/384 and successive peak
  intervals against `cycle_length`. Writes `reports/visible-period-bshape<b>.pdf`
  (or a path given as the second argument) and
  `_data/nc-period-figure-bs<b>-{trajectory,peaks}-<date>.csv`.
- `_scripts/baseline-bias-reps.R` — every simulated dataset behind the
  baseline bias rows (`default`, `sim192_fit192`, `wide_nuis` from the
  `pl_wide_both` truth), with each run, its max R-hat, and its bias; output
  `_data/baseline-bias-reps-<date>.txt`.
- `_scripts/total0-prior-loo.R` — paired PSIS-LOO for widening the
  `log10_total0` prior alone (`no_pool` against `np_wide_total0`); output
  `_data/total0-prior-loo-<date>.txt`.
- `_scripts/nc-numerical-check.R` — short probe fits with `run_check = 1`, to
  separate a numerical explanation from a structural one via `max_rel_diff`.
  Answered: structural.
- `_scripts/wockner-fit-nc-bs400.sh` — entries 39-40, the same ladder with
  `b_shape` pinned at 400. SLURM 29635.
- `_scripts/wockner-schedule-sim-nc2x2.sh` — tasks 92-94, 99-101, 106-108,
  the simulation 2x2. SLURM 29637. Arms use `sim_n_c` (generate) and
  `build$n_c` (fit), which `wockner-schedule-sim.R` now decouples.
- `_scripts/nc-2x2-read.R` — reads the 2x2 and prints the two contrasts with
  the rule for reading each.
- `_scripts/total0-bloodvol-scale.R` — sizes the between-individual spread in
  initial density implied by blood-volume variation against the observation
  error it would have to be detected over. Backs thread 14. Reads a saved fit
  and the cleaned csv; no fitting.
- `_scripts/nc-2x2-read.R` — reads the `n_c` 2x2 and prints both
  misspecification contrasts with the rule for reading each.
- `_scripts/nc-bias-correct.R` — combines the 2x2 biases with the real-data
  ladder to ask which hypothesis about the true `n_c` reconciles the rungs.
  Restricted to replicates 1-3, which all four cells share.
- `_scripts/wockner-fit-nc-bs400-retry.sh` — entries 41-42, the retry of the
  non-converged production ladder.
- `_scripts/nc-period-check.R` — deterministic, noiseless: measures the
  observable peak-to-peak period against the `cycle_length` that generated
  it, across `n_c` and `b_shape`. Peaks refined sub-grid. This is the script
  behind the mechanism for thread 5.
- `_scripts/nc-mechanism.R` — the same question by least squares: which
  `cycle_length` at one `n_c` best reproduces a trajectory generated at
  another. Also computes the sequestration duty cycle that rules out the
  discretisation channel. Slow (24 optimisations).
- `_scripts/decay-law-test.R` / `.sh` — thread 15's decay-law screen, one
  SLURM task per `grp_init` unit. Maximum likelihood with the observation sd
  profiled out; Gauss-Hermite nodes computed in-script by Golub-Welsch, so
  no extra package. Note `mat_exp_series` needs STRICTLY INCREASING times,
  so the trajectory is evaluated at sorted unique times and indexed back.
- `_scripts/decay-law-read.R` — aggregates the 14 units and reports the
  matched-parameter comparison, a nesting check (B contains A at sigma = 0,
  so a negative `d_ll` is optimiser failure and its magnitude is the noise
  floor), a power bound on what a linear component at the predicted sigma
  could buy, and model A read as a priors-free likelihood profile over
  `n_c`. Output saved as `_data/decay-law-read-<date>.txt`.
- `_scripts/decay-law-768.sh` — extends model A alone to `n_c` = 768 by
  setting `DECAY_MODE=a768`, which switches `decay-law-test.R` to model A at
  768 only and writes `_data/decay-law-a768-unit*.rds`. The finished screen
  is untouched. The pre-registered reading rule is in the sbatch header.
- `_scripts/nc-768-read.R` — merges the screen and the extension and applies
  that rule, reporting the gain at each rung of the `n_c` profile. Guards on
  exactly 4 model-A rows per unit.
- `_scripts/decay-law-profile.sh` — `DECAY_MODE=profile`, model A at `n_c` =
  128, 256, 512, writing `_data/decay-law-prof-unit*.rds`. Fills the gaps so
  the `n_c` profile shows curvature rather than just an ordering.
- `_scripts/nc-dispersion-profile-read.R` — pools model A across every rung
  on disk and reads it as a profile likelihood in the dispersion magnitude,
  since transit CV is `1/√n_c` and `b_shape` is free at every rung. Reports
  the `b_shape`/dispersion trade-off and applies a pre-registered rule with
  four branches: turns over, saturates, still climbing, flat.
- `_scripts/wockner-fit-nc-bs400-reseed.sh` — reseed-only retry of **entry
  39** (`np_bs400_nc192`), the plain config. Entries 41-42 already carry
  `adapt_delta` 0.95 and `max_treedepth` 12, so they are not reseed-only.
  Sets `WOCKFIT_SUFFIX=-seed2`, without which the rerun would overwrite the
  non-converged fit — see `claude/gotchas.md`.
- `_scripts/decay-law-validate.R` — checks the `cycle_length` mixture really
  produces a linear-in-cycles spread before the test is believed.
- `_scripts/ipm-prototype.R` — prototypes and validates a
  transport-with-dispersion forward map against the Erlang chain. Its main
  by-product is that **the exact chain is a convolution**: in absolute
  developmental age, transport is a pure-birth process, growth is the weight
  `R^divisions`, and sequestration is a weight too because circulating status
  resets at division. Reproduces `mat_exp_series` to 1e-12 and runs 38x faster
  at `n_c` = 384. Also measures where a continuous kernel departs from the
  chain's lattice Poisson, which is the troughs. Output
  `_data/ipm-prototype-<date>.txt`, tracked.
- `_scripts/convolution-forward-map.R` — the chain and its continuous
  relaxations as convolutions in absolute developmental age. **Sourced**, not
  duplicated, by `ipm-prototype.R` and `nc-profile-fast.R`, so there is one
  implementation. `cfm_chain` is the exact chain (integer `n_c`, equals
  `mat_exp_series` to 1e-12); `cfm_gamma` is the chain with **continuous**
  `n_eff` at an independent mesh; `cfm_gauss` drops the skew.
- `_scripts/nc-profile-fast.R` / `.sh` — the dispersion profile, densely: the
  exact chain at nine integer rungs 64–1024, the gamma IPM at a fixed mesh of
  192 with sixteen continuous `n_eff` from 48 to 4096, and a mesh-convergence
  check at M = 384. **Stops** if the chain rungs disagree with SLURM 29684's
  saved log-likelihoods by more than 0.01, so the convolution harness cannot
  drift from `mat_exp_series` unnoticed.
- `_scripts/nc-profile-fast-read.R` — applies the rule pre-registered in
  `nc-dispersion-profile-read.R` to both profiles, reports the mesh check, and
  gives the `cycle_length` spread across the 2-log-likelihood interval, which
  is the honest uncertainty from this assumption alone.
- `_scripts/profile-noise-check.R` — refits a few rungs of the dispersion
  profile with eight optimiser starts instead of two and reports what that
  buys. Built after SLURM 30576's profiles came back rougher than the rule
  that reads them; it found **+11.29 log-likelihood units on one unit at one
  rung**, which was the whole of a pooled drop that had looked like a
  turnover. Output `_data/profile-noise-check-<date>.txt`, tracked.
- `_scripts/nc-profile-fast-s8.sh` — the eight-start re-run of
  `nc-profile-fast.R`, via `NCPF_STARTS=8` and `NCPF_TAG=-s8`. The tag makes
  it land **beside** the two-start results rather than destroying them,
  because the difference between the two is the measurement of how far the
  optimiser was stopping short. `nc-profile-fast.R` also **refuses to
  overwrite** an existing output unless `NCPF_FORCE` is set.
- `_scripts/nc-profile-fast-s8-retry.sh` — the six tasks of SLURM 30641 that
  failed the (then two-sided) regression check after completing every fit.
  Kept as the record of that failure mode.
- `_scripts/wockner-fit-nc-bs400-reseed40.sh` — reseed-only retry of **entry
  40** (`np_bs400_nc384`), the second rung of the production ladder. Same
  pattern as the entry-39 reseed that worked: one change (the seed), and
  `WOCKFIT_SUFFIX` set so it lands beside the non-converged fit. Ran as SLURM
  30829 and failed the gate (2026-10-10).
- `_scripts/wockner-fit-nc384-ladder.sh` — SLURM 30830: entry 42 (tuned retry
  of `np_bs400_nc384`, `adapt_delta` 0.95, `max_treedepth` 12) plus entries
  43-48, a `b_shape` ladder at `n_c` = 384 (15, 50, 100, 250, 600 pinned as
  data, and free) at default sampler settings. 7-day walltime,
  `WOCKFIT_SEED=20261010`; names are new, so no suffix.
- `_scripts/wockner-fit-nc384t-ladder.sh` — SLURM 30837, entries 49-53 from
  that copy, 7-day walltime, `WOCKFIT_SEED=20261010`. Insurance for 43-47.
- `_scripts/wockner-fit-nc384t48.sh` — SLURM 30842, entry 54 from that copy.
- `_scripts/nc384-ladder-read.R` — reads the `n_c` = 384 `b_shape` ladder
  (entries 40-seed2 and 42-54), whatever has landed: `lp__` by chain, the
  gate, sampler health, free `b_shape`, then `cycle_length` and paired
  PSIS-LOO over converged fits only. Asserts identical levels, data, `n_c`,
  and pin. Output `_data/nc384-ladder-read-<date>.txt`, tracked.
- `_scripts/nc384-bshape-vs-cl.R` — per-unit free `b_shape` against the
  free-minus-pin-15 `cycle_length` shift at `n_c` = 384. Output
  `_data/nc384-bshape-vs-cl-<date>.txt`, tracked.
- `_scripts/nc384-cost-decompose.R` — splits each saved fit's cost into
  leapfrog steps and time per gradient. Output
  `_data/nc384-cost-decompose-<date>.txt`, tracked.
- `_scripts/wockner-fit-pinned.sh` — runs one `wockner-fit.R` config with
  each chain as its own process (`WOCKFIT_MODE=chain`, `WOCKFIT_CHAIN=k`,
  `WOCKFIT_THREADS=4`), pinned by `taskset` to one whole L3 cache group read
  from `/sys`, then `WOCKFIT_MODE=merge`. 40 CPUs, 32G; at most 3 at once.
  Chain files `wock-chain-<cfg>-<k>.rds` stay, so a failed merge reruns
  alone. `WOCKFIT_PIN_DRYRUN=1` prints the chain-to-core map and exits.
  `PIN_PLAN="cfg:seed ..."` with `--array=1-<n>%3` runs (config, seed)
  pairs, suffix `-pinned-s<seed>`; chain logs `wock-pin-plan<i>-cfg<c>-s<seed>-chain<k>.log`.
- `_scripts/pinned-validate.R` — compares a pinned refit of entry 43 with
  the original: cost, gate, per-trial `cycle_length` z, elpd. Output
  `_data/pinned-validate-<date>.txt`, tracked.
- `_scripts/pin15-pooled.R` — binds the five pin-15 runs' 20 chains and
  recomputes R-hat, ESS, and per-trial `cycle_length`. Output
  `_data/pin15-pooled-<date>.txt`, tracked.
- `_scripts/cl-profile.R` / `_scripts/cl-profile.sh` — prior-free profile
  likelihood of `cycle_length` for one unit at `n_c` = 384 (exact-chain
  convolution forward map, nc-profile-fast.R's likelihood), `b_shape` 15 or
  free, grid 36-49 h by 0.5, 8 cold starts plus warm sweeps. Task = unit ×
  mode, 6 tasks, 1 CPU each. Output `_data/cl-profile-<unit>-<mode>.rds`;
  refuses to overwrite.
- `_scripts/cl-profile-read.R` — peaks, dips, and verdict (TWO PEAKS if a
  dip of >= 2 ll units separates two maxima). Output
  `_data/cl-profile-read-<date>.txt`, tracked.
- `_scripts/seed-probe-read.R` — reads the seed probe (SLURM 30858) with the
  two earlier pin-15 runs: gate per run, MMV048_PIB low-region visits per
  chain, outlier chains in any trial, per-trial `cycle_length` across
  passing runs. Definitions fixed in its header before the runs. Output
  `_data/seed-probe-read-<date>.txt`, tracked.
- `_scripts/pinned-unit7-modes.R` — per-chain draws of MMV048_PIB's
  `cycle_length` in the original and pinned pin-15 fits, by quarter. Output
  `_data/pinned-unit7-modes-<date>.txt`, tracked.
- `_scripts/thread-bench.R` / `_scripts/thread-bench.sh` — times
  `grad_log_prob` at `n_c` = 384 under a chosen CPU layout. The `.sh` launches
  several chain processes in one task and pins each with `taskset`
  (`BENCH_PIN` none / split / phys). Raw output `_data/thread-bench-<job>.out`
  (gitignored); job lists `_data/thread-bench-*jobs-<date>.txt`, tracked.
- `_scripts/thread-bench-read.R` — tables the benchmark with each chain's L3
  group and its neighbours there. Output `_data/thread-bench-read-<date>.txt`,
  tracked.
- `_scripts/nc-bs400-ladder-read.R` — reads both reseeded rungs of the
  production ladder (`np_bs400_nc192-seed2`, `np_bs400_nc384-seed2`): `lp__`,
  divergences and treedepth by chain, the R-hat gate, then `cycle_length` per
  trial paired by level name after asserting the two fits' group levels,
  data, `n_c`, and `b_shape` pin. Output
  `_data/nc-bs400-ladder-read-<date>.txt`, tracked.

**The five `conv-series-*` / `forward-map-*` / `high-nc-*` scripts below need a
`plasmofit` built from commit `05c9c1f`.** `conv_series()` was removed from the
package in `bba580f` once it was measured as slower and less accurate than the
Erlang-window series. They are kept because `claude/findings.md` quotes their
numbers, and their saved outputs in `_data/` are tracked.
- `_scripts/conv-series-validate.R` — checks the package's `conv_series()`
  against `mat_exp_series()` in the **installed binary** across 448 parameter
  sets, and times both. `PLASMOFIT_LIB` selects the library, defaulting to the
  scratch one used while a production job holds the live install. Stops if any
  set disagrees by more than 1e-10.
- `_scripts/conv-series-grad.R` / `.stan` — compiles both forward maps behind a
  data switch and compares `log_prob` and `grad_log_prob`. Parsing proves
  nothing about reverse-mode autodiff through a complex FFT, and the validation
  above exercises only the exposed functions, which carry no autodiff at all.
  `mat_exp_series` is the reference because its gradients come from Stan's own
  `matrix_exp`; central finite differences catch an error the two could share.
- `_scripts/use-conv-switch-check.R` — compares the two forward maps INSIDE
  the fitted model: `log_prob` and `grad_log_prob` on all 1130 observations at
  identical parameter values, plus the gradient cost of each. It is the gate
  before any production fit sets `use_conv = 1L`, and it is where the
  convolution was found to be slower than the Erlang-window series in this
  usage, which the function-level benchmark had hidden.
- `_scripts/forward-map-scaling.R` — times `grad_log_prob` under both forward
  maps from `n_c` = 96 to 6144. The Erlang-window series scales as `n_c^1.26`
  and the convolution as `n_c^0.89`, so the ratio closes from 0.19 to 0.87,
  but the crossover is near `n_c` ~ 14,000 and the convolution never wins in
  any usable range. Rungs above 768 are computational probes, not biology.
- `_scripts/high-nc-accuracy.R` — finds which forward map loses digits as
  `n_c` rises. It settles it by testing `mat_exp_series` against **itself**
  across step sizes (dt 12 against dt 24, both dividing the observation
  times): the exact answer is dt-free, so any movement is its own error. It
  moves by 3e-16, flat in `n_c`, so `conv_series` is what drifts.
| `read-pooled-cl.R` | login | reads whichever of the pooled-`cycle_length` entries 69-72 have finished and pairs each with its `no_pool` counterpart among 64-67, asserting first that the two Stan data lists are `identical()`. Gate, worst-R-hat names, per-chain `lp__`, cycle length, window binding, PSIS-LOO against every other PASSING fit, and sampler cost. Rerunnable as the array drains; output `_data/read-pooled-cl-<date>.txt` |
| `read-reseed67.R` | login | reads the pre-registered single reseed of entry 67 (27 h shared window, per-trial `cycle_length`, seed 20261202) beside the original: gate, worst-R-hat names, per-chain `lp__`/`sigma_logit_cl`/cycle-length range with the good-mode flag and a `bound` marker, starting-age shapes, PSIS-LOO for information only, and the pre-registered verdict printed by the script itself. Output `_data/read-reseed67-<date>.txt` |
| `nc-choice-probe.R` | login | evidence for choosing `n_c` and for costing a PER-SERIES `log10_total0`: whether `log10_total0` is a pure multiplicative scale on the trajectory (it is, to 6.7e-16), how many trajectory combos each grouping of `grp_init` implies, how `ew_poly_series_win` scales in time and holds accuracy against `mat_exp_series` at `n_c` 384-1024, and what Park et al. (2020) `sigma_k` implies for `n_c`. Output `_data/nc-choice-probe-<date>.txt` |
| `grp-t0-validate.R` | login | validates the `grp_t0` refactor (package `f3046ab`) before anything samples with it: log_prob and gradients against a reference captured from the pre-change build, `grp_init` collapsed vs not, the per-series path against finite differences and against an R-side reconstruction of all 1130 `log_lik` entries, the matrix-exponential cross-check, the R builder, and a per-gradient benchmark of the three groupings. `T0_VALIDATE=old` writes the reference from the live library; `T0_VALIDATE=new` runs the checks. Output `_data/grp-t0-validate-<date>.txt` |
| `wockner-fit-t0.R` | SLURM | **TEMPORARY**, 2026-12-03. A byte copy of `wockner-fit.R` with four changes: a header, a constant `one` column, `modifyList()` instead of `c()` in the `archer_stan_data()` call so a config can override the grouping columns, and configs 75-76. It exists only because entries 73-74 were still reading `wockner-fit.R`. Fold the changes back and delete it when SLURM 35541 ends |
| `wockner-fit-pinned-t0.sh` | SLURM | the pinned launcher pointing at `wockner-fit-t0.R`; job name `wock-t0`, 7-day limit. Delete with it |
| `read-t0series.R` | login | reads entries 75-76 (one `R`, one `cycle_length`, per-series hierarchical `log10_total0`, `n_c` 768) against entry 71 and every other PASSING fit: gate, worst-R-hat names, per-chain `lp__`, the `delta_total0`/`sigma_total0` hierarchy, whether `sd_iRBC` shrinks, cycle length and `R`, window binding, PSIS-LOO, sampler cost, **Pareto k** (essential with 177 intercepts over 4-8 observations each), the within-vs-between-unit split of the 177 inoculum sizes, and the slowest-mixing parameters. Output `_data/read-t0series-<date>.txt` |
| `R-plausibility.R` | login | is the fitted `R` biologically possible? Checks the prior (median 5.96, so the posterior is data-driven), measures the raw net growth of the data by regression with per-series intercepts to get what `R` ANY multiplicative model must produce at a given cycle length, re-expresses entry 75 `R` at other cycle lengths, tabulates the invasion efficiency each candidate `R` needs against burst sizes 15-32 with Wockner et al.'s 28.7-35.4 for comparison, and inverts the relation to bound `cycle_length` from the burst size. Output `_data/R-plausibility-<date>.txt` |
| `circ-fraction-slope.R` | login | tests whether regressing log10(circulating iRBC) on time measures per-cycle multiplication or is corrupted by a trend in the circulating fraction. Computes `f(t)` directly as the forward map over `total0 * R^(t/cycle_length)` at entry 75's posterior means, regresses the model's own noiseless circulating trajectory on the REAL observation times, and reports the bias and the corrected `cl_max` bound. Output `_data/circ-fraction-slope-<date>.txt` |
| `read-reseed76.R` | login | reads the pre-registered single reseed of entry 76 (one `sd_iRBC` for all 177 series) beside the original and beside entry 75: gate, worst-R-hat names, per-chain `lp__` with that chain's own `cycle_length` and `R` so the modes are visible, estimates, PSIS-LOO with Pareto k, and the pre-registered verdict printed by the script. Output `_data/read-reseed76-<date>.txt` |
| `pmr-formula-gap.R` | login | why the generator's realised per-cycle multiplication differs from the naive formula: the two closed-form corrections (Euler-Lotka +0.4-1.0%, merozoite quasi-steady-state -0.2 to -0.4%), the phase sensitivity of a windowed log-linear fit (+/-8%), and a relaxed-age-distribution comparison (the same inoculum start run to 440 h and measured over its last three cycles -- NOT a restart; corrected 2026-12-04, with the red-cell depletion over that window now printed so the number can be judged). Output `_data/pmr-formula-gap-<date>.txt` |
| `read-7576-goodmode.R` | login | entries 75 and 76 restricted to chains whose mean `lp__` is within 20 log units of the best: diagnostics, cycle length, `R`, and `sd_iRBC` on the retained chains, plus what dropping the off-mode chains changes. DIAGNOSTIC ONLY -- conditioning on a mode is not the posterior. Output `_data/read-7576-goodmode-<date>.txt` |
| `read-7576-goodmode-elpd.R` | login | the companion that adds PREDICTION to `read-7576-goodmode.R`: per-transition sampler diagnostics (divergences, treedepth, step size, accept, E-BFMI), R-hat with bulk AND tail ESS, estimates with Monte Carlo standard errors, and PSIS-LOO recomputed from the retained chains only (`r_eff` from those chains), with paired pointwise elpd differences against entry 75, three robustness checks (drop high Pareto k, drop the largest error group, drop the Mefloquine trial) and a per-group decomposition testing whether the gain tracks each group's fitted `sd_iRBC` against entry 76's single pooled one. DIAGNOSTIC ONLY -- a mode-conditioned LOO is a narrower predictive, not entry 76's elpd. Output `_data/read-7576-goodmode-elpd-<date>.txt` |
| `series-level-decomp.R` | login | at what LEVEL each per-series quantity really varies. Takes entry 75's 177 `log10_total0` posterior means and their posterior sds, subtracts the mean sampling variance from the observed within-group variance under each grouping (trial, trial x inoculum, trial x cohort), and splits the corrected total into between-unit, between-cohort-within-unit and genuinely within-cohort. Asserts cohorts nest in units, reports the obs-within / sampling ratio as a check on the flooring, and prints the map of every parameter's dimension. The same noise correction the audit applied to the phase. Output `_data/series-level-decomp-<date>.txt` |
| `preflight-77-79.R` | login | pre-submission check for entries 77-79. Parses `CONFIGS` out of `wockner-fit.R` and builds each data list through the DRIVER'S OWN `modifyList` path, then asserts the four group counts, the free parameter count against the declarations (reporting dof and rstan's unconstrained `upars` separately, which differ wherever a `unit_vector[2]` appears), finite `log_prob`, the gradient against central finite differences, the matrix-exponential cross-check at `n_c` 96, that entries 77 and 78 differ from entry 75's list ONLY in the fields their one change touches, and the trajectory combo count that sets the cost. Output `_data/preflight-77-79-<date>.txt` |
| `preflight-80-82.R` | login | pre-submission check for the `n_c` ladder 1024/1536/384 inside the entry-78 family. Same checks as `preflight-77-79.R`, with section 2 asserting each data list differs from entry 78's in `n_c` and NOTHING else, and section 4 projecting wall time from the `n_c^2.50` exponent measured between entries 78 and 79 (not the old `n_c^1.26` series benchmark). Output `_data/preflight-80-82-<date>.txt` |
| `read-nc-ladder-78.R` | login | the `n_c` ladder 384/768/1024/1536 inside the entry-78 family, written to be re-run as rungs land (it names the missing ones). Asserts all rungs fit the same 1130 observations; the gate with per-chain `lp__`; estimates with Monte Carlo error and the step-by-step change in `cycle_length`; PSIS-LOO with paired differences against the finest passing rung and Pareto k; the implied starting-age mean and sd from the shared Beta shapes, computed on good-mode chains for any rung that fails so a reversed-shape chain cannot drag it; and a per-chain diagnosis of any failing rung. Output `_data/read-nc-ladder-78-<date>.txt` |
| `nc-direction-mechanism.R` | login | tests why raising `n_c` LENGTHENS `cycle_length` on the real data while the single-unit simulations SHORTEN it. Profiles the real-data log posterior over `cycle_length` at two meshes with every other coordinate re-optimised by L-BFGS-B on the unconstrained scale, once including the two shared start shapes (FREE) and once holding them at entry 78's values (FIXED). Pre-registered read: FREE positive and FIXED negative confirms that the start absorbing the mesh change is what sets the sign. No new sampling. Output `_data/nc-direction-mechanism-<date>.txt` |
| `recovery-gen.R` | sourced | THE SHARED GENERATOR for both recovery arms, so they see byte-identical data. Pak structure with Kriek/Archer sequestration; truths 38.8 and 41.4 h; entry 78's fitted inoculum Beta(1.0510, 3.1890) on [0, 24 h]; `beta` 22, G 16, gen mesh 768; the real 177-series schedule over 72-216 h; per-series level sd 0.4197 and observation sd 0.3973 from entry 78. `task_cell()` interleaves the truths; 2000 fixed replicate seeds so a larger run contains a smaller one as a prefix. Fits nothing. |
| `read-recovery-expensive.R` | login | reads the expensive arm while the array is still going: names the outstanding replicates, reports the gate on all 8 chains AND a good-mode diagnostic (the off chains sit ~750 log units down, so the selection is unambiguous), the recovery bias by truth, and the head-to-head against the cheap arm's sine-wave numbers on the same datasets. Output `_data/read-recovery-expensive-<date>.{txt,rds}` |
| `recovery-truth-R.R` | login | settles WHICH generator quantity our `R` estimates before any comparison: reads the semantics off the Stan source (`A[1, n_c] = R * lambda`, `mu` = 0, so `R` is the net per-cycle multiplication), then computes the generator's four candidates -- `R0`, the asymptotic growth, and the realised total and circulating growth over 72-216 h -- and scores our fitted `R` against each. Also reports the `pak_f_for_G()` calibration mismatch (`n` defaults to 384 while the simulation runs at 768, worth -0.50% in realised growth). Output `_data/recovery-truth-R-<date>.txt` |
| `recovery-pmr-compare.R` | login | first pass at the multiplication-rate comparison, using `simstudy-methods.R`'s pooled log-linear and PMRobs. SUPERSEDED by `recovery-wockner-arm.R`: it omits PMRLC and fits PMR48 pooled rather than per subject, so its rows are not Wockner's method. Kept for the noiseless check that the log-linear estimator's error is design aliasing, not noise. Output `_data/recovery-pmr-compare-<date>.txt` |
| `recovery-wockner-arm.R` | login | **the multiplication-rate comparison to cite.** Drives `wockner-sinewave.R` (which reproduces their Table 5, with the cohort-seeds-subject ordering and the fixed OZ439 Cohort 2 period) on the recovery test's own simulated replicates via `WOCK_FILE`, and returns PMRLC, sine-wave PMR48, PMRreg and PMRobs as medians over 177 subjects, scored against `R0`. ~0.2 min per replicate. Output `_data/recovery-wockner-arm-<date>.txt` |
| `recovery-wockner-grid.R` | login | asks whether PMRLC's error varies across the truth grid as the period estimator's does. Asserts R0 is constant across the grid (it is `pak_R0_from_G(G, n)`, independent of the cycle length) so the target cannot move underneath the test; runs the same `wockner-sinewave.R` driver at 13 truths from 38 to 44 h; tests a line against each cell's own standard error; and decomposes the bias into the fitted-to-true growth ratio and period ratio to show which carries it. Per-replicate fits are cached by tag, so a re-run is seconds. Output `_data/recovery-wockner-grid-<date>.txt` |
| `recovery-nuisance.R` | login | recovery of every NON-headline parameter in the expensive arm -- the two shared Beta start shapes, `sd_iRBC`, `sigma_total0` and `delta_total0` -- against the truths `recovery-gen.R` set. Also uses the generator's HOMOGENEOUS observation error as a null for how much of the real data's 13-group `sd_iRBC` spread is estimation noise. Output `_data/recovery-nuisance-<date>.txt` |
| `phase-spread.R` | login | how much phase difference the per-unit fits implied, with CIRCULAR statistics rather than a linear min-to-max: per-unit circular means, the circular sd and resultant length, the largest pairwise separation the short way round, and the between-unit spread after subtracting each unit's own posterior uncertainty. Covers entries 63 and 54, the only two fits with a per-unit phase. Output `_data/phase-spread-<date>.txt` |
| `mode-barrier-profile.R` | login | whether the expensive arm's two modes are separated in the POSTERIOR or only along the straight line between them. Compares a slice (linear interpolation of the unconstrained vector) with a profile (`cycle_length` fixed on a grid, shape and location re-optimised). **Holds the variance scales**, because a hierarchical model's joint density is unbounded as a scale goes to zero and an unconstrained optimiser finds that spike -- a first version returned profile values above the global mode. Output `_data/mode-barrier-profile-<date>.txt` |
| `read-recovery-mesh.R` | login | reads the mesh arm (SLURM 35653): generated at `n_c` 450 and 1009, fitted at 768, truth 41.4 h. Gate on all 8 chains and on retained chains, recovery of `cycle_length` and `R` by generating mesh against the matched-mesh arm, and the fitted start shapes. Output `_data/read-recovery-mesh-<date>.txt` |
| `recovery-phase-check.R` | login | pre-flight for the phase-jitter arm and the calibration fix: that `SD_PHASE` 0 reproduces the already-fitted datasets byte for byte under the old calibration, that passing `n` moves realised growth +0.50% to exactly the target, that the drawn phase sd is right and barely changes the marginal level spread, and that interpolating a shifted trajectory off the 0.25 h grid costs 5e-4 log10 against 0.3973 of observation noise. |
| `recovery-cheap-matched.R` | login | the CHEAP arm on the expensive arm's own datasets: the sine-wave fit and peak-to-peak on the 12 matched replicates per truth (paired with the cluster fits), the same at 200 replicates for precision, and an attenuation curve over a truth grid with its least-squares slope and inversion. Minutes, never blocked behind the cluster. Output `_data/recovery-cheap-matched-<date>.txt` |
| `recovery-expensive.R` | SLURM | the EXPENSIVE arm: entry 78's model fitted to those datasets. One array task is one (truth, replicate), so outputs are written as each finishes and a line is appended to `_data/recovery-expensive-progress.txt`. chain/merge/check modes matching `wockner-fit.R`, so `wockner-fit-pinned.sh` runs it via `WOCKFIT_SCRIPT`. `RECOV_PRIOR` selects flat (default, verified within 1.205x of flat), wide48 or prod. Outputs under `_data/recovery/` |
| `read-78-79.R` | login | reads entries 78 and 79 against entries 75 and 71: asserts all four fit the same 1130 observations, the gate (both conventions, all-monitored and model-parameters-only), per-chain `lp__`, estimates with Monte Carlo error, PSIS-LOO with the designed paired contrasts, the `sd_iRBC` ladder 1/13/27 with recovery fractions, a per-trial test of whether entry 75's cohort scales scatter by more than their own posterior uncertainty, Pareto k, and entry 79's per-chain failure diagnosis with a good-mode LOO marked diagnostic-only. Output `_data/read-78-79-<date>.txt` |
| `compare-78-79.R` | login | entries 78 and 79 side by side: design and dof, per-chain `lp__`, R-hat under both conventions with bulk and tail ESS, per-transition behaviour and cost (treedepth, step size, accept, E-BFMI, leapfrogs, ms per gradient), estimates with Monte Carlo error for all six shared parameters, `sd_iRBC` under the two different groupings, and PSIS-LOO with Pareto k and paired differences. Entry 79 appears as both the failed fit and its 7 good-mode chains, neither reportable. Output `_data/compare-78-79-<date>.txt` |
| `simstudy-cheap-arm.R` | login | the recovery test for the CURRENT methods: 26 cells (burst size 16/22/34, cycle 40/48 h, per-cycle growth 4-24 with invasion fraction <= 0.85) x 100 replicates, generated from `simgen-pak.R` on the real 177-series design and 72-216 h window, scored with `simstudy-methods.R`. Outputs `_data/simstudy-cheap-arm-<date>.txt` and the per-replicate draws in the matching `.rds` |
| `series-structure.R` | login | tests whether `sd_iRBC`'s 27 groups are absorbing something the mean model cannot express. Decomposes entry 75's residuals against per-series PHASE and per-series CYCLE-LENGTH signatures, sizes both, splits the phase variance over `grp_init` and `grp_sd`, and correlates `sd_iRBC` with within-cohort phase spread. Output `_data/series-structure-<date>.txt` |
| `timing-error.R` | login | how much sample-timing error the data imply. Separates per-OBSERVATION jitter (heteroscedastic in `|s(t)|`, bounded here at ~2.8 h and consistent with zero) from a per-SERIES offset (the coherent 3.51 h shift), via the exchange rate between hours and log10 units, a regression of squared residual on `s^2`, and residual sd by quintile of `|s|`. Output `_data/timing-error-<date>.txt` |

**For the recovery test specifically, read `claude/recovery-test-map.md` first.** It names the arms, lists every script in both repos in dependency order, gives the output-naming tokens, and says which of the older `simstudy*`/`unitsim*` scripts are superseded and why.

- `start-shape-feasible.R` — what the `start_alpha >= 1` bound in
  `archer_fit.stan` forbids: it caps sd/mean rather than putting a floor
  under the mean, entry 78 sits at 98% of that cap, no sub-window narrower
  than 24 h can reproduce entry 78's start, and the biological requirement is
  `start_beta >= 1` alone. Output `_data/start-shape-feasible-<date>.txt`.

- `start-alpha-below-one.R` — whether `start_alpha` can be freed to
  `<lower=0>`: the Beta allows it, but `windowed_beta_starts()`'s 5-point
  Gauss-Legendre rule does not, and the error is confined to compartment 1.
  Measures it and tests the `x = u^(1/a)` substitution that fixes it. Output
  `_data/start-alpha-below-one-<date>.txt`.

- `preflight-start-dist5.R` — pre-flight for `start_dist` 5, the hierarchical
  start location over `grp_start`: the quadrature against exact `pbeta`
  including `start_alpha` below 1; that `grp_start` joining the trajectory
  combo key leaves the partition identical when it equals `grp_init`; that
  saved data lists still load through `archer_fit()`'s back-fill; group and
  free-parameter counts; log_prob, gradient against finite differences, and
  the matrix-exponential cross-check; that `sigma_start_m` at zero makes the
  27-group and 14-group fits identical; and that `start_alpha` below 1
  reaches starts the old bound forbade. Output
  `_data/preflight-start-dist5-<date>.txt`.

- `msrung-fit.R` — fits the (mean, spread) rung, `start_dist` 6, from the
  STANDALONE-compiled `_scripts/stan-rung/archer_fit_pooled_both_ms.stan`
  rather than the installed package, so it can be run while an array is
  using the installed binary. Same chain/merge contract as `wockner-fit.R`,
  so `wockner-fit-pinned.sh` drives it through `WOCKFIT_SCRIPT`.
  `MSRUNG_FOLD` is 0 for all 1130 observations or 1..4 for the FOUR-fold
  cohort mask. It builds the data list with entry 85's own arguments and
  ASSERTS that it differs from entry 85's in exactly four fields. Outputs
  `_data/wock-{chain,fit,data}-msrung[_kq<k>]<suffix>.rds`.
- `preflight-msrung.R` — validates the rung before any of it runs: the data
  list against entry 85's, the free parameter count (224), the band
  transform round-tripping entry 85's own (a, b), Stan's transform against
  the same arithmetic in R, `log_prob` and the gradient against finite
  differences, and that a one-level `grp_start` zero-sizes the spread
  hierarchy. **Compiles the model IN-SESSION** (~4 min) because rstan's
  post-hoc functions fail on a stanmodel read back with `readRDS`. Output
  `_data/preflight-msrung-<date>.txt`.
- `stan-rung/archer_fit_pooled_both_ms.stan` — the package's
  `archer_fit_pooled_both.stan` with `start_dist` 6 added: the start SPREAD
  hierarchical over `grp_start` alongside the mean, sampled as its position
  in the band its own mean allows so the `start_beta >= 1` and
  `start_shape_cap` limits hold by construction. NOT installed; compiled to
  `_data/stanmodel-pooled_both-ms.rds`.
- `resid-start-spread.R` — entry 85's residuals, asking whether the shared
  `start_beta` misfits any trial. Recovers z^2 exactly from `log_lik` and
  `sd_iRBC`, so it works in |z| and cannot say WHICH WAY a misfit goes.
  Per-trial error scales against the forced start sd; mean |z| and z^2;
  mean |z| by phase quarter with a permutation null; and the same after
  removing a per-trial linear time trend, which is necessary because a 12 h
  grid against a 41.954 h cycle aliases phase against time. Output
  `_data/resid-start-spread-<date>.txt`.
- `signed-resid-amplitude.R` — the direction the |z| diagnostic cannot
  give. Replays entry 85's draws through
  `_scripts/stan-gqs/archer_fit_pooled_both_yhat.stan` with `rstan::gqs()`
  to get fitted values (no refit, and the model is compiled STANDALONE so a
  running array keeps using the installed binary), then reports the slope
  of the signed residual on the model's own predicted oscillation: positive
  means the data oscillate more than the model, which a start too wide
  would cause; negative means the model over-oscillates, which a start too
  narrow would cause. Caches the fitted values in
  `_data/yhat-pb_start13_sd13_nc768.rds`. Output
  `_data/signed-resid-amplitude-<date>.txt`.
- `stan-gqs/archer_fit_pooled_both_yhat.stan` — the package's
  `archer_fit_pooled_both.stan` with exactly two additions, a `y_hat`
  declaration and its assignment beside `log_lik` on the same
  log10(y + 1) scale. NOT installed; compiled standalone to
  `_data/stanmodel-pooled_both-yhat.rds`.
- `recovery-expensive.R` — **gained `RECOV_MODEL` and `RECOV_INIT` on
  2026-12-13/14.** `RECOV_MODEL=start13` fits ENTRY 85's model instead of
  entry 78's and tokens it `-m85`; `RECOV_INIT=validated` starts every
  chain from `_data/recovery/init-start13.rds` and tokens it `-vinit`.
  `RECOV_INIT=interior` is the 2026-12-07 attempt that does NOT work and is
  kept only as a record of what was tried.
- `make-init-recovery-m85.R` — the validated init for the entry-85
  expensive arm, built from the pilot's agreeing chains. Sets ONLY the four
  start parameters, so `logit_cl` stays on Stan's random init and the
  quantity being recovered is untouched; the start is legitimate at both
  truths because the generator fixes it regardless of cycle length. Writes
  `_data/recovery/init-start13.rds`. Output
  `_data/make-init-recovery-m85-<date>.txt`.
- `diagnose-recovery-m85.R` — the per-chain read of an entry-85 recovery
  fit, which is what separates a rival mode from a chain that fell off the
  model, with the signature set against the two failures already on record.
  Output `_data/diagnose-recovery-m85-<date>.txt`.
- `read-sdstartm.R` — the `sd_start_m` sensitivity: entry 85 against entry
  106, which differs in that one field. Asserts the data lists differ
  nowhere else, then the gate, the location on the logit and hour scales,
  the 13 trial means, and paired elpd. Output
  `_data/read-sdstartm-<date>.txt`.
- `kfold-cohort-folds.R` — the cohort-level k-fold assignment, defined once
  and sourced by `wockner-fit.R` so the mask the fits use and the assignment
  the reader reports cannot drift. 5 folds, every one of the 27 trial x
  cohort groups held out exactly once, and **no trial losing two cohorts in
  one fold**, so entry 85 always keeps a trial-mate of whatever it must
  predict; folds are balanced on observation count, deterministic, no seed.
  Run directly it prints the assignment and its balance and writes
  `_data/kfold-cohort-folds.csv`. Output
  `_data/kfold-cohort-folds-<date>.txt`.
- `preflight-kfold-cohort.R` — checks entries 86-105 before any of them
  runs, against the DRIVER (`WOCKFIT_MODE=data`) rather than a copy of its
  code: that the 20 configs sit at 86-105 and entries 78/83/84/85 have not
  moved; that the whole-cohort masks partition the 1130 observations and
  each anchored mask is its whole-cohort mask minus one point per series;
  that a masked data list differs from its unmasked parent in `hold_out`
  and nothing else; which trial goes dark in each fold; and that all 8
  jittered inits give a finite log_prob on the masked data. Output
  `_data/preflight-kfold-cohort-<date>.txt`.
- `submit-kfold-cohort.sh` — submits the k-fold: `kfc` (entries 86-95,
  whole cohort), `kfa` (96-105, first point of each series kept) or `both`
  (kfa queued behind kfc). 64 CPUs and 64 GB per task at `%2`, which is
  exactly the half-node budget; seed 20261209 and suffix
  `-pinned-s20261209`. Prints the sbatch line it uses.
- `read-kfold-cohort.R` — scores the k-fold. The gate for all 10 fold fits
  per mask; each held-out observation's log predictive density from the
  fold fitted without its whole cohort, summed and paired between entries
  84 and 85, split into the 22 cohorts in multi-cohort trials and the 5
  single-cohort ones; cohort by cohort; a leave-one-TRIAL-out jackknife of
  the headline, which is a reported sensitivity and not a re-decision; and
  the verdict stated against the pre-registered rule. Saves the pointwise
  held-out elpd to `_data/kfold-cohort-pointwise-<date>.rds`, so further
  sensitivity needs no re-reading of the 10 fits. `KFOLD_SUFFIX` and
  `KFOLD_MASKS` select which fits to read. Output
  `_data/read-kfold-cohort-<date>.txt`.
- `read-83-85.R` — **the current reader for the start-location ladder**,
  superseding `read-83-84.R`. Entries 78, 83, 85 and 84 (the reseeds, suffix
  `-pinned-s20261209`) read together: the convergence gate with each fit's
  per-chain mean `lp__` and its max R-hat in the failed 2026-12-08/09 run,
  `cycle_length` and `R`, the start shapes in hours against the
  `start_alpha >= 1` ceiling with the share of draws below 1,
  `sigma_start_m` converted to hours with every group mean, and elpd with
  all six paired contrasts. NO mode selection anywhere — all 8 chains
  throughout, which is what the reseeds earned. Output
  `_data/read-83-85-<date>.txt`.
- `decomp-85-vs-84.R` — where the start-location spread sits, on the
  CONVERGED entry 84: the noise-corrected decomposition of its 27 group
  means into between-trial and between-cohort-within-trial, all 8 chains,
  redoing what `diagnose-83-84.R` section 6 did on a fit that failed the
  gate; then entry 85's 13 trial means beside entry 84's cohort means
  averaged within trial. Output `_data/decomp-85-vs-84-<date>.txt`.
- `read-83-84.R` — **SUPERSEDED by `read-83-85.R`.** Entries 78, 83 and 84
  read together: the convergence
  gate, `cycle_length` and `R`, the start shapes and what they imply in
  hours against the `start_alpha >= 1` ceiling, `sigma_start_m` converted to
  hours with the 27 per-cohort means, and elpd. Sections 3 and 4 use
  good-mode chains, sections 2 and 5 pool every chain and say so. Output
  `_data/read-83-84-<date>.txt`.
- `diagnose-83-84.R` — why `start_dist` 5 failed the gate: chain by chain
  `lp__`, `cycle_length`, shapes and divergences; whether `start_a` actually
  goes below 1; `sigma_start_m` against its own prior on the logit scale AND
  in hours; elpd recomputed on good-mode chains, which reverses every
  contrast; and a noise-corrected decomposition of the 27 group means into
  between-trial and between-cohort-within-trial. Output
  `_data/diagnose-83-84-<date>.txt`.

- `make-init-83-85.R` — initial values for the entry 83/84/85 reseeds, taken
  from the good-mode posterior mean of the matching fit; entry 85's 13
  `z_start_m` are entry 84's 27 averaged within trial. The template comes
  from `rstan::get_inits()` on a handle built on the config's own data list,
  so names, shapes and zero-sized declarations are right. Writes
  `_data/init-<config>.rds`, which `WOCKFIT_INIT=auto` picks up. Output
  `_data/make-init-83-85-<date>.txt`.


- `make-init-fn.R` — the jitter applied to chain 2 and up when a fit is
  given explicit inits. Sourced by BOTH `_scripts/wockner-fit.R` and
  `_scripts/make-init-83-85.R` so the driver and its validator cannot drift
  apart; `jit_keep()` never sets a shape, which is the bug that lost SLURM
  35763. No output of its own.
