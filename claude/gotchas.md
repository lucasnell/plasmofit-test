# Gotchas that have bitten more than once

*Detail file. Orientation and settled decisions are in the repo-root
`CLAUDE.md`; current status in `PROJECT_INDEX.md`; live work in `TODO.md`;
the last session in `handoff.md`. (These four replaced `claude/CLAUDE.md`
as the top layer on 2026-10-07.)*

- **ALWAYS use the pinned layout for sampling (repo-root `CLAUDE.md`).**
  The simulation study packed one single-threaded chain per core, 96 at once,
  on a quiet-node benchmark's throughput-per-core figure; under that load its
  `n_c` 384 chains ran ~9x slower per gradient than pinned (260 against 28
  ms). Benchmark under the load the job will actually see, or just pin.
- **`.libPaths()` at the top of `wockner-fit.R` points at the cluster library.**
  Locally that path does not exist and the call drops the user library, so
  `library(rstan)` fails. The script is cluster-only as written; neutralize that
  line to source it on a laptop.
- **DSO liveness.** `unconstrain_pars`, `log_prob`, `grad_log_prob` and
  `get_num_upars` need a live compiled model. A `readRDS`'d fit gives "the model
  object is not created or not valid". Workaround is a throwaway fit in the
  current session used as the handle. This is why `summarize_fit()` computes
  `sec_per_grad` and `fit_cond` on the cluster rather than later.
- **`packageVersion("plasmofit")` can lag the source tree.** Do not trust it to
  tell you which Stan code is compiled in.
- **Single-chain runs break array indexing.** `rstan::extract(fit,
  permuted = FALSE)[, , "lp__"]` collapses to a vector when there is one chain,
  so `ncol()` returns `NULL`. Fixed in `summarize_fit()`, but the same trap is
  easy to reintroduce; use `drop = FALSE` or `apply(..., 2, ...)`.
- **Do not lean on `fit_cond`.** It is reported because it is cheap, but it has
  already failed to flag real trouble in this model. R-hat, divergence counts,
  `div_by_sigma` and per-chain parameter means are what actually caught the
  bimodality.
- **`~/.Renviron` on the cluster overrides `R_LIBS` passed on the command
  line.** It hard-sets `R_LIBS` and `R_LIBS_USER` to `/home/lan68/Rlibrary`,
  while the Stan toolchain (`rstan`, `rstantools`, `StanHeaders`) lives in
  `/home/lan68/R/x86_64-pc-linux-gnu-library/4.6`. `R CMD INSTALL` of
  `plasmofit` therefore fails to find `rstantools` no matter what `R_LIBS` is
  exported. Prefix the command with `R_ENVIRON_USER=/dev/null`; do not edit
  `.Renviron`, other work depends on it.
- **Do not reinstall `plasmofit` while a fit job is running.** `R CMD INSTALL`
  moves the live package directory into `00LOCK-plasmofit` before writing the
  new one, so for a window the path does not exist; a running R process that
  lazy-loads from `R/plasmofit.rdb` in that window dies. Wait for `squeue` to
  clear, or sequence the install behind the job. There is a second reason on
  this project specifically: a reinstall recompiles the Stan models, and the
  anchor regression test needs its null run to differ from the rebuilt fit by
  the sampler seed *alone*. Installing mid-run would confound seed with
  recompilation and invalidate the null.
- **Never interrupt `R CMD INSTALL`.** It moves the live package directory
  aside into `00LOCK-<pkg>` and restores it at the end. Killing it mid-way
  leaves an empty live directory and the only good copy inside the lock.
  Recovery is `rmdir` the empty directory, `mv` the lock's copy back, then
  remove the lock.
- **`tapply()` returns a 1-d array, and `unname()` does not strip `dim`.**
  Anything built that way and handed to Stan arrives as an array rather than
  a vector. Use `as.numeric()`. This bit `anchor_log10_total0`.
- **A `pooled_cl` fit has no between-trial `cycle_length` variation**, so
  `cor(per_trial$cl_mean, obs_per_series)` is 0/0 and returns `NA`, and
  `quantile()` on the result errors. `wockner-schedule-sim.R` guards this
  with an `sd(...) > 1e-8` check; the analyze script carries such replicates
  through the recovery sections and drops them from the correlation ones.
- **Refitting to rebuild a summary is unnecessary.** `SCHEDSIM_REBUILD=1`
  makes `wockner-schedule-sim.R` read the saved fit instead of sampling,
  which turns a 4 h job into a minute.
- **Do not compare a point-estimate correlation against a distribution of
  per-draw correlations.** The first conditions on the per-trial estimates as
  if known; the second is attenuated by their uncertainty. Mixing them
  produced a `P = 0.0000` that meant nothing. The correct comparisons are
  0.16-0.19. The analyze script reports the two separately and says why.
- **Do not index one list by a gate computed from a re-sorted copy of it.**
  `wockner-schedule-sim-analyze.R` built its health table, `arrange()`d it,
  then used `res[ok]` on the unsorted `res`. `list.files()` orders by locale
  collation, where `wide_bshape-rep1` precedes `wide-rep1`, while
  `arrange(arm, rep)` puts it after; 13 of 22 rows were misaligned, so the
  convergence gate **kept** a replicate with R-hat 1.23 and dropped one that
  had converged. Latent until arms with underscores existed, so results from
  before that are unaffected. The script now keeps the health table in `res`
  order, sorts only for printing, and `stopifnot`s the alignment on both
  sides of the filter.
- **Never edit a script while a job is reading it.** `Rscript` reads a source
  file incrementally rather than parsing it all up front, so editing the file
  shifts byte offsets under a running process and it parses garbage. This ate
  two 1.5-hour fits: jobs 28896 and 28897 started at 10:11:01,
  `wockner-schedule-sim.R` was edited at 10:11:49, and both died at the
  summary stage an hour and a half later with `Error: unexpected ')' in
  "... span_h = max(time) - min(time)) |>P)"` -- text that appears nowhere in
  the file. The same hazard applies to bash scripts. Check `squeue` before
  editing anything a running job sources, or copy the script and submit the
  copy. **Recovery is cheap**: the fit is written before the summary, so
  `SCHEDSIM_REBUILD=1` with the same environment rebuilds the summary in a
  minute instead of refitting.
- **`unconstrain_pars()` needs an entry for every DECLARED parameter, even a
  zero-sized one.** Since the inoculum anchor was added, all four Stan
  programs always declare `delta_total0` and `sigma_total0`; with the anchor
  off they are `array[0]`, contribute no draws, and `rstan::extract` returns
  nothing for them -- but omitting them from the list still fails with
  "variable does not exist". `wockner-fit.R`'s `draw_as_list()` adds them at
  length 0 when `fit@model_pars` says the model has them, which also keeps
  fits compiled before the change working. This broke `grad_time()` and
  `fit_cond()` for **every** config, anchored or not, and the posterior
  regression test could not have caught it because that only compares draws.
- **A length-one container comes back from `extract()` without a `dim`.**
  `x[i, ]` on an (iterations x 1) matrix is a bare scalar in R, so Stan reads
  "dims declared=(1); dims found=()". Use `array(x[i, ], d[2])`, which is
  correct for every length and not a special case.
- **Data-list overrides bypass `archer_stan_data()`'s recycling.**
  `wockner-schedule-sim.R` writes each arm's overrides into the already-built
  list. Some entries are per-`grp_init` **vectors** in the Stan data block
  (`sd_log_b_shape`, `sd_log10_total0`, `mean_log_b_shape`,
  `mean_log10_total0`) and some are true scalars (`sd_logit_cl`, `sd_bs_cl`).
  A scalar written over a vector entry gets as far as data initialization and
  dies with "mismatch in number dimensions declared and found in context".
  The script now recycles to the existing entry's length and errors on an
  override that is not in the list at all.
- **Two fits of the same model are never bit-identical across a recompile.**
  Rebuilding the DSO can reorder floating-point operations and HMC turns a
  last-bit difference into a different trajectory within a few leapfrog
  steps. Any regression test on a Stan change has to compare *posteriors*,
  scaled by Monte Carlo error, against a null of two runs of identical code
  with different seeds -- not draws, and not a flat band on posterior sds.
  See `findings.md`, "Regression test for the anchor".
- **Leave-one-trial-out strains `loo`.** Dropping a whole trial perturbs the
  posterior far more than dropping one observation, so Pareto k goes bad (8 of
  13 trials on a trial run). High k there means the approximation failed, not
  that the model is bad; a trustworthy answer needs K-fold refitting, 13 fits.
- **The saved `wock-fit-LOO-<cfg>.rds` is NOT a bare `loo` object.** It is a
  two-element list, `observation` and `trial`, and handing it straight to
  `loo::loo_compare()` fails with "All inputs should have class 'loo'".
  `wockner-prior-panel.R` has a `pick()` helper for exactly this; copy it
  rather than rediscovering the error. Take `observation` -- trial-level
  `loo` is broken on these data anyway, Pareto k > 0.7 for all 13 units in
  every model.
- **`wockner-fit.R` does not pin the nuisance priors.** It inherits
  `archer_stan_data()`'s defaults, so a change to
  `mean_log_b_shape`/`sd_log_b_shape`/`mean_log10_total0`/`sd_log10_total0`
  in the package would silently redefine what `no_pool` and `pooled_cl` mean
  and break the eight-fit panel's baseline without any error.
  `wockner-schedule-sim.R` and `wockner-ppc-trend.R` *are* pinned; this one
  is not, deliberately, because `np_anchor` passes `inoc_size`, which
  replaces the `log10_total0` prior, and whether `archer_stan_data()` accepts
  both together has never been tested. **Test that before pinning it.**
  Related: the package default `sd_log10_total0 = 0.25` is known to be
  indefensible -- it implies a 647% establishment fraction and costs 104.7
  elpd -- and was left in place by decision, not oversight.
- **Fits from different package builds are not bit-comparable, and this has
  already happened mid-project.** Schedule-simulation replicates 1-3 predate
  the inoculum anchor; replicates 4-5 postdate it, and the anchor added
  `delta_total0`/`sigma_total0` declarations to all four Stan programs. With
  the anchor off those are `array[0]` and contribute nothing, so the model is
  mathematically identical and pooling across noise replicates is fine. Do
  not use replicates from both sides of that change in any bit-exact
  regression test.
- **A new arm in `wockner-schedule-sim.R` does not automatically reach the
  paired tables.** `wockner-schedule-sim-analyze.R` filtered on a literal
  `arm %in% c("default", "wide_bshape", "wide_total0", "wide_nuis")`, inlined
  in two places, so `cl_move` and `cl_wide_move` ran, converged, and appeared
  in the health and recovery sections while being silently absent from the
  thread 2 paired contrast -- no error, just missing rows. It is now the
  named constant `PAIRED_ARMS`, defined once. **Add a new arm there when you
  add it to `ARMS`.**
- **Bound overrides must go through `archer_stan_data()`, not the arm's
  `data` list.** `min_cl`/`max_cl` feed
  `mean_logit_cl = logit((cl_prior_center - min_cl) / (max_cl - min_cl))` and
  the Erlang-window check, so writing them over the already-built data list
  leaves every derived field describing the old bounds and produces a wrong
  fit with no error. `wockner-schedule-sim.R` arms take a `build` list for
  this; `data` is still applied afterwards for true pass-through entries.
- **Moving the cycle-length bounds costs convergence.** Three of six
  bound-geometry replicates failed the R-hat gate, one badly (1.32, 513
  divergences). Tight bounds are worth real compute per the package docs, and
  `max_cl = 55` reintroduced a boundary mode once. Budget for refits on new
  seeds in any bound experiment.
- **`R CMD INSTALL` reuses stale `src/*.o`, so a Stan change can install a
  binary that ignores it.** After editing a `.stan` file, the regenerated
  `src/stanExports_*.h` was correct and `stanmodels[[...]]@model_code`
  contained the new code, but the compiled object files were reused from an
  earlier build and the fitted model silently ignored the new data entries --
  Stan discards unknown data fields without complaint, so there was no error
  anywhere. A fit with `b_shape = 400` returned `b_shape` = 114, not 400.
  **Use `R CMD INSTALL --preclean`, or `rm src/*.o src/*.so` first**, and
  **verify against the installed binary, never the source**: check that the
  new parameter appears in `fit@model_pars` and that a fit actually honours
  the new argument. Checking `@model_code` is not enough -- it was right while
  the binary was wrong.
- **A `00LOCK-plasmofit` directory during a running install is normal.**
  `R CMD INSTALL` creates it at the start and removes it on a clean finish.
  Do not delete it to "clean up" while an install is in flight. It is only a
  problem if it outlives the install, and then the recovery is the one in the
  "Never interrupt `R CMD INSTALL`" entry above: `rmdir` the empty live
  directory, move the lock's copy back, then remove the lock.
- **A FAILED SLURM state does not mean no output.** Thread 1 sat blocked for
  over a week on a null run recorded as FAILED; the job had died at the
  summary stage *after* writing its fit, and the file had been on disk the
  whole time. The fit is always written before the summary, and
  `SCHEDSIM_REBUILD=1` regenerates a missing summary in a minute. **Check
  `_data/` before re-running anything a failed job was supposed to produce.**
- **Editing the data-building step of `wockner-fit.R` changes the group level
  ORDER, which silently invalidates every entry-wise comparison across that
  change.** Adding `group_by(id) |> arrange(time, .by_group = TRUE)` for the
  Design A hold-out mask reordered the rows, and although
  `archer_stan_data()` sorts internally, the factor levels it derives came
  out in a different order. The level SETS are identical, so every fit is
  internally correct and anything averaged over groups is unaffected --
  `cycle_length` agreed to 0.06 h. But `sd_iRBC[6]` then names a different
  (trial, cohort) group in the two fits, and comparing them index by index
  compares unrelated quantities: thread 6's drift read **mean |z| 25.5, max
  272** against a null of 0.85. Realigned by level name it is **0.79**.
  - Check `identical(attr(d, "levels"), attr(d2, "levels"))` before any
    entry-wise comparison of two fits. `_scripts/drift-realign.R` does the
    remapping, and note it must key on the FIRST index only -- `b_off_vec` is
    `array[n] unit_vector[2]`, so keying on block length skips it and leaves
    max |z| at 53.
  - **This happened because the script was edited while a job was reading
    it**, which is the hazard recorded three entries above. The job did not
    die, as that entry warns it might; it completed and produced a fit that
    was correct but not comparable. **A clean exit is not evidence the edit
    was safe.**

## A per-leapfrog cost probe is a lower bound, not an estimate

`_scripts/nc-sizing.R` timed short fits at `n_c = 96` and 192 and reported the
per-leapfrog cost ratio, 1.81x, which it got right. The production fit still
took **2x longer than predicted** (5 h 47 against ~2.9 h) because the leapfrog
count per iteration ALSO rose, 223 -> 390: a harder posterior geometry needs
more gradient evaluations, not just costlier ones.

**Cost = (cost per gradient) x (gradients per iteration) x iterations.** A
probe with a fixed short iteration count measures only the first factor, and
the second moves in the same direction whenever the change makes sampling
harder. Treat such a probe as a lower bound, or run it long enough for the
step size to adapt and read the leapfrog count too.

## `gqs()` needs the parameters block, which the saved fits do not keep

Re-running generated quantities on an existing fit (to get `max_rel_diff`
without refitting) fails with `subscript out of bounds`. `as.matrix(fit)`
returns parameters, transformed parameters, and generated quantities, but
`rstan::gqs()` wants exactly the `parameters` block -- and `archer_fit()` does
not monitor the raw ones (`b_shape_free` is absent; only the transformed
`b_shape` is saved), so they cannot be reconstructed from a saved fit.

If a generated quantity has to be evaluated at the posterior, monitor the raw
parameters at fit time. Otherwise fall back to a short fresh run with the flag
on, and say in the write-up that it is a probe over the sampled region rather
than the posterior.

## A high R-hat can be one stuck chain, and the majority is not the answer

SLURM 29635 returned max R-hat 6.13 and 8.34. The cause was not general
mixing failure: three of four chains agreed closely (`cycle_length[1]` =
42.18, 42.28, 42.10) while one sat 96 log-posterior units below them at
43.09. `lp__` **by chain** showed this immediately where the summary R-hat
did not.

Two things follow. First, **check `lp__` per chain before diagnosing**: a
single number cannot distinguish "all chains lost" from "one chain stuck",
and the fixes differ -- the first wants reparameterisation, the second wants
inits, a seed, or more warmup. Second, **the agreeing majority is not a
result**. Dropping the outlier chain and reporting the other three is
choosing the chains that give a tidy answer, which is exactly the thing this
project does not do. Refit.

Also: when `calc_log_lik` is on, a stuck chain breaks the LOO as badly as the
parameters -- `log_lik` entries here had R-hat near 6, so `loo_compare` on
that fit was meaningless even though it printed cleanly with only a quiet
`k_psis > 0.7` flag.

## `mat_exp_series` needs strictly increasing times, and fails silently inside an optimiser

A unit's rows are many series sharing a handful of sampling times, so passing
the observation times straight in gives a vector that is neither sorted nor
unique. `mat_exp_series` rejects it:

> Error: The array 'ts' is not strictly increasing. Element 7 is 120 while
> element 6 is 192

Inside a `tryCatch` that returns a large sentinel on error, which is the
normal way to write an objective function, **this does not look like an
error**. Every parameter set returns the sentinel, the optimiser reports
convergence, and the fit comes back with an identical implausible
log-likelihood for every model and every `n_c`. The first run of
`_scripts/decay-law-test.R` produced exactly that: five rows of −1e10.

Pass `sort(unique(times))` and index back with `match()`. And when an
objective returns the same value for every configuration, suspect the
objective before the model.

## Trajectory cost is roughly CUBIC in `n_c`

Measured, one `mat_exp_series` call: **0.0148 s at `n_c` = 96, 0.153 at 192,
1.18 at 384, 9.21 at 768** — about 8x per doubling, because the matrix
exponential is over a `2*n_c` square.

This is the budget that governs every `n_c` experiment. It is why the
production fit at `n_c` = 384 took 24.5 h against 1.6 h at 96, why the
decay-law test is a 14-task array rather than one job, and why `n_c` = 768 is
not in any grid. Anything that multiplies the trajectory count — quadrature
nodes, replicates, a profile scan — multiplies that cost on top.

Related: `claude/gotchas.md`, "A per-leapfrog cost probe is a lower bound".
The two compound, since a harder geometry also needs more gradients.

## A killed run can still leave a results file that looks valid

`_scripts/decay-law-test.R` writes one RDS per unit, with five rows, at the
very end. A smoke test run with a reduced `n_c` grid completed its three fits
and wrote a **3-row** file under the same name before being killed. The real
SLURM task for that unit was still running and had not written yet, so for
about an hour a stale file sat in `_data/` that the reader would have treated
as a finished unit -- silently dropping both `n_c` = 384 rungs from that
unit's comparison and changing which model won there.

Two habits, both now built in:

- **Name scratch runs differently from production runs**, or run them in a
  separate directory. A smoke test that writes to the production path is a
  trap even when it is deleted afterwards, because the window between writing
  and deleting is live.
- **Make the reader assert the expected shape**, not just the presence of a
  file. `decay-law-read.R` now stops if any unit does not have exactly five
  rows. A file existing is not evidence that the run that produced it
  finished, or that it was configured the way the current script is.

## A nested model that scores worse is an optimiser failure, not evidence

In the decay-law test (SLURM 29684) model B contains model A at sigma = 0, and
both maximise over the same `n_c` grid in practice, so `ll_B >= ll_A` must hold
in exact arithmetic. Six of 14 units came back with `ll_B < ll_A`, the worst by
0.521 log-likelihood units. The pre-registered reading rule counted those as
wins for A, which they cannot be.

Two lessons, the second more useful than the first.

- **When one model nests another, state the inequality in the reader and
  assert it.** `_scripts/decay-law-read.R` had the nesting written in its own
  header comment from the start and still did not use it. The check is one
  line and it converts a silent misreading into a visible diagnostic.
- **The violations are the measurement.** Their magnitude is the optimiser's
  noise floor on that surface, and nothing smaller than the floor counts as
  signal. That turned an ambiguous 8-to-6 sign split into a clean statement:
  1 of 14 units clears the floor.

The cause here is warm starts, or the lack of them: `fit_unit()` starts the
larger model from two fixed points rather than from the smaller model's
solution. **Start a nested model's optimiser at its special case**, with the
extra parameter at the boundary, and the violation becomes impossible.

## Every cost extrapolation in this project has come in low

The decay-law array was estimated at 6-9 h per task from model A's measured
cost times a factor for model B's quadrature nodes. It ran **9-21 h**, 2.3x
low on the slowest task. The quadrature multiplies the cost per likelihood
evaluation, but adding a parameter also changes the optimiser's path and so
the *number* of evaluations, which the factor does not capture. This is the
same failure mode as the per-leapfrog probe recorded above: a cost model that
holds the iteration count fixed measures only one of the two terms.

**Four misses, all in the same direction**, which is why this is a rule and
not an anecdote.

| what was extrapolated | predicted | actual | factor |
|---|---|---|---|
| production fit, from a per-leapfrog probe | — | — | 2x |
| model B at `n_c` = 384, from model A's cost | 6-9 h | 9-21 h | 2.3x |
| `n_c` = 1024, from the cost at 128-384 | ~25 s | 237 s | ~9x |
| `b_shape` ladder at `n_c` = 384, from entry 40's 20.4 h | ~20 h | 38.5-71.8 h | 1.9-3.5x |

The fourth has the same anatomy: cost tracked how often the sampler hit its
tree-depth cap, which varied with the pin from 0.1% to 84.9%, and the one
run used to size the array sat mid-range at 34%.

The third is the clearest: it is the **same model, same machine, same code**,
extrapolated only across `n_c`, and it still missed by an order of magnitude.
Per-trajectory cost scaled as expected; the **optimiser's iteration count**
did not, because the likelihood surface gets harder at fine rungs. Every one
of these misses has the same shape: a cost model that holds the number of
evaluations fixed measures only one of the two terms.

**Measure the expensive configuration directly on one unit before sizing an
array around it**, and when that is not practical, set the walltime from the
measurement times a factor of three rather than from the extrapolation.

## `wockner-fit.R` output names carry no seed, so a reseed overwrites

The output paths are built from `cfg_name` alone — `wock-fit-<cfg>.rds`,
`wock-data-`, `wock-fit-LOO-`, `wock-fit-RES-`. `WOCKFIT_SEED` changes the
sampler and **nothing in the filename**. So rerunning a config with a new seed
and no suffix silently overwrites the earlier fit, which in a reseed is
precisely the non-converged run that justifies the rerun.

**Always set `WOCKFIT_SUFFIX` when reseeding.** It appends to `cfg_name`
before any path is built, so all four outputs land beside the originals.

A related trap caught at the same time. "Reseed-only run of entry 41" is a
contradiction: entries 39-40 are `np_bs400_nc192`/`_nc384` plain, and **41-42
are the same configs with `adapt_delta` 0.95 and `max_treedepth` 12 already
baked in**. Reseeding without other changes means rerunning **39**, not 41.
Earlier notes said 41 and were wrong. **Check a config's index against its
contents before submitting** — `wockner-fit.R` is 48 entries (since 2026-10-10) and the index is
the only thing the array range knows about:

```r
p <- parse("_scripts/wockner-fit.R")
k <- which(vapply(p, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                  identical(e[[2]], as.name("CONFIGS")), logical(1)))
str(eval(p[[k]][[3]])[[39]])
```

## Two runs of the same optimiser agreeing is not independent confirmation

SLURM 30576's gamma-IPM profile dropped 11.10 log-likelihood units at its
finest rung, `n_eff` = 4096. The mesh-convergence check refitted that rung at
a mesh twice as fine and shifted it by only 0.50, which looked like
confirmation that the drop was a real feature of the likelihood rather than a
discretisation artefact. It was not. **Both meshes ran the same Nelder-Mead
harness from the same two starts**, so both inherited the same failure.
`_scripts/profile-noise-check.R` refitted that rung with eight starts and one
unit, DSM265|1800, gained **+11.29** — the whole pooled drop, from one unit.

The mesh check was testing the right thing and could never have found this,
because the thing it varies is not the thing that failed. **A resolution
check only detects discretisation error; it cannot detect optimiser error, and
agreement between two instances of the same optimiser says nothing about
either.** Vary the optimiser as well: more starts, a different method, or a
warm start from a neighbouring rung.

## Read a profile likelihood for SMOOTHNESS before reading its shape

A profile likelihood in a smooth parameter is smooth, so any wiggle is a lower
bound on the optimiser's error. Measure it before applying any rule that works
in log-likelihood units, because under-optimisation can only push `ll` DOWN
and so can both **invent** a turnover (by depressing a neighbouring rung) and
**erase** one (by depressing the peak).

`_scripts/nc-profile-fast-read.R` now computes the maximum deviation from a
loess fit in log(knot) and returns **NO VERDICT** when that exceeds the
2-log-likelihood currency its rule is written in. On 30576 it was 2.39 for the
chain and 7.17 for the gamma IPM, so neither profile was readable.

Three distinct causes were separated, and only one was noise:

1. **A bound, not noise.** `b_shape` hit the screen's 5000 cap in 13-14 of 14
   units at every rung with `n_eff` <= 157. Those rungs report a LOWER BOUND
   on `ll`, not a maximum. At coarse dispersion the fit wants more initial
   synchrony than the screen allows.
2. **Optimiser noise**, about 2.3 units: an interior dip that recovers, with
   no unit at the bound.
3. **One unit's optimiser failure** worth 11.29 units, which the pooled sum
   presented as a feature of the curve.

Note that loess residuals at the two END rungs are unreliable, so judge the
interior by whether the first differences reverse sign where the profile
should be monotone.

## Validate AFTER saving, and make a regression check one-sided when it should be

`_scripts/nc-profile-fast.R` carried a built-in check that its chain rungs
reproduced SLURM 29684's saved log-likelihoods, and stopped if any differed by
more than 0.01. Two things were wrong with it, and together they cost six
tasks of SLURM 30641 about 2.5 hours each.

**It was two-sided when the situation had become one-sided.** The check was
written for a run with the same two optimiser starts as 29684, where the
values should match exactly. The re-run used eight starts, and **more starts
can only raise a maximised log-likelihood**, so a higher value is an
improvement and not drift. Six tasks improved by up to **+0.757** ll units at
a single rung and were failed for it. Only a DROP below the stored value means
the harness has drifted. **Ask which direction a difference can legitimately
go before writing the comparison**, and re-ask it whenever the thing being
compared changes.

**It ran before `saveRDS`.** Every fit had completed; the stop threw all of it
away. **A check that destroys the work it validates is worse than no check.**
Write the results first, then judge them — a bad result on disk can be ignored
or deleted, while a result never written has to be recomputed.

The improvements are themselves a measurement and are now reported rather than
treated as a fault: with eight starts the chain rungs beat the two-start run
by up to 0.757 ll units on one unit, which is a third of the 2.39 roughness
the chain profile showed.

## A loess residual measures curvature, not optimiser noise

The noise gate added to `_scripts/nc-profile-fast-read.R` on 2026-10-08 used
the maximum deviation from a loess fit in log(knot). It was wrong, and
demonstrably so without reference to any result: the eight-start chain profile
is **strictly monotone** — zero sign reversals in its first differences — and
the loess metric still scored it **2.51**, because a span-0.75 quadratic
cannot follow a curve that falls 150 log-likelihood units over nine rungs.

**Use a property the quantity actually has.** A profile likelihood is
**unimodal**, so the diagnostic is how far the sequence departs from
unimodality: how much it ever falls before its maximum, or rises after it. A
clean profile scores zero whatever its curvature. On the same data that scored
2.51 and 7.46 under loess, the unimodality violations are **0.00 and 0.69**,
both inside the 2-unit currency, and the profiles are readable.

The loess number is still printed as a curvature summary, but it gates
nothing. Note this gate was added mid-session and was never pre-registered;
the reading rule it guards — turns over / saturates / still climbing / flat —
is unchanged.

## More starts can only raise a maximum, so use that to arbitrate

When two runs of the same model disagree and differ only in optimiser effort,
there is nothing to adjudicate: the higher log-likelihood is correct. This
settled a real conflict. The two-start `mat_exp_series` profile said the `n_c`
profile TURNS OVER at 512; the eight-start convolution profile said it
SATURATES. The forward maps agree to 1e−11, every rung-wise difference was
≥ 0, and the two-start path was **4.10 units short at `n_c` = 768** — which
alone turned its 512 → 768 step from +0.61 into −2.81 and invented the
turnover.

**Check the sign of every difference before concluding**, because all-positive
is what this explanation predicts and a single negative would refute it.

## `pgrep -f` and `pkill -f` match their own command line

Four instances now, in four disguises, so this is a rule and not an anecdote.

1. A watcher built on `pgrep -f "R CMD INSTALL"` reported an install as
   running for **two hours after it had failed**: the pattern appears in the
   watcher's own arguments, so `pgrep` always found itself.
2. Two `pkill -f` calls on that same pattern killed the **calling shell**
   rather than the target.
3. A watcher that DID use the bracket guard still spun for **two days**. Its
   loop was

   ```bash
   until ! pgrep -f "[n]c-mechanism"; do sleep 15; done
   sed -n '/best-matching/,$p' _data/nc-mechanism-2026-10-07.txt
   ```

   The guard works: `[n]c-mechanism` cannot match the literal `[n]c-mechanism`
   in its own pattern. But **`pgrep -f` matches the WHOLE command line**, and
   the filename on the next line contains the substring `nc-mechanism`. So it
   matched itself through its own payload, 12,000 times, waiting for a job
   that had finished two days earlier.

4. **2026-12-01, with this entry already written.** The install itself was
   waited on correctly, by grepping the log for `^\* DONE`. The validation
   run after it was not: `until ! pgrep -f "start-dist-validate.R"; do sleep
   30; done`. The script finished in about four minutes; the waiter was still
   looping twenty minutes later, matching its own command line, and had to be
   stopped by hand. Knowing the rule is not the same as applying it to the
   second command in the same turn.

**The bracket trick protects the pattern, not the command.** It is not a
general fix, and treating it as one is what produced the third failure.

**Make the R script print a terminal line, then grep for it**, the same way
the install log is polled. A script that ends with `cat("ALL CHECKS
PASSED\n")` can be waited on safely; one that merely stops running cannot.

**Poll the artefact, not the process list.** For a build, wait on a terminal
line in the log:

```bash
until grep -qE "^\* DONE|^ERROR:" build.log; do sleep 20; done
```

That cannot self-match whatever else is on the command line, and it reports
the OUTCOME as well as the completion -- the two-hour watcher would have said
`ERROR:` immediately. For a SLURM array, count the output files or read
`sacct`. If a process genuinely must be matched, get the PID from `ps` once
and then act on the PID.

**Check for strays at the end of a long session.** The two-day watcher cost
nothing but was invisible until looked for:

```bash
ps -eo pid,etimes,args --no-headers | awk '$2 > 3600' | grep '[s]leep\|[u]ntil'
```

## `Rscript --vanilla` hides a broken `~/.Renviron`

Four package installs failed in a row with missing-dependency errors while
every probe command succeeded, because `~/.Renviron` set `R_LIBS` to an **empty
directory** and `--vanilla` implies `--no-environ`, so the probes skipped the
file and the installs did not. `.Renviron` is also read *after* the process
environment, so setting `R_LIBS` on the command line did not override it.

**Diagnose the environment with the same flags the failing command uses.** To
override without editing the user's file, point `R_ENVIRON_USER` at a
replacement:

```bash
R_ENVIRON_USER=/path/to/dev.Renviron R CMD INSTALL --preclean .
```

Note `R CMD INSTALL -l DIR` is not a substitute: it drops the user library from
the search path, so dependencies vanish.

## Never reinstall the package while a production job is sampling

A running `rstan` job holds `plasmofit.so` loaded. Replacing it is *usually*
survivable on Linux, since the old inode persists for the running process, but
"usually" is not a trade worth making against a 24-hour fit at the project's
critical path. **Install to a scratch library and validate there**, then
install to the live one once `squeue` is clear:

```bash
mkdir -p /home2/lan68/plasmofit/.Rlib-dev
# symlink every package except plasmofit into it, then:
R_ENVIRON_USER=<file pointing R_LIBS at the scratch lib> R CMD INSTALL --preclean .
```

`_scripts/conv-series-validate.R` takes `PLASMOFIT_LIB` for exactly this.

## Benchmark against what the code actually calls

`conv_series()` was measured at **394x faster than `mat_exp_series`** and that
number was used to argue it would make `n_c` = 768 production fits affordable.
The likelihood does not call `mat_exp_series`. It calls `ew_poly_eval`, the
Erlang-window polynomial series; `mat_exp_series` appears only in generated
quantities as a verification path. Measured in the fitted model, `conv_series`
is **5x SLOWER** at `n_c` = 96 and 2.8x slower at 768.

The same mistake produced a second wrong number: an `n_c` = 768 production fit
was said to cost ~540 h, extrapolated from the matrix exponential's cubic
scaling. Real fits scale about 2.9x per doubling of `n_c` (29635: 8.3 h at
192, 24.6 h at 384), so 768 is on the order of 3 days.

Both were avoidable by reading the model's own likelihood before quoting a
speedup. **Before claiming an optimisation helps, grep the hot path for the
function being replaced**, and benchmark through the interface the production
code uses -- here `grad_log_prob` on the real data, not the exposed function in
isolation. A function-level benchmark also amortises per-call setup over a
whole trajectory, which the fitted model never does: it calls the forward map
once per trajectory combo with a handful of times each.

## An FFT convolution has an ABSOLUTE error floor; troughs are where it shows

`conv_series()` agrees with `mat_exp_series` to 1.3e-11 at `n_c` <= 384 and
drifts to 1.2e-9 by 1536. `mat_exp_series` is not the culprit: halving its step
count (dt 12 against dt 24, both of which divide the observation times) moves
it by **3e-16, flat in `n_c`**, so it is stable and the convolution is what
degrades.

The cause is structural rather than a bug. An FFT convolution's error is about
eps x max|u| in **absolute** terms, spread over every lattice point. The
observable at a trough is a small sum of small positive terms, so the same
absolute floor is a much larger *relative* error there -- and as `n_c` rises
the age distribution narrows, the troughs deepen, and it gets worse.
`mat_exp_series` propagates the state vector directly with no global transform,
so its small entries keep relative accuracy.

**This is the third time in one session that troughs broke the numerics**: the
Gaussian-kernel IPM comparison differed from the chain by 0.06 log10 units at
one trough and nowhere else; the closed-form Poisson transform cost 15% at the
same trough until the sum was truncated; and now this. In a model where
sequestration hides ~60% of the population, the observable spans four orders of
magnitude within a cycle, and **any method with absolute-error accuracy will
fail at the bottom of that range**. Check a new forward map AT THE TROUGHS
specifically, not on an average or a maximum over times.

A related habit: **do not describe a function as exact outside the range it was
validated in.** `conv_series` was tested at `n_c` in {96, 192, 384} and called
an exact alternative; the claim does not survive to 768.

## `wockner-fit.R` pins the library path, so a scratch install cannot reach it

`_scripts/wockner-fit.R:56` sets `.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")`
explicitly, so a production fit always uses the live library whatever the
calling environment says. That is the right design, and it means the hazard
runs one way only: building into a scratch library can never disturb a running
job, while `R CMD INSTALL` into the live library can. Install to a scratch
library while anything is sampling; the pin guarantees the job is unaffected.

## A sampler diagnostic from one config says nothing about another

After entry 39 (`n_c` = 192) converged with `max_treedepth` saturated in only
2% of transitions, the notes called the tuned retry for entry 40 (`n_c` = 384)
"less justified". Entry 40's own reseed then saturated in **34%**. The 2% was
a fact about the 192 posterior's geometry, and raising `n_c` changes that
geometry. This is the same error as the cost extrapolations above: carrying a
measurement across a change in the thing measured.

**Justify a sampler setting with a diagnostic from the config it will run
on**, or say that the evidence comes from a neighbour and may not carry.

## `--cpus-per-task=4` is two physical cores, and `threads_per_chain = 1` is four threads

`cbsugreischar` hyperthreads: 256 logical CPUs on 128 physical cores, and
SLURM hands out logical CPUs in sibling pairs, so `--cpus-per-task=4` is
`0-1,128-129`, two cores. Separately, each chain process from `archer_fit()`
with `threads_per_chain = 1` runs **four** TBB threads that split the
gradient between them. Check with `ps -L -p <pid>` and
`/proc/<pid>/task/*/stat` (utime is field 14) before trusting any statement
about how many threads a fit uses.

**Neither `STAN_NUM_THREADS` nor `RcppParallel::setThreadOptions()` limits
the thread count** (probe 30843-30845); the pool sizes itself to the CPUs the
process may use. Pin with `taskset -c` to control it.

**Physical cores 4k..4k+3 share one 16 MB L3 cache, and a chain that shares
its L3 group with another busy chain runs at half speed** (benchmark
30846-30853). Hyperthread siblings also slow it. One chain per L3 group, one
thread per physical core, is the fast layout.

Fit cost also depends 3-4x on how many of OUR OWN tasks share the node
(`claude/findings.md`, "Where the time goes at `n_c` = 384"), so a cost
measured on a quiet node does not carry to a full array, and vice versa.

## One-unit fits: two traps in building the Stan data

`archer_stan_data()` stops when `grp_R` or `grp_cl` has one level (it guards
`no_pool`'s hierarchy), even for `pooled_both`, which does not use it.
`_scripts/unitsim.R` splits the series into two labels for those columns;
`pooled_both` broadcasts its one `R` and `cycle_length`, so `log_prob` is
unchanged (checked), at the price of computing the trajectory twice per
gradient. Second, **rstan passes a length-1 R vector as a scalar**, so with
`n_grp_init` = 1 the per-unit fields (`mean_log_b_shape`, ...) fail with
"mismatch in number dimensions". Wrap them in `as.array()`; `unitsim.R` does
so for every field that is not length 1 in the full data.

## Saved fits hold no warmup draws: sampler parameters are sampling only

`get_sampler_params(fit, inc_warmup = TRUE)` on the project's saved fits
returns only the post-warmup rows, because `save_warmup = FALSE`. Indexing
the first 700 rows as "warmup" silently reads sampling iterations, and summing
`n_leapfrog` undercounts gradients, which inflates ms per gradient. Measure
cost per gradient as sampling seconds over sampling `n_leapfrog` (2026-10-21,
`_scripts/simstudy2-cost.R`, caught before anything was reported).

## Two chains in one L3 group are slower even when each needs only 2 cores

Single-unit chains keep only 2 threads busy, so two per L3 group (2 physical
cores each) looked free. Measured 2026-10-22 (`_data/unitsim-bench-read-2026-10-22.txt`):
each chain ran 2.4-3x slower and throughput per group fell 27%. Sharing the
L3 cache is the cost, not the core count. Keep one chain per group.

## `summarise()` evaluates in order: never name a summary after a column you use later

`summarise(pass = sum(pass), bias = mean(bias[pass]), se = sd(bias[pass]))`
replaces `pass` with a count, so `bias[pass]` picks ONE element, `se` is NA,
and coverage reads 0 or 1. It bit `simstudy-read.R` on 2026-10-20 and again
`unitsim-read.R` on 2026-10-23, and an independent check written the same
way reproduced the same wrong numbers. Use new names (`n_pass`,
`mean_bias`), and cross-check a table against one computed by a different
route, e.g. `filter(pass)` first, then summarise.



## Data lists saved before `start_dist` need its three fields

The `start_dist` build (2026-11, `claude/start-dist-design.md`) adds
`start_dist`, `start_window` and `start_shape_cap` to the data block of all
four `archer_fit*` programs. Stan rejects a data list missing a declared
field, so **every `wock-data-*.rds` and every unitsim chain file's `d` made
before then fails against the new build** -- including `rstan::gqs()` calls
like `unitsim-diag.R`'s. `archer_fit()` fills the three in (0, 1, 3) when
handed a list; anything calling `rstan::sampling()` or `gqs()` directly must
add them itself. **The build has been live since 2026-11-18**, so this now
bites: `unitsim-diag.R` and `unitsim-trough.R` (both `gqs()` on chain
files' `d`) and `start-dist-validate.R`'s `old` mode will fail as they
stand until the three fields are added to the lists they read.

**The 2026-11-20 build (cda47a0, scratch only so far) adds three more:**
`start_below`, `start_delay` and `delay_max`, off values 0, 0, 0.
`archer_fit()` and the two scripts' `with_start_fields()` fill them;
anything else calling `sampling()` or `gqs()` on an old list must add them
once that build is live. Builds that do not declare them ignore them.

## A zero-sized parameter still has its bounds checked

Stan checks `lower < upper` on a declared parameter even when its size is
zero. `delay` was first declared `vector<lower=0, upper=delay_max>[start_delay
* n_grp_init]`, and with the delay off `delay_max` is 0, so EVERY model
without a delay failed at initialisation ("lub_constrain: lb is 0, but must
be less than 0"). The bound is now `start_delay == 1 ? delay_max : 1`. Any
new optional parameter whose bound is a data value that is 0 when the
option is off needs the same guard.

## `run_check` is impractically slow with a delay

With `start_delay` on, the read times `ts - delay` are off the `dt_full`
grid, so `run_check` takes one matrix-exponential action per observation
(`mat_exp_at`) instead of one grid trajectory per combo. One Fixed_param
draw on the production data at `n_c` 96 had not finished in 72 minutes
(2026-11-20). The comparison is made instead per series in R in
`start-dist-validate.R` section 7f. Leave `run_check` off with a delay.


## A new `start_dist` value breaks every `>=` condition written before it

`start_dist` 4 (per-unit phase, 2026-11-23) was silently given 14 unused
parameters because `start_mode` was sized
`[(start_dist >= 2) * n_grp_init]`, written when 3 was the largest value.
The likelihood was unaffected -- nothing reads `start_mode` on that branch --
so it would not have shown up as an error: the parameters would simply have
been sampled from their prior, slowing every gradient and making `p_loo` and
any elpd comparison against entry 61 wrong. It was caught only because the
validation script asserts the expected parameter count.
**When adding a value at the top of `start_dist`'s range, grep for
`start_dist >=` and `start_dist <=` in all four `archer_fit*` programs and
decide each one explicitly**, and assert the parameter count in validation
rather than merely checking that the gradient is finite.

## Do not reinstall a library a running job is reading

`WOCKFIT_LIB` points a fit at a scratch library, and `R CMD INSTALL`
replaces files in place. A running chain has the `.so` mapped, but R's
lazy-load database is read on demand, so a function the process has not yet
called can come back from a half-written file. On 2026-11-23 an install into
`.Rlib-dev` was started while entry 62 was sampling from it and stopped
before the install step (the library kept its 2026-11-20 build and the job
was unaffected). **Build into a new library directory instead** -- here
`.Rlib-dev2` -- and point the new fit at that.


## `nls` spins forever on an underdetermined fit; it does not error

`_scripts/wockner-sinewave.R`'s free-period sine-wave has five parameters.
Subject OZ439:CH3:S035 has FOUR data points. `nls` neither errored nor hit
`maxiter`: it held a process at 99% CPU for 11 minutes until killed. Neither
`nls.control(maxiter=)` nor `setTimeLimit()` stopped it -- the latter cannot
interrupt compiled code. **Guard on the number of points before fitting**,
not on the optimiser's settings: at least (number of parameters + 1).

Two neighbouring traps found the same day, each of which cost a run:
- `algorithm = "port"` with a loose `minFactor` ground for 49 minutes on the
  same loop. Bounds are better imposed by REPARAMETERISING -- fit a
  logistic-transformed period -- so plain Gauss-Newton can be used.
- An `nlme` fit with two random effects over 1130 points ran 2.5 h without
  converging, and `setTimeLimit` did not touch it. Make such a stage
  skippable and run it under an external `timeout` instead.

And a diagnosis trap: the progress message printed every 25 subjects, so a
loop running at 0.65 s per subject looked identical to a hang when sampled
at 90 s and 115 s. **Print progress per iteration when diagnosing a
suspected hang**, and check the process's CPU time before concluding
anything -- a stalled process at 99% CPU is computing, one at 0% is not.

## `sprintf()` of a NULL prints NOTHING, so a wrong index gives a blank table

`_scripts/read-ladder.R` printed its PSIS-LOO comparison as a header with no
rows under it, and raised no error. The cause: this `loo` returns
`loo_compare()` as a **data.frame whose rownames are "1", "2", ...**, with
the model names in a `model` COLUMN. Indexing the saved LOO list by those
rownames gives `NULL`, `sprintf()` of a zero-length argument returns
`character(0)`, and `cat(character(0))` prints nothing at all.

So the failure mode of a mis-indexed table here is **an empty table, not a
crash**. Two rules follow.

- Take `loo_compare()`'s model names from the `model` column when it exists,
  and assert they are all names of the list that was compared.
- Any loop that prints a table should assert its row count, or print a count
  afterwards, so "nothing matched" cannot read as "nothing to say".

The same `loo` object has a second trap already in use here: the saved
`wock-fit-LOO-*.rds` is **a list of two groupings**, `observation` and
`trial`, not a `loo` object. Passing the list straight to `loo_compare()`
gives "All inputs should have class 'loo'"; `$observation` is the
leave-one-observation-out one that is comparable across fits.

## `@par_dims` is NOT the parameter count, twice over

`rstan`'s `fit@par_dims` lists the `parameters` block AND the
`transformed parameters` block together, with no marker saying which is
which. Summing it therefore double-counts anything assembled downstream: in
`archer_fit.stan` the transformed `logit_cl[13]` sits right beside the
`mu_logit_cl`, `sigma_logit_cl` and `eta_cl[13]` that build it, so a naive
sum adds 13 phantom parameters. `archer_fit_pooled_cl.stan` makes it worse,
because there `logit_cl` IS a parameter and IS a scalar -- the same name
means different things in the two models. Tell them apart by whether
`mu_logit_cl` exists; only the hierarchy declares it.

Second: a `unit_vector[2]` stores two numbers and has ONE degree of freedom,
an angle on the circle. Entry 54's 14 `b_off_vec` and entry 63's 14
`phase_vec` are each 14 parameters, not 28.

Both errors were live in `claude/findings.md` until 2026-12-03: entry 54 was
quoted at 113 (its stored-value count; the dof is 99) and entry 63 at 73
(carried over from the shared-window rungs, which really are 73; entry 63 is
87). `_scripts/par-count.R` re-derives all of them from the saved fits and
is what any `n_par` column should cite.

## Saved `wock-data-*.rds` files go stale as the data contract grows

Two independent instances, both found on 2026-12-03 while validating the
`grp_t0` refactor:

- Every list saved before that day lacks `n_grp_t0` and `grp_t0`, which the
  new Stan models require. Patch with
  `d$n_grp_t0 <- d$n_grp_init; d$grp_t0 <- d$grp_init`, which is what those
  lists meant (`add_t0()` in `_scripts/grp-t0-validate.R`).
- `_data/wock-data-np_wide_total0_nc384_t.rds`, entry 54's list, predates
  `start_dist` ENTIRELY and will not load into any current build:
  `variable does not exist ... variable name=start_dist`. There is no
  patching it sensibly; rebuild the configuration from the csv instead.

So a saved data list is not a durable record of a fit's input. Rebuilding
from `_data/wockner-cleaned.csv` plus the config is.

## A length-1 R vector has no `dim`, and Stan rejects it for `vector[1]`

Subsetting an `n_grp_init`-sized field down to one element gives
`dims declared=(1); dims found=()` at data initialization. `as.array(x[1])`
keeps the dimension. Hits whenever a grouping is collapsed to a single level.

## `do.call()` with a duplicated argument name silently takes the FIRST

`_scripts/wockner-fit.R` built its data list as
`do.call(archer_stan_data, c(list(grp_init = "inoc", ...), cfg$data))`, so a
config that set `grp_init` or `grp_sd` in `cfg$data` was **ignored without a
warning** -- the hardcoded value won and the fit ran with the wrong grouping.
Nothing had exercised it until entry 76 needed `grp_sd = "one"`, so no result
is affected, but the trap had been live since the driver was written.
`modifyList(base, cfg$data)` is the fix: later values replace earlier ones,
and with no overrides it returns the base list unchanged. Carried in
`wockner-fit-t0.R` until that folds back (`TODO.md`).

## `git add -A` in this repo sweeps in whatever is sitting in `_data`

`_data/` is **not** wholesale gitignored, whatever `CLAUDE.md` used to say:
89 `.txt`, 10 `.csv` and 2 `.json` outputs are tracked there deliberately,
so the directory is staged by default. On 2026-12-02 a bare `git add -A`
therefore committed `_data/kriek-archer/` and `_data/param-papers/` --
13.2 MB of other people's PDFs, extracted from tarballs that were themselves
gitignored, plus ten macOS `._*` resource forks. Nobody noticed for a day,
and it took a history rewrite to undo (see below).

Stage deliberately: name the paths, or run `git status --porcelain` and read
it before `git add -A`. `*.pdf` and `pdfs/` are now ignored, which closes
this particular hole but not the general one.

## The history rewrite of 2026-12-03, and how to undo it

`git filter-branch --index-filter 'git rm -r --cached --ignore-unmatch
_data/kriek-archer _data/param-papers' -- 1984e1f~1..HEAD`, then
`refs/original` dropped, reflog expired, `git gc --prune=now`, then
`git push --force-with-lease origin main`.

- 20 commits rewritten, `1984e1f`..`576951e` becoming `...`..`bce7277`;
  297 commits preserved; the working tree is **byte-identical** before and
  after (`git diff` between the old and new tips was empty, because the
  files had already been untracked in the commit before).
- `.git` went from 116 MB to **4.9 MB**. Most of that is not the PDFs: the
  reflog expiry and repack accounted for the rest.
- No commit hash cited in any `.md` fell in the rewritten range. Checked
  before running: the only in-repo hashes cited anywhere are `0538cd2`,
  `071cd34` and `4ab83b9`, all older.
- **The undo** is `_data/plasmofit-test-pre-pdf-rewrite-2026-12-03.bundle`,
  14.7 MB, `git bundle verify`d as a complete history, gitignored via
  `_data/*.bundle`. `git clone <bundle> restored-repo` brings back
  everything as it stood at `45f113b`.

## `reports/visible-period-bshape*.pdf` are not on `main`

They live on `worktree-cycle-length-bias-doc`, an unmerged branch backing the
git worktree at `.claude/worktrees/cycle-length-bias-doc`. That is why
`git log --all` finds commits adding them while `git ls-files` on `main`
does not, and why the three PDF blobs survive a `gc` that cleared everything
else. Left alone deliberately -- the branch may hold unmerged work.

## The `cycle-length-bias-doc` worktree branch carried uncorrected claims for six weeks

Closed 2026-12-03. A git worktree at `.claude/worktrees/cycle-length-bias-doc`
held a branch that diverged from `main` at `7784775` (2026-10-18) and was
never merged. By the time it was found, `main` was 123 commits ahead and the
branch 9. `.claude/worktrees/` is gitignored, so nothing in `git status` ever
pointed at it.

**What main was missing is the lesson, not the branch.** Three claims on
`main` had been corrected on the branch and nowhere else:

- the `no_hier` bias is **-0.128 h over 6 pairs**, not ~-0.25 h over 2;
- `wide_nuis` widens the **`b_shape` and `log10_total0` priors together**,
  not all five nuisance priors (two places in `findings.md`, one in the
  shared report);
- widening the `log10_total0` prior **alone** gains **102.6 elpd (se 10.7)**;
  the 104.7 (se 12.8) in `CLAUDE.md`'s settled decision of 2026-09-24 is the
  inoculum-anchored prior's gain.

Plus a baseline bias of +2.07 h over all seven `default` datasets against the
+1.97 h from reps 1-3 quoted throughout, two findings sections, seven
scripts, and the corrected version of the shared report.

**How it was resolved**, which is the method to reuse: not `git merge`.
`git merge-file -p <current> <base> <branch>` per file, which merged
`findings.md`, `scripts.md` and `CLAUDE.md` cleanly and left one conflict in
`PROJECT_INDEX.md`; then `git checkout <branch> -- <paths>` for files `main`
had never touched since the merge base. A plain merge would have dragged an
October `PROJECT_INDEX.md`, `TODO.md` and `wockner-fit.R` over the top of six
weeks of work.

**The check worth repeating:** `git worktree list` and
`git for-each-ref refs/heads` occasionally, not just `git status`.

## `rowsum(x, g, reorder = FALSE)` does not order groups the way `factor()` numbers them

`as.integer(factor(id))` numbers subjects by **sorted level**;
`rowsum(x, g, reorder = FALSE)` returns groups in order of **first
appearance**. Unless the rows arrive sorted by id those orders differ, so
indexing the rowsum result back with `cf[g, ]` applies one group's
coefficients to another group's rows.

Found 2026-12-04 in the Frisch-Waugh-Lovell rewrite of `sine_wave_fit`
(`_scripts/simstudy-methods.R`). It made the fast path disagree with the
reference by **up to 3 h of period** -- larger than the bias the recovery
test exists to measure -- with no NA, no warning, and entirely plausible
output. `reorder = TRUE` returns groups in the order `1..ng`, which is what
integer codes index.

**The general lesson, which has now cost three separate errors in one day:
an algebraic identity being exact does not make the implementation exact.**
Each time the algebra was right and an indexing or windowing assumption was
not: this one; measuring a growth rate over a window that had hit resource
depletion; and treating a whole number of cycles as enough to average an
oscillation out of an OLS slope. Verify against a reference implementation
and gate it, and compare the WHOLE profile rather than the argmin -- two of
the six cells here differed by only 0.13 h and would have passed a loose
tolerance on the minimum alone.

## The login node IS the compute node here, so heavy R competes with SLURM

`cbsugreischar` is a single machine. A 2,600-fit cheap-arm grid run at the
prompt while SLURM 35624 held 192 CPUs slowed the array's tasks from a
projected 5.1 h to a measured 5.9 h, about 15%. Nothing failed and no result
is affected, but login-node work is not free while an array is running: keep
it light, or submit it, or accept the slowdown knowingly. Noticed
2026-12-06.

## Editing a driver mid-array kills its PENDING tasks, and its MERGE step too

2026-12-07, and the rule in `CLAUDE.md` ("never edit a script while a job is
reading it") exists because of exactly this. SLURM 35624 was running with
`_scripts/recovery-expensive.R` when `_scripts/recovery-gen.R` was edited to
add the mesh arm. That edit changed `NREP`'s default from 12 to 8, and
`task_cell()` asserts `t <= 2 * NREP`.

- **Tasks 19-24 died in 6 seconds** with `t <= 2L * NREP is not TRUE`,
  before running anything. Six replicates lost.
- **Task 17 ran its eight chains for 4:13 and then failed at the MERGE**,
  because the merge is a separate `Rscript` invocation that re-reads the
  edited file. The chain files survived and the merge was re-run by hand
  with `RECOV_NREP=12` to restore the old bound.

Two things worth carrying forward. First, a pinned array reads the driver
**once per chain and again at merge**, so an edit lands on every task that
has not yet reached its last read -- not only the ones not yet started.
Second, the failure was LOUD, an assertion rather than a silent
misconfiguration, only because the task index is bound-checked. Had the
edit changed a default that is used rather than asserted, tasks 19-24 would
have run the new design under the old array's name. Keep the assertion.

The fix when it happens: the chain files are written before the merge and
are not affected, so re-run `WOCKFIT_MODE=merge` for each task with the
environment that restores the old bound.

## A simulation smoke test needs the full fit's walltime, not a guess

The same day: the interior-init test was submitted with `--time=0-04:00:00`
on the assumption it was a quick check. It is a full production fit -- eight
chains, 1700 iterations, `n_c` 768 -- and the node was shared, so it needed
5-6 h. It TIMED OUT at 4:00:02 with six of eight chains written and no
merge. Resubmitting with a longer walltime reuses those six, because chain
mode skips a chain whose file already exists, so only the cost of the
timeout itself is lost.

## Maximising a hierarchical model's joint density finds a spike, not a mode

2026-12-08. `_scripts/mode-barrier-profile.R` profiled `log_prob` over
every coordinate except a fixed `cycle_length` and returned values ABOVE the
global mode -- +1174 against the good mode's -354. The joint density is
UNBOUNDED as a variance goes to zero: drive `sigma_total0` down with the 177
`log10_total0` collapsing onto `delta_total0`, or the `z_sd_iRBC` down with
the residuals, and the density diverges. The spike carries no posterior
mass, so a chain never visits it, but an unconstrained optimiser goes
straight there.

So **a MAP or profile-by-optimisation is not a safe summary of this model**,
and any script that optimises `log_prob` has to hold the scales. Both
profiling scripts now do: `mode-barrier-profile.R` from the start, and
`nc-direction-mechanism.R` corrected on the same day. The latter's numbers
were unaffected -- re-running with the scales held moved its result from
+0.383/-0.237 to +0.392/-0.218 -- but it was unguarded, which was luck of
the starting point.

The symptom to recognise: a profile value that EXCEEDS the best value any
chain reached. That cannot happen for a genuine profile of a bounded
density, so it is a reliable flag.

## The windowed-start quadrature and Beta shapes below 1

`inst/stan/functions/plasmofit.stan` integrates the raw Beta density over
each compartment by 5-point Gauss-Legendre. Below a shape of 1 the density
is unbounded at that edge and the rule has no error bound: at
`start_alpha` 0.7 compartment 1 came out 2.2% light, at 0.3 23.6% light,
and the mean starting age up to 0.125 h too old.

**FIXED 2026-12-08 for `windowed_beta_starts()` only.** Its first cell is
now integrated after substituting x = u^(1/a): accurate to ~1e-7 relative at
every a down to 0.1 and exact at a = 1, which is what lets `start_dist` 5
free `start_alpha` below 1. It is applied unconditionally rather than
branched on a < 1, because the two rules agree at a = 1 but not just above
it, and a branch would put a gradient discontinuity exactly where the
posterior sits. One trade to know about: for a > 1 the substituted
integrand has an infinite derivative at u = 0, so cell 1's relative error at
a = 1.5 is 1.4e-6 -- still four orders better than the 8.6e-4 the plain rule
gave at a = 1.051, and the absolute compartment error never exceeds 3.4e-9.

**`windowed_beta_starts_below()` and `windowed_beta_starts_phase()` are NOT
fixed and still require a >= 1.** Their cell touching x = 0 is neither cell
1 nor at a fixed position, since the window starts below zero or at an
arbitrary phase and wraps. Only `start_dist` 5 frees a below 1 and it
reaches neither path; `start_dist` 1-4 keep the
`real<lower=1, upper=start_shape_cap>` declaration on `start_alpha`.

See `_scripts/start-alpha-below-one.R` and
`_scripts/preflight-start-dist5.R` section 1.


## An init list must not set a shape the model did not declare

`rstan` checks an init value's `dim()` against the declaration, and the
models mix the two forms in the same block: in the POOLED variants
`logit_R` and `logit_cl` are plain `real`, declared with no dimensions,
while `delta_total0`, `sigma_total0`, `start_beta` and `mu_start_m` beside
them are `array[1] real`. Wrapping a scalar in `array(., 1)` gives

    Exception: mismatch in number dimensions declared and found in context;
    variable name=logit_R; dims declared=(); dims found=(1)

and the chain dies at "Unrecoverable error evaluating the log probability
at the initial value". **Never set a shape when jittering an init**: start
from `rstan::get_inits()`, whose shapes are correct by construction, and
restore `dim()` after arithmetic. `jit_keep()` in
`_scripts/make-init-fn.R` does exactly that.

**And validate every chain, not the init point.** Chain 1 is returned
unjittered, so a check that only evaluates the init point passes while
chains 2-8 die. That is what lost all three tasks of SLURM 35763 on
2026-12-09, 1.5-2.2 h each. `_scripts/make-init-83-85.R` section 3 now
runs `jitter_init()` for k = 1..8 and requires all 8 to validate, through
the same file the driver sources, so the two cannot drift.

## rstan: a stanmodel read back with `readRDS` can SAMPLE but not much else

2026-12-15. A `stanmodel` saved with `saveRDS` and reloaded in another
session will happily run `rstan::sampling()`, but `get_num_upars`,
`log_prob`, `grad_log_prob`, `constrain_pars` and `unconstrain_pars` all
fail on the resulting stanfit with

    the model object is not created or not valid

because the stanfit carries the model's unloaded DSO. `grab_cxxfun()`
reloads it but does not stick, and `stan_model(auto_write = TRUE)` does not
help either. **A script that needs the post-hoc functions must compile the
model in that session**; one that only samples need not.
`_scripts/msrung-fit.R` only samples, so it reads the saved object;
`_scripts/preflight-msrung.R` needs `log_prob`, so it pays the compile.

## rstan: `warmup = 0` makes a stanfit the post-hoc functions reject

2026-12-15, the same afternoon and mistaken for the problem above. A handle
built as `sampling(..., chains = 1, iter = 1, warmup = 0)` is "not created
or not valid" for `get_num_upars` and friends. The project's working idiom,
in `_scripts/preflight-start-dist5.R` and `_scripts/make-init-83-85.R`, is

    sampling(model, data = d, chains = 1, iter = 2, warmup = 1,
             refresh = 0, seed = 1, algorithm = "Fixed_param")

Copy it rather than inventing one.

## A new config must be APPENDED, and `CONFIGS$x <- ...` appends where you write it

2026-12-15, caught in review before anything ran. An entry number is the
config's POSITION in `_scripts/wockner-fit.R`'s `CONFIGS`, so a config
inserted rather than appended silently re-points every later array index.
The list literal is not the only place this happens: entries added
afterwards with `CONFIGS$name <- ...` or `CONFIGS <<- c(CONFIGS, ...)` take
their position from WHERE THE ASSIGNMENT RUNS. A new block written just
above the existing `CONFIGS$pb_start13_sdm2_sd13_nc768 <- ...` would have
pushed entry 106, already fitted as SLURM 35887, out to 114.
**Add new assignments at the END of the config section, and check an
existing index still resolves** -- `SLURM_ARRAY_TASK_ID=<n>
WOCKFIT_MODE=data Rscript --vanilla ../_scripts/wockner-fit.R` prints the
name it would use.

## A Stan data bound can reject a new option before any code runs

2026-12-15. `start_dist` 6 failed with "failed to create the sampler"
because the data block declared `int<lower=0, upper=5> start_dist`, and a
transformed-data check allowed `grp_start` to differ from `grp_init` only
for `start_dist == 5`. Neither is near the code that implements the new
branch. **When adding a value to an integer flag, grep the whole program
for that flag's declared bounds and for every `== <old value>` test**, not
just the branch being extended.
