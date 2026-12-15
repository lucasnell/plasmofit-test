# Findings: the hierarchy, the schedule-bias simulation, and the priors

*Detail file. Orientation and settled decisions are in the repo-root
`CLAUDE.md`; current status in `PROJECT_INDEX.md`; live work in `TODO.md`;
the last session in `handoff.md`. (These four replaced `claude/CLAUDE.md`
as the top layer on 2026-10-07.)*

Every numeric table below states what is in its cells; the rule is in the
repo-root `CLAUDE.md`. Roughly chronological, so a later section can overturn
an earlier one -- `PROJECT_INDEX.md` says which conclusions
are current.

## Cycle-length hierarchy: no_pool vs pooled_cl

Run via `wockner-fit.R`'s `no_pool`/`pooled_cl` configs plus
`wockner-fit-kfold.R`'s leave-one-trial-out refits (26 folds), both with the
settled priors and default `adapt_delta`/`max_treedepth` for both models (see
git history for the reasoning -- a small simulated-data sampling issue with
`pooled_cl` from `plasmofit`'s `chat4/CLAUDE.md`, with an unresolved
discrepancy about that simulation's true cycle_length, pooled vs per-series).
That issue **did not reproduce** at Wockner scale: both configs sampled
cleanly (~1% divergences, max R-hat 1.01, chains agreeing on `lp__` within
~0.5 units, no sign of the mode-splitting seen with `max_cl = 55`).

**Result: leans toward the hierarchy not earning its keep, but the sharpest
comparison is uninterpretable.**

- **Observation-level `loo`** (the weak comparison -- these are short series,
  a held-out point is pinned down by its neighbours regardless of model):
  `no_pool` elpd -1053, `pooled_cl` elpd -1055, `elpd_diff` -1.4 (se 1.0).
  Not distinguishable; matches `archer_log_lik()`'s own docs on what to
  expect from this grouping.
- **Trial-level `loo`** (the comparison that's actually supposed to answer
  this, per `archer_log_lik()`'s docs) **is broken**: Pareto k > 0.7 for all
  13 trial-units, in both models. Confirms the earlier "Leave-one-trial-out
  strains `loo`" gotcha applies here too, not just to a single model's
  self-assessment -- a trustworthy answer needs the actual K-fold refitting
  this section's robustness check stops short of (see below).
- **`div_by_sigma`**: `no_pool` still shows a mild funnel (divergences
  concentrate at lower `sigma_logit_cl`, 0.40 vs 0.50 for non-divergent
  draws -- down from the historical ~11x gap but not gone at ~1.25x).
  `pooled_cl` shows nothing analogous for `sigma_logit_R` (0.206 vs 0.213),
  as expected since it has no `sigma_logit_cl` to have a funnel in.
- **`wockner-fit-kfold.R`'s robustness check** (13 leave-one-trial-out
  refits per model -- **not** full predictive K-fold: scoring a held-out
  trial under `no_pool`'s posterior would need a way to predict a brand-new
  hierarchy group, which `archer_fit.stan` has no machinery for; this instead
  checks whether the population-level estimates are stable, see the script's
  header) backs up the full-data read rather than overturning it:
  - `sigma_logit_cl` stays close to its prior scale in every fold (mean 0.49
    across folds, range 0.34-0.61) -- the "data can't rule out zero
    between-trial variation" finding isn't a one-off of the full dataset.
  - The population cycle-length estimate is stable across which trial is
    held out: `no_pool` 44.9-45.9 h (sd 0.33), `pooled_cl` 44.6-45.3 h
    (sd 0.25). No trial is an outlier that's driving the result.
  - `no_pool`'s population estimate came out consistently ~0.3-0.7 h *higher*
    than `pooled_cl`'s in every one of the 13 folds. Since decomposed --
    see "The no_pool / pooled_cl cycle-length offset" below. Roughly half of
    it was an artifact of which summary got reported.

**Bottom line:** every comparison that actually ran points the same
direction (no detectable benefit from the hierarchy), but the one designed to
settle it decisively (trial-level `loo`) failed its own diagnostics in both
models. Proper K-fold (Stan-side masking of a held-out trial's likelihood, so
`log_lik` scores it honestly against the rest of the hierarchy -- deferred
when this script was written, see `wockner-fit-kfold.R`'s header) is still
the way to actually close this out.

## The no_pool / pooled_cl cycle-length offset

Decomposed by `wockner-pooling-offset.R` (post-hoc on the saved full-data
fits, no refitting). Of the 0.526 h gap as originally reported:

Cells: `size` is hours of the `no_pool` minus `pooled_cl` difference in
population `cycle_length` attributable to that component, from one pair of
saved full-data fits (no replicates).

| component | size | what it is |
|---|---|---|
| summary statistic | 0.222 h | artifact, not a model difference |
| differential prior pull | ~0.118 h | real |
| trial- vs observation-weighting | ~0.129 h | real |

(The two real components overlap slightly; they don't sum exactly to the
0.304 h that survives removing the artifact.)

- **Nearly half was the statistic, not the models.** `wockner-fit-kfold.R`
  reported `transform(mu_logit_cl)` for `no_pool` -- a logit-scale hyper-mean
  pushed through a nonlinear transform -- against `pooled_cl`'s single value
  in hours. `inv_logit` is concave at p ~ 0.67, so by Jensen the hours-scale
  average across trials sits *below* the transform of the mean: 45.316 h vs
  45.538 h (a 2nd-order expansion predicts -0.162 h, observed -0.222 h).
  **When comparing a hierarchical population location against a pooled value,
  compare the trial-averaged `cycle_length`, not `transform(mu_logit_cl)`.**
- **Larger trials have shorter cycles** (`corr(cl, n_obs)` = -0.33), so the
  observation-weighted average (45.187 h) sits below the unweighted one
  (45.316 h) and much closer to `pooled_cl`'s 45.012 h. The hierarchical mean
  weights trials ~equally; the pooled value is observation-weighted.
- **Nothing else moved.** `R`, `sd_iRBC`, `log10_total0` and `mu_logit_R` are
  effectively identical between the two fits. The only other parameter that
  shifted is `b_offset` (phase, mean diff 0.089, max 0.323) -- forcing one
  cycle length pushes per-trial timing differences into phase, which is
  where you'd expect them to go.
- Keep the magnitude in perspective: the surviving 0.304 h is well inside one
  posterior sd of either estimate (~0.6-0.9 h). It is systematic, not large.

### Per-trial cycle_length is almost entirely predicted by sampling density

From `wockner-cl-clustering.R`. Two findings, and the second matters much more
than the first.

**The apparent clustering is not real.** The `no_pool` per-trial posterior
means sort into what looks like two groups (seven at 44.1-45.0 h, a 1.06 h
gap, six at 46.0-46.6 h). It doesn't survive either check:

- Spacing structure is exactly what the fitted unimodal hierarchy produces.
  Comparing, within each draw, the 13 fitted values against 13 fresh values
  simulated from that draw's own `normal(mu_logit_cl, sigma_logit_cl)`:
  P(fitted more clumped than simulated) = **0.43**. Slightly *less* clumped
  than the model expects, not more.
- The gap is smaller than one per-trial posterior sd (1.06 h vs ~1.36 h). No
  trial sits confidently on either side (`P(cl > 45.5)` spans only 0.14-0.74),
  and the posterior for how many trials exceed the split is broad (modal value
  7 carries just 0.16). The split is an artifact of reading point estimates.

**But: `corr(per-trial cycle_length, observations per series) = -0.93.**
That is the correlation of posterior *means*, with n = 13. Computed instead
within each posterior draw, so that each trial's 1.15-1.51 h uncertainty is
carried rather than conditioned away, it is **-0.52 (95% -0.85 to +0.14)** --
the same sign, but an interval crossing zero. Quote both: the point-estimate
version describes the systematic component and overstates how sharp the
relationship is. The sparsest-sampled trial (OZ439, 4.8 obs/series)
has the highest estimate (46.6 h); the densest (MMV048_PartB, 7.7) has the
lowest (44.1 h). Related measures are far weaker -- `span_h` and `n_cycles`
-0.40, `n_obs` -0.33, `n_series` -0.03 -- so it is specifically **how densely
each series is sampled**, not how much data the trial has overall. That fits
the mechanism: cycle length is identified from the phase of the oscillation
*within* a series, and adding more sparsely-sampled series doesn't add phase
resolution the way adding observations within a series does.

Three candidate explanations. **1 is dead; 2 was tested directly and does not
hold in the form stated here** -- see "Schedule-bias simulation" below. The
list is kept because the reasoning for each is still what the tests were
built against.

1. **Prior pull.** Weakly identified trials drift toward the 48 h prior,
   which sits above every trial. Argues against it: per-trial posterior sds
   are nearly uniform (1.15-1.51 h) and correlate only +0.31 with the
   estimate, so the trials don't differ much in *uncertainty* even as they
   differ systematically in *location*.
2. **Likelihood-side bias from the observation schedule.** Sparse sampling
   aliases the oscillation, biasing the recovered phase and hence cycle
   length. This would not be fixed by changing the prior, which makes it the
   more worrying possibility.
3. **Confounding with study protocol.** The 72 h-span studies are different
   trials run differently; sampling density may proxy something real.

**This bears directly on the hierarchy question.** If between-trial variation
in cycle length is substantially an artifact of differing observation
schedules rather than biology, then the hierarchy is modelling measurement
design, and the earn-its-keep comparison is answering a different question
than intended.

The decisive test for 2 was run; see the next section. The prior-sensitivity
configs (entries 3-7 in `wockner-fit.R`) are still unsubmitted and would now
be confirming on real data what the simulation already showed on simulated.

### `cl_prior_center = 48` is doing real work, and probably shouldn't be

The bigger finding here. Both models put the *same* prior on their population
parameter -- `normal(mean_logit_cl, sd_logit_cl)`, i.e. centred at
`cl_prior_center` = **48 h** with `sd_logit_cl = 1` -- and the data sit at
~45 h. Under a normal-normal approximation (prior weight =
(posterior sd / prior sd)^2) that prior carries:

- `no_pool`'s `mu_logit_cl`: weight 0.079, pulling the estimate **+0.271 h** up
- `pooled_cl`'s `logit_cl`: weight 0.038, pulling it **+0.153 h** up

`mu_logit_cl` never enters the likelihood directly (it reaches the data only
through `eta_cl ~ normal(mu_logit_cl, sigma_logit_cl)`), so the same prior has
about twice the leverage there -- that asymmetry *is* the differential-pull
component above. But the part worth acting on is that **both** estimates are
being pulled up by a prior centred 3 h above where the data are, and
`sd_logit_cl = 1` is not weak enough for that to be ignorable. Nothing in the
settled-configuration history (`max_cl`, `sd_bs_cl`, `center_cl`) examined
`cl_prior_center`. Worth a sensitivity check -- refit with `sd_logit_cl` wide
or `cl_prior_center` at ~45 -- before any cycle-length estimate is reported
as a number rather than used for model comparison.

**Revised by the schedule-bias simulation.** On simulated data where the true
cycle length is known, widening `sd_logit_cl` from 1 to 2 moved the estimate
only 0.145 h, and the implied prior weight was 0.113 -- the same order as the
0.079 above, and confirming the prior is not the main problem. The estimate
was still +1.5 h high with the prior's influence removed. So moving
`cl_prior_center` off 48 h would buy less than this section implies, and
would not touch the larger, likelihood-side bias. Decide it on its own
merits, not as a fix for the cycle-length estimate.

### Schedule-bias simulation: explanation 1 is dead, 2 is not the answer either

`wockner-schedule-sim.R` (+ `.sh`), analysed by
`wockner-schedule-sim-analyze.R`, verified by `wockner-schedule-sim-check.R`.
Six fits: two prior arms (`sd_logit_cl` 1 and 2) x three noise replicates,
sharing noise seeds across arms so the prior comparison is paired. Outputs
are `_data/wock-schedsim-{fit,RES}-<arm>-rep<n>.rds`.

Design: simulate **every trial from one true `cycle_length`**, at the real
observation times and group structure, then fit `no_pool` and look for the
sampling-density correlation. There is no between-trial variation in the
truth, so anything that appears is manufactured by the design and the prior.
Generative parameters are the `pooled_cl` fit's posterior means, **all of
them** -- taking `no_pool`'s parameters and overwriting `cycle_length` would
pair per-trial phases with a pooled period, and `b_offset` is exactly where
forcing one cycle length pushes the timing (see the section above). True
`cycle_length` = 45.012 h.

**The headline is not the correlation. It is that the model does not recover
a cycle length it generated from.**

Cells: per-trial posterior mean `cycle_length` averaged over 13 trials, in
hours, with `(bias vs the true 45.012 h)` in brackets. The two columns are
the same simulated dataset fitted under two cycle-length prior widths, so
they are paired within a row.

*2026-10-21: over all seven `default` datasets (reps 4-5 converged on reseeds,
rep 6 never did), 6 converge and their mean bias is **+2.07 h** (+1.14 to
+2.58); the +1.97 h quoted throughout this file is reps 1-3 only
(`_scripts/baseline-bias-reps.R`, `_data/baseline-bias-reps-2026-10-21.txt`).*

| replicate | `sd_logit_cl` = 1 | `sd_logit_cl` = 2 |
|---|---|---|
| rep1 | 47.59 (+2.58) | did not converge |
| rep2 | 46.23 (+1.22) | 46.06 (+1.04) |
| rep3 | 47.21 (+2.19) | 47.09 (+2.08) |

- **Not a solver mismatch.** The simulation generates with `mat_exp_series`
  and the likelihood evaluates with `ew_poly_series`. `run_check = 1` puts
  `max_rel_diff` at 5e-13 over 150 draws, so they share a forward model. This
  check is the reason the bias can be read as a property of the design.
- **Not the prior.** Quadrupling the prior variance moved the estimate by
  0.145 h. That part is a direct measurement and stands.
  - An earlier version of this section went further, extrapolating the two
    arms through a normal-normal approximation to an "implied likelihood-only
    estimate" of 46.52 h, i.e. +1.5 h. **That number was wrong and is
    withdrawn.** `wockner-schedule-bias-profile.R` measured the likelihood
    directly instead of extrapolating to it, and found no such bias (below).
    The lesson is the obvious one: a two-point extrapolation through a
    nonlinear transform, on two replicates, was not evidence, and labelling
    it "read the sign, not the third digit" did not make it safe to report.
- **The noise draw matters far more than the prior.** Within a replicate the
  two arms agree closely; across replicates the population estimate moves
  ~1 h. Any single simulated dataset is a weak read.

**The correlation does reappear, but not demonstrably at full strength.**

Cells: Pearson correlation across 13 trials between each trial's posterior
mean `cycle_length` and its observations per series. Dimensionless; the
simulated row lists one value per replicate, not a range.

| | correlation of posterior means |
|---|---|
| real data | -0.933 |
| simulated, `sd_logit_cl` = 1 | -0.874, -0.354, -0.186 |
| simulated, `sd_logit_cl` = 2 | -0.893, -0.338 |

Zero of five replicates reached -0.933; the closest was -0.893. On the
within-draw statistic the real value sits at P ~ 0.16-0.19 against the
simulated distributions. So the schedules manufacture a correlation of the
right sign that sometimes gets close, and three noise realizations cannot
say whether they routinely reach -0.93.

**Do not mix the two correlation statistics.** Comparing the real
*point-estimate* correlation against a simulated *per-draw* distribution
guarantees an extreme-looking answer and means nothing; the per-draw version
is attenuated by posterior noise. An earlier version of the analysis script
did exactly that and reported P = 0.0000. It now reports the two separately
and refuses to cross them.

**What this changes.** The hierarchical fits are biased upward by +1.0 to
+2.6 h on data generated from a known cycle length, and widening the prior
barely touches it. Any reported cycle-length number inherits that. But
fixing it is not a matter of choosing a better prior, and it is not the
observation schedules aliasing the likelihood either -- see the next section.

### Where the bias is, by elimination

`wockner-schedule-bias-profile.R`, output `_data/wock-schedbias-profile.rds`.
Maximum likelihood at the real observation schedules: no prior, no hierarchy,
no MCMC. Simulate from the known truth, maximize, see where the maximum
lands. Cheap because all series in a trial share one trajectory (the same
dedup `archer_fit.stan` does), so one full-grid solve per likelihood
evaluation.

**The control is what licenses the rest**: with noiseless data the maximum
must land exactly on the truth, and it does, to 0.00e+00 h for all 13 trials.
The first version of this script failed that control on one trial, because
`n_full` was set to `max(ts)/dt_full` instead of
`round(max(ts)/dt_full) + 1` (`archer_fit.stan:179`), so every trial observed
at t = 216 indexed past the end of its trajectory and scored `1e12`
everywhere. Without the control that would have been a fabricated row in a
results table.

Cells: `bias` is the estimated `cycle_length` minus the true 45.012 h, in
hours, averaged over replicates; **positive means overestimation**. These are
maximum-likelihood point estimates with no prior and no MCMC, so `precision`
is the spread across independent simulated datasets, not a posterior width.

| estimator | bias vs truth 45.012 h | precision |
|---|---|---|
| per-trial MLE, averaged over 13 trials | **-0.195 h** | 16 replicates, se ~0.22 |
| pooled MLE, one `cycle_length` for all trials | **+0.544 h** | 8 replicates, 95% CI -0.26 to +1.34 |
| hierarchical posterior, `sd_logit_cl = 2` | +1.56 h | paired replicates 2-3 |
| hierarchical posterior, `sd_logit_cl = 1` | +1.71 h | paired replicates 2-3 |

- **The likelihood is not biased upward at these schedules.** Per trial the
  mean bias is indistinguishable from zero, and the pooled maximum is
  +0.54 h with a confidence interval spanning zero (p = 0.15, n = 8). There
  may be a small positive bias; there is certainly not a +1.5 h one.
- **The schedules do not manufacture the correlation at the likelihood
  level either.** `corr(per-trial MLE, obs_per_series)` is **+0.126** on the
  means and **+0.031 (95% -0.317 to +0.477)** within a replicate. The wrong
  sign, centred on zero. This is the cleanest test of explanation 2 run so
  far and it comes back negative.
- **A single trial barely identifies `cycle_length` at all.** Per-trial MLE
  sds are 1.9-4.6 h, against per-trial *posterior* sds of 1.15-1.51 h in the
  hierarchical fit. Most of what pins down a trial's cycle length in the
  fitted model comes from the other trials, not from that trial's own data.
- **The hierarchy is not where it lives either.** An earlier version of this
  section put ~1.1 h on the hierarchical structure by subtracting an
  unpaired likelihood figure from an unpaired posterior one. That arithmetic
  was invalid -- replicate-to-replicate spread is ~1 h, larger than the
  differences being separated, so only within-replicate comparisons can be
  subtracted. Fitting `pooled_cl` to the same simulated datasets (arm
  `no_hier`) gives the paired answer:

  Cells: cycle-length **bias** in hours -- posterior mean `cycle_length`
  minus the simulated truth of 45 h -- one row per noise replicate, so the
  four numbers in a row are paired on the same simulated dataset. `sd 1` and
  `sd 2` are the `sd_logit_cl` prior scale. `hierarchy` is `no_pool` sd 1
  minus `pooled_cl`, the part of the bias the hierarchical structure
  contributes; positive means biased high.

  | replicate | `no_pool` sd 1 | `no_pool` sd 2 | `pooled_cl` | hierarchy |
  |---|---|---|---|---|
  | rep2 | +1.218 | +1.044 | +0.928 | +0.290 |
  | rep3 | +2.194 | +2.077 | +1.968 | +0.226 |

  The hierarchy contributes ~0.25 h and the prior (sd 1 to 2) ~0.15 h.
  Removing the hierarchy entirely leaves +0.93 h and +1.97 h. So the bulk of
  the bias is in the single-cycle-length fit itself, and the replicate-to-
  replicate swing (+0.93 vs +1.97 on the same design, differing only in
  noise) is larger than every structural effect measured.

  This does not contradict the unbiased per-trial MLEs above: a pooled
  maximum weights trials by information rather than averaging them, and its
  own replicate spread is ~0.96 h. The paired pooled MLE on these exact two
  datasets is what splits the remainder into likelihood and prior;
  `wockner-schedule-bias-profile.R`'s last stage computes it.

  A third arm, `tight_sigma` (`no_pool` with `sd_bs_cl = 0.001`), was meant
  as the within-model control, since `no_hier` answers the question by
  changing the model. It was **cancelled**: it ran ~5x slower than every
  other arm -- a centred parameterization pinned at a near-zero scale is the
  geometry HMC handles worst -- and was heading for 4-6 h and probably a
  non-converged fit. The control it would have provided is instead a reading
  of the two Stan programs: `archer_fit_pooled_cl.stan` differs from
  `archer_fit.stan` only in the cycle-length block (a scalar `logit_cl`
  broadcast by `rep_vector` in place of `mu_logit_cl`/`sigma_logit_cl`/
  `eta_cl`, and the `n_grp_cl >= 2` reject dropped). Likelihood,
  `reduce_sum`, trajectory dedup, Erlang window and generated quantities are
  identical, and both put the same `normal(mean_logit_cl, sd_logit_cl)` prior
  on their population location. The arm is still defined in
  `wockner-schedule-sim.R` if it is ever wanted; note it needs
  `center_cl = 0` to stand a chance of sampling.

**Not a posterior-summary artifact.** `wockner-schedule-sim-mode.R`, output
`_data/wock-schedsim-mode.rds`. `cycle_length` is bounded and nonlinearly
transformed, so a skewed posterior summarized by its mean would manufacture
part of the gap. It does not: across the five converged fits the posterior
mean and mode of the population `cycle_length` differ by **-0.044 h**, mean
posterior skew is **-0.016**, and the bias is +1.82 h by the mean against
+1.87 h by the mode. The posterior is symmetric and the bias is in it, not in
the choice of summary. Same conclusion applying the transform after
summarizing `mu_logit_cl` rather than before.

### The simulation does not recover its own nuisance parameters

The finding that matters most here, and it was turned up by chasing the
cycle-length bias rather than looked for. `wockner-schedule-sim-analyze.R`'s
nuisance-recovery stage compares each simulation fit's posterior means against
the values the data were generated from:

Cells: `truth` and `estimated` are posterior means averaged over the
parameter's groups (14 `grp_init`, 13 `grp_R`, 27 `grp_sd`), on each
parameter's own scale; `difference` is `estimated - truth` in those units;
`relative` is that divided by `truth`, so **0% is perfect recovery**.
Averaged over 7 replicates that share the mean-vector truth.

| parameter | truth (mean) | estimated | difference | relative | prior |
|---|---|---|---|---|---|
| `b_shape` | 14.9 | 8.90 | **-5.95** | -40% | `lognormal(2, 0.5)`, median 7.39 |
| `log10_total0` | 0.425 | 0.854 | **+0.429** | +101% | `normal(1, 0.25)` |
| `b_offset` | 0.254 | 0.369 | +0.114 | +45% | -- |
| `R` | 6.24 | 4.73 | -1.50 | -24% | median `max_R * inv_logit(-2)` = 5.98 |
| `sd_iRBC` | 0.598 | 0.607 | +0.009 | +1% | -- |

`b_shape` lands almost exactly on its prior median instead of on the truth,
and `log10_total0` moves halfway to its prior mean. Only `sd_iRBC` is
recovered.

An earlier version of this section explained that as a three-way
`(log10_total0, R, b_shape)` ridge. **That was wrong**: `wockner-ridge.R`
finds `b_shape` essentially uncorrelated with the others in the real
posterior (median +0.026 against `log10_total0`, +0.004 against `R`, over all
14 groups). The ridge is `log10_total0` against `R` alone -- see the next
section.

This is also where the maximum-likelihood/posterior gap comes from. The paired
ladder, all on the same simulated datasets:

Cells: bias in hours -- estimated population `cycle_length` minus the true
45.012 h, **positive means overestimation**. All three columns are fitted to
the same simulated dataset within a row, so differences across a row are
paired and differences down a column are not.

| replicate | pooled MLE | `pooled_cl` posterior | `no_pool` posterior |
|---|---|---|---|
| rep1 | +1.01 | -- | +2.58 |
| rep2 | **-1.18** | +0.928 | +1.218 |
| rep3 | +0.711 | +1.968 | +2.194 |

On rep2 the data alone say 43.8 h and the fitted model says 45.9 h. That
2.1 h gap is not the cycle-length prior, which moves the estimate 0.15 h when
widened; it is the nuisance priors dragging `cycle_length` along the ridge,
plus the MLE fixing `sd_iRBC` at truth where the fit estimates it.

The truth used here was the `pooled_cl` fit's posterior **mean vector**, and
with correlated parameters a mean vector is not a coherent parameter set: it
can sit where no posterior draw sits. That was the leading suspect for the
mis-recovery, and the simulation was rebuilt from single posterior draws to
test it. **It is not the explanation** -- recovery is no better from a draw.
See "Rebuilt from posterior draws" below; the numbers in this table stand as
a property of the model at this design, not as an artifact of the truth
construction.

### The ridge is real, but the simulation's weak identification is not

`wockner-ridge.R`, output `_data/wock-ridge.rds`. Post-hoc on the saved real
`no_pool` fit, no refitting. Asks whether the nuisance mis-recovery above is a
property of the model on real data or an artifact of how the simulation's
truth was built.

**Posterior correlations, over all 14 `grp_init` groups:**

Cells: within-draw Pearson correlation between the two parameters, computed
separately in each of the 14 `grp_init` groups of one saved real-data
`no_pool` fit; `median` and `range` are over those 14 groups. Dimensionless.

| pair | median | range |
|---|---|---|
| `log10_total0` vs `R` | **-0.886** | -0.958 to -0.811 |
| `b_offset` vs `cycle_length` | +0.517 | **-0.932 to +0.667** |
| `b_shape` vs `log10_total0` | +0.026 | -0.050 to +0.064 |
| `b_shape` vs `R` | +0.004 | -0.030 to +0.066 |
| `b_shape` vs `cycle_length` | -0.094 | -0.267 to +0.083 |

- **`log10_total0` against `R` is a genuine ridge**, in every group, |r| ~0.89:
  a larger starting population with slower growth gives a similar trajectory.
- **`b_shape` is not in it.** It is independent of everything else, so no
  trade-off explains its mis-recovery in the simulation.
- **`b_offset` against `cycle_length` does not generalize.** Group 1 gives
  -0.932, which is where a single-group read would have stopped; the median
  over all groups is +0.52 and the sign flips. Check every group before
  quoting this pair.

**The real data are informative where the simulated data were not**, compared
on the scale each prior is written on (a lognormal's natural-scale sd grows
with its location, so `b_shape` must be compared on the log scale):

Cells: `real posterior` is the posterior mean **in `grp_init` group 1 only**,
on the parameter's natural scale -- `wockner-ridge.R:49` fixes `gi` at group
1, which is the group `b_shape`, `b_offset` and `log10_total0` are indexed
by. It is **not** a mean over the 14 groups, as an earlier version of this
caption said; over all 14, `b_shape` is **14.91** (range 10.99-19.23), from
`_data/wock-prior-panel.rds`. The last column is the posterior sd divided by
the prior sd, group 1 only, **each computed on the scale that prior is
written on** (log scale for the lognormal), so **a ratio near 1 means the
data added nothing** and near 0 means the likelihood dominates.

| parameter | prior | real posterior | posterior sd / prior sd |
|---|---|---|---|
| `b_shape` | `lognormal(2, 0.5)`, median 7.39 | **18.9** | 0.759 (log scale) |
| `log10_total0` | `normal(1, 0.25)` | **0.312** | 0.697 |
| `R` | median `max_R * inv_logit(-2)` = 5.96 | 5.88 | 0.106 |

On real data the likelihood moves `b_shape` from 7.39 to 18.9 and
`log10_total0` from 1 to 0.312, well away from both priors. In the simulation,
generated from `b_shape` = 14.9, the fit returned 8.90 -- back at the prior
median. The simulated data are therefore less informative than the real data.

**Both halves of "well away from both priors" have since been retired.** For
`log10_total0`, by the misspecification section below. For `b_shape`, by the
eight-fit panel: its posterior CV over all 14 groups is 0.433 against a prior
CV of 0.533, so the default prior is doing nearly all the work, and widening
it moves the posterior mean from 14.9 to 65.4. This section's group-1 read of
18.9 is the **highest** of the 14 groups, which is what made the move look
larger than it is -- the single-group trap this section warns about for
`b_offset`, in its own table.

Two cautions on this comparison. First, it is across fits: 18.9 is the real
**`no_pool`** posterior, while the simulation's truth came from **`pooled_cl`**
(14.9). Second, the obvious explanation -- that the mean-vector truth broke
the parameter correlations -- has since been tested directly and **rejected**;
see the next section. Whatever makes the simulated data less informative than
the real data at the same observation times and the same sample size is not
yet identified.

Note what this does *not* say. The `log10_total0`/`R` ridge is real and
pervasive, and `R` sitting near its prior median is a coincidence of location,
not evidence the prior is driving it -- its posterior is a tenth of the prior
width.

### Rebuilt from posterior draws: the mean-vector explanation is dead

`wockner-schedule-sim.R` with `SCHEDSIM_TRUTH_DRAW=<i>` in the environment
takes draw `i` of `wock-fit-pooled_cl.rds` as the truth instead of the
posterior mean vector, writes `truth_source` and `truth_nuisance` into the
summary, and names the output `default-rep2-draw<i>`. Three draws were run
(500, 1500, 2500), all on replicate 2's noise seed so the only thing that
changes against `default-rep2` is the truth. Output
`_data/schedsim-analyze.log`.

`draw1500` is **excluded**: R-hat 1.107, 301 divergences (7.5%), min ESS 26.
That leaves two usable draw-based replicates, which is thin, and every number
below should be read with that in mind.

**Nuisance recovery does not improve.** Relative difference, posterior mean
against the truth actually simulated from:

Cells: `(estimate - truth) / truth` as a percentage, where the estimate is
the posterior mean averaged over the parameter's groups and the truth is what
that replicate was simulated from; **0% is perfect recovery**. The mean-vector
column averages 7 replicates, the draw columns are single replicates.

| parameter | mean vector (n=7) | draw 500 | draw 2500 |
|---|---|---|---|
| `b_shape` | -40% | -26% | -22% |
| `log10_total0` | +101% | **+110%** | **+133%** |
| `R` | -24% | -24% | -27% |
| `b_offset` | +45% | +199% | +45% |
| `sd_iRBC` | +1% | -0.2% | -0.7% |

`b_shape` recovers somewhat better and `log10_total0` recovers *worse*. Only
`sd_iRBC` is recovered under either truth. A coherent parameter vector was the
leading explanation for the mis-recovery and it does not survive contact with
the test.

**The cycle-length bias survives:**

Cells: `truth` is the single `cycle_length` all 13 trials were simulated
from, in hours; `fitted mean` is the per-trial posterior mean averaged over
13 trials, in hours; `bias` is `fitted mean - truth`, so **positive means the
fit overestimates**. One simulated dataset per row.

| replicate | truth | fitted mean | bias |
|---|---|---|---|
| `default-rep1` | mean vector, 45.012 | 47.59 | +2.58 |
| `default-rep2` | mean vector, 45.012 | 46.23 | +1.22 |
| `default-rep3` | mean vector, 45.012 | 47.20 | +2.19 |
| `default-rep2-draw500` | draw, 45.443 | 47.12 | **+1.68** |
| `default-rep2-draw2500` | draw, 45.426 | 46.28 | **+0.86** |

Both draw-based values sit inside the replicate-to-replicate spread of the
mean-vector runs (+1.22 to +2.58), so the truth construction is not
distinguishable as a source of bias at n=2. What is now established is the
negative: the bias is **not** an artifact of simulating from an incoherent
parameter vector.

**Sampling-density correlation, per-trial posterior means against observations
per series:**

Cells: Pearson correlation across the 13 trials between each trial's
posterior mean `cycle_length` and its observations per series. Dimensionless,
one value per fit; **more negative means sparser-sampled trials got longer
cycle lengths**.

| source | r |
|---|---|
| real data | **-0.933** |
| `default`, mean vector (n=3) | -0.186, -0.354, -0.874 |
| `wide`, mean vector (n=2) | -0.338, -0.893 |
| `default-rep2-draw500` | -0.634 |
| `default-rep2-draw2500` | -0.557 |

0 of 7 simulated replicates reach the real value. Read alongside the per-draw
statistic, which carries each trial's uncertainty: real -0.515 (95% -0.852 to
+0.137) against simulated -0.13 to -0.20 depending on arm. The two statistics
are not interchangeable and are reported separately for that reason -- see the
comment block in `wockner-schedule-sim-analyze.R`.

So the schedules plus the model manufacture a correlation of roughly -0.2 to
-0.6 out of nothing, which is a large share of -0.93 but does not account for
it.

### Inoculum-anchored prior for `log10_total0` (package change)

Idea: `y` is in infected RBC per mL and the inoculation sizes are known in
viable parasites, so `log10(inoculum / 5000 mL)` is a per-`grp_init`
prediction of `log10_total0` rather than a guess. It replaces
`normal(mean_log10_total0, sd_log10_total0)` with a hierarchy centred on the
anchor:

```stan
delta_total0[1] ~ normal(mean_delta_total0, sd_delta_total0);
sigma_total0[1] ~ normal(0, sd_bs_total0) T[0,];
log10_total0 ~ normal(anchor_log10_total0 + delta_total0[1], sigma_total0[1]);
```

`delta_total0` is a single shared offset on the log10 scale, estimated, not
fixed. It is unbounded by design: a fraction bounded at 1 would be violated by
anyone whose blood volume is under 5 L, and the establishment fraction has no
reliable published value to fix it to. `delta_total0` and `sigma_total0` are
declared `array[total0_anchor]`, so they are **zero-sized and cost nothing**
when the anchor is off, which is the default.

What `wockner-inoc-prior.R` (output `_data/wock-inoc-prior.rds`) found on the
real fit, and what the anchored fit has to reproduce or contradict:

- The fit wants **+0.811 log10 more** parasites at t=0 than were inoculated,
  a factor of 6.47. That is the value `delta_total0` should land on.
- Blood volume cannot absorb it. +-10% moves the anchor 0.041 log10; closing
  0.811 would need a blood volume of 772 mL.
- Between-group sd of `log10_total0` is 0.165 against a within-group posterior
  sd of 0.181, ratio 0.91. One shared offset is compatible with the data;
  a per-group offset is not required.
- Implied `R` at the anchor is **9.96**, from regressing `log10(R)` on
  `log10_total0` across draws (slope -0.25 along the ridge). An earlier
  arithmetic estimate of ~20 ignored sequestration and is wrong. 9.96 sits
  between *in vitro* 3D7 (~8) and the burst-size ceiling (median 15-18,
  max 32), and well under Wockner's 28.7-35.4.

`max_R` stays at 50. It is deliberately permissive so the model does not
structurally exclude the Wockner range, which would make the two sets of
estimates incomparable.

Package state: `plasmofit` **0.0.0.9008**, installed and tested (171 passing,
0 failing). Documentation regenerated at 0.0.0.9009 with roxygen2 8.1.0;
`tools::checkDocFiles()` and `tools::undoc()` are both clean. The change
touches all four Stan programs, `R/archer-fit.R`, and
`tests/testthat/test-archer-stan-data.R`. Validation run: anchor off by
default with an all-zero anchor vector; `inoc_size = "inoc_size"` reproduces
`wockner-inoc-prior.R`'s independent per-group prediction; `blood_volume_ml`
rescales by exactly log10 of the ratio; all four bad-input paths error.

### Regression test for the anchor

`_scripts/wockner-anchor-regression.R`, output `_data/anchor-regression.log`.
The question is whether `total0_anchor = 0` under 0.0.0.9008 still targets the
posterior that the pre-anchor code did. It matters because the `else` branch
is supposed to be the original prior statement verbatim and the two new
parameters are supposed to be zero-sized.

**Do not test this by comparing draws.** The first version of this script
demanded bit-identical draw matrices and reported FAIL. That bar is
unreachable: the reference was sampled by a **different compiled DSO**, and
recompiling can reorder floating-point operations, which HMC amplifies into a
completely different trajectory within a few leapfrog steps. A second version
compared posterior sds against a flat 0.9-1.1 band and also reported FAIL;
that band is arbitrary in the other direction, because the Monte Carlo error
on a posterior sd scales with effective sample size, and the parameters that
tripped it (`b_off_vec`, ESS 500-800) carry several percent of it per fit.
Neither FAIL was evidence about the code.

**The design that does work is three fits:**

| fit | code | seed | file |
|---|---|---|---|
| reference | pre-change | A | `_data/regress-ref-fit-default-rep2.rds` |
| rebuilt | post-change | A | `_data/wock-schedsim-fit-default-rep2.rds` |
| null run | post-change | B | `_data/wock-schedsim-fit-default-rep2-seed*.rds` |

reference-vs-rebuilt is the test. rebuilt-vs-null-run is the null: identical
code and identical data, different sampler seed, so everything it shows is
run-to-run variation. Splitting one fit's chains is **not** a substitute for
it -- that holds the step-size and mass-matrix adaptation constant, and those
adapt separately in every run (0.0210 against 0.0203 here, with 1.04M against
0.90M leapfrog steps and 49 against 25 divergences).

`SCHEDSIM_FIT_SEED=<n>` in `wockner-schedule-sim.R` refits the same simulated
data with a different sampler seed and names the output `...-seed<n>`:

```
sbatch --array=2 --job-name=wock-seednull \
    --output=_data/wock-seednull.out --error=_data/wock-seednull.err \
    --export=ALL,SCHEDSIM_FIT_SEED=271828183 \
    _scripts/wockner-schedule-sim.sh
```

**Result so far, means (the substantive half, and it passes):**

- parameter name sets identical, 208 each -- so the zero-sized
  `delta_total0` and `sigma_total0` really do contribute no columns
- `|z|` on posterior means, scaled by each fit's MCSE: median 0.73,
  90th percentile 1.60, max 2.67; **0 of 208 above 3**
- `log10_total0`, the one parameter whose prior statement the change touches:
  max `|z|` 1.79, sd ratio 0.964-1.049
- widest movers are `sd_iRBC[2]` (z 2.67) and `b_shape[4]` (z -2.34), neither
  connected to the anchor

**Widths, against the null run (seed 271828183), and the verdict:**

Cells: for each of 208 parameters, `|log(sd_A / sd_B)|` where sd is the
posterior sd; the columns are the median and 95th percentile of that over the
208. Dimensionless; **0 means the two fits give identical posterior widths**.

| | median \|log sd ratio\| | 95th percentile |
|---|---|---|
| test, pre-change vs post-change | 0.0262 | 0.1248 |
| null, same code, different seed | 0.0368 | 0.1241 |

Inflation at the 95th percentile: **1.01x**, against a threshold of 1.5x fixed
before the null run existed. Null run health: max R-hat 1.0287, 39
divergences, so it converged and is entitled to serve as the null. Means on
the null pair behave like the test pair (median \|z\| 1.12 against 0.73, 0 of
208 above 3 in both).

**Verdict: PASS.** The anchor switched off targets the same posterior as the
pre-change code.

Note how badly the two earlier bars misled. Bit-identity said FAIL. The flat
0.9-1.1 band on sd ratios said FAIL. The within-fit split-half null put the
inflation at 1.41x, which also would have said FAIL at any sensible
threshold — and the reason it is wrong is visible in the numbers: two halves
of one fit share an adapted step size and mass matrix, so they agree more
closely than two independent runs do. Only the between-run null is the right
comparison, and it gives 1.01x.

The script also refuses to pass on a null run with R-hat above 1.05. A badly
mixed null has inflated widths and would make **any** test pair look
acceptable, so a pass obtained against one means nothing. In that case it
reports INCONCLUSIVE and asks for another `SCHEDSIM_FIT_SEED`.

### Information content: the simulated designs are not the poorer ones

`wockner-sim-information.R`, output `_data/sim-information.log` and
`_data/wock-sim-information.rds`. Open thread 3, answered and closed.

The lead was that simulated `log10(y + 1)` has sd 0.85-0.89 against a real
1.01, which looked like it might explain why the simulation recovers
`b_shape` low and `log10_total0` high. **It does not.** Raw spread is the
wrong quantity: information about a periodic parameter comes from the
oscillation, not from the trend or the overall scale. Detrending each series
on time and dividing the remaining signal by that series' `sd_iRBC` gives

Cells: `signal` is the median over 177 series of the sd of the **noiseless**
trajectory after removing a within-series linear trend in time, in log10
units; `noise` is the median over series of that series' `sd_iRBC`, same
units; the fourth column sums `(signal/noise)^2` weighted by each series'
observation count over all 1130 observations, so it is dimensionless and
**larger means more information about the oscillation**; `vs real` is that
sum divided by the real data's.

| dataset | signal (wiggle) | noise | sum (signal/noise)^2 | vs real |
|---|---|---|---|---|
| real | 0.204 | 0.585 | 149 | -- |
| `sim-rep1/2/3` | 0.207 | 0.590 | 145 | **0.97** |
| `sim-draw500` | 0.229 | 0.608 | 195 | 1.31 |
| `sim-draw1500` | 0.230 | 0.606 | 197 | 1.32 |
| `sim-draw2500` | 0.218 | 0.624 | 174 | 1.17 |

The apples-to-apples comparison is `sim-rep1/2/3` against real, because both
build their trajectory from a posterior **mean**: ratio **0.97**, which is no
deficit at all. The draw-based replicates come out 1.17-1.32 precisely
because a draw is less shrunk than a mean, which is a useful internal check
that the machinery is measuring what it claims to.

So the mis-recovery is not an information deficit and needs another
explanation. **The natural successor hypothesis: the estimator is biased at
this design, and the real fit is subject to the same bias.** If simulating
from `b_shape` = 14.9 returns 8.90, a 40% shortfall, then the real fit's 18.9
is not evidence that the real data pin `b_shape` down — it is an estimate
from the same biased estimator, and the true value would be higher still.
That reframes the ridge section's "the real data are informative where the
simulated data were not", which compared a real estimate against a simulated
truth as though the former were unbiased.

**A separate finding, not what was being looked for.** The real data's extra
spread is entirely within series (ratio 0.80-0.86) and not between them
(0.83-1.01), while the *detrended* within-series scatter is if anything
larger in simulation (0.53-0.57 against a real 0.508). All of the real
excess therefore sits in the within-series **linear trend**: real series rise
and fall more steeply over time than the fitted trajectories do, with a
median within-series range of 2.56 log10 units against 1.95-2.21 simulated.
That is a lack-of-fit signal in the model's time course, independent of
everything above, and nobody has looked at it.

### The `log10_total0` prior was misspecified, and that is most of the story

`wockner-anchor-check.R`, output `_data/anchor-check.log` and
`_data/wock-anchor-check.rds`. Three fits to the **real** data.

Cells: each parameter column is the **posterior mean, then averaged over that
parameter's groups** -- 14 `grp_init` for `log10_total0`, 13 `grp_R` for `R`,
13 `grp_cl` for `cycle_length`, 27 `grp_sd` for `sd_iRBC`. `log10_total0` is
in log10 iRBC/mL, `cycle_length` in hours, `R` and `sd_iRBC` dimensionless.
`loo elpd` is expected log pointwise predictive density over all 1130
observations; **higher (less negative) is better**. One fit per row, no
replicates.

| config | prior on `log10_total0` | `log10_total0` | `R` | `sd_iRBC` | `cycle_length` | loo elpd |
|---|---|---|---|---|---|---|
| `no_pool` | `normal(1, 0.25)` | +0.430 | 6.23 | 0.597 | 45.32 | -1053.2 |
| `np_wide_total0` | `normal(1, 1)` | -0.913 | 14.9 | 0.544 | 45.52 | **-950.7** |
| `np_anchor` | anchored on the inoculum | -1.18 | 17.9 | 0.543 | 46.14 | **-948.5** |

`loo_compare`, over the same 1130 observations. Cells: `elpd_diff` is each
row's elpd minus the best row's, so it is 0 for the best and negative for the
rest; `se_diff` is the standard error **of that paired difference**, which is
much smaller than the se of either elpd because the two share observations.

| | elpd_diff | se_diff |
|---|---|---|
| `np_anchor` | 0.00 | -- |
| `np_wide_total0` | -2.13 | 2.91 |
| `no_pool` | **-104.70** | **12.83** |

**Read this the right way round.** The anchored fit beats the original by 8.2
standard errors, but it does **not** beat the control that merely widens the
old prior without using the inoculum at all (2.13 +- 2.91). So the entire
predictive gain comes from `normal(1, 0.25)` being **wrong**, and the
inoculum information adds nothing detectable. The anchor was worth building
because it is what exposed this, not because it wins.

Two things independent of elpd say the new location is the right one:

- The original fit implied **6.47x more parasites at t = 0 than were
  inoculated** -- an establishment fraction of 647%, which is impossible. The
  anchored fit gives `delta_total0` = **-0.798**, a factor of 0.16, i.e. a
  16% establishment fraction, which is unremarkable.
- `R` moves from 6.23 into the **15-18** range, which is where burst size
  puts it (median 15-18 per schizont, max 32). The old 6.23 was near the
  *in vitro* 3D7 figure of ~8.

**The prediction of `delta_total0` = +0.811 failed, and the failure is the
finding.** It assumed the anchored fit would leave `log10_total0` where the
unanchored fit put it. It did not: `log10_total0` moved -1.61. The ridge
itself held up exactly -- applying the measured slope
(`d log10(R) / d log10_total0` = **-0.280**) to the distance actually
travelled predicts `R` = **17.63** against an observed **17.95**. What was
wrong was the assumed landing point, which took a prior-dominated posterior
for a likelihood-dominated one.

**Consequence: `R` is not identified by these data.** It reads 6.2, 14.9, or
17.9 depending on the prior, and the last two are predictively
indistinguishable. Any `R` reported from this model is a statement about the
prior unless the prior is defended. The same caution applies, more weakly, to
`cycle_length`, which spans 45.3 to 46.1 across the three.

This also retires the ridge section's claim that the real data move
`log10_total0` "well away from both priors". They do not: relax the prior and
it moves another 1.3 decades.

### Thread 2: it is the `b_shape` prior, and the ridge is not the mechanism

From `wockner-schedule-sim-analyze.R`, paired within replicate because
replicate-to-replicate spread (~1 h) exceeds the effects being measured. All
arms run on the same simulated datasets as `default`.

**Change in cycle-length bias when a prior is widened.** Cells: bias is the
per-trial posterior mean `cycle_length` averaged over 13 trials, minus the
known true `cycle_length`, in **hours**. Each entry is that arm's bias minus
`default`'s bias **on the same simulated dataset** (noise seeds are shared),
so it is paired; **negative means widening reduced the bias**. `mean change`
averages the three replicates; `per replicate` lists them in order 1, 2, 3.

| arm | widened | mean change | per replicate |
|---|---|---|---|
| `wide_bshape` | `sd_log_b_shape` 0.5 -> 1.5 | **-0.501 h** | -0.531, -0.452, -0.519 |
| `wide_nuis` | both | -0.540 h | -0.142, -1.08, -0.398 |
| `wide_total0` | `sd_log10_total0` 0.25 -> 1 | +0.129 h | +0.429, -0.156, +0.113 |

**Recovery of the nuisance parameters themselves, by arm.** Cells: posterior
mean averaged over the parameter's groups (14 `grp_init` for `b_shape` and
`log10_total0`, 13 `grp_R` for `R`), then averaged over the 3 replicates of
that arm; the bracketed percentage is `(estimate - truth) / truth`, so **0%
is perfect recovery** and the sign says which way it misses. `truth` is the
value the data were simulated from, identical across arms.

| parameter | truth | `default` | `wide_bshape` | `wide_total0` |
|---|---|---|---|---|
| `b_shape` | 14.9 | 8.89 (-40%) | **23.9 (+61%)** | 8.68 (-42%) |
| `log10_total0` | 0.425 | 0.858 (+102%) | 0.858 (+102%) | **0.533 (+25%)** |
| `R` | 6.24 | 4.75 (-24%) | 4.71 (-24%) | **5.92 (-5%)** |

The dissociation is clean and it is the opposite of what was expected:

- Widening the **`log10_total0`** prior fixes `log10_total0` (+102% to +25%)
  and `R` (-24% to -5%) -- and does **nothing** to the cycle-length bias
  (+0.13 h, sign inconsistent across replicates).
- Widening the **`b_shape`** prior does nothing for `log10_total0` or `R`,
  overshoots `b_shape` itself (-40% to +61%), and removes **0.50 h** of
  cycle-length bias, with a spread of only 0.08 h across three replicates.

**So the `log10_total0`/`R` ridge is not what drags `cycle_length`.** The
`b_shape` prior is, and `b_shape` is off the ridge entirely -- median
posterior correlation +0.026 with `log10_total0` and +0.004 with `R` (see
"The ridge is real"). The standing hypothesis in this file, that the bias came
from nuisance priors dragging `cycle_length` **along the ridge**, is wrong.

The real-data fits agree on the part they can speak to: relaxing the
`log10_total0` prior there moved `cycle_length` +0.20 h, against +0.13 h in
the simulation.

**Budget for the cycle-length bias** at the `default` arm, whose mean bias is
+1.97 h over replicates 1-3. Cells: `size` is hours of cycle-length bias
attributable to that source, each from a paired within-replicate contrast
against `default` on the same simulated datasets. These are not guaranteed to
sum to the total, and do not.

| source | size | how measured |
|---|---|---|
| `b_shape` prior | ~0.50 h **(superseded: 0.43 h)** | paired, `wide_bshape` vs `default` |
| hierarchy | ~0.25 h | paired, `no_hier` vs `default` |
| cycle-length prior | ~0.15 h | paired, `wide` vs `default` |
| `log10_total0` prior | ~0 | paired, `wide_total0` vs `default` |
| **unexplained** | **~1.07 h** | the remainder |

Over half is still unaccounted for.

**Superseded in two places by later sections.** The `b_shape` prior's share
is **0.43 h** at n=4, not 0.50 h at n=3, with a spread four times wider (see
"Refits: the budget reaches n=4"). And the one-at-a-time decomposition is the
wrong shape: the two nuisance priors are super-additive on `cycle_length`
(see "the eight-fit prior panel"). The unexplained remainder is unchanged and
is now ~1.5 h on the real-data scale (see "`b_shape` is not identified").

### Threads 2 and 3 on real data: the eight-fit prior panel

`_scripts/wockner-prior-panel.R`, output `_data/prior-panel.log`, summaries
`_data/wock-prior-panel.rds`. Fits are `_scripts/wockner-fit.R` tasks 1, 2,
8-13; tasks 10-13 are SLURM 28931, all four `COMPLETED`. The supplementary
spread check below is `_scripts/panel-bshape-spread.R`, output
`_data/panel-bshape-spread.log`.

**What licenses the rest.** Cells: one row per fit; `div` is divergent
transitions after warmup summed over 4 chains and `div_pct` the same as a
percent of the 4000 post-warmup transitions, `max_rhat` the largest split
R-hat over all parameters, `min_ess` the smallest bulk n_eff over all
parameters. Absolute, not a comparison.

| fit | div | div_pct | max_rhat | min_ess |
|---|---|---|---|---|
| `no_pool` | 42 | 1.05 | 1.01 | 246 |
| `np_wide_total0` | 82 | 2.05 | 1.02 | 160 |
| `np_wide_bshape` | 45 | 1.12 | 1.01 | 324 |
| `np_wide_both` | 137 | 3.42 | 1.02 | 214 |
| `np_anchor` | 74 | 1.85 | 1.03 | 186 |
| `pooled_cl` | 45 | 1.12 | 1.01 | 569 |
| `pl_wide_total0` | 78 | 1.95 | 1.01 | 205 |
| `pl_wide_both` | 160 | 4.00 | 1.02 | 230 |

All eight clear the R-hat < 1.05 gate, so nothing is dropped. **The
divergences are the standing caveat**: they are non-zero everywhere and rise
with each widening, to 3.4% and 4.0% in the two fits with both priors
widened. Every posterior mean below is a mean over an imperfectly explored
posterior, and the two `wide_both` fits are the ones to distrust first.

The panel reproduces both numbers it inherits -- the pooling offset (-0.304
h, paired mean z -3.79) and the original `no_pool`/`pooled_cl` elpd
difference (-1.38, se 1.03) -- from the fits that already existed.

#### Thread 2: the `b_shape` prior carries cycle length on real data too

Two contrasts, because the isolated effect and the effect on top of a
corrected `log10_total0` prior are different questions. Cells: `from` and
`to` are posterior means averaged over the parameter's groups (14 `grp_init`
for `log10_total0` and `b_shape`, 13 for `R` and `cycle_length`, 27 for
`sd_iRBC`); `shift` is `to` minus `from` averaged over groups and **paired by
group**; `mean_z` is that paired shift over its Monte Carlo standard error
averaged over groups, so it says the shift beats MCMC noise and **nothing
more** -- it is not an inferential z. Units: `cycle_length` in hours,
`log10_total0` and `sd_iRBC` in log10 units, `R` and `b_shape`
dimensionless.

| contrast | parameter | from | to | shift | mean_z |
|---|---|---|---|---|---|
| `no_pool` -> `np_wide_bshape` | `cycle_length` | 45.3 | 44.8 | **-0.468** | -8.41 |
| | `b_shape` | 14.9 | 65.4 | +50.5 | 40.0 |
| | `log10_total0` | +0.430 | +0.431 | +0.0007 | -0.12 |
| | `R` | 6.23 | 6.24 | +0.0095 | 0.77 |
| | `sd_iRBC` | 0.597 | 0.584 | -0.0135 | -7.33 |
| `np_wide_total0` -> `np_wide_both` | `cycle_length` | 45.5 | 44.2 | **-1.29** | -18.2 |
| | `b_shape` | 14.4 | 64.4 | +50.0 | 42.1 |
| | `log10_total0` | -0.913 | -0.881 | +0.0316 | 2.93 |
| | `R` | 14.9 | 14.4 | -0.447 | -5.03 |
| | `sd_iRBC` | 0.544 | 0.533 | -0.0115 | -7.47 |

Paired PSIS-LOO, `to` minus `from`, summed over the 1130 observations both
fits share; positive favours `to`; `se_diff` is the standard error of the
paired difference.

| contrast | elpd_diff | se_diff |
|---|---|---|
| `no_pool` -> `np_wide_bshape` | **+24.8** | 2.23 |
| `np_wide_total0` -> `np_wide_both` | **+24.4** | 2.06 |

**The simulation's dissociation reproduces.** Widening `b_shape`'s prior
moves `cycle_length` by -0.47 h in isolation, against -0.501 h in
simulation, and leaves `log10_total0` and `R` untouched (z -0.12 and 0.77) --
the same off-the-ridge behaviour the simulation found. Widening it is also a
genuine predictive gain, +24.8 elpd at 11 standard errors, which the
simulation could not have shown.

**The effect is larger once `log10_total0` is fixed**, -1.29 h against -0.47
h. The two priors are additive in elpd -- widening `log10_total0` alone gains
102.6, `b_shape` alone 24.8, both 127.0 -- but **super-additive on
`cycle_length`**: singly +0.20 and -0.47 h, jointly -1.1 h. So the joint
effect is not recoverable from the one-at-a-time contrasts, and the ~0.50 h
the simulation budget assigns to `b_shape` is a floor for what the pair does
together.

**This is a shift, not a bias.** There is no truth on real data. It bounds
from below how much of the reported 45.3 h is the nuisance priors' doing --
at least 1.1 h of it -- and says nothing about whether the remainder is
biological.

**`b_shape` is not identified in location, only bounded.** From
`_data/panel-bshape-spread.log`. Cells: `mean` and `sd` are the posterior
mean and posterior sd of `b_shape` averaged over its 14 `grp_init` groups;
`CV` is the mean over groups of each group's own sd/mean, comparable to the
prior CV, which for `lognormal(mu, sigma)` is `sqrt(exp(sigma^2) - 1)` and
does not depend on `mu`. Dimensionless.

| `b_shape` prior | prior CV | posterior mean | posterior sd | posterior CV |
|---|---|---|---|---|
| `lognormal(2, 0.5)` (default) | 0.533 | 14.9 | 6.5 | 0.433 |
| `lognormal(2, 1.5)` (widened) | 2.913 | 65.4 | 50.7 | 0.776 |

Under the default prior the posterior is barely narrower than the prior
(0.433 against 0.533) and sits at its upper end -- the data add almost
nothing, and **the 14.9 reported throughout this project is a prior
artefact**. Widening it lets the likelihood speak, and it does: the CV falls
from 2.913 to 0.776, so the data genuinely rule out the wide prior's tails.
But the location moves by a factor of 4.4, and a posterior sd of 50 on a mean
of 65 means that mean is not a usable point estimate. `b_shape` is in the
same position as `R`: **a number reported from it is a statement about the
prior.**

**Ruled out as evidence: the runtime signal.** Both `b_shape`-widened tasks
ran ~68% slower per iteration than `np_wide_total0`, which would be
consistent with widening `b_shape` making the geometry harder. Section 1 does
not support it. In isolation (`no_pool` -> `np_wide_bshape`) divergences are
flat (1.05% -> 1.12%), max treedepth hits fall 1 -> 0, and the adapted step
size *rises* 0.0209 -> 0.0219, all of which say the geometry got no harder.
The quantity that would settle it, mean leapfrog steps per iteration, is not
recorded by the panel. **It does not count toward anything.**

#### Thread 3: the hierarchy conclusion survives, its number does not

Cells: `no_pool` and `pooled_cl` are posterior mean `cycle_length` averaged
over 13 trials, in hours; `offset_h` is `pooled_cl` minus `no_pool` averaged
over trials and **paired by trial**; `mean_z` is that paired offset over its
Monte Carlo standard error, again a noise check and not an inferential z.
`elpd_diff` is paired PSIS-LOO, `pooled_cl` minus `no_pool`, summed over
1130 observations, **positive favouring `pooled_cl`**, with the standard
error of the paired difference.

| prior setting | `no_pool` | `pooled_cl` | offset_h | mean_z | elpd_diff | se_diff |
|---|---|---|---|---|---|---|
| as originally run | 45.3 | 45.0 | -0.304 | -3.79 | -1.38 | 1.03 |
| `log10_total0` corrected | 45.5 | 45.4 | **-0.110** | -2.16 | -1.67 | 0.86 |
| both corrected | 44.2 | 43.7 | **-0.509** | -7.19 | -1.68 | 1.21 |

**The predictive conclusion is robust.** `pooled_cl` fails to beat `no_pool`
at all three prior settings, by -1.4 to -1.7 elpd, never more than about 2
standard errors and always in the same direction. Correcting the prior that
costs 104.7 elpd does not rescue the hierarchy, which is the thing thread 3
asked.

**The offset's magnitude is not robust.** Its sign is -- pooling shortens
cycle length at every setting -- but the size runs -0.304, -0.110, -0.509 h,
a factor of 4.6, and **non-monotonically**: correcting `log10_total0` alone
nearly removes it, correcting both restores it larger than it started.
Quoting "-0.304 h" as the pooling offset is quoting a prior-dependent number
drawn under a prior that costs 104.7 elpd. On the best-fitting setting
available the offset is **-0.509 h**, and that is the number to use.

**Keep the offset next to a posterior width.** From
`_data/panel-bshape-spread.log`, the within-fit posterior sd of one trial's
`cycle_length`, averaged over 13 trials, is 1.36 h under `no_pool` and 0.63 h
under `pooled_cl` (1.28 and 0.56 h with both priors corrected). The -0.509 h
offset is ~0.4 of one trial's posterior sd. Its `mean_z` of -7.19 says only
that it is not MCMC noise; with one dataset and one fit per setting there is
no interval on it.

### The trend misfit is the `log10_total0` prior, not `b_shape`

`_scripts/wockner-ppc-trend.R`, output `_data/ppc-trend.log` and
`_data/wock-ppc-trend.rds`. SLURM 28957, COMPLETED. Post-hoc on four saved
real-data fits, no refitting.

The hypothesis under test was that the panel's `b_shape` ~ 65 is the model
absorbing structural lack of fit -- real series rise and fall more steeply
than the fitted trajectories, and a sharper stage window is what would let
the model chase a steeper decline. **It is wrong.**

Cells: one row per fit. `b_shape` is the posterior mean averaged over 14
`grp_init` groups. `traj` is the median-over-177-series within-series range
of `log10(y_hat + 1)` for the **noiseless trajectory**, `rep` the same for a
full posterior predictive replicate (trajectory plus observation noise), each
the median over 200 posterior draws with a 95% interval, in log10 units.
`ppp` is `P(T(y_rep) >= T(y_obs))` over those draws: ~0.5 reproduces the
statistic, near 0 means the model generates series flatter than the real
ones. **Observed `T(y_obs)` = 2.563.**

| fit | `b_shape` | traj (95%) | rep (95%) | `ppp` |
|---|---|---|---|---|
| `no_pool` | 15.0 | 1.66 (1.51-1.82) | 2.16 (2.02-2.30) | **0** |
| `np_wide_bshape` | 66.6 | 1.73 (1.53-1.90) | 2.19 (2.04-2.36) | **0** |
| `np_wide_total0` | 14.4 | 2.29 (2.06-2.44) | 2.48 (2.36-2.66) | 0.155 |
| `np_wide_both` | 65.3 | 2.31 (2.11-2.48) | 2.50 (2.34-2.64) | 0.17 |

**Widening `b_shape` does essentially nothing to the trend.** At an unchanged
`log10_total0` prior it moves the trajectory range 1.66 -> 1.73 and the
replicate range 2.16 -> 2.19, and `ppp` stays at 0. Widening `log10_total0`
moves the trajectory range 1.66 -> 2.29 and takes `ppp` from 0 to 0.155. The
two rows with the corrected `log10_total0` prior differ by a factor of 4.4 in
`b_shape` and are indistinguishable on this statistic.

So the lack-of-fit signal recorded under "Information content" was the
misspecified `log10_total0` prior flattening the trajectories, and correcting
it largely closes the gap. `ppp` of 0.155-0.17 is still on the low side --
the model runs slightly flatter than the real series -- but it is no longer a
clear misfit.

**What this does and does not settle.** It rules out the absorption
explanation for `b_shape` on this statistic: whatever the 24.8 elpd is
buying, it is not a steeper time course. It does not show that `b_shape` ~ 65
is a real measurement; that is the next section.

### `b_shape` is not identified: the design cannot separate 15 from 65

`_scripts/wockner-schedule-sim.R` with `SCHEDSIM_TRUTH_FIT=pl_wide_both`
(SLURM 28941, 3 tasks, all COMPLETED), read by
`_scripts/schedsim-truthfit-check.R`, output
`_data/schedsim-truthfit-check.log`. Simulates from `pl_wide_both`, whose
truth has `b_shape` = 65.0 and `cycle_length` = 43.7361 h, and fits under the
same widened priors the truth was generated under.

Cells: one row per replicate, all of arm `wide_nuis`, so
`sd_log_b_shape = 1.5` and `sd_log10_total0 = 1` in **every** row and the
only thing that differs between the blocks is which fit the truth came from.
`b_shape` true and est are that parameter averaged over 14 `grp_init` groups
-- the value simulated from, and the posterior mean recovered; `rel` is
`(est - true) / true`. `cl` columns are the population `cycle_length` in
hours and `cl_bias` is est minus true. One fit per row, nothing averaged.

| replicate | truth fit | `b_shape` true | est | `rel` | `cl` true | est | `cl_bias` |
|---|---|---|---|---|---|---|---|
| rep1 | `pl_wide_both` | 65.0 | 32.2 | -0.505 | 43.74 | 45.8 | +2.05 |
| rep2 | `pl_wide_both` | 65.0 | 35.6 | -0.452 | 43.74 | 45.5 | +1.74 |
| rep3 | `pl_wide_both` | 65.0 | 37.4 | -0.424 | 43.74 | 45.4 | +1.69 |
| rep1 | `pooled_cl` | 14.9 | 21.9 | +0.475 | 45.01 | 47.4 | +2.44 |
| rep2 | `pooled_cl` | 14.9 | 23.0 | +0.546 | 45.01 | 45.1 | +0.06 |
| rep3 | `pooled_cl` | 14.9 | 22.9 | +0.540 | 45.01 | 46.8 | +1.80 |
| rep4 | `pooled_cl` | 14.9 | 27.9 | +0.877 | 45.01 | 47.0 | +2.02 |
| rep5 | `pooled_cl` | 14.9 | 19.5 | +0.313 | 45.01 | 46.8 | +1.82 |

**The estimate is compressed toward ~25 whatever the truth is.** A truth of
14.9 returns 19.5-27.9; a truth of 65.0 returns 32.2-37.4. The truth changes
by a factor of 4.36 and the estimate by a factor of 1.53 -- on the log scale
the design transmits **0.287** of a change in `b_shape` onto the estimate.
The two ranges do not overlap, so the design carries *some* information, but
it never gets near either truth: it overshoots a small `b_shape` by ~50% and
undershoots a large one by ~46%.

**This runs the opposite way from the artefact explanation.** The real data
under the same widened prior report 65.4, which is *above* what this design
returns even when the truth is genuinely 65. So the real-data 65.4 is not an
estimator wandering up from a modest true value -- the attenuation pushes the
other way. **Do not inverse-calibrate it.** Reading 65.4 back through the
0.287 slope extrapolates far outside the two points that define it and gives
a number this design cannot support. The defensible statement is
directional: `b_shape` is unidentified over at least 15-65, and nothing in
these data licenses a point estimate for it.

**The cycle-length bias survives the corrected priors.** From the
`pl_wide_both` truth, fitted with both nuisance priors widened, bias is
+1.69 to +2.05 h (mean +1.83). From the `pooled_cl` truth with the same
widened priors it is +1.63 h over 5 replicates. Against the `default` arm's
+1.97 h, widening buys ~0.5 h of ~2 h and leaves ~1.5 h. **A shift in
`cycle_length` when a prior is widened is not bias removal**, on real data or
in simulation.

### Replicates 4-5: the arms gained, the paired budget did not

`_scripts/wockner-schedule-sim.sh`, SLURM 28940, 13 tasks, all COMPLETED
(exit 0), read by `_scripts/wockner-schedule-sim-analyze.R`, output
`_data/schedsim-analyze.log`.

**Three of the new replicates failed the convergence gate** and are excluded:
`default-rep4` (max R-hat 1.22, 478 divergences, min ESS 13),
`default-rep5` (1.07, ESS 57), and `wide_total0-rep4` (1.06, ESS 63). Per
thread 9 both earlier failures of this kind were bad **fit seeds** rather
than hard datasets, so these are candidates for a refit on a new
`SCHEDSIM_FIT_SEED`, not evidence about the posterior.

Cells: `n_arm` is how many replicates of that arm converged; `n_pair` how
many have a converged `default` replicate on the **same simulated dataset**,
which is what the paired contrast can use. `mean_delta` is the paired change
in cycle-length bias in hours, that arm minus `default`, **negative means
widening reduced the bias**; `min`/`max` are over the paired replicates.

| arm | `n_arm` | `n_pair` | `mean_delta` | min | max |
|---|---|---|---|---|---|
| `wide_bshape` | 5 | 3 | -0.501 | -0.531 | -0.452 |
| `wide_nuis` | 5 | 3 | -0.540 | -1.08 | -0.142 |
| `wide_total0` | 4 | 3 | +0.129 | -0.156 | +0.429 |

**`n_pair` is still 3.** Both new `default` replicates failed, and `default`
is the baseline every paired contrast subtracts, so the batch added no paired
replicates at all and every number in the budget is unchanged. The unpaired
arms did gain: `no_hier` is now n=5 (+2.56, +0.928, +1.97, +2.17, +1.57) and
`wide`, `wide_bshape` and `wide_nuis` are n=5.

Nuisance recovery moved very little with the extra replicates, which is worth
having: `wide_bshape`'s `b_shape` goes 23.9 (n=3) to 24.3 (n=5),
`wide_nuis`'s `log10_total0` +25.6% to +20.0%. The recovery story is not an
artefact of three noise draws.

**Until `default-rep4` and `default-rep5` are refit on a new seed, option 3
has not delivered what it was run for.**

### What `b_shape` means biologically, and where the data sit

`_scripts/bshape-upper-range.R`, output `_data/bshape-upper-range.log`.
Post-hoc on saved fits plus a deterministic mapping; no refitting.

`b_shape` is the shape of a **symmetric Beta(`b_shape`, `b_shape`)** over
position in the cycle (`inst/stan/functions/plasmofit.stan`, `beta_starts`),
discretised into `n_c` = 96 stage cells and declared
`<lower=2, upper=max_shape>` with `max_shape` = 250. So it is a synchrony
parameter, and it converts into an age range.

Cells: `age_range_h` is the width of the central 99% of the starting-stage
distribution -- the 0.5% and 99.5% quantiles of Beta(`b_shape`, `b_shape`)
scaled by a 45.3 h cycle, in hours. Exact Beta quantiles, not a normal
approximation. Deterministic; no data enter.

| `b_shape` | age range (h) | where it comes from |
|---|---|---|
| 14.9 | **20.4** | posterior mean under the default `lognormal(2, 0.5)` prior |
| 48.3 | 11.7 | posterior **median**, widened prior |
| 65.4 | 10.1 | posterior **mean**, widened prior |
| 84 | 8.93 | the 9 h initial age range assumed in `mmcm.pdf`, Figure 1 |
| 100 | 8.19 | -- |
| 250 | 5.2 | the `max_shape` bound |

**The default prior implies a starting-stage spread of 20.4 h on a ~45 h
cycle.** That is close to no synchrony at all, which is not what an
inoculation is. The misspecification of the `b_shape` prior is therefore
visible on biological grounds and not only through elpd, and the direction
the data move when it is relaxed -- toward 10-12 h -- is *toward* the
literature's assumption, not away from it.

Note the anchor's status: the 9 h figure is a **modelling assumption** in
`mmcm.pdf`'s Figure 1 for controlled human infection trials, not a
measurement of any inoculum. It fixes an order of magnitude, nothing finer.

**The widened-prior posterior is strongly right-skewed, and the panel
reported its mean.** Cells: quantiles and tail probabilities of `b_shape`
pooled over 14 `grp_init` groups and all post-warmup draws of one real-data
fit. Dimensionless.

| fit | mean | median | q90 | q97.5 | P(>100) | P(>240) |
|---|---|---|---|---|---|---|
| `no_pool` | 14.9 | 13.6 | 23.9 | 32.2 | 0 | 0 |
| `np_wide_bshape` | 65.4 | **48.3** | 144 | 210 | 0.208 | 0.005 |
| `np_wide_both` | 64.4 | 47.5 | 143 | 208 | 0.203 | 0.004 |

Two consequences. **The bound is not binding** -- 0.4-0.5% of the mass lies
within 4% of `max_shape` = 250, so the 65.4 is not an artefact of where the
model was cut off. And **65.4 overstates the centre**: the median is 48.3, so
"the data say 65" is a mean of a long-tailed posterior. Quote the median, or
the age range, not the mean.

**The effect of `b_shape` collapses at high values.** The starting-stage sd
is `cycle_length / (2 * sqrt(2 * b_shape + 1))`, so a further +10 in
`b_shape` is worth 0.90 h at `b_shape` = 15, 0.136 h at 65, 0.074 h at 100,
and 0.020 h at 250. Anything above ~100 is nearly unobservable at this
design, which is the mechanism behind the attenuation measured in "the design
cannot separate 15 from 65".

### The `b_shape` ladder: fixing synchrony is a large predictive gain

`_scripts/wockner-bshape-ladder.R`, output `_data/bshape-ladder.log` and
`_data/wock-bshape-ladder.rds`. Fits are `wockner-fit.R` tasks 14-18, SLURM
28963, all five COMPLETED. `b_shape` pinned by a tight prior
(`sd_log_b_shape` = 0.05, ±10% at 95%) at five centres, all carrying the
corrected `log10_total0` prior, so the ladder reads against `np_wide_total0`
(same prior, `b_shape` free) and `np_wide_both` (same prior, `b_shape` prior
widened). `max_shape` is 400 for the five rungs so the 250 rung is not on its
own boundary; it is 250 for the two references, and non-binding in all seven.

Cells: `pinned` is where the tight prior was centred, blank where `b_shape`
was free. `b_shape` and `cycle_length` are posterior means averaged over 14
`grp_init` and 13 `grp_cl` groups; `age_range_h` is the central 99% of the
starting-stage distribution implied by the fitted `b_shape` at a 45.5 h
cycle, in hours; `d_cl` is `cycle_length` minus `np_wide_total0`'s, in hours.
`div_pct` is divergent transitions as a percent of 4000 post-warmup
transitions. `vs_free` is the paired PSIS-LOO difference against
`np_wide_total0` and `vs_bs100` against the `np_bs100` rung, summed over the
same 1130 observations, **positive means better**, with the standard error of
the paired difference.

| fit | pinned | `b_shape` | age range | `cycle_length` | `d_cl` | `div_pct` | max R-hat | `vs_free` (se) | `vs_bs100` (se) |
|---|---|---|---|---|---|---|---|---|---|
| `np_wide_total0` | free | 14.4 | 20.8 | 45.5 | 0 | 2.05 | 1.02 | 0 | −34.0 (2.91) |
| `np_bs50` | 50 | 50.2 | 11.5 | 44.0 | −1.53 | 2.33 | 1.03 | **+28.5** (2.46) | −5.44 (0.58) |
| `np_bs84` | 84 | 84.2 | 8.96 | 43.9 | −1.66 | 3.35 | 1.03 | **+32.6** (2.85) | −1.34 (0.32) |
| `np_bs100` | 100 | 100 | 8.22 | 43.8 | −1.74 | 3.58 | 1.02 | **+34.0** (2.91) | 0 |
| `np_bs150` | 150 | 150 | 6.73 | 43.8 | −1.77 | 3.48 | **1.05** | **+34.8** (3.12) | +0.84 (0.51) |
| `np_bs250` | 250 | 250 | 5.22 | 43.6 | −1.92 | 4.58 | 1.04 | **+36.2** (3.20) | +2.26 (0.50) |
| `np_wide_both` | free (wide) | 64.4 | 10.2 | 44.2 | −1.29 | 3.42 | 1.02 | +24.4 (2.06) | −9.51 (1.06) |

**Fixing `b_shape` is worth +28 to +36 elpd over leaving it free, at every
rung tested**, and every rung also beats `np_wide_both`, which merely widens
its prior. That is a large gain, 10-12 standard errors, and it is the main
result: the argument for fixing this parameter does not rest on the biology
alone.

**Where it is fixed matters far less, but the data are not indifferent.**
Across 84-250 the spread is 3.6 elpd, against 28-36 for fixing at all.
Within that, higher is consistently better and detectably so: `np_bs250`
beats `np_bs100` by 2.26 (se 0.50) and `np_bs100` beats `np_bs84` by 1.34
(se 0.32). `np_bs50` is clearly the worst rung, −5.44 (se 0.58).

**The ladder is still climbing at its top rung.** elpd rises monotonically to
250 with no plateau, so the data have not been shown to prefer any value --
only "higher than 50". 250 is the top of what was run, not an optimum, and
`max_shape` would have to be raised again to find one.

**`cycle_length` does not plateau either, and this is the cost.** It falls
monotonically 44.0 -> 43.6 h across the ladder, and sits 1.53-1.92 h below
the free-`b_shape` fit. So a reported cycle length is conditional on where
`b_shape` is pinned, to about 0.4 h across plausible rungs and about 1.7 h
against leaving it free. **This is the sensitivity, and it is the thing to
report** -- not the value at any one rung.

Note what does *not* move: `R` (14.2-14.3), `log10_total0` (−0.857 to
−0.867), and `sd_iRBC` (0.528-0.532) are flat across the whole ladder. Only
`cycle_length` tracks the pin.

**Pinning samples worse, not better.** Divergences rise monotonically with
the pin, 2.05% free to 4.58% at 250, and the adapted step size falls from
0.0196 to 0.0115-0.0162; `np_bs150` reaches max R-hat 1.05, at the gate. A
narrow starting distribution makes the trajectory sharper and the geometry
stiffer. **The best-fitting rung is also the worst-sampling one.**

**Two predictions recorded before the run were wrong**, and the record is
kept because it bounds how far the heuristic reasoning can be trusted. The
first was stated against the wrong reference: `np_wide_total0` leaves
`b_shape` free at 14.4, so moving to a pinned 100 is a change of 20.8 -> 8.2
h in the age range and could never have been a 0.1-0.3 h move. Against the
right reference, `np_wide_both` at `b_shape` 64.4, pinning at 100 moves
`cycle_length` −0.45 h, still above the predicted 0.1-0.3 h. The second was
that pinning a bounded scalar would sample no worse than widening its prior;
it samples worse at every rung. **The argument that `b_shape`'s effect
collapses at high values is true on the `b_shape` scale and misleading on the
age-range scale**, which is what `cycle_length` tracks: per hour of age-range
narrowing the effect on `cycle_length` does not fall off at all, and between
the 150 and 250 rungs it is larger than between 50 and 84.

### Refits: the budget reaches n=4, and `default-rep4` is a near-miss

SLURM 28964, 3 tasks, all COMPLETED, read by
`_scripts/wockner-schedule-sim-analyze.R`, output `_data/schedsim-analyze.log`.
`SCHEDSIM_FIT_SEED` = 1618033989 and nothing else changed.

- `default-rep5` converged (max R-hat 1.02, 46 divergences, min ESS 144).
- `wide_total0-rep4` converged (1.01, 70, 203).
- **`default-rep4` did not** -- max R-hat **1.06** against a 1.05 gate. But
  it is a near-miss, not a hard dataset: divergences fell 478 -> 39 and min
  ESS rose 13 -> 117 against the original seed. The seed did most of the
  work and the gate is close; a third seed or a longer warmup would likely
  clear it. This is weaker than thread 9's two cases, where a new seed
  settled it outright, and stronger than "the dataset is hard".

**The paired budget is now n=4, and the headline number moved.** Cells: as in
"Thread 2: it is the `b_shape` prior" -- paired change in cycle-length bias
in hours, arm minus `default` on the same simulated dataset, negative means
widening reduced the bias; `n_pair` is replicates where both converged.

| arm | `n_pair` | mean change | range | was (n=3) |
|---|---|---|---|---|
| `wide_bshape` | 4 | **−0.433 h** | −0.531 to −0.228 | −0.501 h |
| `wide_nuis` | 4 | −0.423 h | −1.08 to −0.071 | −0.540 h |
| `wide_total0` | 4 | +0.099 h | −0.156 to +0.429 | +0.129 h |

**The `b_shape` prior's share of the simulated cycle-length bias is ~0.43 h,
not ~0.50 h, and the spread is four times wider than three replicates
suggested** -- −0.228 to −0.531 against −0.452 to −0.531. The old figure's
apparent precision (0.08 h across three replicates) was luck. This is what
option 3 was run for and it is the one number in the budget that the extra
replicates actually changed.

Nuisance recovery barely moved at n=4-5: `default` `b_shape` 8.89 -> 8.77,
`log10_total0` +102% -> +101%, `R` −23.8% -> −23.6%.

### The ladder plateaus at ~400, and bound geometry is not the bias

`_scripts/wockner-bshape-ladder.R` (output `_data/bshape-ladder.log`,
`_data/wock-bshape-ladder.rds`) and
`_scripts/wockner-schedule-sim-analyze.R` (output
`_data/schedsim-analyze.log`). SLURM 29493 (3 real-data fits) and 29494 (6
simulation fits), all COMPLETED.

**Correction to the previous ladder section.** `np_bs150`'s max R-hat is
**1.0513**, which fails the R-hat < 1.05 gate; it was described there as "at
the gate" and should have been dropped. Nothing rests on it -- elpd is
monotone through it either way -- but it is not a valid rung.

#### Where the ladder stops climbing

Cells: `age_range_h` is the central 99% of the starting-stage distribution at
a 45.5 h cycle, in hours. `d_cl` is `cycle_length` minus `np_wide_total0`'s,
in hours. `div_pct` is divergent transitions as a percent of 4000 post-warmup
transitions. `vs_bs100` is the paired PSIS-LOO difference against the
`np_bs100` rung over the same 1130 observations, **positive is better**, with
the standard error of the paired difference.

| rung | age range | `d_cl` | `div_pct` | max R-hat | `vs_bs100` (se) |
|---|---|---|---|---|---|
| 100 | 8.22 | −1.74 | 3.58 | 1.021 | 0 |
| 150 | 6.73 | −1.77 | 3.48 | **1.051 (fails)** | +0.84 (0.51) |
| 250 | 5.22 | −1.92 | 4.58 | 1.043 | +2.26 (0.50) |
| 250, `max_shape` 1000 | 5.22 | −1.83 | 4.68 | **1.055 (fails)** | +2.26 (0.42) |
| 400 | 4.14 | −1.89 | 4.32 | 1.029 | **+3.22** (0.54) |
| 600 | 3.38 | −1.95 | 5.92 | 1.024 | +3.11 (0.51) |

Direct paired comparisons at the top of the ladder, same cells:

| contrast | elpd_diff (se) | z |
|---|---|---|
| 400 vs 250 | **+0.96** (0.29) | +3.3 |
| 600 vs 400 | −0.11 (0.35) | −0.3 |
| 250 `max_shape` 1000 vs 250 | **+0.00** (0.38) | 0.0 |

**elpd plateaus at 400.** It is still detectably climbing from 250 to 400
(z 3.3) and flat from 400 to 600 (z −0.3). So the data prefer a
starting-stage age range of about **4 h**, and asking for narrower buys
nothing. That is the answer the extension was run for.

**`max_shape` on its own is worth nothing predictively** -- +0.00 elpd
(se 0.38) between two fits pinned identically at 250 -- so the extended rungs
are comparable with 14-18 despite using 1000 against 400. Note the control
fit itself fails the R-hat gate at 1.0550, so by this project's own rule it
is void. The conclusion does not depend on it: `np_bs400` beats `np_bs250`
by +0.96 (se 0.29) and `np_bs250_ms1000` by +0.96 (se 0.31), identically, so
which of the two is used as reference does not matter.

**`cycle_length` is flat across the top of the ladder** -- 43.6 to 43.7 h
from 250 to 600 -- against 44.0 h at 50 and 45.5 h free. So the sensitivity
reported earlier does not widen: anywhere from 250 upward gives the same
answer to within 0.1 h.

**Pushing past the plateau costs sampling.** Divergences are worst at 600
(5.92%, against 2.05% with `b_shape` free). There is no reason to pin above
~400 and a reason not to.

**Against the biology**, 4 h is *more* synchronous than the 9 h initial age
range assumed for controlled human infection trials in `mmcm.pdf` Fig. 1
(`b_shape` ~ 84). The data want tighter synchrony than that assumption, not
looser, and the 84 rung is detectably worse than 100, 250, and 400.

#### Bound geometry: not the explanation

Two arms, both **moving** the `[35, 50]` window rather than only widening it.
`cl_move` is `[37.5, 52.5]` -- the same 15 h width centred on the 45.012 h
truth, isolating asymmetry -- and `cl_wide_move` is `[30, 60]`, moved and
widened, asking whether distance from any bound matters.

Cells: paired change in cycle-length bias in hours, arm minus `default` on
the same simulated dataset, **negative means the change reduced the bias**;
`n_pair` is replicates where both converged.

| arm | `n_pair` | mean change | range |
|---|---|---|---|
| `cl_move` | 2 | **+0.059 h** | −0.04 to +0.157 |
| `cl_wide_move` | 1 | **+0.03 h** | -- |
| `wide_bshape` (for scale) | 4 | −0.433 h | −0.531 to −0.228 |

**Bound geometry does not carry the bias.** To account for the ~1.5 h that
survives correcting the nuisance priors, moving the bounds would have to move
it by about −1.5 h. It moves it by +0.06 h, and the sign is *wrong* -- a
centred window is marginally worse, not better. Even the most extreme single
replicate (+0.157 h) is an order of magnitude too small and the wrong way.
Neither asymmetry (`cl_move`) nor distance from the bounds (`cl_wide_move`)
is the mechanism. **Thread 2 is out of cheap suspects.**

**The evidence is thinner than planned: 3 of 6 replicates failed the gate.**
`cl_move-rep2` failed badly (max R-hat 1.32, 513 divergences, min ESS 10),
and `cl_wide_move-rep2` and `-rep3` are near-misses (1.07 and 1.06). So the
contrasts are n=2 and n=1. That is weak for a precise estimate and adequate
for the conclusion drawn, which is only that the effect is nowhere near the
size needed -- the paired contrast's own spread within an arm is ~0.2-0.3 h
across every arm measured, so a −1.5 h effect could not hide in it.

**Moving the bounds degrades sampling**, which is itself consistent with the
package's note that tight bounds are worth real compute and with `max_cl` =
55 having reintroduced a boundary mode. Any future bound experiment should
budget for refits on new seeds.

### The 14 `grp_init` groups do not differ in `b_shape`

`_scripts/bshape-between-group.R`, output `_data/bshape-between-group.log`.
Post-hoc on `_data/wock-prior-panel.rds`, no refitting.

The ladder pinned all 14 groups at a common centre, so it tested **fixed vs
estimated** and said nothing about **one shared value vs 14**. Collapsing
`vector[n_grp_init] b_shape` to a scalar is a separate change and needs its
own evidence.

Cells: over the 14 `grp_init` groups of one fit, `sd_between` is the sd of
the per-group posterior **means** and `sd_within` the mean of the per-group
posterior **sds**; `ratio` is their quotient, so well below 1 means the
groups sit closer together than one group's own uncertainty. `log` rows are
the same on `log(b_shape)`, the scale its prior is written on, with the
within-group sd on that scale taken as `sd/mean` -- a delta-method
approximation, adequate for an order of magnitude and not for an interval.
Dimensionless.

| fit | scale | `sd_between` | `sd_within` | `ratio` | range of means |
|---|---|---|---|---|---|
| `no_pool` | natural | 2.68 | 6.46 | **0.42** | 11.0-19.2 |
| `no_pool` | log | 0.182 | 0.438 | **0.42** | -- |
| `np_wide_bshape` | natural | 14.3 | 50.7 | **0.28** | 44.9-87.8 |
| `np_wide_bshape` | log | 0.223 | 0.799 | **0.28** | -- |
| `np_wide_both` | natural | 15.4 | 49.8 | **0.31** | 36.7-89.7 |
| `np_wide_both` | log | 0.249 | 0.800 | **0.31** | -- |

**The data carry no evidence that the groups differ.** The ratio is 0.28-0.42
in every fit on both scales: the 14 estimates are three to four times closer
together than one group's own posterior sd. The per-group means do span a
factor of ~2 under the widened prior (44.9 to 87.8), but each carries a
posterior sd near 50, so that spread sits well inside noise.

The comparison is conservative in the direction that matters. `b_shape` has
an independent prior per group and no hierarchical pooling, so nothing shrinks
the per-group estimates toward each other; if anything they should be *more*
dispersed than the truth, and they are less dispersed than the within-group
noise.

**So a single shared `b_shape` loses nothing measurable**, which is what
would license moving it to the data block as one user-set value.

### Regression test for `b_shape`-as-data: no change detected, not yet a pass

`_scripts/wockner-bshape-regression.R`, output `_data/bshape-regression.log`.
Fits are SLURM 29526 (tasks 9 and 19 refitted under the rebuilt package, as
`<config>-rebuild`) and 29528 (task 22, `np_bs400_data`), all COMPLETED.
Package branch `fixed-b-shape`, commits `0bf12b0` and `e637d8d`.

The change renames the free parameter to `b_shape_free`, makes it zero-sized
when `b_shape` is data, and rebuilds `b_shape` as a transformed parameter.
With `b_shape = NULL` that is mathematically a rename, so the old path must
be unchanged.

**Structural check, exact.** In all three comparisons the only name present
in the new fit and absent from the old is `b_shape_free`, and nothing is
present in the old and absent from the new. That is the expected signature of
the rename and nothing else moved.

Cells: over the scalar entries both fits share, excluding `lp__`, `log_lik`,
and any entry with zero or missing `se_mean` (a constant has no Monte Carlo
error and no meaningful z). `z` is the difference in posterior means over
`sqrt(se_mean_new^2 + se_mean_old^2)`, so the shift in units of the two runs'
combined Monte Carlo standard error. `n` is entries compared, `frac > 2` the
share beyond 2. Dimensionless.

| | comparison | `n` | max abs `z` | worst entry | `frac > 2` | `frac > 3` |
|---|---|---|---|---|---|---|
| A | `np_wide_total0-rebuild` vs `np_wide_total0` | 206 | **3.52** | `b_shape[2]` | 0.175 | 0.005 |
| B | `np_bs400-rebuild` vs `np_bs400` | 206 | 2.56 | `z_sd_iRBC[21]` | 0.063 | 0 |
| C | `np_bs400_data` vs `np_bs400` | 192 | 2.02 | `z_sd_iRBC[26]` | 0.005 | 0 |

C compares 14 fewer entries because `b_shape` is constant there and drops out
on the zero-`se_mean` rule.

All five fits clear the R-hat gate: 1.0196 and 1.0201 (A), 1.0291 and 1.0242
(B), 1.0468 for `np_bs400_data`, whose worst entry is `lp__`.

**B and C are unremarkable.** No entry moves beyond 3 combined MCSE, and C's
distribution is tighter than either regression pair -- so passing `b_shape`
as data lands where pinning it with a tight prior does, which is what the
`sd_log_b_shape` = 0.05 prior being nearly a point mass predicts.

**A is the one to look at, and this test cannot resolve it.** Its worst entry
is `b_shape[2]` at 3.52, and 17.5% of entries exceed 2 against about 5%
expected if `z` were standard normal. Two explanations are confounded here
and neither is favoured by the data in hand:

- `b_shape` under a free, wide prior is the most heavy-tailed quantity in
  this model -- posterior median 48 against a mean of 65, sd 50 (see
  "What `b_shape` means biologically"). A posterior *mean* is a poor,
  high-variance summary of it, and `se_mean` understates run-to-run spread
  worst exactly there. On that reading A's inflation is an artefact of the
  statistic.
- `b_shape` is also the parameter the code change touches, so it is where a
  real regression would show first.

**The comparison is anti-conservative by construction**, which is why the
inflation cannot be waved away: two runs differ in step-size and mass-matrix
adaptation as well as sampling noise, and MCSE captures none of that. Against
a correctly-scaled null, |z| of 3.5 on the least stable statistic in the
model may be ordinary.

**So: no change detected, and that is not the same as a pass.** By the
standard `wockner-anchor-regression.R` sets, a regression test without a null
run is inconclusive, and none exists for these configs. The null is two fits
of identical code and data differing only in the sampler seed;
`wockner-fit.R` now takes `WOCKFIT_SEED` so one can be produced:

```
sbatch --array=9 --export=ALL,WOCKFIT_SEED=1618033989,WOCKFIT_SUFFIX=-null \
    _scripts/wockner-fit.sh
```

Read A's 3.52 against that run's max |z| before concluding anything. If the
null reaches a similar figure, A is Monte Carlo variation; if it sits near 2,
A is a real shift in `b_shape` and the change is not inert.

### The null run: the change is clear, and something else is not

`_scripts/wockner-bshape-regression.R` (output `_data/bshape-regression.log`)
and `_scripts/bshape-regression-blocks.R` (output
`_data/bshape-regression-blocks.log`). The null is SLURM 29531,
`np_wide_total0-null`: identical code and data to `np_wide_total0-rebuild`,
sampler seed alone differs (`WOCKFIT_SEED` = 1618033989).

**The null is well calibrated**, which is what makes the rest readable. Its
mean |z| is **0.85** against the 0.798 expected for |N(0, 1)|, so combined
Monte Carlo standard error is an accurate yardstick for run-to-run variation
in this model. Max |z| 2.41, 4.1% of entries beyond 2.

Cells: mean over the scalar entries of |difference in posterior means| over
the two runs' combined Monte Carlo standard error. `ratio` is each
comparison's mean |z| over the null's, so 1 means a comparison adds nothing
beyond what the sampler seed alone produces. Dimensionless.

| | comparison | `n` | mean \|z\| | ratio to null | max \|z\| |
|---|---|---|---|---|---|
| N | **null**, seed alone | 220 | 0.85 | 1 | 2.41 |
| A | `np_wide_total0-rebuild` vs `np_wide_total0` | 206 | 1.23 | **1.45** | 3.52 |
| B | `np_bs400-rebuild` vs `np_bs400` | 206 | 0.92 | 1.08 | 2.56 |
| C | `np_bs400_data` vs `np_bs400` | 192 | 0.81 | 0.95 | 2.02 |

**Read mean |z|, not max |z|.** The max is one order statistic over ~200
entries and is far noisier. A's max of 3.52 looked alarming on its own; the
block split below shows the entry it lands on is not where the change is.

**By block**, test over null, for A (`b_shape` free) and B (`b_shape` pinned):

| block | `n` | null mean \|z\| | ratio A | ratio B |
|---|---|---|---|---|
| `mu_logit_R` | 1 | 0.72 | **3.49** | **2.48** |
| `R` / `eta_R` / `logit_R` | 13 each | 0.72 | **2.81** | 1.61–1.63 |
| `mu_logit_cl` | 1 | 0.90 | 2.57 | 0.35 |
| `cycle_length` / `eta_cl` / `logit_cl` | 13 each | 0.67–0.72 | 1.80–1.87 | 1.15–1.21 |
| `log10_total0` | 14 | 0.82 | 1.79 | 1.00 |
| `b_offset` / `b_off_vec` | 14 / 28 | 0.85–1.06 | 1.05–1.08 | 0.68–0.86 |
| `sd_iRBC` / `z_sd_iRBC` | 27 each | 0.89–0.90 | 0.91–0.92 | 1.08–1.09 |
| **`b_shape`** | 14 | 1.00 | **0.90** | **1.12** |
| `sigma_logit_R` / `sigma_logit_cl` | 1 each | 1.31–1.39 | 0.25–0.45 | 0.19–0.47 |

**`b_shape` is the quietest block in the table.** Ratio 0.90 and 1.12 — at
the null in both test pairs. The parameter the code change touches is the one
that does not move. B and C pass outright, and C, the new data path, is the
closest of all three to the null.

**So the `b_shape` change is clear**, as firmly as this design allows: if it
had perturbed anything, `b_shape` is where that would appear first, and
`b_shape` is flat.

**But A's excess is real and is a separate finding.** It sits in the `R`
hyperparameter and the `(log10_total0, R)` ridge — `mu_logit_R` at 3.5x the
null, `R`/`eta_R`/`logit_R` at 2.8x — and it is present in **B as well**,
where `b_shape` is pinned, so `b_shape`'s freedom does not cause it. What A
and B share and the null does not is the **build**: both compare a fit from
the 2026-09 package against one from the 2026-10 package, where the null
compares two fits from the same build.

**What that means for reported numbers.** Build-to-build variation in the
weakly identified directions is **larger than Monte Carlo error**, by roughly
2.5–3.5x in the `R` block. Any `R` or `mu_logit_R` figure therefore carries
irreproducibility across package rebuilds well beyond its stated MCSE. This
is consistent with everything else known about those parameters — `R` is not
identified by these data and sits on a ridge with `log10_total0` — but it has
not been measured before and it is not captured by any interval this project
reports.

**Not separated**: the two builds differ by the `b_shape` change *and* by a
recompile, and the change alters the `parameters` block, so a given seed no
longer yields the same initial values across builds. Isolating pure rebuild
drift needs the pre-change code rebuilt and refitted, which is a ~2.5 h fit
plus a reinstall that would clobber the current one. The block split is what
makes that unnecessary for clearing the change; it is still what would be
needed to characterise the drift itself.

### Thread 1's anchor regression: PASS, on a null that was already on disk

`_scripts/wockner-anchor-regression.R`, output `_data/anchor-regression.log`.
No new fitting: it reads three saved fits.

The thread has sat at "one fit short of a verdict" since 2026-09-24 because
SLURM 28892 was recorded as FAILED. It was — **at the summary stage, after
writing the fit.** `wock-schedsim-fit-default-rep2-seed271828183.rds` has
been on disk the whole time, and the script's own glob finds it.

Cells: `test` is the pre-change fit against the post-change rebuild, same
seed; `null` is two runs of identical post-change code differing only in
sampler seed. `median |log sd ratio|` is over the 208 shared scalar entries,
measuring posterior-width agreement; `|z|` is the difference in posterior
means over its Monte Carlo standard error. Dimensionless.

| | median \|log sd ratio\| | 95% | \|z\| median | \|z\| max | \|z\| > 3 |
|---|---|---|---|---|---|
| test (across the change) | **0.0262** | 0.1248 | **0.73** | 2.67 | 0 of 208 |
| null (seed alone) | 0.0368 | 0.1241 | 1.12 | 2.93 | 0 of 208 |

**The test is tighter than the null on both statistics.** Posteriors agree
better across the anchor change than two runs of identical code differ from
each other, and width inflation at the 95% is 1.01x. Nothing in 208 entries
moves beyond 3 MCSE in either. With the anchor off, the change targets the
same posterior as before it.

`log10_total0`, the parameter the anchor exists to re-prior, is the one to
check specifically: max |z| 1.79, sd ratio 0.964-1.049.

**Thread 1's first half is closed.** What remains of that thread is the
anchored fit itself, which was taken on 2026-09-24 (`np_anchor`) and is
written up under "The `log10_total0` prior was misspecified".

### The posterior median does not help the cycle-length bias

`_scripts/summary-stat-check.R`, output `_data/summary-stat-check.log`.
Post-hoc on four saved fits, no refitting.

Cells: per-trial posterior `cycle_length` averaged over 13 trials, by summary
statistic, in hours; `bias` is that minus the simulated truth of 45.012 h,
**positive means overestimation**; `shift` is median minus mean; `skew` is
the median over trials of each trial's posterior skew, 0 being symmetric.

| fit | bias by mean | bias by median | shift | skew |
|---|---|---|---|---|
| `default-rep1` | +2.58 | **+2.66** | +0.080 | −0.52 |
| `default-rep2` | +1.14 | **+1.17** | +0.031 | −0.18 |
| `default-rep3` | +2.19 | **+2.28** | +0.088 | −0.58 |

**It makes the bias slightly worse, not better**, by 0.03-0.09 h, because the
per-trial `cycle_length` posteriors are **left**-skewed, so the median sits
*above* the mean. That matches the earlier mode check from the other side:
+1.82 h by the mean against +1.87 h by the mode. Mean, median, and mode span
0.05 h on a bias of 1.8 h — a 3% effect on a problem that is 100%.

**The deeper reason is not skew.** Mean, median, and marginal mode are all
**marginal** summaries: each integrates over the other ~200 parameters alike.
If the bias comes from integrating over the `(log10_total0, R)` ridge and two
unidentified nuisances, all three carry it equally and choosing between them
cannot help. Only a **joint** summary -- the MAP -- escapes marginalisation,
which is why `rstan::optimizing` on the same model and priors is the
discriminating test and a change of summary statistic is not.

**Where the median does change a reported number.** Cells: over each
parameter's groups, the mean of the per-group posterior means and medians;
`rel_shift` is (median − mean) / mean; `skew` the median over groups of the
per-group posterior skew. Dimensionless.

| parameter | skew | `rel_shift` |
|---|---|---|
| `b_shape` | **+1.45 to +1.77** | **−8.5% to −10.7%** |
| `sd_iRBC` | +0.54 to +0.60 | −1.1% |
| `R` | +0.12 to +0.55 | −0.4% to −0.7% |
| `log10_total0` | −0.25 to +0.15 | −0.2% to −0.6% |
| `cycle_length` | +0.06 (real), −0.18 to −0.58 (sim) | ~0 |

**`b_shape` is the one parameter where the summary choice matters**, and it
matters by about 10% under the default prior as well as the 65.4-vs-48.3 gap
already recorded under the widened one. Quote its median. Everything else
moves by around 1% or less.

**An observation not previously noted**: the real `cycle_length` posterior is
symmetric (skew +0.06) while the simulated ones are distinctly left-skewed
(−0.18 to −0.58). The simulated estimates sit at 46.2-47.6 h, within 2.4-3.8 h
of `max_cl` = 50, where the real fit at 45.5 h is further from it — so this
looks like proximity to the upper bound shaping the posterior. It is **not**
the bias mechanism: moving the bounds to `[30, 60]`, which puts the estimate
13 h clear of them, changed the paired bias by +0.03 h.

### The MAP check: the joint surface is too rough to have a mode worth reporting

`_scripts/schedsim-map-check.R`, outputs `_data/map-check-rep{1,2,3}.log` and
`_data/wock-map-check-*.rds`. `rstan::optimizing` on the same model, priors,
and simulated data the fits used, from many random starts.

The question was whether the cycle-length bias is a **marginalisation**
effect. Mean, median, and marginal mode cannot distinguish it, because all
three integrate over the other ~200 parameters alike. A joint maximum does
not integrate, so it sits at the other end of a three-point ladder from the
pooled MLE and the posterior mean.

**The answer is that there is no usable joint maximum here.** Cells: `best
lp` is the largest joint log posterior found across random starts; `bias` is
that optimum's `cycle_length` averaged over 13 trials, minus the simulated
truth of 45.012 h; `lp range` and `cl range` are across converged starts;
`found twice` counts starts reaching the best mode within 0.01 lp.

| replicate | starts | best lp | bias | lp range | cl range | found twice |
|---|---|---|---|---|---|---|
| `default-rep1` | 198 | −818.65 | +0.62 | 2097 | 8.2 h | 1 of 198 |
| `default-rep2` | 198 | −854.37 | +2.47 | 2014 | 7.3 h | 1 of 198 |
| `default-rep3` | 199 | −878.23 | **−1.67** | 2009 | 12.6 h | 1 of 199 |
| `default-rep2`, rerun | 120 | **−823.99** | +0.31 | — | — | 1 of 120 |

**The best mode was never found twice, and more searching keeps finding
better ones** -- the 120-start rerun of rep2 beat the 198-start run by 30 lp.
Modes span ~2000 nats and 7-13 h of `cycle_length`. There is no evidence any
of these is the global optimum, so **"report the MAP instead" is not a
remedy**, which was the pre-registered outcome for starts disagreeing.

**What the modes look like.** From the rep2 rerun, top 15 by lp. Two families:
some put all 13 trials at one `cycle_length` (min = max, the hierarchy
collapsed, `sigma_logit_cl` -> 0) and some spread them over 10+ h
(37.6-49.9). `b_shape` ranges **4.3 to 28.2** across modes -- different modes
explain the same data with entirely different synchrony, which is what
non-identification looks like on the joint surface rather than in a marginal.
`norm_boff` is 1 at every optimum, so the `unit_vector` is properly
normalised and radial degeneracy is **not** the cause.

**Suggestive, not conclusive.** The better modes sit nearer the truth than
the posterior mean does -- rep2's best is +0.31 h against a posterior mean of
+1.22 h -- which is the direction the marginalisation hypothesis predicts.
But with no optimum found twice, this cannot carry weight.

**`rstan::optimizing` is not reproducible here at a fixed seed.** Three calls
with identical data, identical `seed`, and `set.seed()` fixed returned
lp −935.5, −955.1, −961.3. It happens at one thread as well as four, so it is
not `reduce_sum`'s summation order. The clean test -- a fixed numeric init --
**segfaults**, because `init = 0` puts the `unit_vector` at the origin, so
the cause is not isolated.

**This does not extend to sampling.** `tests/testthat/test-holdout.R` asserts
that two `archer_fit` runs with the same seed and data return *bit-identical*
draws, and it passes. Whatever this is, it is specific to optimisation, and
no claim about fit reproducibility follows from it.

**What it leaves.** The marginalisation question is not settled; what is
settled is that the joint mode cannot settle it. The remaining separable
component of the MLE-to-posterior gap is the one the notes already name and
have never isolated: **the MLE fixes `sd_iRBC` at truth where the fit
estimates it.** That is a single simulation arm, and it is now the cheapest
untried thing on this question.

### Design A: the hierarchy on `cycle_length` earns its keep

`_scripts/wockner-designA-score.R`, output `_data/designA-score.log`. Fits are
`wockner-fit.R` configs 23-26, SLURM 29538, all COMPLETED. The last third of
every series is masked -- 306 of 1130 observations, every series keeping 3-6
-- all four model variants are fitted on the remainder, and each is scored on
the window none of them saw.

**No importance sampling is involved and none of its diagnostics apply.**
These points were genuinely not fitted, which is the whole reason the design
exists: observation-level `loo` is the weak comparison by
`archer_log_lik()`'s own docs, and trial-level `loo` is broken here, Pareto
k > 0.7 for all 13 units in every model.

Cells: `held_out` is the log pointwise predictive density summed over the 306
observations none of these models were fitted on, computed as
`log(mean_s exp(log_lik[s, i]))` per observation; `in_sample` the same over
the 824 that were fitted. **Higher is better**, both in log units. `vs_ref`
is the **paired** held-out difference against `no_pool` over the same points,
with the standard error of that paired difference; positive favours the row.

| model | `held_out` | `in_sample` | `vs_ref` (se) | z | max R-hat |
|---|---|---|---|---|---|
| `no_pool` (hierarchy kept) | **−332.3** | −604.5 | 0 | — | 1.03 |
| `pooled_cl` (one cycle length) | −335.5 | −606.4 | **−3.27** (0.72) | **−4.53** | 1.02 |
| `pooled_R` | −330.9 | −609.4 | +1.25 (2.70) | 0.46 | **1.08 — VOID** |
| `pooled_both` | −330.4 | −609.9 | +1.80 (2.73) | 0.66 | 1.02 |

**Collapsing `cycle_length` to a single value costs held-out predictive
accuracy, by 3.27 log units at z = −4.5.** Read the direction carefully:
`no_pool` is the model that *keeps* the hierarchy. So the hierarchy earns its
keep, and **this reverses the lean of every weak comparison before it**,
which put the two indistinguishable (observation-level `loo`: −1.38, se 1.03,
z −1.34; and see "Cycle-length hierarchy").

Why this test can see what the others could not is the thing it was designed
for: each series keeps 3-6 points, so its initial conditions and error scale
stay informed, and `no_pool` can adapt `eta_cl` per trial where `pooled_cl`
cannot. A cycle-length error then accumulates as phase drift across the
held-out window instead of being absorbed by a neighbouring observation.

**`pooled_R` is void**: max R-hat 1.08, min n_eff 55.5. Nothing about that row
counts, per the project's own gate.

**`pooled_both` is not evidence against this.** Its +1.80 carries se 2.73 --
four times `pooled_cl`'s -- because it differs from `no_pool` in two
structures at once rather than one, so its predictions are less correlated
with the reference and the paired se is larger. The interval comfortably
contains `pooled_cl`'s −3.27. It neither supports nor contradicts; it is
imprecise.

**Pending**: the quarter-mask sensitivity (configs 27-30, SLURM 29575) is
running. Both fractions were fixed before any fit, so whichever way it reads
it is reported, not consulted and discarded. A verdict holding at one
fraction and not the other is a finding about the design's sensitivity.

### Budget and bound geometry at n=6

`_scripts/wockner-schedule-sim-analyze.R`, output `_data/schedsim-analyze.log`.
SLURM 29543 and 29544, all COMPLETED.

Cells: paired change in cycle-length bias in hours, arm minus `default` on
the same simulated dataset, **negative means the change reduced the bias**;
`n_pair` counts replicates where both converged.

| arm | `n_pair` | mean change | range | was (n=4) |
|---|---|---|---|---|
| `wide_bshape` | 6 | **−0.513 h** | −0.865 to −0.228 | −0.433 |
| `wide_nuis` | 6 | −0.460 h | −1.08 to −0.071 | −0.423 |
| `wide_total0` | 6 | +0.147 h | −0.156 to +0.430 | +0.099 |
| `cl_move` | 4 | **+0.033 h** | −0.111 to +0.157 | +0.059 |
| `cl_wide_move` | 5 | **+0.471 h** | +0.030 to +0.796 | +0.030 |

**The `b_shape` prior's share has gone 0.50 (n=3) → 0.43 (n=4) → 0.513
(n=6)**, with the range widening to 0.64 h. It is not settling: the
replicate spread remains comparable to the effect, which is the honest
headline of this whole decomposition.

**Bound geometry splits in two, and only now is it readable.** `cl_move`
keeps the 15 h width and centres it on the truth, isolating asymmetry: +0.033
h at n=4, nothing. `cl_wide_move` moves *and* widens, and at n=5 it is
**+0.471 h and positive in every replicate** -- widening the window makes the
bias worse. That is the confound named when the arms were submitted: holding
`cl_prior_center` at 48 h fixes the prior's location but not its width in
hours, and a wider window spans more hours at the same `sd_logit_cl`. So
`cl_wide_move` is measuring prior width, not bound distance. **Bound
asymmetry remains ruled out; neither arm is anywhere near the −1.5 h needed.**

**Convergence.** `default-rep4` converged on its **third** seed
(`SCHEDSIM_FIT_SEED=1123581321`: R-hat 1.01, 28 divergences, min ESS 240,
against 1.22/478/13 originally), so the decision rule's "stop after a third
failure" was not triggered. New failures appeared among the new replicates --
`default-rep5`, `default-rep6`, `wide-rep6`, `wide_nuis-rep6`,
`cl_move-rep2` on its new seed -- which is why `n_pair` is 6 and not 7.
Nuisance recovery barely moved at n=6-7: `default` `b_shape` 9.01 (was 8.77),
`R` −22.6%, `log10_total0` +99.5%.

### Design A's verdict is mask-dependent, so it does not settle the hierarchy

`_scripts/wockner-designA-score.R` with `PREFIX=daQ_` (output
`_data/designQ-score.log`) and `_scripts/designA-horizon.R` (output
`_data/designA-horizon.log`). Fits are configs 27-30, SLURM 29575, all
COMPLETED and all clearing R-hat < 1.05 -- including `pooled_R`, which was
void at the third mask.

**The pre-registered sensitivity disagrees with the headline.** Cells: as in
"Design A" -- held-out log pointwise predictive density summed over the
masked observations, and the paired difference against `no_pool` over those
same points with its standard error. Negative means the row predicts worse
than `no_pool`, which is the model that *keeps* the hierarchy.

| mask | held out | `pooled_cl` vs `no_pool` (se) | z |
|---|---|---|---|
| last third | 306 | **−3.27** (0.72) | **−4.53** |
| last quarter | 218 | **−0.04** (0.54) | **−0.08** |

Both fractions were fixed before any fit ran, so neither can be preferred for
reading better. **The disagreement is the result.**

**Where it comes from, and it is not the scoring window.** The masks nest:
both hold out the final `k` observations of each series, `k = floor(n/3)` and
`floor(n/4)`, so the quarter's 218 points are a subset of the third's 306 and
the 88 that differ lie deeper in each series' tail. That makes the third-mask
fits decomposable with no refitting.

Cells: paired difference against `no_pool` in log units, computed from the
**third-mask fits only**, split by subset of their held-out window;
`per obs` divides by the number of points so 218 and 88 are comparable.
Negative means worse than `no_pool`.

| model | shared 218: diff (se) | deeper 88: diff (se) | per obs, shared | per obs, deeper |
|---|---|---|---|---|
| `pooled_cl` | **−2.92** (0.66) | −0.35 (0.28) | −0.0134 | −0.0040 |
| `pooled_R` | −2.17 (2.51) | **+3.42** (0.95) | −0.0100 | +0.0389 |
| `pooled_both` | −1.49 (2.56) | **+3.29** (0.88) | −0.0069 | +0.0374 |

**89% of `pooled_cl`'s deficit sits on the 218 points the quarter mask also
holds out**, and per observation those points are *worse* (−0.0134) than the
88 deeper ones (−0.0040). So the obvious explanation -- that the hierarchy
needs a longer horizon for phase drift to accumulate -- is **wrong**. The
deficit is not concentrated where the extra horizon is.

**The difference is what the models were fitted on.** The same 218
observations score −2.92 under fits that never saw the 88 deepest points, and
−0.04 under fits that did. Withholding those 88 points from training is what
produces the hierarchy's advantage; restoring them removes it.

**So Design A does not establish that the hierarchy earns its keep.** It
gives a strong signal under one pre-registered mask and nothing under the
other, and the difference traces to the training set rather than to the
scoring window. **The previous section's reversal is withdrawn**: the
hierarchy question is not settled, and the honest statement remains the one
the weak comparisons gave -- no robust detectable benefit -- now supported by
a test that is not broken but is mask-sensitive.

**An observation that is not part of this and needs its own test**: `pooled_R`
and `pooled_both` predict the 88 deepest points *better* than `no_pool`, by
+3.42 (se 0.95) and +3.29 (se 0.88). `pooled_R` is void at this mask on the
earlier R-hat failure, but `pooled_both` is not. Pooling `R` helping deep
into a series is a different claim from anything examined here and rests on
one subset of one mask.

### The horizon ladder: no training-set trend, and the one signal is void

`_scripts/wockner-horizon-score.R`, output `_data/horizon-score.log`. Configs
31-36, SLURM 29591, all COMPLETED. Masks hold out the last k = 1, 2, 3
observations of each series, capped at n − 3, so 177, 350 and 479 of 1130.
They **nest**, so the k = 1 points are held out by every rung.

**Every row below is scored on the same 177 observations.** The horizon is
therefore identical across rows and only the training set varies, which is
the quantity Design A's decomposition identified and which neither of its
masks isolates.

Cells: log pointwise predictive density summed over those same 177 held-out
observations, computed per observation as `log(mean_s exp(log_lik[s,i]))`, in
log units, higher better. `withheld` is how many of the 1130 that rung's fits
were denied in training. `diff` is the paired `pooled_cl` minus `no_pool`
over those points with the standard error of the paired difference;
**negative means collapsing `cycle_length` predicts worse**. `max R-hat` is
each rung's worse of the two fits.

| rung | withheld | `no_pool` | `pooled_cl` | diff (se) | z | max R-hat |
|---|---|---|---|---|---|---|
| k = 1 | 177 | −186.1 | −186.4 | −0.29 (0.65) | −0.46 | 1.02 |
| k = 2 | 350 | −241.6 | −243.3 | **−1.73** (0.56) | **−3.08** | **1.15 — VOID** |
| k = 3 | 479 | −298.3 | −297.9 | +0.44 (0.64) | +0.70 | 1.03 |

**There is no training-set trend**: the slope is +0.0019 log units per
observation withheld, which is nothing, and the sign is not even consistent.
At k = 1 and k = 3, both of which converge, `pooled_cl` is indistinguishable
from `no_pool`.

**The only rung with a signal is the only rung that fails the gate.**
`daH2_no_pool` has max R-hat **1.15** and 312 divergences, so by the
project's own rule everything about that row is void. Its −1.73 cannot be
used, and a reseed of that one fit is what would complete the ladder.

**So Design A's third-mask result does not reproduce when the scoring window
is held fixed.** Together with its mask-dependence, the position is that
**no robust evidence has been produced that the hierarchy on `cycle_length`
earns its keep** — and equally none that it costs. That is where the weak
comparisons always were; what is new is that it now rests on tests that are
not broken.

### `fix_sd`: estimating the error scale is not the missing piece

`_scripts/wockner-schedule-sim.R` arm `fix_sd`, SLURM 29592, read by
`_scripts/wockner-schedule-sim-analyze.R`. The arm passes the simulation's own
`sd_iRBC` (27 values, 0.396-0.786) into `archer_stan_data()`, so it differs
from `default` in that alone.

This was the last **named** difference between the maximum-likelihood ladder
and the fitted posterior that had never been isolated: the MLE fixes
`sd_iRBC` at the truth where the fit estimates it.

Cells: paired change in cycle-length bias in hours, `fix_sd` minus `default`
on the same simulated dataset; **negative would mean fixing the error scale
reduced the bias**. `n_pair` is replicates where both converged.

| arm | `n_pair` | mean change | range |
|---|---|---|---|
| `fix_sd` | 2 | **+0.104 h** | +0.027 to +0.181 |
| `wide_bshape` (for scale) | 6 | −0.513 h | −0.865 to −0.228 |

**It does not reduce the bias; it slightly increases it**, and both available
replicates agree in sign. `fix_sd-rep1` failed the gate (max R-hat 1.06), so
this is n = 2 — thin, but the effect is an order of magnitude short of the
~1.5 h at issue and has the wrong sign, which n = 2 is adequate to establish.

**So the MLE-to-posterior gap is not the error scale.** With marginalisation
untestable by the MAP route — the joint surface has no usable mode — **there
is no named, untested component of that gap left.** Thread 2 is now
idea-limited rather than compute-limited, and that is the honest state of it.

### Phase-period compensation: refuted, and the fits mistime the oscillation

`_scripts/schedsim-phase-period.R`, outputs per replicate. Post-hoc on three
converged `default` simulation fits, no refitting.

The hypothesis, suggested by two numbers in the recovery table never read
together: `cycle_length` recovers +1.9 h and `b_offset` +0.115 cycles, and a
longer period loses phase over the window while a larger initial offset gains
it back. If the data pinned the **phase at observation times** and only
weakly separated period from offset, `cycle_length`'s bias would be one
coordinate of a flat ridge rather than an error the data could correct.

Cells: averaged over the 177 series. `err_cl_h` is posterior mean
`cycle_length` minus the truth, in **hours**; `cl_in_cycles` converts it to
the phase it costs over the mean observation span. The remaining columns are
in **cycles**: `err_bo` for the initial offset, `err_first`/`err_last` for the
phase `frac(b_offset + t / cycle_length)` at each series' first and last
observation, `sd_last` the posterior **circular** sd of that phase. `cor` is
the within-draw posterior correlation between a series' `cycle_length` and
its `b_offset`. Phase summaries are circular means.

| replicate | `err_cl_h` | `cl_in_cycles` | `err_bo` | `err_first` | `err_last` | `sd_last` | `cor` |
|---|---|---|---|---|---|---|---|
| rep1 | +2.56 | −0.231 | +0.118 | −0.314 | **−0.408** | 0.174 | +0.16 |
| rep2 | +1.12 | −0.101 | +0.067 | −0.148 | **−0.191** | 0.196 | −0.02 |
| rep3 | +2.13 | −0.192 | +0.134 | −0.258 | **−0.342** | 0.192 | −0.02 |

**The hypothesis is refuted, and backwards.** The phase at the last
observation is recovered about **1.8x worse** than the period that supposedly
produces it (0.408 against 0.231 cycles, 0.191 against 0.101, 0.342 against
0.192 — a strikingly consistent ratio). And `cycle_length` and `b_offset` are
essentially **uncorrelated** in the posterior (|r| <= 0.16), so there is no
ridge between them for the bias to be a coordinate of. `b_offset` does not
cancel the period error; it offsets about 60% of it on the group averages and
leaves a large residual.

**The "growing phase lag" is NOT a separate phenomenon, and an earlier
version of this section wrongly presented it as one.** Since
`phi(t) = b_offset + t / cycle_length`, the phase error decomposes
*algebraically* as `err_bo + t * (1/cl_est - 1/cl_true)` -- checked directly,
`max |predicted - observed| = 0` to machine precision. A period biased long
therefore MUST produce a lag growing linearly in t. Observing one is the
cycle-length bias restated, not evidence of anything further, and there is no
separate thing here to explain or fix.

**What the decomposition does show**, per series and unaveraged, for rep1 at
the last observation. Cells: quartiles over the 177 series of each term, in
cycles. `drift` is the period term `t * (1/cl_est - 1/cl_true)`, `err_bo` the
initial-offset error, `total` their sum.

| term | min | q25 | median | q75 | max |
|---|---|---|---|---|---|
| `drift` | −0.263 | −0.234 | **−0.213** | −0.203 | −0.186 |
| `err_bo` | −0.212 | −0.155 | **−0.016** | +0.365 | +0.495 |
| `total` | −0.418 | −0.389 | −0.249 | +0.151 | +0.252 |

**The period term is tight and systematic; the offset term is wide and
centred near zero.** So the phase error is driven by the period, with
`b_offset` adding spread rather than bias. Note this also qualifies the
nuisance-recovery table's "`b_offset` recovers +45%": that is a MEAN over
groups, and the median per-series error is −0.016 cycles. As with `b_shape`,
the mean is being set by a tail.

**A methodological note worth keeping.** The first version of this script
took an arithmetic mean of wrapped phase differences. On a quantity whose
posterior spread is a quarter of a cycle that is pulled toward zero, and it
reported phase errors roughly a third too small -- small enough to look like
the hypothesis was supported. Circular quantities need circular means; the
numbers above are circular throughout.

### The cycle-length prior's location was never tested, only its width

Arithmetic, no fitting: `qlogis`/`plogis` over the prior
`logit((cl - 35) / 15) ~ normal(logit((center - 35) / 15), sd_logit_cl)`.

Cells: the implied prior on `cycle_length` in **hours**, by Monte Carlo over
2e6 draws. `center` is `cl_prior_center`. The simulated truth is 45.012 h.

| `center` | `sd_logit_cl` | prior mean | prior median | 90% interval |
|---|---|---|---|---|
| 48 | 1 | **47.44** | 48.00 | 43.3-49.6 |
| 48 | 2 | 46.41 | 48.00 | 37.9-49.9 |
| 48 | 3 | 45.57 | 48.00 | 35.7-50.0 |
| 45 | 1 | 44.60 | 45.01 | -- |
| 42 | 1 | 42.09 | 42.00 | -- |

**The prior's mean sits 2.4 h above the truth**, and the observed posterior
means (46.2-47.6 h) lie between the two. **Widening `sd_logit_cl` leaves the
median pinned at 48.00** and drags the mean down only slowly through the
bounds -- so the test that closed this question ("quadrupling the prior
variance moves the estimate 0.15 h") varied the prior's **width** and never
its **location**. The normal-normal weight calculation elsewhere in this file
(+0.271 h) is also computed on the logit scale, where the asymmetry that
produces the 2.4 h gap does not appear.

A crude check from the arms already run: `wide` (sd 2) moves the prior mean
1.03 h and the measured bias by 0.15 h, implying a prior weight near 0.15,
which against a 2.4 h displacement would be ~0.36 h of upward bias -- more
than the 0.15 h on record, less than the ~1.5 h at issue. **That is an
estimate from a linear argument on a non-linear prior and should not be
quoted**; the direct test is an arm with `cl_prior_center` at the truth,
which is diagnostic in simulation exactly as `fix_sd` was, and is the one
cheap thing thread 2 has left. `wockner-fit.R` configs 5 and 6
(`np_center45`, `np_center42`) were written for the real data and never
submitted.

### Literature: the bias is a known property of this estimation problem

Checked before searching outward, per the project's own habit: `mmcm.pdf`
(Greischar & Childs, *Trends in Parasitology* 39(8), 2023) sits at the repo
root, untracked, and is directly about estimation bias in exactly this
system. Supplemented with
an OpenAlex search; the relevant works are recorded in `claude/scripts.md`'s
reference list rather than re-summarised here.

**What `mmcm.pdf` establishes, for PMR rather than cycle length:**

- Estimates "systematically overestimate the multiplication rate in
  **synchronized** infections", and "the estimates for initially
  **asynchronous** infections are close to the true values and do not vary
  depending on the initial median parasite age".
- "the largest errors in PMR estimates when the initial median parasite age
  is **offset from the sampling time by roughly 12 h**", because "some of the
  samples occur when most parasites are sequestered".
- "Even moderate levels of synchrony generate exaggerated PMRs ... estimates
  are especially poor with higher levels of synchrony."

**Why this maps onto thread 2.** The two quantities that paper identifies as
controlling the bias are exactly the two this model parameterises and cannot
identify: synchrony is `b_shape` and initial median parasite age is
`b_offset`. The Wockner sampling grid is **12 h** for 87.8% of intervals,
which is the offset the paper reports as worst. And Design A pinned `b_shape`
at 400 — near-maximal synchrony, which that paper reports as the regime where
estimates are *especially* poor.

**What it does not establish.** It is about PMR (`R` here), not
`cycle_length`, and it uses a different estimator (regression and maximum
observed ratio, not a fitted mechanistic posterior). It makes the
phase-and-synchrony dependence a **hypothesis worth testing here**, not a
result that transfers.

**The testable prediction**: the cycle-length bias should vary systematically
with the true `b_offset` relative to the 12 h sampling grid, and should be
larger at high `b_shape`. Every simulation replicate so far shares one true
`b_offset`, so nothing run to date could have seen this. Varying it is one
new arm dimension.

**Also relevant, and it cuts the other way on `cl_prior_center`**: the IDC is
reported to complete in multiples of 24 h under circadian coordination
(Subudhi et al. 2020, *Nat Commun*), so `cl_prior_center = 48` is a
biologically motivated choice, not an arbitrary one. Whether to move it is a
scientific judgement about which evidence to believe, not a technical fix —
which is thread 7, and separate from measuring the prior's weight (SLURM
29612).

### Phase volume at commensurate periods: refuted

`_scripts/phase-volume-test.R`, output `_data/phase-volume-test.log`, on
`default-rep1`. No MCMC: every parameter held at the simulated truth except a
common phase shift applied to all `b_offset` groups, scanned over
`cycle_length` 42-50 h at 0.25 h by 5 degrees.

The hypothesis was that periods commensurate with the 12 h sampling grid --
87.8% of within-series intervals -- carry extra parameter-space volume,
because fewer distinct phases are observed there and more `b_offset` fits
equally well. A posterior mean integrates over volume where a maximum does
not, which is the split this project keeps seeing.

The coverage asymmetry is real and large. Cells: `eff. phases` is
`1 / sum(p_i^2)` over 36 phase bins of all 1130 observation times at that
period, 36 if uniform; `max gap` the largest gap between sorted phases, in
cycles. Deterministic, from the observation times alone.

| period | eff. phases | max gap |
|---|---|---|
| 45.012 h (truth) | 7.8 | 0.134 |
| 48 h (prior centre) | **3.7** | 0.250 |

**But it does not become likelihood volume.** The profile likelihood (maximum
over phase) and the phase-integrated likelihood peak at **the same place**,
45.75 h, and the integrated-minus-profile difference at 48 h is **−0.10 log
units** relative to the truth -- essentially nothing, and the wrong sign.
Degenerate phase coverage does not mean more of phase space fits; the
likelihood is set by trajectory shape, not by how many distinct phases are
sampled. **Refuted.**

Worth keeping from it: with every nuisance at the truth, the profile
likelihood on this replicate still peaks **+0.74 h** high. Part of the bias
is present in the likelihood itself, before any prior or marginalisation.

### The cycle-length prior's location is worth ~0.44 h, not 0.15 h, and not the answer

SLURM 29612, arms `cl_center_truth` and `cl_center_low`, 6 fits, all
COMPLETED and all converged. Read with
`_scripts/wockner-schedule-sim-analyze.R`.

Cells: paired change in cycle-length bias in hours, arm minus `default` on
the same simulated dataset, **negative means the change reduced the bias**;
`displacement` is that arm's prior MEAN in hours minus the simulated truth of
45.012 h, so `default` sits at +2.43 h by construction and is the reference.
`slope` is the bias change over the displacement change from `default`,
which is the prior's weight.

| arm | displacement | `n_pair` | mean change | range | slope |
|---|---|---|---|---|---|
| `default` | +2.43 h | — | 0 (reference) | — | — |
| `cl_center_truth` | −0.41 h | 3 | **−0.436 h** | −0.51 to −0.29 | 0.154 |
| `cl_center_low` | −2.93 h | 3 | **−0.637 h** | −0.76 to −0.51 | 0.119 |

**The prior's location is worth about three times what the record says.**
Centring it removes 0.44 h where the figure on file was 0.15 h — because
that figure came from varying the prior's **width**, which leaves the median
pinned at 48.00 and barely moves the mean.

**The slope is ~0.12-0.15 and it flattens**: the first 2.84 h of displacement
buys 0.436 h, the next 2.52 h buys only 0.201 h. So the prior behaves like a
weight near 0.15 that saturates, not like a free lever.

**And it is not the explanation.** With the prior centred on the truth the
residual bias is **+2.07, +0.85, +1.68 h**, mean **1.53 h**. Pushing the
prior 2.93 h *below* the truth still leaves ~1.3 h. **A correctly located
prior does not fix this**, which settles a question that has been ambiguous
in this file since the schedule-bias simulation: the prior is worth more than
recorded and is still not the problem.

### Budget, everything measured to date

Cells: paired change in cycle-length bias in hours against `default` on the
same simulated datasets; **negative reduces the bias**. `n` is paired
replicates. These are single interventions against a common baseline and are
**not additive** -- `wide_nuis` already shows that widening both nuisance
priors (−0.46) is not the sum of widening each (−0.51 and +0.15).

| intervention | n | change | status |
|---|---|---|---|
| `b_shape` prior widened | 6 | **−0.513 h** | the largest single lever |
| both nuisance priors widened | 6 | −0.460 h | not additive |
| prior located on the truth | 3 | **−0.436 h** | new; was recorded as 0.15 h |
| prior located 2.9 h below truth | 3 | −0.637 h | saturating |
| hierarchy removed (`no_hier`) | 6 | **−0.128 h** | against the current `default` fits (2026-10-19, `_scripts/bias-paired-levels.R` → `_data/bias-paired-levels-2026-10-19.txt`); the ~−0.25 h on 2 pairs was against `default` fits since replaced |
| `log10_total0` prior widened | 6 | +0.147 h | wrong sign |
| `sd_iRBC` fixed at truth | 2 | +0.104 h | wrong sign |
| bounds centred, same width | 4 | +0.033 h | nothing |
| bounds moved and widened | 5 | +0.471 h | prior-width confound |

**Against a `default` bias of about +1.97 h, the best single intervention
removes 0.51 h and the two largest together could not remove 1 h.** Every
named mechanism has now been measured. The remainder, ~1.0-1.5 h, has no
candidate attached to it.

### The horizon ladder, completed: flat

`_scripts/wockner-horizon-score.R`. `daH2_no_pool` failed the gate on its
first seed (max R-hat 1.154, 312 divergences, min ESS 28) and was refit as
`daH2_no_pool-seed2` (SLURM 29622: **1.017, 88, 165**). The reseed is used in
its place and the failed fit stays on disk. All six fits now converge.

Cells as before: every row scored on the **same 177 observations** (the k = 1
points, held out by all three rungs), so the horizon is fixed and only the
training set varies. `diff` is paired `pooled_cl` minus `no_pool` over those
points with the standard error of the paired difference; negative means
collapsing `cycle_length` predicts worse.

| rung | withheld | diff (se) | z | was, with the failed fit |
|---|---|---|---|---|
| k = 1 | 177 | −0.29 (0.65) | −0.46 | −0.29 |
| k = 2 | 350 | **−1.26** (0.71) | **−1.78** | −1.73, z −3.08 |
| k = 3 | 479 | +0.44 (0.64) | +0.70 | +0.44 |

**No rung now reaches |z| = 2**, and the slope is +0.0020 log units per
observation withheld — flat, with an inconsistent sign. The one signal in the
earlier version was carried by the fit that failed to converge; on a seed
that converges it falls to z = −1.78.

**So Design A's third-mask result does not reproduce when the scoring window
is held fixed.** With the mask-dependence already on record, the position is
settled as far as this design can settle it: **no robust evidence that the
hierarchy on `cycle_length` earns its keep, and none that it costs.**

### Where the bias sits: the likelihood explains about a fifth of it

`_scripts/phase-volume-test.R` on all three converged `default` replicates.
Every parameter held at the simulated truth except a common phase shift.

Cells: `profile` is where the maximum-over-phase log likelihood peaks and
`integrated` where the phase-integrated likelihood peaks, both in hours, with
the bias against the 45.012 h truth; `volume` is the integrated-minus-profile
difference at 48 h relative to the truth, in log units, positive meaning more
phase-space fits at 48. `posterior` is that replicate's full fitted bias from
the schedule simulation, for scale. Grid 0.25 h by 5 degrees.

| replicate | profile | integrated | volume at 48 | posterior |
|---|---|---|---|---|
| rep1 | +0.74 | +0.74 | −0.10 | +2.58 |
| rep2 | −0.01 | +0.24 | −0.06 | +1.14 |
| rep3 | +0.49 | +0.49 | −0.18 | +2.19 |
| **mean** | **+0.41** | **+0.49** | — | **+1.97** |

**The volume hypothesis is refuted in all three.** Profile and integrated
peak at the same place in two of them and one grid step apart in the third,
and the differential volume at 48 h is negative every time — less phase-space
fits there, not more.

**The likelihood carries about a fifth of the bias.** With every nuisance
known, the likelihood still prefers +0.41 h on average. It is not a constant
offset: +0.74, −0.01, +0.49, so it is noise-driven. And it **tracks the full
bias across replicates** — rep1 highest in both, rep2 lowest in both, rep3
between — so the same noise realisations that make the posterior worse also
make the likelihood worse.

**The other four fifths come from estimating the nuisances.** ~1.56 h appears
only when `b_shape`, `R`, `log10_total0`, `sd_iRBC` and `b_offset` are
estimated rather than known, and the prior-location test accounts for 0.44 h
of that. **This is now the sharpest statement of thread 2**: the bias is
mostly the cost of not knowing the nuisance parameters, not a defect in the
likelihood, the prior, the bounds, the sampling grid, or the error scale.

**The test that follows directly**, and which the package change already
makes possible: fix each nuisance at its simulated truth one at a time and
see which one's estimation carries the 1.56 h. `fix_sd` is done and does not
(+0.104 h). **`b_shape` fixed at the truth is untested**, is the parameter
this project has repeatedly found unidentified, and is one arm.

### `b_shape` is the nuisance whose estimation carries the bias

`_scripts/wockner-schedule-sim-fixbshape.sh` (SLURM 29628, tasks 85-87),
read by `_scripts/wockner-schedule-sim-analyze.R`, saved output
`_data/schedsim-analyze-2026-10-05.txt`.

`fix_bshape` pins `b_shape` at the 14 values the data were simulated from
(range 10.41-21.78) and estimates everything else, so it pairs against
`default` on the identical simulated datasets.

Cells: `delta` is that replicate's mean posterior `cycle_length` minus
`default`'s on the same simulated data, in hours; negative means the arm
reduces the bias. `n_pair` counts replicates where both arms converged.
`default` totals +1.97 h over reps 1-3.

| arm | what it removes | n_pair | mean delta | range |
|---|---|---|---|---|
| **`fix_bshape`** | `b_shape` uncertainty entirely | **1** | **−0.919** | — |
| `wide_bshape` | most of the `b_shape` prior's pull | 6 | **−0.513** | −0.865 to −0.228 |
| `wide_nuis` | the `b_shape` and `log10_total0` priors together | 6 | −0.46 | −1.08 to −0.071 |
| `cl_center_low` | prior location on `cycle_length` | 3 | −0.637 | −0.757 to −0.508 |
| `cl_center_truth` | prior location, set to truth | 3 | −0.436 | −0.51 to −0.289 |
| `fix_sd` | `sd_iRBC` uncertainty entirely | 2 | +0.104 | +0.027 to +0.181 |
| `wide_total0` | the `log10_total0` prior | 6 | +0.147 | −0.156 to +0.43 |

**Knowing `b_shape` removes about half the bias.** On the one replicate that
converged, −0.919 h of +2.58 h. Across all three unfiltered the paired
differences are −0.919, −1.151, and −0.974, mean −1.015 h: the answer does
not depend on which replicates are admitted, which matters because two of
the three `fix_bshape` fits are excluded as non-converged (below).

**The corroboration that does not rest on those fits is `wide_bshape`**:
6 converged pairs, every one negative, mean −0.513 h. Merely widening the
`b_shape` prior buys half of what pinning it at the truth buys. That is a
dose-response in the right direction, from well-converged fits, and it is
why the conclusion stands despite `fix_bshape`'s n_pair of 1.

**And `b_shape` carries essentially all of the nuisance-prior effect.**
`wide_nuis` widens the `b_shape` and `log10_total0` priors together (corrected 2026-10-19; this line said all five) and gains −0.46 h, no more than `wide_bshape`
alone at −0.513 h. `fix_sd` and `wide_total0` are both nil and the wrong
sign. Of the nuisances, only `b_shape` moves `cycle_length`.

**Budget.** Of +1.97 h: `b_shape` estimation ~0.92 h, the likelihood with
every nuisance known +0.41 h, prior location ~0.44 h. Those sum to 1.77 of
1.97. **The arms cannot simply be added** -- `cl_center_truth` and
`fix_bshape` both work by removing uncertainty and plausibly overlap -- so
read this as the pieces being of the right order to close the budget, not
as an exact decomposition.

#### What this does and does not say about thread 5

It says `b_shape` is **weakly identified**, and that paying to estimate it
costs `cycle_length` about an hour. It does **not** say the desynchronisation
rate is wrong: in simulation `n_c` is identical in the generating and fitted
model, so the decay rate is correct by construction, exactly as thread 5
already records. These are two separate claims and only the first is tested
here.

The link is that both concern the same parameter. `b_shape` is the only free
synchrony knob, the chain's own decay dominates the late-window amplitude,
and `b_shape` runs to 65+ when its prior is relaxed. If on **real** data the
fixed decay rate is wrong, `b_shape` is where that error would land -- and
this result shows that errors landing in `b_shape` propagate into
`cycle_length`. That raises thread 5 from a misspecification risk with no
known consequence to one with a measured channel to the headline estimate.

#### Sampler health, and why two of three are being refit

Fixing a parameter at the truth made sampling **worse** in every replicate,
not better:

Cells: divergences out of 4000 post-warmup draws, max R-hat, min bulk ESS.

| rep | `default` | `fix_bshape` |
|---|---|---|
| 1 | 53 div, 1.030, ESS 93 | 67 div, 1.029, ESS 200 |
| 2 | 25 div, 1.015, ESS 204 | **586 div, 1.343, ESS 10** |
| 3 | 35 div, 1.022, ESS 169 | **222 div, 1.066, ESS 53** |

The analyzer's convergence filter drops reps 2 and 3, leaving n_pair = 1.
Reps 2 and 3 are being refit on a second sampler seed
(`_scripts/wockner-schedule-sim-fixbshape-seed2.sh`); the simulated data are
unchanged, so they still pair against the same `default` fits. The reseed is
triggered by the diagnostics alone and would have been run whichever way the
biases pointed -- precedent is the `daH2_no_pool` reseed, where R-hat
1.154 -> 1.017 moved a rung from z −3.08 to z −1.78.

That the geometry gets harder when a parameter is **removed** is itself
worth noting: it is the signature of `b_shape` having been absorbing
something, so that pinning it forces the conflict into the parameters left.

### The `fix_bshape` reseeds: the answer reproduces, the gate still fails

SLURM 29631, `SCHEDSIM_FIT_SEED=2`, reps 2 and 3. Simulated data unchanged, so
they pair against the same `default` fits.

Cells: `bias` is mean posterior `cycle_length` minus the 45.01 h truth, in
hours. `delta` is that minus `default`'s on the same data.

| rep | seed | R-hat | div | min ESS | bias | delta vs `default` |
|---|---|---|---|---|---|---|
| 2 | original | 1.343 | 586 | 10.2 | −0.011 | −1.151 |
| 2 | **seed2** | **1.055** | 108 | 60.1 | **−0.117** | **−1.257** |
| 3 | original | 1.066 | 222 | 52.9 | +1.219 | −0.974 |
| 3 | **seed2** | **1.052** | 255 | 65.9 | **+1.239** | **−0.955** |

**The biases reproduce.** rep2 moves −0.011 → −0.117 and rep3 +1.219 →
+1.239, while R-hat falls 1.343 → 1.055 and ESS rises 10 → 60. So rep2's
near-zero bias was **not** an artefact of the bad geometry, which was the
live alternative. The paired differences across all three replicates are
−0.919, −1.257, −0.955, mean **−1.044 h**, against −1.015 h before.

**But both reseeds still fail the 1.05 convergence gate** (1.055 and 1.052),
so the analyzer still reports `fix_bshape` at **n_pair = 1**. The
pre-registered rule applies and is being followed: report n_pair = 1 with the
caveat, lean on `wide_bshape`'s −0.513 h over 6 clean pairs, and **do not
reseed a third time**. Two seeds that both stall just above the gate on the
same two replicates is itself informative -- pinning `b_shape` makes the
geometry harder, which is consistent with it having been absorbing something.

### `n_c` is a biological assumption, not a numerical setting

SLURM 29633, entries 37-38. `np_wide_both` (`n_c = 96`), `np_nc192`,
`np_nc384` differ in `n_c` and nothing else. Scripts
`_scripts/nc-ladder-read.R` and `_scripts/nc-numerical-check.R`, saved outputs
`_data/nc-ladder-2026-10-06.txt`, `_data/nc-numerical-check-2026-10-06.txt`,
`_data/schedsim-analyze-2026-10-06.txt`.

Cells: `b_shape` and `cycle_length` are posterior means averaged over the 14
and 13 groups; `cycle_length` in hours. `elpd` is observation-level PSIS-LOO.
`stage sd` is the deterministic stage-distribution sd after the 4.80-cycle
Wockner window, `sqrt(k / n_c)` cycles.

| `n_c` | stage sd | `b_shape` | `cycle_length` | elpd | R-hat | div |
|---|---|---|---|---|---|---|
| 96 | 0.224 cyc | 64.45 | 44.25 | −926.2 | 1.019 | 137 |
| 192 | 0.158 cyc | 61.57 | 42.07 | −857.6 | 1.032 | 165 |
| 384 | 0.112 cyc | **25.94** | **41.04** | **−854.4** | 1.055 | 54 |

**`b_shape` falls monotonically, as predicted**: 64.45 → 61.57 → 25.94. The
prediction was recorded in `wockner-fit.R` before the fits ran. `max_shape` is
250 and the largest group mean is 100.6, so this is not bound truncation.

**`cycle_length` moves −3.20 h.** That is larger than the entire +1.97 h
simulated bias this project has spent weeks on, and it is driven by a setting
`check_erlang_window()` picks for numerical accuracy.

**`n_c = 96` is 71.8 elpd worse than 384** (se 13.2, so z = −5.4). 192 against
384 is −3.2 (se 5.0): indistinguishable. **The ladder plateaus at 192.**

#### The effect is structural, not numerical

`n_c` does two jobs -- it sets the Erlang shape, and so the desynchronisation
rate, and it has to be large enough for the series solution to approximate the
matrix exponential. These have opposite implications, so they were separated.

`max_rel_diff` is the model's own cross-check: generated quantities recomputes
the trajectory with `matrix_exp` and reports the largest relative difference
against the series solution the likelihood uses.

Cells: largest and median relative difference over every observation and
every draw of a short probe run at each `n_c`, with `run_check = 1`.

| `n_c` | max `max_rel_diff` | median |
|---|---|---|
| 96 | 8.05e−13 | 5.04e−13 |
| 192 | 1.39e−12 | 1.09e−12 |
| 384 | 2.81e−12 | 2.07e−12 |

**At `n_c = 96` the arithmetic is faithful to one part in 10^12.**
`check_erlang_window()` was doing its job correctly. The `n_c = 96` model is
computed accurately and simply **fits the data worse**, by a wide margin. So
this is a statement about the biology the model assumes, not about its
numerics, and no earlier fit is suspect arithmetic.

**And the error grows mildly WITH `n_c`** -- 8e−13, 1.4e−12, 2.8e−12 -- which
is expected from more compartments accumulating more rounding. This rules the
numerical explanation out rather than merely failing to support it: if the
71.8 elpd gain came from better arithmetic at higher `n_c`, the higher rungs
would have to be more accurate, and they are slightly less.

#### What this does and does not license

It does **not** yet license changing any reported cycle length. These fits run
with `b_shape` **estimated** (`sd_log_b_shape = 1.5`), which is the right
setting for asking whether `b_shape` absorbs the decay rate -- it has to be
free to move -- but it is **not** the configuration the project has settled
on, where `b_shape` is pinned at 400 for +28 to +37 elpd. Entries 39-40
(`np_bs400_nc192`, `np_bs400_nc384`) ask whether the `n_c` effect survives a
pinned `b_shape`, with the three outcomes recorded in advance.

Caveat on the top rung: `np_nc384` has max R-hat 1.055, just above the 1.05
gate used elsewhere in this project. Its elpd is statistically tied with
`np_nc192` (R-hat 1.032), which is the rung the plateau conclusion rests on,
so the headline comparison does not depend on the marginal fit.

#### Sizing lesson

`nc-sizing.R` predicted ~2.9 h at `n_c = 192`; it took **5 h 47**, and 384
took **15 h 59**. The probe measured cost **per leapfrog** (1.81x from 96 to
192) and was right about that, but the leapfrog count **also** rose, 223 → 390
on the production fit. Per-gradient cost and the number of gradients are
separate multipliers and a probe that fixes the iteration count only measures
the first. Multiply them next time, or treat a per-leapfrog probe as a lower
bound.

### The `n_c` 2x2: separating estimator bias from misspecification bias

**IN FLIGHT, SLURM 29637.** Recorded here before the results so the reading
rule is fixed in advance.

The real-data ladder cannot say which end is right, because real data has no
truth to miss, and elpd scores prediction on the observed window -- which an
amplitude/period tradeoff can win while getting the period wrong. These arms
put a truth in. `wockner-schedule-sim.R` now decouples the `n_c` used to
GENERATE (`arm$sim_n_c`) from the one used to FIT (`arm$build$n_c`):

| | fit `n_c` = 96 | fit `n_c` = 192 |
|---|---|---|
| **generate 96** | `default` (done, +1.97 h) | `sim96_fit192` |
| **generate 192** | `sim192_fit96` | `sim192_fit192` |

The diagonal is correctly specified and measures **estimator** bias at each
`n_c`. The off-diagonal measures what **misspecifying** `n_c` manufactures.

**`sim96_fit192` is the cell that bears on the real-data result**, and it is
the one that could overturn it. If fitting ABOVE the true `n_c` drags
`cycle_length` down on data where the truth is 96, then the real-data −3.20 h
is an artefact of over-large `n_c` rather than a correction, and 71.8 elpd
would not settle the period.

Pairing, which the data support rather than assume: `sim96_fit192` generates
at 96 with the same noise seed as `default`, so it shares its simulated data
exactly -- verified, both give y_sim mean log10 2.7590 on rep 1 -- and it is
in `PAIRED_ARMS`. The two gen-192 arms share data with **each other** (y_sim
mean 2.6934), **not** with `default`, so they are deliberately **not** in
`PAIRED_ARMS`; differencing them against it would difference two datasets
rather than two fits. They are read against the true `cycle_length` instead,
by `_scripts/nc-2x2-read.R`.

#### Why this is worth the compute

The real-data move already has an arithmetic coincidence behind it. The
simulation says the `n_c = 96` estimator reads **+1.97 h high**. Applying that
to the real-data fit:

| route | value |
|---|---|
| `np_wide_both` at `n_c = 96` | 44.24 h |
| minus the simulated +1.97 h bias | **42.27 h** |
| `np_nc192`, measured | **42.07 h** |

Two independent routes land within 0.2 h, which would make the +1.97 h bias
and the `n_c` misspecification one phenomenon rather than two. **That is a
hypothesis, not a result**: the +1.97 h was measured generating AND fitting at
96, so it is estimator bias inside a correctly specified model, and the
agreement may be coincidence. The 2x2 is what tells the difference.

#### The mechanism both results share

The model can match the observed oscillation with high amplitude and a short
period, or low amplitude and a long one. `n_c` fixes the decay rate, and at 96
the chain desynchronises fast, killing late-window amplitude; the fit buys it
back by raising `b_shape` and lengthening the period. Raise `n_c` and
amplitude comes free, so both compensations relax -- which is why `b_shape`
and `cycle_length` fell **together** along the ladder. The same trade shows at
fixed `n_c`: pinning `b_shape` at 400 gives 43.65 h against `np_wide_both`'s
44.24 h.

**So `cycle_length` is set by an amplitude-period tradeoff with `n_c` fixed by
assumption on one side of it.** That is the real reason the headline number
was never as well determined as it looked, and it is independent of which end
of the ladder turns out to be right.

### The `n_c` 2x2: misspecifying `n_c` moves `cycle_length` in both directions

SLURM 29637. Scripts `_scripts/nc-2x2-read.R` and
`_scripts/nc-bias-correct.R`; saved outputs `_data/nc-2x2-2026-10-07.txt`,
`_data/nc-bias-correct-2026-10-07.txt`.

Cells: mean posterior `cycle_length` over trials minus the 45.012 h simulated
truth, in hours, averaged over converged replicates (max R-hat < 1.05) among
reps 1-3. The diagonal is correctly specified.

| | fit 96 | fit 192 |
|---|---|---|
| **gen 96** | **+1.970** (n=3) | **+0.928** (n=3) |
| **gen 192** | **+3.000** (n=2) | **+1.547** (n=3) |

**Both misspecification directions are real and roughly symmetric.**
Under-specifying (`gen 192, fit 96`) inflates `cycle_length` by **+1.454 h**
over the correctly specified cell; over-specifying (`gen 96, fit 192`)
deflates it by **−1.042 h**. So an `n_c` wrong by a factor of two shifts the
estimate by about an hour, in the direction you would expect.

**`sim96_fit192` did not come back near zero**, which was one of the three
pre-registered readings. So over-specifying `n_c` **does** drag
`cycle_length` down, and part of the real-data −2.17 h from 96 to 192 could
be that artefact. But only part: the manufactured amount is −1.04 h against
an observed −2.17 h, and the real-data elpd *preferred* 192 by 68.6, which a
genuinely over-specified model should not do.

**Estimator bias is also lower at the higher `n_c` when correctly
specified**: +1.547 at 192/192 against +1.970 at 96/96. Fitting at a higher
`n_c` is mildly better behaved even with no misspecification to fix.

#### Which hypothesis reconciles the real data

Two rungs corrected under the same hypothesis are two measurements of one
quantity and should agree. Real fits are `np_wide_both` 44.24 h and
`np_nc192` 42.07 h.

Cells: real fitted `cycle_length` minus the bias the 2x2 measured for
(true `n_c` = H, fitted `n_c` = that rung).

| true `n_c` | rung 96 | rung 192 | spread |
|---|---|---|---|
| 96 | 42.27 | 41.15 | **1.13 h** |
| **192** | **41.24** | **40.53** | **0.72 h** |

**`true n_c = 192` reconciles the two rungs better**, 0.72 h against 1.13 h,
and it agrees in direction with the elpd ordering. This is suggestive, not
decisive: the gap between 1.13 and 0.72 is well inside the replicate scatter.

**What both hypotheses agree on**: every corrected estimate is **below every
raw one**. The raw ladder runs 44.24 → 42.07 → 41.04; the corrected values
run 40.5 to 42.3. So the real cycle length is probably in the low 40s and
**the +1.97 h bias and the `n_c` sensitivity push the same way**, which is
the first direct support for them being one phenomenon rather than two.

**Caveats that limit this**, both written into the script header: the 2x2
arms use the schedule simulation's priors (`sd_log_b_shape` 0.5) while the
real ladder uses the widened one (1.5), so the biases transfer only
approximately; and the simulated truth of 45.012 h is itself taken from an
`n_c = 96` fit, so if 96 inflates then the biases were measured in the wrong
neighbourhood. `gen 192, fit 96` also has only 2 converged replicates.

### The production `n_c` ladder did not converge, and is not reportable

SLURM 29635, entries 39-40 (`np_bs400_nc192`, `np_bs400_nc384`).

| fit | max R-hat | div | `lp__` by chain |
|---|---|---|---|
| `np_bs400_data` (96) | 1.047 | 191 | — |
| `np_bs400_nc192` | **6.13** | 275 | −929.0, −832.3, −833.2, −836.7 |
| `np_bs400_nc384` | **8.34** | 158 | −996.0, −925.6, −955.3, −957.8 |

**One chain is stuck far below the others** in each, by 96 and 70 log units.
The majority chains agree with each other -- `cycle_length[1]` is 42.18,
42.28, 42.10 with the outlier at 43.09 -- so the information is probably
there, but **a run with a stuck chain is not a posterior**. The fitted values
(41.24 h, 38.73 h) and the `loo_compare` from this job are **not usable**:
`log_lik` itself has R-hat near 6, so the LOO is as unreliable as the
parameters. **Nothing here licenses any statement about whether the `n_c`
effect survives a pinned `b_shape`** -- that question is still open.

Reporting the three agreeing chains would be choosing the chains that give a
tidy answer, so it is not done.

**Why it probably failed.** Pinning `b_shape` is already known to harden the
geometry: `fix_bshape` found exactly that in simulation, where two seeds both
stalled just above the gate. Pinning at 400 -- very tight synchrony -- and
raising `n_c` appears to compound it. The likely mechanism is phase
multimodality: sharply synchronised parasites with a slightly mismatched
period admit more than one local phase alignment, and `b_offset` is an
`array[n] unit_vector[2]`, so those are separate modes rather than a ridge.

**The retry** is entries 41-42, `_scripts/wockner-fit-nc-bs400-retry.sh`:
`adapt_delta` 0.95, `max_treedepth` 12, and a different seed. It changes two
things at once on purpose, because the aim is to get a converged answer
rather than to attribute the failure. **If a chain still sticks at a similar
lp gap, the mode is real**: report it as multimodality, show both modes, and
do not chase it with a third configuration.

### Why `cycle_length` shifts with `n_c`: the observable period is not the parameter

`_scripts/nc-mechanism.R`, saved output `_data/nc-mechanism-2026-10-07.txt`.
Everything here is **deterministic and noiseless** -- no priors, no sampler,
no estimation -- so whatever appears is built into the model's forward map.

Reading the source turned up two channels that `n_c` controls, with opposite
status.

#### Channel A, sequestration-grid discretisation: RULED OUT, wrong sign

`make_log_y_vals` puts the circulating fraction on a logistic in **absolute
developmental age**, centred at `p3 = 18.5802` h, and evaluates it at age
`k * cycle_length / n_c` for compartment `k`. The grid spacing is therefore
`cycle_length / n_c` hours, and the source documents an O(1/n_c) delay in
sequestration onset from the Archer convention `q[1] = 0`. That looked like a
candidate.

Cells: `duty_cycle` is `mean(y_vals)`, the average probability of not being
sequestered over one cycle, at `cycle_length` = 45.012 h.

| `n_c` | step (h) | duty cycle |
|---|---|---|
| 96 | 0.469 | 0.39765 |
| 192 | 0.234 | 0.40019 |
| 384 | 0.117 | 0.40146 |
| 1536 | 0.029 | 0.40242 |

The duty cycle **rises** with `n_c`. Since `d(duty)/d(cycle_length)` is
−0.00895 per hour, offsetting the 96 → 192 change of +0.00254 would require
`cycle_length` to **increase by +0.284 h**. The observed shift is **−2.17 h**.
**Wrong sign and roughly eight times too small**, so this channel is not the
explanation and in fact slightly opposes the effect. It does converge away as
`n_c` grows, as a discretisation artefact should.

#### Channel B, the one-sided observation window: CONFIRMED

`_scripts/nc-period-check.R`, saved output
`_data/nc-period-check-2026-10-07.txt`. Peak times are refined sub-grid by a
parabola through each maximum and its neighbours; without that every interval
lands on the 0.25 h sampling grid, which is coarser than the differences
being measured.

Cells: the third peak-to-peak interval of the detrended log10 trajectory
minus the `cycle_length` that generated it, in hours, so a negative value
means the observable period runs SHORT of the parameter. Amplitude is the sd
of the detrended series across `n_c` 96 → 192 → 384.

| `b_shape` | `n_c` = 96 | 192 | 384 | 96 → 384 | amplitude |
|---|---|---|---|---|---|
| 15 | **−0.77** | −0.28 | −0.05 | **0.72 h** | 0.305 → 0.405 → 0.496 |
| 400 | **−0.74** | −0.14 | +0.24 | **0.98 h** | 0.390 → 0.547 → 0.719 |

**At `n_c = 96` the observable period is about 0.75 h SHORTER than the
`cycle_length` parameter that produced it, and the deficit closes as `n_c`
rises.** So a fit at `n_c = 96` must **inflate** `cycle_length` to reproduce
a given observed period. That is the sign seen on real data.

**The mechanism.** Sequestration at 18.58 h of a ~45 h cycle means only the
first ~40% of the cycle is visible: the observation window is **one-sided**.
The stage distribution broadens at a rate `n_c` fixes -- sd after k cycles is
`cycle_length * sqrt(k / n_c)`. Convolving a **broadening, right-skewed**
age distribution with a **one-sided** visibility window moves the centroid of
the *visible* subpopulation, and keeps moving it as the distribution spreads.
The peak of the circulating signal therefore drifts relative to the true cycle
boundary, and that drift reads as a period change.

It is progressive, as that account requires. At `n_c = 96`, `b_shape` 15 the
successive intervals are 44.617, 44.346, 44.241 rather than constant,
shortening as the spread accumulates -- and still drifting at the third
interval, so the figures above are "by the third cycle", not a converged
steady state. Over a longer window the deficit would grow further.

**This is the Greischar & Childs mechanism applied to period rather than
multiplication rate** -- some developmental ages are easier to sample than
others, and the age distribution changes over the infection (see
`references.md`). Their paper is prior art on the same interaction.

#### Correction, 2026-10-28: the peak-interval "observable period" depends on the marker

`_scripts/nc-period-markers.R`, output `_data/nc-period-markers-2026-10-28.txt`.
Same noiseless trajectories, timed three ways. Cells: the third interval
between successive markers, hours, generated at `cycle_length` 45.012 h.

| `b_shape`, `n_c` | detrended peaks | raw log10 peaks | rising-edge crossings |
|---|---|---|---|
| 15, 96 | 44.24 | 45.22 | 44.38 |
| 15, 384 | 44.96 | 45.10 | 44.50 |
| 400, 96 | 44.27 | 45.17 | 44.44 |
| 400, 384 | 45.25 | 45.28 | 44.16 |

On one trajectory (`b_shape` 400, `n_c` 384) peaks run long and rising edges
run short: the waveform changes shape from cycle to cycle as the cohort
spreads (the leading edge moves earlier, the peak later), so any single
feature's interval mixes the cycle with that change. The `n_c` 96-vs-384
difference also depends on the marker (detrended peaks 0.7-1.0 h, raw peaks
and rising edges under 0.3 h). **The "observable period runs ~0.75 h short at
`n_c` 96" claim above is specific to detrended peaks and should not be quoted
as a property of the data.** What stands: the whole-trajectory least-squares
shift below, which is the quantity a fit uses, and the simulated and
real-data `n_c` results.

#### The whole-trajectory shift on the observed window, with `b_shape` free (2026-10-28)

`_scripts/nc-mechanism-window.R`, output `_data/nc-mechanism-window-2026-10-28.txt`.
`nc-mechanism.R` below fits from t = 0; this repeats it over 72-216 h only, both
directions, with `R` and `log10_total0` re-fitted and `b_shape` either held
at the truth or fitted too (`b_offset` at the truth). Cells: best-fitting
cycle length (h) to a noiseless trajectory generated at 45.012 h; bracketed,
the fitted `b_shape` (5000 = search limit).

| `n_c` sim -> fit | true `b_shape` | `b_shape` at truth | `b_shape` fitted |
|---|---|---|---|
| 96 -> 192 | 15 | 44.48 | 44.60 (6.6) |
| 96 -> 384 | 15 | 44.14 | 44.30 (5.2) |
| 384 -> 192 | 15 | 45.31 | 45.04 (152) |
| 384 -> 96 | 15 | 45.80 | 45.57 (5000) |
| 96 -> 192 | 400 | 44.38 | 44.84 (8.9) |
| 96 -> 384 | 400 | 43.82 | 44.56 (6.4) |
| 384 -> 192 | 400 | 45.46 | 45.45 (5000) |
| 384 -> 96 | 400 | 46.03 | 46.02 (5000) |

Too many compartments shortens, too few lengthens. With `n_c` too high, a
lower `b_shape` supplies the missing spread (rss falls to 0.2-0.7 from 10-57
log10 units^2) and the shift shrinks to 0.2-0.7 h; with `n_c` too low,
`b_shape` hits its limit and the shift stays 0.4-1.0 h. Nelder-Mead from the
truth, one start; the 5000-limit rows are constrained optima. The shared doc's
section 3 now rests on this table, not on peak intervals.

#### How much of the real-data shift this accounts for

The peak-interval deficit above is the **period channel alone**. The least
squares version of the same experiment (`_scripts/nc-mechanism.R`) asks the
fuller question: which `cycle_length` at the new `n_c` best reproduces the
whole trajectory, amplitude included.

Cells: `cycle_length` minus 45.012 h, where that value best reproduces a
trajectory generated at `n_c` = 96, in hours. Window 96 h is closest to the
Wockner span of 72-120 h. `free` re-optimises `R` and `log10_total0` too.

| `b_shape` | fit `n_c` | 48 h | 96 h | 144 h | 96 h, free |
|---|---|---|---|---|---|
| 15 | 192 | −1.15 | **−1.01** | −0.83 | −0.99 |
| 15 | 384 | −1.79 | **−1.64** | −1.33 | −1.58 |
| 400 | 192 | −1.81 | **−1.41** | −1.10 | −1.38 |
| 400 | 384 | −3.02 | **−2.35** | −1.82 | −2.33 |

Against real-data shifts of **−2.17 h** (96 → 192) and **−3.20 h**
(96 → 384). `np_wide_both` fitted `b_shape` at 64.45, between the two rows.
So at the relevant window the forward map accounts for roughly **half to two
thirds** of the real shift, not the quarter the period channel alone
suggested. **Correction to the earlier figure in this file's history.**

Re-optimising the nuisances barely changes anything (−1.01 vs −0.99,
−1.64 vs −1.58), so the shift is not an artefact of `R` or `log10_total0`
absorbing something.

#### The pre-registered reading rule for this script did not work

`nc-mechanism.R` was written to separate the channels by window length:
constant across windows meaning the within-cycle channel, growing meaning
the accumulating one. **The shift SHRINKS with window length** in every cell,
which the rule had no reading for.

The explanation is that window length changes two things at once, so the rule
was badly designed. A longer window does accumulate more desynchronisation,
but it also **pins the period far more tightly**: three peaks have to align
instead of one, so least squares simply cannot move `cycle_length` as far.
The second effect dominates. The window trend therefore measures how
identified the period is, not which channel causes the bias, and the
peak-interval test is the clean instrument for that. Recorded rather than
quietly dropped, because the rule was pre-registered.

#### A prediction for the retry, recorded before it runs

The forward-map effect is **larger at `b_shape` 400 than at 15** in **every
one of the twelve cells** of the least-squares table, by 0.4 to 1.2 h, as
well as in the peak-interval test (0.98 h vs 0.72 h) where it survives
sub-grid refinement.
So the production configuration should be **more** `n_c`-sensitive, not less:
entries 41-42 should show the effect **persisting and somewhat larger**, not
vanishing. If the retry converges and the effect is gone, this account is
wrong.

#### What this means for `n_c` as a modelling choice

`n_c` is doing two jobs that pull in opposite directions. As a numerical
discretisation it should be as large as affordable, and Channel A does
converge away. As the **Erlang shape it is also the desynchronisation rate**,
and that does **not** converge: at `n_c` = infinity the chain is
deterministic and there is no desynchronisation at all, which is
biologically wrong in the other direction. **Raising `n_c` to fix the
numerics simultaneously removes a biological process**, and the model has no
separate parameter for that rate. That is the real finding, and it is why
elpd keeps improving with `n_c` without that settling what the period is.

### The decay law: the test cannot tell, and it says why

SLURM 29684, 14 tasks, one per `grp_init` unit, submitted 2026-10-07 13:20 and
finished 2026-10-08 10:10. All 14 COMPLETED, every `.err` empty. Elapsed 9:07
to 21:04 per task, against a 6-9 h estimate — the extrapolation of model B at
`n_c` = 384 from model A's cost was **2.3x low**. `_scripts/decay-law-test.R`,
read with `_scripts/decay-law-read.R`, output saved to
`_data/decay-law-read-2026-10-08.txt`, per-unit fits in
`_data/decay-law-unit01..14.rds`.

Maximum likelihood, no priors. Model A is the Erlang chain alone, which gives
synchrony decaying as √(cycles), at `n_c` in {96, 192, 384}. Model B keeps the
chain and adds a lognormal mixture over `cycle_length` across 7 Gauss-Hermite
nodes, which gives a component linear in cycles, at `n_c` in {192, 384}. Both
are scored at 6 parameters, A spending one on its choice of `n_c` exactly as B
spends one on sigma. `d_ll = ll_B - ll_A`, positive favours linear.

**Headline: the design cannot distinguish the two laws.** The pre-registered
rule and a correction to it reach that same verdict by different routes.

**The pre-registered reading.** Total `d_ll` is **+1.53** over 14 units, B
ahead in 8 and A ahead in 6 — mixed signs, which the rule called
uninformative. The total is also **not distributed**: one unit (`OZ439|1800`)
supplies +1.449 of it, so the other 13 together give +0.08.

**The correction, which is a property of the models and not of the result.**
B contains A at sigma = 0, and A's maximum is never at `n_c` = 96 in any unit,
so both models maximise over the same {192, 384} and `ll_B >= ll_A` must hold
in exact arithmetic. **A negative `d_ll` is therefore impossible as evidence**
and can only be the Nelder-Mead optimiser stopping short. The reading rule, as
written, counted six optimiser failures as wins for A. The nesting was stated
at the top of `decay-law-read.R` from the start; the rule simply did not use
it.

The violations instead measure the noise floor. Cells below are `ll_B - ll_A`
at **matched** `n_c`, one per unit x `n_c`, in log-likelihood units; every cell
must be non-negative.

| violations | worst | median violation | noise floor |
|---|---|---|---|
| 6 of 28 | −0.521 (`OZ439/DSM265`, `n_c` 384) | −0.0169 | 0.521 |

Against a floor of 0.521, **1 of 14 units clears it**: `OZ439|1800` at +1.449.
The next largest gain is `Piperaquine|1800` at +0.396, below the floor.

**Power, which is the real finding.** The maximised gain is by definition at
least the gain at any particular sigma, so each unit's `d_ll` is an **upper
bound** on what a linear component of the pre-registered size — sigma = 0.033,
the between-parasite CV in cycle duration that reproduces `n_c` = 192's spread
of 0.158 cycles at k = 4.8 — could have bought. Five units' optimisers landed
within 0.01 of that sigma, and their gains are **+1.449, +0.097, +0.069,
+0.069, and +0.053**. Excluding the one unit above the floor, the bound across
all units is **at most +0.396, median +0.0000**.

So a linear component of exactly the size predicted is nearly free in
likelihood terms over 1130 observations. The data do not prefer √; they are
indifferent between the two laws at the amplitude the project has reason to
expect. That is a statement about this design, not about the biology.

**One caveat on the power bound.** It needs B's optimiser to have found its
maximum, which in 6 of 14 units it demonstrably did not. For those units the
bound is not airtight and the true gain could be larger. `fit_unit()` starts B
from two fixed points and never warm-starts it from A's solution; a third
start at A's optimum with a small sigma would make the violation impossible
and cost one extra optimisation. The present result is therefore **biased
toward A in magnitude**, by up to the floor.

**Consequence for the IPM.** The test was built to gate thread 15, and it does
not close it either way. The branch that would have killed a Gaussian-kernel
IPM — B clearly ahead and consistent in sign — did not fire. Neither did the
branch that would have endorsed one, since √ was not shown adequate, only not
beaten. An IPM therefore **cannot be justified on the grounds that the √ law
is established**, and a 1-D IPM with a Gaussian development kernel would still
reproduce √ by construction. The case for an IPM rests entirely on the
structural argument — that `n_c` is simultaneously the mesh and the rate — and
has to be made on biology.

### By-product: the `n_c` result reproduces without priors

Model A on its own is a likelihood profile over `n_c` with no priors anywhere
in it. Cells are the maximised profile log-likelihood of model A, differenced
across `n_c` within a unit, in log-likelihood units, summed over the 14
`grp_init` units that hold all 1130 observations. Positive favours the higher
`n_c`.

| comparison | summed over 14 units | units favouring the higher `n_c` |
|---|---|---|
| 192 over 96 | **+72.4** | **14 of 14** |
| 384 over 96 | +82.8 | 14 of 14 |
| 384 over 192 | +10.4 | 10 of 14 |

The Bayesian comparison on the same 1130 observations put `n_c` = 96 **68.6
elpd** (se 9.7) behind 192 and 71.8 (se 13.2) behind 384, with 192 and 384
effectively tied (`_scripts/nc-ladder-loo.R`, `_data/nc-ladder-loo-2026-10-18.txt`;
corrected 2026-10-18, this line earlier gave 71.8 against 192). The ordering,
the magnitude and the plateau all reproduce here with no priors, a simplified
deterministic forward model and a different inferential machine.

Two things that agreement is not. It is **not independent confirmation of the
number**: an in-sample maximised likelihood and an out-of-sample elpd
difference are different quantities, and their closeness (72.4 against 68.6)
is coincidence.
And the per-unit gains are concentrated — `MMV048_PIB|1800` and
`Piperaquine|1800` contribute +10.2 and +10.8 of the +72.4 while
`MMV048_PartB|2800` and `OZ439|1800` contribute +0.30 and +0.33 — so the
result is a consistent sign across all 14 units, not a uniform effect.

What it does rule out is a prior artefact. Nothing in model A has a prior, so
the conclusion that **`n_c` = 96 is structurally wrong** no longer depends on
any part of the Bayesian specification.

### The exact chain is a convolution, and it runs 38x faster

`_scripts/ipm-prototype.R`, output `_data/ipm-prototype-2026-10-08.txt`
(tracked). The forward maps live in `_scripts/convolution-forward-map.R` and
are sourced rather than duplicated. Design reasoning in
`claude/ipm-decision.md`.

Work in **absolute** developmental age rather than age modulo the cycle, and
the model's structure collapses:

- **Transport** is a pure-birth process. A parasite's absolute stage after
  time `t` is its starting stage plus Poisson(`lambda * t`), with
  `lambda = n_c / cycle_length`. No wrap, no boundary condition.
- **Growth** is a weight, not a flux: a parasite at absolute stage `j` has
  divided `d = floor((j-1)/n_c)` times, so it carries `R^d`.
- **Sequestration** is a weight too, because circulating status is a function
  of position within the cycle and **resets at division** — the ODE sends both
  `N[n_c]` and `S[n_c]` into `N[1]`.

So the whole trajectory is a convolution evaluated once per observation time.

Cells below are the maximum over the 7 observation times of
|convolution − `mat_exp_series`| / `mat_exp_series`, at `cycle_length` 45,
`b_shape` 400, `R` 8, `mu` 0; and seconds for one 7-point trajectory, median
of 5 runs.

| `n_c` | max rel err | `mat_exp_series` | convolution | speedup |
|---|---|---|---|---|
| 96 | 4.1e−12 | 0.015 s | 0.006 s | 2x |
| 192 | 1.0e−12 | 0.154 s | 0.009 s | 14x |
| 384 | 8.3e−13 | 1.179 s | 0.028 s | 38x |

The agreement is the same order as the package's own `matrix_exp`
cross-check. This is a **reimplementation from the ODE's structure, not a
refactor**, so it is a second independent check of the forward map. On a whole
unit fit the gain is larger still — **12 s against 1777 s at `n_c` = 384**,
148x, because the matrix build dominates at high `n_c` — and it reproduces
SLURM 29684's maximised log-likelihoods at `n_c` 96/192/384 to **1e−6**.

**Scope, added 2026-10-09.** Every speedup in this section is against
`mat_exp_series`, and it is real **for the ML screens**, which is where the
convolution is still used (`_scripts/convolution-forward-map.R`). It does NOT
carry over to the fitted model, which calls `ew_poly_eval` instead; there the
convolution is 5x slower. See the later section, "`conv_series` in the fitted
model: correct, and slower".

**Two subtleties, both found by validating rather than by reading the source,
and either of which a fresh implementation would plausibly get wrong in
silence.** The chain applies the sequestration hazard with a **one-stage lag**
— the transition from stage `k−1` to `k` uses `q[k−1]`, the O(1/`n_c`) delay
the Stan source documents — so the circulating fraction is `G[k−1]` and not
`y[k]`; using `y[k]` costs 12% at the first observation. And parasites in
their **first cycle** have not been reset, so their weight depends on where
they started; it is separable, so it costs one extra convolution. My first two
weightings were both wrong and only the third reached 1e−12.

**What this changes.** The speedup is the *same model*, so it needs no rewrite
and invalidates no fit. Cost is therefore no longer a reason to replace the
age structure, which leaves only the decoupling argument.

### A continuous kernel is not a reparameterisation of the chain

Same script. Cells are the maximum over the 7 times of
|log10(IPM) − log10(chain)|, in log10 units — the scale the likelihood works
on — at mesh `M` = `n_c` with the kernel's variance matched to the chain's.
For scale, the residual sd of these ML fits is about **0.48** log10 units.

| `n_c` | gaussian kernel | gamma kernel |
|---|---|---|
| 96 | 0.0135 | 0.0120 |
| 192 | 0.0331 | 0.0310 |
| 384 | 0.0623 | 0.0595 |

The chain's stage at time `t` is exactly **Poisson, a lattice distribution**,
and any continuous kernel differs from it in the tails.

**The gap grows with `n_c`, and skew is not the cause.** A gamma kernel —
`Gamma(shape = n_eff*t/cl, scale = cl/n_eff)`, which is the chain with
*continuous* `n_c` — preserves the right skew exactly and lands within 0.003
of a gaussian. The cause is the **troughs**: sequestration hides ~60% of the
population, so the observable spans four orders of magnitude across the cycle
(trough/peak = 7e−6 at `n_c` = 384), and at a trough the value is set by the
**tail** of the age distribution. At `n_c` = 384 the entire 0.0595 sits at
**one** time, t = 72 h; the other six agree to 0.006 or better.

Troughs are also where **low-end censoring** is an open question, so this is
the one place where the kernel choice and a known data issue coincide. Any IPM
fit must be compared with the chain **at the troughs**, not on an average.

### The mesh and the dispersion rate do separate

Cells are the maximum over the 7 times of |log10 difference| from the chain at
`n_c` = 384, the dispersion the data prefer.

| forward map | difference |
|---|---|
| chain at `n_c` = 96 — mesh and rate locked together | **1.589** |
| gamma IPM, mesh M = 96, `n_eff` = 384 | 0.064 |
| gamma IPM, mesh M = 192, `n_eff` = 384 | 0.061 |

A factor of 25. A coarse mesh with the fine dispersion dialled in is close to
the fine chain; the coarse chain is not. That is the design argument's one
empirical claim, and it holds.

### SLURM 30576: the profiles are not readable, and why

`_scripts/nc-profile-fast.R`, output `_data/nc-profile-fast-2026-10-08.txt`
(tracked). All 14 tasks COMPLETED, 17–38 min each, 392 fits, 393.5
CPU-minutes. **Every unit's built-in regression check passed at 1e−11 or
better** against SLURM 29684's saved log-likelihoods, so the convolution
forward map is sound and this is not a forward-map problem.

**The profiles are rougher than the rule that reads them.** A profile
likelihood in a smooth parameter is smooth, so deviation from a smooth fit is
a lower bound on the optimiser's error. Cells are the maximum over rungs of
|pooled `ll` − loess fit in log(knot)|, in log-likelihood units, against the
**2-unit** currency the pre-registered rule is written in.

| profile | rungs | max deviation | sd |
|---|---|---|---|
| exact chain | 9 | 2.39 | 1.48 |
| gamma IPM, mesh fixed at 192 | 16 | **7.17** | 3.66 |

The reader now measures this first and returns **NO VERDICT** above 2 units.
Both profiles trip it. **No conclusion about the dispersion is drawn from this
run.**

**Three causes, only one of them noise.**

1. **A bound in the screen, not noise.** `b_shape` hit the 5000 cap in 13–14
   of 14 units at every rung with `n_eff` ≤ 157, and in 2 of 14 up to 382.
   Those rungs report a **lower bound** on `ll`, not a maximum. The finding
   behind it is real and worth keeping: **at coarse dispersion the fit wants
   more initial synchrony than the screen allows.** It does not threaten the
   location of the optimum, which sits ~100 units above that arm in the
   bound-free region.
2. **Optimiser noise, about 2.3 units.** An interior dip at `n_eff` 691.7 and
   930.4 (first differences −1.30, −1.01) that recovers by +5.01 at 1251.4,
   with no unit at the bound.
3. **One unit's optimiser failure, worth 11.29 units.** The pooled profile
   dropped 11.10 units at the finest rung, `n_eff` = 4096, which looked like a
   turnover. `_scripts/profile-noise-check.R` refitted that rung with eight
   starts instead of two: **DSM265|1800 alone gained +11.29**, accounting for
   the entire pooled drop.

**A correction, and the reason it is instructive.** The mesh-convergence check
refitted `n_eff` = 4096 at a mesh twice as fine and shifted it by only 0.50,
which reads as confirmation that the drop was real rather than a
discretisation artefact. It is not. **Both meshes ran the same Nelder-Mead
harness from the same two starts**, so both inherited the same failure.
Agreement between two instances of one optimiser is not independent
confirmation of anything. Recorded in `claude/gotchas.md`.

**What the run does establish**, none of it about the dispersion:

- The convolution harness reproduces `mat_exp_series` through a full
  optimisation, not merely on a single trajectory: 1e−11 or better on all 14
  units at `n_c` 96, 192 and 384.
- The screen's `b_shape` cap of 5000 binds at coarse dispersion.
- Two starts are not enough at fine rungs, where the likelihood surface is
  harder. The cost of eight is affordable now and was not before.

**A bug of mine, fixed.** `NE_CHECK` in `nc-profile-fast.R` was not drawn from
`NE_IPM`, so two of three mesh comparisons paired against nothing and the
reader crashed on `NA`. Only the comparison at `n_eff` = 4096 was valid — and
that is the one the correction above shows was misleading anyway.

### The production ladder converged on a reseed: 41.20 h at `n_c` = 192

SLURM 30525, entry 39 (`np_bs400_nc192`), `WOCKFIT_SEED=20261008`,
`WOCKFIT_SUFFIX=-seed2`, 2026-10-08, 24.2 h. **Max R-hat 1.0432, inside the
1.05 gate — PASS.** `lp__` means per chain are −834.7, −828.3, −836.5, −830.1,
a spread of **8.3** against 29635's ~96, so the stuck chain is gone and
reseeding was the right diagnosis. Minimum `n_eff` 118 over 1323 monitored
quantities.

Cells: posterior mean of `cycle_length` in hours for each of the 13 trials
(`grp_cl`), `n_c` = 192, `b_shape` pinned at 400, `log10_total0` prior sd 1.

| statistic over the 13 trials | value |
|---|---|
| **mean** | **41.203 h** |
| range | 40.762 to 41.982 |
| sd across trials | 0.412 |
| worst per-trial R-hat | 1.033 |

**Caveats that travel with this number.** 233 of 4000 post-warmup draws were
divergent (**5.8%**), above the 4.0% that was previously the worst in the
project, so this is a mean over an imperfectly explored posterior. Treedepth
saturated in only 2% of transitions with a maximum of 10 — which contradicts
the 46–61% recorded from 29635 and means the tuned retry
(`wockner-fit-nc-bs400-retry.sh`) is now even less justified than it was.
**Superseded 2026-10-10:** that inferred from `n_c` = 192 to 384; entry 40's
reseed (30829) saturated in 34.0% of transitions. See "Entry 40 failed again".

**What it does not answer.** The question this run was for — does the `n_c`
effect survive a pinned `b_shape`? — needs **both** rungs, and entry 40
(`n_c` = 384) failed in 29635 and has not been reseeded. One converged rung is
not a ladder. *(2026-10-10: the reseed, 30829, also failed; see "Entry 40
failed again".)*

### The eight-start profile: both profiles SATURATE

SLURM 30641 plus 30823 (six tasks re-run after a check of mine failed them for
improving). `_scripts/nc-profile-fast.R`, read with
`_scripts/nc-profile-fast-read.R`, output
`_data/nc-profile-fast-2026-10-09.txt`. 392 fits, 1524.5 CPU-minutes.

**What the extra six starts bought.** Cells are the sum over the 14 units of
(eight-start `ll` − two-start `ll`) at that rung, which can only be ≥ 0.

| rung | pooled gain | worst single unit |
|---|---|---|
| gamma IPM, `n_eff` 4096 | 11.94 | 11.29 |
| chain, `n_c` 768 | 4.84 | 3.69 |
| gamma IPM, `n_eff` 930 | 4.65 | 3.49 |
| gamma IPM, `n_eff` 692 | 2.55 | 1.16 |
| chain, `n_c` 1024 | 1.79 | 1.32 |

**46.2 log-likelihood units in total, 5 of 26 rungs gaining more than 2.**
Concentrated, not uniform.

**The verdicts.** Both use the rule pre-registered in
`nc-dispersion-profile-read.R` before any of this data existed.

| profile | best | 2-unit interval | top-rung gain | unimodality violation | verdict |
|---|---|---|---|---|---|
| exact chain, 9 rungs 64–1024 | 1024 | {512, 1024} | +1.30 | **0.00** | SATURATES |
| gamma IPM, 16 rungs, mesh fixed at 192 | 2264 | {1683, 4096} | +0.69 | 0.69 | SATURATES |

**SATURATES means the data put an upper bound on dispersion and no lower
bound — they do not exclude zero.** An IPM would return `sigma_d` pressed
against zero with an interval touching it: a boundary estimate, not a rate.
That **argues against building one**, which is the opposite of what the
structural argument alone suggests.

The mesh is adequate: refitting three rungs at mesh 384 shifts the pooled `ll`
by at most **0.89** units, inside the 2-unit currency.

**`cycle_length` across the 2-unit interval**, which is the honest uncertainty
from this assumption alone: **40.93 to 41.15 h (spread 0.22)** for the chain
and 41.07 to 41.64 (spread 0.57) for the gamma IPM. Compare the **3.20 h**
span across the whole original ladder: once `n_c` ≥ 384 the estimate is
stable, and the large span came from rungs now known to be wrong.

### Why nothing can pin the dispersion: the total spread is what the data see

This is the result that ties the thread together. Cells are the fitted
stage-distribution spread in **cycles** at the last observation (k = 4.8),
pooled over the 14 units: `sd_init` from the fitted `b_shape`, `sd_acc` =
√(4.8/rung) from the rung, and `sd_tot` their quadrature sum, since the two
are independent. Rungs where `b_shape` hit the 5000 cap are excluded.

| profile | `sd_acc` varies by | `sd_tot` varies by |
|---|---|---|
| exact chain | **2.0×** | **12.7%** of its mean (0.1280–0.1450) |
| gamma IPM | **4.4×** | 23.8% of its mean (0.1199–0.1508) |

**The fit holds the total spread almost fixed and trades initial against
accumulated.** `b_shape` falls monotonically as the rung rises in **14 of 14
units** — Spearman correlation of log(`b_shape`) with log(`n_c`) is
**−1.00**, median over units.

That single fact explains the whole thread:

- **why the decay law was not learnable** (29684): if the spread at the end of
  the window is nearly fixed regardless of the rung, its *growth law* is
  barely constrained;
- **why the `n_c` profile saturates**: any rung fits, because `b_shape`
  compensates;
- **why an IPM's `sigma_d` would sit at a boundary**: the data constrain the
  sum, not the accumulation term;
- **and why `b_shape` is unidentified**: observations begin 1.6 cycles in, so
  `b_shape` and the accumulation rate enter only through their sum.

At the best rungs the split is roughly 0.11 cycles initial against 0.05–0.08
accumulated — **the observed desynchronisation is mostly inherited from t = 0,
not acquired during the observation window.** Note the free `b_shape` here
settles near **9–15**, against the production pin of **400**, whose initial sd
is six times smaller; the ML screen has no priors and no hierarchy, so this is
a flag rather than a contradiction, but it is a flag.

### The two-start `mat_exp_series` path disagreed, and is explained

`_scripts/nc-dispersion-profile-read.R` on the `mat_exp_series` runs (29684,
30524, 30527; seven rungs, two starts) returns **TURNS OVER** at `n_c` = 512,
contradicting the eight-start SATURATES. The disagreement is entirely
optimiser quality. Cells are pooled `ll` over the 14 units.

| `n_c` | `mat_exp_series`, 2 starts | convolution, 8 starts | difference |
|---|---|---|---|
| 96 | −856.130 | −856.111 | +0.018 |
| 192 | −783.707 | −783.478 | +0.230 |
| 384 | −773.351 | −772.368 | +0.983 |
| 512 | −771.824 | −771.145 | +0.679 |
| 768 | −774.639 | −770.535 | **+4.104** |

Every difference is ≥ 0, as it must be when the forward maps agree to 1e−11
and only the start count differs. The two-start path is **4.10 units short at
`n_c` = 768**, which turns its 512 → 768 step from **+0.61 into −2.81** and
manufactures the turnover. **Believe the eight-start result**, not because it
is newer but because more starts can only raise a maximum.

Separately, `_scripts/nc-768-read.R` on the same two-start data returns
PLATEAU (384 → 768 = −1.3 summed, 8/14 units positive), which agrees with
SATURATES. The two readers differ only because one includes `n_c` = 512 and
the other does not.

### `conv_series` in the fitted model: correct, and slower

`_scripts/use-conv-switch-check.R`, output
`_data/use-conv-switch-check-2026-10-09.txt`. The package gained a data switch
`use_conv` that selects the forward map inside the likelihood: 0 is the
Erlang-window polynomial series the project has always used, 1 is
`conv_series()`.

**Equivalence holds.** Cells are the log posterior density over all 1130
observations at identical unconstrained parameter values, and the maximum
relative difference in its gradient, at five random points.

| `n_c` | worst `log_prob` rel. diff | worst gradient rel. diff |
|---|---|---|
| 96 | 1.29e−14 | 1.70e−13 |
| 192 | 6.42e−14 | 1.07e−13 |

Two independently written forward maps agreeing to 1e−13 **inside the fitted
model, with gradients**, is a stronger check on both than either had alone.

**But it is slower, and the speedup claimed for it was measured against the
wrong baseline.** The likelihood calls `ew_poly_eval`; `mat_exp_series` appears
only in generated quantities as a verification path. Cells are median seconds
for one `grad_log_prob` over all 1130 observations, 20 replicates.

| `n_c` | `fft_M` | Erlang-window | `conv_series` | ratio |
|---|---|---|---|---|
| 96 | 1024 | 0.0030 | 0.0160 | 0.19 |
| 192 | 2048 | 0.0050 | 0.0260 | 0.19 |
| 384 | 4096 | 0.0090 | 0.0420 | 0.21 |
| 768 | 8192 | 0.0260 | 0.0735 | 0.35 |

The ratio improves with `n_c` — the Erlang-window series is roughly linear in
`n_c` (8.7× over an 8-fold rise) while the convolution is sublinear (4.6×) —
but the crossover is somewhere past `n_c` ≈ 17,000 and so of no practical
interest. **`conv_series` does not speed up a production fit at any `n_c` this
project will use.**

Why it loses here despite being 394× faster than `mat_exp_series`: the model
calls it once per trajectory combo with a handful of times each, and each call
rebuilds its tilt, twiddle and weight vectors — several O(M) loops — which
never amortise. The function-level benchmark spread that setup over seven
times in a single call.

### Correction: an `n_c` = 768 production fit was never ~540 h

An earlier note put it there by extrapolating `mat_exp_series`'s cubic cost.
That is the wrong function. Real production fits, from `sacct`:

| job | `n_c` | elapsed |
|---|---|---|
| 29633_37 | 192 | 5:47:02 |
| 29633_38 | 384 | 15:58:47 |
| 29635_39 | 192 | 8:20:35 |
| 29635_40 | 384 | 24:34:15 |

About **2.9× per doubling** of `n_c`, so `n_c` = 768 is on the order of **3
days**, not 540 h. And the per-gradient table above shows the forward map is
roughly linear, so most of that 2.9× is the sampler's leapfrog count rising,
not the trajectory cost (*contradicted 2026-10-18 from saved fits: under
load most of it is cost per gradient; see "Where the simulation study's
time goes"*). Seed-to-seed variance is large as well — 30525 reran
29635_39's exact configuration and took 24.2 h against 8.3 h.

**What this changes.** `n_c` = 768 was never blocked by the forward map, so the
speedup argument for porting the convolution into the fitted model does not
exist. The port is worth keeping as a **second, independent forward map** that
the switch can check against, and `conv_series` remains 394× faster than
`mat_exp_series` for the verification path and the ML screens — which is where
that comparison was always valid.

### `conv_series` loses accuracy as `n_c` rises, and `mat_exp_series` does not

`_scripts/high-nc-accuracy.R`, output `_data/high-nc-accuracy-2026-10-09.txt`.

The scaling run showed the two forward maps inside the fitted model agreeing to
5e−15 on `log_prob` at `n_c` = 96 but only 8.3e−10 at 6144. Something loses
digits. Cells below are the maximum over the 7 observation times of
|`conv_series` − `mat_exp_series`| / |`mat_exp_series`| at `cycle_length` 45,
`b_shape` 400, `R` 8, `mu` 0.

| `n_c` | `fft_M` | difference |
|---|---|---|
| 192 | 2048 | 6.1e−13 |
| 384 | 4096 | 3.9e−12 |
| 768 | 8192 | 5.1e−10 |
| 1536 | 16384 | 1.2e−9 |

**The first guess was that `mat_exp_series` was the unreliable one**, since at
`n_c` = 1536 it exponentiates a 3072 x 3072 matrix and then multiplies by it 18
times, and because the project's own `max_rel_diff` (Erlang-window against
`mat_exp_series`) is recorded as growing with `n_c` — 8e−13, 1.4e−12, 2.8e−12
at 96/192/384 — which is the same magnitude as the column above. Two
independent maps each differing from a third by the same growing amount does
point at the third.

**It is wrong.** The exact trajectory cannot depend on the step size, so any
`dt` dependence in `mat_exp_series` is its own error. The observation times
divide by both 12 and 24, which halves the step count and changes the
exponentiated matrix as well.

| `n_c` | `mat_exp_series`, dt 12 vs dt 24 |
|---|---|
| 192 | 2.9e−16 |
| 384 | 4.0e−16 |
| 768 | 3.3e−16 |

**Machine precision, and flat in `n_c`.** `mat_exp_series` is stable, so
`conv_series` is what drifts, and the project's existing reading of
`max_rel_diff` — that the growth reflects the series, not the reference —
stands.

**Why the convolution degrades.** Its error is an FFT round-off floor of about
eps x max|u| in ABSOLUTE terms, while the answer at a trough is a small sum of
small positive terms. As `n_c` rises the age distribution narrows and the
troughs deepen — trough/peak is already 7e−6 at `n_c` = 384 — so the same
absolute floor becomes a larger relative error exactly where the observable is
smallest. `mat_exp_series` propagates the state vector directly with no global
transform, so its small entries keep their relative accuracy. This is the third
time in this session that the troughs have been where the numerics break.

**Correction to the claim made when `conv_series` was committed.** It was
validated over 448 parameter sets with `n_c` in {96, 192, 384} and passed at
1.27e−11 worst, and was described as an exact alternative meeting the
project's 1e−12 bar. **That holds only for `n_c` <= 384.** At 768 it is 5e−10
and at 1536 1.2e−9. Nothing measured is anywhere near affecting a fit — 1e−9
relative on a log-density of ~1e5 is 1e−4 in absolute units — but the function
should not be described as exact outside the range it was tested in.

### The convolution was added, measured, and removed

`conv_series()` entered the package on 2026-10-09 (`815f3a0`) and left it the
same day (`bba580f`). The package is byte-identical to `8dde0c1` either side.
This section is the record of why, because the measurements are worth keeping
even though the code is not.

**What it was.** The exact chain written as a convolution in absolute
developmental age, so transport is a pure-birth process, growth is the weight
`R^divisions`, and sequestration is a weight too. Validated against
`mat_exp_series` over 448 parameter sets at `n_c` in {96, 192, 384}: median
1.85e−13, worst 1.27e−11. Gradients verified against `mat_exp_series` to
2.2e−12 relative and against central finite differences to 1.2e−7.

**Why it was proposed, and why that reason was wrong.** It is **394x** faster
than `mat_exp_series` at `n_c` = 384, and that was used to argue `n_c` = 768
production fits would become affordable. The likelihood never calls
`mat_exp_series`; it calls `ew_poly_eval`, and `mat_exp_series` appears only
behind `run_check`. Measured through `grad_log_prob` on all 1130 observations,
the convolution is **slower**:

| `n_c` | Erlang-window | `conv_series` | ratio |
|---|---|---|---|
| 96 | 0.0030 | 0.0155 | 0.19 |
| 384 | 0.0090 | 0.0420 | 0.21 |
| 768 | 0.0250 | 0.0720 | 0.35 |
| 6144 | 0.5360 | 0.6160 | 0.87 |

The gap closes — the series is `n_c^1.26` and the convolution `n_c^0.89` — but
the crossover is near `n_c` ~ 14,000.

**And it is less accurate exactly where it would have had to pay off**, 5.1e−10
at `n_c` = 768 against a `mat_exp_series` that is itself stable to 3e−16 across
step sizes. An FFT convolution carries an absolute error floor while the
observable at a trough is a small sum of small positive terms.

**What was left was a cross-check** at `n_c` <= 384, duplicating a role
`mat_exp_series` already fills more accurately, against a cost of ~130 lines of
Stan plus a `use_conv` switch threaded through four model files and
`archer_stan_data()`. Removed on that basis.

**What survives, and is the useful part.** Two independently written forward
maps were shown to agree to **6.4e−14 on `log_prob` and 1.7e−13 on its
gradient**, on the real data inside the fitted model. That is a stronger
statement about the Erlang-window series than existed before, and it does not
depend on the convolution still being present. `mat_exp_series` was also shown
stable to 3e−16 across step sizes, which had not been established.

The scripts behind every number here are in `_scripts/` and need a `plasmofit`
built from `05c9c1f`; their outputs in `_data/` are tracked. The R-side
convolution in `_scripts/convolution-forward-map.R` is untouched and still
drives the ML screens — it depends only on `make_y_vals()`, `beta_starts()`
and `generate_starts()`, which all remain.

### Entry 40 failed again on a reseed, and not by one stuck chain

SLURM 30829, entry 40 (`np_bs400_nc384`), `WOCKFIT_SEED=20261009`,
`WOCKFIT_SUFFIX=-seed2`, 2026-10-09/10, 20:21:41. Read with
`_scripts/nc-bs400-ladder-read.R`, output
`_data/nc-bs400-ladder-read-2026-10-10.txt`, which reads entry 39's reseed
(30525) alongside it. **Max R-hat 7.744 — FAIL. It is not a posterior and no
number from it is reported.**

Cells: sampler health of each reseeded fit, over 4 chains × 1000 post-warmup
draws. `lp__` is the per-chain mean; R-hat is the max over 1323 monitored
quantities, excluding the 15 that are NA because `b_shape` is data.

| fit | `lp__` by chain | spread | max R-hat | divergent | treedepth at 10 | min `n_eff` |
|---|---|---|---|---|---|---|
| 30525, `n_c` 192 | −834.7, −828.3, −836.5, −830.1 | 8.3 | 1.043 PASS | 5.8% | 2.0% | 118 |
| 30829, `n_c` 384 | −895.5, −973.1, −1065.3, −954.2 | **169.8** | **7.744 FAIL** | 4.9% | **34.0%** | 2 |

**The failure mode changed.** 29635_40 had three chains within 32 `lp__`
units and one 70 below the best of them; here **all four chains sit at different levels**,
spread 169.8. That is a general failure to mix, not one stuck chain, so the
rule "if a chain sticks again, report multimodality" does not apply as
written, and a third reseed is not the fix either: reseeding addresses a stuck
chain, and none of the four is the reference mode. Worst R-hats are
`cycle_length[13]` (MMV048_PartB, 7.74) and `log_lik` entries near 6, so the
saved LOO (elpd −1014.5) is also unusable.

**A correction this forces.** The notes said the tuned retry (entries 41-42,
`max_treedepth` 12, `adapt_delta` 0.95) was "less justified" because 30525
saturated treedepth in only 2% of transitions. That inferred from the
`n_c` = 192 config to the `n_c` = 384 one. At 384 saturation is **34.0%**, so
the 2% figure says nothing about this config, and the treedepth argument for
the retry stands. Its cost argument also stands: at 34% saturation, raising
the cap to 12 could cost 2.5-5x per transition against a 20.4 h baseline,
which brackets the 3-day walltime.

**A design question it sharpens, not a result.** The `b_shape` = 400 pin was
chosen on a ladder run at `n_c` = 96 (`np_bs400_data`). Since 2026-10-09 it is
known that `b_shape` and `n_c` trade off — fitted `b_shape` falls as the rung
rises in 14 of 14 units — and the free ML screen puts `b_shape` near 9-15 at
the best rungs. At `n_c` = 384 the accumulated spread is smallest, so a pin
holding the initial spread tight is furthest from what the data want there.
That is consistent with the fit getting harder as `n_c` rises (192 converged
on a reseed, 384 failed twice), but it is a hypothesis: nothing here tests it.

**Display only, not evidence.** Every chain's mean over trials of
`cycle_length` at 384 is 38.72-39.28 h, against 41.15-41.25 h for every chain
at 192, and 12 of 13 trials move down. Chains that have not mixed can share a
bias from common initialisation and adaptation, so agreement among them does
not count, and the size of the drop (−2.19 h mean over trials) is not
comparable with the forward-map prediction (−0.72 to −1.21 h) until a
converged fit exists. The question the ladder exists to answer is **still
open**.

**Follow-up running: SLURM 30830** (2026-10-10), the tuned retry (entry 42) and
a `b_shape` ladder at `n_c` = 384 (entries 43-48); rungs and prediction are
recorded in `_scripts/wockner-fit.R` above the configs.

### The `b_shape` ladder at `n_c` = 384: only the low pin and the free rung converge

SLURM 30830 entries 43-48 (default sampler settings) and 30842 entry 54 (the
free rung at `adapt_delta` 0.95, `max_treedepth` 12), all COMPLETED
2026-10-11/13. Read with `_scripts/nc384-ladder-read.R`, output
`_data/nc384-ladder-read-2026-10-13.txt`. **Partial**: entry 42 (400, tuned)
and 49-53 (pinned rungs, tuned) were still running when this was read.

Cells: per-chain posterior mean of `lp__` (4 chains × 1000 post-warmup draws)
and its spread; max R-hat over monitored quantities, excluding the NA R-hats
of a pinned `b_shape`; treedepth-at-cap as % of 4000 post-warmup transitions.

| rung | settings | `lp__` by chain | spread | max R-hat | treedepth at cap |
|---|---|---|---|---|---|
| **15** | default | −844.6, −846.5, −848.4, −848.8 | 4.3 | **1.033 PASS** | 0.1% |
| 50 | default | −847.5, −874.7, −919.6, −859.3 | 72.1 | 5.98 FAIL | 19.4% |
| 100 | default | −880.6, −892.7, −948.4, −913.9 | 67.9 | 7.89 FAIL | 49.2% |
| 250 | default | −889.1, −908.7, −908.8, −956.9 | 67.8 | 7.90 FAIL | 84.9% |
| 400 (30829) | default | −895.5, −973.1, −1065.3, −954.2 | 169.8 | 7.74 FAIL | 34.0% |
| 600 | default | −894.1, −939.4, −952.2, −923.6 | 58.1 | 8.19 FAIL | 62.2% |
| free | default | −877.8, −882.9, −877.5, −883.8 | 6.4 | 1.067 FAIL | 0.1% |
| **free** | tuned | −880.1, −880.0, −884.7, −881.5 | 4.7 | **1.024 PASS** | 0.1% |

**Against the prediction recorded in `wockner-fit.R`.** Its first branch —
lower rungs converge under the settings that failed at 400 — holds only at
the bottom: 15 converges, 50 does not. Every pin from 50 up fails the same
way, with all four chains apart and `cycle_length[13]` (MMV048_PartB) the
worst R-hat in each, and treedepth saturation climbs with the pin from 0.1%
to 84.9% through 250. Its second branch — the elpd plateau sits below 400 —
**cannot be read**: no pin above 15 has converged, so there is no ladder to
plateau. Whether the tuned rungs (49-53) change that is open.

**Estimated, `b_shape` goes where the prior-free screen put it.** Posterior
mean over the 14 `grp_init` units **12.22** (median 11.39, range 5.86-20.10)
in the converged free rung, against 9-15 from the ML screen at `n_c` >= 384.
The non-converged default free rung agrees (12.18), so this is not an
artefact of the tuning.

**Pinning at 15 gains nothing over estimating.** Paired observation-level
PSIS-LOO over the same 1130 observations, pinned 15 minus free (tuned):
**−0.49 (se 4.06)**, positive meaning the pin predicts better. At `n_c` = 96
fixing beat estimating by +28 to +36 elpd, but that gain came from pins well
**above** the free estimate (50-600 against a free 14.4); at 384 the pin that
converges sits on the free estimate, so a tie is what both readings expect,
and the comparison that would test the 2026-10-01 decision at 384 — a high
pin against free — has no converged high pin yet.

Cells: hours. Posterior mean (and posterior sd) of the per-draw mean of
`cycle_length` over the 13 trials (`grp_cl`), with the range of the 13
per-trial posterior means. Same data in both fits, so the difference is a
model-assumption effect, not a sampling comparison.

| rung | mean over trials (sd) | per-trial range |
|---|---|---|
| 15, default | 41.336 (0.403) | 40.00-43.02 |
| free, tuned | 41.815 (0.576) | 39.39-45.60 |

**Spread across the two converged rungs: 0.48 h.** Most of it sits in four
trials: OZ439 (+3.42 h), MMV048_PartB (+3.31), ACT451840 (+1.78), and DSMOZ_2
(+1.60), free minus pinned. `_scripts/nc384-bshape-vs-cl.R` (output
`_data/nc384-bshape-vs-cl-2026-10-13.txt`) checks whether that tracks how far
each unit's free `b_shape` sits from 15. **Partly.** The two largest shifts
are the two lowest free values (MMV048_PartB 5.86, OZ439 7.87), and the four
largest are all at 10.5 or below; but DSM265, Mefloquine, and one SJ733IBSMCS
unit sit at 10.1-10.6 and shift under 0.7 h. Spearman correlation of
|log(`b_free`/15)| with |shift| over the 14 units is **0.60**. So the spread
is driven by the units whose data want less synchrony than the pin, but not
by that alone.

**For context only**, not a ladder: 41.20 h at `n_c` 192 with `b_shape` 400
(30525), and 40.93-41.15 h from the ML profile at `n_c` >= 384. All four
numbers are means over trials and lie within 0.9 h of each other, but they
differ in `n_c`, pin, priors, and hierarchy, so the agreement is not a
sensitivity analysis of any one choice.

**Cost came in low again.** These were sized at ~20 h from entry 40's
reseed; they took 38.5 h (15) to 71.8 h (250). The tuned runs are on track to
exceed their 7-day walltime — see `handoff.md`.

### Where the time goes at `n_c` = 384: the node, more than the model

`_scripts/nc384-cost-decompose.R`, output
`_data/nc384-cost-decompose-2026-10-13.txt`. Cost per chain is (time per
gradient) × (leapfrog steps), and both factors were read from the saved fits.

Cells: per fit, summed over 4 chains. `ms/grad` is total chain time divided
by total leapfrog steps (warmup and sampling), in milliseconds; leapfrog is in
millions of steps; hours is the longest chain. "Ours beside it" is how many
other tasks of ours shared the node, from `sacct`.

| fit | ours beside it | leapfrog (M) | ms/grad | hours |
|---|---|---|---|---|
| 30525, `n_c` 192, pin 400 | ~30 single-CPU tasks, then none | 2.10 | 45.0 | 6.7 |
| 30829, `n_c` 384, pin 400 | **none** | 3.05 | **88.6** | 20.4 |
| 43, pin 15 | 12 | 1.47 | 344.8 | 38.5 |
| 44-47, pins 50-600 | 12, falling | 2.52-3.91 | 263-290 | 55.0-71.8 |
| 48, free | 12, falling | 1.95 | 337.6 | 46.3 |
| 54, free, tuned | 12, then 5 | 6.52 | 130.3 | 62.8 |

**The same model at the same `n_c` ran at 89 to 345 ms per gradient**, a
3.9x range that tracks how many of our own tasks were running beside it, not
anything in the model. Pin 15 needed the fewest gradients of any fit and was
still slow, because all of its life was spent at peak load. Leapfrog counts
vary 4.4x across fits (1.47 M to 6.52 M) and are the geometry term; the
tuned settings tripled them for the free rung (1.95 M to 6.52 M).

**How the node gives out CPUs** (checked 2026-10-13 on a running chain):

- `cbsugreischar` is 2 × 64-core AMD EPYC 7702 with 2 hardware threads per
  core, so **256 logical CPUs are 128 physical cores**. A task with
  `--cpus-per-task=4` got `0-1,128-129`: **2 physical cores**, each with its
  hyperthread sibling. Its 4 chains share 2 cores.
- **`threads_per_chain = 1` does not mean one thread.** Every chain process
  ran 4 threads, each with ~57-66 thousand CPU-seconds of user time over
  75 h, so `reduce_sum` was splitting each gradient across 4 TBB threads.
  Together they got about one logical CPU's worth: 16 threads on 4 logical
  CPUs per task, ~12% of time in the kernel, and ~250 million forced context
  switches per thread.
- So the comment in `wockner-fit.R` that within-chain threading "measured at
  roughly 1.0x" was measured with threading already on and already
  oversubscribed, almost certainly at `n_c` = 96. It does not establish that
  threading cannot help at 384.

**Why co-running tasks slow each other 3-4x is not established.** Physical
core sharing cannot explain it: each task's cores were its own. Candidates,
none tested: shared L3 cache (16 MB per 4-core complex, so two tasks share
one), memory bandwidth, and clock speed falling as more cores are busy.
*(Answered by the benchmark below: mainly the shared L3 cache.)*

### Thread-layout benchmark: one chain per L3 cache group is ~5x faster

SLURM 30843-30853, 2026-10-13. `_scripts/thread-bench.R` times 300
`grad_log_prob` calls at saved posterior draws of entry 43 (`np_bs15_nc384`)
in one process per chain; `_scripts/thread-bench.sh` launches four (or 16)
at once and pins each with `taskset`. Read with
`_scripts/thread-bench-read.R`, output
`_data/thread-bench-read-2026-10-13.txt`. Layouts ran one at a time; entry
42 ran throughout on cores 0-1. Every layout gives identical `log_prob` at a
given draw, so the arithmetic does not change.

On this node physical cores 4k..4k+3 share one 16 MB L3 cache ("L3 group").

Cells: per layout, mean (range) over its chains of wall milliseconds per
gradient, lower is faster; throughput is total gradients per second divided
by the physical cores the task held, higher is better.

| layout | CPUs | chains, threads each | ms per gradient | throughput per core |
|---|---|---|---|---|
| A — production as it runs now | 4 | 4 × 4, unpinned | 82.9 (82.2-83.3) | 24.1 |
| F — 1 core per chain | 8 | 4 × 1 | 38.0 (31.5-44.6) | 27.1 |
| B — 2 cores + siblings per chain | 16 | 4 × 4 | 28.9 (16.9-33.0) | 18.8 |
| D — as B, unpinned | 16 | 4 × 16 | 46.6 (45.9-47.1) | 10.7 |
| **Cp — 4 cores per chain, no siblings** | 32 | 4 × 4 | **15.9 (13.1-18.8)** | 16.0 |
| C — 4 cores + siblings per chain | 32 | 4 × 8 | 21.9 (19.2-24.5) | 11.5 |
| G — 8 cores + siblings per chain | 64 | 4 × 16 | 19.5 (19.0-20.6) | 6.4 |
| E — 16 chains as in B | 64 | 16 × 4 | 46.6 (24.1-48.7) | 11.1 |

What it shows:

1. **Sharing an L3 group with another busy chain doubles the time.** In B
   the one chain alone in its group took 16.9 ms and the three that shared
   took 32.9-33.0. In E the one chain alone took 24.1 and the fifteen that
   shared took 47.2-48.7. This is the main cause of the 3-4x slowdown when
   our tasks run together.
2. **Hyperthread siblings hurt.** Four cores per chain: 15.9 ms with one
   thread per core (Cp), 21.9 ms with two (C).
3. **Threads within a chain scale well up to 4, then stop.** One thread per
   chain, 31.5-44.6 ms (F); four, 13.1-18.8 (Cp); sixteen, 19.0-20.6 (G).
   The work splits over ~14 trajectory groups, so this ceiling is expected.
4. **The whole node's load adds ~40%.** A chain alone in its L3 group took
   16.9 ms with 4 chains running (B) and 24.1 ms with 16 running (E).
5. **The setting that works is pinning.** The thread pool sizes itself to
   the CPUs a process may use; `STAN_NUM_THREADS=1` and
   `RcppParallel::setThreadOptions(1)` did not change the count (probe
   30843-30845, all four threads active).

**What it implies for a fit**, as arithmetic, not yet a measurement: entry
43 took 1.47 M gradients over 4 chains, so at 13-17 ms per gradient it is
about **1.3-1.7 h** of gradient time against the 38.5 h it took. The tuned
free rung (6.52 M) would be ~7 h against 62.8 h. This assumes a sampler pays
about what `grad_log_prob` from R does per gradient, which a real refit has
to confirm.

**The comment in `wockner-fit.R`** that within-chain threading measured
"roughly 1.0x" is wrong at `n_c` = 384 (and was measured with threading
already on). It cannot be corrected while entry 42 reads the file.

### The pinned driver: 12x faster, and a second run of pin 15 finds a second region for one trial

SLURM 30856 (2026-10-13): entry 43 (`np_bs15_nc384`) refit with
`_scripts/wockner-fit-pinned.sh` — each chain its own process on one whole
L3 group, 4 threads — with the original's seed (20261010). Compared with
the original (30830_43) by `_scripts/pinned-validate.R`, output
`_data/pinned-validate-2026-10-13.txt`, whose pass criteria were written
before the run finished.

Cells: per fit, over 4 chains. Hours = longest chain; gradients in millions;
ms per gradient = total chain time / total gradients.

| fit | hours | gradients (M) | ms per gradient | max R-hat |
|---|---|---|---|---|
| original, default layout | 38.52 | 1.474 | 344.8 | 1.033 PASS |
| pinned | **3.20** | 1.367 | **28.0** | **1.141 FAIL** |

**Speed: 12.0x in wall time, 12.3x per gradient.** More than the ~5x the
benchmark gave against an idle-node production layout, because the original
ran beside 12 other tasks of ours.

**Agreement, excluding the failure below:** per-trial posterior means of
`cycle_length` agree within |z| < 3 in all 13 trials (max 2.59, Mefloquine;
z = difference / root-sum-square of the two MCSEs). Mean over the 13 trials:
41.336 h original, 41.317 h pinned. Observation-level elpd, pinned minus
original: −1.16 (paired se 0.75). Criteria 2 and 3 pass; **criterion 1, the
gate, fails.**

**Why it fails.** Ten of 1323 quantities exceed R-hat 1.05, all for unit 7
(MMV048_PIB). `_scripts/pinned-unit7-modes.R` (output
`_data/pinned-unit7-modes-2026-10-13.txt`): chain 1 agrees with the others
for three quarters of its draws (quarter means 43.08, 43.00, 43.02 h), then
moves to a region about 3 h lower (last-quarter mean **39.88 h**; 5%
quantile of the chain 38.50 against 41.7-41.9 for every other chain of
either fit). `lp__` there is no worse — mean −844.5 for draws below 42.6 h
against −847.0 above — so it is a region of comparable posterior density
that the original's four chains never visited.

**What this means.**

- **The driver is not the cause.** The layout does not change the target:
  `log_prob` at a given draw is identical to 10 decimal places across every
  layout in the benchmark. This is a second run of the same posterior
  finding something the first did not.
- **The original pin-15 result is less secure than it looked.** It passed
  the gate, but a second seed shows its chains were not exploring all of
  MMV048_PIB's posterior. Its 43.0 h for that trial, and so the 41.34 h
  mean over trials, are conditional on that region being negligible, which
  this run does not support.
- This is the phase-multimodality the notes have suspected since 29635 —
  `b_offset[7]` is 0.257 in chain 1 against ~0.20 elsewhere — now seen at a
  low pin, in one trial.

### Seed probe, first read: pin 15 passes the gate in 1 of 5 runs

SLURM 30858 tasks 1-3 (2026-10-13/14): entry 43 (pin 15) with seeds
20261013-15, pinned driver, three at once. Read with
`_scripts/seed-probe-read.R` (definitions fixed before the runs), output
`_data/seed-probe-read-2026-10-14-partial.txt`; the three free-`b_shape`
runs (tasks 4-6) had not finished. The "worst R-hats" section of that output
was added after the first read and is descriptive only.

Cells: one row per pin-15 run (4 chains × 1000 draws each). Max R-hat over
monitored quantities; count of quantities above 1.05; where the failure sits;
per-chain posterior means of that trial's `cycle_length` (hours).

| run | max R-hat | > 1.05 | failing trial | chain means of that trial |
|---|---|---|---|---|
| original, seed 20261010 | 1.033 PASS | 0 | — | — |
| pinned, seed 20261010 | 1.141 FAIL | 10 | MMV048_PIB | 42.24, 43.00, 43.10, 43.06 |
| seed 20261013 | 1.266 FAIL | 59 | MMV048_PartB | 40.51, 42.05, 41.03, 40.06 |
| seed 20261014 | 1.050 FAIL | 1 | Mefloquine (`b_off_vec`) | marginal |
| seed 20261015 | 1.099 FAIL | 51 | EFITA_OZGAM (`log_lik`) | 40.76, 40.20, 40.65, 40.61 |

**Pin 15 at `n_c` = 384 does not reliably converge with 4 chains of 1000
draws: 1 run of 5 passes.** The failures sit in different trials, so this
is not one bad trial but a posterior that four chains explore unevenly.

**The two MMV048 trials each have two regions about 3 h apart.**

- MMV048_PIB: main region ~43.0 h, a second near ~39.9 h at equal `lp__`.
  Chains that visit it (>= 5% of draws below 41.0 h): 3 of 20 pin-15
  chains, in 2 of 5 runs, and 1 of 4 chains of the converged free run.
- MMV048_PartB: ~40.1 h in every pin-15 chain except seed 20261013's chain
  2 (42.05); ~43.3-43.6 h in every chain of the free run. So the two
  rungs sit in different regions for this trial.
- EFITA_OZGAM's failure is different in kind: one chain 0.45 h low at
  `lp__` about 10 units below the rest, a chain in a worse region rather
  than a second region of equal density.

**The gate does not catch everything.** The converged free run passed (max
R-hat 1.024) with one chain spending 14.7% of its draws in MMV048_PIB's low
region. A pass at 4 chains is therefore weaker evidence of a single mode
here than the gate assumes.

**Size of the stake, arithmetic only:** a 3 h ambiguity in one trial moves
the mean over 13 trials by 3/13 = 0.23 h.

**Cost:** 5.2-8.1 h per run with three at once, against 3.2 h for the
validation run alone on the node — the whole-node load effect the benchmark
measured (~40%), plus differing gradient counts.

**Pooled, the five pin-15 runs agree on the headline.**
`_scripts/pin15-pooled.R`, output `_data/pin15-pooled-2026-10-14.txt`,
binds the 20 chains (independent chains on the same target). Over 20
chains max R-hat is **1.039** (worst `cycle_length[13]`, MMV048_PartB) and
min bulk ESS 311. **That pass is not convergence**: more chains dilute the
few that visit a second region, and no chain moves between regions, so the
regions' relative weight is still unread. What it does show:

Cells: hours. Posterior mean over 13 trials of `cycle_length`, per run
(4 chains each) and pooled (20 chains).

| original | pinned | s20261013 | s20261014 | s20261015 | pooled |
|---|---|---|---|---|---|
| 41.336 | 41.317 | 41.412 | 41.318 | 41.291 | **41.335** (sd 0.434) |

**The mean over trials varies by 0.12 h across five runs**, against the
0.23 h a single 3 h trial-level ambiguity could move it. Per trial, the
five run means span under 0.4 h everywhere except MMV048_PartB (0.85 h).
So at pin 15 the trial-level multimodality is real but barely touches the
headline.

**Profile likelihood running** (SLURM 30869, `_scripts/cl-profile.R`):
`cycle_length` profiled prior-free for MMV048_PIB, MMV048_PartB, and
KAE609 (control), with `b_shape` fixed at 15 and free; reading rule fixed
before the run. Read with `_scripts/cl-profile-read.R`.

### The cycle_length hierarchy splits the chains of 55-59, 2026-11-20

`_scripts/sigma-cl-chains.R`, `_data/sigma-cl-chains-2026-11-20.txt`. All of
54-59 are no_pool: 13 per-trial cycle lengths, CENTRED (`center_cl` 1),
logit_cl ~ normal(mu_logit_cl, sigma_logit_cl), mu_logit_cl ~ normal(1.872,
1) (48 h), sigma_logit_cl ~ half-normal(0, 0.5), cycle_length = 35 + 15
inv_logit(logit_cl). Cells: per chain, posterior mean of sigma_logit_cl;
mu_logit_cl as hours; trials whose chain-mean cycle_length is within 0.5 h
of a bound.

| entry | sigma, chains 1-4 | mu (h) | trials at a bound |
|---|---|---|---|
| 54 (passes) | 0.81 0.76 0.76 0.76 | 42.3 42.1 42.1 42.2 | 0 0 0 0 |
| 55 | 1.70 0.24 0.94 0.46 | 43.6 41.2 42.4 41.0 | 3 0 0 0 |
| 56 | 0.24 1.31 1.33 0.24 | 41.6 42.3 42.4 41.6 | 0 1 2 0 |
| 57 | 0.24 0.24 1.26 1.35 | 41.3 41.3 42.1 41.4 | 0 0 1 1 |
| 58 | 1.48 2.08 1.44 1.99 | 44.6 48.0 43.9 47.5 | 2 5 1 4 |
| 59 | 1.41 1.75 1.57 1.54 | 42.8 47.7 44.1 44.1 | 1 4 1 1 |

In 55-57 the best chains (summed log-lik -819 to -825) are the ones with
sigma 0.24-0.46: every trial near 41 h. The stuck chains have sigma 0.9-1.7
and trials at the bounds. In 58 and 59 NO chain found the tight mode (sigma
1.4-2.1, 3-4 prior sds out), which matches their chains never coming within
~90 units of their models' maxima, whose cycle lengths all lie in
37.4-43.5 h. So the windowed models' posteriors have (at least) two regions
told apart by the hierarchy's spread: a tight one that fits and a loose one
where a trial's period can run to a bound instead of matching phase. With
the centred parameterisation, moving between them means moving sigma and all
13 logit_cl together. Entry 54 converged at sigma 0.76, between the two.

### Maximum likelihood of the start models, 2026-11-20: the [0, 13] h window costs fit; reaching 6 h below age 0 recovers two-thirds of it; a delay barely earns its parameters

Lucas: "do 2", after entries 58 and 59 failed the gate. SLURM 35292;
`_scripts/start-ml.R` (design and reading rule fixed in its header before
the run), `_scripts/start-ml-cl.R`; outputs `_data/start-ml-2026-11-20.txt`,
`_data/start-ml-cl-2026-11-20.txt`, check `_data/start-ml-check-2026-11-20.txt`
(R likelihood equals the fits' log_lik to 5e-12). Each model's likelihood is
maximised by optimiser (Nelder-Mead then BFGS) from 54 starts per trial
(50 random, cycle_length stratified over 35.5-49.5 h, plus the best draw of
each fitted chain), with the same parameter bounds as the Stan programs,
PRIORS IGNORED and each trial x cohort sd profiled. 55 and 59 share
(alpha, beta), profiled on an 8 x 8 grid with 17 starts per trial per grid
point, then refined. Every value is a lower bound on the true maximum; in
54, 57 and 58 between 5 and 52 of 54 starts per trial reached within 0.5
units of the trial's best.

**Maxima.** Summed log-likelihood over 1130 observations at the best found
point; npar = free parameters including the 27 sds; 'MCMC best' = the
fitted entry's best single draw re-scored with profiled sds. Higher is
better.

| entry | start | npar | maximum | MCMC best | max - MCMC best |
|---|---|---|---|---|---|
| 54 | per-unit wrapped Beta, whole cycle | 95 | -747.16 | -772.19 | +25.0 |
| 58 | per-unit Beta on [-6, 13] h | 95 | -756.54 | -865.00 | +108.5 |
| 59 | shared Beta on [0, 13] h + per-unit delay | 83 | -766.26 | -853.67 | +87.4 |
| 57 | per-unit Beta on [0, 13] h | 95 | -776.94 | -796.26 | +19.3 |
| 55 | shared Beta on [0, 13] h | 69 | -781.23 | -795.19 | +14.0 |

Differences of maxima (log-likelihood units, first minus second; parameter
difference in brackets): 57 - 54 -29.8 (0); 58 - 54 -9.4 (0); 58 - 57
+20.4 (0); 59 - 55 +15.0 (+14); 59 - 54 -19.1 (-12); 55 - 54 -34.1 (-26).
55's best shared start is (alpha, beta) = (1.00, 2.00), 59's (1.00, 1.65):
the youngest shapes allowed, density highest at age 0.

By the reading rule:
- a. **The [0, 13] h window costs fit**: 57 is 29.8 units below 54 at the
  same parameter count. This no longer rests on which regions chains found.
- c. **Reaching 6 h below age 0 recovers 20.4 of those 29.8 units** at no
  extra parameters (58), leaving 58 9.4 below 54. Per trial, 58 matches 54
  to within 0.6 units in 9 of 13 trials; the remaining gap is MMV048_PartB
  (-2.7), OZ439 (-2.7), MMV048_PIB (-1.7) and KAE609 (-1.0). The test does
  not separate "below age 0" from "a 19 h rather than 13 h span", but entry
  54's extra mass lies in the cycle's last 6 h, not at 13-24 h
  (`_data/window-mass-check-2026-11-19.txt`).
- b. **The delay is at AIC's break-even**: +15.0 for 14 parameters over 55.
  It does not clearly earn them. 59 is a shared start plus delays; a
  per-unit start plus delays was not run (the two would trade off).
- d. **The bound regions are real local maxima, far below the best in the
  windowed models**: best start ending at cycle_length >= 49.5 h is 7-102
  units below the trial's best (58: 11-85; 57: 26-100). So the stuck chains
  of 55-59 sit in genuinely worse regions they cannot leave. In 54 the same
  regions are 0-23 below.

**The MCMC gaps.** 58's and 59's chains never came within 87-108 units of
their models' maxima, against 14-25 for 54, 55 and 57 (where the gap is the
cost of the priors and hierarchy plus posterior spread). So 58 and 59
failed to sample regions that fit almost as well as 54, which is what
"Entries 58 and 59" below inferred from nesting alone.

**Two trials at the cycle_length bounds even in entry 54's maximum**
(`_data/start-ml-cl-2026-11-20.txt`; hours at the per-trial maximum against
54's posterior mean): OZ439 50.00 (posterior 45.60), KAE609 35.00
(posterior 41.01); MMV048_PartB 47.04 (posterior 43.43). The windowed
models' maxima put every trial between 37.4 and 43.5 h. So entry 54's
posterior cycle lengths for these three trials are held in by the priors
and the cycle_length hierarchy, not by their own likelihood. Not a
reported number; a flag for "how much of the estimate is assumption".

### Wockner et al.'s own methods reproduced, 2026-11-30, with the two simpler comparators

The project's goal is an analysis that beats the current methods
(`CLAUDE.md`, "GOAL") and nothing had ever been scored against them.
`_scripts/wockner-sinewave.R` implements them; output
`_data/wockner-sinewave-2026-11-30.txt`, saved fits
`_data/wockner-sinewave-published.rds`. Fitted to **their released data**,
Supplementary Table 2 parsed to `_data/wockner-suppl-table2.csv` (1130
observations, 177 subjects, 27 cohorts), not to our `wockner-cleaned.csv`.

**Reproduction.** Their model is
log10(Y) = a + m t + c sin(2 pi t/period + k), t in days, fitted by subject
by nonlinear least squares, by cohort and overall by nonlinear mixed
effects with a random intercept on `a` (nested for overall, plus a
cohort-level random effect on the phase). Two details decide whether it
reproduces: **the cohort fits come first and seed the subject fits**, and
**OZ439 Cohort 2's period is fixed** (their Table 5 footnote says 38.4 h;
their Supplementary Methods text says 38.8 -- the paper disagrees with
itself, and 38.4 is used here).

| quantity | here | Wockner Table 5 |
|---|---|---|
| by cohort, log-linear growth rate | 0.73 (0.11), 0.56/0.99, n=27 | 0.73 (0.11), 0.56/0.99, n=27 |
| by cohort, sine-wave growth rate | 0.77 (0.10), 0.62/0.97, n=26 | 0.77 (0.10), 0.62/0.97, n=27 |
| by cohort, amplitude | 0.69 (0.15), 0.46/1.11 | 0.68 (0.17), 0.22/1.11 |
| **by cohort, life cycle (h)** | **39.00 (2.50), 35.58/45.57, n=26** | **39.0 (2.46), 35.6/45.6, n=26** |
| by subject, log-linear growth rate | 0.73 (0.19), 0.11/1.73, n=177 | 0.72 (0.19), 0.11/1.73, n=177 |
| by subject, sine-wave growth rate | 0.76 (0.16), 0.20/1.29, n=128 | 0.76 (0.16), 0.20/1.29, n=136 |
| by subject, amplitude | 0.73 (0.23), 0.18/1.59 | 0.70 (0.25), 0.14/1.59 |
| **by subject, life cycle (h)** | **39.64 (3.99), 31.14/55.00, n=128** | **39.5 (4.04), 30.6/55.0, n=128** |
| overall, log-linear growth rate | 0.71 (0.67-0.74) | 0.71 (0.67-0.74) |

Close enough to call it reproduced. Two residual gaps: **128 subjects
converge here against their 136**, because the free-period model has five
parameters and this implementation requires six points for residual degrees
of freedom where they evidently fitted some five-point subjects; and one
cohort of 27 fails here. The overall sine-wave fit is NOT yet reproduced --
it is the slow one and is currently skipped (see below).

**Cycle length by the simplest method.** Detrend each subject, call a point
a peak when it exceeds both neighbours, take the gaps: **78 gaps from 74
subjects, mean 38.77 h (SD 8.63), median 36.00, range 24-48**. The apparent
agreement with Wockner's 38.8 h is partly luck: sampling is every 12 h, so
this estimator can only ever return multiples of 12.

**Multiplication rate, four estimators on the same 177 subjects.** Median
over subjects, then the interquartile range, the maximum, and how many
exceed 16 -- Greischar and Childs's own plausible-median-burst-size
yardstick, now sourced to Reilly et al. 2007 (Dd2 17.5, HB3 14.8).

| estimator | median | IQR | max | > 16 |
|---|---|---|---|---|
| PMRobs, max observed over 2 d (Greischar and Childs) | 52.0 | 25.3-175.3 | 1895 | 149 of 177 |
| PMRreg = Wockner log-linear PMR48 (the same method) | 29.7 | 16.5-47.1 | 2872 | 134 of 177 |
| Wockner sine-wave PMR48, 48 h assumed | 33.7 | 18.7-53.6 | 2872 | 139 of 177 |
| Wockner sine-wave PMRLC, each subject's fitted cycle | 19.9 | 12.5-26.9 | 246 | 80 of 128 |

**Greischar and Childs's argument holds on this dataset, and the ordering is
theirs:** PMRobs overshoots worst, regression less so. Every estimator puts
the median above a plausible burst size; even PMRLC, the mildest, exceeds it
for 80 of 128 subjects, and the maxima are absurd (246 to 2872 daughter
cells from one schizont). **PMRLC is the comparator for this project's R**,
which is also per cycle: our converged fits give R per trial, not per
subject, so the comparison still has to be made on the same footing.

**Note PMRreg and PMRobs are not independent of Wockner.** PMRreg is
algebraically identical to Wockner's log-linear PMR48 fitted by subject, so
the two literatures' "regression PMR" is one method, computed once here.

### Entries 62 and 63, read 2026-11-26: the PHASE model converges from dispersed starts and ties on elpd, but it is not a ring-only model

SLURM 35506 and 35507; `_scripts/read-entry6263.R`, output
`_data/read-entry6263-2026-11-26.txt`. Both are the windowed shared start on
13 h, no_pool, `n_c` 384, cap 3, NON-CENTRED cycle_length hierarchy,
adapt_delta 0.99, 8 chains, ordinary random inits, seed 538065874.
62 carries a per-unit DELAY on [0, 12] h (`start_dist` 1 + `start_delay`);
63 slides the window to a per-unit PHASE round the cycle (`start_dist` 4),
so the two differ only in that. "Good mode" was defined before looking: a
chain with mean `sigma_logit_cl` below 0.5 and no trial within 0.5 h of the
35 or 50 h bound.

| entry | gate | max R-hat | good mode | divergences | longest chain |
|---|---|---|---|---|---|
| 54 whole-cycle start | PASS | 1.024 | 0 of 4 (its `sigma` is 0.76) | 10 of 4000 | 62.8 h |
| 61 delay, started at the maximum | PASS | 1.017 | 4 of 4 | 63 of 4000 | 0.9 h |
| 62 delay, random starts | **FAIL** | 14.830 | **5 of 8** | 5 of 8000 | 5.2 h |
| 63 phase, random starts | **PASS** | 1.023 | **8 of 8** | 11 of 8000 | 35.2 h |

**Entry 62: the good mode is reproducibly FOUND but the posterior is still
multimodal.** Five of eight dispersed starts land in it, at `sigma` 0.15-0.17
and mean cycle_length 39.96-40.01 h, agreeing to 0.05 h and with chain-mean
log-likelihood -809.9 to -810.4; the other three sit at `sigma` 1.3-1.8 with
4 to 11 trials pinned at a bound. So entry 61's region is not an artefact of
initialisation -- a majority of independent chains reach it, up from 2 of 4
at adapt_delta 0.95 -- but the delay model as specified does not give a
single converged posterior, and 39.97 h still cannot be reported from it.

**Entry 63: the phase parameterisation removes the multimodality.** All eight
chains agree (`sigma` 0.38-0.40, mean cycle_length 40.72-40.91 h, chain-mean
log-likelihood -807.5 to -808.6), max R-hat 1.023, bulk ESS minimum 314, 11
divergences of 8000. Putting the offset on a circle, as entry 54 does with
`b_offset`, is evidently what lets a chain move between the regions that
trap the bounded delay. It is slow: 35.2 h for the longest chain against
5.2 h for entry 62.

**Three converged models, one data set, indistinguishable prediction.**
PSIS-LOO over the same 1130 observations, paired `loo_compare`:

| entry | elpd_loo (se) | p_loo | elpd_diff vs 61 (se) | mean cycle_length |
|---|---|---|---|---|
| 61 delay | -850.6 (28.4) | 74.2 | 0.0 | 39.97 h (sd 0.27) |
| 63 phase | -852.5 (28.6) | 80.0 | -1.9 (3.9) | 40.84 h (sd 0.33) |
| 54 whole cycle | -854.7 (28.4) | 84.9 | -4.0 (7.8) | 41.82 h (sd 0.58) |

All three differences are inside one standard error. **Three models the data
cannot separate give mean cycle lengths spanning 1.85 h.**

*Framing corrected 2026-11-30 (Lucas).* An earlier version of this paragraph
called that spread "the project's question answered on itself" and proposed
reporting it as the headline. That is the wrong target: the goal is an
analysis that WORKS BETTER than the current methods, not a catalogue of how
much the answer moves (`CLAUDE.md`, "GOAL"). The spread is a **problem to be
resolved** -- three models tie on the only criterion applied so far, so that
criterion does not discriminate and a better one is needed -- and the
comparison that actually bears on the goal, against Wockner et al.'s
sine-wave fit, has never been run.

**But entry 63 is not a ring-only model, by construction and in the fit.**
Its per-unit phases run 7.75 to 38.92 h of a ~40.8 h cycle -- a LINEAR
range on a CIRCULAR quantity, which overstates the spread about fivefold;
the circular sd is 2.01 h and vanishes under noise correction, see "How
much phase difference the per-unit fits actually implied" -- and **13 of 14
units place their starting window beyond 13 h** -- trophozoites and
schizonts, not rings, and not what survives Glycerolyte freezing
(`claude/references.md`). It was built as the null for the delay, not as a
biological proposal, and it behaves like one: it buys its convergence and
its fit by going where the ring-only premise forbids. That it lands there
agrees with entry 58, which recovered 20 of the ring-only start's 29.8-unit
deficit by reaching 6 h below age 0.

**Is the delay "just a phase"? No.** On the natural correspondence -- a phase
advances the oscillation, a delay retards it, so entry 63's implied lag is
cycle_length minus its phase -- the two models' per-unit offsets correlate
at Spearman **-0.58** over 14 units, where equivalence predicts about +1.
The two are not doing the same thing. The comparison should not be pushed
further than that, though: the models also differ by 0.87 h in cycle length,
which over 1.8 to 5.3 cycles of observation is itself worth several hours of
phase, so the per-unit offsets are not comparable one to one. What is
comparable is the fit and the cycle length, and on those they tie.

### Entry 61, read 2026-11-23: the delay model converges, predicts as well as entry 54, and puts the cycle length 1.85 h shorter

SLURM 35505 (35412_61 died first on a path bug; `TODO.md`).
`_scripts/read-entry6061.R`, output `_data/read-entry6061-2026-11-23.txt`.
Entry 61 is entry 59 -- one Beta on [0, 13] h shared by all 14 units plus a
per-unit delay flat on [0, 12] h, whole inoculum circulating, no_pool,
`n_c` 384, cap 3, adapt_delta 0.95, max_treedepth 12, seed 538065874 --
with all four chains STARTED at the multistart optimiser's maximum
(`_scripts/start-ml-init.R`), chain 1 exactly there and 2-4 jittered.

**It passes the gate**: max R-hat 1.017 (on `sigma_logit_cl`), bulk ESS
minimum 261, 0 of 13 trials splitting the chains. 63 divergent iterations of
4000, against entry 54's 10, so it is not clean. All four chains sit
together: summed log-likelihood -809.7 to -810.0 as a chain mean,
`sigma_logit_cl` 0.15-0.18, mean cycle_length 39.94-39.99 h, nothing at a
bound.

**The region is not an artefact of where the chains were started.** Entry
60's chains 3 and 4 reached it from RANDOM inits under a DIFFERENT
parameterisation of the same hierarchy, and the two agree closely: per-unit
delays Pearson 0.997 and mean absolute difference 0.18 h over 14 units,
per-trial cycle_length mean absolute difference 0.05 h over 13 trials. Two
independent routes to the same place.

**Predictively it is indistinguishable from entry 54.** PSIS-LOO over the
same 1130 observations, 2 observations with Pareto k > 0.7 in each:

| entry | start | parameters | elpd_loo (se) | p_loo |
|---|---|---|---|---|
| 61 | ring-only [0, 13] h, shared, plus a per-unit delay | 83 | -850.6 (28.4) | 74.2 |
| 54 | per-unit wrapped Beta over the whole cycle | 95 | -854.7 (28.4) | 84.9 |

Paired `loo_compare`, over the 1130 pointwise differences: elpd_diff **-4.0
with se 7.8** in entry 61's favour, i.e. half a standard error. The two
models predict equally well, and the ring-only one does it with 12 fewer
parameters.

**And they disagree about the answer.** Posterior mean of the per-draw mean
cycle_length over 13 trials: **entry 61 39.97 h (sd 0.27), entry 54 41.82 h
(sd 0.58)**, a difference of 1.85 h. Per trial, entry 61 spans 39.65-40.68 h
against entry 54's 39.39-45.60 h: the delay model puts every trial near 40 h
and lets the delays absorb what entry 54 absorbs with per-trial period.
This is the project's own question answered on itself -- two models that the
data cannot tell apart give cycle lengths 1.85 h apart -- and it is a
sharper demonstration of assumption-dependence than the `n_c` and `b_shape`
ladders, because here BOTH models converge and their elpds tie.

**What entry 61 is NOT.** Its chains were all started in this mode, so
passing R-hat shows they stayed, not that they explored; entries 59 and 60
show the posterior also has loose-hierarchy regions with trials pinned at
50 h. So this is a posterior CONDITIONAL on the good mode, not the model's
full posterior, and the cycle length above is not yet reportable. What makes
the mode credible rather than constructed is entry 60's independent arrival
at it. The remaining step is a run that finds this mode from dispersed
starts often enough to be a posterior in its own right: 2 of 4 chains
already did under the non-centred parameterisation.

### Freeing the sequestration SLOPE as well, read 2026-11-23: it changes nothing, so what remains of the ring-only deficit is not schedule-shaped

SLURM 35414; `_scripts/start-seq2.R` / `.sh`, shared core
`_scripts/start-seq-core.R`; output `_data/start-seq2-2026-11-23.txt`, check
`_data/start-seq2-check-2026-11-23.txt`. The midpoint profile freed the
schedule's POSITION only. The slope `p4` sets how sharply parasites leave
circulation: over the grid used here it narrows the transition from 8.4 h to
2.1 h while leaving the fraction of the cycle spent circulating at 0.430,
where the midpoint moves that fraction from 0.28 to 0.60. So it is a
genuinely different degree of freedom, and it had never been free. Grid: `p3`
in {15, 17, 18.5802, 20, 22} h x `p4` in {0.1121, 0.1682, 0.2242, 0.3363,
0.4484}, both shared by every trial and unit. The core was extracted from
`start-seq.R` with that script's check and merge output verified
byte-identical before and after.

| model | 2-D peak | at (`p3`, `p4`) | 1-D peak | gain | slope range at that midpoint |
|---|---|---|---|---|---|
| 54 whole cycle | -743.83 | 15 h, 0.4484 | -744.25 | +0.42 | 4.51 |
| 57 ring-only | -767.04 | 22 h, 0.4484 | -768.93 | +1.89 | 12.49 |
| 59 ring-only + delay | -764.81 | 18.58 h, 0.4484 | -765.81 | +1.00 | 10.01 |

**Rule f, the headline: the slope adds nothing.** 59 - 54 moves from -21.55
to -20.97, a change of 0.58 units, and 57 - 54 from -24.67 to -23.21. What
remains of the ring-only deficit is not schedule-shaped, in position or in
sharpness.

**Rule h.** The slope is identified under all three starts, and again the
free start is the least sensitive to it: a range of 4.5 units for 54 against
12.5 for 57 and 10.0 for 59, the same ordering the midpoint gave.

**Rule g.** Entry 57's preferred midpoint moves +1.0 h and 59's +0.58 h when
the slope is freed, so those are robust; entry 54's moves +3.0 h, from the
grid's edge at 12 h to 15 h, so **entry 54's preferred midpoint should not be
quoted on its own** -- it was an edge value and it moves with the slope.

**Rule i.** Entry 59's 3 x 3 shared-start grid costs -0.01 units against
`start-seq.R`'s 5 x 5 at the reference point, within optimiser noise, so its
numbers are comparable across models.

**Caveat.** All three peak at the steepest slope on the grid, twice the
inherited value, so the slope is at a boundary and the grid would have to be
extended to locate it. The conclusion is unaffected: all three move together
and the gap between them barely changes.

### Entry 60, read 2026-11-23: the NON-CENTRED hierarchy reaches a region where the delay model fits almost as well as entry 54, but the gate still fails

SLURM 35412; `_scripts/read-entry6061.R`, output
`_data/read-entry6061-2026-11-23.txt`. Entry 60 is entry 59 -- one Beta on
[0, 13] h shared by all units plus a per-unit delay flat on [0, 12] h, whole
inoculum circulating, no_pool, `n_c` 384, cap 3, adapt_delta 0.95,
max_treedepth 12, seed 538065874 -- with the cycle_length hierarchy
NON-CENTRED (`center_cl` 0) instead of centred.

**It fails the gate, and by the usual measures worse than 59:** max R-hat
16.1 (on `lp__`), 140 divergent iterations of 4000 against 3, and all 13 of
13 trials split the chains against 9 of 13.

**But two of its four chains found a region no chain of entry 59 reached.**
Cells: chain mean and best single draw of the summed pointwise
log-likelihood over 1130 observations, priors excluded; `sigma` is the chain
mean of `sigma_logit_cl`, the between-trial spread of cycle_length on the
logit scale.

| chains | `sigma` | mean cycle_length | mean log-lik | best draw | trials at a bound |
|---|---|---|---|---|---|
| 54, all four (passes) | 0.76-0.81 | 41.8 h | -807.0 to -807.4 | -780.7 to -789.1 | none |
| **60, chains 3 and 4** | **0.15** | **40.0 h** | **-809.9, -812.0** | **-792.7, -793.9** | **none** |
| 60, chains 1 and 2 | 1.81, 1.86 | 46.0, 47.3 h | -966.6, -1123.2 | -949.0, -1102.4 | 6 and 9 of 13 |
| 59, best chain | 1.41 | 41.1 h | -879.4 | -860.7 | 1 of 13 |

**So the delay model's good region fits within about 3 to 5 log-likelihood
units of entry 54 on the chain mean, with 12 FEWER parameters** -- and entry
59's chains never came within 70 units of it. That region is the tight one:
`sigma_logit_cl` 0.15, every trial near 40 h, nothing at a bound. The
non-centred parameterisation is what let a chain reach it, which is direct
support for the reading that **entry 59's failure was the sampler, not the
model**. It is not yet a posterior: chains 1 and 2 went the other way, to a
loose hierarchy with most trials pinned at 50 h.

**What chains 3 and 4 say about the parameters** (2000 draws, that region
only): mean cycle_length over 13 trials 40.01 h, exactly the multistart
optimiser's 40.01 and 1.8 h below entry 54's posterior 41.82; per-trial
Spearman against the optimiser 0.87 with a largest difference of 2.27 h;
shared start (alpha, beta) 1.18 and 1.58 against the optimiser's 1.00 and
1.75. The per-unit delays agree with the optimiser only loosely (Spearman
0.28, posterior means 2.6-10.4 h against 0.0-9.4 h), which is the expected
signature of a parameter the data barely constrain.

### Profile of the sequestration midpoint, read 2026-11-22: freeing it does not rescue the ring-only start, and both ring-only models prefer the published value

Lucas: "1-2", after the start-model maxima showed the ring-only [0, 13] h
window costing 29.8 log-likelihood units against entry 54's whole-cycle
start at equal parameter count. SLURM 35357 (and 35396, a split rerun of the
one task that hit the 24 h wall); `_scripts/start-seq.R` / `.sh` /
`start-seq-p38.sh`; output `_data/start-seq-2026-11-22.txt`, checks
`_data/start-seq-check-2026-11-20.txt`.

**What was freed.** The circulating fraction is a fixed logistic in
developmental age with midpoint `p3` = 18.5802 h, inherited from Archer and
never estimated. The start carries all of the phase, so a wrong `p3` would be
absorbed by the start and the ring-only window could be rejected for the
wrong reason. `p3` is profiled over 12-26 h, SHARED by every trial and unit,
under three starts; `p4` (the slope) stays fixed, so this is the schedule's
POSITION only. Priors ignored, sds profiled, 13 per-trial maxima summed per
grid point, as in `start-ml.R`. The R forward map with free `p3` reproduces
the package's series to 4e-16 and `start-ml.R`'s per-trial likelihood at the
default `p3` to 1e-14.

**Profile.** Maximum log-likelihood over 1130 observations, summed over 13
trials, at each `p3`. Higher is better; every value is a lower bound on the
true maximum. 54 and 57 have 95 free parameters, 59 has 83.

| `p3` (h) | 54 whole cycle | 57 ring-only | 59 ring-only + delay |
|---|---|---|---|
| 12 | **-744.25** | -887.52 | -795.85 |
| 15 | -744.80 | -819.91 | -772.19 |
| 18 | -746.33 | -780.93 | **-765.81** |
| 18.5802 (default) | -747.16 | -776.94 | -766.29 |
| 21 | -752.99 | **-768.93** | -770.02 |
| 24 | -764.54 | -776.76 | -780.28 |
| 26 | -775.53 | -787.56 | -791.58 |

| comparison | at each model's peak | at the default `p3` |
|---|---|---|
| 57 - 54 (same parameters) | -24.67 | -29.78 |
| 59 - 54 (12 fewer) | -21.55 | -19.12 |
| 59 - 57 (12 fewer) | +3.12 | +10.65 |

**a. Freeing the schedule does not rescue the ring-only start.** 57's peak is
24.67 units below 54's at equal parameter count, against 29.78 with `p3`
fixed: 5.1 units of the 29.8, 17%, were the schedule. The rest is the start.
The conclusion is robust to the grid, since 54's peak sits at the lower edge
and extending the grid downward could only widen the gap.

**d. How well `p3` is identified depends entirely on the start, which is the
mechanism this test was built to look for.** Under 54's free start the
profile moves only 2.9 units between 12 and 18.58 h and its maximum runs to
the grid's edge: the start absorbs the schedule, as predicted. Under 57's
ring-only start `p3` is sharply identified, range 118.6 with an interior peak
at 21 h. Under 59 it is identified but almost irrelevant, range 30.0 with a
peak at 18 h worth only +0.48 over the default: the per-unit delay has
already absorbed whatever `p3` would have done.

**The two ring-only models independently prefer a biologically sensible
midpoint; the unconstrained one does not.** 57 peaks at 21 h and 59 at 18 h,
both near the published 18.58 h, while 54 drifts to 12 h along a nearly flat
ridge. Half-sequestration at 12 h would put rings in the deep vasculature,
which sequestration is not: it is a trophozoite property
(`claude/references.md`). So entry 54's better fit is bought partly with a
schedule that is not defensible, and its preference is weak (2.9 units) where
the ring-only models' preference is strong. This does not close the 24.7-unit
gap, but it is the one result in this thread that favours the ring-only
premise.

**b and c.** Rule b does not fire: it anticipated the CONSTRAINED start
wandering while the free one stayed put, and the opposite happened. Rule c
holds in substance: the peaks differ (12, 21 and 18 h) and most of the
deficit survives, so it is about the start.

**Entry 59 is the best ring-only-compatible model by a clear margin.** It
beats 57 by 3.12 units at each peak and by 10.65 at the default `p3`, with 12
FEWER parameters; by AIC at the peaks it is 30.2 units better than 57 and
19.1 worse than 54. Its best shared start is (alpha, beta) = (1, 1.5), the
youngest shapes on the grid, density highest at age 0.

**Caveats.** Maxima without priors or hierarchy, `p4` fixed, and the best
`p3` is a diagnostic, not a reportable sequestration time. Entry 59's shape
grid is 5 x 5 here against `start-ml.R`'s 8 x 8, worth 0.00 units at the
default `p3` (consistency section of the output). A bug in the first merge
let each trial choose its own shared start shape, inflating 59's profile; it
was fixed before any number above was read, and 54 and 57, which share
nothing across trials, were never affected.

### Entries 58 and 59, read 2026-11-20: more phase freedom makes it worse; their chains do not even find regions their own models contain

Lucas's test of whether 55-57 fail because the 13 h window cannot reach the
phase the data want ("do both"). SLURM 35290, plasmofit scratch build
cda47a0; scripts `_scripts/read-entry5859.R` and
`_scripts/read-entry5859-maxll.R`, outputs
`_data/read-entry5859-2026-11-20.txt` and
`_data/read-entry5859-maxll-2026-11-20.txt`. Both are no_pool, `n_c` 384,
`sd_log10_total0` 1, cap 3, whole inoculum circulating at t = 0,
adapt_delta 0.95, max_treedepth 12, seed 538065874, 4 x 1000 draws:
58 (`np_start13below6unit_nc384_t`) is 57 (per-unit mode and concentration)
on [-6, 13] h, ages below 0 being late schizonts; 59
(`np_start13delay12_nc384_t`) is 55 (one Beta on [0, 13] h shared) plus a
per-unit post-injection delay flat on [0, 12] h
(`claude/start-dist-design.md`, "Below age 0 and a delay").

**Both fail the gate**, worse than 55-57: max R-hat 10.1 (58) and 9.7 (59),
bulk ESS minimum 2. The stuck chains put trials' `cycle_length` at the
UPPER bound, 49.5-49.9 h, against 38-41 h in the other chains: 11 of 13
trials split the chains in 58, 9 of 13 in 59 (chain means differing by
more than 2 h). In 55-57 the stuck trials were mostly Mefloquine at 35 h.

**Summed log-likelihood per chain**, 1130 observations, priors excluded.
Mean = mean over the chain's 1000 draws; max = best single draw. The mean
sits roughly p/2 below the best fit for a model with p parameters, so
across entries with different parameter counts (54: 113 unconstrained, 55:
73, 57 and 58: 99, 59: 87) the max is the fairer column; both are shown.

| entry | chain means | chain maxima |
|---|---|---|
| 54 (converged) | -807.4, -807.0, -807.2, -807.2 | -780.7, -786.1, -786.5, -789.1 |
| 55 | -937.0, -819.5, -863.0, -836.6 | -921.7, -805.9, -847.3, -802.9 |
| 57 | -825.3, -824.8, -931.9, -954.6 | -808.5, -808.1, -912.4, -933.5 |
| 58 | -916.1, -968.7, -898.4, -1000.4 | -896.5, -913.7, -873.9, -979.2 |
| 59 | -879.4, -957.2, -902.0, -888.9 | -860.7, -937.1, -884.5, -872.1 |

**59 contains 55** (delay -> 0 recovers 55's density exactly;
`start-dist-validate.R` 7e), so 59 contains points as good as 55's best
draw, -802.9. 59's best draw is -860.7, 58 units short. Its chains did not
find a region its own model contains, so **59's failure is a failure to
search, not evidence that a delay fits worse**, and it says nothing about
whether a delay helps. 58 does not contain 57 (its Beta always spans the
whole [-6, 13] h, so with concentration capped at 6 every unit's start is
wide and at least partly below 0: 18-53% of the start below age 0, posterior
means by unit), so 58's lower values may be the model's or the search's;
these runs cannot tell which.

What the runs do show:
- 59's delays are poorly identified and the chains disagree: posterior
  means 2.6-11.6 h, 90% intervals mostly spanning 1-12 h, chain means
  differing by 5-7 h for 9 of 14 units; EFITA_OZGAM sits at the 12 h
  bound (47% of draws within 0.25 h of it). The shared start went to its
  youngest shape, start_alpha 1.05 [1.00, 1.15] (lower bound 1),
  start_beta 1.95 [1.54, 2.44] (posterior mean [90%]). Units with an older
  modal age in entry 54 got shorter delays (Spearman -0.51 over 14 units),
  the direction a phase lag would take.
- 58's modes also disagree between chains, by up to 17 h for a unit.
- Adding phase freedom on a bounded interval (a delay, a wider window)
  made the multimodality worse, not better.

**Revised reading of 55-59 together.** At its best, the windowed start
reaches within about 22 summed log-likelihood units of entry 54 (55's best
draw -802.9 against 54's -780.7; 54 has 40 more parameters, which lowers
its best draw, not raises it). But no windowed variant converges, and the
more phase parameters it has, the less reliably chains find the good
region. A hypothesis that fits all six entries (not tested): in entry 54
the start's phase is an angle on a circle (`b_offset`, a unit vector), so
a chain can move a unit's phase continuously through a whole cycle. In
55-59 the phase lives on an interval (a mode in a window, a delay in
[0, 12] h), so a chain that starts a unit at the wrong phase cannot move
round the cycle and changes `cycle_length` instead, until it lands on
another `cycle_length` that lines the peaks up with the observations,
often at a bound. That would make every bounded-phase parameterisation
multimodal regardless of whether its best region fits.

### Entries 56 and 57, read 2026-11-19: per-unit starts inside the 13 h window fail too -- the window, not the sharing

Lucas's test of the phase hypothesis behind entry 55's failure ("do 1-2").
SLURM 35288, plasmofit scratch build fc7db77; script
`_scripts/read-entry5657.R`, output `_data/read-entry5657-2026-11-19.txt`.
Both are entry 55's settings with more per-unit freedom in the start:
56 (`np_start13mode_nc384_t`, `start_dist` 2) a mode per unit and one shared
concentration; 57 (`np_start13unit_nc384_t`, `start_dist` 3) mode and
concentration per unit, which gives it as many start parameters as entry 54
(14 + 14). The reading rule was set before the runs (`TODO.md`): 56 passing
would confirm the phase hypothesis; only 57 passing, that sharing the
concentration also matters; neither, that the window itself is suspect.

**Neither passes.** Cells: max R-hat over all monitored quantities; bulk ESS
minimum; leapfrog steps per post-warmup iteration; per-chain mean `lp__`
(comparable within an entry only):

| entry | start | max R-hat | ESS min | leapfrog | per-chain `lp__` |
|---|---|---|---|---|---|
| 54 | per-unit, wrapped, whole cycle | **1.024** | 112 | 1631 | -880.1, -880.0, -884.7, -881.5 |
| 55 | one shared, 13 h window | 18.3 | 2 | 90 | -996.3, -832.7, -897.2, -856.0 |
| 56 | mode per unit, 13 h window | 19.4 | 2 | 63 | -858.8, -1057.2, -955.8, -861.3 |
| 57 | mode and concentration per unit, 13 h window | 13.8 | 2 | 74 | -873.9, -870.2, -1017.0, -1040.3 |

**Same failure each time.** Per chain, mean over its 1000 draws of the
pointwise log-likelihood summed over 1130 observations (priors excluded, so
comparable across entries; entry 54 is -807.2 in every chain), and any
trial whose chain-mean `cycle_length` is within 0.5 h of the 35 or 50 h
bound:

| entry | chain 1 | chain 2 | chain 3 | chain 4 |
|---|---|---|---|---|
| 56 | -824.1 | -989.4 (Ferroquine 49.6) | -879.3 (Mefloquine 35.3, MMV048_PartB 49.6) | -824.2 |
| 57 | -825.3 | -824.8 | -931.9 (Mefloquine 35.5) | -954.6 (Mefloquine 35.4) |

- In both, **two chains find the same best region** (56: -824.1, -824.2;
  57: -825.3, -824.8, `cycle_length` mean over trials 41.53 and 41.31 h)
  and the others are stuck with trials pinned at a bound. Mefloquine splits
  the chains in all three windowed entries; 4-5 of 13 trials split in each.
- **Even the best region fits worse than entry 54**: 57's two agreeing
  chains are 17-18 summed log-likelihood units below 54's -807.2 with the
  SAME number of start parameters. That is the cleanest comparison these
  runs allow, and it says the window costs fit, not just mixing.
- The start's own bounds are not what binds: 57's per-unit modes run
  2.8-7.5 h and concentrations 2.9-4.4, all inside [0, 13] h and [2, 6];
  56's shared concentration sits near 2 (2.15-2.65 by chain), nearly
  uniform. The modes correlate with entry 54's per-unit modal ages only
  loosely (Spearman 0.54 and 0.56 over 14 units).
- elpd (54 -854.7, 55 -941.0, 56 -965.5, 57 -975.9) is recorded only:
  for 55-57 it averages over separate regions and is not a comparison.

**What this says.** Sharing was not the problem: giving every unit its own
mode, and then its own spread, changes nothing. What 55-57 have in common
and 54 lacks is the **13 h window**. (The all-circulating start is also
common to them but is identical to the split start from ~36 h on, so it
cannot matter at 72 h and later.)

**Mechanism, a hypothesis consistent with all three.** The window confines
every unit's starting ages to the first 13 h of a ~41 h cycle, so the
OSCILLATION PHASE in the observation window can take only about a third of
its possible values. Entry 54's wrapped start can place it anywhere on the
cycle, and in units with an early modal age it does so by putting mass
just before age 0 (wrapped to the cycle's end: the 7-42% "sequestered"
share, "The inoculum's ages"). A unit whose data want a phase outside the
allowed arc can reach it only by bending `cycle_length` over the window,
which is the aliasing that pins trials at the bounds. That would make the
13 h window, i.e. the ring-only premise, the thing in conflict with these
data. Cheng et al.'s own fit also wanted 39% of their inoculum dividing in
the first 24 h, the same direction from different data and a different
model. Untested.

**Would a 24 h window test it? Probably not** (checked 2026-11-19 after
Lucas asked whether a 24 h window still means circulating only;
`_scripts/window-mass-check.R`, `_data/window-mass-check-2026-11-19.txt`).
Cells: share of each unit's t = 0 age distribution in entry 54 (posterior
means of `b_shape`, `b_offset`, n_c 384, its trial's `cycle_length`) by band
of hours since invasion. The out-of-window mass sits mostly in the LAST 6 h
of the cycle -- schizonts bursting within 6 h of injection -- not at
13-24 h: median over 14 units 0.13 against 0.02, and more in the last 6 h
than at 13-24 h in 10 of 14 units, including every unit that split the
chains in 55-57 (Mefloquine 0.20 against 0.02; DSM265 0.35 against 0.00;
Piperaquine 0.26; Ferroquine 0.22; MMV048_PartB 0.20 against 0.09). Only
the four units with modal ages near 11 h (OZ439, ACT451840, MMV048_PIB,
DSMOZ_2) use the 13-24 h band (0.33-0.36). A 24 h window adds 13-24 h, so
it would not give the troublesome units what entry 54 does. It would also
drop the ring-only premise (rings end ~13 h), and its upper ages are ones a
circulating inoculum barely contains: by the model's own curve 0.92 of a
cohort circulates at 13 h, 0.49 at 18.6 h, 0.06 at 24 h (the windowed model
still STARTS everything circulating, at any window).

In phase terms, mass in the cycle's last 6 h bursts into a ring cohort a
few hours AFTER injection: what the data appear to want is rings slightly
"younger than age 0", which no window starting at 0 can supply.

### Entry 55, the windowed shared start on the real data, read 2026-11-19: FAILS the gate, with boundary modes in individual trials' `cycle_length`

`wockner-fit.R` entry 55, `np_start13_nc384_t` (SLURM 35287, 2026-11-18,
plasmofit 13db2bd live): entry 54's settings (no_pool, `n_c` 384,
`sd_log10_total0` 1, adapt_delta 0.95, max_treedepth 12, same seed) with
the 14 per-unit (`b_shape`, `b_offset`) replaced by ONE Beta(`start_alpha`,
`start_beta`) on [0, 13] h since invasion, shared by every unit, all
circulating at t = 0, flat priors on the shapes over [1, 3]
(`claude/start-dist-design.md`). Script `_scripts/read-entry55.R`, output
`_data/read-entry55-2026-11-19.txt`.

**It is not a posterior.** Max R-hat **18.3** (`cycle_length[1]`), bulk ESS
min 2, per-chain mean `lp__` -996.3, -832.7, -897.2, -856.0 (spread 163.6;
entry 54: spread 4.7, max R-hat 1.024). All four chains apart, so a general
failure, not one stuck chain. It ran in 0.45-0.74 h per chain at 90
leapfrog steps per iteration, against 52-63 h and 1631 for entry 54; that is
chains sitting in separate modes, not a usable speed-up. **No number from it
is a result, including its mean over 13 trials of 41.41 h.**

**Where the chains sit.** Per chain, mean over its 1000 draws; summed
log-likelihood is the pointwise `log_lik` summed over the 1130
observations, priors excluded, so unlike `lp__` it compares across the two
models:

| chain | summed log-lik | Mefloquine | DSM265 | OZ439/DSM265 | MMV048_PartB | `start_alpha` | `start_beta` |
|---|---|---|---|---|---|---|---|
| 55-1 | -937.0 | **35.14** | 41.31 | **49.69** | **49.71** | 1.04 | 1.55 |
| 55-2 | -819.5 | 43.30 | 41.18 | 40.78 | 40.38 | 1.05 | 1.81 |
| 55-3 | -863.0 | 43.32 | **49.23** | 40.63 | 39.43 | 1.05 | 1.91 |
| 55-4 | -836.6 | 43.39 | 41.22 | 40.52 | 40.17 | 1.05 | 1.69 |
| entry 54, each chain | -807.0 to -807.4 | 42.6-42.7 | 39.6-39.7 | 40.6-40.8 | 43.3-43.6 | | |

`cycle_length` columns in hours; its bounds are 35 and 50, so the bold
values are **trials pinned at a bound**, in chain 1 three of them.

- **Every chain fits worse than entry 54**, the best (55-2, no trial at a
  bound) by 12.3 summed log-likelihood units. Entry 54 has 28 more free
  parameters, which can buy that much, so this does not by itself say the
  per-unit start predicts better; the elpd that would (-86.3, se 9.8,
  `loo_compare`) is computed from a mixture of separate modes and is **not
  a valid comparison**.
- **The start itself is the one stable thing**: `start_alpha` at its lower
  bound (1.04-1.05) in all four chains, `start_beta` 1.55-1.91, i.e. a
  density falling from age 0 (mean age ~5 h, sd ~3.2 h, mode under 1 h).
  Youngest rings dominating fits blood drawn 6 h after fever onset, but it
  is a boundary estimate from a run that is not a posterior.

**Why, as a hypothesis not yet tested.** Entry 54's per-unit `b_offset` is
a PHASE parameter: each unit can place its starting ages to match its own
oscillation. The shared start removes that, so the only per-trial freedom
left to fit phase is `cycle_length`, which then has to place the peaks as
well as set the period, and several values that roughly align the observed
peaks compete, including ones at the bounds. Wöckner et al. fitted their
sine-wave model with a **cohort-level random effect on the phase**, noting
"the inoculum was not synchronized between cohorts", which says these data
need per-group phase freedom whatever the inoculum's origin. Separating
"shared" from "windowed" needs a fit with only one of the two changes.

### Choosing fit `n_c` from outside the data, checked against the simulations 2026-11-09: overshooting is cheap, undershooting is not — but the cell Park would put us in is not simulated

Lucas asked for this before any decision to refit the real data at `n_c` 512
or 1024 on Park et al.'s single-cell figure of 450-1009
("What the literature can and cannot anchor"). Script
`_scripts/unitsim-ncchoice.R`, output
`_data/unitsim-read-ncchoice-2026-11-09.txt`, over the 3360 merged
single-unit fits. Cells: bias = posterior mean `cycle_length` minus the
truth, hours, positive = long, mean over the 58-60 passing fits of a cell;
paired contrasts are per replicate on identical data (A) or the same noise
draws (B), mean (se) over pairs.

**A. Fitting ABOVE the truth** (truth gen `n_c` 384, `b_shape` fixed at the
truth, `cycle_length` prior at the truth; the fixed-pin grid):

| window | fit 288 | fit 384 (correct) | fit 512 |
|---|---|---|---|
| 168 h | +1.38 (cover 0.72) | +0.64 (0.80) | +0.05 (0.82) |
| 192 h | +1.00 (0.53) | +0.37 (0.85) | −0.22 (0.80) |

Paired: **fit 512 − fit 384 = −0.59 h (se 0.013), negative in 119 of 119
pairs**; fit 288 − fit 384 = +0.69 h, positive in 120 of 120. Each step up
in fit `n_c` shortens the estimate, the same direction as the 2026-10-20
study's fit 384 − 192 of −0.55 h.

**Overshooting by a third costs nothing here and happens to help.** At fit
512 the mean |bias| is 0.69 h against 0.79 h at the correct 384, and 80%
coverage is at nominal. That is partly luck: the residual long bias of the
correctly specified fit and the shortening from a too-fine mesh cancel.

**B. Fitting BELOW the truth** (gen `n_c` 1024 fitted at 384, production
prior):

| arm | window | `b_shape` estimated | `b_shape` fixed at truth |
|---|---|---|---|
| gen 384 (correct) | 168 | +4.28 | +2.16 |
| gen 1024, mapped | 168 | +4.21 | +3.76 |
| gen 1024, not mapped | 168 | +4.28 | +3.15 |
| gen 384 (correct) | 192 | +2.29 | +0.65 |
| gen 1024, mapped | 192 | +3.20 | +2.38 |
| gen 1024, not mapped | 192 | +4.38 | +3.00 |

Paired against gen 384 on the same noise: **+1.03 h (se 0.05) mapped,
+1.36 h (se 0.07) not mapped.**

**The asymmetry is the decision.** Mean |bias| over the cells above:

| | mean abs. bias |
|---|---|
| fit 512, truth 384 (overshoot 1.33x) | 0.69 |
| fit 384, truth 384 (correct) | 0.79 |
| fit 288, truth 384 (undershoot 0.75x) | 1.25 |
| fit 384, truth 1024 mapped (undershoot 0.375x) | 3.39 |
| fit 384, truth 1024 not mapped | 3.70 |

A and B use different `cycle_length` priors (truth-centred against
production), so their levels are not comparable; only the comparison within
each block stands.

**The gap.** Every grid cell generates at 384 and every gen-1024 cell is
fitted at 384. **There is no gen 1024 / fit 512 cell**, which is exactly
where Park's figure would put the real fit if he is right. So the
simulations say overshooting a 384 truth is cheap, and undershooting a 1024
truth is expensive, but not what fitting at 512 does when the truth is 1024.
Filling that cell is one arm of 60 fits at fit `n_c` 512, ~0.3 h per chain
from the 2026-10-29 probe, well under a day.

**The other parameters move the same way** (Lucas's follow-up; script
`_scripts/unitsim-ncother.R`, output
`_data/unitsim-read-ncother-2026-11-09.txt`, over the 360 truth-pin fits of
block A, where `b_shape` is fixed so it cannot absorb the misfit). Bias of
the posterior mean per cell, mean over the 59-60 passing fits:

| window | fit `n_c` | `cycle_length` (h) | `R` | `log10_total0` | `b_offset` | `sd_iRBC` |
|---|---|---|---|---|---|---|
| 168 | 288 | +1.38 | −2.93 | +0.438 | +0.082 | +0.015 |
| 168 | 384 | +0.64 | −2.77 | +0.415 | +0.039 | +0.010 |
| 168 | 512 | +0.05 | −2.45 | +0.369 | +0.030 | +0.011 |
| 192 | 288 | +1.00 | −2.08 | +0.284 | −0.025 | +0.012 |
| 192 | 384 | +0.37 | −1.61 | +0.235 | −0.023 | +0.009 |
| 192 | 512 | −0.22 | −0.99 | +0.157 | +0.009 | +0.010 |

Paired on identical data, fit 512 − fit 384: `cycle_length` −0.60 and
−0.58 h, **`R` +0.31 and +0.62**, `log10_total0` −0.046 and −0.079,
`b_offset` −0.009 and +0.031, `sd_iRBC` +0.001 and +0.002 (se 0.001-0.042).

**No parameter is traded away.** Every one either improves or is unchanged
as the fit `n_c` rises: `cycle_length` and `log10_total0` monotonically,
`R` monotonically toward its truth, `b_offset` to within 0.03 of it, and
`sd_iRBC` flat at +0.01 throughout. `R` remains badly low everywhere
(−1.0 to −2.9 against a truth of 13.87), as the 2026-09-24 decision says it
must, but a higher fit `n_c` moves it UP, toward the range burst size
implies, by +0.3 to +0.6 per step. So the usual suspicion about a setting
that improves the headline number — that it is pushing the error into a
nuisance — does not hold here.

**Reading.** Nothing here argues against moving the real fit up. It argues
that the risk is one-sided: if the truth is near 384 the move costs ~0.6 h
of shortening and no accuracy, while if the truth is near 1024 staying at
384 costs 1.0-1.4 h of long bias. That is an argument for 512 on risk
grounds, independent of what it does to the headline number, and it should
be reported with the whole ladder either way.

**QUALIFIED 2026-12-06, and the qualification is severe (Lucas: the
simulations "may not be capturing something important").** Every number in
this section comes from fits with the start PINNED. `build_unit()` in
`_scripts/unitsim.R` never passes `start_dist`, so all of them use
`start_dist` 0, the wrapped Beta over the whole cycle; and block A, which
is where the -0.59 h and the "overshooting is cheap" result come from,
requires `method = "fix"`, so `b_shape` is held at a pin and the start
cannot widen at all. **The model family this evidence is now being used to
choose a mesh for -- entries 75-82 -- has a FREE start**, a shared Beta on
[0, 24 h] with both shapes estimated, and the `n_c` ladder shows that start
absorbing the entire mesh change (initial share of the end-of-window
variance 36% -> 82% from `n_c` 384 to 1536, total fixed to 1.22%).

That difference predicts the sign flip. With the start pinned, raising the
fit `n_c` removes accumulated dispersion with no compensation available,
and the only remaining lever on total spread is the cycle length itself --
`sd_acc` = sqrt(k / `n_c`) with k = t / `cycle_length`, so a SHORTER cycle
puts more cycles in the window and recovers some of what the mesh took
away. With the start free, the start absorbs it and the cycle length is not
needed as a dispersion lever. Tested directly on the real data in
"Does freeing the start flip the `n_c` direction?" below.

**So this section does not transfer to the entry-78 family**, and the
"risk is one-sided" argument should not be used to choose between `n_c`
768 and 1024 there. It remains valid for what it measured: a pinned-start
model.

### The inoculum's ages, 2026-11-09: a circulating, ring-only, single-donor inoculum is far more constrained than the fitted start, which puts 7-42% of it in sequestered schizonts

Lucas: the inoculum was circulating iRBCs, so nearly all should be under
~18 h old. Sources traced from Wöckner et al. (`references.md`): every QIMR-B
inoculum came from ONE donor unit drawn 13 days after mosquito bites and 6 h
after onset of high fever, frozen in Glycerolyte 57, thawed and injected
within 60 min, ~30% viable. Script `_scripts/inoculum-age-check.R`, output
`_data/inoculum-age-check-2026-11-09.txt`.

**What the inoculum can be.**
- Only circulating iRBCs are in venous blood. By the model's own
  sequestration curve (package `make_log_y_vals`, Archer et al. 2018 fitted
  to Kriek et al. 2003) the circulating share is 0.94 at 12 h, 0.49 at the
  half-sequestration age of 18.58 h, 0.06 at 24 h, 0.003 at 30 h.
- Only rings survive Glycerolyte freezing (ATCC handling sheets), which can
  only narrow that further.
- **Loosest case**, a fully asynchronous donor: the inoculum's ages are then
  proportional to the circulating curve, mean 9.6 h, sd 5.9 h, 99% below
  23.0 h. Its sd corresponds to a Beta `b_shape` of 5.0-6.5 for cycle lengths
  39-44 h. A real donor 6 h after fever onset, i.e. just after a wave of
  rupture, is more synchronous than that, so **`b_shape` should be at least
  ~5-6.5 and essentially no mass should sit past ~23 h**.
- **All 14 units received the same material**, so they share one t = 0 age
  distribution, up to the <= 60 min between thaw and injection.

**What the real-data fit has.** `np_wide_total0_nc384_t` (no_pool, `n_c`
384, `b_shape` estimated). Cells: posterior means per `grp_init` unit
converted to the t = 0 age distribution at the trial's `cycle_length`
(package `beta_starts` mapping, checked against the package function):
modal age 1.1-11.7 h across units (median 5.0), sd 3.3-6.1 h, and **a share
of 0.071-0.416 (median 0.204) placed in SEQUESTERED compartments at t = 0**,
against a floor of 0.024 for brand-new rings. Four units (DSM265,
SJ733IBSMCS.2300, MMV048_PartB, Piperaquine) exceed 0.27; for DSM265, 39%
of the starting mass is at ages over 30 h (package check).

**Why.** The start is a symmetric Beta over the whole cycle, wrapped. With
the mode at 1-5 h its left half wraps to the END of the previous cycle, so
the model reads part of the inoculum as schizonts that burst within hours
and multiply by `R`. A ring-only inoculum cannot contain them. That share
trades directly against `log10_total0` and `R`, which these data already
fail to identify (2026-09-24), and against `b_shape`.

**From the primary sources** (added later the same day, once Lucas supplied
the PDFs; `references.md`). Cheng et al. 1997 give the donors: both bled 6 h
after onset of high fever, 12.5-13.5 days after the first bites, at 18 and
290 parasites per uL; 3D7-V2, the bank behind every study in these data, is
volunteer 2's (Woolley et al. 2021). **Neither paper reports the stage
composition of 3D7-V2**, so the ring-only argument still rests on the
Glycerolyte restriction and on venous blood holding only circulating iRBCs;
Woolley et al. do show that inocula are DOSED on ring-stage counts, and
that their cultured replacement bank was 96% ring-stage.

Cheng et al. also fitted their own growth model with "two broods of
parasites separated by 24 hr", parasites past 24 h taken as sequestered,
and found **39% dividing in the first 24 hr** under a 48 h cycle. **Do not
read that 39% as a measurement of the inoculum**: it is a two-parameter
device fitted to five growth curves under a cycle length now known to be
wrong by 6-9 h, and it contradicts the ring-only argument it would have to
share a model with. The comparable quantity from this fit, the share of
t = 0 mass at ages above `cycle_length` − 24 h, runs 0.016 to 0.400 across
the 14 units, against 0.21 (39 h cycle) to 0.03 (45 h) for a
circulating-only inoculum from an asynchronous donor. Recorded for the
record, not as a constraint.

**A second, independent bound on `n_c`, from the donor's own history.** The
donor's blood stage ran from first detection (day 5.5-6.5) to collection
(day 12.5-13.5), about 6-8 days or **3.5-5 cycles**. Under the Erlang chain
that alone gives a per-lineage age variance of k_donor / `n_c` cycles², to
which liver-release spread adds and the circulating window and freezing
subtract. If the inoculum carries at least that, then a unit whose total
variance V at 168 h is fixed by the data (2026-10-09) needs
**`n_c` >= (k_donor + 168 / `cycle_length`) / V**. Over the 14 units the
median is **358 (k 3.5), 405 (k 4.5), 429 (k 5.0)**; for MMV048_PIB.1800,
456-548. Halving the donor's contribution for a half-finished rupture wave
(a half-normal keeps 0.36 of the variance) lowers the medians to 255-280 and
MMV048_PIB to 319-352. **Soft, and per-lineage rather than population**
(see "The total-spread formula"), but it is the second line of evidence
after Park et al. that points above `n_c` 384 rather than below.

**What it suggests, not yet tested.** (1) Share one t = 0 age distribution
across all 14 units instead of 14 free ones. (2) Confine it to the
circulating window, either by a one-sided distribution on [0, ~23 h] in
place of the wrapped full-cycle Beta, or by priors that keep the mode near
the middle of the ring window and the mass past ~23 h near zero. (3) Minor:
`generate_starts` splits each starting age into circulating and sequestered
by y(age), but an injected inoculum is all circulating at t = 0. Whether
(1)-(2) narrow the `b_shape`/`n_c` trade-off is the open question; the
simulations' truth (MMV048_PIB: mode 11.7 h, sd 3.3 h, 0.019 of mass past
18.6 h) already satisfies them, so they would not change those results.

### Trough-depth predictive check, 2026-11-02: it reads the stage-spread mismatch almost perfectly across cells, and still cannot pick a model for one dataset

Lucas asked for a check targeted at the oscillation rather than the total
predictive density. Built as `_scripts/unitsim-trough.R` and run on the 1320
fixed-`b_shape`, truth-centred-prior fits of the fixed-pin grid (1313 pass);
output `_data/unitsim-read-trough-2026-11-02.txt`. No refitting: each draw's
mean trajectory is recovered from the model's own `log_lik` (a normal
density, so it gives the distance to the trajectory, and the 4-6 observations
sharing each time fix the sign), checked against a direct
`generate_starts` + `mat_exp_series` trajectory to 5e-13
(`_data/unitsim-check-trough-2026-11-02.txt`).

Statistic, fixed before scoring: on log10(y + 1) over the unit's
observations, remove an OLS line in time, take T = max − min of the
residuals (peak-to-trough range); p = P(T_replicate >= T_observed) over
draws. p near 1 means the model oscillates too deeply (stage spread too
narrow), near 0 too shallow, 0.5 calibrated.

**It measures the right thing.** Spearman over the 11 cells of a window
between the cell's mean p and its total stage-spread mismatch at 168 h:
**−0.99 (168 h window) and −0.95 (192 h)**; against the cell's mean
`cycle_length` bias, **−0.96 and −1.00**. The ordering is physical: the
widest-spread cell (`b_shape` half, fit `n_c` 288) has p 0.30-0.35, the
narrowest (`b_shape` x2, fit 512) 0.68-0.70.

**It is offset as a calibration criterion.** Mean p crosses 0.5 at a spread
mismatch of **+0.0097 cycles at the 168 h window** and +0.0013 at 192 h, not
at 0. At 168 h, therefore, "best calibrated" is a cell with too much spread,
which is biased long: the two cells with mean |p − 0.5| smallest there are
`truth`/fit 288 (0.022, bias +1.38 h) and `half`/fit 512 (0.018, +2.00 h),
not the true model (0.066, +0.64 h).

**Per dataset it is worse than a random pick.** Selecting the candidate with
the smallest |p − 0.5| (means over 60 replicates, |bias| in hours):

| window | trough check | elpd | true model | least biased | random pick | trough beats elpd |
|---|---|---|---|---|---|---|
| 168 | 1.73 | 1.43 | 1.00 | 0.29 | 1.44 | 20 of 60 |
| 192 | 1.12 | 1.03 | 0.57 | 0.11 | 0.96 | 26 of 60 |

The failure mode is visible in which cell gets chosen: `half`/fit 288, the
most biased cell of all (+2.89, +2.18 h), is chosen most often (14 and 11 of
60). Its p is both offset and noisy, so it lands near 0.5 by chance more
often than better cells do. **Choosing on |p − 0.5| per dataset rewards a
noisy statistic**, which is a general hazard of calibration-based selection,
not a quirk of this check.

**Reading.** The oscillation does carry the information: averaged over 60
replicates the check orders the candidates by spread mismatch almost
perfectly, which elpd never came close to doing (rank correlation with
|bias| −0.23). But one dataset of 34-46 observations does not pin the
statistic down well enough to choose, and the criterion needs a calibration
offset estimated from somewhere else. For the real data this means a
trough-depth check can say whether a fitted model oscillates too deeply or
too shallowly ACROSS the 14 units, but not which `n_c` to use from one unit.

### What the literature can and cannot anchor, 2026-11-02: `n_c` has one external anchor, and it points above 384; `sd_iRBC` has none

After the fixed-pin grid showed the data cannot rank fixed (`b_shape`, `n_c`)
pairs, Lucas supplied the papers (`_data/new-info/`, gitignored). Numbers and
derivations: `_scripts/unitsim-external-anchors.R`,
`_data/unitsim-read-anchors-2026-11-02.txt`; sources in `references.md`.

**The two kinds of cycle-period variability, only one of which is `n_c`.**
In the Erlang chain one parasite crosses `n_c` exponential compartments per
cycle, so its cycle duration has CV = 1 / sqrt(`n_c`), redrawn independently
each cycle, and the population spread grows as sqrt(cycles). The other kind
is persistent: each parasite keeps its own period and the spread grows
LINEARLY in cycles. **The model has no term for the persistent kind** — it
can only absorb it into `b_shape` and `n_c`.

| `n_c` | 96 | 192 | 288 | 384 | 512 | 768 | 1024 |
|---|---|---|---|---|---|---|---|
| implied CV of one cycle | 10.2% | 7.2% | 5.9% | 5.1% | 4.4% | 3.6% | 3.1% |
| sd at `cycle_length` 42.844 h | 4.37 | 3.09 | 2.52 | 2.19 | 1.89 | 1.55 | 1.34 |

**Smith et al. (2020) Table S6 is the persistent kind, so it is not an anchor
for `n_c`.** Their supplement says they "assume each parasite has a constant
natural IEC frequency" and do not model cycle-over-cycle variability. 3D7's
CoV is 2.76% (2.76-4.20% over +/- 1 h on the mean period); read as
1 / sqrt(`n_c`) that would say `n_c` 1313, and that reading is wrong. 3D7 is
also the worst-fitting of their five strains (model error 1.16-1.59 against
0.168-0.647).

**Park et al. (2020) is the anchor.** Time-lapse microscopy of single
3D7HT-GFP parasites, burst to burst, splitting the interval into founder
(persistent, `sigma_i`) and sibling (per cycle, `sigma_k`) parts. Only
`sigma_k` is what `n_c` represents:

| Park et al., Table 1 | mean period | `sigma_k` (per cycle) | CV | implied `n_c` | `sigma_i` (persistent) |
|---|---|---|---|---|---|
| synchronized rep 1 | 54.0 h | 1.7 h | 3.15% | 1009 | 2.9 h |
| synchronized rep 2 | 57.3 h | 2.7 h | 4.71% | 450 | 2.7 h |
| unsynchronized rep 1 | 57.5 h | 5.0 h | 8.70% | 132 | 4.9 h |

- **Both synchronized replicates put `n_c` above 384** (450 and 1009), the
  current setting; **the unsynchronized replicate gives 132**, below it.
  The synchronized ones are the right analogue because the IBSM inoculum is
  ring-selected (circulating-only, and Glycerolyte kills everything but
  rings), which is the mechanism Park's own Discussion proposes for the
  two-fold variance reduction they see under sorbitol synchronization. That
  ground is deliberately NOT the infection's observed synchrony, which would
  be circular. Both caveats in `references.md`: ring selection is their
  speculation, and the reduction may not persist past the first cycle, while
  these data sit in cycles 1.6-4.8. **Persistence cannot be checked**:
  Park's imaging stopped at 80+ h against a ~55 h cycle, so every lineage
  has exactly one burst-to-burst interval and their Dryad dataset holds
  only those; the real data's own decay-law test (2026-10-08) could not
  distinguish sqrt(cycles) from linear either. A standing limitation.
- **The persistent part is as large as the per-cycle part** (`sigma_i` 2.7-2.9
  h against `sigma_k` 1.7-2.7 h in the synchronized replicates). This is
  direct evidence for the component the 2026-10-08 decay-law test could not
  detect in these data — not a reason to revisit the IPM decision
  (`ipm-decision.md`), which rests on the profiles saturating, but it does
  say the missing term is real rather than hypothetical.
- Caveats: in vitro; mean periods 54-57 h under the microscope against
  ~39-43 h expected, attributed to culture conditions after GFP burden and
  photo-toxicity were ruled out (their Fig. S4); n = 3 replicates, no
  interval given on `sigma_k`.

**`b_shape` has no measurement yet.** What it implies is a window for the
inoculum's ages: 20.10 implies 99% of the first wave bursting over 16.8 h,
40.20 over 12.1 h, 400 over 3.9 h; Greischar & Childs's "synchronous"
assumption of 9 h implies `b_shape` ~74. Nothing in these papers measures the
QIMR-B inoculum's stage spread.

**How long the ring stage is, which sets the support** (2026-11-09;
`_scripts/ring-stage-window.R`, `_data/ring-stage-window-2026-11-09.txt`).
Two independent sources agree for 3D7: Smith et al.'s fitted
ring-to-trophozoite transition at **0.312 of the cycle**, and Llinas et
al.'s hourly staging read off their Figure 1, where ring percent crosses
the trophozoite curve at **0.299** and is gone by 0.326. **At a 48 h cycle
that is rings to 14-16 h**; at the cycle lengths these data fit (39.4-45.6
h), **0-12.3 to 0-14.8 h**. 3D7 has the shortest ring stage of Smith's five
strains, which run 0.312 to 0.571.

That is **60-65% of the circulating window** the design currently uses
(24 h), and the two are different constraints: circulating extends past the
rings into early trophozoites, since sequestration is a trophozoite
property and the model's own curve has half-sequestration at 18.58 h, while
Glycerolyte freezing admits only rings. If the ring-only argument holds the
window should be ~13 h, not 24, and the fitted starts (modal ages 1.1-11.7
h, sd 3.3-6.1 h) sit further outside it than reported above.

**`sd_iRBC` has no anchor in the released data.** Wöckner et al. ran samples
in duplicate or triplicate and **geometrically averaged them on the log10
scale before release**, so the technical replicate spread is not recoverable
from Supplementary Table 2. Getting it would mean asking QIMR-B for the
per-replicate values.

### Single-unit fixed-pin grid, read 2026-11-02: bias follows the spread mismatch, and choosing by elpd is no better than choosing at random

SLURM 32439 (2026-10-29 11:12 to 10-31 21:08, 75% of the node by Lucas's
exception), 4800 chains; merged with `_data/unitsim/unitsim-run-9.R`; elpd
by `_scripts/unitsim-diag.R`; read with `_scripts/unitsim-pins-read.R`,
output `_data/unitsim-read-pins-2026-11-02.txt`. Design and reading rule in
the `unitsim.R` header ("FIXED-PIN GRID"): the main study's gen `n_c` 384
datasets, `b_shape` always fixed (truth 20.10, x2, half, and the pin that
matches the truth's total stage spread at 168 h), fit `n_c` 288 / 384 / 512,
both windows, `cycle_length` prior centred at the truth; 11 candidate fits
per dataset, the true model (truth pin, fit 384) being the prior arm's fixed
fits. **1193 of 1200 new fits pass; every cell readable.**

Cells: bias = posterior mean `cycle_length` minus the 42.84 h truth, hours,
mean over passing fits (58-60 of 60), positive = long; spread mismatch =
the fit's total stage-spread sd at 168 h from its pin and fit `n_c` minus the
truth's 0.1276 cycles (formula; matched pairs checked against the model in
"The total-spread formula").

| fit `n_c` | pin | spread mismatch | bias, 168 h | bias, 192 h |
|---|---|---|---|---|
| 288 | half | +0.032 | +2.89 | +2.18 |
| 288 | truth | +0.013 | +1.38 | +1.00 |
| 288 | x2 | +0.002 | +0.42 | +0.37 |
| 288 | match (46.41) | 0 | +0.28 | +0.27 |
| 384 | half | +0.021 | +2.47 | +1.61 |
| 384 | truth (true model) | 0 | +0.64 | +0.37 |
| 384 | x2 | −0.012 | −0.36 | −0.41 |
| 512 | half | +0.012 | +2.00 | +1.17 |
| 512 | match (14.00) | 0 | +0.93 | +0.45 |
| 512 | truth | −0.010 | +0.05 | −0.22 |
| 512 | x2 | −0.024 | −0.92 | −1.13 |

- **Bias follows the spread mismatch**: too much spread long, too little
  short, across pins and fit `n_c`. At zero mismatch it still varies
  (+0.27 to +0.93 h), so the split between initial and accumulated spread
  matters a little too.
- **The least-biased cell is not the true model**: the matched pin at fit
  `n_c` 288 (+0.28, +0.27) beats it (+0.64, +0.37).

**Selection.** Per (window, rep), candidates = passing fits (10.9 of 11 on
average). Means over 60 reps; |bias| in hours:

| window | true model selected | least-biased selected | |bias| of selected | |bias| of true model | |bias| of least biased | |bias|, random pick | candidates within 2 se of the best |
|---|---|---|---|---|---|---|---|
| 168 | 3 of 60 | 10 of 60 | 1.43 | 1.00 | 0.29 | 1.44 | 10.5 of 10.9 |
| 192 | 1 of 60 | 2 of 60 | 1.03 | 0.57 | 0.11 | 0.96 | 10.7 of 11.0 |

- **elpd_loo cannot tell these candidates apart**: in a typical dataset
  every candidate is within 2 se of the best. The selected cell is spread
  across all 11, the worst (`b_shape` half) included, and the true model is
  picked less often than chance (1/11 = 5.5 of 60).
- **Choosing by elpd gives the bias of a random pick** (1.43 against 1.44
  h; 1.03 against 0.96), worse than the true model's.
- The Spearman correlation over candidates between elpd and |bias| averages
  −0.23 and −0.22: slightly in the right direction, too weak to act on.
- In-sample log-likelihood (display only) is no better: |bias| of the
  selected 1.28 and 0.93 h.
- `rand_absbias` was added to the reader after the read, as display.

**Reading.** In this unit the data cannot rank fixed (`b_shape`, `n_c`)
pairs, even with the truth among them and the prior at the truth, while the
choice moves mean bias across a 3.3-3.8 h range. The ranking that matters for bias
is the total spread, which the data fix only loosely. Scope: one unit, 6
series, no hierarchy.

### The total-spread formula behind the `b_shape` mappings, checked 2026-10-29: exact per lineage; matched pairs agree in the model's own population at 168 h

The mappings (gen 1024 truth; the fixed-pin grid's spread-matched pins)
solve var_init(b') + k / n_c' = var_init(b) + k / n_c at t = 168 h, with
var_init(b) = 1 / (4 (2b + 1)) (variance of a Beta(b, b) start) and k = t /
cycle_length (Poisson progress through n_c compartments adds variance k /
n_c in cycles^2). Checked against the model's own stage distribution
(`_scripts/unitsim-spread-check.R`, `_data/unitsim-check-spread-2026-10-29.txt`):
state(t) = expm(A t) y0 from the package's `build_A` and `generate_starts`
at the main truth, circulating + sequestered per stage, spread as a
wrapped-normal sd in cycles.

- **Per lineage (R = 1) the formula is exact** to 0.0007 sd at every time
  and pair.
- **The population (R 13.87) departs from it by −0.031 to +0.066 sd**, and
  not monotonically in time: the R-fold multiplication at the cycle end
  weights lineages that have passed it, so the population's spread depends
  on where the cohort sits relative to that point (it falls below the
  start at 72 h for the reference and jumps at 192 h).
- **The matched pairs still agree in that population spread at 168 h**:
  differences from the reference (`b_shape` 20.10, `n_c` 384) of +0.0024
  (gen 1024 mapping, 9.54), +0.0004 (match pin at 512, 14.00), and 0.0000
  (match pin at 288, 46.41), against +0.0087 and −0.0073 for the truth pin
  unmatched at 288 and 512. Away from 168 h they diverge: up to 0.034 at
  t = 0 (by construction), 0.015 at 72 h, 0.0065 at 192 h.

So the mappings do what they claim at 168 h in the model's own terms, but
"total spread" of the population is phase-dependent and the formula's
absolute values describe lineages, not the population.

### Single-unit wider production prior, read 2026-10-28: width matters little; the truth-centred arm's shift was mostly its centre

SLURM 32435 (submitted 2026-10-27 09:44, 23.8 h), 1920 chains; merged with
`_data/unitsim/unitsim-run-8.R`; read with `_scripts/unitsim-read.R`, output
`_data/unitsim-read-study-2026-10-28.txt`. Design in the `unitsim.R` header
("WIDER PRODUCTION PRIOR"): the main study's 480 datasets refitted with the
`cycle_length` prior still centred at 48 h, `sd_logit_cl` 1.49 instead of 1,
i.e. 2.99 h sd in hours instead of 1.99 (Lucas's 3 h cap). **477 of 480
pass**; the 3 failures are fixed-`b_shape` fits at true `n_c` 384, all
marginal (max R-hat 1.06-1.13).

Cells: bias = posterior mean `cycle_length` minus the 42.84 h truth, hours,
mean over passing fits (57-60); "wide − prod" = paired difference of
posterior means on identical data, both passing, mean (se) over pairs,
negative = the wider prior gives a shorter estimate.

| window | true `n_c` | `b_shape` | bias, production | bias, wide | wide − prod |
|---|---|---|---|---|---|
| 168 | 384 | estimated | +4.28 | +4.31 | +0.04 (0.05) |
| 168 | 384 | fixed | +2.16 | +1.68 | −0.41 (0.04) |
| 168 | 1024 | estimated | +4.21 | +4.10 | −0.11 (0.06) |
| 168 | 1024 | fixed | +3.76 | +3.55 | −0.21 (0.05) |
| 192 | 384 | estimated | +2.29 | +2.09 | −0.20 (0.02) |
| 192 | 384 | fixed | +0.65 | +0.49 | −0.14 (0.01) |
| 192 | 1024 | estimated | +3.20 | +3.00 | −0.17 (0.03) |
| 192 | 1024 | fixed | +2.38 | +2.18 | −0.20 (0.01) |

- **Widening the prior by half moves the estimate by +0.04 to −0.41 h.**
  The truth-centred arm (centre 48 → 42.84 h, width 1.99 → 3.12 h) moved
  it by −0.28 to −2.69 h. Its width change was about the one tested here,
  so most of its shift was the centre. This is approximate: the width
  effect was measured at a 48 h centre, not at 42.84 h.
- At the real 168 h schedule with `b_shape` estimated the posterior is
  still close to the prior: median of posterior means 47.52 h against the
  wide prior's mean of 46.93 h; posterior sd 2.09 h against 3.00. The data
  narrow the wider prior more than they narrowed production's (1.85
  against 1.99), and pull it long.

### Single-unit: can the data pick out the less-biased fits? 2026-10-27, exploratory: barely, and not reliably

Lucas's question: do the less-biased fits (`b_shape` fixed at the truth;
`cycle_length` prior centred at the truth) show diagnostics that would mark
them as better models? No reading rule was fixed in advance. Script
`_scripts/unitsim-diag.R` (log_lik recomputed from the saved draws with
`rstan::gqs`, checked against an independent R computation to 3e-12:
`_data/unitsim-check-diag-2026-10-27.txt`); output
`_data/unitsim-read-diag-2026-10-27.txt`. All 1680 fits of the main study
and arms (a)-(c); comparisons are paired on identical data, both fits
passing. Pareto k > 0.7 in 105 fits, 1-7 per cell of 60, almost all
<= 1.0 (one observation each), so it does not drive the comparisons.

**Sampler diagnostics do not separate them.** Divergences 0.07-0.38% and
no iteration at the treedepth cap in every cell; per-chain `lp__` means
within 0.4 on average. Fixed fits take fewer leapfrog steps (64-87 against 75-102
per iteration), which follows from one parameter fewer, not from being
right. `lp__` itself is not comparable between models with different
parameters or priors.

**Fixed at truth − estimated, PSIS-LOO.** Cells: d_elpd = elpd_loo(fix) −
elpd_loo(est), log predictive density summed over the unit's 34 or 46
observations, positive = fix predicts better; mean over pairs; "favours" =
pairs with d_elpd > 0; "clear" = pairs beyond 2 se of their own pointwise
difference (for, against); "less biased" = pairs where fix has smaller
|bias|. Main truth, production prior:

| window | gen `n_c` | pairs | less biased | d_elpd | favours | clear (for / against) |
|---|---|---|---|---|---|---|
| 168 | 384 | 58 | 58 | +0.28 | 36 | 10 / 2 |
| 168 | 1024 | 60 | 41 | +0.05 | 36 | 8 / 1 |
| 192 | 384 | 60 | 59 | +1.20 | 48 | 13 / 0 |
| 192 | 1024 | 59 | 47 | +0.17 | 39 | 12 / 0 |

- On average elpd leans toward fixing at the truth, but per replicate the
  difference is under ~1 unit, against a per-pair se of 0.5-1.6, and is
  clear in 8-13 of 60. One real dataset would rarely settle it.
- **At the low-synchrony truth it points the wrong way**: fix is less
  biased in 40-54 of 60 pairs per cell, but mean d_elpd is −0.01 to −0.34
  and favours fix in only 20-33.
- The size of the elpd difference does not track the size of the bias
  difference: correlations over pairs run −0.48 to +0.66 with no
  consistent sign.
- Savage-Dickey log Bayes factor, fixed at truth : estimated, cell means:
  −0.21 to +0.32 under the production prior (main truth, and low synchrony
  at gen 384); +0.62 and +0.79 for low synchrony at gen 1024; +0.27 to
  +1.29 with the prior at the truth; +1.3 to +1.6 for the unmapped arm. Under 1 log unit is a
  factor under 2.7, not worth more than a mention by the usual scale.

**Truth-centred − production prior.** elpd favours the truth-centred prior
in 51-59 of 60 pairs per cell (mean +0.24 to +0.96) but clearly in 0-12.
The log Bayes factor, truth-centred : production (importance-weighted from
the production posterior; the reverse estimate agrees to within 0.03 in
cell means), is **negative at the real 168 h schedule with `b_shape`
estimated**: −0.23 and −0.14, positive in 18 of 60. There the marginal
likelihood mildly prefers the 48 h prior that gives 2.5-2.7 h more bias. Two
reasons, neither separable here: the likelihood itself peaks long (the
residual bias with the prior at the truth), and the truth-centred prior is
wider in hours (3.12 against 1.99 h sd), which a Bayes factor penalises
when the data are weak. Elsewhere −0.03 to +1.34.

**Reading.** With the truth among the candidates, which real data never
offer, the standard model-comparison measures lean toward the less-biased
fit on average over 60 replicates, are rarely decisive in one, and in two
places lean the other way. Nothing here would let a single fit be flagged
as less biased.

### Single-unit, `b_shape` not mapped across gen `n_c`, read 2026-10-27: a slower true desynchronisation biases long, and the bias grows with the window

SLURM 32432 (submitted 2026-10-26 15:42, 12.2 h), 960 chains; merged with
`_data/unitsim/unitsim-run-7.R`; read with `_scripts/unitsim-read.R`, output
`_data/unitsim-read-study-2026-10-27.txt`. Design in the `unitsim.R` header
("b_shape NOT MAPPED"): the main truth, production prior, but at gen `n_c`
1024 `b_shape` stays at 20.10 instead of the mapped 9.54. Both gen `n_c` then
start equally synchronous and gen 1024 desynchronises more slowly; true total
stage spread at 168 h is 0.0995 cycles (sd) against 0.1276 at gen 384. Only
the four gen 1024 cells were fitted (gen 384 would repeat the main study).
**240 of 240 pass.** The fit is `n_c` 384, so its desynchronisation rate is
too fast for these data.

Cells: over passing fits (60 of 60 each). bias = posterior mean
`cycle_length` minus the 42.84 h truth, hours, positive = long, mean (se
0.11-0.16); cover80 in brackets (nominal 0.80). Unpaired across columns; the
main-study columns are repeated from `_data/unitsim-read-study-2026-10-23.txt`.

| window | `b_shape` | not mapped, gen 1024 | main, gen 1024 (mapped 9.54) | main, gen 384 |
|---|---|---|---|---|
| 168 | estimated | +4.28 (0.02) | +4.21 (0.12) | +4.28 (0.08) |
| 168 | fixed | +3.15 (0.15) | +3.76 (0.10) | +2.16 (0.59) |
| 192 | estimated | +4.38 (0.00) | +3.20 (0.17) | +2.29 (0.25) |
| 192 | fixed | +3.00 (0.03) | +2.38 (0.07) | +0.65 (0.72) |

Paired differences of bias, same noise draws, both fits passing (58-60
pairs). Mean (se), hours:

| window | `b_shape` | not mapped gen 1024 − main gen 384 (only true `n_c` differs) | not mapped − main, gen 1024 (only true `b_shape` differs) |
|---|---|---|---|
| 168 | estimated | −0.00 (0.04) | +0.07 (0.05) |
| 168 | fixed | +1.00 (0.06) | −0.61 (0.07) |
| 192 | estimated | +2.09 (0.07) | +1.21 (0.07) |
| 192 | fixed | +2.35 (0.04) | +0.62 (0.04) |

- **A truth that desynchronises more slowly than the fitted `n_c` biases
  `cycle_length` long, and more so with the longer window.** With only the
  true `n_c` changed, the bias rises by +2.1 to +2.4 h at the 192 h window;
  at 168 h it rises by +1.0 h with `b_shape` fixed and not at all with it
  estimated.
- **The longer window no longer helps.** w192 − w168 (paired, identical
  noise on the shared observations): +0.10 (se 0.11) estimated, −0.15
  (0.12) fixed, against −1.0 to −2.0 h in the main study.
- **With `b_shape` estimated the posterior is the prior at either window**:
  medians of posterior means 47.37 and 47.34 h against the prior's mean of
  47.43 h; posterior sds 1.75 and 1.50 h against 1.99.
- **Posterior `b_shape`** (estimated arm) averages log(posterior mean /
  20.10) = −0.30 to −0.34, against −0.56 to −0.61 in the main gen 384 cells
  (unpaired): higher, consistent with the fit adding initial synchrony to
  offset its too-fast desynchronisation, but still below the truth under
  the lognormal(2, 0.5) prior.
- Fixing `b_shape` at the true 20.10 does not remove a nuisance here: with
  the fitted `n_c` wrong, 20.10 is not the best-fitting value. est − fix is
  +1.13 (0.09) h at 168 and +1.38 (0.09) h at 192.

Scope as before: one unit, no hierarchy; production prior only.

### Single-unit follow-ups, read 2026-10-26: the prior's 48 h centre is the largest piece; a long bias remains with the prior at the truth

SLURM 32426 (prior arm) and 32428 (low-synchrony truth), all 3840 chains
finished; merged with `_data/unitsim/unitsim-run-6.R`; read with
`_scripts/unitsim-read.R`, output `_data/unitsim-read-study-2026-10-26.txt`
(which repeats the main study's cells). Designs in the `unitsim.R` header:
the prior arm refits the main study's 480 datasets with the `cycle_length`
prior centred at the truth (42.84 h, same `sd_logit_cl` 1; NOT the same width in hours, see the correction below); the low-synchrony arm
keeps the main truth with only `b_shape` changed to 5.86 (4.30 at gen
1024), production prior. All 48 cells readable; 1435 of 1440 fits pass (corrected 2026-10-27 from 1437: main 477, prior arm 479, low synchrony 479).

Cells: over passing fits (58-60 of 60). bias = posterior mean
`cycle_length` minus the 42.84 h truth, hours, positive = long, mean (se
0.08-0.21); cover80 as before (nominal 0.80). Unpaired across columns.

| window | gen `n_c` | `b_shape` | main, prod prior | main, prior at truth | low synchrony, prod prior |
|---|---|---|---|---|---|
| 168 | 384 | estimated | +4.28 (cover 0.08) | +1.79 (0.62) | +3.59 (0.38) |
| 168 | 384 | fixed | +2.16 (0.59) | +0.64 (0.80) | +2.67 (0.50) |
| 168 | 1024 | estimated | +4.21 (0.12) | +1.52 (0.73) | +2.95 (0.62) |
| 168 | 1024 | fixed | +3.76 (0.10) | +1.74 (0.42) | +2.63 (0.52) |
| 192 | 384 | estimated | +2.29 (0.25) | +1.26 (0.53) | +2.30 (0.53) |
| 192 | 384 | fixed | +0.65 (0.72) | +0.37 (0.85) | +1.02 (0.75) |
| 192 | 1024 | estimated | +3.20 (0.17) | +1.70 (0.38) | +2.35 (0.61) |
| 192 | 1024 | fixed | +2.38 (0.07) | +1.63 (0.15) | +1.54 (0.57) |

**Prior location.** Paired on identical data, centring the prior at the
truth instead of 48 h shortens the estimate in every pair (480 of 480 that
both passed): by 2.5-2.7 h at the 168 h window with `b_shape` estimated,
1.0-1.5 h at 192 h estimated, and 0.3-2.0 h with `b_shape` fixed. In this
unit the production prior's centre is the largest single source of the
bias.

*Correction, 2026-10-26: this contrast moves the prior's width as well as
its centre.* The same `sd_logit_cl` is a different width in hours because
the logit map is steep near the 50 h bound: prior sd 1.99 h centred at 48 h,
3.12 h centred at 42.84 h (`_scripts/unitsim-flatprior-shapes.R`,
`_data/unitsim-read-flatprior-shapes-2026-10-26.txt`). The shift above is
the effect of centre and width together; "the prior's centre" should read
"the production prior". The residual paragraph is unaffected: a prior
centred at the truth leaves a no-information posterior at the truth
whatever its width. *Resolved 2026-10-28:* widening the production prior
by a similar amount (1.99 to 2.99 h) moves the estimate by only +0.04 to
−0.41 h ("Single-unit wider production prior"), so the shift here is mostly
the centre.

**What remains with the prior at the truth** is still long: +1.3 to +1.8 h
with `b_shape` estimated, +0.4 to +0.6 h with `b_shape` fixed at the right
`n_c`, +1.6 to +1.7 h with `b_shape` fixed when the true `n_c` is 1024.
With the prior's centre at the truth, a posterior that learned nothing
would sit at the truth, so this residual comes from the likelihood and the
other parameters. Estimating `b_shape` costs +0.9 to +1.1 h of it at the
right `n_c` (paired est - fix), ~0 when the true `n_c` is 1024; a true `n_c`
of 1024 fitted at 384 adds +1.1 to +1.3 h with `b_shape` fixed (paired,
same window). The window effect mostly disappears (192 - 168 h: −0.5 to
+0.2 h, against −1.0 to −2.0 under the production prior), so the earlier
window effect was mostly the longer window resisting the prior.

**Low synchrony** (`b_shape` 5.86 instead of 20.10, production prior): still
long everywhere (+1.0 to +3.6 h); paired against the main truth (same
noise), −1.3 to +0.5 h. The cost of estimating `b_shape` is smaller (+0.3
to +1.3 h against +0.5 to +2.1 h) and a true `n_c` of 1024 matters less
(−0.6 to +0.5 h against −0.1 to +1.7 h). Posterior sds are 1.5-2.3 h, near
the prior's 1.99, so these data inform `cycle_length` even less.

**Scope**, as for the main study: one unit, 6 series, no hierarchy; a prior
centred at the truth is a diagnostic, not available for real data. These
are not corrections for the full-model 41.82 h.

### Single-unit study, read 2026-10-23: for MMV048_PIB's schedule the `cycle_length` posterior is mostly the prior

SLURM 32423 (2026-10-22/23, 22.9 h, all 1920 chains finished). Design and
reading rule: `_scripts/unitsim.R` header (one unit, MMV048_PIB.1800, one
truth: `cycle_length` 42.84 h, `b_shape` 20.10 at gen `n_c` 384 / 9.54 at
1024; its six real series to 168 h (`w168`) or extended to 192 h (`w192`);
fit `pooled_both` at `n_c` 384). Reader `_scripts/unitsim-read.R`, output
`_data/unitsim-read-study-2026-10-23.txt`. A reader bug made the first
per-cell table wrong (see `gotchas.md`); the output file is the corrected
run, and the cells were recomputed independently.

**Gate: 477 of 480 fits pass; every cell is readable.** Fixed `b_shape`
passes 238 of 240 within one unit, so the full model's fixed-`b_shape`
failures at `n_c` 384 (1 of 25 passed) come from fitting units jointly, not
from one trajectory.

Cells: over passing fits of 60. bias = posterior mean `cycle_length` minus
the 42.84 h truth, hours, positive = long, mean (se); cover80 = share whose
central 80% interval holds the truth (nominal 0.80); post mean / sd =
median of posterior means and mean of posterior sds, hours. Unpaired across
cells. The prior alone (logit-normal centred 48 h, `sd_logit_cl` 1, on
35-50 h) has mean 47.43 h, sd 1.99 h, and puts 3.8% below the truth.

| window | gen `n_c` | `b_shape` | pass | bias (se) | cover80 | post mean / sd |
|---|---|---|---|---|---|---|
| 168 | 384 | estimated | 60 | +4.28 (0.13) | 0.08 | 47.34 / 1.85 |
| 168 | 384 | fixed at truth | 58 | +2.16 (0.19) | 0.59 | 45.07 / 1.75 |
| 168 | 1024 | estimated | 60 | +4.21 (0.13) | 0.12 | 47.28 / 1.90 |
| 168 | 1024 | fixed at truth | 60 | +3.76 (0.17) | 0.10 | 46.82 / 1.72 |
| 192 | 384 | estimated | 60 | +2.29 (0.15) | 0.25 | 45.17 / 1.50 |
| 192 | 384 | fixed at truth | 60 | +0.65 (0.09) | 0.72 | 43.50 / 0.78 |
| 192 | 1024 | estimated | 59 | +3.20 (0.16) | 0.17 | 46.36 / 1.67 |
| 192 | 1024 | fixed at truth | 60 | +2.38 (0.13) | 0.07 | 45.12 / 1.25 |

**With the real 168 h schedule and `b_shape` estimated, the posterior is
close to the prior** (mean 47.3 against 47.4 h, sd 1.85-1.90 against 1.99),
so the +4.2 h bias is the prior's pull on a `cycle_length` the data barely
inform, and the 80% intervals hold the truth in only 8-12% of fits. Every
cell is biased long (+0.65 to +4.28 h). The design does not separate the
prior from the likelihood; that would need a prior arm.

Paired contrasts (same replicate's noise; both fits passing; hours; mean
(se), and how many of the pairs are negative):

| contrast | where | mean (se) | negative |
|---|---|---|---|
| w192 - w168 | gen 384, estimated | −1.99 (0.15) | 56 of 60 |
| w192 - w168 | gen 384, fixed | −1.51 (0.15) | 54 of 58 |
| w192 - w168 | gen 1024, estimated | −1.03 (0.16) | 48 of 59 |
| w192 - w168 | gen 1024, fixed | −1.38 (0.14) | 54 of 60 |
| estimated - fixed | w168, gen 384 | +2.08 (0.11) | 0 of 58 |
| estimated - fixed | w168, gen 1024 | +0.45 (0.10) | 19 of 60 |
| estimated - fixed | w192, gen 384 | +1.64 (0.13) | 0 of 60 |
| estimated - fixed | w192, gen 1024 | +0.82 (0.12) | 12 of 59 |
| gen 1024 - 384 (bias) | w168, estimated | −0.07 (0.02) | 46 of 60 |
| gen 1024 - 384 (bias) | w168, fixed | +1.56 (0.07) | 0 of 58 |
| gen 1024 - 384 (bias) | w192, estimated | +0.89 (0.04) | 0 of 59 |
| gen 1024 - 384 (bias) | w192, fixed | +1.73 (0.06) | 0 of 60 |

- **Extending the window to 192 h shortens the estimate by 1.0-2.0 h** in
  every arm, but leaves it biased long.
- **Estimating `b_shape` costs +1.6 to +2.1 h when the fit's `n_c` is
  right** (gen 384), +0.5 to +0.8 h when the truth is 1024.
- **A true `n_c` of 1024 fitted at 384 adds +0.9 to +1.7 h**, except with
  the 168 h window and `b_shape` estimated, where the posterior is already at
  the prior and has nowhere further to go (−0.07 h).

**Scope.** One unit, one truth, the most synchronous of the 14 (`b_shape`
20.10), with 6 series and no hierarchy. In the full model the trials share
a hierarchical `cycle_length` prior and 13 trials inform its centre, so the
prior's pull on any one trial is not this one; these numbers are not a
correction for the 41.82 h full-model estimate. Chains took a median
0.13-0.17 h (estimated) and 0.25-0.29 h (fixed); divergences 0.16-0.37%.

### Second simulation study and single-unit study: set up 2026-10-21; the estimated-`b_shape` fit at `n_c` 384 costs ~24 h per chain

**What was agreed (Lucas, 2026-10-21).** A second study of `cycle_length`
bias with one truth, one fitting procedure, and every fit at `n_c` 384. The
truth is the posterior means of the real-data fit `np_wide_total0_nc384_t`
(`no_pool`, `n_c` 384, `b_shape` estimated under lognormal(2, 0.5),
`sd_log10_total0` 1, adapt_delta 0.95, max_treedepth 12; 41.815 h mean over
13 trials). Data are generated at `n_c` 384 and 1024; at 1024 each unit's
`b_shape` is lowered so the total stage spread at its last observation
matches the truth's at 384. Two instruments were built:

- **Full-model study**, `_scripts/simstudy2.R`: all 177 series, fitted as
  the real-data fit was, 4 chains x 1000 draws, pilot of 4 replicates per
  generating `n_c`. **On hold: not to run unless Lucas says so.** Its check
  mode has not completed (stopped after 18 min; rerun under `srun` if the
  study is resumed).
- **Single-unit study**, `_scripts/unitsim.R`, chosen to run first: one
  `grp_init` unit's series, simulated at its real observation times and
  fitted alone with `pooled_both` (one `R`, one `cycle_length`; the
  production top-level priors placed directly on them). Isolates the bias of
  the likelihood, nuisances, and priors from the hierarchy. Its design
  (units, factors, replicates) is not fixed yet; a timing probe runs first.

**Cost of the full-model fit**, measured on saved chains
(`_scripts/simstudy2-cost.R`, `_data/simstudy2-cost-2026-10-21.txt`). No
simulated fit has run under lognormal(2, 0.5) with the tuned sampler, so
these are proxies. Cells: per chain, median (range) over chains; hours =
warmup + sampling; ms per gradient = sampling seconds / sampling
`n_leapfrog` (saved fits hold no warmup draws); leapfrog steps per
iteration and tree depth over post-warmup iterations. Unpaired.

| chains | config | n | hours | ms per gradient | leapfrog per iteration | tree depth |
|---|---|---|---|---|---|---|
| real data, pinned (seed probe) | `b_shape` estimated, sd 0.5, tuned | 12 | 23.97 (16.54-30.75) | 22.4 (17.4-26.9) | 2062 (1286-4095) | median 11, max 12 |
| real data, pinned | `b_shape` pinned at 15, default sampler | 16 | 4.78 (2.36-8.08) | 20.9 (12.4-25.0) | 431 (275-905) | median 8.5, max 10 |
| simulated (old study, truth as above, fit 384), mostly packed | `b_shape` estimated, sd 1.5, default sampler; 700 + 500 iterations | 80 | 6.66 (2.05-29.05) | 35.3 (12.0-113.0) | 499 (247-1000) | median 9, max 10 |

**The estimated-`b_shape` fit is expensive because of tree depth, not cost
per gradient:** the same ~21-22 ms per gradient as pin 15, but ~5x the
leapfrog steps, at tree depth 11-12. The original unpinned run of the same
fit shows the same depth (10-11, 1047-2041 steps per iteration). Which of
real data, prior sd 0.5, or adapt_delta 0.95 causes the depth is not known;
the simulated fits at sd 1.5 and the default sampler took a quarter of the
steps. Implied full-model pilot (32 chains, 16 pinned workers): ~0.5-2.6
days; full study (32 fits): ~3-8 days.

**Single-unit checks** (`_data/unitsim-check-2026-10-21.txt`):
- a unit's simulated data are exactly (max |diff| 0) its observations in
  the old study's gen-384 data for the same truth and noise seed, so the
  single-unit, full-model, and old studies share datasets;
- `archer_stan_data()` refuses one level of `grp_R`/`grp_cl`, so series are
  split into two labels for them; `log_prob` is unchanged by the split (max
  |diff| 7.3e-12 over three random points in each of two units);
- a 20-iteration smoke run costs ~2.3 ms per gradient for MMV048_PIB (6
  series), against ~22 ms for the full model.

**Timing probe, SLURM 32409**, submitted 2026-10-21 15:22: MMV048_PIB.1800
(6 series, 96-168 h, the smallest unit) and Mefloquine.1800 (22 series,
96-216 h, the longest window), gen 384, `b_shape` estimated, replicate 1, 4
chains each, pinned (64 CPUs, 8 workers, 7 on whole L3 groups). It reads
cost per chain; its pass/fail is one dataset each and is not a pass rate.

**Probe read 2026-10-21** (`_scripts/unitsim-read.R`,
`_data/unitsim-read-probe-2026-10-21.txt`): the whole job took 10 min.
Cells: per chain, 700 warmup + 1000 draws, pinned.

| unit | chain hours | leapfrog steps per iteration | ms per gradient | max R-hat (4 chains) |
|---|---|---|---|---|
| MMV048_PIB.1800 (6 series) | 0.078-0.094 | 61-80 | 2.23-2.27 | 1.005 |
| Mefloquine.1800 (22 series) | 0.121-0.155 | 75-117 | 2.19-2.59 | 1.012 |

**A single-unit fit costs ~1/150 of a full-model chain**: ~10x cheaper per
gradient and ~20x fewer steps per iteration (tree depth ~6-7 against 11-12).
Display only, one dataset each: posterior mean minus truth +0.61 h
(Mefloquine) and +4.48 h (MMV048_PIB: 47.32 h, posterior sd 1.95, against a
42.84 h truth, outside the central 80% interval, with `b_shape` at 0.44x its
truth). Not a bias estimate.

**Simulating at gen `n_c` 1024** was ~8 min per Mefloquine chain when each
series called `mat_exp_series` (~22 s per call at 1024). `unitsim.R` now
evaluates the unit's one shared trajectory once at its distinct times (23 s
per unit; identical values at 384, max |diff| 0). Frozen as
`_data/unitsim/unitsim-run-2.R` (md5 57facb8c…).

**Second probe, SLURM 32412** (submitted 15:51; 64 CPUs, tasks
`_data/unitsim/probe2-tasks.txt`): `b_shape` fixed at the truth for both
units at gen 384 and 1024, and estimated at gen 1024; rep 1, production
settings. Reads whether fixed `b_shape` converges at production settings and
what gen 1024 costs, to set the fixed arm's sampler settings before the study.

**2026-10-22: design fixed** (`_scripts/unitsim.R` header; decision log):
one unit (MMV048_PIB.1800), one truth, its real six-series schedule ending at
168 h (`w168`, 34 observations) against the same series extended to 192 h
(`w192`, 46), each at gen `n_c` 384 and 1024, `b_shape` estimated or fixed at
truth, 60 replicates. Checks: `_data/unitsim-check-2026-10-22.txt`. **A
correction to the 2026-10-21 description above:** Mefloquine.1800 is not a
"96-216 h" unit in any useful sense: 21 of its 22 series end at 192 h and 8
start at 144 h; one series reaches 216 h. Every unit's series end at 168 or
192 h. Before the study, a layout benchmark and a load-balancing
timing, below.

**Layout benchmark, SLURM 32417 (one chain per L3 group, 4 physical cores)
and 32418 (two per group, 2 cores each)**, 2026-10-22, the same 64 single-unit
chain tasks (the superseded two-unit design's reps 1-2) on 16 L3 groups,
run one after the other (`_scripts/unitsim-bench-read.R`,
`_data/unitsim-bench-read-2026-10-22.txt`). Cells: wall = first start to
last finish; throughput = chains per L3 group per hour; chain hours and ms
per gradient median (range) over 64 chains; ratios paired by chain (same
data, seed, settings; leapfrog counts identical in every pair).

| layout | wall (h) | throughput | chain hours | ms per gradient |
|---|---|---|---|---|
| one per group | 1.070 | **3.74** | 0.208 (0.088-0.509) | 2.67 (2.35-3.22) |
| two per group | 1.469 | **2.72** | 0.467 (0.261-1.177) | 7.94 (2.46-9.56) |

Paired w2 / w4 chain hours: 2.96 (1.54-3.14) for the estimated arm, 2.41
(1.42-3.10) for the fixed arm. **Two chains per L3 group make each chain
~2.4-3x slower, so throughput per group falls 27%**; the always-pin layout
holds for single-unit chains too. Other users' load may have differed
between the two runs (they ran in sequence).

**Load balancing, SLURM 32419 plus a rerun of part `full1`**
(`_scripts/loadbalance-test.R`; outputs `_data/loadbalance-{full1,full4,unit}-2026-10-22.txt`;
no sampling, full model `no_pool` at `n_c` 384, simulated data). Cells: ms
per gradient, median of 5 blocks of 40 evaluations.
- **The 14 trajectory combos cost nearly the same**: net 1.66-2.13 ms each
  on one thread (Mefloquine highest, with 10 distinct times; the 168 h units
  lowest), fixed overhead 0.09 ms. Perfect 4-thread balance would take ~6.5
  ms; with 14 equal combos on 4 threads the busiest thread carries 4, ~7.4 ms.
- **Measured: 23.6-25.8 ms on one thread, 11.95 ms on 4** (one whole L3
  group): a 2.0x speedup, not the ~3.5x the combo costs allow. The shortfall
  is not imbalance between combos; its cause (thread overhead, memory or
  cache) is not measured.
- **Within one unit, most of a trajectory's cost does not depend on the
  number of time points**: Mefloquine alone (two copies under the label
  split, one thread) costs 2.65 ms at 2 distinct times and 3.70 ms at 10,
  ~0.13 ms per added time (~0.07 ms per copy) against ~1.2 ms fixed per copy
  (`make_DC` and setup). Threading over (combo, time) pairs would repeat
  that fixed cost in every slice, so it would not pay; the package change
  weighed on 2026-10-21 is not worth making on this evidence. This also
  contradicts the `plasmofit.stan` comment that `make_DC` "measures as free
  next to ew_poly_eval" at these time counts.

**Study cost** at one chain per L3 group, scaled from the benchmark's
MMV048_PIB chains (estimated arm ~0.10 h, fixed arm ~0.23 h per chain):
~22 h for 1920 chains on 16 workers.

### Simulation study, full read: 62 of 205 fits pass, 9 of 48 cells readable, and fitting `n_c` 384 gives a shorter cycle length than 192 in all 12 paired replicates

Report for Lucas, statistics explained: `reports/simstudy-2026-10-21.html`,
published privately at https://claude.ai/artifact/7seQba92rjtufpQgHxWn3H.

SLURM 30875 (packed chains), 31864, 31865, and 32391 (pinned chains),
merged and read by 30876 on 2026-10-20. Design and reading rule:
`_scripts/simstudy.R` header. Output `_data/simstudy-read-2026-10-20-v2.txt`
(`_scripts/simstudy-read.R`). The job's own `_data/simstudy-read-2026-10-20.txt`
is identical except that its per-cell ranges are NA, from a reader bug
(`summarise()` overwrote `bias` before `lo` and `hi` used it), fixed the
same day. Descriptive health: `_data/simstudy-health-2026-10-20.txt`
(`_scripts/simstudy-health.R`). 205 of 240 fits merged: the 35 missing are
the cancelled fixed-`b_shape` fit `n_c` 384 replicates 3-5 (one rep-3 fit
had all 8 chains before the cancellation).

**Gate.** Cells: fits passing max R-hat < 1.05 (8 chains × 500 draws), of
fits merged; marginal = 1.05-1.15, severe >= 1.15 (bins chosen after the
data, descriptive).

| method | fit `n_c` | fits | pass | marginal | severe | median `lp__` spread |
|---|---|---|---|---|---|---|
| fixed | 192 | 60 | 16 | 35 | 9 | 9.5 |
| fixed | 384 | 25 | 1 | 4 | 20 | 66.1 |
| wide | 192 | 60 | 25 | 29 | 6 | 11.1 |
| wide | 384 | 60 | 20 | 34 | 6 | 10.5 |

**Readable cells (>= 3 of 5 replicates pass).** Cells: bias = mean over the
13 trials of (posterior mean `cycle_length` − truth), hours, positive =
runs long; mean and range over the passing replicates; unpaired across
cells. `bs_logratio` (wide arm): mean over 14 units of log(posterior mean
`b_shape` / true `b_shape`), 0 = recovered.

| truth | gen `n_c` | fit `n_c` | `b_shape` × | method | pass | bias | range | `bs_logratio` |
|---|---|---|---|---|---|---|---|---|
| A | 192 | 192 | 3 | fixed | 3 | +0.087 | −0.572 to +0.761 | |
| A | 192 | 192 | 3 | wide | 3 | +1.186 | +0.929 to +1.390 | −0.386 |
| A | 192 | 384 | 1 | wide | 3 | +0.403 | −0.613 to +1.121 | −0.562 |
| A | 384 | 384 | 1 | wide | 3 | +0.357 | −0.349 to +0.728 | +0.293 |
| B | 192 | 192 | 0.5 | wide | 4 | −0.601 | −1.261 to +0.494 | +0.623 |
| B | 192 | 192 | 1 | wide | 3 | +0.025 | −0.670 to +0.591 | +0.436 |
| B | 192 | 192 | 3 | fixed | 4 | +0.447 | −0.208 to +1.136 | |
| B | 192 | 192 | 3 | wide | 3 | +0.728 | +0.179 to +1.285 | −0.028 |
| B | 384 | 384 | 3 | wide | 3 | +0.603 | +0.386 to +0.835 | +0.058 |

The other 39 cells are NOT READABLE, including **every gen `n_c` 384 /
fit `n_c` 192 cell**, so the bias of under-specifying `n_c` is not
measured. Within the readable cells the replicate range is 1-2 h wide and
crosses zero in 6 of 9, so cells cannot be told apart at 3-4 replicates.

**Paired contrasts** (same simulated data, both fits passing, hours):

- **fit `n_c` 384 − 192: negative in all 12 pairs**, −0.095 to −1.487,
  mean −0.55, over 9 (truth, gen `n_c`, `b_shape` ×, method)
  combinations, at both generating `n_c`. A sign test on 12 of 12 gives
  two-sided p = 0.0005, but the pairs are the fits that passed, which may
  not be a random sample of replicates.
- **wide − fixed**: 9 pairs, −0.177 to +1.355; too few to read.

**What it does and does not say.** On identical data, choosing `n_c` 384
over 192 shortens the fitted cycle length by about half an hour, whichever
`n_c` generated the data. Bias against the truth is within about ±1.2 h
in the cells that can be read, positive in 8 of 9, with no
measurable dependence on true `b_shape` or on how it is fitted. Fixing
`b_shape` at its true value is not workable at fit `n_c` 384 (1 of 25 pass,
20 severely, `lp__` spread 66). Estimated `b_shape` (wide arm) lands
within −0.56 to +0.62 log units of the truth (a factor of 0.57 to 1.86),
with no clear pattern by true value. Most other failures are marginal and
often through `lp__` alone; the 500-draw chains likely contribute (not
tested).

### Simulation study, partial read: 24 of 96 fits pass, and fixed `b_shape` at fit `n_c` 384 fails almost always

SLURM 30875 (design and reading rule in the `_scripts/simstudy.R` header).
Merged by hand on 2026-10-18 with the array still running: replicates 1-2
of all 48 cells, 96 of 240 fits. Reader `_scripts/simstudy-read.R`, output
`_data/simstudy-read-2026-10-18-partial.txt`; failure breakdown
`_scripts/simstudy-health.R`, output `_data/simstudy-health-2026-10-18.txt`.
The breakdown's bins (marginal 1.05-1.15, severe >= 1.15) were chosen after
seeing the data and are descriptive only.

**No cell is readable yet**: the rule needs 3 passing replicates and only 2
exist. No bias is quoted here.

Cells: counts of merged fits by max R-hat over all quantities (8 chains ×
500 post-warmup draws); `lp_only` = failing fits whose only quantity at or
above 1.05 is `lp__`; spread = median over fits of the range of per-chain
mean `lp__`; hours = median longest chain.

| `b_shape` | fit `n_c` | fits | pass | marginal | severe | `lp_only` | spread | hours |
|---|---|---|---|---|---|---|---|---|
| fixed at truth | 192 | 24 | 5 | 15 | 4 | 4 | 9.8 | 2.0 |
| fixed at truth | 384 | 24 | **1** | 3 | **20** | 1 | **66.5** | 18.0 |
| estimated, wide prior | 192 | 24 | 10 | 14 | 0 | 6 | 11.5 | 2.3 |
| estimated, wide prior | 384 | 24 | 8 | 13 | 3 | 6 | 11.3 | 18.1 |

**Fixing `b_shape` while fitting at `n_c` 384 fails in 23 of 24 fits, 20 of
them severely** (max R-hat 1.27-7.59, chains tens of `lp__` units apart),
including when `b_shape` is fixed at its TRUE value and the data were
generated at `n_c` 384 (B, gen 384, fit 384, × 1: R-hat 2.36 and 3.37). So
the real-data failures of fixed `b_shape` at `n_c` 384 (every pin from 50
up; pin 15 in 4 of 5 runs) are not caused by the real data disagreeing
with the pin: the model with `b_shape` fixed at `n_c` 384 has separated
regions even on data it generated itself. The worst quantity in the severe
failures is most often EFITA_OZGAM's `cycle_length` (7), then OZ439 (4).

**Everywhere else the failures are mostly marginal**: max R-hat
1.05-1.15, often through `lp__` alone, with per-chain `lp__` means ~10-12
units apart. The run uses 500 post-warmup draws per chain, half the
production length, chosen to keep 4000 total draws over 8 chains; shorter
chains make split R-hat noisier, so part of this is likely the design's
cost rather than the model's. Not tested.

Cost: chains fitting at `n_c` 384 take a median 18 h (longest chain per
fit), against 1.2-4.4 h estimated at submission.

**Consequence, 2026-10-18:** on Lucas's say-so every remaining chain task
for fixed `b_shape` at fit `n_c` 384 (reps 3-5) was cancelled, pending and
running (lists in `_data/simstudy/fixed384-cancelled-*.txt`). Those 12
cells end with 2 replicates, so their bias stays unreadable under the
rule; their pass rate (1 of 24) is the result.

### Where the simulation study's time goes: cost per gradient, not gradient count

`_scripts/simstudy-cost.R`, output `_data/simstudy-cost-2026-10-18.txt`, on
the 96 fits merged so far (768 chains). Descriptive, added 2026-10-18 to
answer whether a cheaper forward map at the `n_c` 384 dispersion (a low
`n_c` plus a desynchronisation parameter) would shorten fits.

Cells: per chain, median over the 192 chains in each group (passing or
not); gradients = `n_leapfrog` summed over 700 warmup and 500 sampling
iterations, in thousands; ms per gradient = chain seconds / chain
gradients. Unpaired.

| fit `n_c` | method | gradients (k) | ms per gradient | hours |
|---|---|---|---|---|
| 192 | fixed | 133.9 | 39.5 | 1.62 |
| 192 | wide | 161.7 | 38.4 | 1.85 |
| 384 | fixed | 221.9 | 235.9 | 12.18 |
| 384 | wide | 206.2 | 259.7 | 13.52 |

Of the 7.3-7.5x longer chains at fit `n_c` 384, **1.3-1.7x is more
gradients and 6.0-6.8x is cost per gradient.** The thread-layout
benchmark gives 38 ms for one single-threaded `n_c` 384 chain per core
with four chains running (layout F), so under this study's layout (one
chain per 2-CPU task, 96 at once, each pinned to one logical CPU) an
`n_c` 384 gradient costs ~6.8x that. There is no single-threaded
quiet-node figure at 192; the `grad_log_prob` timings above put 384 at
1.8x the cost of 192 (9 against 5 ms, threading not recorded), which would
make it ~21 ms and the study's slowdown at 192 ~1.8x. The likely cause is the shared
L3 cache (the thread-layout benchmark's finding 1); that is inferred, not
measured here. The study's layout was the wrong one for its `n_c` 384
chains: the pinned layout (one chain per L3 group, 4 threads) ran entry 43
at 28 ms per gradient.

This contradicts the earlier reading under "Correction: an `n_c` = 768
production fit was never ~540 h", that most of the cost of a doubling is
the leapfrog count. That reading divided wall time by a quiet-node
per-gradient benchmark; measured from saved fits here, it is the other way
round.

**Consequence, 2026-10-18:** on Lucas's say-so the 192 pending fit `n_c`
384 chain tasks and 16 that had run 34-70 min were moved to pinned jobs
31864 and 31865 (`_scripts/simstudy-relayout.sh`, record
`_data/simstudy/relayout-2026-10-18.txt`), and the pinned layout became a
standing rule (`CLAUDE.md`).

**Measured 2026-10-19** (`_scripts/simstudy-pinned-speed.R`, output
`_data/simstudy-pinned-speed-2026-10-19.txt`). Cells: fit `n_c` 384 chains
with a chain file still on disk, per chain, median (range) over chains;
gradients in thousands over warmup and sampling; ms per gradient = chain
seconds / chain gradients. Unpaired: different simulated datasets.

| layout | method | chains | gradients (k) | ms per gradient | hours |
|---|---|---|---|---|---|
| packed (30875) | fixed | 226 | 205 (70-512) | 227.5 (109.7-498.8) | 11.87 (5.78-30.05) |
| packed (30875) | wide | 272 | 199 (2-505) | 249.8 (95.8-22193.6) | 12.90 (5.38-29.05) |
| pinned (31864/5) | wide | 100 | 244 (67-512) | 45.8 (26.3-94.0) | 2.55 (1.26-4.93) |

**Pinned is 5.5x faster per gradient and 5.1x per chain**, but slower than
the 28 ms of entry 43: 8 of the 12 workers got cores split across L3
groups (Slurm chose the cores), and each chain shows 5 threads at only
217-273% CPU after 10 min, so 4 threads buy ~2.5 cores of work.

### Seed probe, complete: free `b_shape` passes the gate in 2 of 4 runs, and the passing runs agree

SLURM 30858 tasks 4-6 (free `b_shape`, tuned settings, seeds
20261013-15), COMPLETED 2026-10-14/15 in 24.3-30.8 h each, three at once.
`.err` holds only the usual Pareto-k warnings, identical to the pin-15
tasks'. Same reader and definitions as the first read
(`_scripts/seed-probe-read.R`), output
`_data/seed-probe-read-2026-10-15.txt`, which supersedes the partial file.

Cells: one row per free-`b_shape` run (4 chains × 1000 draws). Max R-hat
over monitored quantities and how many exceed 1.05; per-chain mean `lp__`.

| run | max R-hat | > 1.05 | worst quantity | `lp__` by chain |
|---|---|---|---|---|
| original (entry 54) | 1.024 PASS | 0 | `log10_total0[7]` | −880.1, −880.0, −884.7, −881.5 |
| seed 20261013 | 1.067 FAIL | 1 | `sigma_logit_cl` | −882.8, **−874.7**, −880.6, −880.8 |
| seed 20261014 | 1.019 PASS | 0 | `log10_total0[13]` | −881.4, −880.4, −881.0, −880.3 |
| seed 20261015 | 1.061 FAIL | 2 | `lp__`, `sigma_logit_R` | −883.2, −881.9, −881.6, **−877.8** |

**Free `b_shape` converges more often than pin 15** (2 of 4 runs against 1
of 5), and both failures are narrow: 1 and 2 quantities above 1.05, against
10-59 in three of the four failing pin-15 runs.

**Both failures have one chain at HIGHER density, not lower.** Seed
20261013's chain 2 sits 5.9-8.1 `lp__` units above the other three, seed
20261015's chain 4 sits 3.8-5.4 above. This is the opposite of a stuck
chain: one chain found a region the others did not, and it is the better
one by `lp__`. Seed 20261013's chain 2 is also the one OZ439 outlier
(44.62 h against a median of 45.70 h for the other chains). What that region
is, and whether the passing runs are missing it, has not been examined.

**The two passing runs agree.** Cells: posterior mean of `cycle_length` in
hours, mean over 13 trials, per run that passes the gate (unpaired, same
data):

| run | mean over 13 trials | largest per-trial difference between the two |
|---|---|---|
| original (entry 54) | 41.82 | 0.17 h (OZ439/DSM265, MMV048_PartB) |
| seed 20261014 | 41.79 | |

**MMV048_PIB's low region is visited more under free `b_shape`, but
shallowly.** Visits (>= 5% of a chain's draws below 41 h): 5 of 16 free
chains in 3 of 4 runs, pooled LOW share 4.8%; pin 15, 3 of 20 chains in 2
of 5 runs, 2.3%. These are visit frequencies, not posterior masses. No free
chain's mean for the trial falls below 42.45 h, so none settles in the low
region. The profile's verdict for free `b_shape` (one peak, at 40.0 h with
`b_shape` at its cap) is consistent with that.

**MMV048_PartB shows no two-region behaviour under free `b_shape`**: all 16
chains' means lie in 42.99-43.69 h, against ~40.1 h in nearly every pin-15
chain. With the profile flat over 38.5-43.5 h for free `b_shape`, the
trial's ~43.3 h comes from what the full model adds to the likelihood.

**Fixed 15 against free, the headline:** 41.29-41.41 h across the five
pin-15 runs (one passes the gate) and 41.79-41.82 h across the two passing
free runs. The ~0.45 h gap sits mainly in OZ439, MMV048_PartB, ACT451840,
and DSMOZ_2, as in the first read.

### The `cycle_length` profile: MMV048_PIB has two likelihood peaks of near-equal height

SLURM 30869, 6 tasks, all COMPLETED 2026-10-14 (24-66 min each, `.err`
empty). `_scripts/cl-profile.R`, read with `_scripts/cl-profile-read.R`,
output `_data/cl-profile-read-2026-10-14.txt`. Warm-start sweeps raised no
grid point by more than 0.044 over the 8 cold starts, so the optimiser is
not the limit here.

Prior-free, `n_c` = 384, one residual variance per unit, so heights compare
regions **within** a unit and are not posterior masses. Grid 36-49 h by
0.5 h; the model's bounds are 35-50 h, so 36 is not the boundary of
support. Rule, fixed before the run: TWO PEAKS if two local maxima are
separated by a dip of >= 2 log-likelihood units below the lower of them.

Cells: `cycle_length` (h) at each local maximum of the grid profile, with
its log-likelihood relative to that unit-and-mode maximum in brackets (0 is
best, more negative is worse); dip is how far the lowest point between two
adjacent peaks falls below the lower peak, in log-likelihood units. Peaks at
a grid edge (36.0 or 49.0) are marked "edge": the reader counts them as
local maxima, but the profile may keep rising beyond the grid.

| unit | `b_shape` | peaks, h (relative ll) | deepest dip | verdict |
|---|---|---|---|---|
| MMV048_PIB | 15 | **38.5 (0)**, **43.0 (−0.65)**, 49.0 edge (−7.25) | **5.39** (38.5-43.0) | **TWO PEAKS** |
| MMV048_PIB | free | 40.0 (0), 49.0 edge (−9.21) | 0.19 | ONE |
| MMV048_PartB | 15 | 36.0 edge (−3.02), **40.5 (0)**, 47.5 (−6.00) | 3.55 (40.5-47.5) | TWO PEAKS |
| MMV048_PartB | free | 39.5 (−0.15), 41.5 (0), 46.5 (−1.09) | 0.07 | ONE |
| KAE609 (control) | 15 | 36.0 edge (−1.77), 39.5 (0) | 1.72 | ONE |
| KAE609 (control) | free | 36.0 edge (−1.23), 40.0 (0) | 2.43 | TWO PEAKS |

**MMV048_PIB at pin 15: yes, the two MCMC regions are two peaks of the
likelihood.** The peaks sit at 38.5 and 43.0 h, separated by a dip 5.4
units deep, which is why no chain crosses between them. Their heights
differ by 0.65 log-likelihood units, **the lower peak marginally higher**.
So the data do not choose between them. MCMC puts the regions at ~39.9 and
~43.0 h; the profile's lower peak sits ~1.4 h further down, which a model
with priors, a hierarchy, and per-cohort error can plausibly shift. The
pooled pin-15 runs put this trial at 43.01 h, mostly in the upper region,
although the likelihood alone does not favour it. Whether the priors or
the hierarchy do (the `cycle_length` prior is centred at 48 h) is untested.

**With `b_shape` free, MMV048_PIB has one peak at 40.0 h, at a boundary.**
`b_shape` sits at its 5000 cap for every grid point at or below 40.5 h:
perfect synchrony. That peak is 2.81 units above pin 15's best, so freeing
`b_shape` merges the two peaks by pushing this unit's synchrony to the cap.

**MMV048_PartB: the profile does not reproduce the MCMC regions.** At pin
15 the best is 40.5 h, matching the ~40.1 h of nearly every pin-15 chain;
the second peak is at 47.5 h, 6.0 units lower, not near the 42.05 h one
chain visited. With `b_shape` free the profile is flat: within 0.5 units
from 38.5 to 43.5 h. So this trial's cycle length is barely constrained by
its own data once `b_shape` is free, and the gap between the pin-15
(~40.1 h) and free (~43.3-43.6 h) MCMC answers comes from what the full
model adds to a flat likelihood (priors, hierarchy), not from a peak.

**The control does not come back clean.** KAE609 was chosen as the trial
whose 20 pin-15 chains agreed best. At pin 15 it is ONE. With `b_shape`
free it is **TWO PEAKS by the pre-registered rule**: a second maximum at
the 36.0 h grid edge (`b_shape` at its 5000 cap, offset 0.87), 1.23 units
below the best, behind a 2.43-unit dip. The verdict stands as the rule
gives it. What it shows: a second, short-period region at the bottom of
the grid, with `b_shape` at its cap, appears in three of the six profiles
(KAE609 both modes, MMV048_PartB pin 15). Whether it continues to 35 h is
outside the grid, and no MCMC chain has been reported there.

**Size of the stake.** MMV048_PIB's two peaks are 4.5 h apart; moving one
trial by 4.5 h moves the mean over 13 trials by 0.35 h at most.

### Bound asymmetry is ruled out

Migrated 2026-10-07 from the old `claude/CLAUDE.md`, where it was the only
record. Settled 2026-10-03.

Cells: paired change in the simulated cycle-length bias, in hours, against
the `default` arm on the same simulated data; negative means the arm reduces
the bias.

Moving the `[min_cl, max_cl]` window so the truth sits asymmetrically within
it changes the bias by **+0.033 h** (n = 4) — nothing, and the wrong sign for
the ~1.5 h that needed explaining. The `[30, 60]` arm's **+0.471 h** is the
prior-width confound that was named at submission, not bound distance:
widening the window also widens the implied prior on `cycle_length`.

Together with the earlier bound-geometry result (+0.059 h centred, +0.03 h
moved and widened), **the bounds carry none of the cycle-length bias.**

### Standing caveats on the evidence

Migrated 2026-10-07 from the old `claude/CLAUDE.md` ("Known thin spots"),
where they were the only record. These are properties of the design and the
evidence base, not of any one result, and they still hold.

- **The real-data prior comparisons are n = 1 by construction** — one
  dataset, one fit per setting — so a shift gets a Monte Carlo z, not a
  confidence interval. A `mean_z` says a shift beats MCMC noise and nothing
  more.
- **Divergences are non-zero in every panel fit** and reach 4.0% in
  `pl_wide_both`, so every posterior mean in the prior panel is a mean over
  an imperfectly explored posterior.
- **The pooling offset (−0.509 h) is about 0.4 of the within-fit posterior sd**
  of one trial's `cycle_length` (1.28 h under `no_pool` with both priors
  corrected). It is small relative to the uncertainty it sits inside.
- **The schedule simulation rests on three noise realisations**, and the
  posterior-draw variant on three, usable only after a refit on a second
  seed. Several paired arms have n_pair of 1 or 2 after the convergence gate.
- **No cycle-length number is yet biological.** The work so far bounds the
  priors' share of the bias from below, attributes it to `b_shape`, and shows
  `n_c` moves the estimate by more than the bias being chased. It does not
  yet deliver a defensible period.

## The window-width ladder: entries 64-68, and why the shape cap moves with it

**Submitted 2026-12-01, SLURM 35508, array 64-68 two at a time. Not yet read.**
Written by `_scripts/start-width-ladder.R`, output
`_data/start-width-ladder-2026-12-01.txt`.

Lucas's collaborator ruled out a post-inoculation developmental delay
(`CLAUDE.md`, settled 2026-12-01), so entries 59, 61 and 62 are diagnostics
about the sampler rather than candidate models. What survives that thread is
the finding that the 13 h ring-only window cannot fit these data: entries
55-57 all failed the gate, the ring-only start costs 29.8 log-likelihood
units against a free start, and entry 63 put 13 of 14 units past 13 h. The
ladder widens the support instead, keeping the whole inoculum circulating at
t = 0.

**`start_shape_cap` cannot stay at 3 as the window widens.** The cap bounds
the Beta shapes, so with the window it sets how NARROW the start can be, not
only how wide. On `[0, w]` hours, Beta(a, b) has

    sd = w sqrt( a b / ( (a + b)^2 (a + b + 1) ) ),

which at a = b = cap is w / (2 sqrt(2 cap + 1)). The table below gives the sd
of the STARTING AGES in hours implied by the shapes; the mean and the
probability are over 200,000 draws of the flat prior a, b ~ Uniform(1, cap)
that `start_dist` 1 uses, narrowest is a = b = cap, widest is the uniform
start a = b = 1. The 5.9 h ceiling is firm: it is the sd of the ages of a
fully asynchronous donor's circulating iRBCs.

| rung | window | cap | prior mean sd | P(sd > 5.9 h) | narrowest | widest |
|---|---|---|---|---|---|---|
| 64 | 13 h | 3 | 2.87 h | 0.000 | 2.46 h | 3.75 h |
| 65 | 18 h | 7 | 2.84 h | 0.000 | 2.32 h | 5.20 h |
| 66 | 24 h | 14 | 2.87 h | 0.003 | 2.23 h | 6.93 h |
| 67 | 27 h | 18 | 2.88 h | 0.006 | 2.22 h | 7.79 h |
| 68 | 34 h | 30 | 2.87 h | 0.012 | 2.18 h | 9.81 h |

Holding the cap at 3 instead, same cells:

| rung | window | cap | prior mean sd | P(sd > 5.9 h) | narrowest | widest |
|---|---|---|---|---|---|---|
| 64 | 13 h | 3 | 2.87 h | 0.000 | 2.46 h | 3.75 h |
| 65 | 18 h | 3 | 3.97 h | 0.000 | 3.40 h | 5.20 h |
| 66 | 24 h | 3 | 5.30 h | 0.126 | 4.54 h | 6.93 h |
| 67 | 27 h | 3 | 5.96 h | 0.453 | 5.10 h | 7.79 h |
| 68 | 34 h | 3 | 7.51 h | 1.000 | 6.43 h | 9.81 h |

At 34 h with cap 3 the start **cannot be narrower than 6.43 h**, above the
ceiling, and the entire prior sits above it. That rung would be misspecified
rather than wider, and the ladder would confound support with width. The
chosen caps hold the prior mean sd at the 13 h rung's 2.87 h, so the support
is the only thing that changes. The cost is that the prior on the shapes is
flat over a wider range at the wide rungs, which puts less prior mass near
the uniform start: at cap 30 the probability that both shapes fall below 2 is
about 0.001. That is intended — biology bounds the width from above — but it
means the ladder's prior is informative about width, and a rung that wins
should be checked against its own prior.

**All five rungs have 73 parameters**, the same as `start_dist` 1 at any
window, so elpd compares like with like. 34 h is the ceiling:
`archer_stan_data()` requires `start_window` < `min_cl` = 35 h.

**Rung 64 is not a repeat of entry 55.** Entry 55 ran 4 centred chains at
adapt_delta 0.95 and failed the gate; every rung here runs entry 63's
settings (8 chains, non-centred `cycle_length`, adapt_delta 0.99), so a
change along the ladder is attributable to the window and not to the sampler.

## The shared starting-age shapes, across every fit that has them

`_scripts/start-shape-posterior.R`, outputs
`_data/start-shape-posterior-2026-12-01.txt` and `.json`; figures in
`reports/start-shape-posterior-2026-12-01.html` (artifact published
2026-12-01). `start_dist` 1 and 4 put ONE Beta(`start_alpha`, `start_beta`)
on all 177 series, rescaled to [0, 13] h. Four fits have that pair.

Cells: posterior mean +/- sd over the draws of that fit, then the 2.5th and
97.5th percentiles in brackets. The age quantities are computed per draw from
that draw's shapes and then summarised over draws, NOT from the mean shapes.
Max R-hat is over all parameters. The gate is max R-hat < 1.05.

| fit | chains | max R-hat | `start_alpha` | `start_beta` | mean age (h) | sd of ages (h) | mode age (h) |
|---|---|---|---|---|---|---|---|
| 63, shared shape + per-unit phase | 8 | **1.023** | 1.53 +/- 0.38 [1.02, 2.41] | 1.25 +/- 0.22 [1.01, 1.80] | 7.09 +/- 0.85 [5.47, 8.74] | 3.32 +/- 0.22 [2.83, 3.67] | 8.38 +/- 3.17 [1.22, 12.76] |
| 61, shared shape + delay, ML-started | 4 | **1.017** | 1.15 +/- 0.15 [1.00, 1.54] | 1.57 +/- 0.36 [1.04, 2.41] | 5.58 +/- 0.70 [4.21, 6.87] | 3.33 +/- 0.22 [2.84, 3.69] | 3.04 +/- 2.46 [0.13, 9.47] |
| 55, one identical start, 14 units | 4 | 18.318 | 1.05 +/- 0.05 | 1.74 +/- 0.33 | 4.96 +/- 0.55 | 3.24 +/- 0.21 | 0.87 +/- 0.84 |
| 62, shared shape + delay, dispersed | 8 | 14.830 | 1.10 +/- 0.13 | 1.67 +/- 0.33 | 5.23 +/- 0.73 | 3.27 +/- 0.20 | 2.00 +/- 2.30 |
| prior, both shapes Uniform(1, 3) | -- | -- | 2.00 | 2.00 | 6.50 +/- 1.36 | 2.87 +/- 0.25 | 6.49 +/- 3.10 |

**Only entries 61 and 63 pass the gate, and 61's chains were all started at
the maximum-likelihood point**, so it is a diagnostic twice over now that the
delay thread is closed. Entry 63 is the only converged, dispersed-start fit
here, and its shape is shared while the PHASE is per unit.

**THE RESULT THAT BEARS ON THE LADDER: both shapes rest near their lower
bound of 1 in all four fits** -- `start_alpha` 1.05 to 1.53 and `start_beta`
1.25 to 1.74, against a prior mean of 2 for each -- so the fitted start is
close to uniform across the whole 13 h window. Entry 63's implied spread is
sd 3.32 h against the 3.75 h a uniform start on 13 h would give, i.e. 88% of
the widest the window permits. A parameter resting on its constraint reports
the constraint, not a measurement, which is the argument for entries 64-68.

**Why the two failures are not reportable, in per-chain terms.** Entry 62's
eight chains split into two groups that never mixed, five with mean
(`start_alpha`, `start_beta`) near (1.15, 1.55) and three near (1.02, 1.86);
its pooled marginal is a blend of two regions. Entry 55's four chains are
closer together but n_eff for `start_beta` is 13 of 4000 draws. Both pooled
means would have read as plausible biological numbers.

## What widening the inoculum window does to the trajectory

`_scripts/window-trajectory.R`, outputs
`_data/window-trajectory-2026-12-01.txt` and `.json`; figures in
`reports/window-trajectory-2026-12-01.html` (artifact published 2026-12-01).
Deterministic and noiseless -- no priors, no sampler, no estimation -- so
everything here is built into the forward map. Fixed at entry 63's posterior:
`cycle_length` 40.839 h and `R` 13.980 (means over its 13 trials),
`log10_total0` -1.016 (median over its 14 units), `n_c` 384, `mu` 0.

**The design avoids a confound.** A uniform start on [0, w] has mean w/2, so
widening the window moves the inoculum's CENTRE later at the same time as it
widens its SPREAD. Three families each change one thing, and all three share
the uniform start on [0, 13] h:

- **A, wider start at a fixed centre**: mean age pinned at 6.5 h, widest
  start with that mean (a = 1, b = w/6.5 - 1); sd 3.75 -> 5.36 h.
- **B, same width at a later centre**: sd pinned at 3.753 h with symmetric
  shapes; centre 6.5 -> 17 h.
- **C, both**: shapes left uniform on each window; sd 3.75 -> 9.81 h and
  centre 6.5 -> 17 h. This is where a fit would drift if `start_shape_cap`
  were left at 3, which is why entries 64-68 raise it in step.

Every (a, b) is inside the matching rung's cap, asserted, so each simulated
start is one its fit could reach.

Cells: `amp` is the sd of the detrended log10 circulating trajectory in log10
units, over 72-216 h with the trend refitted on that stretch; `period` is the
mean peak-to-peak interval whose MIDPOINT falls inside 72-216 h, in hours, and
`- cl` is that minus the 40.839 h that generated it, so negative means the
observable period runs short of the parameter. Detrending and peak finding
start at 48 h: before the first burst the signal is the injected cohort
sequestering, not an oscillation, and a line fitted through that transient
tilts the residuals by ~2 log10 units.

| family | 13 h | 18 h | 24 h | 27 h | 34 h | change |
|---|---|---|---|---|---|---|
| A amp | 0.4185 | 0.3476 | 0.2939 | 0.2759 | 0.2478 | **-40.8%** |
| B amp | 0.4185 | 0.4155 | 0.4161 | 0.4181 | 0.4221 | **+0.9%** |
| C amp | 0.4185 | 0.3354 | 0.2527 | 0.2177 | 0.1602 | **-61.7%** |
| A period - cl | -0.12 | -0.21 | -0.23 | -0.23 | -0.23 | -0.11 h |
| B period - cl | -0.12 | -0.06 | -0.04 | -0.06 | -0.06 | +0.06 h |
| C period - cl | -0.12 | -0.17 | +0.02 | +0.07 | +0.15 | +0.27 h |

**THE RESULT: the window is identified through AMPLITUDE, not period.**
Spread sets how flat the oscillation is -- family A loses 40.8% of it and
family C 61.7% -- while moving the inoculum later at constant width changes
it by under 1%. The observable period moves by at most 0.23 h across all 15
configurations, which is consistent with the settled finding that the period
deficit closes as `n_c` rises: at `n_c` 384 there is almost none of it left
(`findings.md`, "Why `cycle_length` shifts with `n_c`"). **So a wider window
is not a route to a different cycle-length estimate directly; it changes how
much oscillation there is to fit.** Family B is the control that makes this
attributable: if a wide rung of entries 64-68 fits better, it is buying the
extra spread, not the later reach.

Verification in the same output: the `ew_poly_series_win` path against an
independent matrix exponential of the same all-circulating start, worst
relative error 2.17e-12 over six configurations; every start sums to
10^`log10_total0` in the circulating compartments with exactly zero
sequestered; family A's mean ages and family B's sds asserted to 1e-6.

## The window-width ladder, rungs 64 and 65 read 2026-12-01: BOTH FAIL THE GATE

`_scripts/read-ladder.R`, output `_data/read-ladder-2026-12-01.txt`. Rungs 66,
67 and 68 were still running. Everything from 64 and 65 below is a
DIAGNOSTIC about the sampler; neither is a posterior and no number from
either may be quoted as a result.

| entry | start | window | max R-hat | ESS min | div of 8000 | good mode | longest chain |
|---|---|---|---|---|---|---|---|
| 64 | `start_dist` 1, shared | 13 h | **21.752 FAIL** | 4 | 33 | 3 of 8 | 5.92 h |
| 65 | `start_dist` 1, shared | 18 h | **19.540 FAIL** | 4 | 125 | 5 of 8 | 5.02 h |
| 54 | per-unit wrapped Beta | whole cycle | 1.024 PASS | 112 | 10 of 4000 | 0 of 4 | 62.79 h |
| 63 | `start_dist` 4, shared shape + per-unit phase | 13 h | 1.023 PASS | 314 | 11 | 8 of 8 | 35.24 h |

**THE RESULT IS THE 63-AGAINST-64 COMPARISON, AND IT IS CLEAN.** Entry 64 was
built as the ladder's base rung precisely so the ladder could not be confounded
with the sampler: it is entry 63's settings exactly -- 8 chains, non-centred
`cycle_length`, adapt_delta 0.99, `n_c` 384, 13 h window, cap 3. The ONLY
difference is `start_dist` 1 against `start_dist` 4, i.e. whether each
`grp_init` unit gets its own PHASE. Entry 63 passes with 8 of 8 chains in the
good mode; entry 64 fails at max R-hat 21.8 with 3 of 8.

**At 13 h, then, the per-unit phase is what makes the model sample.** This
retires the standing hypothesis that entries 55-57 failed for want of chains
or a better parameterisation (`findings.md`, "Entries 56 and 57").

**AMENDED 2026-12-02, when rungs 66-68 finished.** I wrote here that a start
with no per-unit freedom "cannot fit these 14 units at once" and that the
ladder's upper rungs therefore could not answer their question. The full
ladder does not support the first claim and contradicts the second: at 27 and
34 h the shared start gets 7 of 8 and 6 of 8 chains into the good mode, and
the failure is a small number of chains stuck at the `cycle_length` bounds.
See the next section.

**Widening does move things in the right direction, but not far enough.**
Diagnostic only: good-mode chains go 3 of 8 to 5 of 8 from 13 to 18 h,
`sigma_logit_cl` falls 1.085 to 0.816, and the shared shapes come off the
window's ceiling -- the implied sd of the starting ages is 86.0% of the
widest that window allows at 13 h and 69.2% at 18 h (against entry 63's
88.4%). Cells: posterior mean of the per-draw sd of starting ages, over the
uniform-start value w/sqrt(12).

| entry | window | cap | `start_alpha` | `start_beta` | sd of ages | widest | % of widest |
|---|---|---|---|---|---|---|---|
| 64 | 13 h | 3 | 1.036 +/- 0.041 | 1.759 +/- 0.271 | 3.23 h | 3.75 h | 86.0% |
| 65 | 18 h | 7 | 1.091 +/- 0.110 | 2.915 +/- 0.448 | 3.60 h | 5.20 h | 69.2% |
| 63 | 13 h | 3 | 1.531 +/- 0.376 | 1.253 +/- 0.216 | 3.32 h | 3.75 h | 88.4% |

**Prediction, among the two fits that pass only.** PSIS-LOO over the same
1130 observations, paired; elpd_diff relative to the better, more positive is
worse.

| entry | elpd_diff | se_diff | elpd_loo | se | p_loo |
|---|---|---|---|---|---|
| 63 | 0.0 | 0.0 | -852.5 | 28.6 | 80.0 |
| 54 | -2.1 | 5.9 | -854.7 | 28.4 | 84.9 |

Entries 64 and 65 have elpd_loo -1150.1 (se 25.7, p_loo 270.1) and -1043.4
(se 26.5, p_loo 204.5), shown for information only: a p_loo of 270 against 73
actual parameters is itself a statement that the fit is not a posterior.

## The window-width ladder, all five rungs read 2026-12-02

`_scripts/read-ladder.R`, output `_data/read-ladder-2026-12-02.txt`; the
per-trial breakdown is from the same fits. SLURM 35508 completed, 4.4 to
7.4 h per rung. **All five rungs fail the gate**, so nothing below is a
posterior and no number from a rung is quotable as a result.

### Widening does release the window, and the spread it releases is constant

Cells: posterior mean of the two shared Beta shapes +/- posterior sd; then
the sd of the STARTING AGES in hours, computed per draw from that draw's
shapes and summarised over draws. `widest` is the uniform-start value
w/sqrt(12) for that window, and `% of widest` is the posterior mean over it.

| entry | window | cap | `start_alpha` | `start_beta` | mean age | sd of ages | widest | % of widest |
|---|---|---|---|---|---|---|---|---|
| 64 | 13 h | 3 | 1.036 +/- 0.041 | 1.759 +/- 0.271 | 4.86 h | 3.23 h | 3.75 h | 86.0% |
| 65 | 18 h | 7 | 1.091 +/- 0.110 | 2.915 +/- 0.448 | 4.94 h | 3.60 h | 5.20 h | 69.2% |
| 66 | 24 h | 14 | 1.152 +/- 0.184 | 5.038 +/- 0.763 | 4.49 h | 3.50 h | 6.93 h | 50.6% |
| 67 | 27 h | 18 | 1.234 +/- 0.224 | 6.523 +/- 0.830 | 4.30 h | 3.35 h | 7.79 h | 42.9% |
| 68 | 34 h | 30 | 1.809 +/- 1.319 | 8.750 +/- 2.170 | 6.13 h | 3.52 h | 9.81 h | 35.9% |
| 63 | 13 h | 3 | 1.531 +/- 0.376 | 1.253 +/- 0.216 | 7.09 h | 3.32 h | 3.75 h | 88.4% |

**The sd of the starting ages is 3.23 to 3.60 h at EVERY window from 13 to
34 h, while the window's own ceiling triples.** The 13 h window was binding --
86% of the widest it allows -- and once the ceiling is lifted to 9.81 h the
data still choose about 3.4 h. This is the settled 2026-10-09 result, that
the data constrain the TOTAL stage spread and not how it is composed, now
shown for the window as well as for `b_shape` and `n_c`. It also says what
the inoculum's spread is, to the extent these data say anything: **sd about
3.4 h**, with a mean age of 4.3 to 4.9 h in the shared fits.

### The non-convergence is in `cycle_length`, never in the start

The six worst R-hat values in every failing rung are `cycle_length[j]` for
particular trials; `start_alpha` and `start_beta` are never among them. At
rung 68 the per-chain means make the mechanism plain. Cells: each chain's
posterior mean `cycle_length` for that trial, in hours; the bounds are 35
and 50.

| trial | chain means at the 34 h rung | R-hat |
|---|---|---|
| DSM265 | 41.0 41.3 41.0 **49.7** 41.0 41.0 **36.1** 41.0 | 12.95 |
| SJ733IBSMCS | 40.8 40.8 40.8 **49.7** 40.8 40.8 **35.8** 40.8 | 14.12 |
| OZ439/DSM265 | 40.6 40.9 40.6 **49.8** 40.6 40.7 **45.0** 40.6 | 9.68 |
| Piperaquine | 40.4 40.7 40.4 40.5 40.4 40.4 **35.6** 40.4 | 6.65 |

**Six of the eight chains agree closely; chain 4 sits at the upper bound of
50 h on three trials and chain 7 at or near the lower bound of 35 h on
several.** That is two stuck chains, not a general failure -- the case
`CLAUDE.md` says to distinguish before diagnosing.

### The failure mode changes along the ladder

Added columns: `cl fail` is how many of the 13 trials have a
`cycle_length` R-hat above 1.05; `at bound` is how many chains have any trial
within 0.5 h of 35 or 50 h; `lp__ gap` is the largest difference between a
chain's mean `lp__` and the best chain's, in log density units, so 0 would
mean every chain sits at the same height.

| entry | window | max R-hat | cl fail | good mode | at bound | `lp__` gap | div of 8000 | `sigma_logit_cl` | `cycle_length` | elpd_loo | p_loo |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 64 | 13 h | 21.752 | 13 of 13 | 3 of 8 | 4 of 8 | 514.1 | 33 | 1.085 | 42.951 h | -1150.1 | 270.1 |
| 65 | 18 h | 19.540 | 12 of 13 | 5 of 8 | 3 of 8 | 470.0 | 125 | 0.816 | 42.454 h | -1043.4 | 204.5 |
| 66 | 24 h | 20.375 | 12 of 13 | 5 of 8 | 3 of 8 | 466.8 | 11 | 0.837 | 42.457 h | -1045.0 | 204.8 |
| 67 | 27 h | 14.422 | 5 of 13 | 7 of 8 | 1 of 8 | 267.1 | 23 | 0.447 | 41.370 h | -908.5 | 113.1 |
| 68 | 34 h | 14.125 | 13 of 13 | 6 of 8 | 1 of 8 | 218.5 | 1101 | 0.575 | 41.229 h | -908.7 | 114.6 |
| 54 | whole cycle, per-unit | 1.024 PASS | 0 of 13 | 0 of 4 | 0 of 4 | 4.7 | 10 of 4000 | 0.776 | 41.815 h | -854.7 | 84.9 |
| 63 | 13 h, per-unit phase | 1.023 PASS | 0 of 13 | 8 of 8 | 0 of 8 | 5.3 | 11 | 0.385 | 40.839 h | -852.5 | 80.0 |

**Rung 67 is the closest to converging**, with 5 of 13 trials flagged against
12 or 13 everywhere else, and rung 68 has the smallest `lp__` gap but all 13
trials flagged, because R-hat is a cross-chain statistic and its one
bound-stuck chain contaminates every trial at once.

elpd_loo and p_loo for the failing rungs are shown for information only and
are not comparable; a p_loo of 270 against 73 actual parameters is itself a
statement that the fit is not a posterior. Among the two fits that pass,
entry 63 leads entry 54 by 2.1 elpd (se 5.9), which is not a separation.

**Everything improves monotonically with the window and then plateaus**:
good-mode chains 3 -> 7 of 8, `sigma_logit_cl` 1.085 -> 0.447, p_loo 270 ->
113, elpd_loo -1150 -> -909. Rung 68's 1101 divergences, 13.8% against 0.1 to
1.6% elsewhere, are the one thing that worsens; the cap of 30 gives the
shapes a hard geometry, and at that rung `start_alpha` has posterior sd 1.3
on a mean of 1.8.

**So the shared start is not hopeless at a wide window, and the obstacle is
not the start.** Rungs 67 and 68 are a small number of stuck chains away from
converging. The pre-registered next move for that is a reseed, which the
project has used before, not more per-unit freedom.

## The ladder restricted to its good-mode chains (DIAGNOSTIC, not reportable)

`_scripts/read-ladder-goodmode.R`, output
`_data/read-ladder-goodmode-2026-12-02.txt`. Lucas asked what the ladder's
elpd and p_loo do once the stuck chains are dropped.

**What this is and is not.** Dropping chains by a criterion and scoring what
is left is not the model's elpd; it is one mode's elpd, conditional on having
found it. p_loo falls mechanically, because much of what inflated it was the
two-mode mixture rather than the model's flexibility. **The one thing that
makes this defensible even as a diagnostic is that the criterion was fixed
before these fits existed** -- `read-entry6263.R`, 2026-11-26: mean
`sigma_logit_cl` below 0.5 and no trial within 0.5 h of the 35 or 50 h bound.
It was not tuned to this ladder. Entry 54 is excluded from the subsetting
because that criterion was built for the `start_dist` 1 and 4 family and
calls all four of entry 54's chains bad although the fit passes outright.

Cells: `chains` retained of run; `R-hat` the maximum over `cycle_length`,
`sigma_logit_cl`, `mu_logit_cl`, the start shapes and `log10_total0` AMONG
THE RETAINED CHAINS, so it asks whether those chains agree with each other,
not whether the fit converged; `elpd_loo`, its se and `p_loo` from `loo()`
on the retained draws with `relative_eff` computed from them; `k>0.7` the
count of observations whose Pareto k exceeds 0.7; `cycle_length` the
posterior mean over 13 trials on those chains. The models have 73 actual
parameters (windowed) or 113 (entry 54).

| entry | window | chains | R-hat (kept) | elpd_loo | se | p_loo | k>0.7 | `cycle_length` | `sigma_logit_cl` |
|---|---|---|---|---|---|---|---|---|---|
| 64 | 13 h | 3 of 8 | 1.110 fail | -858.1 | 28.6 | 69.7 | 2 | 41.11 h | 0.245 |
| 65 | 18 h | 5 of 8 | 1.143 fail | -848.7 | 28.4 | 65.7 | 0 | 41.19 h | 0.254 |
| 66 | 24 h | 5 of 8 | 1.064 fail | -848.1 | 28.5 | 65.6 | 1 | 41.05 h | 0.250 |
| 67 | 27 h | 7 of 8 | **1.037 pass** | -848.0 | 28.5 | 65.9 | 1 | 41.01 h | 0.251 |
| 68 | 34 h | 6 of 8 | 1.427 fail | -846.6 | 28.3 | 62.9 | 27 | 40.98 h | 0.229 |
| 63 | 13 h, phase | 8 of 8 | 1.048 pass | -852.5 | 28.6 | 80.0 | 3 | 40.84 h | 0.385 |
| 54 | whole cycle | 4 of 4 | 1.032 pass | -854.7 | 28.4 | 84.9 | 2 | 41.82 h | 0.776 |

Three things follow, none of them a result.

**1. p_loo collapses to about the true parameter count.** From 270, 205, 205,
113 and 115 on all chains to 69.7, 65.7, 65.6, 65.9 and 62.9 on the good-mode
ones, against 73 actual parameters. So the inflated p_loo WAS the mode
mixture, not model flexibility, and the retained draws behave like a single
posterior.

**2. Every rung's good mode agrees about the cycle length.** 41.11, 41.19,
41.05, 41.01 and 40.98 h, means over 13 trials, with `sigma_logit_cl`
0.23-0.25 throughout -- against 40.84 h for entry 63 and 41.82 h for entry
54. The window moves this by 0.2 h across a 21 h range of widths.

**3. Rung 67's retained chains agree among themselves**, max R-hat 1.037
over the model's own parameters. Rung 66 is close at 1.064. Rung 68's six do
NOT, at 1.427, so its "good mode" is not one mode, and its 27 observations
with Pareto k above 0.7 come from the same 13.8% divergence problem.

**This is the case for reseeding rung 67, and it is as far as the evidence
goes.** It does not say the 27 h window is better than entry 63: the paired
elpd differences among these subsets span 11.5 units with standard errors of
1.3 to 7.7, and each column has been conditioned on its own mode, so they
cannot rank models. What it says is that a 27 h shared window has a single
coherent mode that seven of eight dispersed chains found, and that a fit
which reached it from all chains would be a posterior worth comparing.

## Where the wall time actually goes, and why a GPU would not help

Asked 2026-12-02. Cells below are post-warmup unless stated: `leapfrog/iter`
is the mean number of gradient evaluations per iteration, `treedepth` its
mean with the share of iterations hitting the maximum of 12, `stepsize` the
adapted step, `warmup`/`sample` the slowest chain's two phases in hours, and
`ms/grad` that chain's sampling seconds over its own post-warmup leapfrog
count, i.e. the real per-gradient cost.

| entry | leapfrog/iter | treedepth | at max | stepsize | warmup | sample | ms/grad |
|---|---|---|---|---|---|---|---|
| 67, 27 h, failed | 217 | 7.4 | 0.0% | 0.0300 | 5.20 h | 2.99 h | 20.5 |
| 68, 34 h, failed | 388 | 7.1 | 0.2% | 0.0227 | 2.53 h | 4.86 h | 11.7 |
| 63, 13 h phase, passed | 3926 | 11.9 | 89.2% | 0.0009 | 15.39 h | 20.84 h | 18.3 |
| 54, whole cycle, passed | 1631 | 10.5 | 0.1% | 0.0030 | 31.49 h | 35.99 h | 63.5 |

**The per-gradient cost is nearly constant across the windowed fits at 12 to
21 ms; the leapfrog count varies 18-fold.** Entry 63's 35 h came from needing
3926 gradients per iteration at a step size of 0.0009, with 89% of iterations
hitting the treedepth cap -- a geometry problem, not a throughput one. Entry
54's 63.5 ms/grad is the one real per-gradient outlier, and it has 113
parameters against the windowed models' 73.

**Why a GPU is not the lever.** Four reasons, in increasing order of how
fundamental they are.

1. `cbsugreischar` has no GPU: `sinfo` reports GRES `(null)` and there is no
   `/dev/nvidia*` or `nvidia-smi`. This would be new hardware, not spare
   capacity.
2. `rstan` has no OpenCL path. It would mean porting the whole driver to
   `cmdstanr`.
3. Stan's GPU support accelerates a FIXED LIST of functions --
   `cholesky_decompose`, matrix multiply, `mdivide_*`, the GLM likelihoods,
   `gp_exp_quad_cov`. **This likelihood uses none of them.** `ew_poly_eval`
   is `lgamma`, `exp` and many short dot products over variable-length
   slices, inside loops over observations and burst generations; the
   matrix-exponential path exists only as a verification cross-check and is
   not what the sampler calls.
4. Even if it were offloadable, the reverse-mode autodiff tape stays on the
   host, so a kernel launch per small dot product is latency-bound. GPUs win
   on a few large dense operations, and this model has none.

**What would actually give a multiplier**, in order of expected return:

- **Fix the geometry.** The 18-fold leapfrog range is the whole story, and
  the pooled-`cycle_length` entries 69-72 are an attempt at exactly that. If
  pooling lands in entry 67's regime (217 leapfrogs/iter) AND converges, that
  is a bigger speed-up than any hardware change.
- **Tighten the Erlang truncation.** `archer_fit.stan`'s transformed data
  uses `k_erlang = 10`, i.e. the Poisson window runs to 10 standard
  deviations either side; the tail mass beyond 6 is about 1e-9. Narrowing it
  shortens every dot product in the inner loop and is a direct per-gradient
  saving in our own code. Untested; `_scripts/forward-map-scaling.R` and
  `high-nc-accuracy.R` are the machinery for measuring both the speed and the
  accuracy cost.
- **More threads per chain.** `reduce_sum` currently gets 4 threads, one
  whole L3 group. Eight threads per chain would mean two groups per chain and
  one fit at a time on the node; whether it scales depends on the grainsize
  and the combo count, and the existing thread-layout benchmark would settle
  it.

## Pooling `cycle_length` fixes the sampler and costs prediction

Entries 69-72 (`archer_fit_pooled_cl.stan`, one `logit_cl` broadcast to all
13 trials, shared windowed Beta start `start_dist` 1, windows 13, 18, 24 and
27 h with `start_shape_cap` 3, 7, 14 and 18, `n_c` 384,
`adapt_delta` 0.99, `max_treedepth` 12, 8 pinned chains, SLURM 35535), all
four read 2026-12-02 by `_scripts/read-pooled-cl.R`, output
`_data/read-pooled-cl-2026-12-02.txt`. Each is paired with its `no_pool`
counterpart among entries 64-67; the script asserts the two Stan data lists
are `identical()` element by element over all 51 elements, so the model is
the only difference in each pair.

**The gate.** Cells: max R-hat over all monitored quantities (gate is < 1.05),
smallest effective sample size over the same, divergent transitions out of
8 chains x 1000 post-warmup draws, and the longest chain's warmup plus
sampling in hours.

| window | model | entry | max R-hat | ESS min | divergent | wall (h) |
|---|---|---|---|---|---|---|
| 13 h | pooled | 69 | **1.001 PASS** | 2759 | 0 | 2.01 |
| 13 h | per-trial | 64 | 21.752 FAIL | 4 | 33 | 5.92 |
| 18 h | pooled | 70 | **1.002 PASS** | 2852 | 0 | 1.41 |
| 18 h | per-trial | 65 | 19.540 FAIL | 4 | 125 | 5.02 |
| 24 h | pooled | 71 | **1.002 PASS** | 3166 | 0 | 1.47 |
| 24 h | per-trial | 66 | 20.375 FAIL | 4 | 11 | 4.35 |
| 27 h | pooled | 72 | **1.002 PASS** | 2871 | 0 | 1.84 |
| 27 h | per-trial | 67 | 14.422 FAIL | 4 | 23 | 6.04 |

The diagnosis of the window-width ladder was right. All five `no_pool` rungs
failed with their six worst R-hat values on `cycle_length[j]`; with one
pooled cycle length the worst R-hat in all four fits is 1.001-1.002 and sits
on a `log_lik[i]` or `lp__`, the per-chain `lp__` gap is 0.4-0.9 log units
over 8 chains, there are **zero** divergences in all four, and each runs in
1.4-2.0 h at 130-149 leapfrogs per iteration with not one iteration at the
treedepth cap. These are the first fits with a **shared** windowed start to
pass the gate, and the first fits of any kind in this project to do it with
no divergences.

**The window ladder, run on fits that converge.** The same ladder as entries
64-68, now readable. Leave-one-observation-out PSIS-LOO over the same 1130
observations, paired; `elpd_diff` is relative to the best row and more
negative is worse; a gap inside about two `se_diff` is not a separation.
`sd of ages` is the posterior mean of the starting-age sd implied by the two
shared Beta shapes, `widest` is `w/sqrt(12)`, what a uniform start on that
window gives.

| entry | window | elpd_diff | se_diff | elpd_loo | p_loo | sd of ages | widest | % of widest |
|---|---|---|---|---|---|---|---|---|
| 72 | 27 h | 0.0 | 0.0 | -895.7 | 57.8 | 3.46 h | 7.79 h | 44.4% |
| 71 | 24 h | -0.2 | 0.2 | -895.9 | 58.1 | 3.54 h | 6.93 h | 51.1% |
| 70 | 18 h | -1.0 | 1.1 | -896.7 | 57.9 | 3.73 h | 5.20 h | 71.8% |
| 69 | 13 h | -9.5 | 4.4 | -905.2 | 57.9 | 3.21 h | 3.75 h | 85.6% |

**Widening from 13 h to 18 h buys 9.5 elpd (se 4.4); widening past 18 h buys
nothing** -- 18, 24 and 27 h are within 1.0 elpd of each other at se 1.1.
The implied starting-age sd settles at 3.46-3.73 h while the ceiling the
window imposes goes from 3.75 to 7.79 h. **The data want a starting-age sd of
about 3.5 h, the 13 h window was mildly binding, and 18 h is wide enough.**
That closes the window question: it is answered, and the answer is 18 h.

`p_loo` is 57.8-58.1 against **59** free parameters in all four pooled fits,
against 113.1-270.1 in their failed counterparts. Independent confirmation
that the inflated `p_loo` of the `no_pool` ladder was multimodality, not
model complexity.

**Prediction against the converged field.** Same LOO, paired, posteriors
only. `n_par` is the model's FREE parameter count: degrees of freedom in the
Stan `parameters` block, with a `unit_vector[2]` counted once since it has
one degree of freedom on the circle. Re-derived from each fit by
`_scripts/par-count.R`, output `_data/par-count-2026-12-03.txt`, not
asserted. (Earlier notes quoted 113 for entry 54 and 73 for entry 63. 113 is
that model's count of STORED values, which counts each of its 14
`unit_vector[2]` twice; it is also what `rstan::get_num_upars` reports, so it
is the dimension HMC actually explores, while 99 is the manifold's degrees of
freedom and the right number to read `p_loo` against. The 73 was carried over
from the shared-window rungs and is simply wrong for entry 63, which also has
14 phase angles.)

| fit | n_par | elpd_diff | se_diff | elpd_loo | se | p_loo |
|---|---|---|---|---|---|---|
| 63, per-unit phase, 13 h window | 87 | 0.0 | 0.0 | -852.5 | 28.6 | 80.0 |
| 54, per-unit wrapped Beta, whole cycle | 99 | -2.1 | 5.9 | -854.7 | 28.4 | 84.9 |
| 72, pooled cl, 27 h window | 59 | **-43.2** | 11.8 | -895.7 | 28.8 | 57.8 |
| 71, pooled cl, 24 h window | 59 | -43.4 | 11.8 | -895.9 | 28.8 | 58.1 |
| 70, pooled cl, 18 h window | 59 | -44.1 | 11.9 | -896.7 | 29.0 | 57.9 |
| 69, pooled cl, 13 h window | 59 | -52.7 | 12.5 | -905.2 | 29.0 | 57.9 |

**The best pooled fit predicts worse than entry 63 by 43.2 (se 11.8), 3.7
standard errors.** That is a separation, not a tie, and it does not shrink
with the window.

**What it does NOT establish.** Entries 69-72 differ from entry 63 in *two*
ways at once: the cycle length is pooled rather than per-trial, AND the start
is a single shared shape rather than a per-unit phase. The clean contrast for
pooling alone would be 69 against 64, but 64 is not a posterior and cannot be
used. **The 43.2 cannot be attributed to pooling rather than to the loss of
per-unit start freedom.** Pooled-`cycle_length` versions of entries 63 and 54
would isolate it, and are cheap: these fits run in under 2 h.

**Cycle length, hours.** Posterior mean over draws and over whatever grouping
the model has for `cycle_length` (1 trial for pooled, 13 otherwise), with the
2.5-97.5% quantiles of the draw-wise mean. Passing fits only. Wockner et
al.'s sine-wave fit on these data gives 38.8 h (95% CI 38.3-39.2).

| fit | mean | 2.5% | 97.5% |
|---|---|---|---|
| 69, pooled cl, 13 h | 41.037 | 40.751 | 41.334 |
| 70, pooled cl, 18 h | 41.179 | 40.823 | 41.586 |
| 71, pooled cl, 24 h | 41.022 | 40.706 | 41.431 |
| 72, pooled cl, 27 h | 40.971 | 40.662 | 41.379 |
| 54, per-unit wrapped Beta, whole cycle | 41.815 | 40.639 | 42.882 |
| 63, per-unit phase, 13 h | 40.839 | 40.169 | 41.457 |

The four pooled fits agree at 40.97-41.18 h across a window that doubles,
each with an interval 0.58-0.76 h wide against entry 54's 2.24 h. That
narrowness is the pooling assumption, not new information, and it costs 43.2
elpd. **Every converged model in this project is 2.0-3.0 h above Wockner et
al.'s 38.8 h**, and nothing in this arm moves toward it.

**The shared shapes are unchanged by pooling.** At each window the pooled and
per-trial shapes agree to within their posterior sds (13 h: alpha 1.048
against 1.036; 27 h: beta 6.183 against 6.523), and `start_alpha` still rests
on its lower bound of 1 in all four. Whatever limits a shared start is not
the window width and not the cycle-length hierarchy.

## The pre-registered reseed of entry 67 reproduces the failure exactly

SLURM 35534, seed 20261202, read 2026-12-02 by `_scripts/read-reseed67.R`,
output `_data/read-reseed67-2026-12-02.txt`. The model is entry 67:
`archer_fit.stan`, shared Beta start on a 27 h window (`start_dist` 1,
`start_shape_cap` 18), per-trial `cycle_length` through the non-centred logit
hierarchy, `n_c` 384, `adapt_delta` 0.99, `max_treedepth` 12,
8 pinned chains. **One reseed, reported either way, was written down before
the job was submitted.**

| run | max R-hat | ESS min | divergent/8000 | good mode | wall (h) | elpd_loo | p_loo |
|---|---|---|---|---|---|---|---|
| original | 14.422 FAIL | 4 | 23 | 7 of 8 | 6.04 | -908.5 | 113.1 |
| reseed | 7.777 FAIL | 4 | 62 | 7 of 8 | 3.72 | -867.9 | 84.5 |

Cells: max R-hat over all monitored quantities; smallest effective sample
size over the same; divergent transitions out of 8 chains x 1000 post-warmup
draws; chains in the good mode, defined in `read-entry6263.R` on 2026-11-26
as mean `sigma_logit_cl` < 0.5 with no trial within 0.5 h of the 35 or 50 h
bound; the longest chain's warmup plus sampling; and PSIS-LOO shown for
information only, since neither run is a posterior.

The failure is the same shape under a new seed: **7 of 8 chains in the good
mode, one chain out.** In the original it was chain 4, with
`sigma_logit_cl` 1.819 and a trial at 49.85 h, 0.15 h off the upper bound. In
the reseed it is chain 5, with `sigma_logit_cl` 1.506 and a trial at 35.40 h,
0.40 h off the *lower* bound. The seven good chains of the reseed agree
closely -- `sigma_logit_cl` 0.243-0.257, trial means spanning 40.20-43.31 h,
`lp__` within 7.5 log units -- and the bad chain sits 98.7 log units below
them.

**As pre-registered: this is the posterior's geometry, not the starting
values.** The second mode is reachable from dispersed inits at a rate of
roughly 1 chain in 8 and exists at both bounds, so it is not one bad
direction. **The shared-start family with a per-trial `cycle_length` is
exhausted at this window** and no further reseeds of it are warranted. Note
that pooling the cycle length removes this mode by construction, which is
what entries 69-72 show, so the two results are one finding: the second mode
lives in the per-trial `cycle_length` hierarchy.


## Splitting `grp_t0` from `grp_init`, and what it actually bought

Package commit `f3046ab` (2026-12-03). `log10_total0` used to be built into
the trajectory, which put it in the likelihood's deduplication key
`(grp_init, grp_cl, grp_R)` and meant one trajectory evaluation per series
as soon as the inoculum size varied by series. It is now applied per
observation AFTER the deduplicated trajectory, indexed by a new grouping
`grp_t0` that `archer_stan_data()` defaults to the `grp_init` column.

The change rests on one measured fact, not an argument: the chain is linear
and every start function returns `total0 * softmax(...)`, so the whole
trajectory is proportional to `10^log10_total0`. Over `log10_total0` from
−2 to 3 the worst departure from exact proportionality is **6.7e-16**
(`_scripts/nc-choice-probe.R`, `_data/nc-choice-probe-2026-12-03.txt`).

**Validation**, `_scripts/grp-t0-validate.R`,
`_data/grp-t0-validate-2026-12-03.txt`, against a reference captured from
the pre-change build in the live library before it was touched. Every row
is a `stopifnot` gate, not a report.

| check | what | result |
|---|---|---|
| A | `pooled_cl`, `start_dist` 1, 24 h, 59 par: log_prob and every gradient component at 8 fixed unconstrained points vs the pre-change build | 2.9e−11, 3.0e−10 |
| B | `no_pool`, `start_dist` 0, whole cycle, 113 par: same | 2.9e−11, 9.3e−10 |
| C | `grp_init` collapsed to 1 level vs 14, both 14 total0 groups, shared start — the same model | 5.8e−11, 3.5e−10 |
| D | per-series total0: 222 parameters as declared; gradient vs central differences | 6.9e−09 relative |
| E | Stan's `log_lik` vs an R-side reconstruction of all 1130 entries | 1.1e−09 |
| F | matrix-exponential cross-check (`run_check`) at `n_c` 96 | 4.1e−13 |
| G | `archer_stan_data(grp_init = "one", grp_t0 = "id")` vs the hand-patched list, 53 shared elements | identical |

**The speed claim I made for it was wrong, by a factor of about six.** I
argued the refactor was needed because a per-series `log10_total0` would
multiply the forward-map work 12.6×, from 14 trajectory combos to 177.
Measured, it does not. Cells: milliseconds per `grad_log_prob` call,
median of 20, single-threaded, at one fixed unconstrained point; `combos`
is the number of distinct trajectories one gradient evaluates.

| grouping | combos | n_par | `n_c` 384 | `n_c` 768 |
|---|---|---|---|---|
| entry 71 as run | 14 | 59 | 31.5 ms | -- |
| `grp_init` 1, `grp_t0` = series (the split) | 1 | 222 | 31.0 ms | 72.5 ms |
| `grp_init` = series (brute force) | 177 | 222 | 60.0 ms | 158.5 ms |

**The split is worth 1.9× at `n_c` 384 and 2.2× at 768, not 12.6×.** The
error was assuming per-gradient cost is proportional to the combo count.
It is not: `ew_poly_eval` costs per (combo, observation time) pair, not per
combo, and a large part of each gradient — building the `3*n_c − 1` D/C
vector, the `lgamma` arrays, the autodiff tape — does not scale with the
combo count at all. Going from 14 combos to 177 roughly doubled the cost;
going from 14 to 1 saved essentially nothing (0.98×).

So the refactor was NOT required to make per-series inoculum sizes
affordable: brute force at `n_c` 768 would be 5.0× entry 71's per-gradient
cost, which is a few hours, not days. What it is still worth keeping for is
that it separates two groupings that are not the same question — whose
STARTING AGE DISTRIBUTION a series uses, and whose INOCULUM SIZE — so a
later model can have a per-unit start and a per-series inoculum at once,
which `grp_init` alone cannot express.

**Cost projection for the two variants** at `n_c` 768 with the split: 2.3×
entry 71's per-gradient cost, so **3-4 h if the leapfrog count holds**, and
more if 222 parameters against 59 makes the geometry harder. Entry 71 ran
1.47 h.

## A per-series inoculum is worth +154.7 elpd, and it is the first thing to beat entry 63

Entries 75 and 76 (`archer_fit_pooled_both.stan`: ONE `R` and ONE
`cycle_length` for all 177 series, shared Beta start on [0, 24 h] with
`start_shape_cap` 14, `n_c` 768, `adapt_delta` 0.99, 8 pinned chains,
SLURM 35545, 4.9-5.0 h each). Every series gets its own `log10_total0`,
drawn from one distribution whose mean and sd are both estimated:
`anchor_log10_total0 = 0` for every group turns the anchor branch into
`log10_total0 ~ normal(delta_total0, sigma_total0)` with
`sd_bs_total0 = 1`. 75 keeps the 27 trial x cohort error groups (210
parameters); 76 estimates one `sd_iRBC` for all 177 (184). Read 2026-12-03
by `_scripts/read-t0series.R`, output `_data/read-t0series-2026-12-03.txt`.

**The gate.** Cells: max R-hat over all monitored quantities (gate < 1.05);
smallest effective sample size over the same, out of 8000 post-warmup draws;
divergences; longest chain's warmup plus sampling.

| entry | n_par | max R-hat | ESS min | divergent | wall (h) |
|---|---|---|---|---|---|
| 75, 27 error groups | 210 | **1.026 PASS** | 288 | 0 | 4.94 |
| 76, one error group | 184 | 15.474 FAIL | 4 | 0 | 5.04 |
| 71, the nearest converged comparison | 59 | 1.002 PASS | 3166 | 0 | 1.47 |

**Entry 76 fails on `logit_cl`**: chain 1 sits 146 log units below the other
seven, which agree within 2.4. So the single-`sd_iRBC` question is NOT
answered -- the model has a second mode and one chain in eight found it.

**Prediction, among posteriors only.** Leave-one-observation-out PSIS-LOO
over the same 1130 observations, paired. `elpd_diff` is relative to the best
row, more negative is worse; `n_par` is degrees of freedom in the Stan
parameters block (`_scripts/par-count.R`).

| fit | n_par | elpd_diff | se_diff | elpd_loo | p_loo |
|---|---|---|---|---|---|
| **75, pooled R+cl, per-series t0, n_c 768** | 210 | **0.0** | 0.0 | **-697.8** | 186.8 |
| 63, per-unit phase, 13 h window | 87 | -154.7 | 26.7 | -852.5 | 80.0 |
| 54, per-unit wrapped Beta, whole cycle | 99 | -156.8 | 27.0 | -854.7 | 84.9 |
| 72, pooled cl, 27 h window, n_c 384 | 59 | -197.9 | 22.9 | -895.7 | 57.8 |
| 71, pooled cl, 24 h window, n_c 384 | 59 | -198.1 | 22.9 | -895.9 | 58.1 |
| 70, pooled cl, 18 h window, n_c 384 | 59 | -198.8 | 22.9 | -896.7 | 57.9 |
| 69, pooled cl, 13 h window, n_c 384 | 59 | -207.4 | 23.4 | -905.2 | 57.9 |

**+154.7 elpd (se 26.7) over entry 63, 5.8 standard errors.** Every previous
comparison in this project has been a tie or a loss; this is the first
decisive gain, and it is large.

**PSIS is trustworthy here**, which had to be checked before quoting any of
it: with 177 intercepts over 4-8 observations per series, leaving one out is
a big perturbation. Counts of the 1130 pointwise Pareto k: entry 75 has 1088
at or below 0.5, 33 in 0.5-0.7, **9 in 0.7-1 and none above 1**, max 1.00.
That is comparable to entry 63 (3 above 0.7) and will not move a 154.7
difference, but those 9 points' contributions are unreliable.

### Why it wins: 71.5% of the inoculum variation is WITHIN `grp_init` units

Entry 75's 177 posterior mean `log10_total0`, split by the 14-unit grouping
every earlier fit used for the same parameter. Cells: sd of the 14 unit
means; pooled within-unit sd; the within share of total variance.

| between-unit sd | within-unit sd | within share | series per unit |
|---|---|---|---|
| 0.210 | 0.333 | **71.5%** | 6 to 24 |

**These are raw posterior means with no sampling correction.** Removing the
per-series estimation noise (mean posterior sd 0.175) puts the within-unit
share at **64.6%**, and 55.0% of the corrected total is within COHORT, so
the per-series resolution survives the correction that retracted the
per-series phase. See "At what level does each quantity vary?" below.

**Most of the real variation in starting parasite load is between series
inside a unit, and no `grp_init`-level parameter can represent any of it.**
That is the mechanism, and it is independent of the elpd: the model was
previously forcing every series in a unit onto one trajectory and charging
the mismatch to measurement error.

**And the measurement error duly shrinks.** `sd_iRBC` on log10(iRBC + 1),
posterior mean per error group then summarised over groups. Entries 75 and
71 have the same 27 trial x cohort groups, so these are directly comparable.

| entry | groups | mean over groups | min | max |
|---|---|---|---|---|
| 75 | 27 | **0.424** | 0.247 | 0.820 |
| 76 (failed) | 1 | 0.447 | -- | -- |
| 71 | 27 | 0.522 | 0.277 | 0.792 |

A 19% drop in the mean error scale, bought by letting series differ in level.

### What it does NOT establish

Entry 75 differs from entry 63 in **five** ways at once: pooled `R`, pooled
`cycle_length`, per-series rather than per-unit `log10_total0`, `n_c` 768
rather than 384, and a shared windowed start rather than a per-unit phase.
The 154.7 cannot be attributed to the per-series inoculum alone, however
strongly section 11 points that way. The clean contrast is entry 71 with
`grp_t0 = "id"` and nothing else changed, which is now cheap.

### The hierarchy's own parameters, and the other numbers

`delta_total0` is the grand mean of the 177 log10 inoculum sizes (the anchor
is 0, so it is the mean itself); `sigma_total0` is the between-series sd the
hierarchy estimates, prior half-normal(0, 1). Posterior mean (sd)
[2.5%, 97.5%] over 8000 draws.

| entry | delta_total0 | sigma_total0 | sd of the 177 means |
|---|---|---|---|
| 75 | -1.225 (0.076) [-1.372, -1.077] | 0.419 (0.027) [0.369, 0.475] | 0.381 |
| 76 (failed) | -1.317 (0.259) [-2.042, -1.060] | 0.421 (0.028) [0.369, 0.477] | 0.383 |

`sigma_total0` is sharply identified and nowhere near its prior's bulk.

**Cycle length 41.242 h [40.990, 41.523]** and a single **R of 17.5
[16.0, 19.1]**, against entry 71's 41.022 h and 15.0. The best-predicting
model in the project is still **2.4 h above Wockner et al.'s 38.8 h**
(95% CI 38.3-39.2), and moving the elpd by 155 did not move the cycle
length by more than 0.22 h.

**Raising `n_c` widened the start exactly as predicted.** The implied sd of
the starting ages is **4.42 h at `n_c` 768** against 3.54 h at 384 on the
same 24 h window, 63.8% of what a uniform start allows against 51.1%. The
settled 2026-10-09 finding is that the data constrain the TOTAL stage
spread; `n_c` 768 supplies less per-cycle dispersion, and the start took up
the slack. The 3.2-3.7 h band every earlier windowed fit reported was
conditional on `n_c` 384, not a property of the data.

**The weak point of entry 75 is the pooled `R`.** It is the slowest-mixing
parameter by a wide margin -- `logit_R` has an effective sample size of 288
out of 8000 and carries the fit's worst R-hat at 1.026, with every `R[j]`
inheriting both. The fit passes the gate, but that one parameter is thin and
a longer run would firm it up.

**Cost.** 78.4 ms per gradient against entry 71's 16.7, but only 84
leapfrogs per iteration against 149, so the wall time is 4.94 h against
1.47 h -- 3.4x, for 210 parameters at twice the `n_c`.

## Is R = 17.5 possible? The high R is in the data, not in the model

Raised by Lucas 2026-12-03 against entry 75. `_scripts/R-plausibility.R`,
output `_data/R-plausibility-2026-12-03.txt`. `R` here is the per-cycle
multiplication factor of the whole population -- merozoites per schizont
times the fraction that invade and survive -- so **R cannot exceed the burst
size**, and the gap is the invasion efficiency it implies.

**It is not the prior.** `logit_R ~ normal(-2, 1)` with `max_R` 50 gives a
prior median R of **5.96** and a 95% range of 0.94 to 24.50. The posterior
sits at 17.5, far above the prior's centre, and `max_R` is nowhere near
binding. The data are pushing R up against the prior, not following it.

**Nor is it an artefact of the fitting machinery.** A linear regression of
log10(parasites/uL) on time with a free intercept per series -- the raw
`para` column of `_data/wockner-cleaned.csv`, all 1130 observations in 177
series, `lm(log10(para) ~ 0 + id + time)` -- gives a common slope of
**0.029722 +/- 0.000690 log10 per hour**. The slope itself is a property of
the data and of nothing else. Converting it to R needs a cycle length and
one assumption, which is checked below:

| cycle length (h) | implied R | 95% from the slope |
|---|---|---|
| 38.800, Wockner et al. | 14.23 | 12.61-16.06 |
| 41.022, entry 71 | 16.57 | 14.58-18.83 |
| 41.242, entry 75 | **16.82** | 14.79-19.12 |
| 45.000 | 21.75 | 18.91-25.03 |

### The assumption that mapping needs, and what it is worth

**Lucas pushed back on this on 2026-12-03, and was right to.** The data are
circulating iRBC and so is the model's observable, and this project has
already found that naive readings of the circulating signal mislead -- the
observable period is not `cycle_length` (settled 2026-10-07), and the
apparent period even depends on which marker times it (2026-10-28). Reading
R off a slope assumes the CIRCULATING FRACTION has no trend across the
window. If it does, the slope measures growth plus that trend.

Tested rather than assumed, in `_scripts/circ-fraction-slope.R`, output
`_data/circ-fraction-slope-2026-12-03.txt`. In this model the total
population is exactly `total0 * R^(t/cycle_length)`, so the circulating
fraction `f(t)` is the forward map divided by that. At entry 75's posterior
means, the cycle-averaged f is **0.3945 at 72 h, 0.4091 at 144 h and 0.4047
at 216 h -- a 2.6% change across the whole window.**

| quantity | log10 per hour |
|---|---|
| total population, `log10(R)/cycle_length` | 0.030144 |
| the model's own noiseless CIRCULATING trajectory, regressed on the real observation times | 0.029769 |
| the real data, regressed | 0.029722 +/- 0.000690 |

**The circulating-only view costs 1.24% of the slope**, and correcting for it
moves the data-implied R from 16.82 to **17.43**, against entry 75's fitted
**17.51**. Note the 1.24% is NOT just the 2.6% drift in cycle-averaged f --
it is the net of that drift and of which cycle phases the real observation
times happen to land on, since f swings from 0.04 to 0.78 within a cycle and
the regression is run on those times, not a uniform grid. That is the right
quantity to correct by, because it is the error the actual sampling makes. So the fitted R and the raw growth of the data are the same fact,
and the distortion this project has been right to worry about is, for this
quantity, negligible.

**Why this channel is robust where the period channel is not.** The period
distortion is a within-cycle, phase-based effect: a one-sided visibility
window convolved with a broadening distribution moves the peak. The slope is
a cycle-averaged, amplitude-based quantity, and the broadening affects it
only through the slow drift in mean visibility measured above. The two are
different channels and findings.md already separates them under "How much of
the real-data shift this accounts for".

**What the check does NOT do.** It is internal: it uses the model's own
sequestration curve, which is FIXED DATA from the Kriek/Archer sigmoid and
is never estimated. If that curve is wrong in a way that makes real f(t)
trend, the correction is wrong by the same amount. The check also cannot
make the regression independent evidence -- once corrected it reproduces the
fitted R almost exactly, which is the point: **the regression is not a
second measurement of R, it is a demonstration that R is set by the data's
net growth rather than by the priors, the hierarchy, or the sampler.**
It does, however, cover one thing worth covering: the regression was run on
the REAL observation times, so any systematic correlation between sampling
time and cycle phase -- Greischar & Childs's first mechanism -- would have
shown up in the model's own regressed slope, and did not.

### The anchor, and the comparison that matters

Greischar & Childs (2023), `pdfs/mmcm.pdf`, doi 10.1016/j.pt.2023.05.006 --
a published critique of this exact quantity on this exact dataset:

- median burst size for *P. falciparum* is **15 to 18**, strain-dependent;
- "under ideal conditions, where all daughter parasites emerging from RBCs
  are successful, the PMR should fall close to the median burst size";
- in vitro PMRs typically fall **below 15**;
- **3D7, the strain in these data, has a reported in vitro PMR of ~8**;
- and **Wockner et al. estimate in vivo PMRs of 28.7 to 35.4** on these same
  infections, which that paper calls extraordinary and holds to be
  unexplainable by in vitro-to-in vivo differences.

Invasion efficiency each candidate R requires. 100% or more is impossible.

| candidate | R | bs=15 | bs=16 | bs=18 | bs=24 | bs=32 |
|---|---|---|---|---|---|---|
| entry 75 | 17.51 | 117% | 109% | **97%** | 73% | 55% |
| entry 71 | 15.01 | 100% | 94% | 83% | 63% | 47% |
| entry 63 | 13.98 | 93% | 87% | 78% | 58% | 44% |
| Wockner, low | 28.70 | 191% | 179% | 159% | 120% | 90% |
| Wockner, high | 35.40 | 236% | 221% | 197% | 148% | 111% |

**Lucas's concern is right: entry 75's R needs 97% invasion at the top of
the plausible burst-size range, and is flatly impossible below 18.** But it
is roughly HALF what Wockner et al.'s method returns on the same data, and
Wockner's high end is impossible at every burst size including 32. On this
axis our model is already closer to biology than the method the project
GOAL names.

### Turned round, this bounds the cycle length

The data's growth is fixed, so a ceiling on R is a ceiling on cycle length:
`cl_max = log10(R_max) / slope`. It assumes the observed net growth IS
per-cycle multiplication, and it inherits the 1.24% circulating-fraction
correction measured above -- the corrected column is the one to quote.

| ceiling on R | where it comes from | cl_max naive (h) | cl_max corrected (h) |
|---|---|---|---|
| 18.0 | median burst size, 100% invasion | 42.2 | **41.7** |
| 15.0 | median burst size low end, 100% invasion | 39.6 | **39.1** |
| 14.4 | 18 merozoites at 80% invasion | 39.0 | 38.5 |
| 8.0 | 3D7's reported in vitro PMR | 30.4 | 30.0 |

**Every converged fit here (40.8-41.8 h) survives only the most generous
reading**: burst size 18 at near-perfect invasion. Wockner et al.'s 38.8 h
needs R = 14.2, which is 79% invasion at 18 merozoites -- high but possible.
**This is an independent line of evidence that our cycle length is biased
long**, and it agrees in direction with the only other external anchor we
have. It is also a new constraint the project has not been using.

### Clearance tightens the bound, and the model has none

`mu` is **0 in every fit here**, so the model removes no parasites: its R is
the whole per-cycle change. The regression measures the same thing, the NET
change in what is counted. But biologically R is merozoites times invasion
success, and a real host also clears parasites, so

    observed net per cycle  =  R_biological  x  s,   s = fraction surviving a cycle

and the burst size caps `R_biological`, not the net. With clearance the
ceiling on the net is `R_max * s`, so `cl_max = log10(R_max * s) / g`.
At g = 0.030097 log10/h and a burst size of 18:

| survival per cycle `s` | cl_max (h) |
|---|---|
| 1.00, no clearance | 41.7 |
| 0.90 | 40.2 |
| 0.80 | 38.5 |
| 0.50 | 31.7 |

**Roughly 1.5 h of allowable cycle length per 10% of clearance.** Clearance
can only move the bound down, so 41.7 h is a ceiling on the ceiling, and any
real removal makes the converged fits at 40.8-41.8 h harder to defend, not
easier.

### AMENDED 2026-12-03: Garg et al. weaken this argument substantially

Lucas supplied `pdfs/Garg-2015.pdf` the same day. It counted the SAME 100
3D7 schizonts by classical 2-D light microscopy and by 3-D volumetric
confocal reconstruction: **2-D gives 15 merozoites per schizont, 3-D gives
22.** That is not a competing count, it is a measurement of the bias in
every 2-D count -- and Reilly et al. (2007), the source of the 15-18 band
used above, counted by Giemsa smear under light microscopy at 1000x,
selecting schizonts with "clearly separated merozoites with limited
overlaps". Garg's own 2-D figure of 15 sits inside Reilly's range, so the
3-D/2-D ratio of 1.47 plausibly applies: Reilly's Dd2 17.52 becomes ~25.7
and HB3 14.83 becomes ~21.8.

Redone at a burst size of 22, the 3-D measurement for the right strain:

| candidate | R | invasion efficiency needed at bs 22 | at bs 36 (genus max) |
|---|---|---|---|
| entry 75 | 17.51 | **80%** | 49% |
| entry 71 | 15.01 | 68% | 42% |
| Wockner, low | 28.70 | 130%, impossible | 80% |
| Wockner, high | 35.40 | 161%, impossible | 98% |

and the ceiling on cycle length, at the bias-corrected slope:

| ceiling on R | cl_max (h) |
|---|---|
| 22, Garg 3-D for 3D7, 100% invasion | **44.6** |
| 25.7, Reilly's Dd2 scaled by Garg's ratio | 46.8 |
| 18, the 2-D figure used above | 41.7 |

**So the bound no longer binds on our fits.** At 40.8-41.8 h with R near
17.5 the model needs about 80% invasion against a 22-merozoite burst, which
is high but not impossible, where against 18 it needed 97% and against 16 it
was flatly impossible. Lucas's original concern was right on the evidence
then available, and the right conclusion now is weaker than the one above:
**entry 75's R is uncomfortable rather than impossible**, and the
cycle-length ceiling has moved from 41.7 h to about 44.6 h.

What does NOT change: Wockner et al.'s 28.7-35.4 still needs 130-161%
invasion at 22 merozoites and only becomes arguable at the very top of the
genus-wide 8-36 range. Our R remains roughly half theirs. And clearance
still only moves the ceiling down.

One strain, one lab, 100 schizonts, no stated uncertainty, in vitro. The
honest use is to RAISE the burst size and WIDEN its uncertainty, not to swap
one point estimate for another.

### What it does not resolve

If 3D7's in vitro PMR of ~8 is the right ceiling, NO cycle length above
30.4 h is compatible with the observed growth, and nobody believes a 30 h
cycle. So something in the chain is wrong for everyone: either the observed
net growth over 72-216 h is not pure per-cycle multiplication -- which is
precisely Greischar & Childs's thesis, that stage structure and sampling
inflate apparent PMR -- or in vivo burst sizes genuinely exceed in vitro
ones by a lot. **The honest statement is that R and `cycle_length` are tied
by a nearly model-free constraint, that our pair is less implausible than
Wockner's, and that neither pair is comfortable.**

The test that would settle how much of our R is bias: generate data at a
known R and cycle length and see what the model returns. The machinery
exists (`_scripts/unitsim*`), and R has never been the quantity it was
pointed at.

## The entry-76 reseed fails worse, and the 27 error groups are what keep the posterior unimodal

SLURM 35573, seed 20261203, read 2026-12-04 by `_scripts/read-reseed76.R`,
output `_data/read-reseed76-2026-12-04.txt`. Entry 76 is entry 75 with ONE
`sd_iRBC` for all 177 series instead of 27 trial x cohort groups, and
nothing else changed. **One reseed, pre-registered in `TODO.md` before the
job ran, reported either way.**

| run | max R-hat | ESS min | divergent | wall (h) | chains far below best |
|---|---|---|---|---|---|
| 76 original | 15.474 FAIL | 4 | 0 | 5.04 | 1 of 8 |
| 76 reseed | **23.905 FAIL** | 4 | 0 | 3.23 | **2 of 8** |
| 75, 27 error groups | 1.026 PASS | 288 | 0 | 4.94 | 0 of 8 |

**The reseed is worse, not better.** The worst R-hat is on `cycle_length`
in both runs, and the per-chain picture shows at least THREE modes:

| mode | `cycle_length` | R | `lp__` | seen in |
|---|---|---|---|---|
| main | 41.94 h | 17.2-17.9 | about -618 | 7 of 8 chains (original), 6 of 8 (reseed) |
| secondary | **36.12 h** | 13.3-13.4 | about -762 | chain 1 of BOTH runs |
| boundary | 49.95 h | 11.9 | -1406 | chain 6 of the reseed only |

The 36.1 h mode is **reproducible across seeds** -- the same chain index
found the same place twice, to two decimals -- so it is a real feature of
this posterior, not a stuck chain. It sits about 145 log units below the
main mode, so it is not competitive, but it is worth noting that it lies
BELOW Wockner et al.'s 38.8 h rather than above it.

**As pre-registered, the single-`sd_iRBC` variant is not usable.** Entry
75's 27 trial x cohort error groups therefore stand as the error model
**untested against the alternative, not preferred over it**, and have to be
written up that way.

### The finding that was not the question

Entry 75, which differs ONLY in having 27 error groups, has an `lp__` gap of
**1.8 log units across all 8 chains** against the reseed's 789. The error
structure is not a nuisance choice here: **it is what makes the posterior
unimodal.** A plausible mechanism, untested: with one shared `sd_iRBC`,
series whose real scatter differs are forced onto a common scale, and the
likelihood can buy back the mis-scaled residuals by moving the cycle length;
with 27 groups the error scale adapts locally and the cycle length is left
to be determined by the shape of the oscillation. If that is right, it says
something about where cycle-length information actually comes from, and it
is testable by refitting at intermediate groupings.

For information only, since neither entry-76 run is a posterior: elpd_loo
-797.0 (original) and -989.5 (reseed), against entry 75's -697.8. The
reseed's `p_loo` of 308.7 against 184 real parameters is the multimodality
showing up exactly as it did in the `no_pool` window ladder.

## Entry 74 fails, so what pooling costs is still unattributed

Entry 74 is entry 54 with `model = "pooled_cl"` and nothing else changed:
`start_dist` 0, the per-unit wrapped Beta over the whole cycle, `n_c` 384,
`adapt_delta` 0.95. SLURM 35541, 32.4 h, read 2026-12-04 by
`_scripts/read-pooled-perunit.R`, output
`_data/read-pooled-perunit-2026-12-04.txt`. Entry 73 (entry 63 pooled) was
still running at 91% of sampling.

| entry | model | max R-hat | ESS min | divergent | chains | wall (h) |
|---|---|---|---|---|---|---|
| 74 | pooled cl | **1.596 FAIL** | 13 | 63/8000 | 8 | 32.4 |
| 54 | per-trial cl | 1.024 PASS | 112 | 10/4000 | 4 | 62.8 |

**A different failure from every other one in this project.** There is no
stuck chain: the eight `lp__` means run from -883.5 to -905.9, a gap of
22.4, spread fairly evenly, with per-chain `cycle_length` from 39.09 to
41.46 h and per-chain mean `b_shape` from 11.8 to 14.0. The worst R-hat is
on **`b_off_vec`**, the per-unit wrapped-Beta offsets, and on `b_offset[2]`
-- circular parameters that the chains are exploring at different wraps.
This is slow mixing on the offsets, not a second mode, so a longer run could
plausibly fix it where a reseed would not.

**Gate power matters here and should be said.** Entry 54 passed at 1.024
with FOUR chains; entry 74 fails at 1.596 with EIGHT. Eight chains is a
stricter test of the same posterior, so part of the difference is the gate
rather than the model. Entry 54's own convergence is less established than
its PASS suggests.

**The number, for information only, since 74 is not a posterior.** Paired
PSIS-LOO over the same 1130 observations gives pooling a cost of
**-9.2 elpd (se 3.8)** with the start held fixed. Set against the 43.2-52.7
that entries 69-72 lose to entry 63, the direction says the deficit is
mostly the SHARED START rather than the pooling -- but a failed fit cannot
carry that conclusion, and entry 73 against entry 63 is the better test
because both of those ran 8 chains.

Cycle length, also not reportable: 40.647 h [38.812, 42.207] pooled against
entry 54's 41.815 h [40.639, 42.882] over 13 trials spanning 39.39-45.60.

## Entry 73 also fails, and both pooled per-unit-start fits fail on CIRCULAR parameters

Entry 73 is entry 63 with `model = "pooled_cl"` and nothing else changed:
`start_dist` 4, the per-unit wrapped phase on a 13 h window, `n_c` 384,
`adapt_delta` 0.99, 8 chains. SLURM 35541, 42.0 h. Read 2026-12-04 by
`_scripts/read-pooled-perunit.R`.

| entry | start | model | max R-hat | ESS min | div/8000 | wall (h) |
|---|---|---|---|---|---|---|
| 73 | per-unit phase, 13 h | pooled cl | **1.093 FAIL** | 97 | 4 | 42.0 |
| 63 | per-unit phase, 13 h | per-trial | 1.023 PASS | 314 | 11 | 35.2 |
| 74 | per-unit Beta, whole cycle | pooled cl | 1.596 FAIL | 13 | 63 | 32.4 |
| 54 | per-unit Beta, whole cycle | per-trial | 1.024 PASS | 112 | 10 | 62.8 |

**Entry 73 is a near-miss, not a collapse.** Its `lp__` gap is 4.7 log units
over 8 chains and the per-chain `cycle_length` spans 40.38-40.87 h. The
worst R-hat is on **`phase_vec`** -- the per-unit wrapped phases, circular
parameters -- exactly as entry 74's worst is on **`b_off_vec`**, the
per-unit wrapped offsets.

**That is a pattern worth naming: pooling the cycle length makes the
per-unit CIRCULAR start parameters mix worse, in both start families.** A
mechanism worth testing: with per-trial cycle lengths a trial's own
`cycle_length` can absorb some phase mismatch, and pooling removes that
outlet and pushes it onto the angles. Neither fit has a stuck chain; both
are slow mixing on the circle.

**What pooling costs, with the start held fixed.** Paired PSIS-LOO,
pooled minus per-trial, so negative is the cost. NOT REPORTABLE, since the
pooled member of each pair fails the gate.

| pair | start | dof | elpd_diff | se_diff |
|---|---|---|---|---|
| 73 vs 63 | per-unit phase, 13 h | 87 -> 75 | **-5.4** | 4.0 |
| 74 vs 54 | per-unit Beta, whole cycle | 99 -> 87 | **-9.2** | 3.8 |

Both are small, and both are far smaller than the 43.2-52.7 that entries
69-72 lose to entry 63. **The direction says the deficit was the SHARED
START, not the pooling** -- consistently across two different per-unit start
families, and consistent with entry 75's +154.7 for per-SERIES freedom. It
cannot be stated as a result until a pooled per-unit fit passes the gate.

## Entries 75 and 76 on their good-mode chains (DIAGNOSTIC, not reportable)

At Lucas's request, 2026-12-04. `_scripts/read-7576-goodmode.R`, output
`_data/read-7576-goodmode-2026-12-04.txt`. A chain is in the good mode if
its posterior mean `lp__` is within 20 log units of the best, the same
criterion as entry 76's pre-registered verdict. Conditioning on the chains
that found one mode gives the distribution GIVEN that mode, and an R-hat
over chains selected for agreeing; the verdict that the single-`sd_iRBC`
variant is unusable is unaffected.

Entry 75 keeps 8 of 8 and is the control. Entry 76 keeps 7 of 8 (original)
and 6 of 8 (reseed).

**The good mode is well behaved, and reproducible across seeds.**

| fit | chains | max R-hat | min ESS | cycle_length | R | sd_iRBC |
|---|---|---|---|---|---|---|
| 75 | 8 of 8 | 1.026 | 303 | 41.242 [40.99, 41.52] | 17.51 | 0.424 over 27 groups |
| 76 original | 7 of 8 | 1.030 | 190 | **41.940** [41.63, 42.29] | 17.56 | **0.439** [0.420, 0.459] |
| 76 reseed | 6 of 8 | 1.036 | 150 | **41.942** [41.62, 42.29] | 17.67 | **0.440** [0.420, 0.460] |

R-hat over the model's own parameters, `log_lik` and `lp__` excluded. The
two entry-76 runs agree to **0.002 h in cycle length and 0.001 in
`sd_iRBC`** once the off-mode chains are dropped, from different seeds.
Both would clear the 1.05 gate on their retained chains. So the trouble is
not that the good mode is poorly explored; it is that other modes exist and
get found about a quarter of the time.

**What the error structure is worth, which is the interesting part.** One
shared `sd_iRBC` lands at **0.439**, close to entry 75's mean of 0.424 over
its 27 trial x cohort groups -- the pooled scale is about the average, as it
should be. But entry 75's groups run **0.247 to 0.820**, a 3.3-fold spread,
with a between-group sd of 0.147. **Forcing one scale onto a 3.3-fold real
spread is what buys the extra modes**, and it moves the cycle length by
**0.70 h**, from 41.24 to 41.94. For scale, entry 71 (27 groups, shared
windowed start, `n_c` 384) has a mean `sd_iRBC` of 0.522, which entry 75
lowered to 0.424 by giving each series its own inoculum.

**What the bad chains were doing to the full posterior.** Cells: the
full-fit posterior mean against the good-mode one.

| fit | cycle_length | R | sd_iRBC |
|---|---|---|---|
| 76 original | 41.213 -> 41.940 (+0.73) | 17.04 -> 17.56 (+0.52) | 0.447 -> 0.439 |
| 76 reseed | 42.215 -> 41.942 (-0.27) | 16.41 -> 17.67 (+1.26) | 0.514 -> 0.440 |

One off-mode chain in eight moves the reported cycle length by up to 0.73 h
and R by up to 1.26 -- both larger than the differences this project spends
days trying to resolve. That is the practical argument for the gate.

### Phase jitter: the "lower bound" framing is WITHDRAWN, and whether the real data have phase spread at all is open

2026-12-08. The jitter arm (SLURM 35665) was cancelled after 3 replicates
on Lucas's instruction; the cheap arm on the same jittered datasets did
complete (`_data/recovery-cheap-phase-2026-12-08.txt`).

**Jitter DAMPS the period estimators' error; it does not worsen it.** The
generator's coherent phase was repeatedly described in this file as
flattering a period estimator, so that "every bias measured for the
sine-wave and peak-to-peak is a lower bound". That is wrong. With
`SD_PHASE` 3.3 h, 100 replicates:

| truth | sine-wave bias, coherent | jittered |
|---|---|---|
| 38.8 h | +0.169 | **-0.196** |
| 41.4 h | **-1.618** | **-0.947** |

and across the 13-truth grid the bias span falls from **2.816 h** (-1.83
to +0.98) to **1.49 h** (-1.06 to +0.43). The wave is roughly halved and
smoothed, which is what de-cohering should do if ALIASING against the
fixed 12-hourly design is the dominant error -- and the 2026-12-06 grid
showed it is.

**And it moves the comparison against us, not for us.** Inverted, their
published 38.8 h implies a truth of **38.96 h** jittered (38.77 coherent),
and a 41.4 h truth would make their method report **40.45 h**, 1.65 h
above what they published, against 39.78 h coherent.

#### Is there phase spread in the real data at all? The evidence does not say so

The jitter arm was set up as though phase spread were established and the
coherent generator were the unrealistic case. That is backwards, and
Lucas caught it. The direct evidence is weak and mutually inconsistent:

| source | corrected phase sd | margin over its own noise |
|---|---|---|
| entry 63, per-unit `phase_vec` | **0.00 h** | 0.70 -- the spread is SMALLER than the uncertainty |
| entry 54, per-unit `b_off_vec` | 3.32 h | 1.22 |
| post-hoc per-series (`series-structure.R`) | 2.22 h | within-cohort component vanishes |

The one model that fits a phase explicitly and converges cleanly returns
**zero**.

**A mechanistic reason to expect little.** `time` is hours since
inoculation, and every inoculum came from ONE frozen donor unit. If the
starting age distribution is common, the phase is common by construction;
real differences need batch-to-batch variation in the thawed aliquot or
differences in development rate.

**The external evidence points at cohorts, not series.** Wockner et al.
state "the inoculum was not synchronized between cohorts", which
`claude/references.md` already flags as being about phase. That is
consistent with the audit's conclusion that a per-COHORT phase is what the
residuals support and a per-series one is not.

**And it may not be biology.** A per-series sample-timing offset is
indistinguishable from a phase in these data. The claim that jitter cannot
account for the observed shift was cut by the audit to a ~1.3x margin and
called marginal, not established.

**Both phase models are confounded.** Entries 54 and 63 carry
`log10_total0` at `grp_init` level, so neither can represent the 55% of
inoculum variation that sits within cohort -- worth +204 elpd.

**Consequence.** The COHERENT generator stays the base case and any jitter
run is a SENSITIVITY arm, not a correction. The choice is not neutral: it
moved the sine-wave's bias at a 41.4 h truth by 0.67 h.

### The mesh arm: a wrong `n_c` costs at most 0.45 h, so the head-to-head does not depend on knowing it

SLURM 35653, 12 replicates, finished 2026-12-08.
`_scripts/read-recovery-mesh.R`, output
`_data/read-recovery-mesh-2026-12-08.txt`. Truth 41.4 h throughout,
generated at Park et al.'s two synchronized replicates -- `n_c` 450 and
1009 -- and FITTED at 768 in every cell, a 1.71x overshoot and a 1.31x
undershoot. Interior inits. Good-mode read, as elsewhere.

**Why it was run.** The head-to-head arm generates and fits at the same
mesh, which hands our model a correct structural assumption the sine-wave
is not given, and assumes away the one setting known to move the answer:
the real-data ladder shifts `cycle_length` 41.05 -> 41.58 h across `n_c`
384 to 1536.

Cells: replicates; mean bias in hours over retained chains with its
standard error over replicates; the replicate sd; mean `R` and its bias
against the constant truth R0 = 15.8414.

| gen `n_c` | fit/gen | n | mean bias (h) | se | sd | mean `R` | `R` bias |
|---|---|---|---|---|---|---|---|
| 450 | 1.71x over | 6 | **+0.450** | 0.097 | 0.239 | 15.065 | -4.90% |
| **768** | 1.00 | 8 | **+0.143** | 0.077 | 0.205 | 15.471 | -2.34% |
| 1009 | 0.76x under | 6 | **+0.044** | 0.088 | 0.217 | 15.523 | -2.01% |

**1009 minus 450 is -0.406 h (se 0.132), z -3.1** -- a real effect, not
noise. But across the entire range the only external measurement of `n_c`
allows, the `cycle_length` bias stays between **+0.04 and +0.45 h** and the
`R` bias between **2.0% and 4.9%**.

**So the head-to-head does not depend on knowing `n_c`.** Even at the
worse end our error is an order of magnitude below PMRLC's 5.4-23.1% on
`R` and the sine-wave's -1.618 h on `cycle_length` at this truth. The
conditionality flagged when the arm was commissioned is now bounded rather
than open.

**The direction agrees with the real-data ladder.** Generating at 450 and
fitting at 768 means the fit assumes LESS dispersion than the truth has,
and biases LONG -- the same sign as raising the fit mesh on real data.

**The start compensates as the total-spread mechanism predicts**, which is
a consistency check rather than a new result: fitted `start_b` runs
1.9-2.7 at gen 450 against 3.1-4.1 at gen 1009, widening the start when
the mesh supplies too little dispersion and narrowing it when it supplies
too much.

**The gate, and the same boundary mode.** 1 of 12 passes on all 8 chains;
**11 of 12 would pass on retained chains**, with good-mode max R-hat
1.013-1.055 throughout. The two cleanest fits (gen 1009, replicates 1 and
2) are the two with `lp__` spreads under 2. Everything above is therefore
a good-mode DIAGNOSTIC, justified by the ~818 log unit separation
`_scripts/mode-barrier-profile.R` measured, and no headline claim is
reportable until the mode problem is understood.

### The two modes are genuinely separated: no reparameterisation can connect them

Lucas, 2026-12-07, after asking whether a symmetric Beta start
(alpha = beta) would fix the expensive arm's sampling problem: "run the
profile between the two modes". `_scripts/mode-barrier-profile.R`, output
`_data/mode-barrier-profile-2026-12-08.txt`.

**Why this had to come before any reparameterisation.** A BIJECTIVE
reparameterisation cannot remove a mode -- it relocates it and changes the
geometry the sampler sees. So the question that decides whether a geometry
fix can help at all is whether the modes are separated in the POSTERIOR,
or only along the straight line between them, which is a property of
direction and metric rather than of the distribution.

Task 13 of the random-init arm, truth 38.8 h replicate 7, which shows both
modes over 8 chains. Cells: `log_prob` at each mode's centre, built from
the per-chain posterior means and unconstrained.

| mode | chains | `cycle_length` | `start_a` | log_prob | gap from good |
|---|---|---|---|---|---|
| good | 1, 2, 5 | 39.24 h | 1.26 | -354.5 | -- |
| badA | 3, 4, 6, 7 | 47.76 h | 1.007 | -1105.2 | **750.7** |
| badB | 8 | 49.97 h | 1.006 | -1073.6 | 719.1 |

Two paths from the good mode to badA:

| path | what it does | trough below the good mode |
|---|---|---|
| **slice** | straight line in the unconstrained space | **-925.8** |
| **profile** | `cycle_length` fixed on a grid, every shape and location coordinate re-optimised | **-817.9** |
| | ratio | **0.883** |

**The read was fixed before the numbers were seen:** a profile within a few
log units of the slice means a real separation; a profile far shallower
means the barrier belongs to the straight line. Re-optimising recovers
only **12%** of the slice's depth. The trough stays **818 log units deep**,
falling monotonically from the good mode out to about 46.4 h before rising
slightly into badA.

**So the separation is a property of the posterior.** A symmetric Beta, a
mode-and-concentration form (`start_dist` 2/3, which already exists), or a
non-centred parameterisation would move the modes and change how often
chains land in each, but none of them connects these two. Reparameterising
to fix the gate failure is ruled out.

What is NOT ruled out is that the modes are the GENERATOR's doing. The
real-data fits at these settings -- entries 75, 78 and 80 -- pass cleanly
with `lp__` spreads under 2. The simulated data give every subject the
same noiseless trajectory, so the oscillation is perfectly coherent. That
hypothesis is now the only candidate left standing and the phase-jitter
run is what tests it.

#### A profiling error, and the earlier result it touches

**The first version of this profile returned values ABOVE the global
mode** -- +1174.4 against the good mode's -354.5. The cause is that the
JOINT DENSITY OF A HIERARCHICAL MODEL IS UNBOUNDED as a scale goes to
zero: drive `sigma_total0` down with the 177 `log10_total0` collapsing
onto `delta_total0`, or the `z_sd_iRBC` down with the residuals, and the
density diverges. That spike carries no posterior mass, so a chain never
visits it, but an unconstrained optimiser goes straight there.

**Maximising the joint density is therefore the wrong tool for "is there a
barrier"**, and the fix is to hold the scales -- `sigma_total0` and the 13
`z_sd_iRBC` -- at values interpolated between the modes, optimising only
shape and location. Every number above is from the corrected version.

**This affects `_scripts/nc-direction-mechanism.R`**, the FREE/FIXED start
profile that showed freeing the start flips the `n_c` direction. It uses
the same technique on the same model and had the same failure mode
available to it. Its numbers reproduced the MCMC to 0.03 h and 0.01 h, so
they were evidently not affected -- but that was the starting point's doing
and not a guard. It has been corrected to hold the scales as well, and
re-run; see the section on that result for the re-run's numbers.

### How much phase difference the per-unit fits actually implied: less than the notes have been saying

Lucas, 2026-12-07: "When we fit multiple phases, how much of a difference
among phases was implied by the fits?" `_scripts/phase-spread.R`, output
`_data/phase-spread-2026-12-07.txt`.

**The number this file has been quoting is wrong to quote.** Entry 63's
per-unit phases "span 7.75 to 38.92 h" is a LINEAR min-to-max on a
CIRCULAR quantity. On a 40.8 h cycle those two are 10.3 h apart one way
round and 31.2 h the other, and the linear range reads as almost a whole
cycle. The fitted phases are clustered: three units sit just after zero
and eleven just before it. Everything below is circular, with the linear
range shown only to mark what it was.

**Two fits have a per-unit phase, both grouped by `grp_init`** (14 trial
x inoculum units): entry 63's `phase_vec` (`start_dist` 4) and entry 54's
`b_off_vec` (`start_dist` 0). Cells: the circular mean and sd (Mardia,
sqrt(-2 log Rbar)); the mean resultant length, 1 for identical phases and
0 for phases spread evenly round the cycle; the largest separation
between any two units the SHORT way round; the mean within-unit posterior
circular sd; and the between-unit sd after subtracting it.

| | entry 63 | entry 54 |
|---|---|---|
| circular mean | 39.168 h | 13.621 h |
| circular sd | 2.007 h (4.9% of a cycle) | 5.816 h (13.9%) |
| mean resultant length | 0.9534 | 0.6826 |
| largest pairwise separation | 7.59 h (max possible 20.42) | 15.70 h (max 20.91) |
| mean within-unit posterior sd | **2.885 h** | 4.775 h |
| **noise-corrected between-unit sd** | **0.000 h** | **3.320 h** |
| ratio of between to within sd | **0.70** | 1.22 |
| LINEAR min-to-max, not to be quoted | 39.45 h | 15.70 h |

**Entry 63's phase spread does not survive the correction.** Its
between-unit variance is 4.03 h2 against a mean within-unit posterior
variance of 8.33 h2 -- the scatter of the point estimates is SMALLER than
the uncertainty on each one. Its 14 units are consistent with sharing a
single phase.

**Entry 54's does, at about 3.3 h**, 7.9% of a cycle. But the margin is
thin: between-to-within 1.22, where entry 63's is 0.70.

This is the third quantity to behave this way, after the per-series phase
(2026-12-04 audit) and the cohort-level `sd_iRBC` (2026-12-05). The rule
stands: compare the observed spread of per-unit estimates with their own
posterior uncertainty BEFORE adding a level.

**A confound in the 3.3 h that has no clean fix yet.** Both phase models
have `log10_total0` at `grp_init` level, 14 values, not per series:

| entry | phase | `log10_total0` | `sd_iRBC` |
|---|---|---|---|
| 54 | `b_off_vec` 14 | **14** | 27 |
| 63 | `phase_vec` 14 | **14** | 27 |
| 75 | shared start, no phase | **177** | 27 |
| 78 | shared start, no phase | **177** | 13 |

**No fit has ever had both a per-unit phase and a per-series inoculum.**
Entry 77 would have been the first and was cancelled for treedepth
saturation. So the 3.3 h is estimated in a model misspecified in exactly
the way that matters most -- 55% of the real variation in starting
abundance is within cohort, and entry 54 can represent none of it, which
is worth +204 elpd and drops `sd_iRBC` from 0.522 to 0.424 when fixed.
Whether that inflates, deflates or leaves the phase estimates alone is
UNTESTED; phase and level are different quantities, so there is no
mechanical reason for leakage, but the fit must compromise on trajectory
shape and the phase is what moves trajectory shape in time.

**Consequence for the phase-jitter experiment** queued in `TODO.md`: the
scale to draw at is about **3.3 h**, not the 7.75-38.92 h range that note
originally cited. That is a much smaller perturbation, and it weakens the
hypothesis that coherent phase explains the boundary mode -- 3.3 h of
jitter on a 41 h cycle may not de-cohere the oscillation enough to
matter. Still worth running, with lower expectations.

### The nuisances the expensive arm recovers, and a null for the `sd_iRBC` spread

Lucas, 2026-12-07: "what were the sd_iRBC, alpha, and beta estimates for
our recovery fits?" `_scripts/recovery-nuisance.R`, output
`_data/recovery-nuisance-2026-12-07.txt`. 16 random-init replicates read
on good-mode chains; DIAGNOSTIC, since 1 of them passes the gate.

The generator fixes every fitted quantity, not just `cycle_length` and
`R`, so each is a recovery test. The truths are entry 78's own posterior
means, set in `_scripts/recovery-gen.R`. Cells: mean over 8 replicates at
each truth, the standard error over replicates, and the bias as a percent
of the truth.

| parameter | truth | at 38.8 h | at 41.4 h |
|---|---|---|---|
| `start_alpha` | 1.0510 | 1.1634 (0.031) **+10.70%** | 1.1520 (0.021) **+9.61%** |
| `start_beta` | 3.1890 | 3.1048 (0.167) -2.64% | 3.2063 (0.117) +0.54% |
| `sd_iRBC`, mean over 13 | 0.3973 | 0.3871 (0.0045) -2.56% | 0.3869 (0.0044) -2.61% |
| `sigma_total0` | 0.4197 | 0.4174 (0.0053) -0.54% | 0.4165 (0.0050) -0.76% |
| `delta_total0` | -1.2248 | -1.1498 (0.032) +6.12% | -1.1558 (0.022) +5.63% |

**The error scale and the between-series inoculum sd come back well**:
`sd_iRBC` 2.6% low at both truths, `sigma_total0` within 1%. The 2.6% is
about two standard errors and identical at both truths, so it is probably
a small real bias rather than noise.

**`start_alpha` is the worst at ~10% high**, and the reason is likely
mechanical rather than interesting: its lower bound is 1 and the truth is
1.0510, so the posterior is one-sided and its mean must sit above the
truth. `start_beta`, with room on both sides, is recovered to within 3%.

**`delta_total0` is 5.6-6.1% high in log10**, putting the grand mean
inoculum at 10^-1.15 against a true 10^-1.22 -- about 18% high in linear
density. Consistent across both truths.

#### A null for how much of the real `sd_iRBC` spread is noise

The generator's observation error is **one number for all 1130
observations**, while the fit estimates **13 trial-level groups**. Every
group's truth is therefore the same, and the spread the fit returns across
them is pure estimation noise. That supplies a null the real data cannot:
until now the only evidence that the trial-level error structure is real
was the elpd ladder.

| | sd across the 13 fitted groups |
|---|---|
| this simulation, HOMOGENEOUS truth | **0.0398** (range over replicates 0.0146-0.0588) |
| entry 78 on the REAL data | **0.126** (groups span 0.268-0.742) |

**The real spread is about 3.2 times what pure estimation noise
produces.** The widest group range any replicate produced here is 0.283 to
0.529, against the real data's 0.268 to 0.742.

This is independent of the elpd argument and agrees with it: the
2026-12-05 ladder found 13 trial groups worth 61.4 elpd over one, while
the COHORT split within trials was noise (within-trial spread 0.056
against a mean posterior sd of 0.053, ratio 1.06). So the trial level is
real by two separate measures and the cohort level by neither.

**Caveat.** These are good-mode reads of fits that fail the gate. The
nuisances are far better behaved across chains than `cycle_length` is --
the off-mode chains differ in the start shapes and the cycle, less in the
error scale -- but every number here is still conditioned on the same mode
selection.

### CORRECTED 2026-12-07: the gate failure is a boundary MODE, not an initialisation basin

The section above diagnosed the expensive arm's gate failures as chains
initialising into a bad region and never leaving, and
`_scripts/recovery-expensive.R` gained `RECOV_INIT=interior` on that
reading -- initialising the two shared start shapes in the interval every
real-data fit occupies, `start_a` 1.10-1.60 and `start_beta` 2.20-4.60.
**The diagnosis was wrong and the fix does not work.**

Task 13 (truth 38.8 h, replicate 7) refitted with interior inits, against
the same dataset with Stan's default random inits. Cells: each chain's
posterior mean.

| | random init | interior init |
|---|---|---|
| chains within 20 log units of the best | 3 of 8 | **2 of 8** |
| max R-hat | 29.671 | 27.143 |
| off-mode `start_a`, `start_b` | 1.007, 1.25 | **1.007, 1.25** |
| off-mode `cycle_length` | 47.76 h | **47.76 h** |
| off-mode `R` | 32-35 | 32-36 |

**Chains that START in the interior still migrate to the boundary during
warmup and stay there**, 750 log units down. The inits are not being
ignored: pinning `start_alpha` and `start_beta` to 1.30 and to 9.00 and
reading draw 1 back reproduces them exactly, so `rstan` honours a PARTIAL
init list and the argument took effect.

So the right description is **a second mode at the start family's lower
boundary** -- both Beta shapes pressed to their lower limit of 1, giving a
near-uniform inoculum, with a ~47.8 h cycle and an `R` near 34 against a
true 15.8. It is a property of the posterior on these data, not of where
the sampler was put down, and warmup adaptation does not escape it. A
longer walltime or a reseed will not fix it; `RECOV_INIT` remains in the
script because it is harmless and documents what was tried, but it should
not be described as a fix.

This is the same boundary attractor entry 81 hit at `n_c` 1536 on the REAL
data (`findings.md`, "The `n_c` ladder, all four rungs"), where two chains
of eight went to `start_alpha` 1.011, `start_beta` 1.014 with a 46.9 h
cycle. There the mesh was fine enough that the start had to approach
uniform to supply the dispersion; here the mesh is 768, where the real-data
fits are comfortable.

### Why the simulated data trigger it and the real data do not: a hypothesis, untested

Entries 75, 78 and 80 fit the real data at these settings and PASS, with
`lp__` spreads under 2 over 8 chains. The simulated data differ from the
real data in one structural way that is written into the generator and
stated in `_scripts/recovery-gen.R`: **every simulated subject shares ONE
noiseless trajectory**, differing only in level and observation noise. Real
subjects differ in PHASE, though by less than this file long said: the
corrected between-unit sd is 3.3 h (entry 54) or zero (entry 63), not the
7.75-38.92 h linear range.

With identical phase the population oscillation is perfectly coherent, and
a flat start with a long cycle may alias onto it in a way that phase-spread
data would wash out. That would explain why a mode which costs 750 log
units is nonetheless reachable and stable here and absent there.

**This is a hypothesis and nothing in the project tests it.** It is
checkable: regenerate with per-series phase jitter and refit. That would
also relax the simplification which currently flatters the period
estimators -- coherent phase makes a period estimator's task easier, so
every bias measured for the sine-wave and peak-to-peak is a lower bound --
so the two questions share one experiment. It is the obvious next thing
after the mesh arm.

**THE LOWER-BOUND CLAIM IS WITHDRAWN, 2026-12-08.** Jitter DAMPS those
biases rather than worsening them -- the sine-wave's bias at a 41.4 h
truth goes from -1.618 to -0.947 h and the span across the truth grid
halves -- and whether the real data have ANY phase spread is open: the
one model that fits a phase explicitly and converges returns a corrected
sd of zero. See "Phase jitter: the lower bound framing is WITHDRAWN".

Until then the recovery numbers stand as good-mode DIAGNOSTICS, with the
750-unit separation making the chain selection unambiguous, and no
headline recovery claim is reportable.

## Multiplication rate: what the generator's truth for `R` is, and how our model compares with Wockner et al.'s own estimators

2026-12-07, Lucas: "how did our method perform compared to others in
estimating R", then "Let's resolve this issue with the generator's truth
first", then "compare against other PMR estimators". Three scripts:
`_scripts/recovery-truth-R.R`, `_scripts/recovery-pmr-compare.R` and
`_scripts/recovery-wockner-arm.R`, outputs
`_data/recovery-{truth-R,pmr-compare,wockner-arm}-2026-12-07.txt`.

### What our `R` is, read from the Stan source

`build_A()` sets `A[1, n_c] = R * lambda`: a bursting parasite contributes
`R` new parasites to compartment 1. Mortality is a SEPARATE term,
`A[i, i] = -(lambda + mu)`, and **`mu` is 0 in every production fit**
(`archer_stan_data()` defaults it to 0 and the saved data lists carry it).
So `R` is the **net per-cycle multiplication per parasite**. It is NOT the
population's growth: with Erlang development that is exp(n(R^(1/n) - 1)),
and the generator is in the same position, which is what makes them
comparable.

### The generator has four candidate truths and they differ by more than the measurement error

Dimensionless per-cycle multiplications. `R0 = beta * f * exp(-muR * alpha)`
is our `R`'s counterpart; `G_asym` is the asymptotic population growth at
the simulated mesh; `PMR_tot` and `PMR_circ` are the realised per-cycle
growth of the total and circulating populations over 72-216 h from
log-linear fits on the noiseless trajectory.

| truth | `f` | **R0** | G_asym | PMR_tot | PMR_circ |
|---|---|---|---|---|---|
| 38.8 h | 0.7303 | **15.8414** | 15.9204 | 15.1110 | 14.5064 |
| 41.4 h | 0.7309 | **15.8414** | 15.9204 | 15.8576 | 16.0406 |

**The circulating observable sits 8.4% BELOW R0 at a 38.8 h truth and 1.3%
ABOVE it at 41.4 h.** That truth-dependent gap is the definitional one the
2026-12-04 audit identified -- not estimator error -- and it is why the
truth had to be settled before any comparison.

**A calibration mismatch found while doing this.** `pak_f_for_G()` and
`pak_p_for_G()` default to `n = 384L` and `_scripts/recovery-gen.R` calls
them without passing `n`, while the simulation runs at `GEN_NC = 768`. The
target growth is converted to R0 through the inverse Euler-Lotka, which
depends on n, so the realised asymptotic growth is **15.9204 against the
16.0 asked for, -0.50%**. The fitted datasets are NOT invalidated -- the
truth is the realised value, computed from the simulation above rather than
from the target -- but the calibration should pass `n`, and does not yet.

### Our `R` against R0

Good-mode chains, DIAGNOSTIC: 1 of 14 fits passes the gate.

| truth | n | our `R` | se | bias vs R0 |
|---|---|---|---|---|
| 38.8 h | 7 | 15.406 | 0.431 | -0.436, **-1.0 se**, -2.75% |
| 41.4 h | 7 | 15.471 | 0.387 | -0.371, **-1.0 se**, -2.34% |

Unbiased to within one standard error at both truths, with a consistent
~2.5% low tilt that 7 replicates cannot resolve.

### Against Wockner et al.'s own estimators, on the same noisy replicates

**PMRLC is the comparator**, as this file already said in "Wockner et al.'s
own methods reproduced": it is per life cycle, as our `R` is. A first
version of this comparison omitted it and computed PMR48 POOLED across
series rather than per subject, which is not their method; Lucas caught
both. The numbers below come from driving `_scripts/wockner-sinewave.R`,
which reproduces their Table 5 and carries the two details that decide
reproduction -- the cohort fits seed the subject fits, and OZ439 Cohort 2's
period is fixed at 38.4 h -- rather than from a fresh by-subject fitter.

Each replicate is the MEDIAN over 177 subjects, their convention; then the
mean over 8 replicates. The data are `gen_data(cl, rep)` with the same
seeds the expensive arm uses, so these are byte-identical noisy datasets,
not noiseless ones.

| method | truth 38.8 h | truth 41.4 h |
|---|---|---|
| **Wockner sine-wave PMRLC** (fitted cycle) | **23.13%** | **5.36%** |
| Wockner sine-wave PMR48 (48 h assumed) | 159.88% | 77.76% |
| PMRreg = Wockner log-linear PMR48 | 203.76% | 48.97% |
| PMRobs, max over 2 d (Greischar and Childs) | 764.01% | 329.85% |
| **our model (DIAGNOSTIC)** | **2.75%** | **2.34%** |

Absolute percent error in recovering R0; lower is better.

**PMRLC is far the mildest of their four**, which is why benchmarking
against the others overstates our margin. Our model is about 2x better at
the 41.4 h truth and 8x better at 38.8 h. **PMRLC's error is strongly
truth-dependent** -- 23% against 5% -- the same aliasing-against-the-design
pattern that makes the period bias a wave in the truth.

The sine-wave converged for **121-128 of 177 subjects** on simulated data,
against the 136 of 177 they report on the real data, so their fitter is
behaving as published rather than failing on simulated input.

### What this does not establish

Our row is a good-mode diagnostic, not a posterior, until the
interior-initialised arms land. And the caveat on every row: the generator
gives every simulated subject the SAME noiseless trajectory, differing only
in level and noise, while real subjects differ in phase. Coherent phase
makes a growth-rate fit cleaner than reality, so their methods are shown
at their best here and ours gains nothing comparable, since it does not
read growth off an oscillation.

### PMRLC's error across the truth grid: a steep TREND, not the period estimator's wave

Lucas, 2026-12-07: "whether PMRLC changes across the same cycle lengths
used to find the wave with their cycle_length estimator".
`_scripts/recovery-wockner-grid.R`, output
`_data/recovery-wockner-grid-2026-12-07.txt`. Same 13 truths from 38 to
44 h in 0.5 h steps, 6 replicates each, the same driver through
`wockner-sinewave.R`.

**The test is clean because the target does not move.** `f` is chosen to
hit the growth target, so `R0 = pak_R0_from_G(G, n)` exactly, independent
of the cycle length; the script asserts it is constant across the grid to
better than 1e-9. Any variation in PMRLC's bias is therefore the
estimator, with nothing shifting underneath it. The observable `PMR_circ`
does move, by contrast, over 14.5 to 16.0.

Cells: the mean over 6 replicates of each replicate's median over 177
subjects; the bias against the constant R0 in percent; and the median
fitted life cycle against the truth.

| truth | PMRLC | se | bias vs R0 | fitted lc | lc error |
|---|---|---|---|---|---|
| 38.0 | 16.940 | 0.392 | +6.93% | 36.63 | -1.37 |
| 38.5 | 18.562 | 0.658 | +17.18% | 36.66 | -1.84 |
| 39.0 | 19.525 | 0.571 | **+23.26%** | 38.45 | -0.55 |
| 39.5 | 19.082 | 0.725 | +20.46% | 39.51 | +0.01 |
| 40.0 | 17.245 | 0.520 | +8.86% | 39.11 | -0.89 |
| 40.5 | 16.148 | 0.429 | +1.94% | 38.96 | -1.54 |
| 41.0 | 16.632 | 0.263 | +4.99% | 39.18 | -1.82 |
| 41.5 | 16.722 | 0.281 | +5.56% | 40.06 | -1.44 |
| 42.0 | 15.713 | 0.318 | **-0.81%** | 41.92 | -0.08 |
| 42.5 | 13.702 | 0.266 | -13.51% | 43.22 | +0.72 |
| 43.0 | 12.850 | 0.136 | -18.88% | 43.33 | +0.33 |
| 43.5 | 12.889 | 0.200 | -18.63% | 43.96 | +0.46 |
| 44.0 | 12.099 | 0.303 | **-23.62%** | 43.75 | -0.25 |

**It is a different shape from the period estimator's.** The bias spans
**46.9 percentage points, -23.6% to +23.3%**, and is dominated by a steep
monotone TREND: least squares gives **-7.13% per hour of truth with R^2
0.805**. The period estimator over the same grid had no such trend -- its
reported-against-truth slope is 1.111, i.e. roughly the identity -- and
was pure wiggle.

**A real wave sits on top of the trend.** The largest residual from that
line is 15.50 percentage points, **6.6 times its cell's standard error**,
with 5 of 11 step-to-step sign reversals and a typical cell standard error
of 2.01 points. So the departure from a straight line is deterministic, as
it was for the period, just smaller relative to the trend. (The period
estimator's residuals reached 75 standard errors.)

**PMRLC is unbiased only near a 41.9 h truth**, where the bias crosses
zero, and reaches +/- 20% within about 3 h either side. At Wockner et
al.'s own 38.8 h it would overstate R0 by roughly 20%; at our 41.4 h by
about 5%.

#### Why: the growth rate, not the period

PMRLC = 10^(m * period), both fitted. If both were exact, PMRLC would be
R0 at every truth. The TRUE growth rate is not constant across the grid --
a fixed per-cycle multiplication spread over a longer cycle is slower per
day, so m_true = log10(R0) / (cl/24). Cells: the ratio of the fitted to
the true growth rate, the ratio of the fitted to the true period, and
their product, which is what multiplies log10(R0).

| truth | m ratio | lc ratio | product |
|---|---|---|---|
| 38.0 | **1.0445** | 0.9639 | 1.0068 |
| 39.0 | **1.0772** | 0.9859 | 1.0620 |
| 41.0 | 1.0498 | 0.9557 | 1.0033 |
| 42.0 | 0.9820 | 0.9982 | 0.9802 |
| 43.0 | **0.9092** | 1.0076 | 0.9161 |
| 44.0 | **0.9029** | 0.9943 | 0.8978 |

**The growth rate carries it.** Its ratio runs 1.045 down to 0.903 across
the grid -- overestimated at short truths, underestimated at long -- while
the period ratio stays within 0.956 to 1.017. The two errors do not
cancel; the product tracks the bias. So PMRLC inherits little of the
period's wave and most of a separate, larger problem in the growth term.

That matters for how the comparison is read. Our model's `R` is biased
-2.3% to -2.8% and barely moves between the two truths; PMRLC's bias moves
by 18 percentage points between them. A gap quoted at a single truth
understates how much more stable ours is across the range the truth
plausibly occupies.

## The expensive arm, first read: our model recovers both truths, and the gate failure is an initialisation basin

SLURM 35624, read 2026-12-07 with 14 of 24 replicates finished (7 at each
truth, because the array alternates them). `_scripts/read-recovery-expensive.R`,
output `_data/read-recovery-expensive-2026-12-07.txt`. The arm fits entry
78's model to the datasets `_scripts/recovery-cheap-matched.R` already ran
the current methods on, so the two are exactly paired.

### The gate fails almost everywhere, and the reason is not interesting

**1 of 14 passes**, max R-hat 12-34 elsewhere, zero divergences anywhere.
The per-chain picture is unambiguous. Cells: each chain's posterior mean,
for one representative fit (truth 38.8 h, replicate 1).

| chains | `lp__` | `cycle_length` | `start_a` | `start_b` | `R` |
|---|---|---|---|---|---|
| 1, 3, 5, 6, 7, 8 | ~-453 | **38.77** | 1.11 | 3.11 | 14.7 |
| 2, 4 | **~-1195** | 47.8 | **1.007** | **1.25** | 32 |

The off chains are **~750 log units** worse, at a near-UNIFORM start with
both shapes at their lower bound of 1, a 47.8 h cycle and an `R` of 32
against a true ~15. That is the boundary attractor entry 81 hit at `n_c`
1536. At 750 units it is not a competing explanation of the data; it is a
basin some chains initialise into and never leave, because Stan's default
init is uniform(-2, 2) on the unconstrained scale and that reaches the
bound. Median `lp__` spread over 8 chains is 729.8 and the median fit
retains 6 of 8.

### Recovery, DIAGNOSTIC ONLY

Restricted to chains within 20 log units of the best. That is a
distribution given a mode, not a posterior, and an R-hat over chains
selected for agreeing -- but a 750-unit gap makes the selection
unambiguous in a way a 2-unit gap would not. Cells: bias in hours,
estimate minus truth, positive = long, over 7 replicates; its standard
error and sd over replicates; and how many retained-chain 95% intervals
contain the truth.

| truth | n | mean bias | se | sd | cover |
|---|---|---|---|---|---|
| 38.8 h | 7 | **+0.167** | 0.098 | 0.260 | 7/7 |
| 41.4 h | 7 | **+0.143** | 0.077 | 0.205 | 6/7 |

**Our model recovers both truths to within about 0.17 h.** Against the
sine-wave on the SAME datasets (its 200-replicate precision set):

| truth | ours (diagnostic) | sine-wave |
|---|---|---|
| 38.8 h | +0.167 | +0.169 |
| 41.4 h | **+0.143** | **-1.618** |

They match at 38.8 and we are eleven times better at 41.4.

### This reverses the inversion argument of 2026-12-06

That argument used the sine-wave's evidence alone: its 38.8 h inverts to a
truth of 38.77 h, so "their estimate is self-consistent and ours is the one
that needs explaining". With our model's bias now measured, both published
numbers have to be explained together.

| if the truth is | we would report | they would report | residual |
|---|---|---|---|
| **41.4 h** | ~41.54 (we got 41.36) | ~39.8 (they got 38.8) | **1.0 h, theirs** |
| **38.8 h** | ~38.97 (we got 41.36) | ~38.97 (they got 38.8) | **2.4 h, ours** |

**A truth near 41.4 leaves a 1.0 h residual and a truth near 38.8 leaves
2.4 h**, so 41.4 is the better explanation of the pair by more than a
factor of two. The remaining 1.0 h sits in the direction the generator's
known flattery of the sine-wave would push: coherent phase helps a period
estimator, and real phase spread should make their method report lower.

### The confound this arm assumes away, and the arm added to fix it

**The generator's mesh and the fit's mesh are both 768**, matched
deliberately. `pak_simulate()`'s `n` is the same construct as `n_c` -- an
Erlang development chain of `n` compartments traversed at rate `n`/alpha --
so the generator's per-parasite cycle-duration CV is 1/sqrt(768) = 3.61%,
exactly the fit's assumption.

That hands our model a correct structural assumption the sine-wave is not
given, and it assumes away the one setting known to move the answer: the
`n_c` ladder shifts `cycle_length` 41.05 -> 41.58 h across 384 -> 1536 on
real data. So **"+0.15 h bias" is conditional on knowing the mesh**, which
on real data we do not -- Park et al.'s two replicates imply 450 and 1009.

The mesh arm (`RECOV_ARM=mesh`) generates at **450 and 1009** at the 41.4 h
truth and still fits at 768: a 1.71x overshoot and a 1.31x undershoot of
the only external measurement of this quantity. Until it reads, the
head-to-head above is conditional and must be labelled so.

**Also not comparable to the audit's figure.** The original cheap arm ran
at generating mesh 384; everything from 2026-12-06 onward runs at 768. The
audit's "-0.07 h at entry 75's start" and the numbers here are different
quantities and must not be set side by side.

### The fix, and what is running

`RECOV_INIT=interior` initialises only the two shared start shapes in the
interval every real-data fit occupies (`start_a` 1.10-1.60, `start_beta`
2.20-4.60), identical at both truths, leaving `cycle_length` and everything
else to Stan. It does not touch the quantity being recovered. SLURM 35642
tests it on the worst case, task 13, where 5 of 8 chains went bad.

**No headline recovery claim is reportable until fits pass the gate on all
8 chains.** Everything above is a diagnostic.

## The recovery test, cheap arm rebuilt: the sine-wave's bias is a wave, and on this generator Wockner et al.'s 38.8 h needs no explaining

2026-12-06. `_scripts/recovery-gen.R` (the shared generator),
`_scripts/recovery-cheap-matched.R`, output
`_data/recovery-cheap-matched-2026-12-06.txt`. The expensive arm, SLURM
35624, fits our model to the same datasets and is running.

**The design.** Pak et al.'s structure with Kriek/Archer sequestration --
NOT our model, so both methods face an independent process -- at `beta` 22,
per-cycle growth G 16, generating mesh 768, with **entry 78's own fitted
inoculum, Beta(1.0510, 3.1890) on [0, 24 h]**, observed on the real
177-series design over 72-216 h with per-series level sd 0.4197 and
observation sd 0.3973, both from entry 78. The two arms draw their data
from the same function with the same seeds, so they are exactly paired.
This repairs the 2026-12-04 audit's first retraction: the original cheap
arm ran on the simulate function's defaults, `Beta(1,1)` on [0,13].

### The two truths the expensive arm fits

Bias in hours, estimate minus truth, positive = long. The matched set is
the 12 replicates the cluster is fitting; the precision set is 200
replicates and contains the matched 12 as its first 12, with identical data.

| truth | method | matched 12, bias (se) | precision 200, bias (se) |
|---|---|---|---|
| 38.8 h | sine-wave | +0.063 (0.217) | **+0.169 (0.046)** |
| 38.8 h | peak-to-peak | -3.113 (0.177) | -3.130 (0.055) |
| 41.4 h | sine-wave | -1.591 (0.091) | **-1.618 (0.021)** |
| 41.4 h | peak-to-peak | -2.054 (0.165) | -2.084 (0.073) |

### The bias is a smooth WAVE in the truth, not a constant and not a slope

200 replicates at each of 13 truths from 38 to 44 h in 0.5 h steps. Cells:
the sine-wave's mean report with the standard error of that mean, and the
bias.

| truth | reports | bias | | truth | reports | bias |
|---|---|---|---|---|---|---|
| 38.0 | 36.990 (0.034) | -1.010 | | 41.5 | 40.012 (0.022) | -1.488 |
| 38.5 | 37.708 (0.045) | -0.792 | | 42.0 | 41.549 (0.029) | -0.451 |
| 39.0 | 39.770 (0.042) | +0.770 | | 42.5 | 42.726 (0.028) | +0.226 |
| 39.5 | 40.484 (0.039) | **+0.984** | | 43.0 | 43.117 (0.025) | +0.117 |
| 40.0 | 39.626 (0.033) | -0.374 | | 43.5 | 43.709 (0.026) | +0.209 |
| 40.5 | 39.012 (0.022) | -1.488 | | 44.0 | 44.675 (0.024) | +0.675 |
| 41.0 | 39.167 (0.020) | **-1.833** | | | | |

**It rises to +0.98 at 39.5 h, falls to -1.83 at 41.0 h, and recovers.**
Only 4 of 11 steps change the sign of the step-to-step change, so the curve
is SMOOTH, not noisy -- but it is nowhere near a line. A least-squares fit
gives slope 1.111 with R^2 0.851 and **residuals up to 1.492 h, which is 75
times that cell's standard error**. The cell means are known to ~0.03 h, so
none of the shape is Monte Carlo error. The bias spans **2.816 h** over a
6 h range of truths.

So the right description is a **deterministic, strongly non-monotone
function of the true cycle length**. It cannot be corrected without knowing
the truth, and replication does not reduce it: a single published estimate
carries of order +/- 1.4 h of systematic uncertainty from this alone.

**TWO FRAMINGS OF MINE ARE WITHDRAWN, both stated to Lucas today before
this grid existed.** First, "strongly attenuated, slope 0.31": that came
from two points on a curve, and the 13-point slope is 1.111. Second,
"erratic": the 0.5 h grid shows a smooth wave, and the 1 h grid only looked
jagged because it was under-sampling it. The script's own section-5
narration asserted the attenuation conclusion in prose written before the
grid ran; it has been rewritten to state the question, report the numbers
and give the read both ways before any of them appear.

### Inverting it, which is the question their 38.8 h poses

Crossings found by checking each adjacent pair of grid points, since the
curve is not monotone and a fitted line must not be used here.

| | |
|---|---|
| their report of 38.8 h implies a truth of | **38.77 h** (the only crossing in 38-44 h) |
| a truth of 38.8 h would make them report | **38.945 h** |
| a truth of 41.4 h would make them report | **39.843 h** |
| for them to report our 41.358 h the truth would have to be | 41.94 h |

**This does not favour us, and the direction has flipped from what the
2026-12-04 audit left standing.** Their method is close to unbiased near
38.8 h and biased LOW by ~1.5 h near 41.4 h. So their published 38.8 is
exactly what a truth near 38.8 produces, while a truth of 41.4 would have
made them report about 39.8 -- a degree higher than they did. On this
generator **their estimate is self-consistent and ours is the one that
needs explaining.**

### What would weaken it, and what settles it

The generator gives every simulated subject the SAME noiseless trajectory,
differing only in level and noise; real subjects differ in phase, and entry
63's phases have a corrected between-unit sd of 0 h and entry 54's 3.3 h,
not the 7.75-38.92 h linear range this file long quoted. Phase spread blurs the population
oscillation and should degrade a PERIOD estimator specifically, which our
model is not. So this is the sine-wave at its best, not a neutral
comparison, and the curve above is a best case for it. It is also one
generator, with our own fitted inoculum: the mapping is a property of that
construction, not of the data.

**The expensive arm is now the decisive test rather than a confirmation.**
The cell that matters is truth 38.8 h -> what our model returns. If it
returns ~41.4 h there, our real-data estimate is our method and not the
biology, and that is the finding. If it returns ~38.8 h while the sine-wave
returns 38.945 on the same data, both methods agree at that truth and the
real-data gap has to come from somewhere neither arm has touched.

## Does freeing the start flip the `n_c` direction? Yes, and that is why the simulations disagree with the fits

Lucas, 2026-12-06: "The bias argument doesn't make total sense to me given
that we're finding increasing `n_c` causes `cycle_length` to increase in the
real-data fits, in contrast to the simulation fits. This suggests that those
simulations may not be capturing something important."
`_scripts/nc-direction-mechanism.R`, output
`_data/nc-direction-mechanism-2026-12-06.txt`.

**The code fact.** `build_unit()` in `_scripts/unitsim.R` never passes
`start_dist`, so every single-unit simulation fit uses `start_dist` 0, the
wrapped Beta over the whole cycle. Block A of the `n_c`-choice analysis --
the block the -0.59 h and the "overshooting is cheap" numbers come from --
requires `method = "fix"`, so `b_shape` is held at a pin and the start
cannot widen at all. Entries 75-82 use `start_dist` 1, a shared Beta on
[0, 24 h] with both shapes free.

**The predicted mechanism.** With the start pinned, raising the fit `n_c`
removes accumulated dispersion with no compensation available, and the only
remaining lever on total spread is the cycle length: `sd_acc` =
sqrt(k / `n_c`) with k = t / `cycle_length`, so a SHORTER cycle puts more
cycles in the window and recovers some of what the mesh took away. With the
start free, the start absorbs it and `cycle_length` is not needed as a
dispersion lever.

**The test, on the real data, no new sampling.** Profile the log posterior
over `cycle_length` at `n_c` 384 and 1024, holding it at a grid value and
maximising every other coordinate by L-BFGS-B on the unconstrained scale
with analytic gradients, started from entry 78's posterior means. The FREE
arm re-optimises the two start shapes; the FIXED arm holds them at entry
78's values. The read was fixed before running: the hypothesis predicts FREE
positive and FIXED negative, and anything else refutes it.

Cells: the profile's peak `cycle_length` in hours, by quadratic
interpolation through the best three grid points, and the step across the
mesh change.

| arm | `n_c` 384 | `n_c` 1024 | step |
|---|---|---|---|
| **FREE** (start re-optimised) | 41.078 | 41.460 | **+0.383** |
| **FIXED** (start at entry 78's shapes) | 41.544 | 41.307 | **-0.237** |

**CONFIRMED: freeing the start flips the sign.** The FREE arm moves +0.383 h
and the FIXED arm -0.237 h over the same mesh change, on the same data, in
the same model, with only the two start shapes treated differently.

**RE-RUN 2026-12-08 with the variance scales held, and the conclusion is
unchanged.** The profiling technique used here maximises `log_prob` over
the other coordinates, and the joint density of a hierarchical model is
UNBOUNDED as a scale goes to zero -- a failure mode that
`_scripts/mode-barrier-profile.R` ran into, returning profile values above
the global mode. This script was corrected to hold `sigma_total0` and the
13 `z_sd_iRBC` throughout, optimising only shape and location. The result
barely moves: **FREE +0.392 and FIXED -0.218**, against +0.383 and -0.237
before, with FREE peaks of 41.089 and 41.482 h against the fits' 41.053
and 41.474. So the original numbers were not affected -- the optimiser
never found the spike from that starting point -- but they were unguarded,
and the guarded version is `_data/nc-direction-mechanism-2026-12-08.txt`.

**And the FREE arm reproduces the MCMC**, which is what makes the profile
trustworthy here: its peaks are 41.078 and 41.460 against the fits' 41.053
(entry 82, good mode) and 41.474 (entry 80), agreeing to 0.03 h and 0.01 h.
The implied starting-age sd at the peaks is 3.609 h and 4.797 h against the
fits' 3.585 and 4.808. The profile is tracking the same surface the sampler
explored.

**What this settles.**

- The real data's direction and the simulations' direction are not in
  conflict and neither is wrong. **They are different experiments**, and
  the thing that differs is whether the starting age distribution can
  absorb the mesh change.
- **The `n_c` bias evidence in "Choosing fit `n_c` from outside the data"
  does not transfer to the entry-78 family**, which has a free start. That
  includes the "risk is one-sided" argument, and the use of it on
  2026-12-05 and 2026-12-06 to argue for a finer mesh. Both are withdrawn
  as applied to this family; the section stands for what it measured, a
  pinned-start model.
- **The ncgap arm (SLURM 35623) inherits the problem.** It is gen 1024
  fitted at 512 and 768 with `b_shape` fixed and `start_dist` 0, so it
  fills the gap the notes documented but says nothing about `n_c` 768
  against 1024 here. It must be written up as a pinned-start result.
- The remaining arguments for any particular mesh are the Park et al.
  anchor, which contains both 768 and 1024, and the convergence behaviour
  of the ladder itself, which favours the interior rungs. Prediction
  saturates and cannot choose. **So the mesh is currently chosen by
  external measurement and sampler behaviour, not by any bias argument.**

**The caveat this does not escape.** A profile with the other coordinates
re-optimised is a penalised profile of the posterior, not a marginal, and
its maximum is not the posterior mean -- only the direction of the shift
between meshes, and the difference between the two arms within a mesh pair,
are being read. The agreement with the MCMC in both arms' FREE peaks is
evidence that this is not misleading here, not a licence to quote profile
peaks as estimates.

## The `n_c` ladder, all four rungs: both ends fail at opposite boundaries, and `cycle_length` rises with the mesh

SLURM 35619 complete, read 2026-12-06 by `_scripts/read-nc-ladder-78.R`,
output `_data/read-nc-ladder-78-2026-12-06.txt`. All four rungs are entry 78
with ONLY `n_c` changed, asserted before submission
(`_scripts/preflight-80-82.R`): same 1130 observations, 196 parameters, 14
trajectory combos, 13 trial error groups, per-series hierarchical
`log10_total0`, shared Beta start on [0, 24 h] cap 14.

### The gate

Cells: max R-hat over all monitored quantities (gate < 1.05); smallest
`n_eff`; divergences out of 8000 post-warmup; longest chain's wall hours;
its sampling seconds per leapfrog in milliseconds.

| entry | `n_c` | max R-hat | n_eff min | divergent | wall (h) | ms/grad |
|---|---|---|---|---|---|---|
| 82 | 384 | **16.748 FAIL** | 4 | 0 | 1.51 | 21.1 |
| 78 | 768 | **1.015 PASS** | 363 | 0 | 5.10 | 81.5 |
| 80 | 1024 | **1.028 PASS** | 241 | 0 | 7.96 | 133.4 |
| 81 | 1536 | **23.804 FAIL** | 4 | 0 | 13.75 | 235.8 |

**Both ends fail and both interior rungs pass, and the two failures are at
OPPOSITE boundaries of the same Beta start family.**

| | `n_c` 384 (entries 79, 82) | `n_c` 1536 (entry 81) |
|---|---|---|
| chains off | 1 of 8, both fits | **2** of 8 |
| `start_alpha` | 13.06 | **1.011** |
| `start_beta` | 1.06 | **1.014** |
| what that start is | reversed: inoculum at the LATE end | **uniform** on [0, 24 h] |
| `cycle_length` there | 36.1 h | **46.9 h** |
| `lp__` penalty | 141-150 units | **588 units** |

So the coarse mesh's spurious mode is a late, narrow inoculum with a short
cycle, and the fine mesh's is a flat inoculum with a long one. They are not
the same pathology, and neither is a sampler nuisance to be reseeded away:
each is the start family running into a wall, in opposite directions.

### Prediction saturates, exactly as predicted

PSIS-LOO over the same 1130 observations; failing rungs excluded. dof 196 at
every rung.

| rung | dof | elpd_diff | se_diff | elpd_loo | p_loo |
|---|---|---|---|---|---|
| 78, `n_c` 768 | 196 | 0.0 | 0.0 | -692.1 | 167.3 |
| 80, `n_c` 1024 | 196 | -0.9 | 1.0 | -693.0 | 167.2 |

**-0.9 (se 1.0): a dead heat.** This is the 2026-10-09 saturation result
showing up where it was expected to -- the data bound stage dispersion from
above and not below, so prediction cannot separate meshes at or above 768.
It confirms that the `n_c` choice has to be made from outside the data, and
retrospectively justifies not having used elpd for it.

### But `cycle_length` does NOT saturate; it rises monotonically with the mesh

Entries 82 and 81 are their good-mode chains and are DIAGNOSTIC, not
posteriors; 78 and 80 pass the gate.

| entry | `n_c` | `cycle_length` (h) | step |
|---|---|---|---|
| 82 | 384 | 41.053 (good mode) | -- |
| 78 | 768 | 41.358 | +0.305 |
| 80 | 1024 | 41.474 | +0.117 |
| 81 | 1536 | 41.577 (good mode) | +0.103 |

The Erlang accumulation enters as sqrt(k / `n_c`), so if the mesh is moving
`cycle_length` through that term the relationship should be close to linear
in 1/sqrt(`n_c`). It is, to a degree that is hard to dismiss: **slope -20.73
h per unit of 1/sqrt(`n_c`), R^2 0.9988, largest residual 0.011 h**, and the
intercept at 1/sqrt(`n_c`) = 0 is **42.11 h**.

**Treat 42.11 as an extrapolation and nothing more** -- four points cannot
establish a functional form, two of them are good-mode summaries, and this
is a straight line through four numbers, not a model of anything. But the
direction is not in doubt, and it matters: **refining the mesh moves
`cycle_length` AWAY from Wockner et al.'s 38.8 h, not toward it.** The
family's apparent limit is 3.3 h above their estimate. No amount of mesh
refinement closes this gap; it widens it.

This also resolves the sign disagreement flagged on 2026-12-05. The
single-unit simulations shorten `cycle_length` as the fit `n_c` rises
(fit 512 - fit 384 = -0.59 h, 119 of 119 pairs); the real data lengthen it,
monotonically, over a 4x range of mesh. The two are not measuring the same
thing -- the simulations vary the fit mesh against a FIXED known truth,
while on real data the start absorbs what the mesh stops supplying -- but
the real-data direction is now established within one family over four
rungs, which is what entry 82 was run for.

### Why it rises: the total spread is fixed to 1.22%, and the start pays

In cycles, with k = 216 / `cycle_length` cycles elapsed at the last
observation: `sd_init` = (start sd in hours) / `cycle_length`; `sd_acc` =
sqrt(k / `n_c`); `sd_tot` their quadrature sum.

| entry | `n_c` | `sd_init` | `sd_acc` | **`sd_tot`** | init share of variance |
|---|---|---|---|---|---|
| 82 | 384 | 0.0873 | 0.1171 | **0.1460** | 35.8% |
| 78 | 768 | 0.1095 | 0.0825 | **0.1370** | 63.8% |
| 80 | 1024 | 0.1159 | 0.0713 | **0.1361** | 72.5% |
| 81 | 1536 | 0.1223 | 0.0582 | **0.1354** | 81.5% |

**`sd_tot` spans 1.22% across the rungs at `n_c` >= 768** while its two
parts trade off completely -- the initial share of the variance goes from
36% to 82%. The 2026-10-09 finding put this span at 12.7% over 9 rungs of
the exact chain in a different model family; here it is an order of
magnitude tighter. This is the cleanest confirmation of that result the
project has.

And it says where the failures come from. The start is Beta(a, b) on
[0, 24 h] with both shapes >= 1, so the widest it can be is uniform, sd
6.928 h. Holding `sd_tot` at 0.1362 cycles with a 41.5 h cycle, a start
carrying the whole total alone needs **sd 5.651 h, 81.6% of that maximum**.
The implied start is already at 73.4% of it at `n_c` 1536. **The window does
not run out of room, but it gets close** -- and entry 81's two off-mode
chains sitting exactly at the uniform boundary is what the approach looks
like from the inside.

### What this settles, and what to use

- **CORRECTED 2026-12-06, after Lucas asked why 1024 over 768.** The first
  version of this section called `n_c` 1024 "the best-justified rung" and
  gave as a reason that it "sits inside Park et al.'s 450-1009". **That is
  wrong twice.** Park's two synchronized replicates imply 1009 and 450, so
  1024 is just ABOVE the upper one, and 768 is the MIDPOINT of the interval
  -- containment favours 768 if it favours anything. On every quantity
  measured, 768 is equal or better:

  | | 78, `n_c` 768 | 80, `n_c` 1024 |
  |---|---|---|
  | max R-hat | **1.015** | 1.028 |
  | min `n_eff` | **363** | 241 |
  | divergences | 0 | 0 |
  | `elpd_loo` | **-692.1** | -693.0 |
  | paired elpd against the other | **+0.9 (se 1.0)** | -0.9 |
  | `p_loo` | 167.3 | 167.2 |
  | wall time | **5.10 h** | 7.96 h |
  | start, % of the uniform ceiling | **65.3%** | 69.4% |

  The elpd difference is nothing (0.9 units at se 1.0). But nothing in the
  data prefers 1024, it costs 56% more wall time, and its slightly worse
  R-hat, lower `n_eff` and closer approach to the uniform boundary all point
  the same way as entry 81's failure.

  **The one real argument for 1024** is the single-unit simulations'
  measured overshoot cell: fitting at 512 against a 384 truth, a 1.33x
  overshoot, gave mean |bias| 0.69 h against 0.79 h for the correctly
  specified fit. 768 -> 1024 is the same 1.33x ratio. So IF the truth is
  near 768, the finer rung should be very slightly less biased. That is weak
  -- `findings.md` itself calls the effect "partly luck", since the residual
  long bias of the correct fit and the shortening from a too-fine mesh
  cancel -- and it is one cell.

  **The argument that would settle it is running.** The ncgap arm (SLURM
  35623) measures gen 1024 fitted at 512 and 768, the 0.50x and 0.75x
  undershoots, against the existing fit-384 cell. Until it lands, the
  honest position is: **768 and 1024 are indistinguishable on these data,
  768 is cheaper and marginally better behaved, and 1024 is the
  risk-averse choice only if one believes Park's upper replicate over the
  lower.** Report whichever is used with the ladder, as the `b_shape` pin
  has always been reported.
- **Entry 80 as it stands:** passes the gate with zero divergences in
  7.96 h. **`cycle_length` 41.474 h [41.210, 41.794], `R` 17.13
  [15.68, 18.73].** Entry 78: **41.358 h [41.095, 41.659], `R` 17.29
  [15.87, 18.89].** The two differ by 0.116 h, which is 35 times the Monte
  Carlo error of the difference and is a real mesh effect, not noise.
- **384 is ruled out on three independent grounds** now: outside Park's
  interval, the direction the single-unit simulations say is the expensive
  one to get wrong, and the mesh at which a reproducible spurious mode
  appears in 2 of 2 fits.
- **1536 is not usable as this model stands.** Its failure is informative
  rather than fixable by a reseed: 2 of 8 chains went to the boundary, and
  the boundary is where the model has to go as the mesh refines.
- **The gap to Wockner et al. is not a mesh artefact**, and the mesh is the
  last of the model's own settings with a plausible claim on it. That
  pushes the remaining explanation onto the comparison itself, which is
  what the recovery test exists to do.

## The `n_c` ladder, PARTIAL READ 2026-12-05 (entry 82 only; superseded by the full read above)

SLURM 35619, entries 80-82, submitted 2026-12-05 after Lucas corrected the
framing: `n_c` 768 is anchored to Park et al.'s single-cell CV (450-1009),
the `R` hierarchy has no mechanism, and the single-unit simulations show
`cycle_length` is less biased as the fit mesh rises even past the generating
value. Entry 82 (`n_c` 384) finished first; 80 (1024) and 81 (1536) are
still running. Read by `_scripts/read-nc-ladder-78.R`, output
`_data/read-nc-ladder-78-2026-12-05.txt`, which is written to be re-run as
rungs land.

All four rungs are entry 78 with ONLY `n_c` changed, asserted before
submission (`_scripts/preflight-80-82.R`): same 1130 observations, 196
parameters, 14 trajectory combos, 13 trial error groups, per-series
hierarchical `log10_total0`, shared Beta start on [0, 24 h] cap 14.

**Why elpd is not the criterion here, and was not expected to be.** The
2026-10-09 result is that both dispersion profiles SATURATE -- the data
bound stage dispersion from above and not below -- so a flat elpd above 384
is what saturation predicts, not evidence that the meshes are equivalent.
The 2026-12-05 comparison of entries 78 and 79 that showed `n_c` 768 plus a
pooled `R` worth -6.3 elpd (se 4.2) is therefore a re-measurement of a known
null, and was wrongly offered as a reason to prefer the cheaper mesh.

### The gate

Cells: max R-hat over all monitored quantities (gate < 1.05); smallest
`n_eff`; divergences out of 8000 post-warmup; longest chain's wall hours;
and its sampling seconds per leapfrog in milliseconds.

| entry | `n_c` | max R-hat | n_eff min | divergent | wall (h) | ms/grad |
|---|---|---|---|---|---|---|
| 82 | 384 | **16.748 FAIL** | 4 | 0 | 1.51 | 21.1 |
| 78 | 768 | **1.015 PASS** | 363 | 0 | 5.10 | 81.5 |
| 80 | 1024 | running | | | | |
| 81 | 1536 | running | | | | |

### The same spurious mode, reproduced across seeds and across programs

Entry 82's chain 8 against entry 79's chain 5. Different seeds (20261205
against 20261204), different Stan programs (`pooled_both` against
`pooled_cl`), same mesh. Cells: that chain's posterior mean.

| quantity | entry 82, chain 8 | entry 79, chain 5 | the agreeing chains |
|---|---|---|---|
| `lp__` | -688.5 | -634.5 | -537 and -493 respectively |
| `cycle_length` (h) | **36.106** | **36.095** | 41.05, 40.97 |
| `start_alpha` | **13.056** | **13.061** | ~1.15, ~1.13 |
| `start_beta` | **1.063** | **1.059** | ~4.82, ~4.98 |
| `delta_total0` | -2.054 | -2.005 | -1.23, -1.19 |

**The two off-mode chains agree to three decimal places on the start shapes
and to 0.011 h on the cycle length.** It is one reproducible mode: the Beta
shapes reversed, putting the inoculum at the LATE end of the 24 h window
instead of the early end, with a 36.1 h cycle and a tenfold lower starting
density, paying 150 and 141 log units for it.

**And `n_c` 768 never visits it.** Entries 75 and 78 both pass, with `lp__`
spreads of 1.8 and 1.1 over 8 chains and zero divergences. So in this family
the score is **2 of 2 failing at 384 and 2 of 2 passing at 768**, with the
failures at the same point in parameter space.

That is a third argument for the finer mesh, and it is independent of the
other two: it owes nothing to Park et al. and nothing to the simulation bias
work. A mesh that costs 3.4x the wall time but removes a reproducible
spurious mode is buying something the elpd cannot show.

**It is 2 of 2, not a rate.** Four fits is a small base, and the right
reading is "the coarse mesh is where this mode has been found, twice, and
the fine mesh has not shown it in two tries" -- not a probability. Entry
67's second mode was quantified at roughly 1 chain in 8 only by running
enough chains to count; nothing like that has been done here.

### What the mesh does to the estimate

Entry 82 restricted to its 7 agreeing chains is DIAGNOSTIC, not a posterior,
and its own max R-hat over those chains is 1.067 at `logit_R` -- above the
gate even after selection, where entry 79's good mode was 1.017. Cells:
posterior mean [2.5%, 97.5%].

| rung | chains | `cycle_length` (h) | `R` |
|---|---|---|---|
| 82, `n_c` 384 | 7 good | 41.053 [40.793, 41.406] | 17.58 [16.08, 19.28] |
| 78, `n_c` 768 | 8, passes | 41.358 [41.095, 41.659] | 17.29 [15.87, 18.89] |

**Raising the mesh LENGTHENS `cycle_length` by 0.305 h**, which is the
opposite of what the single-unit simulations do: there, raising the fit
`n_c` shortens the estimate (fit 512 - fit 384 = -0.59 h, negative in 119 of
119 pairs). The two are not strictly comparable -- the simulations vary the
fit mesh at a FIXED known truth, while on real data raising `n_c` changes
the model and the start absorbs what the mesh stops supplying -- but the
sign disagreement is now measured within one family rather than inferred
across confounded fits, which is what entry 82 was run for. It is one step
of a ladder with two rungs outstanding.

### Where the dispersion goes

The start is Beta(`start_a`, `start_b`) on [0, 24 h]; for Beta(a, b) on
[0, W] the mean is W a/(a+b) and the sd is W sqrt(ab / ((a+b)^2 (a+b+1))).
Entry 82's row is its good-mode chains, since the off-mode chain's reversed
shapes drag the all-chain mean to `start_a` 2.638 and would make the start
look 0.5 h wider than the fit says.

| entry | `n_c` | `start_a` | `start_b` | mean (h) | sd (h) | % of uniform | 1/sqrt(`n_c`) |
|---|---|---|---|---|---|---|---|
| 82 | 384 | 1.150 | 4.820 | 4.622 | **3.585** | 51.7% | 0.0510 |
| 78 | 768 | 1.051 | 3.189 | 5.949 | **4.527** | 65.3% | 0.0361 |

**The start widens as the mesh refines, exactly as the settled 2026-10-09
finding requires**: the data fix the TOTAL stage spread, so a mesh that
supplies less per-cycle dispersion is compensated by a wider inoculum. These
reproduce the pattern from the other family -- entry 71 gave 3.54 h at 384
and entry 75 gave 4.42 h at 768 on the same window -- so it is a property of
the mesh, not of the error grouping or the `R` treatment.

## Entries 78 and 79: the whole gain is the per-series inoculum, and the error scale varies by TRIAL

SLURM 35616 tasks 78 and 79, finished 2026-12-04, read 2026-12-05 by
`_scripts/read-78-79.R`, output `_data/read-78-79-2026-12-05.txt`. Task 77
of the same array was still running. All four fits compared here are over
the same 1130 observations, asserted in the reader, and the data lists were
pre-flighted before submission (`_scripts/preflight-77-79.R`): entry 78
differs from entry 75's list in `n_grp_sd` and `grp_sd` alone, and entry 79
in `n_c` alone.

### The gate

Cells: max R-hat over ALL monitored quantities, which is the project's gate
(< 1.05) and includes the 1130 `log_lik` entries and `lp__`; smallest
`n_eff` over the same; divergent transitions out of 8000 post-warmup;
longest chain's warmup plus sampling.

| entry | what | max R-hat | n_eff min | divergent | wall (h) |
|---|---|---|---|---|---|
| **78** | entry 75 with 13 trial error groups | **1.015 PASS** | 363 | 0 | 5.10 |
| **79** | entry 71 with the per-series inoculum | **17.662 FAIL** | 4 | 0 | 0.91 |
| 75 | 27 trial x cohort error groups, `n_c` 768 | 1.026 PASS | 288 | 0 | 4.94 |
| 71 | unit-level inoculum, `n_c` 384 | 1.002 PASS | 3166 | 0 | 1.47 |

### Entry 78 passes, ties entry 75 on prediction, and is 14 parameters simpler

Leave-one-observation-out PSIS-LOO over the same 1130 observations.
`elpd_diff` is relative to the best row, more negative worse; `n_par` is dof
in the Stan parameters block (`_scripts/par-count.R`,
`_data/par-count-2026-12-05.txt`).

| fit | n_par | elpd_diff | se_diff | elpd_loo | p_loo |
|---|---|---|---|---|---|
| **78, 13 error groups** | 196 | **0.0** | 0.0 | **-692.1** | 167.3 |
| 75, 27 error groups | 210 | -5.7 | 6.6 | -697.8 | 186.8 |
| 63, per-unit phase | 87 | -160.4 | 26.6 | -852.5 | 80.0 |
| 54, per-unit wrapped Beta | 99 | -162.5 | 26.9 | -854.7 | 84.9 |
| 71, unit-level inoculum | 59 | -203.8 | 22.9 | -895.9 | 58.1 |

**78 against 75 is -5.7 (se 6.6), well inside one standard error: a tie.**
Entry 78 reaches it with 14 fewer parameters and a `p_loo` of 167.3 against
186.8, so it is the simpler of two models that predict the same.

### The `sd_iRBC` ladder, and the cohort split is fitting noise

Rungs: 1 group (entry 76, FAILED the gate, good-mode values only from
`_scripts/read-7576-goodmode-elpd.R` and not a posterior), 13 trial groups
(entry 78), 27 trial x cohort groups (entry 75). Everything else is
identical across the three. Cells: dof; `elpd_loo`; the paired elpd
difference from entry 75 with its standard error; `cycle_length` in hours;
and the mean, range and between-group sd of the fitted error scales on
log10(iRBC + 1).

| rung | dof | elpd_loo | vs 75 (se) | cycle_length | sd_iRBC mean | range | between sd |
|---|---|---|---|---|---|---|---|
| 1 (76, failed) | 184 | -759.2 | -61.4 (18.0) | 41.940 | 0.439 | -- | -- |
| **13 (78)** | 196 | **-692.1** | **+5.7 (6.6)** | 41.358 | 0.397 | 0.268-0.742 | 0.126 |
| 27 (75) | 210 | -697.8 | 0.0 | 41.242 | 0.424 | 0.247-0.820 | 0.147 |

**Of the 61.4 elpd that 27 groups buy over 1, going from 1 to 13 recovers
67.1 -- 109% of it -- and 13 to 27 gives back -5.7.** Of the 0.698 h that
27 groups move `cycle_length` away from one group's 41.940 h, 13 groups give
**0.582 h (83%)** and the cohort split the remaining 0.116 h.

**So the right reading of the 2026-12-04 comparison was never 27 against 1.**
That comparison established that a single error scale is wrong, which stands
at 61.4 elpd. It did not establish the resolution, and the resolution is
**trial, not trial x cohort**. The claim that "the 27 groups earn their keep
in prediction" is WITHDRAWN: 13 do, and the 14 extra parameters of the
cohort split buy nothing.

### Why: there is no cohort structure inside a trial

Entry 75's 27 scales nest inside entry 78's 13, every cohort belonging to
exactly one trial. If the cohort split were noise, entry 75's scales would
scatter around their trial's value by no more than their own posterior
uncertainty. Cells, per trial: entry 78's single fitted scale; the number of
cohorts entry 75 splits it into; the sd of those cohort scales; the mean
posterior sd of one cohort scale; and their ratio. The six trials entry 75
does not split are omitted; the full table is in the saved output.

| trial | 78's scale | cohorts | sd of 75's | mean post sd | ratio |
|---|---|---|---|---|---|
| DSM265 | 0.344 | 2 | 0.102 | 0.049 | 2.06 |
| Piperaquine | 0.424 | 4 | 0.077 | 0.055 | 1.40 |
| SJ733IBSMCS | 0.348 | 3 | 0.072 | 0.053 | 1.34 |
| MMV048_PartB | 0.451 | 2 | 0.054 | 0.045 | 1.18 |
| OZ439 | 0.529 | 3 | 0.079 | 0.067 | 1.17 |
| EFITA_OZGAM | 0.291 | 3 | 0.040 | 0.036 | 1.12 |
| Mefloquine | 0.742 | 3 | 0.070 | 0.089 | 0.78 |
| OZ439/DSM265 | 0.375 | 2 | 0.010 | 0.049 | 0.21 |

**Pooled within-trial sd of the 27 cohort scales: 0.056, against a mean
posterior sd of one scale of 0.053 -- a ratio of 1.06.** Noise-corrected,
the within-trial component is 0.018, against a between-trial spread of
0.126. The cohort refinement is estimating almost nothing.

This is the third quantity in this project to go the same way, and the
pattern is now worth stating as a rule. A per-series or per-cohort
refinement survives only where the data identify the quantity sharply
enough per unit: the inoculum does (signal to noise about 3:1 per series,
"At what level does each quantity vary?"), the phase does not (about 1:1,
audit item 4), and the error scale does not below trial level (ratio 1.06
here). **Check the ratio of the observed spread of per-unit estimates to
their own posterior uncertainty BEFORE adding a level**, not after.

### Entry 79 failed on one stuck chain, in a mirror mode of the start

Cells, per chain: mean `lp__` over 1000 post-warmup draws; `cycle_length`
in hours; `delta_total0`, the grand mean of the 177 log10 inoculum sizes;
and `start_alpha`, `start_beta`, the shared Beta shapes on [0, 24 h].

| chain | lp__ | cycle_length | delta_total0 | start_alpha | start_beta |
|---|---|---|---|---|---|
| 1, 2, 3, 4, 6, 7, 8 | -492.7 to -495.0 | 40.962-40.975 | -1.18 to -1.21 | ~1.13 | ~4.98 |
| **5** | **-634.5** | **36.095** | **-2.005** | **13.061** | **1.059** |

**The off-mode chain has the Beta shapes nearly REVERSED**, putting the
inoculum at the late end of the 24 h window instead of the early end, and
pays 141 log units for it. That is one stuck chain in a clearly inferior
mode, which by this project's own rule wants a seed or more warmup, not a
reparameterisation (`claude/gotchas.md`). On its seven good-mode chains the
fit is well behaved: max R-hat 1.017 over the model's parameters, minimum
bulk ESS 328.

### What entry 79 indicates about the attribution (DIAGNOSTIC, not reportable)

Entry 79 restricted to its 7 good-mode chains, with PSIS-LOO recomputed from
them. Conditioning on the chains that agree is not a posterior and the LOO
is a narrower predictive that flatters entry 79, so none of this is a
result; entry 79 fails the gate and the reseed is what would settle it.
Paired over the 1130 pointwise contributions, positive favouring the first.

| contrast | elpd_diff | se_diff | z |
|---|---|---|---|
| **79 good - 71**, the per-series inoculum ALONE | **+204.3** | 21.9 | 9.3 |
| 75 - 79 good, `n_c` 768 plus a pooled `R` | -6.3 | 4.2 | -1.5 |
| 78 - 79 good, the same plus 13 error groups | -0.6 | 7.8 | -0.1 |

**The whole gain is the per-series inoculum.** Changing that one thing
against entry 71, at `n_c` 384 with the per-trial `R` hierarchy left alone,
is worth +204.3 elpd -- more than entry 75's +198.1 over the same baseline
and more than the +154.7 over entry 63 that has been the headline since
2026-12-03. **Raising `n_c` from 384 to 768 and pooling `R` buy nothing
detectable**, -6.3 (se 4.2), and the error grouping buys nothing beyond
trial level.

The practical consequence is large. Entry 79 ran in **0.91 h** against entry
75's 4.94 h and entry 78's 5.10 h, because `n_c` 384 halves the mesh. If the
reseed confirms this, the per-series inoculum can be carried at `n_c` 384
and every further model in this family becomes a one-hour fit.

Two cautions. **`R` is not the same quantity across these rows** -- a single
pooled value in 75 and 78, a mean over the 13-trial hierarchy in 79 and 71
-- but it does not move much between them: **17.46 on entry 79's good mode,
17.29 in entry 78, 17.51 in entry 75**. (A first version of this section
gave 13.27 for entry 79 and concluded that pooling `R` shifts it by about
4. That was an indexing slip -- `R` is a per-trial vector in `pooled_cl`
and element 1 is ONE TRIAL, not the mean over 13. CORRECTED 2026-12-05;
`_scripts/read-78-79.R` now asserts the length. Entry 71's 15.01 is a
genuine mean over 13 and is the one low value here, with a 2.5-97.5%
interval of 6.83 to 23.18, which is the width the 2026-09-24 finding that
`R` is not identified predicts.) And **`cycle_length` has not moved**: 40.968
(79 good mode), 41.358 (78), 41.242 (75), 41.022 (71). Every converged model
in this project remains **2.2 to 2.6 h above Wockner et al.'s 38.8 h**, and
moving elpd by 204 did not change that.

## Entry 75 against entry 76's good mode, on PREDICTION (DIAGNOSTIC, not reportable)

At Lucas's request, 2026-12-04, following the section above: "compare the
diagnostics (including elpd, etc) for entry 75 to just the good-mode chains
of entry 76. Not reportable, I know, but useful."
`_scripts/read-7576-goodmode-elpd.R`, output
`_data/read-7576-goodmode-elpd-2026-12-04.txt`. Same chain selection as the
section above (a chain is in the good mode if its posterior mean `lp__` is
within 20 log units of the best); entry 75 keeps 8 of 8 and is the control,
entry 76 keeps 7 of 8 and its reseed 6 of 8.

**Why this is not reportable, and the reason bites harder on elpd than on
the parameter summaries.** A LOO computed from mode-conditioned chains is
the expected log predictive density of a NARROWER predictive distribution,
not an estimate of entry 76's elpd. Dropping the other modes removes
between-mode variance, which raises elpd when the retained mode fits well,
so the good-mode numbers FLATTER entry 76 and any gap entry 75 still shows
is a lower bound. `loo_compare`'s paired se assumes both inputs are
posteriors from the same data; only the "same data" half holds. Entry 76's
pre-registered verdict is untouched: max R-hat 15.474 original, 23.905
reseed, the single-`sd_iRBC` variant is not usable, and entry 75's 27
trial x cohort error groups stand UNTESTED against it rather than preferred.

**What makes this contrast worth running anyway: 75 and 76 differ in ONE
thing.** Same data list but for the `grp_sd` column, same `pooled_both`
program, same shared Beta start on [0, 24 h], same `n_c` 768, same per-series
`log10_total0`, same sampler settings and seed family. 75 fits 27 trial x
cohort error scales, 76 fits one. So the 0.70 h cycle-length difference and
everything below is attributable to the error grouping alone -- which is
exactly what the full-posterior comparison could not say, because entry 76
failed the gate.

### The sampler cannot tell these two models apart

Cells, over post-warmup transitions of the chains in the set: divergent
transitions; percent of iterations at `max_treedepth` = 12; mean treedepth;
mean adapted step size; mean `accept_stat` against a 0.99 target; and the
minimum per-chain E-BFMI, where below 0.3 flags poor energy exploration.

| fit | chains | divergent | at max | treedepth | stepsize | accept | min E-BFMI |
|---|---|---|---|---|---|---|---|
| 75 | 8 of 8 | 0 | 0.0% | 6.29 | 0.0504 | 0.991 | 0.866 |
| 76 original | 8 (all) | 0 | 0.0% | 6.22 | 0.0542 | 0.990 | 0.861 |
| 76 original | 7 (good) | 0 | 0.0% | 6.25 | 0.0529 | 0.991 | 0.861 |
| 76 reseed | 8 (all) | 0 | 0.0% | 6.36 | 0.0490 | 0.991 | **0.228** |
| 76 reseed | 6 (good) | 0 | 0.0% | 6.17 | 0.0548 | 0.989 | 0.859 |

**Every per-transition diagnostic is effectively identical**, including on
the failing fits: zero divergences everywhere, nothing at max treedepth,
step sizes within 10%. The only signal is the reseed's all-chains E-BFMI of
0.228, and that is the one pathological chain. **A fit here can be badly
multimodal with a spotless transition-level report**, which is worth
remembering before any future run is judged on divergences and treedepth.

### Mixing, and where the gate numbers come from

Cells: max R-hat and minimum bulk and tail effective sample size over the
MODEL'S OWN parameters, `log_lik` and `lp__` excluded, with the parameter
holding the worst R-hat. The good-mode rows are agreement statistics over
chains SELECTED for agreeing and are not convergence checks.

| fit | chains | draws | max R-hat | ESS bulk | ESS tail | worst |
|---|---|---|---|---|---|---|
| 75 | 8 of 8 | 8000 | 1.026 | 303 | 439 | `logit_R` |
| 76 original | 8 (all) | 8000 | 1.335 | 20 | 21 | `logit_R` |
| 76 original | 7 (good) | 7000 | 1.030 | 190 | 409 | `logit_R` |
| 76 reseed | 8 (all) | 8000 | 1.843 | 12 | 22 | `delta_total0[1]` |
| 76 reseed | 6 (good) | 6000 | 1.036 | 150 | 270 | `logit_R` |

**The all-chains figures here are 1.335 and 1.843, not the headline 15.474
and 23.905.** The gate is applied over ALL monitored quantities, which
includes 1130 `log_lik` entries and `lp__`; restricting to the model's own
parameters gives the smaller numbers. Both still fail. Quote the gate
numbers from the gate's own convention and these from this one; they are not
in conflict and must not be mixed.

`logit_R` is the worst-mixing parameter in every set, good mode or not, and
entry 75's 303 against the good mode's 190 and 150 means **the 27 error
groups also mix `R` better**, not just the cycle length.

(Entry 75's minimum ESS reads 303 here against the 288 in the section above
and in `read-t0series.R`: `posterior::ess_bulk` against `rstan`'s `n_eff`,
two estimators of the same thing, not a discrepancy.)

### The 0.70 h is 200 times the Monte Carlo error

Cells: posterior mean over the retained good-mode draws, its Monte Carlo
standard error, posterior sd, and 2.5-97.5% quantiles. `cycle_length` in
hours; `R` is the single pooled per-cycle multiplication factor; `sd_iRBC`
is on log10(iRBC + 1), a mean over the 27 groups for entry 75 and a single
parameter for entry 76.

| fit | quantity | mean | mcse | sd | [2.5%, 97.5%] |
|---|---|---|---|---|---|
| 75 | `cycle_length` | **41.242** | 0.0021 | 0.136 | [40.990, 41.523] |
| 76 original, good | `cycle_length` | **41.940** | 0.0028 | 0.169 | [41.627, 42.288] |
| 76 reseed, good | `cycle_length` | **41.942** | 0.0028 | 0.170 | [41.617, 42.289] |
| 75 | `R` | 17.507 | 0.0451 | 0.784 | [16.008, 19.089] |
| 76 original, good | `R` | 17.556 | 0.0698 | 0.969 | [15.767, 19.493] |
| 76 reseed, good | `R` | 17.674 | 0.0798 | 0.985 | [15.792, 19.625] |
| 75 | `sd_iRBC`, mean over 27 | 0.424 | -- | 0.147 | range 0.247-0.820 |
| 76 original, good | `sd_iRBC`, 1 group | 0.439 | 0.0001 | 0.010 | [0.420, 0.459] |
| 76 reseed, good | `sd_iRBC`, 1 group | 0.440 | 0.0001 | 0.010 | [0.420, 0.460] |

**The 0.698 h difference carries a Monte Carlo error of 0.0035 h**, about
200-fold, and is 4-5 posterior sds. It is a structural consequence of the
error grouping, not sampling noise. The two entry-76 seeds reproduce their
good mode to **0.002 h**, so that mode is a stable feature of the
single-scale model and not a chain accident. `R` moves by only 0.05-0.17,
well inside its Monte Carlo error, so **the error grouping moves the cycle
length and leaves the multiplication factor alone.**

### Prediction: entry 75 still wins by 61.4 elpd on entry 76's best showing

Leave-one-observation-out PSIS-LOO over the same 1130 observations,
recomputed from the retained chains with
`loo::loo(ll, r_eff = loo::relative_eff(exp(ll)))` -- the call `archer_loo()`
makes -- with the chain dimension subset first so `r_eff` comes from the
chains actually used. Data lists asserted to hold the same 1130 observations
in the same order. Cells: `elpd_loo` and its standard error, higher better;
`p_loo`, the effective number of parameters, against `n_par`, degrees of
freedom in the Stan parameters block; and counts of the 1130 pointwise
Pareto k by band.

| fit | n_par | elpd_loo | se | p_loo | k<=0.5 | 0.5-0.7 | 0.7-1 | max k |
|---|---|---|---|---|---|---|---|---|
| 75, all 8 chains | 210 | **-697.8** | 33.6 | 186.8 | 1088 | 33 | 9 | 1.00 |
| 76 original, all 8 | 184 | -797.0 | 29.7 | 180.1 | 1112 | 17 | 1 | 0.75 |
| 76 original, good 7 | 184 | **-759.2** | 30.1 | 149.0 | 1124 | 6 | 0 | 0.60 |
| 76 reseed, all 8 | 184 | -989.5 | 27.5 | 308.7 | 1094 | 29 | 7 | 0.85 |
| 76 reseed, good 6 | 184 | **-759.6** | 30.1 | 149.5 | 1122 | 8 | 0 | 0.69 |

Paired differences, entry 75 minus the row over the 1130 paired pointwise
contributions, so POSITIVE favours entry 75; `se_diff` is the paired
standard error and z their ratio.

| comparison | elpd_diff | se_diff | z |
|---|---|---|---|
| 75 - 76 original, all 8 | +99.2 | 18.2 | 5.4 |
| 75 - 76 original, **good 7** | **+61.4** | 18.0 | **3.4** |
| 75 - 76 reseed, all 8 | +291.7 | 19.6 | 14.9 |
| 75 - 76 reseed, **good 6** | **+61.8** | 18.0 | **3.4** |

**Giving entry 76 every advantage -- its own good mode, which narrows its
predictive in its favour -- entry 75 still predicts 61.4 elpd better at 3.4
standard errors.** The two seeds agree to 0.4 elpd. So **26 extra parameters
buy 61.4 elpd**, and the 27-group error structure is not merely what makes
the posterior unimodal; it predicts better on the chains where the
single-scale model behaves. The good mode also has a much lower effective
complexity, `p_loo` 149 against entry 75's 187, so the gain is not LOO
failing to charge for the extra scales.

### Robustness of the 61.4

Same paired differences, over the observations each check retains.

| check | elpd_diff | se_diff | z | n_obs |
|---|---|---|---|---|
| none, as above | +61.4 | 18.0 | 3.4 | 1130 |
| drop entry 75's 9 points with k > 0.7 | **+84.5** | 15.3 | 5.5 | 1121 |
| drop the largest-contributing group, Mefloquine.CH2 | +45.4 | 15.9 | 2.9 | 1074 |
| drop the whole Mefloquine trial | +39.3 | 14.5 | 2.7 | 998 |

The Pareto k check is the one that mattered: all 9 unreliable points are on
entry 75's side, and PSIS tends to be OPTIMISTIC at high k, so they could
have been manufacturing the gap. **Dropping them RAISES it to 84.5.**
Entry 75 has the higher pointwise elpd at **714 of 1130 observations
(63.2%)**, median paired difference +0.090, IQR 0.344, so the total is not
one tail.

### Where the gain lives, and it is the error scales

If the 27 groups earn their elpd, the gain should concentrate in the groups
whose own fitted scale is furthest from entry 76's single pooled 0.439.
Cells, per trial x cohort group: entry 75's posterior mean `sd_iRBC`, its
ratio to 0.439, and the summed pointwise elpd difference (75 minus 76's good
mode) per observation in that group. The six extremes of the 27, sorted by
ratio; the full table is in the saved output.

| group | n_obs | `sd_iRBC` (75) | ratio | elpd diff | per obs |
|---|---|---|---|---|---|
| EFITA_OZGAM.CH2 | 31 | 0.247 | 0.56 | +7.0 | +0.225 |
| DSM265.CH2 | 25 | 0.261 | 0.59 | +5.0 | +0.201 |
| ACT451840.CH1 | 45 | 0.268 | 0.61 | +7.1 | +0.158 |
| ... 21 middle groups ... | | | | | |
| OZ439.CH1 | 40 | 0.564 | 1.28 | **-5.1** | -0.128 |
| Mefloquine.CH1 | 34 | 0.735 | 1.67 | +6.6 | +0.195 |
| Mefloquine.CH2 | 56 | 0.820 | 1.87 | **+16.1** | +0.287 |
| **TOTAL** | **1130** | 0.424 mean | -- | **+61.4** | +0.054 |

**Spearman correlation of |log(ratio)| with the per-observation elpd
difference over the 27 groups: +0.698 (Pearson +0.786).** The gain is where
the prediction says it should be. Decomposed: the 11 groups with ratio <=
0.84 contribute **+54.2**, Mefloquine.CH1 and CH2 contribute **+22.7**, and
everything else nets **-15.5**. So the single scale is punished hardest in
the cohorts whose measurement error is genuinely SMALLER than average -- a
pooled scale makes the model needlessly uncertain about observations it
could have predicted sharply -- and in the two widest cohorts, where it is
over-confident about scattered points.

**One counterexample worth not papering over:** OZ439.CH1 and CH2, at ratios
1.28 and 1.34, LOSE 5.1 and 2.8 elpd, and Mefloquine.CH3 at 1.55 loses 0.6.
The relationship is a tendency, not a law, and entry 75's fitted scale is
itself estimated under entry 75's own 0.70 h shorter trajectory, so the
ratio is not a clean measure of a group's true dispersion.

### What this does and does not establish

**SUPERSEDED IN PART, 2026-12-05.** Entry 78 (the same model with 13 trial
error groups) passes the gate and TIES entry 75 at -5.7 elpd (se 6.6) with
14 fewer parameters, and going from 1 group to 13 recovers 109% of the 61.4
below. So the 61.4 is a real statement that ONE scale is wrong, and the
0.698 h a real consequence of it, but neither is an argument for 27 groups:
the resolution is TRIAL. The within-trial spread of entry 75's 27 cohort
scales is 0.056 against a mean posterior sd of 0.053, a ratio of 1.06, so
the cohort split estimates almost nothing. See "Entries 78 and 79" below.

**Does:** the error grouping is the single thing separating these two fits,
and it moves `cycle_length` by 0.698 h with a Monte Carlo error of 0.0035 h,
costs 61.4 elpd when collapsed to one scale even on its own good mode,
improves the mixing of `logit_R` by 1.6-2x, and the elpd gain tracks the
groups whose scale is furthest from pooled at Spearman +0.698.

**Does not:** say anything about entry 76 as a posterior, or license 41.94 h
as a candidate estimate. It also does not establish that 27 trial x cohort
groups is the RIGHT resolution -- only that 1 is too few. The `sd_iRBC`
grouping ladder on `TODO.md` (1 / 13 / 27, everything else at entry 75's
settings) is still the thing that would answer that, and this section
sharpens its motivation: an intermediate grouping is now predicted to
recover most of the 61.4 and most of the 0.70 h. **That prediction was
made here and has since been TESTED AND CONFIRMED** -- entry 78 recovers
109% of the 61.4 and 83% of the 0.70 h (2026-12-05).

**And a caution for the cycle-length headline.** A choice nobody framed as
being about the cycle length -- how many groups the measurement error gets --
moves it 0.70 h, which is a third of the 2.4 h gap to Wockner et al.'s
38.8 h and three times the span of the whole window-width ladder. Whatever
number this project eventually reports has to be accompanied by the error
grouping it was conditional on, exactly as cycle lengths are already
reported with the `b_shape` pin.

## The recovery test, current methods: both are biased, and the sine-wave's bias does NOT rescue our cycle length

`_scripts/simstudy-cheap-arm.R`, output
`_data/simstudy-cheap-arm-2026-12-04.txt` and the draws in
`_data/simstudy-cheap-arm-2026-12-04.rds`. 26 cells, **100 replicates
each**, generated from Pak et al.'s structure with Kriek/Archer
sequestration at a known cycle length and per-cycle growth, observed on the
real 177-series design over the real 72-216 h window, with per-series level
sd 0.419 and observation error sd 0.424 on log10.

**STATED SIMPLIFICATION: every simulated subject shares one noiseless
trajectory, differing only in level and noise.** Real subjects differ in
phase too, by a corrected between-unit sd of 0 h (entry 63) to 3.3 h
(entry 54), not the 7.75-38.92 h linear range. Identical phases
make every oscillation coherent and so make the task EASIER for a period
estimator. **Every bias below is a lower bound.**

### Cycle length

Mean bias in hours, estimate minus truth, over 100 replicates per cell.

| truth | G 4 | G 8 | G 12 | G 16 | G 20 | G 24 |
|---|---|---|---|---|---|---|
| sine-wave, 40 h | -1.67 | -1.45 | -1.03 | -0.80 | -0.57 | -0.27 |
| sine-wave, 48 h | +1.10 | +0.83 | +0.54 | +0.46 | +0.28 | +0.18 |
| peak-to-peak, 40 h | -0.97 | -0.79 | -1.08 | -1.33 | -1.23 | -1.35 |
| peak-to-peak, 48 h | **-17.05** | **-15.96** | **-15.03** | -14.76 | -14.34 | -13.86 |

(burst size barely matters; values shown are `beta` 16 at G 4-12 and 22 or
34 above, and the three burst sizes agree to about 0.1 h.)

**The sine-wave fit is biased, and the bias shrinks as growth rises**, from
-1.67 h at G 4 to -0.27 h at G 24 on a 40 h truth. It also FLIPS SIGN with
the cycle length: short at 40 h, long at 48 h.

**Peak-to-peak collapses at a 48 h truth**, reporting 31-34 h. The likely
mechanism, untested: 72-216 h is 144 h, three cycles at 48 h, and with 4-8
observations per series the detector is finding noise rather than cycles.
At 40 h (3.6 cycles) it is only ~1 h short.

The period profile had more than one local minimum in **0.0%** of 2600
fits, so the concern about a coarse grid missing a harmonic was unfounded.

### RETRACTED 2026-12-04 -- read `claude/audit-2026-12-04.md` first

**Everything in this subsection is withdrawn.** The cheap arm was generated
with `start_a = 1, start_b = 1, start_window = 13`, the simulate function's
DEFAULTS, which nobody chose: `simulation-design.md` records the initial age
distribution as deferred and the 13 h window is settled-wrong. The sine-wave
bias moves over **-1.95 to +0.95 h** across the project's own window ladder,
and at entry 75's own fitted start, `Beta(1.049, 3.332)` on [0, 24], it is
**-0.07 h**. So -0.81 h, the implied 39.61 h and "roughly a third of the
gap" are artefacts. Wockner's 38.8 h then implies a truth near **38.9 h**
and the bias explains ~4% of the 2.4 h gap. The DIRECTION of the conclusion
is unchanged and in fact stronger -- their method's bias does not rescue our
41.2 h -- but the numbers below must not be quoted. The same applies to the
"Multiplication rate" subsection: its 10-30% is reproduced exactly on
NOISELESS data, so it is the circulating-versus-total definitional gap, not
estimator bias.

### THE NUMBER THAT MATTERS, and it does not favour us (WITHDRAWN, see above)

Fitting the sine-wave bias at a 40 h truth gives
`bias(G) = -2.727 + 0.691 log G`, so **-0.81 h at G = 16**, the growth these
data actually show.

- A true cycle of **40 h** would make the sine-wave report **39.19 h**.
- For it to report Wockner et al.'s **38.8 h**, the truth would be
  **39.61 h**.
- For a truth of **41.24 h** (entry 75) it would have reported about
  **40.4 h**, not 38.8.

**So Wockner's 38.8 h is consistent with a true cycle near 39.6 h, and is
NOT consistent with our 41.2 h even after their method's own bias is
removed.** The sine-wave bias is real, is in the direction we expected, and
accounts for roughly a third of the 2.4 h gap -- it does not close it.

Three things qualify that, none of which is an escape:
1. identical phases make -0.81 h a LOWER bound, so the implied truth is a
   lower bound too, and more phase spread moves it up;
2. the bias function is the GENERATOR's, and applying it to real data
   assumes the generator is right about the mechanism;
3. **our own model has not been run on this generator**, so nothing here
   says we are less biased. That is the missing half and it is now the
   single most important thing outstanding.

### Multiplication rate

Ratio of estimate to truth, mean over 100 replicates.

| estimator | 40 h truth | 48 h truth |
|---|---|---|
| log-linear slope read over the TRUE cycle | 1.08-1.31 | 1.09-1.18 |
| **PMR48**, Wockner's convention | **1.46-2.61** | 1.09-1.18 |
| PMRobs, median over pairs | 1.10-1.14 | 1.12-1.20 |
| PMRobs, maximum over pairs | 167-231 | 83-97 |

**PMR48's inflation at a 40 h cycle is mostly the denominator.** Reading a
40 h cycle's growth over 48 h raises the exponent by 48/40, which alone
turns a true 16 into 16^1.2 = 29. At a 48 h truth the convention matches
the cycle and the ratio drops to 1.15. That is a correctable convention
error, not a deep bias.

**The 200-fold PMRobs figure is my rendering, not their method.** Taking the
maximum over every pair of observations about one cycle apart is an
extreme-value statistic: with lognormal error of sd 0.424 on log10, a single
pair can be inflated 50-fold by noise alone. The MEDIAN over the same pairs
is 1.10-1.20, in line with every other estimator. Greischar & Childs's
PMRobs is almost certainly not the max over all pairs within all subjects,
and **the max row should not be quoted as a property of their method.**

Everything that does survive overestimates the multiplication by **10-30%**
even when read over the true cycle, which is the direction Greischar &
Childs argue for, at a much smaller magnitude than the published gap.

## At what level does each quantity vary? The inoculum survives the correction that killed the phase

Lucas, 2026-12-04: "did we have any insights on whether anything other than
`sd_iRBC` may differ by series, trial, etc.?"
`_scripts/series-level-decomp.R`, output
`_data/series-level-decomp-2026-12-04.txt`.

**Why this needed running rather than just answering.** The audit retracted
"per-series is the right level" for the PHASE on a sampling-noise argument:
the per-series phase coefficients are one-parameter fits to 4-8 residuals,
rms sampling se 2.72 h against an observed sd of 3.51 h, and once that
variance is removed the within-cohort component vanishes. **The same
question had never been put to `log10_total0`**, and it is the one that
matters most -- entry 75's +154.7 elpd rests on a per-SERIES inoculum, and
its stated mechanism is that 71.5% of the variation is within `grp_init`
units. But `grp_init` is 14 groups and the cohort grouping is 27, so
"within a unit" could be entirely BETWEEN COHORTS of that unit. If it were,
the headline result would be real but its resolution wrong, and a
per-cohort inoculum would buy most of the 154.7 with 150 fewer parameters.

The test is cleaner here than for the phase, because `log10_total0` is an
actual model parameter: its per-series estimation uncertainty is the
posterior sd, read directly, not derived from a post-hoc perturbation. The
correction is the same in both cases -- subtract the mean sampling variance
from the observed within-group variance of the per-series estimates, floor
at zero -- and the read was fixed before looking: a corrected within-cohort
variance at or near zero means the per-series resolution is fitting noise.

### The answer is the opposite of the phase's

Entry 75's 177 posterior mean `log10_total0`, units log10(parasites/mL) at
t = 0. Observed sd over the 177 means **0.381**; mean posterior sd 0.175, so
sampling noise is **22.6%** of the observed spread and the noise-corrected
sd of the true per-series values is **0.335**.

Corrected variance components, in (log10 parasites/mL)^2, each as a percent
of the corrected total of 0.1125. Every cohort sits in exactly one
`grp_init` unit (27 of 27, asserted), so the cohort grouping is a clean
refinement of the unit grouping and the split below is well defined.

| component | variance | % of corrected total |
|---|---|---|
| between `grp_init` units | 0.0398 | 35.4% |
| between cohorts, within a unit | 0.0108 | **9.6%** |
| within cohort, genuinely per-series | 0.0619 | **55.0%** |
| TOTAL, corrected | 0.1125 | 100% |

**55% of the real variation in starting load is between series inside the
same cohort**, a genuinely per-series sd of 0.249 log10 units -- a factor of
**1.77** between two series in one cohort. A per-cohort inoculum would pick
up only the 9.6% that sits between cohorts of a unit and would leave that
55% unrepresented. **The per-series resolution of entry 75 is doing real
work, and the +154.7 stands as stated.**

The correction does move the headline figure, and the notes should carry
both: the 71.5% within-`grp_init` share quoted in `PROJECT_INDEX.md` and in
"A per-series inoculum is worth +154.7 elpd" is computed from raw posterior
means with no sampling correction; **the corrected equivalent is 64.6%**.
The conclusion is unchanged and the mechanism is if anything better
supported, since the corrected number is still the majority of the
variance.

Sanity check on the correction: if the 177 means were pure noise around a
per-group constant, observed within-group variance would equal the mean
sampling variance and the ratio would be 1. It is **2.89 within cohort**,
3.22 within unit, 3.34 within trial -- real structure at every level, not an
artefact of the flooring.

### Why the two quantities come out differently, which is not a coincidence

`log10_total0` is estimated from the LEVEL of a series, which every one of
its 4-8 observations informs directly and which the model identifies
sharply (mean posterior sd 0.175 against a 0.381 spread). The phase is
estimated from the SHAPE of a series' residual against `s(t)`, a
one-parameter regression on 4-8 points whose se is 2.72 h against a 3.51 h
spread. **The inoculum has roughly a 3:1 signal-to-noise ratio per series
and the phase has roughly 1:1**, which is the whole difference. It is a
caution for any future per-series parameter: a quantity identified only
through curve shape over 4-8 points will not support a per-series level,
whatever the raw spread of its estimates looks like.

### The map of what varies at what level in entry 75

From `f@par_dims`, which lists the parameters and transformed parameters
blocks together (`claude/gotchas.md`). `R[13]` and `cycle_length[13]` are
transformed: entry 75 has ONE `logit_R` and ONE `logit_cl` broadcast to the
13 trials, and `start_a[14]`/`start_b[14]` likewise broadcast the single
shared `start_alpha`/`start_beta`.

| quantity | level in entry 75 | what the evidence says about that level |
|---|---|---|
| `log10_total0` | **series** (177, the only free per-series parameter) | right: 55% of corrected variance is within cohort, this section |
| `sd_iRBC` | trial x cohort (27) | better than 1 by 61.4 elpd on 76's good mode; 27 vs 13 untested |
| phase | shared; per-unit in entry 63 | **cohort**, not series: within-cohort component vanishes under correction (audit, item 4) |
| start shape `start_a`/`start_b` | shared across all 14 units | per-unit modes and spreads both FAILED the gate (entries 56, 57) |
| `cycle_length` | one, pooled | per-trial is what made entries 64-68 and 73-74 multimodal; pooling gives zero divergences |
| `R` | one, pooled | not identified by these data (2026-09-24); slowest-mixing parameter even pooled |
| `b_shape` | fixed, not estimated | unidentified: the data constrain only the TOTAL stage spread (2026-10-09) |

**Two things are missing from the model, at two different levels.** A
per-cohort PHASE, worth 29.1% of residual variance against a ~17% chance
baseline (that figure survived the audit), and nothing finer than per-unit
has ever been fitted for it. And the `sd_iRBC` resolution itself, where 27
beats 1 but 13 has never been tried. Both are on `TODO.md`.

## What varies across series: PHASE (PARTLY RETRACTED 2026-12-04)

**Correction before anything below.** The per-series phase coefficients are
one-parameter fits to 4-8 residuals each, with rms sampling se **2.72 h**.
Against an observed sd of 3.51 h that leaves a noise-corrected sd of
**2.22 h**, and the quoted range -11.30 to +8.50 is the extremes of 177
noisy estimates and should not be quoted. The within-cohort variance
(4.85 h2) is BELOW the mean sampling variance (7.42 h2), so **after
correction there is no detectable within-cohort component**: the data are
consistent with all the phase variation being between cohorts. The
recommendation at the end of this section, that per-series is the right
level, is WITHDRAWN -- a per-COHORT phase is what the evidence supports,
which is where Lucas's suspicion pointed. The 29.1% of residual variance
the phase term removes does survive its chance baseline (~17%); the
"+ both 40.6%" row does not, since its baseline is ~30% for 354 parameters.
See `claude/audit-2026-12-04.md`.

## What varies across series: PHASE, and it is not what `sd_iRBC` is absorbing

Lucas, 2026-12-04: the `sd_iRBC` grouping has no biological motivation and
may be standing in for something real that varies by series or trial.
`_scripts/series-structure.R`, output `_data/series-structure-2026-12-04.txt`.

The suspicion has a concrete shape. `grp_sd` is trial x cohort, **27
groups**, FINER than anything in the mean model: `grp_init` is 14,
`grp_cl` and `grp_R` are 13, and only `log10_total0` is per series. So
anything real at the cohort or series level has nowhere to go but the error
term.

**The test.** Take entry 75, which passes the gate and already gives every
series its own level. Two departures leave signatures that are LINEAR in
the residual, with `s(t) = d log10(shape)/dt`:

| departure | residual signature |
|---|---|
| phase shift `delta_i` hours | `delta_i * s(t)` |
| cycle-length error `eps_i` | `eps_i * (t/cl) * s(t)` |

A phase shift moves the curve; a cycle-length error moves it progressively
more as `t` grows.

### There is a large per-series signature, and it is phase

| model | residual sd | variance removed |
|---|---|---|
| entry 75 as fitted | 0.4273 | -- |
| + per-series phase | 0.3599 | **29.1%** |
| + per-series cycle length | 0.3654 | 26.9% |
| + both | 0.3294 | 40.6% |
| + another per-series intercept | 0.4176 | 4.5% |

177 free parameters over 1130 observations would remove about 16% by
chance, and the redundant intercept check lands at 4.5%, below chance as it
should since entry 75 already has one. **Phase removes 29.1%, nearly twice
chance** (F about 2.2 on 177 and 950 df).

| quantity | sd | range |
|---|---|---|
| per-series phase shift | **3.51 h** | -11.30 to +8.50 |
| per-series cycle-length error | 0.86 h | -2.58 to +2.46 |

A phase sd of 3.5 h is **8.5% of a 41.2 h cycle**.

### It lives nearer the cohort than the unit

Variance of the per-series phase estimate, decomposed:

| grouping | groups | between sd | within sd | between share |
|---|---|---|---|---|
| `grp_init`, trial x inoculum | 14 | 2.081 h | 2.474 h | 41.4% |
| `grp_sd`, trial x cohort | 27 | **2.738 h** | 2.202 h | **60.7%** |

Cohort captures more than unit, which is the resolution Lucas's suspicion
pointed at -- but 39% is still WITHIN cohort, so a per-cohort phase would
leave a good deal behind. Per-series is the right level.

### But the answer to the specific question is NO

| correlation across the 27 cohorts | Spearman |
|---|---|
| `sd_iRBC` vs within-cohort spread of per-series phase | **+0.070** |
| `sd_iRBC` vs within-cohort residual sd | +0.994 |

**`sd_iRBC` is tracking raw residual scatter and has essentially no
relationship with phase disagreement.** It is not standing in for the phase
structure. The 3.3-fold spread in `sd_iRBC` (0.247 to 0.820) is
heteroscedastic scatter -- plausibly real assay variation between cohorts,
which Wockner et al.'s geometric averaging of duplicates before release
would not remove.

**So there are two separate things, not one.** A per-group error scale that
is doing its own job, and a MISSING MEAN-MODEL COMPONENT: per-series phase,
worth 29% of residual variance and currently unrepresented at any level
finer than entry 63's per-unit phase.

### Caveats, and what to run

These are post-hoc linear perturbations around entry 75's fitted shape, not
a refit; a real fit would redistribute between phase, level and error. The
phase and cycle-length terms share `s(t)` and are correlated, though
`t/cl` runs 1.75 to 5.2 over the window so they are distinguishable. And a
per-series phase could partly be sample-timing error rather than biology --
an hour's uncertainty in when blood was drawn looks exactly like this.

The model to fit: **entry 75's per-series inoculum plus a per-series (not
per-unit) phase**, which is `start_dist` 4 with `phase_vec` indexed by
series rather than `grp_init`. Entry 63's per-unit phase was the best
predictor before entry 75 appeared, and this diagnostic says the per-unit
resolution was leaving most of the signal on the table.

## Sample-timing error (PARTLY RETRACTED 2026-12-04)

**Two algebra errors, both found in the audit.** The exchange rate divides
by `mean|s|` where `sd(residual) = sigma_t * rms(s)` requires `rms(s)`:
0.4268 / 0.06327 = **6.75 h**, not 8.34. And `sigma_t / sqrt(n_i)` assumes
`|s|` is constant within a series, which it is not; the correct factor makes
the jitter needed to fake the reported shift **6.0 h**, and to fake the
noise-corrected 2.22 h shift only **3.8 h**, against this section's own
upper bound of 2.84 h. **The margin is about 1.3x, not 3x, so "jitter cannot
be the per-series shift" is marginal rather than established.** The
quintile check in section 4 tests a straw man (pure timing error) and its
bins are not quintiles. See `claude/audit-2026-12-04.md`.

## Sample-timing error: bounded at about 2 h, and it is NOT what the per-series phase is

Lucas, 2026-12-04, after I raised timing error as an alternative to biology
for the 3.51 h per-series phase shift. `_scripts/timing-error.R`, output
`_data/timing-error-2026-12-04.txt`.

Timing error comes in two kinds that look completely different in the
residuals, with `s(t) = d log10(shape)/dt`:

- **per-observation jitter**, sd `sigma_t`: each draw independently early or
  late. Adds `sigma_t^2 s(t)^2` to the residual variance -- heteroscedastic,
  concentrated where the curve is steep -- and fakes a coherent per-series
  shift of only about `sigma_t / sqrt(n_i)`.
- **per-series offset**: the whole series mis-dated, which looks exactly
  like the coherent shift that was measured.

**The exchange rate.** Mean `|s|` is **0.0512 log10 per hour**, so one hour
of mistiming costs about 0.05 log10. Entry 75's residual sd of 0.4268 would
need **8.34 h** of mistiming if every bit of it were timing error.

**Per-observation jitter is small and not distinguishable from zero.**
Regressing the squared residual on `s^2`, within `sd_iRBC` group so the
known between-cohort heteroscedasticity cannot masquerade as it:

| | |
|---|---|
| slope on `s^2` | +3.56 (se 2.29), t = +1.55 |
| implied `sigma_t` | **1.89 h, 95% interval 0 to 2.84 h** |
| timing-free error sd | 0.406 log10 |

So the data **bound per-observation timing error at about 2.8 h** and are
consistent with none. The test bounds rather than measures -- t = 1.55 is
not a detection.

**And jitter cannot be the per-series shift.** To fake a coherent shift of
sd 3.51 h across a mean of 6.4 observations per series would take
`sigma_t` = **8.9 h**, three times the upper bound above.

**The decisive check.** If the residual were mostly timing error it would
nearly vanish where the curve is flat. Residual sd by quintile of `|s|`:

| mean \|s\| | 0.0106 | 0.0233 | 0.0589 | 0.0792 | 0.1207 |
|---|---|---|---|---|---|
| residual sd | 0.4072 | 0.3770 | 0.3991 | 0.4859 | 0.4300 |

Flattest to steepest the residual sd moves by a factor of **1.06**, where
pure timing error predicts **11.4**, the ratio of the mean `|s|` itself.
The residual is essentially flat in `|s|`: it is not timing error.

### What this leaves

The per-series phase shift is a **coherent per-series property**, not
sampling noise. Two candidates remain and this test cannot separate them:

1. **the inoculum's effective age differing between series** -- biology,
   and exactly what entry 63's per-unit phase was built for; or
2. **a mis-recorded inoculation time**, a per-series constant in `t = 0`,
   which is indistinguishable from (1) by any residual-based test.

(2) is the less plausible of the two: inoculation is a scheduled clinical
procedure and its time would be recorded to the minute, whereas a few hours
of variation in the thawed inoculum's stage composition between batches is
entirely expected and has never been measured for 3D7-V2
(`claude/references.md`, "Could the thaw-to-injection window age the
inoculum past rings?"). **Asking QIMR-B for the recorded inoculation times
would settle it**, alongside the per-replicate assay values already wanted
for `sd_iRBC` and the 3D7-V2 ring percentage.

## The `start_alpha >= 1` bound is mine, not the biology's (2026-12-08)

`_scripts/start-shape-feasible.R`,
`_data/start-shape-feasible-2026-12-08.txt`. Lucas, on the proposal to give
each trial x cohort its own start location: "Given that the sd is likely to
change when we include hierarchical differences in beta centers across trial
x cohort groups, I don't see the constraint you mentioned for a fixed window
approach being very convincing."

**He is right, and the argument I made was the wrong argument.** I had said a
fixed [0, 24 h] window cannot shift a cohort EARLIER, because at entry 78's
fitted sd of 4.527 h the earliest mean reachable under `start_alpha >= 1` is
5.79 h and entry 78 already fits 5.95 h. That calculation holds the sd fixed,
which a hierarchy over the centres would not do. With the sd free there is no
floor under the mean at all.

**What the bound actually does.** At `start_alpha` = 1 exactly, a Beta on
[0, W] has sd = mean * sqrt((W - mean) / (W + mean)), and raising
`start_alpha` only lowers that ratio. So `start_alpha >= 1` caps sd/mean, and
the cap tightens as the mean falls. Cells below: a candidate cohort mean of
starting age in hours; the largest sd in hours any (a >= 1, b >= 1) Beta on
[0, 24 h] can have at that mean; and that sd as a fraction of the one entry
78 fits (`start_alpha` 1.0510, `start_beta` 3.1890, mean 5.949 h, sd
4.527 h).

| cohort mean (h) | 2.95 | 3.95 | 4.95 | **5.95** | 6.95 | 7.95 |
|---|---|---|---|---|---|---|
| max sd (h) | 2.607 | 3.346 | 4.015 | **4.619** | 5.158 | 5.635 |
| fraction of entry 78's 4.527 h | 0.576 | 0.739 | 0.887 | **1.020** | 1.139 | 1.245 |

Entry 78 sits at **98.0%** of the ceiling at its own mean, so the coupling is
nearly proportional: a cohort 2 h earlier could keep about three quarters of
the spread, one 3 h earlier about two thirds. The bound therefore does not
block an earlier cohort -- it makes "earlier" and "more synchronised" the
same parameter direction, a mean-sd correlation with no mechanism behind it.
That is a weaker objection than the one I made, and it is the real one.

**The sub-window I proposed as the fix is worse, not better.** The same cap
applies with W replaced by the sub-window width w, and the best case for a
cohort at 5.95 h is c = 0. Cells: window width; the largest sd in hours
available at a mean of 5.95 h; whether entry 78's fitted 4.527 h is reachable
there.

| w (h) | 16 | 18 | 20 | 22 | 24 |
|---|---|---|---|---|---|
| max sd at mean 5.95 h | 4.026 | 4.220 | 4.378 | 4.508 | **4.619** |
| fitted sd reachable | no | no | no | no | **yes** |

**No w below 24 can reproduce the start the data currently want.** Any width
that leaves room to shift leaves too little room to spread. The `[c, c + w]`
design is dead.

**What the biology rules out is `start_beta >= 1`, not `start_alpha >= 1`.**
Beta(a, b) is U-shaped only when BOTH shapes are below 1. With b >= 1 and
a < 1 the density is strictly decreasing over the whole window -- most mass
at young ages with a tail to the old ones, which is the shape a blood-stage
inoculum drawn from a donor's circulating parasites should have, and not the
shape Lucas ruled out. `archer_fit.stan` declares
`array[...] real<lower=1, upper=start_shape_cap> start_alpha` (line 594) and
the same for `start_beta`; `start_dist` 2/3 enforce it too, through
`start_conc >= 2` with `a = 1 + mode (k - 2)`. So the bound is a modelling
choice made in the package, and `start_alpha` has rested on it in every fit
that has one (this file, "`start_alpha` at its lower bound of 1 in all four
fits", and entry 78 at 1.0510, 5.1% above it).

**Reparameterised, dropping it costs nothing.** With mean fraction
m = mean/W and concentration k = a + b, so a = m k and b = (1 - m) k, the
requirement b >= 1 is just k >= 1/(1 - m). Cells: a cohort mean in hours; the
smallest concentration it allows; the largest sd in hours at that
concentration.

| cohort mean (h) | 2 | 4 | 5.95 | 8 | 12 |
|---|---|---|---|---|---|
| min k | 1.091 | 1.200 | 1.330 | 1.500 | 2.000 |
| max sd (h) | 4.587 | 6.030 | 6.789 | 7.155 | 6.928 |

Entry 78's k is **4.240**, far above every min k above, so the constraint is
slack everywhere a cohort could plausibly sit. **A hierarchical mean on a
fixed [0, 24 h] window, with `start_beta >= 1` kept and `start_alpha` freed,
is not truncated on either side and needs no sub-window.** It also keeps the
"no inoculum past the 24 h boundary" requirement by construction, since the
support is [0, 24] whatever the shapes are.

### What freeing `start_alpha` actually requires (2026-12-08)

`_scripts/start-alpha-below-one.R`,
`_data/start-alpha-below-one-2026-12-08.txt`. Lucas: "start_alpha should be
bound > 0, right?" Mathematically yes, and `<lower=0>` is the right
declaration -- but the bound is not only a declaration, and the package
cannot honour it as it stands.

`windowed_beta_starts()` (`inst/stan/functions/plasmofit.stan`) integrates
the RAW Beta density over each compartment by 5-point Gauss-Legendre, and
its own header says **"Requires a, b >= 1 (below 1 the density is unbounded
at an edge)"**. Below 1 the rule is a 5-point polynomial approximation to an
integrable singularity and has no error bound. Measured at entry 78's
geometry (`n_c` 768, `cycle_length` 41.358 h, `start_window` 24 h, so one
compartment is 0.0539 h and the window spans 445 of them), `start_beta` held
at 3.1890. Cells: compartment 1's exact Beta mass as a percent of the
inoculum (pbeta differences); the quadrature's signed relative error there;
and the mean starting age in hours, exact against the quadrature's, after
the softmax renormalises all 445 compartments.

| `start_alpha` | 1.0510 | 1.000 | 0.900 | 0.700 | 0.500 | 0.300 |
|---|---|---|---|---|---|---|
| compartment 1 mass | 0.547% | 0.714% | 1.200% | 3.350% | 9.165% | 24.453% |
| quadrature error there | +0.086% | 0.000% | −0.322% | −2.182% | −7.933% | −23.567% |
| mean age, exact (h) | 5.9491 | 5.7293 | 5.2825 | 4.3201 | 3.2539 | 2.0675 |
| mean age, quadrature (h) | 5.9491 | 5.7293 | 5.2827 | 4.3233 | 3.2776 | 2.1923 |

**The error is confined to compartment 1** -- compartments 2 to 4 are exact
to a few parts in 10^4 at every value tested, because `start_beta >= 1`
leaves the x = 1 edge regular. So the start would be silently biased toward
older ages by up to 0.125 h at `start_alpha` 0.3, a bias that grows as the
sampler explores lower shapes and that no diagnostic would flag.

**The fix is one substitution on one cell.** On [0, h] put x = u^(1/a), so

  int_0^h x^(a-1) (1-x)^(b-1) dx  =  (1/a) int_0^(h^a) (1 - u^(1/a))^(b-1) du,

whose integrand has no singularity. The same 5-point rule then gives, as
relative error in compartment 1:

| `start_alpha` | 1.0510 | 1.000 | 0.900 | 0.700 | 0.500 | 0.300 | 0.100 |
|---|---|---|---|---|---|---|---|
| rule as written | +8.6e−4 | 0 | −3.2e−3 | −2.2e−2 | −7.9e−2 | −2.4e−1 | −6.3e−1 |
| with the substitution | −8.1e−8 | +1.1e−15 | +1.0e−7 | +1.0e−7 | +4.4e−16 | +1.0e−9 | +2.1e−10 |

It is exact at a = 1 too and slightly better than the current rule at
a = 1.051, so it replaces the first cell unconditionally rather than
branching, and `start_dist` 0/1/2/3/4 are unaffected in value.

**One thing freeing the bound does NOT do.** (mean, sd) determines (a, b)
uniquely on a fixed window: holding entry 78's mean 5.949 h and sd 4.527 h
gives back a = 1.051 exactly. So the bound is not holding the POINT estimate
up -- it is truncating the posterior's lower tail (this file records
`start_alpha` 1.05 with interval [1.00, 1.15], lower bound 1). Freeing it
widens that interval downward and lets a cohort sit earlier and tighter;
it does not by itself move the fitted start.

## `start_dist` 5: the per-cohort start location, built (2026-12-08)

**Entry numbers, corrected.** These were first written up with 83 as the
hierarchical fit and 84 as the pooled control; an entry number is the
config's POSITION in `_scripts/wockner-fit.R`'s `CONFIGS`, and the pooled
config sits first. **83 is the POOLED control, 84 is the HIERARCHICAL fit.**
Commits `1dc366d` and `a16ce2a` have them the wrong way round in their
messages; everything in these notes and in the driver is now correct.

Built on Lucas's "okay, build it". Package commit pending;
`_scripts/preflight-start-dist5.R`,
`_data/preflight-start-dist5-2026-12-08.txt`. Driver config
`pb_start27_sd13_nc768` (entry 84). **Not yet fitted** -- everything below
is construction and validation, not a result.

**What it is.** Entry 78 with one change: the shared Beta start on
[0, 24 h] keeps its old-age shape but its LOCATION is hierarchical over a
new grouping, `grp_start`, set to trial x cohort (27 groups).

    logit(m[g]) = mu_start_m + sigma_start_m * z_start_m[g]
    start_b[g]  = start_beta                  (shared, lower bound 1)
    start_a[g]  = m[g] start_beta / (1 - m[g])

Group g's mean starting age is `24 * m[g]` hours, exposed as
`start_mean_h`, and **`sigma_start_m` is the estimand**. `start_alpha` is
zero-sized: `start_a` is positive for every m in (0, 1), with no lower
bound of 1, which is the whole point of the change.

**Three design choices, each with its reason.**

1. **The window stays [0, 24 h].** The sub-window [c, c + w] with `c`
   hierarchical is dead: no w below 24 h can reproduce the start these data
   already fit (this file, "The `start_alpha >= 1` bound is mine, not the
   biology's"). The fixed window also keeps every group's support inside
   [0, 24 h] by construction, which was Lucas's requirement that no
   inoculum shift past the boundary.
2. **`start_beta >= 1` is kept and `start_alpha`'s lower bound is dropped.**
   Beta(a, b) is U-shaped only when BOTH shapes are below 1; with b >= 1 and
   a < 1 the density is strictly decreasing, most mass at young ages with a
   tail to the old ones. The bound on a was the package's choice, not
   biology's.
3. **`start_beta` is shared.** It governs the old tail, the part
   sequestration cuts off identically for every cohort. Whether the
   concentration must also vary by cohort -- Lucas's original concern -- is
   no longer forced by the parameterisation, since on the fixed window the
   mean does not cap the spread. It is now a separate question, to be
   answered after a shared-`start_beta` fit.

**What the build changed in the package.** `windowed_beta_starts()`
integrates its first compartment after substituting x = u^(1/a);
`grp_start`/`n_grp_start` is a new data grouping, defaulting to the
`grp_init` column, and joins the trajectory combo key; `start_a`/`start_b`
and `traj_combo_partial_sum_win`'s lookup are indexed by it; every
`start_dist` other than 5 is REJECTED unless `grp_start` is element-wise
`grp_init`. `archer_fit()` now back-fills `grp_start` and `grp_t0` for
saved data lists, which **retires the manual `d$grp_t0 <- d$grp_init` patch
CLAUDE.md recorded**. All four hierarchical models carry the change;
`archer_fit_single.stan` is untouched.

### The ladder: three rungs, one factor each

Lucas, on reading the build: "I assume you are also going to include a model
fit where we use this new parameterization with a single `mu_start_m` as
well, to gauge how well it performs compared to the old parameterization?"
He is right, and entry 84 against entry 78 as first built changed two things
at once. **`start_dist` 5 with a ONE-LEVEL `grp_start` is POOLED rather than
hierarchical**: a single group has no between-group spread to estimate, so
`sigma_start_m` and `z_start_m[1]` would be confounded with `mu_start_m` --
the same reason `archer_stan_data()` refuses a one-level `grp_R` or
`grp_cl` -- and both are zero-sized, with every unit taking
`inv_logit(mu_start_m)`. That gives the middle rung. All three share entry
78's settings exactly (`pooled_both`, `n_c` 768, per-series hierarchical
`log10_total0`, `grp_sd = "trial"`, [0, 24 h] window, cap 14,
`adapt_delta` 0.99, `max_treedepth` 12, 8 pinned chains) and differ only in
the start.

| entry | config | the start | dof | trajectories | wall |
|---|---|---|---|---|---|
| 78 | `pb_t0series_sd13_nc768` | `start_dist` 1, `start_alpha` and `start_beta` flat on [1, 14] | 196 | 14 | 5.10 h *(fitted)* |
| 83 | `pb_start1_sd13_nc768` | `start_dist` 5, `grp_start = "one"`, pooled location | **196** | **14** | ~5.1 h |
| 84 | `pb_start27_sd13_nc768` | `start_dist` 5, `grp_start = "obs_error"`, 27 trial x cohort | 224 | 27 | ~9.8 h |

**78 -> 83 is the parameterisation and the freed bound; 83 -> 84 is the
hierarchy.** An elpd gain is then attributable to one or the other.

**What 78 -> 83 is NOT: a pure relaxation of the bound.** Entry 78's prior
is flat on (`start_alpha`, `start_beta`) over [1, 14]^2; entry 83's is flat
on `start_beta` but `normal(mean_start_m, sd_start_m)` on
logit(mean age / 24 h), defaulting to logit 0.25 with sd 1. The two cannot
be separated, because the bound at 1 is exactly what makes a flat prior on
`start_alpha` a proper prior on the location. The preflight pins this down
quantitatively rather than leaving it as a caveat: see section 7 below. If
83 beats 78, the follow-up is whether the location prior did it, and a
`sd_start_m` sensitivity answers that at 14 trajectories.

### The preflight

Eight checks, all passed. Numbers below from
`_data/preflight-start-dist5-2026-12-08.txt`.

**1. The quadrature.** Cells: the Beta shape a, `start_beta` held at entry
78's 3.1890, `n_c` 768 on a 24 h window; the largest absolute difference
between the package's 768 compartment weights (summing to 1) and exact
`pbeta` differences; and compartment 1's own relative error. For
comparison, the rule as it stood was 2.2e-2 relative in compartment 1 at
a = 0.7 and 2.4e-1 at a = 0.3.

| a | 1.5 | 1.0510 | 1.0 | 0.9 | 0.7 | 0.5 | 0.3 | 0.1 |
|---|---|---|---|---|---|---|---|---|
| max abs error | 6.8e−10 | 4.4e−10 | 4.6e−15 | 1.2e−9 | 3.4e−9 | 2.1e−10 | 6.8e−10 | 1.1e−9 |
| cell-1 rel error | −1.4e−6 | −8.0e−8 | −3.6e−15 | +1.0e−7 | +1.0e−7 | +2.2e−10 | +1.5e−9 | +1.2e−9 |

**The substitution is not free above a = 1**: for a > 1 the substituted
integrand has an infinite derivative at u = 0, which is why a = 1.5 is the
worst cell-1 error in the table at 1.4e-6. That is still four orders better
than the 8.6e-4 the plain rule gave at a = 1.051, and the absolute
compartment error never exceeds 3.4e-9 anywhere, so the trade is one-sided.

**2. The combo key is undisturbed.** The trajectory key went from
(`grp_init`, `grp_cl`, `grp_R`) to those plus `grp_start`. On entry 78's
data both give **14 trajectories and element-wise identical per-series
ids**, so no earlier fit changes. With `grp_start` = trial x cohort it is
**27 trajectories, 1.93x**, which projects entry 84 at roughly **9.8 h**
against entry 78's measured 5.10 h.

**3. Saved data lists still load.** Entry 78's list with the 2026-12-08
fields stripped loads at 196 free parameters with finite `log_prob`; a list
built the pre-2026-12-03 way, with every t0-indexed field `grp_init`-sized
and both splits' fields removed, loads at 31. Lists older than OTHER
package changes (`hold_out`, `sd_iRBC_fixed`) are a separate matter and are
not covered.

**4. Parameter counts.** Cells: the grouping sizes the data list carries;
rstan's free-parameter count; and the count derived independently from the
declarations. `start_dist` 5 has no `unit_vector`, so dof and `upars`
coincide.

| entry | config | `grp_init` | `grp_sd` | `grp_t0` | `grp_start` | `start_dist` | `upars` | expected |
|---|---|---|---|---|---|---|---|---|
| 78 | `pb_t0series_sd13_nc768` | 14 | 13 | 177 | 14 | 1 | 196 | 196 |
| 83 | `pb_start1_sd13_nc768` | 14 | 13 | 177 | 1 | 5 | **196** | 196 |
| 84 | `pb_start27_sd13_nc768` | 14 | 13 | 177 | 27 | 5 | **224** | 224 |

Entry 83 matching entry 78 at 196 is the point of the control: `start_beta`
and `mu_start_m` are the same two parameters `start_alpha` and `start_beta`
were. The grouped rung's +28 adds `sigma_start_m` and 27 `z_start_m` on
top.

**5. Gradient and forward map.** Cells: `log_prob` at a fixed random
unconstrained point; the worst relative error of the analytic gradient
against central finite differences over 20 random coordinates (gate 1e-5);
and `max_rel_diff`, the Erlang-window series against an independent matrix
exponential at `n_c` 96 (gate 1e-8).

| entry | `log_prob` | gradient vs FD | `max_rel_diff` |
|---|---|---|---|
| 78 | −51368.3 | 6.8e−9 | 4.8e−13 |
| 83 | −53731.6 | 6.8e−9 | 4.9e−13 |
| 84 | −52293.7 | 5.3e−8 | 5.9e−13 |

(The three `log_prob` values are at the same random unconstrained point,
which maps to different parameter values under different
parameterisations, so they are not comparable to each other. Only
finiteness is being checked here.)

**6. The degeneracy test, which is the one that matters.** With
`sigma_start_m` at zero every group has the same start, so the 27-group and
the 14-group fits are the same model and must agree exactly. They do:
**−1204.812083292 both, difference 0.000e+00.** That is the end-to-end
check that the finer grouping is wired to the right trajectories. *The
first run of this check reported a difference of 1058 units; that was the
script drawing the NUISANCE parameters at random, and the two fits have
different unconstrained lengths, so they got different values. Every
parameter is pinned now.*

**7. The pooled rung reproduces `start_dist` 1 exactly, and the only
difference from entry 78 is the prior.** The likelihood sees the start only
through (`start_a`, `start_b`). At `mu_start_m` = logit(0.24788) and
`start_beta` = 3.1890 both rungs build `start_a` 1.051000 and `start_b`
3.189000 for every group -- 1 group in entry 83, 27 in entry 84 -- with a
mean starting age of 5.9491 h, which is entry 78's fitted start exactly.

So at that point the models have the same likelihood and differ only in
their priors, and the difference is predictable. With the Jacobians off
(`adjust_transform = FALSE`) and every nuisance pinned to the same value,
entry 83 should exceed entry 78 by the one prior statement it adds --
`mu_start_m ~ normal(mean_start_m, sd_start_m)`, contributing
`-0.5 ((logit m - mean_start_m) / sd_start_m)^2` once Stan drops the
constants -- while entry 78's flat `start_alpha` and `start_beta`
contribute nothing.

| | `log_prob`, no Jacobian |
|---|---|
| entry 78 | −1182.210159584 |
| entry 83 | −1182.210224029 |
| difference | −0.000064445 |
| the `mu_start_m` prior alone predicts | −0.000064445 |

**Discrepancy −1.5e−13.** Entries 78 and 83 are the same model up to that
one prior term, confirmed numerically rather than argued.

**8. a < 1 is reachable and buys what the old bound forbade.** Cells: a
target `start_a`; the mean starting age and sd of starting ages it gives on
the 24 h window; and the largest sd any a >= 1 Beta could have at that same
mean, `mean * sqrt((24 - mean)/(24 + mean))`. `log_prob` and its gradient
are finite at every row.

| target `start_a` | 1.0510 | 0.900 | 0.700 | 0.500 |
|---|---|---|---|---|
| mean (h) | 5.9491 | 5.2825 | 4.3199 | 3.2529 |
| sd (h) | 4.5270 | 4.4078 | 4.1700 | 3.7938 |
| max sd under a >= 1 | 4.6186 | 4.2234 | 3.6011 | 2.8382 |
| outside the old bound | no | **yes** | **yes** | **yes** |

A cohort sitting at a mean of 4.32 h with a 4.17 h spread is a start the old
parameterisation could not represent at any shapes. That is the asymmetry
the change removes.

## Entries 83 and 84 fitted: both FAIL the gate (2026-12-09)

> **SUPERSEDED 2026-12-11** by "The reseeds PASS: entries 83, 85 and 84
> are posteriors, and the hierarchy wins" below. The reseeds reproduce
> this section's good-mode `cycle_length` to 0.01 h, so the diagnostic
> read was right, but every number here came from a fit that failed the
> gate and the converged ones replace them. Kept for the record of what
> the failure looked like.

SLURM 35753, finished 2026-12-08/09. `_scripts/read-83-84.R`
(`_data/read-83-84-2026-12-09.txt`) and `_scripts/diagnose-83-84.R`
(`_data/diagnose-83-84-2026-12-09.txt`).

**Neither fit is a posterior.** Cells: max R-hat over every monitored
quantity, gate < 1.05; smallest bulk ESS; divergent transitions out of 8000
retained draws; the spread of mean `lp__` across the 8 chains; wall time of
the slowest chain.

| entry | max R-hat | min ESS | divergent | `lp__` spread | slowest chain |
|---|---|---|---|---|---|
| 78 | **1.015** P | 363 | 0 | 1.1 | 5.10 h |
| 83 | **9.552** F | 4 | 980 | 174.7 | 3.36 h |
| 84 | **20.956** F | 4 | 1000 | 718.7 | 9.33 h |

Everything below is a GOOD-MODE read, chains within 20 `lp__` units of the
best, and is diagnostic only. It is not reportable and no number here is a
result until a reseed passes the gate on all 8 chains.

**The failures are a minority of chains falling off the model, not a split
posterior.** Cells: each chain's mean `lp__` and distance below the best;
its mean `cycle_length`; its Beta shapes, for entry 84 averaged over the 27
groups; the mean and sd of starting age those imply; divergences out of
1000.

| entry | chains kept | the discarded chains | R-hat on those kept |
|---|---|---|---|
| 83 | 7 of 8 | one at −174.7, `start_a` 77.99, mean age 23.56 h, 980 divergent | **1.027** (would pass) |
| 84 | 6 of 8 | one at −110.8, `start_a` 29.15, 1000 divergent; one at −718.7, `start_a` 0.054 | **1.047** (would pass) |

A chain at `start_a` 78 with 980 of 1000 divergences is not a competing
mode. The six and seven retained chains agree internally to 2.4 and 1.4
`lp__` units.

### The freed bound is used, and it buys a start entry 78 could not reach

Cells: posterior mean Beta shapes over the retained chains; the mean and sd
of starting age in hours, computed per draw and then averaged; and the
largest sd an a >= 1 Beta could have at that mean on a 24 h window,
`mean*sqrt((24-mean)/(24+mean))`.

| entry | chains | `start_a` | `start_b` | mean age (h) | sd of ages (h) | a >= 1 ceiling (h) | over? |
|---|---|---|---|---|---|---|---|
| 78 | 8 | 1.0510 | 3.1890 | 5.966 | 4.532 | 4.628 | no |
| 83 | 7 | **0.5394** | 3.1861 | 3.435 | **3.830** | 2.974 | **YES** |
| 84 | 6 | 1.1835 | 2.4386 | 7.868 | 5.238 | 5.598 | no |

**99.4 to 100% of entry 83's retained draws have `start_a` below 1**, and
its fitted (mean 3.44 h, sd 3.83 h) is outside the region any
(a >= 1, b >= 1) Beta on [0, 24 h] can reach. The argument of 2026-12-08
was that the bound caps sd/mean and so blocks an earlier, relatively
broader start; the data take exactly that direction as soon as it is
allowed.

### Prediction, and why the pooled read inverts it

Cells: chains retained; elpd_loo recomputed from those chains with its
standard error; p_loo against dof; then the paired difference from the
comparison fit with the standard error OF THE DIFFERENCE. Positive favours
the first named.

| entry | chains | elpd_loo | se | p_loo | dof | k > 0.7 |
|---|---|---|---|---|---|---|
| 78 | 8 | −692.1 | 32.7 | 167.3 | 196 | 4 |
| 83 | 7 | −685.8 | 32.4 | 167.4 | 196 | 6 |
| 84 | 6 | **−586.4** | 32.1 | 196.1 | 224 | 6 |

| contrast | good-mode chains | ALL chains |
|---|---|---|
| 83 − 78 (the parameterisation and the freed bound) | **+6.35** (se 2.88), 2.2 se | −33.06 (se 4.91) |
| 84 − 78 (both changes) | **+105.76** (se 14.85), 7.1 se | −93.43 (se 13.99) |
| 84 − 83 (the hierarchy alone) | **+99.41** (se 15.09), 6.6 se | −60.36 (se 13.63) |

**Every contrast reverses sign** between the two reads, because the pooled
one scores entries 83 and 84 partly on chains that had left the model. The
good-mode read is the informative one and the all-chain read is the honest
one; neither is reportable while the gate fails. Note also that the three
rows rest on 8, 7 and 6 chains, so their elpd standard errors are not
strictly comparable.

### The estimand

Cells: `sigma_start_m`, the between-group sd of logit(mean age / 24 h), on
the logit scale; then, computed per draw, the sd in HOURS of that draw's 27
group means; each against what the prior alone gives, drawn from
half-normal(0, `sd_bs_start_m` = 0.5) and pushed through the same map with
the posterior's own `mu_start_m`. Good-mode chains, 6 of 8.

| | 5% | 25% | 50% | 75% | 95% | mean |
|---|---|---|---|---|---|---|
| `sigma_start_m`, logit | 0.649 | 0.749 | 0.825 | 0.912 | 1.049 | 0.834 |
| its prior, logit | 0.030 | 0.162 | 0.336 | 0.567 | 0.964 | 0.395 |
| **sd of the 27 means, HOURS** | **2.620** | 2.898 | **3.088** | 3.272 | 3.516 | 3.082 |
| its prior, HOURS | 0.140 | 0.736 | 1.547 | 2.629 | 4.358 | 1.807 |

The posterior's 5% point in hours, 2.62 h, sits above the prior's 50%,
1.55 h: this is not the prior speaking. The 27 group means span **1.04 to
11.11 h** with posterior sds of 0.30 to 1.61 h, and the extremes do not
overlap -- the three Mefloquine cohorts at 1.04, 1.39 and 1.77 h against
Piperaquine CH3B at 11.11 h.

### It is mostly a TRIAL effect, not a cohort one

Noise-corrected variance decomposition of the 27 good-mode group means, the
same correction `_scripts/series-level-decomp.R` uses on `log10_total0`:
observed between-group variance minus the mean within-group posterior
variance, floored at zero.

| | h^2 | sd (h) | share |
|---|---|---|---|
| observed between-group | 8.6130 | 2.935 | |
| mean within-group posterior | 1.2964 | 1.139 | |
| noise-corrected total | 7.3166 | 2.705 | 100% |
| of which **between trials** | 6.3535 | 2.521 | **86.8%** |
| of which between cohorts within a trial | 0.9632 | 0.981 | 13.2% |

Mefloquine's three cohorts sit at 1.403 h with a within-trial sd of 0.366;
Piperaquine's four at 9.705 h with 1.569. **A 13-group `grp_start =
"trial"` rung would capture 87% of the structure with 14 fewer parameters
and 13 trajectories instead of 27.** That is the model to fit next, not
another 27-group one.

### And the two rungs move `cycle_length` in opposite directions

Good-mode posterior mean with its 95% interval over retained chains.
Wockner et al.'s sine-wave fit on these data gives 38.8 h (95% CI
38.3-39.2).

| entry | `cycle_length` (h) | 95% interval | against entry 78 |
|---|---|---|---|
| 78 | 41.358 | 41.095 - 41.659 | |
| 83 | **40.642** | 40.201 - 41.136 | −0.72 h, TOWARD 38.8 |
| 84 | **42.033** | 41.608 - 42.381 | +0.68 h, AWAY from 38.8 |

Freeing the bound shortens the estimate; adding the hierarchy lengthens it
past where it started. Both cannot be read as progress toward the project's
goal, and which one survives a gate-passing reseed is the question. **No
cycle length here is reportable.**

### Why the jobs showed FAILED

Both tasks exited 1 after the fit, the data list and the LOO had all
written. `start_pars_for()` in `_scripts/wockner-fit.R` listed the start
parameters by name and did not know `start_dist` 5's `mu_start_m`, so
`grad_time()` -> `unconstrain_pars()` rejected the draw and the RES file
never wrote. Fixed 2026-12-09; `intersect()` keeps it safe for every
earlier fit. Nothing in either reader depends on the RES file.

## The reseeds PASS: entries 83, 85 and 84 are posteriors, and the hierarchy wins (2026-12-11)

SLURM 35767, three tasks, submitted and finished 2026-12-10. Suffix
`-pinned-s20261209`, 8 chains each from the validated inits of
`_scripts/make-init-83-85.R` through `_scripts/make-init-fn.R`.
`_scripts/read-83-85.R` (`_data/read-83-85-2026-12-11.txt`) and
`_scripts/decomp-85-vs-84.R` (`_data/decomp-85-vs-84-2026-12-11.txt`).
**Everything in the 2026-12-09 section above is superseded by this one**:
that run's good-mode numbers were a non-posterior's and are now replaced by
numbers from all 8 chains.

### The gate

Cells: max R-hat over every monitored quantity, gate < 1.05; smallest bulk
ESS over the same; divergent transitions out of 8000 retained draws; the
spread of mean `lp__` across the 8 chains; wall time of the slowest chain;
and the same fit's max R-hat in the 2026-12-08/09 run, for 83 and 84.

| entry | `grp_start` | dof | max R-hat | min ESS | divergent | `lp__` spread | slowest chain | prev max R-hat |
|---|---|---|---|---|---|---|---|---|
| 78 | — (`start_dist` 1) | 196 | **1.015** P | 363 | 0 | 1.1 | 5.10 h | — |
| 83 | one group | 196 | **1.038** P | 236 | 0 | 1.8 | 6.10 h | 9.552 F |
| 85 | trial (13) | 210 | **1.035** P | 285 | 0 | 2.1 | 3.84 h | — |
| 84 | trial × cohort (27) | 224 | **1.037** P | 279 | 0 | 1.6 | 8.81 h | 20.956 F |

**Zero divergences in all four, and the per-chain `lp__` spreads are 1.6 to
2.1 units.** The 2026-12-09 failures were an init bug's chains falling off
the model, exactly as the good-mode read supposed; initialising
`start_beta`, `mu_start_m` and `sigma_start_m` at the preflight point
removed them. Entry 85 is the cheapest of the three at 3.84 h.

### Prediction: the hierarchy earns its keep, the reparameterisation does not

Cells: `elpd_loo` with its standard error, `p_loo` against the fit's
degrees of freedom, and the count of Pareto k above 0.7, all over the 1130
observations; then each contrast as the summed paired difference in elpd
with the standard error OF THE PAIRED DIFFERENCE, positive favouring the
first entry named.

| entry | `elpd_loo` | se | `p_loo` | dof | bad k |
|---|---|---|---|---|---|
| 78 | −692.1 | 32.7 | 167.3 | 196 | 4 |
| 83 | −686.7 | 32.6 | 168.1 | 196 | 5 |
| 85 | −606.8 | 32.4 | 183.9 | 210 | 6 |
| 84 | **−588.6** | 32.4 | 198.5 | 224 | 5 |

| contrast | what it isolates | Δelpd | se | se units |
|---|---|---|---|---|
| 83 − 78 | the parameterisation and `start_alpha` freed below 1 | +5.41 | 2.88 | 1.9 |
| 85 − 78 | both, plus the trial-level hierarchy | +85.32 | 13.26 | 6.4 |
| 84 − 78 | both, plus the cohort-level hierarchy | **+103.57** | 14.95 | 6.9 |
| 85 − 83 | the trial-level hierarchy alone | +79.91 | 13.59 | 5.9 |
| 84 − 83 | the cohort-level hierarchy alone | +98.15 | 15.17 | 6.5 |
| 84 − 85 | the cohort split, at 14 further parameters | +18.24 | 8.02 | 2.3 |

**Freeing the bound on its own buys nothing: +5.41 elpd at 1.9 se.** The
per-group start LOCATION is what the data want, and they want it at the
cohort level: 84 beats 85 by 18.24 elpd at 2.3 se, which clears the 2-se
line but is an order of magnitude smaller than the +79.91 the first
hierarchy rung buys. The prediction of 2026-12-09, that a trial-level rung
would "capture most of the gain with 14 fewer parameters", holds at 94% of
it (79.91 of 85.32 against entry 78) but does not tie.

`p_loo` is 167 to 199 against dof of 196 to 224, and every fit has 4 to 6
Pareto k above 0.7, so leave-one-observation-out is straining on all four
alike; the contrasts are paired over the same 1130 observations, which is
the protection against that.

### The freed bound is used only when there is no hierarchy

Cells: posterior mean Beta shapes over all 8 chains, averaged over groups
where they differ; the mean and sd of starting age in hours, computed per
draw from that draw's shapes and then averaged; the largest sd an a >= 1
Beta could have at that mean on a 24 h window,
`mean*sqrt((24−mean)/(24+mean))`; and the share of draws with `start_a` < 1,
the region entry 78's bound excluded.

| entry | `start_a` | `start_b` | mean age (h) | sd of ages (h) | a >= 1 ceiling (h) | over? | draws below 1 |
|---|---|---|---|---|---|---|---|
| 78 | 1.0510 | 3.1890 | 5.966 | 4.532 | 4.628 | no | 0.0% |
| 83 | **0.5474** | 3.1878 | 3.479 | **3.848** | 3.006 | **YES** | **99.8%** |
| 85 | 1.1618 | 2.5151 | 7.603 | 5.161 | 5.477 | no | 5.5% |
| 84 | 1.1791 | 2.4489 | 7.825 | 5.227 | 5.579 | no | 3.9% |

**The sub-1 start shape was compensating for the missing per-group
location.** With one pooled start the model buys an early, relatively broad
start that entry 78 could not represent at any shapes, and 99.8% of draws
sit below the old bound. Give it a per-trial or per-cohort location and it
goes back above 1 and the mean start moves 4 h later. So the 2026-12-08
case for freeing the bound stands as a modelling matter — the bound was
mine, not the biology's — but on these data it is the per-group location,
not the bound, that was doing the work. Note that entry 83 nonetheless
remains the only rung whose start the old family could not have reached.

### The estimand: the per-group shift is resolved, and it is large

`sigma_start_m` is the between-group sd of logit(mean age / 24 h) and is
not interpretable as it stands. Cells: posterior mean with 95% interval on
the logit scale; then, computed PER DRAW and summarised the same way, the
sd in HOURS of that draw's group means `start_mean_h` and their full range;
then the fitted sd of starting ages WITHIN a group in hours, as the scale
to read the between-group sd against. All 8 chains.

| quantity | entry 85 (13 trials) | entry 84 (27 cohorts) |
|---|---|---|
| `sigma_start_m`, logit | 0.7112 [0.4877, 1.0473] | 0.8351 [0.6293, 1.1076] |
| sd of the group means, h | **2.417** [1.995, 2.820] | **3.069** [2.537, 3.558] |
| range of the group means, h | 9.016 [7.345, 10.644] | 11.096 [9.035, 13.216] |
| within-group sd of ages, h | 4.91 | 4.82 |
| between as % of within | 49.3% | 63.7% |

**Neither interval comes near zero in hours.** The answer to the question
entry 83 was the control for is that the start location does vary by group,
by roughly half to two thirds of the within-group spread of starting ages.
Entry 84's 27 group means run from Mefloquine.CH2 at 1.032 h
[0.533, 1.698] to Piperaquine.CH3B at 11.060 h [7.907, 14.098].

### It is a trial effect with a real cohort remainder

`_scripts/decomp-85-vs-84.R`, on entry 84's converged fit, all 8 chains.
Cells: variances in h² of the 27 posterior MEAN starting ages, one number
per trial × cohort group, with the sd in hours; the correction subtracts
the mean within-group posterior variance from the observed between-group
variance and floors at zero, so spread that is only estimation uncertainty
does not count as structure. Percentages are of the noise-corrected total.

| component | h² | sd (h) | % of corrected total |
|---|---|---|---|
| observed between-group | 8.5418 | 2.923 | |
| mean within-group posterior | 1.2741 | 1.129 | |
| noise-corrected total | 7.2677 | 2.696 | 100% |
| of which BETWEEN trials | 6.2847 | 2.507 | **86.5%** |
| of which between cohorts within a trial | 0.9829 | 0.991 | 13.5% |

The 2026-12-09 good-mode read of the failed fit gave 86.8% / 13.2%; the
converged fit gives 86.5% / 13.5%, so that diagnostic was right. **But 13.5%
of the structure is not nothing, and it is what the 18.24 elpd of 84 over
85 is buying.** Entry 85's 13 trial means track entry 84's cohort means
averaged within trial to a mean absolute difference of 0.234 h, largest
0.649 h (DSM265), while the mean within-trial sd across the 8 multi-cohort
trials is 1.577 h — OZ439's three cohorts span 3.680 h, DSM265's two
2.628 h.

### `cycle_length`: the preferred model moves AWAY from Wockner et al.

Posterior mean with 95% interval over all 8000 draws. `cycle_length` is a
single pooled scalar in this model family, not a mean over groups. Wockner
et al.'s sine-wave fit on these data gives 38.8 h (95% CI 38.3–39.2).

| entry | `cycle_length` (h) | 95% interval | against entry 78 | `R` | 95% interval |
|---|---|---|---|---|---|
| 78 | 41.358 | 41.095 – 41.659 | | 17.292 | 15.874 – 18.885 |
| 83 | **40.652** | 40.212 – 41.147 | −0.71 h, TOWARD 38.8 | 18.016 | 16.441 – 19.772 |
| 85 | **41.954** | 41.562 – 42.280 | +0.60 h, AWAY | 17.347 | 15.858 – 18.985 |
| 84 | **42.025** | 41.609 – 42.380 | +0.67 h, AWAY | 17.488 | 15.999 – 18.969 |

The good-mode read of the failed run predicted 40.642 and 42.033; the
converged fits give 40.652 and 42.025, within 0.01 h. **The opposite
directions were real, and prediction settles which one counts: the rung
that moves TOWARD 38.8 h is the one that buys nothing (83, +5.41 elpd at
1.9 se), and the two that buy a great deal both move away.** Entry 84 is
3.2 h above Wockner et al. with non-overlapping intervals, a wider gap than
entry 78's. The per-group start location is the largest single improvement
in prediction this project has found, and it makes the disagreement with
the published estimate worse, not better. That is the honest state of the
comparison and it is not an argument against the model.

### Entry 83's RES file still does not write

Task 1 exited 1 after the fit, the data list and the LOO had written:

    Error: Exception: variable does not exist; processing stage=parameter
    initialization; variable name=sigma_start_m

`start_pars_for()` was fixed on 2026-12-09 to know `start_dist` 5's
`mu_start_m` and `sigma_start_m`, but with a ONE-LEVEL `grp_start` the
model declares `sigma_start_m` zero-sized, so naming it still fails. Tasks
2 and 3 wrote their RES files normally. Nothing in either reader depends on
it; re-running `WOCKFIT_MODE=merge` on the saved chain files would make one
in minutes if a reader ever needs it.

### Why the +18.24 of 84 over 85 is not enough to choose between them (2026-12-11)

Added after Lucas asked that 84 against 85 be settled before anything else
is built on it.

**Leave-one-OBSERVATION-out structurally favours the finer grouping.**
Entry 84's 27 start groups hold 14 to 61 observations each, median 41, out
of 1130; entry 85's 13 hold 34 to 160, median 76. Dropping one observation
leaves 13 to 60 behind to pin that group's own start, so the 14 extra
group parameters are barely penalised. `p_loo` shows it directly: 183.9 for
85 and 198.5 for 84, a difference of 14.6 against 14 extra parameters,
which is close to no shrinkage at all at the group level. A criterion that
charges nothing for a parameter the held-out point does not need cannot
decide whether that parameter generalises.

**The test that does discriminate is k-fold leaving out whole cohorts, or
whole trials, with refitting.** Held out a whole cohort, entry 85 must
predict it from its trial-mates and entry 84 from the hyperprior alone;
that is the question the two rungs actually disagree about. 13
leave-one-trial-out refits is about 165 CPU-hours of wall time for the
pair at 3.84 h and 8.81 h per fit; a 5-fold split by cohort is the cheap
version.

**Recovery in simulation cannot settle it as the generator stands.**
`_scripts/recovery-gen.R` gives every simulated subject the same noiseless
trajectory, differing only in level and observation noise, so the truth has
no per-cohort start structure for either rung to recover. The nearest
machinery is the `phase` arm, which jitters the trajectory in time PER
SERIES at sd 3.3 h; drawing that shift at the COHORT level from a known sd
is the generator change that would make the test bite. A time shift of the
whole trajectory is not identical to a shift in the mean starting AGE,
because the start interacts with the [0, 24 h] window. And the expensive
arm's own gate problem (1 of 16 passes) sits on top of that.

### The `sd_start_m` sensitivity applies to every `start_dist` 5 rung, not just 83

Corrected 2026-12-11 (Lucas). `mu_start_m[1] ~ normal(mean_start_m,
sd_start_m)` is in the model for every `start_dist` 5 fit, at
`mean_start_m` = logit(0.25) and `sd_start_m` = 1 — a 95% prior interval of
roughly 1.1 to 16.9 h for the overall mean starting age. So the question
"did the location prior do it?" is live for 84 and 85 as much as for 83.

It does NOT touch the 83 -> 85 -> 84 contrasts, which share that prior
exactly. It bears on the 78 -> 83 step, where entry 78's flat prior on
(`start_alpha`, `start_beta`) over [1, 14]² induces a quite different
implied prior on the mean start, and on the absolute location quoted from
any rung.

The HIERARCHY is not prior-driven, which is a separate question and
answerable now. `sigma_start_m` has a half-normal(0, 0.5) prior, median
0.337, mean 0.399. The posteriors are 0.711 [0.488, 1.047] (85) and 0.835
[0.629, 1.108] (84): both lower bounds sit above the prior median, so the
data push the between-group spread up against a prior pulling it down.

### The cohort-level k-fold, built (2026-12-11)

Lucas: "set up the k-fold by cohort for 84 and 85". Built and preflighted,
not yet submitted. `_scripts/kfold-cohort-folds.R` (the assignment),
entries 86-105 of `_scripts/wockner-fit.R` (the masks),
`_scripts/preflight-kfold-cohort.R`, `_scripts/submit-kfold-cohort.sh`,
`_scripts/read-kfold-cohort.R`.

**The assignment**, fixed before any fit runs. 5 folds over the 27 trial ×
cohort groups; every cohort held out exactly once; **no trial may lose two
cohorts in one fold**, since otherwise entry 85's trial-level start loses
the very information the comparison is about. The largest trial has 4
cohorts, so 5 folds is the smallest number that can always satisfy that.
Subject to those, folds are balanced on observation count by taking trials
in decreasing cohort count and sending each cohort to the eligible fold
holding fewest observations; ties break on fold number, so there is no
seed. Cells: observations and cohorts held out by each fold, and how many
of those cohorts are in multi-cohort trials.

| fold | cohorts | series | obs | discriminating cohorts | obs in them |
|---|---|---|---|---|---|
| 1 | 5 | 34 | 218 | 4 | 177 |
| 2 | 4 | 29 | 198 | 3 | 153 |
| 3 | 7 | 40 | 244 | 6 | 189 |
| 4 | 6 | 37 | 226 | 5 | 192 |
| 5 | 5 | 37 | 244 | 4 | 183 |
| **total** | **27** | **177** | **1130** | **22** | **894** |

**Five cohorts cannot discriminate the two models and are scored
separately.** DSMOZ_2, KAE609, ACT451840, MMV048_PIB and Ferroquine are
their trial's only cohort, so holding one out removes the whole trial and
entries 84 and 85 both fall back on the hyperprior. The preflight confirms
this is exactly where a `grp_sd` trial group loses all its data: one per
fold, and the one expected.

**Two masks, both specified now**, as Design A ran both its fractions, so
neither can be chosen after seeing an answer. `kfc` (entries 86-95) holds
out every observation of the cohort — the honest "predict a cohort you have
never seen", at the cost that each held-out series' `log10_total0` then
comes from its hierarchy and widens the predictive for both models. `kfa`
(96-105) keeps the earliest observation of each series, so the level is
anchored and the held-out points test phase and shape — more power, and one
early point leaks a little phase. Neither is strictly better.

**What the preflight establishes**, all against the driver itself through a
new `WOCKFIT_MODE=data` rather than a copy of its data-building code
(`_data/preflight-kfold-cohort-2026-12-11.txt`): entries 78, 83, 84 and 85
still resolve at their old array indices and the 20 new configs at 86-105,
because the configs are APPENDED and derived from entries 85 and 84 rather
than typed out; the five whole-cohort masks partition the 1130 observations
exactly once (min 1, max 1); each anchored mask is its whole-cohort mask
minus exactly one point per series in the fold; a masked data list differs
from its unmasked parent in `hold_out` and nothing else, groupings
included, so the saved inits still fit and the fold fits stay comparable to
the full-data ones; and all 8 jittered inits give a finite `log_prob` on
masked data for both models and both masks.

**What it does not establish.** Nothing above samples. With a cohort held
out, entry 84's `z_start_m` for that group has no data and is drawn from
its prior — a funnel the sampler may or may not handle. The reader applies
the gate per fold and drops any fold that fails, but several failures would
make a mask unusable. This is a different risk from the 2026-12-09 init bug,
which is fixed and revalidated here.

**Cost.** 10 fits per mask at 64 CPUs and 64 GB each, `%2` (exactly the
half-node budget, since the 3-at-once exception ended with SLURM 35767):
about 63 h of fit time and 32 h of wall time per mask, from the full-data
fits' 3.84 h (entry 85) and 8.81 h (entry 84).

### The decision rule for 84 against 85, pre-registered (2026-12-11)

Lucas, 2026-12-11: "submit kfc, and use your decision rule". Recorded and
committed BEFORE the array was submitted, so it cannot be adjusted to the
result.

> **Keep entry 85 unless entry 84 beats it by more than 2 standard errors
> of the paired difference on the 22 discriminating cohorts under the
> `kfc` mask.**

The statistic is the summed paired difference in held-out log predictive
density, entry 84 minus entry 85, over the 894 observations of the 22
cohorts in multi-cohort trials, each scored by the fold fitted without its
whole cohort, with standard error `sqrt(n) * sd(difference)`; positive
favours entry 84. Entry 85 is the default because it is smaller on every
axis — 210 free parameters against 224, 13 start groups against 27, 13
distinct trajectories against 27, 3.84 h against 8.81 h — so the cohort
split must earn itself on prediction for a cohort never seen.

Folds failing max R-hat < 1.05 are dropped before the statistic is
computed; if 3 or more of 5 fail for either model the mask is unusable and
the rule does not apply, in which case the sampling gets fixed rather than
the statistic swapped. The 5 single-cohort cohorts are excluded, since
holding one out removes its trial and both models then use the hyperprior.
`kfa` is a sensitivity reported whatever it says, not a tie-breaker: an
anchored first point leaks phase and so flatters whichever model localises
the start more finely. PSIS-LOO's +18.24 (se 8.02) does not enter — it is
the criterion this test replaces.

## The cohort-level k-fold: ENTRY 85 IS KEPT, and PSIS-LOO had the sign wrong (2026-12-13)

SLURM 35792, ten fits, submitted 2026-12-11 and finished 2026-12-13, all
COMPLETED. `_scripts/read-kfold-cohort.R`,
`_data/read-kfold-cohort-2026-12-13.txt`; pointwise values saved in
`_data/kfold-cohort-pointwise-2026-12-13.rds`.

### Every fold is a posterior

Cells: max R-hat over every monitored quantity against the 1.05 gate;
smallest bulk ESS; divergent transitions out of 8000; spread of mean `lp__`
across the 8 chains; wall time of the slowest chain; observations held out.

| entry | folds | max R-hat | min ESS | divergent | `lp__` spread | slowest chain |
|---|---|---|---|---|---|---|
| 85 | 1-5 | 1.011 to 1.036, all P | 185 to 355 | 0 in all five | 1.9 to 2.3 | 5.30 to 6.60 h |
| 84 | 1-5 | 1.016 to 1.038, all P | 244 to 347 | 0 in all five | 1.6 to 2.7 | 7.85 to 11.59 h |

**10 of 10 pass, zero divergences anywhere.** The funnel that was the
flagged risk -- a held-out cohort leaves entry 84's `z_start_m` for that
group drawn from its prior -- did not materialise.

### The result, and it reverses PSIS-LOO

Cells: summed held-out log predictive density in natural log units, each
observation scored by the fold fitted WITHOUT its whole cohort; then the
summed PAIRED difference over the same observations with the standard error
of that paired difference, positive favouring entry 84.

| subset | obs | elpd 85 | elpd 84 | 84 − 85 | se | se units |
|---|---|---|---|---|---|---|
| all scored | 1130 | −1012.3 | −1045.0 | **−32.79** | 14.80 | 2.2 |
| 22 discriminating cohorts | 894 | −833.3 | −864.1 | **−30.81** | 14.78 | 2.1 |
| 5 single-cohort trials | 236 | −179.0 | −181.0 | −1.98 | 0.79 | 2.5 |

**Leave-one-observation-out gave +18.24 (se 8.02) favouring entry 84;
held out a whole cohort it is −30.81 (se 14.78) favouring entry 85. The
sign reverses.** That is the structural artefact the test was built to
remove: with 14 to 61 observations per start group, dropping one leaves 13
to 60 behind to pin that group's start, so the finer grouping is paid for
almost nothing. Asked to predict a cohort it has never seen, the
cohort-level start does not generalise.

The held-out-cohort elpd is far worse than the PSIS-LOO figure (−1012 against
−606.8 for entry 85) because a fully held-out series has its `log10_total0`
drawn from its hierarchy. That cost is common to both models and the
comparison is paired, so it widens the standard error rather than biasing
the contrast.

**The 5 single-cohort cohorts were NOT inert, which corrects the design
note.** They were called non-discriminating because holding one out removes
its whole trial and both models fall back on the hyperprior. They still
favour entry 85 by −1.98 (se 0.79), consistently. The mechanism is that the
hyperpriors themselves differ -- `sigma_start_m` is 0.835 in entry 84 and
0.711 in entry 85 -- so entry 84's predictive for an unseen group is wider
and pays for it. Small, and it does not enter the pre-registered statistic.

### The verdict under the rule fixed in advance

The rule, committed 2026-12-11 before the array was submitted: **keep entry
85 unless entry 84 beats it by more than 2 se of the paired difference on
the 22 discriminating cohorts under the `kfc` mask.** 0 of 10 folds failed
the gate; entry 84 does not beat entry 85, it loses by 2.1 se.

> **ENTRY 85 IS THE MODEL. The start location varies by TRIAL, 13 groups,
> not by trial × cohort.** `cycle_length` 41.954 h, 95% interval
> 41.562-42.280.

`kfa` is not run: the rule runs it only if `kfc` lands inside 2 se.

### The sensitivity, which is stark and is reported rather than acted on

Cells: the headline recomputed with each trial's discriminating cohorts
left out in turn, with the standard error over what remains.

| trial left out | its cohorts | its obs | its 84 − 85 | headline without it | se | se units |
|---|---|---|---|---|---|---|
| OZ439 | 3 | 116 | +16.41 | −47.22 | 13.93 | 3.4 |
| SJ733IBSMCS | 3 | 118 | +5.40 | −36.20 | 14.15 | 2.6 |
| DSM265 | 2 | 57 | +3.83 | −34.63 | 14.49 | 2.4 |
| Piperaquine | 4 | 160 | +3.38 | −34.19 | 13.68 | 2.5 |
| MMV048_PartB | 2 | 116 | −0.49 | −30.31 | 14.31 | 2.1 |
| EFITA_OZGAM | 3 | 119 | −2.89 | −27.92 | 14.60 | 1.9 |
| OZ439/DSM265 | 2 | 76 | −2.95 | −27.86 | 14.58 | 1.9 |
| **Mefloquine** | 3 | 132 | **−53.50** | **+22.69** | 10.18 | 2.2 |

**Mefloquine contributes −53.50 of the −30.81, and without it the sign
flips to +22.69 (2.2 se) favouring entry 84.** That is reported, not acted
on: the statistic was fixed in advance precisely so that a trial cannot be
dropped after the fact because of what it does to the answer.

**Two things stop this being a one-outlier result.** The Mefloquine
contribution is spread over all THREE of its cohorts -- −27.16, −16.90 and
−9.44 -- each held out in a different fold, so it is three independent
demonstrations of one mechanism rather than one cohort misbehaving. And the
mechanism is the one the comparison is about: Mefloquine's cohorts sit at
1.03, 1.39 and 1.76 h, the earliest in the dataset and tight (within-trial
sd 0.364 h), so entry 85's trial-level start predicts a held-out Mefloquine
cohort almost exactly while entry 84's hyperprior drags it toward the
population mean near 7.8 h and is badly wrong.

The reverse case is equally mechanical. OZ439's three cohorts span 3.68 h
(2.74, 3.21, 9.34 h), so trial-level pooling mis-predicts the held-out
CH3 and entry 84's wider hyperprior does better: +16.41.

**So each rung wins where its own assumption holds, and net the trial level
wins.** What that points at is a model neither rung implements -- one where
the within-trial cohort spread is itself allowed to vary by trial, tight for
Mefloquine and loose for OZ439. That is a new model and a new test, not a
re-reading of this one.

### A real-data elpd race against the sine-wave is the WRONG next test (2026-12-13)

Lucas asked what exactly was left undone with the Wockner method, and
whether the proposal was to combine all observations into a single
sine-wave analysis. It was not, and the question exposes two problems with
the proposal that are worth recording so nobody walks into them.

**Their "overall" fit already pools all 1130 observations.** Nested random
intercepts on `a`, cohort and subject-in-cohort, plus a random effect on
the sine-wave PHASE at the cohort level. That is where 38.8 h
(95% CI 38.3-39.2) comes from, and `_scripts/wockner-sinewave.R` already
reproduces their Table 5 from it. There is nothing to add to the
specification.

**Problem 1: the two families do not model the same random variable.** Our
likelihood is `normal_lpdf(log10(y + 1) | log10(yhat + 1), sd_iRBC[g])`;
theirs is Gaussian on `log10(Y)`. Those differ by a Jacobian, and on these
data the difference is not negligible: `para` runs from **1** to 109,759,
and **290 of the 1130 observations are below 100**. Converting both to
densities of `y` leaves a per-observation difference of `log((y+1)/y)`,
which sums to **22.0 nats over the 1130, 20.4 of it from those 290**, with
a single-observation maximum of 0.693 at y = 1 and 110 observations above
0.05. **That is the same order as the −30.81 the cohort k-fold just used to
choose a model**, so an elpd race between the families would be settled
partly by transform bookkeeping. It is fixable -- put both on the density
of `y` -- but it has to be done deliberately and stated.

**Problem 2, which is the real one: prediction tests description, not the
cycle length.** A sine wave with free period, amplitude and phase is a
flexible descriptive curve, and their by-subject fit spends roughly four
parameters on each of 177 subjects. Ours is a constrained mechanistic
model. If theirs predicted held-out observations better it would say
nothing about whether 38.8 h or 41.95 h is nearer the truth. The GOAL in
`CLAUDE.md` already ranks these: prediction on held-out observations is one
criterion, "recovery of a known truth in simulation is the stronger one".

**And the recovery comparison is already built and already run.** On the
same simulated datasets, bias in hours, estimate minus truth:

| truth | ours (good-mode diagnostic) | sine-wave |
|---|---|---|
| 38.8 h | +0.167 | +0.169 |
| 41.4 h | **+0.143** | **−1.618** |

Eleven times better at 41.4 h, matched at 38.8. **It is blocked by one
thing only: 1 of 16 expensive-arm fits passes the gate.** The diagnosis is
explicit and is not about the model -- Stan's default `uniform(-2, 2)` init
on the unconstrained scale reaches the start-shape lower bound, and 2
chains of 8 settle in a near-uniform-start basin ~750 log units down and
never leave.

**That is the same failure we have already fixed.** The validated-init
machinery (`_scripts/make-init-fn.R`, `_scripts/make-init-83-85.R`) took
entries 83 and 84 from max R-hat 9.552 and 20.956 to 1.038 and 1.037 with
zero divergences, by starting every chain from a validated interior point
instead of Stan's default. Applying it to the expensive arm is worth more
than any real-data elpd, and it turns the strongest result this project has
against the published method from a diagnostic into a posterior.

**One thing to settle before re-running it**: the expensive arm fits entry
78's model, and entry 85 is now the model. Re-running at entry 85 is the
honest comparison but is a different, larger job than reseeding what exists.

### CORRECTION: the expensive arm's failure is NOT an init problem, and I said it was (2026-12-13)

On 2026-12-13 I recommended reseeding the expensive arm with the
validated-init machinery that fixed entries 83 and 84, on the grounds that
its gate failure was "Stan's default `uniform(-2, 2)` init reaching the
start-shape bound". **That is the superseded 2026-12-07 diagnosis.** The
section "CORRECTED 2026-12-07: the gate failure is a boundary MODE, not an
initialisation basin" withdrew it: `RECOV_INIT=interior` was built and run
on task 13, and chains that START in the interior migrate to the boundary
during warmup and stay there, 750 log units down, with the off-mode
`start_a`, `start_b`, `cycle_length` and `R` identical to the random-init
run. Initialising differently does not fix it, and I should not have
proposed it.

**What survives, and why reseeding at ENTRY 85 is a different proposal.**
The boundary mode is both Beta shapes pressed toward their lower limit of
1 — `start_a` 1.007 — giving a near-uniform inoculum. Entry 85 uses
`start_dist` 5, which **drops `start_alpha`'s lower bound of 1 entirely**
(settled 2026-12-08: Beta(a, b) is U-shaped only when BOTH shapes are below
1, so `start_beta >= 1` is the whole biological requirement). The boundary
the attractor sits on does not exist in entry 85's parameterisation.
Whether the sampler then flows back to the good region instead of running
off below 1 is an empirical question — entry 83's real-data fit put 99.8%
of draws below 1 when there was no per-group location to carry the shift —
so it is tested on ONE replicate before 16 tasks are committed.

**What is misspecified either way, and must be stated in any write-up.**
`_scripts/recovery-gen.R` gives every simulated subject the SAME start,
Beta(1.0510, 3.1890) on [0, 24 h], so the TRUE `sigma_start_m` is ZERO and
entry 85 is richer than the truth. The model is non-centred in
`z_start_m`, which is the parameterisation that handles a variance at zero,
but a hierarchical sd whose true value is 0 is the harder case, not the
easier one. The alternative — regenerating with a known per-trial start
spread so entry 85 is correctly specified — is a larger job and would
break the pairing with the cheap arm's 200-replicate precision set.

## Entry 85's start location is NOT prior-driven (2026-12-14)

SLURM 35887, entry 106, finished 2026-12-13. `_scripts/read-sdstartm.R`,
`_data/read-sdstartm-2026-12-14.txt`.

Entry 106 is entry 85 with `sd_start_m` relaxed from 1 to 2 and nothing
else: the two data lists were checked field by field and differ in that one
entry. `mu_start_m[1] ~ normal(logit(0.25), sd_start_m)` gives a 95% prior
interval for the overall mean starting age of **1.08-16.87 h at sd 1 and
0.16-22.65 h at sd 2**, essentially the whole 24 h window. Wider rather
than tighter was fixed before the fit ran: the question is whether the data
hold the location, and a tighter prior moving the posterior would show only
that a tight prior is tight.

Both fits pass the gate (1.035 and 1.028, zero divergences). Cells:
posterior mean with 95% interval over all 8000 draws; the shift is in the
row's own units.

| quantity | entry 85 (sd 1) | entry 106 (sd 2) | shift |
|---|---|---|---|
| overall mean start, h | 6.8284 [4.7492, 9.1959] | 6.8991 [4.7908, 9.3326] | **+0.071** |
| `sigma_start_m`, logit | 0.7112 [0.4877, 1.0473] | 0.7167 [0.4872, 1.0491] | +0.0055 |
| sd of the 13 means, h | 2.4170 [1.9948, 2.8196] | 2.4191 [1.9969, 2.8098] | +0.0021 |
| `start_beta` | 2.5151 [2.0682, 3.0159] | 2.5107 [2.0660, 3.0238] | −0.0044 |
| `cycle_length`, h | 41.9544 [41.5617, 42.2796] | 41.9577 [41.5545, 42.2872] | **+0.0033** |
| `R` | 17.3472 | 17.3370 | −0.0102 |

**Doubling the prior sd moves the overall mean start by 0.07 h and
`cycle_length` by 0.003 h.** The 13 trial means shift by a mean absolute
0.012 h, largest 0.029 h (SJ733IBSMCS); Mefloquine stays at 1.11 h and
Piperaquine at 9.61 h. Prediction is unmoved: elpd_loo −606.8 against
−605.9, a paired difference of +0.90 (se 0.51), 1.8 se. **The location is
the data's, not the prior's**, and entry 85's start numbers can be quoted
without this caveat attached. The 83 -> 85 -> 84 contrasts were never at
risk, since all three share the prior exactly.

## The entry-85 recovery pilot FAILS the gate, but not the way entry 78 does (2026-12-14)

SLURM 35888 task 2, truth 41.4 h, replicate 1, `RECOV_MODEL=start13`,
finished 2026-12-13 in 8.32 h. `_scripts/diagnose-recovery-m85.R`,
`_data/diagnose-recovery-m85-2026-12-14.txt`. Max R-hat **10.612**, min ESS
4.0, 970 divergences of 8000, `lp__` spread 242.5. **Not a posterior.**

### The per-chain picture is what matters

Cells: each chain's mean `lp__` and gap below the best; posterior mean
`cycle_length` in hours and `R`; the Beta shapes averaged over the 13 trial
groups; `sigma_start_m` on the logit scale; the mean starting age those
shapes imply; divergences out of 1000. Truth: 41.4 h, Beta(1.0510, 3.1890),
`sigma_start_m` 0.

| chains | mean `lp__` | `cycle_length` | `R` | `start_a` | `start_b` | mean start | divergent |
|---|---|---|---|---|---|---|---|
| 1, 2, 4, 5, 6, 7, 8 | −457.5 to −458.6 | 41.858-41.884 | 14.99-15.38 | 1.17 | 2.73-2.76 | 7.14-7.23 h | **0 of 7000** |
| 3 | **−700.0** | 36.302 | 12.20 | **59.59** | 1.3753 | **23.46 h** | **970 of 1000** |

**Seven of eight chains agree to 1.1 `lp__` units with zero divergences.**
The eighth is 242.5 units down at a mean starting age of 23.5 h on a 24 h
window — the HIGH end — and is divergence-ridden.

### That is a different failure from entry 78's, and the difference is the point

| case | off chains | gap (lp) | off-mode `start_a` | divergences |
|---|---|---|---|---|
| entry 78, expensive arm (2026-12-07) | 2 of 8 | ~750 | **1.007**, its LOWER bound | 0 of 2000 |
| entries 83, 84, real data (2026-12-09) | 1 and 2 of 8 | 110-719 | 78, 29 | 980-1000 per chain |
| entry 85, this pilot | 1 of 8 | 242.5 | **59.59** | 970 of 1000 |

**`start_dist` 5 removed the boundary mode.** No chain went near
`start_a` = 1; the agreeing chains sit at 1.17 against a truth of 1.051.
Entry 78's off chains were settled and divergence-free — a rival mode, which
is why `RECOV_INIT=interior` could not escape it. This pilot's off chain is
divergence-ridden at the opposite end of the window, which is the signature
entries 83 and 84 showed before their reseed and which the validated-init
machinery cured.

### What the agreeing chains say, diagnostic only

`cycle_length` 41.872 [41.336, 42.402], **bias +0.472 h**.
`sigma_start_m` 0.0525 [0.0020, 0.1519] against a TRUTH of 0, and the 13
trial start means span 7.08 to 7.34 h, sd 0.082 — **entry 85 does not
invent between-trial structure that the generator does not contain**, which
was the other thing the pilot was for.

**The number to watch is the bias.** Entry 78's good-mode bias at this
truth is +0.143 h, mean over 7 replicates with a replicate sd of 0.205, so
+0.472 h is about 1.6 replicate-sd above it. This is ONE replicate and one
mode and is not that comparison. Two things bear on it: entry 78 is
correctly specified for this generator and entry 85 is not, since the true
`sigma_start_m` is 0; and the sine-wave's bias on the same datasets is
−1.618 h, so even +0.472 h would leave entry 85 more than three times
closer. Neither is a reason to stop measuring it.

### The reseed, and what would falsify it

`_scripts/make-init-recovery-m85.R` builds
`_data/recovery/init-start13.rds` from the pilot's seven agreeing chains,
and `recovery-expensive.R` gained `RECOV_INIT=validated` to use it.
**Only the four START parameters are set** — `start_beta`, `mu_start_m`,
`sigma_start_m`, `z_start_m` — and rstan honours a partial init list, so
`logit_cl` and everything else stay on Stan's own random init. That is what
keeps the test honest: the quantity being recovered is untouched, and the
start values are legitimate at both truths because the generator fixes
`START_A = 1.0510`, `START_B = 3.1890` for every dataset regardless of
cycle length. All 8 jittered inits validate with finite `log_prob`, and
they spread the implied mean start over 4.12 to 10.07 h — the truth, 5.95 h,
sits inside that — so eight chains agreeing would still mean something.
Submitted as SLURM 35931.

**It is falsified if the reseeded pilot still loses a chain to the
high-mean end.** That would say the 23.5 h excursion is a feature of this
posterior rather than of where the sampler was put down, and the arm would
need a different answer — most likely regenerating with a known per-trial
start spread so entry 85 is correctly specified, which is a larger job and
breaks the pairing with the cheap arm's 200-replicate precision set.

## The residual check does NOT point at the shared `start_beta` (2026-12-14)

Lucas asked whether the starting among-stage sd should vary by group, then
asked for the residual check first. `_scripts/resid-start-spread.R`,
`_data/resid-start-spread-2026-12-14.txt`, on entry 85's saved fit. No node
time.

**The assumption under test.** Entry 85 has ONE shared `start_beta`
(2.5151 [2.0682, 3.0159]) and a per-trial start LOCATION, so a group's
within-group sd of starting ages is a deterministic function of its mean
rather than a free quantity. Cells: posterior mean start and the sd the
shared `start_beta` forces at that mean, both in hours.

| trial | start mean (h) | forced start sd (h) | sd/mean |
|---|---|---|---|
| Mefloquine | 1.110 | **2.634** | 2.374 |
| OZ439 | 4.834 | 4.713 | 0.975 |
| DSM265 | 6.623 | 5.054 | 0.763 |
| EFITA_OZGAM | 8.333 | 5.182 | 0.622 |
| Piperaquine | 9.610 | 5.148 | 0.536 |

Eleven of the thirteen sit between 5.00 and 5.18 h: the forced sd
**saturates**, so the coupling only really binds on Mefloquine and OZ439.

**What this diagnostic can and cannot see.** The package stores `log_lik`
but no fitted means, so the SIGNED residual is not recoverable. From
`log_lik = normal_lpdf(y_trans | mu, sd_iRBC[g])` the standardised
residual's square is exact, `z^2 = -2(log_lik + log(sd_iRBC) + 0.5 log 2pi)`
(largest negative value before flooring: 2.2e-16). So everything is built
from |z|. **It cannot say WHICH WAY a misfit goes**, too narrow or too
wide; that needs the sign.

### Nothing in the error scales or the overall fit

`sd_iRBC` runs 0.2672 to 0.4706 across trials, a ratio of 1.76. The
Spearman between the forced start sd and `sd_iRBC` is −0.522, which looks
like the signature to worry about, but **it should not be read**: eleven of
the thirteen forced values are tied to within 0.18 h, so the statistic is
driven by two points, and OZ439 — not Mefloquine — holds the largest
`sd_iRBC`. Mean z² is 1.003 to 1.018 in every trial, which says only that a
per-trial free error scale does its job.

### There IS phase-structured misfit, and it survives a time trend

Mean |z| by quarter of the cycle, phase computed per observation as
((t − that trial's mean start) mod `cycle_length`)/`cycle_length` at
`cycle_length` 41.954 h. Pooled over all 1130 it falls monotonically,
0.862 → 0.782 → 0.754 → 0.678.

The 12 h sampling grid against a 41.954 h cycle gives 3.496 samples per
cycle, so phase is aliased against time since inoculation — three trials
have an EMPTY phase quarter. Removing a per-trial linear time trend from
|z| and repeating the permutation test (1000 reallocations, each trial's
own values and quarter counts held fixed):

| trial | forced start sd (h) | detrended phase spread | p |
|---|---|---|---|
| SJ733IBSMCS | 5.150 | 0.552 | **0.000** |
| MMV048_PartB | 5.161 | 0.534 | **0.008** |
| EFITA_OZGAM | 5.182 | 0.493 | **0.010** |
| Mefloquine | **2.634** | 0.451 | **0.011** |
| OZ439 | 4.713 | 0.291 | 0.099 |
| the other 8 | 5.00–5.17 | 0.168–0.447 | 0.12–0.69 |

**Four of thirteen trials at p ≤ 0.011, against 0.65 expected at p < 0.05.**
The misfit is real.

### But it does not track the coupling, so it is not evidence for a per-group spread

The four trials that survive detrending span essentially the whole range of
forced start sd: three of them (5.150, 5.161, 5.182) sit at the saturated
end where the shared `start_beta` imposes nothing distinctive, and OZ439 —
the second-most constrained trial, forced to 4.713 — **drops out** once the
time trend is removed. Mefloquine is in the list, but as one of four rather
than as the standout the coupling would predict. The Spearman between
forced start sd and phase spread is −0.302 before detrending, on a
predictor that is nearly constant for eleven of thirteen.

**So the model has phase-structured lack of fit and this check does not
attribute it to the shared `start_beta`.** A per-group start spread is one
candidate; a wrong `n_c`, which sets the desynchronisation rate; the fixed
sequestration schedule; and cycle-length error accumulating across a 3.4
cycle window are others, and |z| alone cannot separate them. Building the
spread rung on this evidence would be choosing an explanation the data do
not single out.

**What would separate them** is the SIGNED residual against the predicted
oscillation: a start that is too narrow makes the model over-oscillate and
the residual run against the predicted wave; too wide, with it. That needs
fitted values stored, which is a small addition to the model's generated
quantities plus a `gqs()` pass over the saved draws — no refit.

### The reseeded pilot PASSES (2026-12-15)

SLURM 35931 task 2, `RECOV_MODEL=start13`, `RECOV_INIT=validated`, finished
2026-12-14. Cells: the gate quantities over 8 chains, then the recovered
`cycle_length` with its 95% interval and the bias against the 41.4 h truth.

| | random init (SLURM 35888) | validated init (SLURM 35931) |
|---|---|---|
| max R-hat | 10.612 F | **1.0345 P** |
| min ESS | 4.0 | **249.5** |
| divergent of 8000 | 970 | **0** |
| `lp__` spread over 8 chains | 242.5 | **1.39** |
| slowest chain | 8.32 h | 3.70 h |
| `cycle_length` | 41.872 (good-mode only) | **41.8745 [41.347, 42.380]** |
| bias | +0.472 (diagnostic) | **+0.4745**, interval covers the truth |

**The hypothesis was not falsified**: the chain that ran to the high-mean
end is gone, no chain went to the lower boundary either, and the fit is a
posterior. The reseed also runs in 45% of the time, because the discarded
chain was the slow one.

**The bias is now a gate-passing number and it is larger than entry 78's.**
+0.4745 h here against entry 78's good-mode +0.143 h, mean over 7
replicates with a replicate sd of 0.205. One replicate against seven, so
not yet a comparison, and the good-mode diagnostic predicted it to 0.003 h.
For scale the sine-wave is −1.618 h on the same datasets. The full 16-task
arm is what settles it.

## Signed residuals: the oscillation AMPLITUDE is wrong by different amounts in different trials (2026-12-15)

`_scripts/signed-resid-amplitude.R`, `_data/signed-resid-amplitude-2026-12-15.txt`.
Entry 85's saved draws replayed through
`_scripts/stan-gqs/archer_fit_pooled_both_yhat.stan` — the package's model
with exactly two lines added, a `y_hat` declaration and its assignment
beside `log_lik` on the same log10(y + 1) scale, compiled STANDALONE and
never installed so SLURM 36113 keeps using the installed binary. 2000
thinned draws, `gqs()` replay in 13 seconds. No refit.

**The estimand.** Within each series, `o` is `y_hat` minus its own
least-squares line in time — the model's predicted OSCILLATION about its
trend. With `r = y_trans − y_hat` the signed residual, the slope
`b = cov(r, o)/var(o)` is the FRACTIONAL AMPLITUDE ERROR: b > 0 means the
data oscillate about 100b% more than the model predicts (it
under-oscillates, as a start too WIDE would cause), b < 0 that it
over-oscillates (start too NARROW).

### On average the amplitude is right; by trial it is not

Pooled over all 1130 observations, **b = −0.0119 (se 0.0268), t = −0.44**.
Per trial, Cochran's Q against the trials' own standard errors:

| statistic | value |
|---|---|
| inverse-variance weighted mean b | +0.0247 (se 0.0250), t = 0.99 |
| **Cochran Q** | **41.53 on 12 df, p = 4.0e−5** |
| I² | **71.1%** |
| tau, between-trial sd of b | **0.143** |

**The model's oscillation amplitude is wrong by about ±14% between trials,
decisively.** One shared start spread cannot produce that; a per-trial one
could. The extremes are MMV048_PIB at +0.3747 (t = 4.34), KAE609 +0.3086
(t = 2.48), MMV048_PartB −0.2703 (t = −2.86) and Mefloquine −0.1413
(t = −2.06).

### But it is NOT the mean–sd coupling

Cells: correlation of b with the sd the shared `start_beta` forces at that
trial's mean, across the 13 trials. The hypothesis predicts a positive
correlation — trials forced narrowest should over-oscillate.

| correlation | value |
|---|---|
| Spearman | +0.302 |
| Pearson | +0.346 |
| Pearson weighted by 1/se² | +0.423 |

The sign is as predicted but the evidence is one point: eleven of thirteen
forced values are tied to within 0.18 h, so the correlation is carried
almost entirely by Mefloquine being the single low-forced-sd trial, and
+0.35 on n = 13 is not significant. **Decisively against the coupling:
MMV048_PIB (+0.3747, t = 4.34) and MMV048_PartB (−0.2703, t = −2.86) sit at
forced spreads of 5.169 and 5.161 h — identical to three decimal places in
practice — and point OPPOSITE ways.** Mefloquine's −0.1413 is in the
predicted direction at t = −2.06, which is one trial out of thirteen tests.

### And it is not a clean start signature either

A wrong start spread gets the amplitude wrong from the first observation,
so the error should be flat in time; a wrong per-trial `cycle_length` —
which this family POOLS — slips the predicted wave out of phase and the
error should grow across the 3.4 cycles the window spans. Splitting each
trial's observations at its own median time:

| | value |
|---|---|
| weighted mean (late − early) | +0.0472 (se 0.0558), t = 0.85 |
| trials with \|t\| > 2 on the difference | **4 of 13** |

No systematic growth, so not a simple pooled-cycle-length artefact — but
the amplitude error itself CHANGES across the window in four trials
(Mefloquine −2.61, OZ439 −2.34, KAE609 +2.87, Ferroquine +3.05), in both
directions, against 0.65 expected at |t| > 2.

### What this does and does not license

**Established:** entry 85's oscillation amplitude is heterogeneous across
trials at p = 4e−5, with a between-trial sd of 14%, and in some trials it
drifts across the window too. That is real lack of fit that a single shared
start spread cannot represent.

**Not established:** that the start spread is the cause. The mean–sd
coupling is ruled out as the mechanism by MMV048_PIB against MMV048_PartB.
A per-trial start spread is the cheapest well-posed candidate and nests
entry 85 at sigma_s = 0, but a per-trial `cycle_length` — pooled here, and
last examined on 2026-10-04 when "the hierarchy question has no robust
evidence either way" — would also produce per-trial amplitude error, and
section 5 does not cleanly separate them.

**This changes the premise of the plan of 2026-12-14**, which was to record
the coupling and move on if the signed residuals did not implicate the
start. They do not implicate the COUPLING, but they establish a per-trial
phenomenon neither branch anticipated, so the choice goes back to Lucas.

## The (mean, spread) rung is built and validated (2026-12-15)

`start_dist` 6, in `_scripts/stan-rung/archer_fit_pooled_both_ms.stan` --
the package's `archer_fit_pooled_both.stan` with the start SPREAD made
hierarchical alongside the mean. Fitted by `_scripts/msrung-fit.R` from a
STANDALONE-compiled program, never installed, because installing would
recompile the Stan programs under the running SLURM 36113.
`_scripts/preflight-msrung.R`, `_data/preflight-msrung-2026-12-15.txt`.

**Three model-level errors the preflight caught, none of which would have
shown up until a job died:** the data block declared
`int<lower=0, upper=5> start_dist`, so 6 was rejected outright; a
transformed-data check allowed `grp_start` to differ from `grp_init` only
for `start_dist` 5; and rstan rejects post-hoc functions on a stanfit built
with `warmup = 0`, which is why the project's own handle idiom uses
`iter = 2, warmup = 1, algorithm = "Fixed_param"`.

### What it validates

| check | result |
|---|---|
| data list vs entry 85's | differs in exactly 4 fields: `start_dist` and the three spread priors |
| free parameters | 210 → **224**, +14 = `eta_start_s` + `sigma_start_s` + `z_start_s`[13] − `start_beta` |
| band round-trip, entry 85 (a,b) → (m,s) → p → (a,b) | max error **6.7e−16** in a, **1.8e−15** in b |
| band position p across the 13 trials | **0.5764 to 0.6092**, strictly inside (0, 1) |
| Stan's transform vs the same arithmetic in R | max **1.8e−15** on `start_a`, `start_b`, `start_sd_h`, `start_mean_h` |
| `log_prob` at that point | finite; gradient vs central differences, worst relative error **3.0e−6** |
| one-level `grp_start` | `sigma_start_s` and `z_start_s` zero-sized, **196 free parameters** — entry 83's count |

**The round-trip is the important one.** It is the algebraic statement that
`sigma_start_s` = 0 reproduces entry 85: every trial's fitted (a, b) maps to
a band position strictly inside (0, 1), in a range of 0.033, so a single
`eta_start_s` recovers entry 85's start to the precision of that range.
`start_sd_h` comes back as 2.640 to 5.188 h against entry 85's 2.634 to
5.182. The rung is a one-parameter extension, not a different model, and
`sigma_start_s` is the estimand.

### The decision rules, pre-registered 2026-12-15 before any fold runs

Two comparisons, each against its own parsimony default, both on the summed
PAIRED held-out log predictive density over the 894 observations of the 22
discriminating cohorts under the FOUR-FOLD whole-cohort mask, with the
standard error of that paired difference:

> **Keep entry 78 unless entry 85 beats it by more than 2 se.**
> **Keep entry 85 unless the rung beats it by more than 2 se.**

Entry 78 is the default against entry 85 (196 parameters against 210) and
entry 85 against the rung (210 against 224); the finer model has to earn
itself on prediction for a cohort it has never seen. Folds failing max
R-hat < 1.05 are dropped before the statistic is computed, and 2 or more
failures of 4 for any model makes that model's comparison unusable — fix
the sampling, do not swap the statistic. The 5 single-cohort cohorts are
excluded, as before. **No multiplicity correction**: the two comparisons
answer different questions and each has its own default, so neither borrows
evidence from the other. PSIS-LOO does not enter either one.
