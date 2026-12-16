# plasmofit — malaria within-host dynamics — project context

## Project

- **Code:** plasmofit
- **Full name:** Within-host dynamics of *Plasmodium falciparum* from volunteer infection studies
- **My role:** analyst / lead on the modelling
- **Question:** What is the asexual blood-stage cycle length, and how much of
  the estimate is driven by modelling assumptions rather than by the data?
- **GOAL (Lucas, 2026-11-30, after a framing error of mine).** The goal is to
  produce an analysis of this dataset that **works better than the current
  methods**, Wockner et al.'s sine-wave fit first among them. It is **not** to
  catalogue how much the answer moves between analyses. Sensitivity work is a
  diagnostic in service of that goal, never the deliverable: a result like
  "three converged models tie on elpd and span 1.85 h in cycle length" is a
  problem to be resolved, not a finding to report. Two things follow.
  **(a)** Every candidate model has to be scored against Wockner et al.'s own
  method on these data, which has never been done -- their sine-wave fit with
  a cohort-level random effect on phase gives 38.8 h (95% CI 38.3-39.2),
  shorter than all three of our converged models
  (`claude/references.md`, "Wockner et al. (2020)").
  *"which has never been done" is from 2026-11-30 and is now PARTLY STALE
  (noted 2026-12-11, after Lucas queried it). Since then:
  `_scripts/wockner-sinewave.R` implements their method and reproduces
  their Table 5; `_scripts/recovery-cheap-matched.R` and
  `_scripts/recovery-wockner-arm.R`/`-grid.R` score it on simulated data;
  and `_data/read-recovery-expensive-2026-12-08.txt` section 4 sets our
  model beside it on the same datasets. **What is still undone is a common
  predictive score on the REAL 1130 observations, and a gate-passing
  version of the simulation head-to-head** (1 of 16 expensive fits passes).
  Read the item as naming those two, not the whole comparison.*
  **(b)** "Better" needs a criterion fixed in advance. Prediction on held-out
  observations is one; recovery of a known truth in simulation is the
  stronger one, and we have the machinery for it (`_scripts/unitsim*`).

## People

| Who | Role | What they own |
|---|---|---|
| Lucas Nell (`lucasnell`, lucas@lucasnell.com) | analyst | the package, the fits, these notes |

<!-- Fill in collaborators. Greischar & Childs is cited as prior art in
claude/references.md, not as authorship. -->

## Where things live

- **Data:** `_data/wockner-cleaned.csv` — derived, already cleaned. 1130
  observations, 177 series, 13 trials. Most of `_data/` is output and is not
  committed, but **`_data/` is NOT wholesale gitignored** — 89 `.txt`, 10
  `.csv` and 2 `.json` outputs are tracked deliberately. A bare `git add -A`
  therefore sweeps in whatever else is sitting there, which is how 13 MB of
  papers got committed on 2026-12-02. Stage deliberately.
- **Source papers:** `./pdfs`, **gitignored** (`*.pdf` and `pdfs/`). Every
  file in it is identified by DOI in `claude/references.md`, which is what
  keeps the notes usable to someone who does not have the PDFs. Figure PDFs
  this project PRODUCES are exempt (`!reports/*.pdf`) and stay tracked.
- **Code, two separate git repos, both needing separate commits:**
  - `/home2/lan68/plasmofit/plasmofit` — the R/Stan package
    (`github.com/lucasnell/plasmofit`)
  - `/home2/lan68/plasmofit/plasmofit-test` — this repo, driver scripts and
    saved fits (`github.com/lucasnell/plasmofit-test`)
- **Detailed notes**, which these four files index rather than replace:
  - `claude/findings.md` — the modelling results, with every table's cells defined
  - `claude/gotchas.md` — **read before running or editing anything**
  - `claude/scripts.md` — what each script does, arm/config mechanics, `_data/` naming
  - `claude/threads.md` — **RETIRED 2026-12-03**, and unmaintained since
    2026-10-18. The long-form record is `claude/findings.md`; read that
  - `claude/references.md` — external papers that bear on the model
  - `claude/ipm-decision.md` — the age-structure design decision: chain plus
    a parameter, or an IPM, with the floor argument that settles it
  - `claude/recovery-test-map.md` — **the entry point for the recovery
    test**, which is the live work: what the arms are called, every script
    in both repos, the output-naming tokens, which older simulation
    scripts are superseded, and what a write-up must not claim yet
  - `claude/start-dist-design.md` — the proposed shared, one-sided starting
    age distribution: what the inoculum pins, what it does not, and the
    open decisions

## How this project works

> **ALWAYS USE THE PINNED LAYOUT for any Stan sampling** — production fits,
> simulation studies, reseeds, probes. Each chain is its own process pinned
> with `taskset` to 4 physical cores of one L3 cache group (one thread per
> core, hyperthread siblings idle), as `_scripts/wockner-fit-pinned.sh` and
> `_scripts/simstudy-pinned.sh` do. **Never pack single-threaded chains one
> per core, and never run several chains unpinned in one process.** Packed
> single-threaded `n_c` 384 chains ran at ~260 ms per gradient in the
> simulation study against 28 ms pinned, turning ~1.5 h chains into 13 h
> (`claude/findings.md`, "Where the simulation study's time goes"); unpinned
> production ran at 83 ms. A throughput-per-core argument from a quiet-node
> benchmark is what led to the packed layout; it does not hold under load.
> (Lucas, 2026-10-18.)

- **Cluster, SLURM.** R is at `/programs/R-4.6.1/bin/Rscript`; the user library
  is only on the login-shell path, so run `bash -lc 'Rscript ...'` or the full
  path. Jobs are array scripts in `_scripts/*.sh`, output to `_data/`.
- **The 2026-12-03 suspension of the half-node rule EXPIRED on 2026-12-10
  and the rule is back in full force.** (It read: "The half-node rule below
  does not apply until then: use whatever the node has. It returns in full
  on 10 December, so any array submitted before that and still running
  afterwards should be throttled back.") Nothing of ours is running as of
  2026-12-11. The three earlier one-off exceptions
  (2026-10-15, 2026-10-29, 2026-12-02, all expired) are superseded by this
  blanket one. **The rule still binds on other people's work**: check
  `squeue` before taking the whole node, and shrink if someone else queues.
- **Never take more than half the node.** `cbsugreischar` is a single shared
  node: **256 CPUs and 1,031,340 MB**, so the budget is **128 CPUs and 515,670
  MB**. It is shared with other people's work — at the time of writing 250 of
  the 256 CPUs and 800 G were allocated to someone else — and the rule is
  about our own footprint, not about what happens to be free.
  **If a job, or our jobs taken together, would exceed either half, throttle
  the array**: write `#SBATCH --array=1-N%M`, where `N` is the number of
  array tasks and `M` is how many may run at once:

  ```
  M = floor( min( 128 / cpus-per-task , 515670 / mem-per-task-in-MiB ) )
  ```

  `%M` caps **simultaneously running** tasks, not the total, so all `N` still
  run — just fewer at a time. `M` for the profiles this project uses. The last two
  are the PINNED layout: each chain takes 4 physical cores, which SLURM
  counts as 8 CPUs, so 8 chains is 64 CPUs and only two tasks fit the
  budget, while **4 chains is 32 CPUs and four tasks fit** -- adopted for
  the k-fold fits on 2026-12-15 (Lucas), with the gate unchanged and any
  fold that fails it re-run at eight chains:

  | `--cpus-per-task` | `--mem` | CPU cap | memory cap | **M** |
  |---|---|---|---|---|
  | 1 | 8G | 128 | 62 | **62** |
  | 1 | 16G | 128 | 31 | **31** |
  | 4 | 16G | 32 | 31 | **31** |
  | 4 | 24G | 32 | 20 | **20** |
  | 4 | 48G | 32 | 10 | **10** |
  | 40 | 32G | 3 | 15 | **3** |
  | 32 | 64G | 4 | 7 | **4** |
  | 64 | 64G | 2 | 7 | **2** |

  *A FIFTH exception (Lucas, 2026-12-10): "I give approval to run all 3
  jobs at once", scoped to **SLURM 35767 only** -- entries 83, 84 and 85,
  3 x 64 = 192 CPUs and 196,608 MB, 75% of the node on CPUs and 19% on
  memory. **ENDED 2026-12-10 when 35767 finished; the half-node rule is
  back in full force.** It ENDS when 35767 does. `sinfo` showed the node 0/256 allocated
  and `squeue` empty when it was taken; if someone else queues while these
  run, shrink our footprint rather than waiting to be asked. The half-node
  rule applies to everything else.*

  *A temporary 75% exception for the simulation study (2026-10-15) ended
  with the study on 2026-10-20. A second, for the single-unit fixed-pin
  grid (Lucas, 2026-10-29; SLURM 32439), ended with that job on
  2026-10-31. A third, granted "this one time" (Lucas, 2026-12-02) so the
  pooled-cycle-length array SLURM 35535 could run two tasks at once
  alongside the reseed SLURM 35534: 3 x 64 = 192 CPUs, 75% of the node.
  It ENDED 2026-12-02 when 35535 and 35534 both finished. A fourth
  (Lucas, 2026-12-03), scoped to **jobs 75 and 76 only**, so they can run
  alongside 73 and 74: 4 x 64 = 256 CPUs, the WHOLE node. It ends when
  SLURM 35545 does. Nobody else was on the node when it was taken
  (`sinfo` showed 128 allocated, all ours, and 128 idle); if that changes
  while these run, shrink our footprint rather than waiting to be asked. The half-node rule applies to everything else,
  and returns in full afterwards.*

  No script in `_scripts/` currently needs a throttle — the largest array is
  `wockner-schedule-sim-batch.sh` at 16 tasks × 4 CPUs × 16G = 64 CPUs and
  262,144 MB, half the budget on memory and half on CPUs. **But the rule binds
  on the aggregate of everything of ours running at once**, so check `squeue
  -u lan68` before submitting a second array: that script plus a 14-task 16G
  array would come to 504,832 MB, inside the limit by 2%.
  Re-derive the node figures with `sinfo -N -o "%N %c %m"` rather than trusting
  these if anything looks off. **Disk is not a node resource here** — `/home2`
  is shared Lustre (755 T, 201 T free) and `--array` throttling does not
  govern it; `_data/` is 5.2 GB and is the thing to watch.
- **Run fits with `_scripts/wockner-fit-pinned.sh`** (adopted 2026-10-13).
  It runs each chain as its own process pinned to one whole L3 cache group
  (4 physical cores, 4 threads) and merges them; same configs, outputs, and
  names as `wockner-fit.R` run directly. It refit entry 43 in 3.2 h against
  38.5 h. Each fit takes 40 CPUs, so **at most 3 at once** (`--array=...%3`).
  `PIN_PLAN="cfg:seed ..."` runs several (config, seed) pairs as one array.
  The node is 128 physical cores with two hardware threads each; a chain
  that shares an L3 group with another busy chain runs at half speed, and
  the thread count follows the CPUs a process may use, not any setting.
- **Never edit a script while a job is reading it.** This has already produced
  one silently invalid result (group factor levels reordered mid-run). Check
  `squeue` first.
- **Convergence gate is max R-hat < 1.05.** A run that fails it is not a
  posterior and is not reported, even when most chains agree. Check `lp__` per
  chain before diagnosing: one stuck chain and a general failure want
  different fixes.
- **Every table of numbers must say what is in its cells.** A number here is
  never self-describing: `8.89` could be a posterior mean, a median, one
  group's value or a mean over groups, and `−40%` could be relative to a
  truth, to another arm, or to a prior. State it once, immediately above the
  table, covering as applicable: **what the number is** (posterior mean,
  median, mean over groups, sum, difference, ratio); **its units** (hours,
  log10 units, percent of what); **what it is relative to**, and which
  direction is better or less biased; **what it is aggregated over** (groups,
  trials, replicates, draws) and how many; and **whether it is paired**, since
  paired and unpaired numbers of the same quantity differ here by more than
  the effects being measured. The column header is not enough — it names the
  quantity but not how it was computed, and the whole value of these notes is
  that a number can be re-derived a month later. The same applies to a number
  quoted in prose: write "posterior mean over 14 `grp_init` groups", not "the
  estimate", and name the script and saved output it came from. Purely
  descriptive tables — the script list, the `_data/` naming key — are exempt,
  since their cells are prose.
- **Grouping structure**, which governs almost every design decision:
  `grp_init` = trial × inoculum size (14 units), `grp_R` = `grp_cl` = trial
  (13), `grp_sd` = trial × cohort (27). **Within one `grp_init` unit every
  series shares every parameter**, so a unit is one trajectory with its
  observations as replicates.
- **Observations start at 72 h (1.6 cycles) and run to 216 h (4.8 cycles)**,
  4–8 per series. Nothing is observed in the first one and a half cycles,
  which is why any t = 0 quantity is backward extrapolation.
- **Masks use `rank(time)`, never `arrange()`.** Reordering rows changes the
  group factor levels `archer_stan_data()` derives and silently invalidates
  comparison against every earlier fit.
- Package changes need `rm src/*.o src/*.so` and `--preclean`, then
  **verify the installed binary**, not the source.

## Decisions that are settled

- **2026-09-24 — The `normal(1, 0.25)` prior on `log10_total0` is
  misspecified; it is relaxed to sd 1.** Relaxing gains 102.6 elpd (se 10.7;
  the inoculum-anchored prior gains 104.7, se 12.8) and moves `R` into the range burst size implies. Corollary: **`R` is not
  identified by these data**, and the inoculum anchor adds nothing over simply
  widening the prior.
- **2026-10-01 — `b_shape` is fixed rather than estimated.** Fixing beats
  estimating by +28 to +36 elpd at every rung, 10–12 standard errors. The case
  does not rest on the biology.
- **2026-10-02 — It is pinned at 400.** The ladder plateaus there and
  `cycle_length` is flat from 250 upward. **Any cycle-length number is
  conditional on this pin and must be reported with the ladder.** *That
  ladder was run at `n_c` = 96. At `n_c` = 384 (2026-10-13) pins from 50 up
  have not converged at default settings, free `b_shape` sits at 12.2, and a
  pin of 15 ties free on elpd; see `claude/findings.md`. On SIMULATED data
  (2026-10-20), fixed `b_shape` at fit `n_c` 384 fails the gate in
  24 of 25 fits even at the true value, so the failure is the model's, not
  the real data's.*
- **2026-10-04 — The hierarchy question has no robust evidence either way.**
  Design A is mask-dependent (−3.27 at the last third, −0.04 at the last
  quarter) and the horizon ladder is flat once a non-converged fit is
  reseeded. An earlier claim that the hierarchy earns its keep is withdrawn.
- **2026-10-06 — `b_shape` is the nuisance whose estimation carries the
  simulated cycle-length bias.** Pinning it at the truth removes −0.92 h of
  +1.97 h; widening its prior removes −0.51 h; `sd_iRBC` and `log10_total0`
  remove none. Of the five nuisances only `b_shape` moves `cycle_length`.
- **2026-10-06 — `n_c` is a biological assumption, not just a numerical
  setting, and 96 is wrong.** It predicts 68.6 elpd worse than 192 (se 9.7)
  and 71.8 worse than 384 (se 13.2). The effect
  is structural, not arithmetic: `max_rel_diff` is 8e−13 at 96 and *grows*
  with `n_c`, so better arithmetic cannot be the cause.
- **2026-10-07 — The observable period is not the `cycle_length` parameter.**
  Sequestration begins at a fixed 18.58 h of a ~45 h cycle, so only ~40% of
  the cycle is visible; convolving that one-sided window with a broadening,
  right-skewed age distribution shifts the apparent period. At `n_c` = 96 the
  observable period runs ~0.75 h short of the parameter. **`n_c` sets both the
  numerical mesh and the desynchronisation rate, and the model has no separate
  parameter for the rate.**

- **2026-10-08 — The √ decay law is not established, only unbeaten.** The
  decay-law test (SLURM 29684) could not distinguish synchrony decaying as
  √(cycles) from a component linear in cycles: at the pre-registered sigma =
  0.033 a linear component buys at most +0.396 and typically +0.0000
  log-likelihood units over 1130 observations. **An IPM therefore cannot be
  justified by appeal to the decay law**, and a 1-D Gaussian-kernel IPM would
  reproduce √ by construction. A by-product of the same job: model A is a
  priors-free likelihood profile over `n_c`, and 192 beats 96 in **14 of 14**
  units by **+72.4** summed log-likelihood units, so **`n_c` = 96 being wrong
  is not a prior artefact**.

- **2026-10-09 — The data constrain the TOTAL stage spread, not how it splits
  between initial synchrony and accumulated desynchronisation.** Across rungs
  where the accumulated spread varies 2.0x (chain) and 4.4x (gamma IPM), the
  total spread at the last observation varies by only 12.7% and 23.8%;
  `b_shape` falls monotonically as the rung rises in **14 of 14 units**
  (Spearman −1.00). This explains the whole age-structure thread: why the
  decay law was not learnable, why the `n_c` profile saturates, and why
  `b_shape` is unidentified. At the best rungs the split is ~0.11 cycles
  initial against 0.05–0.08 accumulated, so **the desynchronisation is mostly
  inherited from t = 0, not acquired during the window.**
- **2026-10-09 — Do not build the IPM.** Both profiles SATURATE: the data put
  an upper bound on dispersion and no lower bound, so an IPM would return
  `sigma_d` against zero — a boundary estimate, not a rate. The cost argument
  never applied: the convolution that was supposed to supply it is 5x SLOWER
  than the production series, and was removed from the package again on
  2026-10-09. Non-uniform stage rates do not help either,
  since they can only ADD dispersion above the Erlang floor and the data want
  less, not more.
- **2026-10-09 — `cycle_length` is stable once `n_c` >= 384**, spanning 40.93
  to 41.15 h across the 2-log-likelihood interval of the ML profile. The 3.20 h
  span of the original ladder came from `n_c` = 96 and 192, now known wrong.
  The first converged production fit (`n_c` = 192, `b_shape` 400, SLURM 30525)
  gives **41.20 h**, mean over 13 trials, with 5.8% divergences. **The second
  rung (`n_c` = 384) has failed twice** — 29635 and the reseed 30829, the
  second with all four chains apart (`lp__` spread 169.8, max R-hat 7.74) —
  so the ladder is not closed and no cycle length is final. The `b_shape`
  ladder at 384 (2026-10-13, partial) converged only at pin 15 (41.34 h)
  and free (41.82 h); four further runs of pin 15 failed the gate
  (2026-10-14): two through second regions ~3 h away in the MMV048 trials,
  one marginally (1.050), one through a chain at lower density. Neither
  number is final.
- **2026-12-03 — `log10_total0` is indexed by its own grouping, `grp_t0`,
  not by `grp_init`.** They answer different questions: `grp_init` says whose
  STARTING AGE DISTRIBUTION a series uses, `grp_t0` whose INOCULUM SIZE.
  `log10_total0` is a pure multiplicative scale on the trajectory (the chain
  is linear; measured departure from exact proportionality 6.7e-16), so it is
  applied per observation AFTER the deduplicated trajectory and no longer
  enters the trajectory combo key. `archer_stan_data()` defaults `grp_t0` to
  the `grp_init` column, so every earlier data list and fit is unchanged --
  verified to 9.3e-10 on log_prob and every gradient component. Package
  `f3046ab`; `_scripts/grp-t0-validate.R`. *A saved `wock-data-*.rds` from
  before this date used to need patching by hand with
  `d$n_grp_t0 <- d$n_grp_init; d$grp_t0 <- d$grp_init`. **No longer**:
  since 2026-12-08 `archer_fit()` back-fills `grp_t0` and `grp_start` for
  any list that lacks them. Lists older than `hold_out` or `sd_iRBC_fixed`
  are still not loadable.*
- **2026-12-08 — `grp_start` is the grouping that shares one STARTING AGE
  DISTRIBUTION, split from `grp_init` the way `grp_t0` was.** It defaults to
  the `grp_init` column and joins the trajectory combo key; on entry 78's
  data the 3- and 4-column keys give identical per-series ids, so no earlier
  fit changes. Only `start_dist = 5` may make it finer -- every other
  windowed start indexes a per-group quantity by `grp_init`, and the model
  rejects a mismatch element-wise. Unlike `grp_t0` it is NOT free: the start
  enters the trajectory, so trial x cohort takes the distinct-trajectory
  count from 14 to 27. **A ONE-LEVEL `grp_start` makes `start_dist = 5`
  POOLED**, with `sigma_start_m` and `z_start_m` zero-sized -- the control
  rung, same dof and same trajectory count as `start_dist = 1`.
- **2026-12-08 — `start_alpha`'s lower bound of 1 is a modelling choice, not
  biology.** Beta(a, b) is U-shaped only when BOTH shapes are below 1, so
  `start_beta >= 1` is the whole biological requirement; a < 1 with b >= 1
  is a strictly decreasing density. The bound caps sd/mean rather than
  bounding the mean, so under it a cohort can shift later freely but not
  earlier. `start_dist = 5` drops it. **`windowed_beta_starts()` had to be
  fixed first**: it integrates the raw density by 5-point Gauss-Legendre and
  below a = 1 was 2.2% light in compartment 1 at a = 0.7 and 23.6% at
  a = 0.3; the first cell is now integrated after substituting
  x = u^(1/a). `windowed_beta_starts_below()` and `_phase()` are NOT fixed
  and still require a >= 1.
- **2026-12-01 — There is no post-inoculation developmental delay, and the
  delay models are not the way forward** (Lucas, after a collaborator). No
  evidence supports development pausing after injection, which matches the
  literature search of 2026-11-21 (`claude/references.md`). Entries 59, 61
  and 62 (`start_dist` 1 plus a per-unit `delay`) are therefore **diagnostics
  about the sampler, not candidate models**, and 61's 39.97 h is not a
  candidate estimate. What remains from that thread is the finding that the
  13 h ring-only window cannot fit these data. **The move is to widen the
  window**, with the whole inoculum still CIRCULATING at t = 0 — which every
  `start_dist >= 1` start does by construction. Entries 64-68 are that
  ladder (13, 18, 24, 27, 34 h); see "The window-width ladder" in
  `claude/findings.md` for why `start_shape_cap` has to move with the window.

## Working notes

- Current status: `PROJECT_INDEX.md`
- Live work: `TODO.md`
- Last session: `handoff.md`
