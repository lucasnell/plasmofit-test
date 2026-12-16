# The recovery test: what it is called and where everything lives

Written 2026-12-07 so someone picking this up can find the pieces without
reading the transcript. It is a MAP, not a results document: the results
are in `claude/findings.md` at the sections named below.

## The name

The whole thing is **the recovery test**. It has two arms, which fit the
SAME simulated datasets and differ only in the method applied:

| arm | what it runs | where |
|---|---|---|
| **cheap arm** | the CURRENT methods -- Wockner et al.'s sine-wave fit and a peak-to-peak detector | login node, minutes |
| **expensive arm** | OUR model, entry 78's configuration | SLURM, ~5 h per replicate |

The expensive arm has two sub-arms, selected by `RECOV_ARM`:

| sub-arm | design |
|---|---|
| `main` | 2 truths (38.8 and 41.4 h) x 8 replicates, generator mesh = fit mesh = `n_c` 768 |
| `mesh` | 1 truth (41.4 h) x 6 replicates, generated at `n_c` **450 and 1009** and still FITTED at 768 |

`mesh` exists because `main` matches the generator's mesh to the fit's,
which hands our model a correct structural assumption the sine-wave is not
given, and assumes away the one setting known to move the answer.

## Scripts in `plasmofit-test`, in dependency order

| file | role |
|---|---|
| `_scripts/simgen-pak.R` | **the generator engine.** Pak et al.'s within-host structure (explicit merozoites, red-cell pool, resource limitation) with Kriek/Archer sequestration, integrated by RK4. `pak_simulate()`, `pak_f_for_G()`, `pak_p_for_G()`, `pak_q_vals()`, `pak_realised_pmr()`. Predates the recovery test (2026-12-03) and is shared with `_scripts/pmr-formula-gap.R` and `_scripts/simstudy-grid-scan.R` |
| `_scripts/simstudy-methods.R` | **the current methods.** `sine_wave_fit()`, `peak_to_peak()`, `pmr_loglinear()`, `pmr_observed()`. Also predates the recovery test |
| `_scripts/recovery-gen.R` | **the shared design and generator wrapper.** Sourced by BOTH arms, so they see byte-identical data. Holds the truths, the inoculum, the noise scales, the 2000 fixed replicate seeds, `task_cell()` (which interleaves the varying factor) and `cell_token()` (which names the files). Fits nothing |
| `_scripts/recovery-cheap-matched.R` | **the cheap arm.** The matched replicates, a 200-replicate precision set, a 13-point truth grid, and the inversion of the sine-wave's curve |
| `_scripts/recovery-expensive.R` | **the expensive arm.** `chain`/`merge`/`check` modes matching `wockner-fit.R`, so `wockner-fit-pinned.sh` runs it. `RECOV_ARM`, `RECOV_PRIOR`, `RECOV_INIT`, `RECOV_NREP` |
| `_scripts/wockner-fit-pinned.sh` | **the SLURM driver.** Generic since 2026-12-06: `WOCKFIT_SCRIPT` points it at another driver with the same chain/merge contract |
| `_scripts/read-recovery-expensive.R` | **the reader.** Re-runnable while the array is still going; reports the gate AND a good-mode diagnostic, and says which replicates are outstanding |

**Superseded, do not build on:** `_scripts/simstudy-cheap-arm.R`, the
ORIGINAL cheap arm. The 2026-12-04 audit retracted its headline because it
generated with the simulate function's DEFAULT inoculum, `Beta(1,1)` on
[0,13]. It also ran at generating mesh **384**, where everything from
2026-12-06 runs at **768**, so its numbers and the current ones are
DIFFERENT QUANTITIES and must not be set side by side.

Unrelated, despite similar names: `_scripts/simstudy.R`, `_scripts/simstudy2.R`
and `_scripts/unitsim*.R` are the OLDER simulation studies, built around
entry 54 with `start_dist` 0 and a pinned `b_shape`. `simstudy2.R` has
never run and is stale -- see `findings.md`, "Does freeing the start flip
the `n_c` direction?", for why its whole family does not transfer to the
current model.

## What the `plasmofit` package supplies

Only the expensive arm touches the package at all; the generator is
deliberately independent of the fitted model.

| used by | from the package |
|---|---|
| `recovery-expensive.R` | `archer_stan_data()` and `archer_fit(model = "pooled_both")` in `R/archer-fit.R`; the compiled program `plasmofit:::stanmodels[["archer_fit_pooled_both"]]`, source `inst/stan/archer_fit_pooled_both.stan` |
| `simgen-pak.R` (verification only) | `plasmofit:::make_q_vals()`, declared in `R/RcppExports.R`, which exposes the Stan function. `simgen-pak.R` REIMPLEMENTS the sequestration survival curve with the same Archer-fitted Kriek constants (`p1 = 11.3869/467.6209`, `p2 = 1`, `p3 = 18.5802`, `p4 = 0.2242`) and checks itself against the installed package's version |

Other package internals a write-up may want to cite, all in
`R/RcppExports.R`: `make_log_y_vals()` (the sequestration schedule),
`beta_starts()` and `generate_starts()` (the OLD `start_dist` 0 start,
used by the unitsim family, NOT by the recovery test).

The package commits that matter here are `f3046ab` (the `grp_t0` split,
which makes a per-series inoculum affordable) and `c7764c8` (the
`as.array()` fix for one-level groupings). Both are pushed.

## Outputs and how they are named

Cheap arm, all tracked in git:
`_data/recovery-cheap-matched-<date>.txt`, plus
`_data/recovery-cheap-{matched,precision,grid}.rds`.

Expensive arm, under `_data/recovery/`, NOT tracked (they are fits):
`fit-<token>.rds`, `data-<token>.rds`, `sum-<token>.rds`,
`chain-<token>-c<k>.rds`. The token is

    cl<truth>[-g<gen_nc>]-rep<NN>-<prior>[-init]

with the truth's decimal point written `p`. The generating mesh appears
ONLY when it differs from the fit's 768, and `-init` marks the
interior-initialised rerun, so nothing can overwrite anything else.
Examples: `cl38p8-rep01-flat`, `cl41p4-rep03-flat-init`,
`cl41p4-g450-rep02-flat-init`.

Progress: `_data/recovery-expensive-progress.txt`, one line appended by
each replicate as it finishes, tracked in git.
Reader output: `_data/read-recovery-expensive-<date>.{txt,rds}`.

## Where the results are written up

`claude/findings.md`, in reading order:

1. "The recovery test, current methods: both are biased, and the
   sine-wave's bias does NOT rescue our cycle length" -- the ORIGINAL
   cheap arm, with its retraction marked inline. Historical.
2. "The recovery test, cheap arm rebuilt: the sine-wave's bias is a wave,
   and on this generator Wockner et al.'s 38.8 h needs no explaining"
3. "The expensive arm, first read: our model recovers both truths, and the
   gate failure is an initialisation basin"

`claude/simulation-design.md` holds the generator's design decisions and
the grid-scan calibration. `claude/references.md` has Pak et al. (2024),
Greischar & Childs (2023) and Park et al. (2020) with DOIs.

## Status as of 2026-12-16, and what a write-up must NOT claim

**THE ARM NOW FITS ENTRY 85, NOT ENTRY 78, AND IT CONVERGES.**
`_scripts/recovery-expensive.R` gained two switches on 2026-12-13/14:

- `RECOV_MODEL=start1|start13` -- which model is fitted to the simulated
  data. `start1` is entry 78's and is what every run before 2026-12-13
  used; `start13` is entry 85's, the model the cohort k-fold chose. The
  token carries `-m85` so nothing can overwrite the entry-78 run.
- `RECOV_INIT=random|interior|validated` -- `validated` reads
  `_data/recovery/init-start13.rds`, built by
  `_scripts/make-init-recovery-m85.R` from the pilot's agreeing chains and
  setting ONLY the four start parameters, so `logit_cl` stays on Stan's
  random init and the quantity being recovered is untouched. `interior`
  is the 2026-12-07 attempt and **does not work**; it is kept only as a
  record.

**The entry-78 arm's failure was a boundary MODE** -- `start_a` pressed to
its lower limit of 1, settled, zero divergences, 750 log units down -- and
no init escapes a mode. `start_dist` 5 drops that bound, so entry 85 does
not have that boundary. Its pilot still lost one chain, but to the
OPPOSITE end with 970 of 1000 divergences, which is a chain falling off the
model and is what the validated init cures. Reseeded (SLURM 35931) it
passes at max R-hat 1.0345 with zero divergences, in 3.70 h against 8.32.
`_scripts/diagnose-recovery-m85.R` is the per-chain reader that separates
the two failures.

**SLURM 36113, the full 16-task entry-85 arm, got 7 of 16 done** before the
node was restarted for an OS upgrade on 2026-12-16; tasks 8 and 9 were
killed mid-flight and 10-16 cancelled. 59 chain files are on disk and the
driver skips chains already written, so resubmitting the same line resumes
rather than restarts. `TODO.md` has it.

**What a write-up must NOT claim.**

- **Entry 85 is RICHER THAN THIS GENERATOR'S TRUTH.**
  `_scripts/recovery-gen.R` gives every simulated subject the same start,
  Beta(1.0510, 3.1890) on [0, 24 h], so the true `sigma_start_m` is ZERO.
  The pilot recovers that correctly -- 0.0525 [0.0020, 0.1519], with the 13
  trial means spanning 0.26 h -- but entry 78 is correctly specified here
  and entry 85 is not, and any bias comparison between them has to say so.
- **The bias is bigger than entry 78's on the one replicate read so far**:
  +0.4745 h at the 41.4 h truth against entry 78's good-mode +0.143 h, mean
  over 7 replicates with a replicate sd of 0.205. One replicate against
  seven is not that comparison. The sine-wave is -1.618 h on the same
  datasets, so even +0.4745 h leaves entry 85 three times closer.

### The 2026-12-07 status, superseded and kept for the record

- **No recovery claim is reportable yet.** 1 of 14 finished fits passes
  the convergence gate. The rest have 2-3 chains of 8 stuck ~750 log units
  down in a near-uniform-start basin -- an initialisation failure, not a
  competing mode. Everything quoted so far is a good-mode DIAGNOSTIC.
- The `main` arm's comparison is **conditional on a correctly specified
  mesh** until the `mesh` arm reads.
- The generator gives every simulated subject the SAME noiseless
  trajectory, differing only in level and noise. Real subjects differ in
  phase. That makes the oscillation more coherent than reality and so
  helps a PERIOD estimator -- the current methods -- more than it helps
  our model. The two arms are not equally flattered and a write-up has to
  say so.
