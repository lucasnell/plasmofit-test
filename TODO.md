# plasmofit — malaria within-host dynamics — to do

**Key dates**

- No external deadline recorded. Add submission or meeting dates here.

<!-- Long-form reasoning for each item lives in claude/threads.md, numbered to
match where a thread exists. This file is the actionable layer. -->

## READ FIRST AFTER THE 2026-12-16 OS UPGRADE

The node restarted at 10:00 on 2026-12-16 for an OS upgrade. `/home2` and
`/home` are Lustre and survived it; `/tmp` and every process on the node did
not.

**What was lost.** SLURM 36113 tasks 8 and 9 were killed mid-flight (task 8
had 3 of 8 chains written, task 9 none); tasks 10-16 were cancelled at
09:03 so they would not start and die twenty minutes old. The tmux session
and its scrollback are gone -- no `tmux-resurrect` or `tmux-continuum` is
configured, so there is nothing to restore.

**What survived.** Everything on disk: the repo and its commits, all 59
`_data/recovery/chain-*vinit-m85-*.rds` files, the 7 merged fits of tasks
1-7, and the notes.

- [ ] **VERIFY THE COMPILED BINARIES BEFORE RESUBMITTING ANYTHING.** An OS
      upgrade can change glibc and the toolchain, and every Stan program
      here is compiled C++: the INSTALLED `plasmofit` models, and the two
      standalone objects `_data/stanmodel-pooled_both-ms.rds` and
      `_data/stanmodel-pooled_both-yhat.rds`, which carry their DSO as
      saved bytes. A binary that no longer matches its runtime can fail
      loudly or, worse, quietly. The project's standing rule is to verify
      the INSTALLED binary rather than the source (`claude/gotchas.md`).

          Rscript --vanilla _scripts/preflight-msrung.R

      exercises both -- the package model and the standalone one -- and
      checks `log_prob` and the gradient against finite differences, so a
      miscompile shows up as a number rather than a crash. It recompiles
      the standalone model in-session, so it also tells you whether the
      toolchain still works. If it fails, reinstall the package with
      `rm src/*.o src/*.so` and `--preclean` before anything else.
- [ ] **RESUBMIT THE RECOVERY ARM.** The same line; the driver skips chains
      already on disk, so tasks 1-7 re-merge in seconds and task 8 resumes
      needing 5 chains, not 8.

          sbatch --array=1-16%2 --cpus-per-task=64 --mem=64G \
            --export=ALL,WOCKFIT_CHAINS=8,WOCKFIT_SCRIPT=_scripts/recovery-expensive.R,RECOV_MODEL=start13,RECOV_INIT=validated \
            _scripts/wockner-fit-pinned.sh

      Before 10:00 it had run 7 of 16 in 19 h; expect ~20 h for the rest.
- [ ] **11 COMMITS ARE UNPUSHED** as of 2026-12-16 09:0x. They are safe on
      Lustre, so this is tidiness rather than risk -- but ask Lucas before
      pushing.

## Running now

**Nothing, after 10:00 on 2026-12-16.** At 09:20 SLURM 36113 tasks 8 and 9
were still running and were killed by the restart; tasks 10-16 were
cancelled at 09:03 so none would start and die twenty minutes old. Tasks
1-7 COMPLETED and their fits are on disk. See the post-upgrade checklist at
the top of this file.

## SUBMITTED AND INTERRUPTED: SLURM 36113, the entry-85 recovery arm

`--array=1-16%2 --cpus-per-task=64 --mem=64G` with `RECOV_MODEL=start13,
RECOV_INIT=validated`, submitted 2026-12-15 10:11. Seven of sixteen tasks
finished in the 19 h before the restart, at 4:13 to 10:26 each (task 2 took
0:56 because it reused the pilot's chains). 59 chain files are on disk;
task 8 had 3 of its 8 written, task 9 none. **The driver skips chains that
already exist**, so the same sbatch line resumes rather than restarts.

## THE RESEEDED PILOT PASSES -- submit the full arm

SLURM 35931 finished 2026-12-14: **max R-hat 1.0345, 0 divergences, `lp__`
spread 1.39 over 8 chains**, in 3.70 h against the random-init run's 8.32.
`cycle_length` 41.8745 [41.347, 42.380], bias **+0.4745 h**, interval
covers the truth. `claude/findings.md`, "The reseeded pilot PASSES".

- [ ] **SUBMIT THE FULL 16-TASK ARM.** `--array=1-16%2` is 2 x 64 = 128
      CPUs, the half-node budget; about 16 x 4 h / 2 = ~32 h wall.

          sbatch --array=1-16%2 --cpus-per-task=64 --mem=64G \
            --export=ALL,WOCKFIT_CHAINS=8,WOCKFIT_SCRIPT=_scripts/recovery-expensive.R,RECOV_MODEL=start13,RECOV_INIT=validated \
            _scripts/wockner-fit-pinned.sh

      Then `_scripts/read-recovery-expensive.R`. **Watch the bias**:
      +0.4745 h on this replicate against entry 78's +0.143 h over 7
      (replicate sd 0.205). If that holds over 8 replicates at each truth,
      entry 85 is MORE biased than entry 78 on this generator -- which is
      the generator entry 85 is over-specified for, since the true
      `sigma_start_m` is 0. The sine-wave is -1.618 h for scale.

## SUPERSEDED: SLURM 35931, task 2, submitted 2026-12-14. The entry-85 recovery pilot
RESEEDED with a validated init (`RECOV_INIT=validated`,
`RECOV_MODEL=start13`), token `cl41p4-rep01-flat-vinit-m85`. 64 CPUs, the
node was 0/256 allocated. Expect ~8 h. Confirmed at launch: the log reads
`init validated, model start13`.

**It passes if 8 of 8 chains are inside the gate with no divergence-ridden
outlier. It is FALSIFIED if a chain still runs to the high-mean end** --
that would make the 23.5 h excursion a feature of this posterior rather
than of where the sampler was put down, and the arm would need a different
answer.

## DONE 2026-12-13/14: the sd_start_m sensitivity PASSES

SLURM 35887, entry 106. `_scripts/read-sdstartm.R`,
`_data/read-sdstartm-2026-12-14.txt`; `claude/findings.md`, "Entry 85's
start location is NOT prior-driven". Both fits pass the gate.

Doubling the prior sd on the start location (1 -> 2, a 95% prior interval
of 1.08-16.87 h widening to 0.16-22.65 h) moves the **overall mean start by
0.071 h** and **`cycle_length` by 0.003 h**. The 13 trial means shift by a
mean absolute 0.012 h, largest 0.029 h. elpd moves +0.90 (se 0.51), 1.8 se.
**The location is the data's, not the prior's**, and entry 85's start
numbers need no caveat attached.

## DONE 2026-12-13/14: the entry-85 pilot, and what it showed

SLURM 35888 task 2. **FAILS the gate** at max R-hat 10.612, 970 divergences
of 8000, `lp__` spread 242.5 -- but the per-chain picture is the opposite
of entry 78's. `_scripts/diagnose-recovery-m85.R`,
`_data/diagnose-recovery-m85-2026-12-14.txt`.

- **7 of 8 chains agree to 1.1 `lp__` units with ZERO divergences**, at
  `cycle_length` 41.858-41.884 and `start_a` 1.17 against a truth of 1.051.
- The eighth is 242.5 units down at a mean starting age of **23.5 h on a
  24 h window**, with 970 of 1000 divergences.
- **`start_dist` 5 removed the boundary mode**: no chain went near
  `start_a` = 1, which is where entry 78's two off chains sit, settled and
  divergence-free. That was the thing the pilot was for.
- **Entry 85 does not invent structure the generator lacks**:
  `sigma_start_m` 0.0525 [0.0020, 0.1519] against a TRUTH of 0, with the 13
  trial means spanning 7.08-7.34 h.
- **Watch the bias.** Good-mode `cycle_length` 41.872, bias **+0.472 h**
  against entry 78's +0.143 h (mean over 7 replicates, replicate sd 0.205).
  One replicate, one mode, and entry 85 is richer than this generator's
  truth. For scale the sine-wave is -1.618 h on the same datasets, so even
  +0.472 h leaves entry 85 three times closer.

- [ ] **IF THE RESEED PASSES, submit the full 16-task arm** with
      `RECOV_MODEL=start13,RECOV_INIT=validated`, `--array=1-16%2`
      (2 x 64 = 128 CPUs, the half-node budget). Then read it with
      `_scripts/read-recovery-expensive.R` against the sine-wave's own
      numbers on the same datasets.
- [ ] **IF IT DOES NOT**, the next option is regenerating with a known
      per-trial start spread so entry 85 is correctly specified -- a larger
      job, and it breaks the pairing with the cheap arm's 200-replicate
      precision set. Do not reach for a third init variation.

## SETTLED 2026-12-13: ENTRY 85 IS THE MODEL

SLURM 35792 finished 2026-12-13, all ten fits COMPLETED, **10 of 10 pass
the gate with zero divergences**. `_scripts/read-kfold-cohort.R`,
`_data/read-kfold-cohort-2026-12-13.txt`, pointwise values in
`_data/kfold-cohort-pointwise-2026-12-13.rds`; `claude/findings.md`, "The
cohort-level k-fold: ENTRY 85 IS KEPT, and PSIS-LOO had the sign wrong".

**The pre-registered statistic**, summed paired held-out log predictive
density over the 894 observations of the 22 discriminating cohorts, entry
84 minus entry 85, se of the paired difference:

    84 - 85 = -30.81 (se 14.78), 2.1 se   -- entry 84 LOSES

against **+18.24 (se 8.02) from leave-one-observation-out. The sign
reverses**, which is exactly the artefact the test was built to remove.
Under the rule fixed on 2026-12-11, entry 84 does not beat entry 85 by more
than 2 se, so:

> **The start location varies by TRIAL (13 groups), not by trial x cohort.
> `cycle_length` 41.954 h, 95% interval 41.562-42.280.**

`kfa` (entries 96-105) is NOT run -- the rule runs it only if `kfc` lands
inside 2 se, and it is at 2.1.

**The sensitivity is stark and is recorded, not acted on.** Mefloquine's
three cohorts contribute -53.50 of the -30.81, and without that trial the
sign flips to +22.69 (se 10.18). Two things stop that being a
one-outlier result: the contribution is spread over all three Mefloquine
cohorts (-27.16, -16.90, -9.44), each held out in a different fold; and the
mechanism is the one under test, since Mefloquine's cohorts sit at 1.03 to
1.76 h, the earliest and tightest in the data, where trial-level pooling is
worth most. OZ439 runs the other way for the same reason -- its cohorts
span 3.68 h, so pooling mis-predicts and entry 84 gains +16.41.

- [ ] **THE MODEL THIS POINTS AT, and it is new work.** Each rung wins
      where its own assumption holds. What neither implements is a
      within-trial cohort spread that VARIES BY TRIAL -- tight for
      Mefloquine, loose for OZ439. That is a different model and needs its
      own pre-registered test; it is not a re-reading of SLURM 35792.
      Weigh it against the cost: entry 85 is the model now, and this would
      reopen the question the k-fold just closed.
- [ ] **SCORE WOCKNER ET AL. ON THE REAL DATA.** Now the headline
      comparison. Entry 85 gives 41.954 h [41.562, 42.280] against their
      38.8 h [38.3, 39.2], non-overlapping. See the item below for what
      already exists and what does not.
- [ ] **The `sd_start_m` sensitivity, now on entry 85.**
      `mu_start_m ~ normal(logit(0.25), 1)` is in every `start_dist` 5
      fit; it does not touch the 83 -> 85 -> 84 contrasts, which share it,
      but it does touch the absolute location entry 85 reports.
- [x] ~~Submit `kfc`~~ -- SLURM 35792, done.
- [x] ~~Read it and apply the rule~~ -- done, verdict above.

## The cohort-level k-fold for entries 84 and 85

## The cohort-level k-fold for entries 84 and 85

Built and preflighted 2026-12-11, `kfc` submitted as SLURM 35792. **This is the test that
settles 84 against 85**, and the reason the +18.24 elpd does not: see the
item below and `claude/findings.md`, "Why the +18.24 of 84 over 85 is not
enough to choose between them".

    bash _scripts/submit-kfold-cohort.sh kfc     # entries 86-95,  ~32 h wall
    bash _scripts/submit-kfold-cohort.sh kfa     # entries 96-105, ~32 h wall
    bash _scripts/submit-kfold-cohort.sh both    # kfa queued behind kfc

Each submits `--array=<range>%2 --cpus-per-task=64 --mem=64G
--export=ALL,WOCKFIT_CHAINS=8,WOCKFIT_SEED=20261209,WOCKFIT_SUFFIX=-pinned-s20261209`.
**`%2` is exactly the half-node budget** (2 x 64 = 128 CPUs); the 3-at-once
exception ended with SLURM 35767 and raising it needs a fresh one.

**The design, fixed before anything runs.** 5 folds over the 27 trial x
cohort groups, every cohort held out exactly once, **no trial losing two
cohorts in one fold** so entry 85 always keeps a trial-mate of whatever it
has to predict (`_scripts/kfold-cohort-folds.R`,
`_data/kfold-cohort-folds-2026-12-11.txt`). Folds hold 198 to 244 of the
1130 observations. Two masks, both specified now so neither can be chosen
after seeing an answer:

| mask | entries | what is held out | the question | the cost |
|---|---|---|---|---|
| `kfc` | 86-95 | every observation of the cohort | predict a cohort never seen | each held-out series' `log10_total0` comes from its hierarchy, which widens the predictive for both models and costs power |
| `kfa` | 96-105 | the same, minus the EARLIEST point of each series | predict a new cohort's trajectory given one reading | more power; one early point leaks a little phase |

**Five cohorts cannot discriminate** -- DSMOZ_2, KAE609, ACT451840,
MMV048_PIB and Ferroquine are their trial's only cohort, so holding one out
removes the whole trial and both models fall back on the hyperprior. The
headline is the 22 cohorts in multi-cohort trials, 894 observations; the
other 236 are reported beside them. `_scripts/read-kfold-cohort.R` makes
that split and applies the gate per fold, excluding any fold that fails it.

**Preflighted** (`_scripts/preflight-kfold-cohort.R`,
`_data/preflight-kfold-cohort-2026-12-11.txt`), all against the driver in
the new `WOCKFIT_MODE=data` rather than a copy of its code: entries 78, 83,
84 and 85 still sit at their old indices and the 20 new configs at 86-105;
the whole-cohort masks partition the 1130 exactly once; each masked data
list differs from its unmasked parent in `hold_out` and NOTHING else, so
the saved inits still fit; exactly one trial goes dark per fold and it is
the expected single-cohort one; and all 8 jittered inits give a finite
`log_prob` on masked data for both models and both masks.

**What is NOT checked, and is the thing to watch.** Nothing here samples.
With a cohort held out, entry 84's `z_start_m` for that group has no data
and is drawn from its prior, which is a funnel the sampler may or may not
handle; a fold that fails the gate is detected by the reader and dropped,
but if several fail the mask is not usable. The 2026-12-09 failure mode was
different (bad inits, now fixed and revalidated here), so this is a new
risk, not that one.

### THE DECISION RULE, PRE-REGISTERED 2026-12-11 BEFORE ANY FOLD RAN

Lucas, 2026-12-11: "submit kfc, and use your decision rule". Written here
and committed before the array was submitted, so it cannot be adjusted to
whatever comes back.

> **Keep entry 85 unless entry 84 beats it by more than 2 standard errors
> of the paired difference on the 22 DISCRIMINATING cohorts under the
> `kfc` mask.**

Spelled out, so there is nothing left to choose afterwards:

- **The statistic** is the summed paired difference in held-out log
  predictive density, entry 84 minus entry 85, over the observations of the
  22 cohorts that sit in multi-cohort trials -- 894 of the 1130, each scored
  by the fold fitted without its whole cohort -- with the standard error of
  that paired difference, `sqrt(n) * sd(difference)`. Positive favours
  entry 84. This is section 2 of `_scripts/read-kfold-cohort.R`, row
  "22 discriminating cohorts", mask `kfc`.
- **The threshold** is 2 se. At or below it, entry 85 is kept.
- **Entry 85 is the default** because it is the smaller model on every axis
  that matters: 210 free parameters against 224, 13 start groups against
  27, 13 distinct trajectories against 27, and 3.84 h against 8.81 h. The
  cohort split has to earn itself on prediction for a cohort never seen.
- **Any fold failing max R-hat < 1.05 is dropped**, by the reader, before
  the statistic is computed; the rule is then applied to what remains. If
  3 or more of the 5 folds fail for either model, the mask is unusable and
  the rule does not apply -- fix the sampling, do not fall back to a
  different statistic.
- **The 5 single-cohort cohorts (236 observations) are NOT in the
  statistic.** Holding one out removes its whole trial, so both models use
  the hyperprior and they cannot discriminate. They are reported beside the
  headline only as the check that the two do coincide there.
- **`kfa` is a sensitivity, not a tie-breaker.** It is run if `kfc` lands
  inside 2 se, and it is reported whatever it says; it does not overturn
  the `kfc` verdict, because an anchored first point leaks phase and so
  flatters whichever model localises the start more finely.
- **PSIS-LOO's +18.24 (se 8.02) does not enter.** That is the criterion
  this test exists to replace.

- [x] **SUBMITTED `kfc` 2026-12-11** -- see "Running now".
- [ ] **Read it** with `Rscript --vanilla _scripts/read-kfold-cohort.R >
      _data/read-kfold-cohort-<date>.txt` (defaults to the suffix above).

## Just landed: SLURM 35767, all three reseeds PASS the gate (2026-12-11)

Entries 83, 85 and 84, suffix `-pinned-s20261209`, finished 2026-12-10.
Read with `_scripts/read-83-85.R` (`_data/read-83-85-2026-12-11.txt`) and
`_scripts/decomp-85-vs-84.R` (`_data/decomp-85-vs-84-2026-12-11.txt`);
findings.md, "The reseeds PASS: entries 83, 85 and 84 are posteriors, and
the hierarchy wins". **Max R-hat 1.038, 1.035, 1.037 against the 1.05 gate,
ZERO divergences in all three, `lp__` spreads 1.6 to 2.1 across 8 chains.**
The init fix of `_scripts/make-init-fn.R` did it. The 2026-12-09 good-mode
read turned out to be right to 0.01 h on `cycle_length`, but it is
superseded and nothing from it should be quoted now.

What the four rungs say, all numbers from all 8 chains (`elpd_loo` over
1130 observations with the se of the PAIRED difference; `cycle_length` the
pooled scalar's posterior mean):

| entry | `grp_start` | dof | elpd vs 78 | `cycle_length` (h) |
|---|---|---|---|---|
| 78 | — (`start_dist` 1) | 196 | — | 41.358 |
| 83 | one group | 196 | +5.41 (se 2.88), 1.9 se | 40.652 |
| 85 | trial (13) | 210 | +85.32 (se 13.26) | 41.954 |
| 84 | trial x cohort (27) | 224 | **+103.57 (se 14.95)** | 42.025 |

84 over 85 is +18.24 elpd (se 8.02), 2.3 se.

- [ ] **DECIDE BETWEEN 84 AND 85, and it is a real decision.** 84 wins by
      2.3 se for 14 more parameters, 27 trajectories instead of 13 and 8.81 h
      against 3.84 h. 85 captures 94% of 84's gain over entry 78. The
      argument that chose 13 trial ERROR groups over 27 in entry 78 was
      that the cohort split fit noise (observed/expected spread ratio
      1.06); here the cohort split is NOT noise -- the noise-corrected
      decomposition leaves 13.5% of the start-location structure between
      cohorts within a trial, and OZ439's three cohorts span 3.68 h. So the
      precedent does not settle it.
      **AND PSIS-LOO CANNOT SETTLE IT EITHER, which is why the +18.24 is
      not enough.** Leave-one-OBSERVATION-out barely penalises the 14 extra
      group parameters: entry 84's 27 start groups hold 14 to 61
      observations each (median 41, 1130 in all), so dropping one leaves 13
      to 60 behind to pin that group's start. A finer grouping is almost
      guaranteed to win on this criterion whether or not it generalises.
      **The test that does discriminate is k-fold leaving out whole
      COHORTS, or whole TRIALS, and refitting** -- 85 then has to predict a
      held-out cohort from its trial-mates while 84 has to predict it from
      the hyperprior, which is the actual question. 13 leave-one-trial-out
      refits at entry 85's 3.84 h and entry 84's 8.81 h is ~165 CPU-hours
      of wall time for the pair; a 5-fold split by cohort is the cheap
      version. Recovery in simulation is the alternative -- see the next
      item for why it does not work as the machinery stands.
- [ ] **RECOVERY CANNOT SETTLE 84 AGAINST 85 AS THE GENERATOR STANDS.**
      Noted 2026-12-11. `_scripts/recovery-gen.R` gives every simulated
      subject the SAME noiseless trajectory, differing only in level and
      noise, so there is no per-cohort start structure in the truth at all
      and both rungs would be fitting something that is not there. The
      nearest machinery is the `phase` arm (`RECOV_ARM=phase`,
      `RECOV_SD_PHASE`), which jitters the trajectory in time PER SERIES at
      sd 3.3 h; drawing that shift at the COHORT level instead, from a
      known sd, is the generator change that would make the test bite.
      Note also that a time shift of the whole trajectory is not identical
      to a shift in the mean starting AGE, since the start interacts with
      the [0, 24 h] window. Cost on top of that: the expensive arm's own
      gate problem, 1 of 16.

- [ ] **SCORE WOCKNER ET AL.'s METHOD ON THE REAL DATA -- the part that is
      still missing.** CORRECTED 2026-12-11 (Lucas): a line here used to say
      this had "never been done", which is wrong and repeats stale wording
      in `CLAUDE.md`'s GOAL. What HAS been done: `_scripts/wockner-sinewave.R`
      implements their method and reproduces their Table 5 (by cohort 39.00
      (2.50) against 39.0 (2.46), by subject 39.64 (3.99) against 39.5
      (4.04)); `_scripts/recovery-cheap-matched.R` measures its cycle-length
      bias over 200 replicates per cell; `_scripts/recovery-wockner-arm.R`
      and `-grid.R` score its four growth estimators on the recovery test's
      own noisy datasets; and the expensive arm fits OUR model to those same
      datasets, giving the head-to-head in
      `_data/read-recovery-expensive-2026-12-08.txt` section 4 -- at a
      41.4 h truth ours is +0.171 h and the sine-wave -1.618 h.
      **What is missing is on the REAL data**: both families are compared
      there only by point estimate (41.358 or 42.025 against 38.8 h), never
      by a common predictive score on the same 1130 observations. Both
      assign a density to log10 of the same response, so a k-fold score is
      computable on equal footing.
      **And the recovery head-to-head is not reportable**: 1 of 16 expensive
      fits passes the gate, the other 15 lose 2-3 chains of 8 to a
      near-uniform-start basin ~725 lp units down, so our column there is a
      good-mode diagnostic while the sine-wave column has no convergence
      question attached. The two are not yet on equal footing.
- [ ] **Does the CONCENTRATION have to vary by group too?** Lucas's
      original concern, still open. On the fixed window the mean no longer
      caps the spread, so a shared `start_beta` is an assumption and not a
      constraint. The check is the per-cohort residual structure after
      entry 84, not another fit first.
- [ ] **`start_alpha` freed below 1 buys nothing on its own** -- +5.41
      elpd at 1.9 se -- and once a per-group location is in, only 3.9%
      (84) and 5.5% (85) of draws sit below 1, against 99.8% in the pooled
      rung 83. The sub-1 shape was standing in for the missing location.
      **The `sd_start_m` SENSITIVITY STILL APPLIES TO 84 AND 85**, corrected
      2026-12-11 (Lucas): `mu_start_m[1] ~ normal(mean_start_m, sd_start_m)`
      is in EVERY `start_dist` 5 fit, not just the pooled rung, at
      `mean_start_m` = logit(0.25) and `sd_start_m` = 1 -- a 95% prior
      interval of about 1.1 to 16.9 h for the overall mean start. It is a
      line a reviewer will ask about for whichever rung is kept. It does NOT
      touch the 83 -> 85 -> 84 contrasts, which share it exactly; it bears
      on 78 -> 83, where entry 78's flat prior on the shapes over [1, 14]^2
      induces a quite different prior on the mean start, and on the absolute
      location in any rung.
      *Reassurance that the HIERARCHY is not prior-driven*: `sigma_start_m`
      has a half-normal(0, 0.5) prior, median 0.337, and the posteriors are
      0.711 [0.488, 1.047] (85) and 0.835 [0.629, 1.108] (84) -- both lower
      bounds above the prior median, so the data push the spread up against
      a prior pulling it down.
- [ ] **Entry 83's RES file still does not write.** With a one-level
      `grp_start` the model declares `sigma_start_m` zero-sized, so
      `start_pars_for()` naming it fails at `unconstrain_pars()`. Tasks 2
      and 3 wrote theirs normally. Nothing in either reader needs it;
      `WOCKFIT_MODE=merge` on the saved chain files would make one in
      minutes.
- [x] ~~RESEED 83 AND 84 SO THEY PASS THE GATE~~ -- done, SLURM 35767.
- [x] ~~TRIAL-LEVEL RUNG BUILT as entry 85~~ -- fitted and read.
- [x] ~~THE TWO RUNGS MOVE `cycle_length` OPPOSITE WAYS~~ -- resolved. The
      rung that moves TOWARD 38.8 h is the one that buys nothing; both
      rungs that buy a lot move away.

**SLURM 35619 FINISHED, all four rungs read 2026-12-06**
(`_scripts/read-nc-ladder-78.R`, `_data/read-nc-ladder-78-2026-12-06.txt`).
82 (384) FAILS at 16.748, 78 (768) PASSES at 1.015, 80 (1024) PASSES at
1.028, 81 (1536) FAILS at 23.804. Both failures are at opposite boundaries
of the Beta start family. **CORRECTED 2026-12-06, after Lucas asked why
1024 over 768: nothing prefers 1024.** This line first called entry 80
"the best-justified fit in the project" because it "sits inside Park's
450-1009" -- wrong twice, since Park's replicates imply 1009 and 450 so
1024 is just ABOVE the upper one, and 768 is the MIDPOINT. On max R-hat
(1.015 vs 1.028), min `n_eff` (363 vs 241), elpd (-692.1 vs -693.0), wall
time (5.10 h vs 7.96 h) and distance from the start's uniform ceiling
(65.3% vs 69.4%), **entry 78 is equal or better**. Entry 78 is the working
fit; entry 80 is the mesh sensitivity. `cycle_length` 41.358 h (78) and
41.474 h (80). The ladder's `cycle_length` is linear in
1/sqrt(`n_c`) with R^2 0.9988 and extrapolates to 42.11 h, so the mesh moves
the estimate AWAY from 38.8 h. Open after this:

- [ ] **Does the start family need widening past 24 h, or a different
      shape?** Entry 81's failure is the start hitting its uniform boundary,
      and holding the settled total spread with no mesh contribution at all
      would need 81.6% of the uniform maximum. The window ladder (entries
      64-72) closed at "nothing is bought past 18 h" -- but that was at
      `n_c` 384, where the start only had to supply 36% of the variance.
      **That conclusion may not survive at `n_c` >= 1024, where it supplies
      72-82%.** Re-running one wider-window rung at `n_c` 1024 is ~8 h and
      is the direct test.
- [ ] **Nothing further at `n_c` 1536 as the model stands.** Its failure is
      not a reseed candidate: 2 of 8 chains went to the boundary the model
      has to approach as the mesh refines. It becomes interesting again only
      if the start family changes.

**SLURM 35619, tasks 80-82, submitted 2026-12-05** (Lucas: "do 1-3"). The
`n_c` ladder inside the entry-78 family, ONLY `n_c` changed: **1024, 1536
and 384** against entry 78's 768. 8 pinned chains each,
`--cpus-per-task=64 --mem=64G --time=7-00:00:00 --array=80-82%3`, seed
20261205. Pre-flighted by `_scripts/preflight-80-82.R`
(`_data/preflight-80-82-2026-12-05.txt`): all three data lists differ from
entry 78's in `n_c` and nothing else, parameter count 196 throughout, combo
count 14 throughout, gradients against finite differences 1.7e-9 to 3.1e-9.
**Projected 10.5 h (1024), 28.8 h (1536), 0.9 h (384)** from a cost
exponent of `n_c^2.50` measured between entries 78 and 79 -- NOT the
`n_c^1.26` of the old series benchmark, which would have put 1536 at 12 h.
Reading: the gate first, then what `cycle_length` does along the ladder and
whether elpd separates the rungs at all (the 2026-10-09 saturation result
predicts it will not, which is why the choice is being made from Park et
al. and the simulations rather than from elpd).

**Entry 82 (`n_c` 384) FINISHED and FAILS the gate** at max R-hat 16.748,
one chain of eight at `lp__` -688.5 against the other seven at ~-537. It is
the SAME spurious mode entry 79 found: `start_alpha` 13.056 against 79's
13.061, `start_beta` 1.063 against 1.059, `cycle_length` 36.106 against
36.095 -- different seeds, different Stan programs, same mesh. `n_c` 768 has
not visited it in two fits. See `claude/findings.md`, "The `n_c` ladder
inside the entry-78 family". **This is a third argument for the finer mesh,
independent of Park et al. and of the simulation bias work.**

**SLURM 35623, the ncgap arm, RUNNING** (submitted 2026-12-05 after the
smoke test passed): 64 CPUs, 16 pinned workers, 960 chains from
`_data/unitsim/study/tasks-ncgap.txt`, frozen
`_data/unitsim/unitsim-run-10.R`. Projected ~34 h from 0.3 h per chain at
fit 512 and 0.83 h at fit 768 (the `n_c^2.50` exponent). Workers claim tasks
from the shared list with an atomic `mkdir`, so a SECOND job can be added to
the same list to speed it up once 80 and 81 free their CPUs. When it ends:
`UNITSIM_MODE=merge Rscript --vanilla _data/unitsim/unitsim-run-10.R`, then
a reader pairing each new cell with the existing `g1024-fix-ptruth` fit-384
cell on the same datasets.

**SLURM 35622**, a 2-chain 20-iteration smoke test of the ncgap arm, PASSED
(both chains wrote; 49 s and 41 s at 20 iterations).

**The ncgap simulation arm** (item 3): generate at `n_c` 1024, fit at 512
and 768, against the EXISTING fit-384 cell on the same datasets --
`claude/findings.md` flagged this cell as the gap ("there is no gen 1024 /
fit 512 cell, which is exactly where Park's figure would put the real
fit"). `b_shape` FIXED at the generating truth so it cannot absorb the mesh
misfit, and the TRUTH-CENTRED `cycle_length` prior, since the production
prior's 48 h centre is the largest single bias source in this unit. Both
windows, 60 reps: 240 fits, 960 chains,
`_data/unitsim/study/tasks-ncgap.txt`, frozen script
`_data/unitsim/unitsim-run-10.R` (md5 fbd3be0e). Inputs validated: `y` and
the observation times identical to the fit-384 reference, `b_shape_data`
9.5396 equal to the truth, prior centre 42.844 equal to the truth.
`_scripts/unitsim.R` needed two changes to allow it -- the token regex now
takes `-f768`, and the guard that restricted a nonstandard fit `n_c` to gen
384 now admits gen 1024 (a nonstandard PIN is still gen 384 only, since the
pin levels were defined against that truth).

**SLURM 35616, task 77: CANCELLED 2026-12-06 on Lucas's instruction**
("kill entry 77"). It wrote nothing, as a timed-out task would not have
either. The diagnosis follows.

**SLURM 35624, THE EXPENSIVE ARM, RUNNING** (submitted 2026-12-06). 24
tasks, `--array=1-24%3 --cpus-per-task=64 --mem=64G --time=1-00:00:00`,
`WOCKFIT_SCRIPT=_scripts/recovery-expensive.R`, 8 pinned chains each.
2 truths x 12 replicates, ~5.1 h per task, 3 at a time: **~41 h, so ~Monday
00:45**, comfortably before Wednesday.

- **One task is one replicate**, so its fit, data and summary are written
  the moment it finishes, and each one APPENDS a line to
  `_data/recovery-expensive-progress.txt` with the recovered cycle length,
  its interval, the bias, whether the interval covers the truth, max R-hat,
  divergences and wall time. `cat` that file for progress; nothing has to
  be loaded and nothing waits for the rest (Lucas: write output as each one
  finishes).
- **The truths alternate.** `task_cell()` maps odd tasks to 38.8 h and even
  to 41.4 h, so after any even number of completions the two truths have
  equal replicate counts (Lucas: don't let one truth finish all its reps
  first).
- **The cheap arm ran FIRST and is already done** (Lucas: don't let the
  cheap jobs be preceded by the expensive ones). It runs on the login node
  in minutes, on BYTE-IDENTICAL datasets, so the two arms are exactly
  paired. `_scripts/recovery-cheap-matched.R`,
  `_data/recovery-cheap-matched-2026-12-06.txt`.
- **THE PRIOR IS A JUDGEMENT CALL I MADE AND IT MAY NOT BE THE ONE
  INTENDED.** Lucas asked for "the wide one given previous simulation
  results". The single-unit study's own `-pwide` arm is `sd_logit_cl` 1.49
  at the production 48 h CENTRE -- but that study's conclusion is that
  "the prior's centre, not its width, carried the shift", and widening at
  48 h moved the estimate by only +0.04 to -0.41 h. So the width was not
  what the simulations indicted. **The default here is the NEAR-FLAT prior,
  `mean_logit_cl` 0 and `sd_logit_cl` 1.7**, verified in check mode to be
  within **1.205x of flat** over 35.5-49.5 h. Its centre is 42.5 h, ABOVE
  both truths, so a fit that learned nothing would read as biased LONG and
  the prior cannot flatter the result. `RECOV_PRIOR=wide48` runs the other
  reading and `RECOV_PRIOR=prod` the production prior; either is a
  resubmission with one changed variable.
- **A caveat the write-up must carry.** The generator gives every simulated
  subject the same noiseless trajectory, differing only in level and noise.
  Real subjects differ in PHASE. That makes the oscillation more coherent
  than reality and so helps a PERIOD estimator -- the current methods --
  more than it helps our model, which does not estimate the period from the
  oscillation. The two arms are therefore not equally flattered, and the
  comparison has to say so rather than reporting a clean head-to-head.

**NEXT STUDY FIXED 2026-12-06 (Lucas).** Of the three candidates: (c) the
EXPENSIVE ARM of the recovery test -- our own model fitted to the Pak
generator's data -- as a FULL-MODEL study, truth from ENTRY 78, and NO
per-cohort phase. That is the study tied to the project goal: it is the
only one that says whether we are better than the method we are trying to
beat, rather than how our own estimate moves.

**SLURM 35616, task 77: the diagnosis (cancelled, see above).**
At 1 d 13:55 (37.9 h) chain 1 is at 340 of 1700 iterations and chains 4 and
8 at 170. That projects **7.9 days for the fastest chain and 15.8 days for
the slowest, against a 7-day walltime**, and a timed-out task writes
nothing (`claude/gotchas.md`). It is holding 64 CPUs that the simulation
work wants.

The cost is not the combo count. 27 trajectory combos against entry 78's 14
is 1.93x, but chain 1 is running at ~402 s per iteration against entry 78's
~10.8 s, a factor of 37. The remaining ~19x is the sampler: at
`max_treedepth` 12 a saturating iteration costs 4096 gradients against
entry 78's 84, which is 49x. **So entry 77 is saturating treedepth**, the
same geometry problem the circular parameters caused in entries 73 and 74.

**What this means for the per-cohort phase.** It is not a walltime problem
to be fixed by a longer `--time`: 27 `unit_vector[2]` phases at `n_c` 768
are not samplable at this cost. If the per-cohort phase is still wanted,
it needs a different parameterisation (the phase as a bounded real rather
than a unit vector, or a non-centred form), or a coarser mesh, and either
is a package change. The audit's item 4 argued for a per-COHORT phase on
the evidence; nothing about that argument changes, only its feasibility.

**SLURM 35616, tasks 77-79, submitted 2026-12-04** (Lucas: "6, then 3-5").
Three fits, 8 pinned chains each, `--cpus-per-task=64 --mem=48G
--time=7-00:00:00 --array=77-79%3`, seed 20261204, suffix `-pinned`. That
is 192 of 256 CPUs. The half-node rule is suspended until 2026-12-10 and
`sinfo` showed the node completely idle (0 of 256 allocated, nobody else
queued) at submission. **If anyone else queues before these finish, shrink
our footprint rather than waiting to be asked.** The 7-day walltime is
deliberate: entry 77's runtime is NOT known and the 3-day default in
`wockner-fit-pinned.sh` would kill it if the circular phases mix as slowly
as they did in entries 63, 73 and 74.

All three were pre-flighted before submission by
`_scripts/preflight-77-79.R`, output `_data/preflight-77-79-2026-12-04.txt`:
each data list is built through the DRIVER'S OWN code path, and the group
counts, the free-parameter count against the declarations, the gradient
against central finite differences, and the forward-map cross-check all
pass. It also asserts that 77 and 78 differ from entry 75's data list ONLY
in the fields their one change touches, which is the check that catches a
silently-ignored override.

- [ ] **Entry 77, `pb_t0series_phase27_nc768`: a PER-COHORT PHASE on entry
      75.** `start_dist` 4 with `grp_init` pointed at the trial x cohort
      column, so 27 phases sit on ONE shared Beta start shape. **No package
      change was needed** -- after the `grp_t0` split, `grp_init` is purely
      the starting-age-distribution grouping, and `start_dist` 4 shares the
      shapes while sizing `phase_vec` by `n_grp_init`. dof 237, upars 264
      (a `unit_vector[2]` is 1 degree of freedom but 2 unconstrained
      coordinates). 27 trajectory combos against entry 75's 14, so expect
      roughly twice its 4.94 h, longer if the phases mix slowly.
      **Why:** the audit's item 4. The per-series phase sd of 3.51 h is
      mostly estimation noise (rms se 2.72 h), and after correction the
      WITHIN-cohort component vanishes, so cohort is the resolution the
      evidence supports. The phase term removes 29.1% of residual variance
      against a ~17% chance baseline, and nothing finer than per-unit has
      ever been fitted.
      **Reading:** does it pass max R-hat < 1.05, what does it do to elpd
      against entry 75 (paired, same 1130 observations), and does
      `cycle_length` move. Watch `phase_vec` specifically: entries 73 and 74
      both failed on circular parameters with no stuck chain, so if 77 fails
      that way the fix is more iterations, not a reseed.
- [x] **Entry 78 READ 2026-12-05: PASSES, and 13 is the right rung.** Max
      R-hat 1.015, zero divergences, 5.10 h, elpd -692.1 against entry 75's
      -697.8 -- a tie at -5.7 (se 6.6) with 14 FEWER parameters. Going from
      1 group to 13 recovers 109% of the 61.4 elpd and 83% of the 0.698 h;
      13 to 27 gives back -5.7. The within-trial spread of entry 75's 27
      cohort scales is 0.056 against a mean posterior sd of 0.053, ratio
      1.06, so the cohort split estimates almost nothing. **The claim that
      the 27 groups earn their keep is WITHDRAWN**; 13 do.
      `_scripts/read-78-79.R`, `_data/read-78-79-2026-12-05.txt`.
- [x] **Entry 79 READ 2026-12-05: FAILS the gate at 17.662 on ONE stuck
      chain**, which sits in a mirror mode of the start (`start_alpha`
      13.06, `start_beta` 1.06 against the good mode's 1.13, 4.98 -- the
      inoculum at the late end of the window instead of the early end) and
      pays 141 lp units for it. The other 7 agree at max R-hat 1.017. On
      those 7, DIAGNOSTIC ONLY: **the per-series inoculum ALONE is worth
      +204.3 elpd (se 21.9) over entry 71**, more than entry 75's +198.1,
      while `n_c` 768 plus a pooled `R` are -6.3 (se 4.2) and the error
      grouping nothing past trial level. **It ran in 0.91 h.** A reseed
      would convert the attribution into a result; see "Do these first".
- [ ] (original entry) **Entry 78, `pb_t0series_sd13_nc768`: the MIDDLE RUNG of the
      `sd_iRBC` ladder.** Entry 75 exactly, with `grp_sd = "trial"` (13
      groups) instead of trial x cohort (27). dof 196. Its data list
      differs from entry 75's in `n_grp_sd` and `grp_sd` and nothing else,
      asserted. Expect ~5 h, as entry 75.
      **Why:** on entry 76's good-mode chains one shared scale costs 61.4
      elpd (se 18.0) and moves `cycle_length` 0.698 h against a Monte Carlo
      error of 0.0035 h, and the gain tracks each group's fitted scale
      against the pooled one at Spearman +0.698. That says 1 is too few; it
      does not say 27 is right.
      **Reading:** the gate first, then elpd against entries 75 and 76 and
      `p_loo` against dof 196. If 13 recovers most of the 61.4 and most of
      the 0.70 h, the cohort split is not carrying much and 27 is more
      resolution than the data need.
- [ ] **Entry 79, `pcl_startw24_t0series_nc384`: entry 71 with the
      per-series inoculum and nothing else.** `pooled_cl`, `grp_t0 = "id"`,
      `anchor_log10_total0 = rep(0, 177)`, `sd_bs_total0 = 1` -- entry 75's
      hierarchical form, not a bare per-series prior. dof 224. Expect ~2-3 h
      at `n_c` 384. Its data list differs from entry 75's ONLY in `n_c`, so
      it doubles as the `n_c` 768-vs-384 contrast at a fixed inoculum
      structure.
      **Why:** entry 75 beat entry 63 by +154.7 elpd (se 26.7) while
      differing from it in five ways at once. This changes one thing against
      entry 71 and attributes the gain.
      **Reading:** elpd against entry 71 (the attribution) and against entry
      75 (what `n_c` 768 plus pooled `R` adds on top). A gain against 71 of
      most of 154.7 settles it.

Lucas gets the email. Nothing to do until then.

### Do these first, in this order

- [ ] **LOOK FOR A PHASE SHIFT BY TRIAL x COHORT IN THE REAL DATA**
      (Lucas, 2026-12-08). The design question, not yet settled:
      **a hierarchical per-cohort LOCATION SHIFT on a bounded start**,
      27 trial x cohort deviations drawn from one overall distribution,
      with the hyper-sd as the estimand. The hierarchy is the point: it
      answers "is there phase variation?" directly and lets the data
      shrink the hyper-sd to zero, where entries 54 and 63 fitted
      UNPOOLED per-unit phases whose scatter then had to be noise-
      corrected by hand, giving 3.3 h and 0.0 h from two models.
      **Nothing may cross the 24 h boundary**, so no wrapping and no
      circular parameter -- which is what made entries 73, 74 and 77 mix
      badly.
      **Not the mode-and-concentration form.** Lucas raised the concern
      that if the mode differs by cohort the concentration may need to as
      well; the problem is worse than that. In `start_dist` 2/3,
      `a + b = k` is FIXED, so moving the mode mechanically changes the
      spread: at the fitted k = 4.24 the implied sd goes 4.53 -> 5.24 h
      as the mode moves 0.5 -> 12 h, a 16% widening that is imposed, not
      estimated. And "mode" is not a location here: the fitted start is
      Beta(1.051, 3.189), so `a` is barely above 1, the density is
      J-shaped, and the MODE sits at 0.55 h while the MEAN is 5.95 h.
      Moving the mode off zero turns a J into a hump -- a change of
      shape, not a shift of phase.
      **The shift form instead:** Beta(a, b) on a sub-window [c, c + w]
      inside [0, 24], with `c` the per-cohort hierarchical parameter and
      (a, b) shared. The mean moves by exactly `c`, every shape property
      is preserved, and `c + w <= 24` keeps it inside the boundary. Needs
      a new `start_dist`, though `start_below` already does similar
      window arithmetic.
      **Sequencing:** location hierarchical with shape shared FIRST, then
      add a hierarchical concentration and compare. If both are
      hierarchical from the start and the data are weak they will trade
      off and neither hyper-sd will be identified.
      **Two confounds to carry:** a per-cohort shift is partly degenerate
      with a per-cohort cycle length (pooled in the current best model,
      which helps) and with sample-timing error, which the audit left as
      a ~1.3x margin rather than excluded.

- [x] **SLURM 35665, THE PHASE-JITTER ARM, CANCELLED 2026-12-08** after 3
      replicates (Lucas). The cheap arm on the same jittered data did
      finish and is written up: jitter DAMPS the period estimators' error
      rather than worsening it, so the "lower bound" framing is withdrawn,
      and the evidence that the real data have any phase spread is weak
      and inconsistent. A coherent generator stays the BASE CASE; any
      jitter run is a sensitivity arm. Original entry follows.
- [ ] (cancelled) **SLURM 35665, THE PHASE-JITTER ARM** (submitted
      2026-12-08). 2 truths x 6 replicates, `n_c` 768, `RECOV_SD_PHASE`
      3.3 h, interior inits, `--array=1-12%4`, ~17 h. Tokens carry
      `-ph3.3` so nothing earlier is touched. Pre-flighted by
      `_scripts/recovery-phase-check.R`. **Read it for two things**:
      whether the boundary mode becomes rarer (1 of 12 pass at this mesh
      without jitter), and what the sine-wave's bias does once the
      oscillation is no longer perfectly coherent -- every
      period-estimator bias reported so far is a lower bound because of
      that. The cheap arm runs on the same jittered datasets alongside.
      NOTE the shift moves a series along its GROWTH as well as its
      oscillation, since it is a differing inoculation time: the right
      mechanism, but it correlates phase with level by about 0.1 log10
      against the 0.4197 level sd.
- [x] **Pass `n` to the calibration. DONE 2026-12-08**, verified at
      +0.50%; data generated before that date carry the old calibration
      and the script says so.
- [ ] (superseded, kept for the reasoning) **REGENERATE WITH PER-SERIES PHASE JITTER.** One experiment answers
      two open questions at once. (1) The expensive arm's gate failures are
      a boundary MODE, not an initialisation basin -- chains starting in
      the interior still migrate to `start_a`/`start_b` at their lower
      limit with a ~47.8 h cycle, and the real-data fits at the same
      settings pass. The one structural difference is that the generator
      gives every subject ONE noiseless trajectory, so the oscillation is
      perfectly coherent and a flat-start/long-cycle alias may be
      competitive in a way phase-spread data would wash out. UNTESTED.
      (2) That same simplification flatters the PERIOD estimators -- the
      sine-wave and peak-to-peak biases are all lower bounds -- so the
      head-to-head understates our margin by an unknown amount.
      `_scripts/recovery-gen.R` applies a per-series LEVEL only
      (`lev[d$id]`); adding a per-series phase means shifting each series'
      sampling times through `gen_mu` instead of sharing one `mu` vector.
      **The scale to draw at is about 3.3 h**, not the 7.75-38.92 h this
      note first cited: that was a LINEAR range on a CIRCULAR quantity and
      overstates the spread about fivefold. Corrected between-unit phase
      sd is 3.3 h (entry 54) and ZERO (entry 63) --
      `_scripts/phase-spread.R`. That weakens the hypothesis: 3.3 h of
      jitter on a 41 h cycle may not de-cohere the oscillation enough to
      matter. Still worth running, with lower expectations. Do it AFTER
      the mesh arm.
- [ ] **Fit a per-unit phase TOGETHER with the per-series inoculum.** No
      fit has ever had both: entries 54 and 63 carry a per-unit phase with
      `log10_total0` at `grp_init` level (14), and entries 75-82 carry the
      per-series inoculum (177) with a shared start and no phase. Entry 77
      would have been the first and was cancelled for treedepth
      saturation. So entry 54's 3.3 h phase spread is estimated in a model
      that cannot represent the 55% of inoculum variation that sits within
      cohort -- worth +204 elpd and 0.522 -> 0.424 in `sd_iRBC` when
      fixed. Whether that biases the phase is UNTESTED. Getting a clean
      number needs the phase parameterisation solved first: the circular
      `unit_vector[2]` is what made entries 73, 74 and 77 all mix badly, so
      try a bounded real or a non-centred form.
- [ ] (superseded, see above) **Pass `n` to the calibration.** `pak_f_for_G()` and `pak_p_for_G()`
      default to `n = 384L` and `_scripts/recovery-gen.R` calls them
      without it while the simulation runs at 768, so the realised
      asymptotic growth is 15.9204 against the 16.0 asked for, -0.50%. The
      fitted datasets are not invalidated -- the truth is the realised
      value, which `_scripts/recovery-truth-R.R` computes from the
      simulation -- but anything generated from here should pass `n`. DO
      NOT edit `recovery-gen.R` while SLURM 35653 is reading it.

- [ ] **THE SIMULATION EVIDENCE ON `n_c` DOES NOT TRANSFER, and the ncgap
      arm inherits the problem** (Lucas, 2026-12-06: the simulations "may
      not be capturing something important"). Every single-unit fit uses
      `start_dist` 0 with `b_shape` PINNED in the block the -0.59 h comes
      from, so the start cannot widen; entries 75-82 have a FREE windowed
      start that absorbs the whole mesh change. That difference predicts
      the sign flip and is tested in
      `_scripts/nc-direction-mechanism.R`.
      **Consequence for SLURM 35623, running:** it measures gen 1024 fitted
      at 512 and 768 with `b_shape` fixed and `start_dist` 0, so it will
      fill the gap `findings.md` documented but will NOT settle `n_c` 768
      against 1024 for the entry-78 family. Letting it finish (it is ~2/3
      through and cheap to complete), but it must be written up as a
      pinned-start result.
      **What would settle it:** the same ladder with a FREE windowed start.
      Two routes. (a) Extend `unitsim.R` to `start_dist` 1 and generate from
      entry 78's or 80's posterior -- a real but modest change, and the
      single-unit setting keeps it cheap. (b) The full-model study
      `_scripts/simstudy2.R`, which is ON HOLD and runs only on Lucas's
      explicit say-so. (a) is the smaller step and tests the thing that
      matters; (b) is the one that would also carry the hierarchy and the
      per-series inoculum.
- [ ] **AFTER 80-82 AND THE ncgap ARM: revisit the continuous age
      distribution with an explicit desynchronisation-rate parameter**
      (Lucas, 2026-12-05). His argument: if `n_c` has to go above ~1000 the
      cost bites -- measured scaling is `n_c^2.50`, so 1536 is ~29 h and
      2048 ~59 h against entry 78's 5.10 h at 768 -- and `n_c` is doing two
      jobs at once, which the 2026-10-07 finding states outright ("`n_c`
      sets both the numerical mesh and the desynchronisation rate, and the
      model has no separate parameter for the rate").
      **This is a DIFFERENT argument from the one closed on 2026-10-09**,
      which rested on (1) both dispersion profiles saturating, so `sigma_d`
      would return at a boundary; (2) a cost argument that did not apply,
      because the convolution forward map measured 5x SLOWER through
      `grad_log_prob`; and (3) non-uniform stage rates only ADDING
      dispersion above the Erlang floor. Leg 2 is genuinely weakened by the
      `n_c^2.50` measurement, which was not known then. Leg 1 needs
      re-examining too: the gamma-IPM profile that saturated was run at a
      FIXED MESH OF 192, a value since established as wrong, so it may say
      nothing about behaviour at a fine mesh. And leg 3 may now cut the
      other way -- the data want LESS dispersion than the chain's Erlang
      floor allows, which a chain can only chase by raising `n_c`, while a
      kernel reaches it with `sigma_d` near zero at a cheap mesh.
      Against it: the 2026-10-08 finding that the stage at time t is exactly
      Poisson, a lattice distribution, so a continuous kernel is a DIFFERENT
      MODEL whose tails differ by 0.06 log10 units at the deepest trough
      **and growing with `n_c`** -- which is the regime being proposed. And
      a `sigma_d` pressed to zero is still a boundary estimate, even if zero
      is the right answer.
      **Do not re-open before 80-82 land**: the `n_c` ladder is the direct
      evidence on whether the data want a mesh finer than 768, which is the
      premise of the whole argument. `claude/ipm-decision.md` holds the
      original case.
- [x] **NO RESEED of entry 79** (Lucas, 2026-12-05: "I see no point in doing
      4"). Recorded so it is not picked up again. The attribution it would
      have settled -- the per-series inoculum worth +204.3 elpd (se 21.9)
      over entry 71 -- stands as a GOOD-MODE DIAGNOSTIC only and must be
      written up that way. Entry 79 fails the gate at 17.662 and is not a
      posterior.
- [ ] **DECIDE: reseed entry 79, and how.** SUPERSEDED by the line above;
      kept for the diagnosis. Original text: It failed on ONE stuck chain in
      a clearly inferior mode (141 lp units worse), which by
      `claude/gotchas.md` wants a seed or more warmup, not a
      reparameterisation. It is the cheapest fit in the project at **0.91 h**
      and it is the one that converts the +204.3 attribution from a
      good-mode diagnostic into a result. Three ways, and they are not
      exclusive: (a) a plain reseed, 0.91 h, which the 1-in-8 rate says has
      about a 1 in 3 chance of hitting the same mode again somewhere in 8
      chains; (b) a reseed with longer warmup, which attacks the cause
      rather than resampling it; (c) more chains, which makes the mode's
      frequency measurable rather than incidental -- entry 67's second mode
      was quantified at "roughly 1 chain in 8" exactly this way. Lucas's
      call, as every reseed in this project has been. **Pre-register the
      verdict before submitting**, as entries 67 and 76 were.
- [ ] **Reconsider `n_c` 768 in light of entry 79.** `n_c` 768 plus a pooled
      `R` are worth -6.3 elpd (se 4.2) against `n_c` 384 with a per-trial
      `R`, so the 768 mesh is not paying for its 5x wall time ON PREDICTION.
      That does not settle it -- `n_c` is a biological assumption, not a
      numerical one (2026-10-06), Park et al. put it at 450-1009, and
      raising it from 384 to 768 widened the implied starting-age sd from
      3.54 to 4.42 h. But every further model in this family could be a
      one-hour fit at 384, and that changes what is worth running.

- [ ] **READ `claude/audit-2026-12-04.md`.** Four claims from 12-03/04 are
      retracted. Do not quote the recovery test's -0.81 h bias, the implied
      39.61 h, the "10-30% PMR overestimate", the per-series phase sd of
      3.51 h, or the 3x margin in the timing-error bound.
- [ ] **Rerun the cheap arm with the INOCULUM START AS A FACTOR.** This is
      the retraction that matters. `_scripts/simstudy-cheap-arm.R:60` passes
      `1, 1, 13` -- the simulate defaults, never chosen. The sine-wave bias
      moves -1.95 to +0.95 h across the window ladder and is -0.07 h at
      entry 75's own `Beta(1.049, 3.332)` on [0,24]. Run at minimum: entry
      75's fitted start, plus `Beta(1,1)` at 13/18/24/34 h. 100 replicates
      per cell takes ~40 min for 26 cells, so a 5-level start factor is a
      few hours. Until this is done the recovery test says only that the
      sine-wave bias does NOT close the 2.4 h gap -- which is still worth
      having, and is stronger than what was claimed.
- [ ] **Fit a per-COHORT phase, not per-series** (the audit's item 4). The
      within-cohort phase component vanishes once sampling noise is
      removed, so `grp_sd`'s 27 trial x cohort groups are the resolution the
      evidence supports -- which is where Lucas's suspicion pointed on
      12-04. Entry 75 plus a per-cohort phase is the model; it needs the
      same kind of grouping split as `grp_t0`, applied to `phase_vec`.
      **Confirmed 2026-12-04** that this is the right asymmetry rather than
      a compromise: the same noise correction applied to `log10_total0`
      leaves 55.0% of its corrected variance WITHIN cohort, so the inoculum
      stays per-SERIES while the phase goes per-COHORT. The reason is the
      signal-to-noise ratio per series -- about 3:1 for a level, about 1:1
      for a one-parameter regression on 4-8 residuals.
      `_scripts/series-level-decomp.R`; `claude/findings.md`, "At what level
      does each quantity vary?". So the model to fit is entry 75 unchanged
      plus `phase_vec` indexed by `grp_sd`'s 27 groups: 27 new parameters,
      not 177.
- [ ] **Fold back and delete the temporary driver.** `_scripts/wockner-fit-t0.R`
      and `wockner-fit-pinned-t0.sh` are byte copies of the real driver with
      four changes: the `one` column, `modifyList()` in the
      `archer_stan_data()` call (which fixes a real bug -- `do.call` with a
      duplicated name silently takes the first, so a config could never
      override a grouping column), and configs 75-76. Nothing is reading
      `wockner-fit.R` now, so this is unblocked.
- [ ] **Install the `grp_t0` build live** and re-verify the installed binary
      against the saved reference:
      `T0_VALIDATE=new T0_VALIDATE_LIB=/home/lan68/R/x86_64-pc-linux-gnu-library/4.6
      Rscript --vanilla _scripts/grp-t0-validate.R`. Also fix the latent bug
      it exposed: `archer_stan_data()` emits dim-less length-1 vectors when a
      grouping has one level, which Stan rejects; `rep_init`/`rep_t0` should
      return `as.array(x)` at length 1.
- [ ] **Fix the smaller audit items**: the dof hardcodes in
      `read-pooled-perunit.R:30` (73 and 85, not 75 and 87); `par-count.R`
      omits `logit_R` and entries 75-76, so it returns 209/183 where
      findings cites 210/184; the unsupported peaks table in
      `simulation-design.md`'s "CORRECTION, 2026-12-04"; and
      `pmr-formula-gap.R` section 3, whose comment describes a restart it
      does not do.

### Still open from before, unaffected by the audit

- [ ] **The expensive arm of the recovery test**: our own model fitted to
      the generator's data. Without it the study shows the current methods
      are biased but says nothing about whether we are better, which is the
      project's actual goal.
- [ ] **The `sd_iRBC` grouping ladder** (1 / 13 / 27 groups, everything else
      at entry 75's settings). Entry 75's `lp__` gap is 1.8 log units over 8
      chains against entry 76's 789 with three modes, so the error grouping
      is what makes the posterior unimodal. The groups' fitted scales span
      0.247 to 0.820, a 3.3-fold real spread, which is why one scale fails.
- [ ] **Three things to ask QIMR-B for**, any one of which closes a question
      the data cannot: the recorded INOCULATION TIMES (separates a
      per-series phase from a mis-recorded `t = 0`), the PER-REPLICATE assay
      values behind the geometric averages (anchors `sd_iRBC`), and
      3D7-V2's RING PERCENTAGE (anchors the starting age distribution,
      which is the parameter the recovery test turned out to be most
      sensitive to).
- [ ] **A pooled per-unit fit that PASSES** would convert the -5.4 elpd
      direction into a result. Entry 73 missed by 0.043 on R-hat and fails
      on slow mixing of circular parameters, not a stuck chain, so more
      iterations rather than a reseed.
- [ ] **Fix the PMRobs rendering** before any write-up: taking the maximum
      over every pair about one cycle apart is an extreme-value statistic
      and gives a 200-fold "bias" that is my implementation, not Greischar
      & Childs's method. The median over the same pairs is 1.10-1.20.

- [ ] **The sd_iRBC grouping ladder** (Lucas, 2026-12-04, "keep 3 on the
      todo list"). Entry 75 (27 trial x cohort error groups) has an `lp__`
      gap of 1.8 log units over 8 chains; entry 76, identical but for ONE
      shared `sd_iRBC`, has 789 and three modes. **The error grouping is
      what makes the posterior unimodal**, which was not the question anyone
      asked. Refit at intermediate groupings -- trial only (13 groups),
      cohort only -- with everything else at entry 75's settings, and see
      where unimodality is lost. ~5 h per fit. If the mechanism is that a
      shared error scale lets the likelihood trade mis-scaled residuals
      against the cycle length, it says where cycle-length information
      actually comes from. `claude/findings.md`, "The entry-76 reseed fails
      worse". **Sharpened 2026-12-04** by the good-mode elpd comparison
      (`_scripts/read-7576-goodmode-elpd.R`): 75 and 76 differ in ONE thing,
      the error grouping, and on entry 76's own good mode that one change is
      worth **61.4 elpd (se 18.0)** and **0.698 h of cycle length** against a
      Monte Carlo error of 0.0035 h. The gain tracks each group's fitted
      scale against the single pooled one at Spearman +0.698, so an
      intermediate grouping is predicted to recover most of both. See
      `claude/findings.md`, "Entry 75 against entry 76's good mode, on
      PREDICTION". NOTE: this item is duplicated above under "Still open
      from before"; keep one.
- [x] **NOT rerunning entry 74 longer** (Lucas, 2026-12-04, "no 2"). It
      fails at max R-hat 1.596 on the circular `b_off_vec` offsets with no
      stuck chain, so iterations rather than seeds would be the fix, and at
      32 h for 1700 iterations a doubling is ~3 days. Entry 73 answers the
      same question with both sides on 8 chains, so entry 74 stays a
      diagnostic. Its -9.2 elpd for pooling is NOT reportable.
- [x] **RESEED of entry 76** (SLURM 35573, seed 20261203, read 2026-12-04).
      **The pre-registered verdict fired: the reseed FAILS at max R-hat
      23.905, worse than the original's 15.474, with 2 of 8 chains far below
      the best instead of 1.** At least three modes, and the 36.12 h one is
      reproducible across seeds. The single-`sd_iRBC` variant is NOT USABLE;
      entry 75's 27 trial x cohort error groups stand UNTESTED against the
      alternative rather than preferred over it, and must be written up that
      way. `_scripts/read-reseed76.R`, `_data/read-reseed76-2026-12-04.txt`.
      Spin-off worth testing: entry 75 differs only in the error grouping and
      has an lp__ gap of 1.8 against the reseed's 789, so the 27 groups are
      what make the posterior unimodal.
- [x] **SLURM 35534, RESEED of entry 67** (27 h window, seed 20261202,
      submitted and read 2026-12-02). **The pre-registered verdict fired:
      the reseed FAILS at max R-hat 7.777 with 7 of 8 chains good and one
      chain again at a `cycle_length` bound** -- chain 5 at 35.40 h, the
      lower bound, where the original's chain 4 was at 49.85 h, the upper.
      The second mode is reachable from dispersed inits at roughly 1 chain
      in 8 and exists at both bounds. The shared-start family with a
      per-trial `cycle_length` is exhausted at this window and NO FURTHER
      RESEEDS of it are warranted. `_scripts/read-reseed67.R`,
      `_data/read-reseed67-2026-12-02.txt`.
- [x] **SLURM 35535, entries 69-72: ONE cycle length for all 13 trials**
      (submitted and all four read 2026-12-02, Lucas: "I have no reason to
      expect different cycle lengths"). Entries 64-67 with
      `model = "pooled_cl"`, windows 13, 18, 24 and 27 h, data lists asserted
      byte-identical to their counterparts. **All four PASS**, max R-hat
      1.001-1.002, zero divergences, 1.4-2.0 h each -- the first shared
      windowed start to converge, and the first fits of any kind here with no
      divergences. The window question is CLOSED: 18 h buys 9.5 elpd
      (se 4.4) over 13 h and nothing is bought past 18 h. All four agree on
      cycle_length at 40.97-41.18 h. **But all four predict 43.2-52.7 elpd
      worse than entry 63** (se 11.8), which is 3.7 se and a real separation.
      `_scripts/read-pooled-cl.R`, `_data/read-pooled-cl-2026-12-02.txt`;
      `claude/findings.md`, "Pooling `cycle_length` fixes the sampler and
      costs prediction". The one-time 75% node exception ended with the job.
- [ ] **SLURM 35545, entries 75 and 76: one R, one cycle length, per-SERIES
      inoculum** (submitted 2026-12-03, Lucas). `pooled_both`, shared Beta
      start on [0, 24 h] cap 14, `grp_t0 = "id"` so all 177 series have
      their own `log10_total0` drawn from one distribution with both mean
      and sd estimated (`anchor_log10_total0 = rep(0, 177)`,
      `sd_bs_total0 = 1`), `n_c` 768. 75 keeps the 27 trial x cohort error
      groups (210 parameters); 76 estimates ONE `sd_iRBC` (184). Run against
      the scratch library `/home2/lan68/plasmofit/.Rlib-t0` holding the
      `grp_t0` build, via `_scripts/wockner-fit-t0.R` and
      `wockner-fit-pinned-t0.sh`, because `wockner-fit.R` is still being
      read by 35541. Both exact data lists validated first (section I of
      `_scripts/grp-t0-validate.R`). 2 x 64 CPUs on top of 35541's 128 =
      the whole node, under the fourth temporary exception in `CLAUDE.md`,
      which ends when this job does. Expect ~7-8 h from the startup
      estimate, longer if 210 parameters make the geometry harder.
- [ ] **FOLD BACK AND DELETE the temporary driver.** When SLURM 35541 ends,
      move three changes from `_scripts/wockner-fit-t0.R` into
      `_scripts/wockner-fit.R` -- the constant `one` column, `modifyList()`
      in the `archer_stan_data()` call, and configs 75-76 -- then confirm
      the only remaining diff is the t0 header and delete
      `wockner-fit-t0.R` and `wockner-fit-pinned-t0.sh`. While folding, fix
      the cosmetic bug the run exposed: the "data overrides" echo
      `sprintf`s over a 177-long `anchor_log10_total0` and recycles the
      names, printing a page of garbage. The data list itself is correct
      (the groups line reads 14/13/13/27 and 14/13/13/1 as intended).
- [ ] **Install the `grp_t0` build into the LIVE library** once 35541 AND
      35545 are both done -- overwriting a mapped `.so` can crash a running
      chain. Then re-verify the installed binary against the saved
      reference: `T0_VALIDATE=new T0_VALIDATE_LIB=<live>
      Rscript --vanilla _scripts/grp-t0-validate.R`. Also fix the latent
      bug it exposed: `archer_stan_data()` emits dim-less length-1 vectors
      when a grouping has one level, which Stan rejects
      (`claude/gotchas.md`); `rep_init`/`rep_t0` should return `as.array(x)`
      at length 1.
- [ ] **SLURM 35541, entries 73 and 74: pooled `cycle_length` with a
      PER-UNIT start** (submitted 2026-12-02, Lucas: "do it"). 73 =
      `pcl_start13phase_ad99_nc384_t`, entry 63 with `model = "pooled_cl"`
      and nothing else changed (`start_dist` 4, per-unit wrapped phase, 13 h
      window, cap 3, adapt_delta 0.99). 74 = `pcl_wide_total0_nc384_t`,
      entry 54 with `model = "pooled_cl"` (`start_dist` 0, per-unit wrapped
      Beta over the whole cycle, adapt_delta 0.95); entry 54 ran 4 chains
      and this runs 8, which changes the gate's strictness and the draw
      count but not the posterior. **Why:** entries 69-72 differ from entry
      63 in two ways at once -- pooled cycle length AND a shared rather than
      per-unit start -- so their 43.2 elpd deficit (se 11.8) cannot be
      attributed to either. This pair isolates it against both converged
      models.
      8 pinned chains each, `--cpus-per-task=64`, `--array=73-74%2`, so
      128 CPUs: exactly the half-node budget, no exception needed. Dry run
      35539 confirmed 8 whole L3 groups per task with no sibling sharing.
      **`--time=7-00:00:00`, because the run time is NOT known**: as
      `no_pool` these took 35.3 h (63) and 67.5 h (54) for the longest
      chain. If pooling fixes the geometry as it did for the shared start
      they will be quick; if the bad geometry lives in the per-unit start
      parameters they will not, and the 3-day default in
      `wockner-fit-pinned.sh` would have killed 74.
      Reading: write a reader pairing 73 with 63 and 74 with 54, asserting
      the data lists are `identical()`, on the model of
      `_scripts/read-pooled-cl.R`. Lucas gets the email.
- [x] **No reseed of entries 69-72** (Lucas, 2026-12-02: "I agree not to do
      this"). Max R-hat 1.001-1.002 with zero divergences leaves nothing for
      a reseed to find. Recorded so it is not picked up again later.
- [x] **SLURM 35508, the WINDOW-WIDTH ladder, entries 64-68** (submitted
      2026-12-01, all five read 2026-12-02; all five FAIL the gate -- see
      `claude/findings.md`, "The window-width ladder, all five rungs read
      2026-12-02"). `start_dist` 1, windows 13, 18, 24, 27 and 34 h with
      `start_shape_cap` 3, 7, 14, 18 and 30, all 8 chains with the
      non-centred `cycle_length` hierarchy at adapt_delta 0.99, `n_c` 384,
      two tasks at a time. All five rungs have 73 parameters, so elpd
      compares like with like. Why the cap moves with the window:
      `claude/findings.md`, "The window-width ladder". Expect **5 h to 1.5
      days per rung** (entries 62 and 63 at the same settings took 5.3 h and
      35.3 h), so **roughly 1.5 to 4 days for the array**. Reading: does any
      rung pass max R-hat < 1.05, where does elpd stop improving, and what
      does `cycle_length` do along the way. Lucas gets the email.

## Age structure and `n_c` (threads 5, 15)

### In progress

- [x] **SLURM 32409 — single-unit timing probe, done 2026-10-21** (10 min):
      chains 0.08-0.16 h, both fits pass (`_data/unitsim-read-probe-2026-10-21.txt`;
      `findings.md`, "Second simulation study and single-unit study").
- [x] **SLURM 32412 — second probe, read 2026-10-21**
      (`_data/unitsim-read-probe2-2026-10-21.txt`): fixed `b_shape` passes in
      3 of 4 fits at production settings (fails: Mefloquine, gen 1024, max
      R-hat 1.170 on `logit_cl`, `lp__` within 0.4 across chains, so not a
      separated chain); estimated passes 2 of 2 at gen 1024. Chains
      0.11-0.24 h. One dataset per fit: no bias is read.
- [x] **2026-10-22 — single-unit design, final (Lucas chose a synthetic
      schedule with one truth to remove the series-count confound):** ONE
      unit, MMV048_PIB.1800, ONE truth (its posterior means from
      `np_wide_total0_nc384_t`), two schedules: `w168` = its six real series
      at their real times (34 obs), `w192` = the same plus 180 and 192 h on
      each (46 obs). Window x gen `n_c` {384, 1024} x `b_shape` {estimated
      700 + 1000, fixed at truth 2000 + 2000} x 60 reps = 480 fits. New main
      contrast: w192 - w168, same truth, same noise on the 34 shared
      observations. Reading rule otherwise as before (readable at >= 45 of
      60; no retries). Header of `_scripts/unitsim.R`; reader
      `_scripts/unitsim-read.R`; checks passed
      (`_data/unitsim-check-2026-10-22.txt`: w168 data = earlier data
      exactly, w192 adds 12 observations with the 34 shared ones identical,
      truth identical across windows, split invariance <= 4.6e-13). Not yet
      frozen or smoke-tested (the half-node budget is in use by the
      benchmark): before submitting, freeze as `_data/unitsim/unitsim-run-4.R`
      and run a 20-iteration smoke chain of each window through the driver.
- [x] **Layout benchmark (32417/32418) and load-balancing timing (32419,
      `full1` rerun after a baseline bug), read 2026-10-22** (`findings.md`,
      "Second simulation study and single-unit study"): two chains per L3
      group cut throughput 27% (each chain 2.4-3x slower); the 14 combos cost
      nearly the same, and most per-trajectory cost is fixed, so threading
      over time points would not pay. Numbers reported to Lucas; he decides
      the layout.
- [x] Study script frozen as `_data/unitsim/unitsim-run-4.R` (md5
      18384d98…); 20-iteration smoke chains of `w168` (est, gen 384) and
      `w192` (fix, gen 1024) passed through the driver.
- [x] **SLURM 32423 — single-unit study, read 2026-10-23**
      (`_data/unitsim-read-study-2026-10-23.txt`; `findings.md`,
      "Single-unit study, read 2026-10-23"): 477 of 480 pass; biased long in
      every cell (+0.65 to +4.28 h); with the real 168 h schedule and
      `b_shape` estimated the posterior is close to the prior (mean 47.3 h,
      sd 1.9); extending to 192 h shortens it by 1.0-2.0 h; estimating
      `b_shape` costs +1.6 to +2.1 h at the right `n_c`; true `n_c` 1024
      adds +0.9 to +1.7 h.
- [x] **SLURM 32426 — prior arm, done; read 2026-10-26** (`findings.md`, "Single-unit follow-ups"). Submitted 2026-10-23 16:36 (Lucas: prior
      centred at the truth, all 8 cells, 60 reps): the same 480 datasets
      refitted with `cl_prior_center` = 42.844 h (`sd_logit_cl` 1). Tokens end
      `-ptruth`; list `_data/unitsim/study/tasks-prior.txt`; frozen script
      `_data/unitsim/unitsim-run-5.R` (md5 e72c6747…); output into
      `_data/unitsim/study/` beside the main study; ~22 h. Checks
      (`_data/unitsim-check-2026-10-23.txt`): identical data, only
      `mean_logit_cl` differs (1.872 -> 0.092). When it ends: merge with
      `UNITSIM_MODE=merge Rscript --vanilla _data/unitsim/unitsim-run-5.R`,
      then `_scripts/unitsim-read.R` (now keyed by prior; adds the paired
      truth-centred - production contrast).
- [x] **SLURM 32428 — low-synchrony truth, done; read 2026-10-26** (`findings.md`, "Single-unit follow-ups"). Queued 2026-10-24 (Lucas:
      `b_shape` 5.86, the lowest unit posterior mean, MMV048_PartB.2800):
      the main truth with only `b_shape` changed (4.30 at gen 1024), same
      schedules and noise seeds, production prior, all 8 cells, 60 reps.
      Tokens end `-bslow`; list `_data/unitsim/study/tasks-bslow.txt`;
      frozen `_data/unitsim/unitsim-run-6.R` (md5 5fa213d4…). Waits on smoke
      job 32427 (`afterok`; 20 iterations of one `-bslow` chain, after
      32426), so it starts only if the smoke chain is written. Checks
      (`_data/unitsim-check-2026-10-24.txt`): only `b_shape` differs from the
      main truth. ~22 h. Merge with `_data/unitsim/unitsim-run-6.R`; the
      reader adds a bslow - main bias contrast. If 32428 never starts, read
      `_data/unitsim/smoke6/logs/smoke-32427.out`.
- [x] **2026-10-26 — concise report** `reports/unitsim-2026-10-26.html`, published
      privately at https://claude.ai/artifact/AVjgDY5ULD5nmaYVRsb2Fm.
- [ ] **Next step with Lucas** after the 2026-10-26 read: the production
      `cycle_length` prior's 48 h centre is the largest bias source in this
      unit, and a long residual (+0.4 to +1.8 h) remains with the prior at
      the truth. Open: what this implies for the real fit's
      `cl_prior_center` (TODO item under "Hierarchy and model comparison"),
      and whether to test it in the full model (on hold, needs his say-so).
- [x] **SLURM 32432 — read 2026-10-27** (`findings.md`, "Single-unit,
      `b_shape` not mapped"; `_data/unitsim-read-study-2026-10-27.txt`):
      240 of 240 pass; with only the true `n_c` changed (1024, slower
      desynchronisation than the fit's 384) the bias rises by +2.1 to +2.4 h
      at the 192 h window; the longer window no longer shortens the
      estimate. Record of the run follows.
- [x] **SLURM 32432 — `b_shape` not mapped across gen `n_c`**
      (submitted 2026-10-26 15:42, started 15:43; Lucas: the main study
      without the gen 1024 `b_shape` adjustment). Main truth, production
      prior, but at gen `n_c` 1024 `b_shape` stays at 20.10 instead of the
      mapped 9.54, so only the desynchronisation rate differs between gen
      384 and 1024. Gen 384 cells would repeat the main study's fits exactly,
      so only the four gen 1024 cells run: 240 fits, 960 chains, ~11 h
      (half of 32428's 20.5 h). Tokens end `-bconst`; list
      `_data/unitsim/study/tasks-bconst.txt`; frozen
      `_data/unitsim/unitsim-run-7.R` (md5 321638d4…); smoke job 32431
      passed. Checks (`_data/unitsim-check-2026-10-26.txt`): against main gen
      1024 only `b_shape` differs; against main gen 384 the truth is
      identical and only `y` differs. Two of the 16 workers span L3 groups
      (cpuset 5-68), so they may run slower. When it ends: `UNITSIM_MODE=merge
      Rscript --vanilla _data/unitsim/unitsim-run-7.R`, then
      `_scripts/unitsim-read.R` into `_data/unitsim-read-study-<date>.txt`;
      the reader adds bconst gen 1024 − main gen 384 and bconst − main gen
      1024 differences of bias.
- [x] **2026-10-27 — diagnostics of the less-biased fits** (Lucas's question;
      `findings.md`, "Single-unit: can the data pick out"): none flags
      them reliably. Not to be rerun for the `-pwide` fits (Lucas,
      2026-10-27).
- [x] **Report republished 2026-10-27 (version 6)** with the corrected pass
      count and a diagnostics section (Lucas). He does not want the
      diagnostics rerun on the `-pwide` fits.
- [x] **SLURM 32439 — read 2026-11-02** (`findings.md`, "Single-unit
      fixed-pin grid"; `_data/unitsim-read-pins-2026-11-02.txt`): 1193 of
      1200 pass; bias follows the spread mismatch; elpd selection is no
      better than a random pick. Record follows.
- [x] **SLURM 32439 — fixed-pin grid** (submitted and started
      2026-10-29 11:12 after smoke job 32438 passed; Lucas: go, at 75% of
      the node for this grid only, recorded in `CLAUDE.md`): 192 CPUs, 72G,
      24 pinned workers, 4800 chains from `_data/unitsim/study/tasks-pins.txt`,
      frozen `_data/unitsim/unitsim-run-9.R`, truth-centred prior; ~43 h
      from the probe. When it ends: `UNITSIM_MODE=merge Rscript --vanilla
      _data/unitsim/unitsim-run-9.R`; `UNITSIM_DIAG=compute
      UNITSIM_DIAG_MATCH='-pin|-f(288|512)|-fix-rep[0-9]+-ptruth$' Rscript
      --vanilla _scripts/unitsim-diag.R` (the reference fits' diag files
      exist already; pattern also matches them, they are skipped);
      `UNITSIM_PIN_PRIOR=truth Rscript --vanilla _scripts/unitsim-pins-read.R
      > _data/unitsim-read-pins-<date>.txt`. The 75% allowance ends with it.
      Spread formula checked first (`findings.md`, "The total-spread
      formula"): matched pairs agree at 168 h in the model's own population.
- [ ] **Fixed-pin grid — built and checked (Lucas 2026-10-27).**
      Goal (Lucas): fit a range of fixed (`b_shape`, `n_c`), pick the best
      by a model-comparison measure, and see whether it is the least
      biased. Design and reading rule in the `_scripts/unitsim.R` header,
      "FIXED-PIN GRID": pins truth / x2 / half / spread-matched x fit `n_c`
      288 / 384 / 512 x both windows, gen 384, the main study's datasets;
      20 new cells, 1200 fits, 4800 chains (`UNITSIM_TASKS=pins`). Selection
      by highest elpd_loo is the primary read
      (`_scripts/unitsim-pins-read.R`, tested on relabelled fits; elpd from
      `_scripts/unitsim-diag.R` compute with `UNITSIM_DIAG_MATCH`). Checks
      `_data/unitsim-check-pins-2026-10-27.txt`: identical data to the main
      fix fits, pins as designed, Stan accepts `n_c` 288 and 512. **Prior:
      truth-centred** (Lucas 2026-10-28; `UNITSIM_PIN_PRIOR=truth`; checks
      `_data/unitsim-check-pins-2026-10-28.txt`). Frozen
      `_data/unitsim/unitsim-run-9.R` (md5 24049ecf…). **Timing probe SLURM
      32437 submitted 2026-10-28** (Lucas: yes): 4 chains each of
      `w192-g384-fix-rep1-f512-ptruth` and `-f288-ptruth`, full fixed
      length, pinned, 64 CPUs, into `_data/unitsim/probe-pins/` (not part of
      the study). When it ends: `UNITSIM_DIR=_data/unitsim/probe-pins
      UNITSIM_MODE=merge Rscript --vanilla _data/unitsim/unitsim-run-9.R`,
      then per-chain hours from the `sum-*.rds` files' `per_chain`; cost the
      grid (1200 fits) from them. Submit the grid only on Lucas's say-so.
      **Probe read 2026-10-29** (`_data/unitsim-read-pinprobe-2026-10-29.txt`):
      both fits pass; hours per chain 0.10-0.12 at fit `n_c` 288 and
      0.27-0.36 at 512, against 0.20-0.23 at 384 on the same dataset (median
      0.215 over the 240 truth-prior fixed fits). Grid estimate: 960 chains at
      384 x 0.215 + 1920 at 288 x 0.107 + 1920 at 512 x 0.315 = ~1020 chain
      hours, ~64 h (~2.7 days) on 16 pinned workers at half the node.
- [x] **SLURM 32435 — read 2026-10-28** (`findings.md`, "Single-unit wider
      production prior"; `_data/unitsim-read-study-2026-10-28.txt`): 477 of
      480 pass; widening 1.99 → 2.99 h moves the estimate +0.04 to −0.41 h,
      so the truth-centred arm's shift was mostly its centre. Record follows.
- [x] **SLURM 32435 — wider production prior** (submitted and
      started 2026-10-27 09:44; ~21 h). Lucas chose (2026-10-27), instead of
      a flat prior: one weakly informative arm, centred at 48 h (the
      literature value), width capped at 3 h sd in hours: `sd_logit_cl`
      1.49 = 2.99 h, against production's 1.99 h; main truth, all 8 cells,
      60 reps, the main study's datasets. Centre unchanged, so the paired
      wide - production contrast isolates the prior's WIDTH. Tokens end
      `-pwide`; list `_data/unitsim/study/tasks-pwide.txt`; frozen
      `_data/unitsim/unitsim-run-8.R` (md5 eca9ac2a…); smoke job 32434
      passed. Checks (`_data/unitsim-check-2026-10-27.txt`): same `y`, only
      `sd_logit_cl` differs. When it ends: `UNITSIM_MODE=merge Rscript
      --vanilla _data/unitsim/unitsim-run-8.R`, then `_scripts/unitsim-read.R`
      (adds wide - production prior).
- [ ] **Decide the initial age distribution for the simulation recovery
      test** (Lucas, 2026-11-30, deferring it). **2026-12-01: half of this
      is now settled** -- no post-inoculation delay, and the inoculum is all
      circulating at t = 0 (`CLAUDE.md`, settled 2026-12-01). What is left
      is the window width and the mode, which entries 64-68 are measuring on
      the real data; the generator's own choice need not match the fitted
      model's, and sweeping it would make it part of the test rather than a
      blocker. The generator is settled --
      Pak et al. 2024's structure with Kriek/Archer sequestration added,
      `claude/simulation-design.md` -- and so are the true cycle lengths
      (40 and 48 h) and the true PMR values (Greischar and Childs's own:
      6 in their main figures, {2, 4, 8, 16, 32} in their Figure S3 sweep).
      What is NOT settled is what the inoculum's ages look like at t = 0,
      which is the same question entries 55-63 have been circling. The
      recovery test waits on it. NOTE A COLLISION: with burst size 16 the
      generator caps the true PMR below 15.8, so Greischar and Childs's
      16 and 32 are unreachable unless the burst size is raised beyond what
      in vitro supports (`simulation-design.md`, consequence 2).
- [ ] **Score our model against Wockner et al.'s own method on these data.**
      **Never done, and it is the comparison the project's goal requires**
      (`CLAUDE.md`, "GOAL"; Lucas, 2026-11-30). Theirs is a sine-wave fit
      with a cohort-level random effect on phase, giving 38.8 h (95% CI
      38.3-39.2); ours give 39.97 (entry 61), 40.84 (63) and 41.82 h (54).
      Two criteria, both to be fixed before running:
      (a) PREDICTION on held-out observations, using the `hold_out` mask the
      Stan programs already support, rather than PSIS-LOO, which has not
      separated our own variants;
      (b) RECOVERY of a known truth in simulation, which is the stronger
      argument and the one that could show the sine-wave fit is BIASED: our
      own result that the observable period is not the `cycle_length`
      parameter (`CLAUDE.md`, settled 2026-10-07 -- sequestration leaves
      only ~40% of the cycle visible, and convolving that window with a
      broadening right-skewed age distribution shifts the apparent period)
      predicts that a sine-wave fit to the visible oscillation should
      recover something other than the truth. `_scripts/unitsim*` has the
      simulation machinery; a sine-wave fitter would have to be written.
      If that prediction holds in simulation it is the project's result.
- [ ] **Decide which of entries 54, 61 and 63 is the candidate**, under a
      criterion that discriminates. They tie on elpd (differences -1.9 and
      -4.0, se 3.9 and 7.8) and span 1.85 h, so elpd is not it. Entry 63 is
      the only one that converges from dispersed starts, but 13 of 14 units
      put their start outside the ring window, so it is not defensible as
      biology; entry 61 is the best-fitting and most biologically motivated
      but does not converge without being started at its own maximum.
- [x] **SLURM 35506 — entry 62 read 2026-11-26: FAILS the gate, but 5 of 8
      dispersed chains find the good mode** (`findings.md`, "Entries 62 and
      63"). Original note:
- [x] **SLURM 35506 — entry 62** (submitted 2026-11-23), the non-centred
      delay model with **8 chains** and adapt_delta 0.99, asking how often
      dispersed starts find the good mode. If most arrive, entry 61's
      39.97 h stops being conditional on initialisation. Reads the
      `.Rlib-dev` library (cda47a0): **do not reinstall there while it
      runs** -- an install was started there in error on 2026-11-23 and
      stopped before it touched the library (verified: the library still
      shows the 2026-11-20 build and the job sampled throughout). The
      start_dist 4 build went to a SEPARATE `.Rlib-dev2` for that reason.
      Read with `_scripts/read-entry6061.R` extended to 62-63.
- [x] **SLURM 35507 — entry 63 read 2026-11-26: PASSES the gate, 8 of 8
      chains, elpd within 1.9 (se 3.9) of entry 61 and 2.2 of entry 54,
      cycle_length 40.84 h. But 13 of 14 units put their start beyond the
      13 h ring window, so it is the null it was built as, not a ring-only
      model.** Original note:
- [x] **SLURM 35507 — entry 63** (submitted 2026-11-23), the per-unit PHASE
      model (`start_dist` 4): the same shared window slid round the cycle
      instead of the trajectory shifted in time, entry 62's sampler
      settings otherwise, so 62 and 63 differ only in delay against phase.
      Reads `.Rlib-dev2`. Reading: equal fit and equal cycle_length means
      the delay is only setting phase and should be described that way.
      101 unconstrained parameters against entry 61's 87, because a phase
      costs a unit_vector[2] per unit where a delay costs one real; the
      effective count is the same and `p_loo` is the thing to compare.
- [x] **Make the delay model's good mode reachable from dispersed starts.**
      Answered by entry 62: 5 of 8 reach it, but 3 do not, so the gate still
      fails and 39.97 h is still not reportable from that model. The phase
      parameterisation (entry 63) converges instead, at 40.84 h.
      Superseded note:
      Entry 61 shows the mode is a converged posterior that ties entry 54 on
      elpd with 12 fewer parameters and gives cycle_length 39.97 h against
      41.82 h (`findings.md`, "Entry 61"), but its chains were started
      there. Entry 60 reached it from random inits in 2 of 4 chains under
      the non-centred hierarchy. Candidate next run: entry 60's
      specification with 8 chains and/or adapt_delta 0.99, and the gate
      applied only if most chains arrive. Until then **39.97 h is not
      reportable**.
- [x] **SLURM 35505 — entry 61 read 2026-11-23: PASSES the gate**
      (`findings.md`, "Entry 61"): max R-hat 1.017, all four chains at
      `sigma_logit_cl` 0.15-0.18 and cycle_length ~39.97 h, nothing at a
      bound, 63 divergences. Same region entry 60's chains 3-4 found from
      random inits (delays Pearson 0.997, cycle_length mean |difference|
      0.05 h). elpd_diff against entry 54 -4.0 (se 7.8): indistinguishable.
      The first attempt
      (35412_61) FAILED before sampling: `init_file` was written as
      `_data/start-ml-init-59.rds`, but `wockner-fit-pinned.sh` chdirs to
      `_data/`, where paths are relative (`read_csv("wockner-cleaned.csv")`).
      Fixed to `start-ml-init-59.rds` and resubmitted; the log now shows
      "initial values from start-ml-init-59.rds (chain 1 exactly there;
      log-likelihood -766.28)". Read with `_scripts/read-entry6061.R`, which
      skips whichever entry is missing.
- [x] **SLURM 35414 — read 2026-11-23** (`findings.md`, "Freeing the
      sequestration SLOPE as well"): the slope changes the 59 - 54 gap by
      0.58 units, so what remains of the ring-only deficit is not
      schedule-shaped. Entry 54's preferred midpoint moves 3 h when the
      slope is freed and must not be quoted alone.
- [x] **SLURM 35412 — entry 60 read 2026-11-23** (`findings.md`, "Entry 60"):
      fails the gate (max R-hat 16.1, 140 divergences), but chains 3 and 4
      found a tight-hierarchy region (`sigma_logit_cl` 0.15, every trial near
      40 h, nothing at a bound) fitting within 3-5 log-likelihood units of
      entry 54 with 12 fewer parameters, which no chain of entry 59 reached.
      Direct support for "the sampler, not the model".
- [x] **SLURM 35412 — entries 60 and 61** (submitted 2026-11-23, Lucas:
      "1-3"), asking whether entry 59's failure is the SAMPLER or the MODEL.
      Both are otherwise exactly entry 59 (shared Beta on [0, 13] h plus a
      per-unit delay, n_c 384, cap 3, adapt_delta 0.95, max_treedepth 12).
      60 `np_start13delay12_ncp_nc384_t`: NON-CENTRED cycle_length
      hierarchy (`center_cl = 0`), since the good and stuck chains of 54-59
      are told apart by that hierarchy's spread.
      61 `np_start13delay12_mlinit_nc384_t`: chains STARTED AT the
      maximum-likelihood point (`_scripts/start-ml-init.R`,
      `_data/start-ml-init-59.rds`, summed log-likelihood -766.28), chain 1
      exactly there and 2-4 jittered. **DIAGNOSTIC ONLY**: chains started in
      one place can agree without exploring, so a passing R-hat does NOT
      license reporting entry 61's posterior; it licenses a statement about
      why the ordinary fit failed. Read both with `_scripts/read-entry5859.R`
      adapted, or at minimum: gate, per-chain summed log-likelihood against
      59's best draw (-860.7) and its maximum (-766.28), trials at the
      cycle_length bounds, and `sigma_logit_cl` per chain.
      They load the SCRATCH library (cda47a0) through `WOCKFIT_LIB`.
- [x] **SLURM 35414 — 2-D profile of the sequestration schedule** (submitted
      2026-11-23, Lucas: "1-3"). `_scripts/start-seq2.R` / `.sh`: midpoint
      p3 in {15, 17, 18.5802, 20, 22} h x slope p4 in {0.1121, 0.1682,
      0.2242, 0.3363, 0.4484}, both shared, under entries 54, 57 and 59.
      Only the schedule's POSITION was free before; the slope changes the
      transition's width (8.4 h down to 2.1 h) at an essentially constant
      duty cycle, so it is a different degree of freedom. Reading rule in
      the script header, fixed before the run. Entry 59 is conditioned on a
      3 x 3 shared-start grid, whose cost is measured at the reference
      point (rule i). Verified (`_data/start-seq2-check-2026-11-23.txt`).
      Throttled to 24 at once so 80 CPUs of pinned fits plus 48 here is
      exactly the half-node budget. When it ends:
      `SSQ2_MODE=merge Rscript --vanilla _scripts/start-seq2.R > _data/start-seq2-2026-11-23.txt`.
- [x] **SLURM 35396 — rerun of 35357's task 38** (entry 59, SJ733IBSMCS),
      which hit the 24 h wall at 14 of 16 p3 points having saved nothing.
      Split one array task per grid point (`SSQ_P3ONLY`, ~2 h each);
      **Done 2026-11-23**, all 16 points; `_data/start-seq-2026-11-22.txt`
      regenerated and now final for all three models, with the consistency
      check against `start-ml.R` passing for each (`findings.md`, "Profile
      of the sequestration midpoint").
- [x] **SLURM 35357 — read 2026-11-22, entries 54 and 57** (`findings.md`,
      "Profile of the sequestration midpoint"): freeing p3 does NOT rescue
      the ring-only start. 57's peak is 24.67 log-likelihood units below
      54's at equal parameter count, against 29.78 with p3 fixed, so only
      5.1 units of the deficit were the schedule. p3 is barely identified
      under 54's whole-cycle start (2.9 units from 12 to 18.58 h, peak at
      the grid's lower edge) and strongly identified under 57's ring-only
      start (range 118.6, peak at 21 h). Entry 59: peak at 18 h, worth only
      +0.48 over the default, and it beats 57 by 3.12 units at the peaks
      with 12 fewer parameters, so it is the best ring-only-compatible
      model; still 21.55 below 54 (19.1 AIC).
      **Bug found and fixed in merge mode (2026-11-22):** entry 59's
      (alpha, beta) is shared by all 13 trials, but the first merge let each
      trial pick its own, inflating 59's profile. Entries 54 and 57 share
      nothing across trials and were unaffected.
- [x] **SLURM 35357 — profile of the sequestration midpoint p3** (submitted
      2026-11-20, Lucas: "1-2"). `_scripts/start-seq.R` / `.sh`: p3, the
      half-sequestration age fixed at 18.5802 h since Archer and never
      estimated, profiled over 12-26 h under entry 54's whole-cycle start,
      57's ring-only [0, 13] h start, and 59's shared start plus per-unit
      delay; p3 shared by every trial and unit, p4 fixed, priors ignored,
      sds profiled, 13 per-trial maxima summed per grid point. Asks whether
      the ring-only start's 29.8-unit deficit is really about the START or
      about the SCHEDULE the start has to compensate for. Reading rule in
      the script header, fixed before the run; FLATNESS is checked first,
      since a start free over the whole cycle may leave p3 unidentified.
      Verified (`_data/start-seq-check-2026-11-20.txt`): the R forward map
      with free p3 equals the package's series to 4e-16 and reproduces
      `start-ml.R`'s per-trial likelihood at the default p3 to 1e-14.
      Reads the scratch library (cda47a0): do not reinstall it while this
      runs. When it ends:
      `SSQ_MODE=merge Rscript --vanilla _scripts/start-seq.R > _data/start-seq-2026-11-20.txt`.
- [x] **SLURM 35292 — read 2026-11-20** (`findings.md`, "Maximum
      likelihood of the start models"): maxima 54 -747.2, 58 -756.5, 59
      -766.3, 57 -776.9, 55 -781.2. The [0, 13] h window costs 29.8 units at
      equal parameters; reaching 6 h below age 0 recovers 20.4; the delay
      gains 15.0 for 14 parameters. Entry 54's own maximum puts OZ439 and
      KAE609 at the cycle_length bounds. Next step is Lucas's. Record follows.
- [x] **SLURM 35292 — maximum likelihood of the start models** (submitted
      2026-11-20, Lucas: "do 2"). `_scripts/start-ml.R` / `.sh`: entries
      54, 55, 57, 58, 59 maximised by optimiser from many starts per trial
      (55 and 59 profiled over an 8 x 8 (alpha, beta) grid), priors
      ignored, sds profiled; answers how well each model CAN fit without
      relying on chains moving between regions. Reading rule in the script
      header, fixed before the run. R likelihood equals Stan's log_lik to
      5e-12 (`_data/start-ml-check-2026-11-20.txt`). Reads the scratch
      library (cda47a0): do not reinstall it while this runs. When it ends:
      `SML_MODE=merge Rscript --vanilla _scripts/start-ml.R > _data/start-ml-2026-11-20.txt`.
- [x] **SLURM 35290 — read 2026-11-20: BOTH FAIL the gate** (58 max R-hat
      10.1, 59 9.7; `findings.md`, "Entries 58 and 59"). Stuck chains put
      trials at the 50 h bound. 59 contains 55 yet its best draw is 58
      log-likelihood units below 55's, so its failure is a search failure,
      not a verdict on the delay. Next step is Lucas's. Record follows.
- [x] **SLURM 35290 — entries 58 and 59** (submitted 2026-11-20, Lucas:
      "do both"), testing whether 55-57 fail because the 13 h window cannot
      reach the phase the data want. 58 `np_start13below6unit_nc384_t`:
      57 (per-unit mode and concentration) on [-6, 13] h, ages below 0 being
      late schizonts that burst soon after injection (`start_below` 6).
      59 `np_start13delay12_nc384_t`: 55 (one Beta on [0, 13] h shared)
      plus a per-unit post-injection delay flat on [0, 12] h (`start_delay`).
      Both load the SCRATCH library (cda47a0) through `WOCKFIT_LIB`, so **do
      not reinstall into `/home2/lan68/plasmofit/.Rlib-dev`, nor edit
      `_scripts/wockner-fit.R`, while they run.** To read:
      `Rscript --vanilla _scripts/read-entry5859.R > _data/read-entry5859-<date>.txt`
      (gate, per-chain summed log-likelihood against 54's -807.2, trials at
      the `cycle_length` bounds, 58's modes and share below age 0, 59's
      delays and whether they sit at 0 or 12 h, `cycle_length` only if the
      gate passes). Design and validation: `claude/start-dist-design.md`,
      "Below age 0 and a delay".
- [x] **SLURM 35288 — read 2026-11-19: BOTH FAIL the gate** (56 max R-hat
      19.4, 57 13.8; `findings.md`, "Entries 56 and 57";
      `_data/read-entry5657-2026-11-19.txt`). By the reading rule the window,
      not the sharing, is suspect; 57's best region fits 17-18 summed
      log-likelihood units below entry 54 with the same number of start
      parameters. Next step is Lucas's. Record follows.
- [x] **SLURM 35288 — entries 56 and 57** (submitted 2026-11-19,
      Lucas: "do 1-2"), testing why 55 failed. 56 `np_start13mode_nc384_t`
      (`start_dist` 2: a mode per unit, shared concentration) and 57
      `np_start13unit_nc384_t` (`start_dist` 3: both per unit), otherwise
      55's settings. They load the SCRATCH library (fc7db77) through
      `WOCKFIT_LIB`, so **do not reinstall into
      `/home2/lan68/plasmofit/.Rlib-dev`, nor edit `_scripts/wockner-fit.R`,
      while they run.** To read, for each: the gate and per-chain lp__
      first; whether any trial's `cycle_length` sits at 35 or 50 h; summed
      log-likelihood per chain against entry 54's -807.2; then
      `cycle_length`, the per-unit modes against entry 54's per-unit modal
      ages (1.1-11.7 h), and elpd against 54 only if the gate passes. If 56
      passes, the phase hypothesis holds; if only 57 passes, sharing the
      concentration also matters; if neither, the window itself is suspect.
      Design: `claude/start-dist-design.md`, "start_dist 2 and 3".
- [x] **SLURM 35287 — read 2026-11-19: FAILS the gate** (max R-hat 18.3,
      four chains apart, trials' `cycle_length` pinned at 35 and 50 h in
      some chains; `findings.md`, "Entry 55"; `_data/read-entry55-2026-11-19.txt`).
      Not a posterior. Next step is Lucas's. Record of the run follows.
- [x] **SLURM 35287 — `wockner-fit.R` entry 55, `np_start13_nc384_t`**
      (submitted 2026-11-18, Lucas). Production settings of entry
      54 (no_pool, `n_c` 384, `sd_log10_total0` 1, adapt_delta 0.95,
      max_treedepth 12) with the windowed, shared, all-circulating start
      (13 h, cap 3), on the LIVE library (build 037fb6b installed the same
      day). Pinned, 40 CPUs, 32G; entry 54 took ~24 h per chain. **Do not
      edit `_scripts/wockner-fit.R` or `wockner-fit-pinned.sh`, and do not
      reinstall plasmofit, while it runs.** Chain logs
      `_data/wock-pin-55-chain{1..4}.log`; it merges itself and writes
      `wock-fit-`, `wock-data-`, `wock-fit-LOO-` and
      `wock-fit-RES-np_start13_nc384_t.rds`. To read: the R-hat gate first
      (per-chain lp__), then `cycle_length` against entry 54's 41.82 h,
      `start_alpha`/`start_beta` and the implied starting-age sd, and elpd
      against entry 54 (`loo_compare` on the `observation` element of the
      two LOO files).
- [x] **start_dist build on the package repo's `main`** (Lucas, 2026-11-19):
      fast-forwarded to 13db2bd, which is what the live library runs (the
      last commit is a stanc namespace hash regenerated by the install).
      Not pushed. `unitsim-diag.R` and `unitsim-trough.R` now add the three
      start fields to old data lists; their check modes reproduce on the
      live build.
- [x] **Shared, one-sided starting age distribution — built and validated
      in scratch 2026-11-18** (`claude/start-dist-design.md`, "Status").
      The design, as first drafted (Lucas 2026-11-09, chose this before
      refitting at higher `n_c`).
      `claude/start-dist-design.md`: a Beta on [0, `start_window`] in place
      of the wrapped full-cycle Beta, parameterised by mean and
      concentration, SHARED across the 14 units, behind a `start_dist` data
      flag so `start_dist` = 0 reproduces every existing fit. Four decisions
      are open at the end of that file (window width, shared or
      hierarchical, priors, package or scratch copy). Evidence in
      `findings.md`, "The inoculum's ages".
- [ ] **Full-model second study (`_scripts/simstudy2.R`) — ON HOLD. Do not
      run its pilot unless Lucas explicitly says so** (2026-10-21). Built:
      one truth (posterior means of `np_wide_total0_nc384_t`), gen `n_c`
      384 and 1024, fit 384 as that real-data fit, 4 chains x 1000 draws;
      design and reading rule in its header. Check mode not yet completed;
      cost ~0.5-2.6 days pilot, ~3-8 days full (`findings.md`, "Second
      simulation study and single-unit study").
- [x] **DONE 2026-10-20 — full read** (`findings.md`, "Simulation study,
      full read"; `_data/simstudy-read-2026-10-20-v2.txt`): 62 of 205 fits
      pass; 9 of 48 cells readable, none of them gen `n_c` 384 / fit 192;
      readable biases −0.60 to +1.19 h with replicate ranges 1-2 h wide;
      **fit `n_c` 384 − 192 negative in all 12 paired replicates, mean
      −0.55 h**; fixed `b_shape` at fit 384 passes 1 of 25. All jobs ended
      07:35; the 75% allowance has lapsed. The record of how it ran follows.
- [x] **SLURM 30875 — simulation study of `cycle_length` bias**, submitted
      2026-10-15. 48 cells × 5 replicates = 240 fits × 8 chains = 1920
      chain tasks, `--array=1-1920%96` (48 from 2026-10-18), 2 CPUs and 4G each (192 CPUs: the
      75% allowance Lucas gave for this study only). Design and reading rule
      are in the `_scripts/simstudy.R` header: truths A (`pooled_cl`, n_c 96,
      45.012 h) and B (entry 54, n_c 384, per-trial truths); generate × fit
      `n_c` in {192, 384}; true `b_shape` × {0.5, 1, 3}; `b_shape` estimated
      under sd_log_b_shape 1.5 or fixed at the truth. **SLURM 30876** merges
      and runs `simstudy-read.R` once the array ends (`afterany`), writing
      `_data/simstudy-read-<date>.txt`. Estimated 1-3 days at submission, which was wrong: chains fitting at `n_c` 384 average 12.9-13.6 h, at 192 1.8-1.9 h; the 2026-10-18 replay of the remaining queue (`_scripts/simstudy-eta.R`, `_data/simstudy-eta-2026-10-18.txt`) put the chain array's end at Tue 2026-10-20 ~18:00 (10-90%: 15:00-22:00); **superseded by the 2026-10-18 relayout below** (throttle now 48; the fit `n_c` 384 chains moved to pinned jobs 31864/31865). Tasks run the
      frozen copy `_data/simstudy/simstudy-run.R` (md5 526f217f…, =
      commit `4ab83b9`), so `_scripts/simstudy.R` may be edited; **do not
      reinstall the package until the array ends.** Partial read at any
      time: `SIMSTUDY_MODE=merge Rscript --vanilla _scripts/simstudy.R`, then
      the reader.
      **Partial read 2026-10-18** (96 of 240 fits, reps 1-2;
      `findings.md`, "Simulation study, partial read"): 24 of 96 pass; no
      cell readable yet. Fixed `b_shape` at fit `n_c` 384 fails in 23 of
      24 fits, 20 severely, even at the truth. **Lucas chose to cancel the
      still-pending fixed-`b_shape` `n_c` 384 chain tasks** (reps 3-5):
      207 cancelled 2026-10-18, listed in
      `_data/simstudy/fixed384-cancelled-2026-10-18.txt`; the 46 running
      ones were cancelled too, on Lucas's say-so the same day
      (`_data/simstudy/fixed384-cancelled-running-2026-10-18.txt`). Task 1728 escaped both (a parsing slip) and was cancelled separately; it is appended to the first list. Those 12 cells will hold 2 replicates
      plus any rep-3+ fit whose 8 chains had all finished before the cancellation; merge skips fits
      with missing chains, and 30876 still runs (`afterany` counts
      cancelled tasks as ended).
- [x] **Done, 2026-10-18/19: the study's `n_c` 384 chains run ~7x slower per
      gradient than with few chains running** (260 against 38 ms; ~1.8x at 192),
      so most of their 13 h is layout, not model (`findings.md`, "Where the
      simulation study's time goes"; `_data/simstudy-cost-2026-10-18.txt`).
      Lucas's question, a low `n_c` plus a desynchronisation-rate parameter
      to cut fit time, was answered against the existing record
      (`claude/ipm-decision.md`): inside the chain it cannot reach the
      dispersion the data want (Erlang floor); outside it, the only forward
      map we have that separates mesh from dispersion is slower per
      gradient than the chain at 384. **Decided (Lucas): re-run the 192
      pending fit `n_c` 384 chain tasks under the pinned layout.** Built:
      `_scripts/simstudy-pinned.sh` (workers of 4 physical cores claim task
      IDs from `_data/simstudy/pinned-tasks.txt` via `mkdir` locks in
      `_data/simstudy/claims/`) and `_scripts/simstudy-relayout.sh` (drops
      30875's throttle to 48, cancels those tasks, submits a 64-CPU and a
      32-CPU pinned job that wait on enough running 30875 tasks to stay
      within 192 CPUs, and adds both to 30876's dependency; records to
      `_data/simstudy/relayout-<date>.txt`). **Run by Lucas 2026-10-18
      13:34** (`_data/simstudy/relayout-2026-10-18.txt`): 30875 throttle
      48; 192 pending plus 16 running fit `n_c` 384 tasks (929-936,
      945-952, which had run 34-70 min) cancelled and listed in
      `_data/simstudy/pinned-tasks.txt` (208); **pinned jobs 31864** (64
      CPUs, 8 workers; waits on 15 running 30875 tasks) **and 31865** (32
      CPUs, 4 workers; waits on 31); 30876 now waits on 30875, 31864, and
      31865. To do once a pinned job has run 10 min: check its log
      (`_data/simstudy/logs/pin-<job>.out`) for 4 threads, and the first
      chains' ms per gradient. **Checked 2026-10-19 15:04**: 5 threads at
      217-273% CPU; pinned chains median 45.8 ms per gradient and 2.55 h
      against 249.8 ms and 12.9 h packed (`findings.md`;
      `_data/simstudy-pinned-speed-2026-10-19.txt`). 100 of 208 done;
      108 left over 12 workers ~ 23 h, so ~Tue 2026-10-20 14:00. 30875
      (48 f192 running, 17 pending) ends in a few hours and its 96 CPUs then
      sit idle unless a third pinned job takes them. **Lucas submitted it,
      2026-10-19: pinned job 32391** (96 CPUs, 12 workers, same list),
      `afterany:30875`; 30876 now waits on 30875, 31864, 31865, and 32391.
      Rough end: ~Tue 2026-10-20 04:00-05:00 (arithmetic at 2.55 h per
      chain, not a replay).

### Next

- [x] **Decided 2026-10-21 (Lucas): report the simulation study as it
      stands**, no second stage. A 1000-draw refit was costed at ~3.7-7
      days at the half-node budget (all 180 fits outside the fixed-384 arm,
      or only the 119 failing ones, the latter with a second-try selection
      problem). Report: `reports/simstudy-2026-10-21.html`, rewritten the
      same day for Lucas as a reader new to the statistics (what was done
      and why, terms explained), published privately at
      https://claude.ai/artifact/7seQba92rjtufpQgHxWn3H.

- [ ] **Examine the higher-density chains in the two failing free runs**
      (seed 20261013 chain 2, +5.9 to +8.1 `lp__`; seed 20261015 chain 4,
      +3.8 to +5.4). Which parameters differ, and are the passing free runs
      (41.82, 41.79 h) missing a better region? Cheap: reads saved fits.
- [ ] **Extend the `cycle_length` profile down to 35 h** for the three
      profiles with a maximum at the 36.0 h grid edge (KAE609 fixed 15 and
      estimated, MMV048_PartB fixed 15). Question: is the short-period
      region with `b_shape` at its cap a real peak, or does it rise to the
      35 h bound? Cheap: under an hour per task on 1 CPU.
      `cl-profile.R` refuses to overwrite, so the extension needs new output
      names. Source: `_data/cl-profile-read-2026-10-14.txt`.
- [ ] **Do the priors or the hierarchy put MMV048_PIB in its upper
      region?** The likelihood has two peaks of near-equal height (38.5 and
      43.0 h, 0.65 ll units apart, the lower one marginally higher), but the
      pooled pin-15 MCMC puts the trial at 43.01 h. Test, for example, by
      refitting with a different `cl_prior_center` and checking which region
      the chains choose. Ties into the `cl_prior_center` item below.
- [ ] **Decide the `n_c` default.** The ML profile says `cycle_length` is
      stable at **40.93–41.15 h once `n_c` >= 384** and the gains beyond 512
      are under 1.3 ll units over 1130 observations, so the choice is between
      384 and 512 on cost. 96 and 192 are out. The simulation study
      (2026-10-20) adds that on identical simulated data, fitting 384
      instead of 192 shortens `cycle_length` by 0.55 h on average (12 of 12
      paired replicates), and that `b_shape` cannot be fixed at 384 even at
      its true value; it does not say which `n_c` is less biased.
- [x] **Nothing to install.** `conv_series()` was added, measured, and removed
      again (`bba580f`); the package is byte-identical to `8dde0c1`, which is
      what is already in the live library. No reinstall is needed and the
      scratch library `/home2/lan68/plasmofit/.Rlib-dev` has been deleted.
- [x] **Decided: do NOT use `conv_series()` for fitting.** It is 5x slower
      than the Erlang-window series at `n_c` = 96 and 2.8x at 768 (the
      crossover is near `n_c` ~ 14,000), and it is also LESS accurate at high
      `n_c` — 5e-10 at 768 against `mat_exp_series`, which is itself stable to
      3e-16 across step sizes. Keep `use_conv = 0L`. The switch stays as a
      cross-check at `n_c` <= 384, where the two agree to 1e-13 on `log_prob`
      and its gradient.

### Done

- [x] **2026-10-15 — seed probe (SLURM 30858) complete.** Free `b_shape`
      passes the gate in 2 of 4 runs (pin 15: 1 of 5); the two passing runs
      give 41.82 and 41.79 h (mean over 13 trials) and agree within 0.17 h
      per trial. Both free failures are narrow (1-2 quantities) and have one
      chain at HIGHER `lp__` (+4 to +8), not a stuck chain; not yet examined.
      `_data/seed-probe-read-2026-10-15.txt`; `findings.md`, "Seed probe,
      complete".
- [x] **2026-10-14 — `cycle_length` profile (SLURM 30869) read.**
      MMV048_PIB at pin 15: TWO PEAKS, 38.5 and 43.0 h, heights within 0.65
      ll units (lower marginally higher), 5.4-unit dip. Free `b_shape`
      merges them into one peak at 40.0 h with `b_shape` at its 5000 cap.
      MMV048_PartB: free profile flat within 0.5 units over 38.5-43.5 h.
      Control KAE609 free: TWO PEAKS by the rule, via the 36.0 h grid edge.
      `_data/cl-profile-read-2026-10-14.txt`; `findings.md`, "The
      `cycle_length` profile".
- [x] **2026-10-14 — pooled the five pin-15 runs**: mean over trials
      41.29-41.41 h across runs, pooled 41.335; R-hat 1.039 over 20 chains,
      which is dilution, not convergence. `_data/pin15-pooled-2026-10-14.txt`.
- [x] **2026-10-13 — pinned driver adopted** as the standard way to run fits
      (`CLAUDE.md`, "How this project works").
- [x] **2026-10-13 — pinned validation (30856) read**: 12.0x faster
      (3.20 h against 38.52 h); per-trial `cycle_length` |z| < 3 and elpd
      within 2 se, but the gate fails through MMV048_PIB.
      `_data/pinned-validate-2026-10-13.txt`.
- [x] **2026-10-13 — pinned driver built**: `WOCKFIT_MODE` chain/merge in
      `wockner-fit.R`, `_scripts/wockner-fit-pinned.sh`. Entries 49-54 folded
      back into `wockner-fit.R`, copies deleted, threading comment corrected.
- [x] **2026-10-13 — cancelled entry 42** after 3 d 4 h (projected ~180 h
      against a 168 h walltime).
- [x] **2026-10-13 — thread-layout benchmark** (30843-30853): sharing an L3
      group halves speed; best layout ~16 ms per gradient against 83 ms for
      production. `_data/thread-bench-read-2026-10-13.txt`.
- [x] **2026-10-13 — cancelled 30837 (49-53)**: projected to overrun the
      7-day walltime; 49 duplicated converged 43.
- [x] **2026-10-13 — `n_c` = 384 ladder, first read** (43-48, 54): only pin
      15 and free (tuned) converge; free `b_shape` 12.2; pin 15 ties free
      (−0.49, se 4.06); `cycle_length` 41.34 and 41.82 h. Output
      `_data/nc384-ladder-read-2026-10-13.txt`.
- [x] **2026-10-10 — entry 40 reseed (SLURM 30829) read: FAIL**, max R-hat
      7.744. Reader `_scripts/nc-bs400-ladder-read.R`, output
      `_data/nc-bs400-ladder-read-2026-10-10.txt`.
- [x] **2026-10-09 — the age-structure question is answered.** The data
      constrain only the **total** stage spread at the end of the window, not
      how it splits between initial synchrony and accumulated
      desynchronisation. Accumulated spread varies 2.0x (chain) and 4.4x
      (gamma IPM) across rungs while the total varies 12.7% and 23.8%, and
      `b_shape` falls monotonically with the rung in **14 of 14 units**
      (Spearman −1.00). That explains the decay law's unlearnability, the
      profile's saturation, and `b_shape`'s non-identification at once.
- [x] **2026-10-09 — do not build the IPM.** Both profiles SATURATE: upper
      bound on dispersion, no lower bound, so `sigma_d` would come back at a
      boundary rather than as a rate. Non-uniform stage rates do not help
      either — they only ADD dispersion above the Erlang floor, and the data
      want less. The cost argument had already gone when the exact chain
      turned out to be a convolution.
- [x] **2026-10-08/09 — the production ladder converged on a reseed.** SLURM
      30525, `n_c` = 192, `b_shape` 400: max R-hat 1.0432, `lp__` spread 8.3
      across chains against 29635's ~96. **41.203 h**, mean over 13 trials,
      at 5.8% divergences.
- [x] **2026-10-09 — the two-start/eight-start conflict is resolved.**
      `mat_exp_series` said TURNS OVER at 512, the eight-start convolution
      said SATURATES; the forward maps agree to 1e-11, every rung-wise
      difference was >= 0, and the two-start path was 4.10 units short at
      `n_c` = 768. The higher log-likelihood wins.
- [x] Decay-law test (29684): cannot distinguish √ from linear — and now
      explained, since the total spread is nearly fixed across rungs.
- [x] `n_c` = 96 is wrong without any prior: +72.4 ll units in 14 of 14 units.
- [x] Simulation 2x2 (29637): misspecifying `n_c` costs ~1–1.45 h either way.
- [x] The observable period is not the `cycle_length` parameter.
- [x] IPM prototype built and validated: the exact chain is a convolution,
      1e-12 against `mat_exp_series` and 38x faster per trajectory.

## Cycle-length bias (thread 2)

### Next

- [ ] **Decide what cycle-length number to report, and with what
      qualifications.** It is conditional on the `b_shape` pin *and* now on
      `n_c`. Bias-corrected estimates sit in the low 40s under either
      hypothesis about the true `n_c`. The 2026-10-20 simulation study gives
      no usable correction at `n_c` 192 or 384 (readable biases −0.60 to
      +1.19 h, replicate ranges 1-2 h wide; `reports/simstudy-2026-10-21.html`).

### Blocked

- [ ] **All reported cycle lengths** — **blocked on:** the production `n_c`
      ladder, since 2026-10-06.

### Done

- [x] Attributed the bias to `b_shape` (−0.92 h pinned at truth, −0.51 h
      widened; `sd_iRBC` and `log10_total0` carry none).
- [x] Localised the rest: +0.41 h sits in the likelihood with all nuisances
      known, ~0.44 h in prior location.
- [x] Refuted phase-volume, phase-period compensation, bound geometry,
      median-vs-mean, `sd_iRBC`, and MAP as explanations.

## Model structure and misspecification (threads 14, plus censoring)

### Blocked

- [ ] **Per-individual initial density** — **blocked on:** subject-level
      weights from the source trials, since 2026-10-06.
      `wockner-cleaned.csv` has none. The mechanism is real (`para` is a
      concentration, `inoc_size` a count, blood volume differs) but as a free
      random effect it is not estimable: 0.05–0.09 log10 against a per-series
      standard error of 0.217. The version worth doing *computes* it from
      weight via Nadler's equation, at zero free parameters.

### Next

- [ ] **Check the low-end censoring.** `para` has no zeros and a minimum of
      exactly 1.0 across all 1130 observations, with 8.1% below 10 iRBC/mL.
      That looks like a quantitation floor the likelihood does not model.

## Validation and infrastructure (threads 7, 9, 10, 12, 13)

### Next

- [ ] More schedule-simulation replicates — the cheapest way to tighten every
      paired number, including `fix_bshape`'s n_pair = 1.
- [ ] Run `_scripts/test-archer-fit.R` to completion with a full-length fit;
      it has only ever been smoke-tested.

### Blocked

- [ ] **SBC** — **parked** 2026-10-05, not blocked. Unpark only if the
      `fix_bshape` attribution collapses, if a cycle-length number goes into a
      manuscript, or if the model changes structurally. Do not run it merely
      because it is cheap.

### Done

- [x] Build-to-build drift: no detectable drift; the earlier caveat withdrawn.
- [x] Reseeded the two non-converged schedule-simulation replicates.
- [x] Package committed and pushed (`8dde0c1`); generated Rcpp bindings had
      been left at `ocombo_len` while the Stan sources used `ocombo_len_fit`.
- [x] Deleted `.prechange/` scratch (494 MB) after verifying its worktree HEAD
      was an ancestor of `main`.

## Hierarchy and model comparison (threads 6, 8)

### Next

- [ ] **`cl_prior_center`** — decide whether the default moves off 48 h. Now
      entangled with `n_c`: the data pull downward at higher `n_c`, so a prior
      centred at 48 is further off than it looked.
      **New evidence 2026-10-26** (`findings.md`, "Single-unit follow-ups"):
      in MMV048_PIB alone, centring the prior at the truth instead of 48 h
      shortens the estimate by 1.0-2.7 h with `b_shape` estimated. Any new
      centre must be justified without the simulations' truth. That
      contrast also widened the prior from 1.99 to 3.12 h sd in hours
      (same `sd_logit_cl`), so it is centre and width together (findings
      correction, 2026-10-26). Resolved 2026-10-28: widening alone moves it
      +0.04 to −0.41 h, so the shift is mostly the centre.

### Done

- [x] Design A: mask-dependent, so the hierarchy claim is withdrawn.
- [x] Horizon ladder: flat once the non-converged rung is reseeded.
- [x] Design B: argued against as structurally near-rigged; not run.

## Forward map, opened and closed 2026-10-08/09 (thread 15)

### Done

- [x] **The Poisson convolution was ported into the package and removed
      again.** Added as `conv_series()` (`815f3a0`), removed by revert
      (`bba580f`); the package is byte-identical to `8dde0c1`. **Do not
      re-open this without new evidence.** It was proposed on a 394x speedup
      over `mat_exp_series`, which the likelihood never calls — it calls
      `ew_poly_eval`. Through `grad_log_prob` on the real data the convolution
      is 5x SLOWER at `n_c` = 96 and 2.8x at 768, crossover near `n_c` ~
      14,000, and LESS accurate at high `n_c` (5.1e-10 at 768 against a
      `mat_exp_series` stable to 3e-16 across step sizes). Two earlier notes
      here were wrong and are corrected: Stan **does** have an FFT (2.39.0),
      and an `n_c` = 768 production fit is ~3 days, not ~540 h.
- [x] **What it did establish, and which survives the removal.** Two
      independently written forward maps agree to 6.4e-14 on `log_prob` and
      1.7e-13 on its gradient on the real data, and `mat_exp_series` is stable
      to 3e-16 across step sizes. Neither was known before. Scripts in
      `_scripts/` need a package built from `05c9c1f`; outputs are tracked.
