# Fits archer_fit.stan to the Wockner data on the cluster, one configuration
# per array task.
#
# Replaces the earlier wockner-fit.R / wock-fit-2.R / wockner-fit-cnc.R /
# cluster-test-archer-fit.R, which all hand-built the Stan data list. That job
# now belongs to plasmofit::archer_stan_data(), which also validates the input
# and fails early on things the Stan model would otherwise only reject at
# sampler launch.
#
# Add or edit entries in CONFIGS to change what gets run; the array range in
# the sbatch script below has to match its length.
#
#
# First on local machine:
#
# cd ~/GitHub/Cornell/plasmofit-test
# scp ./_scripts/wockner-fit.R ./_data/wockner-cleaned.csv lan68@cbsugreischar.biohpc.cornell.edu:/home2/lan68/plasmofit/wock-fit/
#
# Now on cluster:
#
# cd /home2/lan68/plasmofit/wock-fit
#
# ... using an interactive job:
# srun -N 1 -n 1 -c 4 --mem=8G --array=1 --time=24:00:00 --job-name="wock-fit" --pty R --vanilla
#
# ... using a non-interactive job:
#
# cat << EOF > wockner-fit.sh
# #!/bin/bash -l
#
# #SBATCH --nodes=1
# #SBATCH --ntasks=1
# #SBATCH --array=3-7
# #SBATCH --cpus-per-task=4
# #SBATCH --mem=8G
# #SBATCH --time=2-00:00:00
# #SBATCH --job-name=wock-fit
# #SBATCH --output=wock-fit-%a.out
# #SBATCH --error=wock-fit-%a.err
# #SBATCH --mail-user=lan68@cornell.edu
# #SBATCH --mail-type=END,FAIL
#
# Rscript --vanilla wockner-fit.R
#
# EOF
#
# sbatch wockner-fit.sh
#
# Then when back on local computer:
# cd ~/GitHub/Cornell/plasmofit-test
# scp lan68@cbsugreischar.biohpc.cornell.edu:/home2/lan68/plasmofit/wock-fit/wock-fit-*.rds ./_data/
#



.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")

## WOCKFIT_LIB=<dir> PREPENDS a library, so a fit can be run against a
## different build of plasmofit without disturbing the installed one. The
## reason to want that is thread 6: measuring how much two builds of the SAME
## source disagree needs the old source rebuilt somewhere it cannot clobber
## the current install. Dependencies still resolve from the path above.
lib_env <- Sys.getenv("WOCKFIT_LIB", "")
if (nzchar(lib_env)) {
    if (!dir.exists(lib_env)) stop("WOCKFIT_LIB does not exist: ", lib_env)
    .libPaths(c(lib_env, .libPaths()))
    cat("library override:", lib_env, "\n")
}

suppressPackageStartupMessages({
    library(tidyverse)
    library(rstan)
    library(posterior)
    library(plasmofit)
})


# ------------------------------------------------------------------------ #
# Configurations
# ------------------------------------------------------------------------ #

# Testing whether the cycle-length hierarchy earns its keep (see claude/
# CLAUDE.md "Cycle-length hierarchy: comparison in progress"). archer_fit()'s
# `model` argument (added in plasmofit's pooled-model commit ce991b1) selects
# among Stan programs that all report `log_lik` identically, so fits from
# different `model`s are directly comparable via archer_loo()/
# loo::loo_compare() -- that's the whole point of this run. "settled" data
# overrides otherwise (max_cl = 50, sd_bs_cl = 0.5); see the package's
# archer_stan_data() docs for why.
#
# `no_pool` is the baseline (current default model: R and cycle_length both
# partially pooled per grp_R/grp_cl). `pooled_cl` collapses cycle_length to a
# single value shared by every trial, leaving R hierarchical -- comparing the
# two via loo directly answers whether the cycle-length hierarchy is buying
# anything over a shared value.
#
# Both use default adapt_delta/max_treedepth. plasmofit's chat4 session found
# pooled_cl sampled badly (one chain 53% divergent) on simulated 8-series
# data at default tuning, but that was small-scale, its cause is unresolved
# (the notes and a later conversation disagree on whether the true
# cycle_length in that simulation was pooled or per-series), and real
# Wockner cycle_length only varies ~44.8-45.3 h across trials -- much
# narrower than whatever produced the simulated pathology. Check divergences/
# R-hat in the .out file once this runs; if pooled_cl struggles here too,
# rerun it with adapt_delta/max_treedepth raised rather than assuming it in
# advance.
#
# Entries 3-6 are the cycle-length prior sensitivity check, added after the
# first two runs showed the prior is doing more work than anyone intended.
# `cl_prior_center` defaults to 48 h while the data sit at ~45 h, and
# `sd_logit_cl = 1` is not weak enough for that to be ignorable: the prior
# carries weight 0.079 on no_pool's mu_logit_cl (+0.271 h) and 0.038 on
# pooled_cl's logit_cl (+0.153 h). See claude/CLAUDE.md, "cl_prior_center =
# 48 is doing real work".
#
# Two levers on the same knob: widen the prior (weight -> 0) or move its
# centre onto the data (centre - data -> 0). Widening is the cleaner
# diagnostic since it presumes no answer, so it gets both models; moving the
# centre is the confirmation that the pull is a location effect, and 42
# brackets it by pushing the opposite way.
#
# Do not widen much past 2. The prior is normal on the *logit* scale against
# hard bounds at [min_cl, max_cl]; sd_logit_cl = 3 already puts noticeable
# mass within a few hundredths of an hour of both bounds, which is how the
# max_cl = 55 boundary mode got in. The 3 run is here to find out whether
# boundary attraction comes back, not because it is wanted.
#
# Entries 1-2 are already fit and saved; submit --array=3-7 to run only the
# new ones. They are kept so the baseline stays reproducible.
CONFIGS <- list(
    no_pool        = list(model = "no_pool",   data = list()),
    pooled_cl      = list(model = "pooled_cl", data = list()),
    np_wide_prior  = list(model = "no_pool",   data = list(sd_logit_cl = 2)),
    pl_wide_prior  = list(model = "pooled_cl", data = list(sd_logit_cl = 2)),
    np_center45    = list(model = "no_pool",   data = list(cl_prior_center = 45)),
    np_center42    = list(model = "no_pool",   data = list(cl_prior_center = 42)),
    np_wider_prior = list(model = "no_pool",   data = list(sd_logit_cl = 3)),
    ## Inoculum-anchored log10_total0. `inoc` is interaction(trial, inoc_size),
    ## so inoc_size is constant within every grp_init level by construction.
    ## Predictions to read this against, from wockner-inoc-prior.R on the
    ## unanchored no_pool fit: delta_total0 ~ +0.811 (a factor of 6.47 more
    ## parasites at t = 0 than were inoculated) and R ~ 9.96.
    np_anchor      = list(model = "no_pool",   data = list(inoc_size = "inoc_size")),
    ## The control np_anchor needs. The anchored fit relaxes TWO things at
    ## once: it centres log10_total0 on the inoculum, and it replaces a tight
    ## normal(1, 0.25) with a location that is free to move (delta_total0 has
    ## sd 1). This arm relaxes only the second -- same normal centre of 1, sd
    ## widened to 1, no inoculum information at all. If it reproduces the
    ## anchored fit's elpd and its R, then the gain is the old prior being
    ## wrong and the inoculum adds nothing; if the anchored fit still wins,
    ## the inoculum carries information.
    np_wide_total0 = list(model = "no_pool",   data = list(sd_log10_total0 = 1)),
    ## b_shape gets the same treatment log10_total0 just got. lognormal(2,
    ## 0.5) has median 7.39 against a posterior of 14-19, and in simulation
    ## widening it removes 0.50 h of cycle-length bias while widening
    ## log10_total0 removes none. 10 isolates it on the original baseline; 11
    ## applies it on top of the corrected log10_total0 prior, so the two are
    ## not confounded.
    np_wide_bshape = list(model = "no_pool",   data = list(sd_log_b_shape = 1.5)),
    np_wide_both   = list(model = "no_pool",   data = list(sd_log_b_shape = 1.5,
                                                           sd_log10_total0 = 1)),
    ## The no_pool/pooled_cl hierarchy comparison was decided under the
    ## misspecified log10_total0 prior, so it has to be re-run under a
    ## defensible one before any of it is believed. Paired with 9 and 11.
    pl_wide_total0 = list(model = "pooled_cl", data = list(sd_log10_total0 = 1)),
    pl_wide_both   = list(model = "pooled_cl", data = list(sd_log_b_shape = 1.5,
                                                           sd_log10_total0 = 1)),
    ## ---- the b_shape ladder, 14-18 -------------------------------------
    ## b_shape is the shape of a symmetric Beta over cycle position, so it is
    ## a synchrony parameter and converts to a starting-stage age range (see
    ## findings.md, "What b_shape means biologically"): 14.9 -> 20.4 h on a
    ## ~45 h cycle, which is nearly no synchrony, against ~9 h assumed for
    ## controlled human infection trials in mmcm.pdf Fig. 1 (b_shape ~ 84).
    ##
    ## The panel showed b_shape is unidentified over 15-65 and its effect
    ## collapses with its value (+10 is worth 0.90 h of starting-stage sd at
    ## 15 and 0.074 h at 100), so the honest treatment is not to estimate it
    ## and not to pick one value, but to fix it across a RANGE and report the
    ## sensitivity. Each rung pins b_shape with a tight prior rather than
    ## declaring it data, which would be a package change. sd_log_b_shape =
    ## 0.05 is +-10% at 95%, which at these centres is worth <0.2 h of
    ## starting-stage sd -- pinned for every practical purpose.
    ##
    ## This is NOT the tight_sigma trap (findings.md, "Where the bias is"):
    ## that pinned a HIERARCHICAL SCALE near zero and made a funnel. This
    ## narrows a bounded scalar's own prior, which should sample no worse
    ## than the widened fits and probably better -- they carry the batch's
    ## worst divergences, 3.4-4.0%.
    ##
    ## All five carry the corrected log10_total0 prior, so the ladder is read
    ## against np_wide_total0 (task 9), not against no_pool.
    ##
    ## max_shape is raised 250 -> 400 for ALL five so the 250 rung is not
    ## sitting on the boundary -- max_cl = 55 is what reintroduced a boundary
    ## mode once already. Every rung's prior is far from 400, so the bound is
    ## non-binding throughout and the rungs stay comparable with each other.
    ## They differ from tasks 1-13 in this one respect.
    ##
    ## Prediction, recorded before the runs: relative to np_wide_total0 these
    ## should move cycle_length only ~0.1-0.3 h, because 65 -> 100 narrows the
    ## age range 10.1 -> 8.2 h where 15 -> 65 narrowed it 20.4 -> 10.1 h. A
    ## much larger move means this reasoning is wrong.
    np_bs50        = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           mean_log_b_shape = log(50),
                                                           sd_log_b_shape = 0.05,
                                                           max_shape = 400)),
    np_bs84        = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           mean_log_b_shape = log(84),
                                                           sd_log_b_shape = 0.05,
                                                           max_shape = 400)),
    np_bs100       = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           mean_log_b_shape = log(100),
                                                           sd_log_b_shape = 0.05,
                                                           max_shape = 400)),
    np_bs150       = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           mean_log_b_shape = log(150),
                                                           sd_log_b_shape = 0.05,
                                                           max_shape = 400)),
    np_bs250       = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           mean_log_b_shape = log(250),
                                                           sd_log_b_shape = 0.05,
                                                           max_shape = 400)),
    ## ---- extending the ladder, 19-21 -----------------------------------
    ## elpd was still rising monotonically at the 250 rung (+36.2 against a
    ## free b_shape, and +2.26 against the 100 rung), so 250 is the top of
    ## what was run rather than an optimum. These bracket it.
    ##
    ## 400 and 600 need max_shape above them; 1000 is used for both. That
    ## makes them differ from rungs 14-18 in two things at once, since
    ## max_shape also sets the scale of Stan's bounded transform and so can
    ## move divergences and step size on its own -- and divergences rising
    ## with the pin is one of the ladder's findings. np_bs250_ms1000 is the
    ## control that separates the two: it is rung 18 with max_shape alone
    ## changed, so the difference between it and np_bs250 is what max_shape
    ## is worth, and anything beyond that in 400/600 is the pin.
    ##
    ## An age range of 5.2 h at 250 falls to 4.1 h at 400 and 3.4 h at 600,
    ## against 0.47 h per stage cell -- still several cells wide, so this is
    ## not yet asking the model to resolve below its own discretisation.
    np_bs400       = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           mean_log_b_shape = log(400),
                                                           sd_log_b_shape = 0.05,
                                                           max_shape = 1000)),
    np_bs600       = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           mean_log_b_shape = log(600),
                                                           sd_log_b_shape = 0.05,
                                                           max_shape = 1000)),
    np_bs250_ms1000 = list(model = "no_pool",  data = list(sd_log10_total0 = 1,
                                                           mean_log_b_shape = log(250),
                                                           sd_log_b_shape = 0.05,
                                                           max_shape = 1000)),
    ## ---- 22: the new b_shape-as-data path ------------------------------
    ## Exercises archer_stan_data(b_shape = ) rather than pinning b_shape
    ## with a tight prior. It should reproduce np_bs400 (entry 19): a
    ## lognormal at sd 0.05 is +-10% at 95%, worth under 0.2 h of
    ## starting-stage spread at this centre, so the two are nearly the same
    ## model. That makes np_bs400 the regression target for the new path.
    ##
    ## mean_log_b_shape/sd_log_b_shape are unused when b_shape is data and are
    ## left at their defaults. max_shape only ever bounded b_shape itself, so
    ## it is irrelevant here too, but it is passed at 1000 to match entry 19
    ## exactly rather than leaving one more thing different between them.
    np_bs400_data  = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000)),
    ## ---- Design A, 23-26 -----------------------------------------------
    ## The hierarchy comparison done honestly. Observation-level loo is the
    ## weak test -- a held-out point is pinned by its neighbours whatever the
    ## model -- and trial-level loo is broken here, Pareto k > 0.7 for all 13
    ## units in every model. So mask the last third of every series and score
    ## the four model variants on the held-out window, where cycle-length
    ## error accumulates as phase drift. Each series keeps 3-6 points, so its
    ## initial conditions and error scale stay informed and no_pool can adapt
    ## per trial while pooled_cl cannot.
    ##
    ## Both nuisance priors are at the settings the panel showed are
    ## defensible, so the comparison is not re-run under the misspecified
    ## log10_total0 prior that cost 104.7 elpd, and b_shape is FIXED at the
    ## ladder's plateau rather than estimated -- it is unidentified here and
    ## leaving it free would put a different amount of freedom in each model.
    ## calc_log_lik is on in all four: it is how the held-out points are
    ## scored, and generated quantities computes it for every observation
    ## whether or not it was fitted.
    daA_no_pool    = list(model = "no_pool",    data = list(sd_log10_total0 = 1,
                                                            b_shape = 400,
                                                            max_shape = 1000,
                                                            hold_out = "ho_last_third")),
    daA_pooled_cl  = list(model = "pooled_cl",  data = list(sd_log10_total0 = 1,
                                                            b_shape = 400,
                                                            max_shape = 1000,
                                                            hold_out = "ho_last_third")),
    daA_pooled_R   = list(model = "pooled_R",   data = list(sd_log10_total0 = 1,
                                                            b_shape = 400,
                                                            max_shape = 1000,
                                                            hold_out = "ho_last_third")),
    daA_pooled_both = list(model = "pooled_both", data = list(sd_log10_total0 = 1,
                                                            b_shape = 400,
                                                            max_shape = 1000,
                                                            hold_out = "ho_last_third")),
    ## ---- Design A at a quarter, 27-30 ----------------------------------
    ## Identical to 23-26 except the mask. Running both fractions is what
    ## makes the third defensible: the choice was fixed before any fit ran
    ## and the sensitivity is reported rather than consulted and discarded.
    daQ_no_pool    = list(model = "no_pool",    data = list(sd_log10_total0 = 1,
                                                            b_shape = 400,
                                                            max_shape = 1000,
                                                            hold_out = "ho_last_quarter")),
    daQ_pooled_cl  = list(model = "pooled_cl",  data = list(sd_log10_total0 = 1,
                                                            b_shape = 400,
                                                            max_shape = 1000,
                                                            hold_out = "ho_last_quarter")),
    daQ_pooled_R   = list(model = "pooled_R",   data = list(sd_log10_total0 = 1,
                                                            b_shape = 400,
                                                            max_shape = 1000,
                                                            hold_out = "ho_last_quarter")),
    daQ_pooled_both = list(model = "pooled_both", data = list(sd_log10_total0 = 1,
                                                            b_shape = 400,
                                                            max_shape = 1000,
                                                            hold_out = "ho_last_quarter"))
    ,
    ## ---- the horizon ladder, 31-36 -------------------------------------
    ## Design A gave a mask-dependent answer: pooled_cl is 3.27 log units
    ## behind at the last-third mask and 0.04 behind at the last-quarter.
    ## Decomposing the third-mask fits showed 89% of the deficit sits on the
    ## points the quarter mask ALSO holds out, so it is not a horizon effect
    ## -- the two differ in what the models were TRAINED on.
    ##
    ## This ladder separates those. The masks NEST (k = 1, 2, 3 points from
    ## the end of each series, capped at n - 3 so none keeps fewer than 3),
    ## so the k=1 points are held out by all three rungs. Scoring every rung
    ## on THAT common window holds the scored observations fixed and varies
    ## only how much was withheld from training -- which is the quantity the
    ## decomposition identified and neither Design A mask isolates.
    ##
    ## Two models only. The question is pooled_cl against no_pool; pooled_R
    ## and pooled_both would double the cost to answer a different one.
    daH1_no_pool   = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           hold_out = "ho_k1")),
    daH1_pooled_cl = list(model = "pooled_cl", data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           hold_out = "ho_k1")),
    daH2_no_pool   = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           hold_out = "ho_k2")),
    daH2_pooled_cl = list(model = "pooled_cl", data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           hold_out = "ho_k2")),
    daH3_no_pool   = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           hold_out = "ho_k3")),
    daH3_pooled_cl = list(model = "pooled_cl", data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           hold_out = "ho_k3")),
    ## ---- thread 5: the n_c / b_shape confound, 37-38 --------------------
    ## n_c is the number of sequential exponential compartments, so transit
    ## over one cycle is Erlang(n_c, n_c / cycle_length) and the stage
    ## distribution's sd after k cycles is sqrt(k / n_c) CYCLES. Over the
    ## Wockner window (k = 4.80) that is 0.224 cycles at n_c = 96, 0.158 at
    ## 192, 0.112 at 384. So n_c alone fixes how fast the model lets the
    ## parasites desynchronise -- and check_erlang_window() picks it for
    ## numerical accuracy, never for biology.
    ##
    ## b_shape is the only free synchrony knob, and the chain's own decay
    ## dominates the late-window oscillation amplitude (b_shape 14.9 gives an
    ## initial sd of 0.090 cycles, 65 gives 0.044 -- both far below the 0.224
    ## the chain adds). So if the fixed decay rate is wrong, b_shape is where
    ## that error has to land. fix_bshape showed errors landing in b_shape
    ## propagate to cycle_length at -0.92 h, which is what makes this worth
    ## running rather than merely noting.
    ##
    ## Baseline is np_wide_both (entry 11): same priors, n_c = 96. These
    ## change n_c and nothing else, so the three are a ladder.
    ##
    ## THE PREDICTION, recorded before the fits are run. If b_shape has been
    ## absorbing a too-fast desynchronisation rate, then slowing the decay by
    ## raising n_c should let b_shape FALL back toward the 14-19 the tight
    ## prior gave, monotonically along the ladder. If b_shape is instead
    ## pinned by something real in the data, it should sit at 65+ regardless.
    ## A non-monotonic result means neither and should not be read as either.
    ## Watch cycle_length alongside it: the confound only matters if moving
    ## n_c moves the headline number.
    ##
    ## Cost measured, not guessed: _scripts/nc-sizing.R puts the per-leapfrog
    ## cost at 1.81x going 96 -> 192, so ~2.9 h against np_wide_both's 1.58 h
    ## slowest chain. 384 is extrapolated, not measured.
    np_nc192       = list(model = "no_pool",   data = list(sd_log_b_shape = 1.5,
                                                           sd_log10_total0 = 1,
                                                           n_c = 192L)),
    np_nc384       = list(model = "no_pool",   data = list(sd_log_b_shape = 1.5,
                                                           sd_log10_total0 = 1,
                                                           n_c = 384L)),
    ## ---- thread 5 on the PRODUCTION config, 39-40 -----------------------
    ## 37-38 ran with b_shape ESTIMATED (sd_log_b_shape = 1.5), which is the
    ## right setting for testing the confound -- b_shape has to be free to
    ## move if we are asking whether it absorbs the decay rate. It is not the
    ## configuration this project has settled on: fixing b_shape at 400 gains
    ## +28 to +37 elpd and the ladder plateaus there (findings.md, "The
    ## b_shape ladder").
    ##
    ## 37-38 found that raising n_c moves cycle_length by -3.20 h and gains
    ## 71.8 elpd (se 13.2), and that the n_c = 96 arithmetic is faithful to
    ## 1e-12, so the effect is structural. These two ask the question that
    ## decides whether the headline number is affected: does the n_c effect
    ## SURVIVE when b_shape is pinned and cannot absorb anything?
    ##
    ## Baseline is np_bs400_data (entry 22), n_c = 96, same priors.
    ##
    ## PREDICTION, recorded before the fits run.
    ##   - Effect LARGELY GONE -> the n_c sensitivity was b_shape absorbing a
    ##     wrong decay rate; pinning b_shape removes the channel, and the
    ##     production cycle-length estimate stands.
    ##   - Effect PERSISTS at a similar size -> n_c is misspecified
    ##     independently of b_shape, the production estimate is biased by
    ##     ~3 h, and every cycle-length number in findings.md has to be
    ##     requalified by n_c as well as by the b_shape ladder.
    ##   - Effect LARGER -> b_shape was partly COMPENSATING for the wrong
    ##     decay rate, and pinning it exposes more of the error.
    np_bs400_nc192 = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           n_c = 192L)),
    np_bs400_nc384 = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           n_c = 384L)),
    ## ---- 39-40 retried, 41-42 -------------------------------------------
    ## 39-40 (SLURM 29635) did not converge: max R-hat 6.13 and 8.34, with ONE
    ## chain stuck far below the others -- lp__ -929.0 against -832.3/-833.2/
    ## -836.7 at n_c = 192, and -996.0 against -925.6/-955.3/-957.8 at 384.
    ## The majority chains agreed with each other (cycle_length[1] 42.18,
    ## 42.28, 42.10 with the outlier at 43.09), so the information is probably
    ## there, but a run with a stuck chain is not a posterior and the 3-chain
    ## subset must not be reported as the answer.
    ##
    ## Pinning b_shape is already known to make the geometry harder -- that is
    ## what fix_bshape found in simulation, where two seeds both stalled just
    ## above the gate. Pinning it at 400, which is very tight synchrony, AND
    ## raising n_c appears to compound it. A plausible reading is phase
    ## multimodality: with sharply synchronised parasites and a period that
    ## does not quite match, more than one phase alignment can fit locally,
    ## and b_offset is a unit_vector so those are genuinely separate modes.
    ##
    ## This retry changes two things at once, deliberately, because the aim is
    ## to GET a converged answer rather than to attribute the failure:
    ## adapt_delta 0.95 with max_treedepth 12, and a different seed via
    ## WOCKFIT_SEED in the sbatch. If a chain still sticks at the same lp gap,
    ## the mode is real and should be reported as multimodality rather than
    ## chased with a third configuration.
    np_bs400_nc192_t = list(model = "no_pool", data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           n_c = 192L),
                            control = list(adapt_delta = 0.95,
                                           max_treedepth = 12)),
    np_bs400_nc384_t = list(model = "no_pool", data = list(sd_log10_total0 = 1,
                                                           b_shape = 400,
                                                           max_shape = 1000,
                                                           n_c = 384L),
                            control = list(adapt_delta = 0.95,
                                           max_treedepth = 12)),
    ## ---- b_shape ladder at n_c = 384, 43-48 -----------------------------
    ## Entry 40 failed twice (29635; reseed 30829, 2026-10-10: lp__ by chain
    ## -895.5/-973.1/-1065.3/-954.2, max R-hat 7.74, treedepth saturated in
    ## 34% of transitions). The 400 pin was chosen on a ladder run at
    ## n_c = 96, and since 2026-10-09 it is known that fitted b_shape FALLS as
    ## n_c rises (14 of 14 units), so the pin may not carry to 384.
    ##
    ## Rungs, chosen before any of these fits exist:
    ##   - 50, 100, 250, 600: the rungs of the n_c = 96 ladder that passed the
    ##     gate (84 and 150 dropped; 150 failed it there). 400 is entry 40/42.
    ##   - 15: the prior-free ML screen puts free b_shape at 9-15 at the best
    ##     rungs (n_c >= 384), so the ladder has to reach that region.
    ##   - free: np_wide_total0 with n_c = 384, the fix-vs-estimate reference
    ##     the n_c = 96 ladder was read against.
    ## Pinned as DATA, as in 39-42, not by the tight prior the n_c = 96 ladder
    ## used; np_bs400_data showed the two are nearly the same model.
    ## Default sampler settings, as in entry 40, so that a rung converging
    ## where 400 did not is attributable to the pin and not to tuning.
    ##
    ## PREDICTION, recorded before the fits run.
    ##   - Lower rungs CONVERGE under the settings that failed at 400, and the
    ##     elpd plateau sits BELOW 400 -> the pin is what made 384 hard, and
    ##     the 400 pin is conditional on n_c = 96.
    ##   - Rungs fail regardless of b_shape -> the difficulty is n_c-driven,
    ##     not pin-driven.
    ## Either way cycle_length is reported as its sensitivity across the
    ## converged rungs, not as the value at the best one.
    np_bs15_nc384  = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 15,
                                                           max_shape = 1000,
                                                           n_c = 384L)),
    np_bs50_nc384  = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 50,
                                                           max_shape = 1000,
                                                           n_c = 384L)),
    np_bs100_nc384 = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 100,
                                                           max_shape = 1000,
                                                           n_c = 384L)),
    np_bs250_nc384 = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 250,
                                                           max_shape = 1000,
                                                           n_c = 384L)),
    np_bs600_nc384 = list(model = "no_pool",   data = list(sd_log10_total0 = 1,
                                                           b_shape = 600,
                                                           max_shape = 1000,
                                                           n_c = 384L)),
    np_wide_total0_nc384 = list(model = "no_pool",
                                data = list(sd_log10_total0 = 1, n_c = 384L)),
    ## ---- the same ladder at the tuned sampler settings, 49-53 -------------
    ## Entries 43-47 at entry 42's adapt_delta 0.95 / max_treedepth 12, run
    ## alongside them as insurance in case the default-settings ladder fails
    ## the gate. Run as SLURM 30837 from a copy of this file, since 30830 was
    ## reading it; cancelled unfinished 2026-10-13 (projected to overrun the
    ## 7-day walltime). No output exists for 49-53. Sampler settings
    ## change exploration, not the posterior, so a converged rung here is
    ## comparable with a converged rung at default settings and with 42.
    ## The free rung (48) has no tuned twin.
    np_bs15_nc384_t  = list(model = "no_pool", data = list(sd_log10_total0 = 1,
                                                           b_shape = 15,
                                                           max_shape = 1000,
                                                           n_c = 384L),
                            control = list(adapt_delta = 0.95,
                                           max_treedepth = 12)),
    np_bs50_nc384_t  = list(model = "no_pool", data = list(sd_log10_total0 = 1,
                                                           b_shape = 50,
                                                           max_shape = 1000,
                                                           n_c = 384L),
                            control = list(adapt_delta = 0.95,
                                           max_treedepth = 12)),
    np_bs100_nc384_t = list(model = "no_pool", data = list(sd_log10_total0 = 1,
                                                           b_shape = 100,
                                                           max_shape = 1000,
                                                           n_c = 384L),
                            control = list(adapt_delta = 0.95,
                                           max_treedepth = 12)),
    np_bs250_nc384_t = list(model = "no_pool", data = list(sd_log10_total0 = 1,
                                                           b_shape = 250,
                                                           max_shape = 1000,
                                                           n_c = 384L),
                            control = list(adapt_delta = 0.95,
                                           max_treedepth = 12)),
    np_bs600_nc384_t = list(model = "no_pool", data = list(sd_log10_total0 = 1,
                                                           b_shape = 600,
                                                           max_shape = 1000,
                                                           n_c = 384L),
                            control = list(adapt_delta = 0.95,
                                           max_treedepth = 12)),
    ## ---- 54: the free rung (48) at tuned settings --------------------------
    ## Added 2026-10-10 at Lucas's request, so the fix-vs-estimate reference
    ## has the same insurance as the pinned rungs. SLURM 30842, COMPLETED,
    ## converged (max R-hat 1.024).
    np_wide_total0_nc384_t = list(model = "no_pool",
                                  data = list(sd_log10_total0 = 1, n_c = 384L),
                                  control = list(adapt_delta = 0.95,
                                                 max_treedepth = 12)),
    ## ---- 55: windowed, shared start (start_dist = 1) ----------------------
    ## Added 2026-11-18 (Lucas; claude/start-dist-design.md). The settings of
    ## 54 with the 14 per-unit (b_shape, b_offset) replaced by ONE
    ## Beta(start_alpha, start_beta) on [0, 13] h since invasion, shared by
    ## every unit: a single inoculum, ring-only, and 13 h is the 3D7 ring
    ## stage at these cycle lengths (Smith et al. 2020, Llinas et al. 2006;
    ## _data/ring-stage-window-2026-11-09.txt). Flat priors on both shapes
    ## over [1, 3]. NEEDS THE start_dist BUILD: until it is installed live,
    ## run with WOCKFIT_LIB=/home2/lan68/plasmofit/.Rlib-dev.
    np_start13_nc384_t = list(model = "no_pool",
                              data = list(sd_log10_total0 = 1, n_c = 384L,
                                          start_dist = 1L, start_window = 13,
                                          start_shape_cap = 3),
                              control = list(adapt_delta = 0.95,
                                             max_treedepth = 12)),
    ## ---- 56-57: why 55 failed (Lucas, 2026-11-19) ---------------------------
    ## 55 failed the gate (max R-hat 18.3) with trials' cycle_length at the
    ## 35 and 50 h bounds. Hypothesis: sharing the start took away the
    ## per-unit PHASE that entry 54's b_offset supplied. Both keep 55's 13 h
    ## window, cap 3 and all-circulating start; start_dist 2 and 3 are in the
    ## plasmofit start-dist build (claude/start-dist-design.md).
    ## 56: a MODE per unit, one CONCENTRATION shared -- per-unit phase back,
    ##     the shape of the spread still shared. Tests the hypothesis.
    np_start13mode_nc384_t = list(model = "no_pool",
                                  data = list(sd_log10_total0 = 1, n_c = 384L,
                                              start_dist = 2L, start_window = 13,
                                              start_shape_cap = 3),
                                  control = list(adapt_delta = 0.95,
                                                 max_treedepth = 12)),
    ## 57: a mode AND a concentration per unit -- the window kept, sharing
    ##     dropped. With 56 this separates "shared" from "windowed".
    np_start13unit_nc384_t = list(model = "no_pool",
                                  data = list(sd_log10_total0 = 1, n_c = 384L,
                                              start_dist = 3L, start_window = 13,
                                              start_shape_cap = 3),
                                  control = list(adapt_delta = 0.95,
                                                 max_treedepth = 12)),
    ## ---- 58-59: does the 13 h window fail because it cannot reach the ------
    ## ---- phase the data want? (Lucas, 2026-11-20, "do both") --------------
    ## 55-57 all failed with trials at the cycle_length bounds, 57's best
    ## region 18 summed log-lik units below 54, and entry 54's out-of-window
    ## start mass sits in the cycle's LAST 6 h (read-entry5657, window-mass-
    ## check). Two ways to give the start that phase; both need the plasmofit
    ## start-dist build with start_below/start_delay (scratch, until live):
    ## 58: 57 with the window reaching 6 h BELOW age 0, [-6, 13] h: part of
    ##     the inoculum may be late schizonts that burst soon after injection.
    ##     Breaks the ring-only premise on purpose, to ask whether the data
    ##     demand an early burst.
    np_start13below6unit_nc384_t = list(model = "no_pool",
                                        data = list(sd_log10_total0 = 1, n_c = 384L,
                                                    start_dist = 3L, start_window = 13,
                                                    start_shape_cap = 3, start_below = 6),
                                        control = list(adapt_delta = 0.95,
                                                       max_treedepth = 12)),
    ## 59: 55 (one Beta on [0, 13] h shared by all units, ring-only and
    ##     circulating) plus a per-unit post-injection DELAY, flat on
    ##     [0, 12] h, before development starts: y_obs(t) = y_model(t - delay).
    ##     The start is shared so the delay, not the start, carries each
    ##     unit's phase (a per-unit mode and a per-unit delay would trade off).
    np_start13delay12_nc384_t = list(model = "no_pool",
                                     data = list(sd_log10_total0 = 1, n_c = 384L,
                                                 start_dist = 1L, start_window = 13,
                                                 start_shape_cap = 3, start_delay = TRUE,
                                                 delay_max = 12),
                                     control = list(adapt_delta = 0.95,
                                                    max_treedepth = 12)),
    ## ---- 60-61: is entry 59's failure the SAMPLER or the MODEL? -----------
    ## (Lucas, 2026-11-23, "1-3".) Entry 59's chains sat ~87 summed
    ## log-likelihood units below its own maximum, which the multistart
    ## optimiser found at -766.28 (claude/findings.md, "Maximum likelihood of
    ## the start models"), so they never reached a region its own model
    ## contains. Two ways to ask why; both are otherwise exactly entry 59.
    ## 60: NON-CENTRED cycle_length hierarchy. The 13 per-trial cycle lengths
    ##     are drawn around mu_logit_cl with spread sigma_logit_cl, and in
    ##     the centred form a chain must move sigma and all 13 together to
    ##     change regions. 54-59's good and stuck chains are told apart by
    ##     exactly that spread (findings.md, "The cycle_length hierarchy
    ##     splits the chains of 55-59"), so the centred form is the suspect.
    np_start13delay12_ncp_nc384_t = list(model = "no_pool",
                                         data = list(sd_log10_total0 = 1, n_c = 384L,
                                                     start_dist = 1L, start_window = 13,
                                                     start_shape_cap = 3, start_delay = TRUE,
                                                     delay_max = 12, center_cl = 0L),
                                         control = list(adapt_delta = 0.95,
                                                        max_treedepth = 12)),
    ## 61: chains STARTED AT the maximum-likelihood point
    ##     (_scripts/start-ml-init.R, _data/start-ml-init-59.rds), chain 1
    ##     exactly there and chains 2-4 jittered. DIAGNOSTIC ONLY: chains
    ##     started in one place can agree without having explored anything,
    ##     so a passing R-hat here does NOT license reporting this posterior.
    ##     It licenses a statement about why the ordinary fit failed.
    np_start13delay12_mlinit_nc384_t = list(model = "no_pool",
                                            data = list(sd_log10_total0 = 1, n_c = 384L,
                                                        start_dist = 1L, start_window = 13,
                                                        start_shape_cap = 3, start_delay = TRUE,
                                                        delay_max = 12),
                                            ## path relative to _data/, as
                                            ## read_csv("wockner-cleaned.csv")
                                            ## is: the pinned script chdirs there
                                            init_file = "start-ml-init-59.rds",
                                            control = list(adapt_delta = 0.95,
                                                           max_treedepth = 12)),
    ## ---- 62: can the good mode be FOUND, not just occupied? ---------------
    ## (Lucas, 2026-11-23.) Entry 61 showed the delay model has a converged
    ## mode that ties entry 54 on elpd with 12 fewer parameters and puts
    ## cycle_length at 39.97 h against 41.82 h -- but its chains were started
    ## there. Entry 60 reached the same mode from RANDOM inits in 2 of 4
    ## chains under the non-centred cycle_length hierarchy. This is entry 60
    ## with 8 chains and adapt_delta 0.99, asking how often dispersed starts
    ## arrive. If most do, 39.97 h stops being conditional on initialisation.
    ## MUST be run with WOCKFIT_CHAINS=8 (and --cpus-per-task=64, so eight
    ## whole L3 groups are available to pin to).
    np_start13delay12_ncp_ad99_nc384_t = list(model = "no_pool",
                                              chains = 8L,
                                              data = list(sd_log10_total0 = 1, n_c = 384L,
                                                          start_dist = 1L, start_window = 13,
                                                          start_shape_cap = 3, start_delay = TRUE,
                                                          delay_max = 12, center_cl = 0L),
                                              control = list(adapt_delta = 0.99,
                                                             max_treedepth = 12)),
    ## ---- 63: is the delay really just a PHASE? ----------------------------
    ## (Lucas, 2026-11-23.) Entry 61's per-unit delay shifts the whole
    ## trajectory in TIME, so by observation time t that unit has had
    ## t - delay hours to desynchronise and to burst. start_dist 4 slides the
    ## same shared window to a per-unit PHASE in AGE, wrapping past the
    ## cycle's end, with development running from t = 0, so it has had the
    ## full t hours. The phase comes from a unit_vector, as entry 54's
    ## b_offset does, so a chain can carry it right round the cycle instead
    ## of hitting an interval bound. Same sampler settings as entry 62, so
    ## 62 and 63 differ only in delay against phase.
    ## Reading: equal fit and equal cycle_length means the delay is only
    ## setting phase and should be described as such, which matters because
    ## no post-injection pause beyond about an hour has any support in the
    ## literature (claude/references.md). It gives up the ring-only premise
    ## by construction, so it is a null, not a biological proposal.
    ## NEEDS the start_dist 4 build: WOCKFIT_LIB=/home2/lan68/plasmofit/.Rlib-dev2.
    ## MUST be run with WOCKFIT_CHAINS=8 and --cpus-per-task=64.
    np_start13phase_ncp_ad99_nc384_t = list(model = "no_pool",
                                            chains = 8L,
                                            data = list(sd_log10_total0 = 1, n_c = 384L,
                                                        start_dist = 4L, start_window = 13,
                                                        start_shape_cap = 3, center_cl = 0L),
                                            control = list(adapt_delta = 0.99,
                                                           max_treedepth = 12)),
    ## ---- 64-68: the WINDOW WIDTH ladder -----------------------------------
    ## (Lucas, 2026-12-01, after a collaborator.) THE DELAY THREAD IS CLOSED:
    ## there is no evidence that development pauses after inoculation, so
    ## entries 59, 61 and 62 are not the way forward. What stays is that the
    ## 13 h ring-only window cannot fit these data (entries 55-57 all failed
    ## the gate; the ring-only start costs 29.8 log-likelihood units against
    ## a free start, of which a free sequestration midpoint recovers 5.1 and
    ## a free slope 0.58; entry 63 put 13 of 14 units past 13 h). So widen
    ## the support instead. The whole inoculum is still CIRCULATING at t = 0,
    ## which every start_dist >= 1 start does by construction
    ## (generate_starts_win; validated, _data/start-dist-validate-live-2026-12-01.txt).
    ##
    ## THE CAP MOVES WITH THE WINDOW, and it has to. start_shape_cap bounds
    ## the Beta shapes, so with the window it sets how NARROW the start can
    ## be: Beta(c, c) on [0, w] has sd w / (2 sqrt(2c + 1)). Holding cap 3
    ## while widening to 34 h would make the narrowest attainable start
    ## 6.43 h and put ALL the prior above the firm 5.9 h ceiling (the ages
    ## of a fully asynchronous donor's circulating iRBCs), so the rung would
    ## be misspecified rather than wider. Each cap below is instead chosen
    ## so the PRIOR MEAN sd of the starting ages stays at the 13 h rung's
    ## 2.87 h, making the support the only thing that changes along the
    ## ladder. Cells of that calculation and the alternative are in
    ## claude/findings.md, "The window-width ladder".
    ##
    ##   rung   w (h)   cap    prior mean sd   P(sd > 5.9 h)   narrowest
    ##     64      13     3         2.87 h         0.000         2.46 h
    ##     65      18     7         2.84 h         0.000         2.28 h
    ##     66      24    14         2.87 h         0.003         2.22 h
    ##     67      27    18         2.88 h         0.006         2.21 h
    ##     68      34    30         2.87 h         0.012         2.19 h
    ##
    ## 34 h is the ceiling: archer_stan_data() requires start_window < min_cl
    ## (35 h). Rung 64 is NOT a repeat of entry 55: 55 ran 4 centred chains
    ## at adapt_delta 0.95 and failed the gate, and these run entry 63's
    ## settings (8 chains, non-centred cycle_length, adapt_delta 0.99), so
    ## the ladder attributes any change to the window and not to the sampler.
    ## MUST be run with WOCKFIT_CHAINS=8 and --cpus-per-task=64, two at a
    ## time (--array=64-68%2) to stay inside the half-node budget.
    np_startw13_ncp_ad99_nc384_t = list(model = "no_pool", chains = 8L,
                                        data = list(sd_log10_total0 = 1, n_c = 384L,
                                                    start_dist = 1L, start_window = 13,
                                                    start_shape_cap = 3, center_cl = 0L),
                                        control = list(adapt_delta = 0.99, max_treedepth = 12)),
    np_startw18_ncp_ad99_nc384_t = list(model = "no_pool", chains = 8L,
                                        data = list(sd_log10_total0 = 1, n_c = 384L,
                                                    start_dist = 1L, start_window = 18,
                                                    start_shape_cap = 7, center_cl = 0L),
                                        control = list(adapt_delta = 0.99, max_treedepth = 12)),
    np_startw24_ncp_ad99_nc384_t = list(model = "no_pool", chains = 8L,
                                        data = list(sd_log10_total0 = 1, n_c = 384L,
                                                    start_dist = 1L, start_window = 24,
                                                    start_shape_cap = 14, center_cl = 0L),
                                        control = list(adapt_delta = 0.99, max_treedepth = 12)),
    np_startw27_ncp_ad99_nc384_t = list(model = "no_pool", chains = 8L,
                                        data = list(sd_log10_total0 = 1, n_c = 384L,
                                                    start_dist = 1L, start_window = 27,
                                                    start_shape_cap = 18, center_cl = 0L),
                                        control = list(adapt_delta = 0.99, max_treedepth = 12)),
    np_startw34_ncp_ad99_nc384_t = list(model = "no_pool", chains = 8L,
                                        data = list(sd_log10_total0 = 1, n_c = 384L,
                                                    start_dist = 1L, start_window = 34,
                                                    start_shape_cap = 30, center_cl = 0L),
                                        control = list(adapt_delta = 0.99, max_treedepth = 12)),
    ## ---- 69-72: ONE cycle length for all 13 trials ------------------------
    ## (Lucas, 2026-12-02.) "I have no reason to expect different cycle
    ## lengths." Entries 64-68 all failed the gate and the non-convergence was
    ## ENTIRELY in the per-trial `cycle_length`: the six worst R-hat values in
    ## every rung are cycle_length[j], the start shapes never appear, and at
    ## the 34 h rung six of eight chains agree while one sits at the 50 h
    ## bound and one near 35 h (claude/findings.md, "The window-width ladder,
    ## all five rungs read 2026-12-02"). Restricted to their good-mode chains
    ## the five rungs agree on 40.98-41.19 h with sigma_logit_cl 0.23-0.25.
    ## So the free parameter that is failing is the one the biology does not
    ## ask for. These are entries 64-67 with `model = "pooled_cl"`: a single
    ## logit_cl shared by all 13 trials, normal(mean_logit_cl, sd_logit_cl),
    ## the same prior archer_fit.stan puts on the across-trial mean.
    ##
    ## The data lists are BYTE-IDENTICAL to 64-67's -- `center_cl` is accepted
    ## and ignored by archer_fit_pooled_cl.stan, and is kept at 0 so the only
    ## difference between the pairs is the model. Each pair is therefore a
    ## clean test of whether pooling the cycle length is what lets a shared
    ## windowed start sample.
    ##
    ## 68 (34 h) is deliberately NOT included: Lucas asked for 64-67, and that
    ## rung also has 1101 divergences of 8000 against 11-125 elsewhere.
    ## MUST be run with WOCKFIT_CHAINS=8 and --cpus-per-task=64.
    pcl_startw13_ad99_nc384_t = list(model = "pooled_cl", chains = 8L,
                                     data = list(sd_log10_total0 = 1, n_c = 384L,
                                                 start_dist = 1L, start_window = 13,
                                                 start_shape_cap = 3, center_cl = 0L),
                                     control = list(adapt_delta = 0.99, max_treedepth = 12)),
    pcl_startw18_ad99_nc384_t = list(model = "pooled_cl", chains = 8L,
                                     data = list(sd_log10_total0 = 1, n_c = 384L,
                                                 start_dist = 1L, start_window = 18,
                                                 start_shape_cap = 7, center_cl = 0L),
                                     control = list(adapt_delta = 0.99, max_treedepth = 12)),
    pcl_startw24_ad99_nc384_t = list(model = "pooled_cl", chains = 8L,
                                     data = list(sd_log10_total0 = 1, n_c = 384L,
                                                 start_dist = 1L, start_window = 24,
                                                 start_shape_cap = 14, center_cl = 0L),
                                     control = list(adapt_delta = 0.99, max_treedepth = 12)),
    pcl_startw27_ad99_nc384_t = list(model = "pooled_cl", chains = 8L,
                                     data = list(sd_log10_total0 = 1, n_c = 384L,
                                                 start_dist = 1L, start_window = 27,
                                                 start_shape_cap = 18, center_cl = 0L),
                                     control = list(adapt_delta = 0.99, max_treedepth = 12)),
    ## ---- 73-74: pooled cycle_length WITH a per-unit start ------------------
    ## (Lucas, 2026-12-02.) Entries 69-72 all PASS the gate -- the first
    ## shared windowed start to do so, with zero divergences -- but predict
    ## 43.2 to 52.7 elpd worse than entry 63 (se 11.8), which is 3.7 se and a
    ## real separation. That deficit CANNOT be attributed, because 69-72
    ## differ from entry 63 in two ways at once: the cycle length is pooled
    ## AND the start is one shared shape instead of a per-unit one. The clean
    ## contrast for pooling alone would be 69 against 64, and 64 is not a
    ## posterior.
    ##
    ## These two are each a converged model with ONLY the cycle-length model
    ## changed, so the pooling cost is isolated against both:
    ##   73 = entry 63 (start_dist 4, per-unit wrapped phase, 13 h window)
    ##   74 = entry 54 (start_dist 0, per-unit wrapped Beta, whole cycle)
    ## Each data list is identical to its no_pool twin's, as the reader
    ## asserts. 74 keeps entry 54's adapt_delta 0.95; 73 keeps entry 63's
    ## 0.99. 74 runs 8 chains where entry 54 ran 4, which changes the gate's
    ## strictness and the draw count but not the posterior.
    ##
    ## RUN TIME IS NOT KNOWN. As no_pool these took 35.3 h (63) and 67.5 h
    ## (54) for the longest chain, both at huge leapfrog counts. If pooling
    ## fixes the geometry the way it did for the shared start they will be
    ## quick; if the bad geometry is in the per-unit start parameters instead
    ## they will not. Submit with a generous --time.
    ## MUST be run with WOCKFIT_CHAINS=8 and --cpus-per-task=64.
    pcl_start13phase_ad99_nc384_t = list(model = "pooled_cl", chains = 8L,
                                         data = list(sd_log10_total0 = 1, n_c = 384L,
                                                     start_dist = 4L, start_window = 13,
                                                     start_shape_cap = 3, center_cl = 0L),
                                         control = list(adapt_delta = 0.99,
                                                        max_treedepth = 12)),
    pcl_wide_total0_nc384_t = list(model = "pooled_cl", chains = 8L,
                                   data = list(sd_log10_total0 = 1, n_c = 384L),
                                   control = list(adapt_delta = 0.95,
                                                  max_treedepth = 12)),
    ## ---- 75-76: one R, one cycle_length, per-SERIES inoculum -------------
    ## (Lucas, 2026-12-03.) Two variants of entry 71. Both pool R as well as
    ## cycle_length (archer_fit_pooled_both.stan) and give every one of the
    ## 177 series its own log10_total0, drawn from ONE distribution whose
    ## mean and sd are both estimated: anchor_log10_total0 = 0 for every
    ## group turns the anchor branch into
    ##     log10_total0 ~ normal(delta_total0, sigma_total0)
    ## with delta_total0 ~ normal(0, 1) and sigma_total0 ~ half-normal(0, 1).
    ## sd_bs_total0 is 1 rather than the 0.25 default because entry 71's 14
    ## unit-level means already span 1.35 log10 units, which 0.25 would fight.
    ##
    ## 75 keeps the 27 trial x cohort error groups; 76 estimates ONE sd_iRBC
    ## for all 177 series. That is the only difference between them.
    ## Parameters: 210 and 184, verified in _scripts/grp-t0-validate.R.
    ##
    ## Per-series log10_total0 is affordable because of the grp_t0 split
    ## (package f3046ab): log10_total0 is a pure multiplicative scale on the
    ## trajectory, so it is applied per observation AFTER the deduplication
    ## and does not enter the trajectory combo key.
    ##
    ## n_c 768, not 384: n_c sets the per-cycle CV of one parasite's cycle
    ## duration at 1/sqrt(n_c), and Park et al. (2020)'s two synchronized
    ## replicates put that CV at 3.15% and 4.71%, implying n_c 1009 and 450.
    ## 768 is the midpoint, 3.61%. See claude/findings.md.
    ##
    ## grp_init stays "inoc" (14 levels). With start_dist 1 the start is
    ## shared, so collapsing it to one level is the same model and saves only
    ## 2% per gradient; and archer_stan_data() currently emits dim-less
    ## length-1 vectors for the n_grp_init-sized priors, which Stan rejects
    ## (claude/gotchas.md).
    ##
    ## NEEDS the grp_t0 build: WOCKFIT_LIB=/home2/lan68/plasmofit/.Rlib-t0.
    ## MUST be run with WOCKFIT_CHAINS=8 and --cpus-per-task=64.
    pb_t0series_sd27_nc768 = list(model = "pooled_both", chains = 8L,
                                  data = list(sd_log10_total0 = 1, n_c = 768L,
                                              start_dist = 1L, start_window = 24,
                                              start_shape_cap = 14, center_cl = 0L,
                                              grp_t0 = "id",
                                              anchor_log10_total0 = rep(0, 177),
                                              sd_bs_total0 = 1),
                                  control = list(adapt_delta = 0.99,
                                                 max_treedepth = 12)),
    pb_t0series_sd1_nc768 = list(model = "pooled_both", chains = 8L,
                                 data = list(sd_log10_total0 = 1, n_c = 768L,
                                             start_dist = 1L, start_window = 24,
                                             start_shape_cap = 14, center_cl = 0L,
                                             grp_t0 = "id", grp_sd = "one",
                                             anchor_log10_total0 = rep(0, 177),
                                             sd_bs_total0 = 1),
                                 control = list(adapt_delta = 0.99,
                                                max_treedepth = 12)),
    ## ---- 77-79: the three follow-ups to entry 75 --------------------------
    ## (Lucas, 2026-12-04, "6, then 3-5".) All three keep entry 75's
    ## hierarchical PER-SERIES log10_total0, which the noise-corrected
    ## variance decomposition confirmed is the right resolution: 55.0% of the
    ## corrected variance is WITHIN cohort (_scripts/series-level-decomp.R).
    ##
    ## 77: entry 75 PLUS A PER-COHORT PHASE. No package change was needed.
    ## After the grp_t0 split, grp_init is purely the STARTING AGE
    ## DISTRIBUTION's grouping, and with start_dist 4 the Beta shapes are
    ## still shared (one start_alpha, one start_beta) while phase_vec is
    ## sized n_grp_init. So pointing grp_init at the trial x cohort column
    ## gives 27 phases on one shared start shape, which is exactly the model
    ## the audit's item 4 argued for: the per-series phase sd of 3.51 h is
    ## mostly estimation noise (rms se 2.72 h), and after correction the
    ## WITHIN-cohort component vanishes, so cohort is the resolution the
    ## evidence supports and per-series would be fitting noise.
    ## COST: grp_init is in the trajectory deduplication key, so this is 27
    ## trajectories per gradient against entry 75's 14. Expect roughly twice
    ## entry 75's 4.94 h, and longer if the circular phase parameters mix as
    ## slowly as they did in entries 63, 73 and 74. dof 237.
    pb_t0series_phase27_nc768 = list(model = "pooled_both", chains = 8L,
                                     data = list(sd_log10_total0 = 1, n_c = 768L,
                                                 start_dist = 4L, start_window = 24,
                                                 start_shape_cap = 14, center_cl = 0L,
                                                 grp_init = "obs_error",
                                                 grp_t0 = "id",
                                                 anchor_log10_total0 = rep(0, 177),
                                                 sd_bs_total0 = 1),
                                     control = list(adapt_delta = 0.99,
                                                    max_treedepth = 12)),
    ## 78: the MIDDLE RUNG of the sd_iRBC grouping ladder. Entry 75 has 27
    ## trial x cohort error groups and entry 76 has one; 76 failed the gate
    ## with three modes, and on 76's good-mode chains the single scale costs
    ## 61.4 elpd (se 18.0) and moves cycle_length by 0.698 h
    ## (_scripts/read-7576-goodmode-elpd.R). That says 1 is too few; it does
    ## not say 27 is right. This is 13 groups, trial only. Everything else is
    ## entry 75 exactly. dof 196.
    pb_t0series_sd13_nc768 = list(model = "pooled_both", chains = 8L,
                                  data = list(sd_log10_total0 = 1, n_c = 768L,
                                              start_dist = 1L, start_window = 24,
                                              start_shape_cap = 14, center_cl = 0L,
                                              grp_t0 = "id", grp_sd = "trial",
                                              anchor_log10_total0 = rep(0, 177),
                                              sd_bs_total0 = 1),
                                  control = list(adapt_delta = 0.99,
                                                 max_treedepth = 12)),
    ## 79: ENTRY 71 WITH THE PER-SERIES INOCULUM AND NOTHING ELSE. Entry 75
    ## beat entry 63 by +154.7 elpd (se 26.7) while differing from it in five
    ## ways at once. Entry 71 is the nearest converged relative of 75 -- same
    ## pooled cycle_length, same shared 24 h windowed start -- and differs
    ## from it in three: per-trial rather than pooled R, grp_init-level
    ## rather than per-series log10_total0, and n_c 384 rather than 768.
    ## Changing only the inoculum attributes the gain. The hierarchical form
    ## is entry 75's, not a bare per-series prior: anchor_log10_total0 = 0
    ## for all 177 turns the anchor branch into
    ## log10_total0 ~ normal(delta_total0, sigma_total0), which is what 75
    ## fits. dof 59 - 14 + 177 + 2 = 224.
    pcl_startw24_t0series_nc384 = list(model = "pooled_cl", chains = 8L,
                                       data = list(sd_log10_total0 = 1, n_c = 384L,
                                                   start_dist = 1L, start_window = 24,
                                                   start_shape_cap = 14, center_cl = 0L,
                                                   grp_t0 = "id",
                                                   anchor_log10_total0 = rep(0, 177),
                                                   sd_bs_total0 = 1),
                                       control = list(adapt_delta = 0.99,
                                                      max_treedepth = 12)),
    ## ---- 80-82: the n_c LADDER inside the entry-78 family -----------------
    ## (Lucas, 2026-12-05.) Entry 78 with ONLY n_c changed: 1024, 1536, 384.
    ## Everything else -- pooled_both, per-series hierarchical log10_total0,
    ## shared Beta start on [0, 24 h] cap 14, 13 trial error groups,
    ## adapt_delta 0.99 -- is entry 78 exactly, so these four fits are a
    ## clean one-factor ladder and the data lists differ in `n_c` alone.
    ##
    ## WHY UP, AND WHY THIS WAY. Entry 79 ties entry 78 on elpd, but that is
    ## not evidence the two mesh sizes are equivalent: the 2026-10-09 result
    ## is that both dispersion profiles SATURATE, so the data bound stage
    ## dispersion from above and not below, and a flat elpd above 384 is what
    ## saturation predicts. The choice has to come from outside the data.
    ## Two things outside it point UP. Park et al. (2020) measure the
    ## per-cycle duration CV of 3D7 in two synchronized replicates, implying
    ## n_c 450 and 1009 (claude/references.md). And the single-unit
    ## simulations say the risk is ONE-SIDED (findings.md, "Choosing fit
    ## `n_c` from outside the data"): mean |bias| in cycle_length is 0.69 h
    ## overshooting a 384 truth by a third, 0.79 h correct, and 3.39-3.70 h
    ## undershooting a 1024 truth -- and undershooting biases LONG, which is
    ## the direction of our whole 2.2-2.6 h discrepancy with Wockner et al.
    ##
    ## 82, n_c 384, is the cheap control. No clean real-data n_c contrast has
    ## ever been run inside one model family, and the confounded comparisons
    ## available move the OPPOSITE way to the simulations (768 fits sit at
    ## 41.24-41.36 h against 384's 40.97-41.02, where raising fit n_c
    ## SHORTENS the estimate in simulation, 119 of 119 pairs). 82 settles
    ## whether that is an n_c effect or came from the other things those
    ## pairs differed in.
    ##
    ## COST. Measured from entries 78 and 79, which share everything but n_c
    ## and the R pooling: 14.4 ms per gradient at 384 against 81.5 at 768, so
    ## cost goes as n_c^2.5, NOT the n_c^1.26 of the old series benchmark.
    ## Expect ~0.9 h (384), ~10.5 h (1024), ~29 h (1536) against entry 78's
    ## 5.10 h. All three need --time well past the 3-day default only if
    ## something goes wrong, but the default would not kill them.
    pb_t0series_sd13_nc1024 = list(model = "pooled_both", chains = 8L,
                                   data = list(sd_log10_total0 = 1, n_c = 1024L,
                                               start_dist = 1L, start_window = 24,
                                               start_shape_cap = 14, center_cl = 0L,
                                               grp_t0 = "id", grp_sd = "trial",
                                               anchor_log10_total0 = rep(0, 177),
                                               sd_bs_total0 = 1),
                                   control = list(adapt_delta = 0.99,
                                                  max_treedepth = 12)),
    pb_t0series_sd13_nc1536 = list(model = "pooled_both", chains = 8L,
                                   data = list(sd_log10_total0 = 1, n_c = 1536L,
                                               start_dist = 1L, start_window = 24,
                                               start_shape_cap = 14, center_cl = 0L,
                                               grp_t0 = "id", grp_sd = "trial",
                                               anchor_log10_total0 = rep(0, 177),
                                               sd_bs_total0 = 1),
                                   control = list(adapt_delta = 0.99,
                                                  max_treedepth = 12)),
    pb_t0series_sd13_nc384 = list(model = "pooled_both", chains = 8L,
                                  data = list(sd_log10_total0 = 1, n_c = 384L,
                                              start_dist = 1L, start_window = 24,
                                              start_shape_cap = 14, center_cl = 0L,
                                              grp_t0 = "id", grp_sd = "trial",
                                              anchor_log10_total0 = rep(0, 177),
                                              sd_bs_total0 = 1),
                                  control = list(adapt_delta = 0.99,
                                                 max_treedepth = 12)),
    ## ---- 83-84: THE PER-COHORT START LOCATION, AND ITS CONTROL ----------
    ## (Lucas, 2026-12-08: "okay, build it", then "I assume you are also
    ## going to include a model fit where we use this new parameterization
    ## with a single mu_start_m as well, to gauge how well it performs
    ## compared to the old parameterization?")
    ##
    ## Both are entry 78 with ONE thing changed, the starting age
    ## distribution, through the package's new `start_dist` 5:
    ##
    ##     logit(m[g]) = mu_start_m + sigma_start_m * z_start_m[g]
    ##     start_b[g]  = start_beta           (shared, lower bound 1)
    ##     start_a[g]  = m[g] start_beta / (1 - m[g])
    ##
    ## Group g's mean starting age is 24 * m[g] hours, exposed as
    ## `start_mean_h`, and **`sigma_start_m` is the estimand**: whether
    ## cohorts differ in the age of the parasites they were given.
    ## `start_alpha` is absent -- start_a is positive for every m in (0, 1)
    ## with no lower bound of 1, which is what lets a cohort sit EARLIER as
    ## well as later.
    ##
    ## THE LADDER. 83 has a ONE-LEVEL grp_start, which makes the location
    ## POOLED (sigma_start_m and z_start_m zero-sized), so it has the same
    ## two start parameters as entry 78 -- 196 free parameters, 14
    ## trajectories, about the same 5.10 h. 84 groups by trial x cohort, 27
    ## groups, 224 free parameters and 27 trajectories, about 9.8 h. So
    ##   78 -> 83   the parameterisation and start_alpha freed below 1
    ##   83 -> 84   the hierarchy over 27 trial x cohort groups
    ## and an elpd gain is attributable to one or the other.
    ##
    ## WHY NOT A SUB-WINDOW. The first design was a Beta on [c, c + w] with
    ## c hierarchical, which is dead: no w below 24 h can reproduce the
    ## start these data already fit, because entry 78 sits at 98% of the
    ## sd/mean ceiling that `start_alpha >= 1` imposes
    ## (`_scripts/start-shape-feasible.R`). `start_dist` 5 keeps the full
    ## 24 h window, so no group's support crosses the boundary, and frees
    ## start_alpha below 1 instead -- which is what biology allows, since
    ## Beta(a, b) is U-shaped only when BOTH shapes are below 1.
    ##
    ## WHAT 78 -> 83 IS NOT. It is not a pure relaxation of the bound.
    ## Entry 78's prior is flat on (start_alpha, start_beta) over [1, 14]^2;
    ## 83's is flat on start_beta but normal(mean_start_m, sd_start_m) on
    ## logit(mean age / 24 h). The two cannot be separated, because the
    ## bound at 1 is exactly what makes a flat prior on start_alpha a proper
    ## prior on the location. Measured in
    ## `_scripts/preflight-start-dist5.R` section 7: with the Jacobians off
    ## and every nuisance pinned, 83 exceeds 78 by -0.000064445 where that
    ## one prior statement predicts -0.000064445, a discrepancy of 1.5e-13.
    ## If 83 beats 78 the next question is whether the location prior did
    ## it, which an `sd_start_m` sensitivity answers at 14 trajectories.
    ##
    ## BOTH MUST be run with WOCKFIT_CHAINS=8 and --cpus-per-task=64.
    ##
    ## grp_sd STAYS AT 13 TRIAL GROUPS in both, as in entry 78: splitting
    ## the ERROR by cohort was shown to fit noise (findings.md, observed to
    ## expected spread ratio 1.06). These split the START, a different
    ## quantity. "obs_error" is the trial x cohort column entries 75 and 77
    ## used for grp_sd.
    pb_start1_sd13_nc768 = list(model = "pooled_both", chains = 8L,
                                data = list(sd_log10_total0 = 1, n_c = 768L,
                                            start_dist = 5L, start_window = 24,
                                            start_shape_cap = 14, center_cl = 0L,
                                            grp_t0 = "id", grp_sd = "trial",
                                            grp_start = "one",
                                            anchor_log10_total0 = rep(0, 177),
                                            sd_bs_total0 = 1),
                                control = list(adapt_delta = 0.99,
                                               max_treedepth = 12)),
    pb_start27_sd13_nc768 = list(model = "pooled_both", chains = 8L,
                                 data = list(sd_log10_total0 = 1, n_c = 768L,
                                             start_dist = 5L, start_window = 24,
                                             start_shape_cap = 14, center_cl = 0L,
                                             grp_t0 = "id", grp_sd = "trial",
                                             grp_start = "obs_error",
                                             anchor_log10_total0 = rep(0, 177),
                                             sd_bs_total0 = 1),
                                 control = list(adapt_delta = 0.99,
                                                max_treedepth = 12)),
    ## ---- 85: THE START LOCATION BY TRIAL, 13 GROUPS ----------------------
    ## (Lucas, 2026-12-09, after reading 83 and 84.) Entry 84 with the start
    ## grouped by TRIAL instead of trial x cohort, `grp_start = "trial"`, 13
    ## groups. MUST be run with WOCKFIT_CHAINS=8 and --cpus-per-task=64.
    ##
    ## WHY. Entry 84's 27 good-mode group means are clustered by trial, not
    ## scattered: all three Mefloquine cohorts sit at 1.04-1.77 h with a
    ## within-trial sd of 0.366, all four Piperaquine cohorts at 7.70-11.11.
    ## The noise-corrected decomposition of those means
    ## (`_scripts/diagnose-83-84.R` section 6,
    ## `_data/diagnose-83-84-2026-12-09.txt`) puts **86.8% of the structure
    ## BETWEEN TRIALS** and 13.2% between cohorts within a trial. So the
    ## cohort split is mostly buying parameters, not fit.
    ##
    ## WHAT IT COSTS, which is less than entry 84 rather than more: 13
    ## groups gives 210 free parameters against 84's 224, and `grp_start`
    ## is in the trajectory combo key, so the distinct-trajectory count
    ## falls from 27 to however many (inoculum, trial) pairs there are --
    ## at most 14, since grp_init is already trial x inoculum and trial is
    ## coarser. Expect roughly entry 78's 5.10 h.
    ##
    ## THE CONTRAST. 85 against 84 is the cohort split, at 14 parameters.
    ## 85 against 83 is the trial-level hierarchy itself. If 85 ties 84 on
    ## elpd it is the model to keep, by the same argument that chose 13
    ## trial error groups over 27 trial x cohort ones in entry 78.
    pb_start13_sd13_nc768 = list(model = "pooled_both", chains = 8L,
                                 data = list(sd_log10_total0 = 1, n_c = 768L,
                                             start_dist = 5L, start_window = 24,
                                             start_shape_cap = 14, center_cl = 0L,
                                             grp_t0 = "id", grp_sd = "trial",
                                             grp_start = "trial",
                                             anchor_log10_total0 = rep(0, 177),
                                             sd_bs_total0 = 1),
                                 control = list(adapt_delta = 0.99,
                                                max_treedepth = 12))
)

## ---- 86-105: COHORT-LEVEL K-FOLD FOR ENTRIES 85 AND 84 -----------------
## (Lucas, 2026-12-11: "set up the k-fold by cohort for 84 and 85".)
##
## WHY. Entry 84 beats entry 85 by +18.24 elpd (se 8.02) on
## leave-one-OBSERVATION-out, and that criterion cannot settle it: 84's 27
## start groups hold 14 to 61 observations each, so dropping one leaves 13
## to 60 behind to pin that group's start, and p_loo rises by only 14.6 for
## 14 extra parameters. Holding out a WHOLE COHORT is the test that
## discriminates -- entry 85 then predicts it from its trial-mates, entry 84
## from the hyperprior alone. See `claude/findings.md`, "Why the +18.24 of
## 84 over 85 is not enough to choose between them".
##
## TWO MASKS, BOTH PRE-REGISTERED, as Design A ran both its fractions:
##   kfc<k>  the whole cohort, every observation of it held out. The honest
##           "predict a cohort you have never seen" question. Each held-out
##           series' log10_total0 is then drawn from its hierarchy, so the
##           level is a nuisance common to both models that widens the
##           predictive and costs power.
##   kfa<k>  the same cohort with the EARLIEST observation of each series
##           retained, so the level is anchored and the held-out points test
##           phase and shape. More power; a single early point carries some
##           phase information, so it leaks a little. Neither mask is
##           strictly better, which is why both are specified now rather
##           than one being chosen after seeing an answer.
##
## These are built FROM entries 85 and 84 rather than typed out, so they
## cannot differ from them in anything but the mask and the init file. The
## order is fixed and the configs are APPENDED, so entries 1-85 keep their
## positions. The init file is entry 85's or 84's own validated init: the
## groupings do not change under a mask, so the shapes still match, and
## these fits face the same start_a ~ 78 divergence trap that cost SLURM
## 35763. Run them with WOCKFIT_CHAINS=8.
local({
    .cfgs <- list()
    for (.mask in c("kfc", "kfa")) {
        for (.k in 1:5) {
            for (.src in c("pb_start13_sd13_nc768", "pb_start27_sd13_nc768")) {
                .c <- CONFIGS[[.src]]
                .c$data$hold_out <- sprintf("ho_%s%d",
                                            if (.mask == "kfc") "coh" else "coha", .k)
                .c$init_file <- sprintf("init-%s.rds", .src)
                .nm <- sprintf("%s%d_%s", .mask, .k,
                               sub("^pb_(start\\d+).*$", "\\1", .src))
                .cfgs[[.nm]] <- .c
            }
        }
    }
    CONFIGS <<- c(CONFIGS, .cfgs)
})

## ---- 106: THE `sd_start_m` SENSITIVITY ON ENTRY 85 ---------------------
## (Lucas, 2026-12-13.) Entry 85 with the prior on the start LOCATION
## relaxed from sd 1 to sd 2, and nothing else changed.
##
## WHY. `mu_start_m[1] ~ normal(mean_start_m, sd_start_m)` is in EVERY
## `start_dist` 5 fit -- 83, 85 and 84 alike -- at `mean_start_m` =
## logit(0.25) and `sd_start_m` = 1, which is a 95% prior interval of about
## 1.1 to 16.9 h for the overall mean starting age. It does NOT touch the
## 83 -> 85 -> 84 contrasts, which share it exactly, so it was never a
## threat to the k-fold verdict; it touches the ABSOLUTE start location
## entry 85 reports, and that is a number a reader will ask about.
##
## WHY WIDER AND NOT TIGHTER. The question is whether the posterior is
## prior-driven. Relaxing to sd 2 gives a 95% prior interval of roughly
## 0.16 to 22.7 h, essentially the whole window; if the posterior does not
## move, the data are what is holding the location. A TIGHTER prior moving
## the posterior would show only that a tight prior is tight, which is not
## the same question. One fit, one direction, fixed before it runs.
##
## The init is entry 85's own validated point: the prior change does not
## alter any parameter's shape.
CONFIGS$pb_start13_sdm2_sd13_nc768 <- local({
    .c <- CONFIGS[["pb_start13_sd13_nc768"]]
    .c$data$sd_start_m <- 2
    .c$init_file <- "init-pb_start13_sd13_nc768.rds"
    .c
})

## ---- 107-114: THE FOUR-FOLD K-FOLD FOR ENTRIES 78 AND 85 --------------
## (Lucas, 2026-12-15: "use 4 folds and 4 chains".) The 85-over-78 margin
## has only ever been measured by PSIS-LOO, which is the criterion that put
## entry 84 ahead of entry 85 by +18.24 and reversed to -30.81 once whole
## cohorts were held out. Entry 85 adds 14 group parameters over entry 78,
## so the same artefact applies and the margin is untested.
##
## Cohort-level PSIS-LOO cannot substitute: on entry 85 all 27 cohorts have
## Pareto k > 0.7 and 25 of 27 exceed 1 (median 1.35), so the importance
## ratios have infinite variance and moment matching will not rescue them.
## Refitting is the only route.
##
## FOUR CHAINS, not eight: each chain takes 4 physical cores, so 4 chains is
## 32 SLURM CPUs and four tasks fit the half-node budget at once instead of
## two. The gate is unchanged and a fold that fails it gets re-run at eight.
##
## The rung itself is NOT here -- it needs a model the package does not
## have, and `_scripts/msrung-fit.R` fits it from a standalone-compiled
## program against the SAME `ho_c4_*` masks.
local({
    .cfgs <- list()
    for (.k in 1:4) {
        for (.src in c("pb_t0series_sd13_nc768", "pb_start13_sd13_nc768")) {
            .c <- CONFIGS[[.src]]
            .c$chains <- 4L
            .c$data$hold_out <- sprintf("ho_c4_%d", .k)
            if (.src == "pb_start13_sd13_nc768")
                .c$init_file <- sprintf("init-%s.rds", .src)
            .cfgs[[sprintf("kq%d_%s", .k,
                           if (.src == "pb_t0series_sd13_nc768") "t0series" else "start13")]] <- .c
        }
    }
    CONFIGS <<- c(CONFIGS, .cfgs)
})


# log_lik is needed for loo/waic but roughly triples the size of a stored fit.
# Needed here since the whole point of this run is a loo comparison between
# models -- this is also the first saved fit with it (see CLAUDE.md).
CALC_LOG_LIK <- TRUE

# Fixed, because this posterior is multimodal: without it, two runs differ by
# which mode each chain initializes into and not just by Monte Carlo error.
SEED <- 538065874

## WOCKFIT_SEED=<n> overrides it. The reason to want that is a NULL RUN: two
## fits of identical code and data differing only in the sampler seed, which
## is the only thing a regression test can judge a posterior shift against.
## Comparing a shift to its Monte Carlo standard error is anti-conservative,
## because two runs also differ in step-size and mass-matrix adaptation and
## MCSE does not capture that. Pair it with WOCKFIT_SUFFIX so the null lands
## beside the run it is the null for.
seed_env <- Sys.getenv("WOCKFIT_SEED", "")
if (nzchar(seed_env)) {
    SEED <- as.integer(seed_env)
    if (is.na(SEED)) stop("WOCKFIT_SEED must be an integer")
    cat("sampler seed overridden:", SEED, "\n")
}

## 4 unless WOCKFIT_CHAINS says otherwise (added 2026-11-23 for entry 62,
## which needs more chains to see how often the good mode is found from
## dispersed starts). _scripts/wockner-fit-pinned.sh reads the same variable,
## and a config may record the count it is meant to run with; they are checked
## against each other below.
N_CHAINS <- as.integer(Sys.getenv("WOCKFIT_CHAINS", "4"))
if (is.na(N_CHAINS) || N_CHAINS < 1L) stop("WOCKFIT_CHAINS must be a positive integer")
WARMUP <- 700L
ITER <- 1000L + WARMUP


n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
if (is.na(n_threads)) stop("n_threads cannot be NA")

curr_idx <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")))
if (is.na(curr_idx)) stop("SLURM_ARRAY_TASK_ID must be an integer")
if (curr_idx > length(CONFIGS)) {
    stop("SLURM_ARRAY_TASK_ID ", curr_idx, " exceeds the ", length(CONFIGS),
         " entries in CONFIGS")
}

cfg_name <- names(CONFIGS)[curr_idx]
## the BASE name, before WOCKFIT_SUFFIX is appended below. An init file
## belongs to the config, not to the run, so WOCKFIT_INIT=auto looks for
## init-<base>.rds and a reseed with a new suffix still finds it.
cfg_base <- cfg_name

## WOCKFIT_SUFFIX=<string> appends to every output name for this run, so a
## refit lands BESIDE the existing one instead of overwriting it. Needed for
## any regression test, where the saved fit is the thing being compared
## against: re-running a config under its own name destroys the baseline
## before you can use it. The config itself is unchanged -- same priors, same
## seed -- so two files differing only in this suffix are two runs of the
## same specification.
fit_suffix <- Sys.getenv("WOCKFIT_SUFFIX", "")
if (nzchar(fit_suffix)) {
    cfg_name <- paste0(cfg_name, fit_suffix)
    cat("output suffix:", fit_suffix, "-> writing as", cfg_name, "\n")
}
cfg <- CONFIGS[[curr_idx]]
if (!is.null(cfg$chains) && cfg$chains != N_CHAINS) {
    stop("config ", cfg_name, " is meant to run with ", cfg$chains,
         " chains but WOCKFIT_CHAINS gives ", N_CHAINS)
}

# THREADS. A chain process runs as many threads as CPUs it is allowed, whatever
# threads_per_chain says: neither rstan's setting, STAN_NUM_THREADS, nor
# RcppParallel::setThreadOptions() changed the count (probe 30843-30845). So in
# the default mode four chains share this task's CPUs, oversubscribed. An
# earlier comment here said within-chain threading "measured at roughly 1.0x";
# at n_c = 384 that is wrong -- four threads on four dedicated cores take
# 15.9 ms per gradient against 38.0 ms for one (benchmark 30846-30853,
# claude/findings.md, "Thread-layout benchmark").
#
# WOCKFIT_MODE selects how the chains run:
#   unset    all N_CHAINS chains in this process, as every fit before
#            2026-10-13 was run.
#   chain    ONE chain, number WOCKFIT_CHAIN, saved as
#            wock-chain-<cfg>-<k>.rds. The caller pins the process to its
#            cores (_scripts/wockner-fit-pinned.sh does one L3 group of 4
#            physical cores per chain), and WOCKFIT_THREADS records how many.
#   merge    reads the N_CHAINS chain files, combines them with
#            rstan::sflist2stanfit(), and carries on exactly as the default
#            mode does after sampling: same outputs, same names.
# Chains share SEED and differ in chain_id, as in a multi-chain call.
WOCKFIT_MODE <- Sys.getenv("WOCKFIT_MODE", "")
if (!WOCKFIT_MODE %in% c("", "chain", "merge", "data"))
    stop("WOCKFIT_MODE must be unset, 'chain', 'merge', or 'data'")
threads_per_chain <- as.integer(Sys.getenv("WOCKFIT_THREADS", "1"))
if (is.na(threads_per_chain) || threads_per_chain < 1L)
    stop("WOCKFIT_THREADS must be a positive integer")
options(mc.cores = min(N_CHAINS, max(1L, n_threads %/% threads_per_chain)))


# ------------------------------------------------------------------------ #
# Data
# ------------------------------------------------------------------------ #

paras_df <- read_csv("wockner-cleaned.csv", col_types = "cccdcdd") |>
    # Group for inoculations:
    mutate(inoc = interaction(trial, inoc_size, drop = TRUE) |> paste()) |>
    # Group for observation error:
    mutate(obs_error = interaction(trial, cohort, drop = TRUE) |> paste()) |>
    # Constant column, so a config can collapse a grouping to one level --
    # grp_sd = "one" is a single sd_iRBC for all 177 series.
    mutate(one = "all")

## Design A's hold-out mask: the LAST THIRD of each series, by that series'
## own observation count, at least one point. Configs opt in by naming the
## column; it is simply an unused column otherwise.
##
## Why a third, decided before any fit was run. The design has 4-8
## observations per series, and Design A's logic needs each series to keep
## enough points to inform its initial conditions and error scale while
## cycle-length error shows up as accumulated phase drift in the held-out
## window. Holding out the last half leaves some series with 2 retained
## points, too thin for that, so it is out on the stated criterion rather
## than on what it would produce. A third and a quarter both retain 3-6; a
## third is taken because it scores 306 held-out points against 218, which is
## more power on the comparison. A quarter is the sensitivity to run if the
## answer comes out marginal.
## NOTE: rank(), not arrange(). Ordering the rows here changes the order of
## the group factor levels archer_stan_data() derives, so `sd_iRBC[6]` comes
## to mean a different (trial, cohort) group than it does in every fit made
## before the mask existed -- which silently invalidated thread 6's first
## drift measurement (mean |z| 25.5 against a null of 0.85; see
## claude/gotchas.md). rank() computes the same mask without touching row
## order, so fits made from here on realign with the archive.
paras_df <- paras_df |>
    group_by(id) |>
    mutate(.n_obs_series = n(),
           .time_rank = rank(time, ties.method = "first")) |>
    mutate(ho_last_third = as.integer(
        .time_rank > .n_obs_series -
            pmax(1L, as.integer(floor(.n_obs_series / 3)))),
        ## The pre-registered sensitivity. Both fractions are run so the
        ## fraction cannot be chosen after seeing the answer; a quarter holds
        ## out 218 of 1130 against a third's 306, and both leave every series
        ## 3-6 retained points.
        ho_last_quarter = as.integer(
        .time_rank > .n_obs_series -
            pmax(1L, as.integer(floor(.n_obs_series / 4)))),
        ## Horizon ladder. Fixed k rather than a fraction, so "how far ahead"
        ## is the same question in every series, capped at n - 3 so none is
        ## left with fewer than 3 retained points. These NEST: the k = 1
        ## points are held out by all three, which is what lets every rung be
        ## scored on one common window while only the TRAINING set varies.
        ho_k1 = as.integer(.time_rank >
                           .n_obs_series - pmin(1L, .n_obs_series - 3L)),
        ho_k2 = as.integer(.time_rank >
                           .n_obs_series - pmin(2L, .n_obs_series - 3L)),
        ho_k3 = as.integer(.time_rank >
                           .n_obs_series - pmin(3L, .n_obs_series - 3L))) |>
    ungroup()

## COHORT-LEVEL K-FOLD MASKS, ho_coh1..5 and ho_coha1..5, added 2026-12-11
## for entries 86-105. The fold assignment is defined once in
## `_scripts/kfold-cohort-folds.R` -- 5 folds, every cohort held out exactly
## once, NO TRIAL LOSING TWO COHORTS IN ONE FOLD so entry 85 always keeps a
## trial-mate of whatever it has to predict -- and sourced here rather than
## copied, so the mask the fits use and the assignment the reader reports
## cannot drift apart. `cohort_folds()` returns one row per cohort and does
## not touch `paras_df`'s row order, so the group factor levels
## archer_stan_data() derives are unchanged (see the rank()/arrange() note
## above, and claude/gotchas.md).
##
##   ho_coh<k>   every observation of a fold-k cohort
##   ho_coha<k>  the same, except each series keeps its EARLIEST observation,
##               so its log10_total0 stays anchored
source("../_scripts/kfold-cohort-folds.R", local = TRUE)
.folds <- cohort_folds(paras_df)
paras_df$.fold <- .folds$fold[match(paras_df$obs_error, .folds$obs_error)]
stopifnot(!anyNA(paras_df$.fold))
for (.k in seq_len(K_FOLDS)) {
    paras_df[[sprintf("ho_coh%d", .k)]] <- as.integer(paras_df$.fold == .k)
    paras_df[[sprintf("ho_coha%d", .k)]] <-
        as.integer(paras_df$.fold == .k & paras_df$.time_rank > 1L)
}

## FOUR-FOLD masks, ho_c4_1..4, added 2026-12-15 for the three-way
## comparison of entries 78, 85 and the (mean, spread) rung. Four is the
## FLOOR: no trial may lose two cohorts in one fold and Piperaquine has
## four. A SEPARATE assignment and separate columns, so the five-fold masks
## entries 86-105 were fitted against are untouched.
.folds4 <- cohort_folds(paras_df, K_FOLDS_4)
paras_df$.fold4 <- .folds4$fold[match(paras_df$obs_error, .folds4$obs_error)]
stopifnot(!anyNA(paras_df$.fold4))
for (.k in seq_len(K_FOLDS_4))
    paras_df[[sprintf("ho_c4_%d", .k)]] <- as.integer(paras_df$.fold4 == .k)
rm(.folds, .folds4, .k)

paras_df <- paras_df |>
    select(-.n_obs_series, -.time_rank, -.fold, -.fold4)

## modifyList, not c(): do.call() with a duplicated argument name takes the
## FIRST, so splicing cfg$data onto this list could never override a grouping
## column -- it would be silently ignored. modifyList lets a config set
## grp_sd = "one" or grp_init = "one" and have it take effect. With no
## overrides it returns the base list unchanged, so every existing config
## builds exactly the data list it built before.
d <- do.call(archer_stan_data,
             modifyList(list(data = paras_df,
                             series = "id", time = "time", abundance = "para",
                             grp_init = "inoc", grp_R = "trial", grp_cl = "trial",
                             grp_sd = "obs_error",
                             calc_log_lik = as.integer(CALC_LOG_LIK)),
                        cfg$data))

cat("config:", cfg_name, "| model:", cfg$model, "\n")
cat("  plasmofit from:", dirname(system.file(package = "plasmofit")),
    "| b_shape arg present:",
    "b_shape" %in% names(formals(archer_stan_data)), "\n")
## unlist() + paste() recycles the NAMES against a long value, so a config
## carrying anchor_log10_total0 = rep(0, 177) printed a page of garbage
## (entries 75-76, 2026-12-03). The data list itself was always correct --
## this echo was the only thing wrong -- but the log has to be readable.
## Abbreviate anything longer than four elements.
fmt_override <- function(nm, v) {
    if (length(v) > 4L)
        sprintf("%s = <%s[%d]: %s ...>", nm, class(v)[1], length(v),
                paste(format(utils::head(v, 3), digits = 4), collapse = " "))
    else sprintf("%s = %s", nm, paste(format(v, digits = 4), collapse = " "))
}
if (length(cfg$data) > 0) {
    cat("  data overrides:",
        paste(mapply(fmt_override, names(cfg$data), cfg$data), collapse = ", "),
        "\n")
}
if (length(cfg$control) > 0) {
    cat("  control:",
        paste(mapply(fmt_override, names(cfg$control), cfg$control),
              collapse = ", "), "\n")
}
cat(sprintf("  %d series, %d observations, n_c = %d, dt_full = %g\n",
            d$n_ts, d$n_total_obs, d$n_c, d$dt_full))
cat(sprintf("  groups init/R/cl/sd: %d/%d/%d/%d\n",
            d$n_grp_init, d$n_grp_R, d$n_grp_cl, d$n_grp_sd))
cat(sprintf("  cycle_length in (%g, %g), prior centred at %.2f h, sd_bs_cl %g\n",
            d$min_cl, d$max_cl,
            d$min_cl + (d$max_cl - d$min_cl) * inv_logit(d$mean_logit_cl),
            d$sd_bs_cl))
if (!is.null(d$hold_out))
    cat(sprintf("  hold_out: %d of %d observations masked (%.1f%%), %d series fully masked\n",
                sum(d$hold_out), length(d$hold_out),
                100 * mean(d$hold_out), sum(tapply(d$hold_out,
                    rep(seq_len(d$n_ts), d$n_obs), function(v) all(v == 1))))) 


# ------------------------------------------------------------------------ #
# Fit
# ------------------------------------------------------------------------ #

## WOCKFIT_MODE=data builds the data list, writes it and stops before any
## sampling. Added 2026-12-11 so a new config -- the cohort k-fold masks,
## entries 86-105 -- can be checked against the driver that will actually
## run it instead of against a copy of its data-building code.
if (WOCKFIT_MODE == "data") {
    write_rds(d, sprintf("wock-data-%s.rds", cfg_name))
    cat("\ndata mode: wrote wock-data-", cfg_name, ".rds; not sampling\n", sep = "")
    quit(save = "no")
}

chain_path <- function(k) sprintf("wock-chain-%s-%d.rds", cfg_name, k)

## Optional explicit initial values (cfg$init_file, added 2026-11-23 for
## entry 61). The file holds one Stan init list; chain 1 starts exactly
## there and later chains are jittered, so the chains are not identical and
## R-hat still measures something. The jitter is applied on the CONSTRAINED
## scale with explicit clamping, and the hierarchical means and spreads are
## recomputed from the jittered per-group values so the init stays coherent.
## WOCKFIT_INIT=auto uses _data/init-<cfg_name>.rds when it is there, which
## lets a config be RESEEDED from an explicit point without editing the
## config itself -- added 2026-12-09 for the entry 83/84/85 reseeds, where
## 1 chain of 8 and 2 of 8 had left the model entirely (findings.md,
## "Entries 83 and 84 fitted: both FAIL the gate"). cfg$init_file still
## works and takes precedence.
INIT_FILE <- cfg$init_file
if (is.null(INIT_FILE) && identical(Sys.getenv("WOCKFIT_INIT"), "auto")) {
    cand <- sprintf("init-%s.rds", cfg_base)
    if (file.exists(cand)) INIT_FILE <- cand
}

## the jitter itself lives in _scripts/make-init-fn.R so that the builder
## that validates it cannot drift from the driver that uses it; see that
## file's header for what the drift cost on 2026-12-09.
source("../_scripts/make-init-fn.R", local = TRUE)
make_init <- function(k)
    jitter_init(readRDS(INIT_FILE)$init, k, SEED, d$start_dist,
                d$start_shape_cap, d$delay_max)

init_arg <- NULL
if (!is.null(INIT_FILE)) {
    if (!file.exists(INIT_FILE)) stop("init file not found: ", INIT_FILE)
    z <- readRDS(INIT_FILE)
    cat("  initial values from", INIT_FILE,
        sprintf("(chain 1 exactly there; log-likelihood %.2f)\n",
                if (is.null(z$ll)) NA_real_ else z$ll))
}

if (WOCKFIT_MODE == "chain") {
    k <- suppressWarnings(as.integer(Sys.getenv("WOCKFIT_CHAIN")))
    if (is.na(k) || k < 1L || k > N_CHAINS)
        stop("WOCKFIT_CHAIN must be an integer in 1..", N_CHAINS)
    cat(sprintf("chain mode: chain %d of %d, %d thread(s), cpus %s\n", k, N_CHAINS,
                threads_per_chain,
                sub(".*:\\s*", "", grep("Cpus_allowed_list",
                                        readLines("/proc/self/status"), value = TRUE))))
    fk <- do.call(archer_fit, c(
        list(d, model = cfg$model, chains = 1L, iter = ITER,
             warmup = WARMUP, seed = SEED, chain_id = k,
             threads_per_chain = threads_per_chain, control = cfg$control),
        if (!is.null(INIT_FILE)) list(init = list(make_init(k)))))
    write_rds(list(fit = fk, data = d, chain = k, seed = SEED), chain_path(k))
    cat("\nFinished chain", k, "of", cfg_name, "\n")
    print(rstan::get_elapsed_time(fk))
    quit(save = "no")
}

if (WOCKFIT_MODE == "merge") {
    paths <- vapply(seq_len(N_CHAINS), chain_path, character(1))
    if (!all(file.exists(paths)))
        stop("merge: missing chain files: ", paste(paths[!file.exists(paths)], collapse = ", "))
    parts <- lapply(paths, readRDS)
    ## Every chain must have been built from the same data and seed as this
    ## process would build, or the merged fit mixes specifications.
    for (pt in parts) stopifnot(identical(pt$data, d), pt$seed == SEED)
    stopifnot(identical(vapply(parts, `[[`, integer(1), "chain"), seq_len(N_CHAINS)))
    f <- rstan::sflist2stanfit(lapply(parts, `[[`, "fit"))
    rm(parts)
    cat("merge mode: combined", N_CHAINS, "chain files\n")
} else {
    f <- do.call(archer_fit, c(
        list(d, model = cfg$model, chains = N_CHAINS, iter = ITER,
             warmup = WARMUP, seed = SEED,
             threads_per_chain = threads_per_chain, control = cfg$control),
        if (!is.null(INIT_FILE)) list(init = lapply(seq_len(N_CHAINS), make_init))))
}

write_rds(f, sprintf("wock-fit-%s.rds", cfg_name))
write_rds(d, sprintf("wock-data-%s.rds", cfg_name))

cat("\nFinished", cfg_name, "\n")
print(rstan::get_elapsed_time(f))
cat("\n-------------------------------------\n")
cat(cfg_name,
    "| leapfrog", round(mean(rstan::get_num_leapfrog_per_iteration(f)), 1),
    "| div", sum(rstan::get_divergent_iterations(f)), "\n")


## loo objects, saved rather than just printed: loo_compare() needs the
## objects themselves, and recomputing them needs log_lik, which we may not
## keep. Done first, right after f/d are saved, so the actual point of this
## run (the loo comparison) survives even if a diagnostic below turns out
## fragile for a model it wasn't written for.
if (CALC_LOG_LIK && requireNamespace("loo", quietly = TRUE)) {
    loos <- list(observation = archer_loo(f, d),
                 trial       = archer_loo(f, d, by = "grp_cl"))
    write_rds(loos, sprintf("wock-fit-LOO-%s.rds", cfg_name))
    for (nm in names(loos)) {
        k <- loo::pareto_k_values(loos[[nm]])
        cat(sprintf("\nloo (%s): elpd %.1f (se %.1f), %d units, %d with k > 0.7\n",
                    nm, loos[[nm]]$estimates["elpd_loo", "Estimate"],
                    loos[[nm]]$estimates["elpd_loo", "SE"], length(k), sum(k > 0.7)))
    }
    cat("\nNote: leaving out a whole trial perturbs the posterior much more than\n",
        "leaving out one observation, so high Pareto k here is expected and means\n",
        "the approximation, not the model, is failing. A trustworthy answer at\n",
        "that grouping needs K-fold refitting.\n", sep = "")
}


# ------------------------------------------------------------------------ #
# Diagnostics that need a live DSO, so they have to happen here rather than
# after the fit is written out and reloaded elsewhere.
#
# Which R/cycle_length parameters exist depends on `cfg$model`: pooled_R
# replaces mu_logit_R/sigma_logit_R/eta_R with a single logit_R, and
# pooled_cl does the same for cycle_length (mu_logit_cl/sigma_logit_cl/
# eta_cl -> logit_cl). Generated quantities (R, cycle_length, b_offset, ...)
# are identically shaped across all four models, so only the code that
# touches parameters directly needs to branch on the model.
# ------------------------------------------------------------------------ #

r_pars_for  <- function(model) {
    if (model %in% c("pooled_R", "pooled_both")) "logit_R"
    else c("mu_logit_R", "sigma_logit_R", "eta_R")
}
cl_pars_for <- function(model) {
    if (model %in% c("pooled_cl", "pooled_both")) "logit_cl"
    else c("mu_logit_cl", "sigma_logit_cl", "eta_cl")
}
## The inoculum anchor adds two free parameters, declared array[total0_anchor]
## and so zero-sized when it is off. unconstrain_pars() needs EVERY free
## parameter, so omitting them would fail on an anchored fit -- after the
## sampling is already paid for.
anchor_pars_for <- function(data) {
    if (isTRUE(as.integer(data$total0_anchor) == 1L))
        c("delta_total0", "sigma_total0") else character(0)
}
## Since b_shape became optionally-data, the PARAMETER is `b_shape_free` and
## `b_shape` is a transformed parameter assembled from it or from the data.
## unconstrain_pars() wants the parameter, and passing it a transformed one
## errors. Models compiled before that change still have `b_shape` as the
## parameter, so pick whichever this fit actually has -- fit@model_pars lists
## transformed parameters too, so the presence of `b_shape` cannot settle it
## and `b_shape_free` has to be the thing tested for.
bshape_par_for <- function(fit) {
    if ("b_shape_free" %in% fit@model_pars) "b_shape_free" else "b_shape"
}

## start_alpha/start_beta exist only in fits from the start_dist build
## (2026-11, claude/start-dist-design.md); zero-sized unless start_dist = 1.
## start_dist 5 adds mu_start_m, sigma_start_m and z_start_m. They were
## missing here when entries 83 and 84 first ran, which cost both of them
## their RES file: the fit, the data list and the LOO all wrote, then
## grad_time() -> unconstrain_pars() failed with "variable does not exist;
## variable name=mu_start_m". intersect() keeps this safe for every earlier
## fit, whose model_pars do not contain them.
start_pars_for <- function(fit) intersect(c("start_alpha", "start_beta", "start_mode", "start_conc",
                                            "delay", "phase_vec",
                                            "mu_start_m", "sigma_start_m", "z_start_m"),
                                          fit@model_pars)
par_block_for <- function(model, fit, data = d) {
    c(bshape_par_for(fit), "b_off_vec", start_pars_for(fit), "log10_total0",
      r_pars_for(model), cl_pars_for(model), "z_sd_iRBC",
      anchor_pars_for(data))
}

## one draw as a named list shaped the way unconstrain_pars expects.
##
## unconstrain_pars() needs an entry for EVERY parameter the model declares,
## including ones declared array[0] and therefore zero-sized. Since the
## inoculum anchor was added, archer_fit.stan always declares delta_total0 and
## sigma_total0, so a fit with the anchor OFF still needs them present at
## length 0 -- otherwise "variable does not exist". Fits compiled before that
## change do not declare them at all, so they are added only when the fit says
## it has them.
draw_as_list <- function(fit, pars, i = 1L) {
    dr <- rstan::extract(fit, pars = pars, permuted = TRUE)
    out <- lapply(dr, function(x) {
        d <- dim(x)
        if (length(d) == 1L) x[i]
        ## array(), not x[i, ]: a length-one container (array[1] real, as the
        ## anchor's delta_total0 and sigma_total0 are declared) would otherwise
        ## come back as a bare scalar with no dim, and unconstrain_pars() reads
        ## dims from the object -- "dims declared=(1); dims found=()".
        else if (length(d) == 2L) array(x[i, ], d[2])
        else array(x[i, , ], d[-1])
    })
    ## Zero-sized parameters contribute no draws, so rstan::extract returns
    ## nothing for them -- but unconstrain_pars() still needs an entry or it
    ## fails with "variable does not exist". b_shape_free is zero-sized
    ## whenever b_shape was supplied as data, exactly as delta_total0 and
    ## sigma_total0 are whenever the anchor is off.
    ## b_off_vec is zero-sized, and start_alpha/start_beta are not, when
    ## start_dist = 1, and the reverse when it is 0. The declared dims come
    ## from par_dims: b_off_vec is (0, 2), not (0).
    for (nm in intersect(c("delta_total0", "sigma_total0", "b_shape_free",
                           "b_off_vec", "start_alpha", "start_beta",
                           "start_mode", "start_conc", "delay", "phase_vec"),
                         fit@model_pars)) {
        if (!nm %in% names(out)) out[[nm]] <- array(numeric(0), fit@par_dims[[nm]])
    }
    out
}

## seconds per gradient evaluation
## `handle` must have a live DSO. A fit sampled in this process does; a fit
## merged from chain files read off disk does not ("the model object is not
## created or not valid"), so merge mode builds a one-iteration Fixed_param
## handle on the same data and evaluates the merged fit's draw through it.
## In merge mode this times the gradient on whatever CPUs the merge step has,
## not on the pinned layout the chains ran on.
grad_time <- function(fit, model, n = 200L, handle = fit) {
    init <- draw_as_list(fit, par_block_for(model, fit), 1L)
    u <- rstan::unconstrain_pars(handle, init)
    system.time(for (k in seq_len(n)) rstan::grad_log_prob(handle, u))[["elapsed"]] / n
}
live_handle <- function(fit, model, data = d) {
    if (WOCKFIT_MODE != "merge") return(fit)
    nm <- if (model == "no_pool") "archer_fit" else paste0("archer_fit_", model)
    suppressWarnings(suppressMessages(rstan::sampling(
        plasmofit:::stanmodels[[nm]], data = data, chains = 1, iter = 1,
        algorithm = "Fixed_param", refresh = 0,
        init = list(draw_as_list(fit, par_block_for(model, fit), 1L)))))
}

## condition number of the posterior correlation matrix, unconstrained scale
fit_cond <- function(fit, max_shape, model) {
    lg <- function(p) log(p / (1 - p))
    pars <- par_block_for(model, fit)
    dr <- rstan::extract(fit, pars = pars, permuted = TRUE)
    ## b_shape contributes a block only when it was ESTIMATED. Supplied as
    ## data it is constant, so it has no unconstrained coordinate and a
    ## constant column would make cor(U) undefined (zero variance -> NaN)
    ## rather than merely uninformative.
    bs_nm <- bshape_par_for(fit)
    bs <- if (!is.null(dr[[bs_nm]]) && length(dr[[bs_nm]]) > 0) {
        lg((dr[[bs_nm]] - 2) / (max_shape - 2))
    } else NULL
    ## unit_vector[2] is rank-deficient in storage; use the angle instead.
    ## Absent when start_dist = 1, which has the two start shapes instead.
    ang <- NULL
    if (!is.null(dr$b_off_vec) && length(dr$b_off_vec) > 0) {
        ang <- atan2(dr$b_off_vec[, , 2], dr$b_off_vec[, , 1])
        colnames(ang) <- paste0("b_ang[", seq_len(ncol(ang)), "]")
    }
    st <- NULL
    cap <- d$start_shape_cap
    if (!is.null(dr$start_alpha) && length(dr$start_alpha) > 0) {
        st <- cbind(start_alpha = lg((as.vector(dr$start_alpha) - 1) / (cap - 1)),
                    start_beta  = lg((as.vector(dr$start_beta) - 1) / (cap - 1)))
    }
    if (!is.null(dr$start_mode) && length(dr$start_mode) > 0) {
        m <- lg(as.matrix(dr$start_mode)); colnames(m) <- paste0("start_mode[", seq_len(ncol(m)), "]")
        k <- lg((as.matrix(dr$start_conc) - 2) / (2 * cap - 2))
        colnames(k) <- paste0("start_conc[", seq_len(ncol(k)), "]")
        st <- cbind(m, k)
    }
    ## per-unit phase (start_dist 4): the angle, as for b_off_vec above
    if (!is.null(dr$phase_vec) && length(dr$phase_vec) > 0) {
        ph <- atan2(dr$phase_vec[, , 2], dr$phase_vec[, , 1])
        colnames(ph) <- paste0("phase_ang[", seq_len(ncol(ph)), "]")
        st <- cbind(st, ph)
    }
    ## per-unit delay (start_delay = 1), flat on [0, delay_max]
    if (!is.null(dr$delay) && length(dr$delay) > 0) {
        dl <- lg(as.matrix(dr$delay) / d$delay_max)
        colnames(dl) <- paste0("delay[", seq_len(ncol(dl)), "]")
        st <- cbind(st, dl)
    }
    ## logit_R/logit_cl are already unconstrained scalars, so they need no
    ## further transform, unlike mu_logit_*/log(sigma_logit_*)/eta_*
    r_block <- if ("logit_R" %in% pars) {
        matrix(dr$logit_R, ncol = 1, dimnames = list(NULL, "logit_R"))
    } else {
        cbind(mu_logit_R = dr$mu_logit_R, sigma_logit_R = log(dr$sigma_logit_R), dr$eta_R)
    }
    cl_block <- if ("logit_cl" %in% pars) {
        matrix(dr$logit_cl, ncol = 1, dimnames = list(NULL, "logit_cl"))
    } else {
        cbind(mu_logit_cl = dr$mu_logit_cl, sigma_logit_cl = log(dr$sigma_logit_cl), dr$eta_cl)
    }
    ## cbind() drops a NULL, so a fixed b_shape simply leaves the block out.
    U <- cbind(bs, ang, st, dr$log10_total0, r_block, cl_block, dr$z_sd_iRBC)
    ev <- eigen(cor(U), only.values = TRUE)$values
    sqrt(max(ev) / min(ev))
}

## do divergences concentrate where a scale parameter is small? that is the
## signature of a funnel rather than of generic trouble. A pooled model has
## no sigma for the parameter(s) it pools, so there may be nothing to check.
div_by_sigma <- function(fit, model) {
    div <- as.logical(rstan::get_divergent_iterations(fit))
    if (!any(div)) return(NULL)
    sigma_pars <- c(if (!(model %in% c("pooled_R", "pooled_both"))) "sigma_logit_R",
                    if (!(model %in% c("pooled_cl", "pooled_both"))) "sigma_logit_cl")
    if (length(sigma_pars) == 0) return(NULL)
    s <- as.matrix(fit, pars = sigma_pars)
    rbind(divergent = colMeans(s[div, , drop = FALSE]),
          ok        = colMeans(s[!div, , drop = FALSE]))
}

summarize_fit <- function(fit, data, label, model,
                          par_names = c("b_shape", "b_offset", "start_alpha",
                                        "start_beta", "start_mode", "start_conc", "delay",
                                        "start_phase", "R",
                                        "log10_total0", "cycle_length",
                                        "sd_iRBC")) {
    ## keep only parameters this fit has and that carry draws: b_shape and
    ## b_offset are zero-sized when start_dist = 1, start_alpha/start_beta
    ## when it is 0, and absent altogether from fits made before the switch
    par_names <- par_names[par_names %in% fit@model_pars &
                           vapply(par_names, \(p) prod(fit@par_dims[[p]]) > 0, logical(1))]
    post <- rstan::extract(fit, permuted = FALSE)
    diags <- do.call(rbind, lapply(par_names, function(p) {
        sims <- rstan::extract(fit, p, permuted = FALSE)
        data.frame(par      = dimnames(sims)$parameters,
                   rhat     = apply(sims, 3, posterior::rhat),
                   ess_bulk = apply(sims, 3, posterior::ess_bulk),
                   ess_tail = apply(sims, 3, posterior::ess_tail),
                   row.names = NULL)
    }))
    ## drop = FALSE: with a single chain this otherwise collapses to a vector
    ## and ncol() comes back NULL
    lp <- post[, , "lp__", drop = FALSE]
    list(
        label        = label,
        model        = model,
        center_R     = data$center_R,
        center_cl    = data$center_cl,
        max_cl       = data$max_cl,
        sd_bs_cl     = data$sd_bs_cl,
        fit          = fit,
        lp_by_chain  = apply(lp, 2, mean),
        leapfrog     = mean(rstan::get_num_leapfrog_per_iteration(fit)),
        n_divergent  = sum(rstan::get_divergent_iterations(fit)),
        div_sigma    = div_by_sigma(fit, model),
        stepsize     = sapply(rstan::get_sampler_params(fit, inc_warmup = FALSE),
                              function(x) mean(x[, "stepsize__"])),
        elapsed      = rstan::get_elapsed_time(fit),
        sec_per_grad = grad_time(fit, model, handle = live_handle(fit, model, data)),
        cond         = fit_cond(fit, max_shape = data$max_shape, model = model),
        diagnostics  = diags
    )
}

res <- summarize_fit(f, d, label = cfg_name, model = cfg$model)
write_rds(res, sprintf("wock-fit-RES-%s.rds", cfg_name))
