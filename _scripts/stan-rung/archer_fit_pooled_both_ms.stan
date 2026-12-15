/*
 Variant of archer_fit.stan with both R and cycle_length completely pooled: a
 single growth rate and a single cycle length, each shared by every series,
 instead of archer_fit.stan's partially-pooled per-grp_R / per-grp_cl
 hierarchies.

 Takes the same data list as archer_fit.stan (see archer_stan_data()); the
 hierarchy hyperparameters `center_R`, `sd_bs_R`, `center_cl`, `sd_bs_cl` are
 accepted but unused here, kept only so the same data list works for any of
 archer_fit.stan / archer_fit_pooled_R.stan / archer_fit_pooled_cl.stan /
 this model.

 log_lik in generated quantities is defined identically to archer_fit.stan
 (same response, transform, and per-observation indexing) so all four models
 are directly comparable via loo/waic.
*/

functions {

    #include functions/plasmofit.stan

}


data {
    int<lower=2> n_ts;                  // Number of time series
    int<lower=4> n_total_obs;           // Number of observed time points across all time series
    array[n_ts] int<lower=2> n_obs;     // Number of observed time points per time series
    real<lower=0,upper=1> mu;           // mortality of all iRBCs (usually set to 0)
    int<lower=2> n_c;                   // Number of compartments
    int<lower=0,upper=1> run_check;     // Whether to do mat_exp vs ew_poly check
    int<lower=0,upper=1> calc_log_lik;  // Whether to output log_lik (for loo/waic)
    /*
     Per-observation 0/1 mask. 1 means the observation is HELD OUT: it takes
     no part in the likelihood the model block accumulates, but generated
     quantities still computes its log_lik, so it can be scored against a
     posterior that never saw it. That is honest cross-validation, as against
     PSIS-LOO, which here fails its own diagnostics at the trial level --
     Pareto k > 0.7 for all 13 trial units, in every model.

     All-zero must reproduce an unmasked fit exactly, and does: the ordering
     in transformed data puts kept observations first in the SAME order they
     already had, so with nothing held out every array is unchanged.
    */
    array[n_total_obs] int<lower=0, upper=1> hold_out;
    int<lower=1> grainsize;             // reduce_sum grainsize (1 lets TBB choose)

    int<lower=0,upper=1> center_R;      // unused here (kept for data-list compatibility)
    int<lower=0,upper=1> center_cl;     // unused here (kept for data-list compatibility)

    /*
     Grouping information:
    */
    /*
     Number of groups of time series with the same...
     1. initial parasite distributions (b_shape, b_offset, and log10_total)
     2. growth rates (unused for the parameter itself here: R is pooled
        across all of these groups; kept only for data-list compatibility
        and for the (grp_init, grp_cl, grp_R) trajectory dedup key below)
     3. cycle lengths (likewise pooled and unused for the parameter itself)
     4. measurement error
    */
    int<lower=1,upper=n_ts> n_grp_init;
    int<lower=1,upper=n_ts> n_grp_R;
    int<lower=1,upper=n_ts> n_grp_cl;
    int<lower=1,upper=n_ts> n_grp_sd;
    /*
     Groups sharing one log10_total0, separate from n_grp_init since
     2026-12-03. grp_init says whose STARTING AGE DISTRIBUTION a series
     uses; grp_t0 says whose INOCULUM SIZE, and the two need not be the
     same grouping.

     WHY THEY WERE SPLIT. log10_total0 is a pure multiplicative scale on
     the trajectory -- the chain is linear and every start function
     returns total0 * softmax(...) -- so it is now applied per observation
     AFTER the deduplicated trajectory rather than built into it. It
     therefore no longer enters the trajectory combo key, and a per-series
     inoculum costs one multiply per observation instead of one trajectory
     per series. Measured departure from exact proportionality over
     log10_total0 in [-2, 3]: 6.7e-16 (plasmofit-test
     _data/nc-choice-probe-2026-12-03.txt).

     archer_stan_data() defaults grp_t0 to the grp_init column, so every
     data list built before this change is unchanged in meaning and every
     earlier fit reproduces.
    */
    int<lower=1,upper=n_ts> n_grp_t0;
    /*
     Groups sharing one STARTING AGE DISTRIBUTION, separate from n_grp_init
     since 2026-12-08 and split for the same reason grp_t0 was. grp_init is
     trial x inoculum (14 units in these data) and is what a trajectory is
     deduplicated on; grp_start is whose Beta start a series uses, and
     start_dist 5 makes it trial x cohort (27), finer than grp_init.

     Unlike log10_total0 this is NOT free: the start enters the trajectory,
     so a finer grp_start multiplies the number of distinct trajectories and
     costs proportionally more. grp_start is therefore part of the
     trajectory combo key.

     archer_stan_data() defaults grp_start to the grp_init column, so every
     data list built before this change is unchanged in meaning: a key column
     that is a function of grp_init cannot split any combo, and every earlier
     fit reproduces. Every start_dist EXCEPT 5 requires grp_start to BE
     grp_init, checked in transformed data, because their per-group starts
     (start_mode, phase_vec, delay) are indexed by grp_init.
    */
    int<lower=1,upper=n_ts> n_grp_start;
    /*
     sd_iRBC supplied as data instead of estimated, following b_shape's
     pattern. Its purpose is diagnostic rather than practical: the
     maximum-likelihood ladder in plasmofit-test's claude/findings.md fixes
     sd_iRBC at the truth while the fitted model estimates it, and that is
     the last named difference between the two that has never been isolated.
     Fixing it in SIMULATION, where the truth is known, measures what
     estimating the error scale costs. It is not a recommendation for real
     data, where no such value exists.

     Declared HERE, after n_grp_sd, and not beside hold_out: Stan requires an
     identifier to be in scope at the point of use, and sizing this on
     n_grp_sd before n_grp_sd exists fails to compile.
    */
    int<lower=0, upper=1> sd_iRBC_fixed;
    vector<lower=0>[sd_iRBC_fixed * n_grp_sd] sd_iRBC_data;

    // Indices for grouping time series with the same for each:
    array[n_ts] int<lower=1,upper=n_grp_init> grp_init;
    array[n_ts] int<lower=1,upper=n_grp_R> grp_R;
    array[n_ts] int<lower=1,upper=n_grp_cl> grp_cl;
    array[n_ts] int<lower=1,upper=n_grp_sd> grp_sd;
    array[n_ts] int<lower=1,upper=n_grp_t0> grp_t0;
    array[n_ts] int<lower=1,upper=n_grp_start> grp_start;


    /*
     Actual data: time sampled and iRBC abundance:
    */
    array[n_total_obs] real<lower=0> ts;// Times to evaluate (in hours)
    vector<lower=0>[n_total_obs] y;     // iRBC abundance (untransformed)

    /*
     Step size for the matrix_exp verification grid in generated quantities.
     All values in `ts` must be evenly divisible by this number.
     Set this as LARGE as possible (the GCD of your `ts` values): it no longer
     controls output resolution, only the cost of the cross-check.
    */
    real<lower=0> dt_full;

    real<lower=2> max_shape;    // set upper limit on beta shape parameter
    real<lower=0> max_R;        // maximum growth rate (avoids y=Inf); be generous here
    real<lower=0> min_cl;       // minimum cycle length (required for `M` below)
    real<lower=min_cl> max_cl;  // maximum cycle length (required to prevent `y` overflow)

    /*
     Hyperparameters
    */
    /*
     These priors are per experiment, assuming each experiment is a grouping
     of time series started with the same inoculum
    */
    vector[n_grp_init] mean_log_b_shape;
    vector<lower=0>[n_grp_init] sd_log_b_shape;
    /*
     b_shape supplied as data instead of estimated. 1 switches it on, and
     b_shape_data is then one value per grp_init group; both are zero-sized
     otherwise, following the same pattern as the inoculum anchor's
     delta_total0. b_shape is a TRANSFORMED parameter either way, so
     everything downstream -- the model block, generated quantities, and any
     code reading `b_shape` out of a fit -- is unchanged by the switch.

     This exists because b_shape is not identified by data of this shape: a
     true value of 14.9 and a true value of 65 both return an estimate near
     25-35 at the Wockner design. Fixing it is also a large predictive gain
     there, +28 to +37 elpd. See plasmofit-test's claude/findings.md.
    */
    int<lower=0, upper=1> b_shape_fixed;
    vector<lower=2>[b_shape_fixed * n_grp_init] b_shape_data;
    /*
     Starting age distribution. 0 (the default) keeps the wrapped symmetric
     Beta over the whole cycle, one b_shape and b_offset per grp_init group.
     1, 2 and 3 put the inoculum's ages on a Beta over [0, start_window]
     HOURS since invasion, without wrapping, ALL CIRCULATING at t = 0 (it was
     drawn from venous blood); b_shape and b_offset are then zero-sized.
       1: one Beta(start_alpha, start_beta) SHARED by every grp_init group,
          flat priors on both over [1, start_shape_cap];
       2: a MODE per grp_init group (start_mode, a fraction of the window)
          and one CONCENTRATION shared by all (start_conc);
       3: a mode AND a concentration per grp_init group.
     In 2 and 3, a = 1 + mode (conc - 2) and b = 1 + (1 - mode)(conc - 2),
     so the mode is exactly start_mode and conc = a + b; flat priors on
     start_mode over [0, 1] and start_conc over [2, 2 start_shape_cap], so a
     symmetric start has the same cap on a and b as in 1. start_window and
     start_shape_cap are unused when start_dist is 0. See plasmofit-test's
     claude/start-dist-design.md.
    */
    int<lower=0, upper=6> start_dist;   // 6 added for the (mean, spread) rung
    /*
     4 (added 2026-11-23): the SAME shared Beta as 1, on a window of width
     start_window, but slid to a PER-UNIT PHASE and wrapped past the cycle's
     end, with development running normally from t = 0. It is the null for
     1-plus-start_delay: a delay shifts the trajectory in time, a phase
     shifts only the starting ages. start_below and start_delay do not apply.

     5 (added 2026-12-08): the same Beta on [0, start_window] as 1, but with
     the LOCATION hierarchical over grp_start groups and the old-age shape
     shared. Each group has a mean starting age start_window * m[g] with

         logit(m[g]) = mu_start_m + sigma_start_m * z_start_m[g],
         start_b[g]  = start_beta,  start_a[g] = m[g] start_beta / (1 - m[g]),

     so sigma_start_m is the estimand: whether cohorts differ in the age of
     the parasites they were given. Three things this parameterisation buys.
     (i) start_a > 0 automatically and start_beta >= 1 by declaration, which
     is exactly what the biology rules out -- Beta(a, b) is U-shaped only
     when BOTH shapes are below 1, and b >= 1 with a < 1 is a strictly
     decreasing density, most mass at young ages with a tail to the old
     ones. The lower bound of 1 on start_alpha that 1 to 4 carry is a
     modelling choice, not a biological one, and it caps sd/mean rather than
     bounding the mean: a group could then shift later freely but not
     earlier (plasmofit-test, _scripts/start-shape-feasible.R). (ii) The
     support is [0, start_window] for every group, so no inoculum crosses
     the window boundary however the location moves -- which a sub-window
     [c, c + w] would have needed and could not deliver, since no w below
     24 h can reproduce the start these data want. (iii) Holding start_beta
     shared holds the shape of the OLD tail, the part sequestration cuts off
     identically for every cohort, and moves only where the mass sits.
     start_alpha, start_mode and start_conc are all zero-sized under 5.

     ONE grp_start GROUP MAKES 5 POOLED, NOT HIERARCHICAL: sigma_start_m
     and z_start_m are then zero-sized too and every group takes
     inv_logit(mu_start_m). That is the control for the hierarchical fit --
     the same two start parameters as 1 (start_beta and mu_start_m against
     start_alpha and start_beta), the same degrees of freedom and the same
     trajectory count, differing only in the parameterisation and in
     start_alpha being free below 1. Comparing 1, pooled 5 and grouped 5
     attributes any gain to the right change.
    */
    real<lower=0> start_window;
    real<lower=1> start_shape_cap;
    /*
     Two extensions of the windowed start (start_dist >= 1), both off by
     default; off, the program runs the code it ran before they existed.
       start_below (hours): the start's Beta covers [-start_below,
         start_window] hours, ages below 0 being the END of the cycle, i.e.
         late schizonts that burst soon after injection. Requires
         start_below + start_window < min_cl.
       start_delay = 1: each grp_init group gets a delay in [0, delay_max]
         hours (flat prior) during which the injected parasites do not
         develop, so its trajectory is read at ts - delay. Requires
         0 < delay_max < min(ts).
     See functions/plasmofit.stan and plasmofit-test's
     claude/start-dist-design.md.
    */
    real<lower=0> start_below;
    int<lower=0, upper=1> start_delay;
    real<lower=0> delay_max;
    vector[n_grp_t0] mean_log10_total0;
    vector<lower=0>[n_grp_t0] sd_log10_total0;
    /*
     Optional inoculum anchor for log10_total0.

     With total0_anchor = 0 (the default) log10_total0 keeps the prior above
     and nothing below has any effect: the two parameters are zero-sized, so
     a fit is bit-identical to one from before this option existed.

     With total0_anchor = 1, log10_total0 is instead centred on a per-group
     anchor plus one free offset shared by every group:

         log10_total0[g] ~ normal(anchor_log10_total0[g] + delta_total0,
                                  sigma_total0)

     anchor_log10_total0 is supplied as data, normally
     log10(inoculum / blood volume) in the units of y. delta_total0 absorbs
     everything that scales the whole set at once -- the fraction of the
     inoculum that establishes, error in the assumed blood volume, and any
     bias in extrapolating back to t = 0 from the first observation. Those
     are not separately identifiable from group-level data: they enter as one
     additive constant on the log10 scale, which is why this is a single
     offset and not a fraction. delta_total0 is deliberately unbounded, so a
     value implying more parasites at t = 0 than were inoculated is
     expressible; that is a diagnostic, not an impossibility to be excluded
     by construction.

     sigma_total0 lets groups depart from the anchor, so the anchor informs
     rather than dictates. A small posterior sigma_total0 means the inoculum
     explains the between-group differences.
    */
    int<lower=0,upper=1> total0_anchor;
    vector[n_grp_t0] anchor_log10_total0;
    real mean_delta_total0;
    real<lower=0> sd_delta_total0;
    real<lower=0> sd_bs_total0;

    /*
     mean_logit_R/sd_logit_R double as the prior on the single pooled R
     (see model block). sd_bs_R is unused: there is no between-group spread
     to estimate when every series shares one R.
    */
    real mean_logit_R;          // prior mean of logit(R / max_R)
    real<lower=0> sd_logit_R;   // prior sd for logit(R / max_R)
    real<lower=0> sd_bs_R;      // unused here (kept for data-list compatibility)

    /*
     mean_logit_cl/sd_logit_cl double as the prior on the single pooled
     cycle_length (see model block). sd_bs_cl is unused likewise.
    */
    real mean_logit_cl;         // prior mean of logit((cl - min_cl)/(max_cl - min_cl))
    real<lower=0> sd_logit_cl;  // prior sd for logit((cl - min_cl)/(max_cl - min_cl))
    real<lower=0> sd_bs_cl;     // unused here (kept for data-list compatibility)

    /*
     start_dist 5 only, and unused otherwise. The hierarchical start
     location, on the logit of the mean starting age as a fraction of
     start_window: m = 0.248 (5.95 h on a 24 h window) is the shared Beta
     that entry 78 fits, logit -1.109.
    */
    real mean_start_m;             // prior mean of logit(m)
    real<lower=0> sd_start_m;      // its prior sd
    real<lower=0> sd_bs_start_m;   // half-normal scale for sigma_start_m

    /*
     start_dist 6 only, and unused otherwise. The hierarchical start SPREAD,
     on the logit of p = where the sd sits in the band its own mean allows:
     s = s_min(m) + (s_max(m) - s_min(m)) * p. See the transformed
     parameters block for s_min and s_max. Entry 85's shared start_beta sits
     at p = 0.574 to 0.605 in every trial, so p near 0.58 (logit 0.33) is
     that model; the prior is centred at 0 rather than there, which is
     near-flat in p and owes nothing to the fit.
    */
    real mean_start_s;             // prior mean of logit(p)
    real<lower=0> sd_start_s;      // its prior sd
    real<lower=0> sd_bs_start_s;   // half-normal scale for sigma_start_s

}

transformed data {

    if (start_dist >= 1) {
        if (b_shape_fixed == 1)
            reject("start_dist >= 1 has no b_shape: b_shape_fixed must be 0");
        if (start_window <= 0 || start_window >= min_cl)
            reject("start_window (", start_window,
                   " h) must be positive and below min_cl (", min_cl, " h)");
        if (start_shape_cap <= 1)
            reject("start_shape_cap must exceed 1, got ", start_shape_cap);
        if (start_below + start_window >= min_cl)
            reject("start_below + start_window (", start_below + start_window,
                   " h) must be below min_cl (", min_cl, " h)");
        if (start_delay == 1 && (delay_max <= 0 || delay_max >= min(ts)))
            reject("delay_max (", delay_max, " h) must be positive and below ",
                   "min(ts) (", min(ts), " h)");
    } else if (start_below > 0 || start_delay == 1) {
        reject("start_below and start_delay need a windowed start (start_dist >= 1)");
    }
    if (start_dist == 4 && (start_below > 0 || start_delay == 1))
        reject("start_dist 4 (per-unit phase) takes neither start_below nor start_delay");
    /*
     Only start_dist 5 may have a start grouping finer than grp_init: every
     other windowed start indexes a per-group quantity (start_mode,
     start_conc, phase_vec, delay) by grp_init, and start_a/start_b are
     sized on n_grp_start.
    */
    if (start_dist != 5 && start_dist != 6) {
        if (n_grp_start != n_grp_init)
            reject("only start_dist 5 and 6 may have grp_start separate from grp_init; ",
                   "got n_grp_start ", n_grp_start, " and n_grp_init ", n_grp_init);
        for (i in 1:n_ts)
            if (grp_start[i] != grp_init[i])
                reject("only start_dist 5 and 6 may have grp_start separate from ",
                       "grp_init; they differ at series ", i);
    }
    if (start_dist == 6 && (start_below > 0 || start_delay == 1))
        reject("start_dist 6 (hierarchical start mean AND spread) takes neither ",
               "start_below nor start_delay");
    if (start_dist == 5 && (start_below > 0 || start_delay == 1))
        reject("start_dist 5 (hierarchical start location) takes neither ",
               "start_below nor start_delay");
    /*
     1 when start_dist 5's location is HIERARCHICAL, 0 when it is POOLED.
     A single grp_start group has no between-group spread to estimate --
     sigma_start_m and z_start_m[1] would be confounded with mu_start_m, the
     same reason archer_stan_data() refuses a one-level grp_R or grp_cl --
     so both are zero-sized and every group takes inv_logit(mu_start_m).

     That pooled form is the CONTROL for the hierarchical one. It has the
     same two start parameters as start_dist 1 (start_beta and mu_start_m
     against start_alpha and start_beta) and so the same degrees of freedom,
     and the same trajectory count, but with start_alpha free below 1. It
     therefore separates the two things start_dist 5 changes at once: the
     parameterisation and the bound, which the pooled fit carries, from the
     hierarchy, which only the grouped fit adds.
    */
    int start_hier = (start_dist == 5 || start_dist == 6) && (n_grp_start > 1);
    /*
     start_dist 6 adds a SECOND hierarchy, over the spread. Same rule: with
     one grp_start group sigma_start_s and z_start_s are zero-sized and every
     group takes inv_logit(eta_start_s), which is the pooled control.
    */
    int start_hier_s = (start_dist == 6) && (n_grp_start > 1);
    // 1 when either extension is on: the *_gen functions, else the *_win ones
    int start_gen = start_dist >= 1 && start_dist <= 3 && (start_below > 0 || start_delay == 1);

    if (n_total_obs != sum(n_obs)) reject("n_total_obs must equal sum(n_obs)");

    if (min(ts) <= 0) reject("min(ts) must be strictly positive (tau = 0 gives log(0))");

    array[n_ts] int start_idx; // Indices for each time series start
    array[n_ts] int end_idx; // Indices for each time series end
    start_idx[1] = 1;
    end_idx[1] = n_obs[1];
    for (i in 2:n_ts) {
        start_idx[i] = start_idx[i-1] + n_obs[i-1];
        end_idx[i] = end_idx[i-1] + n_obs[i];
    }
    if (end_idx[n_ts] != sum(n_obs)) reject("start and end index creation failed");

    for (i in 1:n_total_obs) {
        if (not_divisible_by(ts[i], dt_full)) {
            reject("In array 'ts', item ", i, " is not divisible by 'dt_full'");
        }
    }

    for (i in 1:n_ts) {
        for (j in (start_idx[i]+1):end_idx[i]) {
            if (ts[j] <= ts[j - 1]) {
                reject("Error: The array 'ts' is not strictly increasing",
                       " within time series. Element ", j, " is ", ts[j],
                       " while element ", j-1, " is ", ts[j-1]);
            }
        }
    }

    /*
     Check that grouping vectors contain all grouping levels
    */
    int bad;
    bad = missing_level(grp_init, n_grp_init);
    if (bad) reject("grp_init has no series at level ", bad);
    bad = missing_level(grp_R, n_grp_R);
    if (bad) reject("grp_R has no series at level ", bad);
    bad = missing_level(grp_cl, n_grp_cl);
    if (bad) reject("grp_cl has no series at level ", bad);
    bad = missing_level(grp_sd, n_grp_sd);
    if (bad) reject("grp_sd has no series at level ", bad);
    bad = missing_level(grp_t0, n_grp_t0);
    if (bad) reject("grp_t0 has no series at level ", bad);
    bad = missing_level(grp_start, n_grp_start);
    if (bad) reject("grp_start has no series at level ", bad);

    /*
     combos for full trajectories: (grp_init, grp_cl, grp_R).
     y_hat depends on exactly these three plus ts, so this is the key the
     likelihood dedups on. D/C itself only depends on (grp_init, grp_cl), but
     rebuilding it per trajectory combo measures as free next to ew_poly_eval,
     so there is no separate D/C dedup.

     Both R and cycle_length are pooled here, so distinct grp_R/grp_cl values
     no longer produce distinct R/cycle_length, but the combo key still
     includes them: it costs nothing but a few extra (identical-valued)
     trajectory combos, and keeping it means this block and the
     reduce_sum/generated-quantities code below are untouched copies of
     archer_fit.stan.
    */
    array[n_ts, 4] int traj_keys;
    for (i in 1:n_ts) {
        traj_keys[i, 1] = grp_init[i];
        traj_keys[i, 2] = grp_cl[i];
        traj_keys[i, 3] = grp_R[i];
        traj_keys[i, 4] = grp_start[i];
    }
    array[n_ts] int traj_id = combo_ids(traj_keys);
    int n_traj = max(traj_id);
    array[n_traj] int traj_rep = combo_reps(traj_id, n_traj);

    /* Verify the combo mapping: each series' representative must share its keys */
    for (i in 1:n_ts) {
        int j = traj_rep[traj_id[i]];
        if (grp_init[i] != grp_init[j] || grp_cl[i] != grp_cl[j]
              || grp_R[i] != grp_R[j]
              || grp_start[i] != grp_start[j]) {
            reject("dedup error: series ", i, " maps to trajectory representative ",
                   j, " with different (grp_start, grp_init, grp_cl, grp_R)");
        }
    }

    // Time points to generate full time series:
    array[n_total_obs] int ts_idx_full;
    for (i in 1:n_total_obs) ts_idx_full[i] = to_int(round(ts[i] / dt_full)) + 1;
    // Length of entire time series from 0 to max(ts) (potentially at
    // higher resolution):
    int n_full;
    n_full = to_int(round(max(ts) / dt_full)) + 1;

    vector<lower=0>[n_total_obs] y_trans; // iRBC abundance (log10(1+x) transformed)
    y_trans = log10(y + 1);

    /*
     ...
    */
    int M = to_int(ceil(max(ts) / min_cl)) + 4;
    int r_max = M * n_c + n_c;
    vector[r_max] lgam;
    vector[r_max] r_less1;
    for (r in 1:r_max) {
        lgam[r] = lgamma(r);
        r_less1[r] = r - 1;
    }

    /*
     Erlang-window truncation: p[r] = Poisson(tau) pmf at r-1 is negligible
     outside roughly tau +/- k*sqrt(tau). tau = n_c*ts[i]/cycle_length depends
     on the parameter cycle_length, so the window must be computed from data
     only (min_cl, max_cl bound cycle_length by construction) to avoid a
     parameter-dependent discontinuity in the gradient. k = 10 leaves
     neglected relative mass on the order of 1e-22, far below double
     precision, so this does not change the log density.
    */
    real k_erlang = 10;
    array[n_total_obs] int r_lo;
    array[n_total_obs] int r_hi;
    array[n_total_obs] int m_lo;
    array[n_total_obs] int m_hi;
    for (i in 1:n_total_obs) {
        // with a delay the trajectory is read as early as ts - delay_max
        real tau_min = n_c * (ts[i] - start_delay * delay_max) / max_cl;
        real tau_max = n_c * ts[i] / min_cl;

        int r_hi_raw = to_int(ceil(tau_max + k_erlang * sqrt(tau_max)));
        if (r_hi_raw > r_max) {
            reject("Erlang window for observation ", i, " needs r up to ",
                   r_hi_raw, " but r_max = ", r_max, " (n_c = ", n_c,
                   "). Increase n_c (or the '+4' margin in M's definition) ",
                   "for this max(ts)/min_cl.");
        }
        int m_hi_raw = to_int(floor((r_hi_raw - 2) * 1.0 / n_c + 1));
        if (m_hi_raw > M) {
            reject("Erlang window for observation ", i, " needs m up to ",
                   m_hi_raw, " but M = ", M, " (n_c = ", n_c, "). Increase ",
                   "n_c (or the '+4' margin in M's definition) for this ",
                   "max(ts)/min_cl.");
        }

        r_lo[i] = max(1, to_int(floor(tau_min - k_erlang * sqrt(tau_min))));
        r_hi[i] = r_hi_raw;
        if (r_lo[i] > r_hi[i]) {
            reject("Erlang window empty for observation ", i, ": r_lo = ",
                   r_lo[i], ", r_hi = ", r_hi[i]);
        }
        m_lo[i] = max(1, to_int(ceil(r_lo[i] * 1.0 / n_c - 1)));
        m_hi[i] = m_hi_raw;
    }

    /*
     Deduplication of y_hat over (trajectory combo, ts). See archer_fit.stan
     for the full rationale.
    */
    array[n_total_obs] int obs_traj;      // trajectory combo of each observation
    array[n_total_obs] int grp_sd_obs;    // sd group of each observation
    array[n_total_obs] int grp_t0_obs;    // log10_total0 group of each observation
    array[n_total_obs] int ts_int;        // ts on the dt_full integer grid
    for (i in 1:n_ts) {
        for (k in start_idx[i]:end_idx[i]) {
            obs_traj[k] = traj_id[i];
            grp_sd_obs[k] = grp_sd[i];
            grp_t0_obs[k] = grp_t0[i];
        }
    }
    for (k in 1:n_total_obs) ts_int[k] = to_int(round(ts[k] / dt_full));

    /*
     Distinct (traj combo, ts) pairs, laid out contiguously by combo so each
     combo's units form one slice that ew_poly_eval can evaluate in one call.
    */
    array[n_total_obs] int yh_id;         // observation -> dedup unit
    array[n_total_obs] int u_tsint;       // dedup unit -> grid index
    array[n_traj] int tcombo_start;
    array[n_traj] int tcombo_len;
    int n_yh = 0;
    for (c in 1:n_traj) {
        tcombo_start[c] = n_yh + 1;
        for (k in 1:n_total_obs) {
            if (obs_traj[k] == c) {
                int found = 0;
                for (u in tcombo_start[c]:n_yh) {
                    if (u_tsint[u] == ts_int[k]) {
                        yh_id[k] = u;
                        found = 1;
                        break;
                    }
                }
                if (!found) {
                    n_yh += 1;
                    u_tsint[n_yh] = ts_int[k];
                    yh_id[k] = n_yh;
                }
            }
        }
        tcombo_len[c] = n_yh - tcombo_start[c] + 1;
    }

    // per-unit time and truncation window, copied from any member observation
    array[n_yh] real u_ts;
    array[n_yh] int u_r_lo;
    array[n_yh] int u_r_hi;
    array[n_yh] int u_m_lo;
    array[n_yh] int u_m_hi;
    for (k in 1:n_total_obs) {
        int u = yh_id[k];
        u_ts[u] = ts[k];
        u_r_lo[u] = r_lo[k];
        u_r_hi[u] = r_hi[k];
        u_m_lo[u] = m_lo[k];
        u_m_hi[u] = m_hi[k];
    }

    /*
     Observations grouped by trajectory combo, with each observation's local
     index into that combo's deduped y_hat vector.
    */
    array[n_traj] int ocombo_len = rep_array(0, n_traj);
    for (k in 1:n_total_obs) ocombo_len[obs_traj[k]] += 1;
    array[n_traj] int ocombo_start;
    ocombo_start[1] = 1;
    for (c in 2:n_traj) ocombo_start[c] = ocombo_start[c-1] + ocombo_len[c-1];
    /*
     Kept observations first within each combo, then the held-out ones, so the
     model block needs only a second LENGTH -- ocombo_len_fit -- to address
     the kept prefix, while generated quantities keeps ocombo_len and sees
     every observation. Two passes in observation order: with hold_out all
     zero the first pass fills exactly as the single pass used to and the
     second does nothing.
    */
    array[n_traj] int ocombo_len_fit = rep_array(0, n_traj);
    for (k in 1:n_total_obs) {
        if (hold_out[k] == 0) ocombo_len_fit[obs_traj[k]] += 1;
    }
    array[n_total_obs] int ocombo_obs;
    {
        array[n_traj] int cursor = ocombo_start;
        for (k in 1:n_total_obs) {
            if (hold_out[k] == 0) {
                ocombo_obs[cursor[obs_traj[k]]] = k;
                cursor[obs_traj[k]] += 1;
            }
        }
        for (k in 1:n_total_obs) {
            if (hold_out[k] == 1) {
                ocombo_obs[cursor[obs_traj[k]]] = k;
                cursor[obs_traj[k]] += 1;
            }
        }
    }
    array[n_total_obs] int yh_local;
    for (k in 1:n_total_obs) yh_local[k] = yh_id[k] - tcombo_start[obs_traj[k]] + 1;

    /*
     Validate the dedup partition. generated quantities rebuilds every series
     independently, so max_rel_diff cannot catch an indexing error here; these
     checks are the only thing that will.
    */
    if (sum(ocombo_len) != n_total_obs) {
        reject("ocombo_len does not sum to n_total_obs");
    }
    if (sum(tcombo_len) != n_yh) reject("tcombo_len does not sum to n_yh");
    for (k in 1:n_total_obs) {
        int u = yh_id[k];
        if (u_ts[u] != ts[k]) {
            reject("dedup error: observation ", k, " at ts ", ts[k],
                   " maps to unit ", u, " at ts ", u_ts[u]);
        }
        if (u < tcombo_start[obs_traj[k]]
              || u > tcombo_start[obs_traj[k]] + tcombo_len[obs_traj[k]] - 1) {
            reject("dedup error: observation ", k, " in trajectory combo ",
                   obs_traj[k], " maps to unit ", u, " outside that combo");
        }
        if (yh_local[k] < 1 || yh_local[k] > tcombo_len[obs_traj[k]]) {
            reject("dedup error: observation ", k, " has local index ",
                   yh_local[k], " outside 1:", tcombo_len[obs_traj[k]]);
        }
    }
    for (c in 1:n_traj) {
        if (ocombo_len_fit[c] > ocombo_len[c]) {
            reject("ocombo_len_fit[", c, "] = ", ocombo_len_fit[c],
                   " exceeds ocombo_len = ", ocombo_len[c]);
        }
        for (k in ocombo_start[c]:(ocombo_start[c] + ocombo_len_fit[c] - 1)) {
            if (hold_out[ocombo_obs[k]] != 0) {
                reject("hold_out ordering error: slot ", k, " is in combo ",
                       c, "'s fitting prefix but holds observation ",
                       ocombo_obs[k], ", which is held out");
            }
        }
        for (k in ocombo_start[c]:(ocombo_start[c] + ocombo_len[c] - 1)) {
            if (obs_traj[ocombo_obs[k]] != c) {
                reject("ocombo_obs build error: slot ", k, " holds observation ",
                       ocombo_obs[k], " from trajectory combo ",
                       obs_traj[ocombo_obs[k]], " but expected ", c);
            }
        }
    }

    array[n_traj] int traj_idx;
    for (c in 1:n_traj) traj_idx[c] = c;

}

parameters {

    // zero-sized when b_shape_fixed; see the data block
    vector<lower=2, upper=max_shape>[(1 - b_shape_fixed) * (start_dist == 0) * n_grp_init] b_shape_free;
    array[(start_dist == 0) * n_grp_init] unit_vector[2] b_off_vec;
    // start_dist 1 only: one (a, b) for every group; flat priors from bounds
    array[(start_dist == 1) + (start_dist == 4)] real<lower=1, upper=start_shape_cap> start_alpha;
    array[(start_dist == 1) + (start_dist == 4) + (start_dist == 5)]
        real<lower=1, upper=start_shape_cap> start_beta;
    // start_dist 4 only: a phase per group, uniform on the circle as
    // b_off_vec is, so a chain can move it right round the cycle
    array[(start_dist == 4) * n_grp_init] unit_vector[2] phase_vec;
    // start_dist 2 and 3: a mode per group; a concentration shared (2) or per
    // group (3). Flat priors from the bounds; see the data block.
    // (2 or 3), not (>= 2): start_dist 4 has no mode, and this condition was
    // written when 3 was the largest value
    vector<lower=0, upper=1>[(start_dist == 2 || start_dist == 3) * n_grp_init] start_mode;
    vector<lower=2, upper=2 * start_shape_cap>[(start_dist == 2) + (start_dist == 3) * n_grp_init] start_conc;
    /*
     start_dist 5 only: the start LOCATION, hierarchical over grp_start.
     Non-centred, the same pattern as eta_cl, so no Jacobian is needed and
     the group means stay inside (0, start_window) by construction.
     start_alpha is zero-sized here: a[g] follows from m[g] and start_beta.
    */
    array[start_dist == 5 || start_dist == 6] real mu_start_m;
    // zero-sized when start_dist 5 is POOLED (one grp_start group); see
    // start_hier in transformed data
    array[start_hier] real<lower=0> sigma_start_m;
    vector[start_hier * n_grp_start] z_start_m;
    /*
     start_dist 6 only: the start SPREAD, hierarchical over grp_start on the
     logit of its position in the feasible band. Non-centred like the mean,
     so no Jacobian, and s stays strictly inside (s_min, s_max) by
     construction -- which is what makes start_beta >= 1 and the shape cap
     automatic rather than rejection-sampled.
    */
    array[start_dist == 6] real eta_start_s;
    array[start_hier_s] real<lower=0> sigma_start_s;
    vector[start_hier_s * n_grp_start] z_start_s;
    // start_delay 1 only: hours each group's parasites wait before developing.
    // The upper bound is 1 when the vector is zero-sized: Stan checks lb < ub
    // even for an empty vector, and delay_max is then 0.
    vector<lower=0, upper=(start_delay == 1 ? delay_max : 1)>[start_delay * n_grp_init] delay;
    vector[n_grp_t0] log10_total0;
    // zero-sized unless total0_anchor is 1; see the data block
    array[total0_anchor] real delta_total0;
    array[total0_anchor] real<lower=0> sigma_total0;

    real logit_R;                // single logit(R / max_R) shared by all series
    real logit_cl;                // single logit((cl - min_cl)/(max_cl - min_cl)) shared by all series

    // zero-sized when sd_iRBC_fixed; see the data block
    vector[(1 - sd_iRBC_fixed) * n_grp_sd] z_sd_iRBC;  // z-score for obs error

}

transformed parameters {

    // b_shape is assembled here rather than declared as a parameter, so it
    // appears in the output and reads identically whether it was estimated
    // or supplied as data.
    vector[(start_dist == 0) * n_grp_init] b_shape;

    vector[(start_dist == 0) * n_grp_init] b_offset;
    // Beta shapes of each group's windowed start (start_dist >= 1).
    // Indexed by grp_start, which equals grp_init unless start_dist is 5.
    vector[(start_dist >= 1) * n_grp_start] start_a;
    vector[(start_dist >= 1) * n_grp_start] start_b;
    vector[(start_dist == 4) * n_grp_init] start_phase;   // fraction of a cycle
    // start_dist 5: each group's mean starting age, as a fraction of the
    // window and in hours. Reported rather than derived afterwards because
    // sigma_start_m is on the logit scale and is not readable in hours.
    vector[(start_dist == 5 || start_dist == 6) * n_grp_start] start_m;
    vector[(start_dist == 5 || start_dist == 6) * n_grp_start] start_mean_h;
    // start_dist 6 only: the sd of starting ages in HOURS, per group. The
    // quantity the rung exists to estimate, and the only scale it should be
    // quoted on.
    vector[(start_dist == 6) * n_grp_start] start_sd_h;
    vector[n_grp_sd] sd_iRBC;        // measurement error for iRBC

    if (start_dist == 0) {
        if (b_shape_fixed == 1) {
            b_shape = b_shape_data;
        } else {
            b_shape = b_shape_free;
        }

        for (g in 1:n_grp_init) {
            b_offset[g] = atan2(b_off_vec[g][2], b_off_vec[g][1]) /
                            (2 * pi()) + 0.5;
        }
    } else if (start_dist == 1 || start_dist == 4) {
        start_a = rep_vector(start_alpha[1], n_grp_start);
        start_b = rep_vector(start_beta[1], n_grp_start);
        if (start_dist == 4) {
            for (g in 1:n_grp_init)
                start_phase[g] = atan2(phase_vec[g][2], phase_vec[g][1]) /
                                   (2 * pi()) + 0.5;
        }
    } else if (start_dist == 5) {
        /*
         Hierarchical location, shared old-age shape. m is the mean starting
         age as a fraction of the window, so a = m b / (1 - m) inverts
         mean = w a / (a + b). a > 0 for every m in (0, 1) and b >= 1 by
         declaration, which is the whole point: the density is strictly
         decreasing whenever a < 1 and never U-shaped.
        */
        for (g in 1:n_grp_start) {
            start_m[g] = inv_logit(mu_start_m[1] +
                (start_hier ? sigma_start_m[1] * z_start_m[g] : 0));
            start_b[g] = start_beta[1];
            start_a[g] = start_m[g] * start_beta[1] / (1 - start_m[g]);
            start_mean_h[g] = start_window * start_m[g];
        }
    } else if (start_dist == 6) {
        /*
         MEAN AND SPREAD, BOTH HIERARCHICAL. Writing m for the mean as a
         fraction of the window and nu = a + b for the concentration,
         mean = w m and sd = w sqrt(m(1-m)/(nu+1)), so

             nu = m(1-m)/s^2 - 1,  a = m nu,  b = (1-m) nu

         with s the sd as a fraction of the window. s is not free on
         (0, 1): the band is
           s <  sqrt(m(1-m))                 any distribution on [0, 1]
           s <= (1-m) sqrt(m/(2-m))          b = 1, the no-U-shape limit
           s >= sqrt(m(1-m)/(nu_max+1))      a, b <= start_shape_cap
         and the upper of the three is the binding one, since b = 1 is
         reached before the existence bound. Sampling the POSITION in that
         band makes both ends automatic and leaves no boundary for a chain
         to press against.
        */
        for (g in 1:n_grp_start) {
            real m = inv_logit(mu_start_m[1] +
                (start_hier ? sigma_start_m[1] * z_start_m[g] : 0));
            real p = inv_logit(eta_start_s[1] +
                (start_hier_s ? sigma_start_s[1] * z_start_s[g] : 0));
            real nu_max = start_shape_cap / fmax(m, 1 - m);
            real s_lo = sqrt(m * (1 - m) / (nu_max + 1));
            real s_hi = (1 - m) * sqrt(m / (2 - m));
            real s = s_lo + (s_hi - s_lo) * p;
            real nu = m * (1 - m) / (s * s) - 1;
            start_m[g] = m;
            start_a[g] = m * nu;
            start_b[g] = (1 - m) * nu;
            start_mean_h[g] = start_window * m;
            start_sd_h[g] = start_window * s;
        }
    } else {
        // mode-and-concentration form: a + b = conc, both >= 1, mode = start_mode
        for (g in 1:n_grp_init) {
            real k = start_dist == 2 ? start_conc[1] : start_conc[g];
            start_a[g] = 1 + start_mode[g] * (k - 2);
            start_b[g] = 1 + (1 - start_mode[g]) * (k - 2);
        }
    }

    /*
     Single R and single cycle_length, each shared by all series (complete
     pooling): broadcast into length-n_grp_R / length-n_grp_cl vectors so
     they can be indexed by grp_R[...]/grp_cl[...] exactly like
     archer_fit.stan's per-group values, which keeps traj_combo_partial_sum
     and the log_lik/run_check blocks below unmodified copies of
     archer_fit.stan.
    */
    vector[n_grp_R] R = rep_vector(max_R * inv_logit(logit_R), n_grp_R);
    vector[n_grp_cl] cycle_length = rep_vector(
        min_cl + (max_cl - min_cl) * inv_logit(logit_cl), n_grp_cl);

    if (sd_iRBC_fixed == 1) {
        sd_iRBC = sd_iRBC_data;
    } else {
        sd_iRBC = exp(z_sd_iRBC) * 0.2; // Kamiya et al. 2021
    }

}

model {

    // no prior when b_shape is data: b_shape_free is then zero-sized
    if (b_shape_fixed == 0 && start_dist == 0) {
        b_shape_free ~ lognormal(mean_log_b_shape, sd_log_b_shape);
    }
    if (total0_anchor) {
        delta_total0[1] ~ normal(mean_delta_total0, sd_delta_total0);
        sigma_total0[1] ~ normal(0, sd_bs_total0) T[0,];
        log10_total0 ~ normal(anchor_log10_total0 + delta_total0[1],
                              sigma_total0[1]);
    } else {
        log10_total0 ~ normal(mean_log10_total0, sd_log10_total0);
    }
    /*
    b_offset needs no prior: with lower and upper bounds and no prior statement,
    stan gives you flat on the constrained scale, and that is the correct
    uniform-on-the-circle prior
    */

    // Single pooled R and cycle_length: the same prior mean/sd
    // archer_fit.stan places on the across-series means of logit_R/logit_cl,
    // now placed directly on the one value each.
    logit_R ~ normal(mean_logit_R, sd_logit_R);
    /*
     start_dist 5's start location. start_beta needs no prior: bounded with
     no statement is flat on [1, start_shape_cap], as for start_dist 1.
    */
    if (start_dist == 6) {
        mu_start_m[1] ~ normal(mean_start_m, sd_start_m);
        eta_start_s[1] ~ normal(mean_start_s, sd_start_s);
        if (start_hier) {
            sigma_start_m[1] ~ normal(0, sd_bs_start_m) T[0,];
            z_start_m ~ std_normal();
        }
        if (start_hier_s) {
            sigma_start_s[1] ~ normal(0, sd_bs_start_s) T[0,];
            z_start_s ~ std_normal();
        }
    }
    if (start_dist == 5) {
        mu_start_m[1] ~ normal(mean_start_m, sd_start_m);
        if (start_hier) {
            sigma_start_m[1] ~ normal(0, sd_bs_start_m) T[0,];
            z_start_m ~ std_normal();
        }
    }

    logit_cl ~ normal(mean_logit_cl, sd_logit_cl);

    // no prior when sd_iRBC is data: z_sd_iRBC is then zero-sized
    if (sd_iRBC_fixed == 0) {
        z_sd_iRBC ~ std_normal();
    }

    // Each chunk builds its own D/C and evaluates each distinct
    // (trajectory combo, ts) pair once; see traj_combo_partial_sum in
    // functions/plasmofit.stan. Nothing carrying parameters crosses a thread
    // boundary as a shared argument.
    if (start_dist == 0) {
        target += reduce_sum(traj_combo_partial_sum, traj_idx, grainsize,
                             traj_rep, grp_init, grp_cl, grp_R,
                             tcombo_start, tcombo_len,
                             ocombo_start, ocombo_len_fit, ocombo_obs, yh_local,
                             grp_sd_obs, grp_t0_obs,
                             b_shape, b_offset, log10_total0,
                             n_c, cycle_length, R, mu, sd_iRBC,
                             u_ts, y_trans,
                             M, r_max, lgam, r_less1,
                             u_r_lo, u_r_hi, u_m_lo, u_m_hi);
    } else if (start_dist == 4) {
        target += reduce_sum(traj_combo_partial_sum_phase, traj_idx, grainsize,
                             traj_rep, grp_init, grp_cl, grp_R,
                             tcombo_start, tcombo_len,
                             ocombo_start, ocombo_len_fit, ocombo_obs, yh_local,
                             grp_sd_obs, grp_t0_obs,
                             start_window, start_phase, start_a, start_b,
                             log10_total0,
                             n_c, cycle_length, R, mu, sd_iRBC,
                             u_ts, y_trans,
                             M, r_max, lgam, r_less1,
                             u_r_lo, u_r_hi, u_m_lo, u_m_hi);
    } else if (start_gen == 1) {
        vector[n_grp_init] dly = rep_vector(0, n_grp_init);
        if (start_delay == 1) dly = delay;
        target += reduce_sum(traj_combo_partial_sum_gen, traj_idx, grainsize,
                             traj_rep, grp_init, grp_cl, grp_R,
                             tcombo_start, tcombo_len,
                             ocombo_start, ocombo_len_fit, ocombo_obs, yh_local,
                             grp_sd_obs, grp_t0_obs,
                             start_below, start_window, start_a, start_b, dly,
                             log10_total0,
                             n_c, cycle_length, R, mu, sd_iRBC,
                             u_ts, y_trans,
                             M, r_max, lgam, r_less1,
                             u_r_lo, u_r_hi, u_m_lo, u_m_hi);
    } else {
        // grp_start, not grp_init: the *_win family indexes start_a/start_b
        // by it, and under start_dist 5 it is the finer grouping
        target += reduce_sum(traj_combo_partial_sum_win, traj_idx, grainsize,
                             traj_rep, grp_start, grp_cl, grp_R,
                             tcombo_start, tcombo_len,
                             ocombo_start, ocombo_len_fit, ocombo_obs, yh_local,
                             grp_sd_obs, grp_t0_obs,
                             start_window, start_a, start_b,
                             log10_total0,
                             n_c, cycle_length, R, mu, sd_iRBC,
                             u_ts, y_trans,
                             M, r_max, lgam, r_less1,
                             u_r_lo, u_r_hi, u_m_lo, u_m_hi);
    }

}

generated quantities {

    real max_rel_diff = 0;

    /*
     Pointwise log likelihood, one entry per observation, for loo/waic.

     Defined identically to archer_fit.stan (same normal_lpdf on
     y_trans = log10(y + 1), indexed 1:n_total_obs in input order), so a fit
     from this model is directly comparable to an archer_fit.stan fit on the
     same observations via loo::loo_compare().
    */
    vector[calc_log_lik ? n_total_obs : 0] log_lik;

    if (calc_log_lik) {
        // Same dedup as the model block: one evaluation per distinct
        // (trajectory combo, ts), then filled out per observation by lookup.
        for (c in 1:n_traj) {
            int j = traj_rep[c];
            vector[3*n_c - 1] DC_c;
            int us = tcombo_start[c];
            int ue = us + tcombo_len[c] - 1;
            array[tcombo_len[c]] real t_read = u_ts[us:ue];
            if (start_dist == 0) {
                DC_c = make_DC(cycle_length[grp_cl[j]], n_c,
                               b_shape[grp_init[j]],
                               b_offset[grp_init[j]],
                               0);
            } else if (start_dist == 4) {
                DC_c = make_DC_phase(cycle_length[grp_cl[j]], n_c,
                                     start_phase[grp_init[j]], start_window,
                                     start_a[grp_start[j]], start_b[grp_start[j]],
                                     0);
            } else if (start_gen == 1) {
                DC_c = make_DC_gen(cycle_length[grp_cl[j]], n_c, start_below,
                                   start_window, start_a[grp_start[j]],
                                   start_b[grp_start[j]], 0);
                if (start_delay == 1) t_read = shift_times(u_ts[us:ue], delay[grp_init[j]]);
            } else {
                DC_c = make_DC_win(cycle_length[grp_cl[j]], n_c, start_window,
                                   start_a[grp_start[j]], start_b[grp_start[j]],
                                   0);
            }
            vector[tcombo_len[c]] y_hat_c = ew_poly_eval(
                DC_c, n_c, cycle_length[grp_cl[j]], R[grp_R[j]], mu,
                tcombo_len[c], t_read, M, r_max, lgam, r_less1,
                u_r_lo[us:ue], u_r_hi[us:ue], u_m_lo[us:ue], u_m_hi[us:ue]);

            for (o in ocombo_start[c]:(ocombo_start[c] + ocombo_len[c] - 1)) {
                int k = ocombo_obs[o];
                /*
                 y_hat_c was built with total0 = 1 (see n_grp_t0 in the
                 data block); the series' own inoculum is applied here.
                */
                log_lik[k] = normal_lpdf(y_trans[k] |
                                         log10(y_hat_c[yh_local[k]]
                                               * exp(log(10) * log10_total0[grp_t0_obs[k]])
                                               + 1),
                                         sd_iRBC[grp_sd_obs[k]]);
            }
        }
    }

    if (run_check && start_gen == 1) {
        /*
         With a delay the read times ts - delay are off the dt_full grid, so
         instead of one grid trajectory per combo this takes the matrix
         exponential's action at each series' own read times (mat_exp_at).
        */
        for (i in 1:n_ts) {
            int s = start_idx[i];
            int e = end_idx[i];
            int g = grp_init[i];
            real cl_i = cycle_length[grp_cl[i]];
            real dly_i = 0;
            if (start_delay == 1) dly_i = delay[g];
            vector[2*n_c] y0 = generate_starts_gen(cl_i, n_c, start_below,
                                                   start_window, start_a[g],
                                                   start_b[g], 0);
            vector[n_obs[i]] y_hat_i = ew_poly_series_gen(
                cl_i, n_c, start_below, start_window, start_a[g], start_b[g],
                dly_i, 0, R[grp_R[i]], mu, n_obs[i], ts[s:e],
                M, r_max, lgam, r_less1,
                r_lo[s:e], r_hi[s:e], m_lo[s:e], m_hi[s:e]);
            vector[n_obs[i]] y_mx = mat_exp_at(y0, cl_i, n_c, R[grp_R[i]], mu,
                                               shift_times(ts[s:e], dly_i));
            real mrd_i = max(abs(y_hat_i - y_mx) ./ y_hat_i);
            if (mrd_i > max_rel_diff) max_rel_diff = mrd_i;
        }
    } else if (run_check) {
        // One matrix_exp trajectory per distinct (grp_init, grp_cl, grp_R)
        matrix[n_full, n_traj] traj;
        for (c in 1:n_traj) {
            int j = traj_rep[c];
            real cl_j = cycle_length[grp_cl[j]];
            vector[2*n_c] y0;
            if (start_dist == 0) {
                y0 = generate_starts(cl_j, n_c, b_shape[grp_init[j]],
                                     b_offset[grp_init[j]],
                                     0);
            } else if (start_dist == 4) {
                y0 = generate_starts_phase(cl_j, n_c, start_phase[grp_init[j]],
                                           start_window, start_a[grp_start[j]],
                                           start_b[grp_start[j]],
                                           0);
            } else {
                y0 = generate_starts_win(cl_j, n_c, start_window,
                                         start_a[grp_start[j]], start_b[grp_start[j]],
                                         0);
            }
            traj[, c] = full_mat_exp_series(y0, cl_j, n_c, R[grp_R[j]], mu,
                                            dt_full, n_full);
        }

        // Cross-check every series individually: same trajectory, but each
        // series has its own observation times, so this is not deduplicated.
        for (i in 1:n_ts) {
            int s = start_idx[i];
            int e = end_idx[i];
            vector[n_obs[i]] y_hat_i;
            if (start_dist == 0) {
                y_hat_i = ew_poly_series(
                    cycle_length[grp_cl[i]], n_c, b_shape[grp_init[i]],
                    b_offset[grp_init[i]], 0,
                    R[grp_R[i]], mu, n_obs[i], ts[s:e], M, r_max, lgam, r_less1,
                    r_lo[s:e], r_hi[s:e], m_lo[s:e], m_hi[s:e]);
            } else if (start_dist == 4) {
                y_hat_i = ew_poly_series_phase(
                    cycle_length[grp_cl[i]], n_c, start_phase[grp_init[i]],
                    start_window, start_a[grp_start[i]], start_b[grp_start[i]],
                    0, R[grp_R[i]], mu, n_obs[i], ts[s:e],
                    M, r_max, lgam, r_less1, r_lo[s:e], r_hi[s:e], m_lo[s:e], m_hi[s:e]);
            } else {
                y_hat_i = ew_poly_series_win(
                    cycle_length[grp_cl[i]], n_c, start_window,
                    start_a[grp_start[i]], start_b[grp_start[i]], 0,
                    R[grp_R[i]], mu, n_obs[i], ts[s:e], M, r_max, lgam, r_less1,
                    r_lo[s:e], r_hi[s:e], m_lo[s:e], m_hi[s:e]);
            }

            real mrd_i = max(abs(y_hat_i - traj[ts_idx_full[s:e], traj_id[i]])
                             ./ y_hat_i);
            if (mrd_i > max_rel_diff) max_rel_diff = mrd_i;
        }
    }

}
