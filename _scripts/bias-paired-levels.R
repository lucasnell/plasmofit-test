## The paired single-change contrasts of wockner-schedule-sim-analyze.R, as
## levels rather than differences: for each variant fit, the mean estimated
## cycle length over the simulated datasets where both it and `default`
## converged, beside `default`'s mean over the SAME datasets. Written for the
## shared bias report, whose chart shows each change against its own baseline.
## Same inputs, convergence filter and pairing as the analyzer; adds `no_hier`
## (pooled_cl fitted to the same simulated data), which the analyzer leaves out
## of PAIRED_ARMS. Post-hoc, no refitting.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/bias-paired-levels.R > _data/bias-paired-levels-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(tidyverse))

ARMS <- c("fix_bshape", "wide_bshape", "wide_nuis", "cl_center_truth",
          "cl_center_low", "no_hier", "wide_total0", "fix_sd", "cl_move")

res_files <- list.files("_data", "^wock-schedsim-RES-.*[.]rds$", full.names = TRUE)
res <- map(res_files, read_rds)

## Truth from the pooled_cl posterior mean vector only, as the analyzer's
## paired tables use (src == "mean@pooled_cl").
tab <- map(res, \(r) tibble(
    config = r$config, arm = r$arm, rep = r$rep,
    from_mean_pooled = (r$truth_source %||% "mean") == "mean" &&
        !grepl("-truth", r$config, fixed = TRUE),
    max_rhat = r$max_rhat,
    true_cl = r$true_cl,
    est = mean(r$per_trial$cl_mean)
)) |> list_rbind() |>
    filter(from_mean_pooled, max_rhat < 1.05)

base <- tab |> filter(arm == "default") |> select(rep, base_est = est, true_cl)
if (anyDuplicated(base$rep)) stop("more than one converged `default` per replicate")
stopifnot(diff(range(base$true_cl)) < 1e-6)

pairs <- tab |> filter(arm %in% ARMS) |>
    select(arm, rep, est) |>
    inner_join(base, by = "rep")

cat("Cells: estimated cycle length in hours, mean over the 13 trials of the\n",
    "per-trial posterior mean, for each simulated dataset (rep) where both the\n",
    "variant fit and `default` passed max R-hat < 1.05. True cycle length\n",
    sprintf("%.3f h in every dataset.\n\n", base$true_cl[1]), sep = "")
pairs |> arrange(arm, rep) |>
    mutate(across(c(est, base_est), \(x) round(x, 3))) |> as.data.frame() |>
    select(arm, rep, variant = est, default = base_est) |> print(row.names = FALSE)

cat("\nCells: means over the n paired datasets of the estimate under the\n",
    "variant and under `default`, in hours; lo/hi are the range over those\n",
    "datasets of the variant's estimate. change = variant - default, paired.\n\n",
    sep = "")
pairs |> summarise(.by = arm, n = n(),
                   default = mean(base_est), variant = mean(est),
                   variant_lo = min(est), variant_hi = max(est),
                   change = mean(est - base_est)) |>
    arrange(match(arm, ARMS)) |>
    mutate(across(where(is.double), \(x) round(x, 3))) |> as.data.frame() |> print(row.names = FALSE)
