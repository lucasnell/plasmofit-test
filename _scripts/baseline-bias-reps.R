## Every simulated dataset behind the baseline rows of the shared report's
## bias table, with each fit run on it (original seed and reseeds), its max
## R-hat, and its bias. Answers "converged of how many" for those rows, which
## no saved output stated: wockner-schedule-sim-analyze.R drops failed runs
## before printing. Truth = the pooled_cl posterior mean vector unless the
## config says otherwise (the -truthpl_wide_both runs). Post-hoc, no refitting.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/baseline-bias-reps.R > _data/baseline-bias-reps-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(tidyverse))

res_files <- list.files("_data", "^wock-schedsim-RES-.*[.]rds$", full.names = TRUE)
res <- map(res_files, read_rds)

runs <- map(res, \(r) tibble(
    config = r$config, arm = r$arm, rep = r$rep,
    truth = if (grepl("-truthpl_wide_both", r$config, fixed = TRUE)) "pl_wide_both"
            else if (!is.null(r$truth_source) && r$truth_source != "mean") r$truth_source
            else "pooled_cl mean",
    draw = grepl("-draw", r$config, fixed = TRUE),
    true_cl = r$true_cl,
    max_rhat = r$max_rhat,
    bias = mean(r$per_trial$cl_mean) - r$true_cl
)) |> list_rbind()

rows <- list(
    "baseline priors, n_c 96/96"  = runs |> filter(arm == "default", !draw, truth == "pooled_cl mean"),
    "baseline priors, n_c 192/192" = runs |> filter(arm == "sim192_fit192"),
    "widened priors, n_c 96/96, truth pl_wide_both" = runs |> filter(arm == "wide_nuis", truth == "pl_wide_both")
)

cat("Cells: one row per fit run. bias = mean over the 13 trials of (posterior\n",
    "mean cycle_length - true cycle_length), hours. A dataset (rep) counts as\n",
    "converged if any of its runs has max R-hat < 1.05.\n", sep = "")
for (nm in names(rows)) {
    x <- rows[[nm]] |> arrange(rep, config)
    cat("\n===", nm, "===\n")
    x |> mutate(across(c(true_cl, max_rhat, bias), \(v) round(v, 3))) |>
        select(config, rep, true_cl, max_rhat, bias) |> as.data.frame() |>
        print(row.names = FALSE)
    conv <- x |> filter(max_rhat < 1.05)
    if (anyDuplicated(conv$rep)) stop("more than one converged run for a dataset in ", nm)
    cat(sprintf("datasets: %d; converged: %d; mean bias over converged %.3f (range %.3f to %.3f)\n",
                n_distinct(x$rep), nrow(conv), mean(conv$bias), min(conv$bias), max(conv$bias)))
    first3 <- conv |> filter(rep <= 3)
    cat(sprintf("  datasets 1-3 only: %d converged, mean bias %.3f\n", nrow(first3), mean(first3$bias)))
}
