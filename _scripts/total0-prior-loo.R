## Paired PSIS-LOO for widening the log10_total0 prior alone.
##
## no_pool (normal(1, 0.25), the package default) against np_wide_total0
## (normal(1, 1)); the two fits differ in that prior and nothing else. The
## figure on file (104.7, se 12.8) is the inoculum-anchored fit against
## no_pool, and prior-panel.log gives the widened prior's gain only as a
## difference of two rows against a common best fit, with no paired se. This
## writes the direct paired comparison. Reads the saved LOO objects only.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/total0-prior-loo.R > _data/total0-prior-loo-<date>.txt

suppressPackageStartupMessages(library(loo))

lo <- readRDS("_data/wock-fit-LOO-no_pool.rds")$observation
hi <- readRDS("_data/wock-fit-LOO-np_wide_total0.rds")$observation

d <- hi$pointwise[, "elpd_loo"] - lo$pointwise[, "elpd_loo"]
stopifnot(length(d) == nrow(lo$pointwise))

cat("Cells: elpd of np_wide_total0 (log10_total0 prior normal(1, 1)) minus\n",
    "no_pool (normal(1, 0.25)), summed over the shared observations; se is\n",
    "the standard error of the paired difference. Positive favours the\n",
    "widened prior.\n\n", sep = "")
print(data.frame(n_obs = length(d), elpd_diff = round(sum(d), 1),
                 se_diff = round(sqrt(length(d)) * sd(d), 1)),
      row.names = FALSE)
