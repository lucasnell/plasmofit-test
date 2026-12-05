## Count the FREE PARAMETERS of each saved fit, re-derived from the fit
## itself rather than asserted. 2026-12-03.
##
## WHY THIS EXISTS. Two parameter counts quoted in claude/findings.md were
## wrong. `rstan`'s `@par_dims` lists the `parameters` block AND the
## `transformed parameters` block together, so counting everything in it
## double-counts anything assembled downstream -- in archer_fit.stan the
## transformed `logit_cl[13]` sits beside the parameters `mu_logit_cl`,
## `sigma_logit_cl` and `eta_cl[13]` that build it. Separately, a
## `unit_vector[2]` stores two numbers but has ONE degree of freedom (an
## angle on the circle), so a count of stored values overstates every model
## that has per-unit offsets or phases.
##
## WHAT THE CELLS ARE. `dof` is degrees of freedom in the Stan `parameters`
## block with each `unit_vector[2]` counted once -- the number to read
## `p_loo` against. `stored` is the number of values those same declarations
## occupy, which is what an earlier note's "113" for entry 54 was. The two
## differ only by the unit vectors. Zero-sized declarations, which is how
## this model switches features off, are omitted from the breakdown.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/par-count.R > _data/par-count-<date>.txt

.libPaths("/home/lan68/R/x86_64-pc-linux-gnu-library/4.6")
suppressPackageStartupMessages(library(rstan))
options(width = 170)

## the `parameters` block of archer_fit.stan and its pooled variants, in
## declaration order. Anything else in @par_dims is a transformed parameter
## or a generated quantity and is NOT a free parameter.
PB <- c("b_shape_free", "b_off_vec", "start_alpha", "start_beta", "phase_vec",
        "start_mode", "start_conc", "delay", "log10_total0", "delta_total0",
        "sigma_total0", "mu_logit_R", "sigma_logit_R", "eta_R",
        "mu_logit_cl", "sigma_logit_cl", "eta_cl",   # archer_fit.stan
        "logit_cl",                                   # pooled_cl: a SCALAR here
        "logit_R",                                    # pooled_R/both: SCALAR
        "z_sd_iRBC")

FITS <- data.frame(
    entry = c(54, 63, 64, 65, 66, 67, 69, 70, 71, 72, 73, 74, 75, 76, 78, 79),
    cfg = c("np_wide_total0_nc384_t",
            "np_start13phase_ncp_ad99_nc384_t",
            sprintf("np_startw%d_ncp_ad99_nc384_t-pinned", c(13, 18, 24, 27)),
            sprintf("pcl_startw%d_ad99_nc384_t-pinned", c(13, 18, 24, 27)),
            "pcl_start13phase_ad99_nc384_t-pinned",
            "pcl_wide_total0_nc384_t-pinned",
            "pb_t0series_sd27_nc768-pinned",
            "pb_t0series_sd1_nc768-pinned",
            "pb_t0series_sd13_nc768-pinned",
            "pcl_startw24_t0series_nc384-pinned"),
    stringsAsFactors = FALSE)

cat("Free parameters per fit. `dof` counts degrees of freedom in the Stan\n")
cat("parameters block, a unit_vector[2] counted ONCE; `stored` counts the\n")
cat("values those declarations occupy. Zero-sized declarations are omitted.\n\n")
for (i in seq_len(nrow(FITS))) {
    p <- sprintf("_data/wock-fit-%s.rds", FITS$cfg[i])
    if (!file.exists(p)) { cat(sprintf("entry %2d: not found\n", FITS$entry[i])); next }
    f <- readRDS(p); dm <- f@par_dims
    ## logit_cl is a PARAMETER (scalar) in pooled_cl and a TRANSFORMED
    ## PARAMETER (length n_grp_cl) in archer_fit.stan; tell them apart by
    ## whether mu_logit_cl exists, since only the hierarchy declares it
    ## Same for logit_R, which is a SCALAR parameter in pooled_R and
    ## pooled_both and a TRANSFORMED parameter of length n_grp_R in
    ## archer_fit.stan. Omitting it from PB is what made this script return
    ## 209 and 183 for entries 75 and 76 where findings.md cites 210 and 184
    ## from the hand counts (audit, 2026-12-04, item 10): the hand counts
    ## were right and this script's provenance was not.
    pb <- PB
    if ("mu_logit_cl" %in% names(dm)) pb <- setdiff(pb, "logit_cl")
    if ("mu_logit_R" %in% names(dm))  pb <- setdiff(pb, "logit_R")
    dof <- 0; stored <- 0; parts <- character()
    for (n in intersect(pb, names(dm))) {
        d <- dm[[n]]
        sz <- if (length(d) == 0) 1L else as.integer(prod(d))
        if (sz == 0) next
        ## a unit_vector[2] appears as n x 2 and carries n angles
        df <- if (length(d) == 2 && d[2] == 2) as.integer(d[1]) else sz
        parts <- c(parts, sprintf("%s=%d", n, df)); dof <- dof + df; stored <- stored + sz
    }
    cat(sprintf("entry %2d  dof %3d  stored %3d   %s\n",
                FITS$entry[i], dof, stored, paste(parts, collapse = " ")))
    f <- NULL; gc(FALSE)
}
cat("\nDONE\n")
