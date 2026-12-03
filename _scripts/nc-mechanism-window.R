## nc-mechanism.R's whole-trajectory test, restricted to the window the data
## actually cover. That script fits from t = 0 to 48/96/144 h; observations run
## from 72 h to 216 h, so the first 1.6 cycles are never seen. Here: generate a
## noiseless trajectory at one n_c (cycle_length 45.012 h, R 6.5, mu 0,
## b_offset 0.25, log10_total0 1), then find the cycle_length that best
## reproduces log10(y + 1) over 72-216 h (0.5 h grid, least squares) at another
## n_c. "fixed" holds R and log10_total0 at their true values; "free"
## re-optimises them with cycle_length; "free+b_shape" also re-optimises
## b_shape (log scale, kept within 2-5000). b_offset stays at the truth.
## Deterministic: no noise, no priors, no sampler.
##
##   cd /home2/lan68/plasmofit/plasmofit-test
##   Rscript --vanilla _scripts/nc-mechanism-window.R > _data/nc-mechanism-window-<date>.txt

suppressPackageStartupMessages(library(plasmofit))

CL0 <- 45.012; R0 <- 6.5; MU <- 0; T0 <- 1; DT <- 0.5; BOFF <- 0.25
ts <- seq(DT, 216, by = DT)
win <- ts >= 72

traj <- function(cl, n_c, b_shape, R = R0, t0 = T0) {
    y0 <- plasmofit:::generate_starts(cl, n_c, b_shape, BOFF, t0)
    plasmofit:::mat_exp_series(y0, cl, n_c, R, MU, ts, DT)
}

best_cl <- function(n_gen, n_fit, b_shape, free, free_bs = FALSE) {
    lt <- log10(traj(CL0, n_gen, b_shape) + 1)[win]
    obj <- function(par) {
        R  <- if (free) exp(par[2]) else R0
        t0 <- if (free) par[3] else T0
        bs <- if (free_bs) exp(par[4]) else b_shape
        if (bs <= 2 || bs > 5000) return(1e12)
        yh <- tryCatch(traj(par[1], n_fit, bs, R, t0), error = function(e) NULL)
        if (is.null(yh) || any(!is.finite(yh))) return(1e12)
        sum((log10(yh + 1)[win] - lt)^2)
    }
    if (free_bs) {
        o <- optim(c(CL0, log(R0), T0, log(b_shape)), obj, method = "Nelder-Mead",
                   control = list(reltol = 1e-12, maxit = 8000))
        c(cl = o$par[1], rss = o$value, bs = exp(o$par[4]))
    } else if (free) {
        o <- optim(c(CL0, log(R0), T0), obj, method = "Nelder-Mead",
                   control = list(reltol = 1e-12, maxit = 4000))
        c(cl = o$par[1], rss = o$value, bs = b_shape)
    } else {
        o <- optimize(function(cl) obj(c(cl)), c(38, 52), tol = 1e-7)
        c(cl = o$minimum, rss = o$objective, bs = b_shape)
    }
}

grid <- expand.grid(b_shape = c(15, 400), pair = c("96>192", "96>384", "384>96", "384>192"),
                    nuisances = c("fixed", "free", "free+b_shape"), stringsAsFactors = FALSE)
rows <- lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]
    nn <- as.integer(strsplit(g$pair, ">")[[1]])
    b <- best_cl(nn[1], nn[2], g$b_shape, g$nuisances != "fixed",
                 g$nuisances == "free+b_shape")
    data.frame(b_shape = g$b_shape, n_c_generated = nn[1], n_c_fitted = nn[2],
               nuisances = g$nuisances, best_cl = round(b[["cl"]], 3),
               shift = round(b[["cl"]] - CL0, 3), fitted_b_shape = signif(b[["bs"]], 3),
               rss = signif(b[["rss"]], 3))
})
res <- do.call(rbind, rows)
res <- res[order(res$nuisances, res$b_shape, res$n_c_generated, res$n_c_fitted), ]

cat("Cells: the cycle_length (h) that best reproduces, over 72-216 h, a noiseless\n",
    "trajectory generated at n_c_generated with cycle_length ", CL0, " h, when\n",
    "fitted at n_c_fitted; shift = best_cl - ", CL0, " (negative = fitted shorter).\n",
    "rss = residual sum of squares in log10 units over 289 grid points.\n\n", sep = "")
print(res, row.names = FALSE)
