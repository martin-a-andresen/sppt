# Builds the expected-performance table in R/sysdata.rda from the simulation
# results of Andresen (2027, Journal of Criminal Justice, 108, 102802,
# doi:10.1016/j.jcrimjus.2026.102802): 21 pairs of
# Vancouver property crime types, 55 spatial layers (census tracts and
# dissemination areas in five census vintages, hexagons of five sizes in nine
# positions), 1,000 iterations per cell, effect-size ground truth at 10, 25
# and 40 per cent signal.
#
# data-raw/expected_performance_sims.csv.gz holds the columns used here from
# the 21 per-pair files signal_<A>_<B>.csv of that run.
#
# For each setting (p-values, correction, alpha, signal) and each lambda_min
# on a grid, the table gives
#   * power_pred: power from a line in log lambda_min fitted to the 147 pair
#     by scale cells (for mid-p, uncorrected, alpha = 0.05 and 25 per cent
#     signal, the published 0.298 + 0.175 log lambda_min), clipped to [0, 1];
#   * the mean, 5th and 95th percentiles of power and of the false discovery
#     rate over the simulated pair-by-layer cells whose lambda_min lies within
#     a window of the grid value (+/- 0.35 in log lambda_min, widened in steps
#     until at least 8 pairs are included).

sims <- utils::read.csv(gzfile("data-raw/expected_performance_sims.csv.gz"),
                        stringsAsFactors = FALSE)
sims$lnl <- log(sims$pu_min)

grid_lnl <- seq(log(min(sims$pu_min)), log(max(sims$pu_min)),
                length.out = 60)
settings <- unique(sims[c("method", "correction", "alpha", "gt_level")])

q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
rows <- list()
coefs <- list()
for (i in seq_len(nrow(settings))) {
  st <- settings[i, ]
  s <- sims[sims$method == st$method & sims$correction == st$correction &
              abs(sims$alpha - st$alpha) < 1e-9 &
              sims$gt_level == st$gt_level, ]
  # line in log lambda_min over the pair-by-scale cells, as published
  cells <- stats::aggregate(cbind(pu_min, mean_power) ~ pair + scale_name,
                            data = s, FUN = mean)
  fit <- stats::lm(mean_power ~ log(pu_min), data = cells)
  coefs[[i]] <- data.frame(st, b0 = unname(stats::coef(fit)[1]),
                           b1 = unname(stats::coef(fit)[2]),
                           r2 = summary(fit)$r.squared, n_cells = nrow(cells))
  for (g in grid_lnl) {
    h <- 0.35
    repeat {
      w <- s[abs(s$lnl - g) <= h, ]
      if (length(unique(w$pair)) >= 8 || h > 1.2) break
      h <- h * 1.25
    }
    rows[[length(rows) + 1L]] <- data.frame(
      st, lnl = g, window = h, n_cells = nrow(w),
      n_pairs = length(unique(w$pair)),
      power_mean = mean(w$mean_power, na.rm = TRUE),
      power_lo = q(w$mean_power, 0.05), power_hi = q(w$mean_power, 0.95),
      fdr_mean = mean(w$mean_fdr, na.rm = TRUE),
      fdr_lo = q(w$mean_fdr, 0.05), fdr_hi = q(w$mean_fdr, 0.95))
  }
}
perf_grid <- do.call(rbind, rows)
perf_coef <- do.call(rbind, coefs)
perf_range <- range(sims$pu_min)

# Four decimals is more than the 1,000-iteration means support, and keeps
# the tables small enough to embed as text in the standalone scripts. Stored
# as round(x * s) / s, which the standalone scripts reproduce exactly.
q <- function(x, s) round(x * s) / s
for (v in c("power_mean", "power_lo", "power_hi", "fdr_mean", "fdr_lo",
            "fdr_hi"))
  perf_grid[[v]] <- q(perf_grid[[v]], 1e4)
perf_grid$lnl <- q(perf_grid$lnl, 1e6)
perf_grid$window <- q(perf_grid$window, 1e6)
for (v in c("b0", "b1", "r2")) perf_coef[[v]] <- q(perf_coef[[v]], 1e6)
perf_range <- q(perf_range, 1e6)
rownames(perf_grid) <- rownames(perf_coef) <- NULL

usethis::use_data(perf_grid, perf_coef, perf_range, internal = TRUE,
                  overwrite = TRUE, compress = "xz")
