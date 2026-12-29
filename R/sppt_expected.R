#' Expected unit-level power and false discovery rate of SPPT
#'
#' @description
#' Looks up the unit-level power and false discovery rate (FDR) that the
#' test achieved, in simulation, at a given `lambda_min` (the mean number of
#' events per unit in the rarer pattern). [sppt()] prints this for its own
#' result at 25 per cent signal; `sppt_expected()` gives it for any
#' `lambda_min` and for 10, 25 or 40 per cent signal.
#'
#' @details
#' The values come from the simulation of Andresen (2027): 21 pairs
#' of Vancouver property crime types on 55 spatial layers (census tracts and
#' dissemination areas in five census vintages, and hexagons of five sizes
#' in nine positions), 1,000 iterations each, with the units of largest
#' effect size (Cohen's h) as true signal. Power is the share of true-signal
#' units flagged; the FDR is the share of flagged units that are not true
#' signal.
#'
#' * `power_pred` is predicted power from a line in \eqn{\log}
#'   `lambda_min` fitted over the pair-by-scale cells; for mid-p values,
#'   no correction, `alpha = 0.05` and 25 per cent signal it is
#'   \eqn{0.298 + 0.175 \log \lambda_{min}}{0.298 + 0.175 log(lambda_min)}.
#'   It is clipped to the interval from 0 to 1.
#' * `power_mean`, `power_lo` and `power_hi` are the mean, 5th and 95th
#'   percentiles of power over the simulated pair-by-layer cells with a
#'   similar `lambda_min` (within a factor of about 1.4, widened until at
#'   least eight crime-type pairs are included); `fdr_mean`, `fdr_lo` and
#'   `fdr_hi` likewise for the FDR.
#'
#' The ranges, not the predicted value, are the point: `lambda_min` sets
#' what the test can resolve, and pairs at the same `lambda_min` differ
#' widely. The FDR also depends on how many units truly differ (`signal`),
#' which an analysis cannot know. These are expectations for patterns like
#' the simulated ones, not properties of a particular map. Values are
#' available for `alpha` of 0.01, 0.05, 0.10 or 0.25, no correction, `"BH"`
#' or `"BY"`, permutation (mid-p or exact) or bootstrap p-values, and
#' `lambda_min` from 0.68 to 105, the simulated range.
#'
#' @param lambda_min Mean events per unit in the rarer pattern, as reported
#'   by [sppt()]. A vector gives one row each.
#' @param alpha Significance level. Default 0.05.
#' @param correction `"none"` (default), `"BH"` or `"BY"`.
#' @param method `"permutation"` (default) or `"bootstrap"`.
#' @param pvalue_type For permutation, `"mid"` (default) or `"exact"`.
#' @param signal Per cent of units that truly differ: 10, 25 (default) or
#'   40.
#' @return A data frame with one row per `lambda_min`: `lambda_min`,
#'   `signal`, `power_pred`, `power_mean`, `power_lo`, `power_hi`,
#'   `fdr_mean`, `fdr_lo`, `fdr_hi`, `n_pairs` (crime-type pairs behind the
#'   ranges) and `note` (why values are missing, if they are).
#' @references
#' Andresen, M.A. (2027). Properties of the spatial point pattern test:
#' Unit-level performance, error geography, and cluster-level inference
#' across scales. *Journal of Criminal Justice*, 108, Article 102802.
#' \doi{10.1016/j.jcrimjus.2026.102802}
#' @examples
#' sppt_expected(c(1, 3, 16))
#' sppt_expected(3, signal = 10)
#' @export
sppt_expected <- function(lambda_min, alpha = 0.05, correction = "none",
                          method = "permutation", pvalue_type = "mid",
                          signal = 25) {
  if (!is.numeric(lambda_min) || any(is.na(lambda_min)) ||
      any(lambda_min <= 0))
    stop("`lambda_min` must be positive numbers.", call. = FALSE)
  if (!signal %in% c(10, 25, 40))
    stop("`signal` must be 10, 25 or 40.", call. = FALSE)
  out <- data.frame(lambda_min = lambda_min, signal = signal,
                    power_pred = NA_real_, power_mean = NA_real_,
                    power_lo = NA_real_, power_hi = NA_real_,
                    fdr_mean = NA_real_, fdr_lo = NA_real_, fdr_hi = NA_real_,
                    n_pairs = NA_integer_, note = NA_character_,
                    stringsAsFactors = FALSE)
  key <- expected_key(alpha, correction, method, pvalue_type)
  if (!is.null(key$note)) {
    out$note <- key$note
    return(out)
  }
  sel <- perf_grid$method == key$method &
    perf_grid$correction == key$correction &
    abs(perf_grid$alpha - alpha) < 1e-9 & perf_grid$gt_level == signal
  g <- perf_grid[sel, ]
  g <- g[order(g$lnl), ]
  cf <- perf_coef[perf_coef$method == key$method &
                    perf_coef$correction == key$correction &
                    abs(perf_coef$alpha - alpha) < 1e-9 &
                    perf_coef$gt_level == signal, ]
  lnl <- log(lambda_min)
  inside <- lambda_min >= perf_range[1L] * (1 - 1e-9) &
    lambda_min <= perf_range[2L] * (1 + 1e-9)
  out$note[!inside] <- sprintf(
    "lambda_min outside the simulated range (%.2f to %.0f)",
    perf_range[1L], perf_range[2L])
  if (any(inside)) {
    x <- pmin(pmax(lnl[inside], min(g$lnl)), max(g$lnl))
    at <- function(col) stats::approx(g$lnl, g[[col]], xout = x)$y
    out$power_pred[inside] <- pmin(pmax(cf$b0 + cf$b1 * lnl[inside], 0), 1)
    for (col in c("power_mean", "power_lo", "power_hi", "fdr_mean",
                  "fdr_lo", "fdr_hi"))
      out[[col]][inside] <- at(col)
    out$n_pairs[inside] <- as.integer(round(at("n_pairs")))
  }
  out
}

# The simulated setting that matches an analysis, or a note saying why none
# does.
expected_key <- function(alpha, correction, method, pvalue_type) {
  if (!correction %in% c("none", "BH", "BY"))
    return(list(note = sprintf("not simulated for correction = \"%s\"",
                               correction)))
  if (!any(abs(alpha - c(0.01, 0.05, 0.1, 0.25)) < 1e-9))
    return(list(note = sprintf("not simulated for alpha = %s",
                               format(alpha))))
  m <- if (identical(method, "bootstrap")) "bootstrap" else
    if (identical(pvalue_type, "exact")) "perm_exact" else "perm_midp"
  list(method = m,
       correction = if (correction == "none") "uncorrected" else correction,
       note = NULL)
}

# Console lines for the expected power and FDR at an analysis's lambda_min.
expected_lines <- function(e) {
  if (is.null(e)) return("")
  if (!is.na(e$note[1L]))
    return(field_lines("Expected", paste0("not available: ", e$note[1L])))
  txt <- sprintf(paste(
    "power %.2f (%.2f to %.2f), FDR %.2f (%.2f to %.2f), if %d%% of units",
    "truly differ (simulated Vancouver crime pairs at a similar",
    "lambda_min; Andresen, 2027)%s"),
    e$power_pred, e$power_lo, e$power_hi, e$fdr_mean, e$fdr_lo, e$fdr_hi,
    as.integer(e$signal),
    if (isTRUE(e$n_pairs < 8)) sprintf("; only %d pairs simulated here",
                                       e$n_pairs) else "")
  field_lines("Expected", txt)
}
