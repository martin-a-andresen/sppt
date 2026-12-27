#' Omnibus longitudinal test: one exact test per unit over all periods
#'
#' @description
#' Tests, for each unit, whether its share of the study area's events stayed
#' constant across all `T` periods, with one test that uses every period at
#' once instead of `T - 1` comparisons with a base period. No period is
#' privileged, so an unusual first year does not enter every comparison.
#'
#' Given the unit's total over the series, \eqn{n_i}, and the study area's
#' totals by period, \eqn{N_1, \dots, N_T}, the unit's counts by period
#' follow a multivariate hypergeometric distribution under a constant
#' share: its \eqn{n_i} events are a random draw, without replacement, from
#' the study area's events labelled by period. This is the exact
#' conditional null of the unit-by-period 2 x T table (the unit against the
#' rest of the study area), and with `T = 2` it is the permutation test of
#' [sppt()] on shares (SPPT-p; Andresen 2027).
#'
#' @details
#' **Statistics.** With expected counts \eqn{E_t = n_i q_t}, where
#' \eqn{q_t = N_t / N} and \eqn{N = \sum_t N_t}, the omnibus statistic is
#' \deqn{Q = \frac{N - 1}{n_i (N - n_i)} \sum_t \frac{(n_{it} - E_t)^2}{q_t},}
#' the Pearson statistic of the 2 x T table scaled by \eqn{(N - 1)/N}, on
#' \eqn{T - 1} degrees of freedom. It partitions exactly into a linear
#' contrast \eqn{Z_1} (1 df), a quadratic contrast \eqn{Z_2} (1 df) and a
#' residual \eqn{Q - Z_1^2 - Z_2^2} (\eqn{T - 3} df). The contrast scores
#' are orthonormal polynomials in period under the weights \eqn{q_t}
#' (Gram-Schmidt on 1, \eqn{t}, \eqn{t^2}), not under equal weights, so that
#' \eqn{Z_1} and \eqn{Z_2} are uncorrelated with unit variance under the
#' null whatever the study-area totals do. The linear contrast is the
#' Cochran-Armitage trend test of the 2 x T table. A fifth statistic, the
#' largest absolute standardized residual of any one period, \eqn{M}, gives
#' the simultaneous band for plotting a unit's series
#' ([plot.sppt_omnibus()]).
#'
#' **Reported test.** The omnibus p-value (`p_omnibus`) is the test of
#' whether the unit's share changed at all. The linear contrast is the test
#' of a trend: it concentrates the evidence for a gradual change on one
#' degree of freedom, so it can be significant when the omnibus is not.
#' The band describes; it is not a second test of the unit.
#'
#' **p-values.** Linear and quadratic contrasts are two-sided (by
#' \eqn{|Z|}); \eqn{Q}, the residual and \eqn{M} are upper-tailed. The exact
#' p-value is the null probability of a statistic at least as large as
#' observed; the mid-p value counts arrangements with the same value of the
#' statistic as observed at half weight (Lancaster 1961). With
#' `pvalue_type = "auto"` (default), mid-p values are used without a
#' multiple testing correction and exact p-values with one, as in [sppt()].
#' Both are returned. Units with the same total share one null
#' distribution, which is computed once.
#'
#' **Routes.** With `route = "auto"` (default) the null is enumerated
#' exactly when its support, at most \eqn{\binom{n_i + T - 1}{T - 1}}
#' arrangements, has no more than `max_support` points. With few periods
#' every unit is enumerated; with 23 periods exact enumeration reaches
#' totals of about 5. Above that, the null is simulated by `R` multivariate
#' hypergeometric draws, with the bounded Monte Carlo p-values
#' \eqn{(1 + r_{\ge})/(R + 1)} (exact) and
#' \eqn{(0.5 + r_{>} + 0.5 r_{=})/(R + 1)} (mid), where \eqn{r_{\ge}},
#' \eqn{r_{>}} and \eqn{r_{=}} count the draws with a statistic at least
#' as large as, larger than and equal to the observed one. In busy units,
#' where the asymptotic distributions hold, they replace the simulation for
#' p-values: the normal distribution for the two contrasts from a total of
#' `asymptotic["contrast"]` events (default 50), and the chi-square
#' distribution for the omnibus (\eqn{T - 1} df) and the residual
#' (\eqn{T - 3} df) from `asymptotic["omnibus"]` (default 500), without a
#' correction only. The simultaneous band has no usable asymptotic form at
#' these totals and is always simulated. The defaults come from size
#' checks under the totals of Vancouver, where the chi-square is liberal
#' below a few hundred events when the totals decline steeply over the
#' series, and the normal holds from small totals. `route = "exact"` or
#' `"monte_carlo"` forces one route for every unit and statistic. The
#' route of each unit's omnibus p-value is recorded.
#'
#' **Multiple testing.** No correction is applied by default. `correction`
#' applies a method of [stats::p.adjust()] to the omnibus p-values of the
#' tested units, in `p_omnibus_adj`. Under a correction, the Monte Carlo
#' floor \eqn{1/(R + 1)} can stop units from passing the smallest threshold
#' of the procedure (\eqn{\alpha/m} for `"BH"`, \eqn{\alpha/(m H_m)} for
#' `"BY"`, with \eqn{m} tests). Units at the floor are therefore simulated
#' again, with ten times as many draws at each step, until they leave the
#' floor or the floor is below that threshold (at most `R_max` draws).
#' The chi-square is not used under a correction, because its relative
#' error is largest in the far tail.
#'
#' **Classification** (provisional). First, a unit is an `"episode"` when
#' the band is significant (`p_max` at most `alpha`) and the period of the
#' largest standardized residual carries at least `episode_share` (default
#' 0.6) of the omnibus statistic (`max_share`); `episode_period` is that
#' period. A single unusual period also loads on the linear and quadratic
#' contrasts, so without this step most strong one-period episodes are
#' called trends or peaks. Otherwise, in order: a significant linear
#' contrast gives `"increasing"` or `"decreasing"` (the unit's share rising
#' or falling); otherwise a significant quadratic contrast gives `"peak"`
#' or `"dip"`; otherwise a significant residual gives `"episode"`, with the
#' period whose standardized residual, after the linear and quadratic parts
#' are removed, is largest in `episode_period`; otherwise a significant
#' omnibus gives `"irregular"`; otherwise `"stable"`. In simulations under
#' Vancouver's totals, the episode step found a planted single-year tripling
#' at the right period in 69 per cent of units with 200 events and 90 per
#' cent with 500, and called 4.7 per cent of planted trends, steps, peaks
#' and dips episodes. The classes are read from several uncorrected tests,
#' so about 15 per cent of units with a constant share get a class other
#' than `"stable"` at `alpha = 0.05`. Under a correction,
#' only units whose adjusted omnibus p-value is at most `alpha` are
#' classified, and the parts are read at `alpha` within them; other units
#' are `"stable"`. Units with no events over the series are `"no events"`
#' and are not tested.
#'
#' **Scope.** The test is on shares: a change shared proportionally by the
#' whole study area leaves every share unchanged and is not detected. The
#' study area's totals by period are returned with the result.
#'
#' @param data An `sf` object or data frame with one row per unit.
#' @param group_col Column with unit ids.
#' @param count_col At least two count columns, one per period, in time
#'   order.
#' @param alpha Significance level for the classification. Default 0.05.
#' @param pvalue_type `"auto"` (default), `"mid"` or `"exact"`: the p-values
#'   used for the classification and the correction. `"auto"` uses mid-p
#'   values without a correction and exact p-values with one.
#' @param correction Multiple testing correction of the omnibus p-values: a
#'   method of [stats::p.adjust()] (`"BY"`, `"BH"`, `"bonferroni"`,
#'   `"holm"`, `"hochberg"`, `"hommel"`) or `"none"` (default).
#' @param route `"auto"` (default), `"exact"` or `"monte_carlo"`. See
#'   Details.
#' @param asymptotic Unit totals from which `route = "auto"` uses the normal
#'   distribution for the contrasts and the chi-square for the omnibus and
#'   the residual: a vector `c(contrast = 50, omnibus = 500)` (default).
#'   `NULL` or `FALSE` turns the asymptotic p-values off.
#' @param max_support Largest null support enumerated exactly under
#'   `route = "auto"`. Default 2e5.
#' @param episode_share Smallest share of the omnibus statistic carried by
#'   the period of the largest standardized residual for a unit with a
#'   significant band to be called an episode. Default 0.6. `NULL` turns
#'   the step off.
#' @param R Monte Carlo draws per distinct unit total. Default 9999.
#' @param R_max Most draws per unit total when refining p-values at the
#'   Monte Carlo floor under a correction. Default 1e7.
#' @param seed Optional random seed for the Monte Carlo route.
#' @param prefix Prefix for the output columns. `NULL` (default) derives it
#'   from `count_col`, for example `"BNER_"`.
#' @param verbose Print the summary. Default `TRUE`.
#' @return The input with, for each unit (columns prefixed): `n` (events
#'   over the series), `route` (of the omnibus p-value: `"exact"`,
#'   `"monte_carlo"` or `"chisq"`), `Q`, `z_linear`, `z_quadratic`,
#'   `max_resid`, `max_period`, `max_share` (the share of the omnibus
#'   statistic in `max_period`), exact and mid p-values for the omnibus,
#'   linear, quadratic, residual and maximum statistics (`p_omnibus`,
#'   `p_omnibus_mid`, ...), `p_omnibus_adj` (with a correction only), the
#'   simultaneous band critical value `band_crit` (the 1 - `alpha` quantile
#'   of \eqn{M} under the null), `category` and `episode_period`.
#'   Attributes: `"omnibus"` with the study-area totals, \eqn{q}, the
#'   contrast scores and the settings, and `"std_residuals"`, the
#'   units-by-periods matrix of standardized residuals.
#' @references
#' Andresen, M.A. (2027). Properties of the spatial point pattern test:
#' Unit-level performance, error geography, and cluster-level inference
#' across scales. *Journal of Criminal Justice*, 108, Article 102802.
#'
#' Lancaster, H.O. (1961). Significance tests in discrete distributions.
#' *Journal of the American Statistical Association*, 56(294), 223-234.
#' @seealso [sppt_longitudinal()], [sppt()]
#' @examples
#' # Census tracts over ten years (fewer Monte Carlo draws to keep the
#' # example quick; keep the default R for real analyses)
#' o <- sppt_omnibus(vancouver_ct, group_col = "id",
#'                   count_col = paste0("BNER", 2016:2025), R = 999, seed = 1)
#' head(o[, c("id", "BNER_n", "BNER_category", "BNER_p_omnibus_mid")])
#' plot(o, max_units = 4)
#' @export
sppt_omnibus <- function(data, group_col = "group", count_col,
                         alpha = 0.05,
                         pvalue_type = c("auto", "mid", "exact"),
                         correction = "none",
                         route = c("auto", "exact", "monte_carlo"),
                         asymptotic = c(contrast = 50, omnibus = 500),
                         episode_share = 0.6,
                         max_support = 2e5, R = 9999L, R_max = 1e7,
                         seed = NULL, prefix = NULL, verbose = TRUE) {
  pvalue_type <- match.arg(pvalue_type)
  route       <- match.arg(route)
  if (!is.data.frame(data)) stop("`data` must be a data frame or sf object.",
                                 call. = FALSE)
  if (!group_col %in% names(data))
    stop("`group_col` '", group_col, "' not found.", call. = FALSE)
  if (length(count_col) < 2L)
    stop("`count_col` must name at least 2 periods.", call. = FALSE)
  miss <- setdiff(count_col, names(data))
  if (length(miss))
    stop("Count columns not found: ", paste(miss, collapse = ", "),
         call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
    stop("`alpha` must be a single number in (0, 1).", call. = FALSE)
  valid_corrections <- c("none", "BY", "BH", "bonferroni", "holm",
                         "hochberg", "hommel")
  if (!is.character(correction) || length(correction) != 1L ||
      !correction %in% valid_corrections)
    stop("`correction` must be one of: ",
         paste(valid_corrections, collapse = ", "), ".", call. = FALSE)
  R <- as.integer(R)
  if (is.na(R) || R < 99L) stop("`R` must be at least 99.", call. = FALSE)
  if (!is.numeric(R_max) || length(R_max) != 1L || is.na(R_max) || R_max < R)
    stop("`R_max` must be a single number at least `R`.", call. = FALSE)
  asym <- omnibus_asymptotic(asymptotic)
  if (!is.null(episode_share) &&
      (!is.numeric(episode_share) || length(episode_share) != 1L ||
       is.na(episode_share) || episode_share <= 0 || episode_share > 1))
    stop("`episode_share` must be NULL or a single number in (0, 1].",
         call. = FALSE)
  p_type <- if (pvalue_type == "auto")
    (if (correction == "none") "mid" else "exact") else pvalue_type
  if (correction != "none" && p_type == "mid")
    warning("Mid-p values are not guaranteed to be valid, so the ",
            "correction's error control is not guaranteed; use ",
            "pvalue_type = \"auto\" or \"exact\" with a correction.",
            call. = FALSE)

  df <- if (inherits(data, "sf")) sf::st_drop_geometry(data) else data
  C  <- as.matrix(df[, count_col, drop = FALSE])
  storage.mode(C) <- "double"
  if (anyNA(C) || any(C < 0) || any(abs(C - round(C)) > 1e-8))
    stop("Counts must be non-negative whole numbers with no missing values.",
         call. = FALSE)
  C <- round(C)
  Nt <- colSums(C)
  if (any(Nt == 0))
    stop("Period(s) with no events in the study area: ",
         paste(count_col[Nt == 0], collapse = ", "), ".", call. = FALSE)

  if (is.null(prefix)) {
    stem   <- gsub("[0-9]+$", "", count_col[1])
    prefix <- if (nchar(stem) > 0) paste0(stem, "_") else ""
  } else if (nchar(prefix) > 0 && !endsWith(prefix, "_")) {
    prefix <- paste0(prefix, "_")
  }

  if (!is.null(seed)) set.seed(seed)
  res <- omnibus_core(C, Nt, alpha = alpha, p_type = p_type,
                      correction = correction, route = route,
                      asymptotic = asym, episode_share = episode_share,
                      max_support = max_support, R = R,
                      R_max = R_max, verbose = verbose)

  tab <- res$table
  names(tab) <- paste0(prefix, names(tab))
  tab[[paste0(prefix, "max_period")]] <-
    count_col[tab[[paste0(prefix, "max_period")]]]
  tab[[paste0(prefix, "episode_period")]] <-
    count_col[tab[[paste0(prefix, "episode_period")]]]
  out <- data
  for (nm in names(tab)) out[[nm]] <- tab[[nm]]
  if (inherits(data, "sf")) out <- sf::st_sf(out)

  info <- res$info
  info$periods     <- count_col
  info$prefix      <- prefix
  info$group_col   <- group_col
  info$pvalue_type <- pvalue_type
  attr(out, "omnibus") <- info
  sr <- res$std_residuals
  dimnames(sr) <- list(as.character(df[[group_col]]), count_col)
  attr(out, "std_residuals") <- sr
  class(out) <- c("sppt_omnibus", class(out))
  if (verbose) print(out)
  invisible(out)
}

# ---------------------------------------------------------------------------
# Core computations (base R only, so they can be checked on their own)
# ---------------------------------------------------------------------------

# Validated asymptotic cutoffs: c(contrast, omnibus); Inf turns a route off.
omnibus_asymptotic <- function(a) {
  if (is.null(a) || isFALSE(a)) return(c(contrast = Inf, omnibus = Inf))
  if (!is.numeric(a) || length(a) != 2L || anyNA(a) || any(a < 1))
    stop("`asymptotic` must be NULL, FALSE or two totals, ",
         "c(contrast = 50, omnibus = 500).", call. = FALSE)
  if (!is.null(names(a))) {
    if (!setequal(names(a), c("contrast", "omnibus")))
      stop("`asymptotic` names must be \"contrast\" and \"omnibus\".",
           call. = FALSE)
    a <- a[c("contrast", "omnibus")]
  }
  stats::setNames(as.numeric(a), c("contrast", "omnibus"))
}

# Polynomial scores in period, orthonormal under the weights q: columns phi1
# (linear) and phi2 (quadratic), with sum(q * phi) = 0, sum(q * phi^2) = 1
# and sum(q * phi1 * phi2) = 0. The leading coefficient of each is positive.
omnibus_basis <- function(q) {
  T_ <- length(q)
  tt <- seq_len(T_)
  ip <- function(a, b) sum(q * a * b)
  g  <- list(rep(1, T_))
  raw <- list(tt, tt^2)
  for (k in seq_len(min(2L, T_ - 1L))) {
    v <- raw[[k]]
    for (u in g) v <- v - ip(v, u) / ip(u, u) * u
    g[[k + 1L]] <- v / sqrt(ip(v, v))
  }
  B <- matrix(NA_real_, T_, 2L, dimnames = list(NULL, c("linear", "quadratic")))
  for (k in seq_len(min(2L, T_ - 1L))) B[, k] <- g[[k + 1L]]
  B
}

# Statistics for a matrix X of arrangements (rows) of a unit with total n.
omnibus_stats <- function(X, n, Nt, B) {
  N  <- sum(Nt); q <- Nt / N; T_ <- length(Nt)
  s2 <- n * (N - n) / (N - 1)
  D  <- sweep(X, 2L, n * q)
  if (s2 <= 0) {
    z <- rep(0, nrow(X))
    return(list(Q = z, Z1 = z, Z2 = if (T_ >= 3) z else NA * z,
                Res = if (T_ >= 4) z else NA * z, M = z,
                Mper = rep(1L, nrow(X)), Eper = rep(1L, nrow(X)),
                Msh = z, Sr = matrix(0, nrow(X), T_)))
  }
  Q  <- as.vector((D^2) %*% (1 / q)) / s2
  Z1 <- as.vector(D %*% B[, 1L]) / sqrt(s2)
  Z2 <- if (T_ >= 3) as.vector(D %*% B[, 2L]) / sqrt(s2) else rep(NA_real_, nrow(X))
  Res <- if (T_ >= 4) pmax(Q - Z1^2 - Z2^2, 0) else rep(NA_real_, nrow(X))
  sdt <- sqrt(s2 * q * (1 - q))
  Sr  <- sweep(D, 2L, sdt, "/")
  A   <- abs(Sr)
  Mper <- max.col(A, ties.method = "first")
  M   <- A[cbind(seq_len(nrow(A)), Mper)]
  P   <- sweep(D^2, 2L, q, "/")                # Pearson components
  Msh <- P[cbind(seq_len(nrow(P)), Mper)] / pmax(rowSums(P), 1e-300)
  # Residual after the linear and quadratic parts, for the episode period
  fit <- outer(Z1 * sqrt(s2), B[, 1L])
  if (T_ >= 3) fit <- fit + outer(Z2 * sqrt(s2), B[, 2L])
  Dres <- D - sweep(fit, 2L, q, "*")
  Eper <- max.col(abs(sweep(Dres, 2L, sdt, "/")), ties.method = "first")
  list(Q = Q, Z1 = Z1, Z2 = Z2, Res = Res, M = M, Mper = Mper, Eper = Eper,
       Msh = Msh, Sr = Sr)
}

# The omnibus statistic alone, for the refinement draws.
omnibus_Q <- function(X, n, Nt) {
  N <- sum(Nt); q <- Nt / N
  s2 <- n * (N - n) / (N - 1)
  D <- sweep(X, 2L, n * q)
  as.vector((D^2) %*% (1 / q)) / s2
}

# All arrangements of n events over T periods with x_t <= Nt[t], and their
# multivariate hypergeometric probabilities. Support size, before the upper
# bounds, is choose(n + T - 1, T - 1).
omnibus_support <- function(n, Nt) {
  T_ <- length(Nt)
  if (n == 0) return(list(X = matrix(0, 1, T_), w = 1))
  if (T_ == 1L) return(list(X = matrix(n, 1, 1), w = 1))
  bars <- utils::combn(n + T_ - 1, T_ - 1)
  bars <- if (is.matrix(bars)) t(bars) else matrix(bars, ncol = T_ - 1)
  X <- cbind(bars, n + T_) - cbind(0, bars) - 1
  ok <- apply(X <= rep(Nt, each = nrow(X)), 1L, all)
  X <- X[ok, , drop = FALSE]
  L <- matrix(lchoose(rep(Nt, each = nrow(X)), X), nrow(X))
  lw <- rowSums(L) - lchoose(sum(Nt), n)
  list(X = X, w = exp(lw))
}

# R multivariate hypergeometric draws of n events over the periods.
omnibus_draws <- function(n, Nt, R) {
  T_ <- length(Nt)
  X <- matrix(0, R, T_)
  rem_n <- rep(n, R)
  rem_N <- sum(Nt)
  for (t in seq_len(T_ - 1L)) {
    rem_N <- rem_N - Nt[t]
    X[, t] <- stats::rhyper(R, Nt[t], rem_N, rem_n)
    rem_n <- rem_n - X[, t]
  }
  X[, T_] <- rem_n
  X
}

# Upper-tail exact and mid p-values of observed values obs against a null
# given by values v with weights w (summing to 1).
omnibus_tail <- function(v, w, obs) {
  out <- list(exact = rep(NA_real_, length(obs)), mid = rep(NA_real_, length(obs)))
  ok <- !is.na(obs)
  if (!any(ok) || all(is.na(v))) return(out)
  o <- order(v); v <- v[o]; w <- w[o]
  ge <- rev(cumsum(rev(w)))                 # P(V >= v[k])
  tol <- 1e-9 * pmax(1, abs(obs[ok]))
  k_lo <- findInterval(obs[ok] - tol, v, left.open = TRUE) + 1L  # first v >= obs - tol
  k_hi <- findInterval(obs[ok] + tol, v) + 1L                    # first v > obs + tol
  p_ge <- ifelse(k_lo > length(v), 0, ge[pmin(k_lo, length(v))])
  p_gt <- ifelse(k_hi > length(v), 0, ge[pmin(k_hi, length(v))])
  out$exact[ok] <- pmin(p_ge, 1)
  out$mid[ok]   <- pmin(p_gt + (p_ge - p_gt) / 2, 1)
  out
}

# Upper quantile of a weighted discrete distribution: the smallest value c
# with P(V > c) <= alpha.
omnibus_quantile <- function(v, w, alpha) {
  o <- order(v); v <- v[o]; w <- w[o]
  gt <- 1 - cumsum(w)                       # P(V > v[k])
  v[which(gt <= alpha + 1e-12)[1L]]
}

# Null distribution of every statistic for a unit total n.
omnibus_null <- function(n, Nt, B, route, max_support, R) {
  T_ <- length(Nt)
  size <- choose(n + T_ - 1, T_ - 1)
  use_exact <- route == "exact" || (route == "auto" && size <= max_support)
  if (use_exact) {
    sp <- omnibus_support(n, Nt)
    st <- omnibus_stats(sp$X, n, Nt, B)
    w  <- sp$w / sum(sp$w)
    list(route = "exact", w = w, st = st, R = NA_integer_)
  } else {
    X  <- omnibus_draws(n, Nt, R)
    st <- omnibus_stats(X, n, Nt, B)
    list(route = "monte_carlo", w = rep(1 / R, R), st = st, R = R)
  }
}

# Smallest threshold of a correction procedure with m tests at level alpha.
omnibus_threshold <- function(correction, m, alpha) {
  if (correction == "BY") alpha / (m * sum(1 / seq_len(m))) else alpha / m
}

# Refine Monte Carlo omnibus p-values at the floor 1/(R + 1): simulate again
# with ten times as many draws at each step, only for unit totals that have
# a unit at the floor, until no unit is at the floor or the floor is below
# p_target (at most R_max draws). Returns the updated exact and mid p-values
# and the draws used.
omnibus_refine <- function(n, Nt, Qobs, pe, pm, Rused, at_floor, p_target,
                           R_max, chunk = 50000L, verbose = TRUE) {
  R_target <- min(ceiling(1 / p_target) - 1, R_max)   # 1/(R + 1) <= p_target
  tot <- sort(unique(n[at_floor]))
  if (!length(tot) || max(Rused[at_floor]) >= R_target)
    return(list(pe = pe, pm = pm, Rused = Rused, refined = 0L,
                R_target = R_target))
  if (verbose)
    message(sprintf(paste0("Refining Monte Carlo omnibus p-values at the ",
                           "floor for %d unit total(s), up to %s draws."),
                    length(tot), format(R_target, big.mark = ",",
                                        scientific = FALSE)))
  for (nn in tot) {
    idx <- which(at_floor & n == nn)
    Rcur <- Rused[idx[1L]]
    gt <- eq <- numeric(length(idx))
    left <- rep(TRUE, length(idx))
    while (any(left) && Rcur < R_target) {
      Rnext <- min(10 * (Rcur + 1) - 1, R_target)
      todo  <- Rnext - Rcur
      while (todo > 0) {
        k  <- min(chunk, todo)
        Qd <- omnibus_Q(omnibus_draws(nn, Nt, k), nn, Nt)
        Qd <- sort(Qd)
        o  <- Qobs[idx[left]]
        tol <- 1e-9 * pmax(1, abs(o))
        n_ge <- k - findInterval(o - tol, Qd, left.open = TRUE)
        n_gt <- k - findInterval(o + tol, Qd)
        gt[left] <- gt[left] + n_gt
        eq[left] <- eq[left] + (n_ge - n_gt)
        todo <- todo - k
      }
      Rcur <- Rnext
      done <- left & (gt + eq) > 0
      j <- idx[left]
      pe[j] <- (1 + gt[left] + eq[left]) / (Rcur + 1)
      pm[j] <- (0.5 + gt[left] + 0.5 * eq[left]) / (Rcur + 1)
      Rused[j] <- Rcur
      left <- left & !done
    }
  }
  list(pe = pe, pm = pm, Rused = Rused, refined = length(tot),
       R_target = R_target)
}

omnibus_core <- function(C, Nt, alpha = 0.05, p_type = "mid",
                         correction = "none", route = "auto",
                         asymptotic = c(contrast = 50, omnibus = 500),
                         episode_share = 0.6,
                         max_support = 2e5, R = 9999L, R_max = 1e7,
                         verbose = FALSE) {
  T_ <- ncol(C); N <- sum(Nt); q <- Nt / N
  B  <- omnibus_basis(q)
  n  <- rowSums(C)
  U  <- nrow(C)
  na <- rep(NA_real_, U)
  tab <- data.frame(n = n, route = NA_character_, Q = na, z_linear = na,
                    z_quadratic = na, max_resid = na,
                    max_period = NA_integer_, max_share = na,
                    p_omnibus = na, p_omnibus_mid = na,
                    p_linear = na, p_linear_mid = na,
                    p_quadratic = na, p_quadratic_mid = na,
                    p_residual = na, p_residual_mid = na,
                    p_max = na, p_max_mid = na, band_crit = na,
                    category = "no events", episode_period = NA_integer_,
                    stringsAsFactors = FALSE)
  Sr_all <- matrix(NA_real_, U, T_)
  Rused  <- rep(NA_real_, U)
  contrast_asym <- rep(FALSE, U)
  for (nn in sort(unique(n[n > 0]))) {
    idx <- which(n == nn)
    nl  <- omnibus_null(nn, Nt, B, route, max_support, R)
    ob  <- omnibus_stats(C[idx, , drop = FALSE], nn, Nt, B)
    st  <- nl$st
    mc  <- nl$route == "monte_carlo"
    pt <- function(v_null, v_obs) {
      p <- omnibus_tail(v_null, nl$w, v_obs)
      if (mc) {                             # bounded Monte Carlo p-values
        p$exact <- (1 + p$exact * nl$R) / (nl$R + 1)
        p$mid   <- (0.5 + p$mid * nl$R) / (nl$R + 1)
      }
      p
    }
    use_norm  <- mc && route == "auto" && nn >= asymptotic[["contrast"]]
    use_chisq <- mc && route == "auto" && correction == "none" &&
      nn >= asymptotic[["omnibus"]]
    pz <- function(v_null, z) {
      if (!use_norm) return(pt(abs(v_null), abs(z)))
      p <- 2 * stats::pnorm(-abs(z))
      list(exact = p, mid = p)
    }
    pc <- function(v_null, v_obs, df) {
      if (!use_chisq) return(pt(v_null, v_obs))
      p <- stats::pchisq(v_obs, df, lower.tail = FALSE)
      list(exact = p, mid = p)
    }
    pQ <- pc(st$Q, ob$Q, T_ - 1)
    pL <- pz(st$Z1, ob$Z1)
    pq <- pz(st$Z2, ob$Z2)
    pR <- pc(st$Res, ob$Res, T_ - 3)
    pM <- pt(st$M, ob$M)
    tab$route[idx]       <- if (!mc) "exact" else if (use_chisq) "chisq"
                            else "monte_carlo"
    tab$Q[idx]           <- ob$Q
    tab$z_linear[idx]    <- ob$Z1
    tab$z_quadratic[idx] <- ob$Z2
    tab$max_resid[idx]   <- ob$M
    tab$max_period[idx]  <- ob$Mper
    tab$max_share[idx]   <- ob$Msh
    tab$p_omnibus[idx]   <- pQ$exact; tab$p_omnibus_mid[idx]   <- pQ$mid
    tab$p_linear[idx]    <- pL$exact; tab$p_linear_mid[idx]    <- pL$mid
    tab$p_quadratic[idx] <- pq$exact; tab$p_quadratic_mid[idx] <- pq$mid
    tab$p_residual[idx]  <- pR$exact; tab$p_residual_mid[idx]  <- pR$mid
    tab$p_max[idx]       <- pM$exact; tab$p_max_mid[idx]       <- pM$mid
    tab$band_crit[idx]   <- omnibus_quantile(st$M, nl$w, alpha)
    Sr_all[idx, ] <- ob$Sr
    tab$episode_period[idx] <- ob$Eper
    if (mc) Rused[idx] <- nl$R
    contrast_asym[idx] <- use_norm
  }
  tested <- n > 0
  m <- sum(tested)

  # Multiple testing: refine p-values at the Monte Carlo floor, then adjust.
  refine <- list(refined = 0L, R_target = NA_real_)
  if (correction != "none" && m > 0) {
    p_target <- omnibus_threshold(correction, m, alpha)
    pe <- tab$p_omnibus; pm <- tab$p_omnibus_mid
    at_floor <- tested & tab$route == "monte_carlo" &
      abs(pe - 1 / (Rused + 1)) < 1e-12
    if (any(at_floor, na.rm = TRUE)) {
      at_floor[is.na(at_floor)] <- FALSE
      refine <- omnibus_refine(n, Nt, tab$Q, pe, pm, Rused, at_floor,
                               p_target, R_max, verbose = verbose)
      tab$p_omnibus <- refine$pe; tab$p_omnibus_mid <- refine$pm
      Rused <- refine$Rused
      still <- at_floor & abs(tab$p_omnibus - 1 / (Rused + 1)) < 1e-12 &
        1 / (Rused + 1) > p_target
      if (any(still))
        warning(sprintf(paste0("The Monte Carlo floor (%.2g) is above the ",
                               "smallest %s threshold (%.2g) for %d units; ",
                               "raise `R_max` for full power."),
                        max(1 / (Rused[still] + 1)), correction, p_target,
                        sum(still)), call. = FALSE)
    }
    p_om <- if (p_type == "mid") tab$p_omnibus_mid else tab$p_omnibus
    adj <- rep(NA_real_, U)
    adj[tested] <- stats::p.adjust(p_om[tested], method = correction)
    tab$p_omnibus_adj <- adj
    tab <- tab[, c("n", "route", "Q", "z_linear", "z_quadratic", "max_resid",
                   "max_period", "max_share", "p_omnibus", "p_omnibus_mid",
                   "p_omnibus_adj", "p_linear", "p_linear_mid",
                   "p_quadratic", "p_quadratic_mid", "p_residual",
                   "p_residual_mid", "p_max", "p_max_mid", "band_crit",
                   "category", "episode_period")]
  }

  sfx <- if (p_type == "mid") "_mid" else ""
  sig <- function(nm) { p <- tab[[paste0(nm, sfx)]]; !is.na(p) & p <= alpha }
  changed <- if (correction == "none") tested & sig("p_omnibus")
             else tested & !is.na(tab$p_omnibus_adj) &
               tab$p_omnibus_adj <= alpha
  cat_ <- ifelse(tested, "stable", "no events")
  cat_[tested & sig("p_omnibus")] <- "irregular"
  if (T_ >= 4) cat_[tested & sig("p_residual")] <- "episode"
  if (T_ >= 3) {
    qs <- tested & sig("p_quadratic")
    cat_[qs] <- ifelse(tab$z_quadratic[qs] > 0, "dip", "peak")
  }
  ls_ <- tested & sig("p_linear")
  cat_[ls_] <- ifelse(tab$z_linear[ls_] > 0, "increasing", "decreasing")
  # Episode step (rule C): a significant band whose period carries most of Q
  ep_c <- rep(FALSE, U)
  if (!is.null(episode_share) && T_ >= 3) {
    ep_c <- tested & sig("p_max") & !is.na(tab$max_share) &
      tab$max_share >= episode_share - 1e-12
    cat_[ep_c] <- "episode"
    tab$episode_period[ep_c] <- tab$max_period[ep_c]
  }
  if (correction != "none") {
    cat_[tested & !changed] <- "stable"
    cat_[changed & cat_ == "stable"] <- "irregular"
  }
  tab$category <- cat_
  tab$episode_period[cat_ != "episode"] <- NA_integer_
  list(table = tab, std_residuals = Sr_all,
       info = list(totals = Nt, q = q, basis = B, alpha = alpha,
                   p_type = p_type, correction = correction, route = route,
                   asymptotic = asymptotic, episode_share = episode_share,
                   max_support = max_support, R = R,
                   R_max = R_max, changed = sum(changed),
                   contrast_normal = sum(contrast_asym & tested),
                   refined_totals = refine$refined,
                   R_refined = if (refine$refined > 0)
                     max(Rused, na.rm = TRUE) else NA_real_,
                   routes = table(factor(tab$route[tested],
                                         c("exact", "monte_carlo", "chisq")))))
}

#' @export
print.sppt_omnibus <- function(x, ...) {
  info <- attr(x, "omnibus")
  if (is.null(info) || is.null(info$prefix) ||
      !paste0(info$prefix, "category") %in% names(x)) {
    class(x) <- setdiff(class(x), "sppt_omnibus")
    return(print(x, ...))
  }
  p <- info$prefix
  df <- if (inherits(x, "sf")) sf::st_drop_geometry(x) else as.data.frame(x)
  n  <- df[[paste0(p, "n")]]
  cat_ <- df[[paste0(p, "category")]]
  fmt <- function(v) format(v, big.mark = ",", scientific = FALSE)
  W <- 66L
  wl <- function(...) cat(..., "\n", sep = "")
  wl(strrep("=", W)); wl("Omnibus Longitudinal SPPT"); wl(strrep("=", W))
  cat(field_lines("Periods", sprintf("%d (%s to %s)", length(info$periods),
                                     info$periods[1],
                                     info$periods[length(info$periods)])))
  cat(field_lines("Units", sprintf("%s (%s with no events, not tested)",
                                   fmt(length(n)), fmt(sum(n == 0)))))
  cat(field_lines("Events", fmt(sum(info$totals))))
  cat(field_lines("Null", "constant share; multivariate hypergeometric given the unit's total and the totals by period"))
  r <- info$routes
  rt <- sprintf("omnibus p-values exact for %s units, Monte Carlo (R = %s) for %s",
                fmt(r[["exact"]]), fmt(info$R), fmt(r[["monte_carlo"]]))
  if (r[["chisq"]] > 0)
    rt <- paste0(rt, sprintf(", chi-square for %s (totals of %s or more)",
                             fmt(r[["chisq"]]),
                             fmt(info$asymptotic[["omnibus"]])))
  if (info$contrast_normal > 0)
    rt <- paste0(rt, sprintf("; contrasts normal for %s units (totals of %s or more)",
                             fmt(info$contrast_normal),
                             fmt(info$asymptotic[["contrast"]])))
  if (info$refined_totals > 0)
    rt <- paste0(rt, sprintf("; floor refined for %s unit totals, up to R = %s",
                             fmt(info$refined_totals), fmt(info$R_refined)))
  cat(field_lines("Route", rt))
  cat(field_lines("p-values", sprintf("%s, alpha = %.3f, %s",
                                      if (info$p_type == "mid") "mid-p" else "exact",
                                      info$alpha,
                                      if (info$correction == "none") "no correction"
                                      else paste(info$correction,
                                                 "correction of the omnibus p-values"))))
  tested <- sum(n > 0)
  cat(field_lines("Changed", sprintf("%s units (%.1f%% of tested units) with %somnibus p <= alpha",
                                     fmt(info$changed),
                                     if (tested) 100 * info$changed / tested else 0,
                                     if (info$correction == "none") "" else "adjusted ")))
  wl(strrep("-", W))
  lev <- c("stable", "increasing", "decreasing", "peak", "dip", "episode",
           "irregular", "no events")
  tb <- table(factor(cat_, lev))
  for (k in lev) {
    if (k == "no events") next
    cat(sprintf("  %-14s : %6s  (%5.1f%% of tested units)\n", k,
                fmt(tb[[k]]), if (tested) 100 * tb[[k]] / tested else 0))
  }
  wl(strrep("-", W))
  note <- if (info$correction == "none")
    "The omnibus p-value tests whether a unit's share changed. A unit is an episode when its band is significant and one period carries most of the omnibus statistic; otherwise categories follow the linear, quadratic and residual parts in that order, each tested at alpha, uncorrected. The linear contrast can find a trend that the omnibus does not."
  else
    "The omnibus p-value tests whether a unit's share changed. Only units whose adjusted omnibus p-value is at most alpha are classified; within them, categories follow the linear, quadratic and residual parts in that order, each read at alpha."
  cat(field_lines("Note", paste(note, "A shared proportional change in every unit is not a change in shares and is not detected.")))
  wl(strrep("=", W))
  invisible(x)
}

#' Plot units' series with the simultaneous band
#'
#' @description
#' Draws, for selected units, the observed counts by period against the
#' counts expected under a constant share (\eqn{n_i q_t}), with the
#' simultaneous band: the expected count plus or minus `band_crit`
#' standard deviations in every period, so that under the null all periods
#' fall inside the band together with probability at least 1 - `alpha`.
#' Periods outside the band are marked.
#'
#' The band describes the series; the unit's test is its omnibus p-value
#' (and the linear contrast for a trend). The two can disagree: a unit can
#' change significantly with every period inside the band, when the change
#' is spread over many periods, and a period can fall outside the band of a
#' unit whose omnibus p-value is above `alpha`.
#'
#' @param x A result of [sppt_omnibus()].
#' @param units Unit ids (values of `group_col`) to draw. `NULL` (default)
#'   draws units that changed or have a significant part (not `"stable"`),
#'   those with the largest standardized residual first.
#' @param max_units Most units to draw. Default 12. With more units, the
#'   first `max_units` are drawn with a warning.
#' @param ncol Columns of panels. Default chosen by [ggplot2::facet_wrap()].
#' @param ... Unused.
#' @return A `ggplot` object, invisibly; it is also printed.
#' @export
plot.sppt_omnibus <- function(x, units = NULL, max_units = 12L, ncol = NULL,
                              ...) {
  info <- attr(x, "omnibus")
  if (is.null(info) || is.null(info$group_col))
    stop("`x` is not a full result of sppt_omnibus().", call. = FALSE)
  p  <- info$prefix
  df <- if (inherits(x, "sf")) sf::st_drop_geometry(x) else as.data.frame(x)
  ids <- as.character(df[[info$group_col]])
  n   <- df[[paste0(p, "n")]]
  cat_ <- df[[paste0(p, "category")]]
  if (is.null(units)) {
    sel <- which(n > 0 & cat_ != "stable")
    if (!length(sel))
      stop("No unit changed; name units to draw with `units`.", call. = FALSE)
    sel <- sel[order(-df[[paste0(p, "max_resid")]][sel])]
  } else {
    sel <- match(as.character(units), ids)
    if (anyNA(sel))
      stop("Unit(s) not found: ",
           paste(units[is.na(sel)], collapse = ", "), call. = FALSE)
    sel <- sel[n[sel] > 0]
    if (!length(sel)) stop("The units named have no events.", call. = FALSE)
  }
  if (length(sel) > max_units) {
    warning(sprintf("Drawing the first %d of %d units; raise `max_units` to draw more.",
                    max_units, length(sel)), call. = FALSE)
    sel <- sel[seq_len(max_units)]
  }
  per <- info$periods
  T_  <- length(per)
  lab_t <- gsub("^[^0-9]*", "", per)
  if (any(lab_t == "") || anyDuplicated(lab_t)) lab_t <- per
  N <- sum(info$totals); q <- info$q
  p_col <- if (info$correction != "none") paste0(p, "p_omnibus_adj")
           else if (info$p_type == "mid") paste0(p, "p_omnibus_mid")
           else paste0(p, "p_omnibus")
  rows <- lapply(sel, function(i) {
    ni <- n[i]
    s2 <- ni * (N - ni) / (N - 1)
    E  <- ni * q
    sdt <- sqrt(s2 * q * (1 - q))
    cr <- df[[paste0(p, "band_crit")]][i]
    obs <- as.numeric(unlist(df[i, per]))
    lo <- pmax(0, E - cr * sdt); hi <- pmin(ni, E + cr * sdt)
    data.frame(unit = sprintf("%s (n = %s, %s, p = %s)", ids[i], ni, cat_[i],
                              format(signif(df[[p_col]][i], 2))),
               t = seq_len(T_), observed = obs, expected = E,
               lower = lo, upper = hi,
               status = factor(ifelse(obs > hi, "Above", ifelse(obs < lo,
                               "Below", "Within")),
                               levels = c("Above", "Within", "Below")),
               stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows)
  d$unit <- factor(d$unit, levels = unique(d$unit))
  brk <- seq(1L, T_, by = max(1L, ceiling((T_ - 1) / 5)))
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$t)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         fill = "grey85") +
    ggplot2::geom_line(ggplot2::aes(y = .data$expected), colour = "grey40",
                       linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(y = .data$observed), colour = "grey20") +
    ggplot2::geom_point(ggplot2::aes(y = .data$observed, colour = .data$status),
                        size = 1.6) +
    ggplot2::scale_colour_manual(values = c(Above = "#d7301f",
                                            Within = "grey20",
                                            Below = "#2171b5"),
                                 drop = FALSE, name = NULL) +
    ggplot2::scale_x_continuous(breaks = brk, labels = lab_t[brk]) +
    ggplot2::facet_wrap(~ unit, scales = "free_y", ncol = ncol) +
    ggplot2::labs(x = "Period", y = "Events") +
    ggplot2::theme_light() +
    ggplot2::theme(legend.position = "bottom")
  print(g)
  invisible(g)
}
