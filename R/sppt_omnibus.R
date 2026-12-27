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
#' the simultaneous band for plotting a unit's series.
#'
#' **p-values.** Linear and quadratic contrasts are two-sided (by
#' \eqn{|Z|}); \eqn{Q}, the residual and \eqn{M} are upper-tailed. The exact
#' p-value is the null probability of a statistic at least as large as
#' observed; the mid-p value counts arrangements with the same value of the
#' statistic as observed at half weight (Lancaster 1961). Units with the
#' same total share one null distribution, which is computed once.
#'
#' **Routes.** With `route = "auto"` (default) the null is enumerated
#' exactly when its support, at most \eqn{\binom{n_i + T - 1}{T - 1}}
#' arrangements, has no more than `max_support` points, and simulated by
#' `R` multivariate hypergeometric draws above that, with the bounded
#' Monte Carlo p-value \eqn{(1 + r)/(R + 1)} for both p-value types. The
#' route each unit took is recorded. With few periods every unit is
#' enumerated; with 23 periods exact enumeration reaches totals of about 5.
#'
#' **Classification** (provisional). In order: a significant linear contrast
#' gives `"increasing"` or `"decreasing"` (the unit's share rising or
#' falling); otherwise a significant quadratic contrast gives `"peak"` or
#' `"dip"`; otherwise a significant residual gives `"episode"`, with the
#' period whose standardized residual, after the linear and quadratic parts
#' are removed, is largest in `episode_period`; otherwise a significant
#' omnibus gives `"irregular"`; otherwise `"stable"`. Units with no events
#' over the series are `"no events"` and are not tested.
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
#' @param pvalue_type `"mid"` (default) or `"exact"`: the p-values used for
#'   the classification. Both are returned.
#' @param route `"auto"` (default), `"exact"` or `"monte_carlo"`. See
#'   Details.
#' @param max_support Largest null support enumerated exactly under
#'   `route = "auto"`. Default 2e5.
#' @param R Monte Carlo draws per distinct unit total. Default 9999.
#' @param seed Optional random seed for the Monte Carlo route.
#' @param prefix Prefix for the output columns. `NULL` (default) derives it
#'   from `count_col`, for example `"BNER_"`.
#' @param verbose Print the summary. Default `TRUE`.
#' @return The input with, for each unit (columns prefixed): `n` (events
#'   over the series), `route`, `Q`, `z_linear`, `z_quadratic`,
#'   `max_resid`, `max_period`, exact and mid p-values for the omnibus,
#'   linear, quadratic, residual and maximum statistics (`p_omnibus`,
#'   `p_omnibus_mid`, ...), the simultaneous band critical value
#'   `band_crit` (the 1 - `alpha` quantile of \eqn{M} under the null),
#'   `category` and `episode_period`. Attributes: `"omnibus"` with the
#'   study-area totals, \eqn{q}, the contrast scores and the settings, and
#'   `"std_residuals"`, the units-by-periods matrix of standardized
#'   residuals.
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
#' head(o[, c("id", "BNER_n", "BNER_category", "BNER_p_linear_mid")])
#' @export
sppt_omnibus <- function(data, group_col = "group", count_col,
                         alpha = 0.05, pvalue_type = c("mid", "exact"),
                         route = c("auto", "exact", "monte_carlo"),
                         max_support = 2e5, R = 9999L, seed = NULL,
                         prefix = NULL, verbose = TRUE) {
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
  R <- as.integer(R)
  if (is.na(R) || R < 99L) stop("`R` must be at least 99.", call. = FALSE)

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
  res <- omnibus_core(C, Nt, alpha = alpha, pvalue_type = pvalue_type,
                      route = route, max_support = max_support, R = R)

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
  info$periods <- count_col
  info$prefix  <- prefix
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
                Sr = matrix(0, nrow(X), T_)))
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
  # Residual after the linear and quadratic parts, for the episode period
  fit <- outer(Z1 * sqrt(s2), B[, 1L])
  if (T_ >= 3) fit <- fit + outer(Z2 * sqrt(s2), B[, 2L])
  Dres <- D - sweep(fit, 2L, q, "*")
  Eper <- max.col(abs(sweep(Dres, 2L, sdt, "/")), ties.method = "first")
  list(Q = Q, Z1 = Z1, Z2 = Z2, Res = Res, M = M, Mper = Mper, Eper = Eper,
       Sr = Sr)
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

omnibus_core <- function(C, Nt, alpha = 0.05, pvalue_type = "mid",
                         route = "auto", max_support = 2e5, R = 9999L) {
  T_ <- ncol(C); N <- sum(Nt); q <- Nt / N
  B  <- omnibus_basis(q)
  n  <- rowSums(C)
  U  <- nrow(C)
  na <- rep(NA_real_, U)
  tab <- data.frame(n = n, route = NA_character_, Q = na, z_linear = na,
                    z_quadratic = na, max_resid = na,
                    max_period = NA_integer_,
                    p_omnibus = na, p_omnibus_mid = na,
                    p_linear = na, p_linear_mid = na,
                    p_quadratic = na, p_quadratic_mid = na,
                    p_residual = na, p_residual_mid = na,
                    p_max = na, p_max_mid = na, band_crit = na,
                    category = "no events", episode_period = NA_integer_,
                    stringsAsFactors = FALSE)
  Sr_all <- matrix(NA_real_, U, T_)
  nulls <- list()
  for (nn in sort(unique(n[n > 0]))) {
    idx <- which(n == nn)
    nl  <- omnibus_null(nn, Nt, B, route, max_support, R)
    ob  <- omnibus_stats(C[idx, , drop = FALSE], nn, Nt, B)
    st  <- nl$st
    pt <- function(v_null, v_obs) {
      p <- omnibus_tail(v_null, nl$w, v_obs)
      if (nl$route == "monte_carlo") {     # bounded Monte Carlo p-value
        r <- round(p$exact * nl$R)
        p$exact <- p$mid <- (1 + r) / (nl$R + 1)
      }
      p
    }
    pQ <- pt(st$Q, ob$Q)
    pL <- pt(abs(st$Z1), abs(ob$Z1))
    pq <- pt(abs(st$Z2), abs(ob$Z2))
    pR <- pt(st$Res, ob$Res)
    pM <- pt(st$M, ob$M)
    tab$route[idx]       <- nl$route
    tab$Q[idx]           <- ob$Q
    tab$z_linear[idx]    <- ob$Z1
    tab$z_quadratic[idx] <- ob$Z2
    tab$max_resid[idx]   <- ob$M
    tab$max_period[idx]  <- ob$Mper
    tab$p_omnibus[idx]   <- pQ$exact; tab$p_omnibus_mid[idx]   <- pQ$mid
    tab$p_linear[idx]    <- pL$exact; tab$p_linear_mid[idx]    <- pL$mid
    tab$p_quadratic[idx] <- pq$exact; tab$p_quadratic_mid[idx] <- pq$mid
    tab$p_residual[idx]  <- pR$exact; tab$p_residual_mid[idx]  <- pR$mid
    tab$p_max[idx]       <- pM$exact; tab$p_max_mid[idx]       <- pM$mid
    tab$band_crit[idx]   <- omnibus_quantile(st$M, nl$w, alpha)
    Sr_all[idx, ] <- ob$Sr
    tab$episode_period[idx] <- ob$Eper
    nulls[[as.character(nn)]] <- nl$route
  }
  sfx <- if (pvalue_type == "mid") "_mid" else ""
  sig <- function(nm) { p <- tab[[paste0(nm, sfx)]]; !is.na(p) & p <= alpha }
  tested <- n > 0
  cat_ <- ifelse(tested, "stable", "no events")
  cat_[tested & sig("p_omnibus")] <- "irregular"
  if (T_ >= 4) cat_[tested & sig("p_residual")] <- "episode"
  if (T_ >= 3) {
    qs <- tested & sig("p_quadratic")
    cat_[qs] <- ifelse(tab$z_quadratic[qs] > 0, "dip", "peak")
  }
  ls_ <- tested & sig("p_linear")
  cat_[ls_] <- ifelse(tab$z_linear[ls_] > 0, "increasing", "decreasing")
  tab$category <- cat_
  tab$episode_period[cat_ != "episode"] <- NA_integer_
  list(table = tab, std_residuals = Sr_all,
       info = list(totals = Nt, q = q, basis = B, alpha = alpha,
                   pvalue_type = pvalue_type, route = route,
                   max_support = max_support, R = R,
                   routes = table(factor(tab$route[tested],
                                         c("exact", "monte_carlo")))))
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
  W <- 66L
  wl <- function(...) cat(..., "\n", sep = "")
  wl(strrep("=", W)); wl("Omnibus Longitudinal SPPT"); wl(strrep("=", W))
  cat(field_lines("Periods", sprintf("%d (%s to %s)", length(info$periods),
                                     info$periods[1],
                                     info$periods[length(info$periods)])))
  cat(field_lines("Units", sprintf("%s (%s with no events, not tested)",
                                   format(length(n), big.mark = ","),
                                   format(sum(n == 0), big.mark = ","))))
  cat(field_lines("Events", format(sum(info$totals), big.mark = ",")))
  cat(field_lines("Null", "constant share; multivariate hypergeometric given the unit's total and the totals by period"))
  r <- info$routes
  cat(field_lines("Route", sprintf("exact enumeration for %s units, Monte Carlo (R = %d) for %s",
                                   format(r[["exact"]], big.mark = ","), info$R,
                                   format(r[["monte_carlo"]], big.mark = ","))))
  cat(field_lines("p-values", sprintf("%s, alpha = %.3f",
                                      if (info$pvalue_type == "mid") "mid-p" else "exact",
                                      info$alpha)))
  wl(strrep("-", W))
  lev <- c("stable", "increasing", "decreasing", "peak", "dip", "episode",
           "irregular", "no events")
  tb <- table(factor(cat_, lev))
  tested <- sum(n > 0)
  for (k in lev) {
    if (k == "no events") next
    cat(sprintf("  %-14s : %6s  (%5.1f%% of tested units)\n", k,
                format(tb[[k]], big.mark = ","),
                if (tested) 100 * tb[[k]] / tested else 0))
  }
  wl(strrep("-", W))
  cat(field_lines("Note", "Categories follow the linear, quadratic and residual parts of the omnibus test in that order; each is tested at alpha, uncorrected. A shared proportional change in every unit is not a change in shares and is not detected."))
  wl(strrep("=", W))
  invisible(x)
}
