# Crime concentration: the Gini and generalized Gini, Lorenz curves, 50-X,
# 25-X and 5-X with their generalized forms, the rank envelope, all against
# one set of random allocations (sppt_concentration()); and the local Gini
# analysis of Gao and Andresen (2025) (sppt_gini_local()). The nested Gini
# coefficients are in sppt_gini_nested.R.

#' Gini and generalized Gini coefficient
#'
#' @description
#' The Gini coefficient of event counts across units, and the generalized
#' Gini of Bernasco and Steenbeek (2017) for when there are fewer events than
#' units. The calculation follows the lorenzgini package (Steenbeek and
#' Bernasco 2018), written here from the published formulas.
#'
#' @details
#' With counts \eqn{x_{(1)} \le \dots \le x_{(n)}} over \eqn{n} units and
#' \eqn{N} events, the Gini is
#' \deqn{G = \frac{2 \sum_i i\, x_{(i)}}{n N} - \frac{n + 1}{n}.}
#' All events in one unit give \eqn{G = 1 - 1/n}; the unbiased Gini
#' multiplies by \eqn{n/(n - 1)} so that it gives 1. With fewer events than
#' units, perfect equality is impossible (at most \eqn{N} units can have an
#' event), and the generalized Gini rescales the Gini against that limit:
#' \deqn{G' = \max(1, n/N)(G - 1) + 1,}
#' which equals \eqn{G} when \eqn{N \ge n}. Its unbiased form multiplies by
#' \eqn{m/(m - 1)}, \eqn{m = \min(n, N)}.
#'
#' With `conf.level`, a bootstrap confidence interval is computed by
#' resampling units with replacement ([boot::boot()] and [boot::boot.ci()]),
#' as in lorenzgini.
#'
#' @param x Non-negative counts, one per unit. Returns `NA` if any value is
#'   missing or negative, or if there are no events.
#' @param generalized Logical. Generalized Gini? Default `TRUE`.
#' @param unbiased Logical. Unbiased form, so that all events in one unit
#'   give exactly 1? Default `TRUE`, as in lorenzgini. Gao and Andresen
#'   (2025) used `FALSE`; the difference is a factor of \eqn{m/(m - 1)},
#'   small unless there are few units.
#' @param conf.level Confidence level for a bootstrap interval, or `NA`
#'   (default) for none.
#' @param R Number of bootstrap replicates. Default 1000. The BCa interval
#'   needs more replicates than units, so `R` is raised (with a message) to
#'   the next multiple of 1000 above the number of units when it is not.
#' @param type Interval type passed to [boot::boot.ci()]. Default `"bca"`.
#'
#' @return The coefficient, or with `conf.level` a named vector `gini`,
#'   `lwr.ci`, `upr.ci`.
#'
#' @references
#' Bernasco, W. and Steenbeek, W. (2017). More places than crimes:
#' Implications for evaluating the law of crime concentration at place.
#' *Journal of Quantitative Criminology*, 33(3), 451-467.
#' \doi{10.1007/s10940-016-9324-7}
#'
#' Steenbeek, W. and Bernasco, W. (2018). lorenzgini: Generalized Gini for
#' sparse data situations. R package version 0.1.2.
#' <https://github.com/wsteenbeek/lorenzgini>
#'
#' @examples
#' sppt_gini(c(10, 8, 2, rep(0, 7)), generalized = FALSE, unbiased = FALSE) # 0.78
#' sppt_gini(c(5, 2, 1, rep(0, 7)), generalized = FALSE, unbiased = FALSE)  # 0.80
#' sppt_gini(c(5, 2, 1, rep(0, 7)), unbiased = FALSE)                       # 0.75
#' sppt_gini(c(10, rep(0, 9)), generalized = FALSE, unbiased = FALSE)       # 0.90
#' sppt_gini(c(10, rep(0, 9)), generalized = FALSE)                         # 1
#' @seealso [sppt_concentration()], [sppt_lorenz()], [sppt_gini_local()]
#' @export
sppt_gini <- function(x, generalized = TRUE, unbiased = TRUE,
                      conf.level = NA, R = 1000, type = "bca") {
  x <- as.numeric(x)
  if (!length(x) || anyNA(x) || any(x < 0) || sum(x) <= 0) return(NA_real_)
  if (is.na(conf.level))
    return(gini_value(x, generalized, unbiased))
  # The BCa interval estimates its adjustment by regression on the
  # replicates, which needs more replicates than units.
  if (identical(type, "bca") && R <= length(x)) {
    R_new <- ceiling((length(x) + 1) / 1000) * 1000
    message("BCa needs more replicates than units: R raised from ", R,
            " to ", R_new, ".")
    R <- R_new
  }
  b <- boot::boot(x, function(v, i) gini_value(v[i], generalized, unbiased),
                  R = R)
  ci <- boot::boot.ci(b, conf = conf.level, type = type)
  lim <- ci[[length(ci)]]
  k <- ncol(lim)
  c(gini = b$t0, lwr.ci = lim[1L, k - 1L], upr.ci = lim[1L, k])
}

# Gini of non-negative counts; NA when undefined.
gini_value <- function(x, generalized = TRUE, unbiased = FALSE) {
  # doubles: n * N and the rank-weighted sum overflow integers for large
  # counts
  x <- as.numeric(x)
  n <- length(x)
  N <- sum(x)
  if (n < 1L || N <= 0) return(NA_real_)
  x <- sort(x)
  g <- 2 * sum(seq_len(n) * x) / (n * N) - (n + 1) / n
  if (generalized) g <- max(1, n / N) * (g - 1) + 1
  if (unbiased) {
    m <- if (generalized) min(n, N) else n
    if (m <= 1) return(NA_real_)
    g <- g * m / (m - 1)
  }
  if (abs(g) < 1e-12) g <- 0
  g
}

# The p-value for `alternative` against random allocations s, with dir = +1
# when larger values are more concentrated and -1 when smaller ones are.
# "greater": share of allocations at least as concentrated as observed;
# "less": at least as unconcentrated; "two.sided": twice the smaller of the
# two, at most 1. Each is (1 + r) / (R + 1).
sided_p <- function(o, s, dir, R, alternative) {
  if (is.na(o)) return(NA_real_)
  tol <- 1e-9 * max(1, abs(o))
  ge <- sum(s >= o - tol, na.rm = TRUE)
  le <- sum(s <= o + tol, na.rm = TRUE)
  p_more <- (1 + if (dir > 0) ge else le) / (R + 1)
  p_less <- (1 + if (dir > 0) le else ge) / (R + 1)
  switch(alternative, greater = p_more, less = p_less,
         two.sided = min(1, 2 * min(p_more, p_less)))
}

check_alternative <- function(alternative) {
  if (!is.character(alternative) || length(alternative) != 1L ||
      !alternative %in% c("greater", "less", "two.sided"))
    stop("`alternative` must be \"greater\", \"less\" or \"two.sided\".",
         call. = FALSE)
  alternative
}

alternative_label <- function(alternative) switch(
  alternative,
  greater = "one-sided, more concentrated than random",
  less = "one-sided, less concentrated than random",
  two.sided = "two-sided")

# The verdict for a p-value under `alternative`.
p_verdict <- function(p, alpha, alternative, marginal) {
  sig <- !is.na(p) && p <= alpha
  switch(alternative,
         greater = if (sig) "more concentrated than random" else
           "not more concentrated than random",
         less = if (sig) "less concentrated than random" else
           "not less concentrated than random",
         two.sided = if (!sig) "not different from random" else
           if (marginal > 0) "more concentrated than random" else
             "less concentrated than random")
}

# Share of units (percent) holding at least share p of the events: the
# smallest k with the k largest counts summing to at least p * N.
units_for_share <- function(x, p, generalized = FALSE) {
  N <- sum(x)
  if (N <= 0) return(NA_real_)
  cs <- cumsum(sort(x, decreasing = TRUE))
  k <- which(cs >= p * N - 1e-9 * N)[1L]
  100 * k / (if (generalized) min(length(x), N) else length(x))
}

#' Crime concentration metrics against random allocation
#'
#' @description
#' One table of crime concentration metrics for each count column and
#' layer, each metric with its value expected under random allocation, the
#' 2.5th and 97.5th percentiles of that random distribution, the marginal
#' value (how far the observed value lies beyond random) and a p-value
#' (one-sided by default). All metrics are computed from the same random allocations. The
#' regular and generalized Lorenz curves are drawn as well.
#'
#' The metrics are:
#' * the Gini coefficient and the generalized Gini of Bernasco and
#'   Steenbeek (2017), for when there are fewer events than units
#'   ([sppt_gini()]);
#' * 50-X and 25-X, the percentage of units that hold 50 and 25 per cent of
#'   the events (Weisburd 2015), and their generalized forms, which divide
#'   by the number of units that could hold an event, \eqn{\min(n, N)}
#'   (Andresen and Weisburd 2026);
#' * 5-X, the percentage of events in the busiest 5 per cent of units (Hipp
#'   and Kim 2017), and its generalized form, the busiest 5 per cent of
#'   \eqn{\min(n, N)} units;
#' * with `rank = TRUE` (default), the rank envelope: the busiest unit is
#'   compared with the busiest unit under random allocation, the second
#'   with the second, and so on, giving the percentage of units above their
#'   rank's envelope (concentrated), the percentage of events in excess of
#'   the envelope (the excess over the upper bounds), the percentage of
#'   events in the units above the envelope, and the percentages of
#'   units below the envelope (dispersed) and within it (random) (Andresen,
#'   under review).
#'
#' @details
#' **Random allocation.** The observed total of each count column is
#' allocated at random `R` times (a multinomial allocation), by default in
#' proportion to exposure: area for polygons and length for lines such as
#' street segments. `random_by = "units"` gives every unit equal
#' probability, and a column name allocates in proportion to that column
#' (population, for example). For each metric, the expected value is the
#' median over the allocations and the envelope is their 2.5th and 97.5th
#' percentiles (`level`).
#'
#' **Marginal values and p-values.** The marginal value is positive when
#' the observed value is more concentrated than random: observed minus
#' expected for the Gini coefficients, 5-X and the rank envelope, and
#' expected minus observed for 50-X and 25-X, where fewer units means more
#' concentration. For the Gini rows this is the marginal Gini of Gao and
#' Andresen (2025), and for 50-X the marginal crime concentration of
#' Chalfin, Kaplan and Cuellar (2021). With `alternative = "greater"`
#' (default) the p-value is one-sided, the share of allocations at least as
#' concentrated as the observed value, \eqn{(1 + r)/(R + 1)}, so the
#' smallest attainable value is \eqn{1/(R + 1)}. `"less"` tests the other
#' direction (the share at least as unconcentrated), and `"two.sided"`
#' doubles the smaller of the two one-sided p-values (at most 1), so its
#' smallest attainable value is \eqn{2/(R + 1)}. A p-value near 1 under
#' `"greater"` means the events are less concentrated than random, not
#' that the test failed.
#'
#' **Counting units.** The units holding a share of the events are counted
#' in decreasing order of counts, and the unit that crosses the line is
#' included. The busiest 5 per cent of units is rounded up to the next whole
#' unit. All units are counted in the denominators, including those with no
#' events.
#'
#' **Rank envelope.** Each allocation is sorted in decreasing order, and
#' the central `level` share of the counts at each rank is the envelope for
#' that rank. Location plays no part, so the rank envelope asks whether the
#' events are more concentrated than chance, not where. The expected values
#' and p-values of the envelope rows come from a second set of `R`
#' allocations, so that no allocation is compared with an envelope that it
#' helped to build. Units above
#' the envelope are concentrated, units below it dispersed and units within
#' it random. With the total fixed, units below are mostly the counterpart
#' of concentration (units holding no events where random allocation gives
#' them some), not separate evidence of dispersion. The events in excess of the envelope are the excess of each
#' concentrated unit over its upper bound, as a percentage of all events;
#' deficits below the lower bounds are not summed, because they are not
#' bounded by the units' own counts. The rank rows keep one-sided p-values
#' whatever `alternative` is: more units above, more events in excess, more
#' events in units above and more
#' units below than random; the percentage within is descriptive. The
#' detail by rank is stored in element `envelope`.
#'
#' Units above the envelope are concentrated only when they are the busiest
#' units. When the random allocation is more unequal than the observed
#' counts, the busiest units fall below their envelopes and units further
#' down sit above theirs: the pattern is more even than random, not more
#' concentrated. This is common for areas weighted by land area, where one
#' very large unit can receive more events at random than any unit holds;
#' the rank envelope is designed for street segments. When units are above
#' the envelope but the generalized Gini is lower than expected under
#' random allocation (a negative marginal Gini), the printed table says so,
#' and element `notes` holds the message.
#'
#' @param data An `sf` object or data frame with the counts, a numeric
#'   vector of counts, or a named list of layers, for example
#'   `list("Street segments" = segs, "Census tracts" = cts)`. The names
#'   label the tables.
#' @param count_col Character. One or more count columns. Every combination
#'   of count column and layer gets its own table; a column missing from a
#'   layer is skipped with a warning.
#' @param random_by `"exposure"` (default: area for polygons, length for
#'   lines), `"units"` (equal probability) or the name of a non-negative
#'   numeric column, as in [sppt()]. Layers without geometry (and vectors)
#'   use `"units"` unless `random_by` names a column.
#' @param R Number of random allocations. Default 999.
#' @param level Width of the envelopes. Default 0.95 (2.5th and 97.5th
#'   percentiles).
#' @param alternative `"greater"` (default: more concentrated than random),
#'   `"less"` (less concentrated) or `"two.sided"`. Applies to every metric
#'   except the rank envelope rows (see Details).
#' @param rank Logical. Add the rank envelope? Default `TRUE`.
#' @param unbiased Logical. Unbiased Gini coefficients, so that all events
#'   in one unit give exactly 1 (see [sppt_gini()])? Default `TRUE`.
#' @param lorenz Logical. Draw the regular and generalized Lorenz curves?
#'   Default `TRUE`. They are stored in element `lorenz` either way.
#' @param group_col Optional unit identifier column, carried into the rank
#'   envelope detail.
#' @param seed Optional random seed.
#' @param verbose Logical. Print the tables? Default `TRUE`.
#'
#' @return An object of class `sppt_concentration`, a list with
#'   * `table`: one row per layer, count column and metric, with `layer`,
#'     `variable`, `n_units`, `n_events`, `metric`, `observed`, `expected`,
#'     `lower`, `upper`, `marginal`, `p_value`, `test` (the alternative of
#'     that row's p-value) and `source`;
#'   * `lorenz`: a named list of Lorenz curve plots, one per layer and
#'     count column;
#'   * `envelope`: with `rank = TRUE`, the rank envelope by rank (`layer`,
#'     `variable`, `unit`, `rank`, `actual`, `lower`, `upper`, `excess`,
#'     positive above the envelope and negative below, and `class`,
#'     `"above"`, `"within"` or `"below"`);
#'   * `notes`: messages about the rank envelope (see Details), named by
#'     layer and count column;
#'   * `R`, `level`, `alternative`, `random`, `unbiased` and `sources`.
#'
#'   `as.data.frame()` returns `table`; `plot()` draws a Lorenz curve or a
#'   rank envelope.
#'
#' @references
#' Andresen, M.A. (under review). European Journal on Criminal Policy and
#' Research. Full reference to be added on acceptance.
#'
#' Andresen, M.A. and Weisburd, D. (2026). Ockham's razor and the
#' measurement of crime concentrations at places. *Journal of Quantitative
#' Criminology*, 42(3), 569-588.
#'
#' Bernasco, W. and Steenbeek, W. (2017). More places than crimes:
#' Implications for evaluating the law of crime concentration at place.
#' *Journal of Quantitative Criminology*, 33(3), 451-467.
#' \doi{10.1007/s10940-016-9324-7}
#'
#' Chalfin, A., Kaplan, J. and Cuellar, M. (2021). Measuring marginal crime
#' concentration: A new solution to an old problem. *Journal of Research in
#' Crime and Delinquency*, 58(4), 467-504.
#'
#' Gao, Y. and Andresen, M.A. (2025). Generalized Gini coefficient, its
#' statistical significance, and the local areas driving the global
#' result. *Journal of Criminal Justice*, 101, 102524.
#' \doi{10.1016/j.jcrimjus.2025.102524}
#'
#' Gini, C. (1912). *Variabilità e mutabilità*.
#'
#' Hipp, J.R. and Kim, Y.-A. (2017). Measuring crime concentration across
#' cities of varying sizes: Complications based on the spatial and temporal
#' scale employed. *Journal of Quantitative Criminology*, 33, 595-632.
#' \doi{10.1007/s10940-016-9328-3}
#'
#' Weisburd, D. (2015). The law of crime concentration and the criminology
#' of place. *Criminology*, 53(2), 133-157. \doi{10.1111/1745-9125.12070}
#'
#' @examples
#' \donttest{
#' # Street segments, allocated in proportion to length
#' cc <- sppt_concentration(vancouver_seg, c("BNER2021", "BNEC2021"),
#'                          seed = 1)
#' as.data.frame(cc)
#' plot(cc, "envelope", variable = "BNEC2021")
#'
#' # Three scales at once
#' sppt_concentration(list("Street segments" = vancouver_seg,
#'                         "Dissemination areas" = vancouver_da,
#'                         "Census tracts" = vancouver_ct),
#'                    "BNEC2021", lorenz = FALSE, seed = 1)
#' }
#' @seealso [sppt_gini_local()], [sppt_gini_nested()], [sppt_gini()],
#'   [sppt_lorenz()]
#' @export
sppt_concentration <- function(data, count_col = NULL, random_by = "exposure",
                               R = 999L, level = 0.95,
                               alternative = "greater", rank = TRUE,
                               unbiased = TRUE, lorenz = TRUE,
                               group_col = NULL, seed = NULL,
                               verbose = TRUE) {
  check_level(level)
  R <- check_R(R)
  alternative <- check_alternative(alternative)
  layers <- concentration_layers(data, deparse(substitute(data)))
  by_default <- missing(random_by)
  if (!is.null(seed)) set.seed(seed)
  rows <- list(); env <- list(); plots <- list(); random_lab <- character()
  notes <- list()

  for (ly in names(layers)) {
    d <- layers[[ly]]
    is_vec <- is.numeric(d) && is.null(dim(d))
    cols <- if (is_vec) count_col[1L] else count_col
    if (!is_vec) {
      miss <- setdiff(cols, names(d))
      if (length(miss) && length(layers) == 1L)
        stop("Column(s) not found in `data`: ", paste(miss, collapse = ", "),
             call. = FALSE)
      if (length(miss))
        warning("Layer \"", ly, "\" has no column(s) ",
                paste(miss, collapse = ", "), "; skipped.", call. = FALSE)
      cols <- intersect(cols, names(d))
      if (!length(cols)) next
    }
    x_list <- concentration_counts(d, cols)
    n <- length(x_list[[1L]])
    if (n < 2L) stop("Layer \"", ly, "\" needs at least two units.",
                     call. = FALSE)
    rb <- resolve_random_by(d, random_by, by_default)
    expo <- concentration_weights(d, rb, n)
    random_lab[ly] <- expo$label
    ids <- if (!is.null(group_col) && !is_vec && group_col %in% names(d))
      d[[group_col]] else seq_len(n)
    w <- expo$w / sum(expo$w)

    for (nm in names(x_list)) {
      x <- x_list[[nm]]
      N <- sum(x)
      keep <- as.integer(min(n, N))
      S <- sorted_draws(N, w, R, keep)
      xs <- sort(x, decreasing = TRUE)
      obs <- sorted_metrics(matrix(xs, ncol = 1L), n, N, unbiased)
      sim <- sorted_metrics(S, n, N, unbiased)
      key <- paste(ly, nm, sep = "\r")
      if (rank) {
        rk <- rank_envelope(S, xs, n, N, level,
                            S0 = sorted_draws(N, w, R, keep))
        obs <- c(obs, rk$obs)
        sim <- c(sim, rk$sim)
        env[[key]] <- data.frame(
          layer = ly, variable = nm, unit = ids[order(x, decreasing = TRUE)],
          rank = seq_len(n), actual = xs, lower = rk$lower,
          upper = rk$upper, excess = rk$excess, class = rk$class)
      }
      rows[[key]] <- metric_rows(ly, nm, n, N, obs, sim, level, R,
                                 alternative)
      if (rank) {
        nt <- rank_note(rows[[key]])
        if (!is.null(nt)) notes[[key]] <- nt
      }
      plots[[paste0(nm, " (", ly, ")")]] <-
        lorenz_pair(x, title = paste0(nm, ", ", ly))
    }
  }
  if (!length(rows)) stop("No count column was found in any layer.",
                          call. = FALSE)
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  out <- list(table = tab, lorenz = plots,
              envelope = if (rank) `rownames<-`(do.call(rbind, env), NULL),
              notes = notes, R = R, level = level,
              alternative = alternative, random = random_lab,
              unbiased = unbiased, sources = concentration_sources(),
              layers = names(layers))
  class(out) <- "sppt_concentration"
  if (verbose) print(out)
  if (isTRUE(lorenz)) for (p in plots) print(p)
  invisible(out)
}

# Layers as a named list: a list of layers keeps (or gets) names; a single
# layer is named after the argument.
concentration_layers <- function(data, data_name) {
  if (is.list(data) && !is.data.frame(data)) {
    if (!length(data)) stop("`data` is an empty list.", call. = FALSE)
    nm <- names(data)
    if (is.null(nm)) nm <- rep("", length(data))
    nm[!nzchar(nm)] <- paste("Layer", which(!nzchar(nm)))
    names(data) <- make.unique(nm, sep = " ")
    return(data)
  }
  nm <- if (length(data_name) == 1L && nchar(data_name) <= 40L) data_name
        else "Layer 1"
  stats::setNames(list(data), nm)
}

# The default "exposure" falls back to "units" for layers without geometry;
# an explicit choice is kept (and checked by concentration_weights()).
resolve_random_by <- function(d, random_by, by_default) {
  if (by_default && identical(random_by, "exposure") && !inherits(d, "sf"))
    return("units")
  random_by
}

# R random allocations of N events over the units (probabilities w), each
# sorted in decreasing order. Only the top `keep` ranks are kept, since at
# most min(n, N) units can hold an event; the rest are zero in every draw.
# Drawn in blocks so that the n x block matrix stays small.
sorted_draws <- function(N, w, R, keep) {
  n <- length(w)
  block <- max(1L, min(R, floor(2e7 / n)))
  out <- matrix(0L, nrow = keep, ncol = R)
  done <- 0L
  while (done < R) {
    b <- min(block, R - done)
    d <- stats::rmultinom(b, N, w)
    out[, done + seq_len(b)] <- matrix(
      apply(d, 2L, function(v) sort(v, decreasing = TRUE)[seq_len(keep)]),
      nrow = keep)
    done <- done + b
  }
  out
}

# The metrics for each column of a matrix of counts sorted in decreasing
# order (only the top rows need be present; rows below are zero). The same
# arithmetic serves the observed counts and the random allocations.
sorted_metrics <- function(S, n, N, unbiased) {
  k <- nrow(S)
  j <- seq_len(k)
  # Gini: with ascending order x_(i) = s_(n + 1 - i)
  g <- 2 * colSums((n + 1 - j) * S) / (n * N) - (n + 1) / n
  gg <- max(1, n / N) * (g - 1) + 1
  m <- min(n, N)
  if (unbiased) {
    g <- g * n / (n - 1)
    gg <- if (m > 1) gg * m / (m - 1) else rep(NA_real_, length(gg))
  }
  # exact zeros (every event in a different unit) without rounding noise
  g[abs(g) < 1e-12] <- 0
  gg[abs(gg) < 1e-12] <- 0
  cs <- matrix(apply(S, 2L, cumsum), nrow = k)
  units_for <- function(p) colSums(cs < p * N - 1e-9 * N) + 1
  k50 <- units_for(0.50)
  k25 <- units_for(0.25)
  share_top <- function(t) 100 * cs[min(t, k), ] / N
  list(gini = g, gini_gen = gg,
       x50 = 100 * k50 / n, x25 = 100 * k25 / n,
       x50_gen = 100 * k50 / m, x25_gen = 100 * k25 / m,
       x5 = share_top(ceiling(0.05 * n)),
       x5_gen = share_top(ceiling(0.05 * m)))
}

# Rank envelope from sorted allocations S (top rows) and the sorted
# observed counts xs (all n ranks).
rank_envelope <- function(S, xs, n, N, level, S0 = S) {
  k <- nrow(S)
  lo_p <- (1 - level) / 2
  q <- function(p) c(apply(S, 1L, stats::quantile, probs = p, names = FALSE),
                     rep(0, n - k))
  lower <- q(lo_p)
  upper <- q(1 - lo_p)
  up_k <- upper[seq_len(k)]
  lo_k <- lower[seq_len(k)]
  above <- xs > upper
  below <- xs < lower
  # The null distribution of each rank row comes from allocations S0 that
  # did not build the envelope, so that no allocation is tested against an
  # envelope it helped to make.
  k0 <- nrow(S0)
  up0 <- c(up_k, rep(0, max(0L, k0 - k)))[seq_len(k0)]
  lo0 <- c(lo_k, rep(0, max(0L, k0 - k)))[seq_len(k0)]
  sim_above <- 100 * colSums(S0 > up0) / n
  sim_below <- 100 * colSums(S0 < lo0) / n
  list(lower = lower, upper = upper,
       excess = ifelse(above, xs - upper, ifelse(below, xs - lower, 0)),
       class = ifelse(above, "above", ifelse(below, "below", "within")),
       obs = list(rank_units = 100 * sum(above) / n,
                  rank_events = 100 * sum(pmax(xs - upper, 0)) / N,
                  rank_events_in = 100 * sum(xs[above]) / N,
                  rank_below = 100 * sum(below) / n,
                  rank_within = 100 * sum(!above & !below) / n),
       sim = list(rank_units = sim_above,
                  rank_events = 100 * colSums(pmax(S0 - up0, 0)) / N,
                  rank_events_in = 100 * colSums(S0 * (S0 > up0)) / N,
                  rank_below = sim_below,
                  rank_within = 100 - sim_above - sim_below))
}

# Units above the rank envelope are concentrated only if they are the
# busiest units. When the generalized Gini says the counts are less
# concentrated than random allocation, units above the envelope are a
# departure from random (a more even pattern), so the table says so.
rank_note <- function(t) {
  above <- t$observed[t$metric == "Units above rank envelope (%)"]
  mg <- t$marginal[t$metric == "Generalized Gini"]
  if (!length(above) || !length(mg) || is.na(mg) || above <= 0 || mg >= 0)
    return(NULL)
  sprintf(paste(
    "%.2f%% of units are above the rank envelope, but the generalized Gini",
    "is lower than under random allocation (marginal Gini %.4f): the",
    "pattern is more even than random. The units above are not the busiest",
    "places but units holding more events than random allocation gives",
    "units of their rank, so read them as a departure from random, not as",
    "concentration. This is common for areas weighted by land area; the",
    "rank envelope is designed for street segments."), above, mg)
}

# Metric labels, the direction of concentration (+1: larger is more
# concentrated; NA: no direction, so no marginal value), the test of the
# p-value (NA: follows `alternative`; "greater": always one-sided, larger
# than random; "none": descriptive) and the source key of each.
concentration_metric_info <- function() {
  data.frame(
    key = c("gini", "gini_gen", "x50", "x25", "x50_gen", "x25_gen", "x5",
            "x5_gen", "rank_units", "rank_events", "rank_events_in",
            "rank_below", "rank_within"),
    metric = c("Gini", "Generalized Gini", "50-X (% of units)",
               "25-X (% of units)", "Generalized 50-X", "Generalized 25-X",
               "5-X (% of events)", "Generalized 5-X",
               "Units above rank envelope (%)",
               "Events in excess of envelope (%)",
               "Events in units above envelope (%)",
               "Units below rank envelope (%)",
               "Units within rank envelope (%)"),
    direction = c(1, 1, -1, -1, -1, -1, 1, 1, 1, 1, 1, NA, NA),
    test = c(rep(NA, 8), "greater", "greater", "greater", "greater",
             "none"),
    source = c("Gini (1912)", "Bernasco and Steenbeek (2017)",
               "Weisburd (2015)", "Weisburd (2015)",
               "Andresen and Weisburd (2026)", "Andresen and Weisburd (2026)",
               "Hipp and Kim (2017)",
               "Hipp and Kim (2017); Andresen and Weisburd (2026)",
               rep("Andresen (under review)", 5)),
    stringsAsFactors = FALSE)
}

concentration_sources <- function() c(
  "Gini (1912)" = if (isTRUE(l10n_info()[["UTF-8"]]))
    "Gini, C. (1912). Variabilit\u00e0 e mutabilit\u00e0." else
    "Gini, C. (1912). Variabilita e mutabilita.",
  "Bernasco and Steenbeek (2017)" = paste(
    "Bernasco, W. and Steenbeek, W. (2017). More places than crimes.",
    "Journal of Quantitative Criminology, 33(3), 451-467."),
  "Weisburd (2015)" = paste(
    "Weisburd, D. (2015). The law of crime concentration and the",
    "criminology of place. Criminology, 53(2), 133-157."),
  "Andresen and Weisburd (2026)" = paste(
    "Andresen, M.A. and Weisburd, D. (2026). Ockham's razor and the",
    "measurement of crime concentrations at places. Journal of",
    "Quantitative Criminology, 42(3), 569-588."),
  "Hipp and Kim (2017)" = paste(
    "Hipp, J.R. and Kim, Y.-A. (2017). Measuring crime concentration",
    "across cities of varying sizes. Journal of Quantitative Criminology,",
    "33(3), 595-632."),
  "Hipp and Kim (2017); Andresen and Weisburd (2026)" = paste(
    "Hipp and Kim (2017), generalized as in Andresen and Weisburd (2026)."),
  "Andresen (under review)" = paste(
    "Andresen, M.A. (under review). European Journal on Criminal Policy",
    "and Research."),
  "Gao and Andresen (2025)" = paste(
    "Gao, Y. and Andresen, M.A. (2025). Generalized Gini coefficient, its",
    "statistical significance, and the local areas driving the global",
    "result. Journal of Criminal Justice, 101, 102524."),
  "Chalfin et al. (2021)" = paste(
    "Chalfin, A., Kaplan, J. and Cuellar, M. (2021). Measuring marginal",
    "crime concentration: A new solution to an old problem. Journal of",
    "Research in Crime and Delinquency, 58(4), 467-504."))

# One row per metric for a layer and count column.
metric_rows <- function(ly, nm, n, N, obs, sim, level, R,
                        alternative = "greater") {
  info <- concentration_metric_info()
  info <- info[info$key %in% names(obs), , drop = FALSE]
  lo_p <- (1 - level) / 2
  do.call(rbind, lapply(seq_len(nrow(info)), function(i) {
    key <- info$key[i]
    o <- obs[[key]]
    s <- sim[[key]]
    dir <- info$direction[i]
    test <- if (is.na(info$test[i])) alternative else info$test[i]
    e <- stats::median(s, na.rm = TRUE)
    qq <- stats::quantile(s, c(lo_p, 1 - lo_p), names = FALSE, na.rm = TRUE)
    p <- if (test == "none") NA_real_ else
      sided_p(o, s, if (is.na(dir)) 1 else dir, R, test)
    data.frame(layer = ly, variable = nm, n_units = n, n_events = N,
               metric = info$metric[i], observed = o, expected = e,
               lower = qq[1L], upper = qq[2L],
               marginal = if (is.na(dir)) NA_real_ else dir * (o - e),
               p_value = p, test = if (test == "none") NA_character_ else test,
               source = info$source[i], stringsAsFactors = FALSE)
  }))
}

# The regular and generalized Lorenz curves side by side. The generalized
# curve keeps the N busiest units when there are fewer events than units
# (Bernasco and Steenbeek 2017), so that the constrained line of equality
# is the diagonal; otherwise the two are the same.
lorenz_pair <- function(x, title = NULL) {
  xs <- sort(as.numeric(x), decreasing = TRUE)
  N <- sum(xs)
  n <- length(xs)
  curve <- function(v, lab) data.frame(
    panel = lab, units = c(0, seq_along(v) / length(v)),
    events = c(0, cumsum(v) / N))
  labs <- c("Lorenz curve", "Generalized Lorenz curve")
  d <- rbind(curve(xs, labs[1L]),
             curve(if (N < n) xs[seq_len(N)] else xs, labs[2L]))
  d$panel <- factor(d$panel, levels = labs)
  eq <- data.frame(panel = factor(labs, levels = labs), x = 0, y = 0,
                   xend = 1, yend = 1)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$units, y = .data$events)) +
    ggplot2::geom_segment(data = eq, ggplot2::aes(x = .data$x, y = .data$y,
                                                  xend = .data$xend,
                                                  yend = .data$yend),
                          linetype = "longdash", inherit.aes = FALSE) +
    ggplot2::geom_line() +
    ggplot2::facet_wrap(~panel) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Cumulative proportion of units",
                  y = "Cumulative proportion of events",
                  title = title) +
    ggplot2::coord_equal() +
    ggplot2::theme_light()
  if (N < n) {
    cn <- data.frame(panel = factor(labs[1L], levels = labs), x = N / n)
    p <- p +
      ggplot2::geom_segment(data = cn, ggplot2::aes(x = 0, y = 0,
                                                    xend = .data$x, yend = 1),
                            linetype = "dotted", inherit.aes = FALSE) +
      ggplot2::geom_segment(data = cn, ggplot2::aes(x = .data$x, y = 0,
                                                    xend = .data$x, yend = 1),
                            linetype = "dotted", inherit.aes = FALSE)
  }
  p
}

#' @rdname sppt_concentration
#' @param x A result of `sppt_concentration()`.
#' @param ... Unused.
#' @export
print.sppt_concentration <- function(x, ...) {
  tab <- x$table
  # sources of the table rows, then the two cited in the notes
  src <- unique(c(tab$source, "Gao and Andresen (2025)",
                  "Chalfin et al. (2021)"))
  src <- src[src %in% names(x$sources)]
  note <- stats::setNames(seq_along(src), src)
  ref <- function(k) paste0("[", note[[k]], "]")
  lo <- sprintf("%.1f%%", 50 * (1 - x$level))
  hi <- sprintf("%.1f%%", 100 - 50 * (1 - x$level))
  num <- function(v, gini_row) {
    out <- ifelse(gini_row, sprintf("%.4f", v), sprintf("%.2f", v))
    out <- sub("^-(0\\.0+)$", "\\1", out)
    ifelse(is.na(v), "-", out)
  }
  # a p-value at its smallest attainable value, 1/(R + 1) one-sided or
  # 2/(R + 1) two-sided, is shown as "<=": it would be smaller with more
  # allocations
  pfmt <- function(p, test) {
    p_min <- ifelse(test %in% "two.sided", 2, 1) / (x$R + 1)
    ifelse(is.na(p), "-",
           ifelse(p <= p_min + 1e-12, paste0("<=", sprintf("%.3f", p)),
                  sprintf("%.3f", p)))
  }
  cells <- function(t) {
    g <- grepl("Gini", t$metric)
    cbind(paste0(t$metric, " [", note[t$source], "]"), num(t$observed, g),
          num(t$expected, g), num(t$lower, g), num(t$upper, g),
          num(t$marginal, g), pfmt(t$p_value, t$test))
  }
  alt <- if (is.null(x$alternative)) "greater" else x$alternative
  head <- c("Metric", "Observed", "Expected", lo, hi, "Marginal", "p")
  all_cells <- rbind(head, cells(tab))
  w <- apply(all_cells, 2L, function(v) max(nchar(v)))
  width <- max(66L, sum(w) + 2L * length(w))
  rl <- function(ch = "=") rule_line(ch, width)
  cat("\n", rl(), "Crime Concentration Against Random Allocation\n",
      rl(), sep = "")
  rnd <- unique(x$random)
  cat(field_lines("Random", sprintf(
    "%d allocations, %s; envelope %g%%", x$R,
    if (length(rnd) == 1L) rnd else
      paste0(names(x$random), ": ", x$random, collapse = "; "),
    100 * x$level)))
  cat(field_lines("Gini", if (x$unbiased) "unbiased" else "biased"))
  cat(field_lines("Test", alternative_label(alt)))
  wrap <- function(s) cat(paste0(strwrap(s, width = width, indent = 2L,
                                         exdent = 2L), "\n"), sep = "")
  for (key in unique(paste(tab$layer, tab$variable, sep = "\r"))) {
    t <- tab[paste(tab$layer, tab$variable, sep = "\r") == key, ]
    cat(rl("-"))
    cat(sprintf("  %s, %s (%s units, %s events, %s per unit)\n\n",
                t$variable[1L], t$layer[1L],
                format(t$n_units[1L], big.mark = ","),
                format(t$n_events[1L], big.mark = ","),
                format(signif(t$n_events[1L] / t$n_units[1L], 3))))
    m <- cells(t)
    fmt_row <- function(v) paste0("  ", pad_cells(v, w), "\n")
    cat(fmt_row(head))
    for (i in seq_len(nrow(m))) cat(fmt_row(m[i, ]))
    if (!is.null(x$notes[[key]])) {
      cat("\n")
      wrap(paste("Note:", x$notes[[key]]))
    }
  }
  cat(rl("-"))
  p_text <- switch(
    alt,
    greater = paste("p: one-sided, share of allocations at least as",
                    "concentrated as observed, (1 + r)/(R + 1); near 1 means",
                    "less concentrated than random."),
    less = paste("p: one-sided, share of allocations at least as",
                 "unconcentrated as observed, (1 + r)/(R + 1)."),
    two.sided = paste("p: two-sided, twice the smaller one-sided p-value",
                      "(at most 1)."))
  wrap(paste(
    "Expected: median of the random allocations. Marginal: positive when",
    "more concentrated than random (the marginal Gini", ref("Gao and Andresen (2025)"),
    "for the Gini rows; the marginal concentration", ref("Chalfin et al. (2021)"),
    "for 50-X).", p_text, "<= marks the smallest p-value attainable with",
    x$R, "allocations."))
  if (any(grepl("envelope", tab$metric)))
    wrap(paste(
      "Envelope rows: p one-sided (more than random); units within are",
      "descriptive. Their expected values and p-values come from a second",
      "set of allocations, not those that built the envelope. Units below",
      "the envelope are mostly the counterpart of concentration: with the",
      "total fixed, units that hold no events where random allocation gives",
      "them some fall below it. They are not separate evidence of",
      "dispersion. The envelope rows are informative when events per unit",
      "are low, as at street segments."))
  for (s in src)
    cat(paste0(strwrap(paste0("[", note[[s]], "] ", x$sources[[s]]),
                       width = width, indent = 2L, exdent = 6L), "\n"),
        sep = "")
  cat(rl())
  invisible(x)
}

#' @rdname sppt_concentration
#' @param row.names,optional Unused; for compatibility.
#' @export
as.data.frame.sppt_concentration <- function(x, row.names = NULL,
                                             optional = FALSE, ...) {
  x$table
}

#' @rdname sppt_concentration
#' @param type `"lorenz"` (default) or `"envelope"`.
#' @param variable,layer The count column and layer to plot. Default the
#'   first.
#' @param log Logical. For the rank envelope, a logarithmic count axis
#'   (counts plus one)? Default `TRUE`.
#' @export
plot.sppt_concentration <- function(x, type = c("lorenz", "envelope"),
                                    variable = NULL, layer = NULL,
                                    log = TRUE, ...) {
  type <- match.arg(type)
  v <- if (is.null(variable)) x$table$variable[1L] else variable[1L]
  l <- if (is.null(layer)) x$table$layer[x$table$variable == v][1L]
       else layer[1L]
  if (type == "lorenz") {
    p <- x$lorenz[[paste0(v, " (", l, ")")]]
    if (is.null(p)) stop("No Lorenz curve for ", v, " in layer ", l, ".",
                         call. = FALSE)
    print(p)
    return(invisible(p))
  }
  if (is.null(x$envelope))
    stop("No rank envelope: run with `rank = TRUE`.", call. = FALSE)
  d <- x$envelope[x$envelope$variable == v & x$envelope$layer == l, ,
                  drop = FALSE]
  if (!nrow(d)) stop("No rank envelope for ", v, " in layer ", l, ".",
                     call. = FALSE)
  d$status <- factor(ifelse(d$excess > 0, "Above", ifelse(d$excess < 0,
                     "Below", "Within")), levels = c("Above", "Within",
                                                     "Below"))
  f <- if (log) function(z) z + 1 else identity
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$rank)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = f(.data$lower),
                                      ymax = f(.data$upper)),
                         fill = "grey80") +
    ggplot2::geom_point(ggplot2::aes(y = f(.data$actual),
                                     colour = .data$status), size = 0.8) +
    ggplot2::scale_colour_manual(values = c(Above = "#d7301f",
                                            Within = "grey30",
                                            Below = "#2171b5"),
                                 drop = FALSE, name = NULL) +
    ggplot2::labs(x = "Rank (busiest unit first)",
                  y = if (log) "Events + 1 (log scale)" else "Events") +
    ggplot2::theme_light() +
    ggplot2::theme(legend.position = "bottom")
  if (log) p <- p + ggplot2::scale_y_log10()
  print(p)
  invisible(p)
}

# Named list of validated count vectors.
concentration_counts <- function(data, count_col) {
  if (is.numeric(data) && is.null(dim(data))) {
    x <- list(as.numeric(data))
    names(x) <- if (is.null(count_col)) "x" else count_col[1L]
  } else {
    if (!is.data.frame(data))
      stop("`data` must be a data frame, an sf object or a numeric vector.",
           call. = FALSE)
    if (is.null(count_col) || !length(count_col))
      stop("`count_col` must name one or more count columns.", call. = FALSE)
    miss <- setdiff(count_col, names(data))
    if (length(miss))
      stop("Column(s) not found in `data`: ", paste(miss, collapse = ", "),
           call. = FALSE)
    d <- if (inherits(data, "sf")) sf::st_drop_geometry(data) else data
    x <- lapply(count_col, function(nm) as.numeric(d[[nm]]))
    names(x) <- count_col
  }
  for (nm in names(x)) {
    v <- x[[nm]]
    if (anyNA(v) || any(v < 0))
      stop("`", nm, "` must be non-negative counts with no missing values.",
           call. = FALSE)
    if (sum(v) <= 0) stop("`", nm, "` has no events.", call. = FALSE)
  }
  x
}

#' Lorenz curve
#'
#' @description
#' The Lorenz curve of event counts across units: the cumulative share of
#' events against the cumulative share of units, units in decreasing order
#' of counts. When there are fewer events than units, the dotted line marks
#' maximal equality under that constraint (every event in a different
#' unit), reached at \eqn{c/n} on the horizontal axis (Bernasco and
#' Steenbeek 2017). After the lorenzgini package (Steenbeek and Bernasco
#' 2018).
#'
#' @param x Non-negative counts, one per unit.
#' @param prop Logical. Proportions (default) or percentages on the axes.
#' @param rescale Logical. With fewer events than units, keep only the
#'   \eqn{c} busiest units, so the constrained line of equality is the
#'   diagonal. Default `FALSE`.
#'
#' @return A `ggplot` object.
#' @inherit sppt_gini references
#' @examples
#' sppt_lorenz(vancouver_ct$BNER2021)
#' sppt_lorenz(c(3, 1, 1, rep(0, 150)), rescale = TRUE)
#' @export
sppt_lorenz <- function(x, prop = TRUE, rescale = FALSE) {
  x <- as.numeric(x)
  if (!length(x) || anyNA(x) || any(x < 0) || sum(x) <= 0)
    stop("`x` must be non-negative counts with at least one event.",
         call. = FALSE)
  x <- sort(x, decreasing = TRUE)
  N <- sum(x)
  if (rescale && N < length(x)) x <- x[seq_len(N)]
  n <- length(x)
  s <- if (prop) 1 else 100
  d <- data.frame(units = c(0, seq_len(n) / n) * s,
                  events = c(0, cumsum(x) / N) * s)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$units, y = .data$events)) +
    ggplot2::annotate("segment", x = 0, y = 0, xend = s, yend = s,
                      linetype = "longdash") +
    ggplot2::geom_line() +
    ggplot2::scale_x_continuous(limits = c(0, s)) +
    ggplot2::scale_y_continuous(limits = c(0, s)) +
    ggplot2::labs(
      x = paste("Cumulative", if (prop) "proportion" else "percentage",
                "of units"),
      y = paste("Cumulative", if (prop) "proportion" else "percentage",
                "of events")) +
    ggplot2::coord_equal() +
    ggplot2::theme_light()
  if (N < n) {
    cn <- N / n * s
    p <- p +
      ggplot2::annotate("segment", x = 0, y = 0, xend = cn, yend = s,
                        linetype = "dotted") +
      ggplot2::annotate("segment", x = cn, y = 0, xend = cn, yend = s,
                        linetype = "dotted") +
      ggplot2::annotate("text", x = cn, y = 0, label = "c/n", vjust = -0.5,
                        hjust = -0.2)
  }
  p
}

# Exposure weights for the random allocations of the concentration
# functions; as in sppt(), but a data frame without geometry can only use
# "units" or a column.
concentration_weights <- function(data, random_by, n) {
  if (is.numeric(data) && is.null(dim(data))) {
    if (!identical(random_by, "units"))
      stop("With a vector of counts, `random_by` must be \"units\".",
           call. = FALSE)
    return(list(w = rep(1, n), label = "equal probability per unit",
                by = "units"))
  }
  if (identical(random_by, "exposure") && !inherits(data, "sf"))
    stop("`random_by = \"exposure\"` needs an sf layer (area or length); ",
         "use `random_by = \"units\"` or name an exposure column.",
         call. = FALSE)
  if (!inherits(data, "sf") && !identical(random_by, "units")) {
    if (!random_by %in% names(data))
      stop("No column \"", random_by, "\" in `data`.", call. = FALSE)
    w <- as.numeric(data[[random_by]])
    if (anyNA(w) || any(w < 0) || sum(w) <= 0)
      stop("The exposure must be finite and non-negative, with a positive ",
           "total.", call. = FALSE)
    return(list(w = w, label = paste0("probability in proportion to `",
                                      random_by, "`"), by = random_by))
  }
  if (identical(random_by, "units"))
    return(list(w = rep(1, n), label = "equal probability per unit",
                by = "units"))
  exposure_weights(data, random_by)
}

#' Local Gini analysis: the units driving concentration
#'
#' @description
#' Tests whether events are more concentrated than a random allocation
#' would make them, and finds the units that drive the result, following
#' Gao and Andresen (2025).
#'
#' **Global.** The events are allocated at random to the units `R` times
#' (a multinomial allocation of the observed total, by default in
#' proportion to exposure), and the generalized Gini is computed for each
#' allocation. The expected value is their median, as in the published
#' code. The p-value follows `alternative` (see [sppt_concentration()]),
#' and the observed Gini is significant when it is at most \eqn{1 - }
#' `level`; two-sided, this is the published test, the observed Gini
#' outside the central `level` share of the allocations. The
#' marginal generalized Gini is the observed minus the expected value,
#' \eqn{\Delta G' = G' - E(G')}. The same allocations give the marginal
#' crime concentration of Chalfin, Kaplan and Cuellar (2021),
#' \eqn{\Delta cc = E(cc) - cc}, where \eqn{cc} is the percentage of units
#' holding 50 per cent of the events and \eqn{E(cc)} is again the median
#' over the allocations.
#'
#' **Local.** For each unit, the central `level` share of its counts across
#' the allocations is its non-rejection envelope. Units above it hold more
#' events than random, units below fewer. The dissimilarity index is the
#' share of all units outside their envelopes, and it splits into a
#' concentration index (above) and a dispersion index (below).
#'
#' @details
#' Events are allocated in proportion to exposure by default (area for
#' polygons, length for lines such as street segments), as everywhere in
#' the package, so the marginal Gini is the concentration beyond what the
#' exposure alone produces. Gao and Andresen (2025) gave every unit equal
#' probability: `random_by = "units"`, with `unbiased = FALSE`, `R = 1000`
#' and the seed of the published code, reproduces that code's results. An
#' exposure column, such as population, can also be named. Layers without
#' geometry use `"units"` unless a column is named. The indices use all units as the denominator, including units
#' with no events and no expected events.
#'
#' @param data An `sf` object or data frame with the counts, or a numeric
#'   vector of counts (then `random_by` must be `"units"`).
#' @param count_col Character. One or more count columns of `data`.
#' @param random_by `"exposure"` (default: area for polygons, length for
#'   lines), `"units"` (equal probability) or the name of a non-negative
#'   numeric column, as in [sppt()].
#' @param R Number of random allocations. Default 999.
#' @param level Width of the envelopes. Default 0.95 (2.5th and 97.5th
#'   percentiles). The global test uses \eqn{1 - } `level` as its
#'   significance level.
#' @param alternative `"greater"` (default: more concentrated than random),
#'   `"less"` or `"two.sided"`, for the global test. `"two.sided"` at
#'   `level = 0.95` matches the envelope test of Gao and Andresen (2025).
#' @param unbiased Logical. Unbiased generalized Gini (see [sppt_gini()])?
#'   Default `TRUE`; Gao and Andresen (2025) used `FALSE`.
#' @param seed Optional random seed.
#' @param verbose Logical. Print the report? Default `TRUE`.
#'
#' @return `data` with, for each count column `X`, columns `X_expected`
#'   (expected count), `X_lower` and `X_upper` (the unit's envelope) and
#'   `X_local` (1 above, -1 below, 0 inside), and class `sppt_gini_local`.
#'   Attribute `"gini_local"` holds one row per count column: `variable`,
#'   `n_units`, `n_events`, `gini` (observed generalized Gini), `expected`,
#'   `lower`, `upper`, `marginal_gini`, `significant`, `p_value` (for
#'   `alternative`, \eqn{(1 + r)/(R + 1)}),
#'   `pct_units_50`, `pct_units_50_random`, `marginal_concentration`,
#'   `dissimilarity`, `concentration` and `dispersion`.
#'
#' @references
#' Chalfin, A., Kaplan, J. and Cuellar, M. (2021). Measuring marginal crime
#' concentration: A new solution to an old problem. *Journal of Research in
#' Crime and Delinquency*, 58(4), 467-504.
#'
#' Gao, Y. and Andresen, M.A. (2025). Generalized Gini coefficient, its
#' statistical significance, and the local areas driving the global
#' result. *Journal of Criminal Justice*, 101, 102524.
#' \doi{10.1016/j.jcrimjus.2025.102524}
#'
#' @examples
#' \donttest{
#' g <- sppt_gini_local(vancouver_seg, "BNEC2021", seed = 1)
#' plot(g, "BNEC2021")
#'
#' # As published in Gao and Andresen (2025)
#' g0 <- sppt_gini_local(vancouver_ct, "BNER2021", random_by = "units",
#'                       unbiased = FALSE, seed = 1)
#' }
#' @seealso [sppt_concentration()], [sppt_gini_nested()], [sppt()]
#' @export
sppt_gini_local <- function(data, count_col = NULL, random_by = "exposure",
                            R = 999L, level = 0.95,
                            alternative = "greater", unbiased = TRUE,
                            seed = NULL, verbose = TRUE) {
  check_level(level)
  R <- check_R(R)
  alternative <- check_alternative(alternative)
  cols <- concentration_counts(data, count_col)
  n <- length(cols[[1L]])
  random_by <- resolve_random_by(data, random_by, missing(random_by))
  expo <- concentration_weights(data, random_by, n)
  if (!is.null(seed)) set.seed(seed)
  lo_p <- (1 - level) / 2
  hi_p <- 1 - lo_p

  out <- if (is.numeric(data) && is.null(dim(data)))
    data.frame(x = cols[[1L]]) else data
  rows <- list()
  for (nm in names(cols)) {
    x <- cols[[nm]]
    N <- sum(x)
    draws <- matrix(stats::rmultinom(R, N, expo$w), nrow = n)
    g_obs <- gini_value(x, TRUE, unbiased)
    g_sim <- apply(draws, 2L, gini_value, generalized = TRUE,
                   unbiased = unbiased)
    q <- stats::quantile(g_sim, c(lo_p, hi_p), names = FALSE)
    cc_obs <- units_for_share(x, 0.5)
    cc_sim <- apply(draws, 2L, units_for_share, p = 0.5)
    lower <- apply(draws, 1L, stats::quantile, probs = lo_p, names = FALSE)
    upper <- apply(draws, 1L, stats::quantile, probs = hi_p, names = FALSE)
    loc <- ifelse(x > upper, 1L, ifelse(x < lower, -1L, 0L))
    out[[paste0(nm, "_expected")]] <- N * expo$w / sum(expo$w)
    out[[paste0(nm, "_lower")]] <- lower
    out[[paste0(nm, "_upper")]] <- upper
    out[[paste0(nm, "_local")]] <- loc
    p <- sided_p(g_obs, g_sim, 1, R, alternative)
    rows[[nm]] <- data.frame(
      variable = nm, n_units = n, n_events = N, gini = g_obs,
      expected = stats::median(g_sim), lower = q[1L], upper = q[2L],
      marginal_gini = g_obs - stats::median(g_sim),
      significant = !is.na(p) && p <= 1 - level,
      p_value = p,
      pct_units_50 = cc_obs, pct_units_50_random = stats::median(cc_sim),
      marginal_concentration = stats::median(cc_sim) - cc_obs,
      dissimilarity = mean(loc != 0L), concentration = mean(loc == 1L),
      dispersion = mean(loc == -1L))
  }
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  attr(out, "gini_local") <- tab
  attr(out, "gini_local_meta") <- list(R = R, level = level,
                                      alternative = alternative,
                                      random = expo$label,
                                      unbiased = unbiased)
  class(out) <- unique(c("sppt_gini_local", class(out)))
  if (verbose) print(out)
  invisible(out)
}

#' @rdname sppt_gini_local
#' @param x A result of `sppt_gini_local()`.
#' @param ... Unused.
#' @export
print.sppt_gini_local <- function(x, ...) {
  tab <- attr(x, "gini_local")
  meta <- attr(x, "gini_local_meta")
  # A table derived from the result (columns selected, geometry dropped)
  # loses the summary: print it as an ordinary table
  if (is.null(tab) || is.null(meta)) {
    class(x) <- setdiff(class(x), "sppt_gini_local")
    return(print(x, ...))
  }
  cat("\n", rule_line(), "Local Gini Against Random Allocation\n",
      rule_line(), sep = "")
  cat(field_lines("Random", sprintf("%d allocations, %s", meta$R,
                                    meta$random)))
  alt <- if (is.null(meta$alternative)) "greater" else meta$alternative
  cat(field_lines("Test", sprintf("%s, alpha = %g", alternative_label(alt),
                                  1 - meta$level)))
  for (i in seq_len(nrow(tab))) {
    r <- tab[i, ]
    pc <- function(v) sprintf("%.1f%%", v)
    cat(rule_line("-"))
    cat(field_lines("Variable", sprintf("%s (N = %s, %d units)", r$variable,
                                        format(r$n_events, big.mark = ","),
                                        r$n_units)))
    cat(field_lines("Gini", sprintf(
      "%.4f (generalized%s); expected under random %.4f, %g%% envelope %.4f to %.4f",
      r$gini, if (meta$unbiased) ", unbiased" else "", r$expected,
      100 * meta$level, r$lower, r$upper)))
    cat(field_lines("Marginal Gini", sprintf(
      "%.4f; %s (p %s)", r$marginal_gini,
      p_verdict(r$p_value, 1 - meta$level, alt, r$marginal_gini),
      fmt_p(r$p_value))))
    cat(field_lines("50% of events", sprintf(
      "in %s of units (random: %s); marginal concentration %.1f",
      pc(r$pct_units_50), pc(r$pct_units_50_random),
      r$marginal_concentration)))
    cat(field_lines("Local", sprintf(
      "dissimilarity %.3f = concentration %.3f + dispersion %.3f (share of all %d units)",
      r$dissimilarity, r$concentration, r$dispersion, r$n_units)))
  }
  cat(rule_line())
  invisible(x)
}

#' @rdname sppt_gini_local
#' @param which Character. The count column to map. Default the first.
#' @param title Logical. Show a title? Default `FALSE`.
#' @param legend_position,north_arrow,scale_bar Layout, as in [sppt_map()].
#' @export
plot.sppt_gini_local <- function(x, which = NULL, title = FALSE,
                                 legend_position = "bottom",
                                 north_arrow = "tr", scale_bar = "bl", ...) {
  if (!inherits(x, "sf"))
    stop("Mapping needs an sf object.", call. = FALSE)
  tab <- attr(x, "gini_local")
  v <- if (is.null(which)) tab$variable[1L] else which[1L]
  if (!v %in% tab$variable)
    stop("`which` must be one of: ", paste(tab$variable, collapse = ", "),
         call. = FALSE)
  check_location(north_arrow, "north_arrow")
  check_location(scale_bar, "scale_bar")
  loc <- factor(x[[paste0(v, "_local")]], levels = c(1L, -1L, 0L),
                labels = c("Actual > random", "Actual < random",
                           "Not significant"))
  d <- sf::st_as_sf(data.frame(local = loc, geometry = sf::st_geometry(x)))
  u <- unit_draw(is_line_layer(d))
  p <- ggplot2::ggplot(d) +
    u$layer(d, "local", "grey50", 0.1) +
    u$manual(
      values = c("Actual > random" = "#d7301f",
                 "Actual < random" = "#6baed6",
                 "Not significant" = "white"),
      drop = FALSE, name = NULL) +
    ggplot2::theme_void() +
    legend_theme(legend_position) +
    north_arrow_layer(north_arrow) +
    scale_bar_layer(scale_bar, 0.3)
  if (isTRUE(title))
    p <- p + ggplot2::labs(title = paste0("Local concentration: ", v))
  print(p)
  invisible(p)
}

# A table row: the first cell left-aligned, the rest right-aligned, each to
# its column width, separated by two spaces.
pad_cells <- function(v, w) {
  cells <- vapply(seq_along(v), function(i)
    formatC(v[i], width = if (i == 1L) -w[i] else w[i]), character(1))
  paste(cells, collapse = "  ")
}

check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1)
    stop("`level` must be a number in (0, 1).", call. = FALSE)
}

check_R <- function(R) {
  if (!is.numeric(R) || length(R) != 1L || is.na(R) || R < 19)
    stop("`R` must be a number of at least 19.", call. = FALSE)
  as.integer(R)
}
