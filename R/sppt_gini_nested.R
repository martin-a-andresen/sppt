#' Nested Gini coefficients against random allocation
#'
#' @description
#' The concentration of events among the lower-level units inside each
#' higher-level unit, such as street segments within census tracts or
#' addresses within street segments: the nested Gini coefficients of
#' O'Brien (2019). Each nest's generalized Gini is compared with its own
#' random allocation, so that a nest with few events is not read as highly
#' concentrated just because a handful of events can only fall in a handful
#' of units. Each nest gets an expected Gini, an envelope, a marginal Gini
#' (Gao and Andresen 2025) and a p-value (one-sided by default), and the
#' nests can be mapped.
#'
#' @details
#' **Within each nest.** The nest's events are allocated at random to its
#' lower-level units `R` times (a multinomial allocation of the nest's
#' total), by default in proportion to exposure (area for polygons, length
#' for lines), and the generalized Gini (Bernasco and Steenbeek 2017) is
#' computed for each allocation. The expected Gini is their median, the
#' envelope their central `level` share, the marginal Gini the observed
#' minus the expected value. With `alternative = "greater"` (default) the
#' p-value is one-sided, the share of allocations at least as concentrated
#' as observed, \eqn{(1 + r)/(R + 1)}; `"less"` tests for nests less
#' concentrated than random, and `"two.sided"` for either, doubling the
#' smaller one-sided p-value (see [sppt_concentration()]).
#'
#' **Eligible nests.** As in O'Brien (2019), a nest is tested only when it
#' has at least `min_events` events and at least `min_units` lower-level
#' units (default 5 and 5). Lower-level units with no events are always
#' included.
#'
#' **Multiple testing.** Each eligible nest is a test, so about `alpha` of
#' them are flagged by chance. P-values are uncorrected by default, as
#' elsewhere in the package; `correction` applies a [stats::p.adjust()]
#' method. With `R = "auto"`, `R` is 999 without a correction and is raised
#' under a correction so that the most significant nest can survive it:
#' \eqn{1/(R + 1) \le \alpha/m}, or \eqn{\alpha/(m H_m)} for BY, with
#' \eqn{m} eligible nests and \eqn{H_m = 1 + 1/2 + \dots + 1/m}, capped at
#' 99,999. Two-sided, the smallest p-value is \eqn{2/(R + 1)}, so `R` is
#' doubled.
#'
#' **City-wide.** For comparison, the generalized Gini of all lower-level
#' units is tested against random allocation over the whole layer (at most
#' 999 allocations).
#'
#' O'Brien (2019) compared each Gini with the mean of simulated Poisson
#' counts, so the total number of events varied across simulations. Here
#' the nest's total is held fixed, as in the rest of the package.
#'
#' @param data An `sf` object or data frame of the lower-level units, with
#'   the counts and the nest identifier.
#' @param count_col Character. One or more count columns.
#' @param nest_col Character. The column of `data` that identifies the
#'   nest (higher-level unit) of each lower-level unit. The layers must
#'   nest.
#' @param nest_data Optional `sf` polygons of the nests, with a column
#'   `nest_col`, for the map. When `NULL` and `data` are polygons, the nests
#'   are formed by dissolving `data` by `nest_col`; for lines (street
#'   segments), give the nest polygons to get a map.
#' @param random_by `"exposure"` (default: area for polygons, length for
#'   lines), `"units"` (equal probability) or the name of a non-negative
#'   numeric column, as in [sppt()]. Layers without geometry use `"units"`
#'   unless a column is named.
#' @param R `"auto"` (default; see Details) or the number of random
#'   allocations for each nest, at least 19.
#' @param level Width of the envelopes. Default 0.95.
#' @param unbiased Logical. Unbiased generalized Gini (see [sppt_gini()])?
#'   Default `TRUE`.
#' @param min_events,min_units Minimum events and lower-level units for a
#'   nest to be tested. Default 5 and 5, as in O'Brien (2019).
#' @param correction `"none"` (default) or a [stats::p.adjust()] method:
#'   `"BY"`, `"BH"`, `"bonferroni"`, `"holm"`, `"hochberg"` or `"hommel"`.
#' @param alpha Significance level. Default 0.05.
#' @param alternative `"greater"` (default: more concentrated than random),
#'   `"less"` or `"two.sided"`.
#' @param create_maps Logical. Draw the map of marginal Gini by nest?
#'   Default `TRUE` (when nest polygons are available).
#' @param seed Optional random seed.
#' @param verbose Logical. Print the summary? Default `TRUE`.
#'
#' @return An object of class `sppt_gini_nested`, a list with
#'   * `nests`: one row per nest and count column, with `nest`, `variable`,
#'     `n_units`, `n_events`, `eligible`, `gini`, `expected`, `lower`,
#'     `upper`, `marginal`, `p_value`, `p_adj`, `significant` and
#'     `direction` (`"more"` or `"less"` concentrated than random, for
#'     significant nests);
#'   * `summary`: one row per count column, with the number of nests and
#'     eligible nests, the mean and median observed, expected and marginal
#'     Gini over eligible nests, the number and percentage significant,
#'     the numbers more and less concentrated than random, and
#'     the city-wide Gini, its expected value, marginal value and p-value;
#'   * `map_data`: the nest polygons, or `NULL`;
#'   * `R`, `level`, `random`, `correction`, `alpha`, `alternative`,
#'     `min_events`, `min_units` and `unbiased`.
#'
#'   `plot()` maps the marginal Gini by nest, with nests significantly
#'   more concentrated than random outlined in solid lines, those less
#'   concentrated in dashed lines, and nests not tested (too few events or
#'   units) in grey.
#'
#' @references
#' Bernasco, W. and Steenbeek, W. (2017). More places than crimes:
#' Implications for evaluating the law of crime concentration at place.
#' *Journal of Quantitative Criminology*, 33(3), 451-467.
#' \doi{10.1007/s10940-016-9324-7}
#'
#' Gao, Y. and Andresen, M.A. (2025). Generalized Gini coefficient, its
#' statistical significance, and the local areas driving the global
#' result. *Journal of Criminal Justice*, 101, 102524.
#' \doi{10.1016/j.jcrimjus.2025.102524}
#'
#' O'Brien, D.T. (2019). The action is everywhere, but greater at more
#' localized spatial scales: Comparing concentrations of crime across
#' addresses, streets, and neighborhoods. *Journal of Research in Crime and
#' Delinquency*, 56(3), 339-377. \doi{10.1177/0022427818806040}
#'
#' @examples
#' \donttest{
#' # Street segments nested in census tracts (column ct of vancouver_seg)
#' ct <- vancouver_ct
#' ct$ct <- ct$id
#' ng <- sppt_gini_nested(vancouver_seg, "BNEC2021", nest_col = "ct",
#'                        nest_data = ct, seed = 1)
#'
#' # Dissemination areas nested in census tracts, each assigned to the
#' # tract containing its centroid
#' da <- vancouver_da
#' cen <- suppressWarnings(sf::st_centroid(sf::st_geometry(da)))
#' hit <- sf::st_intersects(cen, vancouver_ct)
#' da$ct <- vancouver_ct$id[vapply(hit, function(h) h[1L], 1L)]
#' da <- da[!is.na(da$ct), ]
#' ng_da <- sppt_gini_nested(da, "BNEC2021", nest_col = "ct", nest_data = ct,
#'                           seed = 1)
#' }
#' @seealso [sppt_concentration()], [sppt_gini_local()], [sppt_gini()]
#' @export
sppt_gini_nested <- function(data, count_col, nest_col, nest_data = NULL,
                             random_by = "exposure", R = "auto",
                             level = 0.95, unbiased = TRUE, min_events = 5,
                             min_units = 5, correction = "none",
                             alpha = 0.05, alternative = "greater",
                             create_maps = TRUE, seed = NULL,
                             verbose = TRUE) {
  if (!is.data.frame(data))
    stop("`data` must be an sf object or a data frame.", call. = FALSE)
  if (!is.character(nest_col) || length(nest_col) != 1L ||
      !nest_col %in% names(data))
    stop("`nest_col` must name a column of `data`.", call. = FALSE)
  check_level(level)
  correction <- match.arg(correction, c("none", "BY", "BH", "bonferroni",
                                        "holm", "hochberg", "hommel"))
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
    stop("`alpha` must be a number in (0, 1).", call. = FALSE)
  alternative <- check_alternative(alternative)
  for (a in c("min_events", "min_units")) {
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 2)
      stop("`", a, "` must be a number of at least 2.", call. = FALSE)
  }
  cols <- concentration_counts(data, count_col)
  nest <- data[[nest_col]]
  if (anyNA(nest)) stop("`", nest_col, "` has missing values.", call. = FALSE)
  random_by <- resolve_random_by(data, random_by, missing(random_by))
  expo <- concentration_weights(data, random_by, nrow(data))
  groups <- split(seq_len(nrow(data)), nest)

  # Eligible nests for each count column, which set R under a correction
  elig <- lapply(cols, function(x) vapply(groups, function(i)
    length(i) >= min_units && sum(x[i]) >= min_events &&
      sum(expo$w[i]) > 0, logical(1)))
  m <- max(vapply(elig, sum, numeric(1)))
  R <- nested_R(R, m, correction, alpha, alternative)
  if (!is.null(seed)) set.seed(seed)
  if (verbose)
    message("Testing ", m, " eligible nest(s) of ", length(groups), " with ",
            R, " random allocations each...")
  lo_p <- (1 - level) / 2

  nests <- list(); summ <- list()
  for (nm in names(cols)) {
    x <- cols[[nm]]
    res <- lapply(names(groups), function(g) {
      i <- groups[[g]]
      xi <- x[i]
      N <- sum(xi)
      base <- data.frame(nest = g, variable = nm, n_units = length(i),
                         n_events = N, eligible = elig[[nm]][[g]],
                         gini = NA_real_, expected = NA_real_,
                         lower = NA_real_, upper = NA_real_,
                         marginal = NA_real_, p_value = NA_real_,
                         stringsAsFactors = FALSE)
      if (!base$eligible) return(base)
      n <- length(i)
      sim <- nest_gini_sim(N, expo$w[i], R, unbiased)
      o <- gini_value(xi, TRUE, unbiased)
      e <- stats::median(sim)
      q <- stats::quantile(sim, c(lo_p, 1 - lo_p), names = FALSE)
      base$gini <- o; base$expected <- e
      base$lower <- q[1L]; base$upper <- q[2L]
      base$marginal <- o - e
      base$p_value <- sided_p(o, sim, 1, R, alternative)
      base
    })
    res <- do.call(rbind, res)
    ok <- res$eligible
    res$p_adj <- NA_real_
    res$p_adj[ok] <- if (correction == "none") res$p_value[ok] else
      stats::p.adjust(res$p_value[ok], method = correction)
    res$significant <- ok & !is.na(res$p_adj) & res$p_adj <= alpha
    res$direction <- ifelse(res$significant,
                            ifelse(res$marginal > 0, "more", "less"),
                            NA_character_)
    nests[[nm]] <- res

    # City-wide generalized Gini against random allocation
    Rc <- min(R, 999L)
    n_all <- length(x)
    S <- sorted_draws(sum(x), expo$w / sum(expo$w), Rc,
                      as.integer(min(n_all, sum(x))))
    city_sim <- sorted_metrics(S, n_all, sum(x), unbiased)$gini_gen
    city <- gini_value(x, TRUE, unbiased)
    summ[[nm]] <- data.frame(
      variable = nm, n_nests = nrow(res), n_eligible = sum(ok),
      mean_gini = mean(res$gini[ok]), median_gini = stats::median(res$gini[ok]),
      mean_expected = mean(res$expected[ok]),
      median_expected = stats::median(res$expected[ok]),
      mean_marginal = mean(res$marginal[ok]),
      median_marginal = stats::median(res$marginal[ok]),
      n_significant = sum(res$significant),
      pct_significant = if (any(ok)) 100 * mean(res$significant[ok]) else NA,
      n_more = sum(res$direction %in% "more"),
      n_less = sum(res$direction %in% "less"),
      city_gini = city, city_expected = stats::median(city_sim),
      city_marginal = city - stats::median(city_sim),
      city_p_value = sided_p(city, city_sim, 1, Rc, alternative),
      stringsAsFactors = FALSE)
  }
  map_data <- nest_polygons(data, nest_col, nest_data, names(groups))
  out <- list(nests = `rownames<-`(do.call(rbind, nests), NULL),
              summary = `rownames<-`(do.call(rbind, summ), NULL),
              map_data = map_data, R = R, level = level,
              random = expo$label, correction = correction, alpha = alpha,
              alternative = alternative,
              min_events = min_events, min_units = min_units,
              unbiased = unbiased, nest_col = nest_col)
  class(out) <- "sppt_gini_nested"
  if (verbose) print(out)
  if (isTRUE(create_maps) && !is.null(map_data))
    for (v in names(cols)) plot(out, variable = v)
  invisible(out)
}

# R for the nested test: 999, or under a correction large enough for the
# most significant of m nests to survive, rounded up to end in 999 and
# capped at 99,999.
nested_R <- function(R, m, correction, alpha, alternative = "greater") {
  if (!identical(R, "auto")) return(check_R(R))
  if (correction == "none" || m < 1) return(999L)
  need <- m * (if (correction == "BY") sum(1 / seq_len(m)) else 1) / alpha *
    (if (alternative == "two.sided") 2 else 1)
  k <- max(3, floor(log10(need)) - 1)
  R <- as.integer(ceiling((max(need, 999) + 1) / 10^k) * 10^k - 1)
  if (R > 99999L) {
    warning("A ", correction, " correction over ", m, " nests needs R = ",
            format(R, big.mark = ","), " for the most significant nest to ",
            "survive it; R is capped at 99,999, so the correction may flag ",
            "no nest. Set `R` to override.", call. = FALSE)
    R <- 99999L
  }
  R
}

# Generalized Gini of R random allocations of N events over a nest's units
# (exposure w). Each column is sorted in one vectorised order() call.
nest_gini_sim <- function(N, w, R, unbiased) {
  n <- length(w)
  d <- stats::rmultinom(R, N, w)
  S <- matrix(d[order(col(d), d)], nrow = n)
  g <- 2 * colSums(seq_len(n) * S) / (n * N) - (n + 1) / n
  g <- max(1, n / N) * (g - 1) + 1
  m <- min(n, N)
  if (unbiased) g <- if (m > 1) g * m / (m - 1) else rep(NA_real_, R)
  # exact zeros without rounding noise
  g[!is.na(g) & abs(g) < 1e-12] <- 0
  g
}

# Nest polygons for the map: supplied, or dissolved from polygon data.
nest_polygons <- function(data, nest_col, nest_data, ids) {
  if (!is.null(nest_data)) {
    if (!inherits(nest_data, "sf") || !nest_col %in% names(nest_data))
      stop("`nest_data` must be an sf object with a column \"", nest_col,
           "\".", call. = FALSE)
    nd <- nest_data[, nest_col]
    names(nd)[names(nd) == nest_col] <- "nest"
    sf::st_geometry(nd) <- "geometry"
    nd$nest <- as.character(nd$nest)
    return(nd)
  }
  if (!inherits(data, "sf")) return(NULL)
  gt <- unique(as.character(sf::st_geometry_type(data, by_geometry = TRUE)))
  if (!all(gt %in% c("POLYGON", "MULTIPOLYGON"))) return(NULL)
  g <- sf::st_geometry(data)
  key <- as.character(data[[nest_col]])
  geoms <- lapply(ids, function(k) sf::st_union(g[key == k]))
  sf::st_sf(nest = ids, geometry = do.call(c, geoms))
}

#' @rdname sppt_gini_nested
#' @param x A result of `sppt_gini_nested()`.
#' @param ... Unused.
#' @export
print.sppt_gini_nested <- function(x, ...) {
  cat("\n", rule_line(), "Nested Gini Coefficients Against Random Allocation\n",
      rule_line(), sep = "")
  cat(field_lines("Random", sprintf("%d allocations per nest, %s",
                                    x$R, x$random)))
  cat(field_lines("Eligible", sprintf(
    "nests with at least %g events and %g units", x$min_events,
    x$min_units)))
  alt <- if (is.null(x$alternative)) "greater" else x$alternative
  cat(field_lines("Test", sprintf(
    "%s, alpha = %g, %s", alternative_label(alt), x$alpha,
    if (x$correction == "none") "uncorrected" else
      paste(x$correction, "correction"))))
  for (i in seq_len(nrow(x$summary))) {
    s <- x$summary[i, ]
    cat(rule_line("-"))
    cat(sprintf("  %s: %d of %d nests eligible\n\n", s$variable,
                s$n_eligible, s$n_nests))
    m <- rbind(
      c("", "Observed", "Expected", "Marginal"),
      c("Nested Gini, mean", sprintf("%.4f", c(s$mean_gini, s$mean_expected,
                                                s$mean_marginal))),
      c("Nested Gini, median", sprintf("%.4f", c(s$median_gini,
                                                  s$median_expected,
                                                  s$median_marginal))),
      c("City-wide Gini", sprintf("%.4f", c(s$city_gini, s$city_expected,
                                             s$city_marginal))))
    w <- apply(m, 2L, function(v) max(nchar(v)))
    for (r in seq_len(nrow(m)))
      cat("  ", pad_cells(m[r, ], w), "\n", sep = "")
    cat("\n")
    sig_text <- switch(
      alt,
      greater = "more concentrated than random",
      less = "less concentrated than random",
      two.sided = sprintf(
        "different from random: %d more and %d less concentrated",
        s$n_more, s$n_less))
    cat(field_lines("Significant", sprintf(
      "%d nests (%.1f%% of eligible) %s", s$n_significant,
      s$pct_significant, sig_text)))
    cat(field_lines("City-wide", sprintf("p %s", fmt_p(s$city_p_value))))
  }
  cat(rule_line())
  invisible(x)
}

#' @rdname sppt_gini_nested
#' @param variable The count column to map. Default the first.
#' @param title Logical. Show a title? Default `FALSE`.
#' @param legend_position,north_arrow,scale_bar Layout, as in [sppt_map()].
#' @export
plot.sppt_gini_nested <- function(x, variable = NULL, title = FALSE,
                                  legend_position = "bottom",
                                  north_arrow = "tr", scale_bar = "bl",
                                  ...) {
  if (is.null(x$map_data))
    stop("No nest polygons: give `nest_data` (needed for line layers).",
         call. = FALSE)
  v <- if (is.null(variable)) x$summary$variable[1L] else variable[1L]
  r <- x$nests[x$nests$variable == v, , drop = FALSE]
  if (!nrow(r)) stop("No count column \"", v, "\".", call. = FALSE)
  check_location(north_arrow, "north_arrow")
  check_location(scale_bar, "scale_bar")
  d <- x$map_data
  k <- match(d$nest, r$nest)
  d$marginal <- r$marginal[k]
  dirn <- if (is.null(r$direction)) ifelse(r$significant, "more", NA) else
    r$direction
  d$sig <- factor(ifelse(is.na(k), NA, c(more = "More concentrated than random",
                                          less = "Less concentrated than random")
                         [dirn[k]]),
                  levels = c("More concentrated than random",
                             "Less concentrated than random"))
  # Each group of significant nests merged, so that shared borders are not
  # drawn twice (overlapping dashes read as solid lines)
  sg <- d[!is.na(d$sig), ]
  outl <- if (nrow(sg)) {
    lv <- levels(d$sig)[levels(d$sig) %in% as.character(sg$sig)]
    sf::st_sf(sig = factor(lv, levels = levels(d$sig)),
              geometry = do.call(c, lapply(lv, function(l)
                sf::st_union(sf::st_geometry(sg)[sg$sig == l]))))
  } else sg[, "sig"]
  lim <- max(abs(d$marginal), na.rm = TRUE)
  if (!is.finite(lim) || lim == 0) lim <- 1
  p <- ggplot2::ggplot(d) +
    ggplot2::geom_sf(ggplot2::aes(fill = .data$marginal), colour = "grey60",
                     linewidth = 0.1) +
    ggplot2::scale_fill_gradient2(
      low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
      limits = c(-lim, lim), na.value = "grey85",
      name = "Marginal Gini",
      guide = ggplot2::guide_colourbar(barwidth = ggplot2::unit(6, "cm"),
                                       order = 1)) +
    ggplot2::geom_sf(data = d[is.na(d$marginal), ],
                     ggplot2::aes(alpha = "Not tested"), fill = "grey85",
                     colour = "grey60", linewidth = 0.1) +
    ggplot2::scale_alpha_manual(values = 1, name = NULL) +
    ggplot2::geom_sf(data = outl,
                     ggplot2::aes(linetype = .data$sig),
                     fill = NA, colour = "black", linewidth = 0.6) +
    ggplot2::scale_linetype_manual(
      values = c("More concentrated than random" = "solid",
                 "Less concentrated than random" = "22"),
      name = NULL, drop = TRUE) +
    ggplot2::theme_void() +
    legend_theme(legend_position) +
    north_arrow_layer(north_arrow) +
    scale_bar_layer(scale_bar, 0.3)
  if (isTRUE(title))
    p <- p + ggplot2::labs(title = paste0("Nested Gini: ", v))
  print(p)
  invisible(p)
}
